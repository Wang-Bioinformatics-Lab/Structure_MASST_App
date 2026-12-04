//! ESA WorldCover at 10 m, for GeoMASST maps zoomed in on a region.
//!
//! Natural Earth stops at 1:10 million: a city's ponds, oxbows and channels
//! (Vienna's Alte and Neue Donau) are not in it. WorldCover (CC BY 4.0) maps
//! every 10 m of land in eleven classes, in 2,631 files of 3 x 3 degrees on
//! ESA's public bucket (AWS Open Data: no account, no key). Each file is a
//! cloud-optimised GeoTIFF of 1024 x 1024 deflate-compressed blocks, with
//! lower resolutions down to 640 m built in and every block's position in its
//! first kilobytes. So a map image is drawn from the few blocks around it, at
//! the resolution it needs: the server reads those byte ranges, draws a
//! 256 x 256 PNG and keeps it on disk (cache/worldcover), where every user
//! gets it from.
//!
//! Images are squares of 180 / 2^z degrees, z from 8 (0.7 degrees, 300 m
//! pixels) to 13 (WorldCover's own 10 m), in longitude and latitude - the
//! map's own projection, so they lie on it as they are. They are opaque: each
//! class is its tint already laid over the map's land colour, so neighbouring
//! images can overlap by a pixel without a seam. Water takes the map's sea
//! colour: WorldCover marks a strip of sea along coasts as water, which then
//! blends into the sea instead of ending in a line offshore. Open sea, where
//! WorldCover has no data, stays transparent.

use anyhow::{bail, Context, Result};
use serde_json::{json, Value};
use std::collections::{HashMap, HashSet, VecDeque};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::{Duration, SystemTime};
use tokio::sync::{OnceCell, Semaphore};

const FILES: &str = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v100/2020/map/ESA_WorldCover_10m_2020_v100_";
/// Part of the images' URL and cache folder: changes when the drawing does.
pub const VERSION: &str = "3";
pub const MIN_Z: u32 = 8;
pub const MAX_Z: u32 = 13;
const SIZE: usize = 256;
/// a file's first bytes, which hold its whole header in WorldCover's files
const HEAD: u64 = 64 * 1024;
/// decompressed blocks kept (1 MB each): neighbouring images share them
const KEEP_BLOCKS: usize = 32;
/// file headers kept (about 30 kB each)
const KEEP_FILES: usize = 512;
/// images drawn at the same time, whatever the number of users
const DRAWING: usize = 4;

/// WorldCover's classes in palette order (0: no data, transparent).
const CLASSES: [(u8, &str); 12] = [
    (0, ""),
    (10, "trees"),
    (20, "shrubland"),
    (30, "grassland"),
    (40, "cropland"),
    (50, "built-up"),
    (60, "bare or sparse"),
    (70, "snow and ice"),
    (80, "water"),
    (90, "wetland"),
    (95, "mangroves"),
    (100, "moss and lichen"),
];

/// Each class's tint (RGBA), laid over the map's land colour: a pale wash, so
/// the sites' markers stay the strongest colour on the map.
const TINTS: [[u8; 4]; 12] = [
    [0, 0, 0, 0],
    [46, 125, 50, 51],
    [190, 150, 60, 43],
    [160, 180, 70, 38],
    [196, 128, 206, 51],
    [196, 72, 62, 56],
    [140, 140, 140, 31],
    [255, 255, 255, 140],
    [0, 0, 0, 0],
    [32, 150, 150, 56],
    [0, 150, 100, 66],
    [210, 195, 140, 41],
];
/// The map's `--land` and `--ocean`, in light and dark mode.
const LAND: [[u8; 3]; 2] = [[201, 212, 222], [44, 59, 72]];
const SEA: [[u8; 3]; 2] = [[221, 232, 241], [15, 28, 40]];

/// The classes as they look on the map, opaque: each tint over the land
/// colour, water in the sea colour, no data transparent.
fn palette(dark: bool) -> [[u8; 4]; 12] {
    let (land, sea) = (LAND[dark as usize], SEA[dark as usize]);
    let mut out = [[0u8; 4]; 12];
    for (i, t) in TINTS.iter().enumerate() {
        out[i] = match CLASSES[i].0 {
            0 => [0, 0, 0, 0],
            80 => [sea[0], sea[1], sea[2], 255],
            v => {
                let a = if v == 70 && dark { 90.0 } else { t[3] as f64 } / 255.0;
                let mix = |c: u8, l: u8| (c as f64 * a + l as f64 * (1.0 - a)).round() as u8;
                [mix(t[0], land[0]), mix(t[1], land[1]), mix(t[2], land[2]), 255]
            }
        };
    }
    out
}

/// What a map is told (its `CFG.layers.wc`): where to ask and the legend,
/// [name, light colour, dark colour] as the classes look on the map.
pub fn config() -> Value {
    let (light, dark) = (palette(false), palette(true));
    let css = |c: [u8; 4]| format!("rgb({},{},{})", c[0], c[1], c[2]);
    let legend: Vec<Value> = CLASSES.iter().enumerate().skip(1).map(|(i, (_, name))| json!([name, css(light[i]), css(dark[i])])).collect();
    json!({"url": format!("/geomasst/wc/{VERSION}/"), "minZ": MIN_Z, "maxZ": MAX_Z, "legend": legend})
}

/// Whether (z, x, y) names a map image.
pub fn valid(z: u32, x: u64, y: u64) -> bool {
    (MIN_Z..=MAX_Z).contains(&z) && x < (2u64 << z) && y < (1u64 << z)
}

/// A map image's square: west edge, north edge and side, in degrees.
fn bounds(z: u32, x: u64, y: u64) -> (f64, f64, f64) {
    let side = 180.0 / (1u64 << z) as f64;
    (-180.0 + x as f64 * side, 90.0 - y as f64 * side, side)
}

/// WorldCover's name for the file whose south-west corner is (lat, lon).
fn file_name(lat: i32, lon: i32) -> String {
    format!("{}{:02}{}{:03}", if lat < 0 { 'S' } else { 'N' }, lat.abs(), if lon < 0 { 'W' } else { 'E' }, lon.abs())
}

/// The files a square of the map overlaps.
fn files_for(west: f64, north: f64, side: f64) -> Vec<String> {
    let corner = |v: f64| (v / 3.0).floor() as i32 * 3;
    let (lat0, lat1) = (corner(north - side), corner(north - 1e-9));
    let (lon0, lon1) = (corner(west), corner(west + side - 1e-9));
    let mut out = Vec::new();
    for lat in (lat0..=lat1).step_by(3) {
        for lon in (lon0..=lon1).step_by(3) {
            out.push(file_name(lat, lon));
        }
    }
    out
}

// ---------------------------------------------------------------------------
// A file's header
// ---------------------------------------------------------------------------

/// One resolution of a file and where its blocks are.
struct Level {
    width: u64,
    height: u64,
    tile: u64,
    offsets: Vec<u64>,
    counts: Vec<u64>,
}

/// A WorldCover file: its north-west corner, side (degrees) and levels, finest first.
struct Cog {
    name: String,
    west: f64,
    north: f64,
    extent: f64,
    levels: Vec<Level>,
}

enum Parsed {
    Done(Cog),
    /// a table lies beyond the bytes read: read this many
    NeedBytes(u64),
}

fn le16(b: &[u8], i: usize) -> Option<u64> {
    b.get(i..i + 2).map(|s| u16::from_le_bytes([s[0], s[1]]) as u64)
}
fn le32(b: &[u8], i: usize) -> Option<u64> {
    b.get(i..i + 4).map(|s| u32::from_le_bytes([s[0], s[1], s[2], s[3]]) as u64)
}
fn lef64(b: &[u8], i: usize) -> Option<f64> {
    b.get(i..i + 8).and_then(|s| s.try_into().ok()).map(f64::from_le_bytes)
}

impl Cog {
    /// The header of a little-endian TIFF from its first bytes (WorldCover's
    /// files: 8-bit, deflate, tiled, overviews as further directories).
    fn parse(name: &str, b: &[u8]) -> Result<Parsed> {
        if b.len() < 8 || &b[0..2] != b"II" || le16(b, 2) != Some(42) {
            bail!("{name}: not a little-endian TIFF");
        }
        let mut next = le32(b, 4).unwrap_or(0) as usize;
        let (mut west, mut north, mut px0) = (f64::NAN, f64::NAN, f64::NAN);
        let mut levels = Vec::new();
        while next != 0 {
            if levels.len() > 16 {
                bail!("{name}: too many directories");
            }
            let off = next;
            let Some(n) = le16(b, off) else { return Ok(Parsed::NeedBytes(off as u64 + 4096)) };
            let n = n as usize;
            let end = off + 2 + 12 * n + 4;
            if end > b.len() {
                return Ok(Parsed::NeedBytes(end as u64 + 4096));
            }
            let (mut w, mut h, mut tile, mut bits, mut compression, mut predictor) = (0, 0, 0, 8, 1, 1);
            let (mut offsets, mut counts) = (Vec::new(), Vec::new());
            for k in 0..n {
                let e = off + 2 + 12 * k;
                let (tag, typ, count) = (le16(b, e).unwrap(), le16(b, e + 2).unwrap(), le32(b, e + 4).unwrap() as usize);
                let width = match typ {
                    3 => 2,
                    4 => 4,
                    12 | 16 => 8,
                    _ => 1,
                };
                let at = if width * count <= 4 { e + 8 } else { le32(b, e + 8).unwrap() as usize };
                if at + width * count > b.len() {
                    if matches!(tag, 324 | 325 | 33550 | 33922) {
                        return Ok(Parsed::NeedBytes((at + width * count) as u64));
                    }
                    continue;
                }
                let int = |i: usize| -> u64 {
                    match typ {
                        3 => le16(b, at + 2 * i).unwrap_or(0),
                        4 => le32(b, at + 4 * i).unwrap_or(0),
                        16 => b.get(at + 8 * i..at + 8 * i + 8).and_then(|s| s.try_into().ok()).map(u64::from_le_bytes).unwrap_or(0),
                        _ => 0,
                    }
                };
                match tag {
                    256 => w = int(0),
                    257 => h = int(0),
                    258 => bits = int(0),
                    259 => compression = int(0),
                    317 => predictor = int(0),
                    322 => tile = int(0),
                    324 => offsets = (0..count).map(int).collect(),
                    325 => counts = (0..count).map(int).collect(),
                    33550 if typ == 12 => px0 = lef64(b, at).unwrap_or(f64::NAN),
                    33922 if typ == 12 && count >= 6 => {
                        west = lef64(b, at + 24).unwrap_or(f64::NAN);
                        north = lef64(b, at + 32).unwrap_or(f64::NAN);
                    }
                    _ => {}
                }
            }
            if !matches!(compression, 8 | 32946) || predictor != 1 || bits != 8 {
                bail!("{name}: unexpected encoding (compression {compression}, predictor {predictor}, {bits} bits)");
            }
            if w == 0 || h == 0 || tile == 0 || offsets.len() != counts.len() || offsets.len() as u64 != w.div_ceil(tile) * h.div_ceil(tile) {
                bail!("{name}: unexpected tiling");
            }
            levels.push(Level { width: w, height: h, tile, offsets, counts });
            next = le32(b, off + 2 + 12 * n).unwrap_or(0) as usize;
        }
        if levels.is_empty() || !west.is_finite() || !north.is_finite() || !(px0 > 0.0) {
            bail!("{name}: no georeferencing");
        }
        let extent = px0 * levels[0].width as f64;
        Ok(Parsed::Done(Cog { name: name.to_string(), west, north, extent, levels }))
    }

    /// The coarsest level still at least as fine as `px` degrees per pixel.
    fn level_for(&self, px: f64) -> usize {
        (0..self.levels.len()).rev().find(|&l| self.extent / self.levels[l].width as f64 <= px * 1.0001).unwrap_or(0)
    }

    /// For each pixel of a map image inside this file: (pixel, block, index in block).
    fn plan(&self, level: usize, west: f64, north: f64, side: f64) -> Vec<(usize, usize, usize)> {
        let lv = &self.levels[level];
        let px = self.extent / lv.width as f64;
        let step = side / SIZE as f64;
        let across = lv.width.div_ceil(lv.tile);
        let mut out = Vec::new();
        for j in 0..SIZE {
            let row = (self.north - (north - (j as f64 + 0.5) * step)) / px;
            if !(0.0..lv.height as f64).contains(&row) {
                continue;
            }
            let row = row as u64;
            for i in 0..SIZE {
                let col = (west + (i as f64 + 0.5) * step - self.west) / px;
                if !(0.0..lv.width as f64).contains(&col) {
                    continue;
                }
                let col = col as u64;
                let block = (row / lv.tile) * across + col / lv.tile;
                out.push((j * SIZE + i, block as usize, ((row % lv.tile) * lv.tile + col % lv.tile) as usize));
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------
// PNG
// ---------------------------------------------------------------------------

/// An 8-bit palette PNG with transparency per palette entry.
fn png(pixels: &[u8], width: usize, pal: &[[u8; 4]]) -> Vec<u8> {
    fn chunk(out: &mut Vec<u8>, kind: &[u8; 4], data: &[u8]) {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        out.extend_from_slice(kind);
        out.extend_from_slice(data);
        let mut crc = crc32fast::Hasher::new();
        crc.update(kind);
        crc.update(data);
        out.extend_from_slice(&crc.finalize().to_be_bytes());
    }
    let height = pixels.len() / width;
    let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut ihdr = Vec::with_capacity(13);
    ihdr.extend_from_slice(&(width as u32).to_be_bytes());
    ihdr.extend_from_slice(&(height as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 3, 0, 0, 0]);
    chunk(&mut out, b"IHDR", &ihdr);
    chunk(&mut out, b"PLTE", &pal.iter().flat_map(|c| [c[0], c[1], c[2]]).collect::<Vec<u8>>());
    chunk(&mut out, b"tRNS", &pal.iter().map(|c| c[3]).collect::<Vec<u8>>());
    let mut rows = Vec::with_capacity((width + 1) * height);
    for row in pixels.chunks(width) {
        rows.push(0); // no filter
        rows.extend_from_slice(row);
    }
    let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(&rows).expect("compressing in memory");
    chunk(&mut out, b"IDAT", &z.finish().expect("compressing in memory"));
    chunk(&mut out, b"IEND", &[]);
    out
}

// ---------------------------------------------------------------------------
// Reading and drawing, shared by everyone
// ---------------------------------------------------------------------------

type Cell<T> = Arc<OnceCell<Option<Arc<T>>>>;
type BlockKey = (String, usize, usize);

pub struct WorldCover {
    http: reqwest::Client,
    dir: PathBuf,
    files: Mutex<HashMap<String, Cell<Cog>>>,
    blocks: Mutex<(HashMap<BlockKey, Cell<Vec<u8>>>, VecDeque<BlockKey>)>,
    drawing: Semaphore,
}

impl WorldCover {
    /// `cache`: the app's cache folder (the images go to its `worldcover/`).
    pub fn new(http: reqwest::Client, cache: &Path) -> WorldCover {
        WorldCover {
            http,
            dir: cache.join("worldcover"),
            files: Mutex::new(HashMap::new()),
            blocks: Mutex::new((HashMap::new(), VecDeque::new())),
            drawing: Semaphore::new(DRAWING),
        }
    }

    /// Bytes of a file (None: no such file, i.e. no land there).
    async fn range(&self, name: &str, start: u64, len: u64) -> Result<Option<Vec<u8>>> {
        let url = format!("{FILES}{name}_Map.tif");
        let r = self
            .http
            .get(&url)
            .header(reqwest::header::RANGE, format!("bytes={start}-{}", start + len - 1))
            .timeout(Duration::from_secs(30))
            .send()
            .await
            .context("WorldCover is not reachable")?;
        match r.status().as_u16() {
            206 => Ok(Some(r.bytes().await?.to_vec())),
            403 | 404 => Ok(None),
            s => bail!("WorldCover answered HTTP {s} for {name}"),
        }
    }

    async fn cog(&self, name: &str) -> Result<Option<Arc<Cog>>> {
        let cell = {
            let mut files = self.files.lock().unwrap_or_else(|e| e.into_inner());
            if files.len() >= KEEP_FILES {
                files.clear();
            }
            files.entry(name.to_string()).or_default().clone()
        };
        let cog = cell
            .get_or_try_init(|| async {
                let mut want = HEAD;
                for _ in 0..4 {
                    let Some(b) = self.range(name, 0, want).await? else { return anyhow::Ok(None) };
                    match Cog::parse(name, &b)? {
                        Parsed::Done(c) => return Ok(Some(Arc::new(c))),
                        Parsed::NeedBytes(n) if n > want && (b.len() as u64) >= want => want = n,
                        Parsed::NeedBytes(_) => break,
                    }
                }
                bail!("{name}: header not readable")
            })
            .await?;
        Ok(cog.clone())
    }

    async fn block(&self, cog: &Arc<Cog>, level: usize, idx: usize) -> Result<Option<Arc<Vec<u8>>>> {
        let key = (cog.name.clone(), level, idx);
        let cell = {
            let mut g = self.blocks.lock().unwrap_or_else(|e| e.into_inner());
            let (map, order) = &mut *g;
            match map.get(&key) {
                Some(c) => c.clone(),
                None => {
                    let c: Cell<Vec<u8>> = Arc::default();
                    map.insert(key.clone(), c.clone());
                    order.push_back(key);
                    while order.len() > KEEP_BLOCKS {
                        if let Some(old) = order.pop_front() {
                            map.remove(&old);
                        }
                    }
                    c
                }
            }
        };
        let data = cell
            .get_or_try_init(|| async {
                let lv = &cog.levels[level];
                let (start, len) = (lv.offsets[idx], lv.counts[idx]);
                if len == 0 {
                    return anyhow::Ok(None); // an empty block: no data
                }
                let Some(raw) = self.range(&cog.name, start, len).await? else { return Ok(None) };
                let size = (lv.tile * lv.tile) as usize;
                let data = tokio::task::spawn_blocking(move || -> Result<Vec<u8>> {
                    let mut out = Vec::with_capacity(size);
                    flate2::read::ZlibDecoder::new(&raw[..]).read_to_end(&mut out).context("a WorldCover block did not decompress")?;
                    out.resize(size, 0);
                    Ok(out)
                })
                .await??;
                Ok(Some(Arc::new(data)))
            })
            .await?;
        Ok(data.clone())
    }

    fn path(&self, z: u32, x: u64, y: u64, dark: bool) -> PathBuf {
        self.dir.join(VERSION).join(if dark { "dark" } else { "light" }).join(z.to_string()).join(format!("{x}_{y}.png"))
    }

    /// A map image as PNG: from the disk, else drawn and kept there.
    pub async fn image(self: &Arc<Self>, z: u32, x: u64, y: u64, dark: bool) -> Result<Vec<u8>> {
        if !valid(z, x, y) {
            bail!("no such image");
        }
        let path = self.path(z, x, y, dark);
        if let Ok(b) = tokio::fs::read(&path).await {
            return Ok(b);
        }
        let _turn = self.drawing.acquire().await?;
        if let Ok(b) = tokio::fs::read(&path).await {
            return Ok(b); // drawn while this one waited
        }
        let (west, north, side) = bounds(z, x, y);
        let px = side / SIZE as f64;
        let mut classes = vec![0u8; SIZE * SIZE];
        for name in files_for(west, north, side) {
            let Some(cog) = self.cog(&name).await? else { continue };
            let level = cog.level_for(px);
            let plan = cog.plan(level, west, north, side);
            let wanted: HashSet<usize> = plan.iter().map(|p| p.1).collect();
            let mut fetch = tokio::task::JoinSet::new();
            for b in wanted {
                let (me, cog) = (self.clone(), cog.clone());
                fetch.spawn(async move { (b, me.block(&cog, level, b).await) });
            }
            let mut blocks = HashMap::new();
            while let Some(done) = fetch.join_next().await {
                let (b, data) = done?;
                blocks.insert(b, data?);
            }
            for (pixel, block, at) in plan {
                if let Some(Some(data)) = blocks.get(&block) {
                    classes[pixel] = data[at];
                }
            }
        }
        let mut index = [0u8; 256];
        for (i, (v, _)) in CLASSES.iter().enumerate() {
            index[*v as usize] = i as u8;
        }
        let pixels: Vec<u8> = classes.iter().map(|&v| index[v as usize]).collect();
        let bytes = png(&pixels, SIZE, &palette(dark));
        if let Some(parent) = path.parent() {
            tokio::fs::create_dir_all(parent).await?;
        }
        let tmp = path.with_extension(format!("tmp{}", std::process::id()));
        tokio::fs::write(&tmp, &bytes).await?;
        tokio::fs::rename(&tmp, &path).await?;
        Ok(bytes)
    }

    /// Keeps the images on disk under `cap` bytes, dropping the least recently
    /// drawn first: (images removed, bytes kept).
    pub fn prune(&self, cap: u64) -> Result<(usize, u64)> {
        fn walk(dir: &Path, out: &mut Vec<(SystemTime, u64, PathBuf)>) {
            let Ok(entries) = std::fs::read_dir(dir) else { return };
            for e in entries.flatten() {
                let p = e.path();
                match e.metadata() {
                    Ok(m) if m.is_dir() => walk(&p, out),
                    Ok(m) => out.push((m.modified().unwrap_or(SystemTime::UNIX_EPOCH), m.len(), p)),
                    Err(_) => {}
                }
            }
        }
        let mut files = Vec::new();
        walk(&self.dir, &mut files);
        let mut total: u64 = files.iter().map(|f| f.1).sum();
        if total <= cap {
            return Ok((0, total));
        }
        files.sort();
        let mut removed = 0;
        for (_, size, path) in files {
            if total <= cap / 10 * 9 {
                break;
            }
            if std::fs::remove_file(&path).is_ok() {
                total -= size;
                removed += 1;
            }
        }
        Ok((removed, total))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A WorldCover-shaped TIFF: 4 x 4 pixels in 2 x 2 blocks, and a 2 x 2 overview.
    fn tiny_tiff() -> (Vec<u8>, Vec<Vec<u8>>) {
        // the full level's four 2 x 2 blocks, row by row, then the overview's one
        let blocks: Vec<Vec<u8>> = vec![vec![10, 10, 50, 50], vec![10, 10, 80, 80], vec![0, 0, 30, 30], vec![40, 40, 95, 95], vec![10, 80, 0, 95]];
        let z = |raw: &[u8]| {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
            e.write_all(raw).unwrap();
            e.finish().unwrap()
        };
        let packed: Vec<Vec<u8>> = blocks.iter().map(|b| z(b)).collect();
        // layout: header 8 | IFD0 | IFD1 | arrays | doubles | blocks
        let ifd0_tags = 10usize;
        let ifd1_tags = 8usize;
        let ifd0 = 8;
        let ifd1 = ifd0 + 2 + 12 * ifd0_tags + 4;
        let arrays = ifd1 + 2 + 12 * ifd1_tags + 4;
        let doubles = arrays + 32; // offsets (4 x 4 bytes) + counts (4 x 4 bytes)
        let blocks_at = doubles + 24 + 48;
        let mut pos = blocks_at;
        let mut offsets = Vec::new();
        for p in &packed {
            offsets.push((pos as u32, p.len() as u32));
            pos += p.len();
        }
        let mut b = Vec::new();
        b.extend_from_slice(b"II");
        b.extend_from_slice(&42u16.to_le_bytes());
        b.extend_from_slice(&(ifd0 as u32).to_le_bytes());
        let entry = |b: &mut Vec<u8>, tag: u16, typ: u16, count: u32, value: u32| {
            b.extend_from_slice(&tag.to_le_bytes());
            b.extend_from_slice(&typ.to_le_bytes());
            b.extend_from_slice(&count.to_le_bytes());
            b.extend_from_slice(&value.to_le_bytes());
        };
        b.extend_from_slice(&(ifd0_tags as u16).to_le_bytes());
        entry(&mut b, 256, 4, 1, 4);
        entry(&mut b, 257, 4, 1, 4);
        entry(&mut b, 258, 3, 1, 8);
        entry(&mut b, 259, 3, 1, 8);
        entry(&mut b, 322, 4, 1, 2);
        entry(&mut b, 323, 4, 1, 2);
        entry(&mut b, 324, 4, 4, arrays as u32);
        entry(&mut b, 325, 4, 4, (arrays + 16) as u32);
        entry(&mut b, 33550, 12, 3, doubles as u32);
        entry(&mut b, 33922, 12, 6, (doubles + 24) as u32);
        b.extend_from_slice(&(ifd1 as u32).to_le_bytes());
        b.extend_from_slice(&(ifd1_tags as u16).to_le_bytes());
        entry(&mut b, 254, 4, 1, 1);
        entry(&mut b, 256, 4, 1, 2);
        entry(&mut b, 257, 4, 1, 2);
        entry(&mut b, 258, 3, 1, 8);
        entry(&mut b, 259, 3, 1, 8);
        entry(&mut b, 322, 4, 1, 2);
        entry(&mut b, 324, 4, 1, offsets[4].0);
        entry(&mut b, 325, 4, 1, offsets[4].1);
        b.extend_from_slice(&0u32.to_le_bytes());
        assert_eq!(b.len(), arrays);
        for o in &offsets[..4] {
            b.extend_from_slice(&o.0.to_le_bytes());
        }
        for o in &offsets[..4] {
            b.extend_from_slice(&o.1.to_le_bytes());
        }
        for v in [0.75f64, 0.75, 0.0, 0.0, 0.0, 0.0, 15.0, 51.0, 0.0] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        assert_eq!(b.len(), blocks_at);
        for p in &packed {
            b.extend_from_slice(p);
        }
        (b, packed)
    }

    #[test]
    fn a_worldcover_header_is_read() {
        let (bytes, packed) = tiny_tiff();
        let Parsed::Done(cog) = Cog::parse("N48E015", &bytes).unwrap() else { panic!("needs more bytes") };
        assert_eq!((cog.west, cog.north, cog.extent), (15.0, 51.0, 3.0));
        assert_eq!(cog.levels.len(), 2);
        assert_eq!((cog.levels[0].width, cog.levels[0].tile, cog.levels[0].offsets.len()), (4, 2, 4));
        assert_eq!(cog.levels[1].counts, vec![packed[4].len() as u64]);
        // a header cut short asks for the bytes it lacks
        assert!(matches!(Cog::parse("N48E015", &bytes[..60]).unwrap(), Parsed::NeedBytes(_)));
        // the coarsest level still fine enough
        assert_eq!(cog.level_for(0.75), 0);
        assert_eq!(cog.level_for(1.5), 1);
        assert_eq!(cog.level_for(100.0), 1);
        assert_eq!(cog.level_for(0.1), 0);
        // a map image over the file's north-west quarter reads block 0 only
        let plan = cog.plan(0, 15.0, 51.0, 1.5);
        assert!(plan.iter().all(|p| p.1 == 0));
        assert_eq!(plan.len(), SIZE * SIZE);
        // an image half outside the file: pixels outside are not planned
        assert_eq!(cog.plan(0, 13.5, 51.0, 3.0).len(), SIZE * SIZE / 2);
    }

    #[test]
    fn files_are_named_by_their_south_west_corner() {
        assert_eq!(file_name(48, 15), "N48E015");
        assert_eq!(file_name(-3, -60), "S03W060");
        assert_eq!(file_name(0, 0), "N00E000");
        // Vienna's image at z = 13 lies in one file; one across 3-degree lines in four
        let (w, n, s) = bounds(13, ((16.4 + 180.0) / (180.0 / 8192.0)) as u64, ((90.0 - 48.2) / (180.0 / 8192.0)) as u64);
        assert_eq!(files_for(w, n, s), vec!["N48E015".to_string()]);
        assert_eq!(files_for(-0.5, 0.5, 1.0), vec!["S03W003", "S03E000", "N00W003", "N00E000"]);
        assert!(valid(8, 511, 255) && !valid(8, 512, 0) && !valid(7, 0, 0) && !valid(14, 0, 0));
    }

    #[test]
    fn png_is_well_formed() {
        let pixels: Vec<u8> = (0..16).map(|i| (i % 3) as u8).collect();
        let pal = [[0, 0, 0, 0], [255, 0, 0, 255], [0, 0, 255, 128]];
        let p = png(&pixels, 4, &pal);
        assert_eq!(&p[..8], b"\x89PNG\r\n\x1a\n");
        assert_eq!(&p[12..16], b"IHDR");
        assert_eq!(u32::from_be_bytes(p[16..20].try_into().unwrap()), 4);
        // every chunk's CRC holds, and the image data unpacks to filtered rows
        let mut i = 8;
        let mut idat = Vec::new();
        while i < p.len() {
            let len = u32::from_be_bytes(p[i..i + 4].try_into().unwrap()) as usize;
            let kind = &p[i + 4..i + 8];
            let data = &p[i + 8..i + 8 + len];
            let crc = u32::from_be_bytes(p[i + 8 + len..i + 12 + len].try_into().unwrap());
            let mut h = crc32fast::Hasher::new();
            h.update(kind);
            h.update(data);
            assert_eq!(h.finalize(), crc);
            if kind == b"IDAT" {
                idat.extend_from_slice(data);
            }
            i += 12 + len;
        }
        let mut rows = Vec::new();
        flate2::read::ZlibDecoder::new(&idat[..]).read_to_end(&mut rows).unwrap();
        assert_eq!(rows.len(), 4 * 5);
        assert_eq!(&rows[0..5], &[0, 0, 1, 2, 0]);
    }

    #[test]
    fn the_legend_matches_the_palette() {
        let c = config();
        assert_eq!(c["minZ"], 8);
        let legend = c["legend"].as_array().unwrap();
        assert_eq!(legend.len(), 11);
        // built-up: a fifth of its tint over the land colour, light and dark
        assert_eq!(legend[4], json!(["built-up", "rgb(200,181,187)", "rgb(77,62,70)"]));
        // water is the sea colour, no data transparent, every class opaque
        assert_eq!(legend[7], json!(["water", "rgb(221,232,241)", "rgb(15,28,40)"]));
        for dark in [false, true] {
            let p = palette(dark);
            assert_eq!(p[0][3], 0);
            assert!(p[1..].iter().all(|c| c[3] == 255));
        }
    }
}
