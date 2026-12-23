//! "Download results": everything a session has to show in one ZIP file - the
//! StructureMASST tables as CSV, the pages and tables DomainMASST, LifeMASST and
//! GeoMASST made, and a README.txt that says what is where. Built in memory when
//! asked for; a session's results come to a few MB compressed.

use anyhow::{bail, Result};
use flate2::write::DeflateEncoder;
use flate2::Compression;
use indexmap::IndexMap;
use serde_json::Value;
use std::collections::HashSet;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use crate::session::{Group, SessionData};
use crate::table::{value_to_string, Table};
use crate::workflows::{self, safe_name, StoredMatches};

// ---------------------------------------------------------------------------
// ZIP
// ---------------------------------------------------------------------------

/// A ZIP file built in memory: deflated entries with UTF-8 names. Without ZIP64,
/// so up to 4 GB and 65,535 entries.
pub struct Zip {
    out: Vec<u8>,
    central: Vec<u8>,
    entries: usize,
    /// names given so far, in lower case (Windows and macOS do not tell a.csv from A.csv)
    taken: HashSet<String>,
}

/// Hands what is written on to the deflater, keeping its checksum and size.
struct Tally<W: Write> {
    inner: W,
    crc: crc32fast::Hasher,
    len: u64,
}

impl<W: Write> Write for Tally<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.crc.update(&buf[..n]);
        self.len += n as u64;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// MS-DOS time and date of a moment, in UTC (1980-01-01 at the earliest).
fn dos_time(t: SystemTime) -> (u16, u16) {
    let secs = t.duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0) as i64;
    let (y, m, d) = crate::civil_from_days(secs.div_euclid(86_400));
    if y < 1980 {
        return (0, (1 << 5) | 1);
    }
    let s = secs.rem_euclid(86_400);
    let time = ((s / 3600) << 11) | (((s % 3600) / 60) << 5) | ((s % 60) / 2);
    let date = ((y - 1980).min(127) << 9) | (m << 5) | d;
    (time as u16, date as u16)
}

impl Zip {
    pub fn new() -> Zip {
        Zip { out: Vec::new(), central: Vec::new(), entries: 0, taken: HashSet::new() }
    }

    /// `path`, or when an entry has that name already a.csv -> a_2.csv, a_3.csv, …
    fn unique(&mut self, path: &str) -> String {
        let file_start = path.rfind('/').map_or(0, |i| i + 1);
        let (stem, ext) = match path.rfind('.') {
            Some(i) if i > file_start => path.split_at(i),
            _ => (path, ""),
        };
        let mut name = path.to_string();
        let mut k = 2;
        while !self.taken.insert(name.to_lowercase()) {
            name = format!("{stem}_{k}{ext}");
            k += 1;
        }
        name
    }

    /// Adds an entry whose content `fill` writes, under `path` or, when that is
    /// taken, a numbered variant of it (returned).
    pub fn add(&mut self, path: &str, modified: SystemTime, fill: impl FnOnce(&mut (dyn Write + '_)) -> io::Result<()>) -> Result<String> {
        if self.entries == u16::MAX as usize {
            bail!("Too many files for one ZIP file.");
        }
        let name = self.unique(path);
        let (time, date) = dos_time(modified);
        let start = self.out.len();
        // the local header: checksum and sizes are filled in after the data
        let o = &mut self.out;
        o.extend_from_slice(&0x0403_4b50u32.to_le_bytes());
        o.extend_from_slice(&20u16.to_le_bytes()); // version needed: 2.0 (deflate)
        o.extend_from_slice(&0x0800u16.to_le_bytes()); // the name is UTF-8
        o.extend_from_slice(&8u16.to_le_bytes()); // deflate
        o.extend_from_slice(&time.to_le_bytes());
        o.extend_from_slice(&date.to_le_bytes());
        o.extend_from_slice(&[0; 12]); // checksum, compressed and full size
        o.extend_from_slice(&(name.len() as u16).to_le_bytes());
        o.extend_from_slice(&0u16.to_le_bytes()); // no extra field
        o.extend_from_slice(name.as_bytes());
        let data_start = o.len();
        let (crc, len) = {
            let mut w = Tally { inner: DeflateEncoder::new(&mut *o, Compression::new(6)), crc: crc32fast::Hasher::new(), len: 0 };
            fill(&mut w)?;
            let Tally { inner, crc, len } = w;
            inner.finish()?;
            (crc.finalize(), len)
        };
        let packed = (self.out.len() - data_start) as u64;
        if len > u32::MAX as u64 || packed > u32::MAX as u64 || start as u64 > u32::MAX as u64 {
            bail!("The results are too big for one ZIP file.");
        }
        self.out[start + 14..start + 18].copy_from_slice(&crc.to_le_bytes());
        self.out[start + 18..start + 22].copy_from_slice(&(packed as u32).to_le_bytes());
        self.out[start + 22..start + 26].copy_from_slice(&(len as u32).to_le_bytes());
        // its record in the central directory: the local header's fields, then
        // where it is and what kind of file
        let c = &mut self.central;
        c.extend_from_slice(&0x0201_4b50u32.to_le_bytes());
        c.extend_from_slice(&((3u16 << 8) | 20).to_le_bytes()); // made on Unix (for the mode below), 2.0
        c.extend_from_slice(&self.out[start + 4..start + 30]);
        c.extend_from_slice(&[0; 6]); // no comment, disk 0, no internal attributes
        c.extend_from_slice(&(0o100644u32 << 16).to_le_bytes()); // a regular file, rw-r--r--
        c.extend_from_slice(&(start as u32).to_le_bytes());
        c.extend_from_slice(name.as_bytes());
        self.entries += 1;
        Ok(name)
    }

    pub fn finish(mut self) -> Result<Vec<u8>> {
        let (dir_start, dir_len) = (self.out.len(), self.central.len());
        if (dir_start + dir_len) as u64 > u32::MAX as u64 {
            bail!("The results are too big for one ZIP file.");
        }
        let n = (self.entries as u16).to_le_bytes();
        self.out.extend_from_slice(&self.central);
        self.out.extend_from_slice(&0x0605_4b50u32.to_le_bytes());
        self.out.extend_from_slice(&[0; 4]); // disk 0, its directory on disk 0
        self.out.extend_from_slice(&n);
        self.out.extend_from_slice(&n);
        self.out.extend_from_slice(&(dir_len as u32).to_le_bytes());
        self.out.extend_from_slice(&(dir_start as u32).to_le_bytes());
        self.out.extend_from_slice(&0u16.to_le_bytes()); // no comment
        Ok(self.out)
    }
}

// ---------------------------------------------------------------------------
// A session's results
// ---------------------------------------------------------------------------

/// What the archive needs to know besides the session.
pub struct Facts<'a> {
    pub sid: &'a str,
    pub redu_date: &'a str,
    /// GeoMASST's base map (world_basemap_lod.json), for the copy of the map
    pub basemap: &'a Path,
}

enum Source<'a> {
    /// tables written as one CSV table: their columns in order of appearance
    Tables(Vec<&'a Table>),
    Table(Table),
    File(PathBuf),
    /// a GeoMASST map, given the base map it otherwise loads from the app
    Map(PathBuf),
}

/// LifeMASST's tables worth having (the others are its input and settings).
const LIFE_TABLES: [(&str, &str); 4] = [
    ("merged_metadata.tsv", "the tree's organisms with their MASST matches and Wikidata reports"),
    ("wikidata_matches.tsv", "every compound, organism and publication Wikidata reports for the molecules"),
    ("wikidata_summary.tsv", "Wikidata reports per organism (NCBI id) and molecule"),
    ("lifemasst_input_summary.tsv", "MASST matches per organism (NCBI id) and molecule"),
];

/// The session's results as a ZIP file, or None while it has none.
pub fn session_archive(dir: &Path, data: &SessionData, facts: &Facts) -> Result<Option<Vec<u8>>> {
    let life = workflows::read_matches(&dir.join("lifemasst").join(workflows::MATCHES));
    let geo = workflows::read_matches(&dir.join(workflows::GEO_MATCHES));
    let domain_library = workflows::page_library(dir, "domainmasst");
    let mut items: Vec<(String, Source)> = Vec::new();

    // StructureMASST: what was searched, the library entries, the raw data matches
    if let Some(q) = data.query_table.as_ref().filter(|t| !t.is_empty()) {
        items.push(("structuremasst/queries.csv".into(), Source::Tables(vec![q])));
    }
    library_items(&mut items, "structuremasst", &data.groups);
    for (name, t) in data.raw_results.iter().flatten() {
        if !t.is_empty() {
            items.push((format!("structuremasst/raw_data_matches/{}.csv", safe_name(name)), Source::Tables(vec![t])));
        }
    }

    // DomainMASST: its trees, as pages and as data, and their tables (topic_masst_<query>_…),
    // of the StructureMASST results and of molecules searched on its page
    for (from, to) in [(dir.to_path_buf(), "domainmasst"), (dir.join(crate::workflows::DOMAIN_DIR), "domainmasst/searched_here")] {
        for name in files_in(&from) {
            if let Some(rest) = name.strip_prefix("topic_masst_").filter(|_| [".html", ".json", ".tsv"].iter().any(|e| name.ends_with(e))) {
                items.push((format!("{to}/{}", safe_name(rest.trim_start_matches('_'))), Source::File(from.join(&name))));
            }
        }
    }
    library_items(&mut items, "domainmasst/searched_here", &domain_library);

    // LifeMASST: the tree viewer (and plant maps), its tables, molecules searched there
    let life_dir = dir.join("lifemasst");
    for name in files_in(&life_dir) {
        if name.ends_with(".html") || LIFE_TABLES.iter().any(|(t, _)| *t == name) {
            items.push((format!("lifemasst/{}", safe_name(&name)), Source::File(life_dir.join(&name))));
        }
    }
    if let Some(m) = &life {
        searched_here(&mut items, "lifemasst", m, data.raw_results.as_ref());
    }

    // GeoMASST: the map, molecules searched there
    if let Some(map) = geo_map(dir) {
        items.push(("geomasst/geomasst_map.html".into(), Source::Map(map)));
    }
    if let Some(m) = &geo {
        searched_here(&mut items, "geomasst", m, data.raw_results.as_ref());
    }

    if items.is_empty() {
        return Ok(None);
    }
    let now = SystemTime::now();
    let mut zip = Zip::new();
    let text = readme(facts, data, &items, now);
    zip.add("README.txt", now, |w| w.write_all(text.as_bytes()))?;
    let mut basemap: Option<Option<String>> = None; // read for the map only
    for (path, src) in &items {
        match src {
            Source::Tables(ts) => {
                zip.add(path, now, |w| write_tables(w, ts))?;
            }
            Source::Table(t) => {
                zip.add(path, now, |w| write_tables(w, &[t]))?;
            }
            Source::File(p) => {
                // a file gone meanwhile (a run replacing it) is left out
                let Ok(mut f) = std::fs::File::open(p) else { continue };
                zip.add(path, modified(p), |w| io::copy(&mut f, w).map(|_| ()))?;
            }
            Source::Map(p) => {
                let Ok(page) = std::fs::read_to_string(p) else { continue };
                let base = basemap.get_or_insert_with(|| std::fs::read_to_string(facts.basemap).ok());
                let page = match base {
                    Some(b) => map_with_base(&page, b),
                    None => page,
                };
                zip.add(path, modified(p), |w| w.write_all(page.as_bytes()))?;
            }
        }
    }
    Ok(Some(zip.finish()?))
}

/// The molecules searched on the LifeMASST or GeoMASST page itself: what was
/// searched and their matches (the others are the StructureMASST results).
fn searched_here<'a>(items: &mut Vec<(String, Source<'a>)>, tool: &str, m: &'a StoredMatches, session: Option<&IndexMap<String, Table>>) {
    // matches stored before their origin was, that are a copy of the session's own
    let copied = |name: &str, t: &Table| session.and_then(|r| r.get(name)).is_some_and(|s| s.columns == t.columns && s.rows == t.rows);
    let own: Vec<(&str, &Table)> = m.searched_here().into_iter().filter(|(n, t)| !copied(n, t)).collect();
    if own.is_empty() {
        return;
    }
    let names: HashSet<&str> = own.iter().map(|(n, _)| *n).collect();
    let q = &m.query_table;
    let queries = match q.col("name") {
        Some(c) => Table {
            columns: q.columns.clone(),
            rows: q.rows.iter().filter(|r| r.get(c).and_then(Value::as_str).is_some_and(|n| names.contains(n))).cloned().collect(),
        },
        None => q.clone(),
    };
    if !queries.is_empty() {
        items.push((format!("{tool}/searched_here/queries.csv"), Source::Table(queries)));
    }
    for (name, t) in own {
        if !t.is_empty() {
            items.push((format!("{tool}/searched_here/raw_data_matches/{}.csv", safe_name(name)), Source::Tables(vec![t])));
        }
    }
    library_items(items, &format!("{tool}/searched_here"), m.library.iter().filter(|(n, _)| names.contains(n.as_str())));
}

/// Library entries in `folder`: per query, its molecules (library_molecules/) and
/// their spectra (library_spectra/).
fn library_items<'a>(items: &mut Vec<(String, Source<'a>)>, folder: &str, library: impl IntoIterator<Item = (&'a String, &'a Group)>) {
    for (name, g) in library {
        if !g.overview.is_empty() {
            items.push((format!("{folder}/library_molecules/{}.csv", safe_name(name)), Source::Tables(vec![&g.overview])));
        }
        let spectra: Vec<&Table> = g.spectra.values().filter(|t| !t.is_empty()).collect();
        if !spectra.is_empty() {
            items.push((format!("{folder}/library_spectra/{}.csv", safe_name(name)), Source::Tables(spectra)));
        }
    }
}

/// The session's last GeoMASST map (geomasst_view.json names it).
fn geo_map(dir: &Path) -> Option<PathBuf> {
    let view: Option<Value> = std::fs::read(dir.join(workflows::GEO_VIEW)).ok().and_then(|b| serde_json::from_slice(&b).ok());
    let file = view
        .as_ref()
        .and_then(|v| v["file"].as_str())
        .filter(|f| !f.is_empty() && !f.contains(['/', '\\']) && !f.starts_with('.'))
        .unwrap_or("geomasst.html");
    let path = dir.join(file);
    path.is_file().then_some(path)
}

/// A GeoMASST map that draws its base map when opened from a file: the map
/// loads its layers from the app, which a page opened from a file cannot reach,
/// but it draws a base map it carries (as the Python package's pages do).
fn map_with_base(page: &str, basemap: &str) -> String {
    if page.contains("id=\"baseMapData\"") {
        return page.to_string();
    }
    // before the page's data and script: they read it when they run
    let Some(at) = page.find("<script type=\"application/json\" id=\"").or_else(|| page.rfind("<script>")) else {
        return page.to_string();
    };
    let block = format!("<script type=\"application/json\" id=\"baseMapData\">{}</script>\n", basemap.replace("</", "<\\/"));
    format!("{}{block}{}", &page[..at], &page[at..])
}

/// The regular files of a folder, by name.
fn files_in(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .map(|rd| {
            rd.filter_map(|e| e.ok())
                .filter(|e| e.file_type().is_ok_and(|t| t.is_file()))
                .filter_map(|e| e.file_name().into_string().ok())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    names
}

fn modified(p: &Path) -> SystemTime {
    std::fs::metadata(p).and_then(|m| m.modified()).unwrap_or_else(|_| SystemTime::now())
}

/// Tables as one CSV table: every column any of them has, in order of
/// appearance, empty where a table lacks it.
pub(crate) fn write_tables(w: &mut dyn Write, tables: &[&Table]) -> io::Result<()> {
    let mut columns: Vec<&str> = Vec::new();
    for t in tables {
        for c in &t.columns {
            if !columns.contains(&c.as_str()) {
                columns.push(c);
            }
        }
    }
    let mut out = csv::WriterBuilder::new().flexible(true).from_writer(w);
    out.write_record(&columns)?;
    for t in tables {
        let at: Vec<Option<usize>> = columns.iter().map(|c| t.col(c)).collect();
        for r in &t.rows {
            out.write_record(at.iter().map(|i| match i.and_then(|i| r.get(i)) {
                None | Some(Value::Null) => String::new(),
                Some(v) => value_to_string(v),
            }))?;
        }
    }
    out.flush()
}

/// 2026-12-06 14:03 (UTC).
fn stamp(t: SystemTime) -> String {
    let secs = t.duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let s = secs % 86_400;
    format!("{} {:02}:{:02}", crate::iso_date(t), s / 3600, (s % 3600) / 60)
}

/// What is where, for the folders the archive has.
fn readme(facts: &Facts, data: &SessionData, items: &[(String, Source)], now: SystemTime) -> String {
    let has = |prefix: &str| items.iter().any(|(p, _)| p.starts_with(prefix));
    let mut s = String::from("StructureMASST results\n======================\n\n");
    s += &format!("Session  {}\nSaved    {} UTC\nReDU sample information as of {}\n\n", facts.sid, stamp(now), facts.redu_date);
    s += "Tables are CSV (comma-separated) or TSV (tab-separated) files in UTF-8.\n";
    s += "Pages (.html) open in a web browser.\n";
    if has("structuremasst/") {
        s += "\nstructuremasst/\n";
        if has("structuremasst/queries.csv") {
            s += "  queries.csv          what was searched\n";
        }
        if has("structuremasst/library_molecules/") {
            s += "  library_molecules/   per query: the spectral libraries' molecules that match it\n";
        }
        if has("structuremasst/library_spectra/") {
            s += "  library_spectra/     per query: the library spectra of those molecules\n";
        }
        if has("structuremasst/raw_data_matches/") {
            let mode = data.raw_mode.as_deref().map(|m| format!(" ({m})")).unwrap_or_default();
            s += &format!("  raw_data_matches/    per query: its matches in public raw data{mode}, with the\n");
            s += "                       samples' ReDU information (a query without matches has no file)\n";
        }
    }
    if has("domainmasst/") {
        s += "\ndomainmasst/\n";
        s += "  <query>_<tree>.html          the DomainMASST trees\n";
        s += "  <query>_<tree>.json          the same trees as data: each node with its samples and matches\n";
        s += "  <query>_counts_<tree>.tsv    matches per node of a tree\n";
        s += "  <query>_matches.tsv          the matches the trees were drawn from\n";
        if has("domainmasst/searched_here/") {
            s += "  searched_here/               the same for molecules searched on the DomainMASST page,\n";
            s += "                               and their library entries (library_molecules/,\n";
            s += "                               library_spectra/, as in structuremasst/)\n";
        }
    }
    if has("lifemasst/") {
        s += "\nlifemasst/\n";
        for (path, _) in items {
            let Some(name) = path.strip_prefix("lifemasst/").filter(|n| !n.contains('/')) else { continue };
            let what = match LIFE_TABLES.iter().find(|(t, _)| *t == name) {
                Some((_, what)) => *what,
                None if name == "tree_heatmap.html" => "the tree viewer",
                None => "a map of the regions where the plants grow that have the molecule (MASST, Wikidata)",
            };
            s += &format!("  {name:<28} {what}\n");
        }
    }
    for (tool, page) in [("lifemasst", "LifeMASST"), ("geomasst", "GeoMASST")] {
        if tool == "geomasst" && has("geomasst/") {
            s += "\ngeomasst/\n";
            if has("geomasst/geomasst_map.html") {
                s += "  geomasst_map.html            the map. Opened from here it has its base map but not\n";
                s += "                               the layers it loads from the app (ocean depth, ice, reefs,\n";
                s += "                               state borders, place names, land cover at 10 m)\n";
            }
        }
        if has(&format!("{tool}/searched_here/")) {
            s += &format!("  searched_here/               molecules searched on the {page} page (the others are\n");
            s += "                               in structuremasst/): queries.csv, their library entries\n";
            s += "                               (library_molecules/, library_spectra/) and their matches\n";
            s += "                               in raw_data_matches/\n";
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::session::Group;
    use flate2::read::DeflateDecoder;
    use indexmap::IndexMap;
    use serde_json::json;
    use std::io::Read;

    /// The entries of a ZIP file, read back through its central directory, with
    /// their checksums and sizes checked.
    fn unzip(z: &[u8]) -> Vec<(String, String)> {
        let u16_at = |i: usize| u16::from_le_bytes([z[i], z[i + 1]]) as usize;
        let u32_at = |i: usize| u32::from_le_bytes([z[i], z[i + 1], z[i + 2], z[i + 3]]) as usize;
        let end = z.len() - 22;
        assert_eq!(u32_at(end), 0x0605_4b50, "end of central directory");
        let (n, mut at) = (u16_at(end + 10), u32_at(end + 16));
        assert_eq!(at + u32_at(end + 12), end, "the directory ends where its end record starts");
        let mut out = Vec::new();
        for _ in 0..n {
            assert_eq!(u32_at(at), 0x0201_4b50);
            let (crc, packed, len, name_len, local) = (u32_at(at + 16), u32_at(at + 20), u32_at(at + 24), u16_at(at + 28), u32_at(at + 42));
            let name = String::from_utf8(z[at + 46..at + 46 + name_len].to_vec()).unwrap();
            assert_eq!(u32_at(local), 0x0403_4b50);
            assert_eq!(&z[local + 4..local + 30], &z[at + 6..at + 32], "local header and directory agree");
            let start = local + 30 + u16_at(local + 26) + u16_at(local + 28);
            let mut data = Vec::new();
            DeflateDecoder::new(&z[start..start + packed]).read_to_end(&mut data).unwrap();
            assert_eq!(data.len(), len);
            assert_eq!(crc32fast::hash(&data) as usize, crc);
            out.push((name, String::from_utf8(data).unwrap()));
            at += 46 + name_len + u16_at(at + 30) + u16_at(at + 32);
        }
        out
    }

    #[test]
    fn a_zip_file_reads_back_entry_by_entry() {
        let t = Table {
            columns: vec!["name".into(), "score".into(), "note".into()],
            rows: vec![vec![json!("caffeine"), json!(0.9), Value::Null], vec![json!("β, \"quoted\""), json!(1), json!(true)]],
        };
        let mut z = Zip::new();
        z.add("a/table.csv", SystemTime::now(), |w| write_tables(w, &[&t])).unwrap();
        // names that differ in case only would overwrite each other when unpacked
        assert_eq!(z.add("a/Table.csv", SystemTime::now(), |w| w.write_all(b"x")).unwrap(), "a/Table_2.csv");
        assert_eq!(z.add("a.b/c", SystemTime::UNIX_EPOCH, |_| Ok(())).unwrap(), "a.b/c");
        assert_eq!(z.add("a.b/c", SystemTime::UNIX_EPOCH, |_| Ok(())).unwrap(), "a.b/c_2");
        let entries = unzip(&z.finish().unwrap());
        let names: Vec<&str> = entries.iter().map(|e| e.0.as_str()).collect();
        assert_eq!(names, ["a/table.csv", "a/Table_2.csv", "a.b/c", "a.b/c_2"]);
        assert_eq!(entries[0].1, "name,score,note\ncaffeine,0.9,\n\"β, \"\"quoted\"\"\",1,True\n");
        assert_eq!(entries[2].1, "");
    }

    #[test]
    fn zip_times_are_dos_times() {
        // 2026-12-06 14:03:10 UTC
        let t = SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(1_796_565_790);
        let (time, date) = dos_time(t);
        assert_eq!((time >> 11, (time >> 5) & 63, (time & 31) * 2), (14, 3, 10));
        assert_eq!(((date >> 9) + 1980, (date >> 5) & 15, date & 31), (2026, 12, 6));
        assert_eq!(dos_time(SystemTime::UNIX_EPOCH), (0, (1 << 5) | 1), "before 1980: 1980-01-01");
    }

    #[test]
    fn a_session_archive_has_every_tool_s_results_and_none_of_its_own_files() {
        let dir = std::env::temp_dir().join(format!("sm_archive_{}", crate::session::new_sid()));
        std::fs::create_dir_all(dir.join("lifemasst")).unwrap();
        std::fs::create_dir_all(dir.join(workflows::DOMAIN_DIR)).unwrap();
        let page = "<html><body><div></div>\n<script type=\"application/json\" id=\"ctxData\">{}</script>\n<script>draw()</script></body></html>";
        for (f, body) in [
            ("state.json.zst", "x"),
            ("topic_masst__caffeine_food.html", "<html>food</html>"),
            ("topic_masst__caffeine_food.json", "{}"),
            ("topic_masst__caffeine_counts_food.tsv", "a\tb\n"),
            ("topicMasst_input_caffeine.tsv", "USI\n"),
            ("domainmasst/topic_masst__nicotine_microbe.html", "<html>microbe</html>"),
            ("domainmasst/topicMasst_input_nicotine.tsv", "USI\n"),
            ("domainmasst/search.json.zst", "x"),
            ("lifemasst/tree_heatmap.html", "<html>tree</html>"),
            ("lifemasst/merged_metadata.tsv", "x\n"),
            ("lifemasst/tree_strictness.json", "{}"),
            ("lifemasst/structuremasst_input.tsv", "q\n"),
            ("geomasst.html", page),
        ] {
            std::fs::write(dir.join(f), body).unwrap();
        }
        let basemap = dir.join("basemap.json");
        std::fs::write(&basemap, r#"{"grid":[32,16],"coarse":{"land":"M0,0Z"}}"#).unwrap();
        let usis = |n: usize| Table { columns: vec!["USI".into()], rows: (0..n).map(|i| vec![json!(format!("mzspec:{i}"))]).collect() };
        // GeoMASST mapped a StructureMASST result and a molecule searched there
        let geo = StoredMatches {
            key: String::new(),
            query_table: Table { columns: vec!["name".into(), "query".into()], rows: vec![vec![json!("caffeine"), json!("C")], vec![json!("nicotine"), json!("N")]] },
            results: IndexMap::from([("caffeine".to_string(), usis(3)), ("nicotine".to_string(), usis(2))]),
            origins: IndexMap::from([("caffeine".to_string(), "structuremasst:caffeine".to_string()), ("nicotine".to_string(), "abc:nicotine".to_string())]),
            from_session: Vec::new(),
            // the library entries of the molecule searched there
            library: IndexMap::from([("nicotine".to_string(), Group { overview: usis(1), spectra: IndexMap::from([("SNIC".to_string(), usis(2))]), ..Default::default() })]),
        };
        workflows::write_matches(&dir.join(workflows::GEO_MATCHES), &geo).unwrap();
        // LifeMASST's input from before origins were stored: a copy of the session's
        let old = StoredMatches {
            key: String::new(),
            query_table: Table { columns: vec!["name".into()], rows: vec![vec![json!("caffeine")]] },
            results: IndexMap::from([("caffeine".to_string(), usis(3))]),
            origins: IndexMap::new(),
            from_session: Vec::new(),
            library: IndexMap::new(),
        };
        workflows::write_matches(&dir.join("lifemasst").join(workflows::MATCHES), &old).unwrap();
        // DomainMASST's library entries of the molecule searched there
        let domain_library = IndexMap::from([("nicotine".to_string(), Group { overview: usis(1), spectra: IndexMap::from([("SNIC".to_string(), usis(1))]), ..Default::default() })]);
        crate::store::write_json(&dir.join(workflows::DOMAIN_DIR).join(workflows::LIBRARY), &domain_library).unwrap();
        let data = SessionData {
            query_table: Some(Table { columns: vec!["name".into()], rows: vec![vec![json!("caffeine")]] }),
            groups: IndexMap::from([("caffeine".to_string(), Group { overview: usis(1), spectra: IndexMap::from([("RYYV".to_string(), usis(2)), ("XXXX".to_string(), usis(1))]), ..Default::default() })]),
            raw_results: Some(IndexMap::from([("caffeine".to_string(), usis(3)), ("water".to_string(), Table::default())])),
            raw_mode: Some("FASSTrecords".into()),
            ..Default::default()
        };
        let facts = Facts { sid: "abc", redu_date: "2026-11-26", basemap: &basemap };
        let entries = unzip(&session_archive(&dir, &data, &facts).unwrap().unwrap());
        let names: Vec<&str> = entries.iter().map(|e| e.0.as_str()).collect();
        assert_eq!(
            names,
            [
                "README.txt",
                "structuremasst/queries.csv",
                "structuremasst/library_molecules/caffeine.csv",
                "structuremasst/library_spectra/caffeine.csv",
                "structuremasst/raw_data_matches/caffeine.csv",
                "domainmasst/caffeine_counts_food.tsv",
                "domainmasst/caffeine_food.html",
                "domainmasst/caffeine_food.json",
                "domainmasst/searched_here/nicotine_microbe.html",
                "domainmasst/searched_here/library_molecules/nicotine.csv",
                "domainmasst/searched_here/library_spectra/nicotine.csv",
                "lifemasst/merged_metadata.tsv",
                "lifemasst/tree_heatmap.html",
                "geomasst/geomasst_map.html",
                "geomasst/searched_here/queries.csv",
                "geomasst/searched_here/raw_data_matches/nicotine.csv",
                "geomasst/searched_here/library_molecules/nicotine.csv",
                "geomasst/searched_here/library_spectra/nicotine.csv",
            ]
        );
        let get = |n: &str| entries.iter().find(|e| e.0 == n).unwrap().1.clone();
        assert_eq!(get("structuremasst/library_spectra/caffeine.csv").lines().count(), 4, "both molecules' spectra, under one header");
        assert_eq!(get("geomasst/searched_here/queries.csv"), "name,query\nnicotine,N\n");
        let map = get("geomasst/geomasst_map.html");
        assert!(map.find("id=\"baseMapData\"").unwrap() < map.find("id=\"ctxData\"").unwrap(), "the base map before the page's data and script");
        let readme = get("README.txt");
        assert!(readme.contains("Session  abc") && readme.contains("(FASSTrecords)") && readme.contains("the tree viewer"), "{readme}");
        assert!(readme.contains("molecules searched on the GeoMASST page") && !readme.contains("LifeMASST page"), "{readme}");
        assert!(readme.contains("their library entries (library_molecules/,"), "{readme}");
        assert_eq!(get("geomasst/searched_here/library_spectra/nicotine.csv").lines().count(), 3);
        assert!(readme.contains("molecules searched on the DomainMASST page"), "{readme}");

        // a session without results has nothing to download
        let empty = std::env::temp_dir().join(format!("sm_archive_{}", crate::session::new_sid()));
        std::fs::create_dir_all(&empty).unwrap();
        assert!(session_archive(&empty, &SessionData::default(), &facts).unwrap().is_none());
        let _ = std::fs::remove_dir_all(&dir);
        let _ = std::fs::remove_dir_all(&empty);
    }
}
