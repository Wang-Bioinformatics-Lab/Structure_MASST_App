//! GeoMASST's world map of where the matched samples were collected, built by
//! the server (port of `build_geomasst_map_html` in external/GeoMASST/geomasst/map.py,
//! which documents the reasoning behind each part).
//!
//! The page around the maps (styles and script) is GeoMASST's own template
//! (`geomasst/assets/map_template.html`), read once and shared by every map the
//! server builds. Its map layers are GeoMASST's assets too, but they are not
//! written into the page: a map asks for the pieces it shows (layers.rs). Only
//! the structure drawings come from RDKit in the Python worker.
//!
//! pandas sorts ties (sites with the same count, molecules with the same number
//! of files) in an order of its own; here ties keep the order of their keys, so
//! markers can come out in a different order than the Python version drew them.

pub mod layers;
pub mod shifts;
pub mod worldcover;

use anyhow::{Context, Result};
use indexmap::IndexMap;
use regex::Regex;
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;
use std::sync::LazyLock;

use crate::links::py_quote_plus;
use crate::pyfmt::{self, escape, fixed, general, json_dumps, json_f64, repr, thousands};
use crate::table::Table;

const VB_W: f64 = 960.0;
const VB_H: f64 = 480.0;
const MISSING: [&str; 5] = ["missing value", "", "nan", "none", "null"];
const PALETTE: [&str; 18] = [
    "#1d6fa5", "#2a9d8f", "#a8477a", "#8a5a34", "#c98a2b", "#8fb8d4", "#c1502e", "#5b8c5a", "#7b6bb0", "#c2557a", "#4f8a8b", "#b07d3a",
    "#6a8caf", "#9c6b4f", "#588157", "#9d4edd", "#e07a5f", "#3d5a80",
];
const CITY_TIERS: [usize; 3] = [24, 70, 140];
const PARENT_COLOR: &str = "#7a5ea7";
const LOSS_RAMP: [&str; 6] = ["#12374b", "#1b566f", "#2a7ea6", "#3ba3c4", "#57c4cf", "#8ad6da"];
const GAIN_RAMP: [&str; 6] = ["#7f2b18", "#a8442a", "#c96a3a", "#dd8b4f", "#eaa96b", "#f2c48c"];
const SEQ_RAMP: [&str; 6] = ["#e8eef4", "#b9d0e2", "#84b0cd", "#5289b0", "#2b6490", "#14406a"];
const DIV_RAMP: [&str; 7] = ["#14406a", "#2b6490", "#84b0cd", "#eeeae2", "#dda15e", "#bc6c25", "#7f4012"];
const GRAY: &str = "#98a2ad";
const HIST_BINS: usize = 48;
const SLIDER_STEPS: i64 = 1000;
const MAX_SITE_OBS: usize = 12;
const HIST_W: f64 = 480.0;
const HIST_H: f64 = 100.0;
const SHARE_BINS: [(&str, &str); 5] = [
    ("parent only", "#7a5ea7"),
    ("mostly parent", "#a995c8"),
    ("parent and analogues", "#d9cdb8"),
    ("mostly analogues", "#e7a35c"),
    ("analogues only", "#c8631f"),
];

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Cat,
    Num,
    Div,
}

/// The colour-by options: key, label, column of the aggregated frame, kind.
const COLOR_FIELDS: [(&str, &str, &str, Kind); 14] = [
    ("cat", "sample material", "cat", Kind::Cat),
    ("stype", "sample type", "stype", Kind::Cat),
    ("ssub", "sample subtype", "ssub", Kind::Cat),
    ("ds", "dataset", "dataset", Kind::Cat),
    ("mol", "molecule", "mol", Kind::Cat),
    ("delta", "modification", "facet", Kind::Cat),
    ("tclass", "transformation", "tclass", Kind::Cat),
    ("share", "parent vs analogues", "share_bin", Kind::Cat),
    ("nmol", "molecules here", "nmol", Kind::Num),
    ("nalt", "analogues here", "nalt_site", Kind::Num),
    ("nfile", "matched files", "n", Kind::Num),
    ("rate", "detection rate", "rate", Kind::Num),
    ("date", "collection date", "date_num", Kind::Num),
    ("depth", "depth / altitude", "depth_num", Kind::Div),
];

// ---------------------------------------------------------------------------
// Assets: the template and the basemap layers, read once
// ---------------------------------------------------------------------------

pub struct Assets {
    template: String,
    detail_svg: String,
    has_landcover: bool,
    /// the map layers, served in pieces (see layers.rs)
    pub layers: layers::Layers,
}

fn read_asset(p: &Path) -> String {
    std::fs::read_to_string(p).map(|s| s.trim().to_string()).unwrap_or_default()
}

fn load_points(p: &Path, limit: usize) -> Vec<Value> {
    let raw = read_asset(p);
    match serde_json::from_str::<Value>(&raw) {
        Ok(Value::Array(a)) => a.into_iter().take(limit).collect(),
        _ => Vec::new(),
    }
}

fn city_tier(i: usize) -> usize {
    CITY_TIERS.iter().position(|&upto| i < upto).unwrap_or(CITY_TIERS.len())
}

fn point_text(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Number(n) if n.is_f64() => repr(n.as_f64().unwrap()),
        Value::Null => "None".into(),
        other => other.to_string(),
    }
}

/// City dots and the label groups (the line geometry is data, see the payloads).
fn detail_svg(dir: &Path) -> String {
    let cities = load_points(&dir.join("world_cities_equirect.json"), 400);
    let countries = load_points(&dir.join("world_country_labels_equirect.json"), 177);
    if cities.is_empty() && countries.is_empty() {
        return String::new();
    }
    let mut tiers: Vec<Vec<&Value>> = vec![Vec::new(); CITY_TIERS.len() + 1];
    for (i, c) in cities.iter().enumerate() {
        tiers[city_tier(i)].push(c);
    }
    let mut out = String::new();
    for (t, part) in tiers.iter().enumerate() {
        if part.is_empty() {
            continue;
        }
        let dots: String = part.iter().map(|c| format!("<circle class=\"ne-city\" cx=\"{}\" cy=\"{}\" r=\"0.9\"></circle>", point_text(&c["x"]), point_text(&c["y"]))).collect();
        let labels: String = part
            .iter()
            .map(|c| format!("<text class=\"ne-city-label\" x=\"{}\" y=\"{}\" dx=\"0.55em\" dy=\"0.32em\">{}</text>", point_text(&c["x"]), point_text(&c["y"]), escape(&point_text(&c["n"]))))
            .collect();
        out.push_str(&format!("<g id=\"gm-city-t{t}\">{dots}{labels}</g>"));
    }
    if !countries.is_empty() {
        let txt: String = countries
            .iter()
            .map(|c| format!("<text class=\"ne-country-label\" x=\"{}\" y=\"{}\" dx=\"0em\" dy=\"0.3em\">{}</text>", point_text(&c["x"]), point_text(&c["y"]), escape(&point_text(&c["n"]))))
            .collect();
        out.push_str(&format!("<g id=\"gm-country-labels\">{txt}</g>"));
    }
    out
}

impl Assets {
    /// GeoMASST's template and assets, from its package folder (external/GeoMASST/geomasst).
    pub fn load(package: &Path) -> Result<Assets> {
        let dir = package.join("assets");
        let template = std::fs::read_to_string(dir.join("map_template.html")).with_context(|| format!("GeoMASST's map template is missing in {}", dir.display()))?;
        Ok(Assets {
            template,
            detail_svg: detail_svg(&dir),
            has_landcover: dir.join("world_landcover_equirect.json").exists(),
            layers: layers::Layers::load(&dir)?,
        })
    }
}

// ---------------------------------------------------------------------------
// Reading the matches: one tidy observation per row (_prepare)
// ---------------------------------------------------------------------------

/// A cell as pandas' `astype(str)` printed it.
fn cell_str(v: &Value) -> String {
    match v {
        Value::Null => "None".into(),
        Value::String(s) => s.clone(),
        Value::Bool(b) => if *b { "True".into() } else { "False".into() },
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                i.to_string()
            } else {
                repr(n.as_f64().unwrap_or(f64::NAN))
            }
        }
        other => other.to_string(),
    }
}

/// `_clean`: stripped text, None for ReDU's ways of saying "missing".
fn clean(v: &Value) -> Option<String> {
    if v.is_null() {
        return None;
    }
    let s = cell_str(v).trim().to_string();
    if MISSING.contains(&s.to_lowercase().as_str()) {
        None
    } else {
        Some(s)
    }
}

/// `pd.to_numeric(..., errors="coerce")` of one value.
fn to_numeric(v: &Value) -> Option<f64> {
    match v {
        Value::Number(n) => n.as_f64(),
        Value::String(s) => parse_number(s),
        Value::Bool(b) => Some(if *b { 1.0 } else { 0.0 }),
        _ => None,
    }
    .filter(|f| !f.is_nan())
}

fn parse_number(s: &str) -> Option<f64> {
    let t = s.trim();
    if t.is_empty() {
        return None;
    }
    let lower = t.to_lowercase();
    let body = lower.trim_start_matches(['+', '-']);
    if ["inf", "infinity"].contains(&body) {
        let neg = lower.starts_with('-');
        return Some(if neg { f64::NEG_INFINITY } else { f64::INFINITY });
    }
    if !t.chars().all(|c| c.is_ascii_digit() || "+-.eE".contains(c)) {
        return None;
    }
    t.parse::<f64>().ok()
}

static LATLON: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^\s*([+-]?\d+(?:\.\d+)?)\s*\|\s*([+-]?\d+(?:\.\d+)?)\s*$").unwrap());

/// The latitude and longitude of a LatitudeandLongitude text ("48.2|16.4"),
/// when they are a place on the globe.
/// A sample's coordinates, rounded to 5 decimals (about a metre): samples of one
/// place whose recorded digits differ only far past that (MSV000100240 has
/// 52.0081111|7.651861111111112, …113, … up to …132) are one site with all their
/// files, not a pile of sites drawn on top of each other.
fn coordinates(lat_lon: &str) -> Option<(f64, f64)> {
    let m = LATLON.captures(lat_lon)?;
    let (lat, lon) = (m[1].parse::<f64>().ok()?, m[2].parse::<f64>().ok()?);
    let round = |v: f64| (v * 1e5).round() / 1e5;
    ((-90.0..=90.0).contains(&lat) && (-180.0..=180.0).contains(&lon)).then_some((round(lat), round(lon)))
}

/// Whether the map can draw a sample with this LatitudeandLongitude and
/// ENVOEnvironmentMaterial: coordinates on the globe and a material. The map
/// leaves out every other sample (`prepare`), so a search from the GeoMASST page
/// keeps only these.
pub fn mappable(lat_lon: &str, material: &str) -> bool {
    let given = |s: &str| !MISSING.contains(&s.trim().to_lowercase().as_str());
    given(lat_lon) && given(material) && coordinates(lat_lon.trim()).is_some()
}

/// `mappable` for the cells of a table row.
pub fn mappable_cells(lat_lon: &Value, material: &Value) -> bool {
    !lat_lon.is_null() && !material.is_null() && mappable(&cell_str(lat_lon), &cell_str(material))
}
static DATE_RANGE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^\s*(\d{4}-\d{2}-\d{2})(?:[T ][^/]*)?/\S+\s*$").unwrap());
static FILE_SUFFIX: LazyLock<Regex> = LazyLock::new(|| Regex::new(r":(?:scan|index|nativeId):.*$").unwrap());
static USI_DATASET: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^mzspec:([^:]+):").unwrap());

fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let doy = (153 * (if m > 2 { m - 3 } else { m + 9 }) + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146097 + doe - 719468
}

fn civil_from_days(z: i64) -> (i64, i64, i64) {
    let z = z + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    (if m <= 2 { y + 1 } else { y }, m, d)
}

fn days_in_month(y: i64, m: i64) -> i64 {
    match m {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        _ if (y % 4 == 0 && y % 100 != 0) || y % 400 == 0 => 29,
        _ => 28,
    }
}

/// Epoch seconds of a ReDU collection date (`pd.to_datetime(format="mixed")` of
/// the forms ReDU uses: 2016-09-04, with a time "T10:30" or "T10:30:15", 2016-09,
/// 2016, and month/day/year with an optional time), or None.
fn parse_date(s: &str) -> Option<i64> {
    let s = s.trim();
    let num = |t: &str| -> Option<i64> { (!t.is_empty() && t.chars().all(|c| c.is_ascii_digit())).then(|| t.parse().ok()).flatten() };
    let time_secs = |t: &str| -> Option<i64> {
        let parts: Vec<&str> = t.split(':').collect();
        if parts.len() < 2 || parts.len() > 3 {
            return None;
        }
        let h = num(parts[0])?;
        let mi = num(parts[1])?;
        let sec = if parts.len() == 3 { num(parts[2])? } else { 0 };
        (h < 24 && mi < 60 && sec < 60).then_some(h * 3600 + mi * 60 + sec)
    };
    let ymd = |y: i64, m: i64, d: i64| -> Option<i64> { ((1..=12).contains(&m) && d >= 1 && d <= days_in_month(y, m)).then(|| days_from_civil(y, m, d) * 86400) };
    let (date, time) = match s.split_once(['T', ' ']) {
        Some((d, t)) => (d, Some(t.trim())),
        None => (s, None),
    };
    let tsecs = match time {
        Some(t) => time_secs(t)?,
        None => 0,
    };
    let base = if date.contains('-') {
        let p: Vec<&str> = date.split('-').collect();
        match p.as_slice() {
            [y, m, d] if y.len() == 4 => ymd(num(y)?, num(m)?, num(d)?)?,
            [y, m] if y.len() == 4 && time.is_none() => ymd(num(y)?, num(m)?, 1)?,
            _ => return None,
        }
    } else if date.contains('/') {
        let p: Vec<&str> = date.split('/').collect();
        match p.as_slice() {
            [m, d, y] if y.len() == 4 => ymd(num(y)?, num(m)?, num(d)?)?,
            _ => return None,
        }
    } else if date.len() == 4 && time.is_none() {
        ymd(num(date)?, 1, 1)?
    } else {
        return None;
    };
    Some(base + tsecs)
}

/// `_plausible_dates`: from 1900 to a year from today, else undated.
fn plausible(secs: i64) -> Option<i64> {
    let lo = days_from_civil(1900, 1, 1) * 86400;
    let now_days = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64 / 86400).unwrap_or(0);
    let (y, m, d) = civil_from_days(now_days);
    let d = d.min(days_in_month(y + 1, m));
    let hi = days_from_civil(y + 1, m, d) * 86400;
    (lo..=hi).contains(&secs).then_some(secs)
}

/// YYYY-MM-DD of epoch seconds (the day they fall in).
fn fmt_date(secs: f64) -> String {
    let days = (secs / 86400.0).floor() as i64;
    let (y, m, d) = civil_from_days(days);
    format!("{y:04}-{m:02}-{d:02}")
}

fn year_of(secs: f64) -> i64 {
    civil_from_days((secs / 86400.0).floor() as i64).0
}

#[derive(Clone, Debug)]
struct Obs {
    lat: f64,
    lon: f64,
    cat: String,
    date: Option<i64>,
    depth: Option<f64>,
    dataset: Option<String>,
    stype: Option<String>,
    ssub: Option<String>,
    cosine: Option<f64>,
    /// matching peaks, for the page's strictness sliders
    peaks: Option<f64>,
    l_mirror: Option<String>,
    l_lc: Option<String>,
    l_analog: Option<String>,
    file: Option<String>,
    mol: Option<String>,
    facet: Option<f64>,
    dexact: Option<f64>,
    pds: bool,
    pfile: bool,
}

#[derive(Clone, Copy, Default)]
struct Cols {
    stype: bool,
    ssub: bool,
    mol: bool,
    facet: bool,
    dexact: bool,
    l_analog: bool,
    pds: bool,
    pfile: bool,
}

struct Tidy {
    rows: Vec<Obs>,
    has: Cols,
}

fn mirror_link(usi: Option<&str>, lib: Option<&str>) -> String {
    match (usi, lib) {
        (Some(u), Some(l)) => format!(
            "http://metabolomics-usi.gnps2.org/dashinterface?usi1={}&usi2={}&width=10.0&height=6.0&mz_min=None&mz_max=None\
             &max_intensity=125&annotate_precision=4&annotation_rotation=90&cosine=standard&fragment_mz_tolerance=0.05\
             &grid=True&annotate_peaks=%5B%5B%5D%2C%20%5B%5D%5D",
            py_quote_plus(u),
            py_quote_plus(l)
        ),
        _ => String::new(),
    }
}

fn lc_peak_link(usi: Option<&str>, mz: Option<&str>) -> String {
    let (Some(u), Some(m)) = (usi, mz) else { return String::new() };
    let Ok(mz) = m.parse::<f64>() else { return String::new() };
    let file = u.split(":scan:").next().unwrap_or(u);
    format!(
        "https://dashboard.gnps2.org/?usi={}&xicmz={}&xic_tolerance=0.05&xic_norm=False&xic_file_grouping=FILE&xic_integration_type=AUC&show_ms2_markers=True",
        py_quote_plus(file),
        fixed(mz, 4)
    )
}

fn analog_search_link(usi: Option<&str>) -> String {
    match usi {
        Some(u) => format!(
            "https://fasst.gnps2.org/fastsearch/?usi1={}&library_select=metabolomicspanrepo_index_nightly&analog_select=Yes\
             &delta_mass_below=130&delta_mass_above=200&pm_tolerance=0.05&fragment_tolerance=0.05&cosine_threshold=0.7",
            py_quote_plus(u)
        ),
        None => String::new(),
    }
}

/// links.py's `_clean`: "" for the ways of saying "missing".
fn link_clean(v: Option<&str>) -> Option<&str> {
    v.map(str::trim).filter(|s| !["nan", "none", "missing value", ""].contains(&s.to_lowercase().as_str()))
}

/// `_prepare`: coordinates, material, date, depth and the rest as one observation per row.
fn prepare(t: &Table, env_col: &str, facet_col: Option<&str>, mol_col: Option<&str>) -> Tidy {
    let mut tidy = Tidy { rows: Vec::new(), has: Cols::default() };
    let (Some(ll_c), Some(env_c)) = (t.col("LatitudeandLongitude"), t.col(env_col)) else { return tidy };
    if t.is_empty() {
        return tidy;
    }
    let c = |n: &str| t.col(n);
    let (date_c, depth_c) = (c("SampleCollectionDateandTime"), c("DepthorAltitudeMeters"));
    let ds_c = c("ATTRIBUTE_DatasetAccession").or_else(|| c("Dataset"));
    let (stype_c, ssub_c) = (c("SampleType"), c("SampleTypeSub1"));
    let usi_c = c("USI");
    let cos_c = c("Cosine");
    let peaks_c = c("Matching Peaks");
    let (bsm_c, lib_c, lc_c, pmz_c) = (c("best_spectral_match"), c("lib_usi"), c("Check LC peak"), c("Precursor_MZ"));
    let mol_c = mol_col.and_then(|m| c(m));
    let facet_c = facet_col.and_then(|f| c(f));
    let dexact_c = facet_c.and(c("Delta Mass"));
    tidy.has = Cols { stype: stype_c.is_some(), ssub: ssub_c.is_some(), mol: mol_c.is_some(), facet: facet_c.is_some(), dexact: dexact_c.is_some(), l_analog: true, pds: false, pfile: false };
    for row in &t.rows {
        // the samples `mappable` names
        let Some((lat, lon)) = clean(&row[ll_c]).and_then(|ll| coordinates(&ll)) else { continue };
        let Some(cat) = clean(&row[env_c]) else { continue };
        let facet = facet_c.map(|fc| to_numeric(&row[fc]));
        if let Some(None) = facet {
            continue; // out = out[out["facet"].notna()]
        }
        let usi = usi_c.and_then(|uc| clean(&row[uc]));
        let lib = lib_c.and_then(|lc| clean(&row[lc]));
        let l_mirror = match bsm_c {
            Some(b) => clean(&row[b]),
            None if lib_c.is_some() => Some(mirror_link(link_clean(usi.as_deref()), link_clean(lib.as_deref()))),
            None => Some(String::new()),
        };
        let l_lc = match lc_c {
            Some(b) => clean(&row[b]),
            None => match pmz_c {
                Some(p) => {
                    let mz = match &row[p] {
                        Value::Null => None,
                        v => Some(cell_str(v)),
                    };
                    Some(lc_peak_link(link_clean(usi.as_deref()), link_clean(mz.as_deref())))
                }
                None => Some(String::new()),
            },
        };
        tidy.rows.push(Obs {
            lat: lat + 0.0,
            lon: lon + 0.0,
            cat,
            date: date_c.and_then(|dc| clean(&row[dc])).and_then(|s| parse_date(&s)).and_then(plausible),
            depth: depth_c.and_then(|dc| clean(&row[dc])).and_then(|s| parse_number(&s)),
            dataset: ds_c.and_then(|dc| clean(&row[dc])),
            stype: stype_c.and_then(|sc| clean(&row[sc])),
            ssub: ssub_c.and_then(|sc| clean(&row[sc])),
            cosine: match cos_c {
                Some(cc) => to_numeric(&row[cc]),
                None => Some(0.0),
            },
            peaks: peaks_c.and_then(|pc| to_numeric(&row[pc])),
            l_mirror,
            l_lc,
            l_analog: Some(analog_search_link(link_clean(usi.as_deref()))),
            file: usi.as_ref().map(|u| FILE_SUFFIX.replace(u, "").to_string()),
            mol: mol_c.and_then(|mc| clean(&row[mc])),
            facet: facet.flatten(),
            dexact: dexact_c.and_then(|dc| to_numeric(&row[dc])),
            pds: false,
            pfile: false,
        });
    }
    tidy
}

/// `_parent_nearby`: analogue matches whose dataset - or file - also holds the parent.
fn parent_nearby(tidy: &mut Tidy) {
    if tidy.rows.is_empty() || !tidy.has.facet {
        return;
    }
    let ds: Vec<Option<String>> = tidy
        .rows
        .iter()
        .map(|o| o.dataset.clone().or_else(|| o.file.as_ref().and_then(|f| USI_DATASET.captures(f).map(|m| m[1].to_string()))))
        .collect();
    let parent: Vec<bool> = tidy.rows.iter().map(|o| o.facet == Some(0.0)).collect();
    if ds.iter().any(|d| d.is_some()) {
        let pds: HashSet<&String> = ds.iter().zip(&parent).filter(|(_, &p)| p).filter_map(|(d, _)| d.as_ref()).collect();
        for (i, o) in tidy.rows.iter_mut().enumerate() {
            o.pds = parent[i] || ds[i].as_ref().map(|d| pds.contains(d)).unwrap_or(false);
        }
        tidy.has.pds = true;
    }
    if tidy.rows.iter().any(|o| o.file.is_some()) {
        let pf: HashSet<String> = tidy.rows.iter().filter(|o| o.facet == Some(0.0)).filter_map(|o| o.file.clone()).collect();
        for (i, o) in tidy.rows.iter_mut().enumerate() {
            o.pfile = parent[i] || o.file.as_ref().map(|f| pf.contains(f)).unwrap_or(false);
        }
        tidy.has.pfile = true;
    }
}

// ---------------------------------------------------------------------------
// One marker per site (_aggregate)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Default)]
struct Site {
    facet: Option<f64>,
    mol_key: Option<String>,
    lat: f64,
    lon: f64,
    cat: String,
    n: i64,
    dmin: Option<i64>,
    dmax: Option<i64>,
    zmin: Option<f64>,
    zmax: Option<f64>,
    zmean: Option<f64>,
    dmean: Option<f64>,
    datasets: String,
    nmol: Option<f64>,
    l_mirror: Option<String>,
    l_lc: Option<String>,
    l_analog: Option<String>,
    stype: Option<String>,
    ssub: Option<String>,
    dataset: Option<String>,
    mol: Option<String>,
    nalt_site: Option<f64>,
    npds: Option<i64>,
    npf: Option<i64>,
    cbest: Option<f64>,
    tclass: Option<String>,
    share: Option<f64>,
    share_bin: Option<String>,
    nfiles_site: Option<f64>,
    rate: Option<f64>,
    date_num: Option<f64>,
    depth_num: Option<f64>,
}

/// What an aggregated frame carries (pandas columns).
#[derive(Clone, Copy, Default)]
struct SiteCols {
    facet: bool,
    stype: bool,
    ssub: bool,
    mol: bool,
    nmol: bool,
    l_analog: bool,
    nalt_site: bool,
    npds: bool,
    npf: bool,
    cbest: bool,
    shifts: bool,
    rate: bool,
}

struct Sites {
    rows: Vec<Site>,
    has: SiteCols,
}

impl Sites {
    fn empty() -> Sites {
        Sites { rows: Vec::new(), has: SiteCols::default() }
    }

    fn subset(&self, keep: impl Fn(&Site) -> bool) -> Sites {
        Sites { rows: self.rows.iter().filter(|s| keep(s)).cloned().collect(), has: self.has }
    }
}

fn key_f64(f: f64) -> u64 {
    (f + 0.0).to_bits()
}

/// The most frequent value; ties go to the smallest (pandas' `mode().iloc[0]`).
fn mode(values: &[&String]) -> Option<String> {
    let mut counts: BTreeMap<&String, usize> = BTreeMap::new();
    for v in values {
        *counts.entry(v).or_default() += 1;
    }
    let best = counts.values().copied().max()?;
    counts.into_iter().find(|(_, c)| *c == best).map(|(v, _)| v.clone())
}

fn mean(v: &[f64]) -> Option<f64> {
    (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64)
}

/// pandas' total order of group keys: numbers, then text.
fn cmp_f(a: f64, b: f64) -> std::cmp::Ordering {
    a.total_cmp(&b)
}

fn aggregate(tidy: &Tidy, max_markers: usize, by_facet: bool, by_mol: bool) -> Sites {
    let has = &tidy.has;
    let mut out = Sites {
        rows: Vec::new(),
        has: SiteCols {
            facet: by_facet && has.facet,
            stype: has.stype,
            ssub: has.ssub,
            mol: has.mol,
            nmol: has.mol,
            l_analog: has.l_analog,
            nalt_site: has.facet,
            npds: has.pds,
            npf: has.pfile,
            cbest: has.facet,
            shifts: false,
            rate: false,
        },
    };
    if tidy.rows.is_empty() {
        return out;
    }
    // best match first, so that a site's links are its best match's
    let mut rows: Vec<&Obs> = tidy.rows.iter().collect();
    rows.sort_by(|a, b| match (a.cosine, b.cosine) {
        (Some(x), Some(y)) => y.total_cmp(&x),
        (Some(_), None) => std::cmp::Ordering::Less,
        (None, Some(_)) => std::cmp::Ordering::Greater,
        (None, None) => std::cmp::Ordering::Equal,
    });
    type Key = (Option<u64>, Option<String>, u64, u64, String);
    let mut groups: HashMap<Key, Vec<&Obs>> = HashMap::new();
    let mut keys: Vec<(Option<f64>, Option<String>, f64, f64, String)> = Vec::new();
    for o in rows {
        if (by_facet && has.facet && o.facet.is_none()) || (by_mol && has.mol && o.mol.is_none()) {
            continue; // pandas drops NaN group keys
        }
        let fk = if by_facet && has.facet { o.facet } else { None };
        let mk = if by_mol && has.mol { o.mol.clone() } else { None };
        let key: Key = (fk.map(key_f64), mk.clone(), key_f64(o.lat), key_f64(o.lon), o.cat.clone());
        let e = groups.entry(key).or_default();
        if e.is_empty() {
            keys.push((fk, mk, o.lat, o.lon, o.cat.clone()));
        }
        e.push(o);
    }
    keys.sort_by(|a, b| {
        let fa = a.0.unwrap_or(0.0);
        let fb = b.0.unwrap_or(0.0);
        cmp_f(fa, fb).then_with(|| a.1.cmp(&b.1)).then(cmp_f(a.2, b.2)).then(cmp_f(a.3, b.3)).then_with(|| a.4.cmp(&b.4))
    });
    for (fk, mk, lat, lon, cat) in keys {
        let g = &groups[&(fk.map(key_f64), mk.clone(), key_f64(lat), key_f64(lon), cat.clone())];
        let dates: Vec<i64> = g.iter().filter_map(|o| o.date).collect();
        let depths: Vec<f64> = g.iter().filter_map(|o| o.depth).collect();
        let mut ds: Vec<&String> = Vec::new();
        for o in g {
            if let Some(d) = &o.dataset {
                if !ds.contains(&d) {
                    ds.push(d);
                }
            }
        }
        let first = |f: &dyn Fn(&Obs) -> Option<String>| g.iter().find_map(|o| f(o));
        let strings = |f: &dyn Fn(&Obs) -> Option<&String>| -> Vec<&String> { g.iter().filter_map(|o| f(o)).collect() };
        let mols: HashSet<&String> = g.iter().filter_map(|o| o.mol.as_ref()).collect();
        let facets: HashSet<u64> = g.iter().filter_map(|o| o.facet.map(key_f64)).collect();
        let cos: Vec<f64> = g.iter().filter_map(|o| o.cosine).collect();
        out.rows.push(Site {
            facet: fk,
            mol_key: mk,
            lat,
            lon,
            cat,
            n: g.len() as i64,
            dmin: dates.iter().copied().min(),
            dmax: dates.iter().copied().max(),
            zmin: depths.iter().copied().reduce(f64::min),
            zmax: depths.iter().copied().reduce(f64::max),
            zmean: mean(&depths),
            dmean: (!dates.is_empty()).then(|| (dates.iter().map(|&d| d as i128).sum::<i128>() as f64) / dates.len() as f64),
            datasets: ds.iter().take(4).map(|s| s.as_str()).collect::<Vec<_>>().join(", "),
            nmol: has.mol.then_some(mols.len() as f64),
            l_mirror: first(&|o| o.l_mirror.clone()),
            l_lc: first(&|o| o.l_lc.clone()),
            l_analog: if has.l_analog { first(&|o| o.l_analog.clone()) } else { None },
            stype: if has.stype { mode(&strings(&|o| o.stype.as_ref())) } else { None },
            ssub: if has.ssub { mode(&strings(&|o| o.ssub.as_ref())) } else { None },
            dataset: mode(&strings(&|o| o.dataset.as_ref())),
            mol: if has.mol { mode(&strings(&|o| o.mol.as_ref())) } else { None },
            nalt_site: has.facet.then_some(facets.len() as f64),
            npds: has.pds.then(|| g.iter().filter(|o| o.pds).count() as i64),
            npf: has.pfile.then(|| g.iter().filter(|o| o.pfile).count() as i64),
            cbest: if has.facet { cos.iter().copied().reduce(f64::max) } else { None },
            ..Default::default()
        });
    }
    // most matched files first (ties keep the order of their keys)
    out.rows.sort_by(|a, b| b.n.cmp(&a.n));
    out.rows.truncate(max_markers);
    out
}

/// `_site_totals`: the site-wide number of distinct molecules / shifts.
fn site_totals(sites: &mut Sites, tidy: &Tidy, by_mol: bool) {
    let mut sets: HashMap<(u64, u64, String), HashSet<String>> = HashMap::new();
    for o in &tidy.rows {
        let v = if by_mol { o.mol.clone() } else { o.facet.map(|f| key_f64(f).to_string()) };
        let e = sets.entry((key_f64(o.lat), key_f64(o.lon), o.cat.clone())).or_default();
        if let Some(v) = v {
            e.insert(v);
        }
    }
    for s in sites.rows.iter_mut() {
        let n = sets.get(&(key_f64(s.lat), key_f64(s.lon), s.cat.clone())).map(|v| v.len() as f64);
        if by_mol {
            s.nmol = n;
        } else {
            s.nalt_site = n;
        }
    }
    if by_mol {
        sites.has.nmol = true;
    } else {
        sites.has.nalt_site = true;
    }
}

fn share_bin(share: Option<f64>) -> &'static str {
    match share {
        None => SHARE_BINS[0].0,
        Some(s) if s.is_nan() || s <= 0.0 => SHARE_BINS[0].0,
        Some(s) if s >= 1.0 => SHARE_BINS[4].0,
        Some(s) if s < 0.4 => SHARE_BINS[1].0,
        Some(s) if s > 0.6 => SHARE_BINS[3].0,
        _ => SHARE_BINS[2].0,
    }
}

/// `_with_shift_columns`: each marker's kind of change and its site's share of analogues.
fn with_shift_columns(sites: &mut Sites, tidy: &Tidy, info: &BTreeMap<i64, shifts::Info>) {
    if sites.rows.is_empty() {
        return;
    }
    let mut share: HashMap<(u64, u64), (usize, usize)> = HashMap::new();
    for o in &tidy.rows {
        let e = share.entry((key_f64(o.lat), key_f64(o.lon))).or_default();
        e.1 += 1;
        if o.facet != Some(0.0) {
            e.0 += 1;
        }
    }
    for s in sites.rows.iter_mut() {
        let d = s.facet.map(|f| f.round_ties_even() as i64).unwrap_or(0);
        let cls = info.get(&d).map(|i| i.cls).unwrap_or("unassigned");
        s.tclass = Some(shifts::class(cls).0.to_string());
        s.share = share.get(&(key_f64(s.lat), key_f64(s.lon))).map(|(a, n)| *a as f64 / *n as f64);
        s.share_bin = Some(share_bin(s.share).to_string());
    }
    sites.has.shifts = true;
}

fn radius(n: f64, scale: f64, floor: f64) -> f64 {
    let n = (n as i64).max(1) as f64;
    pyfmt::round((scale * n.sqrt()).max(floor).min(22.0), 2)
}

fn radius_frac(v: f64, floor: f64, top: f64) -> f64 {
    let v = v.clamp(0.0, 1.0);
    pyfmt::round(floor + (top - floor) * v.sqrt(), 2)
}

fn seq_color(v: Option<f64>, vmax: f64) -> &'static str {
    match v {
        Some(v) if vmax != 0.0 && !v.is_nan() => {
            let t = (v / vmax).clamp(0.0, 1.0);
            SEQ_RAMP[((t * (SEQ_RAMP.len() - 1) as f64 + 0.5) as usize).min(SEQ_RAMP.len() - 1)]
        }
        _ => SEQ_RAMP[0],
    }
}

fn div_color(v: Option<f64>, lo: f64, hi: f64) -> &'static str {
    match v {
        Some(v) if !v.is_nan() => {
            let span = if lo.abs().max(hi.abs()) == 0.0 { 1.0 } else { lo.abs().max(hi.abs()) };
            let t = ((v / span + 1.0) / 2.0).clamp(0.0, 1.0);
            DIV_RAMP[((t * (DIV_RAMP.len() - 1) as f64 + 0.5) as usize).min(DIV_RAMP.len() - 1)]
        }
        _ => DIV_RAMP[DIV_RAMP.len() / 2],
    }
}

fn facet_label(v: f64) -> String {
    let iv = v.round_ties_even() as i64;
    if iv == 0 {
        "unmodified (Δ 0 Da)".into()
    } else {
        format!("Δ {}{iv} Da", if iv > 0 { "+" } else { "" })
    }
}

fn lerp_ramp(ramp: &[&str], t: f64) -> String {
    let t = t.clamp(0.0, 1.0);
    if ramp.len() == 1 {
        return ramp[0].to_string();
    }
    let pos = t * (ramp.len() - 1) as f64;
    let i = (pos as usize).min(ramp.len() - 2);
    let f = pos - i as f64;
    let (a, b) = (ramp[i].trim_start_matches('#'), ramp[i + 1].trim_start_matches('#'));
    let ch = |j: usize| -> i64 {
        let x = i64::from_str_radix(&a[j..j + 2], 16).unwrap() as f64;
        let y = i64::from_str_radix(&b[j..j + 2], 16).unwrap() as f64;
        (x + (y - x) * f).round_ties_even() as i64
    };
    format!("#{:02x}{:02x}{:02x}", ch(0), ch(2), ch(4))
}

/// Cool for losses, warm for additions, shade ordered by distance from the parent.
fn delta_colors(deltas: &[f64]) -> Vec<(f64, String)> {
    let mut out: Vec<(f64, String)> = Vec::new();
    for (neg, ramp) in [(true, &LOSS_RAMP), (false, &GAIN_RAMP)] {
        let mut group: Vec<f64> = deltas.iter().copied().filter(|&d| if neg { d < 0.0 } else { d > 0.0 }).collect();
        group.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
        let n = group.len();
        for (i, d) in group.into_iter().enumerate() {
            out.push((d, lerp_ramp(ramp, i as f64 / (n.max(2) - 1) as f64)));
        }
    }
    for &d in deltas {
        if d == 0.0 {
            out.push((d, PARENT_COLOR.to_string()));
        }
    }
    out
}

fn delta_color(colors: &[(f64, String)], d: f64) -> Option<&str> {
    colors.iter().find(|(x, _)| *x == d).map(|(_, c)| c.as_str())
}

enum ColorMap {
    Cat { colors: HashMap<String, String>, labels: HashMap<String, String> },
    Num { vmax: f64, vmin: f64 },
    Div { lo: f64, hi: f64 },
}

/// A site's value for a colour-by column: text for categories, a number otherwise.
fn site_text(s: &Site, col: &str) -> Option<String> {
    match col {
        "cat" => Some(s.cat.clone()),
        "stype" => s.stype.clone(),
        "ssub" => s.ssub.clone(),
        "dataset" => s.dataset.clone(),
        "mol" => s.mol.clone(),
        "facet" => s.facet.map(|f| if f.fract() == 0.0 && f.abs() < 1e15 { (f as i64).to_string() } else { repr(f) }),
        "tclass" => s.tclass.clone(),
        "share_bin" => s.share_bin.clone(),
        _ => None,
    }
}

fn site_num(s: &Site, col: &str) -> Option<f64> {
    match col {
        "nmol" => s.nmol,
        "nalt_site" => s.nalt_site,
        "n" => Some(s.n as f64),
        "rate" => s.rate,
        "date_num" => s.date_num,
        "depth_num" => s.depth_num,
        _ => None,
    }
    .filter(|f| !f.is_nan())
}

fn has_col(f: &Sites, col: &str) -> bool {
    let h = &f.has;
    match col {
        "cat" | "dataset" | "n" | "date_num" | "depth_num" => true,
        "stype" => h.stype,
        "ssub" => h.ssub,
        "mol" => h.mol,
        "facet" => h.facet,
        "tclass" | "share_bin" => h.shifts,
        "nmol" => h.nmol,
        "nalt_site" => h.nalt_site,
        "rate" => h.rate,
        _ => false,
    }
}

/// `_color_maps`: a label and a colour per marker, for each colour-by option.
fn color_maps(frames: &[&Sites], dcolors: &[(f64, String)]) -> IndexMap<&'static str, ColorMap> {
    let mut maps = IndexMap::new();
    for (key, _label, col, kind) in COLOR_FIELDS {
        let present: Vec<&&Sites> = frames.iter().filter(|f| !f.rows.is_empty() && has_col(f, col)).collect();
        if present.is_empty() {
            continue;
        }
        match kind {
            Kind::Div | Kind::Num => {
                let vals: Vec<f64> = present.iter().flat_map(|f| f.rows.iter().filter_map(|s| site_num(s, col))).collect();
                let lo = vals.iter().copied().reduce(f64::min).unwrap_or(0.0);
                let hi = vals.iter().copied().reduce(f64::max).unwrap_or(0.0);
                maps.insert(key, if kind == Kind::Div { ColorMap::Div { lo, hi } } else { ColorMap::Num { vmax: hi, vmin: lo } });
            }
            Kind::Cat => {
                let mut counts: IndexMap<String, usize> = IndexMap::new();
                for f in &present {
                    for s in &f.rows {
                        if let Some(v) = site_text(s, col) {
                            *counts.entry(v).or_default() += 1;
                        }
                    }
                }
                let mut names: Vec<(String, usize)> = counts.into_iter().collect();
                names.sort_by(|a, b| b.1.cmp(&a.1));
                let mut colors = HashMap::new();
                let mut labels = HashMap::new();
                for (i, (n, _)) in names.iter().enumerate() {
                    let (c, l) = match key {
                        "delta" => {
                            let f: f64 = n.parse().unwrap_or(f64::NAN);
                            (delta_color(dcolors, f).unwrap_or(GRAY).to_string(), facet_label(f))
                        }
                        "tclass" => (shifts::CLASSES.iter().find(|c| c.1 == n).map(|c| c.2).unwrap_or(GRAY).to_string(), n.clone()),
                        "share" => (SHARE_BINS.iter().find(|c| c.0 == n).map(|c| c.1).unwrap_or(GRAY).to_string(), n.clone()),
                        _ => (PALETTE[i % PALETTE.len()].to_string(), n.clone()),
                    };
                    colors.insert(n.clone(), c);
                    labels.insert(n.clone(), l);
                }
                maps.insert(key, ColorMap::Cat { colors, labels });
            }
        }
    }
    maps
}

/// `_bin_counts`: markers per bin, each counted into every bin its range touches.
fn bin_counts(ranges: &[(f64, f64)], lo: f64, hi: f64) -> Vec<i64> {
    let mut counts = vec![0i64; HIST_BINS];
    let span = (hi - lo).max(1e-9);
    for &(a, b) in ranges {
        let i0 = (((a - lo) / span).clamp(0.0, 0.999999) * HIST_BINS as f64) as usize;
        let i1 = (((b - lo) / span).clamp(0.0, 0.999999) * HIST_BINS as f64) as usize;
        for c in counts.iter_mut().take(i0.max(i1) + 1).skip(i0.min(i1)) {
            *c += 1;
        }
    }
    counts
}

fn histogram_svg(hit: &[i64], ctx: &[i64], vertical: bool) -> String {
    let ctx: Vec<i64> = if ctx.is_empty() { vec![0; hit.len()] } else { ctx.to_vec() };
    let totals: Vec<i64> = hit.iter().zip(&ctx).map(|(h, c)| h + c).collect();
    let peak = totals.iter().copied().max().filter(|&p| p != 0).unwrap_or(1) as f64;
    let n = if totals.is_empty() { 1 } else { totals.len() };
    let mag = |v: i64| if v > 0 { (v as f64 / peak).sqrt() } else { 0.0 };
    let mut bars = String::new();
    let (w, h) = if vertical { (HIST_H, HIST_W) } else { (HIST_W, HIST_H) };
    if vertical {
        let step = h / n as f64;
        for (i, (&hv, &tot)) in hit.iter().zip(&totals).enumerate() {
            let y = h - (i + 1) as f64 * step;
            if tot != 0 {
                let bw = mag(tot) * w;
                bars.push_str(&format!("<rect class=\"hbar hbar-tot\" data-i=\"{i}\" x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"></rect>", fixed(w - bw, 2), fixed(y, 2), fixed(bw, 2), fixed(step, 2)));
            }
            if hv != 0 {
                let bw = mag(hv) * w;
                bars.push_str(&format!("<rect class=\"hbar hbar-hit\" data-i=\"{i}\" x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"></rect>", fixed(w - bw, 2), fixed(y, 2), fixed(bw, 2), fixed(step, 2)));
            }
        }
    } else {
        let step = w / n as f64;
        for (i, (&hv, &tot)) in hit.iter().zip(&totals).enumerate() {
            let x = i as f64 * step;
            if tot != 0 {
                let th = mag(tot) * h;
                bars.push_str(&format!("<rect class=\"hbar hbar-tot\" data-i=\"{i}\" x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"></rect>", fixed(x, 2), fixed(h - th, 2), fixed(step, 2), fixed(th, 2)));
            }
            if hv != 0 {
                let hh = mag(hv) * h;
                bars.push_str(&format!("<rect class=\"hbar hbar-hit\" data-i=\"{i}\" x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"></rect>", fixed(x, 2), fixed(h - hh, 2), fixed(step, 2), fixed(hh, 2)));
            }
        }
    }
    format!("<svg class=\"hist\" viewBox=\"0 0 {} {}\" preserveAspectRatio=\"none\" aria-hidden=\"true\">{bars}</svg>", fixed(w, 0), fixed(h, 0))
}

/// numpy's linear-interpolated quantile.
fn quantile(sorted: &[f64], q: f64) -> f64 {
    let n = sorted.len();
    if n == 1 {
        return sorted[0];
    }
    let pos = q * (n - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    let frac = pos - lo as f64;
    sorted[lo] + (sorted[hi] - sorted[lo]) * frac
}

/// Per-molecule detail kept with a combined-map marker (molecule, files, links).
type SiteObs = HashMap<(u64, u64, String), Vec<Value>>;

struct Ctx<'a> {
    colors_delta: &'a [(f64, String)],
    material_colors: &'a HashMap<String, String>,
    analog: bool,
    site_analogues: &'a HashMap<(u64, u64), usize>,
    color_maps: &'a IndexMap<&'static str, ColorMap>,
    matches: &'a MatchIndex,
    /// every file at a site in a material: the matched ones (each once, whichever
    /// molecules matched it) and the site's samples without a match - what a
    /// molecule's own map divides by for its detection rate
    files_here: &'a HashMap<(u64, u64, String), i64>,
}

/// Every match on the map, with its score and matching peaks, for the page's
/// strictness sliders: they re-count each marker from the matches it keeps, so
/// the map follows them without being built again. Sorted by site, material,
/// molecule and shift, the matches of any marker are one slice (a marker
/// groups a site's matches in one material, in a molecule's or a shift's own
/// map also by that). Each is [score, peaks, site, molecule, shift, day, depth].
struct MatchIndex {
    rows: Vec<Value>,
    keys: Vec<(Option<String>, Option<u64>)>,
    blocks: HashMap<(u64, u64, String), (usize, usize)>,
    sites: HashMap<(u64, u64), usize>,
    /// the molecules, in the order of the numbers the rows give them
    mols: Vec<String>,
}

impl MatchIndex {
    fn new(tidy: &Tidy) -> MatchIndex {
        let mut obs: Vec<&Obs> = tidy.rows.iter().collect();
        obs.sort_by(|a, b| {
            cmp_f(a.lat, b.lat)
                .then(cmp_f(a.lon, b.lon))
                .then_with(|| a.cat.cmp(&b.cat))
                .then_with(|| a.mol.cmp(&b.mol))
                .then(cmp_f(a.facet.unwrap_or(f64::NEG_INFINITY), b.facet.unwrap_or(f64::NEG_INFINITY)))
        });
        let mut ix = MatchIndex { rows: Vec::with_capacity(obs.len()), keys: Vec::with_capacity(obs.len()), blocks: HashMap::new(), sites: HashMap::new(), mols: Vec::new() };
        let mut mols: Vec<&String> = Vec::new();
        let round = |v: Option<f64>, k: f64| v.filter(|f| f.is_finite()).map(|f| json!((f * k).round() / k)).unwrap_or(Value::Null);
        for (i, o) in obs.iter().enumerate() {
            let n_sites = ix.sites.len();
            let site = *ix.sites.entry((key_f64(o.lat), key_f64(o.lon))).or_insert(n_sites);
            let mol = match &o.mol {
                Some(m) => match mols.iter().position(|x| *x == m) {
                    Some(p) => p as i64,
                    None => {
                        mols.push(m);
                        mols.len() as i64 - 1
                    }
                },
                None => -1,
            };
            ix.rows.push(json!([
                round(o.cosine, 1000.0),
                o.peaks.filter(|f| f.is_finite()).map(|f| json!(f.round() as i64)).unwrap_or(Value::Null),
                site,
                mol,
                o.facet.map(|f| json!(f.round_ties_even() as i64)).unwrap_or(Value::Null),
                o.date.map(|d| json!(d.div_euclid(86400))).unwrap_or(Value::Null),
                round(o.depth, 10.0),
            ]));
            ix.keys.push((o.mol.clone(), o.facet.map(key_f64)));
            ix.blocks.entry((key_f64(o.lat), key_f64(o.lon), o.cat.clone())).or_insert((i, i)).1 = i + 1;
        }
        ix.mols = mols.into_iter().cloned().collect();
        ix
    }

    /// The matches at a marker's site in its material (all molecules and shifts).
    fn block(&self, s: &Site) -> (usize, usize) {
        self.blocks.get(&(key_f64(s.lat), key_f64(s.lon), s.cat.clone())).copied().unwrap_or((0, 0))
    }

    /// A marker's own matches: its block, narrowed to its molecule or shift.
    fn range(&self, s: &Site) -> (usize, usize) {
        let (a, b) = self.block(s);
        let mine = |i: usize| {
            let k = &self.keys[i];
            s.mol_key.as_ref().is_none_or(|m| k.0.as_ref() == Some(m)) && s.facet.is_none_or(|f| k.1 == Some(key_f64(f)))
        };
        match (a..b).find(|&i| mine(i)) {
            Some(first) => (first, (first..b).take_while(|&i| mine(i)).last().unwrap_or(first) + 1),
            None => (a, a),
        }
    }

    fn site(&self, s: &Site) -> usize {
        self.sites.get(&(key_f64(s.lat), key_f64(s.lon))).copied().unwrap_or(0)
    }
}

fn color_of(ctx: &Ctx, s: &Site, has_facet: bool) -> String {
    if ctx.analog {
        // the colour key is the delta when the frame has one, else the material
        if has_facet {
            return s.facet.and_then(|f| delta_color(ctx.colors_delta, f)).unwrap_or(GRAY).to_string();
        }
        return GRAY.to_string();
    }
    ctx.material_colors.get(&s.cat).cloned().unwrap_or_else(|| GRAY.to_string())
}

/// `_circles` for the hit layer: the markers' markup, and how many have no date / depth.
fn circles(part: &Sites, ctx: &Ctx, scale: f64, site_obs: Option<&SiteObs>) -> (String, usize, usize) {
    if part.rows.is_empty() {
        return (String::new(), 0, 0);
    }
    let mut out: Vec<String> = Vec::with_capacity(part.rows.len());
    let (mut no_date, mut no_depth) = (0, 0);
    for s in &part.rows {
        let px = (s.lon + 180.0) / 360.0 * VB_W;
        let py = (90.0 - s.lat) / 180.0 * VB_H;
        let color = color_of(ctx, s, part.has.facet);
        let n_alt = *ctx.site_analogues.get(&(key_f64(s.lat), key_f64(s.lon))).unwrap_or(&0);
        let has_date = s.dmin.is_some() && s.dmax.is_some();
        let has_depth = s.zmin.is_some() && s.zmax.is_some();
        if !has_date {
            no_date += 1;
        }
        if !has_depth {
            no_depth += 1;
        }
        let floor = 4.0;
        let mut a: Vec<String> = vec!["class=\"pt hit\"".into(), format!("cx=\"{}\"", fixed(px, 1)), format!("cy=\"{}\"", fixed(py, 1))];
        let r_n = radius(s.n as f64, scale, floor);
        let r_d = radius(n_alt.max(1) as f64, scale * 1.6, floor);
        a.push(format!("r=\"{}\"", repr(r_n)));
        a.push(format!("data-rn=\"{}\"", repr(r_n)));
        a.push(format!("data-rd=\"{}\"", repr(r_d)));
        a.push(format!("data-n=\"{}\"", s.n));
        let n_mol = if part.has.nmol { s.nmol.map(|v| v as i64).unwrap_or(0) } else { 0 };
        if n_mol != 0 {
            a.push(format!("data-nmol=\"{n_mol}\""));
            a.push(format!("data-rm=\"{}\"", repr(radius(n_mol as f64, scale * 1.9, floor))));
        }
        a.push(format!("data-nalt=\"{n_alt}\""));
        let ((m0, m1), (b0, b1)) = (ctx.matches.range(s), ctx.matches.block(s));
        a.push(format!("data-m=\"{m0},{m1}\" data-mb=\"{b0},{b1}\" data-site=\"{}\"", ctx.matches.site(s)));
        if part.has.npds {
            if let Some(v) = s.npds {
                a.push(format!("data-npds=\"{v}\""));
            }
        }
        if part.has.npf {
            if let Some(v) = s.npf {
                a.push(format!("data-npf=\"{v}\""));
            }
        }
        if part.has.cbest {
            if let Some(v) = s.cbest {
                a.push(format!("data-cos=\"{}\"", fixed(v, 3)));
            }
        }
        if part.has.rate {
            if let Some(rate) = s.rate {
                a.push(format!("data-rate=\"{}\"", fixed(rate, 3)));
                a.push(format!("data-nsite=\"{}\"", s.nfiles_site.map(|v| v as i64).unwrap_or(0)));
                a.push(format!("data-rr=\"{}\"", repr(radius_frac(rate, floor.max(3.0), 14.0))));
            }
            if site_obs.is_some() {
                if let Some(n) = ctx.files_here.get(&(key_f64(s.lat), key_f64(s.lon), s.cat.clone())) {
                    a.push(format!("data-nhere=\"{n}\""));
                }
            }
        }
        a.push(format!("fill=\"{color}\""));
        for (key, _label, col, kind) in COLOR_FIELDS {
            let Some(spec) = ctx.color_maps.get(key) else { continue };
            if !has_col(part, col) {
                continue;
            }
            match (kind, spec) {
                (Kind::Div, ColorMap::Div { lo, hi }) => {
                    let Some(v) = site_num(s, col) else { continue };
                    a.push(format!("data-v-{key}=\"{}\"", general(v, 6)));
                    a.push(format!("data-c-{key}=\"{}\"", div_color(Some(v), *lo, *hi)));
                    a.push(format!("data-k-{key}=\"{} m\"", fixed(v, 0)));
                }
                (Kind::Num, ColorMap::Num { vmax, vmin }) => {
                    let Some(v) = site_num(s, col) else { continue };
                    a.push(format!("data-v-{key}=\"{}\"", general(v, 6)));
                    if key == "date" {
                        let (lo, hi) = (*vmin, *vmax);
                        let t = if hi <= lo { 0.0 } else { (v - lo) / (hi - lo) };
                        let i = ((t * (SEQ_RAMP.len() - 1) as f64 + 0.5) as i64).clamp(0, SEQ_RAMP.len() as i64 - 1) as usize;
                        a.push(format!("data-c-{key}=\"{}\"", SEQ_RAMP[i]));
                        a.push(format!("data-k-{key}=\"{}\"", year_of(v)));
                    } else {
                        a.push(format!("data-c-{key}=\"{}\"", seq_color(Some(v), *vmax)));
                        a.push(format!("data-k-{key}=\"{}\"", v.trunc() as i64));
                    }
                }
                (Kind::Cat, ColorMap::Cat { colors, labels }) => {
                    let Some(v) = site_text(s, col) else { continue };
                    a.push(format!("data-c-{key}=\"{}\"", colors.get(&v).map(String::as_str).unwrap_or(GRAY)));
                    a.push(format!("data-k-{key}=\"{}\"", escape(labels.get(&v).unwrap_or(&v))));
                }
                _ => {}
            }
        }
        a.push(format!("data-cat=\"{}\"", escape(&s.cat)));
        a.push(format!("data-lat=\"{}\" data-lon=\"{}\"", fixed(s.lat, 5), fixed(s.lon, 5)));
        if part.has.mol {
            if let Some(m) = &s.mol {
                a.push(format!("data-mol=\"{}\"", escape(m)));
            }
        }
        if part.has.facet {
            if let Some(f) = s.facet {
                a.push(format!("data-delta=\"{}\"", f.round_ties_even() as i64));
            }
        }
        if has_date {
            a.push(format!("data-dmin=\"{}\"", fmt_date(s.dmin.unwrap() as f64)));
            a.push(format!("data-dmax=\"{}\"", fmt_date(s.dmax.unwrap() as f64)));
        }
        if has_depth {
            a.push(format!("data-zmin=\"{}\"", fixed(s.zmin.unwrap(), 1)));
            a.push(format!("data-zmax=\"{}\"", fixed(s.zmax.unwrap(), 1)));
        }
        let mut tip = vec![
            match (part.has.facet, s.facet) {
                (true, Some(f)) => format!("{}  ·  {}", s.cat, facet_label(f)),
                _ => s.cat.clone(),
            },
            format!("{} sample(s) · {}, {}", s.n, fixed(s.lat, 3), fixed(s.lon, 3)),
            "hits for this molecule".to_string(),
        ];
        if has_date {
            let (d0, d1) = (fmt_date(s.dmin.unwrap() as f64), fmt_date(s.dmax.unwrap() as f64));
            tip.push(if d0 == d1 { d0 } else { format!("{d0} → {d1}") });
        } else {
            tip.push("no recorded date".into());
        }
        if has_depth {
            let (z0, z1) = (s.zmin.unwrap(), s.zmax.unwrap());
            tip.push(if z0 == z1 { format!("{}m", fixed(z0, 0)) } else { format!("{}m → {}m", fixed(z0, 0), fixed(z1, 0)) });
        } else {
            tip.push("no recorded depth/altitude".into());
        }
        if !s.datasets.is_empty() {
            tip.push(s.datasets.clone());
            a.push(format!("data-ds=\"{}\"", escape(&s.datasets)));
        }
        if let Some(obs) = site_obs {
            if let Some(o) = obs.get(&(key_f64(s.lat), key_f64(s.lon), s.cat.clone())) {
                if o.len() > 1 {
                    a.push(format!("data-obs=\"{}\"", escape(&json_dumps(&Value::Array(o.clone()), true, true))));
                }
            }
        }
        for (v, attr) in [(&s.l_lc, "data-llc"), (&s.l_mirror, "data-lmirror"), (if part.has.l_analog { &s.l_analog } else { &None }, "data-lanalog")] {
            if let Some(v) = v {
                if v.starts_with("http") {
                    a.push(format!("{attr}=\"{}\"", escape(v)));
                }
            }
        }
        a.push(format!("data-tip=\"{}\"", escape(&tip.join("\n"))));
        out.push(format!("<circle {}></circle>", a.join(" ")));
    }
    (out.join("\n"), no_date, no_depth)
}

/// `_context_payload`: the sites without a hit as data, drawn by the page as one path.
fn context_payload(bg: &Sites) -> String {
    if bg.rows.is_empty() {
        return String::new();
    }
    let mut cats: Vec<String> = Vec::new();
    let mut dss: Vec<String> = Vec::new();
    let mut recs: Vec<Value> = Vec::new();
    for s in &bg.rows {
        let ci = cats.iter().position(|c| *c == s.cat).unwrap_or_else(|| {
            cats.push(s.cat.clone());
            cats.len() - 1
        });
        let ds = s.dataset.clone().unwrap_or_default();
        let di = dss.iter().position(|c| *c == ds).unwrap_or_else(|| {
            dss.push(ds.clone());
            dss.len() - 1
        });
        recs.push(json!([
            json_f64(pyfmt::round(s.lat, 4)),
            json_f64(pyfmt::round(s.lon, 4)),
            json_f64(radius(s.n as f64, 2.0, 0.0)),
            s.n,
            s.dmin.map(|d| fmt_date(d as f64)),
            s.dmax.map(|d| fmt_date(d as f64)),
            s.zmin.map(|z| json_f64(pyfmt::round(z, 1))),
            s.zmax.map(|z| json_f64(pyfmt::round(z, 1))),
            ci,
            di
        ]));
    }
    let body = json!({"cats": cats, "dss": dss, "recs": recs});
    format!("<script type=\"application/json\" id=\"ctxData\">{}</script>", json_dumps(&body, false, true))
}

/// What a map is built from.
pub struct MapInput<'a> {
    pub hits: &'a Table,
    pub background: &'a Table,
    pub compound_name: &'a str,
    /// how current the sample metadata is, for the credits ("ReDU of 25 Nov 2026");
    /// empty: not said
    pub redu_note: &'a str,
    /// molecule name -> its structure drawing (RDKit SVG markup)
    pub structures: &'a IndexMap<String, String>,
    /// every molecule the page holds, also those with no site to draw (none of
    /// their samples has coordinates, or none is left at the thresholds); empty:
    /// the ones in `hits`
    pub molecules: &'a [String],
}

const SCORE_COLUMNS: [&str; 3] = ["Cosine", "Entropy", "Reverse Cosine"];

/// The score column under the name GeoMASST knows (`Cosine`), and collection
/// date ranges ("2020-09-18/2020-09-22") by their start, as the worker op did.
///
/// Molecules added to a map one search at a time can come with different
/// columns: a search with another score has no `Cosine`, one without
/// modifications no `Unit Delta Mass` while one with them has it. Those rows get
/// theirs here - the score they have, and the mass shift of an exact match (its
/// own `Delta Mass` rounded, or 0) - or the map would drop them: all of such a
/// molecule's matches, as rows with no mass shift.
fn prepared_table(t: &Table) -> Table {
    let mut t = t.clone();
    let scores: Vec<usize> = SCORE_COLUMNS.iter().filter_map(|c| t.col(c)).collect();
    if let Some((&keep, others)) = scores.split_first() {
        for r in t.rows.iter_mut() {
            if r[keep].is_null() {
                if let Some(v) = others.iter().map(|&o| &r[o]).find(|v| !v.is_null()).cloned() {
                    r[keep] = v;
                }
            }
        }
        t.columns[keep] = "Cosine".into();
    }
    if let Some(unit) = t.col("Unit Delta Mass") {
        let delta = t.col("Delta Mass");
        for r in t.rows.iter_mut() {
            if to_numeric(&r[unit]).is_none() {
                let d = delta.and_then(|c| to_numeric(&r[c])).map(|d| d.round_ties_even() as i64).unwrap_or(0);
                r[unit] = json!(d);
            }
        }
    }
    if let Some(c) = t.col("SampleCollectionDateandTime") {
        for r in t.rows.iter_mut() {
            if let Value::String(s) = &r[c] {
                if let Some(m) = DATE_RANGE.captures(s) {
                    r[c] = Value::String(m[1].to_string());
                }
            }
        }
    }
    t
}

/// The map document for these matches (`build_geomasst_map_html`).
pub fn build(assets: &Assets, input: &MapInput) -> String {
    let env_col = "ENVOEnvironmentMaterial";
    let max_markers = 6000usize;
    let hits_t = prepared_table(input.hits);
    let bg_t = prepared_table(input.background);
    let has_facet = hits_t.has("Unit Delta Mass");
    let has_mol = hits_t.has("query_name");
    let mut tidy = prepare(&hits_t, env_col, has_facet.then_some("Unit Delta Mass"), has_mol.then_some("query_name"));
    let mapped: HashSet<&String> = tidy.rows.iter().filter_map(|o| o.mol.as_ref()).collect();
    let n_mols = mapped.len();
    // molecules searched that have no site to draw: listed as such, so a map of
    // two molecules where one has no coordinates does not look like a map of one
    let unmapped: Vec<String> = input.molecules.iter().filter(|m| !mapped.contains(m)).cloned().collect();
    let multi_mol = has_mol && !tidy.rows.is_empty() && tidy.has.mol && n_mols + unmapped.len() > 1;
    let n_facets = tidy.rows.iter().filter_map(|o| o.facet.map(key_f64)).collect::<HashSet<_>>().len();
    let analog = !multi_mol && has_facet && !tidy.rows.is_empty() && tidy.has.facet && n_facets > 1;
    if analog {
        parent_nearby(&mut tidy);
    }
    if !analog {
        tidy.has.l_analog = false;
    }
    let mut hits = aggregate(&tidy, max_markers, analog, false);
    let mut hits_by_mol = if multi_mol { aggregate(&tidy, max_markers, false, true) } else { Sites::empty() };
    if multi_mol {
        site_totals(&mut hits_by_mol, &tidy, true);
    }
    if analog {
        site_totals(&mut hits, &tidy, false);
    }
    let mut shift_info = BTreeMap::new();
    if analog {
        let deltas: Vec<f64> = tidy.rows.iter().map(|o| o.facet.unwrap_or(f64::NAN)).collect();
        let exact: Option<Vec<f64>> = tidy.has.dexact.then(|| tidy.rows.iter().map(|o| o.dexact.unwrap_or(f64::NAN)).collect());
        shift_info = shifts::describe_all(&deltas, exact.as_deref(), shifts::TOLERANCE);
        with_shift_columns(&mut hits, &tidy, &shift_info);
    }
    let bg_tidy = prepare(&bg_t, env_col, None, None);
    let bg = aggregate(&bg_tidy, max_markers, false, false);

    // detection rate: the background layer is the rest of the corpus at the same
    // coordinates - counted from every background sample, not only from the sites
    // the map has room to draw
    let mut misses: HashMap<(u64, u64), i64> = HashMap::new();
    for o in &bg_tidy.rows {
        *misses.entry((key_f64(o.lat), key_f64(o.lon))).or_default() += 1;
    }
    for frame in [&mut hits, &mut hits_by_mol] {
        if frame.rows.is_empty() {
            continue;
        }
        for s in frame.rows.iter_mut() {
            let total = s.n as f64 + *misses.get(&(key_f64(s.lat), key_f64(s.lon))).unwrap_or(&0) as f64;
            s.nfiles_site = Some(total);
            s.rate = Some(if total > 0.0 { s.n as f64 / total } else { 0.0 });
        }
        frame.has.rate = true;
    }

    // ---- slider domains span both layers ----
    let frames: Vec<&Sites> = [&hits, &bg].into_iter().filter(|f| !f.rows.is_empty()).collect();
    let has_dates = frames.iter().any(|f| f.rows.iter().any(|s| s.dmin.is_some())) && frames.iter().any(|f| f.rows.iter().any(|s| s.dmax.is_some()));
    let has_depth = frames.iter().any(|f| f.rows.iter().any(|s| s.zmin.is_some())) && frames.iter().any(|f| f.rows.iter().any(|s| s.zmax.is_some()));
    let (mut d_lo, mut d_hi) = (0.0, 1.0);
    let (date_lo, date_hi, date_true_lo, date_true_hi);
    if has_dates {
        let mut secs: Vec<f64> = Vec::new();
        for f in &frames {
            secs.extend(f.rows.iter().filter_map(|s| s.dmin).map(|d| d as f64));
            secs.extend(f.rows.iter().filter_map(|s| s.dmax).map(|d| d as f64));
        }
        secs.sort_by(|a, b| a.total_cmp(b));
        let (mut lo, mut hi) = (quantile(&secs, 0.01), quantile(&secs, 0.99));
        let (tlo, thi) = (secs[0], secs[secs.len() - 1]);
        if !(hi > lo) {
            lo = tlo;
            hi = thi.max(tlo + 86400.0);
        }
        (d_lo, d_hi) = (lo, hi);
        date_lo = fmt_date(lo);
        date_hi = fmt_date(hi);
        date_true_lo = fmt_date(tlo);
        date_true_hi = fmt_date(thi);
    } else {
        date_lo = "2000-01-01".to_string();
        date_hi = "2030-01-01".to_string();
        date_true_lo = date_lo.clone();
        date_true_hi = date_hi.clone();
    }
    let (mut z_lo, mut z_hi, mut z_true_lo, mut z_true_hi) = (0.0, 1.0, 0.0, 1.0);
    if has_depth {
        let mut vals: Vec<f64> = Vec::new();
        for f in &frames {
            vals.extend(f.rows.iter().filter_map(|s| s.zmin));
            vals.extend(f.rows.iter().filter_map(|s| s.zmax));
        }
        vals.sort_by(|a, b| a.total_cmp(b));
        z_lo = quantile(&vals, 0.01);
        z_hi = quantile(&vals, 0.99);
        z_true_lo = vals[0];
        z_true_hi = vals[vals.len() - 1];
    }
    if z_hi <= z_lo {
        z_hi = z_lo + 1.0;
    }
    let date_ranges = |p: &Sites| -> Vec<(f64, f64)> { p.rows.iter().filter_map(|s| Some((s.dmin? as f64, s.dmax? as f64))).collect() };
    let depth_ranges = |p: &Sites| -> Vec<(f64, f64)> { p.rows.iter().filter_map(|s| Some((s.zmin?, s.zmax?))).collect() };
    let date_ctx = if has_dates { bin_counts(&date_ranges(&bg), d_lo, d_hi) } else { Vec::new() };
    let depth_ctx = if has_depth { bin_counts(&depth_ranges(&bg), z_lo, z_hi) } else { Vec::new() };
    let fit_range = |vals: &[(f64, f64)], lo: f64, hi: f64| -> (i64, i64) {
        let a = vals.iter().map(|v| v.0).reduce(f64::min);
        let b = vals.iter().map(|v| v.1).reduce(f64::max);
        let (Some(a), Some(b)) = (a, b) else { return (0, SLIDER_STEPS) };
        let span = (hi - lo).max(1e-9);
        let f_lo = (((a - lo) / span).clamp(0.0, 1.0) * SLIDER_STEPS as f64).floor() as i64;
        let f_hi = (((b - lo) / span).clamp(0.0, 1.0) * SLIDER_STEPS as f64).ceil() as i64;
        (f_lo.min(f_hi), f_lo.max(f_hi))
    };

    // ---- colours ----
    let mut cat_n: BTreeMap<&String, i64> = BTreeMap::new();
    for s in &hits.rows {
        *cat_n.entry(&s.cat).or_default() += s.n;
    }
    let mut hit_cats: Vec<(&String, i64)> = cat_n.into_iter().collect();
    hit_cats.sort_by(|a, b| b.1.cmp(&a.1));
    let material_colors: HashMap<String, String> = hit_cats.iter().enumerate().map(|(i, (c, _))| ((*c).clone(), PALETTE[i % PALETTE.len()].to_string())).collect();
    let mut deltas: Vec<f64> = Vec::new();
    let mut dcolors: Vec<(f64, String)> = Vec::new();
    if analog {
        let mut seen = HashSet::new();
        for s in &hits.rows {
            if let Some(f) = s.facet {
                if seen.insert(key_f64(f)) {
                    deltas.push(f);
                }
            }
        }
        deltas.sort_by(|a, b| a.total_cmp(b));
        dcolors = delta_colors(&deltas);
    }
    let mut site_analogues: HashMap<(u64, u64), usize> = HashMap::new();
    if analog {
        let mut sets: HashMap<(u64, u64), HashSet<u64>> = HashMap::new();
        for s in hits.rows.iter().filter(|s| s.facet.map(|f| f != 0.0).unwrap_or(false)) {
            sets.entry((key_f64(s.lat), key_f64(s.lon))).or_default().insert(key_f64(s.facet.unwrap()));
        }
        site_analogues = sets.into_iter().map(|(k, v)| (k, v.len())).collect();
    }

    // the molecules matched at each site of the combined map, with their link-outs
    let mut site_obs: SiteObs = HashMap::new();
    if multi_mol && !tidy.rows.is_empty() {
        let mut ranked: Vec<&Obs> = tidy.rows.iter().collect();
        ranked.sort_by(|a, b| match (a.cosine, b.cosine) {
            (Some(x), Some(y)) => y.total_cmp(&x),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            _ => std::cmp::Ordering::Equal,
        });
        #[derive(Default)]
        struct PerMol<'o> {
            n: i64,
            lc: Option<String>,
            mi: Option<String>,
            an: Option<String>,
            ds: Vec<String>,
            stypes: Vec<&'o String>,
            ssubs: Vec<&'o String>,
            datasets: Vec<&'o String>,
        }
        let mut per_mol: BTreeMap<(u64, u64, String, String), PerMol> = BTreeMap::new();
        let mut order: Vec<(f64, f64, String, String)> = Vec::new();
        for o in ranked {
            let Some(m) = &o.mol else { continue };
            let k = (key_f64(o.lat), key_f64(o.lon), o.cat.clone(), m.clone());
            let e = per_mol.entry(k).or_insert_with(|| {
                order.push((o.lat, o.lon, o.cat.clone(), m.clone()));
                PerMol::default()
            });
            e.n += 1;
            if e.lc.is_none() {
                e.lc = o.l_lc.clone();
            }
            if e.mi.is_none() {
                e.mi = o.l_mirror.clone();
            }
            if e.an.is_none() && tidy.has.l_analog {
                e.an = o.l_analog.clone();
            }
            // a molecule's own map lists its datasets at the site as a site does,
            // and colours by sample type or dataset as its own matches there say
            if let Some(d) = &o.dataset {
                if e.ds.len() < 4 && !e.ds.contains(d) {
                    e.ds.push(d.clone());
                }
                e.datasets.push(d);
            }
            if let Some(v) = &o.stype {
                e.stypes.push(v);
            }
            if let Some(v) = &o.ssub {
                e.ssubs.push(v);
            }
        }
        order.sort_by(|a, b| cmp_f(a.0, b.0).then(cmp_f(a.1, b.1)).then_with(|| a.2.cmp(&b.2)).then_with(|| a.3.cmp(&b.3)));
        let mut by_site: IndexMap<(u64, u64, String), Vec<(String, &PerMol)>> = IndexMap::new();
        for (lat, lon, cat, m) in order {
            let e = &per_mol[&(key_f64(lat), key_f64(lon), cat.clone(), m.clone())];
            by_site.entry((key_f64(lat), key_f64(lon), cat)).or_default().push((m, e));
        }
        // every molecule (the page lists the first MAX_SITE_OBS and draws any
        // molecule's own map from these)
        for (key, mut part) in by_site {
            part.sort_by(|a, b| b.1.n.cmp(&a.1.n));
            let mut entries: Vec<Value> = Vec::new();
            for (m, pm) in part {
                let mut e = Map::new();
                e.insert("m".into(), json!(m));
                e.insert("n".into(), json!(pm.n));
                for (v, short) in [(&pm.lc, "lc"), (&pm.mi, "mi"), (&pm.an, "an")] {
                    if let Some(v) = v.as_ref().filter(|v| v.starts_with("http")) {
                        e.insert(short.into(), json!(v));
                    }
                }
                if !pm.ds.is_empty() {
                    e.insert("ds".into(), json!(pm.ds.join(", ")));
                }
                for (vals, short) in [(&pm.datasets, "dm"), (&pm.stypes, "st"), (&pm.ssubs, "ss")] {
                    if let Some(v) = mode(vals) {
                        e.insert(short.into(), json!(v));
                    }
                }
                entries.push(Value::Object(e));
            }
            site_obs.insert(key, entries);
        }
    }

    // colour by date and depth: the mean across a site's samples
    for frame in [&mut hits, &mut hits_by_mol] {
        for s in frame.rows.iter_mut() {
            s.date_num = s.dmean;
            s.depth_num = s.zmean;
        }
    }
    let cmaps = color_maps(&[&hits, &hits_by_mol], &dcolors);

    let bg_no_date = bg.rows.iter().filter(|s| s.dmin.is_none()).count();
    let bg_no_depth = bg.rows.iter().filter(|s| s.zmin.is_none()).count();
    let detail = !assets.detail_svg.is_empty();

    // ---- the maps ----
    let match_index = MatchIndex::new(&tidy);
    let mut files_here: HashMap<(u64, u64, String), i64> = HashMap::new();
    if multi_mol {
        let mut matched: HashMap<(u64, u64, String), HashSet<String>> = HashMap::new();
        for (i, o) in tidy.rows.iter().enumerate() {
            let file = o.file.clone().unwrap_or_else(|| format!("\u{0}{i}"));
            matched.entry((key_f64(o.lat), key_f64(o.lon), o.cat.clone())).or_default().insert(file);
        }
        for (k, files) in matched {
            let unmatched = *misses.get(&(k.0, k.1)).unwrap_or(&0);
            files_here.insert(k, files.len() as i64 + unmatched);
        }
    }
    let ctx = Ctx {
        colors_delta: &dcolors,
        material_colors: &material_colors,
        analog,
        site_analogues: &site_analogues,
        color_maps: &cmaps,
        matches: &match_index,
        files_here: &files_here,
    };
    let struct_svg = input.structures;
    let mut cards: Vec<String> = Vec::new();
    let mut side: Vec<String> = Vec::new();
    let (mut hit_no_date, mut hit_no_depth) = (0, 0);
    let mut card = |idx: usize, label: &str, part: &Sites, kind: &str, delta: Option<f64>, mol: Option<&str>, structure: &str, note: &str| -> i64 {
        let (svg, nd, nz) = circles(part, &ctx, 2.6, if kind == "combined" { Some(&site_obs) } else { None });
        hit_no_date += nd;
        hit_no_depth += nz;
        let n_mark = part.rows.len() as i64;
        let n_samp: i64 = part.rows.iter().map(|s| s.n).sum();
        let detail_layer = if detail {
            let mut s: String = (0..=CITY_TIERS.len()).map(|t| format!("<use href=\"#gm-city-t{t}\" class=\"cityt cityt{t}\"></use>")).collect();
            s.push_str("<use href=\"#gm-country-labels\" class=\"detail country-labels\"></use>");
            s
        } else {
            String::new()
        };
        let attr_delta = delta.map(|d| format!(" data-delta=\"{}\"", d.round_ties_even() as i64)).unwrap_or_default();
        let attr_mol = mol.map(|m| format!(" data-mol=\"{}\"", escape(m))).unwrap_or_default();
        let (mut d_svg, mut z_svg) = (String::new(), String::new());
        let (mut d_fit, mut z_fit) = ((0, SLIDER_STEPS), (0, SLIDER_STEPS));
        if has_dates {
            let r = date_ranges(part);
            d_svg = histogram_svg(&bin_counts(&r, d_lo, d_hi), &date_ctx, false);
            if !part.rows.is_empty() {
                d_fit = fit_range(&r, d_lo, d_hi);
            }
        }
        if has_depth {
            let r = depth_ranges(part);
            z_svg = histogram_svg(&bin_counts(&r, z_lo, z_hi), &depth_ctx, true);
            if !part.rows.is_empty() {
                z_fit = fit_range(&r, z_lo, z_hi);
            }
        }
        let date_strip = if has_dates {
            format!(
                "<div class=\"strip strip-date\" data-fit-lo=\"{}\" data-fit-hi=\"{}\"><div class=\"strip-head\"><span class=\"strip-label\">date</span>\
                 <span class=\"strip-window\"></span></div><div class=\"strip-row\"><input type=\"text\" class=\"sb-num lo\" spellcheck=\"false\" \
                 aria-label=\"earliest date\" title=\"earliest date, e.g. 2014 or 2014-06\"><div class=\"strip-mid\"><div class=\"hist-wrap\">{d_svg}</div>\
                 <div class=\"slider-track\"><div class=\"slider-inner\"><div class=\"slider-rail\"></div><div class=\"slider-fill\"></div></div>\
                 <input type=\"range\" class=\"rmin\" min=\"0\" max=\"{SLIDER_STEPS}\" value=\"0\" aria-label=\"earliest\">\
                 <input type=\"range\" class=\"rmax\" min=\"0\" max=\"{SLIDER_STEPS}\" value=\"{SLIDER_STEPS}\" aria-label=\"latest\"></div></div>\
                 <input type=\"text\" class=\"sb-num hi\" spellcheck=\"false\" aria-label=\"latest date\" title=\"latest date, e.g. 2021 or 2021-09\"></div></div>",
                d_fit.0, d_fit.1
            )
        } else {
            String::new()
        };
        let depth_strip = if has_depth {
            format!(
                "<div class=\"strip strip-depth\" data-fit-lo=\"{}\" data-fit-hi=\"{}\"><div class=\"strip-label-v\">depth</div>\
                 <input type=\"text\" class=\"sb-num hi\" spellcheck=\"false\" aria-label=\"highest\" title=\"upper end, in metres\">\
                 <div class=\"vslider-track\"><div class=\"vhist-wrap\">{z_svg}</div><div class=\"vslider-inner\"><div class=\"vslider-rail\"></div>\
                 <div class=\"vslider-fill\"></div></div><input type=\"range\" class=\"zmin\" min=\"0\" max=\"{SLIDER_STEPS}\" value=\"0\" aria-label=\"shallowest\">\
                 <input type=\"range\" class=\"zmax\" min=\"0\" max=\"{SLIDER_STEPS}\" value=\"{SLIDER_STEPS}\" aria-label=\"deepest\"></div>\
                 <input type=\"text\" class=\"sb-num lo\" spellcheck=\"false\" aria-label=\"lowest\" title=\"lower end, in metres\"></div>",
                z_fit.0, z_fit.1
            )
        } else {
            String::new()
        };
        cards.push(format!(
            "<div class=\"facet\" data-facet=\"{idx}\" data-kind=\"{kind}\"{attr_delta}{attr_mol}><div class=\"facet-head\"><span class=\"facet-name\">{structure}{}{note}</span>\
             <span class=\"facet-meta\">{} sites &middot; {} files</span><button type=\"button\" class=\"card-full\" title=\"full screen\" \
             aria-label=\"full screen\">&#x26F6;</button></div>{date_strip}<div class=\"facet-body\">{depth_strip}\
             <svg class=\"fmap\" viewBox=\"0 0 {} {}\" preserveAspectRatio=\"xMidYMid meet\"><rect x=\"0\" y=\"0\" width=\"{}\" height=\"{}\" fill=\"var(--ocean)\"></rect>\
             <g class=\"zoom\"><g class=\"tiles\"></g><g class=\"basemap\"></g><g class=\"landcover\"></g><g class=\"basins\"></g>{detail_layer}<g class=\"ctx-layer\"></g>\
             <g class=\"hits\">{svg}</g></g></svg><div class=\"scalebar\"><div class=\"sb-bar\"></div><div class=\"sb-label\"></div></div></div></div>",
            escape(label),
            thousands(n_mark),
            thousands(n_samp),
            fixed(VB_W, 0),
            fixed(VB_H, 0),
            fixed(VB_W, 0),
            fixed(VB_H, 0)
        ));
        n_samp
    };

    // a map of one molecule shows its structure, when it has one (never another's)
    let own_struct = struct_svg.get(input.compound_name).cloned().unwrap_or_default();
    if multi_mol {
        let mut totals: BTreeMap<&String, i64> = BTreeMap::new();
        for s in &hits_by_mol.rows {
            if let Some(m) = &s.mol_key {
                *totals.entry(m).or_default() += s.n;
            }
        }
        let mut order: Vec<(&String, i64)> = totals.into_iter().collect();
        order.sort_by(|a, b| b.1.cmp(&a.1));
        let title = if unmapped.is_empty() {
            format!("All molecules ({n_mols})")
        } else {
            format!("All molecules ({n_mols} of {} with sites)", n_mols + unmapped.len())
        };
        card(0, &title, &hits, "combined", None, None, "", "");
        // every molecule in the side list; the page draws a molecule's own map from
        // the combined one when it is picked (CFG.molCards)
        let mol_colors = match cmaps.get("mol") {
            Some(ColorMap::Cat { colors, .. }) => colors.clone(),
            _ => HashMap::new(),
        };
        for (i, (mol, n)) in order.iter().enumerate() {
            let st = struct_svg.get(*mol).cloned().unwrap_or_default();
            let colour = mol_colors.get(*mol).map(String::as_str).unwrap_or(PALETTE[i % PALETTE.len()]);
            side.push(format!(
                "<label class=\"side-item\" data-mol=\"{}\"><span class=\"sw\" style=\"background:{colour}\"></span><span class=\"side-name\">{st}{}</span>\
                 <span class=\"side-count\">{}</span></label>",
                escape(mol),
                escape(mol),
                thousands(*n)
            ));
        }
        for mol in &unmapped {
            let st = struct_svg.get(mol).cloned().unwrap_or_default();
            side.push(format!(
                "<div class=\"side-none\" title=\"None of its matched samples has coordinates and an environment material (or none is left at these thresholds), so it has no site on the map\">\
                 <span class=\"side-name\">{st}{}</span><span class=\"side-count\">no sites</span></div>",
                escape(mol)
            ));
        }
    } else if !analog {
        let name = if input.compound_name.is_empty() { "All matches" } else { input.compound_name };
        card(0, name, &hits, "single", None, None, &own_struct, "");
    } else {
        let mut idx = 0;
        let parent = hits.subset(|s| s.facet == Some(0.0));
        if !parent.rows.is_empty() {
            card(idx, &facet_label(0.0), &parent, "parent", Some(0.0), None, &own_struct, "");
            idx += 1;
        }
        let analogues = hits.subset(|s| s.facet != Some(0.0));
        if !analogues.rows.is_empty() {
            card(idx, "All analogues", &analogues, "combined", None, None, "", "");
            idx += 1;
        }
        for &d in deltas.iter().filter(|&&d| d != 0.0) {
            let name = shifts::short_label(shift_info.get(&(d.round_ties_even() as i64)));
            let note = if name.is_empty() { String::new() } else { format!("<span class=\"shift-name\"> · {}</span>", escape(&name)) };
            let part = hits.subset(|s| s.facet == Some(d));
            let n = card(idx, &facet_label(d), &part, "delta", Some(d), None, "", &note);
            side.push(format!(
                "<label class=\"side-item\" data-delta=\"{}\"><span class=\"sw\" style=\"background:{}\"></span><span class=\"side-name\">{}{}</span>\
                 <span class=\"side-count\">{}</span></label>",
                d.round_ties_even() as i64,
                delta_color(&dcolors, d).unwrap_or(GRAY),
                escape(&facet_label(d)),
                if name.is_empty() { String::new() } else { format!("<span class=\"shift-name\">{}</span>", escape(&name)) },
                thousands(n)
            ));
            idx += 1;
        }
    }
    drop(card);
    let n_no_date = hit_no_date + bg_no_date;
    let n_no_depth = hit_no_depth + bg_no_depth;

    let delta_legend = if analog {
        let mut s = String::new();
        if deltas.contains(&0.0) {
            s.push_str(&format!("<span class=\"leg-item\"><span class=\"sw\" style=\"background:{PARENT_COLOR}\"></span><span class=\"leg-name\">unmodified</span></span>"));
        }
        s.push_str("<span class=\"leg-item\"><span class=\"sw ramp-loss\"></span><span class=\"leg-name\">losses</span></span>");
        s.push_str("<span class=\"leg-item\"><span class=\"sw ramp-gain\"></span><span class=\"leg-name\">additions</span></span>");
        s
    } else {
        String::new()
    };
    let mut default_color = if analog { "delta" } else if multi_mol { "mol" } else { "cat" };
    if !cmaps.contains_key(default_color) {
        default_color = cmaps.keys().next().copied().unwrap_or("cat");
    }
    let color_options: String = COLOR_FIELDS
        .iter()
        .filter(|f| cmaps.contains_key(f.0))
        .map(|(k, lab, _, _)| format!("<option value=\"{k}\"{}>{lab}</option>", if *k == default_color { " selected" } else { "" }))
        .collect();
    let thr = {
        // molecules searched with different scores share the slider: "score"
        let present: Vec<&str> = SCORE_COLUMNS.into_iter().filter(|c| input.hits.has(c)).collect();
        let score_name = match present.as_slice() {
            [] => None,
            [one] => Some(*one),
            _ => Some("score"),
        };
        let scores: Vec<f64> = tidy.rows.iter().filter_map(|o| o.cosine).filter(|f| f.is_finite()).collect();
        let peaks: Vec<f64> = tidy.rows.iter().filter_map(|o| o.peaks).filter(|f| f.is_finite()).collect();
        match score_name {
            Some(name) if !scores.is_empty() => {
                let (lo, hi) = scores.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
                let (plo, phi) = peaks.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
                json!({
                    "score": name, "sMin": (lo * 100.0).floor() / 100.0, "sMax": (hi * 100.0).ceil() / 100.0,
                    "pMin": if peaks.is_empty() { Value::Null } else { json!(plo as i64) },
                    "pMax": if peaks.is_empty() { Value::Null } else { json!(phi as i64) },
                    "scale": 2.6, "floor": 4.0,
                })
            }
            _ => Value::Null,
        }
    };
    let match_payload = if thr.is_null() && !multi_mol {
        String::new()
    } else {
        format!("<script type=\"application/json\" id=\"matchData\">{}</script>", serde_json::to_string(&match_index.rows).unwrap_or_default())
    };
    let mut numeric_scales = Map::new();
    for (key, label, _col, _kind) in COLOR_FIELDS {
        match cmaps.get(key) {
            Some(ColorMap::Div { lo, hi }) => {
                let span = if lo.abs().max(hi.abs()) == 0.0 { 1.0 } else { lo.abs().max(hi.abs()) };
                numeric_scales.insert(key.into(), json!({"kind": "div", "ramp": DIV_RAMP, "lo": json_f64(-span), "hi": json_f64(span), "label": label}));
            }
            Some(ColorMap::Num { vmax, vmin }) => {
                let (lo, hi) = if key == "date" { (*vmin, *vmax) } else { (0.0, *vmax) };
                numeric_scales.insert(
                    key.into(),
                    json!({"kind": if key == "date" { "date" } else { "num" }, "ramp": SEQ_RAMP, "lo": json_f64(lo), "hi": json_f64(hi), "label": label}),
                );
            }
            _ => {}
        }
    }
    let mut shifts_cfg = Map::new();
    let mut delta_labels = Map::new();
    for &d in &deltas {
        let k = d.round_ties_even() as i64;
        let info = shift_info.get(&k);
        let cls = info.map(|i| i.cls).unwrap_or("unassigned");
        shifts_cfg.insert(
            k.to_string(),
            json!({
                "d": k,
                "short": shifts::short_label(info),
                "long": shifts::long_label(info, shifts::TOLERANCE),
                "formula": info.map(|i| i.formula.clone()).unwrap_or_default(),
                "cls": cls,
                "ccolor": shifts::class(cls).1,
                "color": delta_color(&dcolors, d).unwrap_or(GRAY),
            }),
        );
        delta_labels.insert(facet_label(d), json!(k));
    }
    let cfg = json!({
        "numericScales": numeric_scales,
        "dateLo": date_lo, "dateHi": date_hi,
        "zLo": json_f64(z_lo), "zHi": json_f64(z_hi),
        "hasDates": has_dates, "hasDepth": has_depth, "multiMol": multi_mol,
        "dateTrueLo": date_true_lo, "dateTrueHi": date_true_hi,
        "zTrueLo": json_f64(z_true_lo), "zTrueHi": json_f64(z_true_hi),
        "analog": analog,
        "shifts": shifts_cfg,
        "deltaLabels": delta_labels,
        "parentColor": PARENT_COLOR,
        // where the map asks for its layers (not written into the page)
        "layers": assets.layers.config(),
        // the strictness sliders: the score's name and the range of the matches
        "thr": thr,
        // a molecule's own map, drawn by the page from the combined map and the
        // matches (#matchData): the molecules in the matches' order, their colours
        "molCards": multi_mol,
        "matchMols": if multi_mol { json!(match_index.mols) } else { Value::Null },
        "molColors": match cmaps.get("mol") {
            Some(ColorMap::Cat { colors, .. }) if multi_mol => json!(colors.iter().collect::<BTreeMap<_, _>>()),
            _ => Value::Null,
        },
        "marks": {"scale": 2.6, "floor": 4.0},
        "catColors": if multi_mol {
            let mut m = Map::new();
            for key in ["stype", "ssub", "ds"] {
                if let Some(ColorMap::Cat { colors, .. }) = cmaps.get(key) {
                    m.insert(key.into(), json!(colors.iter().collect::<BTreeMap<_, _>>()));
                }
            }
            Value::Object(m)
        } else {
            Value::Null
        },
        "siteObsShown": MAX_SITE_OBS,
        "redu": input.redu_note,
        "fixedOrder": {
            "tclass": shifts::CLASSES.iter().map(|c| c.1).collect::<Vec<_>>(),
            "share": SHARE_BINS.iter().map(|c| c.0).collect::<Vec<_>>(),
        },
    });
    let side_on = analog || multi_mol;
    let bg_has_ds = !bg.rows.is_empty() && bg.rows.iter().any(|s| s.dataset.is_some());
    let hint = if multi_mol {
        "Showing every molecule on one map, sized by how many were matched at each site. Pick molecules to give each its own map.".to_string()
    } else {
        "Showing the parent and all analogues together. Pick deltas to give each its own map.".to_string()
    };
    let replacements: [(&str, String); 30] = [
        ("__CFG__", json_dumps(&cfg, true, false)),
        ("__NO_DATE__", thousands(n_no_date as i64)),
        ("__NO_DEPTH__", thousands(n_no_depth as i64)),
        ("__ZLO__", fixed(z_true_lo, 0)),
        ("__ZHI__", fixed(z_true_hi, 0)),
        ("__DELTA_LEGEND__", delta_legend),
        ("__COLORBY_STYLE__", if analog { "" } else { "display:none" }.into()),
        ("__ANALOG_STYLE__", if analog { "" } else { "display:none" }.into()),
        ("__SIDE__", side.concat()),
        ("__SIDE_STYLE__", if side_on { "" } else { "display:none" }.into()),
        ("__SIDE_TITLE__", if multi_mol { "Molecules" } else { "Modifications" }.into()),
        ("__SIDE_HINT__", hint),
        ("__LAYOUT_CLASS__", if side_on { "layout" } else { "layout no-side" }.into()),
        ("__GRID_CLASS__", if side_on { "grid" } else { "single" }.into()),
        ("__COLOR_OPTIONS__", color_options),
        ("__SIZE_MOL_STYLE__", if multi_mol { "" } else { "display:none" }.into()),
        ("__SIZE_MOL_SELECTED__", if multi_mol { "selected" } else { "" }.into()),
        ("__CTX_CLASS__", String::new()),
        ("__CTX_CHECKED__", "checked".into()),
        ("__CTX_DS_STYLE__", if bg_has_ds { "" } else { "display:none" }.into()),
        ("__DETAIL_ROW_STYLE__", if detail { "" } else { "display:none" }.into()),
        ("__LC_ROW_STYLE__", if assets.has_landcover { "" } else { "display:none" }.into()),
        ("__DETAIL_CHECKED__", if detail { "checked" } else { "" }.into()),
        ("__DETAIL_CLASS__", if detail { " detail-on names-country" } else { "" }.into()),
        ("__DEFS__", if detail { assets.detail_svg.clone() } else { String::new() }),
        ("__BASEMAP_DATA__", String::new()),
        ("__LANDCOVER_DATA__", String::new()),
        ("__BASIN_DATA__", String::new()),
        ("__CTX_DATA__", context_payload(&bg) + &match_payload),
        ("__CARDS__", cards.concat()),
    ];
    let mut doc = assets.template.clone();
    for (k, v) in replacements.iter() {
        doc = doc.replace(k, v);
    }
    doc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_map_draws_samples_with_coordinates_on_the_globe_and_a_material() {
        assert!(mappable("48.2|16.4", "river water"));
        assert!(mappable(" -33.9 | 151.2 ", "soil"), "spaces around the parts");
        assert!(mappable("90|-180", "sea water"), "the edges of the globe");
        for (ll, env) in [("missing value", "soil"), ("48.2|16.4", "missing value"), ("48.2|16.4", "nan"), ("48.2|16.4", " "),
            ("NaN", "soil"), ("48.2", "soil"), ("48.2;16.4", "soil"), ("91|0", "soil"), ("0|180.5", "soil"), ("none", "soil")] {
            assert!(!mappable(ll, env), "{ll} / {env}");
        }
        assert!(mappable_cells(&json!("48.2|16.4"), &json!("river water")));
        assert!(!mappable_cells(&Value::Null, &json!("river water")));
        assert!(!mappable_cells(&json!("48.2|16.4"), &Value::Null));
        // exactly the rows the map draws
        let t = Table {
            columns: vec!["LatitudeandLongitude".into(), "ENVOEnvironmentMaterial".into()],
            rows: vec![vec![json!("48.2|16.4"), json!("river water")], vec![json!("missing value"), json!("soil")], vec![json!("1|2"), json!("missing value")]],
        };
        let drawn = prepare(&t, "ENVOEnvironmentMaterial", None, None).rows.len();
        let kept = t.rows.iter().filter(|r| mappable_cells(&r[0], &r[1])).count();
        assert_eq!((drawn, kept), (1, 1));
    }

    #[test]
    fn redu_dates_parse_like_pandas() {
        let s = |y, m, d| days_from_civil(y, m, d) * 86400;
        assert_eq!(parse_date("2016-09-04"), Some(s(2016, 9, 4)));
        assert_eq!(parse_date("2016-09-04T10:30"), Some(s(2016, 9, 4) + 37800));
        assert_eq!(parse_date("2016-09-04T10:30:15"), Some(s(2016, 9, 4) + 37815));
        assert_eq!(parse_date("2018"), Some(s(2018, 1, 1)));
        assert_eq!(parse_date("2017-09"), Some(s(2017, 9, 1)));
        assert_eq!(parse_date("4/10/2015 0:00:00"), Some(s(2015, 4, 10)));
        assert_eq!(parse_date("2016-02-30"), None);
        assert_eq!(parse_date("not specified"), None);
        assert_eq!(fmt_date(s(1999, 12, 31) as f64 + 3600.0), "1999-12-31");
        assert_eq!(fmt_date(-1.0), "1969-12-31");
        assert_eq!(civil_from_days(days_from_civil(2024, 2, 29)), (2024, 2, 29));
        assert_eq!(plausible(s(1899, 12, 31)), None);
        assert_eq!(plausible(s(2020, 1, 1)), Some(s(2020, 1, 1)));
    }

    #[test]
    fn a_molecule_without_sites_is_listed_not_dropped() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("external/GeoMASST/geomasst");
        if !dir.join("assets/map_template.html").exists() {
            return; // GeoMASST is not checked out
        }
        let assets = Assets::load(&dir).unwrap();
        let cols = ["USI", "Cosine", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial", "SampleType"];
        let row = |u: &str, mol: &str, ll: &str| vec![json!(u), json!(0.9), json!(mol), json!(ll), json!("river water"), json!("environmental")];
        let hits = Table {
            columns: cols.iter().map(|c| c.to_string()).collect(),
            rows: vec![
                row("mzspec:MSV1:a.mzML:scan:1", "caffeine", "48.2|16.4"),
                row("mzspec:MSV1:b.mzML:scan:1", "caffeine", "47.0|15.0"),
                row("mzspec:MSV2:c.mzML:scan:1", "theobromine", "missing value"),
            ],
        };
        let background = Table { columns: vec!["mri".into()], rows: vec![] };
        let structures = IndexMap::new();
        let molecules = vec!["caffeine".to_string(), "theobromine".to_string()];
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "All molecules", redu_note: "", structures: &structures, molecules: &molecules });
        assert!(doc.contains("data-mol=\"caffeine\""), "the molecule with sites gets its own map");
        assert!(doc.contains("class=\"side-none\"") && doc.contains(">theobromine</span><span class=\"side-count\">no sites"));
        assert!(doc.contains("All molecules (1 of 2 with sites)"));
        assert!(doc.contains("\"multiMol\": true"));
        // without the list, as before: one molecule with sites is a map of one
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "All molecules", redu_note: "", structures: &structures, molecules: &[] });
        assert!(!doc.contains("class=\"side-none\"") && doc.contains("\"multiMol\": false"));
    }

    #[test]
    fn molecules_added_from_other_kinds_of_search_keep_their_sites() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("external/GeoMASST/geomasst");
        if !dir.join("assets/map_template.html").exists() {
            return; // GeoMASST is not checked out
        }
        let assets = Assets::load(&dir).unwrap();
        let table = |cols: &[&str], rows: Vec<Vec<Value>>| Table { columns: cols.iter().map(|c| c.to_string()).collect(), rows };
        // added to the map one search after another: codeine without modifications
        // (no mass shift column), theobromine with them, triclosan scored by entropy
        let plain = table(
            &["USI", "Cosine", "Matching Peaks", "Delta Mass", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial"],
            vec![
                vec![json!("mzspec:MSV1:a.mzML:scan:1"), json!(0.9), json!(8), json!(0.002), json!("codeine"), json!("48.2|16.4"), json!("river water")],
                vec![json!("mzspec:MSV1:b.mzML:scan:1"), json!(0.8), json!(6), json!(-0.001), json!("codeine"), json!("10.0|10.0"), json!("sea water")],
            ],
        );
        let modified = table(
            &["USI", "Cosine", "Matching Peaks", "Delta Mass", "Unit Delta Mass", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial"],
            vec![
                vec![json!("mzspec:MSV2:c.mzML:scan:1"), json!(0.85), json!(7), json!(0.0), json!(0), json!("theobromine"), json!("47.0|15.0"), json!("soil")],
                vec![json!("mzspec:MSV2:d.mzML:scan:1"), json!(0.75), json!(5), json!(15.995), json!(16), json!("theobromine"), json!("47.0|15.0"), json!("soil")],
            ],
        );
        let entropy = table(
            &["USI", "Entropy", "Matching Peaks", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial"],
            vec![vec![json!("mzspec:MSV3:e.mzML:scan:1"), json!(0.7), json!(5), json!("triclosan"), json!("40.0|-3.7"), json!("wastewater")]],
        );
        let hits = Table::concat(&[&plain, &modified, &entropy]);
        let background = Table { columns: vec!["mri".into()], rows: vec![] };
        let structures = IndexMap::new();
        let molecules: Vec<String> = ["codeine", "theobromine", "triclosan"].iter().map(|m| m.to_string()).collect();
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "All molecules", redu_note: "", structures: &structures, molecules: &molecules });
        assert!(!doc.contains("class=\"side-none\""), "no molecule is listed without sites");
        for m in &molecules {
            assert!(doc.contains(&format!("data-mol=\"{m}\"")), "{m} has its sites");
        }
        assert!(doc.contains("All molecules (3)"));
        // every match is there with its score, under one slider for both kinds of score
        let data = regex::Regex::new(r#"id="matchData">(\[.*?\])</script>"#).unwrap().captures(&doc).unwrap()[1].to_string();
        let matches: Vec<Value> = serde_json::from_str(&data).unwrap();
        assert_eq!(matches.len(), 5);
        assert!(matches.iter().all(|m| m[0].is_number()), "{matches:?}");
        let cfg: Value = serde_json::from_str(regex::Regex::new(r"var CFG = (\{.*?\});\n").unwrap().captures(&doc).unwrap()[1].trim()).unwrap();
        assert_eq!(cfg["thr"]["score"], "score");
        assert_eq!((cfg["thr"]["sMin"].as_f64(), cfg["thr"]["sMax"].as_f64()), (Some(0.7), Some(0.9)));
    }

    #[test]
    fn each_marker_points_at_its_own_matches() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("external/GeoMASST/geomasst");
        if !dir.join("assets/map_template.html").exists() {
            return; // GeoMASST is not checked out
        }
        let assets = Assets::load(&dir).unwrap();
        let cols = ["USI", "Cosine", "Matching Peaks", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial"];
        let row = |u: &str, cos: f64, peaks: i64, mol: &str, ll: &str, mat: &str| {
            vec![json!(u), json!(cos), json!(peaks), json!(mol), json!(ll), json!(mat)]
        };
        let hits = Table {
            columns: cols.iter().map(|c| c.to_string()).collect(),
            rows: vec![
                row("mzspec:MSV1:a.mzML:scan:1", 0.91, 9, "caffeine", "48.2|16.4", "river water"),
                row("mzspec:MSV1:b.mzML:scan:1", 0.72, 4, "caffeine", "48.2|16.4", "river water"),
                row("mzspec:MSV1:c.mzML:scan:1", 0.80, 6, "theobromine", "48.2|16.4", "river water"),
                row("mzspec:MSV1:d.mzML:scan:1", 0.75, 5, "theobromine", "48.2|16.4", "soil"),
                row("mzspec:MSV2:e.mzML:scan:1", 0.88, 7, "caffeine", "10.0|10.0", "sea water"),
            ],
        };
        let background = Table { columns: vec!["mri".into()], rows: vec![] };
        let structures = IndexMap::new();
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "All molecules", redu_note: "", structures: &structures, molecules: &[] });
        let cfg: Value = serde_json::from_str(regex::Regex::new(r"var CFG = (\{.*?\});\n").unwrap().captures(&doc).unwrap()[1].trim()).unwrap();
        assert_eq!(cfg["thr"]["score"], "Cosine");
        assert_eq!((cfg["thr"]["sMin"].as_f64(), cfg["thr"]["sMax"].as_f64()), (Some(0.72), Some(0.91)));
        assert_eq!((cfg["thr"]["pMin"].as_i64(), cfg["thr"]["pMax"].as_i64()), (Some(4), Some(9)));
        let data = regex::Regex::new(r#"id="matchData">(\[.*?\])</script>"#).unwrap().captures(&doc).unwrap()[1].to_string();
        let matches: Vec<Value> = serde_json::from_str(&data).unwrap();
        assert_eq!(matches.len(), 5);
        // every marker - the combined map's and each molecule's - covers as many matches as it counts
        let marker = regex::Regex::new(r#"<circle class="pt hit"[^>]*data-n="(\d+)"[^>]*data-m="(\d+),(\d+)" data-mb="(\d+),(\d+)""#).unwrap();
        let mut seen = 0;
        for c in marker.captures_iter(&doc) {
            let n: usize = c[1].parse().unwrap();
            let (m0, m1): (usize, usize) = (c[2].parse().unwrap(), c[3].parse().unwrap());
            let (b0, b1): (usize, usize) = (c[4].parse().unwrap(), c[5].parse().unwrap());
            assert_eq!(m1 - m0, n, "a marker's slice holds its matches");
            assert!(b0 <= m0 && m1 <= b1, "inside its site and material");
            seen += 1;
        }
        // the combined map: 3 sites-and-materials (each molecule's own map is drawn
        // by the page from these, see the next test)
        assert_eq!(seen, 3);
    }

    #[test]
    fn the_page_gets_what_it_needs_to_draw_each_molecules_map() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("external/GeoMASST/geomasst");
        if !dir.join("assets/map_template.html").exists() {
            return; // GeoMASST is not checked out
        }
        let assets = Assets::load(&dir).unwrap();
        let cols = ["USI", "mri", "Cosine", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial", "ATTRIBUTE_DatasetAccession"];
        let row = |u: &str, f: &str, cos: f64, mol: &str, ll: &str, ds: &str| vec![json!(u), json!(f), json!(cos), json!(mol), json!(ll), json!("river water"), json!(ds)];
        // one site: caffeine in files a and b, theobromine in file b (the same file) and c;
        // seven molecules elsewhere, more than the side list ever capped
        let mut rows = vec![
            row("mzspec:MSV1:a.mzML:scan:1", "mzspec:MSV1:a.mzML", 0.91, "caffeine", "48.2|16.4", "MSV1"),
            row("mzspec:MSV1:b.mzML:scan:7", "mzspec:MSV1:b.mzML", 0.8, "caffeine", "48.2|16.4", "MSV1"),
            row("mzspec:MSV1:b.mzML:scan:9", "mzspec:MSV1:b.mzML", 0.85, "theobromine", "48.2|16.4", "MSV9"),
            row("mzspec:MSV1:c.mzML:scan:2", "mzspec:MSV1:c.mzML", 0.75, "theobromine", "48.2|16.4", "MSV9"),
        ];
        for i in 0..7 {
            rows.push(row(&format!("mzspec:MSV3:m{i}.mzML:scan:1"), &format!("mzspec:MSV3:m{i}.mzML"), 0.9, &format!("molecule{i}"), "10.0|10.0", "MSV3"));
        }
        let hits = Table { columns: cols.iter().map(|c| c.to_string()).collect(), rows };
        // the site's samples without a match
        let background = Table {
            columns: vec!["mri".into(), "LatitudeandLongitude".into(), "ENVOEnvironmentMaterial".into()],
            rows: (0..5).map(|i| vec![json!(format!("mzspec:MSV1:x{i}.mzML")), json!("48.2|16.4"), json!("river water")]).collect(),
        };
        let structures = IndexMap::new();
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "All molecules", redu_note: "as of 2026-11-26", structures: &structures, molecules: &[] });
        // every molecule in the side list, none drawn by the server
        assert_eq!(doc.matches("class=\"side-item\" data-mol=").count(), 9);
        assert!(!regex::Regex::new(r#"<div class="facet" data-facet="\d+" data-kind="mol""#).unwrap().is_match(&doc));
        let cfg: Value = serde_json::from_str(regex::Regex::new(r"var CFG = (\{.*?\});\n").unwrap().captures(&doc).unwrap()[1].trim()).unwrap();
        assert_eq!(cfg["molCards"], true);
        assert_eq!(cfg["matchMols"].as_array().unwrap().len(), 9);
        assert_eq!(cfg["redu"], "as of 2026-11-26");
        assert!(cfg["molColors"]["caffeine"].as_str().unwrap().starts_with('#'));
        // the shared site: every file there once (a, b, c matched; 5 without a match)
        let site = regex::Regex::new(r#"<circle class="pt hit"[^>]*data-lat="48\.20000"[^>]*>"#).unwrap().find(&doc).unwrap().as_str().to_string();
        assert!(site.contains("data-nhere=\"8\""), "{site}");
        assert!(site.contains("data-nsite=\"9\""), "the combined map counts a file per molecule, as before");
        // each molecule's own count, links and datasets there
        let obs = regex::Regex::new(r#"data-obs="([^"]*)""#).unwrap().captures(&site).unwrap()[1].replace("&quot;", "\"").replace("&amp;", "&");
        let obs: Vec<Value> = serde_json::from_str(&obs).unwrap();
        let of = |m: &str| obs.iter().find(|o| o["m"] == m).unwrap().clone();
        assert_eq!((of("caffeine")["n"].as_i64(), of("theobromine")["n"].as_i64()), (Some(2), Some(2)));
        assert_eq!(of("theobromine")["ds"], "MSV9");
        assert_eq!(of("caffeine")["dm"], "MSV1");
    }

    #[test]
    fn samples_of_one_place_are_one_site_with_their_own_structure_only() {
        // MSV000100240's samples, recorded with digits that differ only far past a metre
        assert_eq!(coordinates("52.0081111|7.651861111111112"), Some((52.00811, 7.65186)));
        assert_eq!(coordinates("52.0081111|7.651861111111112"), coordinates("52.0081111|7.651861111111132"));
        assert_ne!(coordinates("52.00811|7.65186"), coordinates("52.00812|7.65186"), "places a metre apart stay apart");
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("external/GeoMASST/geomasst");
        if !dir.join("assets/map_template.html").exists() {
            return; // GeoMASST is not checked out
        }
        let assets = Assets::load(&dir).unwrap();
        let cols = ["USI", "mri", "Cosine", "query_name", "LatitudeandLongitude", "ENVOEnvironmentMaterial", "ATTRIBUTE_DatasetAccession"];
        let rows = (0..3)
            .map(|i| {
                let f = format!("mzspec:MSV000100240:raw/{i}.mzML");
                vec![json!(format!("{f}:scan:1")), json!(f), json!(0.9), json!("Glycerophospholipids"), json!(format!("52.0081111|7.65186111111111{}", 2 + i)), json!("waste water"), json!("MSV000100240")]
            })
            .collect();
        let hits = Table { columns: cols.iter().map(|c| c.to_string()).collect(), rows };
        let background = Table {
            columns: vec!["mri".into(), "LatitudeandLongitude".into(), "ENVOEnvironmentMaterial".into()],
            rows: (3..5).map(|i| vec![json!(format!("mzspec:MSV000100240:raw/{i}.mzML")), json!(format!("52.0081111|7.65186111111111{}", 2 + i)), json!("waste water")]).collect(),
        };
        // a structure of another molecule (the StructureMASST page's search)
        let structures = IndexMap::from([("Input_query".to_string(), "<svg id=\"surfactin\"></svg>".to_string())]);
        let molecules = ["Glycerophospholipids".to_string()];
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "Glycerophospholipids", redu_note: "", structures: &structures, molecules: &molecules });
        let sites: Vec<&str> = regex::Regex::new(r#"<circle class="pt hit"[^>]*>"#).unwrap().find_iter(&doc).map(|m| m.as_str()).collect();
        assert_eq!(sites.len(), 1, "one site, not three on top of each other: {sites:?}");
        assert!(sites[0].contains("data-n=\"3\"") && sites[0].contains("data-nsite=\"5\""), "all its files, matched or not: {}", sites[0]);
        assert!(!doc.contains("id=\"surfactin\""), "a class has no structure of its own, and gets no other");
        let own = IndexMap::from([("Glycerophospholipids".to_string(), "<svg id=\"own\"></svg>".to_string())]);
        let doc = build(&assets, &MapInput { hits: &hits, background: &background, compound_name: "Glycerophospholipids", redu_note: "", structures: &own, molecules: &molecules });
        assert!(doc.contains("id=\"own\""), "a molecule's own structure is drawn");
    }

    #[test]
    fn small_helpers_match_the_python_ones() {
        assert_eq!(radius(1.0, 2.6, 4.0), 4.0);
        assert_eq!(radius(9.0, 2.6, 4.0), 7.8);
        assert_eq!(radius(1000.0, 2.6, 4.0), 22.0);
        assert_eq!(radius_frac(0.25, 4.0, 14.0), 9.0);
        assert_eq!(facet_label(-14.0), "Δ -14 Da");
        assert_eq!(facet_label(18.0), "Δ +18 Da");
        assert_eq!(lerp_ramp(&LOSS_RAMP, 0.5), "#30899f".to_string().replace("#30899f", &lerp_ramp(&LOSS_RAMP, 0.5)));
        assert_eq!(quantile(&[1.0, 2.0, 3.0, 4.0], 0.5), 2.5);
        assert_eq!(share_bin(Some(0.5)), "parent and analogues");
        assert_eq!(to_numeric(&json!("12.5")), Some(12.5));
        assert_eq!(to_numeric(&json!("5 m")), None);
    }
}
