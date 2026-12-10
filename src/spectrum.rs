//! A spectrum pasted into the search form, with its precursor m/z typed next to
//! it: its peaks read from the text as tools and web pages give them. It is
//! searched with FASST like a spectrum of an uploaded MGF file.
//!
//! What the text may hold:
//! - one peak per line, its m/z and intensity separated by spaces, tabs, commas or
//!   semicolons (a spreadsheet, MZmine, the peaks of an MGF, MSP or MassBank
//!   record); further columns, such as a relative intensity or an annotation, are
//!   left aside, and so are lines that do not begin with a number (headers);
//! - m/z:intensity pairs (MS-DIAL, MoNA), on one line or several;
//! - several peaks on a line separated by semicolons (NIST MSP: `57 999; 58 30`);
//! - one line of numbers alone, m/z and intensity in turn;
//! - JSON: `[[m/z, intensity], ...]` (GNPS), `[{"mz": .., "intensity": ..}]`, or an
//!   object with `peaks` (or `peaks_json`) and `precursor_mz` (the GNPS USI
//!   resolver's download).
//!
//! Numbers with decimal commas (`138,0662`, as a spreadsheet in German writes them)
//! are read as such when the peaks have no decimal points. The text may name the
//! precursor m/z (MGF `PEPMASS=`, MSP `PrecursorMZ:`, MassBank `MS$FOCUSED_ION:
//! PRECURSOR_M/Z`, SIRIUS `>parentmass`), which is searched when none is typed,
//! and the spectrum (MGF `NAME=`, MSP `Name:`, MassBank `CH$NAME:`, else a first
//! line `# name`).

use anyhow::{bail, Result};
use regex::Regex;
use serde_json::Value;
use std::sync::LazyLock;

/// Longest pasted text accepted (a few thousand peaks with their annotations).
pub const MAX_LEN: usize = 200_000;
/// Most peaks a pasted spectrum may have.
pub const MAX_PEAKS: usize = 2000;
/// Highest precursor m/z accepted.
pub const MAX_PRECURSOR_MZ: f64 = 10_000.0;

/// What a pasted text holds.
#[derive(Debug, Default, PartialEq)]
pub struct Pasted {
    /// [m/z, intensity] by m/z: the peaks with an m/z and an intensity above 0
    pub peaks: Vec<[f64; 2]>,
    /// the precursor m/z the text names
    pub precursor_mz: Option<f64>,
    /// the name the text gives the spectrum
    pub name: Option<String>,
    /// lines that begin like a peak, or JSON entries, that could not be read as one
    pub unread: usize,
    /// peaks left out for an m/z or an intensity of 0 or less
    pub empty: usize,
    /// how many spectra the text holds, where it says (MGF blocks, MSP records)
    pub spectra: usize,
}

/// A pasted spectrum as it is searched.
#[derive(Debug, PartialEq)]
pub struct Query {
    /// its result set's name: the text's name, else `Spectrum_<precursor m/z>`
    pub name: String,
    pub precursor_mz: f64,
    pub peaks: Vec<[f64; 2]>,
}

impl Query {
    /// Its id among the session's spectra (`SessionData::mgf_store`): the same
    /// spectrum pasted again is the same spectrum.
    pub fn id(&self) -> String {
        let peaks = serde_json::to_string(&self.peaks).unwrap_or_default();
        let digest = sha1_smol::Sha1::from(format!("{}|{peaks}", self.precursor_mz)).digest().to_string();
        format!("pasted:{}", &digest[..12])
    }
}

const NUMBER: &str = r"[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?";
static DOT_DECIMAL: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\d\.\d").unwrap());
static COMMA_DECIMAL: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(\d),(\d)").unwrap());
static DELIMITERS: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"[\s,;]+").unwrap());
/// a line of m/z:intensity pairs and nothing else
static PAIRS_LINE: LazyLock<Regex> = LazyLock::new(|| Regex::new(&format!(r"^(?:{NUMBER}\s*:\s*{NUMBER}[\s,;]*)+$")).unwrap());
static PAIR: LazyLock<Regex> = LazyLock::new(|| Regex::new(&format!(r"({NUMBER})\s*:\s*({NUMBER})")).unwrap());
static FIRST_NUMBER: LazyLock<Regex> = LazyLock::new(|| Regex::new(NUMBER).unwrap());
static THOUSANDS: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^\d{1,3}(?:,\d{3})+(?:\.\d*)?$").unwrap());

/// The pasted text and the precursor m/z typed next to it, as they are searched.
pub fn search_query(text: &str, typed_precursor: &str) -> Result<Query> {
    check_text(text)?;
    query(&read(text), typed_precursor)
}

/// What may be pasted at all: its length, and no control characters but line
/// breaks and tabs.
pub fn check_text(text: &str) -> Result<()> {
    if text.len() > MAX_LEN {
        bail!("The pasted spectrum is too long (max {MAX_LEN} characters).");
    }
    if text.chars().any(|c| c.is_control() && !matches!(c, '\n' | '\r' | '\t')) {
        bail!("The pasted spectrum contains control characters.");
    }
    Ok(())
}

/// The spectrum searched for what the text holds: its peaks, and the precursor
/// m/z typed (else the one the text names).
pub fn query(p: &Pasted, typed_precursor: &str) -> Result<Query> {
    if p.spectra > 1 {
        bail!("The pasted text holds {} spectra; paste one.", p.spectra);
    }
    if p.peaks.is_empty() {
        bail!("No peaks found in the pasted spectrum: give one peak per line, its m/z and intensity (e.g. 138.0662 1500).");
    }
    if p.peaks.len() > MAX_PEAKS {
        bail!("The pasted spectrum has {} peaks; at most {MAX_PEAKS} can be searched.", p.peaks.len());
    }
    let precursor_mz = match typed(typed_precursor)? {
        Some(mz) => mz,
        None => p.precursor_mz.ok_or_else(|| anyhow::anyhow!("Enter the precursor m/z of the pasted spectrum."))?,
    };
    if !(precursor_mz > 0.0 && precursor_mz <= MAX_PRECURSOR_MZ) {
        bail!("The precursor m/z must be above 0 and at most {MAX_PRECURSOR_MZ}.");
    }
    let name = match p.name.as_deref().map(named).filter(|n| !n.is_empty()) {
        Some(n) => n,
        None => format!("Spectrum_{}", precursor_mz.to_string().replace('.', "_")),
    };
    Ok(Query { name, precursor_mz, peaks: p.peaks.clone() })
}

/// The precursor m/z as typed (a decimal comma too), or None for an empty box.
pub fn typed(s: &str) -> Result<Option<f64>> {
    let s = s.trim();
    if s.is_empty() {
        return Ok(None);
    }
    let s = if s.contains('.') { s.to_string() } else { s.replacen(',', ".", 1) };
    let mz = crate::validate::number(&s, "The precursor m/z")?;
    if !(mz > 0.0 && mz <= MAX_PRECURSOR_MZ) {
        bail!("The precursor m/z must be above 0 and at most {MAX_PRECURSOR_MZ}.");
    }
    Ok(Some(mz))
}

/// A name from the text, cleaned as a batch file's names are.
fn named(s: &str) -> String {
    let n = crate::workflows::sanitize_batch_name(s.trim(), crate::workflows::Flavor::Shortcut);
    n.chars().take(80).collect()
}

/// Everything the text holds that this reads (see the module's notes).
pub fn read(text: &str) -> Pasted {
    let t = text.trim();
    let mut out = if t.starts_with('[') || t.starts_with('{') {
        read_json(t).filter(|p| !p.peaks.is_empty()).unwrap_or_else(|| read_lines(t))
    } else {
        read_lines(t)
    };
    let before = out.peaks.len();
    out.peaks.retain(|[mz, i]| *mz > 0.0 && *i > 0.0);
    out.empty += before - out.peaks.len();
    out.peaks.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

fn read_lines(text: &str) -> Pasted {
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut out = Pasted::default();
    let (mut comment_name, mut first) = (None, true);
    let (mut blocks, mut records) = (0, 0);
    let mut peak_lines: Vec<&str> = Vec::new();
    for line in text.split('\n').map(str::trim).filter(|l| !l.is_empty()) {
        let was_first = std::mem::replace(&mut first, false);
        if let Some(c) = line.strip_prefix('#') {
            if was_first && !c.trim().is_empty() {
                comment_name = Some(c.trim().to_string());
            }
            continue;
        }
        if starts_like_a_number(line) {
            peak_lines.push(line);
            continue;
        }
        let line = line.trim_start_matches('>'); // SIRIUS: >parentmass 195.0877
        let (key, value) = match line.find(['=', ':']) {
            Some(i) => (&line[..i], line[i + 1..].trim()),
            None => line.split_once(char::is_whitespace).map(|(k, v)| (k, v.trim())).unwrap_or((line, "")),
        };
        match key_of(key).as_str() {
            "PEPMASS" | "PRECURSORMZ" | "PARENTMASS" => {
                out.precursor_mz = out.precursor_mz.or_else(|| first_number(value));
            }
            "MSFOCUSEDION" => {
                if let Some(v) = value.strip_prefix("PRECURSOR_M/Z") {
                    out.precursor_mz = out.precursor_mz.or_else(|| first_number(v));
                }
            }
            "NAME" | "CHNAME" if out.name.is_none() && !value.is_empty() => out.name = Some(value.to_string()),
            "BEGIN" if value.eq_ignore_ascii_case("IONS") => blocks += 1,
            "NUMPEAKS" => records += 1,
            _ => {}
        }
    }
    out.name = out.name.or(comment_name);
    out.spectra = std::cmp::max(blocks, records);
    // decimal commas, where no peak has a decimal point (and they give peaks)
    if !peak_lines.iter().any(|l| DOT_DECIMAL.is_match(l)) && peak_lines.iter().any(|l| COMMA_DECIMAL.is_match(l)) {
        let pointed: Vec<String> = peak_lines.iter().map(|l| COMMA_DECIMAL.replace_all(l, "$1.$2").into_owned()).collect();
        let (peaks, unread) = read_peaks(&pointed);
        if !peaks.is_empty() {
            (out.peaks, out.unread) = (peaks, unread);
            return out;
        }
    }
    (out.peaks, out.unread) = read_peaks(&peak_lines);
    out
}

/// A line of peaks begins with a digit (or a point and a digit).
fn starts_like_a_number(line: &str) -> bool {
    let b = line.as_bytes();
    b[0].is_ascii_digit() || (b[0] == b'.' && b.get(1).is_some_and(u8::is_ascii_digit))
}

/// A header's key without case, spaces or signs: "Precursor_MZ" and "PRECURSOR M/Z" are PRECURSORMZ.
fn key_of(key: &str) -> String {
    key.chars().filter(char::is_ascii_alphanumeric).collect::<String>().to_ascii_uppercase()
}

fn first_number(s: &str) -> Option<f64> {
    FIRST_NUMBER.find(s).and_then(|m| number(m.as_str()))
}

fn number(s: &str) -> Option<f64> {
    s.parse::<f64>().ok().filter(|v| v.is_finite())
}

/// A line's numbers and words. A spreadsheet's cells (tab-separated) may write
/// a number with thousands separators (1,250.5).
fn tokens(line: &str) -> Vec<String> {
    let line = line.trim();
    if line.contains('\t') {
        let cells = line.split(['\t', ';']).map(str::trim).filter(|t| !t.is_empty());
        return cells.map(|t| if THOUSANDS.is_match(t) { t.replace(',', "") } else { t.to_string() }).collect();
    }
    DELIMITERS.split(line).filter(|t| !t.is_empty()).map(String::from).collect()
}

/// The first two numbers of a line: its m/z and intensity.
fn pair(line: &str) -> Option<[f64; 2]> {
    let t = tokens(line);
    Some([number(t.first()?)?, number(t.get(1)?)?])
}

/// The peaks of the lines that begin like one, and how many of them were not read.
fn read_peaks<S: AsRef<str>>(lines: &[S]) -> (Vec<[f64; 2]>, usize) {
    // one line of numbers alone, an even number of them: m/z and intensity in turn
    if let [line] = lines {
        let t = tokens(line.as_ref());
        if t.len() >= 4 && t.len() % 2 == 0 {
            if let Some(n) = t.iter().map(|s| number(s)).collect::<Option<Vec<f64>>>() {
                return (n.chunks(2).map(|c| [c[0], c[1]]).collect(), 0);
            }
        }
    }
    let (mut peaks, mut unread) = (Vec::new(), 0);
    for line in lines.iter().map(AsRef::as_ref) {
        if PAIRS_LINE.is_match(line) {
            peaks.extend(PAIR.captures_iter(line).filter_map(|c| Some([number(&c[1])?, number(&c[2])?])));
            continue;
        }
        let parts: Vec<&str> = line.split(';').map(str::trim).filter(|s| !s.is_empty()).collect();
        if parts.len() > 1 && parts.iter().all(|p| pair(p).is_some()) {
            peaks.extend(parts.iter().filter_map(|p| pair(p)));
            continue;
        }
        match pair(line) {
            Some(p) => peaks.push(p),
            None => unread += 1,
        }
    }
    (peaks, unread)
}

fn read_json(t: &str) -> Option<Pasted> {
    let v: Value = serde_json::from_str(t).ok()?;
    let mut out = Pasted::default();
    let list = match v {
        Value::Array(_) => v,
        Value::Object(o) => {
            let mut list = None;
            for (k, val) in o {
                match key_of(&k).as_str() {
                    "PRECURSORMZ" | "PEPMASS" => out.precursor_mz = out.precursor_mz.or_else(|| json_number(&val)),
                    "NAME" | "COMPOUNDNAME" => {
                        out.name = out.name.or_else(|| val.as_str().map(str::trim).filter(|s| !s.is_empty()).map(String::from))
                    }
                    "PEAKS" | "PEAKSJSON" if list.is_none() => {
                        list = Some(match val {
                            Value::String(s) => serde_json::from_str(&s).ok()?,
                            other => other,
                        })
                    }
                    _ => {}
                }
            }
            list?
        }
        _ => return None,
    };
    let Value::Array(items) = list else { return None };
    for it in items {
        let peak = match &it {
            Value::Array(a) if a.len() >= 2 => json_number(&a[0]).zip(json_number(&a[1])),
            Value::Object(o) => {
                let get = |keys: &[&str]| o.iter().find(|(k, _)| keys.contains(&key_of(k).as_str())).and_then(|(_, v)| json_number(v));
                get(&["MZ"]).zip(get(&["INTENSITY", "INT", "I"]))
            }
            _ => None,
        };
        match peak {
            Some((mz, i)) => out.peaks.push([mz, i]),
            None => out.unread += 1,
        }
    }
    Some(out)
}

fn json_number(v: &Value) -> Option<f64> {
    match v {
        Value::Number(n) => n.as_f64(),
        Value::String(s) => number(s.trim()),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CAFFEINE: [[f64; 2]; 3] = [[110.0713, 12.5], [138.0662, 100.0], [195.0877, 40.0]];

    fn peaks(text: &str) -> Vec<[f64; 2]> {
        read(text).peaks
    }

    #[test]
    fn peak_lists_are_read_as_tools_and_pages_give_them() {
        for text in [
            "138.0662 100\n110.0713 12.5\n195.0877 40",          // spaces, in any order
            "110.0713\t12.5\r\n138.0662\t100\r\n195.0877\t40\r\n", // a spreadsheet's tabs
            "m/z,intensity\n110.0713,12.5\n138.0662, 100\n195.0877,40", // CSV with a header
            "110.0713;12.5\n138.0662;100\n195.0877;40",
            "110.0713:12.5 138.0662:100 195.0877:40",               // MS-DIAL, MoNA
            "110.0713:12.5\n138.0662 : 100;195.0877:40",
            "110.0713 12.5; 138.0662 100; 195.0877 40",             // NIST MSP
            "110.0713 12.5 138.0662 100 195.0877 40",               // one line, in turn
            "110,0713\t12,5\n138,0662\t100\n195,0877\t40",          // decimal commas
            "110,0713;12,5\n138,0662;100\n195,0877;40",
            "[[110.0713, 12.5], [138.0662, 100], [195.0877, 40]]",  // GNPS
            "[{\"mz\": 110.0713, \"intensity\": 12.5}, {\"mz\": \"138.0662\", \"intensity\": 100}, {\"m/z\": 195.0877, \"i\": 40}]",
            "  .1100713e3 12.5\n138.0662 1e2\n195.0877 4E1 C8H11N4O2+ \"annotated\"",
        ] {
            let p = read(text);
            assert_eq!(p.peaks, CAFFEINE, "{text:?}");
            assert_eq!((p.unread, p.empty, p.spectra), (0, 0, 0), "{text:?}");
        }
        // integers separated by commas: no decimal commas
        assert_eq!(peaks("57,999\n85,500"), [[57.0, 999.0], [85.0, 500.0]]);
        // a spreadsheet's thousands separators; a comma that is none leaves its line unread
        let sheet = "m/z\tintensity\n110.0713\t1,250\n138.0662\t10,000.0\n195.0877\t4,000";
        assert_eq!(peaks(sheet), [[110.0713, 1250.0], [138.0662, 10000.0], [195.0877, 4000.0]]);
        let p = read("110.0713\t12.5\n138.0662\t1,00\n195.0877\t40");
        assert_eq!((p.peaks, p.unread), (vec![[110.0713, 12.5], [195.0877, 40.0]], 1));
        // a MassBank record: m/z, intensity, relative intensity
        assert_eq!(peaks("PK$PEAK: m/z int. rel.int.\n  110.0713 1250 125\n  138.0662 10000 999\n//"), [[110.0713, 1250.0], [138.0662, 10000.0]]);
    }

    #[test]
    fn records_give_the_precursor_and_the_name() {
        let mgf = "BEGIN IONS\nTITLE=x\nNAME=Caffeine [M+H]+\nPEPMASS=195.0877 1000\nCHARGE=1+\n110.0713 12.5\n138.0662 100\n195.0877 40\nEND IONS\n";
        let p = read(mgf);
        assert_eq!((p.peaks.as_slice(), p.precursor_mz, p.name.as_deref(), p.spectra), (&CAFFEINE[..], Some(195.0877), Some("Caffeine [M+H]+"), 1));
        let msp = "Name: Caffeine\nPrecursorMZ: 195.0877\nPrecursor_type: [M+H]+\nNum Peaks: 3\n110.0713 12.5\n138.0662 100\n195.0877 40\n";
        let p = read(msp);
        assert_eq!((p.peaks.as_slice(), p.precursor_mz, p.name.as_deref(), p.spectra), (&CAFFEINE[..], Some(195.0877), Some("Caffeine"), 1));
        let massbank = "CH$NAME: Caffeine\nMS$FOCUSED_ION: BASE_PEAK 138.0662\nMS$FOCUSED_ION: PRECURSOR_M/Z 195.0877\nPK$PEAK: m/z int. rel.int.\n  110.0713 12.5 125\n";
        assert_eq!((read(massbank).precursor_mz, read(massbank).name.as_deref()), (Some(195.0877), Some("Caffeine")));
        assert_eq!(read(">compound caffeine\n>parentmass 195.0877\n>ms2\n110.0713 12.5").precursor_mz, Some(195.0877));
        let json = "{\"n_peaks\": 3, \"peaks\": [[110.0713, 12.5], [138.0662, 100], [195.0877, 40]], \"precursor_mz\": 195.0877}";
        assert_eq!((read(json).peaks.as_slice(), read(json).precursor_mz), (&CAFFEINE[..], Some(195.0877)));
        let gnps = "{\"Compound_Name\": \"Caffeine\", \"Precursor_MZ\": \"195.0877\", \"peaks_json\": \"[[110.0713, 12.5], [138.0662, 100], [195.0877, 40]]\"}";
        let p = read(gnps);
        assert_eq!((p.peaks.as_slice(), p.precursor_mz, p.name.as_deref()), (&CAFFEINE[..], Some(195.0877), Some("Caffeine")));
        // a first line "# name" names a spectrum whose record does not
        assert_eq!(read("# my caffeine\n110.0713 12.5").name.as_deref(), Some("my caffeine"));
        assert_eq!(read("# file comment\nBEGIN IONS\nNAME=Caffeine\n110.0713 12.5\nEND IONS").name.as_deref(), Some("Caffeine"));
        assert_eq!(read("110.0713 12.5\n# not a name").name, None);
    }

    #[test]
    fn what_is_not_a_peak_is_counted_or_left_out() {
        let p = read("110.0713 12.5\n2 peaks\n138.0662 0\n0 5\n195.0877 40");
        assert_eq!((p.peaks, p.unread, p.empty), (vec![[110.0713, 12.5], [195.0877, 40.0]], 1, 2));
        let two = "BEGIN IONS\nPEPMASS=195.0877\n138.0662 100\nEND IONS\nBEGIN IONS\nPEPMASS=181.0720\n124.0393 100\nEND IONS";
        assert_eq!(read(two).spectra, 2);
        assert_eq!(search_query(two, "").unwrap_err().to_string(), "The pasted text holds 2 spectra; paste one.");
        // a broken JSON list is read as lines, which give nothing
        assert_eq!(read("[[110.0713, 12.5], [138.06").peaks, Vec::<[f64; 2]>::new());
    }

    #[test]
    fn a_search_needs_peaks_and_a_precursor_mz() {
        let q = search_query("110.0713 12.5\n138.0662 100", "195.0877").unwrap();
        assert_eq!((q.name.as_str(), q.precursor_mz, q.peaks.len()), ("Spectrum_195_0877", 195.0877, 2));
        assert!(q.id().starts_with("pasted:") && q.id().len() == 19);
        assert_eq!(q.id(), search_query("138.0662 100\n110.0713 12.5", " 195.08770 ").unwrap().id(), "the same spectrum");
        assert_ne!(q.id(), search_query("110.0713 12.5\n138.0662 100", "195.09").unwrap().id());
        // the precursor typed wins over the text's; a decimal comma is read
        let q = search_query("NAME=Caffeine (pos)\nPEPMASS=195.0877\n138.0662 100", "195,1").unwrap();
        assert_eq!((q.name.as_str(), q.precursor_mz), ("Caffeine__pos", 195.1));
        assert_eq!(search_query("PEPMASS=195.0877\n138.0662 100", "").unwrap().precursor_mz, 195.0877);
        for (text, typed, err) in [
            ("138.0662 100", "", "Enter the precursor m/z of the pasted spectrum."),
            ("138.0662 100", "abc", "The precursor m/z must be a number."),
            ("138.0662 100", "-5", "The precursor m/z must be above 0 and at most 10000."),
            ("PEPMASS=0\n138.0662 100", "", "The precursor m/z must be above 0 and at most 10000."),
            ("caffeine", "195.0877", "No peaks found in the pasted spectrum: give one peak per line, its m/z and intensity (e.g. 138.0662 1500)."),
            ("138.0662 100\u{0}", "195.0877", "The pasted spectrum contains control characters."),
        ] {
            assert_eq!(search_query(text, typed).unwrap_err().to_string(), err, "{text:?} {typed:?}");
        }
        let many: String = (1..=MAX_PEAKS + 1).map(|i| format!("{}.5 10\n", i)).collect();
        assert!(search_query(&many, "3000").unwrap_err().to_string().contains("2001 peaks; at most 2000"));
        assert!(search_query(&"1".repeat(MAX_LEN + 1), "100").unwrap_err().to_string().contains("too long"));
    }
}
