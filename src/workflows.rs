//! The StructureMASST workflow logic that used to live in structureMASST.py and
//! bin/streamlit_search_ui.py (between the widgets): building the query table,
//! library search and grouping, dereplication, raw data search
//! post-processing, the table actions and the downstream tools.

use anyhow::{anyhow, bail, Context, Result};
use indexmap::IndexMap;
use regex::Regex;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::{Arc, LazyLock};

use crate::fasst;
use crate::jobs::JobCtx;
use crate::links;
use crate::records;
use crate::redu::Samples;
use crate::session::{Group, MgfSpectrum, SessionRef};
use crate::table::{value_as_f64, value_as_i64, value_to_string, Table};
use crate::validate;
use crate::AppState;

// ---------------------------------------------------------------------------
// Search input → query table (build_query_table / the main page's input block)
// ---------------------------------------------------------------------------

/// What the search controls hold (shared by the StructureMASST, LifeMASST and GeoMASST pages).
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct SearchInput {
    #[serde(default)]
    pub usi: String,
    /// a MassQL query, searched by FASST2 as written (left out of the stored
    /// form when empty, so searches stored before it keep their keys)
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub massql: String,
    /// a pasted spectrum's text (src/spectrum.rs) and the precursor m/z typed
    /// next to it, searched with FASST (left out of the stored form when empty)
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub spectrum: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub precursor_mz: String,
    /// effective SMILES/SMARTS (structure editor result if applied)
    #[serde(default)]
    pub smiles: String,
    #[serde(default)]
    pub class_label: String,
    #[serde(default)]
    pub name_query: String,
    /// exact | substructure | tanimoto
    #[serde(default = "default_searchtype")]
    pub searchtype: String,
    #[serde(default)]
    pub allowed_formula: String,
    #[serde(default)]
    pub allowed_elements: String,
    #[serde(default = "default_tanimoto")]
    pub tanimoto: String,
    /// leave out the spectra of synthesis libraries (`library::synthesis_library`;
    /// left out of the stored form when not set, so searches stored before it
    /// keep their keys)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub exclude_synthesis: bool,
    /// each library molecule a query finds is searched as a query of its own
    /// (`split_queries`; the GeoMASST and LifeMASST pages' "Split each molecule
    /// into a separate search"; left out of the stored form when not set)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub split: bool,
    #[serde(default)]
    pub append: bool,
}

fn default_searchtype() -> String {
    "exact".into()
}
fn default_tanimoto() -> String {
    "0.8".into()
}

/// An uploaded batch file.
pub struct Upload {
    pub filename: String,
    pub bytes: Vec<u8>,
}

/// Which page builds the table: the StructureMASST page and the shared
/// search controls of LifeMASST/GeoMASST differ in small details.
#[derive(Clone, Copy, PartialEq)]
pub enum Flavor {
    Main,
    Shortcut,
}

const QCOLS: [&str; 7] = ["query", "name", "type", "searchtype", "formula", "allowed_elements", "original_smiles"];

fn qrow(query: &str, name: &str, typ: &str, searchtype: &str, formula: &str, elements: &str, original: &str) -> Vec<Value> {
    vec![json!(query), json!(name), json!(typ), json!(searchtype), json!(formula), json!(elements), json!(original)]
}

static NON_WORD: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"[^\w]").unwrap());
static NON_WORD_RUNS: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"[\s\W]+").unwrap());
static EDGE_UNDERSCORES: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^_+|_+$").unwrap());

pub fn sanitize_batch_name(name: &str, flavor: Flavor) -> String {
    let s = NON_WORD.replace_all(name, "_").to_string();
    if flavor == Flavor::Shortcut {
        let s = NON_WORD_RUNS.replace_all(&s, "_").to_string();
        EDGE_UNDERSCORES.replace_all(&s, "").to_string()
    } else {
        s
    }
}

fn parse_tanimoto(s: &str) -> Result<f64> {
    let t: f64 = s.trim().parse().map_err(|_| anyhow!("Tanimoto threshold must be a number between 0 and 1."))?;
    if !(0.0..=1.0).contains(&t) {
        bail!("Tanimoto threshold must be a number between 0 and 1.");
    }
    Ok(t)
}

/// The threshold of similarity searches: the page's "Tanimoto threshold", which
/// must be valid when the page searches by similarity. A batch file's rows that
/// do (searchtype `tanimoto`) take it too, and 0.8 when it is not valid.
fn tanimoto_threshold(input: &SearchInput) -> Result<f64> {
    match parse_tanimoto(&input.tanimoto) {
        Err(e) if input.searchtype == "tanimoto" => Err(e),
        t => Ok(t.unwrap_or(0.8)),
    }
}

#[derive(Deserialize)]
struct Prepared {
    query: String,
    #[serde(rename = "type")]
    typ: String,
    original_smiles: String,
}

/// Each query's type (USI, SMILES or SMARTS; RDKit tells SMILES from SMARTS),
/// and SMILES cleaned to their parent compound with oxidane (src/chem.rs). The
/// structure as given stays in original_smiles.
async fn prepare_queries(app: &AppState, queries: Value) -> Result<Vec<Prepared>> {
    let mut prepared: Vec<Prepared> = app.worker.call_as("prepare_queries", json!({"queries": queries, "standardize": false})).await?;
    prepared = tokio::task::spawn_blocking(move || {
        for p in prepared.iter_mut() {
            if p.typ == "smiles" {
                if let Some(parent) = crate::chem::parent(&p.original_smiles) {
                    p.query = parent;
                }
            }
        }
        prepared
    })
    .await?;
    Ok(prepared)
}

/// One spectrum of an uploaded MGF file.
#[derive(Debug, PartialEq)]
pub struct MgfEntry {
    /// "scan:<SCANS>", or "spectrum:<n>" without SCANS
    pub spectrum_id: String,
    /// NAME (spectra with the same name are one molecule), else the spectrum id
    pub name: String,
    pub precursor_mz: f64,
    pub peaks: Vec<[f64; 2]>,
}

/// The spectra of an MGF file (port of bin/mgf_utils.parse_mgf_bytes): blocks
/// between BEGIN IONS and END IONS with a PEPMASS and at least one peak.
pub fn parse_mgf(bytes: &[u8]) -> Vec<MgfEntry> {
    let text = String::from_utf8_lossy(bytes).replace("\r\n", "\n").replace('\r', "\n");
    let mut out = Vec::new();
    let mut in_block = false;
    let (mut pepmass, mut name, mut scan): (Option<f64>, Option<String>, Option<String>) = (None, None, None);
    let mut peaks: Vec<[f64; 2]> = Vec::new();
    for line in text.split('\n') {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let upper = line.to_uppercase();
        if upper == "BEGIN IONS" {
            in_block = true;
            (pepmass, name, scan) = (None, None, None);
            peaks.clear();
        } else if upper == "END IONS" {
            in_block = false;
            if let (Some(mz), false) = (pepmass, peaks.is_empty()) {
                let spectrum_id = match &scan {
                    Some(s) => format!("scan:{s}"),
                    None => format!("spectrum:{}", out.len()),
                };
                let name = name.clone().unwrap_or_else(|| spectrum_id.clone());
                out.push(MgfEntry { spectrum_id, name, precursor_mz: mz, peaks: std::mem::take(&mut peaks) });
            }
            (pepmass, name, scan) = (None, None, None);
            peaks.clear();
        } else if in_block {
            if let Some((key, val)) = line.split_once('=') {
                let val = val.trim();
                match key.trim().to_uppercase().as_str() {
                    "PEPMASS" => {
                        if let Some(mz) = val.split_whitespace().next().and_then(|v| v.parse::<f64>().ok()) {
                            pepmass = Some(mz);
                        }
                    }
                    "NAME" => name = Some(val.to_string()),
                    "SCANS" => scan = Some(val.to_string()),
                    _ => {}
                }
            } else {
                let mut parts = line.split_whitespace();
                if let (Some(a), Some(b)) = (parts.next(), parts.next()) {
                    if let (Ok(mz), Ok(i)) = (a.parse::<f64>(), b.parse::<f64>()) {
                        peaks.push([mz, i]);
                    }
                }
            }
        }
    }
    out
}

/// The name of a typed MassQL query: the text of a first `# comment` line, as a
/// batch name is cleaned, else "MassQL_Query".
pub fn massql_name(query: &str) -> String {
    let first = query.lines().map(str::trim).find(|l| !l.is_empty()).unwrap_or_default();
    let named = first.strip_prefix('#').map(|c| sanitize_batch_name(c.trim(), Flavor::Shortcut)).unwrap_or_default();
    if named.is_empty() { "MassQL_Query".into() } else { named.chars().take(80).collect() }
}

/// The MassQL query a result set stands for, if it is one.
fn massql_of(g: &Group) -> Option<String> {
    g.spectra.values().flat_map(|t| t.column_values("query_spectrum_id")).map(|v| value_to_string(&v)).find(|q| validate::is_massql(q))
}

/// Each MassQL query is a result set of its own. A MassQL query named like an
/// earlier query of another kind or another MassQL query (in this table, or in
/// the `existing` result sets the table is added to) is numbered
/// ("MassQL_Query_2"), as is a query of another kind named like a MassQL query.
/// The same MassQL query under the same name stays one result set.
fn separate_massql_names(t: &mut Table, existing: &IndexMap<String, Group>) {
    let (Some(qc), Some(nc), Some(tc)) = (t.col("query"), t.col("name"), t.col("type")) else { return };
    // name -> the MassQL query it stands for (None: queries of other kinds)
    let mut taken: HashMap<String, Option<String>> = existing.iter().map(|(n, g)| (n.clone(), massql_of(g))).collect();
    for r in t.rows.iter_mut() {
        let mine = (value_to_string(&r[tc]) == "massql").then(|| value_to_string(&r[qc]));
        let name = value_to_string(&r[nc]);
        let fits = |n: &String| taken.get(n).is_none_or(|other| *other == mine);
        let name = if fits(&name) { name } else { (2..).map(|k| format!("{name}_{k}")).find(fits).unwrap_or_default() };
        taken.insert(name.clone(), mine);
        r[nc] = json!(name);
    }
}

/// Turn the controls into the canonical query table (priority: USI > pasted
/// spectrum > MassQL > SMILES/SMARTS > batch file > class label > name). Returns
/// the table and the spectra it searches by their peaks (an MGF file's, or the
/// pasted one).
pub async fn build_query_table(
    app: &AppState,
    input: &SearchInput,
    upload: Option<Upload>,
    flavor: Flavor,
) -> Result<(Table, IndexMap<String, MgfSpectrum>)> {
    let st = input.searchtype.as_str();
    if !["exact", "substructure", "tanimoto"].contains(&st) {
        bail!("invalid search type");
    }
    let mut mgf = IndexMap::new();
    let mut table = Table::new(QCOLS.iter().map(|s| s.to_string()).collect());
    let formula = |selected: &str| if selected == "substructure" { input.allowed_formula.clone() } else { "any".into() };
    let elements = |selected: &str| if selected == "substructure" { input.allowed_elements.clone() } else { "any".into() };

    let smiles = input.smiles.trim();
    let massql = input.massql.trim();
    let spectrum = input.spectrum.trim();
    // check what was typed before it reaches RDKit or the database
    if !input.usi.trim().is_empty() {
        validate::usi(input.usi.trim())?;
    } else if !spectrum.is_empty() {
        crate::spectrum::check_text(spectrum)?;
    } else if !massql.is_empty() {
        validate::massql(massql)?;
    } else if !smiles.is_empty() {
        validate::structure(smiles)?;
    }
    validate::name(&input.name_query)?;
    for (v, what) in [(&input.allowed_formula, "Fixed molecular formula"), (&input.allowed_elements, "Allowed element difference")] {
        validate::formula_like(v.trim(), what)?;
    }
    if !input.usi.trim().is_empty() {
        table.rows.push(qrow(input.usi.trim(), "USI_Query", "usi", "usi", "any", "any", ""));
    } else if !spectrum.is_empty() {
        // searched as a spectrum of an MGF file is
        let s = crate::spectrum::search_query(spectrum, &input.precursor_mz)?;
        let id = s.id();
        mgf.insert(id.clone(), MgfSpectrum { precursor_mz: json!(s.precursor_mz), peaks: json!(s.peaks) });
        table.rows.push(qrow(&id, &s.name, "mgf_spectrum", "mgf_spectrum", "any", "any", ""));
    } else if !massql.is_empty() {
        table.rows.push(qrow(massql, &massql_name(massql), "massql", "massql", "any", "any", ""));
    } else if !smiles.is_empty() {
        let p = prepare_queries(app, json!([{"query": smiles}])).await?;
        let p = p.into_iter().next().ok_or_else(|| anyhow!("could not read the structure"))?;
        if p.typ == "Invalid" {
            bail!("Not a valid SMILES/SMARTS");
        }
        let searchtype = if p.typ == "smarts" { "substructure" } else { st };
        table.rows.push(qrow(&p.query, "Input_query", &p.typ, searchtype, &formula(st), &elements(st), &p.original_smiles));
    } else if let Some(up) = upload {
        if up.filename.to_lowercase().ends_with(".mgf") {
            if flavor == Flavor::Shortcut {
                bail!("Upload a CSV file here (MGF batches are searched from the StructureMASST page).");
            }
            let spectra = parse_mgf(&up.bytes);
            if spectra.is_empty() {
                bail!("No valid spectra found in the uploaded MGF file.");
            }
            if spectra.len() > validate::max_batch() {
                bail!("The MGF file has {} spectra; the limit is {}.", spectra.len(), validate::max_batch());
            }
            for s in spectra {
                let name = sanitize_batch_name(&s.name, Flavor::Main);
                mgf.insert(s.spectrum_id.clone(), MgfSpectrum { precursor_mz: json!(s.precursor_mz), peaks: json!(s.peaks) });
                table.rows.push(qrow(&s.spectrum_id, &name, "mgf_spectrum", "mgf_spectrum", "any", "any", ""));
            }
        } else {
            table = csv_query_table(app, &up.bytes, st, flavor).await?;
        }
    } else if !input.class_label.trim().is_empty() {
        let c = input.class_label.trim();
        table.rows.push(qrow(c, c, "class_label", "class_label", "any", "any", ""));
    } else if !input.name_query.trim().is_empty() {
        bail!("Name search did not resolve to a usable single-component SMILES.");
    } else {
        bail!("Please enter a USI, a spectrum, a MassQL query, SMILES/SMARTS, upload a CSV, or select a class label.");
    }

    // empty names become "Input_query"
    if let Some(c) = table.col("name") {
        for r in table.rows.iter_mut() {
            let n = value_to_string(&r[c]).trim().to_string();
            r[c] = json!(if n.is_empty() || r[c].is_null() { "Input_query".to_string() } else { n });
        }
    }
    if table.is_empty() {
        bail!("No valid search input could be prepared.");
    }
    separate_massql_names(&mut table, &IndexMap::new());
    validate_query_table(app, &table).await?;
    Ok((table, mgf))
}

/// Every row of the query table, whatever produced it (typed input or a batch file).
async fn validate_query_table(app: &AppState, t: &Table) -> Result<()> {
    if t.len() > validate::max_batch() {
        bail!("Too many queries ({}); the limit is {}.", t.len(), validate::max_batch());
    }
    let mut classes: Option<HashSet<&str>> = None;
    for r in 0..t.len() {
        let get = |c: &str| t.cell(r, c).filter(|v| !v.is_null()).map(value_to_string).unwrap_or_default();
        let (q, name, typ, st) = (get("query"), get("name"), get("type"), get("searchtype"));
        let row = |e: anyhow::Error| anyhow!("{}: {e}", if t.len() > 1 { format!("Row {} ({name})", r + 1) } else { "Input".to_string() });
        validate::name(&name).map_err(row)?;
        validate::one_of(&st, &["exact", "substructure", "tanimoto", "usi", "class_label", "mgf_spectrum", "massql"], "search type").map_err(row)?;
        match typ.as_str() {
            "usi" => validate::usi(&q).map_err(row)?,
            "massql" => validate::massql(&q).map_err(row)?,
            "smiles" | "smarts" => validate::structure(&q).map_err(row)?,
            "mgf_spectrum" => validate::name(&q).map_err(row)?,
            "class_label" => {
                if classes.is_none() {
                    let all = app.classes().await?;
                    classes = Some(all.iter().map(String::as_str).collect());
                }
                if !classes.as_ref().unwrap().contains(q.as_str()) {
                    bail!("{}", row(anyhow!("unknown class label '{}'", q.chars().take(80).collect::<String>())));
                }
            }
            _ => bail!("{}", row(anyhow!("not a valid SMILES/SMARTS, USI, MassQL query or class label"))),
        }
        for (c, what) in [("formula", "Fixed molecular formula"), ("allowed_elements", "Allowed element difference")] {
            let v = get(c);
            if v != "any" {
                validate::formula_like(v.trim(), what).map_err(row)?;
            }
        }
    }
    Ok(())
}

async fn csv_query_table(app: &AppState, bytes: &[u8], selected: &str, flavor: Flavor) -> Result<Table> {
    let mut rdr = csv::ReaderBuilder::new().flexible(true).from_reader(bytes);
    let mut columns: Vec<String> = rdr.headers().context("Could not read CSV")?.iter().map(|s| s.trim().to_string()).collect();
    if !columns.iter().any(|c| c == "query") {
        match columns.iter().position(|c| c == "smiles") {
            Some(i) => columns[i] = "query".into(),
            None => bail!("CSV must contain either ('query','name') or ('smiles','name')."),
        }
    }
    let mut t = Table::new(columns.clone());
    for rec in rdr.records() {
        let rec = rec.context("Could not read CSV")?;
        t.rows.push((0..columns.len()).map(|i| rec.get(i).map(|v| if v.is_empty() { Value::Null } else { json!(v) }).unwrap_or(Value::Null)).collect());
    }
    if !t.has("name") {
        let names = (0..t.len()).map(|i| json!(format!("Input_{}", i + 1))).collect();
        t.set_column("name", names);
    }
    // dropna(subset=["query", "name"]), strip, sanitize names
    let (qc, nc) = (t.col("query").unwrap(), t.col("name").unwrap());
    t.rows.retain(|r| !r[qc].is_null() && !r[nc].is_null());
    for r in t.rows.iter_mut() {
        r[qc] = json!(value_to_string(&r[qc]).trim());
        r[nc] = json!(sanitize_batch_name(value_to_string(&r[nc]).trim(), flavor));
    }
    if t.is_empty() {
        bail!("The CSV has no rows with both a query and a name.");
    }
    if t.len() > validate::max_batch() {
        bail!("The CSV has {} queries; the limit is {}.", t.len(), validate::max_batch());
    }
    let given_types: Option<Vec<Value>> = t.col("type").map(|c| t.rows.iter().map(|r| r[c].clone()).collect());
    // MassQL queries (by their text, or a type column saying so) are no structures:
    // they skip RDKit and are checked as queries
    let massql_rows: Vec<bool> = t
        .rows
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let said = given_types.as_ref().and_then(|g| g[i].as_str()).is_some_and(|s| s.trim().eq_ignore_ascii_case("massql"));
            said || validate::is_massql(&value_to_string(&r[qc]))
        })
        .collect();
    for (r, &mq) in t.rows.iter().zip(&massql_rows) {
        let q = value_to_string(&r[qc]);
        let limit = if mq { validate::MAX_MASSQL_LEN } else { validate::MAX_QUERY_LEN };
        if q.len() > limit {
            bail!("A query in the CSV is too long (max {limit} characters).");
        }
    }
    let req: Vec<Value> = t
        .rows
        .iter()
        .enumerate()
        .filter(|(i, _)| !massql_rows[*i])
        .map(|(i, r)| {
            let typ = given_types.as_ref().map(|g| g[i].clone()).filter(|v| !v.is_null());
            json!({"query": r[qc], "type": typ.map(|v| value_to_string(&v).trim().to_string())})
        })
        .collect();
    let mut structures = if req.is_empty() { Vec::new() } else { prepare_queries(app, json!(req)).await? }.into_iter();
    let mut prepared = Vec::with_capacity(t.len());
    for (r, &mq) in t.rows.iter().zip(&massql_rows) {
        prepared.push(if mq {
            Prepared { query: value_to_string(&r[qc]), typ: "massql".into(), original_smiles: String::new() }
        } else {
            structures.next().ok_or_else(|| anyhow!("The batch file's queries could not all be read."))?
        });
    }
    t.set_column("query", prepared.iter().map(|p| json!(p.query)).collect());
    t.set_column("type", prepared.iter().map(|p| json!(p.typ)).collect());
    t.set_column("original_smiles", prepared.iter().map(|p| json!(p.original_smiles)).collect());
    if !t.has("searchtype") {
        let sts = prepared
            .iter()
            .map(|p| {
                json!(match p.typ.as_str() {
                    "usi" => "usi",
                    "massql" => "massql",
                    "smarts" => "substructure",
                    "class_label" => "class_label",
                    _ if flavor == Flavor::Main => "exact",
                    _ => selected,
                })
            })
            .collect();
        t.set_column("searchtype", sts);
    }
    for col in ["formula", "allowed_elements"] {
        let vals = t.column_values(col).into_iter().map(|v| if v.is_null() { json!("any") } else { v }).collect();
        t.set_column(col, vals);
    }
    Ok(t)
}

// ---------------------------------------------------------------------------
// Library search ("Get Available Spectra")
// ---------------------------------------------------------------------------

/// Add the "USI Viewer" link column and move it (plus name / precursor m/z) to the front.
fn with_spectrum_links(t: &Table) -> Table {
    let mut t = t.clone();
    if t.has("query_spectrum_id") {
        let links: Vec<Value> = t
            .column_values("query_spectrum_id")
            .iter()
            .map(|v| Value::String(links::library_spectrum_link(&value_to_string(v))))
            .collect();
        t.set_column("spectrum_link", links);
    }
    t.reorder_first(&["spectrum_link", "Compound_Name", "Precursor_MZ"])
}

fn first_non_null_string(t: &Table, col: &str) -> String {
    t.column_values(col).iter().find(|v| !v.is_null()).map(value_to_string).unwrap_or_default()
}

/// The name and SMILES the overview gives a structure: the name its library
/// spectra agree on (src/names.rs), those to search and those set aside alike,
/// and the SMILES of a spectrum with that name.
fn structure_name(spectra: &Table, aside: &Table) -> (String, String) {
    let rows: Vec<(&Table, usize)> = [spectra, aside].into_iter().flat_map(|t| (0..t.len()).map(move |r| (t, r))).collect();
    let text = |t: &Table, r: usize, col: &str| t.cell(r, col).filter(|v| !v.is_null()).map(value_to_string);
    let given: Vec<(Option<String>, Option<String>)> =
        rows.iter().map(|&(t, r)| (text(t, r, "Compound_Name"), text(t, r, "GNPS_library_membership"))).collect();
    let picked = crate::names::pick(given.iter().map(|(name, library)| (name.as_deref(), library.as_deref())));
    let named = if spectra.is_empty() { aside } else { spectra };
    let smiles = picked
        .as_ref()
        .and_then(|&(_, i)| text(rows[i].0, rows[i].1, "Smiles"))
        .filter(|s| !s.trim().is_empty())
        .unwrap_or_else(|| first_non_null_string(named, "Smiles"));
    (picked.map(|(name, _)| name).unwrap_or_default(), smiles)
}

/// `pd.concat` + drop_duplicates on query_spectrum_id (or full rows).
fn concat_dedup(a: &Table, b: &Table) -> Table {
    if a.is_empty() && a.columns.is_empty() {
        return b.clone();
    }
    if b.is_empty() {
        return a.clone();
    }
    let mut out = Table::concat(&[a, b]);
    let mut seen = HashSet::new();
    match out.col("query_spectrum_id") {
        Some(c) => out.rows.retain(|r| seen.insert(value_to_string(&r[c]))),
        None => out.rows.retain(|r| seen.insert(serde_json::to_string(r).unwrap_or_default())),
    }
    out
}

fn sha1_12(s: &str) -> String {
    sha1_smol::Sha1::from(s).digest().to_string()[..12].to_string()
}

/// Library entries for every row of a query table (grouped by name, then InChIKey).
/// The library spectra of each query, by molecule (InChIKey first block); with
/// `exclude_synthesis`, without those of synthesis libraries, and how many of
/// them that left out.
pub async fn library_groups(
    app: &AppState,
    ctx: &JobCtx,
    query_table: &Table,
    tanimoto: Option<f64>,
    mgf: &IndexMap<String, MgfSpectrum>,
    exclude_synthesis: bool,
) -> Result<IndexMap<String, Group>> {
    let mut groups: IndexMap<String, Group> = IndexMap::new();
    let mut overviews: IndexMap<String, Vec<Table>> = IndexMap::new();
    let n = query_table.len();
    for r in 0..n {
        let get = |c: &str| query_table.cell(r, c).map(value_to_string).unwrap_or_default();
        let (q, name, typ, searchtype) = (get("query"), get("name"), get("type"), get("searchtype"));
        ctx.progress(format!("Finding spectra for {name} ({}/{n})…", r + 1));

        // a MassQL query has no spectra: FASST2 runs the query itself
        if typ == "massql" || searchtype == "massql" {
            let ik = sha1_12(&q);
            let st = Table {
                columns: ["inchikey_first_block", "Compound_Name", "Smiles", "Precursor_MZ", "query_spectrum_id"].iter().map(|s| s.to_string()).collect(),
                rows: vec![vec![json!(ik), json!(name), json!(""), Value::Null, json!(q)]],
            };
            groups.entry(name.clone()).or_default().spectra.insert(ik.clone(), st);
            overviews.entry(name.clone()).or_default().push(Table {
                columns: ["Compound_Name", "inchikey_first_block", "Smiles", "MassQL"].iter().map(|s| s.to_string()).collect(),
                rows: vec![vec![json!(name), json!(ik), json!(""), json!(q)]],
            });
            continue;
        }

        if ["usi", "mgf_spectrum"].contains(&typ.as_str()) || ["usi", "mgf_spectrum"].contains(&searchtype.as_str()) {
            let ik = sha1_12(&q);
            let pmz = if typ == "mgf_spectrum" { mgf.get(&q).map(|s| s.precursor_mz.clone()).unwrap_or(Value::Null) } else { Value::Null };
            let usi = if typ == "usi" { q.clone() } else { String::new() };
            let st = Table {
                columns: ["inchikey_first_block", "Compound_Name", "Smiles", "Precursor_MZ", "query_spectrum_id", "USI"].iter().map(|s| s.to_string()).collect(),
                rows: vec![vec![json!(ik), json!(name), json!(""), pmz, json!(q), json!(usi)]],
            };
            let mut linked = with_spectrum_links(&st);
            if typ == "mgf_spectrum" {
                // an uploaded or pasted spectrum is in no library the viewer reads
                linked.set_column("spectrum_link", vec![json!("")]);
            }
            let g = groups.entry(name.clone()).or_default();
            let merged = match g.spectra.get(&ik) {
                Some(prev) => concat_dedup(prev, &linked),
                None => linked,
            };
            g.spectra.insert(ik.clone(), merged);
            overviews.entry(name.clone()).or_default().push(Table {
                columns: ["Compound_Name", "inchikey_first_block", "Smiles", "USI"].iter().map(|s| s.to_string()).collect(),
                rows: vec![vec![json!(name), json!(ik), json!(""), json!(q)]],
            });
            continue;
        }

        // exact and class searches read the library through the server's index
        // (src/library.rs); substructure and similarity searches need RDKit
        let lib: Result<Table> = match searchtype.as_str() {
            "exact" => async {
                // the cleaned structure, and the structure as typed: what found
                // a molecule before the clean-up finds it still
                let original = get("original_smiles");
                let mut items = vec![q.clone()];
                if !original.is_empty() && original != "nan" && original != q {
                    items.push(original);
                }
                let keys: Vec<Value> = app.worker.call_as("exact_keys", json!({"items": items})).await?;
                let first = keys.first().filter(|k| !k.is_null()).ok_or_else(|| anyhow!("Invalid SMILES: {q}"))?;
                let mass = first["mass"].as_f64().ok_or_else(|| anyhow!("no exact mass for {q}"))?;
                let mut blocks: Vec<String> = Vec::new();
                for k in &keys {
                    if let Some(b) = k["block"].as_str().filter(|b| !b.is_empty()) {
                        if !blocks.iter().any(|x| x == b) {
                            blocks.push(b.to_string());
                        }
                    }
                }
                crate::library::exact(&app.db, &app.lib_index().await?, &blocks, mass).await
            }
            .await,
            "class_label" => async { crate::library::class(&app.db, &app.lib_index().await?, &q).await }.await,
            _ => {
                app.worker
                    .call_as(
                        "library_table",
                        json!({
                            "smiles": q, "searchtype": searchtype,
                            "tanimoto_threshold": if searchtype == "tanimoto" { tanimoto } else { None },
                            "allowed_formula": get("formula"), "allowed_elements": get("allowed_elements"),
                        }),
                    )
                    .await
            }
        };
        let lib = match lib {
            // substructure and similarity searches come back in no fixed order
            Ok(t) if matches!(searchtype.as_str(), "substructure" | "tanimoto") => in_stable_order(t),
            Ok(t) => t,
            Err(e) => {
                ctx.warn(format!("Error for {name}: {e:#}"));
                continue;
            }
        };
        if lib.is_empty() {
            continue;
        }
        // "Exclude synthesis libraries": their spectra are set aside per molecule
        // (`Group::synthesis`), from where the page can put them back
        let (lib, aside) = if exclude_synthesis {
            crate::library::split_synthesis(lib)
        } else {
            let none = Table::new(lib.columns.clone());
            (lib, none)
        };
        if lib.is_empty() {
            ctx.warn(format!(
                "**{name}** has library spectra only in synthesis libraries ({}), which \"Exclude synthesis libraries\" leaves out.",
                spectra(aside.len())
            ));
        }
        let g = groups.entry(name.clone()).or_default();
        let mut ov = Table::new(vec!["Compound_Name".into(), "inchikey_first_block".into(), "Smiles".into()]);
        // molecules with spectra to search first, then those with set-aside ones only
        let mut seen = HashSet::new();
        let iks = lib.unique("inchikey_first_block").into_iter().chain(aside.unique("inchikey_first_block"));
        for ik in iks.map(|v| value_to_string(&v)).filter(|ik| seen.insert(ik.clone())) {
            let sub = with_spectrum_links(&lib.filter_eq("inchikey_first_block", &ik));
            let sub_aside = with_spectrum_links(&aside.filter_eq("inchikey_first_block", &ik));
            let (compound, smiles) = structure_name(&sub, &sub_aside);
            ov.rows.push(vec![json!(compound), json!(ik), json!(smiles)]);
            add_spectra(g, &ik, sub, sub_aside);
        }
        overviews.entry(name).or_default().push(ov);
    }
    for (name, tables) in overviews {
        if let Some(g) = groups.get_mut(&name) {
            g.overview = add_formulas(app, &Table::concat(&tables.iter().collect::<Vec<_>>())).await;
        }
    }
    groups.retain(|_, g| !g.spectra.is_empty());
    Ok(groups)
}

/// Library spectra in an order the same search always gives: the molecules with
/// most spectra first (then by 2D InChIKey), each molecule's spectra by id. Their
/// molecules are listed, and split ("<Compound_Name>_<n>"), in this order.
fn in_stable_order(mut t: Table) -> Table {
    let (Some(ik), id) = (t.col("inchikey_first_block"), t.col("spectrum_id_int")) else { return t };
    let mut count: HashMap<String, usize> = HashMap::new();
    for r in &t.rows {
        *count.entry(value_to_string(&r[ik])).or_default() += 1;
    }
    let id_of = |r: &Vec<Value>| id.and_then(|c| value_as_f64(&r[c])).unwrap_or(f64::MAX);
    t.rows.sort_by(|a, b| {
        let (ka, kb) = (value_to_string(&a[ik]), value_to_string(&b[ik]));
        count[&kb].cmp(&count[&ka]).then_with(|| ka.cmp(&kb)).then_with(|| id_of(a).total_cmp(&id_of(b)))
    });
    t
}

/// Adds library spectra of a molecule to a query's entries: `spectra` to search
/// and `aside`, spectra of synthesis libraries to set aside. Where the query
/// already holds the molecule, its choice stands: synthesis spectra join the
/// set-aside ones, or the spectra searched where the page put those back. The
/// query's library Sankey filters sort them as the molecule's other spectra.
fn add_spectra(g: &mut Group, ik: &str, spectra: Table, aside: Table) {
    unsort(g, ik);
    let (spectra, aside) = if g.synthesis.contains_key(ik) {
        let (other, synthesis) = crate::library::split_synthesis(spectra);
        (other, concat_dedup(&aside, &synthesis))
    } else if g.spectra.get(ik).is_some_and(|t| crate::library::synthesis_spectra(t) > 0) {
        (concat_dedup(&spectra, &aside), Table::default())
    } else {
        (spectra, aside)
    };
    let merged = match g.spectra.get(ik) {
        Some(prev) => concat_dedup(prev, &spectra),
        None => spectra,
    };
    g.spectra.insert(ik.to_string(), merged);
    if !aside.is_empty() {
        let merged = match g.synthesis.get(ik) {
            Some(prev) => concat_dedup(prev, &aside),
            None => aside,
        };
        g.synthesis.insert(ik.to_string(), merged);
    }
    sort_by_filters(g, ik);
}

/// The query's library Sankey filters (its bars clicked on the page): the
/// spectra they leave out are set aside (`Group::filtered`), where they are
/// neither shown nor searched, and those they keep come back. They name the
/// diagram's columns and boxes (`plots::library_labels`).
pub fn library_filters(groups: &mut IndexMap<String, Group>, name: &str, filters: Vec<crate::paging::RowFilter>) -> Result<()> {
    let g = groups.get_mut(name).ok_or_else(|| anyhow!("unknown query {name}"))?;
    if let Some(f) = filters.iter().find(|f| !crate::plots::LIBRARY_STAGES.iter().any(|(_, title)| f.column == *title)) {
        bail!("The library Sankey has no column {}.", f.column);
    }
    crate::paging::kept(&Table::default(), &filters)?; // within the limits on filters
    g.filters = filters;
    let iks: Vec<String> = g.spectra.keys().cloned().collect();
    for ik in &iks {
        sort_by_filters(g, ik);
    }
    Ok(())
}

/// Puts the spectra of a molecule (`ik`) its query's filters set aside back with
/// its other spectra, where they were (and the others in their order around
/// them; a spectrum there twice, once).
fn unsort(g: &mut Group, ik: &str) {
    let Some(t) = g.spectra.get_mut(ik) else { return };
    let Some(aside) = g.filtered.shift_remove(ik) else { return };
    let (shown, n) = (t.len(), t.len() + aside.spectra.len());
    let all = Table::concat(&[t, &aside.spectra]);
    let (mut next_shown, mut next_aside) = (0, 0);
    let order: Vec<usize> = (0..n)
        .map(|i| {
            let back = next_aside < aside.spectra.len() && (aside.at.get(next_aside) == Some(&i) || next_shown == shown);
            if back {
                next_aside += 1;
                shown + next_aside - 1
            } else {
                next_shown += 1;
                next_shown - 1
            }
        })
        .collect();
    let mut out = all.take_rows(&order);
    if let Some(c) = out.col("query_spectrum_id") {
        let mut seen = HashSet::new();
        out.rows.retain(|r| seen.insert(value_to_string(&r[c])));
    }
    *t = out;
}

/// Sorts a molecule's spectra (`ik`) by its query's filters (`Group::filters`):
/// those they keep stay with its `spectra`, the others go aside (`filtered`).
fn sort_by_filters(g: &mut Group, ik: &str) {
    unsort(g, ik);
    let Some(t) = g.spectra.get_mut(ik) else { return };
    if g.filters.is_empty() {
        return;
    }
    // filters are checked when set (library_filters): within the limits
    let keep = crate::paging::kept(&crate::plots::library_labels(t), &g.filters).unwrap_or_else(|_| (0..t.len()).collect());
    let kept: HashSet<usize> = keep.iter().copied().collect();
    let at: Vec<usize> = (0..t.len()).filter(|i| !kept.contains(i)).collect();
    if !at.is_empty() {
        g.filtered.insert(ik.to_string(), crate::session::Aside { spectra: t.take_rows(&at), at });
    }
    *t = t.take_rows(&keep);
}

/// "Exclude synthesis libraries" of a molecule's spectra: whether its synthesis
/// library spectra are set aside (ticked), and how many there are; `None` when
/// it has none.
pub fn synthesis_state(g: &Group, ik: &str) -> Option<(bool, usize)> {
    if let Some(t) = g.synthesis.get(ik).filter(|t| !t.is_empty()) {
        return Some((true, t.len()));
    }
    let n = [g.spectra.get(ik), g.filtered.get(ik).map(|a| &a.spectra)].into_iter().flatten().map(crate::library::synthesis_spectra).sum::<usize>();
    (n > 0).then_some((false, n))
}

/// Ticking or unticking "Exclude synthesis libraries" of a molecule's spectra:
/// sets its synthesis library spectra aside, where they are neither shown nor
/// searched, or puts them back with its other spectra (where the query's library
/// Sankey filters sort them).
pub fn synthesis_action(groups: &mut IndexMap<String, Group>, name: &str, ik: &str, exclude: bool) -> Result<()> {
    let g = groups.get_mut(name).ok_or_else(|| anyhow!("unknown query {name}"))?;
    if !g.spectra.contains_key(ik) {
        bail!("unknown InChIKey {ik}");
    }
    unsort(g, ik);
    let t = g.spectra.get_mut(ik).expect("checked above");
    if exclude {
        let (other, synthesis) = crate::library::split_synthesis(std::mem::take(t));
        *t = other;
        if !synthesis.is_empty() {
            let merged = match g.synthesis.get(ik) {
                Some(prev) => concat_dedup(prev, &synthesis),
                None => synthesis,
            };
            g.synthesis.insert(ik.to_string(), merged);
        }
    } else if let Some(aside) = g.synthesis.shift_remove(ik) {
        *t = concat_dedup(t, &aside);
    }
    sort_by_filters(g, ik);
    Ok(())
}

/// "1 spectrum", "1,234 spectra".
fn spectra(n: usize) -> String {
    format!("{} {}", crate::pyfmt::thousands(n as i64), if n == 1 { "spectrum" } else { "spectra" })
}

/// Molecular_Formula column (after Compound_Name), as the overview table shows it.
async fn add_formulas(app: &AppState, ov: &Table) -> Table {
    let smiles: Vec<String> = ov.column_values("Smiles").iter().map(|v| if v.is_null() { String::new() } else { value_to_string(v) }).collect();
    let formulas: Vec<String> = app.worker.call_as("formulas", json!({"items": smiles})).await.unwrap_or_else(|_| vec![String::new(); ov.len()]);
    let mut out = ov.clone();
    out.set_column("Molecular_Formula", formulas.into_iter().map(Value::String).collect());
    out.reorder_first(&["Compound_Name", "Molecular_Formula"])
}

/// "Get Available Spectra" on the StructureMASST page (with optional append mode).
pub async fn library_search(
    app: Arc<AppState>,
    session: SessionRef,
    ctx: JobCtx,
    input: SearchInput,
    upload: Option<Upload>,
) -> Result<Value> {
    ctx.progress("Preparing structures…");
    let tanimoto = Some(tanimoto_threshold(&input)?);
    let (mut query_table, mgf) = build_query_table(&app, &input, upload, Flavor::Main).await?;
    if input.append {
        separate_massql_names(&mut query_table, &session.lock().await.data.groups);
    }
    let new_groups = library_groups(&app, &ctx, &query_table, tanimoto, &mgf, input.exclude_synthesis).await?;

    let mut s = session.lock().await;
    let append = input.append && !s.data.groups.is_empty();
    *s.data.raw_results_mut() = None;
    s.data.raw_mode = None;
    s.data.mgf_store.extend(mgf);
    for r in 0..query_table.len() {
        let name = query_table.cell(r, "name").map(value_to_string).unwrap_or_default();
        let q = query_table.cell(r, "query").map(value_to_string).unwrap_or_default();
        s.data.query_by_name.insert(name, q);
    }
    if !append {
        s.data.groups.clear();
        s.data.query_table = Some(query_table.clone());
    } else {
        let merged = match &s.data.query_table {
            Some(prev) if !prev.is_empty() => {
                let mut t = Table::concat(&[prev, &query_table]);
                let mut seen = HashSet::new();
                t.rows.retain(|r| seen.insert(serde_json::to_string(r).unwrap_or_default()));
                t
            }
            _ => query_table.clone(),
        };
        s.data.query_table = Some(merged);
    }
    if new_groups.is_empty() {
        s.save()?;
        bail!(if append { "No spectra available for this input. Existing results were kept." } else { "No spectra available for this input." });
    }
    for (name, g) in new_groups {
        match s.data.groups.get_mut(&name) {
            None => {
                s.data.groups.insert(name, g);
            }
            Some(existing) => {
                let mut aside = g.synthesis;
                for (ik, t) in g.spectra {
                    let a = aside.shift_remove(&ik).unwrap_or_default();
                    add_spectra(existing, &ik, t, a);
                }
                let mut ov = Table::concat(&[&existing.overview, &g.overview]);
                let mut seen = HashSet::new();
                if let Some(c) = ov.col("inchikey_first_block") {
                    ov.rows.retain(|r| seen.insert(value_to_string(&r[c])));
                }
                existing.overview = ov;
            }
        }
    }
    s.save()?;
    Ok(json!({"queries": s.data.groups.len()}))
}

// ---------------------------------------------------------------------------
// Library table actions
// ---------------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RowAction {
    Remove,
    Keep,
    Split,
}

fn sorted_unique(rows: &[usize]) -> Vec<usize> {
    let mut v: Vec<usize> = rows.iter().copied().collect::<HashSet<_>>().into_iter().collect();
    v.sort_unstable();
    v
}

/// Take whole queries out of the session: their library entries, raw data
/// results and query rows.
fn remove_queries(data: &mut crate::session::SessionData, names: &HashSet<String>) {
    if names.is_empty() {
        return;
    }
    data.groups.retain(|n, _| !names.contains(n));
    if let Some(r) = data.raw_results_mut().as_mut() {
        r.retain(|n, _| !names.contains(n));
    }
    data.query_by_name.retain(|n, _| !names.contains(n));
    if let Some(t) = data.query_table.as_mut() {
        if let Some(c) = t.col("name") {
            t.rows.retain(|r| !names.contains(value_to_string(&r[c]).trim()));
        }
    }
}

/// Molecules the last raw data search found nothing for: whole queries without
/// matches, and - in a query holding several molecules (an unsplit substructure
/// or Tanimoto search) - the molecules none of its matches belong to.
#[derive(Debug, Default)]
pub struct Unmatched {
    pub queries: Vec<String>,
    /// query -> rows of its molecule overview without matches
    pub within: Vec<(String, Vec<usize>)>,
}

impl Unmatched {
    /// Number of molecules (rows of the molecule overviews) this takes away.
    pub fn molecules(&self, data: &crate::session::SessionData) -> usize {
        let whole: usize = self.queries.iter().map(|q| data.groups.get(q).map_or(1, |g| g.overview.len().max(1))).sum();
        whole + self.within.iter().map(|(_, rows)| rows.len()).sum::<usize>()
    }
}

pub fn unmatched(data: &crate::session::SessionData) -> Unmatched {
    let mut u = Unmatched::default();
    let Some(results) = data.raw_results.as_ref() else { return u };
    let has_matches = |t: &Table| !t.is_empty() && (t.has("mri_id_int") || t.has("mri"));
    // nothing matched at all: removing every molecule is not a clean-up, so there is nothing to offer
    if !results.values().any(has_matches) {
        return u;
    }
    for (name, t) in results {
        if !has_matches(t) {
            u.queries.push(name.clone());
            continue;
        }
        let Some(g) = data.groups.get(name) else { continue };
        let (Some(oc), true) = (g.overview.col("inchikey_first_block"), t.has("inchikey_first_block")) else { continue };
        if g.overview.len() < 2 {
            continue;
        }
        let hit: HashSet<String> = t.column_values("inchikey_first_block").iter().map(|v| value_to_string(v)).collect();
        let rows: Vec<usize> = (0..g.overview.len()).filter(|&r| !hit.contains(&value_to_string(&g.overview.rows[r][oc]))).collect();
        // a query with matches never loses all of its molecules here (keys that do
        // not line up, as for USI queries, must not empty it)
        if !rows.is_empty() && rows.len() < g.overview.len() {
            u.within.push((name.clone(), rows));
        }
    }
    u
}

/// "Remove molecules without raw data matches": from the library entries and
/// from the raw data results. Returns how many molecules were removed.
pub fn remove_unmatched(data: &mut crate::session::SessionData) -> usize {
    let u = unmatched(data);
    let n = u.molecules(data);
    for (name, rows) in &u.within {
        if let Some(g) = data.groups.get_mut(name) {
            let overview = g.overview.drop_rows(rows);
            let keep: HashSet<String> = overview.unique("inchikey_first_block").iter().map(value_to_string).collect();
            g.spectra.retain(|ik, _| keep.contains(ik));
            g.synthesis.retain(|ik, _| keep.contains(ik));
            g.filtered.retain(|ik, _| keep.contains(ik));
            g.overview = overview;
        }
    }
    remove_queries(data, &u.queries.into_iter().collect());
    n
}

/// "Remove / Keep only selected molecule(s)" and "Split each molecule into separate query".
pub fn molecule_action(data: &mut crate::session::SessionData, name: &str, action: RowAction, rows: &[usize]) -> Result<()> {
    let rows = sorted_unique(rows);
    let group = data.groups.get(name).ok_or_else(|| anyhow!("unknown query {name}"))?.clone();
    match action {
        RowAction::Remove | RowAction::Keep => {
            if rows.is_empty() {
                bail!("No rows selected!");
            }
            let overview = if matches!(action, RowAction::Remove) { group.overview.drop_rows(&rows) } else { group.overview.take_rows(&rows) };
            if overview.is_empty() {
                // no molecule left: the query goes, with its raw data results
                remove_queries(data, &HashSet::from([name.to_string()]));
                return Ok(());
            }
            let keep: HashSet<String> = overview.unique("inchikey_first_block").iter().map(value_to_string).collect();
            let g = data.groups.get_mut(name).unwrap();
            g.spectra.retain(|ik, _| keep.contains(ik));
            g.synthesis.retain(|ik, _| keep.contains(ik));
            g.filtered.retain(|ik, _| keep.contains(ik));
            g.overview = overview;
        }
        RowAction::Split => {
            if group.overview.len() < 2 {
                bail!("Splitting needs more than one molecule.");
            }
            let parts = split_molecules(&group, &rows, |n| data.groups.contains_key(n));
            let mut new_rows = Vec::new();
            for (new_name, smiles, part) in parts {
                data.groups.insert(new_name.clone(), part);
                // each split molecule is its own query now (downstream pages look results up by name)
                new_rows.push(qrow(&smiles, &new_name, "smiles", "exact", "any", "any", &smiles));
                data.query_by_name.insert(new_name, smiles);
            }
            data.groups.shift_remove(name);
            data.query_by_name.shift_remove(name);
            let add = Table { columns: QCOLS.iter().map(|s| s.to_string()).collect(), rows: new_rows };
            data.query_table = Some(match &data.query_table {
                Some(t) => Table::concat(&[t, &add]),
                None => add,
            });
        }
    }
    Ok(())
}

/// A query's molecules (`rows` of its overview; all of them when none are given),
/// each as a query of its own: named `<Compound_Name>_<n>` (n counting the
/// molecules split), with a further number where `taken` says a query has that
/// name, and its SMILES.
fn split_molecules(group: &Group, rows: &[usize], taken: impl Fn(&str) -> bool) -> Vec<(String, String, Group)> {
    let to_split = if rows.is_empty() { group.overview.clone() } else { group.overview.take_rows(rows) };
    let mut out: Vec<(String, String, Group)> = Vec::new();
    for (idx, row) in to_split.rows.iter().enumerate() {
        let cname = to_split.col("Compound_Name").map(|c| &row[c]).cloned().unwrap_or(Value::Null);
        let cname = if cname.is_null() { "None".to_string() } else { value_to_string(&cname) };
        let base = format!("{}_{}", cname, idx + 1);
        let new_name = (1..)
            .map(|i| if i == 1 { base.clone() } else { format!("{base}_{i}") })
            .find(|n| !taken(n) && !out.iter().any(|(o, _, _)| o == n))
            .unwrap_or(base);
        let ik = to_split.col("inchikey_first_block").map(|c| value_to_string(&row[c])).unwrap_or_default();
        let smiles = to_split.col("Smiles").map(|c| value_to_string(&row[c])).unwrap_or_default();
        let of_molecule = |m: &IndexMap<String, Table>| m.get(&ik).map(|t| IndexMap::from([(ik.clone(), t.clone())])).unwrap_or_default();
        let (spectra, synthesis) = (of_molecule(&group.spectra), of_molecule(&group.synthesis));
        let filtered = group.filtered.get(&ik).map(|a| IndexMap::from([(ik.clone(), a.clone())])).unwrap_or_default();
        let overview = Table { columns: to_split.columns.clone(), rows: vec![row.clone()] };
        out.push((new_name, smiles, Group { overview, spectra, synthesis, filters: group.filters.clone(), filtered }));
    }
    out
}

/// "Split each molecule into a separate search" (the GeoMASST and LifeMASST
/// pages): every query that found several library molecules gives way, in its
/// place, to a query for each of them, as "Split each molecule into separate
/// query" does on the StructureMASST page. Its rows of the query table go too.
fn split_queries(groups: IndexMap<String, Group>, query_table: &mut Table) -> IndexMap<String, Group> {
    let names: Vec<String> = groups.keys().cloned().collect();
    let mut out: IndexMap<String, Group> = IndexMap::new();
    for (name, g) in groups {
        if g.overview.len() < 2 {
            out.insert(name, g);
            continue;
        }
        let parts = split_molecules(&g, &[], |n| names.iter().any(|m| m == n) || out.contains_key(n));
        if let Some(c) = query_table.col("name") {
            query_table.rows.retain(|r| value_to_string(&r[c]).trim() != name);
        }
        for (new_name, smiles, part) in parts {
            query_table.rows.push(qrow(&smiles, &new_name, "smiles", "exact", "any", "any", &smiles));
            out.insert(new_name, part);
        }
    }
    out
}

/// "Remove / Keep only selected spectra" for one InChIKey tab.
pub fn spectra_action(groups: &mut IndexMap<String, Group>, name: &str, ik: &str, action: RowAction, rows: &[usize]) -> Result<()> {
    let rows = sorted_unique(rows);
    if rows.is_empty() {
        bail!("No rows selected!");
    }
    let g = groups.get_mut(name).ok_or_else(|| anyhow!("unknown query {name}"))?;
    let t = g.spectra.get_mut(ik).ok_or_else(|| anyhow!("unknown InChIKey {ik}"))?;
    *t = match action {
        RowAction::Remove => t.drop_rows(&rows),
        RowAction::Keep => t.take_rows(&rows),
        RowAction::Split => bail!("invalid action"),
    };
    // keeping only the spectra selected leaves none set aside to put back
    if matches!(action, RowAction::Keep) {
        g.synthesis.shift_remove(ik);
        g.filtered.shift_remove(ik);
    }
    Ok(())
}

/// String a value is matched by in the "Column / Value(s)" selection.
pub fn select_value(v: &Value) -> String {
    if v.is_null() { "<NA>".to_string() } else { value_to_string(v) }
}

/// Distinct selection values of a column, sorted.
pub fn column_values(t: &Table, col: &str) -> Vec<String> {
    let mut v: Vec<String> = t.column_values(col).iter().map(select_value).collect::<HashSet<_>>().into_iter().collect();
    v.sort();
    v
}

/// "Remove / Keep only selected rows" of a raw data result table. With a
/// column/value selection and `apply_all`, the same selection is applied to
/// every other molecule too.
pub fn result_action(
    results: &mut IndexMap<String, Table>,
    name: &str,
    action: RowAction,
    rows: &[usize],
    by_value: Option<(&str, &[String])>,
    apply_all: bool,
) -> Result<()> {
    let pick = |t: &Table, col: &str, vals: &[String]| -> Vec<usize> {
        t.column_values(col).iter().enumerate().filter(|(_, v)| vals.contains(&select_value(v))).map(|(i, _)| i).collect()
    };
    let t = results.get(name).ok_or_else(|| anyhow!("unknown query {name}"))?;
    let selected = match by_value {
        Some((col, vals)) if !vals.is_empty() => pick(t, col, vals),
        _ => sorted_unique(rows),
    };
    if selected.is_empty() {
        bail!("No rows selected!");
    }
    let apply = |t: &Table, sel: &[usize]| match action {
        RowAction::Remove => Ok(t.drop_rows(sel)),
        RowAction::Keep => Ok(t.take_rows(sel)),
        RowAction::Split => Err(anyhow!("invalid action")),
    };
    let new_t = apply(t, &selected)?;
    results.insert(name.to_string(), new_t);
    if let (true, Some((col, vals))) = (apply_all, by_value) {
        for (other, t) in results.iter_mut() {
            if other != name && t.has(col) {
                let sel = pick(t, col, vals);
                *t = apply(t, &sel)?;
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Raw data search ("Search Raw Data")
// ---------------------------------------------------------------------------

/// The note on spectra FASST could not search (whose matches are therefore missing).
fn fasst_failure_note(name: &str, failed: &[fasst::Failure], total: usize) -> String {
    let ids: Vec<&str> = failed.iter().take(3).map(|f| f.spectrum.as_str()).collect();
    let more = if failed.len() > 3 { ", …" } else { "" };
    let why: String = failed.first().map(|f| f.error.chars().take(200).collect()).unwrap_or_default();
    format!(
        "FASST could not search {} of the {total} spectra of **{name}** ({}{more}), so their matches are missing. FASST said: {why}",
        failed.len(),
        ids.join(", ")
    )
}

/// The note on library spectra FASSTrecords has not searched (`LibIndex::searched`):
/// they show no matches because the release has no search of them, not because
/// nothing matched. Counts the spectra the library search found, each through its
/// representative, whose search stands for its cluster.
fn not_searched_note(name: &str, group: &Group, ix: &crate::library::LibIndex) -> Option<String> {
    let (mut total, mut missing) = (0usize, 0usize);
    let mut molecules: Vec<String> = Vec::new(); // none of their spectra searched
    for (ik, t) in &group.spectra {
        let Some(c) = t.col("representative_spectrum_int") else { continue };
        let ids: Vec<i64> = t.rows.iter().filter_map(|r| value_as_i64(&r[c])).collect();
        let not = ids.iter().filter(|&&id| ix.searched(id) == Some(false)).count();
        total += ids.len();
        missing += not;
        if not > 0 && not == ids.len() {
            let ov = &group.overview;
            let label = (0..ov.len())
                .find(|&r| ov.cell(r, "inchikey_first_block").map(value_to_string).as_deref() == Some(ik.as_str()))
                .and_then(|r| ov.cell(r, "Compound_Name").filter(|v| !v.is_null()).map(value_to_string))
                .unwrap_or_else(|| ik.clone());
            molecules.push(label);
        }
    }
    if missing == 0 {
        return None;
    }
    let why = "this release has no FASST search of them";
    Some(if missing == total {
        let (what, it) = if total == 1 { ("the spectrum".to_string(), "it") } else { (format!("any of the {total} spectra"), "them") };
        format!(
            "FASSTrecords has not searched {what} of **{name}**: this release has no FASST search of {it}, so no matches here means not searched, not absent. FASST mode searches {it}."
        )
    } else {
        let mut mols = String::new();
        if !molecules.is_empty() {
            let shown: Vec<&str> = molecules.iter().take(3).map(String::as_str).collect();
            let more = if molecules.len() > 3 { format!(" and {} more", molecules.len() - 3) } else { String::new() };
            mols = format!(" None of the spectra of {}{more} were searched.", shown.join(", "));
        }
        format!(
            "FASSTrecords has not searched {missing} of the {total} spectra of **{name}** ({why}): no matches for those means not searched, not absent.{mols} FASST mode searches them."
        )
    })
}

/// Keep one spectrum per falcon cluster: the representative (the searched
/// spectrum, whose matches the cluster's rows stand for) when it is among the
/// rows, else the member with the closest id. Its row supplies what the results
/// show next to the matches (accession, library, adduct, mirror plot); the
/// representative is not always the lowest id of its cluster (release 1.1 picks
/// the cluster's medoid). Rows without library integer ids (USI / MGF queries)
/// are kept as they are.
pub fn dereplicate(t: &Table) -> Table {
    if !t.has("spectrum_id_int") || !t.has("representative_spectrum_int") {
        let mut t = t.clone();
        for c in ["similar_library_spectra", "unique_spectra_in_mri"] {
            if !t.has(c) {
                let n = t.len();
                t.set_column(c, vec![json!(1); n]);
            }
        }
        return t;
    }
    if t.is_empty() {
        return t.clone();
    }
    let mut t = t.clone();
    let sid: Vec<Option<i64>> = t.column_values("spectrum_id_int").iter().map(value_as_i64).collect();
    let rep: Vec<Option<i64>> = t.column_values("representative_spectrum_int").iter().map(value_as_i64).collect();
    t.set_column("spectrum_id_int", sid.iter().map(|v| json!(v)).collect());
    t.set_column("representative_spectrum_int", rep.iter().map(|v| json!(v)).collect());
    let mut sizes: HashMap<i64, i64> = HashMap::new();
    for r in rep.iter().flatten() {
        *sizes.entry(*r).or_default() += 1;
    }
    t.set_column("similar_library_spectra", rep.iter().map(|r| json!(r.map(|r| sizes[&r]))).collect());
    t.set_column("spectrum_difference", sid.iter().zip(&rep).map(|(s, r)| json!(s.zip(*r).map(|(s, r)| s - r))).collect());

    let rep_c = t.col("representative_spectrum_int").unwrap();
    let diff_c = t.col("spectrum_difference").unwrap();
    let mut order: Vec<usize> = (0..t.len()).filter(|&i| rep[i].is_some()).collect();
    // the representative first (difference 0), then by distance, the lower id first
    order.sort_by_key(|&i| {
        let diff = value_as_i64(&t.rows[i][diff_c]);
        (value_as_i64(&t.rows[i][rep_c]), diff.map_or(u64::MAX, i64::unsigned_abs), diff.unwrap_or(i64::MAX))
    });
    let mut grouped: BTreeMap<i64, Vec<Value>> = BTreeMap::new();
    for i in order {
        let key = rep[i].unwrap();
        let row = &t.rows[i];
        match grouped.get_mut(&key) {
            None => {
                grouped.insert(key, row.clone());
            }
            Some(acc) => {
                for (c, v) in row.iter().enumerate() {
                    if acc[c].is_null() && !v.is_null() {
                        acc[c] = v.clone(); // pandas first(): first non-null per column
                    }
                }
            }
        }
    }
    let mut out = Table { columns: t.columns.clone(), rows: grouped.into_values().collect() };
    out = out.reorder_first(&["representative_spectrum_int"]);
    let reps = out.column_values("representative_spectrum_int");
    out.set_column("spectrum_id_int", reps);
    out
}

fn frames_for_query(group: &Group) -> Option<Table> {
    let frames: Vec<Table> = group.spectra.values().map(dereplicate).filter(|t| !t.is_empty()).collect();
    if frames.is_empty() {
        return None;
    }
    Some(Table::concat(&frames.iter().collect::<Vec<_>>()))
}

fn merge_compound_name(t: &Table, overview: &Table) -> Table {
    let mut ov = Table::new(vec!["inchikey_first_block".into(), "Compound_Name".into()]);
    for r in 0..overview.len() {
        ov.rows.push(vec![
            json!(overview.cell(r, "inchikey_first_block").map(value_to_string).unwrap_or_default()),
            overview.cell(r, "Compound_Name").cloned().unwrap_or(Value::Null),
        ]);
    }
    let mut t = t.clone();
    if t.has("inchikey_first_block") {
        let iks = t.column_values("inchikey_first_block").iter().map(|v| json!(value_to_string(v))).collect();
        t.set_column("inchikey_first_block", iks);
    }
    t.merge_left(&ov, "inchikey_first_block")
}

/// Column order and "Modified" sorting applied before results are shown.
pub fn arrange_results(t: &Table) -> Table {
    if !(t.has("mri_id_int") || t.has("mri")) || t.is_empty() {
        return t.clone();
    }
    let mut t = t.reorder_first(&["best_spectral_match", "modification_site", "Check LC peak"]);
    if t.has("Modified") {
        let order = ["addition", "elimination", "no"];
        let vals: Vec<Value> = t
            .column_values("Modified")
            .iter()
            .map(|v| {
                let s = value_to_string(v).to_lowercase();
                if order.contains(&s.as_str()) { json!(s) } else { Value::Null }
            })
            .collect();
        t.set_column("Modified", vals);
        let c = t.col("Modified").unwrap();
        t.rows.sort_by_key(|r| r[c].as_str().and_then(|s| order.iter().position(|o| *o == s)).unwrap_or(order.len()));
    }
    t
}

/// Port of `filter_analogues_to_parent_datasets`: keep an analogue only where the
/// unmodified compound was found in the same dataset.
/// The rows of a results table whose samples `samples` takes (`Samples`; by the
/// ReDU columns of the rows).
pub fn keep_samples(mut t: Table, samples: Samples) -> Table {
    if samples == Samples::All || t.is_empty() {
        return t;
    }
    match (t.col("LatitudeandLongitude"), t.col("ENVOEnvironmentMaterial")) {
        (Some(ll), Some(env)) => t.rows.retain(|r| crate::geomasst::mappable_cells(&r[ll], &r[env])),
        _ => t.rows.clear(),
    }
    t
}

pub fn filter_analogues_to_parent_datasets(t: &Table) -> Table {
    let delta_col = "Unit Delta Mass";
    if t.is_empty() || !t.has(delta_col) {
        return t.clone();
    }
    let Some(ds_col) = ["ATTRIBUTE_DatasetAccession", "Dataset"].into_iter().find(|c| t.has(c)) else {
        return t.clone();
    };
    let delta: Vec<Option<f64>> = t.column_values(delta_col).iter().map(value_as_f64).collect();
    let ds = t.column_values(ds_col);
    let parents: HashSet<String> = ds.iter().zip(&delta).filter(|(d, x)| **x == Some(0.0) && !d.is_null()).map(|(d, _)| value_to_string(d)).collect();
    let keep: Vec<usize> = (0..t.len())
        .filter(|&i| delta[i] == Some(0.0) || delta[i].is_none() || (!ds[i].is_null() && parents.contains(&value_to_string(&ds[i]))))
        .collect();
    t.take_rows(&keep)
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct RawSearchParams {
    pub mode: String,
    pub min_cosine: f64,
    pub min_peaks: i64,
    #[serde(default)]
    pub min_rank: i64,
    /// The most a match's raw data scan may differ from the query spectrum in
    /// precursor m/z, in ppm of the query's (the pages send 30 by default, in
    /// either mode). FASSTrecords: none (an API client's) keeps any match within
    /// the 0.02 Da FASST searched with; FASST: each query's precursor tolerance, in
    /// place of `prec_tol`. Left out of the search's key when there is none, so the
    /// key of a search without it stays as it was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub prec_ppm: Option<f64>,
    /// FASST: the precursor tolerance in Da of a search without `prec_ppm` (an API
    /// client's; 0.02 when not given).
    #[serde(default)]
    pub prec_tol: Option<String>,
    #[serde(default)]
    pub frag_tol: Option<String>,
    #[serde(default)]
    pub modification_search: bool,
    #[serde(default)]
    pub elimination: bool,
    #[serde(default)]
    pub addition: bool,
    #[serde(default)]
    pub modification_formula: Option<String>,
    #[serde(default)]
    pub modification_mass: Option<String>,
    #[serde(default)]
    pub modification_condition: Option<String>,
    /// The largest mass shift (Da) a modification search looks for, either way,
    /// when it asks for no modification formula or mass (`largest_shift`; the
    /// pages send 100 by default, and only then; none: `DEFAULT_MAX_MODIFICATION_MASS`).
    /// Left out of the search's key when there is none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_modification_mass: Option<f64>,
    #[serde(default)]
    pub analogues_same_dataset: bool,
    /// What FASST scores matches by (`SCORES`); FASSTrecords holds cosine only.
    #[serde(default)]
    pub score: Option<String>,
    /// reverse_cosine only: whose unmatched peaks are ignored, "index" (the raw
    /// data spectrum) or "query".
    #[serde(default)]
    pub reverse: Option<String>,
}

/// The largest mass shift (Da) a modification search looks for where none is given.
pub const DEFAULT_MAX_MODIFICATION_MASS: f64 = 100.0;

/// The largest mass shift a modification search keeps (`fasst::Params::max_delta`,
/// which also sets FASST's window): the shift of the modification formula or mass
/// asked for (`modimass`), whatever its size, otherwise the maximum asked for.
fn largest_shift(max_modification_mass: Option<f64>, modimass: Option<f64>) -> f64 {
    modimass.map_or(max_modification_mass.unwrap_or(DEFAULT_MAX_MODIFICATION_MASS), f64::abs)
}

/// FASST's similarity scores and the result column each one fills.
pub const SCORES: [(&str, &str); 3] = [("cosine", "Cosine"), ("entropy", "Entropy"), ("reverse_cosine", "Reverse Cosine")];

impl RawSearchParams {
    pub fn score(&self) -> &str {
        self.score.as_deref().filter(|s| !s.is_empty()).unwrap_or("cosine")
    }

    pub fn reverse(&self) -> &str {
        self.reverse.as_deref().filter(|s| !s.is_empty()).unwrap_or("index")
    }

    /// The name of the score, as the result column and the form call it.
    fn score_label(&self) -> &'static str {
        SCORES.iter().find(|(s, _)| *s == self.score()).map(|(_, c)| *c).unwrap_or("Cosine")
    }

    /// The checks that need no data: ranges, choices, and what each mode can do.
    fn check(&self) -> Result<()> {
        let (min_cos_allowed, min_peaks_allowed) = if self.mode == "FASST" { (0.3, 1) } else { (0.7, 3) };
        validate::one_of(self.score(), &SCORES.map(|(s, _)| s), "score")?;
        validate::one_of(self.reverse(), &["index", "query"], "reverse cosine side")?;
        if self.mode != "FASST" && self.score() != "cosine" {
            bail!("{} holds cosine scores only. Use FASST to score by {}.", self.mode, self.score_label().to_lowercase());
        }
        if self.min_cosine < min_cos_allowed - 1e-9 || self.min_cosine > 1.0 {
            bail!("Minimum {} must be between {min_cos_allowed} and 1.0 for {}.", self.score_label(), self.mode);
        }
        if self.min_peaks < min_peaks_allowed {
            bail!("Minimum Matching Peaks must be at least {min_peaks_allowed} for {}.", self.mode);
        }
        if let Some(c) = &self.modification_condition {
            validate::one_of(c, &["Raw file", "ATTRIBUTE_DatasetAccession", "NCBITaxonomy"], "modification condition")?;
        }
        if let Some(f) = &self.modification_formula {
            validate::formula_like(f.trim(), "Modification formula")?;
        }
        if let Some(m) = self.max_modification_mass {
            if !(m.is_finite() && m > 0.0) {
                bail!("Maximum modification mass (Da) must be above 0.");
            }
        }
        if self.min_rank < 0 || self.min_rank > 10 {
            bail!("Minimum Annotation Rank must be between 0 and 10.");
        }
        if let Some(ppm) = self.prec_ppm {
            // 1,000 ppm is 1 Da at m/z 1,000: wider than any search needs
            if !(ppm.is_finite() && ppm > 0.0 && ppm <= 1000.0) {
                bail!("Precursor Tolerance (ppm) must be above 0 and at most 1,000.");
            }
        }
        Ok(())
    }
}

/// The score column of a results table (FASST names it after the score).
pub fn score_column(t: &Table) -> Option<&'static str> {
    SCORES.iter().map(|(_, c)| *c).find(|c| t.has(c))
}

/// Stricter thresholds than the search used, chosen afterwards on the GeoMASST
/// and LifeMASST pages. They can only narrow the matches down: what the search
/// did not return is not there to add.
#[derive(Clone, Copy, Debug, Default, Deserialize)]
pub struct Strictness {
    #[serde(default)]
    pub min_score: Option<f64>,
    #[serde(default)]
    pub min_peaks: Option<i64>,
}

/// The matches (one row per sample) at least this similar and sharing at least
/// this many peaks.
pub fn filter_matches(t: &Table, s: Strictness) -> Table {
    let score = score_column(t);
    let at_least = |r: usize, col: &str, min: f64| t.cell(r, col).and_then(value_as_f64).map(|v| v >= min - 1e-9).unwrap_or(false);
    let keep: Vec<usize> = (0..t.len())
        .filter(|&r| match (s.min_score, score) {
            (Some(m), Some(c)) => at_least(r, c, m),
            _ => true,
        })
        .filter(|&r| match s.min_peaks {
            Some(m) if t.has("Matching Peaks") => at_least(r, "Matching Peaks", m as f64),
            _ => true,
        })
        .collect();
    t.take_rows(&keep)
}

pub fn filter_all(tables: &IndexMap<String, Table>, s: Strictness) -> IndexMap<String, Table> {
    tables.iter().map(|(n, t)| (n.clone(), filter_matches(t, s))).collect()
}

/// The input and matches a GeoMASST or LifeMASST run used, kept in the session
/// folder so a stricter setting only filters them again. `key` identifies a search
/// run from those pages, so the same search is not repeated.
#[derive(Clone, Default, Deserialize, Serialize)]
pub struct StoredMatches {
    #[serde(default)]
    pub key: String,
    pub query_table: Table,
    pub results: IndexMap<String, Table>,
    /// molecule name -> the search it came from ("<search>:<name in that search>")
    #[serde(default)]
    pub origins: IndexMap<String, String>,
    /// Molecules whose matches are this session's StructureMASST results (origin
    /// "structuremasst:<name>"): on disk they are not copied but taken from the
    /// session when read (`with_session_results`), so they also follow rows
    /// removed there since.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub from_session: Vec<String>,
    /// The library entries of the molecules searched on the page, by their names
    /// there (the page's "Available Library Entries"), kept next to the matches
    /// (`library_path`) so the page reads them without the matches
    #[serde(skip)]
    pub library: IndexMap<String, Group>,
}

const FROM_SESSION: &str = "structuremasst:";

/// Where a matches file keeps its library entries (`matches.library.json` for
/// `matches.json`).
fn library_path(path: &Path) -> PathBuf {
    path.with_extension("library.json")
}

/// The library entries stored with a page's matches (see StoredMatches::library).
pub fn read_library(path: &Path) -> IndexMap<String, Group> {
    crate::store::read_json(&library_path(path)).unwrap_or_default()
}

/// The library entries of molecules a search just added to a page (`library`, by
/// their names in that search, `origin`) under the names they have on the page,
/// as new_matches and add_matches gave them.
pub fn add_library(m: &mut StoredMatches, library: IndexMap<String, Group>, origin: &str) {
    for (name, g) in library {
        let id = format!("{origin}:{name}");
        if let Some(target) = m.origins.iter().find(|(_, o)| **o == id).map(|(t, _)| t.clone()) {
            m.library.insert(target, g);
        }
    }
}

impl StoredMatches {
    /// The molecules searched on the page itself, with their matches (the others
    /// are this session's StructureMASST results, kept there).
    pub fn searched_here(&self) -> Vec<(&str, &Table)> {
        self.results
            .iter()
            .filter(|(n, _)| !self.from_session.contains(n) && !self.origins.get(*n).is_some_and(|o| o.starts_with(FROM_SESSION)))
            .map(|(n, t)| (n.as_str(), t))
            .collect()
    }
}

impl StoredMatches {
    /// The matches of the molecules kept in the session (`from_session`), from the
    /// session's results as they are now. A molecule the session no longer has is
    /// left out.
    pub fn with_session_results(mut self, session_results: Option<&IndexMap<String, Table>>) -> StoredMatches {
        if self.from_session.is_empty() {
            return self;
        }
        for name in std::mem::take(&mut self.from_session) {
            let source = self.origins.get(&name).and_then(|o| o.strip_prefix(FROM_SESSION)).map(String::from);
            match source.and_then(|s| session_results.and_then(|r| r.get(&s)).map(|t| (s, t))) {
                Some((s, t)) => {
                    let mut t = t.clone();
                    if s != name {
                        let n = t.len();
                        t.set_column("query_name", vec![json!(name); n]);
                    }
                    self.results.insert(name, t);
                }
                None => {
                    self.results.shift_remove(&name);
                    self.origins.shift_remove(&name);
                }
            }
        }
        self
    }
}

/// A page's molecules after a run: these replace what it showed.
pub fn new_matches(query_table: Table, results: IndexMap<String, Table>, origin: &str) -> StoredMatches {
    let origins = results.keys().map(|n| (n.clone(), format!("{origin}:{n}"))).collect();
    StoredMatches { key: String::new(), query_table, results, origins, from_session: Vec::new(), library: IndexMap::new() }
}

/// "Add to existing": the new molecules join the current ones as molecules of their
/// own, as in a batch search - a name another search already uses gets a number
/// (Input_query_2). The same search again (`origin` and name) only refreshes its own
/// molecule, so repeating a run - the sliders do - never duplicates anything.
pub fn add_matches(cur: StoredMatches, query_table: &Table, results: &IndexMap<String, Table>, origin: &str) -> StoredMatches {
    let mut out = cur;
    let mut qt = query_table.clone();
    for (name, table) in results {
        let id = format!("{origin}:{name}");
        let target = match out.origins.iter().find(|(_, o)| **o == id) {
            Some((existing, _)) => existing.clone(),
            None => (1..)
                .map(|i| if i == 1 { name.clone() } else { format!("{name}_{i}") })
                .find(|n| !out.results.contains_key(n))
                .unwrap_or_else(|| name.clone()),
        };
        let mut t = table.clone();
        if target != *name {
            rename_molecule(&mut qt, &mut t, name, &target);
        }
        out.results.insert(target.clone(), t);
        out.origins.insert(target, id);
    }
    let mut merged = if out.query_table.columns.is_empty() { qt } else { Table::concat(&[&out.query_table, &qt]) };
    let mut seen = HashSet::new();
    merged.rows.retain(|r| seen.insert(serde_json::to_string(r).unwrap_or_default()));
    out.query_table = merged;
    out.key = String::new();
    out
}

/// A molecule's new name, in its query rows and in its matches.
fn rename_molecule(query_table: &mut Table, matches: &mut Table, from: &str, to: &str) {
    if let Some(c) = query_table.col("name") {
        for r in query_table.rows.iter_mut() {
            if value_to_string(&r[c]).trim() == from {
                r[c] = json!(to);
            }
        }
    }
    let n = matches.len();
    matches.set_column("query_name", vec![json!(to); n]);
}

/// A search for one structure is called Input_query; named after what was typed
/// into the name field, when something was, it reads as a molecule on the map and
/// the tree.
fn name_typed_search(input: &SearchInput, query_table: &mut Table, results: &mut IndexMap<String, Table>, library: &mut IndexMap<String, Group>) {
    let typed = sanitize_batch_name(input.name_query.trim(), Flavor::Shortcut);
    if typed.is_empty() || results.len() != 1 || !results.contains_key("Input_query") || results.contains_key(&typed) {
        return;
    }
    let mut t = results.shift_remove("Input_query").unwrap_or_default();
    rename_molecule(query_table, &mut t, "Input_query", &typed);
    results.insert(typed.clone(), t);
    if let Some(g) = library.shift_remove("Input_query") {
        library.insert(typed, g);
    }
}

/// The names of a matches file's molecules, kept next to it (`matches.names.json`
/// for `matches.json`) so a page can list them without reading the matches.
fn names_path(path: &Path) -> PathBuf {
    path.with_extension("names.json")
}

/// Names of the molecules a page currently shows, from its stored matches.
pub fn current_molecules(path: &Path) -> Vec<String> {
    if let Some(names) = std::fs::read(names_path(path)).ok().and_then(|b| serde_json::from_slice(&b).ok()) {
        return names;
    }
    read_matches(path).map(|m| m.results.keys().cloned().collect()).unwrap_or_default()
}

/// Stored matches as written: the molecules kept in the session (`from_session`)
/// have no table yet, see `StoredMatches::with_session_results`.
pub fn read_matches(path: &Path) -> Option<StoredMatches> {
    let mut m: StoredMatches = crate::store::read_json(path)?;
    m.library = read_library(path);
    Some(m)
}

/// Stored matches with the tables of the molecules the session keeps, taken from
/// the session's results as they are now (only those tables are copied).
pub async fn resolve_matches(session: &SessionRef, m: StoredMatches) -> StoredMatches {
    if m.from_session.is_empty() {
        return m;
    }
    let wanted: HashSet<&str> = m.from_session.iter().filter_map(|n| m.origins.get(n)).filter_map(|o| o.strip_prefix(FROM_SESSION)).collect();
    let tables: IndexMap<String, Table> = {
        let s = session.lock().await;
        s.data
            .raw_results
            .as_ref()
            .map(|r| r.iter().filter(|(k, _)| wanted.contains(k.as_str())).map(|(k, t)| (k.clone(), t.clone())).collect())
            .unwrap_or_default()
    };
    m.with_session_results(Some(&tables))
}

/// Store matches compressed (`<path>.zst`, src/store.rs), with the names of their
/// molecules next to them. Molecules that came from this session's StructureMASST
/// results are not copied: the session keeps them.
pub fn write_matches(path: &Path, m: &StoredMatches) -> Result<()> {
    #[derive(Serialize)]
    struct OnDisk<'a> {
        key: &'a str,
        query_table: &'a Table,
        results: IndexMap<&'a str, &'a Table>,
        origins: &'a IndexMap<String, String>,
        #[serde(skip_serializing_if = "Vec::is_empty")]
        from_session: Vec<&'a str>,
    }
    let empty = Table::default();
    let mut from_session: Vec<&str> = m.from_session.iter().map(String::as_str).collect();
    let results = m
        .results
        .iter()
        .map(|(name, t)| {
            let kept = m.origins.get(name).is_some_and(|o| o.starts_with(FROM_SESSION));
            if kept && !from_session.contains(&name.as_str()) {
                from_session.push(name);
            }
            (name.as_str(), if kept { &empty } else { t })
        })
        .collect();
    crate::store::write_json(path, &OnDisk { key: &m.key, query_table: &m.query_table, results, origins: &m.origins, from_session })?;
    // only the library entries of molecules the page still has
    let library: IndexMap<&String, &Group> = m.library.iter().filter(|(n, _)| m.results.contains_key(*n)).collect();
    if library.is_empty() {
        crate::store::remove_json(&library_path(path));
    } else {
        crate::store::write_json(&library_path(path), &library)?;
    }
    crate::store::write_plain(&names_path(path), &m.results.keys().collect::<Vec<_>>())
}

fn search_key(input: &SearchInput, raw: &RawSearchParams, upload: Option<&Upload>) -> String {
    let mut h = sha1_smol::Sha1::new();
    h.update(serde_json::to_string(&(input, raw)).unwrap_or_default().as_bytes());
    if let Some(u) = upload {
        h.update(u.filename.as_bytes());
        h.update(&u.bytes);
    }
    h.digest().to_string()
}

/// Do the groups contain direct USI or MGF queries, or MassQL queries (which
/// only FASST can search)?
pub fn has_direct_spectra(groups: &IndexMap<String, Group>, mgf: &IndexMap<String, MgfSpectrum>) -> bool {
    groups.values().flat_map(|g| g.spectra.values()).any(|t| {
        t.column_values("query_spectrum_id").iter().any(|v| {
            let s = value_to_string(v);
            !v.is_null() && (s.starts_with("mzspec:") || mgf.contains_key(&s) || validate::is_massql(&s))
        })
    })
}

/// Are the result sets MassQL queries: "all", "some" or none (None)? The page
/// leaves out the settings a MassQL query does not use.
pub fn massql_groups(groups: &IndexMap<String, Group>) -> Option<&'static str> {
    let n = groups.values().filter(|g| massql_of(g).is_some()).count();
    match n {
        0 => None,
        _ if n == groups.len() => Some("all"),
        _ => Some("some"),
    }
}

/// A MassQL query's matches as the results table shows them: each sample's
/// first matching scan in the spectrum viewer, and its LC peak.
fn massql_results(mut t: Table, name: &str) -> Table {
    if t.is_empty() {
        return t;
    }
    let usis = t.column_values("USI");
    let mz = t.column_values("Precursor_MZ");
    t.set_column("best_spectral_match", usis.iter().map(|u| json!(links::library_spectrum_link(&value_to_string(u)))).collect());
    t.set_column("Check LC peak", usis.iter().zip(&mz).map(|(u, m)| json!(links::dashboard_eic_url(&value_to_string(u), m, 0.05))).collect());
    let n = t.len();
    t.set_column("query_name", vec![json!(name); n]);
    arrange_results(&t)
}

/// The raw data matches of every result set in one table: `query_name` (the
/// result set's name) first, then every column any of them has, in the order
/// they first appear. A sample several molecules or queries matched has a row
/// for each.
pub fn all_results(results: &IndexMap<String, Table>) -> Table {
    let tables: Vec<&Table> = results.values().collect();
    let mut t = Table::concat(&tables);
    let names: Vec<Value> = results.iter().flat_map(|(name, r)| std::iter::repeat_n(json!(name), r.len())).collect();
    t.set_column("query_name", names);
    t.reorder_first(&["query_name"])
}

/// "1", "1 and 3", "1, 2 and 3".
fn and_list(ks: &[usize]) -> String {
    let ks: Vec<String> = ks.iter().map(usize::to_string).collect();
    match ks.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} and {last}", rest.join(", ")),
        _ => ks.join(""),
    }
}

/// FASST2's warnings shown with a MassQL search's results: all but its note that
/// queries see the peaks it stores, which the MassQL box's help gives instead.
fn fasst2_warning_shown(w: &str) -> bool {
    !w.trim_start().to_ascii_lowercase().starts_with("queries see the stored peaks")
}

/// What the user should know about a MassQL run: that FASST2 stopped one of its
/// runs early, or that its scans are in files without ReDU metadata.
fn massql_notes(name: &str, o: &fasst::MassqlOutcome) -> Vec<String> {
    use crate::pyfmt::thousands;
    let mut notes = Vec::new();
    let (scans, n) = (thousands(o.scans as i64), o.joined.max(1));
    for s in &o.stopped {
        // a stop of one of the queries it joins, or (0) of the search of all of them
        let one = n > 1 && s.query > 0;
        let until_then = if one {
            format!("the results hold the scans it found until then and those of the other queries ({scans} matching scans in all)")
        } else {
            format!("its results are the samples of the {scans} matching scans found until then")
        };
        let which = if one { format!("query {} of {n} of the MassQL query **{name}**", s.query) } else { format!("the MassQL query **{name}**") };
        match (s.status.as_str(), s.stop_reason.as_deref()) {
            (_, Some("timeout")) => notes.push(format!("FASST2 stopped {which} at its time limit: {until_then}.")),
            ("CANCELLED", _) => {
                let mut which = which;
                which[..1].make_ascii_uppercase();
                notes.push(format!("{which} was cancelled at FASST2: {until_then}."))
            }
            (status, _) => {
                let why = s.error.clone().unwrap_or_else(|| status.to_lowercase());
                notes.push(format!("FASST2's run of {which} failed ({why}): {until_then}."));
            }
        }
    }
    if let Some(cut) = o.export_cut {
        notes.push(format!(
            "FASST2 exports at most {} matching scans of a MassQL search, and **{name}** matched more: its results are the samples \
             of the scans in the part of the index FASST2 had searched by then. A more selective query finds every match.",
            thousands(cut)
        ));
    }
    if !o.truncated.is_empty() {
        let max = o.max_matches.map_or_else(|| scans.clone(), thousands);
        // FASST2's limit for its MassQL jobs, or this server's own (FASST_MASSQL_MAX_MATCHES) for an export,
        // which keeps the scans it finds first (FASST2 searches the index in parallel)
        let (limit, kept) = if o.exported {
            (format!("This server keeps at most {max} matching scans of a MassQL query"), format!("{max} of them"))
        } else {
            (format!("FASST2 returns at most {max} matching scans for a MassQL query"), format!("the first {max} scans in the index"))
        };
        notes.push(if n > 1 {
            let queries = if o.truncated.len() > 1 { "queries" } else { "query" };
            let kept = if o.exported { format!("{max} scans") } else { format!("the first {max} scans in the index") };
            format!(
                "{limit}, and {queries} {} of the {n} that **{name}** joins matched more: the results hold {kept} of each. A more \
                 selective query finds every match.",
                and_list(&o.truncated)
            )
        } else {
            format!("{limit}, and **{name}** matched more: its results are the samples of {kept}. A more selective query finds every match.")
        });
    }
    if o.scans > 0 && o.table.is_empty() {
        notes.push(format!("**{name}** matched {scans} scans, none of them in a file with ReDU metadata."));
    }
    notes
}

/// Where a page has "Exclude synthesis libraries": under each molecule's spectra
/// (the StructureMASST page), or under "Advanced search options" (the pages whose
/// search goes on to the raw data at once).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SynthesisBox {
    PerMolecule,
    SearchOption,
}

/// The raw data search for every query group; returns name → ReDU-annotated matches.
/// `synthesis_box` says where the page lets a query's synthesis spectra back in,
/// for the note on the queries skipped.
#[allow(clippy::too_many_arguments)]
pub async fn raw_results_for(
    app: &AppState,
    ctx: &JobCtx,
    groups: &IndexMap<String, Group>,
    mgf: &IndexMap<String, MgfSpectrum>,
    p: &RawSearchParams,
    output_folder: &Path,
    samples: Samples,
    synthesis_box: SynthesisBox,
) -> Result<IndexMap<String, Table>> {
    p.check()?;
    if p.mode == "FASSTrecords" && has_direct_spectra(groups, mgf) {
        bail!("FASSTrecords cannot run for USI, MGF, pasted spectrum or MassQL input (no library spectrum_id_int available). Use FASST.");
    }

    let mut new_results: IndexMap<String, Table> = IndexMap::new();
    // queries left without library spectra to search: skipped, and named in a note
    let mut nothing_to_search: Vec<&String> = Vec::new();
    match p.mode.as_str() {
        "FASSTrecords" => {
            ctx.progress("Loading the ReDU metadata…");
            let redu_table = app.redu().await?;
            let library = app.lib_index().await?;
            let thresholds =
                records::Thresholds { min_cosine: p.min_cosine, min_peaks: p.min_peaks, min_rank: p.min_rank, max_ppm: p.prec_ppm };
            for (i, (name, group)) in groups.iter().enumerate() {
                let Some(df_for_name) = frames_for_query(group) else {
                    nothing_to_search.push(name);
                    continue;
                };
                if let Some(note) = not_searched_note(name, group, &library) {
                    ctx.warn(note);
                }
                ctx.progress(format!("Searching raw data for {name} ({}/{})…", i + 1, groups.len()));
                let redu: Table = records::search(&app.db, &redu_table, &df_for_name, thresholds, samples).await?;
                if !redu.has("Cosine") || !redu.has("Matching Peaks") {
                    new_results.insert(name.clone(), Table::default());
                    continue;
                }
                let mut redu = redu;
                if redu.has("mri_id_int") {
                    redu = merge_compound_name(&redu, &group.overview);
                    let n = redu.len();
                    redu.set_column("query_name", vec![json!(name); n]);
                }
                new_results.insert(name.clone(), arrange_results(&redu));
            }
        }
        "FASST" => {
            let prec_tol = validate::number(p.prec_tol.as_deref().unwrap_or("0.02"), "Precursor Tolerance")?;
            let frag_tol = validate::number(p.frag_tol.as_deref().unwrap_or("0.02"), "Fragment Tolerance")?;
            if !(0.0..=10.0).contains(&prec_tol) || !(0.0..=10.0).contains(&frag_tol) {
                bail!("Tolerances must be between 0 and 10 Da.");
            }

            // FASST is searched from here (src/fasst.rs), with the shared ReDU table
            ctx.progress("Loading the ReDU metadata…");
            let redu_table = app.redu().await?;
            ctx.progress("Checking the FASST API…");
            let mut fasst_works = false;
            for attempt in 1..=3 {
                if app.fasst.healthy().await {
                    fasst_works = true;
                    break;
                }
                if attempt < 3 {
                    tokio::time::sleep(std::time::Duration::from_millis(500)).await;
                }
            }
            if !fasst_works {
                bail!(
                    "The FASST API is not responding after multiple attempts. Please try again later or contact support. \
                     FASSTrecords mode remains available."
                );
            }

            let mut modimass: Option<f64> = None;
            if p.modification_search {
                let formula = p.modification_formula.as_deref().unwrap_or("").trim();
                if !formula.is_empty() {
                    let v = app
                        .worker
                        .call("formula_mass", json!({"formula": formula}))
                        .await
                        .with_context(|| format!("Could not parse modification formula '{formula}'"))?;
                    modimass = value_as_f64(&v);
                } else if let Some(m) = p.modification_mass.as_deref().map(str::trim).filter(|m| !m.is_empty()) {
                    modimass = Some(validate::number(m, "Modification mass")?);
                }
            }
            let condition = if p.modification_search { p.modification_condition.clone() } else { None };
            let max_delta = largest_shift(p.max_modification_mass, modimass);
            let fasst_params = fasst::Params {
                database: "metabolomicspanrepo_index".into(),
                analog: p.modification_search,
                precursor_mz_tol: prec_tol,
                fragment_mz_tol: frag_tol,
                precursor_ppm: p.prec_ppm,
                min_score: p.min_cosine,
                matching_peaks: p.min_peaks,
                modimass,
                max_delta,
                elimination: p.modification_search && p.elimination,
                addition: p.modification_search && p.addition,
                modification_condition: condition.clone(),
                score: p.score().to_string(),
                reverse: p.reverse().to_string(),
                output_folder: Some(output_folder.to_path_buf()),
            };

            // what FASST2 says about how it runs MassQL queries, once per search
            let mut fasst2_said: HashSet<String> = HashSet::new();
            for (i, (name, group)) in groups.iter().enumerate() {
                let Some(df_for_name) = frames_for_query(group) else {
                    nothing_to_search.push(name);
                    continue;
                };
                let ids: Vec<String> = df_for_name.column_values("query_spectrum_id").iter().map(value_to_string).collect();
                // a MassQL query: FASST2 runs it over the index as written (the
                // scores, peaks and tolerances above are the query's own)
                if let Some(query) = ids.iter().find(|s| validate::is_massql(s)) {
                    let step = format!("Running the MassQL query {name} with FASST2 ({}/{})", i + 1, groups.len());
                    ctx.progress(format!("{step}…"));
                    let progress = |m: String| ctx.progress(format!("{step}: {m}…"));
                    let out = match app.fasst.massql_search(&redu_table, query, &fasst_params.database, &progress).await {
                        Ok(out) => out,
                        // with other queries to search, one query FASST2 cannot run is a note
                        Err(e) if groups.len() > 1 => {
                            ctx.warn(format!("**{name}** was not searched: {e:#}"));
                            new_results.insert(name.clone(), Table::default());
                            continue;
                        }
                        Err(e) => return Err(e),
                    };
                    for note in massql_notes(name, &out) {
                        ctx.warn(note);
                    }
                    for w in out.warnings.iter().filter(|w| fasst2_warning_shown(w) && fasst2_said.insert(w.to_string())) {
                        ctx.warn(format!("FASST2: {w}"));
                    }
                    // hundreds of thousands of samples take seconds: not on the server's async threads
                    let (table, n) = (out.table, name.clone());
                    new_results.insert(name.clone(), tokio::task::spawn_blocking(move || massql_results(keep_samples(table, samples), &n)).await?);
                    continue;
                }
                ctx.progress(format!("Searching raw data with FASST for {name} ({}/{})… this can take several minutes", i + 1, groups.len()));
                let is_mgf = ids.iter().any(|s| mgf.contains_key(s));
                let (table, failed) = if is_mgf {
                    let spectra: Vec<(String, Value, Value)> =
                        ids.iter().filter_map(|s| mgf.get(s).map(|m| (s.clone(), m.precursor_mz.clone(), m.peaks.clone()))).collect();
                    app.fasst.peak_matches(&redu_table, &spectra, &fasst_params).await?
                } else {
                    app.fasst.library_matches(&redu_table, &df_for_name, &fasst_params).await?
                };
                if !failed.is_empty() {
                    ctx.warn(fasst_failure_note(name, &failed, ids.len()));
                }
                let mut redu = table;
                if !redu.is_empty() {
                    if !redu.has("lib_usi") {
                        let lib_usi = redu.column_values("query_spectrum_id").iter().map(|v| json!(links::library_usi(&value_to_string(v)))).collect();
                        redu.set_column("lib_usi", lib_usi);
                    }
                    let usis = redu.column_values("USI");
                    let libs = redu.column_values("lib_usi");
                    let best: Vec<Value> = usis
                        .iter()
                        .zip(&libs)
                        .map(|(u, l)| {
                            let l = if l.is_null() { String::new() } else { value_to_string(l) };
                            json!(if l.is_empty() { String::new() } else { links::spectraresolver_link(&value_to_string(u), &l) })
                        })
                        .collect();
                    redu.set_column("best_spectral_match", best);
                    if !redu.has("Precursor_MZ") && is_mgf && redu.has("query_spectrum_id") {
                        let pmz = redu.column_values("query_spectrum_id").iter().map(|v| mgf.get(&value_to_string(v)).map(|m| m.precursor_mz.clone()).unwrap_or(Value::Null)).collect();
                        redu.set_column("Precursor_MZ", pmz);
                    }
                    let lc = redu.column_values("Check LC peak");
                    if redu.has("Precursor_MZ") {
                        let mz = redu.column_values("Precursor_MZ");
                        let filled = lc
                            .iter()
                            .enumerate()
                            .map(|(r, v)| {
                                if v.is_null() || value_to_string(v).trim().is_empty() {
                                    json!(links::dashboard_eic_url(&value_to_string(&usis[r]), &mz[r], 0.05))
                                } else {
                                    v.clone()
                                }
                            })
                            .collect();
                        redu.set_column("Check LC peak", filled);
                    } else {
                        redu.set_column("Check LC peak", lc);
                    }
                    if !is_mgf && redu.has("inchikey_first_block") {
                        redu = merge_compound_name(&redu, &group.overview);
                    }
                    let n = redu.len();
                    redu.set_column("query_name", vec![json!(name); n]);
                }
                new_results.insert(name.clone(), arrange_results(&redu));
            }
            if p.analogues_same_dataset {
                for t in new_results.values_mut() {
                    *t = filter_analogues_to_parent_datasets(t);
                }
            }
            // only now: the parent's datasets above count all of its samples
            for t in new_results.values_mut() {
                *t = keep_samples(std::mem::take(t), samples);
            }
        }
        other => bail!("unknown mode {other}"),
    }
    for note in nothing_to_search_notes(&nothing_to_search, groups, synthesis_box) {
        ctx.warn(note);
    }
    Ok(new_results)
}

/// The notes on the queries the raw data search skipped, having no library spectra
/// left to search: one for those whose spectra are all in synthesis libraries,
/// saying where to untick "Exclude synthesis libraries" to search them, and one for
/// the rest (their spectra removed). Each names a single query and counts several,
/// as a split search can skip hundreds.
fn nothing_to_search_notes(names: &[&String], groups: &IndexMap<String, Group>, place: SynthesisBox) -> Vec<String> {
    let (synthesis, other): (Vec<&String>, Vec<&String>) =
        names.iter().copied().partition(|n| groups.get(*n).is_some_and(|g| g.synthesis.values().any(|t| !t.is_empty())));
    let who = |names: &[&String]| if names.len() == 1 { format!("**{}**", names[0]) } else { format!("{} molecules", names.len()) };
    let mut notes = Vec::new();
    if !synthesis.is_empty() {
        let one = synthesis.len() == 1;
        let (has, was, them) = if one { ("has", "was", "it") } else { ("have", "were", "them") };
        let place = match place {
            SynthesisBox::PerMolecule => format!("under {} spectra (Molecules by InChIKey)", if one { "its" } else { "their" }),
            SynthesisBox::SearchOption => "under \"Advanced search options\"".to_string(),
        };
        notes.push(format!(
            "{} {has} library spectra only in synthesis libraries and {was} skipped: untick \"Exclude synthesis libraries\" {place} to search {them}.",
            who(&synthesis)
        ));
    }
    if !other.is_empty() {
        notes.push(format!("No library spectra left to search for {}, skipping.", who(&other)));
    }
    notes
}

pub async fn raw_search(app: Arc<AppState>, session: SessionRef, ctx: JobCtx, p: RawSearchParams) -> Result<Value> {
    let (groups, mgf, dir) = {
        let s = session.lock().await;
        (s.data.groups.clone(), s.data.mgf_store.clone(), s.dir.clone())
    };
    if groups.is_empty() {
        bail!("Run 'Get Available Spectra' first.");
    }
    let results = raw_results_for(&app, &ctx, &groups, &mgf, &p, &dir, Samples::All, SynthesisBox::PerMolecule).await?;
    let mut s = session.lock().await;
    *s.data.raw_results_mut() = Some(results);
    s.data.raw_mode = Some(p.mode.clone());
    s.save()?;
    Ok(json!({"ok": true}))
}

/// The library entries a search from the DomainMASST, LifeMASST and GeoMASST pages
/// finds, the queries split into one per molecule when asked (`input.split`), and
/// the query table and spectra to search them by.
async fn shortcut_library(
    app: &AppState,
    ctx: &JobCtx,
    input: &SearchInput,
    upload: Option<Upload>,
) -> Result<(Table, IndexMap<String, Group>, IndexMap<String, MgfSpectrum>)> {
    ctx.progress("Preparing structures…");
    let tanimoto = Some(tanimoto_threshold(&input)?);
    let (mut query_table, mgf) = build_query_table(app, input, upload, Flavor::Shortcut).await?;
    let mut groups = library_groups(app, ctx, &query_table, tanimoto, &mgf, input.exclude_synthesis).await?;
    // a query whose spectra are all set aside has nothing to search
    groups.retain(|_, g| g.spectra.values().any(|t| !t.is_empty()));
    if groups.is_empty() {
        bail!("No spectra available for this input.");
    }
    if input.split {
        groups = split_queries(groups, &mut query_table);
    }
    Ok((query_table, groups, mgf))
}

/// Library + raw data search from the shared controls on the DomainMASST,
/// LifeMASST and GeoMASST pages, keeping the matched samples the page uses
/// (`samples`): the query table, the library entries and the matches of each
/// query. Does not touch the StructureMASST results.
pub async fn shortcut_search(
    app: &AppState,
    ctx: &JobCtx,
    input: &SearchInput,
    upload: Option<Upload>,
    p: &RawSearchParams,
    output_folder: &Path,
    samples: Samples,
) -> Result<(Table, IndexMap<String, Group>, IndexMap<String, Table>)> {
    let (query_table, groups, mgf) = shortcut_library(app, ctx, input, upload).await?;
    let results = raw_results_for(app, ctx, &groups, &mgf, p, output_folder, samples, SynthesisBox::SearchOption).await?;
    Ok((query_table, groups, results))
}

/// What a search from a page found and where it came from: the query table, the
/// matches and the library entries of each query, and the search's key (the
/// origin of its molecules on the page).
pub struct PageSearch {
    pub query_table: Table,
    pub results: IndexMap<String, Table>,
    pub library: IndexMap<String, Group>,
    pub key: String,
}

/// shortcut_search, unless the matches stored at `store` came from the same search
/// (same input, settings and file): then those, without searching again.
pub async fn stored_shortcut_search(
    app: &AppState,
    ctx: &JobCtx,
    input: &SearchInput,
    upload: Option<Upload>,
    p: &RawSearchParams,
    output_folder: &Path,
    store: &Path,
    samples: Samples,
) -> Result<PageSearch> {
    let key = search_key(input, p, upload.as_ref());
    if let Some(mut m) = read_matches(store).filter(|m| m.key == key) {
        // stored with samples the page does not keep (before it kept only the
        // ones it uses): stored again without them, so it is read quickly next time
        let stored: usize = m.results.values().map(Table::len).sum();
        for t in m.results.values_mut() {
            *t = keep_samples(std::mem::take(t), samples);
        }
        let mut changed = m.results.values().map(Table::len).sum::<usize>() < stored;
        // stored before searches kept their library entries: those found again,
        // without searching raw data again (one query has the name its matches got)
        if m.library.is_empty() {
            match shortcut_library(app, ctx, input, upload).await {
                Ok((_, mut library, _)) => {
                    if let (1, Some(name)) = (library.len(), m.results.keys().next().filter(|_| m.results.len() == 1)) {
                        let (_, g) = library.pop().unwrap_or_default();
                        library.insert(name.clone(), g);
                    }
                    library.retain(|n, _| m.results.contains_key(n));
                    m.library = library;
                    changed = true;
                }
                Err(e) => ctx.log(format!("The library entries of this search could not be found again: {e:#}")),
            }
        }
        if changed {
            write_matches(store, &m)?;
        }
        return Ok(PageSearch { query_table: m.query_table, results: m.results, library: m.library, key });
    }
    let (mut query_table, mut library, mut results) = shortcut_search(app, ctx, input, upload, p, output_folder, samples).await?;
    name_typed_search(input, &mut query_table, &mut results, &mut library);
    let m = StoredMatches { key: key.clone(), query_table, results, library, ..Default::default() };
    write_matches(store, &m)?;
    Ok(PageSearch { query_table: m.query_table, results: m.results, library: m.library, key })
}

// ---------------------------------------------------------------------------
// Downstream: DomainMASST
// ---------------------------------------------------------------------------

/// File-name safe version of a query name.
pub fn safe_name(name: &str) -> String {
    let s: String = name.chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' || c == '.' { c } else { '_' }).collect();
    if s.is_empty() || s.starts_with('.') { format!("q{s}") } else { s }
}

fn write_tsv(path: &Path, t: &Table) -> Result<()> {
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    w.write_record(&t.columns)?;
    for r in &t.rows {
        w.write_record(r.iter().map(|v| if v.is_null() { String::new() } else { value_to_string(v) }))?;
    }
    w.flush()?;
    Ok(())
}

/// The DomainMASST (microbe_masst) input. It knows a match's score as Cosine,
/// whichever score FASST used.
/// Are some of these matches a MassQL query's?
fn holds_massql(t: &Table) -> bool {
    t.column_values(fasst::MASSQL_MATCH).iter().any(|v| !v.is_null())
}

/// microbe_masst's input: USI, Cosine (the search's score), Matching Peaks, Delta
/// Mass and Status. A MassQL match has no score; its Matching Peaks are the
/// fragments its query asked for and found, its Delta Mass is 0.
fn topic_masst_input(t: &Table) -> Table {
    let score = score_column(t);
    let massql: Vec<bool> = t.column_values(fasst::MASSQL_MATCH).iter().map(|v| !v.is_null()).collect();
    let any_massql = massql.contains(&true);
    // (microbe_masst's column, the results' column)
    let keep: Vec<(&str, &str)> = [("USI", "USI"), ("Cosine", score.unwrap_or("Cosine")), ("Matching Peaks", "Matching Peaks"), ("Delta Mass", "Delta Mass")]
        .into_iter()
        .filter(|(to, from)| t.has(from) || (any_massql && *to != "USI"))
        .collect();
    let mut out = Table::new(keep.iter().map(|(to, _)| to.to_string()).collect());
    for (r, &is_massql) in massql.iter().enumerate() {
        out.rows.push(
            keep.iter()
                .map(|(to, from)| match t.cell(r, from).filter(|v| !v.is_null()) {
                    Some(v) => v.clone(),
                    None if is_massql && *to == "Matching Peaks" => t.cell(r, fasst::MATCHED_FRAGMENTS).cloned().unwrap_or(json!(0)),
                    None if is_massql && *to == "Delta Mass" => json!(0.0),
                    None => Value::Null,
                })
                .collect(),
        );
    }
    let n = out.len();
    out.set_column("Status", vec![json!(1); n]);
    out
}

/// microbe_masst's DomainMASST trees for a matches file. Matches of MassQL
/// queries often share few peaks (a query may ask for a single fragment): with
/// them, microbe_masst keeps matches whatever their peak count.
async fn run_topic_massts(app: &AppState, input_tsv: &Path, out_dir: &Path, query_indicator: &str, massql: bool) -> Result<()> {
    let mut cmd = tokio::process::Command::new(&app.cfg.python);
    cmd.current_dir(app.cfg.root.join("external/microbe_masst/code"))
        .arg("masst_client.py")
        .args(["--mode", "draw"])
        .arg("--out_file")
        .arg(format!("{}/topic_masst_", out_dir.display()))
        .arg("--input_usi_results_file")
        .arg(input_tsv)
        .args(["--usi_or_lib_id", " "])
        .args(["--compound_name", query_indicator]);
    if massql {
        cmd.args(["--min_matched_signals", "0"]);
    }
    let out = cmd.output().await.context("failed to start masst_client.py")?;
    if !out.status.success() {
        bail!(
            "DomainMASSTs failed.\n--- stdout ---\n{}\n--- stderr ---\n{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
    }
    Ok(())
}

/// microbe_masst's trees of one molecule's (or query's) matches, in `dir`.
async fn draw_topic_massts(app: &AppState, table: &Table, name: &str, dir: &Path) -> Result<()> {
    let input = topic_masst_input(table);
    if input.columns.len() == 1 {
        bail!("Required columns not present in results (need at least USI).");
    }
    let input_path = dir.join(format!("topicMasst_input_{}.tsv", safe_name(name)));
    write_tsv(&input_path, &input)?;
    // masst_client puts the name into output file names, so pass a file-safe one
    run_topic_massts(app, &input_path, dir, &safe_name(name), holds_massql(table)).await
}

pub async fn domainmasst(app: Arc<AppState>, session: SessionRef, ctx: JobCtx, name: String) -> Result<Value> {
    let (table, dir) = {
        let s = session.lock().await;
        (s.data.raw_results.as_ref().and_then(|r| r.get(&name)).cloned(), s.dir.clone())
    };
    let table = table.ok_or_else(|| anyhow!("No results for {name}"))?;
    if table.is_empty() {
        bail!("No results for {name}");
    }
    ctx.progress("Running DomainMASSTs…");
    draw_topic_massts(&app, &table, &name, &dir).await?;
    let root = app.cfg.root.clone();
    tokio::task::spawn_blocking(move || add_tree_exports(&root, &dir)).await?;
    Ok(json!({"message": format!("DomainMASSTs for **{name}** completed.")}))
}

/// The trees of molecules searched on the DomainMASST page, in the session folder:
/// apart from those of the session's StructureMASST results (in the folder itself),
/// whose molecules may have the same names.
pub const DOMAIN_DIR: &str = "domainmasst";
/// The library entries of the molecules a page searched (DomainMASST: in DOMAIN_DIR).
pub const LIBRARY: &str = "library.json";

/// The library entries of the molecules searched on a page that it shows
/// ("Available Library Entries"): "domainmasst", "lifemasst" or "geomasst".
pub fn page_library(session_dir: &Path, page: &str) -> IndexMap<String, Group> {
    match page {
        "domainmasst" => crate::store::read_json(&session_dir.join(DOMAIN_DIR).join(LIBRARY)).unwrap_or_default(),
        "lifemasst" => read_library(&session_dir.join("lifemasst").join(MATCHES)),
        "geomasst" => read_library(&session_dir.join(GEO_MATCHES)),
        _ => IndexMap::new(),
    }
}

#[derive(Deserialize)]
pub struct DomainRunParams {
    pub search: ShortcutSearch,
}

/// "Run DomainMASST" with a search from the DomainMASST page: the search (stored in
/// DOMAIN_DIR and reused while input, settings and file stay the same), then
/// microbe_masst's trees of each of its molecules. A molecule searched again gets
/// new trees; the others' stay.
pub async fn domainmasst_search(app: Arc<AppState>, session: SessionRef, ctx: JobCtx, p: DomainRunParams, upload: Option<Upload>) -> Result<Value> {
    let session_dir = session.lock().await.dir.clone();
    let dir = session_dir.join(DOMAIN_DIR);
    std::fs::create_dir_all(&dir)?;
    let search = stored_shortcut_search(&app, &ctx, &p.search.input, upload, &p.search.raw, &session_dir, &dir.join(SEARCH), Samples::All).await?;
    let found: Vec<(&String, &Table)> = search.results.iter().filter(|(_, t)| !t.is_empty()).collect();
    if found.is_empty() {
        bail!("That search found no matches in public data.");
    }
    // the page's library entries: of every molecule searched there, the latest search's for a name
    let library_file = dir.join(LIBRARY);
    let mut library: IndexMap<String, Group> = crate::store::read_json(&library_file).unwrap_or_default();
    for (name, _) in &found {
        if let Some(g) = search.library.get(*name) {
            library.insert((*name).clone(), g.clone());
        }
    }
    crate::store::write_json(&library_file, &library)?;
    for (i, (name, table)) in found.iter().enumerate() {
        ctx.progress(if found.len() > 1 { format!("Running DomainMASSTs for {name} ({}/{})…", i + 1, found.len()) } else { "Running DomainMASSTs…".into() });
        draw_topic_massts(&app, table, name, &dir).await?;
    }
    let root = app.cfg.root.clone();
    let trees = dir.clone();
    tokio::task::spawn_blocking(move || add_tree_exports(&root, &trees)).await?;
    let names: Vec<&String> = found.iter().map(|(n, _)| *n).collect();
    let listed = names.iter().map(|n| format!("**{n}**")).collect::<Vec<_>>().join(", ");
    Ok(json!({"message": format!("DomainMASSTs for {listed} completed."), "names": names}))
}

/// The DomainMASST trees of a session: those of its StructureMASST results (in its
/// folder) and those of molecules searched on the DomainMASST page (`domainmasst/…`).
pub fn domainmasst_files(session_dir: &Path) -> Vec<String> {
    let trees = |dir: &Path| -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(dir)
            .map(|rd| {
                rd.filter_map(|e| e.ok())
                    .filter(|e| e.file_type().map(|t| t.is_file()).unwrap_or(false))
                    .filter_map(|e| e.file_name().into_string().ok())
                    .filter(|n| n.ends_with(".html") && n.starts_with("topic_masst_"))
                    .collect()
            })
            .unwrap_or_default();
        v.sort();
        v
    };
    let mut files = trees(session_dir);
    files.extend(trees(&session_dir.join(DOMAIN_DIR)).into_iter().map(|n| format!("{DOMAIN_DIR}/{n}")));
    files
}

/// The DomainMASST page's start: its trees, and the session's results it can draw
/// trees of (a query's, or the samples all of them matched: the main page's
/// "Molecule Co-occurrence", which needs two queries with more than one match each).
pub fn domainmasst_status(dir: &Path, data: &crate::session::SessionData) -> Value {
    let results = data.raw_results.as_ref();
    let names: Vec<&String> = results.map(|r| r.iter().filter(|(_, t)| !t.is_empty()).map(|(k, _)| k).collect()).unwrap_or_default();
    let cooccurrence = results.is_some_and(|r| r.len() >= 2 && r.values().all(|t| t.len() > 1));
    json!({"files": domainmasst_files(dir), "results": names, "cooccurrence": cooccurrence})
}

/// The script that gives DomainMASST's tree pages "Save SVG" and "Save PNG".
const TREE_EXPORT: &str = "bin/assets/domainmasst_export.js";

/// Puts TREE_EXPORT into the session's DomainMASST tree pages that lack it
/// (microbe_masst's pages are left as they are made; a new run makes new ones).
fn add_tree_exports(root: &Path, dir: &Path) {
    let js = match std::fs::read_to_string(root.join(TREE_EXPORT)) {
        Ok(js) if !js.to_ascii_lowercase().contains("</script") => js,
        Ok(_) => return tracing::warn!("{TREE_EXPORT} cannot go into a page: it closes its script"),
        Err(e) => return tracing::warn!("{TREE_EXPORT}: {e}"),
    };
    let Ok(entries) = std::fs::read_dir(dir) else { return };
    for e in entries.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if !(name.starts_with("topic_masst_") && name.ends_with(".html")) {
            continue;
        }
        let path = e.path();
        let Ok(page) = std::fs::read_to_string(&path) else { continue };
        let Some(at) = page.rfind("</body>").filter(|_| !page.contains("<script data-sm-export>")) else { continue };
        let out = format!("{}<script data-sm-export>\n{js}</script>\n{}", &page[..at], &page[at..]);
        let tmp = path.with_extension("html.tmp");
        if let Err(e) = std::fs::write(&tmp, out).and_then(|_| std::fs::rename(&tmp, &path)) {
            tracing::warn!("{}: {e}", path.display());
            let _ = std::fs::remove_file(&tmp);
        }
    }
}

fn mri_key(t: &Table) -> Option<Vec<Option<String>>> {
    let col = if t.has("mri") { "mri" } else if t.has("mri_id_int") { "mri_id_int" } else { return None };
    Some(t.column_values(col).iter().map(|v| if v.is_null() { None } else { Some(value_to_string(v)) }).collect())
}

/// Intersect samples (MRIs) across all molecules, keep the best-scoring row per
/// MRI; and whether some of the rows kept are MassQL matches.
pub fn cooccurrence_table(tables: &IndexMap<String, Table>) -> Result<(Table, bool)> {
    let mut sets: Vec<HashSet<String>> = Vec::new();
    for t in tables.values() {
        sets.push(mri_key(t).map(|k| k.into_iter().flatten().collect()).unwrap_or_default());
    }
    let mut common: HashSet<String> = sets.first().cloned().unwrap_or_default();
    for s in &sets[1..] {
        common = common.intersection(s).cloned().collect();
    }
    if common.is_empty() {
        bail!("No shared samples across selected molecules.");
    }
    let mut frames = Vec::new();
    for t in tables.values() {
        let mut t = t.clone();
        if !t.has("Cosine") && t.has("cosine") {
            let c = t.col("cosine").unwrap();
            t.columns[c] = "Cosine".into();
        }
        let Some(keys) = mri_key(&t) else { continue };
        t.set_column("mri_key", keys.iter().map(|k| json!(k)).collect());
        let idx: Vec<usize> = keys.iter().enumerate().filter(|(_, k)| k.as_ref().map(|k| common.contains(k)).unwrap_or(false)).map(|(i, _)| i).collect();
        frames.push(t.take_rows(&idx));
    }
    if frames.is_empty() {
        bail!("No rows remained after intersecting by MRI.");
    }
    let all = Table::concat(&frames.iter().collect::<Vec<_>>());
    let score = score_column(&all).unwrap_or("Cosine");
    let cos: Vec<f64> = all.column_values(score).iter().map(|v| value_as_f64(v).unwrap_or(-1.0)).collect();
    let keys: Vec<String> = all.column_values("mri_key").iter().map(value_to_string).collect();
    let mut best: BTreeMap<&String, usize> = BTreeMap::new();
    for (i, k) in keys.iter().enumerate() {
        match best.get(k) {
            Some(&b) if cos[b] >= cos[i] => {}
            _ => {
                best.insert(k, i);
            }
        }
    }
    let mut picked = all.take_rows(&best.values().copied().collect::<Vec<_>>());
    picked.drop_column("mri_key");
    if picked.has(score) {
        let c = picked.col(score).unwrap();
        picked.rows.sort_by(|a, b| match (value_as_f64(&a[c]), value_as_f64(&b[c])) {
            (Some(x), Some(y)) => y.partial_cmp(&x).unwrap_or(std::cmp::Ordering::Equal),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => std::cmp::Ordering::Equal,
        });
    }
    if !picked.has("USI") {
        bail!("Cannot run DomainMASSTs: required column 'USI' not found.");
    }
    Ok((topic_masst_input(&picked), holds_massql(&picked)))
}

pub async fn domainmasst_intersection(app: Arc<AppState>, session: SessionRef, ctx: JobCtx) -> Result<Value> {
    let job_name = "moleculeIntersection";
    let (tables, dir) = {
        let s = session.lock().await;
        (s.data.raw_results.clone().unwrap_or_default(), s.dir.clone())
    };
    if tables.len() < 2 || tables.values().any(|t| t.len() <= 1) {
        bail!("Needs results for at least two molecules.");
    }
    let (input, massql) = cooccurrence_table(&tables)?;
    let out_tsv = dir.join(format!("domainMasst_input_{job_name}.tsv"));
    write_tsv(&out_tsv, &input)?;
    ctx.progress("Running DomainMASSTs…");
    run_topic_massts(&app, &out_tsv, &dir, job_name, massql).await?;
    Ok(json!({"message": "DomainMASSTs for Molecule Intersection completed."}))
}

// ---------------------------------------------------------------------------
// Downstream: LifeMASST
// ---------------------------------------------------------------------------

/// Write the LifeMASST inputs (structuremasst_input.tsv + lifemasst_input_summary.tsv).
/// Returns false when no raw-data summaries could be made.
async fn setup_lifemasst_files(_app: &AppState, session_dir: &Path, query_table: &Table, tables: &IndexMap<String, Table>) -> Result<bool> {
    let (dir, q, t) = (session_dir.join("lifemasst"), query_table.clone(), tables.clone());
    tokio::task::spawn_blocking(move || crate::lifemasst::setup_files(&dir, &q, &t)).await?
}

/// Built-in trees and how their tips are matched.
pub struct TreeInfo {
    pub key: &'static str,
    pub match_id: &'static str,
    pub id_prefix: &'static str,
    /// for the names of files saved from the tree viewer
    pub name: &'static str,
}

pub const TREES: &[TreeInfo] = &[
    TreeInfo { key: "trees/OTL_prepared/labelled_supertree_subset_prepped", match_id: "OpenTreeOfLifeTaxonomyID", id_prefix: "ott", name: "Open_Tree_of_Life" },
    TreeInfo { key: "trees/timetree_prepared/TimeTree_subset_prepped", match_id: "Native_tree_label", id_prefix: "", name: "TimeTree" },
    TreeInfo { key: "trees/avian_prepared/OW2019_timetree_alltaxa_with_root_constraint", match_id: "Native_tree_label", id_prefix: "", name: "Bird_Tree_time" },
    TreeInfo { key: "trees/avian_prepared/OW2019_CYB_ND2_estBL_alltaxa", match_id: "Native_tree_label", id_prefix: "", name: "Bird_Tree_molecular" },
    TreeInfo { key: "trees/mammalian_prepared/Foley2022_Concatenation_HRA_neutral_241_10miss_rooted", match_id: "Native_tree_label", id_prefix: "", name: "Mammal_Tree_molecular" },
    TreeInfo { key: "trees/fish_prepared/fish_raxml_12k", match_id: "Native_tree_label", id_prefix: "", name: "Fish_Tree_molecular" },
    TreeInfo { key: "trees/fish_prepared/fish_treepl_12k", match_id: "Native_tree_label", id_prefix: "", name: "Fish_Tree_time" },
    TreeInfo { key: "trees/plants_prepared/1kp_concatenation_alltaxa_FAA", match_id: "Native_tree_label", id_prefix: "", name: "Plant_Tree_molecular" },
];

/// Earlier keys of renamed trees, so that a page loaded before the rename still runs.
const TREE_RENAMED: &[(&str, &str)] = &[
    ("trees/plants_prepared/1kp_astral_alltaxa_FAA", "trees/plants_prepared/1kp_concatenation_alltaxa_FAA"),
];

fn find_tree(key: &str) -> Option<&'static TreeInfo> {
    let key = TREE_RENAMED.iter().find(|(old, _)| *old == key).map_or(key, |(_, new)| *new);
    TREES.iter().find(|t| t.key == key)
}

const MIN_SPECIFICITY: &[&str] = &["", "species", "genus", "family", "order", "class", "phylum"];

/// Run a command, streaming its output lines into the job log. Lines starting
/// with "[warning] " also become warnings of the job, lines starting with
/// "[progress] " its current status.
async fn run_logged(ctx: &JobCtx, mut cmd: tokio::process::Command, what: &str) -> Result<()> {
    use tokio::io::{AsyncBufReadExt, BufReader};
    cmd.stdout(std::process::Stdio::piped()).stderr(std::process::Stdio::piped());
    let mut child = cmd.spawn().with_context(|| format!("failed to start {what}"))?;
    let out = child.stdout.take().unwrap();
    let err = child.stderr.take().unwrap();
    let c1 = ctx.clone();
    let c2 = ctx.clone();
    let t1 = tokio::spawn(async move {
        let mut l = BufReader::new(out).lines();
        while let Ok(Some(line)) = l.next_line().await {
            if let Some(w) = line.strip_prefix("[warning] ") {
                c1.warn(w.to_string());
            } else if let Some(p) = line.strip_prefix("[progress] ") {
                c1.progress(p.to_string());
            }
            c1.log(line);
        }
    });
    let t2 = tokio::spawn(async move {
        let mut l = BufReader::new(err).lines();
        while let Ok(Some(line)) = l.next_line().await {
            c2.log(line);
        }
    });
    let status = child.wait().await?;
    let _ = tokio::join!(t1, t2);
    if !status.success() {
        bail!("{what} failed (exit {}). See the log.", status.code().unwrap_or(-1));
    }
    Ok(())
}

/// First-run reference data preparation (bin/dependency_prep.py), with live log.
pub async fn ensure_ready(app: &AppState, ctx: &JobCtx, tool: &str, force: bool) -> Result<()> {
    // complete once, complete for the rest of the server's run: the check reads
    // every reference file (GeoMASST: 5.5 MB of map layers), so not on every run
    if !force && app.tool_ready(tool) {
        return Ok(());
    }
    let st = app.worker.call("prep_status", json!({"tool": tool})).await?;
    if st["ready"].as_bool() == Some(true) && !force {
        app.set_tool_ready(tool);
        return Ok(());
    }
    let label = st["label"].as_str().unwrap_or(tool).to_string();
    if st["available"].as_bool() == Some(false) || st["missing_shipped"].as_bool() == Some(true) {
        bail!("{}", st["note"].as_str().filter(|s| !s.is_empty()).map(String::from).unwrap_or(format!("{label} is missing files that ship with its repository.")));
    }
    let mb = st["download_mb"].as_f64().unwrap_or(0.0);
    ctx.progress(format!(
        "Preparing {label} reference data{} — this happens once, then every later run reuses it.",
        if mb > 0.0 { format!(" (about {mb:.0} MB)") } else { String::new() }
    ));
    let mut cmd = tokio::process::Command::new(&app.cfg.python);
    cmd.current_dir(&app.cfg.root).arg("-u").arg("bin/dependency_prep.py").arg(tool);
    run_logged(ctx, cmd, &format!("{label} preparation")).await
}

#[derive(Clone, Deserialize)]
pub struct ShortcutSearch {
    pub input: SearchInput,
    pub raw: RawSearchParams,
}

#[derive(Deserialize)]
pub struct LifeRunParams {
    pub tree: String,
    #[serde(default)]
    pub min_specificity: String,
    /// "results": this session's StructureMASST results (`name`, or all of them);
    /// "search": `search`, from the LifeMASST page. Without either (an API client
    /// running another tree), the molecules LifeMASST has now.
    #[serde(default)]
    pub source: Option<String>,
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub search: Option<ShortcutSearch>,
    /// stricter thresholds than the search's, set with the sliders
    #[serde(default)]
    pub min_score: Option<f64>,
    #[serde(default)]
    pub min_peaks: Option<i64>,
    /// add the search's molecules to the ones LifeMASST has now, instead of replacing them
    #[serde(default)]
    pub append: bool,
}

/// The matches a LifeMASST or GeoMASST run starts from (StoredMatches), in its
/// folder: MATCHES what the page shows now, SEARCH the last search run from it
/// (reused while input, settings and file stay the same).
pub const MATCHES: &str = "matches.json";
const SEARCH: &str = "search.json";

pub async fn lifemasst_run(app: Arc<AppState>, session: SessionRef, ctx: JobCtx, p: LifeRunParams, upload: Option<Upload>) -> Result<Value> {
    let tree = find_tree(&p.tree).ok_or_else(|| anyhow!("Unknown tree {}", p.tree))?;
    if !MIN_SPECIFICITY.contains(&p.min_specificity.as_str()) {
        bail!("Unknown minimum specificity {}", p.min_specificity);
    }
    ensure_ready(&app, &ctx, "lifemasst", false).await?;

    let session_dir = session.lock().await.dir.clone();
    let dir = session_dir.join("lifemasst");
    std::fs::create_dir_all(&dir)?;
    let (in_path, out_path) = (dir.join("structuremasst_input.tsv"), dir.join("lifemasst_input_summary.tsv"));

    let store = dir.join(MATCHES);
    // the molecules to place on the tree: this session's results, or a search from this page
    let added = match (p.source.as_deref(), &p.search) {
        (Some("results"), _) => Some(session_results_for(&session, p.name.as_deref()).await?),
        (_, Some(search)) => Some(stored_shortcut_search(&app, &ctx, &search.input, upload, &search.raw, &session_dir, &dir.join(SEARCH), Samples::All).await?),
        (Some("search"), None) => bail!("Enter a name, SMILES/SMARTS, class, USI, spectrum or MassQL query to search for."),
        _ => None,
    };
    if let Some(added) = added {
        let mut current = match read_matches(&store) {
            Some(cur) if p.append => add_matches(cur, &added.query_table, &added.results, &added.key),
            _ => new_matches(added.query_table, added.results, &added.key),
        };
        add_library(&mut current, added.library, &added.key);
        write_matches(&store, &current)?;
    } else if !store.exists() && (!in_path.exists() || !out_path.exists()) {
        bail!("Nothing to place on the tree yet: choose this session's StructureMASST results or search above.");
    }
    // the input files from the matches, at the thresholds chosen (input prepared
    // before matches were stored is used as it is)
    let level = if tree.key.starts_with("trees/OTL_prepared/") { "NCBIFamily" } else { "NCBISpecies" };
    let mut sampling = None;
    if let Some(m) = read_matches(&store) {
        let m = resolve_matches(&session, m).await;
        let results = filter_all(&m.results, Strictness { min_score: p.min_score, min_peaks: p.min_peaks });
        // how much of each organism ReDU holds, and how much of it each molecule was found in
        match app.files_per_taxon(level).await {
            Ok(files) => sampling = Some(crate::lifemasst::Sampling::new(level, (*files).clone(), &results)),
            Err(e) => ctx.log(format!("ReDU's files per organism are not known here: {e:#}")),
        }
        if results.values().all(|t| t.is_empty()) {
            bail!("No matches are left at these thresholds.");
        }
        ctx.progress("Setting up LifeMASST input…");
        if !setup_lifemasst_files(&app, &session_dir, &m.query_table, &results).await? {
            bail!("LifeMASST setup failed because no valid raw-data summaries could be created.");
        }
    }

    let unique = dir.join("structuremasst_input_unique.tsv");
    crate::lifemasst::dedup_molecules(&in_path, &unique)?;

    let abs = |p: PathBuf| std::path::absolute(&p).unwrap_or(p);
    let data_dir = app.cfg.root.join("external/LifeMASST/data");
    for f in [unique.clone(), out_path.clone(), data_dir.join(format!("{}.nwk", tree.key)), data_dir.join(format!("{}.tsv", tree.key))] {
        if !f.exists() {
            bail!("Missing input: {}", f.display());
        }
    }
    // the Wikidata organisms and the merge onto the tree's taxa (src/lifemasst)
    let data = app.life_data().await?;
    crate::lifemasst::wikidata_and_merge(&app, &ctx, &data, &dir, tree.key, tree.match_id, tree.id_prefix, level).await?;
    // the tree viewer (src/lifemasst/tree_viewer.rs)
    let cwd = abs(dir.clone());
    ctx.progress("Running LifeMASST: Tree viewer…");
    ctx.log("\n== Tree viewer");
    let t = std::time::Instant::now();
    let strictness = cwd.join("tree_strictness.json");
    // files saved from the viewer are named after the tree (and the molecule, when one)
    let file_stem = match current_molecules(&store).as_slice() {
        [one] => format!("lifemasst_{}_{}", safe_name(one), tree.name),
        _ => format!("lifemasst_{}", tree.name),
    };
    let view = crate::lifemasst::tree_viewer::Inputs {
        file_stem,
        metadata: cwd.join("merged_metadata.tsv"),
        tree: abs(data_dir.join(format!("{}.nwk", tree.key))),
        molecules: Some(abs(unique.clone())),
        min_specificity: p.min_specificity.clone(),
        strictness: strictness.exists().then_some(strictness),
        output: cwd.join("tree_heatmap.html"),
        sampling,
        data_note: crate::lifemasst::data_note(&data_dir),
    };
    let summary = crate::lifemasst::tree_viewer::build(&app, view).await.map_err(|e| anyhow!("The tree viewer failed: {e:#}"))?;
    ctx.log(summary);
    ctx.log(format!("== Tree viewer: done in {:.1}s", t.elapsed().as_secs_f64()));
    // the maps of plant distributions are made only when switched on (LIFEMASST_PLANT_MAPS=1)
    if app.cfg.plant_maps {
        plant_maps(&ctx, &data_dir, &cwd).await;
    }
    ctx.log("\nLifeMASST completed.");
    Ok(json!({"message": "LifeMASST completed.", "current": current_molecules(&store)}))
}

/// LifeMASST's maps of plant distributions (src/lifemasst/plant_map.rs), one per
/// molecule; a failure leaves the tree complete.
async fn plant_maps(ctx: &JobCtx, data_dir: &Path, cwd: &Path) {
    let abs = |p: PathBuf| std::path::absolute(&p).unwrap_or(p);
    let distribution = data_dir.join("organism_metadata/wcvp_distribution_with_ncbi_opentree.tsv");
    let regions = data_dir.join("organism_metadata/wgsrpd_level3_used.geojson");
    if !distribution.exists() || !regions.exists() {
        ctx.warn("No map of plant distributions: its reference data is not prepared (python bin/dependency_prep.py lifemasst).");
        return;
    }
    ctx.progress("Running LifeMASST: Map of plant distributions…");
    ctx.log("\n== Map of plant distributions");
    let t = std::time::Instant::now();
    let map = crate::lifemasst::plant_map::Inputs {
        organisms: cwd.join("merged_metadata.tsv"),
        distribution: abs(distribution),
        regions: abs(regions),
        level: "NCBIOrder".into(),
        remove_introduced: true,
        out_dir: cwd.to_path_buf(),
    };
    match tokio::task::spawn_blocking(move || crate::lifemasst::plant_map::build(&map)).await.map_err(anyhow::Error::from).and_then(|r| r) {
        Ok(pages) => ctx.log(format!("{} map{}\n== Map of plant distributions: done in {:.1}s", pages.len(), if pages.len() == 1 { "" } else { "s" }, t.elapsed().as_secs_f64())),
        Err(e) => {
            ctx.log(format!("map of plant distributions: {e:#}"));
            ctx.warn("The map of plant distributions could not be made; the tree is complete. See the log.");
        }
    }
}

#[derive(Serialize)]
pub struct LifeStatus {
    /// this session's StructureMASST results, to place on the tree
    pub results: Vec<String>,
    pub tree_heatmap: bool,
    /// rows of merged_metadata.tsv (the table itself comes with `lifemasst_metadata`)
    pub metadata_rows: Option<usize>,
    /// wikidata_matches.tsv: the Wikidata compounds, organisms and references matched
    pub wikidata_matches: bool,
    /// the molecules LifeMASST has now (what "Add to existing" adds to)
    pub current: Vec<String>,
}

/// The organisms of merged_metadata.tsv with a MASST match or a Wikidata report
/// (most tips of a big tree have neither), and how many rows the file has.
pub fn lifemasst_metadata(dir: &Path) -> Option<(Table, usize)> {
    let t = read_tsv(&dir.join("merged_metadata.tsv"))?;
    let total = t.len();
    let cols: Vec<usize> = t
        .columns
        .iter()
        .enumerate()
        .filter(|(_, c)| c.starts_with("masstCosine_") || c.starts_with("masstFlexibleMatch_") || c.starts_with("wd_"))
        .map(|(i, _)| i)
        .collect();
    let rows = t.rows.into_iter().filter(|r| cols.iter().any(|&c| !r[c].is_null())).collect();
    Some((Table { columns: t.columns, rows }, total))
}

/// Rows of a tab-separated file (its header not counted).
pub fn count_rows(path: &Path) -> Option<usize> {
    let mut rdr = csv::ReaderBuilder::new().delimiter(b'\t').flexible(true).from_path(path).ok()?;
    Some(rdr.records().count())
}

pub fn read_tsv(path: &Path) -> Option<Table> {
    let mut rdr = csv::ReaderBuilder::new().delimiter(b'\t').flexible(true).from_path(path).ok()?;
    let columns: Vec<String> = rdr.headers().ok()?.iter().map(String::from).collect();
    let rows = rdr
        .records()
        .filter_map(|r| r.ok())
        .map(|r| r.iter().map(|s| if s.is_empty() { Value::Null } else { json!(s) }).collect())
        .collect();
    Some(Table { columns, rows })
}

// ---------------------------------------------------------------------------
// Downstream: GeoMASST
// ---------------------------------------------------------------------------

pub const ALL_MOLECULES: &str = "All molecules";

#[derive(Deserialize)]
pub struct GeoParams {
    /// "results" (this session's StructureMASST results) or "search"
    pub source: String,
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub search: Option<ShortcutSearch>,
    /// stricter thresholds than the search's, set with the sliders
    #[serde(default)]
    pub min_score: Option<f64>,
    #[serde(default)]
    pub min_peaks: Option<i64>,
    /// add these molecules to the ones mapped now, instead of replacing them
    #[serde(default)]
    pub append: bool,
}

/// What GeoMASST maps now (StoredMatches), in the session folder.
pub const GEO_MATCHES: &str = "geomasst_matches.json";

/// This session's StructureMASST results as a page adds them (GeoMASST, LifeMASST):
/// one query's (`name`) or all of them (ALL_MOLECULES), with their rows of the
/// query table, kept in the session rather than copied (origin "structuremasst").
/// Their library entries are the StructureMASST page's, not the page's.
async fn session_results_for(session: &SessionRef, name: Option<&str>) -> Result<PageSearch> {
    let s = session.lock().await;
    let all = s.data.raw_results.clone().unwrap_or_default();
    if all.is_empty() {
        bail!("This session has no StructureMASST results yet: run a raw data search on the StructureMASST page, or search here.");
    }
    let qt = s.data.query_table.clone().unwrap_or_default();
    let key = "structuremasst".to_string();
    let name = name.unwrap_or(ALL_MOLECULES);
    if name == ALL_MOLECULES {
        return Ok(PageSearch { query_table: qt, results: all, library: IndexMap::new(), key });
    }
    let t = all.get(name).cloned().ok_or_else(|| anyhow!("No results for {name}"))?;
    let c = qt.col("name");
    let idx: Vec<usize> = (0..qt.len()).filter(|&r| c.map(|c| value_to_string(&qt.rows[r][c]).trim() == name).unwrap_or(false)).collect();
    Ok(PageSearch { query_table: qt.take_rows(&idx), results: IndexMap::from([(name.to_string(), t)]), library: IndexMap::new(), key })
}

fn concat_results(results: &IndexMap<String, Table>) -> (Table, usize) {
    let mut frames = Vec::new();
    for (name, t) in results {
        if t.is_empty() {
            continue;
        }
        let mut t = t.clone();
        if !t.has("query_name") {
            let n = t.len();
            t.set_column("query_name", vec![json!(name); n]);
        }
        frames.push(t);
    }
    let n = frames.len();
    (Table::concat(&frames.iter().collect::<Vec<_>>()), n)
}

/// SMILES behind each result name (structures_for_results).
fn structures_for_results(query_table: Option<&Table>, query_by_name: &IndexMap<String, String>) -> IndexMap<String, String> {
    let mut out = IndexMap::new();
    if let Some(t) = query_table {
        for r in 0..t.len() {
            let get = |c: &str| t.cell(r, c).filter(|v| !v.is_null()).map(value_to_string).unwrap_or_default().trim().to_string();
            let mut smiles = get("original_smiles");
            if smiles.is_empty() && get("type") == "smiles" {
                smiles = get("query");
            }
            if !smiles.is_empty() {
                out.insert(get("name"), smiles);
            }
        }
    }
    for (n, s) in query_by_name {
        if !s.is_empty() && !validate::is_massql(s) {
            out.insert(n.clone(), s.clone());
        }
    }
    out
}

/// The structures drawn on a map, of its molecules only: a molecule of this
/// session's StructureMASST results has the one it has there, a molecule searched
/// on the page its own. A class, USI, spectrum or MassQL query has none, so the
/// structure searched on the StructureMASST page never stands in for it.
fn map_structures(m: &StoredMatches, session_structures: &IndexMap<String, String>) -> IndexMap<String, String> {
    let mut out = IndexMap::new();
    for name in m.results.keys() {
        let source = m.origins.get(name).and_then(|o| o.strip_prefix(FROM_SESSION));
        if let Some(s) = source.and_then(|src| session_structures.get(src)) {
            out.insert(name.clone(), s.clone());
        }
    }
    let qt = &m.query_table;
    for r in 0..qt.len() {
        let get = |c: &str| qt.cell(r, c).filter(|v| !v.is_null()).map(value_to_string).unwrap_or_default();
        let name = get("name");
        if get("type") == "smiles" && m.results.contains_key(&name) {
            let s = get("original_smiles");
            out.insert(name, if s.is_empty() { get("query") } else { s });
        }
    }
    out
}

pub async fn geomasst(app: Arc<AppState>, session: SessionRef, ctx: JobCtx, p: GeoParams, upload: Option<Upload>) -> Result<Value> {
    ensure_ready(&app, &ctx, "geomasst", false).await?;
    let session_dir = session.lock().await.dir.clone();
    // the molecules to add: a search from this page, or this session's results
    let added = if p.source == "search" {
        let search = p.search.as_ref().ok_or_else(|| anyhow!("Enter a name, SMILES/SMARTS, class, USI, spectrum or MassQL query to search for."))?;
        let store = session_dir.join(format!("geomasst_{SEARCH}"));
        let found = stored_shortcut_search(&app, &ctx, &search.input, upload, &search.raw, &session_dir, &store, Samples::Mappable).await?;
        if concat_results(&found.results).0.is_empty() {
            bail!("That search found no samples to map: the map shows the samples with coordinates and an environment material in ReDU.");
        }
        found
    } else {
        session_results_for(&session, p.name.as_deref()).await?
    };
    // with "Add to existing", what was mapped before as well
    let store = session_dir.join(GEO_MATCHES);
    let mut current = match read_matches(&store) {
        Some(cur) if p.append => add_matches(resolve_matches(&session, cur).await, &added.query_table, &added.results, &added.key),
        _ => new_matches(added.query_table, added.results, &added.key),
    };
    add_library(&mut current, added.library, &added.key);
    // the samples the map can draw: of the session's results too, and of what
    // was mapped before the page kept only these
    for t in current.results.values_mut() {
        *t = keep_samples(std::mem::take(t), Samples::Mappable);
    }
    write_matches(&store, &current)?;
    let session_structures = {
        let s = session.lock().await;
        structures_for_results(s.data.query_table.as_ref(), &s.data.query_by_name)
    };
    let structures = map_structures(&current, &session_structures);
    let results = current.results;
    let compound_name = if results.len() == 1 { results.keys().next().cloned().unwrap_or_default() } else { ALL_MOLECULES.to_string() };
    let total = concat_results(&results).0.len();
    if total == 0 {
        bail!("None of the matched samples has coordinates and an environment material in ReDU, so there is nothing to map.");
    }
    let (table, n) = concat_results(&filter_all(&results, Strictness { min_score: p.min_score, min_peaks: p.min_peaks }));
    if table.is_empty() {
        bail!("No matches are left at these thresholds.");
    }
    let count = |n: usize| crate::pyfmt::thousands(n as i64);
    let caption = Some(if table.len() < total {
        format!("{} of {} matched samples on the map, across {n} molecule(s), at these thresholds.", count(table.len()), count(total))
    } else {
        format!("{} matched samples on the map, across {n} molecule(s).", count(table.len()))
    });
    // the map's background layer: the rest of ReDU's environmental samples, from
    // the shared ReDU table (without the database here, from the API once per server)
    let hit_files: HashSet<String> = table.column_values("mri").iter().filter(|v| !v.is_null()).map(value_to_string).collect();
    let background = app.geo_background(&hit_files).await?;
    ctx.progress("Running GeoMASST…");
    let out = session_dir.join("geomasst.html");
    // built here (src/geomasst), with GeoMASST's own template and layers
    let assets = app.geo_assets().await?;
    let svgs = app.structure_svgs(&structures).await;
    let started = std::time::Instant::now();
    let n_background = background.len();
    let molecules: Vec<String> = results.keys().cloned().collect();
    let redu_note = format!("as of {}", app.redu_date().await);
    let html = tokio::task::spawn_blocking(move || {
        crate::geomasst::build(
            &assets,
            &crate::geomasst::MapInput {
                hits: &table,
                background: &background,
                compound_name: &compound_name,
                redu_note: &redu_note,
                structures: &svgs,
                molecules: &molecules,
            },
        )
    })
    .await?;
    let tmp = session_dir.join("geomasst.html.tmp");
    tokio::fs::write(&tmp, html.as_bytes()).await?;
    tokio::fs::rename(&tmp, &out).await?;
    tracing::info!("GeoMASST map built in {:.2}s ({n_background} background samples)", started.elapsed().as_secs_f64());
    let view = json!({"file": "geomasst.html", "caption": caption});
    crate::store::write_plain(&session_dir.join(GEO_VIEW), &view)?;
    Ok(json!({"file": "geomasst.html", "caption": caption, "current": results.keys().collect::<Vec<_>>()}))
}

/// The last GeoMASST map of a session and its caption, shown again when the page
/// is opened.
pub const GEO_VIEW: &str = "geomasst_view.json";

/// What the GeoMASST page shows when it opens: the session's StructureMASST
/// results to choose from, the molecules mapped now, and the last map.
pub fn geomasst_status(dir: &Path, data: &crate::session::SessionData) -> Value {
    let results: Vec<&String> = data.raw_results.as_ref().map(|r| r.keys().collect()).unwrap_or_default();
    let view: Option<Value> = std::fs::read(dir.join(GEO_VIEW)).ok().and_then(|b| serde_json::from_slice(&b).ok());
    let view = view.filter(|v| v["file"].as_str().is_some_and(|f| dir.join(f).exists()));
    json!({
        "results": results,
        "current": current_molecules(&dir.join(GEO_MATCHES)),
        "file": view.as_ref().map(|v| v["file"].clone()),
        "caption": view.as_ref().map(|v| v["caption"].clone()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn renamed_tree_keys_find_their_tree() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("external/LifeMASST/data");
        for t in TREES {
            assert_eq!(find_tree(t.key).map(|f| f.key), Some(t.key));
        }
        for (old, new) in TREE_RENAMED {
            assert_eq!(find_tree(old).map(|f| f.key), Some(*new));
            if data.is_dir() {
                for ext in ["nwk", "tsv"] {
                    assert!(data.join(format!("{new}.{ext}")).is_file(), "{new}.{ext} is missing");
                }
            }
        }
        assert!(find_tree("trees/none").is_none());
    }

    /// The input of a session's last GeoMASST map, for comparing with the Python
    /// package's map (GEO_SESSION=<session folder> GEO_DB=<database> GEO_CACHE=<cache
    /// folder> GEO_OUT=<json>): the matches, and the background from the database.
    #[test]
    #[ignore]
    fn geomasst_input_from_env() {
        let dir = PathBuf::from(std::env::var("GEO_SESSION").unwrap());
        let m = read_matches(&dir.join(GEO_MATCHES)).unwrap();
        let (table, _) = concat_results(&m.results);
        let db = PathBuf::from(std::env::var("GEO_DB").unwrap());
        let conn = crate::db::open_connection(&db, None).unwrap();
        let redu = crate::redu::load(&conn, &db, &PathBuf::from(std::env::var("GEO_CACHE").unwrap())).unwrap();
        let hit_files: HashSet<String> = table.column_values("mri").iter().filter(|v| !v.is_null()).map(value_to_string).collect();
        let background = redu.background_table(&hit_files);
        let out = json!({"table": table, "background": background, "compound_name": ALL_MOLECULES, "max_molecule_maps": 20, "structures": {}});
        std::fs::write(std::env::var("GEO_OUT").unwrap(), serde_json::to_vec(&out).unwrap()).unwrap();
    }

    fn t(cols: &[&str], rows: Vec<Vec<Value>>) -> Table {
        Table { columns: cols.iter().map(|s| s.to_string()).collect(), rows }
    }

    #[test]
    fn mgf_spectra_are_read_like_the_python_parser() {
        let mgf = b"# comment\r\nBEGIN IONS\r\nNAME=Caffeine\r\nPEPMASS=195.0877 1000\r\nSCANS=12\r\n50 10\r\n60.5\t20\r\nbad line\r\nEND IONS\r\n\
BEGIN IONS\nPEPMASS=100\nEND IONS\nbegin ions\nPEPMASS=x\n1 2\nend ions\nBEGIN IONS\nPEPMASS=300.1\n1 2\nEND IONS\n";
        let s = parse_mgf(mgf);
        assert_eq!(s.len(), 2, "no peaks or no PEPMASS: skipped");
        assert_eq!(s[0], MgfEntry { spectrum_id: "scan:12".into(), name: "Caffeine".into(), precursor_mz: 195.0877, peaks: vec![[50.0, 10.0], [60.5, 20.0]] });
        assert_eq!((s[1].spectrum_id.as_str(), s[1].name.as_str(), s[1].precursor_mz), ("spectrum:1", "spectrum:1", 300.1));
    }

    #[test]
    fn dereplicate_keeps_closest_to_representative() {
        let tab = t(
            &["spectrum_id_int", "representative_spectrum_int", "x"],
            vec![vec![json!(12), json!(10), json!("b")], vec![json!(10), json!(10), Value::Null], vec![json!(20), json!(20), json!("c")]],
        );
        let d = dereplicate(&tab);
        assert_eq!(d.columns[0], "representative_spectrum_int");
        assert_eq!(d.len(), 2);
        assert_eq!(d.cell(0, "x"), Some(&json!("b")));
        assert_eq!(d.cell(0, "similar_library_spectra"), Some(&json!(2)));
        assert_eq!(d.cell(0, "spectrum_id_int"), Some(&json!(10)));
    }

    #[test]
    fn dereplicate_keeps_the_representative_also_when_members_have_lower_ids() {
        // release 1.1: the representative is the cluster's medoid, not its lowest id
        let tab = t(
            &["spectrum_id_int", "representative_spectrum_int", "query_spectrum_id"],
            vec![
                vec![json!(3), json!(10), json!("low")],
                vec![json!(10), json!(10), json!("rep")],
                vec![json!(12), json!(10), json!("high")],
                vec![json!(18), json!(20), json!("below")],
                vec![json!(23), json!(20), json!("above")],
                vec![json!(29), json!(30), json!("one-below")],
                vec![json!(31), json!(30), json!("one-above")],
            ],
        );
        let d = dereplicate(&tab);
        assert_eq!(d.column_values("query_spectrum_id"), vec![json!("rep"), json!("below"), json!("one-below")]);
        assert_eq!(d.column_values("spectrum_id_int"), vec![json!(10), json!(20), json!(30)]);
        assert_eq!(d.cell(0, "similar_library_spectra"), Some(&json!(3)));
    }

    #[test]
    fn dereplicate_passes_usi_rows_through() {
        let tab = t(&["query_spectrum_id", "USI"], vec![vec![json!("mzspec:X:y:scan:1"), json!("mzspec:X:y:scan:1")]]);
        let d = dereplicate(&tab);
        assert_eq!(d.len(), 1);
        assert_eq!(d.cell(0, "similar_library_spectra"), Some(&json!(1)));
        assert_eq!(d.cell(0, "unique_spectra_in_mri"), Some(&json!(1)));
    }

    #[test]
    fn modified_sorting() {
        let tab = t(&["mri", "Modified"], vec![vec![json!("a"), json!("No")], vec![json!("b"), json!("addition")], vec![json!("c"), json!("weird")]]);
        let r = arrange_results(&tab);
        assert_eq!(r.column_values("Modified"), vec![json!("addition"), json!("no"), Value::Null]);
    }

    #[test]
    fn cooccurrence_picks_best_cosine() {
        let a = t(&["mri", "USI", "Cosine"], vec![vec![json!("m1"), json!("u1"), json!(0.8)], vec![json!("m2"), json!("u2"), json!(0.9)]]);
        let b = t(&["mri", "USI", "Cosine"], vec![vec![json!("m1"), json!("u3"), json!(0.95)]]);
        let mut m = IndexMap::new();
        m.insert("a".to_string(), a);
        m.insert("b".to_string(), b);
        let (c, massql) = cooccurrence_table(&m).unwrap();
        assert!(!massql);
        assert_eq!(c.columns, vec!["USI", "Cosine", "Status"]);
        assert_eq!(c.rows, vec![vec![json!("u3"), json!(0.95), json!(1)]]);
    }

    #[test]
    fn other_scores_rank_like_cosine_and_reach_domainmasst_as_cosine() {
        let a = t(&["mri", "USI", "Entropy", "Matching Peaks"], vec![vec![json!("m1"), json!("u1"), json!(0.8), json!(9)]]);
        let b = t(&["mri", "USI", "Entropy", "Matching Peaks"], vec![vec![json!("m1"), json!("u3"), json!(0.95), json!(7)]]);
        assert_eq!(score_column(&a), Some("Entropy"));
        let mut m = IndexMap::new();
        m.insert("a".to_string(), a);
        m.insert("b".to_string(), b);
        let (c, _) = cooccurrence_table(&m).unwrap();
        assert_eq!(c.columns, vec!["USI", "Cosine", "Matching Peaks", "Status"]);
        assert_eq!(c.rows, vec![vec![json!("u3"), json!(0.95), json!(7), json!(1)]]);
    }

    #[tokio::test]
    async fn warning_and_progress_lines_of_a_logged_command_reach_the_job() {
        let store = crate::jobs::JobStore::default();
        let id = store.spawn("s", "lifemasst", |ctx| async move {
            let mut cmd = tokio::process::Command::new("sh");
            cmd.args(["-c", "echo '[progress] Running LifeMASST: tree viewer'; echo '[warning] The map could not be made.'; echo '== Tree viewer'; echo '[warning]no space' >&2"]);
            run_logged(&ctx, cmd, "LifeMASST").await?;
            Ok(json!({}))
        });
        let mut view = store.view("s", &id).unwrap();
        for _ in 0..500 {
            if view.status != crate::jobs::Status::Running {
                break;
            }
            tokio::time::sleep(std::time::Duration::from_millis(10)).await;
            view = store.view("s", &id).unwrap();
        }
        assert_eq!(view.status, crate::jobs::Status::Done);
        assert_eq!(view.warnings, vec!["The map could not be made."]);
        assert_eq!(view.message, "Running LifeMASST: tree viewer");
        assert!(view.log.iter().any(|l| l == "== Tree viewer"));
    }

    #[test]
    fn stricter_thresholds_only_narrow_the_matches_down() {
        let t = t(
            &["USI", "Entropy", "Matching Peaks"],
            vec![
                vec![json!("a"), json!(0.72), json!(5)],
                vec![json!("b"), json!(0.91), json!(4)],
                vec![json!("c"), json!(0.95), json!(12)],
                vec![json!("d"), Value::Null, json!(30)],
            ],
        );
        let usis = |t: &Table| t.column_values("USI").iter().map(value_to_string).collect::<Vec<_>>();
        assert_eq!(usis(&filter_matches(&t, Strictness::default())), ["a", "b", "c", "d"]);
        assert_eq!(usis(&filter_matches(&t, Strictness { min_score: Some(0.9), min_peaks: None })), ["b", "c"]);
        assert_eq!(usis(&filter_matches(&t, Strictness { min_score: Some(0.9), min_peaks: Some(5) })), ["c"]);
        assert_eq!(usis(&filter_matches(&t, Strictness { min_score: None, min_peaks: Some(13) })), ["d"]);
    }

    #[test]
    fn the_same_search_is_recognised_by_its_key() {
        let input: SearchInput = serde_json::from_value(json!({"smiles": "CCO"})).unwrap();
        let raw = raw_params(json!({"score": "entropy"}));
        let up = |b: &[u8]| Upload { filename: "b.csv".into(), bytes: b.to_vec() };
        assert_eq!(search_key(&input, &raw, None), search_key(&input.clone(), &raw.clone(), None));
        assert_ne!(search_key(&input, &raw, None), search_key(&input, &raw_params(json!({"score": "cosine"})), None));
        assert_ne!(search_key(&input, &raw, Some(&up(b"name,smiles\na,C"))), search_key(&input, &raw, Some(&up(b"name,smiles\na,CC"))));
        let dir = std::env::temp_dir().join(format!("sm_matches_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let m = StoredMatches { key: "k".into(), results: IndexMap::from([("x".to_string(), Table::default())]), ..Default::default() };
        write_matches(&dir.join(MATCHES), &m).unwrap();
        assert_eq!(read_matches(&dir.join(MATCHES)).unwrap().key, "k");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_map_draws_the_structures_of_its_own_molecules_only() {
        let cols = ["name", "query", "type", "original_smiles"];
        let m = |n: &str| t(&["USI", "Cosine", "query_name"], vec![vec![json!("u"), json!(0.9), json!(n)]]);
        let one = |n: &str| IndexMap::from([(n.to_string(), m(n))]);
        // surfactin searched on the StructureMASST page, a class on the GeoMASST page
        let session = IndexMap::from([("Input_query".to_string(), "CC(C)CCCCC".to_string())]);
        let class = t(&cols, vec![vec![json!("Glycerophospholipids"), json!("Glycerophospholipids"), json!("class_label"), json!("")]]);
        let searched = new_matches(class.clone(), one("Glycerophospholipids"), "k1");
        assert!(map_structures(&searched, &session).is_empty(), "the class has no structure, and gets none of the session's");
        // the session's results, then the class added to them
        let results = new_matches(t(&cols, vec![vec![json!("Input_query"), json!("CCCC"), json!("smiles"), json!("CC(C)CCCCC")]]), one("Input_query"), "structuremasst");
        assert_eq!(map_structures(&results, &session), IndexMap::from([("Input_query".to_string(), "CC(C)CCCCC".to_string())]));
        let both = add_matches(results, &class, &one("Glycerophospholipids"), "k1");
        assert_eq!(map_structures(&both, &session).keys().collect::<Vec<_>>(), ["Input_query"]);
        // a structure searched on the page under the session molecule's name is drawn as itself
        let other = new_matches(t(&cols, vec![vec![json!("Input_query"), json!("NCCO"), json!("smiles"), json!("")]]), one("Input_query"), "k2");
        assert_eq!(map_structures(&other, &session), IndexMap::from([("Input_query".to_string(), "NCCO".to_string())]));
        // a molecule no longer on the map has no structure in it
        let gone = StoredMatches { results: IndexMap::new(), ..other };
        assert!(map_structures(&gone, &session).is_empty());
    }

    #[test]
    fn matches_from_the_session_are_kept_there_not_copied() {
        let qt = t(&["name", "query"], vec![vec![json!("caffeine"), json!("C")], vec![json!("nicotine"), json!("N")]]);
        let m = |n: &str, u: &str| t(&["USI", "Cosine", "query_name"], vec![vec![json!(u), json!(0.9), json!(n)]]);
        // caffeine from the session's results, nicotine from a search on the page
        let first = new_matches(t(&["name", "query"], vec![vec![json!("caffeine"), json!("C")]]), IndexMap::from([("caffeine".to_string(), m("caffeine", "a"))]), "structuremasst");
        let both = add_matches(first, &qt.take_rows(&[1]), &IndexMap::from([("nicotine".to_string(), m("nicotine", "b"))]), "s1");
        let dir = std::env::temp_dir().join(format!("sm_refs_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(MATCHES);
        write_matches(&path, &both).unwrap();
        assert!(!path.exists() && dir.join("matches.json.zst").exists(), "stored compressed");
        assert_eq!(current_molecules(&path), ["caffeine", "nicotine"], "names without reading the matches");
        let stored = read_matches(&path).unwrap();
        assert_eq!(stored.from_session, ["caffeine"]);
        assert!(stored.results["caffeine"].is_empty(), "not copied");
        assert_eq!(stored.results["nicotine"].len(), 1);
        // read back with the session's results as they are now: two rows by then
        let session = IndexMap::from([("caffeine".to_string(), t(&["USI", "Cosine", "query_name"], vec![vec![json!("a"), json!(0.9), json!("caffeine")], vec![json!("c"), json!(0.8), json!("caffeine")]]))]);
        let back = read_matches(&path).unwrap().with_session_results(Some(&session));
        assert_eq!(back.results["caffeine"].len(), 2);
        assert_eq!(back.results.keys().collect::<Vec<_>>(), ["caffeine", "nicotine"]);
        // a molecule the session no longer has is left out
        let gone = read_matches(&path).unwrap().with_session_results(Some(&IndexMap::new()));
        assert_eq!(gone.results.keys().collect::<Vec<_>>(), ["nicotine"]);
        // a file from before: plain JSON, still read
        std::fs::remove_file(dir.join("matches.json.zst")).unwrap();
        std::fs::remove_file(dir.join("matches.names.json")).unwrap();
        std::fs::write(&path, serde_json::to_vec(&both).unwrap()).unwrap();
        assert_eq!(current_molecules(&path), ["caffeine", "nicotine"]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn added_searches_become_molecules_of_their_own() {
        let qt = |n: &str| t(&["name", "query"], vec![vec![json!(n), json!("C")]]);
        let m = |n: &str, rows: Vec<&str>| t(&["USI", "Cosine", "query_name"], rows.into_iter().map(|u| vec![json!(u), json!(0.9), json!(n)]).collect());
        let one = |n: &str, rows: Vec<&str>| IndexMap::from([(n.to_string(), m(n, rows))]);
        let first = new_matches(qt("Input_query"), one("Input_query", vec!["a", "b"]), "s1");
        // another search for one structure is called Input_query as well: it gets a name of its own
        let added = add_matches(first, &qt("Input_query"), &one("Input_query", vec!["c"]), "s2");
        assert_eq!(added.results.keys().collect::<Vec<_>>(), ["Input_query", "Input_query_2"]);
        assert_eq!(added.results["Input_query_2"].column_values("query_name"), [json!("Input_query_2")]);
        assert_eq!(added.query_table.column_values("name"), [json!("Input_query"), json!("Input_query_2")]);
        // the same search again (the sliders repeat runs): nothing changes
        let again = add_matches(added, &qt("Input_query"), &one("Input_query", vec!["c"]), "s2");
        assert_eq!(again.results.keys().collect::<Vec<_>>(), ["Input_query", "Input_query_2"]);
        assert_eq!((again.query_table.len(), again.results["Input_query_2"].len()), (2, 1));
        let first_again = add_matches(again, &qt("Input_query"), &one("Input_query", vec!["a", "b"]), "s1");
        assert_eq!(first_again.results.keys().collect::<Vec<_>>(), ["Input_query", "Input_query_2"]);
        assert_eq!(first_again.results["Input_query"].len(), 2);
        // a batch adds each of its molecules
        let batch = IndexMap::from([("caffeine".to_string(), m("caffeine", vec!["d"])), ("theobromine".to_string(), m("theobromine", vec!["e"]))]);
        let more = add_matches(first_again, &t(&["name", "query"], vec![vec![json!("caffeine"), json!("C")], vec![json!("theobromine"), json!("C")]]), &batch, "s3");
        assert_eq!(more.results.keys().collect::<Vec<_>>(), ["Input_query", "Input_query_2", "caffeine", "theobromine"]);
    }

    #[test]
    fn a_typed_name_names_a_single_structure_search() {
        let input: SearchInput = serde_json::from_value(json!({"smiles": "C", "name_query": " theo bromine! "})).unwrap();
        let mut qt = t(&["name", "query"], vec![vec![json!("Input_query"), json!("C")]]);
        let mut res = IndexMap::from([("Input_query".to_string(), t(&["USI", "query_name"], vec![vec![json!("u"), json!("Input_query")]]))]);
        let mut lib = IndexMap::from([("Input_query".to_string(), query_of_two())]);
        name_typed_search(&input, &mut qt, &mut res, &mut lib);
        assert_eq!(res.keys().collect::<Vec<_>>(), ["theo_bromine"]);
        assert_eq!(lib.keys().collect::<Vec<_>>(), ["theo_bromine"], "its library entries too");
        assert_eq!(qt.column_values("name"), [json!("theo_bromine")]);
        assert_eq!(res["theo_bromine"].column_values("query_name"), [json!("theo_bromine")]);
    }

    const MASSQL_Q: &str = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.0739:TOLERANCEMZ=0.01";

    /// A MassQL query's result set, as library_groups makes it.
    fn massql_group(q: &str) -> Group {
        let ik = sha1_12(q);
        Group {
            overview: t(&["Compound_Name", "inchikey_first_block", "Smiles", "MassQL"], vec![vec![json!("n"), json!(ik), json!(""), json!(q)]]),
            spectra: IndexMap::from([(ik.clone(), t(&["inchikey_first_block", "query_spectrum_id"], vec![vec![json!(ik), json!(q)]]))]),
            ..Default::default()
        }
    }

    fn molecule_group() -> Group {
        Group { overview: t(&["inchikey_first_block"], vec![vec![json!("ABC")]]), spectra: IndexMap::from([("ABC".to_string(), t(&["query_spectrum_id"], vec![vec![json!("CCMSLIB1")]]))]), ..Default::default() }
    }

    #[test]
    fn a_massql_query_is_named_by_its_first_comment() {
        assert_eq!(massql_name(MASSQL_Q), "MassQL_Query");
        assert_eq!(massql_name(&format!("  # Phosphocholine head group!\n{MASSQL_Q}")), "Phosphocholine_head_group");
        assert_eq!(massql_name(&format!("#\n{MASSQL_Q}")), "MassQL_Query", "an empty comment names nothing");
        // searches stored before MassQL keep their keys: an empty query is not written
        let input: SearchInput = serde_json::from_value(json!({"smiles": "CCO"})).unwrap();
        assert!(!serde_json::to_string(&input).unwrap().contains("massql"));
        let input: SearchInput = serde_json::from_value(json!({"massql": MASSQL_Q})).unwrap();
        assert_eq!(input.massql, MASSQL_Q);
    }

    #[test]
    fn searches_stored_before_pasted_spectra_keep_their_keys() {
        let input: SearchInput = serde_json::from_value(json!({"smiles": "CCO"})).unwrap();
        let stored = serde_json::to_string(&input).unwrap();
        assert!(!stored.contains("spectrum") && !stored.contains("precursor_mz"), "{stored}");
        let input: SearchInput = serde_json::from_value(json!({"spectrum": "138.0662 100", "precursor_mz": "195.0877"})).unwrap();
        assert_eq!((input.spectrum.as_str(), input.precursor_mz.as_str()), ("138.0662 100", "195.0877"));
        let raw = raw_params(json!({"mode": "FASST"}));
        let other: SearchInput = serde_json::from_value(json!({"spectrum": "138.0662 100", "precursor_mz": "195.0878"})).unwrap();
        assert_ne!(search_key(&input, &raw, None), search_key(&other, &raw, None), "another precursor m/z is another search");
    }

    #[test]
    fn every_massql_query_is_a_result_set_of_its_own() {
        let row = |q: &str, name: &str, typ: &str| qrow(q, name, typ, typ, "any", "any", "");
        let other = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=86.0964:TOLERANCEMZ=0.01";
        let mut qt = Table { columns: QCOLS.iter().map(|s| s.to_string()).collect(), rows: vec![
            row("CCO", "a", "smiles"), row("CCC", "a", "smiles"), // two molecules of one query stay together
            row(MASSQL_Q, "a", "massql"),                         // a MassQL query named like them does not
            row(other, "MassQL_Query", "massql"),
            row(MASSQL_Q, "MassQL_Query", "massql"),              // another query under a name taken
            row(other, "MassQL_Query", "massql"),                 // the same query twice stays one
        ]};
        separate_massql_names(&mut qt, &IndexMap::new());
        assert_eq!(qt.column_values("name"), ["a", "a", "a_2", "MassQL_Query", "MassQL_Query_2", "MassQL_Query"].map(|n| json!(n)));

        // added to the result sets of a session: a name they use for something else is numbered
        let existing = IndexMap::from([("MassQL_Query".to_string(), massql_group(MASSQL_Q)), ("caffeine".to_string(), molecule_group())]);
        let mut qt = Table { columns: QCOLS.iter().map(|s| s.to_string()).collect(), rows: vec![
            row(other, "MassQL_Query", "massql"), row(MASSQL_Q, "MassQL_Query", "massql"), row(MASSQL_Q, "caffeine", "massql"), row("CC", "caffeine", "smiles"),
        ]};
        separate_massql_names(&mut qt, &existing);
        assert_eq!(qt.column_values("name"), ["MassQL_Query_2", "MassQL_Query", "caffeine_2", "caffeine"].map(|n| json!(n)));
    }

    #[test]
    fn massql_queries_are_searched_by_fasst_only() {
        let mgf = IndexMap::new();
        let molecules = IndexMap::from([("caffeine".to_string(), molecule_group())]);
        assert!(!has_direct_spectra(&molecules, &mgf));
        assert_eq!(massql_groups(&molecules), None);
        let mut both = molecules.clone();
        both.insert("MassQL_Query".into(), massql_group(MASSQL_Q));
        assert!(has_direct_spectra(&both, &mgf));
        assert_eq!(massql_groups(&both), Some("some"));
        both.shift_remove("caffeine");
        assert_eq!(massql_groups(&both), Some("all"));
        // no structure to draw for a MassQL query
        let s = structures_for_results(None, &IndexMap::from([("MassQL_Query".to_string(), MASSQL_Q.to_string()), ("caffeine".to_string(), "CN1C=NC2=C1C(=O)N(C(=O)N2C)C".to_string())]));
        assert_eq!(s.keys().collect::<Vec<_>>(), ["caffeine"]);
    }

    #[test]
    fn massql_matches_link_their_scan_and_keep_every_strictness() {
        let usi = "mzspec:MSV1:peak/pos/A1.mzXML:scan:5";
        let row = vec![json!(usi), json!(195.0777), json!("MS2PROD 138.0602"), json!(1), json!("mzspec:MSV1:peak/pos/A1.mzXML")];
        let m = massql_results(t(&["USI", "Precursor_MZ", fasst::MASSQL_MATCH, fasst::MATCHED_FRAGMENTS, "mri"], vec![row]), "MassQL_Query");
        assert_eq!(&m.columns[..3], ["best_spectral_match", "Check LC peak", "USI"].map(String::from));
        assert_eq!(m.cell(0, "best_spectral_match"), Some(&json!(links::library_spectrum_link(usi))));
        assert_eq!(m.cell(0, "Check LC peak"), Some(&json!(links::dashboard_eic_url(usi, &json!(195.0777), 0.05))));
        assert_eq!(m.cell(0, "query_name"), Some(&json!("MassQL_Query")));
        // no score: the GeoMASST and LifeMASST pages' strictness leaves them all
        assert_eq!(filter_matches(&m, Strictness { min_score: Some(0.95), min_peaks: Some(20) }).len(), 1);
        assert!(massql_results(Table::default(), "x").is_empty());
    }

    #[test]
    fn domainmasst_gets_massql_matches_with_their_fragments_as_peaks() {
        let massql = t(&["USI", fasst::MASSQL_MATCH, fasst::MATCHED_FRAGMENTS, "mri"], vec![vec![json!("u1"), json!("MS2PROD 138.06"), json!(2), json!("m1")]]);
        assert!(holds_massql(&massql));
        let input = topic_masst_input(&massql);
        assert_eq!(input.columns, ["USI", "Cosine", "Matching Peaks", "Delta Mass", "Status"].map(String::from));
        assert_eq!(input.rows, vec![vec![json!("u1"), Value::Null, json!(2), json!(0.0), json!(1)]]);
        // with spectrum matches of another molecule: theirs stay as they are
        let spectra = t(&["USI", "Cosine", "Matching Peaks", "Delta Mass", "mri"], vec![vec![json!("u2"), json!(0.9), json!(7), json!(0.002), json!("m1")]]);
        assert!(!holds_massql(&spectra));
        let both = Table::concat(&[&spectra, &massql]);
        assert_eq!(topic_masst_input(&both).rows, vec![
            vec![json!("u2"), json!(0.9), json!(7), json!(0.002), json!(1)],
            vec![json!("u1"), Value::Null, json!(2), json!(0.0), json!(1)],
        ]);
        let (c, with_massql) = cooccurrence_table(&IndexMap::from([("a".to_string(), spectra.clone()), ("q".to_string(), massql.clone())])).unwrap();
        assert!(!with_massql, "the spectrum match of the shared sample is kept");
        assert_eq!(c.rows, vec![vec![json!("u2"), json!(0.9), json!(7), json!(0.002), json!(1)]]);
        let (_, with_massql) = cooccurrence_table(&IndexMap::from([("q".to_string(), massql.clone()), ("q2".to_string(), massql)])).unwrap();
        assert!(with_massql);
    }

    #[test]
    fn fasst2s_note_on_its_stored_peaks_is_left_to_the_massql_help() {
        assert!(!fasst2_warning_shown("queries see the stored peaks: the top 6 peaks per 50 Da window, fragments within 17 Da of \
            the precursor removed; intensity qualifiers are relative to the raw spectrum's base peak / TIC (stored per spectrum)"));
        assert!(fasst2_warning_shown("MS2PREC windows of more than 2 Da are slow"));
    }

    #[test]
    fn geomasst_keeps_the_samples_its_map_can_draw() {
        let matches = t(&["USI", "LatitudeandLongitude", "ENVOEnvironmentMaterial", "query_name"],
            vec![vec![json!("mzspec:A:x.mzML:scan:1"), json!("48.2|16.4"), json!("river water"), json!("q")],
                 vec![json!("mzspec:A:y.mzML:scan:2"), json!("missing value"), json!("soil"), json!("q")],
                 vec![json!("mzspec:A:z.mzML:scan:3"), json!("1|2"), json!("missing value"), json!("q")]]);
        assert_eq!(keep_samples(matches.clone(), Samples::All).len(), 3);
        let kept = keep_samples(matches.clone(), Samples::Mappable);
        assert_eq!(kept.column_values("USI"), vec![json!("mzspec:A:x.mzML:scan:1")]);
        assert_eq!(kept.columns, matches.columns);
        // without the ReDU columns no sample has a place on the map
        let bare = t(&["USI"], vec![vec![json!("mzspec:A:x.mzML:scan:1")]]);
        assert!(keep_samples(bare, Samples::Mappable).is_empty());
        assert!(keep_samples(Table::default(), Samples::Mappable).columns.is_empty());
    }

    #[test]
    fn all_results_hold_every_result_sets_rows_with_its_name_first() {
        let caffeine = t(&["best_spectral_match", "USI", "Cosine", "UBERONBodyPartName", "query_name"],
            vec![vec![json!("l1"), json!("mzspec:A:x.mzML:scan:1"), json!(0.9), json!("skin"), json!("caffeine")],
                 vec![json!("l2"), json!("mzspec:A:y.mzML:scan:4"), json!(0.8), json!("blood"), json!("caffeine")]]);
        // a MassQL query: other columns, the same sample as caffeine's first row, no query_name of its own
        let q = t(&["best_spectral_match", "USI", "MassQL Match", "UBERONBodyPartName"],
            vec![vec![json!("l3"), json!("mzspec:A:x.mzML:scan:9"), json!("MS2PROD 138.06"), json!("skin")]]);
        let all = all_results(&IndexMap::from([("caffeine".to_string(), caffeine), ("fragment".to_string(), q), ("none".to_string(), Table::default())]));
        assert_eq!(all.columns, ["query_name", "best_spectral_match", "USI", "Cosine", "UBERONBodyPartName", "MassQL Match"]);
        assert_eq!(all.column_values("query_name"), [json!("caffeine"), json!("caffeine"), json!("fragment")]);
        assert_eq!(all.rows[2], [json!("fragment"), json!("l3"), json!("mzspec:A:x.mzML:scan:9"), Value::Null, json!("skin"), json!("MS2PROD 138.06")]);
        assert_eq!(all.column_values("MassQL Match")[..2], [Value::Null, Value::Null]);
    }

    #[test]
    fn the_table_of_all_results_follows_the_results() {
        use crate::paging::TableRef;
        let rows = |n: usize, name: &str| t(&["USI", "query_name"], (0..n).map(|i| vec![json!(format!("u{i}")), json!(name)]).collect());
        let mut d = crate::session::SessionData::default();
        *d.raw_results_mut() = Some(IndexMap::from([("a".to_string(), rows(2, "a"))]));
        assert!(d.all_results().is_none() && TableRef::all().find(&d).is_none(), "one result set has no table of all");
        d.raw_results_mut().as_mut().unwrap().insert("b".into(), rows(3, "b"));
        assert_eq!(TableRef::all().find(&d).map(Table::len), Some(5));
        // rows removed from one result set leave the table of all of them
        d.raw_results_mut().as_mut().unwrap().get_mut("b").unwrap().rows.truncate(1);
        assert_eq!(d.all_results().map(|t| t.column_values("query_name")), Some(vec![json!("a"), json!("a"), json!("b")]));
        *d.raw_results_mut() = None;
        assert!(d.all_results().is_none());
    }

    #[test]
    fn massql_notes_say_when_fasst2_stopped_early() {
        let o = |status: &str, stop: Option<&str>, truncated: bool, error: Option<&str>, rows: usize| fasst::MassqlOutcome {
            table: t(&["USI"], vec![vec![json!("u")]; rows]),
            scans: 7,
            joined: 1,
            truncated: if truncated { vec![1] } else { vec![] },
            max_matches: Some(100_000),
            stopped: if status == "COMPLETED" {
                vec![]
            } else {
                vec![fasst::MassqlStop { query: 1, status: status.into(), stop_reason: stop.map(String::from), error: error.map(String::from) }]
            },
            warnings: vec![],
            exported: false,
            export_cut: None,
        };
        assert!(massql_notes("q", &o("COMPLETED", None, false, None, 2)).is_empty());
        let n = massql_notes("q", &o("COMPLETED", Some("max_matches"), true, None, 2));
        assert_eq!(n.len(), 1);
        assert_eq!(n, ["FASST2 returns at most 100,000 matching scans for a MassQL query, and **q** matched more: its results are the samples of \
            the first 100,000 scans in the index. A more selective query finds every match."]);
        let n = massql_notes("q", &o("FAILED", Some("timeout"), false, Some("timeout"), 2));
        assert_eq!(n, ["FASST2 stopped the MassQL query **q** at its time limit: its results are the samples of the 7 matching scans found until then."]);
        let n = massql_notes("q", &o("FAILED", None, false, Some("engine error"), 2));
        assert_eq!(n, ["FASST2's run of the MassQL query **q** failed (engine error): its results are the samples of the 7 matching scans found until then."]);
        assert!(massql_notes("q", &o("CANCELLED", Some("cancelled"), false, None, 2))[0].starts_with("The MassQL query **q** was cancelled at FASST2"));
        assert_eq!(massql_notes("q", &o("COMPLETED", None, false, None, 0)), ["**q** matched 7 scans, none of them in a file with ReDU metadata."]);

        // a query of several (joined with |||): which of them
        let mut joined = o("CANCELLED", None, true, None, 2);
        joined.joined = 3;
        joined.truncated = vec![1, 3];
        joined.stopped.push(fasst::MassqlStop { query: 3, status: "FAILED".into(), stop_reason: Some("timeout".into()), error: None });
        joined.stopped[0].query = 2;
        assert_eq!(
            massql_notes("q", &joined),
            [
                "Query 2 of 3 of the MassQL query **q** was cancelled at FASST2: the results hold the scans it found until then and those of the other \
                 queries (7 matching scans in all).",
                "FASST2 stopped query 3 of 3 of the MassQL query **q** at its time limit: the results hold the scans it found until then and those of the \
                 other queries (7 matching scans in all).",
                "FASST2 returns at most 100,000 matching scans for a MassQL query, and queries 1 and 3 of the 3 that **q** joins matched more: the results \
                 hold the first 100,000 scans in the index of each. A more selective query finds every match."
            ]
        );
        assert_eq!((and_list(&[2]), and_list(&[1, 2, 3])), ("2".to_string(), "1, 2 and 3".to_string()));

        // from an export: one search of all the queries joined, every match unless FASST2's or this server's limit
        let mut x = o("FAILED", Some("timeout"), false, Some("export timed out after 14400 s"), 2);
        (x.exported, x.joined, x.max_matches, x.scans, x.stopped[0].query) = (true, 2, None, 12_345_678, 0);
        assert_eq!(massql_notes("q", &x), ["FASST2 stopped the MassQL query **q** at its time limit: its results are the samples of the 12,345,678 \
            matching scans found until then."]);
        let mut x = o("COMPLETED", None, false, None, 2);
        (x.exported, x.export_cut) = (true, Some(100_000_000));
        assert_eq!(massql_notes("q", &x), ["FASST2 exports at most 100,000,000 matching scans of a MassQL search, and **q** matched more: its results \
            are the samples of the scans in the part of the index FASST2 had searched by then. A more selective query finds every match."]);
        let mut x = o("COMPLETED", None, true, None, 2);
        (x.exported, x.max_matches) = (true, Some(5_000_000));
        assert_eq!(massql_notes("q", &x), ["This server keeps at most 5,000,000 matching scans of a MassQL query, and **q** matched more: its results \
            are the samples of 5,000,000 of them. A more selective query finds every match."]);
        (x.joined, x.truncated) = (2, vec![2]);
        assert_eq!(massql_notes("q", &x), ["This server keeps at most 5,000,000 matching scans of a MassQL query, and query 2 of the 2 that **q** joins \
            matched more: the results hold 5,000,000 scans of each. A more selective query finds every match."]);
    }

    fn raw_params(v: Value) -> RawSearchParams {
        let mut base = json!({"mode": "FASST", "min_cosine": 0.7, "min_peaks": 5});
        base.as_object_mut().unwrap().extend(v.as_object().unwrap().clone());
        serde_json::from_value(base).unwrap()
    }

    #[test]
    fn the_largest_mass_shift_is_checked_and_only_keyed_when_given() {
        let stored = serde_json::to_string(&raw_params(json!({}))).unwrap();
        assert!(!stored.contains("max_modification_mass"), "a search without one keeps its key: {stored}");
        let input: SearchInput = serde_json::from_value(json!({"smiles": "CCO"})).unwrap();
        let with = |m: f64| raw_params(json!({"modification_search": true, "max_modification_mass": m}));
        assert_ne!(search_key(&input, &with(100.0), None), search_key(&input, &with(150.0), None));
        assert!(with(100.0).check().is_ok() && with(0.5).check().is_ok());
        assert!(with(0.0).check().is_err() && with(-5.0).check().is_err());
    }

    #[test]
    fn a_shift_asked_for_takes_the_place_of_the_maximum() {
        assert_eq!(largest_shift(None, None), DEFAULT_MAX_MODIFICATION_MASS);
        assert_eq!(largest_shift(Some(42.0), None), 42.0);
        assert_eq!(largest_shift(Some(100.0), Some(162.0528)), 162.0528, "a hexose above the maximum is searched");
        assert_eq!(largest_shift(Some(100.0), Some(-15.9949)), 15.9949, "an O narrows FASST's window to it");
    }

    #[test]
    fn scores_are_checked() {
        let p = raw_params(json!({}));
        assert_eq!((p.score(), p.reverse()), ("cosine", "index"));
        assert!(p.check().is_ok());
        assert!(raw_params(json!({"score": "entropy"})).check().is_ok());
        assert!(raw_params(json!({"score": "reverse_cosine", "reverse": "query"})).check().is_ok());
        assert!(raw_params(json!({"score": "spectral_angle"})).check().is_err());
        assert!(raw_params(json!({"score": "reverse_cosine", "reverse": "both"})).check().is_err());
        // FASSTrecords was computed with cosine
        let err = raw_params(json!({"mode": "FASSTrecords", "score": "entropy"})).check().unwrap_err().to_string();
        assert!(err.contains("Use FASST"), "{err}");
        assert!(raw_params(json!({"mode": "FASSTrecords", "score": "cosine"})).check().is_ok());
        // a precursor tolerance in ppm, in either mode: above 0, at most 1,000
        assert!(raw_params(json!({"mode": "FASSTrecords", "prec_ppm": 5.0})).check().is_ok());
        assert!(raw_params(json!({"mode": "FASST", "prec_ppm": 5.0})).check().is_ok());
        assert!(raw_params(json!({"mode": "FASSTrecords", "prec_ppm": null})).check().is_ok());
        assert!(raw_params(json!({"mode": "FASSTrecords", "prec_ppm": 0.0})).check().is_err());
        assert!(raw_params(json!({"mode": "FASSTrecords", "prec_ppm": 1000.0})).check().is_ok());
        assert!(raw_params(json!({"mode": "FASST", "prec_ppm": 1001.0})).check().is_err());
        // a search without one keeps the key it had
        let key = serde_json::to_string(&raw_params(json!({"mode": "FASSTrecords"}))).unwrap();
        assert!(!key.contains("prec_ppm"), "{key}");
        let err = raw_params(json!({"score": "entropy", "min_cosine": 0.1})).check().unwrap_err().to_string();
        assert!(err.starts_with("Minimum Entropy must be between"), "{err}");
    }

    #[test]
    fn analogue_filter_keeps_parents_and_their_datasets() {
        let tab = t(
            &["Unit Delta Mass", "ATTRIBUTE_DatasetAccession"],
            vec![
                vec![json!(0), json!("A")],
                vec![json!(16), json!("A")],
                vec![json!(16), json!("B")],
                vec![Value::Null, json!("C")],
            ],
        );
        let f = filter_analogues_to_parent_datasets(&tab);
        assert_eq!(f.len(), 3);
        assert!(!f.rows.iter().any(|r| r[1] == json!("B")));
    }

    #[test]
    fn similarity_rows_of_a_batch_take_the_pages_threshold() {
        let input = |searchtype: &str, tanimoto: &str| SearchInput { searchtype: searchtype.into(), tanimoto: tanimoto.into(), ..Default::default() };
        assert_eq!(tanimoto_threshold(&input("tanimoto", "0.7")).unwrap(), 0.7);
        assert!(tanimoto_threshold(&input("tanimoto", "1.5")).is_err(), "checked where the page searches by similarity");
        // an exact search's batch rows that search by similarity
        assert_eq!(tanimoto_threshold(&input("exact", "0.75")).unwrap(), 0.75);
        assert_eq!(tanimoto_threshold(&input("exact", "")).unwrap(), 0.8);
        assert_eq!(tanimoto_threshold(&input("substructure", "abc")).unwrap(), 0.8);
    }

    #[test]
    fn batch_names_are_sanitized_like_pandas() {
        assert_eq!(sanitize_batch_name("caffeine (1)", Flavor::Main), "caffeine__1_");
        assert_eq!(sanitize_batch_name("caffeine (1)", Flavor::Shortcut), "caffeine__1");
    }

    #[test]
    fn apply_to_all_molecules() {
        let a = t(&["NCBIDivision"], vec![vec![json!("Primates")], vec![json!("Rodents")]]);
        let b = t(&["NCBIDivision"], vec![vec![json!("Rodents")], vec![Value::Null], vec![json!("Primates")]]);
        let mut m = IndexMap::new();
        m.insert("a".to_string(), a);
        m.insert("b".to_string(), b);
        let vals = vec!["Primates".to_string()];
        result_action(&mut m, "a", RowAction::Keep, &[], Some(("NCBIDivision", &vals)), true).unwrap();
        assert_eq!(m["a"].len(), 1);
        assert_eq!(m["b"].rows, vec![vec![json!("Primates")]]);
    }

    /// Queries with their molecules' InChIKeys, and raw data matches per query (as InChIKeys).
    fn session_with(groups: Vec<(&str, Vec<&str>)>, raw: Vec<(&str, Vec<&str>)>) -> crate::session::SessionData {
        let mut d = crate::session::SessionData::default();
        let mut qt = t(&["query", "name"], vec![]);
        for (name, iks) in &groups {
            let ov = t(&["Compound_Name", "inchikey_first_block"], iks.iter().map(|ik| vec![json!(format!("mol {ik}")), json!(ik)]).collect());
            let spectra = iks.iter().map(|ik| (ik.to_string(), t(&["spectrum_id"], vec![vec![json!(format!("s_{ik}"))]]))).collect();
            d.groups.insert(name.to_string(), Group { overview: ov, spectra, ..Default::default() });
            d.query_by_name.insert(name.to_string(), format!("q_{name}"));
            qt.rows.push(vec![json!(format!("q_{name}")), json!(name)]);
        }
        d.query_table = Some(qt);
        d.raw_results = Some(
            raw.into_iter()
                .map(|(name, iks)| (name.to_string(), t(&["mri_id_int", "inchikey_first_block"], iks.iter().enumerate().map(|(i, ik)| vec![json!(i), json!(ik)]).collect())))
                .collect(),
        );
        d
    }

    #[test]
    fn spectra_fasstrecords_has_not_searched_are_named() {
        use crate::library::LibIndex;
        // (spectrum, representative) rows, as text like the library search's tables
        let spectra = |rows: &[(i64, i64)]| {
            t(&["spectrum_id_int", "representative_spectrum_int"], rows.iter().map(|(s, r)| vec![json!(s.to_string()), json!(r.to_string())]).collect())
        };
        let group = |iks: &[(&str, &[(i64, i64)])]| Group {
            overview: t(&["inchikey_first_block", "Compound_Name"], iks.iter().map(|(ik, _)| vec![json!(ik), json!(format!("mol {ik}"))]).collect()),
            spectra: iks.iter().map(|(ik, rows)| (ik.to_string(), spectra(rows))).collect(),
            ..Default::default()
        };
        // A: two spectra of cluster 1 (searched); B: one of cluster 5; C: two members
        // of cluster 7, whose representative the library search did not keep
        let g = group(&[("A", &[(1, 1), (2, 1)]), ("B", &[(5, 5)]), ("C", &[(6, 7), (8, 7)])]);
        let ix = LibIndex::with_not_searched(Some(vec![5, 7, 9]));
        let note = not_searched_note("g", &g, &ix).unwrap();
        assert!(note.starts_with("FASSTrecords has not searched 3 of the 5 spectra of **g**"), "{note}");
        assert!(note.contains("None of the spectra of mol B, mol C were searched."), "{note}");
        let only_b = group(&[("B", &[(5, 5)])]);
        let note = not_searched_note("b", &only_b, &ix).unwrap();
        assert!(note.starts_with("FASSTrecords has not searched the spectrum of **b**: this release has no FASST search of it,"), "{note}");
        assert_eq!(not_searched_note("a", &group(&[("A", &[(1, 1), (2, 1)])]), &ix), None, "searched");
        assert_eq!(not_searched_note("g", &g, &LibIndex::with_not_searched(None)), None, "the release does not say");
    }

    #[test]
    fn remove_molecules_without_raw_data_matches() {
        // a: matched; b: no matches; c: three molecules of which only X matched
        let mut d = session_with(
            vec![("a", vec!["A"]), ("b", vec!["B"]), ("c", vec!["X", "Y", "Z"])],
            vec![("a", vec!["A"]), ("b", vec![]), ("c", vec!["X", "X"])],
        );
        assert_eq!(unmatched(&d).molecules(&d), 3);
        assert_eq!(remove_unmatched(&mut d), 3);
        assert_eq!(d.groups.keys().collect::<Vec<_>>(), ["a", "c"]);
        assert_eq!(d.groups["c"].overview.len(), 1);
        assert_eq!(d.groups["c"].spectra.keys().collect::<Vec<_>>(), ["X"]);
        assert!(!d.raw_results.as_ref().unwrap().contains_key("b"));
        assert!(!d.query_by_name.contains_key("b"));
        assert_eq!(d.query_table.as_ref().unwrap().len(), 2);
        assert_eq!(unmatched(&d).molecules(&d), 0);
    }

    #[test]
    fn fasst_failures_become_a_warning() {
        let failed = [fasst::Failure {
            spectrum: "MSBNK-AAFC-AC000726".into(),
            error: "resolving USI: 404 Not Found".into(),
        }];
        let note = fasst_failure_note("Input_query", &failed, 13);
        assert!(note.starts_with("FASST could not search 1 of the 13 spectra of **Input_query** (MSBNK-AAFC-AC000726)"), "{note}");
        assert!(note.ends_with("FASST said: resolving USI: 404 Not Found"), "{note}");
    }

    #[test]
    fn nothing_to_remove_when_nothing_matched_at_all() {
        let mut d = session_with(vec![("a", vec!["A"]), ("b", vec!["B"])], vec![("a", vec![]), ("b", vec![])]);
        assert_eq!(unmatched(&d).molecules(&d), 0);
        assert_eq!(remove_unmatched(&mut d), 0);
        assert_eq!(d.groups.len(), 2);
        let d = session_with(vec![("a", vec!["A"])], vec![("a", vec!["A"])]);
        assert_eq!(unmatched(&d).molecules(&d), 0, "every molecule matched");
    }

    #[test]
    fn a_query_with_matches_keeps_its_molecules_when_keys_do_not_line_up() {
        // like a USI query: the matches carry no key the molecule overview knows
        let d = session_with(vec![("u", vec!["K1", "K2"])], vec![("u", vec!["other"])]);
        assert_eq!(unmatched(&d).molecules(&d), 0);
    }

    const SYNTHESIS: &str = "MULTIPLEX-SYNTHESIS-LIBRARY-ALL-PARTITION-1";

    /// Library spectra (id, InChIKey, library) as the library search gives them.
    fn library_rows(rows: &[(&str, &str, &str)]) -> Table {
        t(&["query_spectrum_id", "inchikey_first_block", "GNPS_library_membership"], rows.iter().map(|(id, ik, l)| vec![json!(id), json!(ik), json!(l)]).collect())
    }

    fn ids(t: &Table) -> Vec<String> {
        t.column_values("query_spectrum_id").iter().map(value_to_string).collect()
    }

    /// A query whose molecule A has spectra of both kinds and B of synthesis
    /// libraries only, set aside as the StructureMASST page's search does.
    fn query_with_synthesis() -> Group {
        let (other, aside) = crate::library::split_synthesis(library_rows(&[("a1", "A", "GNPS-LIBRARY"), ("a2", "A", SYNTHESIS), ("b1", "B", SYNTHESIS)]));
        let mut g = Group { overview: t(&["Compound_Name", "inchikey_first_block"], vec![vec![json!("mol A"), json!("A")], vec![json!("mol B"), json!("B")]]), ..Default::default() };
        for ik in ["A", "B"] {
            add_spectra(&mut g, ik, other.filter_eq("inchikey_first_block", ik), aside.filter_eq("inchikey_first_block", ik));
        }
        g
    }

    #[test]
    fn synthesis_spectra_are_set_aside_per_molecule_and_put_back() {
        let g = query_with_synthesis();
        assert_eq!(ids(&g.spectra["A"]), ["a1"]);
        assert_eq!(ids(&g.synthesis["A"]), ["a2"]);
        assert!(g.spectra["B"].is_empty() && g.spectra["B"].has("query_spectrum_id"), "a molecule with set-aside spectra only keeps its table");
        assert_eq!(ids(&g.synthesis["B"]), ["b1"]);
        assert_eq!((synthesis_state(&g, "A"), synthesis_state(&g, "B")), (Some((true, 1)), Some((true, 1))));
        let mut groups = IndexMap::from([("q".to_string(), g)]);

        // unticked: A's are back; a later search's synthesis spectra of A join them
        synthesis_action(&mut groups, "q", "A", false).unwrap();
        let g = groups.get_mut("q").unwrap();
        assert_eq!(ids(&g.spectra["A"]), ["a1", "a2"]);
        assert!(!g.synthesis.contains_key("A"));
        assert_eq!(synthesis_state(g, "A"), Some((false, 1)));
        add_spectra(g, "A", library_rows(&[("a1", "A", "GNPS-LIBRARY")]), library_rows(&[("a3", "A", SYNTHESIS)]));
        assert_eq!(ids(&g.spectra["A"]), ["a1", "a2", "a3"]);
        // while B's are set aside, a later search's are set aside too, even unasked
        add_spectra(g, "B", library_rows(&[("b2", "B", SYNTHESIS), ("b3", "B", "GNPS-LIBRARY")]), library_rows(&[]));
        assert_eq!(ids(&g.spectra["B"]), ["b3"]);
        assert_eq!(ids(&g.synthesis["B"]), ["b1", "b2"]);

        // ticked again: set aside, without doubles
        synthesis_action(&mut groups, "q", "A", true).unwrap();
        synthesis_action(&mut groups, "q", "A", true).unwrap();
        assert_eq!(ids(&groups["q"].spectra["A"]), ["a1"]);
        assert_eq!(ids(&groups["q"].synthesis["A"]), ["a2", "a3"]);
        assert!(synthesis_action(&mut groups, "q", "Z", false).is_err());
        assert!(synthesis_action(&mut groups, "nope", "A", false).is_err());

        // "Remove selected spectra" leaves the set-aside ones; "Keep only selected
        // spectra" keeps only those selected, so none stay aside
        spectra_action(&mut groups, "q", "B", RowAction::Remove, &[0]).unwrap();
        assert!(groups["q"].spectra["B"].is_empty() && groups["q"].synthesis.contains_key("B"));
        spectra_action(&mut groups, "q", "A", RowAction::Keep, &[0]).unwrap();
        assert_eq!(ids(&groups["q"].spectra["A"]), ["a1"]);
        assert!(!groups["q"].synthesis.contains_key("A"));
        assert_eq!(synthesis_state(&groups["q"], "A"), None, "no box without synthesis spectra");
    }

    /// Library spectra of molecule `ik`, each with an ion mode, an adduct and a
    /// library (the library Sankey's other columns alike).
    fn spectra_of(ik: &str, rows: &[(&str, &str, &str, &str)]) -> Table {
        t(&["query_spectrum_id", "inchikey_first_block", "GNPS_library_membership", "msMassAnalyzer", "Ion_Mode", "Adduct", "collision_energy"],
            rows.iter().map(|(id, mode, adduct, lib)| vec![json!(id), json!(ik), json!(lib), json!("orbitrap"), json!(mode), json!(adduct), json!(30)]).collect())
    }

    fn box_filter(column: &str, value: &str, exclude: bool) -> crate::paging::RowFilter {
        crate::paging::RowFilter { column: column.into(), values: vec![value.into()], exclude }
    }

    /// A query of molecules A (positive and negative spectra) and B (negative).
    fn query_of_two() -> Group {
        let mut g = Group { overview: t(&["Compound_Name", "inchikey_first_block"], vec![vec![json!("mol A"), json!("A")], vec![json!("mol B"), json!("B")]]), ..Default::default() };
        add_spectra(&mut g, "A", spectra_of("A", &[("a1", "Positive", "[M+H]+", "GNPS-LIBRARY"), ("a2", "negative", "[M-H]-", "GNPS-LIBRARY"), ("a3", "positive", "[M+Na]+", "GNPS-LIBRARY")]), Table::default());
        add_spectra(&mut g, "B", spectra_of("B", &[("b1", "negative", "[M-H]-", "GNPS-LIBRARY")]), Table::default());
        g
    }

    #[test]
    fn library_sankey_filters_set_spectra_aside_and_back() {
        let mut groups = IndexMap::from([("q".to_string(), query_of_two())]);
        // positive only: "Positive" and "positive" are one box
        library_filters(&mut groups, "q", vec![box_filter("Ion Mode", "positive", false)]).unwrap();
        let g = &groups["q"];
        assert_eq!(ids(&g.spectra["A"]), ["a1", "a3"]);
        assert_eq!(ids(&g.filtered["A"].spectra), ["a2"]);
        assert!(g.spectra["B"].is_empty() && g.spectra["B"].has("query_spectrum_id"), "a molecule left without spectra keeps its table");
        assert_eq!(ids(&g.filtered["B"].spectra), ["b1"]);
        assert_eq!(frames_for_query(g).map(|t| ids(&t)), Some(vec!["a1".to_string(), "a3".to_string()]), "the search takes the spectra kept");
        // and not [M+Na]+: the filters together
        library_filters(&mut groups, "q", vec![box_filter("Ion Mode", "positive", false), box_filter("Adduct", "[M+Na]+", true)]).unwrap();
        assert_eq!(ids(&groups["q"].spectra["A"]), ["a1"]);
        // a later search's spectra are sorted by them too, without doubles of those set aside
        add_spectra(groups.get_mut("q").unwrap(), "A", spectra_of("A", &[("a2", "negative", "[M-H]-", "GNPS-LIBRARY"), ("a4", "positive", "[M+H]+", "GNPS-LIBRARY")]), Table::default());
        assert_eq!(ids(&groups["q"].spectra["A"]), ["a1", "a4"]);
        assert_eq!(ids(&groups["q"].filtered["A"].spectra), ["a2", "a3"]);
        // without filters every spectrum is back, in its place
        library_filters(&mut groups, "q", vec![]).unwrap();
        let g = &groups["q"];
        assert!(g.filtered.is_empty());
        assert_eq!(ids(&g.spectra["A"]), ["a1", "a2", "a3", "a4"]);
        assert_eq!(ids(&g.spectra["B"]), ["b1"]);
        // only the diagram's columns, of a query there is
        assert!(library_filters(&mut groups, "q", vec![box_filter("Ion_Mode", "positive", false)]).is_err());
        assert!(library_filters(&mut groups, "nope", vec![]).is_err());
    }

    #[test]
    fn library_sankey_filters_and_the_other_spectra_actions() {
        // a synthesis spectrum listed (its box unticked) and filtered out keeps its box;
        // ticked, it goes with the synthesis spectra; unticked, the filters sort it again
        let mut g = Group { overview: t(&["Compound_Name", "inchikey_first_block"], vec![vec![json!("mol A"), json!("A")]]), ..Default::default() };
        add_spectra(&mut g, "A", spectra_of("A", &[("a1", "positive", "[M+H]+", "GNPS-LIBRARY"), ("a2", "negative", "[M-H]-", SYNTHESIS)]), Table::default());
        let mut groups = IndexMap::from([("q".to_string(), g)]);
        library_filters(&mut groups, "q", vec![box_filter("Ion Mode", "positive", false)]).unwrap();
        assert_eq!(synthesis_state(&groups["q"], "A"), Some((false, 1)));
        synthesis_action(&mut groups, "q", "A", true).unwrap();
        assert_eq!(ids(&groups["q"].synthesis["A"]), ["a2"]);
        assert!(!groups["q"].filtered.contains_key("A"));
        synthesis_action(&mut groups, "q", "A", false).unwrap();
        assert_eq!(ids(&groups["q"].spectra["A"]), ["a1"]);
        assert_eq!(ids(&groups["q"].filtered["A"].spectra), ["a2"]);
        // "Keep only selected spectra" leaves none aside
        spectra_action(&mut groups, "q", "A", RowAction::Keep, &[0]).unwrap();
        assert!(!groups["q"].filtered.contains_key("A"));

        // split molecules keep the filters and take their spectra set aside along;
        // a molecule removed takes its own
        let mut d = session_with(vec![], vec![]);
        d.groups.insert("q".into(), query_of_two());
        d.query_by_name.insert("q".into(), "q_q".into());
        d.raw_results = None;
        library_filters(&mut d.groups, "q", vec![box_filter("Ion Mode", "positive", false)]).unwrap();
        let mut kept = d.clone();
        molecule_action(&mut d, "q", RowAction::Split, &[]).unwrap();
        assert_eq!(d.groups.keys().collect::<Vec<_>>(), ["mol A_1", "mol B_2"]);
        assert_eq!(d.groups["mol B_2"].filters, [box_filter("Ion Mode", "positive", false)]);
        assert_eq!(ids(&d.groups["mol A_1"].filtered["A"].spectra), ["a2"]);
        assert_eq!(ids(&d.groups["mol B_2"].filtered["B"].spectra), ["b1"]);
        molecule_action(&mut kept, "q", RowAction::Remove, &[1]).unwrap();
        assert_eq!(kept.groups["q"].filtered.keys().collect::<Vec<_>>(), ["A"]);
    }

    #[test]
    fn molecules_take_their_set_aside_spectra_along() {
        let mut d = session_with(vec![], vec![]);
        d.groups.insert("q".into(), query_with_synthesis());
        d.query_by_name.insert("q".into(), "q_q".into());
        d.raw_results = None;
        molecule_action(&mut d, "q", RowAction::Split, &[]).unwrap();
        assert_eq!(d.groups.keys().collect::<Vec<_>>(), ["mol A_1", "mol B_2"]);
        assert_eq!(ids(&d.groups["mol A_1"].synthesis["A"]), ["a2"]);
        assert_eq!(ids(&d.groups["mol B_2"].synthesis["B"]), ["b1"]);

        let mut d = session_with(vec![], vec![]);
        d.groups.insert("q".into(), query_with_synthesis());
        molecule_action(&mut d, "q", RowAction::Remove, &[1]).unwrap();
        assert_eq!(d.groups["q"].synthesis.keys().collect::<Vec<_>>(), ["A"], "B went with its set-aside spectra");
    }

    #[test]
    fn removing_every_molecule_of_a_query_removes_the_query() {
        let mut d = session_with(vec![("a", vec!["A"]), ("b", vec!["B1", "B2"])], vec![("a", vec!["A"]), ("b", vec!["B1"])]);
        molecule_action(&mut d, "b", RowAction::Remove, &[0, 1]).unwrap();
        assert!(!d.groups.contains_key("b"));
        assert!(!d.raw_results.as_ref().unwrap().contains_key("b"));
        molecule_action(&mut d, "a", RowAction::Keep, &[0]).unwrap();
        assert!(d.groups.contains_key("a"));
    }

    #[test]
    fn domainmasst_tree_pages_get_their_save_buttons_once() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let dir = std::env::temp_dir().join(format!("sm_tree_export_{}", crate::session::new_sid()));
        std::fs::create_dir_all(&dir).unwrap();
        let page = "<html><body><div id=\"firstMenu\"></div><div id=\"tree-container\"></div><script>tree()</script></body>\n</html>";
        std::fs::write(dir.join("topic_masst__caffeine_food.html"), page).unwrap();
        std::fs::write(dir.join("geomasst.html"), page).unwrap();
        add_tree_exports(&root, &dir);
        add_tree_exports(&root, &dir);
        let done = std::fs::read_to_string(dir.join("topic_masst__caffeine_food.html")).unwrap();
        assert_eq!(done.matches("<script data-sm-export>").count(), 1, "once, however often runs end");
        assert!(done.find("<script data-sm-export>").unwrap() > done.find("<script>tree()").unwrap(), "after the tree's own script");
        assert!(done.contains("Save PNG") && done.ends_with("</script>\n</body>\n</html>"));
        assert_eq!(std::fs::read_to_string(dir.join("geomasst.html")).unwrap(), page, "only DomainMASST's pages");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_queries_skipped_for_want_of_spectra_make_one_note_each_kind() {
        let with = |spectra: bool, synthesis: bool| {
            let mut g = Group::default();
            let t = t(&["spectrum_id_int"], vec![vec![json!(1)]]);
            if spectra {
                g.spectra.insert("IK".into(), t.clone());
            }
            if synthesis {
                g.synthesis.insert("IK".into(), t);
            }
            g
        };
        let groups: IndexMap<String, Group> = [("a_1", with(false, true)), ("b_2", with(false, true)), ("c_3", with(false, false)), ("d_4", with(true, false))]
            .into_iter()
            .map(|(n, g)| (n.to_string(), g))
            .collect();
        let n: Vec<String> = groups.keys().cloned().collect();
        let notes = |names: &[&String], place| nothing_to_search_notes(names, &groups, place);
        assert!(notes(&[], SynthesisBox::SearchOption).is_empty());
        assert_eq!(
            notes(&[&n[0]], SynthesisBox::SearchOption),
            ["**a_1** has library spectra only in synthesis libraries and was skipped: untick \"Exclude synthesis libraries\" under \"Advanced search options\" to search it."]
        );
        assert_eq!(
            notes(&[&n[0], &n[1]], SynthesisBox::PerMolecule),
            ["2 molecules have library spectra only in synthesis libraries and were skipped: untick \"Exclude synthesis libraries\" under their spectra (Molecules by InChIKey) to search them."]
        );
        // spectra removed: a line of its own
        assert_eq!(
            notes(&[&n[0], &n[1], &n[2]], SynthesisBox::SearchOption),
            [
                "2 molecules have library spectra only in synthesis libraries and were skipped: untick \"Exclude synthesis libraries\" under \"Advanced search options\" to search them.",
                "No library spectra left to search for **c_3**, skipping."
            ]
        );
    }

    #[test]
    fn a_structure_search_lists_its_molecules_in_one_order() {
        let row = |ik: &str, id: i64| vec![json!(ik), json!(id)];
        let shuffled = t(&["inchikey_first_block", "spectrum_id_int"], vec![row("B", 9), row("A", 5), row("C", 2), row("B", 3), row("C", 1), row("A", 4)]);
        let again = t(&["inchikey_first_block", "spectrum_id_int"], vec![row("C", 1), row("A", 4), row("B", 3), row("C", 2), row("A", 5), row("B", 9)]);
        let (one, two) = (in_stable_order(shuffled), in_stable_order(again));
        assert_eq!(one.rows, two.rows);
        let order: Vec<String> = one.unique("inchikey_first_block").iter().map(value_to_string).collect();
        assert_eq!(order, ["A", "B", "C"], "as many spectra each: by InChIKey");
        let more = in_stable_order(t(&["inchikey_first_block", "spectrum_id_int"], vec![row("A", 1), row("C", 7), row("C", 2)]));
        assert_eq!(more.rows, vec![row("C", 2), row("C", 7), row("A", 1)], "most spectra first, each molecule's by id");
    }

    #[test]
    fn a_split_search_gives_each_molecule_a_query_of_its_own_in_its_place() {
        // a query of two molecules, then one of one whose name the split would give
        let mut single = query_of_two();
        single.overview = single.overview.take_rows(&[0]);
        single.spectra.shift_remove("B");
        let groups = IndexMap::from([("q".to_string(), query_of_two()), ("mol A_1".to_string(), single)]);
        let cols: Vec<&str> = QCOLS.to_vec();
        let mut qt = t(&cols, vec![qrow("CC*", "q", "smarts", "substructure", "any", "any", ""), qrow("C", "mol A_1", "smiles", "exact", "any", "any", "C")]);
        let split = split_queries(groups, &mut qt);
        assert_eq!(split.keys().collect::<Vec<_>>(), ["mol A_1_2", "mol B_2", "mol A_1"]);
        assert_eq!(split["mol A_1_2"].spectra.keys().collect::<Vec<_>>(), ["A"]);
        assert_eq!(split["mol B_2"].spectra.keys().collect::<Vec<_>>(), ["B"]);
        let names: Vec<String> = qt.column_values("name").iter().map(value_to_string).collect();
        assert_eq!(names, ["mol A_1", "mol A_1_2", "mol B_2"], "the split query's row gives way to its molecules'");
        assert_eq!(value_to_string(&qt.rows[1][2]), "smiles");

        // the StructureMASST page's split never takes a name a query has
        let mut d = session_with(vec![], vec![]);
        d.raw_results = None;
        d.groups.insert("mol A_1".into(), split["mol A_1"].clone());
        d.groups.insert("q".into(), query_of_two());
        molecule_action(&mut d, "q", RowAction::Split, &[]).unwrap();
        assert_eq!(d.groups.keys().collect::<Vec<_>>(), ["mol A_1", "mol A_1_2", "mol B_2"]);
        assert_eq!(d.groups["mol A_1"].spectra.keys().collect::<Vec<_>>(), ["A"], "the query of that name is left as it was");
    }

    #[test]
    fn a_page_keeps_the_library_entries_of_the_molecules_it_shows() {
        let dir = std::env::temp_dir().join(format!("sm_page_library_{}", crate::session::new_sid()));
        std::fs::create_dir_all(&dir).unwrap();
        let store = dir.join(MATCHES);
        let rows = |v: &str| t(&["USI"], vec![vec![json!(v)]]);
        let qt = |n: &str| t(&["name", "query"], vec![vec![json!(n), json!("C")]]);
        let entry = |ik: &str| {
            let mut g = query_of_two();
            g.overview = g.overview.take_rows(&[if ik == "A" { 0 } else { 1 }]);
            g.spectra.retain(|k, _| k == ik);
            g
        };
        // a search: its molecule and its library entry
        let mut m = new_matches(qt("Input_query"), IndexMap::from([("Input_query".to_string(), rows("a"))]), "s1");
        add_library(&mut m, IndexMap::from([("Input_query".to_string(), entry("A"))]), "s1");
        write_matches(&store, &m).unwrap();
        assert_eq!(read_library(&store).keys().collect::<Vec<_>>(), ["Input_query"]);
        // another search of that name added: its entry under the name the molecule got
        let cur = read_matches(&store).unwrap();
        assert_eq!(cur.library.keys().collect::<Vec<_>>(), ["Input_query"], "read with the matches");
        let mut both = add_matches(cur, &qt("Input_query"), &IndexMap::from([("Input_query".to_string(), rows("b"))]), "s2");
        add_library(&mut both, IndexMap::from([("Input_query".to_string(), entry("B"))]), "s2");
        write_matches(&store, &both).unwrap();
        let lib = read_library(&store);
        assert_eq!(lib.keys().collect::<Vec<_>>(), ["Input_query", "Input_query_2"]);
        assert_eq!(lib["Input_query_2"].spectra.keys().collect::<Vec<_>>(), ["B"]);
        assert_eq!(page_library(&dir, "nothing").len(), 0);
        // the session's results instead: nothing of the page's own, and no file left
        let results = new_matches(qt("caffeine"), IndexMap::from([("caffeine".to_string(), rows("c"))]), "structuremasst");
        write_matches(&store, &results).unwrap();
        assert!(read_library(&store).is_empty());
        assert!(!crate::store::zst_path(&library_path(&store)).exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_domainmasst_page_lists_the_trees_of_results_and_of_its_own_searches() {
        let dir = std::env::temp_dir().join(format!("sm_domain_files_{}", crate::session::new_sid()));
        std::fs::create_dir_all(dir.join(DOMAIN_DIR)).unwrap();
        for f in ["topic_masst__caffeine_food.html", "topic_masst__caffeine_food.json", "topicMasst_input_caffeine.tsv", "geomasst.html",
                  "domainmasst/topic_masst__aspirin_microbe.html", "domainmasst/topic_masst__aspirin_analog_microbe.html", "domainmasst/topicMasst_input_aspirin.tsv"] {
            std::fs::write(dir.join(f), "<html></html>").unwrap();
        }
        assert_eq!(
            domainmasst_files(&dir),
            ["topic_masst__caffeine_food.html", "domainmasst/topic_masst__aspirin_analog_microbe.html", "domainmasst/topic_masst__aspirin_microbe.html"]
        );
        let rows = |n: usize| Table { columns: vec!["USI".into()], rows: (0..n).map(|i| vec![json!(format!("mzspec:{i}"))]).collect() };
        let mut data = crate::session::SessionData {
            raw_results: Some(IndexMap::from([("caffeine".to_string(), rows(3)), ("water".to_string(), Table::default())])),
            ..Default::default()
        };
        let st = domainmasst_status(&dir, &data);
        assert_eq!(st["results"], json!(["caffeine"]), "queries with matches only");
        assert_eq!(st["cooccurrence"], json!(false), "co-occurrence needs two queries with more than one match each");
        data.raw_results = Some(IndexMap::from([("caffeine".to_string(), rows(3)), ("aspirin".to_string(), rows(2))]));
        assert_eq!(domainmasst_status(&dir, &data)["cooccurrence"], json!(true));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_structure_is_named_as_its_libraries_agree_with_that_spectrum_s_smiles() {
        let cols = ["Compound_Name", "GNPS_library_membership", "Smiles"];
        let spectra = t(&cols, vec![
            vec![json!("Surfactin_C1;_Analysin;_Staphylococca;_S_27199_dereplictor_pv_3.44051e-30"), json!("DEREPLICATOR_IDENTIFIED_LIBRARY"), json!("CC(C)C")],
            vec![json!("Surfactin"), json!("MSNLIB-POSITIVE"), json!("CCC")],
            vec![json!("Surfactin"), json!("MSNLIB-NEGATIVE"), json!("CCC")],
            vec![json!("Surfactin C"), json!("GNPS-LIBRARY"), Value::Null],
        ]);
        let aside = t(&cols, vec![vec![json!("Surfactin C"), json!("MASSBANK"), json!("CCCC")]]);
        // the name from both; the SMILES of the first spectrum so named that has one
        assert_eq!(structure_name(&spectra, &aside), ("Surfactin C".to_string(), "CC(C)C".to_string()));
        let named = t(&cols, vec![vec![json!("Spectral Match to Caffeine from NIST14"), json!("GNPS-NIST14-MATCHES"), json!("Cn1cnc2c1c(=O)n(C)c(=O)n2C")]]);
        assert_eq!(structure_name(&named, &Table::new(cols.iter().map(|c| c.to_string()).collect())).0, "Caffeine");
        assert_eq!(structure_name(&Table::default(), &Table::default()), (String::new(), String::new()));
    }
}
