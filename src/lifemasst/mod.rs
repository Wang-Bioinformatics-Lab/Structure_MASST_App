//! LifeMASST run by the server: the molecules' matches per taxon (setup), the
//! organisms Wikidata reports them in, and both merged onto the taxa of a tree.
//! Ports of bin/lifemasst_input.py, external/LifeMASST/code/summarize_by_molecule.py,
//! wikidata_local.py (search) and merging_wd_mt_rd.py; their reference data
//! (lineages, tree features, ReDU's organism counts, the local Wikidata copy) is
//! read once and shared by every run. RDKit's part of the Wikidata lookup
//! (InChIKeys, substructure matches) stays with the Python worker.

pub mod frame;
pub mod merge;
pub mod plant_map;
pub mod tree_viewer;

use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use regex::Regex;
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::{Arc, LazyLock, Mutex};

use crate::table::Table;
use frame::{Cell, Frame};

// ---------------------------------------------------------------------------
// Setup: the molecules, and their matches per NCBI taxon
// ---------------------------------------------------------------------------

fn json_cell(v: &Value) -> Cell {
    match v {
        Value::Null => Cell::Na,
        Value::String(s) => Cell::Str(s.clone()),
        Value::Bool(b) => Cell::Str(if *b { "True".into() } else { "False".into() }),
        Value::Number(n) => match n.as_i64() {
            Some(i) => Cell::Int(i),
            None => Cell::Float(n.as_f64().unwrap_or(f64::NAN)),
        },
        other => Cell::Str(other.to_string()),
    }
}

static NCBI_DIGITS: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^(\d+)").unwrap());
const BAD_IDS: [&str; 6] = ["", "missing value", "na", "nan", "null", "none"];

/// (NCBI id, best cosine, files) of one molecule's matches (summarize_by_molecule, ncbi).
/// Per NCBI taxon: the best score, the number of files, and the frontier of
/// (score, matching peaks) pairs for the tree page's sliders (no peaks: -1).
/// Matches without a score (a MassQL query's) have no frontier: no slider
/// setting removes them.
fn summarize(t: &Table) -> BTreeMap<String, (f64, i64, Vec<(f64, i64)>)> {
    let mut per: BTreeMap<String, (f64, HashSet<String>, Vec<(f64, i64)>)> = BTreeMap::new();
    let (Some(tax), Some(usi)) = (t.col("NCBITaxonomy"), t.col("USI")) else { return BTreeMap::new() };
    let score = ["Cosine", "Entropy", "Reverse Cosine"].iter().find_map(|c| t.col(c));
    let peaks = t.col("Matching Peaks");
    for r in &t.rows {
        let Value::String(s) = &r[tax] else { continue };
        let Some(m) = NCBI_DIGITS.captures(s) else { continue };
        let id = m[1].to_string();
        if BAD_IDS.contains(&id.trim().to_lowercase().as_str()) {
            continue;
        }
        let cos = score.and_then(|c| json_cell(&r[c]).num());
        let pk = peaks.and_then(|c| json_cell(&r[c]).num()).map(|p| p.round() as i64).unwrap_or(-1);
        let e = per.entry(id).or_insert((f64::NEG_INFINITY, HashSet::new(), Vec::new()));
        e.0 = e.0.max(cos.unwrap_or(0.0));
        if let Some(cos) = cos {
            e.2.push((cos, pk));
        }
        if !r[usi].is_null() {
            e.1.insert(json_cell(&r[usi]).py_str());
        }
    }
    per.into_iter().map(|(k, (c, u, f))| (k, (c, u.len() as i64, merge::frontier(f)))).collect()
}

/// The tree page's strictness sliders: the score's name and the range of every
/// match (lifemasst_strictness.json; the merge adds what each taxon keeps).
fn strictness_range(results: &IndexMap<String, Table>) -> Option<Value> {
    let (mut name, mut s, mut p) = (None, Vec::new(), Vec::new());
    for t in results.values() {
        let Some(c) = ["Cosine", "Entropy", "Reverse Cosine"].into_iter().find(|c| t.has(c)) else { continue };
        name.get_or_insert(c);
        for r in 0..t.len() {
            if let Some(v) = t.cell(r, c).map(json_cell).and_then(|v| v.num()) {
                s.push(v);
            }
            if let Some(v) = t.cell(r, "Matching Peaks").map(json_cell).and_then(|v| v.num()) {
                p.push(v);
            }
        }
    }
    let (lo, hi) = s.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
    let (plo, phi) = p.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &v| (l.min(v), h.max(v)));
    (name.is_some() && !s.is_empty()).then(|| {
        serde_json::json!({
            "score": name, "sMin": (lo * 100.0).floor() / 100.0, "sMax": (hi * 100.0).ceil() / 100.0,
            "pMin": if p.is_empty() { Value::Null } else { serde_json::json!(plo as i64) },
            "pMax": if p.is_empty() { Value::Null } else { serde_json::json!(phi as i64) },
        })
    })
}

/// The first row of each molecule name (`drop_duplicates(subset=["name"])`).
pub fn dedup_molecules(in_path: &Path, out_path: &Path) -> Result<()> {
    let f = Frame::read_tsv(in_path, None)?;
    let Some(nc) = f.col("name") else { bail!("the molecule table has no name column") };
    let mut seen = HashSet::new();
    let mut out = Frame::new(f.columns.clone());
    out.rows = f.rows.iter().filter(|r| seen.insert(r[nc].key())).cloned().collect();
    out.write_tsv(out_path)
}

/// Writes structuremasst_input.tsv (the molecules) and lifemasst_input_summary.tsv
/// (their matches per taxon) as the Setup LifeMASST step did; false when no
/// molecule has matches to summarize.
pub fn setup_files(dir: &Path, query_table: &Table, results: &IndexMap<String, Table>) -> Result<bool> {
    std::fs::create_dir_all(dir)?;
    // the molecules, with SMILES as the user gave them
    let mut q = Frame::new(query_table.columns.clone());
    q.rows = query_table.rows.iter().map(|r| r.iter().map(json_cell).collect()).collect();
    if q.has("original_smiles") && q.has("type") {
        let mask: Vec<bool> = (0..q.len())
            .map(|r| q.get(r, "type").py_str().trim() == "smiles" && !q.get(r, "original_smiles").is_na() && !q.get(r, "original_smiles").py_str().trim().is_empty())
            .collect();
        if !q.has("smiles") {
            let n = q.len();
            q.set("smiles", vec![Cell::Str(String::new()); n]);
        }
        let (oc, sc, qc) = (q.col("original_smiles").unwrap(), q.col("smiles").unwrap(), q.col("query"));
        for (r, m) in mask.into_iter().enumerate() {
            if m {
                let orig = q.rows[r][oc].clone();
                if let Some(qc) = qc {
                    q.rows[r][qc] = orig.clone();
                }
                q.rows[r][sc] = orig;
            }
        }
    }
    let names: Vec<String> = (0..q.len()).map(|r| q.get(r, "name").py_str().trim().to_string()).collect();
    let mut ids: HashMap<&str, i64> = HashMap::new();
    for (i, n) in names.iter().enumerate() {
        ids.insert(n, i as i64 + 1); // the last row of a name wins, as the dict did
    }
    let id_col: Vec<Cell> = names.iter().map(|n| Cell::Int(ids[n.as_str()])).collect();
    q.set("id", id_col);
    q.write_tsv(&dir.join("structuremasst_input.tsv"))?;
    // matches per NCBI taxon, one pair of columns per molecule
    let mut molecules: Vec<(String, BTreeMap<String, (f64, i64, Vec<(f64, i64)>)>)> = Vec::new();
    for t in results.values() {
        let Some(qn) = t.col("query_name") else { continue };
        if t.is_empty() {
            continue;
        }
        let uniq: BTreeSet<String> = t.rows.iter().filter(|r| !r[qn].is_null()).map(|r| json_cell(&r[qn]).py_str().trim().to_string()).collect();
        if uniq.len() != 1 {
            continue;
        }
        molecules.push((uniq.into_iter().next().unwrap(), summarize(t)));
    }
    let out_path = dir.join("lifemasst_input_summary.tsv");
    let range_path = dir.join("lifemasst_strictness.json");
    if molecules.is_empty() {
        let _ = std::fs::remove_file(&out_path);
        let _ = std::fs::remove_file(&range_path);
        return Ok(false);
    }
    match strictness_range(results) {
        Some(r) => std::fs::write(&range_path, serde_json::to_vec(&r)?)?,
        None => {
            let _ = std::fs::remove_file(&range_path);
        }
    }
    let all_ids: BTreeSet<&String> = molecules.iter().flat_map(|(_, m)| m.keys()).collect();
    let mut cols = vec!["NCBI_ID".to_string()];
    for (name, _) in &molecules {
        cols.push(format!("masstCosine_{name}"));
        cols.push(format!("masstCounts_{name}"));
    }
    // read by the merge for the tree page's sliders, not part of its table
    for (name, _) in &molecules {
        cols.push(format!("masstFrontier_{name}"));
    }
    let mut f = Frame::new(cols);
    for id in all_ids {
        let mut row = vec![id.parse::<i64>().map(Cell::Int).unwrap_or(Cell::Str(id.clone()))];
        for (_, m) in &molecules {
            match m.get(id) {
                Some((c, n, _)) => {
                    row.push(Cell::Float(*c));
                    row.push(Cell::Int(*n));
                }
                None => {
                    row.push(Cell::Na);
                    row.push(Cell::Na);
                }
            }
        }
        for (_, m) in &molecules {
            row.push(m.get(id).map(|(_, _, f)| Cell::Str(merge::frontier_text(f))).unwrap_or(Cell::Na));
        }
        f.rows.push(row);
    }
    f.write_tsv(&out_path)?;
    Ok(true)
}

// ---------------------------------------------------------------------------
// The local Wikidata copy
// ---------------------------------------------------------------------------

pub struct Wikidata {
    pub fetched_at: String,
    ids: Vec<i32>,
    inchikeys: Vec<Option<String>>,
    smiles: Vec<Option<String>>,
    fps: Vec<u8>,
    parsed: Vec<bool>,
    by_block: HashMap<String, Vec<usize>>,
    by_id: HashMap<i32, usize>,
    /// compound -> (taxon, reference) statements, in the file's order
    occurrences: HashMap<i32, Vec<(Option<i32>, Option<i32>)>>,
    taxa: HashMap<i32, (Option<String>, Option<i32>, Option<i32>)>,
    dois: HashMap<i32, Option<String>>,
}

const FP_BYTES: usize = 128;

fn read_parquet(path: &Path) -> Result<Vec<Vec<parquet::record::Field>>> {
    use parquet::file::reader::{FileReader, SerializedFileReader};
    let file = std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let reader = SerializedFileReader::new(file)?;
    let mut rows = Vec::new();
    for row in reader.get_row_iter(None)? {
        rows.push(row?.into_columns().into_iter().map(|(_, f)| f).collect());
    }
    Ok(rows)
}

fn f_i32(f: &parquet::record::Field) -> Option<i32> {
    use parquet::record::Field;
    match f {
        Field::Int(i) => Some(*i),
        Field::Long(l) => Some(*l as i32),
        Field::Short(s) => Some(*s as i32),
        _ => None,
    }
}

fn f_str(f: &parquet::record::Field) -> Option<String> {
    use parquet::record::Field;
    match f {
        Field::Str(s) => Some(s.clone()),
        _ => None,
    }
}

impl Wikidata {
    pub fn load(folder: &Path) -> Result<Wikidata> {
        use parquet::record::Field;
        let info: Value = serde_json::from_str(&std::fs::read_to_string(folder.join("info.json")).context("the local Wikidata copy is missing")?)?;
        let mut w = Wikidata {
            fetched_at: info["fetched_at"].as_str().unwrap_or("an unknown date").to_string(),
            ids: Vec::new(),
            inchikeys: Vec::new(),
            smiles: Vec::new(),
            fps: Vec::new(),
            parsed: Vec::new(),
            by_block: HashMap::new(),
            by_id: HashMap::new(),
            occurrences: HashMap::new(),
            taxa: HashMap::new(),
            dois: HashMap::new(),
        };
        for r in read_parquet(&folder.join("compounds.parquet"))? {
            let i = w.ids.len();
            let id = f_i32(&r[0]).unwrap_or(-1);
            let ik = f_str(&r[1]);
            if let Some(k) = &ik {
                if let Some((block, _)) = k.split_once('-') {
                    w.by_block.entry(block.to_string()).or_default().push(i);
                }
            }
            w.ids.push(id);
            w.by_id.insert(id, i);
            w.inchikeys.push(ik);
            w.smiles.push(f_str(&r[2]));
            let mut fp = match &r[3] {
                Field::Bytes(b) => b.data().to_vec(),
                _ => Vec::new(),
            };
            fp.resize(FP_BYTES, 0);
            w.fps.extend(fp);
            w.parsed.push(matches!(r[4], Field::Bool(true)));
        }
        for r in read_parquet(&folder.join("occurrences.parquet"))? {
            if let Some(c) = f_i32(&r[0]) {
                w.occurrences.entry(c).or_default().push((f_i32(&r[1]), f_i32(&r[2])));
            }
        }
        for r in read_parquet(&folder.join("taxa.parquet"))? {
            if let Some(t) = f_i32(&r[0]) {
                w.taxa.insert(t, (f_str(&r[1]), f_i32(&r[2]), f_i32(&r[3])));
            }
        }
        for r in read_parquet(&folder.join("references.parquet"))? {
            if let Some(id) = f_i32(&r[0]) {
                w.dois.insert(id, f_str(&r[1]));
            }
        }
        Ok(w)
    }

    /// Compounds with this InChIKey connectivity block.
    fn exact(&self, block: &str) -> Vec<i32> {
        self.by_block.get(block).map(|v| v.iter().map(|&i| self.ids[i]).collect()).unwrap_or_default()
    }

    /// Compounds whose pattern fingerprint holds every bit of the query's (the
    /// screen before RDKit's substructure match): (compound, SMILES).
    fn screen(&self, qfp: &[u8]) -> Vec<(i32, String)> {
        (0..self.ids.len())
            .filter(|&i| self.parsed[i] && self.fps[i * FP_BYTES..(i + 1) * FP_BYTES].iter().zip(qfp).all(|(a, b)| a & b == *b))
            .filter_map(|i| self.smiles[i].clone().map(|s| (self.ids[i], s)))
            .collect()
    }

    /// Every statement and reference of these compounds (`Copy.statements`).
    fn statements(&self, compounds: &BTreeSet<i32>) -> Vec<Vec<Cell>> {
        let q = |id: Option<i32>| id.map(|i| Cell::Str(format!("Q{i}"))).unwrap_or(Cell::Str(String::new()));
        let opt_s = |s: &Option<String>| s.clone().map(Cell::Str).unwrap_or(Cell::Na);
        let opt_i = |i: Option<i32>| i.map(|i| Cell::Int(i as i64)).unwrap_or(Cell::Na);
        let mut rows = Vec::new();
        for &c in compounds {
            let Some(occ) = self.occurrences.get(&c) else { continue };
            let ci = self.by_id.get(&c);
            for &(taxon, reference) in occ {
                let t = taxon.and_then(|t| self.taxa.get(&t));
                rows.push(vec![
                    q(Some(c)),
                    ci.map(|&i| opt_s(&self.inchikeys[i])).unwrap_or(Cell::Na),
                    ci.map(|&i| opt_s(&self.smiles[i])).unwrap_or(Cell::Na),
                    q(taxon),
                    t.map(|t| opt_s(&t.0)).unwrap_or(Cell::Na),
                    t.map(|t| opt_i(t.1)).unwrap_or(Cell::Na),
                    t.map(|t| opt_i(t.2)).unwrap_or(Cell::Na),
                    q(reference),
                    reference.and_then(|r| self.dois.get(&r)).map(opt_s).unwrap_or(Cell::Na),
                ]);
            }
        }
        rows
    }
}

/// `sanitize_column_name`: the molecule's name in wd_<name>, as setup_files writes
/// it in masstCosine_<name>: tabs and line breaks become spaces, the ends are
/// trimmed, and spaces stay. The tree page and the plant maps find a molecule's
/// Wikidata column by the name of its MASST columns.
fn column_name(name: &str) -> String {
    static BREAKS: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"[\t\r\n]+").unwrap());
    BREAKS.replace_all(name, " ").trim().to_string()
}

const DETAILS: [&str; 9] = ["compound", "inchikey", "smiles", "taxon", "taxon_name", "ncbi", "ott", "reference", "doi"];

/// The Wikidata step (wikidata_local.py search): wikidata_summary.tsv (which NCBI
/// taxa report each molecule) and wikidata_matches.tsv (every statement).
async fn wikidata_step(app: &crate::AppState, ctx: &crate::jobs::JobCtx, wd: &Wikidata, molecules: &Frame, dir: &Path) -> Result<()> {
    ctx.log(format!("[wikidata] local Wikidata copy from {}", wd.fetched_at));
    if !molecules.has("id") || !molecules.has("name") {
        bail!("the molecule table needs 'id' and 'name' columns");
    }
    // the molecules by id, in order of appearance
    let mut groups: IndexMap<String, Vec<usize>> = IndexMap::new();
    for r in 0..molecules.len() {
        groups.entry(molecules.get(r, "id").py_str()).or_default().push(r);
    }
    let text = |r: usize, c: &str| -> String {
        match molecules.get(r, c) {
            Cell::Na => String::new(),
            v => v.py_str(),
        }
    };
    let mut frames: Vec<(String, Vec<i64>)> = Vec::new();
    let mut details: Vec<Vec<Cell>> = Vec::new();
    for rows in groups.values() {
        let name = text(rows[0], "name");
        let column = format!("wd_{}", column_name(&name));
        let mut compounds: BTreeSet<i32> = BTreeSet::new();
        for &r in rows {
            let (kind, query) = (text(r, "type"), text(r, "query").trim().to_string());
            if !(kind == "smiles" || kind == "smarts") || query.is_empty() {
                continue;
            }
            if kind == "smarts" || text(r, "searchtype") == "substructure" {
                ctx.log(format!("[wikidata] {name}: substructure search"));
                let fp: Value = app.worker.call("pattern_fp", json!({"query": query, "kind": kind})).await?;
                let Some(hex) = fp.as_str() else {
                    ctx.log(format!("[wikidata]   could not read the query {query:?}"));
                    continue;
                };
                let qfp: Vec<u8> = (0..hex.len() / 2).filter_map(|i| u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).ok()).collect();
                let candidates = wd.screen(&qfp);
                let smiles: Vec<&String> = candidates.iter().map(|c| &c.1).collect();
                let hits: Vec<usize> = app.worker.call_as("substructure_hits", json!({"query": query, "kind": kind, "smiles": smiles})).await?;
                ctx.log(format!("[wikidata]   {} candidates after the fingerprint screen, {} contain the query", candidates.len(), hits.len()));
                compounds.extend(hits.into_iter().filter_map(|i| candidates.get(i).map(|c| c.0)));
            } else {
                let blocks: Vec<String> = app.worker.call_as("inchikey_blocks", json!({"items": [query]})).await?;
                if let Some(b) = blocks.first().filter(|b| !b.is_empty()) {
                    compounds.extend(wd.exact(b));
                }
            }
        }
        let hits = wd.statements(&compounds);
        let mut ncbi: Vec<i64> = Vec::new();
        for h in &hits {
            if let Cell::Int(n) = h[5] {
                if !ncbi.contains(&n) {
                    ncbi.push(n);
                }
            }
        }
        let organisms: HashSet<String> = hits.iter().filter_map(|h| h[3].key().filter(|k| !k.is_empty())).collect();
        ctx.log(format!(
            "[wikidata] {name}: {} compound(s) in Wikidata, found in {} organism(s), {} with an NCBI taxon id",
            pyfmt_n(compounds.len()),
            pyfmt_n(organisms.len()),
            pyfmt_n(ncbi.len())
        ));
        details.extend(hits.into_iter().map(|mut h| {
            h.insert(0, Cell::Str(name.clone()));
            h
        }));
        frames.push((column, ncbi));
    }
    if frames.is_empty() {
        bail!("the molecule table has no molecules");
    }
    // one row per NCBI taxon; with several molecules, in taxon order (an outer merge)
    let mut cols = vec!["NCBI_ID".to_string()];
    cols.extend(frames.iter().map(|f| f.0.clone()));
    let mut summary = Frame::new(cols);
    let ids: Vec<i64> = if frames.len() == 1 {
        frames[0].1.clone()
    } else {
        frames.iter().flat_map(|f| f.1.iter().copied()).collect::<BTreeSet<_>>().into_iter().collect()
    };
    let sets: Vec<HashSet<i64>> = frames.iter().map(|f| f.1.iter().copied().collect()).collect();
    for id in ids {
        let mut row = vec![Cell::Int(id)];
        row.extend(sets.iter().map(|s| if s.contains(&id) { Cell::Int(1) } else { Cell::Na }));
        summary.rows.push(row);
    }
    summary.write_tsv(&dir.join("wikidata_summary.tsv"))?;
    // every matched statement, by molecule, organism, compound and reference
    let mut d = Frame::new(std::iter::once("molecule".to_string()).chain(DETAILS.iter().map(|s| s.to_string())).collect());
    let key = |c: &Cell| -> (bool, String) { (c.is_na(), c.py_str()) };
    details.sort_by(|a, b| key(&a[0]).cmp(&key(&b[0])).then_with(|| key(&a[5]).cmp(&key(&b[5]))).then_with(|| key(&a[1]).cmp(&key(&b[1]))).then_with(|| key(&a[8]).cmp(&key(&b[8]))));
    d.rows = details;
    d.write_tsv(&dir.join("wikidata_matches.tsv"))?;
    Ok(())
}

fn pyfmt_n(n: usize) -> String {
    crate::pyfmt::thousands(n as i64)
}

// ---------------------------------------------------------------------------
// Shared reference data and the run
// ---------------------------------------------------------------------------

/// LifeMASST's reference tables, read once per data folder and shared.
pub struct LifeData {
    pub lineage: Frame,
    pub redu: Frame,
    trees: Mutex<HashMap<String, Arc<Frame>>>,
    /// the local Wikidata copy, read on first use and again after a refresh
    wikidata: tokio::sync::Mutex<Option<Arc<Wikidata>>>,
    data_dir: PathBuf,
}

impl LifeData {
    pub fn load(data_dir: &Path) -> Result<LifeData> {
        Ok(LifeData {
            lineage: Frame::read_tsv(&data_dir.join("wd_lineage.tsv"), None)?,
            redu: Frame::read_tsv(&data_dir.join("redu_organisms.tsv"), None)?,
            trees: Mutex::new(HashMap::new()),
            wikidata: tokio::sync::Mutex::new(None),
            data_dir: data_dir.to_path_buf(),
        })
    }

    fn tree_features(&self, tree: &str) -> Result<Arc<Frame>> {
        if let Some(f) = self.trees.lock().unwrap().get(tree) {
            return Ok(f.clone());
        }
        let f = Arc::new(Frame::read_tsv(&self.data_dir.join(format!("{tree}.tsv")), None)?);
        self.trees.lock().unwrap().insert(tree.to_string(), f.clone());
        Ok(f)
    }

    async fn wikidata(&self) -> Result<Arc<Wikidata>> {
        let mut held = self.wikidata.lock().await;
        if let Some(w) = held.as_ref() {
            return Ok(w.clone());
        }
        let folder = self.data_dir.join("wikidata");
        let started = std::time::Instant::now();
        let w = Arc::new(tokio::task::spawn_blocking(move || Wikidata::load(&folder)).await??);
        tracing::info!("Wikidata copy loaded: {} compounds in {:.1}s", w.ids.len(), started.elapsed().as_secs_f64());
        *held = Some(w.clone());
        Ok(w)
    }

    /// Forget the copy in memory: the next run reads the refreshed one.
    pub async fn forget_wikidata(&self) {
        *self.wikidata.lock().await = None;
    }
}

/// The taxa a ReDU lineage value names: a sample of several organisms ("A||B")
/// names each of them; missing values name none.
pub fn taxa_of(v: &str) -> impl Iterator<Item = &str> {
    let mut seen: Vec<&str> = Vec::new();
    v.split("||").map(str::trim).filter(move |t| {
        let fresh = !t.is_empty() && !BAD_IDS.contains(&t.to_lowercase().as_str()) && !seen.contains(t);
        if fresh {
            seen.push(t);
        }
        fresh
    })
}

/// How much of each organism ReDU holds and how much of it each molecule was found
/// in, at the level a tree's tips are matched at (NCBISpecies, NCBIFamily): files
/// per taxon, and per molecule the distinct files matched per taxon. Both come
/// from ReDU's lineage columns, so the second never exceeds the first (a file of
/// several organisms counts for each, on both sides).
pub struct Sampling {
    pub level: String,
    pub files: HashMap<String, i64>,
    pub matched: HashMap<String, HashMap<String, i64>>,
}

impl Sampling {
    /// `files`: ReDU's files per taxon at `level`; `results`: the matches per molecule.
    pub fn new(level: &str, mut files: HashMap<String, i64>, results: &IndexMap<String, Table>) -> Sampling {
        let mut matched: HashMap<String, HashMap<String, i64>> = HashMap::new();
        for (name, t) in results {
            let (Some(c), file_col) = (t.col(level), t.col("mri").or_else(|| t.col("USI"))) else { continue };
            let mut per: HashMap<String, HashSet<String>> = HashMap::new();
            for (i, r) in t.rows.iter().enumerate() {
                let Value::String(v) = &r[c] else { continue };
                // a file once, whichever of its spectra matched
                let file = file_col.map(|fc| crate::table::value_to_string(&r[fc])).unwrap_or_else(|| format!("\u{0}{i}"));
                for taxon in taxa_of(v) {
                    per.entry(taxon.to_string()).or_default().insert(file.clone());
                }
            }
            let counts: HashMap<String, i64> = per.into_iter().map(|(k, v)| (k, v.len() as i64)).collect();
            // ReDU as the server holds it may be older than the matches: at least as many files as matched
            for (taxon, n) in &counts {
                let e = files.entry(taxon.clone()).or_default();
                *e = (*e).max(*n);
            }
            matched.insert(name.clone(), counts);
        }
        Sampling { level: level.to_string(), files, matched }
    }
}

/// The day the local Wikidata copy was fetched (2026-12-02), from its info.json.
pub fn wikidata_date(data_dir: &Path) -> Option<String> {
    let info: Value = serde_json::from_str(&std::fs::read_to_string(data_dir.join("wikidata").join("info.json")).ok()?).ok()?;
    info["fetched_at"].as_str().map(|s| s.chars().take(10).collect())
}

/// What the tree's legend says about how current its data is: the Wikidata copy
/// and ReDU's counts of samples per organism (made when LifeMASST was set up).
pub fn data_note(data_dir: &Path) -> String {
    let mut parts = Vec::new();
    if let Some(d) = wikidata_date(data_dir) {
        parts.push(format!("Wikidata as of {d}"));
    }
    if let Ok(t) = std::fs::metadata(data_dir.join("redu_organisms.tsv")).and_then(|m| m.modified()) {
        parts.push(format!("ReDU sample counts as of {}", crate::iso_date(t)));
    }
    parts.join(" \u{b7} ")
}

/// Whether a Wikidata copy fetched on `fetched` (2026-12-02…) is older than `days` on `today`.
pub fn refresh_due(fetched: &str, today: &str, days: i64) -> bool {
    match (crate::days_from_iso(fetched), crate::days_from_iso(today)) {
        (Some(a), Some(b)) => days > 0 && b - a >= days,
        _ => false,
    }
}

/// Keeps the local Wikidata copy current: every 12 hours it looks at the copy's
/// date, and one older than WIKIDATA_REFRESH_DAYS (30; 0 turns this off) is
/// fetched again (external/LifeMASST/code/wikidata_local.py fetch, a few minutes;
/// the old copy serves until the new one is complete). Runs after that read the
/// new copy.
pub fn keep_wikidata_current(app: Arc<crate::AppState>) {
    let days: i64 = std::env::var("WIKIDATA_REFRESH_DAYS").ok().and_then(|v| v.trim().parse().ok()).unwrap_or(30);
    if days <= 0 {
        return;
    }
    tokio::spawn(async move {
        let data_dir = app.cfg.root.join("external/LifeMASST/data");
        let mut wait = std::time::Duration::from_secs(10 * 60);
        loop {
            tokio::time::sleep(wait).await;
            wait = std::time::Duration::from_secs(12 * 3600);
            // only a copy setup made (a server without LifeMASST data leaves it alone)
            let Some(fetched) = wikidata_date(&data_dir) else { continue };
            if !refresh_due(&fetched, &crate::iso_date(std::time::SystemTime::now()), days) {
                continue;
            }
            tracing::info!("refreshing the local Wikidata copy (from {fetched}, older than {days} days)");
            let started = std::time::Instant::now();
            let status = tokio::process::Command::new(&app.cfg.python)
                .current_dir(&app.cfg.root)
                .arg("-u")
                .arg("external/LifeMASST/code/wikidata_local.py")
                .arg("fetch")
                .arg("--data-dir")
                .arg(&data_dir)
                .stdout(std::process::Stdio::null())
                .stderr(std::process::Stdio::null())
                .status()
                .await;
            match status {
                Ok(s) if s.success() => {
                    if let Ok(data) = app.life_data().await {
                        data.forget_wikidata().await;
                    }
                    tracing::info!("Wikidata copy refreshed in {:.0}s: {}", started.elapsed().as_secs_f64(), wikidata_date(&data_dir).unwrap_or_default());
                }
                Ok(s) => tracing::warn!("refreshing the Wikidata copy failed (exit {}); the old copy stays, trying again in 12 hours", s.code().unwrap_or(-1)),
                Err(e) => tracing::warn!("refreshing the Wikidata copy could not start: {e}"),
            }
        }
    });
}

/// Removes what an earlier run produced, so a run never shows another run's results.
fn clean_outputs(dir: &Path) {
    const NAMES: [&str; 6] = ["wikidata_summary.tsv", "wikidata_matches.tsv", "merged_metadata.tsv", "tree_heatmap.html", "empress_results.zip", "nf_override.config"];
    if let Ok(entries) = std::fs::read_dir(dir) {
        for e in entries.flatten() {
            let name = e.file_name().to_string_lossy().to_string();
            let old = NAMES.contains(&name.as_str())
                || name.ends_with(".report")
                || (name.contains("_map") && name.ends_with(".html"))
                || name.starts_with("sparql_");
            if old && e.path().is_file() {
                let _ = std::fs::remove_file(e.path());
            }
        }
    }
}

/// The Wikidata and merge steps of a run, in `dir` (the molecules in
/// structuremasst_input_unique.tsv, the matches in lifemasst_input_summary.tsv).
pub async fn wikidata_and_merge(
    app: &crate::AppState,
    ctx: &crate::jobs::JobCtx,
    data: &LifeData,
    dir: &Path,
    tree: &str,
    tax_id: &str,
    prefix: &str,
    level: &str,
) -> Result<()> {
    clean_outputs(dir);
    let t0 = std::time::Instant::now();
    ctx.progress("Running LifeMASST: Wikidata organisms of the molecules…");
    ctx.log("\n== Wikidata organisms of the molecules");
    let molecules = Frame::read_tsv_text(&dir.join("structuremasst_input_unique.tsv"))?;
    let wd = data.wikidata().await?;
    wikidata_step(app, ctx, &wd, &molecules, dir).await?;
    ctx.log(format!("== Wikidata organisms of the molecules: done in {:.1}s", t0.elapsed().as_secs_f64()));

    let t1 = std::time::Instant::now();
    ctx.progress("Running LifeMASST: Merging Wikidata, MASST and ReDU onto the tree…");
    ctx.log("\n== Merging Wikidata, MASST and ReDU onto the tree");
    let masst = Frame::read_tsv(&dir.join("lifemasst_input_summary.tsv"), None)?;
    let wdsum = Frame::read_tsv(&dir.join("wikidata_summary.tsv"), None)?;
    let tf = data.tree_features(tree)?;
    let (lineage, redu) = (&data.lineage, &data.redu);
    let (merged, kingdoms, frontiers) = {
        let (masst, wdsum, tf, tax_id, prefix, level) = (masst, wdsum, tf.clone(), tax_id.to_string(), prefix.to_string(), level.to_string());
        let (lineage, redu) = (lineage.clone(), redu.clone());
        tokio::task::spawn_blocking(move || merge::merge(&redu, &masst, &wdsum, &lineage, &tf, &tax_id, &prefix, &level)).await??
    };
    merged.write_tsv(&dir.join("merged_metadata.tsv"))?;
    // for the tree page's strictness sliders: the range of the matches and, per
    // tree taxon and molecule, what decides each level it is painted at
    let strict_path = dir.join("tree_strictness.json");
    let _ = std::fs::remove_file(&strict_path);
    if let Ok(raw) = std::fs::read(dir.join("lifemasst_strictness.json")) {
        if let Ok(serde_json::Value::Object(mut range)) = serde_json::from_slice::<serde_json::Value>(&raw) {
            if !frontiers.is_empty() {
                range.insert("nodes".into(), serde_json::to_value(&frontiers)?);
                std::fs::write(&strict_path, serde_json::to_vec(&range)?)?;
            }
        }
    }
    let report = if kingdoms <= 1 { "NCBIOrder.report" } else { "NCBIKingdom.report" };
    std::fs::write(dir.join(report), format!("Number of unique kingdoms: {kingdoms}\n"))?;
    ctx.log(format!("merged {} taxa ({} kingdoms)", merged.len(), kingdoms));
    ctx.log(format!("== Merging Wikidata, MASST and ReDU onto the tree: done in {:.1}s", t1.elapsed().as_secs_f64()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn t(cols: &[&str], rows: Vec<Vec<Value>>) -> Table {
        Table { columns: cols.iter().map(|s| s.to_string()).collect(), rows }
    }

    #[test]
    fn matches_without_a_score_are_kept_by_every_slider_setting() {
        // spectrum matches: each taxon's frontier of (score, peaks)
        let spectra = t(&["NCBITaxonomy", "USI", "Cosine", "Matching Peaks"], vec![
            vec![json!("9606|Homo sapiens"), json!("f1:scan:1"), json!(0.9), json!(6)],
            vec![json!("9606|Homo sapiens"), json!("f2:scan:4"), json!(0.8), json!(9)],
        ]);
        let s = summarize(&spectra);
        assert_eq!(s["9606"], (0.9, 2, vec![(0.9, 6), (0.8, 9)]));
        // a MassQL query's matches: present, with no frontier for the sliders to cut
        let massql = t(&["NCBITaxonomy", "USI", "MassQL Match", "Matched Fragments"], vec![
            vec![json!("10090|Mus musculus"), json!("f3:scan:2"), json!("MS2PROD 184.0733"), json!(1)],
        ]);
        let s = summarize(&massql);
        assert_eq!(s["10090"], (0.0, 1, vec![]));
        assert!(strictness_range(&IndexMap::from([("q".to_string(), massql)])).is_none(), "no score, no sliders");
    }

    #[test]
    fn a_molecule_s_wikidata_column_carries_the_name_of_its_masst_columns() {
        // the tree page and the plant maps pair masstCosine_<name> with wd_<name>,
        // also for a name with spaces ("Cholic acid_1" lost its Wikidata column)
        let dir = std::env::temp_dir().join(format!("sm_lifemasst_names_{}", std::process::id()));
        let queries = t(&["query", "name", "type", "searchtype"], vec![vec![json!("C"), json!(" Cholic acid_1 "), json!("smiles"), json!("exact")]]);
        let matches = t(&["query_name", "NCBITaxonomy", "USI", "Cosine", "Matching Peaks"], vec![
            vec![json!("Cholic acid_1"), json!("9606|Homo sapiens"), json!("f1:scan:1"), json!(0.9), json!(6)],
        ]);
        assert!(setup_files(&dir, &queries, &IndexMap::from([("Cholic acid_1".to_string(), matches)])).unwrap());
        let summary = Frame::read_tsv(&dir.join("lifemasst_input_summary.tsv"), None).unwrap();
        let molecules = Frame::read_tsv_text(&dir.join("structuremasst_input.tsv")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let wd = format!("wd_{}", column_name(&molecules.get(0, "name").py_str()));
        assert_eq!(wd, "wd_Cholic acid_1");
        assert!(summary.has(&wd.replacen("wd_", "masstCosine_", 1)), "{:?}", summary.columns);
        assert_eq!(column_name("cholic\tacid\r\n"), "cholic acid");
    }

    #[test]
    fn a_sample_of_several_organisms_counts_for_each() {
        assert_eq!(taxa_of("Bacillaceae||Hypocreaceae").collect::<Vec<_>>(), ["Bacillaceae", "Hypocreaceae"]);
        assert_eq!(taxa_of("missing value||Bacillaceae||Bacillaceae").collect::<Vec<_>>(), ["Bacillaceae"]);
        assert_eq!(taxa_of("missing value").count(), 0);
    }

    #[test]
    fn matched_files_never_exceed_the_files_there_are() {
        // ReDU: 10 files of Bacillaceae, 3 of Hypocreaceae
        let files = HashMap::from([("Bacillaceae".to_string(), 10), ("Hypocreaceae".to_string(), 3)]);
        let rows = vec![
            // two spectra of one file: one file
            vec![json!("f1"), json!("Bacillaceae")],
            vec![json!("f1"), json!("Bacillaceae")],
            // a co-culture: a file of both
            vec![json!("f2"), json!("Hypocreaceae||Bacillaceae")],
            // a family ReDU (as this server holds it) does not have yet
            vec![json!("f3"), json!("Streptomycetaceae")],
        ];
        let results = IndexMap::from([("caffeine".to_string(), t(&["mri", "NCBIFamily"], rows))]);
        let s = Sampling::new("NCBIFamily", files, &results);
        let m = &s.matched["caffeine"];
        assert_eq!((m["Bacillaceae"], m["Hypocreaceae"], m["Streptomycetaceae"]), (2, 1, 1));
        assert_eq!((s.files["Bacillaceae"], s.files["Hypocreaceae"], s.files["Streptomycetaceae"]), (10, 3, 1));
    }

    #[test]
    fn the_wikidata_copy_is_fetched_again_when_old() {
        assert!(!refresh_due("2026-12-02T10:01:11+00:00", "2026-12-05", 30));
        assert!(refresh_due("2026-11-01T10:01:11+00:00", "2026-12-01", 30));
        assert!(!refresh_due("2026-11-01", "2026-12-01", 0), "0 turns it off");
        assert!(!refresh_due("an unknown date", "2026-12-01", 30));
        assert_eq!(crate::days_from_iso("1970-01-01"), Some(0));
        assert_eq!(crate::days_from_iso("2024-03-01").unwrap() - crate::days_from_iso("2024-02-28").unwrap(), 2);
        let day = std::time::UNIX_EPOCH + std::time::Duration::from_secs(crate::days_from_iso("2026-12-05").unwrap() as u64 * 86_400 + 3600);
        assert_eq!(crate::iso_date(day), "2026-12-05");
    }
}
