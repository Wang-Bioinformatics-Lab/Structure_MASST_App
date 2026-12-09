//! The library spectra of a structure or a class, read from the FASSTrecords
//! database through an index kept in memory (port of the exact and class-label
//! parts of `get_library_table`, bin/run_masstRecords_queries.py).
//!
//! The database has no index on the InChIKey block or the ClassyFire classes,
//! so a query by them reads the whole library table (2.7 million rows) for every
//! search. The index here maps both to the table's row ids; it is built from one
//! pass over the table, kept in `STRUCTUREMASST_CACHE_DIR` like the ReDU copy,
//! and shared by every search, which then reads only the blocks of its own rows.

use anyhow::{bail, Context, Result};
use duckdb::types::ValueRef;
use serde_json::{json, Value};
use std::collections::{HashMap, HashSet};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::Arc;

use crate::db::Db;
use crate::pyfmt;
use crate::table::Table;

const MAGIC: &[u8; 8] = b"SMLIBX04";
const CLASS_COLS: [&str; 4] = ["classyfire_superclass", "classyfire_class", "classyfire_subclass", "classyfire_direct_parent"];
/// Columns the searches leave out: the fingerprints, and the clustering's own
/// cluster id (`representative_spectrum_int` names the searched spectrum).
const EXCLUDED: [&str; 5] = ["fp_pattern", "fp_morgan", "fp_morgan_popcnt", "fp_popcnt", "cluster_medoid"];

pub struct LibIndex {
    /// the library table's columns without the fingerprints, in table order
    pub columns: Vec<String>,
    by_block: HashMap<Box<str>, Vec<u32>>,
    by_class: HashMap<Box<str>, Vec<u32>>,
    /// class labels of the class search, most molecules first
    pub class_labels: Vec<String>,
    /// for each class label: the molecules (InChIKey first blocks) a class search
    /// finds - at any of the four levels, with spectra the search keeps (ANALYZER)
    pub class_counts: Vec<u64>,
    /// the representatives FASSTrecords has not searched, sorted (None when the
    /// release does not say): see `representatives_not_searched`
    not_searched: Option<Vec<u32>>,
}

/// Whether a spectrum's library (GNPS_library_membership) is one made by chemical
/// synthesis, which a search can leave out ("Exclude synthesis libraries"): those
/// naming SYNTHESIS, the multiplexed synthesis library's partitions
/// (MULTIPLEX-SYNTHESIS-LIBRARY-ALL-… and -FILTERED-…) and GNPS-SYNTHESIS-CARNITINES.
pub fn synthesis_library(membership: &str) -> bool {
    membership.to_ascii_uppercase().contains("SYNTHESIS")
}

/// Whether a row of a library table is a spectrum of a synthesis library.
fn synthesis_row(t: &Table) -> impl Fn(&[Value]) -> bool + '_ {
    let c = t.col("GNPS_library_membership");
    move |r| c.is_some_and(|c| r[c].as_str().is_some_and(synthesis_library))
}

/// A library table split into the spectra of other libraries and those of
/// synthesis libraries, both with the table's columns.
pub fn split_synthesis(t: Table) -> (Table, Table) {
    let is_synthesis = synthesis_row(&t);
    let (synthesis, other): (Vec<_>, Vec<_>) = t.rows.iter().cloned().partition(|r| is_synthesis(r));
    (Table { columns: t.columns.clone(), rows: other }, Table { columns: t.columns.clone(), rows: synthesis })
}

/// How many spectra of a library table are from synthesis libraries.
pub fn synthesis_spectra(t: &Table) -> usize {
    let is_synthesis = synthesis_row(t);
    t.rows.iter().filter(|r| is_synthesis(r)).count()
}

/// Is a spectrum from this mass analyzer one the searches keep (ANALYZER)?
fn analyzer_kept(analyzer: Option<&str>) -> bool {
    analyzer.is_none_or(|a| !["quadrupole", "ion trap", "qqq"].contains(&a.to_lowercase().as_str()))
}

/// A database value as the app types it: whole numbers, reals, text.
fn raw(v: ValueRef<'_>) -> Raw {
    match v {
        ValueRef::Null => Raw::Null,
        // as pandas prints a boolean column (the RDKit searches' tables)
        ValueRef::Boolean(b) => Raw::Text(if b { "True" } else { "False" }.into()),
        ValueRef::TinyInt(x) => Raw::Int(x.into()),
        ValueRef::SmallInt(x) => Raw::Int(x.into()),
        ValueRef::Int(x) => Raw::Int(x.into()),
        ValueRef::BigInt(x) => Raw::Int(x),
        ValueRef::HugeInt(x) => Raw::Int(x as i64),
        ValueRef::UTinyInt(x) => Raw::Int(x.into()),
        ValueRef::USmallInt(x) => Raw::Int(x.into()),
        ValueRef::UInt(x) => Raw::Int(x.into()),
        ValueRef::UBigInt(x) => Raw::Int(x as i64),
        ValueRef::Float(f) => Raw::Real(f.into()),
        ValueRef::Double(f) => Raw::Real(f),
        ValueRef::Decimal(d) => d.to_string().parse().map(Raw::Real).unwrap_or(Raw::Null),
        ValueRef::Text(t) | ValueRef::Blob(t) => Raw::Text(String::from_utf8_lossy(t).into_owned()),
        other => Raw::Text(format!("{other:?}")),
    }
}

fn text(v: ValueRef<'_>) -> Option<String> {
    match raw(v) {
        Raw::Text(t) => Some(t),
        Raw::Int(i) => Some(i.to_string()),
        Raw::Real(f) => Some(pyfmt::repr(f)),
        Raw::Null => None,
    }
}

impl LibIndex {
    fn build(conn: &duckdb::Connection, columns: Vec<String>) -> Result<LibIndex> {
        let mut by_block: HashMap<Box<str>, Vec<u32>> = HashMap::new();
        let mut by_class: HashMap<Box<str>, Vec<u32>> = HashMap::new();
        // the molecules of each class (as numbers standing for their InChIKey block)
        let mut block_ids: HashMap<Box<str>, u32> = HashMap::new();
        let mut members: HashMap<Box<str>, HashSet<u32>> = HashMap::new();
        let mut st = conn.prepare(&format!(
            "SELECT rowid, InChIKey_smiles_firstBlock, {}, msMassAnalyzer FROM library_table",
            CLASS_COLS.join(", ")
        ))?;
        let mut rows = st.query([])?;
        let mut n = 0usize;
        while let Some(r) = rows.next()? {
            let rowid = u32::try_from(r.get::<_, i64>(0)?).context("row id beyond 32 bits")?;
            let block = text(r.get_ref(1)?);
            if let Some(b) = &block {
                by_block.entry(b.as_str().into()).or_default().push(rowid);
            }
            let kept = analyzer_kept(text(r.get_ref(2 + CLASS_COLS.len())?).as_deref());
            let molecule = match (&block, kept) {
                (Some(b), true) => {
                    let next = block_ids.len() as u32;
                    Some(*block_ids.entry(b.as_str().into()).or_insert(next))
                }
                _ => None,
            };
            let mut seen: Vec<String> = Vec::new();
            for i in 0..CLASS_COLS.len() {
                if let Some(label) = text(r.get_ref(2 + i)?) {
                    if !seen.contains(&label) {
                        by_class.entry(label.as_str().into()).or_default().push(rowid);
                        if let Some(m) = molecule {
                            members.entry(label.as_str().into()).or_default().insert(m);
                        }
                        seen.push(label);
                    }
                }
            }
            n += 1;
            if n % 500_000 == 0 {
                tracing::info!("library rows indexed: {n}");
            }
        }
        drop(rows);
        // the class list (computed once per database version), most molecules
        // first by the number shown; ties in the order its query gives them
        let mut classes: Vec<(String, u64)> = crate::records::class_labels(conn)?
            .into_iter()
            .map(|l| {
                let n = members.get(l.as_str()).map_or(0, |m| m.len() as u64);
                (l, n)
            })
            .collect();
        classes.sort_by(|a, b| b.1.cmp(&a.1));
        let (class_labels, class_counts) = classes.into_iter().unzip();
        let not_searched = representatives_not_searched(conn, &columns)?;
        if let Some(v) = &not_searched {
            tracing::info!("library: {} representatives FASSTrecords has not searched", v.len());
        }
        Ok(LibIndex { columns, by_block, by_class, class_labels, class_counts, not_searched })
    }

    /// Has FASSTrecords searched this representative (a library spectrum's
    /// `representative_spectrum_int`)? None when the release does not say.
    pub fn searched(&self, representative: i64) -> Option<bool> {
        let v = self.not_searched.as_ref()?;
        let id = u32::try_from(representative).ok()?;
        Some(v.binary_search(&id).is_err())
    }

    fn write(&self, path: &Path, key: &str) -> Result<()> {
        let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
        {
            let mut w = BufWriter::new(zstd::Encoder::new(std::fs::File::create(&tmp)?, 3)?.auto_finish());
            w.write_all(MAGIC)?;
            put_str(&mut w, key)?;
            put_u64(&mut w, self.columns.len() as u64)?;
            for c in &self.columns {
                put_str(&mut w, c)?;
            }
            for map in [&self.by_block, &self.by_class] {
                put_u64(&mut w, map.len() as u64)?;
                for (k, ids) in map {
                    put_str(&mut w, k)?;
                    put_u64(&mut w, ids.len() as u64)?;
                    for id in ids {
                        w.write_all(&id.to_le_bytes())?;
                    }
                }
            }
            put_u64(&mut w, self.class_labels.len() as u64)?;
            for l in &self.class_labels {
                put_str(&mut w, l)?;
            }
            for c in &self.class_counts {
                put_u64(&mut w, *c)?;
            }
            match &self.not_searched {
                None => put_u64(&mut w, u64::MAX)?,
                Some(ids) => {
                    put_u64(&mut w, ids.len() as u64)?;
                    for id in ids {
                        w.write_all(&id.to_le_bytes())?;
                    }
                }
            }
            w.flush()?;
        }
        std::fs::rename(&tmp, path)?;
        Ok(())
    }

    fn read(path: &Path, key: &str) -> Result<LibIndex> {
        let mut r = BufReader::with_capacity(1 << 20, zstd::Decoder::new(std::fs::File::open(path)?)?);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != MAGIC || get_str(&mut r)? != key {
            bail!("not this database's index");
        }
        let columns = (0..get_u64(&mut r)?).map(|_| get_str(&mut r)).collect::<Result<Vec<_>>>()?;
        let mut maps = Vec::new();
        for _ in 0..2 {
            let n = get_u64(&mut r)? as usize;
            let mut m: HashMap<Box<str>, Vec<u32>> = HashMap::with_capacity(n);
            for _ in 0..n {
                let k = get_str(&mut r)?;
                let len = get_u64(&mut r)? as usize;
                let mut buf = vec![0u8; len * 4];
                r.read_exact(&mut buf)?;
                m.insert(k.into(), buf.chunks_exact(4).map(|b| u32::from_le_bytes(b.try_into().unwrap())).collect());
            }
            maps.push(m);
        }
        let class_labels = (0..get_u64(&mut r)?).map(|_| get_str(&mut r)).collect::<Result<Vec<_>>>()?;
        let class_counts = (0..class_labels.len()).map(|_| get_u64(&mut r)).collect::<Result<Vec<_>>>()?;
        let not_searched = match get_u64(&mut r)? {
            u64::MAX => None,
            n => {
                let mut buf = vec![0u8; n as usize * 4];
                r.read_exact(&mut buf)?;
                Some(buf.chunks_exact(4).map(|b| u32::from_le_bytes(b.try_into().unwrap())).collect())
            }
        };
        let by_class = maps.pop().unwrap();
        let by_block = maps.pop().unwrap();
        Ok(LibIndex { columns, by_block, by_class, class_labels, class_counts, not_searched })
    }

    /// The index for this database: from the copy on disk when it is current.
    pub fn load(conn: &duckdb::Connection, db_path: &Path, cache: &Path) -> Result<LibIndex> {
        let columns: Vec<String> = Db::columns_of(conn, "library_table")?.into_iter().filter(|c| !EXCLUDED.contains(&c.as_str())).collect();
        let meta = std::fs::metadata(db_path)?;
        let mtime = meta.modified().ok().and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map(|d| d.as_nanos()).unwrap_or(0);
        let abs = std::fs::canonicalize(db_path).unwrap_or_else(|_| db_path.to_path_buf());
        let key = format!("{}|{}|{}|{}", abs.display(), meta.len(), mtime, columns.join(","));
        let file = cache.join(format!("library_{}.bin", &sha1_smol::Sha1::from(&key).digest().to_string()[..16]));
        if file.is_file() {
            match LibIndex::read(&file, &key) {
                Ok(ix) => {
                    tracing::info!("library index from {}", file.display());
                    return Ok(ix);
                }
                Err(e) => tracing::warn!("library index {} unreadable ({e:#}); rebuilding it", file.display()),
            }
        }
        let t = std::time::Instant::now();
        tracing::info!("indexing the library table (once; later starts use a copy)…");
        let ix = LibIndex::build(conn, columns)?;
        tracing::info!("library table indexed in {:.1}s", t.elapsed().as_secs_f64());
        match std::fs::create_dir_all(cache).map_err(anyhow::Error::from).and_then(|_| ix.write(&file, &key)) {
            Ok(()) => {
                if let Ok(dir) = std::fs::read_dir(cache) {
                    for e in dir.flatten() {
                        let name = e.file_name().to_string_lossy().to_string();
                        if name.starts_with("library_") && name.ends_with(".bin") && e.path() != file {
                            let _ = std::fs::remove_file(e.path());
                        }
                    }
                }
            }
            Err(e) => tracing::warn!("could not save the library index ({e:#})"),
        }
        Ok(ix)
    }
}

#[cfg(test)]
impl LibIndex {
    /// An index that knows only which representatives were not searched.
    pub fn with_not_searched(ids: Option<Vec<u32>>) -> LibIndex {
        LibIndex {
            columns: Vec::new(),
            by_block: HashMap::new(),
            by_class: HashMap::new(),
            class_labels: Vec::new(),
            class_counts: Vec::new(),
            not_searched: ids,
        }
    }
}

/// The representatives FASSTrecords has not searched, sorted. A library spectrum
/// has matches only through its representative (`representative_spectrum_int`),
/// so these spectra have none because they were not searched, not because
/// nothing matched (release 1.1: 631,428 representatives of MassQL-Derived
/// spectra, whose searches were postponed). From `representative_searched` when
/// the release has that column (1.2 on), else from the search log as the build
/// decides it (a finished search: a `fasst_search_log` row without
/// `retrieve_error`); None when the release has neither.
fn representatives_not_searched(conn: &duckdb::Connection, columns: &[String]) -> Result<Option<Vec<u32>>> {
    let sql = if columns.iter().any(|c| c == "representative_searched") {
        "SELECT DISTINCT representative_spectrum_int FROM library_table \
         WHERE representative_searched IS NOT TRUE AND representative_spectrum_int IS NOT NULL ORDER BY 1"
    } else if Db::columns_of(conn, "fasst_search_log")?.iter().any(|c| c == "retrieve_error") {
        "SELECT DISTINCT representative_spectrum_int FROM library_table \
         WHERE representative_spectrum_int NOT IN (SELECT spectrum_id_int FROM fasst_search_log \
                                                   WHERE retrieve_error IS NULL AND spectrum_id_int IS NOT NULL) ORDER BY 1"
    } else {
        return Ok(None);
    };
    let mut st = conn.prepare(sql)?;
    let ids = st
        .query_map([], |r| r.get::<_, i64>(0))?
        .map(|id| Ok(u32::try_from(id?).context("representative id beyond 32 bits")?))
        .collect::<Result<Vec<u32>>>()?;
    Ok(Some(ids))
}

fn put_u64(w: &mut impl Write, x: u64) -> std::io::Result<()> {
    w.write_all(&x.to_le_bytes())
}

fn put_str(w: &mut impl Write, s: &str) -> std::io::Result<()> {
    put_u64(w, s.len() as u64)?;
    w.write_all(s.as_bytes())
}

fn get_u64(r: &mut impl Read) -> Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn get_str(r: &mut impl Read) -> Result<String> {
    let mut b = vec![0u8; get_u64(r)? as usize];
    r.read_exact(&mut b)?;
    Ok(String::from_utf8(b)?)
}

/// A database value as pandas typed it before `astype(str)`.
#[derive(Clone)]
enum Raw {
    Null,
    Int(i64),
    Real(f64),
    Text(String),
}

/// The rows as `pd.read_sql_query(...).astype(str)` printed them: a column of
/// whole numbers stays whole, with a missing value it turns float ("5.0",
/// "nan"), text columns print missing values as "None".
fn as_pandas_strings(columns: &[String], rows: Vec<Vec<Raw>>) -> Table {
    let mut t = Table::new(columns.to_vec());
    let ncol = columns.len();
    #[derive(PartialEq)]
    enum Kind {
        Int,
        Float,
        Object,
    }
    let kinds: Vec<Kind> = (0..ncol)
        .map(|c| {
            let (mut ints, mut reals, mut nulls, mut texts) = (0, 0, 0, 0);
            for r in &rows {
                match r[c] {
                    Raw::Null => nulls += 1,
                    Raw::Int(_) => ints += 1,
                    Raw::Real(_) => reals += 1,
                    Raw::Text(_) => texts += 1,
                }
            }
            if texts > 0 || (ints + reals == 0 && nulls > 0) {
                Kind::Object
            } else if reals > 0 || nulls > 0 {
                Kind::Float
            } else {
                Kind::Int
            }
        })
        .collect();
    for r in rows {
        t.rows.push(
            r.into_iter()
                .enumerate()
                .map(|(c, v)| {
                    Value::String(match (&kinds[c], v) {
                        (Kind::Float, Raw::Null) => "nan".into(),
                        (_, Raw::Null) => "None".into(),
                        (Kind::Float, Raw::Int(i)) => pyfmt::repr(i as f64),
                        (_, Raw::Int(i)) => i.to_string(),
                        (_, Raw::Real(f)) => pyfmt::repr(f),
                        (_, Raw::Text(s)) => s,
                    })
                })
                .collect(),
        );
    }
    t
}

/// Row ids in queries of at most `IDS_PER_QUERY` close-together ids: DuckDB
/// reads only the blocks between a query's first and last id (its `BETWEEN`), and
/// a query costs about as much as reading 200,000 rows more.
const IDS_PER_QUERY: usize = 900;
const SPLIT_AT_GAP: u32 = 200_000;

fn id_groups(rowids: &[u32]) -> Vec<Vec<u32>> {
    let mut sorted = rowids.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    let mut groups: Vec<Vec<u32>> = Vec::new();
    for id in sorted {
        match groups.last_mut() {
            Some(g) if g.len() < IDS_PER_QUERY && id - g[g.len() - 1] <= SPLIT_AT_GAP => g.push(id),
            _ => groups.push(vec![id]),
        }
    }
    groups
}

/// These rows of the library table (all but the excluded columns), in row order.
fn fetch(conn: &duckdb::Connection, columns: &[String], rowids: &[u32], filter: &str, params: &[&dyn duckdb::ToSql]) -> Result<Vec<Vec<Raw>>> {
    let cols = columns.iter().map(|c| format!("\"{}\"", c.replace('"', "\"\""))).collect::<Vec<_>>().join(", ");
    let mut out = Vec::new();
    for ids in id_groups(rowids) {
        let list = ids.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
        let (lo, hi) = (ids[0], ids[ids.len() - 1]);
        let sql = format!("SELECT {cols} FROM library_table WHERE rowid BETWEEN {lo} AND {hi} AND rowid IN ({list}) {filter} ORDER BY rowid");
        let mut st = conn.prepare(&sql)?;
        let mut rows = st.query(params)?;
        while let Some(r) = rows.next()? {
            out.push((0..columns.len()).map(|i| r.get_ref(i).map(raw).unwrap_or(Raw::Null)).collect());
        }
    }
    Ok(out)
}

/// Not from a low-resolution analyzer. Lower-cased: the GNPS2 library writes
/// "Ion Trap" and "QQQ" where the current library has "ion trap" and "quadrupole".
const ANALYZER: &str = "AND (lower(msMassAnalyzer) NOT IN ('quadrupole', 'ion trap', 'qqq') OR msMassAnalyzer IS NULL)";

/// The table the app keeps: InChIKey block and spectrum id under their app
/// names, spectrum_id_int as a number.
fn finish(mut t: Table) -> Table {
    for c in t.columns.iter_mut() {
        if c == "InChIKey_smiles_firstBlock" {
            *c = "inchikey_first_block".into();
        } else if c == "spectrum_id" {
            *c = "query_spectrum_id".into();
        }
    }
    if let Some(c) = t.col("spectrum_id_int") {
        let nums: Vec<Option<f64>> = t.rows.iter().map(|r| r[c].as_str().and_then(|s| s.parse::<f64>().ok())).collect();
        let whole = nums.iter().all(|n| n.map(|x| x.fract() == 0.0).unwrap_or(false));
        for (r, n) in t.rows.iter_mut().zip(nums) {
            r[c] = match n {
                Some(x) if whole => json!(x as i64),
                Some(x) => crate::pyfmt::json_f64(x),
                None => Value::Null,
            };
        }
    }
    t
}

/// Library spectra of a structure: one of these InChIKey blocks, exact mass
/// within 0.02, at most 20 ppm off either way (release 1.1 keeps the sign of the
/// error), not from a quadrupole or ion trap.
pub async fn exact(db: &Arc<Db>, ix: &Arc<LibIndex>, blocks: &[String], exact_mass: f64) -> Result<Table> {
    let rowids: Vec<u32> = blocks.iter().filter_map(|b| ix.by_block.get(b.as_str())).flatten().copied().collect();
    if rowids.is_empty() {
        return Ok(Table::default());
    }
    let pmz = pyfmt::round(exact_mass, 4);
    let ix = ix.clone();
    let rows = db
        .run(move |conn| {
            fetch(conn, &ix.columns, &rowids, &format!("AND ABS(ExactMass - ?1) <= 0.02 AND ABS(ppmBetweenExpAndThMass) <= 20 {ANALYZER}"), &[&pmz]).map(|r| (r, ix))
        })
        .await?;
    let (rows, ix) = rows;
    Ok(finish(as_pandas_strings(&ix.columns, rows)))
}

/// Library spectra of a ClassyFire class (at any of its four levels).
pub async fn class(db: &Arc<Db>, ix: &Arc<LibIndex>, label: &str) -> Result<Table> {
    let rowids = ix.by_class.get(label).cloned().unwrap_or_default();
    if rowids.is_empty() {
        return Ok(Table::default());
    }
    let ix2 = ix.clone();
    let rows = db.run(move |conn| fetch(conn, &ix2.columns, &rowids, ANALYZER, &[])).await?;
    Ok(finish(as_pandas_strings(&ix.columns, rows)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn synthesis_libraries_are_the_ones_naming_synthesis() {
        for lib in ["MULTIPLEX-SYNTHESIS-LIBRARY-ALL-PARTITION-2", "MULTIPLEX-SYNTHESIS-LIBRARY-FILTERED-PARTITION-4", "GNPS-SYNTHESIS-CARNITINES"] {
            assert!(synthesis_library(lib), "{lib}");
        }
        for lib in ["GNPS-LIBRARY", "MSNLIB-POSITIVE", "GNPS-C24-BILE-ACIDS-MODIFICATIONS", "BMDMS-NP", ""] {
            assert!(!synthesis_library(lib), "{lib}");
        }
        let t = Table {
            columns: vec!["spectrum_id".into(), "GNPS_library_membership".into()],
            rows: vec![
                vec![json!("a"), json!("GNPS-LIBRARY")],
                vec![json!("b"), json!("MULTIPLEX-SYNTHESIS-LIBRARY-ALL-PARTITION-1")],
                vec![json!("c"), Value::Null],
                vec![json!("d"), json!("GNPS-SYNTHESIS-CARNITINES")],
            ],
        };
        assert_eq!(synthesis_spectra(&t), 2);
        let (other, synthesis) = split_synthesis(t.clone());
        assert_eq!(other.column_values("spectrum_id"), vec![json!("a"), json!("c")], "a spectrum without a library is not one");
        assert_eq!(synthesis.column_values("spectrum_id"), vec![json!("b"), json!("d")]);
        assert!(other.columns == t.columns && synthesis.columns == t.columns);
        let no_column = Table { columns: vec!["spectrum_id".into()], rows: vec![vec![json!("a")]] };
        assert_eq!(synthesis_spectra(&no_column), 0);
        assert_eq!(split_synthesis(no_column).0.len(), 1);
    }

    #[test]
    fn row_ids_are_queried_in_groups_of_close_ids() {
        assert_eq!(id_groups(&[500_000, 3, 1, 3, 200_001]), vec![vec![1, 3, 200_001], vec![500_000]]);
        let many: Vec<u32> = (0..1000).collect();
        assert_eq!(id_groups(&many).iter().map(Vec::len).collect::<Vec<_>>(), vec![900, 100]);
        assert!(id_groups(&[]).is_empty());
    }

    /// The exact search's filter on a small library: the InChIKey block's rows
    /// within 0.02 Da and 20 ppm either way, not from an ion trap.
    #[test]
    fn exact_search_keeps_errors_up_to_20_ppm_either_way() {
        let c = duckdb::Connection::open_in_memory().unwrap();
        c.execute_batch(
            "CREATE TABLE library_table (spectrum_id VARCHAR, InChIKey_smiles_firstBlock VARCHAR, ExactMass DOUBLE,
               ppmBetweenExpAndThMass DOUBLE, msMassAnalyzer VARCHAR, classyfire_superclass VARCHAR, classyfire_class VARCHAR,
               classyfire_subclass VARCHAR, classyfire_direct_parent VARCHAR, Charge DOUBLE, spectrum_id_int BIGINT,
               cluster_medoid BIGINT, fp_pattern BLOB);
             INSERT INTO library_table VALUES
               ('a', 'K', 194.08, 3.0, 'orbitrap', 'S', 'C', NULL, NULL, 1, 1, 9, NULL),
               ('b', 'K', 194.08, -19.5, 'orbitrap', 'S', 'C', NULL, NULL, 1, 2, 9, NULL),
               ('c', 'K', 194.08, -25.0, 'orbitrap', 'S', 'C', NULL, NULL, 1, 3, 9, NULL),
               ('d', 'K', 194.08, NULL, 'orbitrap', 'S', 'C', NULL, NULL, 1, 4, 9, NULL),
               ('e', 'K', 194.08, 1.0, 'Ion Trap', 'S', 'C', NULL, NULL, 1, 5, 9, NULL),
               ('f', 'X', 194.08, 1.0, NULL, 'S', 'C', NULL, NULL, 1, 6, 9, NULL);",
        )
        .unwrap();
        let columns: Vec<String> = Db::columns_of(&c, "library_table").unwrap().into_iter().filter(|c| !EXCLUDED.contains(&c.as_str())).collect();
        let ix = LibIndex::build(&c, columns).unwrap();
        assert!(!ix.columns.contains(&"cluster_medoid".to_string()));
        assert_eq!(ix.class_labels, vec!["C".to_string()]);
        let rowids: Vec<u32> = ix.by_block["K"].clone();
        let filter = format!("AND ABS(ExactMass - ?1) <= 0.02 AND ABS(ppmBetweenExpAndThMass) <= 20 {ANALYZER}");
        let rows = fetch(&c, &ix.columns, &rowids, &filter, &[&194.0805]).unwrap();
        let t = finish(as_pandas_strings(&ix.columns, rows));
        assert_eq!(t.column_values("query_spectrum_id"), vec![json!("a"), json!("b")]);
        assert_eq!(t.cell(0, "spectrum_id_int"), Some(&json!(1)));
        assert_eq!(t.cell(0, "Charge"), Some(&json!("1.0")));
    }

    #[test]
    fn values_print_as_pandas_typed_them() {
        let cols = vec!["a".to_string(), "b".into(), "c".into(), "d".into(), "e".into()];
        let rows = vec![
            vec![Raw::Int(1), Raw::Int(5), Raw::Real(17.0), Raw::Text("ESI".into()), Raw::Null],
            vec![Raw::Int(2), Raw::Null, Raw::Null, Raw::Null, Raw::Null],
        ];
        let t = as_pandas_strings(&cols, rows);
        assert_eq!(t.rows[0], vec![json!("1"), json!("5.0"), json!("17.0"), json!("ESI"), json!("None")]);
        assert_eq!(t.rows[1], vec![json!("2"), json!("nan"), json!("nan"), json!("None"), json!("None")]);
        // a boolean column as pandas prints it
        let t = as_pandas_strings(&cols[..1], vec![vec![raw(ValueRef::Boolean(true))], vec![raw(ValueRef::Boolean(false))], vec![Raw::Null]]);
        assert_eq!(t.column_values("a"), vec![json!("True"), json!("False"), json!("None")]);
    }

    /// Which representatives FASSTrecords has not searched: from the search log
    /// (a finished search has no retrieve_error), from `representative_searched`
    /// when the release has it, unknown when it has neither; kept in the copy.
    #[test]
    fn spectra_not_searched_come_from_the_release() {
        let c = duckdb::Connection::open_in_memory().unwrap();
        c.execute_batch(
            "CREATE TABLE library_table (spectrum_id_int BIGINT, representative_spectrum_int BIGINT, InChIKey_smiles_firstBlock VARCHAR,
               msMassAnalyzer VARCHAR, classyfire_superclass VARCHAR, classyfire_class VARCHAR, classyfire_subclass VARCHAR,
               classyfire_direct_parent VARCHAR);
             INSERT INTO library_table VALUES (1, 1, 'K', NULL, 'S', 'C', NULL, NULL), (2, 1, 'K', NULL, 'S', 'C', NULL, NULL),
               (3, 3, 'L', NULL, 'S', 'C', NULL, NULL), (4, 4, 'M', NULL, 'S', 'C', NULL, NULL);
             CREATE TABLE fasst_search_log (spectrum_id_int BIGINT, retrieve_error VARCHAR);
             INSERT INTO fasst_search_log VALUES (1, NULL), (3, 'timed out');",
        )
        .unwrap();
        let build = |c: &duckdb::Connection| {
            let columns: Vec<String> = Db::columns_of(c, "library_table").unwrap().into_iter().filter(|c| !EXCLUDED.contains(&c.as_str())).collect();
            LibIndex::build(c, columns).unwrap()
        };
        let ix = build(&c);
        assert_eq!(ix.not_searched, Some(vec![3, 4]), "an unfinished search is no search");
        assert_eq!((ix.searched(1), ix.searched(3), ix.searched(4)), (Some(true), Some(false), Some(false)));

        let dir = std::env::temp_dir().join(format!("smlib_searched_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        ix.write(&dir.join("ix.bin"), "k").unwrap();
        assert_eq!(LibIndex::read(&dir.join("ix.bin"), "k").unwrap().not_searched, Some(vec![3, 4]));

        c.execute_batch(
            "ALTER TABLE library_table ADD COLUMN representative_searched BOOLEAN;
             UPDATE library_table SET representative_searched = representative_spectrum_int <> 4;",
        )
        .unwrap();
        let ix = build(&c);
        assert_eq!(ix.not_searched, Some(vec![4]), "the release's column decides");
        assert_eq!(ix.searched(3), Some(true));

        c.execute_batch("ALTER TABLE library_table DROP COLUMN representative_searched; DROP TABLE fasst_search_log;").unwrap();
        let ix = build(&c);
        assert_eq!((ix.not_searched.as_ref(), ix.searched(4)), (None, None));
        ix.write(&dir.join("ix.bin"), "k").unwrap();
        assert_eq!(LibIndex::read(&dir.join("ix.bin"), "k").unwrap().not_searched, None);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
