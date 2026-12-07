//! The library spectra of a structure or a class, read from the FASSTrecords
//! database through an index kept in memory (port of the exact and class-label
//! parts of `get_library_table`, bin/run_masstRecords_queries.py).
//!
//! The database has no index on the InChIKey block or the ClassyFire classes,
//! so the former queries read the whole library table (1.5 million rows with
//! their fingerprints, several seconds) for every search. The index here maps
//! both to the table's row ids; it is built from one pass over the table, kept
//! in `STRUCTUREMASST_CACHE_DIR` like the ReDU copy, and shared by every search,
//! which then reads only its own rows.

use anyhow::{bail, Context, Result};
use rusqlite::types::ValueRef;
use serde_json::{json, Value};
use std::collections::{HashMap, HashSet};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::Arc;

use crate::db::Db;
use crate::pyfmt;
use crate::table::Table;

const MAGIC: &[u8; 8] = b"SMLIBX02";
const CLASS_COLS: [&str; 4] = ["classyfire_superclass", "classyfire_class", "classyfire_subclass", "classyfire_direct_parent"];
const EXCLUDED: [&str; 4] = ["fp_pattern", "fp_morgan", "fp_morgan_popcnt", "fp_popcnt"];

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
}

/// Is a spectrum from this mass analyzer one the searches keep (ANALYZER)?
fn analyzer_kept(analyzer: Option<&str>) -> bool {
    analyzer.is_none_or(|a| !["quadrupole", "ion trap", "qqq"].contains(&a.to_lowercase().as_str()))
}

fn text(v: ValueRef<'_>) -> Option<String> {
    match v {
        ValueRef::Text(t) => Some(String::from_utf8_lossy(t).into_owned()),
        ValueRef::Integer(i) => Some(i.to_string()),
        ValueRef::Real(f) => Some(pyfmt::repr(f)),
        _ => None,
    }
}

impl LibIndex {
    fn build(conn: &rusqlite::Connection, columns: Vec<String>) -> Result<LibIndex> {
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
        Ok(LibIndex { columns, by_block, by_class, class_labels, class_counts })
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
        let by_class = maps.pop().unwrap();
        let by_block = maps.pop().unwrap();
        Ok(LibIndex { columns, by_block, by_class, class_labels, class_counts })
    }

    /// The index for this database: from the copy on disk when it is current.
    pub fn load(conn: &rusqlite::Connection, db_path: &Path, cache: &Path) -> Result<LibIndex> {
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

/// These rows of the library table (all but the fingerprint columns), in row order.
fn fetch(conn: &rusqlite::Connection, columns: &[String], rowids: &[u32], filter: &str, params: &[&dyn rusqlite::ToSql]) -> Result<Vec<Vec<Raw>>> {
    let cols = columns.iter().map(|c| format!("\"{}\"", c.replace('"', "\"\""))).collect::<Vec<_>>().join(", ");
    let mut out = Vec::new();
    let mut sorted = rowids.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    for chunk in sorted.chunks(900) {
        let list = chunk.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
        let sql = format!("SELECT {cols} FROM library_table WHERE rowid IN ({list}) {filter} ORDER BY rowid");
        let mut st = conn.prepare(&sql)?;
        let mut rows = st.query(params)?;
        while let Some(r) = rows.next()? {
            out.push(
                (0..columns.len())
                    .map(|i| match r.get_ref(i) {
                        Ok(ValueRef::Integer(x)) => Raw::Int(x),
                        Ok(ValueRef::Real(f)) => Raw::Real(f),
                        Ok(ValueRef::Text(t)) => Raw::Text(String::from_utf8_lossy(t).into_owned()),
                        Ok(ValueRef::Blob(b)) => Raw::Text(String::from_utf8_lossy(b).into_owned()),
                        _ => Raw::Null,
                    })
                    .collect(),
            );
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
/// within 0.02, at most 20 ppm off, not from a quadrupole or ion trap.
pub async fn exact(db: &Arc<Db>, ix: &Arc<LibIndex>, blocks: &[String], exact_mass: f64) -> Result<Table> {
    let rowids: Vec<u32> = blocks.iter().filter_map(|b| ix.by_block.get(b.as_str())).flatten().copied().collect();
    if rowids.is_empty() {
        return Ok(Table::default());
    }
    let pmz = pyfmt::round(exact_mass, 4);
    let ix = ix.clone();
    let rows = db
        .run(move |conn| {
            fetch(conn, &ix.columns, &rowids, &format!("AND ABS(ExactMass - ?1) <= 0.02 AND ppmBetweenExpAndThMass <= 20 {ANALYZER}"), &[&pmz]).map(|r| (r, ix))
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
    fn values_print_as_pandas_typed_them() {
        let cols = vec!["a".to_string(), "b".into(), "c".into(), "d".into(), "e".into()];
        let rows = vec![
            vec![Raw::Int(1), Raw::Int(5), Raw::Real(17.0), Raw::Text("ESI".into()), Raw::Null],
            vec![Raw::Int(2), Raw::Null, Raw::Null, Raw::Null, Raw::Null],
        ];
        let t = as_pandas_strings(&cols, rows);
        assert_eq!(t.rows[0], vec![json!("1"), json!("5.0"), json!("17.0"), json!("ESI"), json!("None")]);
        assert_eq!(t.rows[1], vec![json!("2"), json!("nan"), json!("nan"), json!("None"), json!("None")]);
    }
}
