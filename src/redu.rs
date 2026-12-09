//! The ReDU sample metadata of the FASSTrecords database, held once in the
//! server's memory and shared by every search of every user.
//!
//! The release keeps ReDU's rows in two tables: `redu_table`, the rows linked to
//! a file FASST indexed (`mri_id_int`; by the same USI, or by the same acquisition
//! under another path, `redu_link`), and `redu_unlinked`, the rows of files FASST
//! has not indexed. Both are loaded: FASSTrecords mode finds rows by `mri_id_int`,
//! FASST mode, whose live index can hold files the release has not, by the file
//! USI. FASST indexed some acquisitions twice (`peak/x.mzML` and `raw/x.mzML`);
//! each copy links to the ReDU row of the file, so a USI can occur in several
//! rows. A sample is its first row (see `is_first`): searches and counts list it
//! once.
//!
//! The tables have about 1.5 million rows. Most columns repeat a few hundred values,
//! so each is kept as a dictionary of its distinct values plus a code per row (one
//! byte for most columns); the file USIs, which are nearly all distinct, keep their
//! folder part in a dictionary and only the file name per row.
//!
//! Loading it from the database takes a while (the whole table is read), so a
//! copy is kept in `STRUCTUREMASST_CACHE_DIR`, named after the database file's
//! size and modification time: every later start reads that in about a second,
//! and a new release (or a patch of the release in place) makes the next start
//! read the database again.

use anyhow::{bail, Context, Result};
use duckdb::arrow::array::{Array, Int64Array, StringArray};
use duckdb::arrow::compute::cast;
use duckdb::arrow::datatypes::DataType;
use serde_json::{json, Value};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use crate::table::Table;

/// ReDU columns StructureMASST never shows: the list the Python app used, the
/// ontology indexes ReDU added since, and how the row was linked to its file.
pub const EXCLUDED: [&str; 27] = [
    "filename",
    "TermsofPosition",
    "ComorbidityListDOIDIndex",
    "ENVOBroadScale",
    "ENVOLocalScale",
    "ENVOMediumScale",
    "qiita_sample_name",
    "UniqueSubjectID",
    "UBERONOntologyIndex",
    "DOIDOntologyIndex",
    "ENVOEnvironmentBiomeIndex",
    "ENVOEnvironmentMaterialIndex",
    "ENVOLocalScaleIndex",
    "ENVOBroadScaleIndex",
    "ENVOMediumScaleIndex",
    "classification",
    "MS2spectra_count",
    "InternalStandardsUsed",
    "HumanPopulationDensity",
    "HPOOntologyIndex",
    "ExposureIndex",
    "OrganismExposureAgentIndex",
    "CellLineIndex",
    "FoodOntologyIndex",
    "IsolationSourceUBERONOntologyIndex",
    "IsolationSourceENVOEnvironmentMaterialIndex",
    "redu_link",
];

const ID: &str = "mri_id_int";
const USI: &str = "USI";
const NULL_ID: i64 = i64::MIN;
const CACHE_MAGIC: &[u8; 8] = b"SMREDU02";

enum Codes {
    U8(Vec<u8>),
    U16(Vec<u16>),
    U32(Vec<u32>),
}

impl Codes {
    fn pack(codes: Vec<u32>, distinct: usize) -> Codes {
        if distinct <= 1 << 8 {
            Codes::U8(codes.into_iter().map(|c| c as u8).collect())
        } else if distinct <= 1 << 16 {
            Codes::U16(codes.into_iter().map(|c| c as u16).collect())
        } else {
            Codes::U32(codes)
        }
    }

    #[inline]
    fn get(&self, i: usize) -> usize {
        match self {
            Codes::U8(v) => v[i] as usize,
            Codes::U16(v) => v[i] as usize,
            Codes::U32(v) => v[i] as usize,
        }
    }

    fn bytes(&self) -> usize {
        match self {
            Codes::U8(v) => v.len(),
            Codes::U16(v) => v.len() * 2,
            Codes::U32(v) => v.len() * 4,
        }
    }
}

/// Repeated text: the distinct values and a code per row.
struct Dict {
    values: Vec<Box<str>>,
    codes: Codes,
}

/// Mostly distinct text (file USIs): the part up to the last '/' (dataset and
/// folders) from a dictionary, the file name per row.
struct Paths {
    heads: Vec<Box<str>>,
    head: Codes,
    tails: String,
    ends: Vec<u32>,
}

impl Paths {
    fn tail(&self, i: usize) -> &str {
        let start = if i == 0 { 0 } else { self.ends[i - 1] as usize };
        &self.tails[start..self.ends[i] as usize]
    }
}

enum Col {
    Text(Dict),
    Path(Paths),
    /// integers, NULL_ID for NULL (mri_id_int: NULL for files FASSTrecords did not index)
    Int(Vec<i64>),
}

pub struct Redu {
    /// the database's column names (USI under that name; results call it `mri`)
    pub columns: Vec<String>,
    cols: Vec<Col>,
    n: usize,
    usi_col: usize,
    id_col: usize,
    /// (mri_id_int, row), sorted
    by_id: Vec<(i64, u32)>,
    /// (hash of the USI, row), sorted
    by_usi: Vec<(u64, u32)>,
    /// dataset accession of the USI -> rows
    by_dataset: HashMap<Box<str>, Vec<u32>>,
    /// rows that repeat the USI of an earlier row -> that row (copies of one
    /// acquisition, see the module's notes)
    first_of: HashMap<u32, u32>,
    /// the file FASST indexed, for rows where that is not ReDU's USI (a copy
    /// under another path: `ccms_peak/x.mzML` for ReDU's `peak/x.mzXML`)
    indexed_as: HashMap<u32, Box<str>>,
    background: OnceLock<Vec<u32>>,
}

fn usi_hash(s: &str) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.hash(&mut h);
    h.finish()
}

/// The dataset accession of a file USI (`mzspec:<dataset>:<path>`).
pub fn usi_dataset(usi: &str) -> Option<&str> {
    let mut parts = usi.splitn(3, ':');
    parts.next()?;
    let ds = parts.next()?;
    parts.next()?;
    Some(ds)
}

impl Redu {
    pub fn len(&self) -> usize {
        self.n
    }

    pub fn col(&self, name: &str) -> Option<usize> {
        self.columns.iter().position(|c| c == name)
    }

    /// The text of a cell, as the Python app showed it.
    pub fn text(&self, row: u32, col: usize) -> Cow<'_, str> {
        let i = row as usize;
        match &self.cols[col] {
            Col::Text(d) => Cow::Borrowed(&d.values[d.codes.get(i)]),
            Col::Path(p) => {
                let head = &p.heads[p.head.get(i)];
                let tail = p.tail(i);
                let mut s = String::with_capacity(head.len() + tail.len());
                s.push_str(head);
                s.push_str(tail);
                Cow::Owned(s)
            }
            Col::Int(v) => Cow::Owned(if v[i] == NULL_ID { "nan".into() } else { v[i].to_string() }),
        }
    }

    /// A cell as a table value: text as a string, mri_id_int as a number (null when missing).
    pub fn value(&self, row: u32, col: usize) -> Value {
        match &self.cols[col] {
            Col::Int(v) => {
                let x = v[row as usize];
                if x == NULL_ID {
                    Value::Null
                } else {
                    json!(x)
                }
            }
            _ => Value::String(self.text(row, col).into_owned()),
        }
    }

    /// Files per taxon of a lineage column (NCBIFamily, NCBISpecies, …): a file of
    /// several organisms ("A||B") counts for each (see crate::lifemasst::taxa_of).
    /// The files are ReDU's samples FASSTrecords indexed, each once.
    pub fn files_per_taxon(&self, column: &str) -> HashMap<String, i64> {
        let mut out: HashMap<String, i64> = HashMap::new();
        let Some(c) = self.col(column) else { return out };
        if let Col::Text(d) = &self.cols[c] {
            // count the codes, then name them: a few hundred values for 1.5 million rows
            let mut per_code = vec![0i64; d.values.len()];
            for i in 0..self.n {
                if self.is_indexed_sample(i as u32) {
                    per_code[d.codes.get(i)] += 1;
                }
            }
            for (code, n) in per_code.into_iter().enumerate().filter(|(_, n)| *n > 0) {
                for t in crate::lifemasst::taxa_of(&d.values[code]) {
                    *out.entry(t.to_string()).or_default() += n;
                }
            }
        }
        out
    }

    pub fn usi(&self, row: u32) -> String {
        self.text(row, self.usi_col).into_owned()
    }

    pub fn id(&self, row: u32) -> Option<i64> {
        match &self.cols[self.id_col] {
            Col::Int(v) => Some(v[row as usize]).filter(|&x| x != NULL_ID),
            _ => None,
        }
    }

    /// Rows of an mri_id_int (one: the ReDU row of the file).
    pub fn rows_with_id(&self, id: i64) -> impl Iterator<Item = u32> + '_ {
        let start = self.by_id.partition_point(|&(k, _)| k < id);
        self.by_id[start..].iter().take_while(move |&&(k, _)| k == id).map(|&(_, r)| r)
    }

    /// Is this the first row of its file (USI)? Later rows are other copies of
    /// the same acquisition (or, rarely, a USI ReDU lists twice).
    pub fn is_first(&self, row: u32) -> bool {
        !self.first_of.contains_key(&row)
    }

    /// The first row of this row's file: the sample a row stands for.
    pub fn sample_of(&self, row: u32) -> u32 {
        self.first_of.get(&row).copied().unwrap_or(row)
    }

    /// A sample FASSTrecords indexed: the first row of its file, linked to a file.
    fn is_indexed_sample(&self, row: u32) -> bool {
        self.is_first(row) && self.id(row).is_some()
    }

    /// The file FASST indexed for this row: ReDU's USI, or the copy FASST
    /// indexed under another path. A scan number of a match is one of this file.
    pub fn indexed_file(&self, row: u32) -> Cow<'_, str> {
        match self.indexed_as.get(&row) {
            Some(f) => Cow::Borrowed(f),
            None => self.text(row, self.usi_col),
        }
    }

    /// The row of the file whose USI is exactly `usi` (one per file: the
    /// first, see `is_first`).
    pub fn rows_with_usi(&self, usi: &str) -> Vec<u32> {
        let h = usi_hash(usi);
        let start = self.by_usi.partition_point(|&(k, _)| k < h);
        self.by_usi[start..]
            .iter()
            .take_while(|&&(k, _)| k == h)
            .map(|&(_, r)| r)
            .filter(|&r| self.is_first(r) && self.text(r, self.usi_col) == usi)
            .collect()
    }

    pub fn has_usi(&self, usi: &str) -> bool {
        !self.rows_with_usi(usi).is_empty()
    }

    /// Rows whose USI names this dataset.
    pub fn rows_in_dataset(&self, dataset: &str) -> &[u32] {
        self.by_dataset.get(dataset).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// Environmental samples with coordinates and a material: GeoMASST's
    /// background layer (what `load_environmental_context` selected), of the
    /// samples FASSTrecords indexed, each once.
    pub fn background_rows(&self) -> &[u32] {
        self.background.get_or_init(|| {
            let (Some(st), Some(ll), Some(env)) = (self.col("SampleType"), self.col("LatitudeandLongitude"), self.col("ENVOEnvironmentMaterial")) else {
                return Vec::new();
            };
            (0..self.n as u32)
                .filter(|&r| {
                    self.is_indexed_sample(r)
                        && self.text(r, st) == "environmental"
                        && self.text(r, ll) != "missing value"
                        && self.text(r, env) != "missing value"
                })
                .collect()
        })
    }

    /// Whether `samples` takes the sample of this row (`Samples`): a test made once
    /// for many rows.
    pub fn sample_test(&self, samples: Samples) -> impl Fn(u32) -> bool + '_ {
        let place = match samples {
            Samples::All => None,
            Samples::Mappable => Some((self.col("LatitudeandLongitude"), self.col("ENVOEnvironmentMaterial"))),
        };
        move |row| match place {
            None => true,
            Some((Some(ll), Some(env))) => crate::geomasst::mappable(&self.text(row, ll), &self.text(row, env)),
            Some(_) => false,
        }
    }

    /// GeoMASST's background layer without the files that are among the matches:
    /// the columns its map reads, with the USI as `mri`.
    pub fn background_table(&self, hit_files: &HashSet<String>) -> Table {
        let wanted = [
            USI,
            "SampleType",
            "SampleTypeSub1",
            "ENVOEnvironmentMaterial",
            "LatitudeandLongitude",
            "SampleCollectionDateandTime",
            "DepthorAltitudeMeters",
            "ATTRIBUTE_DatasetAccession",
        ];
        let cols: Vec<usize> = wanted.iter().filter_map(|c| self.col(c)).collect();
        let mut t = Table::new(cols.iter().map(|&c| if c == self.usi_col { "mri".to_string() } else { self.columns[c].clone() }).collect());
        for &r in self.background_rows() {
            if hit_files.contains(self.text(r, self.usi_col).as_ref()) {
                continue;
            }
            t.rows.push(cols.iter().map(|&c| self.value(r, c)).collect());
        }
        t
    }

    /// Approximate memory held, for the log.
    pub fn memory_bytes(&self) -> usize {
        let mut b = 0;
        for c in &self.cols {
            b += match c {
                Col::Text(d) => d.codes.bytes() + d.values.iter().map(|v| v.len() + 16).sum::<usize>(),
                Col::Path(p) => p.head.bytes() + p.heads.iter().map(|v| v.len() + 16).sum::<usize>() + p.tails.len() + p.ends.len() * 4,
                Col::Int(v) => v.len() * 8,
            };
        }
        b + self.by_id.len() * 16
            + self.by_usi.len() * 16
            + self.n * 4
            + self.by_dataset.len() * 48
            + self.first_of.len() * 16
            + self.indexed_as.values().map(|v| v.len() + 24).sum::<usize>()
    }

    // -----------------------------------------------------------------------
    // Building
    // -----------------------------------------------------------------------

    fn from_cols(columns: Vec<String>, cols: Vec<Col>, n: usize, indexed_as: HashMap<u32, Box<str>>) -> Result<Redu> {
        let usi_col = columns.iter().position(|c| c == USI).context("redu_table has no USI column")?;
        let id_col = columns.iter().position(|c| c == ID).context("redu_table has no mri_id_int column")?;
        let mut redu = Redu {
            columns,
            cols,
            n,
            usi_col,
            id_col,
            by_id: Vec::new(),
            by_usi: Vec::new(),
            by_dataset: HashMap::new(),
            first_of: HashMap::new(),
            indexed_as,
            background: OnceLock::new(),
        };
        let mut by_id = Vec::new();
        let mut by_usi = Vec::with_capacity(n);
        let mut by_dataset: HashMap<Box<str>, Vec<u32>> = HashMap::new();
        for r in 0..n as u32 {
            if let Some(id) = redu.id(r) {
                by_id.push((id, r));
            }
            let usi = redu.text(r, usi_col);
            by_usi.push((usi_hash(&usi), r));
            if let Some(ds) = usi_dataset(&usi) {
                match by_dataset.get_mut(ds) {
                    Some(v) => v.push(r),
                    None => {
                        by_dataset.insert(ds.into(), vec![r]);
                    }
                }
            }
        }
        by_id.sort_unstable();
        by_usi.sort_unstable();
        for v in by_dataset.values_mut() {
            v.shrink_to_fit();
        }
        // rows repeating an earlier row's USI (rows of one hash are in row order)
        let mut first_of = HashMap::new();
        let mut i = 0;
        while i < by_usi.len() {
            let j = i + by_usi[i..].iter().take_while(|&&(h, _)| h == by_usi[i].0).count();
            if j - i > 1 {
                let mut firsts: Vec<(Cow<'_, str>, u32)> = Vec::new();
                for &(_, r) in &by_usi[i..j] {
                    let usi = redu.text(r, usi_col);
                    match firsts.iter().find(|(u, _)| *u == usi) {
                        Some(&(_, first)) => {
                            first_of.insert(r, first);
                        }
                        None => firsts.push((usi, r)),
                    }
                }
            }
            i = j;
        }
        redu.first_of = first_of;
        redu.by_id = by_id;
        redu.by_usi = by_usi;
        redu.by_dataset = by_dataset;
        Ok(redu)
    }

    /// Read the shown columns of ReDU's rows from the database: `redu_table`
    /// (the rows linked to a file FASST indexed), then `redu_unlinked`, and the
    /// files FASST indexed under another path than ReDU's USI.
    pub fn from_db(conn: &duckdb::Connection, columns: &[String]) -> Result<Redu> {
        let quote = |c: &str| format!("\"{}\"", c.replace('"', "\"\""));
        let unlinked_cols = crate::db::Db::columns_of(conn, "redu_unlinked")?;
        let linked_sql = format!("SELECT rowid AS _row, {} FROM redu_table", columns.iter().map(|c| quote(c)).collect::<Vec<_>>().join(", "));
        let unlinked_sql = format!(
            "SELECT NULL::BIGINT AS _row, {} FROM redu_unlinked",
            columns
                .iter()
                .map(|c| if c != ID && unlinked_cols.contains(c) { quote(c) } else { format!("NULL AS {}", quote(c)) })
                .collect::<Vec<_>>()
                .join(", ")
        );
        let mut b = Builder::new(columns);
        for sql in [&linked_sql, &unlinked_sql] {
            let mut st = conn.prepare(sql)?;
            for batch in st.query_arrow([])? {
                b.add(&batch)?;
            }
        }
        // the files FASST indexed under another path (rows of redu_table by rowid)
        let at: HashMap<i64, u32> = b.rowids.iter().enumerate().filter(|(_, &r)| r >= 0).map(|(i, &r)| (r, i as u32)).collect();
        let mut indexed_as: HashMap<u32, Box<str>> = HashMap::new();
        let mut st = conn.prepare("SELECT r.rowid, m.mri FROM redu_table r JOIN mri_table m ON m.mri_id_int = r.mri_id_int WHERE m.mri <> r.\"USI\"")?;
        let rows = st.query_map([], |r| Ok((r.get::<_, i64>(0)?, r.get::<_, String>(1)?)))?;
        for row in rows {
            let (rowid, file) = row?;
            if let Some(&i) = at.get(&rowid) {
                indexed_as.insert(i, file.into_boxed_str());
            }
        }
        let n = b.n;
        Redu::from_cols(columns.to_vec(), b.finish(), n, indexed_as)
    }

    // -----------------------------------------------------------------------
    // The copy on disk
    // -----------------------------------------------------------------------

    fn write_cache(&self, path: &Path, key: &str) -> Result<()> {
        let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
        {
            let file = std::fs::File::create(&tmp)?;
            let mut w = BufWriter::new(zstd::Encoder::new(file, 3)?.auto_finish());
            w.write_all(CACHE_MAGIC)?;
            put_str(&mut w, key)?;
            put_u64(&mut w, self.n as u64)?;
            put_u64(&mut w, self.columns.len() as u64)?;
            for (name, col) in self.columns.iter().zip(&self.cols) {
                put_str(&mut w, name)?;
                match col {
                    Col::Text(d) => {
                        w.write_all(&[0])?;
                        put_strs(&mut w, &d.values)?;
                        put_codes(&mut w, &d.codes)?;
                    }
                    Col::Path(p) => {
                        w.write_all(&[1])?;
                        put_strs(&mut w, &p.heads)?;
                        put_codes(&mut w, &p.head)?;
                        put_str(&mut w, &p.tails)?;
                        for e in &p.ends {
                            w.write_all(&e.to_le_bytes())?;
                        }
                    }
                    Col::Int(v) => {
                        w.write_all(&[2])?;
                        for x in v {
                            w.write_all(&x.to_le_bytes())?;
                        }
                    }
                }
            }
            let mut indexed: Vec<(&u32, &Box<str>)> = self.indexed_as.iter().collect();
            indexed.sort_unstable();
            put_u64(&mut w, indexed.len() as u64)?;
            for (row, file) in indexed {
                w.write_all(&row.to_le_bytes())?;
                put_str(&mut w, file)?;
            }
            w.flush()?;
        }
        std::fs::rename(&tmp, path)?;
        Ok(())
    }

    fn read_cache(path: &Path, key: &str) -> Result<Redu> {
        let file = std::fs::File::open(path)?;
        let mut r = BufReader::with_capacity(1 << 20, zstd::Decoder::new(file)?);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != CACHE_MAGIC {
            bail!("not a ReDU cache file");
        }
        if get_str(&mut r)? != key {
            bail!("cache of another database");
        }
        let n = get_u64(&mut r)? as usize;
        let ncols = get_u64(&mut r)? as usize;
        let mut columns = Vec::with_capacity(ncols);
        let mut cols = Vec::with_capacity(ncols);
        for _ in 0..ncols {
            columns.push(get_str(&mut r)?);
            let mut kind = [0u8; 1];
            r.read_exact(&mut kind)?;
            cols.push(match kind[0] {
                0 => {
                    let values = get_strs(&mut r)?;
                    let codes = get_codes(&mut r, n)?;
                    Col::Text(Dict { values, codes })
                }
                1 => {
                    let heads = get_strs(&mut r)?;
                    let head = get_codes(&mut r, n)?;
                    let tails = get_str(&mut r)?;
                    let mut buf = vec![0u8; n * 4];
                    r.read_exact(&mut buf)?;
                    let ends = buf.chunks_exact(4).map(|b| u32::from_le_bytes(b.try_into().unwrap())).collect();
                    Col::Path(Paths { heads, head, tails, ends })
                }
                2 => {
                    let mut buf = vec![0u8; n * 8];
                    r.read_exact(&mut buf)?;
                    Col::Int(buf.chunks_exact(8).map(|b| i64::from_le_bytes(b.try_into().unwrap())).collect())
                }
                k => bail!("unknown column kind {k}"),
            });
        }
        let mut indexed_as = HashMap::new();
        for _ in 0..get_u64(&mut r)? {
            let mut row = [0u8; 4];
            r.read_exact(&mut row)?;
            indexed_as.insert(u32::from_le_bytes(row), get_str(&mut r)?.into_boxed_str());
        }
        Redu::from_cols(columns, cols, n, indexed_as)
    }
}

/// Columns of the ReDU table as they are read (see `Redu::from_db`).
struct Builder {
    cols: Vec<B>,
    /// redu_table's rowid of each row (-1: a row of redu_unlinked)
    rowids: Vec<i64>,
    n: usize,
}

enum B {
    Text(HashMap<Box<str>, u32>, Vec<Box<str>>, Vec<u32>),
    Path(HashMap<Box<str>, u32>, Vec<Box<str>>, Vec<u32>, String, Vec<u32>),
    Int(Vec<i64>),
}

fn code(map: &mut HashMap<Box<str>, u32>, values: &mut Vec<Box<str>>, s: &str) -> u32 {
    if let Some(&c) = map.get(s) {
        return c;
    }
    let c = values.len() as u32;
    values.push(s.into());
    map.insert(s.into(), c);
    c
}

impl Builder {
    fn new(columns: &[String]) -> Builder {
        let cols = columns
            .iter()
            .map(|c| match c.as_str() {
                ID => B::Int(Vec::new()),
                USI => B::Path(HashMap::new(), Vec::new(), Vec::new(), String::new(), Vec::new()),
                _ => B::Text(HashMap::new(), Vec::new(), Vec::new()),
            })
            .collect();
        Builder { cols, rowids: Vec::new(), n: 0 }
    }

    /// The rows of a batch: `_row`, then the columns. Missing text is "None", as
    /// pandas' astype(str) printed it.
    fn add(&mut self, batch: &duckdb::arrow::record_batch::RecordBatch) -> Result<()> {
        let ints = |i: usize| -> Result<Int64Array> {
            let a = cast(batch.column(i), &DataType::Int64)?;
            Ok(a.as_any().downcast_ref::<Int64Array>().context("not an integer column")?.clone())
        };
        let rows = batch.num_rows();
        let rowid = ints(0)?;
        self.rowids.extend((0..rows).map(|r| if rowid.is_null(r) { -1 } else { rowid.value(r) }));
        for (i, b) in self.cols.iter_mut().enumerate() {
            match b {
                B::Int(vals) => {
                    let a = ints(i + 1)?;
                    vals.extend((0..rows).map(|r| if a.is_null(r) { NULL_ID } else { a.value(r) }));
                }
                B::Text(map, values, codes) => {
                    let a = cast(batch.column(i + 1), &DataType::Utf8)?;
                    let a = a.as_any().downcast_ref::<StringArray>().context("not a text column")?;
                    for r in 0..rows {
                        codes.push(code(map, values, if a.is_null(r) { "None" } else { a.value(r) }));
                    }
                }
                B::Path(map, heads, head, tails, ends) => {
                    let a = cast(batch.column(i + 1), &DataType::Utf8)?;
                    let a = a.as_any().downcast_ref::<StringArray>().context("not a text column")?;
                    for r in 0..rows {
                        let s = if a.is_null(r) { "None" } else { a.value(r) };
                        let cut = s.rfind('/').map(|p| p + 1).unwrap_or(0);
                        head.push(code(map, heads, &s[..cut]));
                        tails.push_str(&s[cut..]);
                        ends.push(u32::try_from(tails.len()).context("USI column too large")?);
                    }
                }
            }
        }
        let before = self.n;
        self.n += rows;
        if self.n / 200_000 > before / 200_000 {
            tracing::info!("ReDU rows read: {}", self.n);
        }
        Ok(())
    }

    fn finish(self) -> Vec<Col> {
        self.cols
            .into_iter()
            .map(|b| match b {
                B::Int(mut v) => {
                    v.shrink_to_fit();
                    Col::Int(v)
                }
                B::Text(_, values, codes) => {
                    let distinct = values.len();
                    Col::Text(Dict { values, codes: Codes::pack(codes, distinct) })
                }
                B::Path(_, heads, head, mut tails, ends) => {
                    tails.shrink_to_fit();
                    let distinct = heads.len();
                    Col::Path(Paths { heads, head: Codes::pack(head, distinct), tails, ends })
                }
            })
            .collect()
    }
}

fn put_u64(w: &mut impl Write, x: u64) -> std::io::Result<()> {
    w.write_all(&x.to_le_bytes())
}

fn put_str(w: &mut impl Write, s: &str) -> std::io::Result<()> {
    put_u64(w, s.len() as u64)?;
    w.write_all(s.as_bytes())
}

fn put_strs(w: &mut impl Write, v: &[Box<str>]) -> std::io::Result<()> {
    put_u64(w, v.len() as u64)?;
    for s in v {
        put_str(w, s)?;
    }
    Ok(())
}

fn put_codes(w: &mut impl Write, c: &Codes) -> std::io::Result<()> {
    match c {
        Codes::U8(v) => {
            w.write_all(&[1])?;
            w.write_all(v)
        }
        Codes::U16(v) => {
            w.write_all(&[2])?;
            v.iter().try_for_each(|x| w.write_all(&x.to_le_bytes()))
        }
        Codes::U32(v) => {
            w.write_all(&[4])?;
            v.iter().try_for_each(|x| w.write_all(&x.to_le_bytes()))
        }
    }
}

fn get_u64(r: &mut impl Read) -> Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn get_str(r: &mut impl Read) -> Result<String> {
    let len = get_u64(r)? as usize;
    let mut b = vec![0u8; len];
    r.read_exact(&mut b)?;
    Ok(String::from_utf8(b)?)
}

fn get_strs(r: &mut impl Read) -> Result<Vec<Box<str>>> {
    let len = get_u64(r)? as usize;
    (0..len).map(|_| get_str(r).map(String::into_boxed_str)).collect()
}

fn get_codes(r: &mut impl Read, n: usize) -> Result<Codes> {
    let mut w = [0u8; 1];
    r.read_exact(&mut w)?;
    let mut buf = vec![0u8; n * w[0] as usize];
    r.read_exact(&mut buf)?;
    Ok(match w[0] {
        1 => Codes::U8(buf),
        2 => Codes::U16(buf.chunks_exact(2).map(|b| u16::from_le_bytes([b[0], b[1]])).collect()),
        4 => Codes::U32(buf.chunks_exact(4).map(|b| u32::from_le_bytes(b.try_into().unwrap())).collect()),
        x => bail!("bad code width {x}"),
    })
}

/// The cache folder (`STRUCTUREMASST_CACHE_DIR`, else `cache/` in the app folder).
pub fn cache_dir(root: &Path) -> PathBuf {
    std::env::var("STRUCTUREMASST_CACHE_DIR").ok().filter(|s| !s.is_empty()).map(PathBuf::from).unwrap_or_else(|| root.join("cache"))
}

/// The ReDU table for this database: from the copy on disk when it is current,
/// else from the database (and then saved for the next start).
pub fn load(conn: &duckdb::Connection, db_path: &Path, cache: &Path) -> Result<Redu> {
    let columns: Vec<String> = crate::db::Db::columns_of(conn, "redu_table")?.into_iter().filter(|c| !EXCLUDED.contains(&c.as_str())).collect();
    let meta = std::fs::metadata(db_path)?;
    let mtime = meta.modified().ok().and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map(|d| d.as_nanos()).unwrap_or(0);
    let abs = std::fs::canonicalize(db_path).unwrap_or_else(|_| db_path.to_path_buf());
    let key = format!("{}|{}|{}|{}", abs.display(), meta.len(), mtime, columns.join(","));
    let file = cache.join(format!("redu_{}.bin", &sha1_smol::Sha1::from(&key).digest().to_string()[..16]));
    if file.is_file() {
        let t = std::time::Instant::now();
        match Redu::read_cache(&file, &key) {
            Ok(r) => {
                tracing::info!("ReDU table from {} ({} rows, {:.1}s)", file.display(), r.len(), t.elapsed().as_secs_f64());
                return Ok(r);
            }
            Err(e) => tracing::warn!("ReDU cache {} unreadable ({e:#}); reading the database", file.display()),
        }
    }
    let t = std::time::Instant::now();
    tracing::info!("reading the ReDU table from the database (once; later starts use a copy)…");
    let redu = Redu::from_db(conn, &columns)?;
    tracing::info!("ReDU table read: {} rows in {:.1}s", redu.len(), t.elapsed().as_secs_f64());
    let saved = std::fs::create_dir_all(cache).map_err(anyhow::Error::from).and_then(|_| redu.write_cache(&file, &key));
    match saved {
        Ok(()) => {
            if let Ok(dir) = std::fs::read_dir(cache) {
                for e in dir.flatten() {
                    let name = e.file_name().to_string_lossy().to_string();
                    if name.starts_with("redu_") && name.ends_with(".bin") && e.path() != file {
                        let _ = std::fs::remove_file(e.path()); // a copy of an earlier database
                    }
                }
            }
            tracing::info!("ReDU table saved to {}", file.display());
        }
        Err(e) => tracing::warn!("could not save the ReDU table ({e:#}); the database is read again at the next start"),
    }
    Ok(redu)
}

/// Which matched samples a search keeps.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Samples {
    /// every sample with ReDU metadata
    #[default]
    All,
    /// the samples GeoMASST's map can draw: coordinates and an environment
    /// material (`geomasst::mappable`), all a search from its page needs
    Mappable,
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// The ReDU tables of a release, made by `sql` in an in-memory database, as
    /// the server reads them (the columns it shows).
    pub fn redu_from(sql: &str) -> Redu {
        let c = duckdb::Connection::open_in_memory().unwrap();
        c.execute_batch(sql).unwrap();
        let cols: Vec<String> = crate::db::Db::columns_of(&c, "redu_table").unwrap().into_iter().filter(|c| !EXCLUDED.contains(&c.as_str())).collect();
        Redu::from_db(&c, &cols).unwrap()
    }

    /// Two files of dataset MSV1, one of them (x) indexed twice (a converted copy
    /// under ccms_peak/), and a file of a dataset FASST has not indexed.
    pub const SAMPLE: &str = "
        CREATE TABLE mri_table (mri VARCHAR, mri_id_int BIGINT, dataset_id_int BIGINT);
        INSERT INTO mri_table VALUES ('mzspec:MSV1:peak/a/x.mzXML', 7, 1), ('mzspec:MSV1:peak/a/y.mzXML', 3, 1),
          ('mzspec:MSV1:ccms_peak/a/x.mzML', 8, 1);
        CREATE TABLE redu_table (ATTRIBUTE_DatasetAccession VARCHAR, filename VARCHAR, SampleType VARCHAR,
          LatitudeandLongitude VARCHAR, ENVOEnvironmentMaterial VARCHAR, NCBISpecies VARCHAR, USI VARCHAR,
          mri_id_int BIGINT, redu_link VARCHAR);
        INSERT INTO redu_table VALUES
          ('MSV1', 'f', 'environmental', '48.2|16.4', 'river water', 'Homo sapiens', 'mzspec:MSV1:peak/a/x.mzXML', 7, 'exact'),
          ('MSV1', 'f', 'animal', 'missing value', 'missing value', 'Mus musculus', 'mzspec:MSV1:peak/a/y.mzXML', 3, 'exact'),
          ('MSV1', 'f', 'environmental', '48.2|16.4', 'river water', 'Homo sapiens', 'mzspec:MSV1:peak/a/x.mzXML', 8, 'same_acquisition');
        CREATE TABLE redu_unlinked (ATTRIBUTE_DatasetAccession VARCHAR, filename VARCHAR, SampleType VARCHAR,
          LatitudeandLongitude VARCHAR, ENVOEnvironmentMaterial VARCHAR, NCBISpecies VARCHAR, USI VARCHAR,
          unlinked_reason VARCHAR);
        INSERT INTO redu_unlinked VALUES
          ('MSV2', 'f', 'environmental', '1|2', 'soil', 'Homo sapiens', 'mzspec:MSV2:z.mzML', 'dataset_not_indexed');";

    #[test]
    fn rows_are_found_by_id_usi_and_dataset_and_survive_the_cache() {
        let r = redu_from(SAMPLE);
        assert!(!r.columns.iter().any(|c| c == "filename" || c == "redu_link" || c == "unlinked_reason"));
        let dir = std::env::temp_dir().join(format!("sm_redu_{}", crate::session::new_sid()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("redu_x.bin");
        r.write_cache(&f, "k").unwrap();
        assert!(Redu::read_cache(&f, "other").is_err());
        let back = Redu::read_cache(&f, "k").unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        for redu in [&r, &back] {
            assert_eq!(redu.len(), 4, "linked rows, then the unlinked one");
            assert_eq!(redu.rows_with_id(3).collect::<Vec<_>>(), vec![1]);
            assert_eq!(redu.rows_with_id(8).collect::<Vec<_>>(), vec![2]);
            assert_eq!(redu.rows_with_id(4).count(), 0);
            assert_eq!(redu.rows_with_usi("mzspec:MSV2:z.mzML"), vec![3]);
            assert_eq!(redu.rows_with_usi("mzspec:MSV1:peak/a/x.mzXML"), vec![0], "a file once, not once per copy");
            assert!(redu.rows_with_usi("mzspec:MSV2:q.mzML").is_empty());
            assert!(redu.is_first(0) && !redu.is_first(2) && redu.is_first(3));
            assert_eq!(redu.sample_of(2), 0);
            assert_eq!(redu.indexed_file(2), "mzspec:MSV1:ccms_peak/a/x.mzML");
            assert_eq!(redu.indexed_file(0), "mzspec:MSV1:peak/a/x.mzXML");
            assert_eq!(redu.indexed_file(3), "mzspec:MSV2:z.mzML");
            assert_eq!(redu.rows_in_dataset("MSV1"), &[0, 1, 2]);
            assert_eq!(redu.value(3, redu.col("mri_id_int").unwrap()), Value::Null);
            assert_eq!(redu.value(0, redu.col("mri_id_int").unwrap()), json!(7));
            assert_eq!(redu.usi(1), "mzspec:MSV1:peak/a/y.mzXML");
            assert_eq!(redu.background_rows(), &[0], "indexed samples, each once");
            assert!(redu.background_table(&HashSet::from(["mzspec:MSV1:peak/a/x.mzXML".to_string()])).is_empty());
            let bg = redu.background_table(&HashSet::new());
            assert_eq!(bg.len(), 1);
            assert_eq!(bg.cell(0, "mri"), Some(&json!("mzspec:MSV1:peak/a/x.mzXML")));
            let mappable = redu.sample_test(Samples::Mappable);
            assert_eq!((0..4).filter(|&r| mappable(r)).collect::<Vec<_>>(), vec![0, 2, 3], "y has no coordinates");
            assert!((0..4).all(redu.sample_test(Samples::All)));
            let species = redu.files_per_taxon("NCBISpecies");
            assert_eq!(species.get("Homo sapiens"), Some(&1));
            assert_eq!(species.get("Mus musculus"), Some(&1));
        }
    }
}
