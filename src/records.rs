//! FASSTrecords mode: the precomputed matches of library spectra in the public
//! raw data (`hits_by_spectrum`, about 4.2 billion rows in release 1.1),
//! annotated with ReDU.
//!
//! Port of `get_masst_and_redu_tables` (bin/run_masstRecords_queries.py), which
//! the Python worker ran before: the matches above the thresholds come from the
//! database, the best one per sample is picked here, and the sample's ReDU row
//! comes from the shared in-memory table (src/redu.rs). The result has the
//! columns the Python version produced, so everything downstream (tables,
//! DomainMASST, LifeMASST, GeoMASST) is unchanged.
//!
//! The release stores scores as whole percents (`cosine_pct`; FASST reports two
//! decimals, so nothing is lost). Hits only the entropy search reported have no
//! cosine and are not FASSTrecords matches here.
//!
//! FASST searched each library spectrum with a precursor tolerance of 0.02 Da
//! (`fasst_search_log`). A tolerance in ppm keeps the matches whose raw data
//! scan has a precursor m/z within that many ppm of the library spectrum that
//! stands for the cluster in the results, the one FASST mode searches: the
//! representative's own m/z can be a poorer reference (a suspect spectrum's m/z
//! has three decimals: Neoflavans' homopterocarpin matches lie 1.5 ppm from
//! homopterocarpin's and 4.6 ppm from their representative's). The scans'
//! precursor m/z are in `scan_table` (618 million rows, sorted by file): read for
//! the files the matches are in, or, when they are in very many files, for the
//! scans whose precursor m/z is near enough (`scans_near`).

use anyhow::{Context, Result};
use duckdb::arrow::array::{Array, Float64Array, Int64Array};
use duckdb::arrow::compute::cast;
use duckdb::arrow::datatypes::DataType;
use serde_json::{json, Value};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use crate::db::Db;
use crate::links;
use crate::redu::{Redu, Samples};
use crate::table::{format_float, value_as_i64, value_to_string, Table};

/// Thresholds of a FASSTrecords search.
#[derive(Clone, Copy, Debug)]
pub struct Thresholds {
    pub min_cosine: f64,
    pub min_peaks: i64,
    /// 0: any; 1: the best library match of its raw data scan; N: among the N best
    pub min_rank: i64,
    /// The most a match's raw data scan may differ from its library spectrum in
    /// precursor m/z, in ppm of the library spectrum's; None: any within the 0.02
    /// Da FASST searched with.
    pub max_ppm: Option<f64>,
}

/// One match row of hits_by_spectrum.
#[derive(Clone, Copy, Debug)]
struct Hit {
    cosine: f64,
    peaks: i64,
    spectrum: i64,
    mri: i64,
    scan: i64,
}

/// At most this many spectrum ids go into one query (the IN list).
const IDS_PER_QUERY: usize = 500;
/// How many of one search's queries run at the same time: a search's spectra are
/// split into at least this many queries, so that a molecule with many matches
/// is read by several connections at once (`DB_CONNECTIONS` caps all of them).
const PARALLEL_QUERIES: usize = 4;

fn rank_condition(min_rank: i64) -> String {
    match min_rank {
        r if r <= 0 => String::new(),
        1 => " AND annotation_rank = 1".into(),
        r => format!(" AND annotation_rank <= {r}"),
    }
}

/// The minimum `cosine_pct` for a minimum cosine: scores are whole percents, so
/// cosine >= 0.7 is cosine_pct >= 70, and cosine >= 0.725 is cosine_pct >= 73.
fn min_cosine_pct(min_cosine: f64) -> i64 {
    (min_cosine * 100.0 - 1e-6).ceil().max(0.0) as i64
}

/// `values` as an SQL list, with their range first: `col BETWEEN lo AND hi AND
/// col IN (...)`. The range lets DuckDB read only the blocks that can hold them
/// (hits_by_spectrum is sorted by spectrum, scan_table by file).
fn in_list(col: &str, values: &[i64]) -> String {
    let list = values.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
    let (lo, hi) = (values.iter().min().copied().unwrap_or(0), values.iter().max().copied().unwrap_or(0));
    format!("{col} BETWEEN {lo} AND {hi} AND {col} IN ({list})")
}

/// The condition the matches of some library spectra meet.
fn hits_where(ids: &[i64], t: Thresholds) -> String {
    format!(
        "{} AND cosine_pct >= {} AND matching_peaks >= {}{}",
        in_list("spectrum_id_int", ids),
        min_cosine_pct(t.min_cosine),
        t.min_peaks,
        rank_condition(t.min_rank)
    )
}

/// The hits query of some library spectra (ids sorted).
fn hits_sql(ids: &[i64], t: Thresholds) -> String {
    format!(
        "SELECT cosine_pct, matching_peaks, spectrum_id_int, mri_id_int, scan_id FROM hits_by_spectrum WHERE {}",
        hits_where(ids, t)
    )
}

/// The files the matches of some library spectra are in.
fn hit_files_sql(ids: &[i64], t: Thresholds) -> String {
    format!("SELECT DISTINCT mri_id_int FROM hits_by_spectrum WHERE {} ORDER BY 1", hits_where(ids, t))
}

/// The hits query with the precursor m/z of each match's scan (a sixth column),
/// read from the scans of the scan table that meet `scans` (`in_list` of the
/// files the matches are in, or `scans_near`). Joined with the whole table,
/// DuckDB reads every scan (2.5 s instead of 0.4 s for the 18,000 matches of
/// aspirin in 3,476 files).
fn hits_with_precursor_sql(ids: &[i64], t: Thresholds, scans: &str) -> String {
    format!(
        "SELECT h.cosine_pct, h.matching_peaks, h.spectrum_id_int, h.mri_id_int, h.scan_id, s.precursor_mz FROM ({}) h \
         JOIN (SELECT mri_id_int, scan_id, precursor_mz FROM scan_table WHERE {scans}) s \
         ON s.mri_id_int = h.mri_id_int AND s.scan_id = h.scan_id",
        hits_sql(ids, t)
    )
}

/// Above this many files, the scans of matches are found by their precursor m/z
/// (`scans_near`) rather than by file: listing them costs more the more there
/// are (caffeine's 26,550 files 2.0 s; phenylalanine's 273,815 20 s), finding
/// them by m/z is one pass over the table whatever the molecule (phenylalanine's
/// 1.4 million matches: 5.5 s in all).
const MAX_FILES_LISTED: usize = 50_000;

/// The scans whose precursor m/z can be within `ppm` of one of `precursors`, as
/// a condition DuckDB checks in one pass over the table (2 s): the 0.01 Da bins
/// the windows touch, and a bin more on either side, for the rounding of
/// floor(). The windows themselves, OR'd, take 10 s for 8 and minutes for 200.
/// None without any precursor m/z.
fn scans_near(precursors: impl IntoIterator<Item = f64>, ppm: f64) -> Option<String> {
    let mut bins = std::collections::BTreeSet::new();
    let (mut lowest, mut highest) = (f64::INFINITY, f64::NEG_INFINITY);
    for m in precursors.into_iter().filter(|m| m.is_finite() && *m > 0.0) {
        let (lo, hi) = (m - m * ppm * 1e-6, m + m * ppm * 1e-6);
        (lowest, highest) = (lowest.min(lo), highest.max(hi));
        bins.extend(((lo * 100.0).floor() as i64 - 1)..=((hi * 100.0).floor() as i64 + 1));
    }
    if bins.is_empty() {
        return None;
    }
    let list = bins.iter().map(|b| b.to_string()).collect::<Vec<_>>().join(",");
    Some(format!(
        "precursor_mz BETWEEN CAST({} AS DOUBLE) AND CAST({} AS DOUBLE) AND CAST(floor(precursor_mz * 100.0) AS BIGINT) IN ({list})",
        lowest - 0.01,
        highest + 0.01
    ))
}

/// Is a scan's precursor m/z within `ppm` of the library spectrum's (`library`)?
/// A match whose library spectrum has no precursor m/z cannot be checked: no.
fn within_ppm(scan: f64, library: Option<f64>, ppm: f64) -> bool {
    match library {
        Some(l) if l > 0.0 && scan.is_finite() => (scan - l).abs() <= l * ppm * 1e-6 + 1e-9,
        _ => false,
    }
}

/// A column of a result batch as 64-bit integers (the release stores small ones).
fn int_column(batch: &duckdb::arrow::record_batch::RecordBatch, i: usize) -> Result<Int64Array> {
    let a = cast(batch.column(i), &DataType::Int64)?;
    Ok(a.as_any().downcast_ref::<Int64Array>().context("not an integer column")?.clone())
}

/// A column of a result batch as 64-bit floats.
fn float_column(batch: &duckdb::arrow::record_batch::RecordBatch, i: usize) -> Result<Float64Array> {
    let a = cast(batch.column(i), &DataType::Float64)?;
    Ok(a.as_any().downcast_ref::<Float64Array>().context("not a number column")?.clone())
}

/// The matches a hits query returns, each with the precursor m/z of its scan when
/// the query has it (`precursor`: hits_with_precursor_sql), else NaN.
fn read_hits(conn: &duckdb::Connection, sql: &str, precursor: bool) -> Result<Vec<(Hit, f64)>> {
    let mut st = conn.prepare(sql)?;
    let mut v = Vec::new();
    for batch in st.query_arrow([])? {
        let cols = (0..5).map(|i| int_column(&batch, i)).collect::<Result<Vec<_>>>()?;
        let mz = if precursor { Some(float_column(&batch, 5)?) } else { None };
        for r in 0..batch.num_rows() {
            if cols.iter().any(|c| c.is_null(r)) {
                continue; // a hit without its file or scan (none in release 1.1)
            }
            let hit = Hit {
                cosine: cols[0].value(r) as f64 / 100.0,
                peaks: cols[1].value(r),
                spectrum: cols[2].value(r),
                mri: cols[3].value(r),
                scan: cols[4].value(r),
            };
            let scan_mz = match &mz {
                Some(m) if m.is_null(r) => f64::NAN,
                Some(m) => m.value(r),
                None => f64::NAN,
            };
            v.push((hit, scan_mz));
        }
    }
    Ok(v)
}

/// The matches of some library spectra above the thresholds (one query's share
/// of a search); with a tolerance in ppm, those within it of their library
/// spectrum's precursor m/z (`precursors`, by spectrum).
fn hits_of(conn: &duckdb::Connection, ids: &[i64], t: Thresholds, precursors: &HashMap<i64, f64>) -> Result<Vec<Hit>> {
    let Some(ppm) = t.max_ppm else {
        return Ok(read_hits(conn, &hits_sql(ids, t), false)?.into_iter().map(|(h, _)| h).collect());
    };
    let mut files = Vec::new();
    for batch in conn.prepare(&hit_files_sql(ids, t))?.query_arrow([])? {
        let c = int_column(&batch, 0)?;
        files.extend((0..batch.num_rows()).filter(|&r| !c.is_null(r)).map(|r| c.value(r)));
    }
    if files.is_empty() {
        return Ok(Vec::new());
    }
    let scans = if files.len() <= MAX_FILES_LISTED {
        in_list("mri_id_int", &files)
    } else {
        match scans_near(ids.iter().filter_map(|i| precursors.get(i).copied()), ppm) {
            Some(c) => c,
            None => return Ok(Vec::new()), // nothing to measure from
        }
    };
    let rows = read_hits(conn, &hits_with_precursor_sql(ids, t, &scans), true)?;
    Ok(rows
        .into_iter()
        .filter(|(h, mz)| within_ppm(*mz, precursors.get(&h.spectrum).copied(), ppm))
        .map(|(h, _)| h)
        .collect())
}

/// The matches of these library spectra above the thresholds; `precursors`: the
/// precursor m/z of each, which a tolerance in ppm is measured from.
async fn hits(db: &Arc<Db>, spectra: &[i64], t: Thresholds, precursors: Arc<HashMap<i64, f64>>) -> Result<Vec<Hit>> {
    let mut out = Vec::new();
    let mut spectra = spectra.to_vec();
    spectra.sort_unstable();
    // With a tolerance in ppm a query also reads the scans of the files its matches
    // are in. A molecule's spectra mostly match the same files, so one query takes
    // all of them (up to IDS_PER_QUERY), lest several read the same scans: caffeine's
    // 210,000 matches take 1.5 s in one query and 4.2 s in four.
    let per_query = if t.max_ppm.is_some() {
        IDS_PER_QUERY
    } else {
        spectra.len().div_ceil(PARALLEL_QUERIES).clamp(1, IDS_PER_QUERY)
    };
    let chunks: Vec<Vec<i64>> = spectra.chunks(per_query).map(|c| c.to_vec()).collect();
    for group in chunks.chunks(PARALLEL_QUERIES) {
        let mut tasks = Vec::new();
        for ids in group {
            let ids = ids.clone();
            let db = db.clone();
            let precursors = precursors.clone();
            tasks.push(tokio::spawn(async move { db.run(move |conn| hits_of(conn, &ids, t, &precursors)).await }));
        }
        for t in tasks {
            out.extend(t.await??);
        }
    }
    Ok(out)
}

/// The better of two matches of one sample: higher cosine, then more matching
/// peaks, then the lower spectrum, scan and file id (so ties always resolve alike).
fn better(a: &Hit, b: &Hit) -> bool {
    a.cosine
        .total_cmp(&b.cosine)
        .then(a.peaks.cmp(&b.peaks))
        .then(b.spectrum.cmp(&a.spectrum))
        .then(b.scan.cmp(&a.scan))
        .then(b.mri.cmp(&a.mri))
        .is_gt()
}

fn library_usi(id: &str) -> String {
    links::library_usi(id)
}

/// "0" … "8", or "9+": how many more library spectra stand behind a match.
fn similar_spectra(similar: Option<i64>, unique_in_file: i64) -> Value {
    match similar {
        None => Value::Null,
        Some(s) => {
            let n = (s + unique_in_file - 2).min(9);
            json!(if n >= 9 { "9+".to_string() } else { n.to_string() })
        }
    }
}

/// FASSTrecords matches of a query's (dereplicated) library spectra with their
/// ReDU metadata: one row per sample (raw data file with ReDU metadata) that
/// `samples` takes, its best match. FASST indexed some acquisitions twice (e.g.
/// `peak/x.mzML` and `raw/x.mzML`); both copies link to the sample's ReDU row, and
/// the sample is listed once, with the best match of its copies. An empty table
/// when nothing matched.
pub async fn search(db: &Arc<Db>, redu: &Redu, lib: &Table, t: Thresholds, samples: Samples) -> Result<Table> {
    // the library spectra, and the library row standing for each
    let Some(sid_col) = lib.col("spectrum_id_int") else {
        return Ok(Table::default());
    };
    let mut spectra = Vec::new();
    let mut lib_row: HashMap<i64, usize> = HashMap::new();
    for (r, row) in lib.rows.iter().enumerate() {
        if let Some(id) = value_as_i64(&row[sid_col]) {
            if !lib_row.contains_key(&id) {
                lib_row.insert(id, r);
                spectra.push(id);
            }
        }
    }
    if spectra.is_empty() {
        return Ok(Table::default());
    }
    // the precursor m/z a tolerance in ppm is measured from: that of the library
    // spectrum standing for each cluster (its row; see the top of this file)
    let mut precursors: HashMap<i64, f64> = HashMap::new();
    if t.max_ppm.is_some() {
        for (&id, &r) in &lib_row {
            if let Some(mz) = lib.cell(r, "Precursor_MZ").and_then(crate::table::value_as_f64).filter(|m| m.is_finite()) {
                precursors.insert(id, mz);
            }
        }
    }
    tracing::info!("FASSTrecords: matches of {} library spectra", spectra.len());
    let started = std::time::Instant::now();
    let hits = hits(db, &spectra, t, Arc::new(precursors)).await?;
    let within = t.max_ppm.map(|p| format!(" within {p} ppm")).unwrap_or_default();
    tracing::info!("FASSTrecords: {} matches{within} in {:.2}s", hits.len(), started.elapsed().as_secs_f64());
    if hits.is_empty() {
        return Ok(Table::default());
    }

    let (samples, unique_in_sample) = best_per_sample(&hits, redu, samples);

    let get = |r: usize, c: &str| lib.cell(r, c).cloned().unwrap_or(Value::Null);
    let mut columns: Vec<String> = redu.columns.iter().map(|c| if c == "USI" { "mri".to_string() } else { c.clone() }).collect();
    for c in [
        "scan_id",
        "query_spectrum_id",
        "Matching Peaks",
        "Cosine",
        "Adduct",
        "Precursor_MZ",
        "inchikey_first_block",
        "similar_library_spectra",
        "unique_spectra_in_mri",
        "Delta Mass",
        "lib_usi",
        "USI",
        "best_spectral_match",
        "Check LC peak",
    ] {
        columns.push(c.to_string());
    }
    let mut out = Table::new(columns);
    for (row, h) in samples {
        let lr = lib_row[&h.spectrum];
        let spectrum_id = get(lr, "query_spectrum_id");
        let precursor = get(lr, "Precursor_MZ");
        let n_unique = unique_in_sample[&redu.sample_of(row)];
        let lib_usi = library_usi(&value_to_string(&spectrum_id));
        let mut values: Vec<Value> = (0..redu.columns.len()).map(|c| redu.value(row, c)).collect();
        // the scan is one of the file FASST indexed, which can be a copy under
        // another path than the one ReDU lists (the mri column)
        let usi = format!("{}:scan:{}", redu.indexed_file(row), h.scan);
        values.extend([
            json!(h.scan),
            spectrum_id,
            json!(h.peaks.to_string()),
            json!(format_float(h.cosine)),
            get(lr, "Adduct"),
            precursor.clone(),
            get(lr, "inchikey_first_block"),
            similar_spectra(value_as_i64(&get(lr, "similar_library_spectra")), n_unique),
            json!(n_unique),
            json!(0),
            json!(lib_usi),
            json!(usi),
            json!(links::spectraresolver_link(&usi, &lib_usi)),
            json!(links::dashboard_eic_url(&usi, &precursor, 0.05)),
        ]);
        out.rows.push(values);
    }
    Ok(out)
}

/// The best match of each sample `samples` takes, with the sample's ReDU row (of
/// the copy with that match), in the order of the matched files; and how many of
/// the query's spectra matched each sample (in any of its copies), by its first
/// row. Files without ReDU metadata are left out.
fn best_per_sample(hits: &[Hit], redu: &Redu, samples: Samples) -> (Vec<(u32, Hit)>, HashMap<u32, i64>) {
    let mut best: HashMap<u32, (u32, Hit)> = HashMap::new();
    let mut pairs: HashSet<(u32, i64)> = HashSet::new();
    let mut row_of: HashMap<i64, Option<u32>> = HashMap::new();
    let takes = redu.sample_test(samples);
    for h in hits {
        let Some(row) = *row_of.entry(h.mri).or_insert_with(|| redu.rows_with_id(h.mri).next().filter(|&r| takes(r))) else { continue };
        let sample = redu.sample_of(row);
        pairs.insert((sample, h.spectrum));
        match best.get_mut(&sample) {
            Some(b) if better(h, &b.1) => *b = (row, *h),
            Some(_) => {}
            None => {
                best.insert(sample, (row, *h));
            }
        }
    }
    let mut unique: HashMap<u32, i64> = HashMap::new();
    for (sample, _) in &pairs {
        *unique.entry(*sample).or_default() += 1;
    }
    let mut samples: Vec<(u32, Hit)> = best.into_values().collect();
    samples.sort_unstable_by_key(|(_, h)| h.mri);
    (samples, unique)
}

/// ClassyFire class labels of the library, most molecules first (the query of
/// `get_molecule_classes_cached`).
pub fn class_labels(conn: &duckdb::Connection) -> Result<Vec<String>> {
    let mut st = conn.prepare(
        "SELECT class_label, COUNT(DISTINCT InChIKey_smiles_firstBlock) AS unique_molecule_count FROM ( \
           SELECT classyfire_class AS class_label, InChIKey_smiles_firstBlock FROM library_table \
           UNION ALL SELECT classyfire_subclass AS class_label, InChIKey_smiles_firstBlock FROM library_table \
           UNION ALL SELECT classyfire_direct_parent AS class_label, InChIKey_smiles_firstBlock FROM library_table) \
         WHERE class_label IS NOT NULL AND class_label != '' \
         GROUP BY class_label ORDER BY unique_molecule_count DESC",
    )?;
    let labels = st.query_map([], |r| r.get::<_, String>(0))?.collect::<duckdb::Result<Vec<_>>>()?;
    Ok(labels)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_best_match_of_a_file_wins_ties_alike() {
        let h = |cosine, peaks, spectrum, scan| Hit { cosine, peaks, spectrum, mri: 1, scan };
        assert!(better(&h(0.9, 5, 2, 1), &h(0.8, 9, 1, 1)));
        assert!(better(&h(0.9, 6, 2, 1), &h(0.9, 5, 1, 1)));
        assert!(better(&h(0.9, 5, 1, 9), &h(0.9, 5, 2, 1)));
        assert!(better(&h(0.9, 5, 1, 1), &h(0.9, 5, 1, 2)));
        assert!(!better(&h(0.9, 5, 1, 1), &h(0.9, 5, 1, 1)));
        assert!(better(&h(0.9, 5, 1, 1), &Hit { mri: 2, ..h(0.9, 5, 1, 1) }), "then the lower file id");
    }

    #[test]
    fn whole_percents_keep_the_minimum_cosine() {
        assert_eq!(min_cosine_pct(0.7), 70);
        assert_eq!(min_cosine_pct(0.75), 75);
        assert_eq!(min_cosine_pct(0.725), 73);
        assert_eq!(min_cosine_pct(1.0), 100);
        let sql = hits_sql(&[5, 9, 7], Thresholds { min_cosine: 0.8, min_peaks: 6, min_rank: 1, max_ppm: None });
        assert!(sql.contains("BETWEEN 5 AND 9 AND spectrum_id_int IN (5,9,7)"), "{sql}");
        assert!(sql.contains("cosine_pct >= 80 AND matching_peaks >= 6 AND annotation_rank = 1"), "{sql}");
    }

    #[test]
    fn a_tolerance_in_ppm_reads_the_scans_of_the_files_matched_only() {
        let t = Thresholds { min_cosine: 0.7, min_peaks: 5, min_rank: 1, max_ppm: Some(5.0) };
        let sql = hits_with_precursor_sql(&[5, 9], t, &in_list("mri_id_int", &[40, 12, 33]));
        assert!(sql.contains(&hits_sql(&[5, 9], t)), "the matches as without the tolerance: {sql}");
        assert!(sql.contains("FROM scan_table WHERE mri_id_int BETWEEN 12 AND 40 AND mri_id_int IN (40,12,33)"), "{sql}");
        // in very many files: the scans near the precursor m/z (5 ppm of 181.0495 is 181.0486 to 181.0504)
        let near = scans_near([181.0495, 181.0495, f64::NAN], 5.0).unwrap();
        assert!(near.ends_with("CAST(floor(precursor_mz * 100.0) AS BIGINT) IN (18103,18104,18105,18106)"), "{near}");
        assert!(near.starts_with("precursor_mz BETWEEN CAST(181.038"), "{near}");
        let two = scans_near([181.0495, 500.0], 10.0).unwrap();
        assert!(two.contains("IN (18103,18104,18105,18106,49998,49999,50000,50001)"), "{two}");
        assert!(scans_near([f64::NAN], 5.0).is_none());
        assert!(hit_files_sql(&[5, 9], t).starts_with("SELECT DISTINCT mri_id_int FROM hits_by_spectrum WHERE spectrum_id_int BETWEEN 5 AND 9"));
        // aspirin's [M+H]+, 181.0495: 5 ppm is 0.000905 Da
        assert!(within_ppm(181.0495 + 0.0009, Some(181.0495), 5.0));
        assert!(within_ppm(181.0495 - 0.0009, Some(181.0495), 5.0));
        assert!(!within_ppm(181.0495 + 0.0010, Some(181.0495), 5.0));
        assert!(within_ppm(181.0505, Some(181.0495), 10.0), "0.001 Da is 5.5 ppm");
        assert!(!within_ppm(181.05, None, 100.0), "a library spectrum without a precursor m/z");
        assert!(!within_ppm(f64::NAN, Some(181.0495), 100.0), "a scan without one");
    }

    #[test]
    fn copies_of_one_acquisition_are_one_sample_with_their_best_match() {
        // files 7 and 8 are copies of sample x; file 3 is sample y; file 99 has no ReDU row
        let redu = crate::redu::tests::redu_from(crate::redu::tests::SAMPLE);
        let h = |cosine, spectrum, mri, scan| Hit { cosine, peaks: 6, spectrum, mri, scan };
        let hits = [h(0.8, 1, 7, 10), h(0.9, 2, 8, 20), h(0.95, 1, 3, 5), h(0.99, 1, 99, 1), h(0.7, 1, 8, 21)];
        let (samples, unique) = best_per_sample(&hits, &redu, Samples::All);
        assert_eq!(samples.len(), 2, "x once, y once, the file without ReDU left out");
        assert_eq!((samples[0].0, samples[0].1.mri), (1, 3), "in the order of the files");
        assert_eq!((samples[1].0, samples[1].1.mri, samples[1].1.scan), (2, 8, 20), "x: the best match, in the copy that has it");
        assert_eq!(unique[&0], 2, "spectra 1 and 2 matched x, in either copy");
        assert_eq!(unique[&1], 1);
        assert_eq!(redu.indexed_file(samples[1].0), "mzspec:MSV1:ccms_peak/a/x.mzML");

        // for the GeoMASST map: y, without coordinates, is left out
        let (mappable, unique) = best_per_sample(&hits, &redu, Samples::Mappable);
        assert_eq!(mappable.iter().map(|(r, h)| (*r, h.mri, h.scan)).collect::<Vec<_>>(), vec![(2, 8, 20)]);
        assert_eq!(unique.len(), 1);
        assert_eq!(unique[&0], 2);
    }

    #[test]
    fn similar_spectra_are_counted_like_the_python_app() {
        assert_eq!(similar_spectra(Some(1), 1), json!("0"));
        assert_eq!(similar_spectra(Some(5), 3), json!("6"));
        assert_eq!(similar_spectra(Some(9), 2), json!("9+"));
        assert_eq!(similar_spectra(Some(30), 4), json!("9+"));
        assert_eq!(rank_condition(0), "");
        assert_eq!(rank_condition(1), " AND annotation_rank = 1");
        assert_eq!(rank_condition(3), " AND annotation_rank <= 3");
    }
}
