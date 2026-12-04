//! FASSTrecords mode: the precomputed matches of library spectra in the public
//! raw data (`masst_table`, about 1.2 billion rows), annotated with ReDU.
//!
//! Port of `get_masst_and_redu_tables` (bin/run_masstRecords_queries.py), which
//! the Python worker ran before: the matches above the thresholds come from the
//! database, the best one per raw data file is picked here, and the file's ReDU
//! row comes from the shared in-memory table (src/redu.rs). The result has the
//! columns and values the Python version produced, so everything downstream
//! (tables, DomainMASST, LifeMASST, GeoMASST) is unchanged.

use anyhow::Result;
use serde_json::{json, Value};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use crate::db::Db;
use crate::links;
use crate::redu::Redu;
use crate::table::{format_float, value_as_i64, value_to_string, Table};

/// Thresholds of a FASSTrecords search.
#[derive(Clone, Copy, Debug)]
pub struct Thresholds {
    pub min_cosine: f64,
    pub min_peaks: i64,
    /// 0: any; 1: the best library match of its raw data scan; N: among the N best
    pub min_rank: i64,
}

/// One match row of masst_table.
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

/// The matches of these library spectra above the thresholds.
async fn hits(db: &Arc<Db>, spectra: &[i64], t: Thresholds) -> Result<Vec<Hit>> {
    let mut out = Vec::new();
    let per_query = spectra.len().div_ceil(PARALLEL_QUERIES).clamp(1, IDS_PER_QUERY);
    let chunks: Vec<Vec<i64>> = spectra.chunks(per_query).map(|c| c.to_vec()).collect();
    for group in chunks.chunks(PARALLEL_QUERIES) {
        let mut tasks = Vec::new();
        for ids in group {
            let ids = ids.clone();
            let db = db.clone();
            tasks.push(tokio::spawn(async move {
                db.run(move |conn| {
                    let list = ids.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
                    let sql = format!(
                        "SELECT cosine, matching_peaks, spectrum_id_int, mri_id_int, scan_id FROM masst_table \
                         WHERE spectrum_id_int IN ({list}) AND cosine >= ?1 AND matching_peaks >= ?2{}",
                        rank_condition(t.min_rank)
                    );
                    let mut st = conn.prepare(&sql)?;
                    let rows = st.query_map(rusqlite::params![t.min_cosine, t.min_peaks], |r| {
                        Ok((r.get::<_, f64>(0)?, r.get::<_, i64>(1)?, r.get::<_, i64>(2)?, r.get::<_, Option<i64>>(3)?, r.get::<_, Option<i64>>(4)?))
                    })?;
                    let mut v = Vec::new();
                    for row in rows {
                        let (cosine, peaks, spectrum, mri, scan) = row?;
                        if let (Some(mri), Some(scan)) = (mri, scan) {
                            v.push(Hit { cosine, peaks, spectrum, mri, scan });
                        }
                    }
                    Ok(v)
                })
                .await
            }));
        }
        for t in tasks {
            out.extend(t.await??);
        }
    }
    Ok(out)
}

/// The better of two matches of one file: higher cosine, then more matching
/// peaks, then the lower spectrum and scan id (so ties always resolve alike).
fn better(a: &Hit, b: &Hit) -> bool {
    a.cosine
        .total_cmp(&b.cosine)
        .then(a.peaks.cmp(&b.peaks))
        .then(b.spectrum.cmp(&a.spectrum))
        .then(b.scan.cmp(&a.scan))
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
/// ReDU metadata: one row per raw data file, its best match. An empty table when
/// nothing matched.
pub async fn search(db: &Arc<Db>, redu: &Redu, lib: &Table, t: Thresholds) -> Result<Table> {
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
    tracing::info!("FASSTrecords: matches of {} library spectra", spectra.len());
    let started = std::time::Instant::now();
    let hits = hits(db, &spectra, t).await?;
    tracing::info!("FASSTrecords: {} matches in {:.2}s", hits.len(), started.elapsed().as_secs_f64());
    if hits.is_empty() {
        return Ok(Table::default());
    }

    // the best match per file, and how many of the query's spectra matched the file
    let mut best: HashMap<i64, Hit> = HashMap::new();
    let mut pairs: HashSet<(i64, i64)> = HashSet::new();
    for h in &hits {
        pairs.insert((h.mri, h.spectrum));
        match best.get_mut(&h.mri) {
            Some(b) if better(h, b) => *b = *h,
            Some(_) => {}
            None => {
                best.insert(h.mri, *h);
            }
        }
    }
    let mut unique_in_file: HashMap<i64, i64> = HashMap::new();
    for (mri, _) in &pairs {
        *unique_in_file.entry(*mri).or_default() += 1;
    }
    let mut files: Vec<i64> = best.keys().copied().collect();
    files.sort_unstable();

    let get = |r: usize, c: &str| lib.cell(r, c).cloned().unwrap_or(Value::Null);
    let usi_col = redu.col("USI");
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
    for mri in files {
        let h = best[&mri];
        let lr = lib_row[&h.spectrum];
        let spectrum_id = get(lr, "query_spectrum_id");
        let precursor = get(lr, "Precursor_MZ");
        let n_unique = unique_in_file[&mri];
        let lib_usi = library_usi(&value_to_string(&spectrum_id));
        for row in redu.rows_with_id(mri) {
            let mut values: Vec<Value> = (0..redu.columns.len()).map(|c| redu.value(row, c)).collect();
            let file = usi_col.map(|c| redu.text(row, c).into_owned()).unwrap_or_default();
            let usi = format!("{file}:scan:{}", h.scan);
            values.extend([
                json!(h.scan),
                spectrum_id.clone(),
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
    }
    Ok(out)
}

/// ClassyFire class labels of the library, most molecules first (the query of
/// `get_molecule_classes_cached`).
pub fn class_labels(conn: &rusqlite::Connection) -> Result<Vec<String>> {
    let mut st = conn.prepare(
        "SELECT class_label, COUNT(DISTINCT InChIKey_smiles_firstBlock) AS unique_molecule_count FROM ( \
           SELECT classyfire_class AS class_label, InChIKey_smiles_firstBlock FROM library_table \
           UNION ALL SELECT classyfire_subclass AS class_label, InChIKey_smiles_firstBlock FROM library_table \
           UNION ALL SELECT classyfire_direct_parent AS class_label, InChIKey_smiles_firstBlock FROM library_table) \
         WHERE class_label IS NOT NULL AND class_label != '' \
         GROUP BY class_label ORDER BY unique_molecule_count DESC",
    )?;
    let labels = st.query_map([], |r| r.get::<_, String>(0))?.collect::<rusqlite::Result<Vec<_>>>()?;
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
