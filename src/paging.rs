//! Big tables reach the page in parts. `/api/state` sends a table whole up to
//! `TABLE_INLINE_ROWS` rows; above that it sends the table's columns, its size
//! and where to ask for its rows, and the page asks `/api/table/rows` for one
//! page at a time, sorted and filtered here. The raw data matches of a class as
//! broad as Benzenoids are about 276,000 rows, 830 MB as JSON: sent whole, the
//! server built that reply in memory and the browser read all of it before it
//! showed a row.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::io::Write;
use std::path::Path;
use std::time::{Duration, SystemTime};

use anyhow::{bail, Result};
use indexmap::IndexMap;
use serde::Deserialize;
use serde_json::{json, Value};

use crate::session::SessionData;
use crate::table::{value_as_f64, Table};

/// Most rows of one table `/api/state` sends (override with TABLE_INLINE_ROWS).
pub fn inline_rows() -> usize {
    std::env::var("TABLE_INLINE_ROWS").ok().and_then(|v| v.parse().ok()).filter(|n| *n > 0).unwrap_or(10_000)
}

/// Most rows of one page.
pub const MAX_PAGE_ROWS: usize = 1000;

/// InChIKeys of a molecule whose library spectra the page shows (in tabs).
pub const IK_TABS: usize = 100;

/// Where a table is in a session: a query's raw data matches (`raw`, by its
/// result name), those of every result set in one table (`all`), or the library
/// spectra of one InChIKey of a query (`spectra`).
#[derive(Clone, Debug, Deserialize, PartialEq)]
pub struct TableRef {
    pub kind: String,
    pub name: String,
    #[serde(default)]
    pub ik: Option<String>,
}

impl TableRef {
    pub fn raw(name: &str) -> Self {
        TableRef { kind: "raw".into(), name: name.into(), ik: None }
    }

    pub fn all() -> Self {
        TableRef { kind: "all".into(), name: String::new(), ik: None }
    }

    pub fn spectra(name: &str, ik: &str) -> Self {
        TableRef { kind: "spectra".into(), name: name.into(), ik: Some(ik.into()) }
    }

    fn json(&self) -> Value {
        match &self.ik {
            Some(ik) => json!({"kind": self.kind, "name": self.name, "ik": ik}),
            None => json!({"kind": self.kind, "name": self.name}),
        }
    }

    pub fn find<'a>(&self, data: &'a SessionData) -> Option<&'a Table> {
        match self.kind.as_str() {
            "raw" => data.raw_results.as_ref()?.get(&self.name),
            "all" => data.all_results(),
            "spectra" => data.groups.get(&self.name)?.spectra.get(self.ik.as_deref()?),
            _ => None,
        }
    }
}

/// A table as `/api/state` sends it: whole, or above the limit its columns,
/// `total` (its number of rows), `empty_columns` (those no row has a value in)
/// and `paged` (where the page asks for its rows).
pub fn state_table(t: &Table, at: TableRef) -> Value {
    if t.len() <= inline_rows() {
        return json!(t);
    }
    json!({"columns": t.columns, "rows": [], "total": t.len(), "empty_columns": empty_columns(t), "paged": at.json()})
}

/// A cell without a value: missing, empty, or ReDU's "missing value".
fn is_empty(v: &Value) -> bool {
    match v {
        Value::Null => true,
        Value::String(s) => {
            let s = s.trim();
            s.is_empty() || s.eq_ignore_ascii_case("missing value")
        }
        _ => false,
    }
}

/// The columns no row has a value in.
pub fn empty_columns(t: &Table) -> Vec<&str> {
    (0..t.columns.len())
        .filter(|&j| t.rows.iter().all(|r| r.get(j).is_none_or(is_empty)))
        .map(|j| t.columns[j].as_str())
        .collect()
}

#[derive(Debug, Deserialize)]
pub struct Sort {
    pub col: String,
    #[serde(default)]
    pub desc: bool,
}

fn first_page() -> usize {
    1
}

fn page_rows() -> usize {
    100
}

/// What `/api/table/rows` is asked for.
#[derive(Debug, Deserialize)]
pub struct PageReq {
    #[serde(flatten)]
    pub at: TableRef,
    /// counted from 1
    #[serde(default = "first_page")]
    pub page: usize,
    #[serde(default = "page_rows")]
    pub size: usize,
    /// first the column sorted by, then those that decide its ties
    #[serde(default)]
    pub sort: Vec<Sort>,
    /// text a row must contain: per column, and under "*" in any of `fields`
    #[serde(default)]
    pub find: IndexMap<String, String>,
    /// the columns "*" looks in (the page's columns of text); all when empty
    #[serde(default)]
    pub fields: Vec<String>,
}

/// One page of the rows found: `rows`, their places in the table (`index`,
/// what row actions name), `total` (the table's rows), `matched` (the rows
/// found), `page` and `last_page`.
pub fn page(t: &Table, req: &PageReq) -> Result<Value> {
    if req.size == 0 || req.size > MAX_PAGE_ROWS {
        bail!("A page has 1 to {MAX_PAGE_ROWS} rows.");
    }
    let found = select(t, &req.sort, &req.find, &req.fields)?;
    let last_page = found.len().div_ceil(req.size).max(1);
    let page = req.page.clamp(1, last_page);
    let at = &found[((page - 1) * req.size).min(found.len())..(page * req.size).min(found.len())];
    Ok(json!({
        "rows": at.iter().map(|&i| &t.rows[i]).collect::<Vec<_>>(),
        "index": at,
        "total": t.len(),
        "matched": found.len(),
        "page": page,
        "last_page": last_page,
    }))
}

/// The rows (their places in the table) that contain every text asked for, case
/// ignored: a column's own text in that column, the text under "*" in any of
/// `fields`. In the order `sort` asks for (numbers by value, then text, empty
/// cells last either way; ties in table order), else in table order.
pub fn select(t: &Table, sort: &[Sort], find: &IndexMap<String, String>, fields: &[String]) -> Result<Vec<usize>> {
    let col = |name: &str| match t.col(name) {
        Some(c) => Ok(c),
        None => bail!("The table has no column {name}."),
    };
    let mut wanted: Vec<(Vec<usize>, String)> = Vec::new();
    for (key, text) in find {
        let text = text.trim().to_lowercase();
        if text.is_empty() {
            continue;
        }
        let cols = if key == "*" {
            if fields.is_empty() { (0..t.columns.len()).collect() } else { fields.iter().map(|f| col(f)).collect::<Result<_>>()? }
        } else {
            vec![col(key)?]
        };
        wanted.push((cols, text));
    }
    let mut found: Vec<usize> = (0..t.len())
        .filter(|&i| {
            wanted.iter().all(|(cols, text)| cols.iter().any(|&c| t.rows[i].get(c).and_then(cell_text).is_some_and(|s| contains_ci(&s, text))))
        })
        .collect();
    if !sort.is_empty() {
        let by: Vec<(Vec<Key>, bool)> = sort
            .iter()
            .map(|s| {
                let c = col(&s.col)?;
                Ok((found.iter().map(|&i| Key::of(t.rows[i].get(c))).collect(), s.desc))
            })
            .collect::<Result<_>>()?;
        let mut order: Vec<usize> = (0..found.len()).collect();
        // stable: rows that tie on every key stay in table order
        order.sort_by(|&a, &b| by.iter().map(|(keys, desc)| keys[a].cmp_dir(&keys[b], *desc)).find(|o| o.is_ne()).unwrap_or(Ordering::Equal));
        found = order.into_iter().map(|k| found[k]).collect();
    }
    Ok(found)
}

/// A cell's text as the page shows it; none for a missing value.
fn cell_text(v: &Value) -> Option<Cow<'_, str>> {
    match v {
        Value::Null => None,
        Value::String(s) => Some(Cow::Borrowed(s)),
        Value::Bool(b) => Some(Cow::Borrowed(if *b { "true" } else { "false" })),
        other => Some(Cow::Owned(other.to_string())),
    }
}

/// Whether `hay` contains `needle` (already in lower case), case ignored.
fn contains_ci(hay: &str, needle: &str) -> bool {
    if needle.is_ascii() {
        let n = needle.as_bytes();
        hay.as_bytes().windows(n.len()).any(|w| w.eq_ignore_ascii_case(n))
    } else {
        hay.to_lowercase().contains(needle)
    }
}

/// What a cell is sorted by.
enum Key {
    Num(f64),
    Text(String),
    Empty,
}

impl Key {
    fn of(v: Option<&Value>) -> Key {
        match v {
            None => Key::Empty,
            Some(v) if is_empty(v) => Key::Empty,
            Some(v) => match value_as_f64(v).filter(|f| !f.is_nan()) {
                Some(f) => Key::Num(f),
                None => cell_text(v).map(|s| Key::Text(s.to_lowercase())).unwrap_or(Key::Empty),
            },
        }
    }

    /// Ascending or descending; empty cells last either way.
    fn cmp_dir(&self, other: &Key, desc: bool) -> Ordering {
        let o = match (self, other) {
            (Key::Empty, Key::Empty) => return Ordering::Equal,
            (Key::Empty, _) => return Ordering::Greater,
            (_, Key::Empty) => return Ordering::Less,
            (Key::Num(a), Key::Num(b)) => a.total_cmp(b),
            (Key::Num(_), Key::Text(_)) => Ordering::Less,
            (Key::Text(_), Key::Num(_)) => Ordering::Greater,
            (Key::Text(a), Key::Text(b)) => a.cmp(b),
        };
        if desc { o.reverse() } else { o }
    }
}

/// The folder of a session's tables written for download.
const TABLES: &str = "tables";

/// How long a table written for download stays in the session folder at most.
const CSV_KEPT: Duration = Duration::from_secs(600);

/// Writes `t` as a CSV file into the session folder's `tables/`, named after
/// `name`, and returns its path there (for `/api/files/`). A table written for
/// download can be hundreds of MB, so it does not stay: those of earlier
/// downloads go once they are 10 minutes old, all of them when the session
/// leaves the memory and when the server starts. A download under way keeps
/// its file, removed or replaced, until it ends.
pub fn write_csv(t: &Table, dir: &Path, name: &str) -> Result<String> {
    let folder = dir.join(TABLES);
    std::fs::create_dir_all(&folder)?;
    let now = SystemTime::now();
    for e in std::fs::read_dir(&folder)?.flatten() {
        let old = e.metadata().and_then(|m| m.modified()).is_ok_and(|m| now.duration_since(m).unwrap_or_default() > CSV_KEPT);
        if old {
            let _ = std::fs::remove_file(e.path());
        }
    }
    let base: String = crate::workflows::safe_name(name).chars().take(crate::validate::MAX_NAME_LEN).collect();
    let file = format!("{base}.csv");
    // written under another name first: the file a download of the same table
    // still reads is replaced, not overwritten
    let part = folder.join(format!("{file}.part"));
    let mut w = std::io::BufWriter::new(std::fs::File::create(&part)?);
    crate::archive::write_tables(&mut w, &[t])?;
    w.flush()?;
    drop(w);
    std::fs::rename(&part, folder.join(&file))?;
    Ok(format!("{TABLES}/{file}"))
}

/// Removes the tables written for download in a session folder.
pub fn clear_downloads(dir: &Path) {
    let _ = std::fs::remove_dir_all(dir.join(TABLES));
}

/// Removes the tables written for download in every session folder under
/// `root`; returns in how many there were some.
pub fn clear_all_downloads(root: &Path) -> usize {
    let Ok(rd) = std::fs::read_dir(root) else { return 0 };
    rd.flatten().filter(|e| e.path().join(TABLES).is_dir() && std::fs::remove_dir_all(e.path().join(TABLES)).is_ok()).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table() -> Table {
        Table {
            columns: vec!["name".into(), "score".into(), "place".into()],
            rows: vec![
                vec![json!("beta"), json!(0.9), json!("missing value")],
                vec![json!("Alpha"), json!("0.75"), json!(null)],
                vec![json!("gamma"), json!(null), json!("Gut")],
                vec![json!("alphabet"), json!(1), json!("gut flora")],
                vec![json!("delta"), json!("n/a"), json!("")],
            ],
        }
    }

    fn find(pairs: &[(&str, &str)]) -> IndexMap<String, String> {
        pairs.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect()
    }

    fn sort(col: &str, desc: bool) -> Vec<Sort> {
        vec![Sort { col: col.into(), desc }]
    }

    #[test]
    fn small_tables_are_sent_whole_and_big_ones_by_reference() {
        let t = table();
        assert_eq!(state_table(&t, TableRef::raw("q")), json!(t));
        let mut big = Table { columns: vec!["a".into(), "b".into()], rows: vec![] };
        big.rows = (0..inline_rows() + 1).map(|i| vec![json!(i), json!("missing value")]).collect();
        let v = state_table(&big, TableRef::spectra("q", "IK"));
        assert_eq!(v["rows"], json!([]));
        assert_eq!(v["total"], json!(inline_rows() + 1));
        assert_eq!(v["empty_columns"], json!(["b"]));
        assert_eq!(v["paged"], json!({"kind": "spectra", "name": "q", "ik": "IK"}));
    }

    #[test]
    fn rows_are_found_case_ignored_in_a_column_or_in_any_of_the_fields() {
        let t = table();
        let none: Vec<String> = vec![];
        assert_eq!(select(&t, &[], &find(&[("name", "ALPHA")]), &none).unwrap(), [1, 3]);
        assert_eq!(select(&t, &[], &find(&[("*", "gut")]), &none).unwrap(), [2, 3]);
        // "*" looks only in the fields given
        assert_eq!(select(&t, &[], &find(&[("*", "gut")]), &["name".to_string()]).unwrap(), Vec::<usize>::new());
        // every text must be found; blank texts are no condition
        assert_eq!(select(&t, &[], &find(&[("name", "alpha"), ("place", "gut"), ("score", " ")]), &none).unwrap(), [3]);
        // numbers are found as the page shows them
        assert_eq!(select(&t, &[], &find(&[("score", "0.9")]), &none).unwrap(), [0]);
        assert!(select(&t, &[], &find(&[("nope", "x")]), &none).is_err());
    }

    #[test]
    fn rows_sort_by_number_then_text_with_empty_cells_last() {
        let t = table();
        let none = IndexMap::new();
        // 0.75 < 0.9 < 1, then the text "n/a", then the empty cell
        assert_eq!(select(&t, &sort("score", false), &none, &[]).unwrap(), [1, 0, 3, 4, 2]);
        assert_eq!(select(&t, &sort("score", true), &none, &[]).unwrap(), [4, 3, 0, 1, 2]);
        // text ignores case; "missing value" and "" count as empty
        assert_eq!(select(&t, &sort("name", false), &none, &[]).unwrap(), [1, 3, 0, 4, 2]);
        assert_eq!(select(&t, &sort("place", false), &none, &[]).unwrap(), [2, 3, 0, 1, 4]);
        // a second key decides ties, and rows that tie on all keep table order
        let tie = Table { columns: vec!["k".into(), "v".into()], rows: vec![vec![json!(1), json!(2)], vec![json!(1), json!(1)], vec![json!(0), json!(5)], vec![json!(1), json!(1)]] };
        let both = vec![Sort { col: "k".into(), desc: true }, Sort { col: "v".into(), desc: false }];
        assert_eq!(select(&tie, &both, &none, &[]).unwrap(), [1, 3, 0, 2]);
    }

    #[test]
    fn a_page_holds_its_rows_and_their_places_in_the_table() {
        let t = table();
        let req = |page, size| PageReq { at: TableRef::raw("q"), page, size, sort: sort("score", false), find: IndexMap::new(), fields: vec![] };
        let p = page(&t, &req(2, 2)).unwrap();
        assert_eq!(p["index"], json!([3, 4]));
        assert_eq!(p["rows"], json!([t.rows[3], t.rows[4]]));
        assert_eq!((p["total"].clone(), p["matched"].clone(), p["last_page"].clone()), (json!(5), json!(5), json!(3)));
        // past the end: the last page
        assert_eq!(page(&t, &req(9, 2)).unwrap()["index"], json!([2]));
        assert!(page(&t, &req(1, 0)).is_err() && page(&t, &req(1, MAX_PAGE_ROWS + 1)).is_err());
        // nothing found: one empty page
        let none = PageReq { find: find(&[("name", "zzz")]), ..req(1, 2) };
        let p = page(&t, &none).unwrap();
        assert_eq!((p["rows"].clone(), p["matched"].clone(), p["last_page"].clone()), (json!([]), json!(0), json!(1)));
    }

    #[test]
    fn a_request_names_its_table_and_defaults_to_the_first_hundred_rows() {
        let r: PageReq = serde_json::from_value(json!({"kind": "spectra", "name": "q", "ik": "IK"})).unwrap();
        assert_eq!((r.at, r.page, r.size), (TableRef::spectra("q", "IK"), 1, 100));
    }

    #[test]
    fn a_table_is_written_for_download_and_old_downloads_are_cleared() {
        let dir = std::env::temp_dir().join(format!("paging_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("tables")).unwrap();
        let stale = dir.join("tables/old.csv");
        std::fs::write(&stale, "x").unwrap();
        let f = std::fs::File::options().write(true).open(&stale).unwrap();
        f.set_modified(SystemTime::now() - Duration::from_secs(3600)).unwrap();
        let path = write_csv(&table(), &dir, "my results/1").unwrap();
        assert_eq!(path, "tables/my_results_1.csv");
        let text = std::fs::read_to_string(dir.join(&path)).unwrap();
        assert_eq!(text.lines().next(), Some("name,score,place"));
        assert_eq!(text.lines().count(), 6);
        assert!(!stale.exists());
        assert_eq!(std::fs::read_dir(dir.join("tables")).unwrap().count(), 1, "no part file left");
        // a name at the longest a query's may be, with what the page adds to it
        let long = format!("{}_raw_matches", "x".repeat(crate::validate::MAX_NAME_LEN));
        assert_eq!(write_csv(&table(), &dir, &long).unwrap(), format!("tables/{}.csv", "x".repeat(crate::validate::MAX_NAME_LEN)));
        // the session leaves the memory, or the server starts: they go
        clear_downloads(&dir);
        assert!(!dir.join("tables").exists());
        write_csv(&table(), &dir, "again").unwrap();
        assert_eq!(clear_all_downloads(dir.parent().unwrap()), 1);
        assert!(!dir.join("tables").exists() && dir.exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
