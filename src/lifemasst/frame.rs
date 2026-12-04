//! A small table of text and numbers with the pandas behaviour LifeMASST's
//! steps rely on: reading a TSV the way `pd.read_csv(sep="\t", dtype=str)` does
//! (pandas' NA spellings become missing), left joins in which missing keys match
//! each other and a key found twice on the right gives two rows, and writing
//! the way `DataFrame.to_csv(sep="\t", index=False)` does.

use anyhow::{Context, Result};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use crate::pyfmt;

#[derive(Clone, Debug, PartialEq)]
pub enum Cell {
    Na,
    Str(String),
    Int(i64),
    Float(f64),
}

/// The text pandas reads as missing.
const NA_VALUES: [&str; 19] = [
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
];

impl Cell {
    pub fn text(s: &str) -> Cell {
        if NA_VALUES.contains(&s) {
            Cell::Na
        } else {
            Cell::Str(s.to_string())
        }
    }

    pub fn is_na(&self) -> bool {
        match self {
            Cell::Na => true,
            Cell::Float(f) => f.is_nan(),
            _ => false,
        }
    }

    /// `pd.to_numeric(..., errors="coerce")`.
    pub fn num(&self) -> Option<f64> {
        match self {
            Cell::Na => None,
            Cell::Int(i) => Some(*i as f64),
            Cell::Float(f) => Some(*f).filter(|f| !f.is_nan()),
            Cell::Str(s) => {
                let t = s.trim();
                let ok = !t.is_empty() && t.chars().all(|c| c.is_ascii_digit() || "+-.eE".contains(c));
                if ok {
                    t.parse::<f64>().ok()
                } else {
                    match t.to_lowercase().as_str() {
                        "inf" | "+inf" | "infinity" => Some(f64::INFINITY),
                        "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
                        _ => None,
                    }
                }
            }
        }
    }

    /// `str(value)` (what `.astype(str)` and `";".join(map(str, ...))` print).
    pub fn py_str(&self) -> String {
        match self {
            Cell::Na => "nan".into(),
            Cell::Str(s) => s.clone(),
            Cell::Int(i) => i.to_string(),
            Cell::Float(f) => pyfmt::repr(*f),
        }
    }

    /// The text of a TSV cell as `to_csv` writes it.
    pub fn csv(&self) -> String {
        match self {
            Cell::Na => String::new(),
            Cell::Float(f) if f.is_nan() => String::new(),
            other => other.py_str(),
        }
    }

    /// A join key: equal text, and missing equal to missing (as pandas merges).
    pub fn key(&self) -> Option<String> {
        if self.is_na() {
            None
        } else {
            Some(self.py_str())
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Frame {
    pub columns: Vec<String>,
    pub rows: Vec<Vec<Cell>>,
}

impl Frame {
    pub fn new(columns: Vec<String>) -> Frame {
        Frame { columns, rows: Vec::new() }
    }

    /// `pd.read_csv(path, sep="\t", dtype=str)`, optionally only some columns.
    pub fn read_tsv(path: &Path, usecols: Option<&[&str]>) -> Result<Frame> {
        Frame::read(path, usecols, true)
    }

    /// `pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)`: all text.
    pub fn read_tsv_text(path: &Path) -> Result<Frame> {
        Frame::read(path, None, false)
    }

    fn read(path: &Path, usecols: Option<&[&str]>, na: bool) -> Result<Frame> {
        let mut rdr = csv::ReaderBuilder::new().delimiter(b'\t').flexible(true).from_path(path).with_context(|| format!("cannot read {}", path.display()))?;
        let header: Vec<String> = rdr.headers()?.iter().map(String::from).collect();
        let keep: Vec<usize> = match usecols {
            Some(u) => (0..header.len()).filter(|&i| u.contains(&header[i].as_str())).collect(),
            None => (0..header.len()).collect(),
        };
        let mut f = Frame::new(keep.iter().map(|&i| header[i].clone()).collect());
        for rec in rdr.records() {
            let rec = rec?;
            let v = |i: usize| rec.get(i).unwrap_or("");
            f.rows.push(keep.iter().map(|&i| if na { Cell::text(v(i)) } else { Cell::Str(v(i).to_string()) }).collect());
        }
        Ok(f)
    }

    pub fn len(&self) -> usize {
        self.rows.len()
    }

    pub fn col(&self, name: &str) -> Option<usize> {
        self.columns.iter().position(|c| c == name)
    }

    pub fn has(&self, name: &str) -> bool {
        self.col(name).is_some()
    }

    pub fn get(&self, r: usize, name: &str) -> &Cell {
        static NA: Cell = Cell::Na;
        match self.col(name) {
            Some(c) => &self.rows[r][c],
            None => &NA,
        }
    }

    /// Set (or append) a column.
    pub fn set(&mut self, name: &str, values: Vec<Cell>) {
        match self.col(name) {
            Some(c) => {
                for (row, v) in self.rows.iter_mut().zip(values) {
                    row[c] = v;
                }
            }
            None => {
                self.columns.push(name.to_string());
                for (row, v) in self.rows.iter_mut().zip(values) {
                    row.push(v);
                }
            }
        }
    }

    /// These columns, in this order (missing ones are skipped).
    pub fn select(&self, cols: &[&str]) -> Frame {
        let idx: Vec<usize> = cols.iter().filter_map(|c| self.col(c)).collect();
        Frame { columns: idx.iter().map(|&i| self.columns[i].clone()).collect(), rows: self.rows.iter().map(|r| idx.iter().map(|&i| r[i].clone()).collect()).collect() }
    }

    /// `drop_duplicates(subset=[col])`, keeping the first.
    pub fn drop_duplicates(&self, col: &str) -> Frame {
        let c = self.col(col).expect("column for drop_duplicates");
        let mut seen = std::collections::HashSet::new();
        Frame { columns: self.columns.clone(), rows: self.rows.iter().filter(|r| seen.insert(r[c].key())).cloned().collect() }
    }

    /// `pd.merge(self, right, on=key, how="left")`: every right row with the key
    /// (in their order), or one row of missing values. Both sides share only the key.
    pub fn merge_left(&self, right: &Frame, key: &str) -> Frame {
        let lk = self.col(key).expect("left key");
        let rk = right.col(key).expect("right key");
        let mut index: HashMap<Option<String>, Vec<usize>> = HashMap::new();
        for (i, r) in right.rows.iter().enumerate() {
            index.entry(r[rk].key()).or_default().push(i);
        }
        let rcols: Vec<usize> = (0..right.columns.len()).filter(|&c| c != rk).collect();
        let mut out = Frame::new(self.columns.iter().cloned().chain(rcols.iter().map(|&c| right.columns[c].clone())).collect());
        for row in &self.rows {
            match index.get(&row[lk].key()) {
                Some(matches) => {
                    for &m in matches {
                        let mut r = row.clone();
                        r.extend(rcols.iter().map(|&c| right.rows[m][c].clone()));
                        out.rows.push(r);
                    }
                }
                None => {
                    let mut r = row.clone();
                    r.extend(rcols.iter().map(|_| Cell::Na));
                    out.rows.push(r);
                }
            }
        }
        out
    }

    /// `to_csv(path, sep="\t", index=False)`.
    pub fn write_tsv(&self, path: &Path) -> Result<()> {
        let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
        let line = |cells: &mut dyn Iterator<Item = String>| -> String {
            let fields: Vec<String> = cells.map(|s| quote(&s)).collect();
            if fields.len() == 1 && fields[0].is_empty() {
                "\"\"".to_string()
            } else {
                fields.join("\t")
            }
        };
        writeln!(w, "{}", line(&mut self.columns.iter().cloned()))?;
        for r in &self.rows {
            writeln!(w, "{}", line(&mut r.iter().map(Cell::csv)))?;
        }
        w.flush()?;
        Ok(())
    }
}

/// Python csv's QUOTE_MINIMAL for a tab-separated file.
fn quote(s: &str) -> String {
    if s.contains(['\t', '"', '\n', '\r']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// `unique_or_join`: the one value, or the distinct values joined with ";".
pub fn unique_or_join(values: &[&Cell]) -> Cell {
    let mut uniq: Vec<&Cell> = Vec::new();
    for v in values.iter().filter(|v| !v.is_na()) {
        if !uniq.iter().any(|u| same(u, v)) {
            uniq.push(v);
        }
    }
    match uniq.len() {
        0 => Cell::Na,
        1 => uniq[0].clone(),
        _ => Cell::Str(uniq.iter().map(|c| c.py_str()).collect::<Vec<_>>().join(";")),
    }
}

/// pandas' equality of two values (1 == 1.0).
fn same(a: &Cell, b: &Cell) -> bool {
    match (a, b) {
        (Cell::Int(x), Cell::Float(y)) | (Cell::Float(y), Cell::Int(x)) => *x as f64 == *y,
        _ => a == b,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_merges_and_writes_like_pandas() {
        let dir = std::env::temp_dir().join(format!("sm_frame_{}", crate::session::new_sid()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("a.tsv");
        std::fs::write(&p, "k\tv\n1\tx\n2\tNA\n\t\"q\"\"t\"\n").unwrap();
        let f = Frame::read_tsv(&p, None).unwrap();
        assert_eq!(f.rows[1][1], Cell::Na);
        assert_eq!(f.rows[2][0], Cell::Na);
        assert_eq!(f.rows[2][1], Cell::Str("q\"t".into()));
        let mut right = Frame::new(vec!["k".into(), "w".into()]);
        right.rows = vec![vec![Cell::Str("1".into()), Cell::Int(5)], vec![Cell::Str("1".into()), Cell::Int(6)], vec![Cell::Na, Cell::Float(1.0)]];
        let m = f.merge_left(&right, "k");
        assert_eq!(m.len(), 4, "a key twice on the right gives two rows");
        assert_eq!(m.rows[2][2], Cell::Na);
        assert_eq!(m.rows[3][2], Cell::Float(1.0), "missing keys match each other");
        m.write_tsv(&dir.join("b.tsv")).unwrap();
        assert_eq!(std::fs::read_to_string(dir.join("b.tsv")).unwrap(), "k\tv\tw\n1\tx\t5\n1\tx\t6\n2\t\t\n\t\"q\"\"t\"\t1.0\n");
        assert_eq!(unique_or_join(&[&Cell::Int(1), &Cell::Float(1.0), &Cell::Na]), Cell::Int(1));
        assert_eq!(unique_or_join(&[&Cell::Str("a".into()), &Cell::Str("b".into())]), Cell::Str("a;b".into()));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
