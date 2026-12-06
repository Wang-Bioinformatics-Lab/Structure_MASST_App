//! LifeMASST's tree viewer, tree_heatmap.html: the run's organisms as a tree with
//! each molecule's MASST (red) and Wikidata (blue) hits beside it, a second
//! heatmap with the organisms grouped by their MASST hits, and PhyloPic
//! silhouettes for the groups the hits fall in.
//!
//! The page is the template bin/assets/tree_viewer.html, which
//! bin/make_tree_heatmap.py fills on the command line. This fills it for the
//! server with the same content: the tree read, pruned and ladderized as
//! Biopython does it, the heatmap rows scaled as the script does (Pillow's
//! nearest neighbour when the page has more pixel rows than organisms, else the
//! most colourful organism of each pixel row), the grouped order from SciPy's
//! average linkage, and the silhouettes from the same cache. Only the molecule
//! drawings come from the Python worker, as RDKit draws them.

use anyhow::{anyhow, bail, Context, Result};
use base64::Engine;
use indexmap::IndexMap;
use serde_json::{json, Map, Value};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

use super::frame::{Cell, Frame};
use crate::pyfmt;

macro_rules! regex {
    ($re:literal) => {{
        static RE: std::sync::OnceLock<regex::Regex> = std::sync::OnceLock::new();
        RE.get_or_init(|| regex::Regex::new($re).expect("valid regex"))
    }};
}

/// The page, relative to the app's folder.
pub const TEMPLATE: &str = "bin/assets/tree_viewer.html";

// ---------------------------------------------------------------------------
// Colours and layout (those of the script and of LifeMASST's former Empress view)
// ---------------------------------------------------------------------------

const KINGDOM_HEX: [(&str, &str); 9] = [
    ("plantae", "#3a9e3a"),
    ("animalia", "#e06400"),
    ("fungi", "#9b59b6"),
    ("bacillati", "#2980b9"),
    ("pseudomonadati", "#1abc9c"),
    ("bacteria", "#2980b9"),
    ("protozoa", "#e74c3c"),
    ("chromista", "#f39c12"),
    ("fusobacteriati", "#8e44ad"),
];
const KINGDOM_DEFAULT_HEX: &str = "#aaaaaa";

/// Red, darkest for the most specific MASST match.
const MASST_HEX: [(&str, &str); 8] = [
    ("subspecies", "#ff0000"),
    ("species", "#cc0000"),
    ("genus", "#e05050"),
    ("family", "#eb8080"),
    ("order", "#f0a0a0"),
    ("class", "#f5c0c0"),
    ("phylum", "#fae0e0"),
    ("kingdom", "#fdf0f0"),
];

const WD_HEX: [(&str, &str); 7] = [
    ("species", "#0000cc"),
    ("genus", "#5050e0"),
    ("family", "#8080eb"),
    ("order", "#a0a0f0"),
    ("class", "#c0c0f5"),
    ("phylum", "#e0e0fa"),
    ("kingdom", "#f0f0fd"),
];

/// ColorBrewer Set1 + Dark2, extended: the colours of a strip's common values.
const CLASS_PALETTE: [&str; 23] = [
    "#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628", "#f781bf", "#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
    "#e6ab02", "#a6761d", "#666666", "#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3", "#fdb462", "#b3de69", "#fccde5",
];
const CLASS_DEFAULT_HEX: &str = "#cccccc";
/// An organism of the tree that is not in the merged table.
const LGRAY: [u8; 3] = [238, 238, 238];

/// The NCBI levels (column, short key, label), coarse to fine.
const LEVELS: [(&str, &str, &str); 7] = [
    ("NCBIKingdom", "k", "Kingdom"),
    ("NCBIPhylum", "p", "Phylum"),
    ("NCBIClass", "c", "Class"),
    ("NCBIOrder", "o", "Order"),
    ("NCBIFamily", "f", "Family"),
    ("NCBIGenus", "g", "Genus"),
    ("NCBISpecies", "s", "Species"),
];

const STRIP1: &str = "NCBIKingdom";
const STRIP2: &str = "NCBIClass";
/// Pixels per organism row (the page is never shorter than TREE_W / 2).
const ROW_H: f64 = 0.45;
const TREE_W: usize = 2000;
const STRIP_W: usize = 15;
const SPACER_W: usize = 40;
const PHYLO_W: usize = 120;
const COL_GAP: usize = 4;
const STRIP_GAP: usize = 3;

/// `_TAX_FINENESS`: kingdom 0 … subspecies 7, anything else -1.
fn fineness(level: &str) -> i64 {
    match level {
        "kingdom" => 0,
        "phylum" => 1,
        "class" => 2,
        "order" => 3,
        "family" => 4,
        "genus" => 5,
        "species" => 6,
        "subspecies" => 7,
        _ => -1,
    }
}

fn rgb(hex: &str) -> [u8; 3] {
    let h = hex.trim_start_matches('#');
    let p = |i: usize| h.get(i..i + 2).and_then(|s| u8::from_str_radix(s, 16).ok()).unwrap_or(0);
    [p(0), p(2), p(4)]
}

fn rgb_json(hex: &str) -> Value {
    let [r, g, b] = rgb(hex);
    json!([r, g, b])
}

fn lookup<'a>(table: &[(&'a str, &'a str)], key: &str) -> Option<&'a str> {
    table.iter().find(|(k, _)| *k == key).map(|(_, v)| *v)
}

/// `_normalize_ott`: "ott123", "OTT123" and "123" are all "ott123".
fn normalize(x: &str) -> Option<String> {
    if x.is_empty() {
        return None;
    }
    let s = x.trim();
    if let Some(m) = regex!(r"(?i)^ott(\d+)$").captures(s) {
        return Some(format!("ott{}", &m[1]));
    }
    if regex!(r"^\d+$").is_match(s) {
        return Some(format!("ott{s}"));
    }
    Some(s.to_string())
}

/// A taxon name worth showing: not empty and not a spelling of "missing".
fn named(s: &str) -> bool {
    !s.is_empty() && !matches!(s.to_lowercase().as_str(), "nan" | "na" | "none")
}

/// `_val`: a level as the heatmap reads it (lower case), None when missing.
fn val(c: Option<&Cell>) -> Option<String> {
    let c = c?;
    if c.is_na() {
        return None;
    }
    let s = c.py_str();
    let s = s.trim();
    if matches!(s, "" | "nan" | "NA" | "no_data" | "<NA>") {
        None
    } else {
        Some(s.to_lowercase())
    }
}

/// Text inside an SVG element, escaped as the script escapes it.
fn esc_text(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// `str.capitalize()`: the first letter upper case, the rest lower case.
fn capitalize(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        Some(f) => f.to_uppercase().chain(c.as_str().to_lowercase().chars()).collect(),
        None => String::new(),
    }
}

/// JSON for a `<script>` block: as `json.dumps` writes it, with "</" written
/// "<\/" so that no value (a molecule's name, say) can end the script.
fn script_json(v: &Value) -> String {
    pyfmt::json_dumps(v, false, false).replace("</", "<\\/")
}

// ---------------------------------------------------------------------------
// The merged table (merged_metadata.tsv, its first column the organisms' ids)
// ---------------------------------------------------------------------------

struct Meta {
    columns: Vec<String>,
    index: Vec<Cell>,
    rows: Vec<Vec<Cell>>,
    /// An id as the table writes it -> its (last) row, as `df[col].to_dict()` finds it.
    row_of: HashMap<String, usize>,
}

impl Meta {
    fn read(path: &Path) -> Result<Meta> {
        let f = Frame::read_tsv(path, None)?;
        if f.columns.is_empty() {
            bail!("{} has no columns", path.display());
        }
        let columns = f.columns[1..].to_vec();
        let mut index = Vec::with_capacity(f.rows.len());
        let mut rows = Vec::with_capacity(f.rows.len());
        for mut r in f.rows {
            let rest = r.split_off(1);
            index.push(r.pop().unwrap_or(Cell::Na));
            rows.push(rest);
        }
        let mut row_of = HashMap::new();
        for (i, c) in index.iter().enumerate() {
            if let Cell::Str(s) = c {
                row_of.insert(s.clone(), i);
            }
        }
        Ok(Meta { columns, index, rows, row_of })
    }

    fn col(&self, name: &str) -> Option<usize> {
        self.columns.iter().position(|c| c == name)
    }

    fn row(&self, ott: Option<&str>) -> Option<usize> {
        ott.and_then(|o| self.row_of.get(o).copied())
    }

    fn at(&self, ott: Option<&str>, col: Option<usize>) -> Option<&Cell> {
        Some(&self.rows[self.row(ott)?][col?])
    }

    /// `df[col].to_dict().get(ott, "")` printed with `str(... or "")`.
    fn text(&self, ott: Option<&str>, col: Option<usize>) -> String {
        self.at(ott, col).map(Cell::py_str).unwrap_or_default()
    }

    /// The ids of the table as the script compares them with the tree's names.
    fn normalized_ids(&self) -> Vec<Option<String>> {
        self.index.iter().map(|c| normalize(&c.py_str())).collect()
    }
}

/// A molecule: its MASST column (masstFlexibleMatch_<name>) and Wikidata column.
#[derive(Clone, Debug, PartialEq)]
struct Pair {
    suf: String,
    fc: String,
    wc: Option<String>,
}

/// `_get_pairs`: the molecules in the order of the table's columns.
fn get_pairs(meta: &Meta) -> Vec<Pair> {
    let wd: HashMap<&str, &str> = meta.columns.iter().filter_map(|c| c.strip_prefix("wd_").map(|s| (s, c.as_str()))).collect();
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for c in &meta.columns {
        if let Some(suf) = c.strip_prefix("masstFlexibleMatch_") {
            if seen.insert(suf.to_string()) {
                out.push(Pair { suf: suf.to_string(), fc: c.clone(), wc: wd.get(suf).map(|s| s.to_string()) });
            }
        }
    }
    out
}

/// `_display`: a column's molecule name, at most 32 characters.
fn display(col: &str) -> String {
    let mut s = col;
    for pre in ["masstFlexibleMatch_", "wd_"] {
        if let Some(rest) = s.strip_prefix(pre) {
            s = rest;
            break;
        }
    }
    let s = regex!(r"(?i)^(db|nodb|iso|co|st|an)_").replace(s, "").into_owned();
    if s.chars().count() <= 32 {
        s
    } else {
        s.chars().take(31).collect::<String>() + "…"
    }
}

/// `_order_from_molecules`: the molecules in the order the input file lists them
/// (None when there is no usable file).
fn order_from_molecules(pairs: &[Pair], molecules: Option<&Path>) -> Option<Vec<Pair>> {
    let path = molecules?;
    if !path.exists() {
        return None;
    }
    let f = Frame::read_tsv(path, None).ok()?;
    let c = f.col("name")?;
    let key = |name: &str| regex!(r"[\s\W]+").replace_all(name, "_").trim_matches('_').to_string();
    let mut rank: HashMap<String, usize> = HashMap::new();
    for r in &f.rows {
        let name = r[c].py_str();
        for form in [name.clone(), key(&name)] {
            if !form.is_empty() && !rank.contains_key(&form) {
                let n = rank.len();
                rank.insert(form, n);
            }
        }
    }
    if rank.is_empty() {
        return None;
    }
    let rank_of = |p: &Pair| rank.get(&p.suf).or_else(|| rank.get(&key(&p.suf))).copied();
    let (mut known, rest): (Vec<Pair>, Vec<Pair>) = pairs.iter().cloned().partition(|p| rank_of(p).is_some());
    known.sort_by_key(|p| rank_of(p).unwrap_or(0));
    known.extend(rest);
    Some(known)
}

/// `_reorder_by_animalia`: without an input file, molecules that hit the same
/// animals next to each other.
fn reorder_by_animalia(meta: &Meta, pairs: Vec<Pair>) -> Vec<Pair> {
    let Some(kc) = meta.col("NCBIKingdom") else { return pairs };
    if pairs.len() < 2 {
        return pairs;
    }
    let anim: Vec<usize> = (0..meta.rows.len()).filter(|&r| matches!(&meta.rows[r][kc], Cell::Str(s) if s.to_lowercase() == "animalia")).collect();
    let cols: Vec<usize> = pairs.iter().filter_map(|p| meta.col(&p.fc)).collect();
    if anim.len() < 2 || cols.len() < 2 || cols.len() != pairs.len() {
        return pairs;
    }
    let words = anim.len().div_ceil(64);
    let rows: Vec<Vec<u64>> = cols
        .iter()
        .map(|&c| {
            let mut bits = vec![0u64; words];
            for (k, &r) in anim.iter().enumerate() {
                if !meta.rows[r][c].is_na() {
                    bits[k / 64] |= 1 << (k % 64);
                }
            }
            bits
        })
        .collect();
    let valid: Vec<usize> = (0..rows.len()).filter(|&i| rows[i].iter().any(|w| *w != 0)).collect();
    if valid.len() < 2 {
        return pairs;
    }
    let order = average_linkage_order(&valid.iter().map(|&i| rows[i].clone()).collect::<Vec<_>>());
    let mut full: Vec<usize> = order.into_iter().map(|k| valid[k]).collect();
    full.extend((0..rows.len()).filter(|i| !valid.contains(i)));
    full.into_iter().map(|i| pairs[i].clone()).collect()
}

/// `_build_strip_colormap`: colours for the values of a lineage column.
struct StripMap {
    /// (value, colour): the kingdoms' fixed colours, else the values found for
    /// at least 4 organisms, sorted, in the palette's colours.
    colors: Vec<(String, String)>,
    /// The other values, lower case and sorted.
    rare: Vec<String>,
    def_hex: &'static str,
}

impl StripMap {
    fn of(meta: &Meta, col: &str) -> StripMap {
        let Some(c) = meta.col(col) else {
            return StripMap { colors: Vec::new(), rare: Vec::new(), def_hex: KINGDOM_DEFAULT_HEX };
        };
        if col == "NCBIKingdom" {
            return StripMap { colors: KINGDOM_HEX.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect(), rare: Vec::new(), def_hex: KINGDOM_DEFAULT_HEX };
        }
        // organisms per value (pandas' groupby().nunique(): missing values form no group)
        let mut groups: HashMap<String, HashSet<String>> = HashMap::new();
        for (r, row) in meta.rows.iter().enumerate() {
            if row[c].is_na() {
                continue;
            }
            let ids = groups.entry(row[c].py_str()).or_default();
            if !meta.index[r].is_na() {
                ids.insert(meta.index[r].py_str());
            }
        }
        let mut common: Vec<String> = groups.iter().filter(|(_, ids)| ids.len() >= 4).map(|(v, _)| v.clone()).collect();
        common.sort();
        let rare: BTreeSet<String> = groups.iter().filter(|(_, ids)| ids.len() < 4).map(|(v, _)| v.to_lowercase()).collect();
        StripMap {
            colors: common.into_iter().enumerate().map(|(i, v)| (v, CLASS_PALETTE[i % CLASS_PALETTE.len()].to_string())).collect(),
            rare: rare.into_iter().collect(),
            def_hex: CLASS_DEFAULT_HEX,
        }
    }

    /// {value lower case: [r, g, b]}.
    fn rgb_json(&self) -> Value {
        let mut m = Map::new();
        for (k, v) in &self.colors {
            m.insert(k.to_lowercase(), rgb_json(v));
        }
        Value::Object(m)
    }

    fn hex_json(&self) -> Value {
        let mut m = Map::new();
        for (k, v) in &self.colors {
            m.insert(k.to_lowercase(), json!(v));
        }
        Value::Object(m)
    }

    /// The colour of each value for the heatmap.
    fn paint(&self, col: Option<usize>) -> Paint {
        Paint {
            col,
            colors: self.colors.iter().map(|(k, v)| (k.to_lowercase(), rgb(v))).collect(),
            rare: self.rare.iter().cloned().collect(),
            def: rgb(self.def_hex),
        }
    }
}

struct Paint {
    col: Option<usize>,
    colors: HashMap<String, [u8; 3]>,
    rare: HashSet<String>,
    def: [u8; 3],
}

// ---------------------------------------------------------------------------
// The tree: Newick read as Biopython reads it (Bio.Phylo.NewickIO), pruned as
// Bio.Phylo prunes it
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Default)]
struct Clade {
    name: Option<String>,
    length: Option<f64>,
    children: Vec<usize>,
    parent: Option<usize>,
}

#[derive(Debug)]
struct Tree {
    nodes: Vec<Clade>,
    root: usize,
}

/// Biopython's `_parse_confidence` succeeds: digits, or what `float()` reads.
fn is_confidence(s: &str) -> bool {
    let t = s.trim();
    if t.is_empty() {
        return false;
    }
    if t.chars().all(|c| c.is_ascii_digit()) {
        return true;
    }
    let plain = if t.contains('_') && regex!(r"^[+-]?[0-9]+(_[0-9]+)*(\.[0-9]+(_[0-9]+)*)?([eE][+-]?[0-9]+(_[0-9]+)*)?$").is_match(t) { t.replace('_', "") } else { t.to_string() };
    let lower = plain.to_lowercase();
    let body = lower.trim_start_matches(['+', '-']);
    matches!(body, "inf" | "infinity" | "nan") || regex!(r"^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$").is_match(&plain)
}

impl Tree {
    /// `Bio.Phylo.read(path, "newick")`.
    fn parse(text: &str) -> Result<Tree> {
        // the reader joins lines, each right-stripped, up to the first ending in ';'
        let mut buf = String::new();
        for line in text.split('\n') {
            buf.push_str(line.trim_end());
            if buf.ends_with(';') {
                break;
            }
        }
        struct P {
            nodes: Vec<Clade>,
            pending: Vec<Option<usize>>,
        }
        impl P {
            fn new_clade(&mut self, parent: Option<usize>) -> usize {
                self.nodes.push(Clade::default());
                self.pending.push(parent);
                self.nodes.len() - 1
            }
            /// `process_clade`: a numeric name of an inner clade is its support
            /// value, not a name; the clade joins its parent.
            fn process(&mut self, c: usize) -> Option<usize> {
                let numeric = !self.nodes[c].children.is_empty() && self.nodes[c].name.as_deref().is_some_and(|n| !n.is_empty() && is_confidence(n));
                if numeric {
                    self.nodes[c].name = None;
                }
                let parent = self.pending[c].take()?;
                self.nodes[parent].children.push(c);
                Some(parent)
            }
        }
        let token = regex!(r"\(|\)|[^\s()\[\]':;,]+|:[ ]?[+-]?[0-9]*\.?[0-9]+(?:[eE][+-]?[0-9]+)?|,|\[(?:\\.|[^\]])*\]|'(?:\\.|[^'])*'|;|\n");
        let mut p = P { nodes: Vec::new(), pending: Vec::new() };
        let mut root = p.new_clade(None);
        let mut current = root;
        let (mut open, mut close) = (0usize, 0usize);
        for m in token.find_iter(buf.trim()) {
            let t = m.as_str();
            if t.starts_with('\'') {
                let name = &mut p.nodes[current].name;
                match name {
                    Some(n) if !n.is_empty() => n.push_str(&t[..t.len() - 1]),
                    _ => *name = Some(t[1..t.len() - 1].to_string()),
                }
            } else if t.starts_with('[') || t == "\n" {
                // comments are no support values here
            } else if t == "(" {
                current = p.new_clade(Some(current));
                open += 1;
            } else if t == "," {
                if current == root {
                    root = p.new_clade(None);
                    p.pending[current] = Some(root);
                }
                let parent = p.process(current).ok_or_else(|| anyhow!("Parenthesis mismatch."))?;
                current = p.new_clade(Some(parent));
            } else if t == ")" {
                current = p.process(current).ok_or_else(|| anyhow!("Parenthesis mismatch."))?;
                close += 1;
            } else if t == ";" {
                break;
            } else if let Some(v) = t.strip_prefix(':') {
                p.nodes[current].length = Some(v.trim().parse::<f64>().with_context(|| format!("branch length {t:?}"))?);
            } else {
                p.nodes[current].name = Some(t.to_string());
            }
        }
        if open != close {
            bail!("Mismatch, {open} open vs {close} close parentheses.");
        }
        p.process(current);
        p.process(root);
        let mut nodes = p.nodes;
        for i in 0..nodes.len() {
            for k in 0..nodes[i].children.len() {
                let c = nodes[i].children[k];
                nodes[c].parent = Some(i);
            }
        }
        Ok(Tree { nodes, root })
    }

    fn preorder(&self) -> Vec<usize> {
        let mut out = Vec::new();
        let mut stack = vec![self.root];
        while let Some(c) = stack.pop() {
            out.push(c);
            stack.extend(self.nodes[c].children.iter().rev());
        }
        out
    }

    fn terminals(&self) -> Vec<usize> {
        self.preorder().into_iter().filter(|&c| self.nodes[c].children.is_empty()).collect()
    }

    /// `Tree.prune(target)` of Biopython 1.88: the tip goes, and a clade left
    /// with one child gives way to it (the child's branch gets the clade's length;
    /// at the root the child becomes the root).
    fn prune(&mut self, target: usize) {
        let Some(parent) = self.nodes[target].parent else { return };
        let at_root = parent == self.root;
        if let Some(pos) = self.nodes[parent].children.iter().position(|&c| c == target) {
            self.nodes[parent].children.remove(pos);
        }
        self.nodes[target].parent = None;
        if self.nodes[parent].children.len() != 1 {
            return;
        }
        let child = self.nodes[parent].children[0];
        if let Some(bl) = self.nodes[child].length {
            self.nodes[child].length = Some(bl + self.nodes[parent].length.unwrap_or(0.0));
        }
        if at_root {
            self.root = child;
            self.nodes[child].parent = None;
        } else if let Some(grand) = self.nodes[parent].parent {
            if let Some(i) = self.nodes[grand].children.iter().position(|&c| c == parent) {
                self.nodes[grand].children[i] = child;
            }
            self.nodes[child].parent = Some(grand);
            self.nodes[parent].children.clear();
            self.nodes[parent].parent = None;
        }
    }

    /// `_ladderize`: every clade's children sorted by their number of tips, then
    /// by the first of their tips' names (smaller clades first).
    fn ladderize(&mut self) {
        let order = self.preorder();
        let mut count = vec![0usize; self.nodes.len()];
        let mut first: Vec<Option<String>> = vec![None; self.nodes.len()];
        for &c in order.iter().rev() {
            if self.nodes[c].children.is_empty() {
                count[c] = 1;
                first[c] = self.nodes[c].name.clone().filter(|n| !n.is_empty());
                continue;
            }
            let mut children = self.nodes[c].children.clone();
            children.sort_by(|&a, &b| (count[a], first[a].as_deref().unwrap_or("")).cmp(&(count[b], first[b].as_deref().unwrap_or(""))));
            count[c] = children.iter().map(|&k| count[k]).sum();
            first[c] = children.iter().filter_map(|&k| first[k].clone()).min();
            self.nodes[c].children = children;
        }
    }

    /// `_layout`: each clade's depth (x, the branch lengths from the root, or the
    /// number of branches when they are all zero) and row (y: a tip's index, a
    /// clade midway between its first and last child), the tips in order, and
    /// the deepest x.
    fn layout(&self) -> (Vec<usize>, Vec<f64>, Vec<f64>, f64) {
        let order = self.preorder();
        let depths = |unit: bool| {
            let mut x = vec![0f64; self.nodes.len()];
            x[self.root] = self.nodes[self.root].length.unwrap_or(0.0);
            for &c in &order {
                for &k in &self.nodes[c].children {
                    x[k] = x[c] + if unit { 1.0 } else { self.nodes[k].length.unwrap_or(0.0) };
                }
            }
            let max = order.iter().map(|&c| x[c]).fold(f64::NEG_INFINITY, f64::max);
            (x, max)
        };
        let (mut x, mut max_x) = depths(false);
        if max_x == 0.0 {
            (x, max_x) = depths(true);
            if max_x == 0.0 {
                max_x = 1.0;
            }
        }
        let tips: Vec<usize> = order.iter().copied().filter(|&c| self.nodes[c].children.is_empty()).collect();
        let mut y = vec![0f64; self.nodes.len()];
        for (i, &t) in tips.iter().enumerate() {
            y[t] = i as f64;
        }
        for &c in order.iter().rev() {
            let ch = &self.nodes[c].children;
            if !ch.is_empty() {
                let lo = ch.iter().map(|&k| y[k]).fold(f64::INFINITY, f64::min);
                let hi = ch.iter().map(|&k| y[k]).fold(f64::NEG_INFINITY, f64::max);
                y[c] = (lo + hi) / 2.0;
            }
        }
        (tips, x, y, max_x)
    }

    /// `_tree_to_json`: {"x", "i"} per tip, {"x", "id", "ch"} per clade, for the
    /// page's own layouts.
    fn json(&self, x: &[f64], max_x: f64) -> String {
        let mut out = String::new();
        let (mut leaf, mut node) = (0usize, 0usize);
        let mut stack: Vec<(usize, usize)> = Vec::new();
        let mut open = |c: usize, out: &mut String, stack: &mut Vec<(usize, usize)>| {
            let xf = pyfmt::repr(pyfmt::round(x[c] / max_x, 6));
            if self.nodes[c].children.is_empty() {
                let _ = write!(out, "{{\"x\": {xf}, \"i\": {leaf}}}");
                leaf += 1;
            } else {
                let _ = write!(out, "{{\"x\": {xf}, \"id\": {node}, \"ch\": [");
                node += 1;
                stack.push((c, 0));
            }
        };
        open(self.root, &mut out, &mut stack);
        while let Some(top) = stack.last_mut() {
            let (c, k) = *top;
            if k < self.nodes[c].children.len() {
                top.1 += 1;
                if k > 0 {
                    out.push_str(", ");
                }
                open(self.nodes[c].children[k], &mut out, &mut stack);
            } else {
                out.push_str("]}");
                stack.pop();
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------
// SciPy's average linkage (nearest-neighbour chain), for the grouped heatmap
// ---------------------------------------------------------------------------

/// `leaves_list(linkage(pdist(rows, "jaccard"), "average"))`: the rows (bit
/// sets) in the order of their dendrogram. The merges follow SciPy's
/// nearest-neighbour chain, so rows at equal distances come out in SciPy's order.
fn average_linkage_order(rows: &[Vec<u64>]) -> Vec<usize> {
    average_linkage(rows, &vec![1; rows.len()])
}

/// Average linkage of clusters that start with these sizes (each row standing
/// for `sizes[i]` identical rows), in SciPy's way; their order in the dendrogram.
fn average_linkage(rows: &[Vec<u64>], sizes: &[usize]) -> Vec<usize> {
    let n = rows.len();
    if n < 2 {
        return (0..n).collect();
    }
    let at = |i: usize, j: usize| -> usize {
        let (a, b) = if i < j { (i, j) } else { (j, i) };
        n * a - a * (a + 1) / 2 + (b - a - 1)
    };
    let mut d = vec![0f64; n * (n - 1) / 2];
    for i in 0..n {
        for j in i + 1..n {
            let (mut num, mut den) = (0u32, 0u32);
            for (a, b) in rows[i].iter().zip(&rows[j]) {
                num += (a ^ b).count_ones();
                den += (a | b).count_ones();
            }
            d[at(i, j)] = if den == 0 { 0.0 } else { num as f64 / den as f64 };
        }
    }
    let mut size = sizes.to_vec();
    let mut chain: Vec<usize> = Vec::with_capacity(n);
    let mut merges: Vec<(usize, usize, f64)> = Vec::with_capacity(n - 1);
    for _ in 0..n - 1 {
        if chain.is_empty() {
            chain.push((0..n).find(|&i| size[i] > 0).expect("a cluster is left"));
        }
        let (x, y, dist) = loop {
            let x = chain[chain.len() - 1];
            let (mut y, mut current) = if chain.len() > 1 {
                let y = chain[chain.len() - 2];
                (y, d[at(x, y)])
            } else {
                (usize::MAX, f64::INFINITY)
            };
            for i in 0..n {
                if size[i] == 0 || i == x {
                    continue;
                }
                let di = d[at(x, i)];
                if di < current {
                    current = di;
                    y = i;
                }
            }
            if chain.len() > 1 && y == chain[chain.len() - 2] {
                break (x, y, current);
            }
            chain.push(y);
        };
        chain.truncate(chain.len() - 2);
        let (x, y) = if x > y { (y, x) } else { (x, y) };
        let (nx, ny) = (size[x], size[y]);
        merges.push((x, y, dist));
        size[x] = 0;
        size[y] = nx + ny;
        for i in 0..n {
            if size[i] == 0 || i == y {
                continue;
            }
            d[at(i, y)] = (nx as f64 * d[at(i, x)] + ny as f64 * d[at(i, y)]) / (nx + ny) as f64;
        }
    }
    // sorted by distance (stable), then labelled as SciPy labels them
    let mut order: Vec<usize> = (0..merges.len()).collect();
    order.sort_by(|&a, &b| merges[a].2.total_cmp(&merges[b].2));
    let mut parent: Vec<usize> = (0..2 * n - 1).collect();
    let find = |parent: &mut Vec<usize>, mut x: usize| {
        let mut p = x;
        while parent[x] != x {
            x = parent[x];
        }
        while parent[p] != x {
            let q = parent[p];
            parent[p] = x;
            p = q;
        }
        x
    };
    let mut kids: Vec<(usize, usize)> = Vec::with_capacity(n - 1);
    for (k, &m) in order.iter().enumerate() {
        let (a, b, _) = merges[m];
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        kids.push((ra.min(rb), ra.max(rb)));
        parent[ra] = n + k;
        parent[rb] = n + k;
    }
    let mut out = Vec::with_capacity(n);
    let mut stack = vec![2 * n - 2];
    while let Some(c) = stack.pop() {
        if c < n {
            out.push(c);
        } else {
            let (a, b) = kids[c - n];
            stack.push(b);
            stack.push(a);
        }
    }
    out
}

/// Up to this many tips with MASST hits the grouped order is SciPy's own, whose
/// distance matrix grows with the square of their number (6,000 tips: 144 MB).
const EXACT_ROWS: usize = 6000;

/// `_cluster_leaf_order`: the tips grouped by which molecules MASST found in
/// them; tips without a MASST hit follow in tree order.
///
/// With more than EXACT_ROWS tips with hits (a big tree whose hits reach a
/// whole class, as a fish tree's often do), tips with the same hits form one
/// group, in tree order, and the groups are ordered by the same average
/// linkage, each weighted by its number of tips: the order SciPy's has between
/// such groups, without its matrix (which takes 0.5 GB for 11,000 tips).
fn cluster_leaf_order(tips: &[Option<String>], meta: &Meta, cols: &[usize]) -> Vec<usize> {
    let n = tips.len();
    if cols.is_empty() || n < 2 {
        return (0..n).collect();
    }
    let words = cols.len().div_ceil(64);
    let mut valid = Vec::new();
    let mut zero = Vec::new();
    let mut bits = Vec::new();
    for (i, t) in tips.iter().enumerate() {
        let mut b = vec![0u64; words];
        if let Some(r) = meta.row(t.as_deref()) {
            for (j, &c) in cols.iter().enumerate() {
                if !meta.rows[r][c].is_na() {
                    b[j / 64] |= 1 << (j % 64);
                }
            }
        }
        if b.iter().any(|w| *w != 0) {
            valid.push(i);
            bits.push(b);
        } else {
            zero.push(i);
        }
    }
    if valid.len() < 2 {
        return (0..n).collect();
    }
    let mut out: Vec<usize> = if valid.len() <= EXACT_ROWS {
        average_linkage_order(&bits).into_iter().map(|k| valid[k]).collect()
    } else {
        let mut groups: IndexMap<Vec<u64>, Vec<usize>> = IndexMap::new();
        for (k, b) in bits.into_iter().enumerate() {
            groups.entry(b).or_default().push(valid[k]);
        }
        let patterns: Vec<Vec<u64>> = groups.keys().cloned().collect();
        let order: Vec<usize> = if patterns.len() <= EXACT_ROWS {
            average_linkage(&patterns, &groups.values().map(Vec::len).collect::<Vec<_>>())
        } else {
            // too many different patterns to cluster: by pattern, most hits first
            let mut o: Vec<usize> = (0..patterns.len()).collect();
            o.sort_by(|&a, &b| patterns[b].iter().rev().cmp(patterns[a].iter().rev()));
            o
        };
        order.into_iter().flat_map(|p| groups[p].clone()).collect()
    };
    out.extend(zero);
    out
}

// ---------------------------------------------------------------------------
// The heatmap image
// ---------------------------------------------------------------------------

struct Columns {
    fc: Option<usize>,
    wc: Option<usize>,
}

/// `_build_png`: one pixel row per tip (strip 1 | strip 2 | MASST, Wikidata per
/// molecule), scaled to `display_h` rows, as PNG. Returns (PNG, width, height).
fn heatmap(tips: &[Option<String>], meta: &Meta, cols: &[Columns], cell_w: usize, display_h: usize, s1: &Paint, s2: &Paint) -> (Vec<u8>, usize, usize) {
    let total_w = 2 * (STRIP_W + STRIP_GAP) + cols.len() * (cell_w * 2 + COL_GAP);
    let n = tips.len();
    let mut img = vec![[255u8; 3]; n * total_w];
    for (i, ott) in tips.iter().enumerate() {
        let row = &mut img[i * total_w..(i + 1) * total_w];
        let Some(r) = meta.row(ott.as_deref()) else {
            row.fill(LGRAY);
            continue;
        };
        let cell = |c: Option<usize>| c.map(|c| &meta.rows[r][c]);
        let v1 = val(cell(s1.col)).unwrap_or_default();
        row[..STRIP_W].fill(s1.colors.get(&v1).copied().unwrap_or(s1.def));
        let c2 = match val(cell(s2.col)) {
            Some(v) if !s2.rare.contains(&v) => s2.colors.get(&v).copied().unwrap_or(s2.def),
            _ => s2.def,
        };
        row[STRIP_W + STRIP_GAP..2 * STRIP_W + STRIP_GAP].fill(c2);
        for (j, p) in cols.iter().enumerate() {
            let x0 = 2 * (STRIP_W + STRIP_GAP) + j * (cell_w * 2 + COL_GAP);
            if let Some(c) = val(cell(p.fc)).and_then(|v| lookup(&MASST_HEX, &v)) {
                row[x0..x0 + cell_w].fill(rgb(c));
            }
            if let Some(c) = val(cell(p.wc)).and_then(|v| lookup(&WD_HEX, &v)) {
                row[x0 + cell_w..x0 + 2 * cell_w].fill(rgb(c));
            }
        }
    }
    let h = display_h.max(1);
    let mut out: Vec<[u8; 3]> = Vec::with_capacity(h * total_w);
    if h >= n {
        // more pixel rows than tips: Pillow's nearest neighbour, which steps
        // through the source rows by adding n / h up
        let step = n as f64 / h as f64;
        let mut yo = step * 0.5;
        for _ in 0..h {
            let src = (yo as usize).min(n - 1);
            out.extend_from_slice(&img[src * total_w..(src + 1) * total_w]);
            yo += step;
        }
    } else {
        // fewer: each pixel row shows the darkest (most colourful) of its tips
        // per column, so that no hit falls between two pixel rows
        for oy in 0..h {
            let start = ((oy * n) as f64 / h as f64) as usize;
            let end = ((((oy + 1) * n) as f64 / h as f64).ceil() as usize).max(start + 1).min(n);
            for x in 0..total_w {
                let mut best = img[start * total_w + x];
                let mut best_sum: u32 = best.iter().map(|&v| v as u32).sum();
                for k in start + 1..end {
                    let p = img[k * total_w + x];
                    let s: u32 = p.iter().map(|&v| v as u32).sum();
                    if s < best_sum {
                        best = p;
                        best_sum = s;
                    }
                }
                out.push(best);
            }
        }
    }
    (png_rgb(&out, total_w, h), total_w, h)
}

/// An 8-bit RGB PNG (each row filtered against the one above, which costs
/// nothing for the repeated rows of a scaled-up heatmap).
fn png_rgb(pixels: &[[u8; 3]], width: usize, height: usize) -> Vec<u8> {
    fn chunk(out: &mut Vec<u8>, kind: &[u8; 4], data: &[u8]) {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        out.extend_from_slice(kind);
        out.extend_from_slice(data);
        let mut crc = crc32fast::Hasher::new();
        crc.update(kind);
        crc.update(data);
        out.extend_from_slice(&crc.finalize().to_be_bytes());
    }
    let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut ihdr = Vec::with_capacity(13);
    ihdr.extend_from_slice(&(width as u32).to_be_bytes());
    ihdr.extend_from_slice(&(height as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(&mut out, b"IHDR", &ihdr);
    let stride = width * 3;
    let raw: Vec<u8> = pixels.iter().flat_map(|p| p.iter().copied()).collect();
    let mut rows = Vec::with_capacity((stride + 1) * height);
    for y in 0..height {
        rows.push(2); // Up
        for x in 0..stride {
            let above = if y > 0 { raw[(y - 1) * stride + x] } else { 0 };
            rows.push(raw[y * stride + x].wrapping_sub(above));
        }
    }
    let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(&rows).expect("compressing in memory");
    chunk(&mut out, b"IDAT", &z.finish().expect("compressing in memory"));
    chunk(&mut out, b"IEND", &[]);
    out
}

// ---------------------------------------------------------------------------
// PhyloPic: which groups get a silhouette, and the silhouettes
// ---------------------------------------------------------------------------

const PHYLOPIC: &str = "https://api.phylopic.org";
/// "PhyloPic has no public-domain silhouette for this taxon" is asked again after this long.
const PHYLOPIC_NONE_DAYS: u64 = 30;
const PHYLOPIC_PARALLEL: usize = 6;
const PUBLIC_DOMAIN: [&str; 2] = ["https://creativecommons.org/publicdomain/zero/1.0/", "https://creativecommons.org/publicdomain/mark/1.0/"];
/// Search terms for broad or often mistaken taxa.
const PHYLOPIC_NAMES: [(&str, &str); 9] = [
    ("animalia", "Vertebrata"),
    ("plantae", "arabidopsis"),
    ("fungi", "Ascomycota"),
    ("bacteria", "Bacteria"),
    ("bacillati", "Bacteria"),
    ("pseudomonadati", "Pseudomonas"),
    ("chromista", "Diatom"),
    ("protozoa", "Amoeba"),
    ("fusobacteriati", "Fusobacterium"),
];

#[derive(Clone, Debug)]
struct Group {
    label: String,
    lookup: String,
    leaves: Vec<usize>,
    level: &'static str,
    lv: usize,
}

#[derive(Default)]
struct TaxInfo {
    all: Vec<usize>,
    hits: Vec<usize>,
}

/// A tip's MASST and Wikidata levels for one molecule (`leaf_hits` of the script).
struct Hit {
    j: usize,
    mv: Option<String>,
    wv: Option<String>,
    tt: String,
    fr: Option<Value>,
}

/// `_select_phylopic_groups`: at most `n_max` taxa to mark with a silhouette,
/// each as coarse as the share of its tips with MASST hits allows. Taxa are
/// visited in sorted order where the script's order was that of a Python set.
fn select_groups(meta: &Meta, tips: &[Option<String>], hits: &[Vec<Hit>], n_max: usize) -> Vec<Group> {
    const KINGDOM_MIN_LEAF: usize = 20;
    const DENSITY: f64 = 0.80;
    let is_hit: Vec<bool> = hits.iter().map(|h| h.iter().any(|x| x.mv.is_some())).collect();
    if !is_hit.iter().any(|&b| b) {
        return Vec::new();
    }
    let ids = meta.normalized_ids();
    let ldicts: Vec<HashMap<String, String>> = LEVELS
        .iter()
        .map(|(col, _, _)| {
            let mut d = HashMap::new();
            if let Some(c) = meta.col(col) {
                for (r, row) in meta.rows.iter().enumerate() {
                    let s = row[c].py_str();
                    let s = s.trim();
                    if named(s) {
                        if let Some(k) = ids[r].clone().filter(|k| !k.is_empty()) {
                            d.insert(k, s.to_string());
                        }
                    }
                }
            }
            d
        })
        .collect();
    let get = |lv: usize, i: usize| -> &str { tips[i].as_deref().and_then(|o| ldicts[lv].get(o)).map(|s| s.trim()).unwrap_or("") };
    let parent_taxon = |leaf: usize, lv: usize| -> Option<String> {
        let t = get(lv, leaf);
        named(t).then(|| t.to_string())
    };

    // kingdoms with fewer than 20 tips stay out
    let mut kingdoms: HashMap<&str, usize> = HashMap::new();
    for i in 0..tips.len() {
        let k = get(0, i);
        if !k.is_empty() {
            *kingdoms.entry(k).or_default() += 1;
        }
    }
    let small: HashSet<&str> = kingdoms.iter().filter(|(_, &n)| n < KINGDOM_MIN_LEAF).map(|(k, _)| *k).collect();
    let mut info: HashMap<(usize, String), TaxInfo> = HashMap::new();
    for i in 0..tips.len() {
        if small.contains(get(0, i)) {
            continue;
        }
        for lv in 0..LEVELS.len() {
            let t = get(lv, i);
            if t.is_empty() {
                continue;
            }
            let e = info.entry((lv, t.to_string())).or_default();
            e.all.push(i);
            if is_hit[i] {
                e.hits.push(i);
            }
        }
    }

    // 1. a group per hit, at the level of its most specific MASST match
    let mut groups: BTreeSet<(usize, String)> = BTreeSet::new();
    for i in (0..tips.len()).filter(|&i| is_hit[i]) {
        if small.contains(get(0, i)) {
            continue;
        }
        let best = hits[i].iter().filter_map(|h| h.mv.as_deref()).map(fineness).max().unwrap_or(-1);
        if best < 0 {
            continue;
        }
        for lv in (0..=(best.min(6) as usize)).rev() {
            let t = get(lv, i);
            if named(t) {
                groups.insert((lv, t.to_string()));
                break;
            }
        }
    }
    if groups.is_empty() {
        return Vec::new();
    }

    // 2. each group one level coarser while its parent is dense in hits
    let mut expanded: BTreeSet<(usize, String)> = BTreeSet::new();
    for (lv, taxon) in &groups {
        let (mut cl, mut ct) = (*lv, taxon.clone());
        while cl > 0 {
            let Some(inf) = info.get(&(cl, ct.clone())).filter(|i| !i.all.is_empty()) else { break };
            let pl = cl - 1;
            let Some(pt) = parent_taxon(inf.all[0], pl) else { break };
            let Some(pinf) = info.get(&(pl, pt.clone())).filter(|i| !i.all.is_empty()) else { break };
            let cur_density = inf.hits.len() as f64 / inf.all.len() as f64;
            let par_density = pinf.hits.len() as f64 / pinf.all.len() as f64;
            if par_density < DENSITY {
                break;
            }
            let cur_hits = inf.hits.len() as i64;
            let new_hits = pinf.hits.len() as i64 - cur_hits;
            if (new_hits as f64) < 0.20 * cur_hits as f64 {
                let same_leaves = pinf.all.len() == inf.all.len();
                let exception = new_hits >= 1 && (cur_density - par_density) <= 0.05;
                if !same_leaves && !exception {
                    break;
                }
            }
            if pl == 0 && (cur_hits as f64) < 0.05 * pinf.hits.len() as f64 {
                break;
            }
            cl = pl;
            ct = pt;
        }
        expanded.insert((cl, ct));
    }
    let mut groups = expanded;

    // 3-4. while there are too many, the move one level up that adds the fewest
    // tips without hits, preferring moves onto an existing group
    let max_iters = groups.len() * (LEVELS.len() + 1);
    for _ in 0..max_iters {
        if groups.len() <= n_max {
            break;
        }
        let mut best: Option<((usize, String), (usize, String))> = None;
        let mut best_reduces = false;
        let mut best_cost = f64::INFINITY;
        for (lv, taxon) in &groups {
            if *lv == 0 {
                continue;
            }
            let Some(inf) = info.get(&(*lv, taxon.clone())).filter(|i| !i.all.is_empty()) else { continue };
            let pl = lv - 1;
            let Some(pt) = parent_taxon(inf.all[0], pl) else { continue };
            let Some(pinf) = info.get(&(pl, pt.clone())).filter(|i| !i.all.is_empty()) else { continue };
            let non_hit = 1.0 - pinf.hits.len() as f64 / pinf.all.len() as f64;
            let reduces = groups.contains(&(pl, pt.clone()));
            if !reduces && pl == 0 {
                continue;
            }
            if (reduces && !best_reduces) || (reduces == best_reduces && non_hit < best_cost) {
                best = Some(((*lv, taxon.clone()), (pl, pt)));
                best_reduces = reduces;
                best_cost = non_hit;
            }
        }
        let Some((from, to)) = best else { break };
        groups.remove(&from);
        groups.insert(to);
    }

    let mut result: Vec<Group> = groups
        .into_iter()
        .map(|(lv, taxon)| {
            let leaves = info.get(&(lv, taxon.clone())).map(|i| if i.all.is_empty() { i.hits.clone() } else { i.all.clone() }).unwrap_or_default();
            let lookup = lookup(&PHYLOPIC_NAMES, &taxon.to_lowercase()).map(str::to_string).unwrap_or_else(|| taxon.clone());
            Group { label: taxon, lookup, leaves, level: LEVELS[lv].2, lv }
        })
        .collect();

    // no group inside another: none at a finer level sharing tips with a coarser
    // one, none whose rows lie within another's
    if result.len() > 1 {
        let sets: Vec<HashSet<usize>> = result.iter().map(|g| g.leaves.iter().copied().collect()).collect();
        let ranges: Vec<(usize, usize)> = result.iter().map(|g| (g.leaves.iter().copied().min().unwrap_or(0), g.leaves.iter().copied().max().unwrap_or(0))).collect();
        let mut remove: HashSet<usize> = HashSet::new();
        for i in 0..result.len() {
            if remove.contains(&i) {
                continue;
            }
            for j in 0..result.len() {
                if i == j || remove.contains(&j) {
                    continue;
                }
                if result[i].lv > result[j].lv && !sets[i].is_disjoint(&sets[j]) {
                    remove.insert(i);
                    break;
                }
                let ((min_i, max_i), (min_j, max_j)) = (ranges[i], ranges[j]);
                if max_j - min_j > max_i - min_i && min_i >= min_j && max_i <= max_j {
                    remove.insert(i);
                    break;
                }
            }
        }
        result = result.into_iter().enumerate().filter(|(i, _)| !remove.contains(i)).map(|(_, g)| g).collect();
    }

    // at most 2 groups per family once there are 10 or more
    if result.len() >= 10 {
        let mut buckets: IndexMap<String, Vec<usize>> = IndexMap::new();
        for (i, g) in result.iter().enumerate() {
            if let Some(&l) = g.leaves.first() {
                let fam = get(4, l);
                if named(fam) {
                    buckets.entry(fam.to_string()).or_default().push(i);
                }
            }
        }
        let mut cap: HashSet<usize> = HashSet::new();
        for idxs in buckets.values() {
            if idxs.len() <= 2 {
                continue;
            }
            let mut ranked = idxs.clone();
            ranked.sort_by_key(|&i| (result[i].lv, std::cmp::Reverse(result[i].leaves.len())));
            cap.extend(ranked[2..].iter().copied());
        }
        result = result.into_iter().enumerate().filter(|(i, _)| !cap.contains(i)).map(|(_, g)| g).collect();
    }
    result
}

/// Where silhouettes are kept: PHYLOPIC_CACHE_DIR, else phylopic/ in the app's
/// cache (the folder the command-line script uses too).
fn phylopic_dir(root: &Path) -> PathBuf {
    std::env::var("PHYLOPIC_CACHE_DIR").ok().filter(|s| !s.is_empty()).map(PathBuf::from).unwrap_or_else(|| crate::redu::cache_dir(root).join("phylopic"))
}

fn phylopic_path(dir: &Path, taxon: &str, size: usize) -> PathBuf {
    let slug = regex!(r"[^\w]+").replace_all(&taxon.to_lowercase(), "_").trim_matches('_').to_string();
    dir.join(format!("{slug}_{size}.b64"))
}

/// A cached answer: Some(image) or Some(None) for "PhyloPic has none"; None
/// when PhyloPic has to be asked.
fn phylopic_cached(path: &Path) -> Option<Option<String>> {
    let data = std::fs::read_to_string(path).ok()?;
    let data = data.trim();
    if data == "NONE" {
        let age = std::fs::metadata(path).ok()?.modified().ok()?.elapsed().unwrap_or_default();
        return (age <= Duration::from_secs(PHYLOPIC_NONE_DAYS * 86400)).then_some(None);
    }
    Some(Some(data.to_string()))
}

fn phylopic_store(path: &Path, data: &str) {
    let write = || -> std::io::Result<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir)?;
        }
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let tmp = path.with_file_name(format!("{name}.{}.{}.tmp", std::process::id(), rand::random::<u32>()));
        std::fs::write(&tmp, data)?;
        std::fs::rename(&tmp, path)
    };
    if let Err(e) = write() {
        tracing::warn!("PhyloPic cache write failed: {e}");
    }
}

async fn get_json(http: &reqwest::Client, url: &str, query: &[(&str, &str)]) -> Result<Value> {
    let r = http.get(url).header(reqwest::header::ACCEPT, "application/json").query(query).timeout(Duration::from_secs(8)).send().await?;
    if r.status() == reqwest::StatusCode::NOT_FOUND {
        return Ok(json!({}));
    }
    Ok(r.error_for_status()?.json().await?)
}

/// The id at the end of the first link of a PhyloPic listing (`.../nodes/<id>?...`).
fn first_id<'a>(v: &'a Value, kind: &str) -> Result<Option<&'a str>> {
    let items = v.get("_links").and_then(|l| l.get("items")).and_then(Value::as_array);
    let Some(first) = items.and_then(|i| i.first()) else { return Ok(None) };
    let href = first.get("href").and_then(Value::as_str).ok_or_else(|| anyhow!("PhyloPic listing without a link"))?;
    Ok(Some(href.rsplit(kind).next().unwrap_or(href).split('?').next().unwrap_or("")))
}

fn public_domain(href: Option<&Value>) -> bool {
    let h = href.and_then(Value::as_str).unwrap_or("").trim().replace("http://", "https://");
    let h = if h.ends_with('/') { h } else { h + "/" };
    PUBLIC_DOMAIN.contains(&h.as_str())
}

/// PhyloPic's public-domain silhouette (CC0 or the Public Domain Mark) for a
/// taxon, else for its genus (the first word): the steps of
/// `_fetch_phylopic_b64`, with names checked so that a synonym or a prefix
/// match brings no wrong animal.
async fn phylopic_lookup(http: &reqwest::Client, build: &tokio::sync::OnceCell<String>, taxon: &str, size: usize) -> Result<Option<String>> {
    let build = build
        .get_or_try_init(|| async {
            let v: Value = http.get(PHYLOPIC).header(reqwest::header::ACCEPT, "application/json").timeout(Duration::from_secs(8)).send().await?.json().await?;
            anyhow::Ok(match v.get("build") {
                Some(Value::String(s)) => s.clone(),
                Some(b) if !b.is_null() => b.to_string(),
                _ => "538".to_string(),
            })
        })
        .await?
        .as_str();
    let mut names = vec![taxon.to_string()];
    let words: Vec<&str> = taxon.split_whitespace().collect();
    if words.len() > 1 {
        names.push(words[0].to_string());
    }
    for name in &names {
        let lower = name.to_lowercase();
        let ac = get_json(http, &format!("{PHYLOPIC}/autocomplete"), &[("query", name)]).await?;
        let exact = ac.get("matches").and_then(Value::as_array).and_then(|m| m.iter().filter_map(Value::as_str).find(|m| m.to_lowercase() == lower));
        let wanted = exact.map(str::to_string).unwrap_or_else(|| lower.clone());
        let nodes = get_json(http, &format!("{PHYLOPIC}/nodes"), &[("filter_name", &wanted), ("build", build), ("page", "0")]).await?;
        let Some(node) = first_id(&nodes, "/nodes/")? else { continue };
        let info = get_json(http, &format!("{PHYLOPIC}/nodes/{node}"), &[("build", build)]).await?;
        let known: HashSet<String> = info
            .get("names")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .filter_map(Value::as_array)
            .flatten()
            .filter_map(|n| n.get("text").and_then(Value::as_str))
            .map(str::to_lowercase)
            .collect();
        if !known.contains(&lower) {
            continue;
        }
        let images = get_json(
            http,
            &format!("{PHYLOPIC}/images"),
            &[("filter_node", node), ("build", build), ("page", "0"), ("filter_license_by", "false"), ("filter_license_nc", "false"), ("filter_license_sa", "false")],
        )
        .await?;
        let Some(image) = first_id(&images, "/images/")? else { continue };
        let meta = get_json(http, &format!("{PHYLOPIC}/images/{image}"), &[("build", build)]).await?;
        let links = meta.get("_links");
        if !public_domain(links.and_then(|l| l.get("license")).and_then(|l| l.get("href"))) {
            continue;
        }
        let thumbs = links.and_then(|l| l.get("thumbnailFiles")).and_then(Value::as_array).cloned().unwrap_or_default();
        if thumbs.is_empty() {
            continue;
        }
        let mut best: Option<(&Value, i64)> = None;
        for t in &thumbs {
            let w: i64 = t.get("sizes").and_then(Value::as_str).and_then(|s| s.split('x').next()).ok_or_else(|| anyhow!("thumbnail without a size"))?.trim().parse()?;
            let dist = (w - size as i64).abs();
            if best.map_or(true, |(_, d)| dist < d) {
                best = Some((t, dist));
            }
        }
        let href = best.and_then(|(t, _)| t.get("href")).and_then(Value::as_str).ok_or_else(|| anyhow!("thumbnail without a link"))?;
        let bytes = http.get(href).timeout(Duration::from_secs(8)).send().await?.error_for_status()?.bytes().await?;
        return Ok(Some(base64::engine::general_purpose::STANDARD.encode(&bytes)));
    }
    Ok(None)
}

/// A taxon's silhouette, from the cache or PhyloPic (an answer, image or none,
/// is kept; a failed request is not).
async fn phylopic_image(http: &reqwest::Client, dir: &Path, build: &tokio::sync::OnceCell<String>, taxon: &str, size: usize) -> Option<String> {
    let path = phylopic_path(dir, taxon, size);
    if let Some(answer) = phylopic_cached(&path) {
        return answer;
    }
    match phylopic_lookup(http, build, taxon, size).await {
        Ok(image) => {
            phylopic_store(&path, image.as_deref().unwrap_or("NONE"));
            image
        }
        Err(e) => {
            tracing::info!("PhyloPic '{taxon}': {e:#} (not cached; asked again next time)");
            None
        }
    }
}

/// Every group's silhouette ("" for none), several at a time; a group whose
/// search term has none tries its own name.
async fn phylopic_images(http: &reqwest::Client, dir: &Path, groups: &[Group], size: usize) -> Vec<String> {
    let build = Arc::new(tokio::sync::OnceCell::new());
    let slots = Arc::new(tokio::sync::Semaphore::new(PHYLOPIC_PARALLEL));
    let mut tasks = tokio::task::JoinSet::new();
    for (i, g) in groups.iter().enumerate() {
        let (http, dir, build, slots) = (http.clone(), dir.to_path_buf(), build.clone(), slots.clone());
        let (lookup, label) = (g.lookup.clone(), g.label.clone());
        tasks.spawn(async move {
            let _slot = slots.acquire_owned().await;
            let mut img = phylopic_image(&http, &dir, &build, &lookup, size).await;
            if img.is_none() && lookup.to_lowercase() != label.to_lowercase() {
                img = phylopic_image(&http, &dir, &build, &label, size).await;
            }
            (i, img.unwrap_or_default())
        });
    }
    let mut out = vec![String::new(); groups.len()];
    while let Some(done) = tasks.join_next().await {
        if let Ok((i, img)) = done {
            out[i] = img;
        }
    }
    out
}

// ---------------------------------------------------------------------------
// The page
// ---------------------------------------------------------------------------

/// What the tree viewer is made from (the arguments of make_tree_heatmap.py).
pub struct Inputs {
    pub metadata: PathBuf,
    pub tree: PathBuf,
    /// structuremasst_input_unique.tsv: the molecules' SMILES and their order.
    pub molecules: Option<PathBuf>,
    pub min_specificity: String,
    /// tree_strictness.json: the matches behind each MASST hit, for the sliders.
    pub strictness: Option<PathBuf>,
    pub output: PathBuf,
    /// ReDU's files per taxon and the files each molecule was matched in, at the
    /// level the tree's tips are matched at, for "matched in 3 of 120 files of
    /// this species" (None: not known, the page leaves it out)
    pub sampling: Option<super::Sampling>,
    /// how current Wikidata and ReDU are, for the legend ("" for none)
    pub data_note: String,
    /// the name (without extension) of the SVG, PNG and HTML the page saves
    pub file_stem: String,
}

/// The page's word for a counting level (NCBIFamily -> family).
fn level_word(level: &str) -> String {
    level.strip_prefix("NCBI").unwrap_or(level).to_lowercase()
}

/// Everything of the page but the molecule drawings and the silhouettes.
struct Page {
    values: Vec<(&'static str, String)>,
    labels: Vec<String>,
    cell_w: usize,
    header_h: usize,
    font_sz: usize,
    img_w: usize,
    /// Drawings to ask the worker for ({smiles, w, h}) and, per molecule, the
    /// index of its header and popup drawing.
    drawings: Vec<Value>,
    drawing_of: Vec<Option<(usize, usize)>>,
    groups: Vec<Group>,
    summary: String,
}

/// `json.dumps` of a value with Python's spacing, for a script block.
fn js(v: Value) -> String {
    script_json(&v)
}

impl Page {
    fn prepare(inp: &Inputs) -> Result<Page> {
        // the matches behind each MASST hit, per level, for the page's sliders
        let strict: Option<Value> = inp.strictness.as_ref().filter(|p| p.exists()).and_then(|p| std::fs::read_to_string(p).ok()).and_then(|t| serde_json::from_str(&t).ok());
        let truthy = |v: &Value| match v {
            Value::Null => false,
            Value::Bool(b) => *b,
            Value::Number(n) => n.as_f64() != Some(0.0),
            Value::String(s) => !s.is_empty(),
            Value::Array(a) => !a.is_empty(),
            Value::Object(o) => !o.is_empty(),
        };
        let strict = strict.filter(truthy);
        let mut strict_nodes: HashMap<String, Value> = HashMap::new();
        if let Some(Value::Object(nodes)) = strict.as_ref().and_then(|s| s.get("nodes")) {
            for (k, v) in nodes {
                if let Some(k) = normalize(k) {
                    strict_nodes.insert(k, v.clone());
                }
            }
        }
        let min_spec = inp.min_specificity.to_lowercase();
        let strict_min_fin = if min_spec.is_empty() { 0 } else { fineness(&min_spec).max(0) };

        let mut meta = Meta::read(&inp.metadata)?;
        if !min_spec.is_empty() {
            // only MASST matches at this level or finer
            let min_fin = fineness(&min_spec).max(0);
            for c in 0..meta.columns.len() {
                if !meta.columns[c].starts_with("masstFlexibleMatch_") {
                    continue;
                }
                for row in meta.rows.iter_mut() {
                    let keep = !row[c].is_na() && fineness(&row[c].py_str().trim().to_lowercase()) >= min_fin;
                    if !keep {
                        row[c] = Cell::Na;
                    }
                }
            }
        }
        let keep: HashSet<String> = meta.normalized_ids().into_iter().flatten().collect();

        let mut pairs = get_pairs(&meta);
        pairs = match order_from_molecules(&pairs, inp.molecules.as_deref()) {
            Some(p) => p,
            None => reorder_by_animalia(&meta, pairs),
        };
        let s1 = StripMap::of(&meta, STRIP1);
        let s2 = StripMap::of(&meta, STRIP2);
        let present_kingdoms: Option<HashSet<String>> = meta.col("NCBIKingdom").map(|c| meta.rows.iter().filter(|r| !r[c].is_na()).map(|r| r[c].py_str().to_lowercase()).collect());

        // a tip's label: its finest taxon name (with its id where two share one)
        let ids = meta.normalized_ids();
        let mut name_map: HashMap<String, String> = HashMap::new();
        for (col, _, _) in LEVELS {
            let Some(c) = meta.col(col) else { continue };
            for (r, row) in meta.rows.iter().enumerate() {
                let v = row[c].py_str();
                let v = v.trim();
                if named(v) {
                    if let Some(k) = &ids[r] {
                        name_map.insert(k.clone(), v.to_string());
                    }
                }
            }
        }
        let mut uses: HashMap<String, usize> = HashMap::new();
        for v in name_map.values() {
            *uses.entry(v.clone()).or_default() += 1;
        }
        for (k, v) in name_map.iter_mut() {
            if uses[v.as_str()] > 1 {
                *v = format!("{v} [{k}]");
            }
        }

        // the molecules' SMILES; molecules with the same structure share a column
        let smiles = smiles_map(&inp.metadata, inp.molecules.as_deref());
        let mut first_with: HashMap<String, usize> = HashMap::new();
        let mut kept: Vec<Pair> = Vec::new();
        let mut names: Vec<Vec<String>> = Vec::new();
        for p in pairs {
            let shown = display(&p.fc);
            match smiles.get(&p.suf).filter(|s| !s.is_empty()).and_then(|s| first_with.get(s)) {
                Some(&k) => names[k].push(shown),
                None => {
                    if let Some(s) = smiles.get(&p.suf).filter(|s| !s.is_empty()) {
                        first_with.insert(s.clone(), kept.len());
                    }
                    kept.push(p);
                    names.push(vec![shown]);
                }
            }
        }
        let pairs = kept;
        let labels: Vec<String> = names.iter().map(|n| n.join(" / ")).collect();

        // column width for ~600 px of molecules, header tall enough for the names
        let n_pairs = pairs.len();
        let mut cell_w = 10usize;
        if n_pairs > 0 {
            let auto = ((600 / n_pairs as i64 - 2).div_euclid(2)).clamp(10, 60) as usize;
            cell_w = ((auto / 5) * 5).max(10);
        }
        let font_sz = cell_w.clamp(9, 18);
        let max_label_chars = labels.iter().map(|l| l.chars().count()).max().unwrap_or(10);
        let header_h = (((max_label_chars * font_sz) as f64 * 0.62) as usize + 70).max(150);
        let mol_img_w = cell_w * 2;
        let mol_img_h = (header_h / 3).max(10);
        let mut drawings = Vec::new();
        let mut drawing_of = Vec::new();
        for p in &pairs {
            match smiles.get(&p.suf).filter(|s| !s.is_empty()) {
                Some(s) => {
                    drawings.push(json!({"smiles": s, "w": mol_img_w * 10, "h": mol_img_h * 10}));
                    drawings.push(json!({"smiles": s, "w": 240, "h": 240}));
                    drawing_of.push(Some((drawings.len() - 2, drawings.len() - 1)));
                }
                None => drawing_of.push(None),
            }
        }

        // the tree: the organisms of the table, ladderized
        let text = std::fs::read_to_string(&inp.tree).with_context(|| format!("cannot read {}", inp.tree.display()))?;
        let mut tree = Tree::parse(&text).with_context(|| format!("cannot read the tree {}", inp.tree.display()))?;
        for t in tree.terminals() {
            let name = tree.nodes[t].name.as_deref().and_then(normalize);
            if !name.is_some_and(|n| keep.contains(&n)) {
                tree.prune(t);
            }
        }
        let n_all = tree.terminals().len();
        tree.ladderize();
        let (tip_nodes, x, y, max_x) = tree.layout();
        let tips: Vec<Option<String>> = tip_nodes.iter().map(|&t| tree.nodes[t].name.as_deref().and_then(normalize)).collect();
        let n_leaves = tips.len();
        if n_leaves == 0 {
            bail!("none of the tree's organisms is in the merged table");
        }
        let display_h = ((n_all as f64 * ROW_H).round_ties_even() as usize).max(1).max(TREE_W / 2);

        // the heatmap, and what the page's scripts know of each tip
        let cols: Vec<Columns> = pairs.iter().map(|p| Columns { fc: meta.col(&p.fc), wc: p.wc.as_deref().and_then(|w| meta.col(w)) }).collect();
        let (p1, p2) = (s1.paint(meta.col(STRIP1)), s2.paint(meta.col(STRIP2)));
        let (png, img_w, img_h) = heatmap(&tips, &meta, &cols, cell_w, display_h, &p1, &p2);
        let avail: Vec<(usize, &str, &str)> = LEVELS.iter().filter_map(|(col, sh, lbl)| meta.col(col).map(|c| (c, *sh, *lbl))).collect();
        let (c1, c2) = (meta.col(STRIP1), meta.col(STRIP2));
        let leaves: Vec<Value> = tips
            .iter()
            .map(|t| {
                let mut m = Map::new();
                for (c, sh, _) in &avail {
                    m.insert(sh.to_string(), json!(meta.text(t.as_deref(), Some(*c))));
                }
                m.insert("ott".into(), json!(t));
                m.insert("s1".into(), json!(meta.text(t.as_deref(), c1)));
                m.insert("s2".into(), json!(meta.text(t.as_deref(), c2)));
                Value::Object(m)
            })
            .collect();
        let tt_cols: Vec<Option<usize>> = pairs.iter().map(|p| meta.col(&format!("masstTopTaxa_{}", p.suf))).collect();
        let mut hits: Vec<Vec<Hit>> = Vec::with_capacity(n_leaves);
        for t in &tips {
            let mut h = Vec::new();
            for (j, p) in pairs.iter().enumerate() {
                let mv = val(meta.at(t.as_deref(), cols[j].fc));
                let wv = val(meta.at(t.as_deref(), cols[j].wc));
                if mv.is_none() && wv.is_none() {
                    continue;
                }
                let tt = match meta.at(t.as_deref(), tt_cols[j]) {
                    Some(c) if !c.is_na() => c.py_str(),
                    _ => String::new(),
                };
                let tt = if matches!(tt.as_str(), "nan" | "None" | "NA" | "<NA>") { String::new() } else { tt };
                let mut fr = if mv.is_some() && !strict_nodes.is_empty() { t.as_deref().and_then(|o| strict_nodes.get(o)).and_then(|n| n.get(&p.suf)).cloned() } else { None };
                if let Some(Value::Object(levels)) = &fr {
                    if strict_min_fin != 0 && !levels.is_empty() {
                        fr = Some(Value::Object(levels.iter().filter(|(lv, _)| fineness(lv) >= strict_min_fin).map(|(k, v)| (k.clone(), v.clone())).collect()));
                    }
                }
                h.push(Hit { j, mv, wv, tt, fr: fr.filter(truthy) });
            }
            hits.push(h);
        }
        let leaf_hits = Value::Array(
            hits.iter().map(|h| Value::Array(h.iter().map(|x| json!([x.j, x.mv, x.wv, x.tt, x.fr.clone().unwrap_or(Value::Null)])).collect())).collect(),
        );
        let thr = match &strict {
            Some(s) if !strict_nodes.is_empty() => {
                let mut m = Map::new();
                for k in ["score", "sMin", "sMax", "pMin", "pMax"] {
                    m.insert(k.into(), s.get(k).cloned().unwrap_or(Value::Null));
                }
                Value::Object(m)
            }
            _ => Value::Null,
        };

        // label colour per tip: orange for both, blue for Wikidata only, else the
        // red of its most specific MASST match
        let order = ["subspecies", "species", "genus", "family", "order", "class", "phylum", "kingdom"];
        let mut hit_colors: IndexMap<String, String> = IndexMap::new();
        for (t, h) in tips.iter().zip(&hits) {
            let masst = h.iter().any(|x| x.mv.is_some());
            let wd = h.iter().any(|x| x.wv.is_some());
            let colour = if masst && wd {
                "#cc6600".to_string()
            } else if masst {
                let rank = |lv: &str| order.iter().position(|o| *o == lv).unwrap_or(99);
                let mut best: Option<&str> = None;
                for lv in h.iter().filter_map(|x| x.mv.as_deref()) {
                    if best.map_or(true, |b| rank(lv) < rank(b)) {
                        best = Some(lv);
                    }
                }
                lookup(&MASST_HEX, best.unwrap_or("")).unwrap_or("#cc0000").to_string()
            } else if wd {
                "#0000cc".to_string()
            } else {
                continue;
            };
            hit_colors.insert(t.clone().unwrap_or_else(|| "null".into()), colour);
        }

        // the tree beside the heatmap, its labels sized to its rows
        let row_px = if n_leaves > 0 { img_h as f64 / n_leaves as f64 } else { 1.0 };
        let tree_font = (row_px * 0.7).clamp(2.0, 6.0);
        let longest = if name_map.is_empty() { 20 } else { name_map.values().map(|v| v.chars().count()).max().unwrap_or(0) };
        let label_col_w = ((longest as f64 * tree_font * 0.62) as usize).max(80);
        let tree_svg = {
            let mut segs: Vec<String> = Vec::new();
            let mut texts = String::new();
            for c in tree.preorder() {
                let px = x[c] / max_x * TREE_W as f64;
                let py = (y[c] + 0.5) * row_px;
                for &k in &tree.nodes[c].children {
                    let cx = x[k] / max_x * TREE_W as f64;
                    let cy = (y[k] + 0.5) * row_px;
                    let (px, py, cx, cy) = (pyfmt::fixed(px, 2), pyfmt::fixed(py, 2), pyfmt::fixed(cx, 2), pyfmt::fixed(cy, 2));
                    segs.push(format!("M{px},{py}L{px},{cy}L{cx},{cy}"));
                }
                if tree.nodes[c].children.is_empty() && !name_map.is_empty() {
                    let ott = tree.nodes[c].name.as_deref().and_then(normalize);
                    let label = ott.as_ref().and_then(|o| name_map.get(o)).map(String::as_str).unwrap_or("");
                    if !label.is_empty() {
                        let fill = hit_colors.get(ott.as_deref().unwrap_or("null")).map(String::as_str).unwrap_or("#555555");
                        let fs = pyfmt::fixed(tree_font, 1);
                        let _ = write!(
                            texts,
                            "<text x=\"{}\" y=\"{}\" font-size=\"{fs}\" data-base-fs=\"{fs}\" font-family=\"sans-serif\" dominant-baseline=\"middle\" fill=\"{fill}\">{}</text>",
                            pyfmt::fixed((TREE_W + 4) as f64, 1),
                            pyfmt::fixed(py, 1),
                            esc_text(label)
                        );
                    }
                }
            }
            let total_w = TREE_W + label_col_w;
            format!(
                "<svg id=\"tree-svg\" xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {total_w} {img_h}\" width=\"{total_w}\" height=\"{img_h}\" style=\"display:block;flex:none;\"><path d=\"{}\" fill=\"none\" stroke=\"#444444\" stroke-width=\"0.4\"/>{texts}</svg>",
                segs.join(" ")
            )
        };

        // the second heatmap: tips grouped by their MASST hits
        let fcols: Vec<usize> = cols.iter().filter_map(|c| c.fc).collect();
        let clust = cluster_leaf_order(&tips, &meta, &fcols);
        let clust_tips: Vec<Option<String>> = clust.iter().map(|&i| tips[i].clone()).collect();
        let (png2, _, _) = heatmap(&clust_tips, &meta, &cols, cell_w, display_h, &p1, &p2);

        let all_strip_maps: Map<String, Value> = avail
            .iter()
            .map(|(_, sh, _)| {
                let col = LEVELS.iter().find(|l| l.1 == *sh).map(|l| l.0).unwrap_or("");
                let m = StripMap::of(&meta, col);
                (
                    sh.to_string(),
                    json!({"colors": m.rgb_json(), "hexColors": m.hex_json(), "rare": m.rare, "def": rgb_json(m.def_hex), "defHex": m.def_hex, "label": col}),
                )
            })
            .collect();
        let sh_of = |col: &str| avail.iter().find(|(c, _, _)| meta.columns[*c] == col).map(|(_, sh, _)| *sh).unwrap_or("");

        // silhouettes: about one per 48 px of height, at most 80
        let n_max = (img_h / 48).max(20).min(80);
        let groups = select_groups(&meta, &tips, &hits, n_max);

        // ReDU's files per tip and how many of them each molecule was matched in,
        // by the tip's taxon at the level tips are matched at
        let sampling = match &inp.sampling {
            Some(smp) => {
                let lc = meta.col(&smp.level);
                let taxon = |t: &Option<String>| meta.at(t.as_deref(), lc).filter(|c| !c.is_na()).map(|c| c.py_str()).filter(|s| !s.is_empty());
                let files: Vec<Value> = tips.iter().map(|t| taxon(t).and_then(|x| smp.files.get(&x)).filter(|n| **n > 0).map(|n| json!(n)).unwrap_or(Value::Null)).collect();
                let mut matched: Vec<Value> = Vec::new();
                for (i, t) in tips.iter().enumerate() {
                    let Some(x) = taxon(t) else { continue };
                    for (j, p) in pairs.iter().enumerate() {
                        if let Some(n) = smp.matched.get(&p.suf).and_then(|m| m.get(&x)).filter(|n| **n > 0) {
                            matched.push(json!([i, j, n]));
                        }
                    }
                }
                json!({"level": level_word(&smp.level), "files": files, "matched": matched})
            }
            None => Value::Null,
        };

        let legend = legend_html(&s1, &s2, present_kingdoms.as_ref());
        let masst_colors: Map<String, Value> = MASST_HEX.iter().map(|(k, v)| (k.to_string(), rgb_json(v))).collect();
        let wd_colors: Map<String, Value> = WD_HEX.iter().map(|(k, v)| (k.to_string(), rgb_json(v))).collect();
        let masst_hex: Map<String, Value> = MASST_HEX.iter().map(|(k, v)| (k.to_string(), json!(v))).collect();
        let b64 = |b: &[u8]| base64::engine::general_purpose::STANDARD.encode(b);
        let values: Vec<(&'static str, String)> = vec![
            ("HEADER_H", header_h.to_string()),
            ("TREE_W", TREE_W.to_string()),
            ("TREE_AND_LABEL_W", (TREE_W + label_col_w).to_string()),
            ("CONTENT_W", (TREE_W + label_col_w + PHYLO_W + img_w + SPACER_W + img_w).to_string()),
            ("LABEL_COL_W", label_col_w.to_string()),
            ("CONTENT_H", (header_h + img_h).to_string()),
            ("SPACER_W", SPACER_W.to_string()),
            ("PNG2_B64", b64(&png2)),
            ("CLUST_ORDER_JSON", js(json!(clust))),
            ("TREE_SVG", tree_svg),
            ("PNG_B64", b64(&png)),
            ("IMG_W", img_w.to_string()),
            ("IMG_H", img_h.to_string()),
            ("N_LEAVES", n_leaves.to_string()),
            ("STRIP1_W", STRIP_W.to_string()),
            ("STRIP2_W", STRIP_W.to_string()),
            ("STRIP1_LABEL_JSON", js(json!(STRIP1))),
            ("STRIP2_LABEL_JSON", js(json!(STRIP2))),
            ("CELL_W", cell_w.to_string()),
            ("LEAVES_JSON", js(Value::Array(leaves))),
            ("NCBI_LEVELS_JSON", js(Value::Array(avail.iter().map(|(_, sh, lbl)| json!([sh, lbl])).collect()))),
            ("PAIRS_JSON", js(Value::Array(labels.iter().map(|l| json!({"l": l})).collect()))),
            ("LEAF_HITS_JSON", js(leaf_hits)),
            ("TREE_DATA_JSON", tree.json(&x, max_x).replace("</", "<\\/")),
            ("NAME_ARR_JSON", js(Value::Array(tips.iter().map(|t| json!(t.as_ref().and_then(|o| name_map.get(o)).cloned().unwrap_or_default())).collect()))),
            ("STRIP1_COLORS_JSON", js(s1.rgb_json())),
            ("STRIP1_DEF_JSON", js(rgb_json(s1.def_hex))),
            ("STRIP2_COLORS_JSON", js(s2.rgb_json())),
            ("STRIP2_DEF_JSON", js(rgb_json(s2.def_hex))),
            ("STRIP2_RARE_JSON", js(json!(s2.rare))),
            ("ALL_STRIP_MAPS_JSON", js(Value::Object(all_strip_maps))),
            ("STRIP1_INIT_SH_JSON", js(json!(sh_of(STRIP1)))),
            ("STRIP2_INIT_SH_JSON", js(json!(sh_of(STRIP2)))),
            ("MASST_COLORS_JSON", js(Value::Object(masst_colors))),
            ("WD_COLORS_JSON", js(Value::Object(wd_colors))),
            ("LEAF_HIT_COLORS_JSON", js(json!(hit_colors))),
            ("THR_JSON", js(thr)),
            ("MASST_HEX_JSON", js(Value::Object(masst_hex))),
            ("PHYLO_W", PHYLO_W.to_string()),
            ("COL_GAP", COL_GAP.to_string()),
            ("STRIP_GAP", STRIP_GAP.to_string()),
            ("LEGEND", legend),
            ("SAMPLING_JSON", js(sampling)),
            ("DATA_NOTE_JSON", js(json!(inp.data_note))),
            ("FILE_STEM_JSON", js(json!(inp.file_stem))),
        ];
        let summary = format!(
            "{} organisms on the tree, {} molecule{}, {} taxa for silhouettes",
            pyfmt::thousands(n_leaves as i64),
            n_pairs,
            if n_pairs == 1 { "" } else { "s" },
            groups.len()
        );
        Ok(Page { values, labels, cell_w, header_h, font_sz, img_w, drawings, drawing_of, groups, summary })
    }

    /// `_header_svg`: the strips' and molecules' names, rotated, above the
    /// molecules' drawings and a red and a blue mark per molecule.
    fn header_svg(&self, drawings: &[Option<String>]) -> String {
        let (cell_w, header_h) = (self.cell_w, self.header_h);
        let mol_img_w = cell_w * 2 + COL_GAP;
        let img_h = (header_h / 3).max(10);
        let img_top = header_h as i64 - 12 - img_h as i64;
        let label_y = img_top - 6;
        let label = |x: &str, text: &str| {
            format!(
                "<text transform=\"translate({x},{label_y}) rotate(-90)\" text-anchor=\"start\" dominant-baseline=\"middle\" font-size=\"{}\" font-family=\"sans-serif\" fill=\"#333333\">{}</text>",
                self.font_sz,
                esc_text(text)
            )
        };
        let mut els = String::new();
        els.push_str(&label(&pyfmt::repr(STRIP_W as f64 / 2.0), STRIP1));
        els.push_str(&label(&pyfmt::repr((STRIP_W + STRIP_GAP) as f64 + STRIP_W as f64 / 2.0), STRIP2));
        let x0 = |j: usize| 2 * (STRIP_W + STRIP_GAP) + j * (cell_w * 2 + COL_GAP);
        for (j, l) in self.labels.iter().enumerate() {
            els.push_str(&label(&(x0(j) + cell_w).to_string(), l));
        }
        for (j, d) in self.drawing_of.iter().enumerate() {
            if let Some(Some(b64)) = d.map(|(h, _)| drawings.get(h).cloned().flatten()) {
                let _ = write!(
                    els,
                    "<image href=\"data:image/png;base64,{b64}\" x=\"{}\" y=\"{img_top}\" width=\"{mol_img_w}\" height=\"{img_h}\" preserveAspectRatio=\"xMidYMid meet\"/>",
                    x0(j)
                );
            }
        }
        for j in 0..self.labels.len() {
            let xm = x0(j) + cell_w / 2;
            for (xpos, col) in [(xm, "#cc0000"), (xm + cell_w, "#0000cc")] {
                let _ = write!(els, "<rect x=\"{}\" y=\"{}\" width=\"6\" height=\"4\" fill=\"{col}\" rx=\"1\"/>", xpos as i64 - 3, header_h as i64 - 5);
            }
        }
        format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{}\" height=\"{header_h}\" style=\"display:block;overflow:visible;\">{els}</svg>", self.img_w)
    }

    /// The page, with the drawings (as the worker returned them, in the order
    /// asked) and the groups' silhouettes.
    fn html(&self, template: &str, drawings: &[Option<String>], images: Vec<String>) -> Result<String> {
        fill(template, &self.values(drawings, images))
    }

    /// What goes in place of each of the template's markers.
    fn values(&self, drawings: &[Option<String>], images: Vec<String>) -> HashMap<&'static str, String> {
        let header = self.header_svg(drawings);
        let popup: Vec<String> = self.drawing_of.iter().map(|d| d.and_then(|(_, p)| drawings.get(p).cloned().flatten()).unwrap_or_default()).collect();
        // a silhouette shown twice is shown once, the later group keeping its label only
        let mut seen: HashSet<String> = HashSet::new();
        let mut silhouettes = Vec::new();
        for (g, img) in self.groups.iter().zip(images) {
            if img.is_empty() || !seen.insert(img.clone()) {
                continue;
            }
            silhouettes.push(json!({"img": img, "label": g.label, "level": g.level, "leaves": g.leaves}));
        }
        let mut values: HashMap<&'static str, String> = self.values.iter().map(|(k, v)| (*k, v.clone())).collect();
        values.insert("HEADER_SVG", header.clone());
        values.insert("HEADER_SVG2", header);
        values.insert("MOL_IMGS_JSON", js(json!(popup)));
        values.insert("PHYLOPIC_JSON", js(Value::Array(silhouettes)));
        values
    }
}

/// `_load_smiles_map`: name -> SMILES of the molecules file's SMILES rows (or of
/// the run's own molecule files next to the merged table).
fn smiles_map(metadata: &Path, molecules: Option<&Path>) -> HashMap<String, String> {
    let candidates: Vec<PathBuf> = match molecules {
        Some(m) => vec![m.to_path_buf()],
        None => {
            let dir = metadata.parent().unwrap_or(Path::new("."));
            vec![dir.join("structuremasst_input_unique.tsv"), dir.join("structuremasst_input.tsv")]
        }
    };
    for p in candidates {
        if !p.exists() {
            continue;
        }
        let Ok(f) = Frame::read_tsv(&p, None) else { continue };
        let (Some(n), Some(q)) = (f.col("name"), f.col("query")) else { continue };
        let ty = f.col("type");
        let mut out = HashMap::new();
        for r in &f.rows {
            let smiles = match ty {
                Some(t) => matches!(&r[t], Cell::Str(s) if s.to_lowercase() == "smiles"),
                None => true,
            };
            if smiles {
                out.insert(r[n].py_str(), r[q].py_str());
            }
        }
        return out;
    }
    HashMap::new()
}

/// `_legend_html`.
fn legend_html(s1: &StripMap, s2: &StripMap, present_kingdoms: Option<&HashSet<String>>) -> String {
    let swatches = |table: &[(&str, &str)], attr: &str| -> String {
        ["subspecies", "species", "genus", "family", "order", "class"]
            .iter()
            .filter_map(|k| lookup(table, k).map(|v| format!("<div class=\"lr\" {attr}=\"{k}\"><div class=\"sw\" style=\"background:{v}\"></div><span>{k}</span></div>")))
            .collect()
    };
    let strip_rows = |colors: &[(String, String)], attr: &str, rare: bool, def_hex: &str| -> String {
        let mut items = colors.to_vec();
        items.sort();
        let more = items.len().saturating_sub(15);
        items.truncate(15);
        let mut rows: String = items
            .iter()
            .map(|(k, v)| {
                let shown = if k.chars().count() < 20 { capitalize(k) } else { k.clone() };
                format!("<div class=\"lr\" {attr}=\"{}\"><div class=\"sw\" style=\"background:{v}\"></div><span>{}</span></div>", pyfmt::escape(&k.to_lowercase()), pyfmt::escape(&shown))
            })
            .collect();
        if more > 0 {
            let _ = write!(rows, "<div class=\"lr\"><span style=\"color:#999\">+{more} more…</span></div>");
        }
        if rare {
            let _ = write!(rows, "<div class=\"lr\" {attr}=\"__other__\"><div class=\"sw\" style=\"background:{def_hex};border:1px solid #aaa\"></div><span>Other (&lt;4 leaves)</span></div>");
        }
        rows
    };
    // the kingdom strip lists only the kingdoms there are
    let kingdom_strip = s1.colors.len() == KINGDOM_HEX.len() && s1.colors.iter().all(|(k, _)| lookup(&KINGDOM_HEX, k).is_some());
    let s1_colors: Vec<(String, String)> = s1.colors.iter().filter(|(k, _)| !kingdom_strip || present_kingdoms.map_or(true, |p| p.contains(k))).cloned().collect();
    let s1_rows = strip_rows(&s1_colors, "data-leg-s1", !s1.rare.is_empty(), if s1.rare.is_empty() { KINGDOM_DEFAULT_HEX } else { CLASS_DEFAULT_HEX });
    let s1_section = if s1_rows.is_empty() { String::new() } else { format!("<b data-leg-hdr=\"s1\">{STRIP1}</b>{s1_rows}") };
    let s2_rows = strip_rows(&s2.colors, "data-leg-s2", !s2.rare.is_empty(), s2.def_hex);
    let s2_section = if s2_rows.is_empty() { String::new() } else { format!("<b data-leg-hdr=\"s2\">{STRIP2}</b>{s2_rows}") };
    format!(
        "<div id=\"leg\">\n  <b data-leg-hdr=\"masst\">MASST hit (red)</b>{}\n  <b data-leg-hdr=\"wd\">Wikidata (blue)</b>{}\n  <div id=\"leg-s1-section\">{s1_section}</div>\n  <div id=\"leg-s2-section\">{s2_section}</div>\n  <div class=\"lr\" style=\"margin-top:4px\">\n    <div class=\"sw\" style=\"background:#eeeeee;border:1px solid #aaa\"></div>\n    <span>not in data</span>\n  </div>\n</div>",
        swatches(&MASST_HEX, "data-leg-masst"),
        swatches(&WD_HEX, "data-leg-wd")
    )
}

/// The template with each `__NAME__` replaced (in one pass, so that no value is
/// read for markers); every value must have its marker.
pub(super) fn fill(template: &str, values: &HashMap<&str, String>) -> Result<String> {
    let mut out = String::with_capacity(template.len() + values.values().map(String::len).sum::<usize>());
    let mut last = 0;
    let mut used: HashSet<&str> = HashSet::new();
    for m in regex!(r"__([A-Z][A-Z0-9_]*?)__").captures_iter(template) {
        let (whole, key) = (m.get(0).expect("match"), m.get(1).expect("group").as_str());
        if let Some((k, v)) = values.get_key_value(key) {
            out.push_str(&template[last..whole.start()]);
            out.push_str(v);
            last = whole.end();
            used.insert(*k);
        }
    }
    out.push_str(&template[last..]);
    let missing: Vec<&&str> = values.keys().filter(|k| !used.contains(*k)).collect();
    if !missing.is_empty() {
        bail!("the tree viewer's template has no place for {missing:?}");
    }
    Ok(out)
}

/// Make tree_heatmap.html. Returns a line for the job's log.
pub async fn build(app: &crate::AppState, inp: Inputs) -> Result<String> {
    let template_path = app.cfg.root.join(TEMPLATE);
    let template = tokio::fs::read_to_string(&template_path).await.with_context(|| format!("the tree viewer's page is missing ({})", template_path.display()))?;
    let output = inp.output.clone();
    let page = tokio::task::spawn_blocking(move || Page::prepare(&inp)).await.context("the tree viewer stopped")??;
    let drawings: Vec<Option<String>> = if page.drawings.is_empty() {
        Vec::new()
    } else {
        match app.worker.call_as("mol_pngs", json!({"items": page.drawings})).await {
            Ok(d) => d,
            Err(e) => {
                tracing::warn!("molecule drawings for the tree viewer: {e:#}");
                Vec::new()
            }
        }
    };
    let images = phylopic_images(&app.http, &phylopic_dir(&app.cfg.root), &page.groups, (PHYLO_W - 4) * 2).await;
    let shown = images.iter().filter(|i| !i.is_empty()).count();
    let summary = format!("{}, {shown} silhouettes", page.summary);
    let html = tokio::task::spawn_blocking(move || page.html(&template, &drawings, images)).await.context("the tree viewer stopped")??;
    tokio::fs::write(&output, html).await.with_context(|| format!("cannot write {}", output.display()))?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(t: &Tree) -> Vec<String> {
        t.terminals().iter().map(|&c| t.nodes[c].name.clone().unwrap_or_default()).collect()
    }

    #[test]
    fn newick_as_biopython_reads_it() {
        let t = Tree::parse("((A:1,B:2.5e-1)100:3,'C d':4,(E,F)mrcaott1ott2:0.5)root;\n").unwrap();
        assert_eq!(names(&t), ["A", "B", "C d", "E", "F"]);
        let root = &t.nodes[t.root];
        assert_eq!(root.name.as_deref(), Some("root"));
        let inner = &t.nodes[root.children[0]];
        assert_eq!(inner.name, None, "a number on an inner clade is a support value");
        assert_eq!(inner.length, Some(3.0));
        assert_eq!(t.nodes[inner.children[1]].length, Some(0.25));
        assert_eq!(t.nodes[root.children[2]].name.as_deref(), Some("mrcaott1ott2"));
        // a quoted number on an inner clade is a support value too; on a tip it is a name
        let t = Tree::parse("(('1':1,'2':1)'40144':2,x:1);").unwrap();
        assert_eq!(names(&t), ["1", "2", "x"]);
        assert_eq!(t.nodes[t.nodes[t.root].children[0]].name, None);
        // without outer parentheses
        let t = Tree::parse("A:1,B:2;").unwrap();
        assert_eq!(names(&t), ["A", "B"]);
        assert!(Tree::parse("((A,B);").is_err());
    }

    #[test]
    fn pruning_as_biopython_prunes() {
        // a clade left with one child gives way to it, which gets its length
        let mut t = Tree::parse("((A:1,B:2)X:3,C:4);").unwrap();
        let a = t.terminals()[0];
        t.prune(a);
        assert_eq!(names(&t), ["B", "C"]);
        let b = t.nodes[t.root].children[0];
        assert_eq!((t.nodes[b].name.as_deref(), t.nodes[b].length), (Some("B"), Some(5.0)));
        // at the root, the other child becomes the root, with the root's length added
        let mut t = Tree::parse("(A:1,(B:2,C:3):4):0.5;").unwrap();
        let a = t.terminals()[0];
        t.prune(a);
        assert_eq!(t.nodes[t.root].length, Some(4.5));
        assert_eq!(names(&t), ["B", "C"]);
        // a clade with one child left without it becomes a tip
        let mut t = Tree::parse("((A:1)K:2,B:1);").unwrap();
        let a = t.terminals()[0];
        t.prune(a);
        assert_eq!(names(&t), ["K", "B"]);
    }

    #[test]
    fn ladderized_smaller_clades_first() {
        let mut t = Tree::parse("((C,(D,E)),B,(Z,A));").unwrap();
        t.ladderize();
        assert_eq!(names(&t), ["B", "A", "Z", "C", "D", "E"]);
        let (tips, x, y, max_x) = t.layout();
        assert_eq!(tips.len(), 6);
        assert_eq!(max_x, 3.0, "without branch lengths the depth is the number of branches");
        assert_eq!(x[tips[5]], 3.0);
        assert_eq!(y[t.root], 1.875, "midway between its first child (row 0) and last (3.75)");
    }

    #[test]
    fn average_linkage_matches_scipy() {
        // scipy.cluster.hierarchy.leaves_list(linkage(pdist(M, "jaccard"), "average"))
        let m: [[u8; 4]; 8] = [[1, 0, 0, 0], [1, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 1], [0, 0, 1, 0], [1, 1, 1, 1], [0, 1, 0, 0], [1, 0, 0, 0]];
        let rows: Vec<Vec<u64>> = m.iter().map(|r| vec![r.iter().enumerate().fold(0u64, |acc, (i, &b)| acc | ((b as u64) << i))]).collect();
        assert_eq!(average_linkage_order(&rows), [3, 4, 7, 0, 2, 6, 1, 5]);
        let same = vec![vec![1u64]; 5];
        assert_eq!(average_linkage_order(&same), [4, 3, 2, 0, 1]);
    }

    #[test]
    fn many_tips_with_hits_are_grouped_by_their_hits() {
        // more tips with hits than SciPy's matrix is made for: tips with the
        // same hits together, in tree order, the groups by average linkage
        let n = EXACT_ROWS * 2; // two thirds of them with hits
        let ids: Vec<String> = (0..n).map(|i| format!("t{i}")).collect();
        let pattern = |i: usize| ["species", "", "genus"][i % 3];
        let meta = Meta {
            columns: vec!["masstFlexibleMatch_a".into(), "masstFlexibleMatch_b".into()],
            index: ids.iter().map(|s| Cell::Str(s.clone())).collect(),
            rows: (0..n).map(|i| vec![Cell::text(pattern(i)), Cell::text(if i % 3 == 2 { "genus" } else { "" })]).collect(),
            row_of: ids.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect(),
        };
        let tips: Vec<Option<String>> = ids.iter().cloned().map(Some).chain([Some("missing".to_string())]).collect();
        let order = cluster_leaf_order(&tips, &meta, &[0, 1]);
        assert_eq!(order.len(), n + 1);
        // rows 1, 4, 7 ... have no hit: they and the missing tip come last, in tree order
        let tail: Vec<usize> = (0..n).filter(|i| i % 3 == 1).chain([n]).collect();
        assert_eq!(order[order.len() - tail.len()..], tail[..]);
        // the two hit patterns each form one block in tree order
        let head = &order[..order.len() - tail.len()];
        let first: Vec<usize> = head.iter().copied().take_while(|i| i % 3 == head[0] % 3).collect();
        assert!(first.windows(2).all(|w| w[0] < w[1]));
        assert!(head[first.len()..].iter().all(|i| i % 3 != head[0] % 3));
    }

    #[test]
    fn rows_scaled_as_pillow_and_the_script_scale_them() {
        // Pillow's NEAREST from 3 rows to 7: rows 0 0 1 1 1 2 2
        let tips: Vec<Option<String>> = vec![Some("a".into()), Some("b".into()), Some("c".into())];
        let meta = Meta { columns: vec!["NCBIKingdom".into()], index: vec![], rows: vec![], row_of: HashMap::new() };
        let p = StripMap::of(&meta, "NCBIKingdom").paint(None);
        let (_, w, h) = heatmap(&tips, &meta, &[], 10, 7, &p, &p);
        assert_eq!((w, h), (36, 7));
        let n = 3usize;
        let step = n as f64 / 7.0;
        let mut yo = step * 0.5;
        let src: Vec<usize> = (0..7)
            .map(|_| {
                let s = yo as usize;
                yo += step;
                s
            })
            .collect();
        assert_eq!(src, [0, 0, 1, 1, 1, 2, 2]);
    }

    #[test]
    fn python_number_formats() {
        assert_eq!(pyfmt::fixed(0.125, 2), "0.12");
        assert_eq!(pyfmt::fixed(0.375, 2), "0.38");
        assert_eq!(pyfmt::fixed(2004.0, 1), "2004.0");
        assert_eq!((2.5f64).round_ties_even(), 2.0);
        assert_eq!(pyfmt::repr(7.5), "7.5");
    }

    #[test]
    fn names_and_columns() {
        assert_eq!(normalize("OTT123").as_deref(), Some("ott123"));
        assert_eq!(normalize(" 42 ").as_deref(), Some("ott42"));
        assert_eq!(normalize("Homo_sapiens").as_deref(), Some("Homo_sapiens"));
        assert_eq!(normalize(""), None);
        assert_eq!(display("masstFlexibleMatch_db_caffeine"), "caffeine");
        assert_eq!(display(&format!("wd_{}", "x".repeat(40))).chars().count(), 32);
        assert_eq!(capitalize("actinoMYCETES"), "Actinomycetes");
        assert!(is_confidence("100") && is_confidence("0.95") && is_confidence("1e-3") && !is_confidence("mrcaott1"));
    }

    /// The page of one run as the server makes it, from the environment
    /// (TV_METADATA, TV_TREE, TV_MOLECULES, TV_STRICTNESS, TV_MIN_SPECIFICITY,
    /// TV_OUT, and TV_VALUES for the markers' values as JSON; TV_PYTHON draws
    /// the molecules), to compare with bin/make_tree_heatmap.py.
    #[tokio::test]
    #[ignore]
    async fn page_from_env() {
        let var = |k: &str| std::env::var(k).ok().filter(|s| !s.is_empty());
        let inp = Inputs {
            metadata: var("TV_METADATA").expect("TV_METADATA").into(),
            tree: var("TV_TREE").expect("TV_TREE").into(),
            molecules: var("TV_MOLECULES").map(PathBuf::from),
            min_specificity: var("TV_MIN_SPECIFICITY").unwrap_or_default(),
            strictness: var("TV_STRICTNESS").map(PathBuf::from),
            output: var("TV_OUT").expect("TV_OUT").into(),
            sampling: None,
            data_note: var("TV_DATA_NOTE").unwrap_or_default(),
            file_stem: var("TV_FILE_STEM").unwrap_or_else(|| "lifemasst".into()),
        };
        let root = std::env::current_dir().unwrap();
        let template = std::fs::read_to_string(root.join(TEMPLATE)).unwrap();
        let t = std::time::Instant::now();
        let page = Page::prepare(&inp).unwrap();
        let prepared = t.elapsed();
        let drawings: Vec<Option<String>> = match var("TV_PYTHON") {
            Some(py) if !page.drawings.is_empty() => {
                let mut child = std::process::Command::new(py)
                    .args(["-c", "import sys, json; import bin.compute_ops as o; print(json.dumps(o.op_mol_pngs(json.load(sys.stdin))))"])
                    .current_dir(&root)
                    .stdin(std::process::Stdio::piped())
                    .stdout(std::process::Stdio::piped())
                    .spawn()
                    .unwrap();
                child.stdin.take().unwrap().write_all(json!({"items": page.drawings}).to_string().as_bytes()).unwrap();
                let out = child.wait_with_output().unwrap();
                serde_json::from_slice(out.stdout.rsplit(|b| *b == b'\n').find(|l| !l.is_empty()).unwrap_or(b"[]")).unwrap()
            }
            _ => Vec::new(),
        };
        let images = phylopic_images(&reqwest::Client::new(), &phylopic_dir(&root), &page.groups, (PHYLO_W - 4) * 2).await;
        let values = page.values(&drawings, images);
        if let Some(p) = var("TV_VALUES") {
            std::fs::write(p, serde_json::to_string(&values).unwrap()).unwrap();
        }
        std::fs::write(&inp.output, fill(&template, &values).unwrap()).unwrap();
        eprintln!("{}: prepared in {prepared:?}, page in {:?}", page.summary, t.elapsed());
    }

    #[test]
    fn template_markers_are_filled_once() {
        let mut v = HashMap::new();
        v.insert("A", "__B__".to_string());
        v.insert("B", "b".to_string());
        assert_eq!(fill("x __A__ y __B__ __other__ __C__", &v).unwrap(), "x __B__ y b __other__ __C__");
        v.insert("D", "d".to_string());
        assert!(fill("__A____B__", &v).is_err());
    }
}
