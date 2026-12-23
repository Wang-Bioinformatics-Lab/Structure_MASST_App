//! Plotly figure builders (JSON) for the two Sankey diagrams. Ported from
//! structureMASST.py (library Sankey) and bin/plotting.py::raw_data_sankey.
//!
//! The boxes are placed here, not by Plotly: Plotly keeps them about in the
//! order their values first appear in the table, so flows crossed far more
//! than they need to. Here each column is ordered so that flows cross as
//! little as possible (numbers in numeric order, "others" and missing values
//! at the bottom), its boxes are moved near the boxes they connect to, as
//! Plotly would, and the strands of each colour keep one order through every
//! box. Plotly is told where each box goes (`node.x`, `node.y`).

use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap};

use crate::table::{value_to_string, Table};

/// plotly.express.colors.qualitative.Safe
pub const SAFE: [&str; 11] = [
    "rgb(136, 204, 238)",
    "rgb(204, 102, 119)",
    "rgb(221, 204, 119)",
    "rgb(17, 119, 51)",
    "rgb(51, 34, 136)",
    "rgb(170, 68, 153)",
    "rgb(68, 170, 153)",
    "rgb(153, 153, 51)",
    "rgb(136, 34, 85)",
    "rgb(102, 17, 0)",
    "rgb(136, 136, 136)",
];

/// Opacity of the results' flows: where flows cross, both stay visible.
const RAW_ALPHA: f64 = 0.55;
/// Flows from a catch-all box of the first column: "others", missing values.
const CATCH_ALL_COLOURS: [&str; 2] = ["rgb(176, 176, 176)", "rgb(208, 208, 208)"];

/// Space between boxes and their width (px), as Plotly draws them.
const PAD: f64 = 15.0;
const THICKNESS: f64 = 20.0;
/// Margins around the plot (px); the column titles sit in the top one.
const MARGIN: [f64; 4] = [25.0, 25.0, 60.0, 20.0];
/// The plot's height (px) grows with the boxes of its fullest column, within these.
const MIN_PLOT_HEIGHT: f64 = 380.0;
const MAX_PLOT_HEIGHT: f64 = 1000.0;
/// Plotly's layout keeps the space between boxes within 2/3 of the height.
const MAX_PADDED: f64 = 2.0 / 3.0;
/// Rounds of moving boxes toward the boxes they connect to (Plotly's number).
const ITERATIONS: usize = 50;

/// Where a box goes among the catch-alls at the bottom of its column: "others"
/// (values beyond the top ones), then missing values. None for a value.
fn catch_all(label: &str) -> Option<usize> {
    match label.trim().to_lowercase().as_str() {
        "others" => Some(0),
        "missing value" | "unknown" | "nan" | "none" | "null" | "" => Some(1),
        _ => None,
    }
}

/// A label's number; "9+" (as the app caps counts) just after 9.
fn number(label: &str) -> Option<f64> {
    let l = label.trim();
    let (l, plus) = match l.strip_suffix('+') {
        Some(rest) => (rest.trim(), 0.5),
        None => (l, 0.0),
    };
    l.parse::<f64>().ok().filter(|v| v.is_finite()).map(|v| v + plus)
}

fn ranks(order: &[usize]) -> Vec<usize> {
    let mut r = vec![0; order.len()];
    for (i, &id) in order.iter().enumerate() {
        r[id] = i;
    }
    r
}

/// The plot's height, the space between boxes and the px per row, as Plotly's
/// layout computes them, so that the boxes land where they are put.
struct Geometry {
    h: f64,
    py: f64,
    ky: f64,
}

/// Rows that each pass through one box per column, coloured by their box in
/// the first column.
struct Flows {
    /// per column: its boxes' labels, and the rows through each
    labels: Vec<Vec<String>>,
    sizes: Vec<Vec<f64>>,
    /// per gap (column c to c + 1): (box in c, box in c + 1, box in the first column) -> rows
    strands: Vec<BTreeMap<(usize, usize, usize), usize>>,
    /// per gap: (box in c, box in c + 1, rows), the strands of all colours together
    edges: Vec<Vec<(usize, usize, f64)>>,
}

impl Flows {
    /// From each column's label per row.
    fn new(cols: &[Vec<String>]) -> Flows {
        let k = cols.len();
        let n = cols.first().map_or(0, Vec::len);
        let mut labels: Vec<Vec<String>> = vec![Vec::new(); k];
        let mut sizes: Vec<Vec<f64>> = vec![Vec::new(); k];
        let mut ids: Vec<Vec<usize>> = Vec::with_capacity(k);
        for (c, col) in cols.iter().enumerate() {
            let mut index: HashMap<&str, usize> = HashMap::new();
            let mut row_ids = Vec::with_capacity(n);
            for v in col {
                let id = *index.entry(v.as_str()).or_insert_with(|| {
                    labels[c].push(v.clone());
                    sizes[c].push(0.0);
                    labels[c].len() - 1
                });
                sizes[c][id] += 1.0;
                row_ids.push(id);
            }
            ids.push(row_ids);
        }
        let gaps = k.saturating_sub(1);
        let mut strands = vec![BTreeMap::new(); gaps];
        for c in 0..gaps {
            for r in 0..n {
                *strands[c].entry((ids[c][r], ids[c + 1][r], ids[0][r])).or_insert(0) += 1;
            }
        }
        let edges = strands
            .iter()
            .map(|s| {
                let mut e: BTreeMap<(usize, usize), f64> = BTreeMap::new();
                for (&(u, v, _), &x) in s {
                    *e.entry((u, v)).or_insert(0.0) += x as f64;
                }
                e.into_iter().map(|((u, v), x)| (u, v, x)).collect()
            })
            .collect();
        Flows { labels, sizes, strands, edges }
    }

    fn geometry(&self) -> Geometry {
        let most = self.labels.iter().map(Vec::len).max().unwrap_or(1).max(1);
        let gaps = (most - 1) as f64;
        // room for the gaps and for the flows, and Plotly's limit on the gaps
        let h = (gaps * PAD + 200.0).max(gaps * PAD / MAX_PADDED).clamp(MIN_PLOT_HEIGHT, MAX_PLOT_HEIGHT);
        let py = if most > 1 { PAD.min(MAX_PADDED * h / gaps) } else { PAD };
        let ky = self
            .sizes
            .iter()
            .filter(|s| !s.is_empty())
            .map(|s| (h - (s.len() as f64 - 1.0) * py) / s.iter().sum::<f64>())
            .fold(f64::INFINITY, f64::min);
        Geometry { h, py, ky: if ky.is_finite() { ky } else { 0.0 } }
    }

    /// Each column with a number per box is shown in numeric order.
    fn numeric(&self, c: usize) -> bool {
        let values: Vec<&String> = self.labels[c].iter().filter(|l| catch_all(l).is_none()).collect();
        values.len() > 1 && values.iter().all(|l| number(l).is_some())
    }

    /// A column's boxes by a key (smallest on top), numbers by number, and the
    /// catch-alls at the bottom; ties go to the bigger box.
    fn arrange(&self, c: usize, numeric: bool, key: &[f64]) -> Vec<usize> {
        let (labels, sizes) = (&self.labels[c], &self.sizes[c]);
        let mut ids: Vec<usize> = (0..labels.len()).collect();
        ids.sort_by(|&a, &b| {
            let (ca, cb) = (catch_all(&labels[a]), catch_all(&labels[b]));
            // None (a value) sorts before Some (a catch-all)
            ca.cmp(&cb).then_with(|| {
                if ca.is_some() {
                    return std::cmp::Ordering::Equal;
                }
                let (ka, kb) = if numeric {
                    (number(&labels[a]).unwrap_or(0.0), number(&labels[b]).unwrap_or(0.0))
                } else {
                    (key[a], key[b])
                };
                ka.total_cmp(&kb).then(sizes[b].total_cmp(&sizes[a])).then_with(|| labels[a].cmp(&labels[b]))
            })
        });
        ids
    }

    /// Box centres (px) of a column stacked in an order from the top.
    fn centres(&self, c: usize, order: &[usize], g: &Geometry) -> Vec<f64> {
        let mut out = vec![0.0; order.len()];
        let mut y = 0.0;
        for &i in order {
            let h = self.sizes[c][i] * g.ky;
            out[i] = y + h / 2.0;
            y += h + g.py;
        }
        out
    }

    /// Per box of column c, the mean position of the boxes it connects to in the
    /// column before (`from_left`) or after, weighted by the rows.
    fn barycentres(&self, c: usize, other: &[f64], from_left: bool) -> Vec<f64> {
        let n = self.labels[c].len();
        let (mut s, mut w) = (vec![0.0; n], vec![0.0; n]);
        if from_left {
            for &(u, v, x) in &self.edges[c - 1] {
                s[v] += x * other[u];
                w[v] += x;
            }
        } else {
            for &(u, v, x) in &self.edges[c] {
                s[u] += x * other[v];
                w[u] += x;
            }
        }
        (0..n).map(|i| if w[i] > 0.0 { s[i] / w[i] } else { f64::MAX }).collect()
    }

    /// Crossings of the flows between column c and c + 1, each weighted by the
    /// rows of both flows: with the flows sorted by their box in column c, the
    /// pairs whose boxes in column c + 1 come in the other order (counted with a
    /// Fenwick tree, so big libraries stay quick).
    fn gap_crossings(&self, c: usize, order: &[Vec<usize>]) -> f64 {
        let (ra, rb) = (ranks(&order[c]), ranks(&order[c + 1]));
        let mut e: Vec<(usize, usize, f64)> = self.edges[c].iter().map(|&(u, v, x)| (ra[u], rb[v], x)).collect();
        e.sort_by_key(|&(a, b, _)| (a, b));
        let n = order[c + 1].len();
        let mut tree = vec![0.0; n + 1];
        let (mut seen, mut x) = (0.0, 0.0);
        for &(_, r, w) in &e {
            // rows of the flows so far (from boxes above) that end at or above this one's
            let mut at_or_above = 0.0;
            let mut i = r + 1;
            while i > 0 {
                at_or_above += tree[i];
                i &= i - 1;
            }
            x += w * (seen - at_or_above);
            let mut i = r + 1;
            while i <= n {
                tree[i] += w;
                i += i & i.wrapping_neg();
            }
            seen += w;
        }
        x
    }

    fn crossings(&self, order: &[Vec<usize>]) -> f64 {
        (0..self.edges.len()).map(|c| self.gap_crossings(c, order)).sum()
    }

    /// Each column's boxes from the top, with as few crossings as found: from
    /// two starts (the first column biggest first, and the order of the table),
    /// sweeps back and forth putting each box at the mean position of the boxes
    /// it connects to, then each box moved to the place in its column where its
    /// flows cross least (sifting). Numeric columns keep their order.
    fn order(&self, g: &Geometry) -> Vec<Vec<usize>> {
        let k = self.labels.len();
        if k == 0 {
            return Vec::new();
        }
        let numeric: Vec<bool> = (0..k).map(|c| self.numeric(c)).collect();
        let biggest: Vec<f64> = self.sizes[0].iter().map(|s| -s).collect();
        let mut by_size = vec![self.arrange(0, numeric[0], &biggest)];
        for c in 1..k {
            let bary = self.barycentres(c, &self.centres(c - 1, &by_size[c - 1], g), true);
            by_size.push(self.arrange(c, numeric[c], &bary));
        }
        let as_in_table: Vec<Vec<usize>> = (0..k)
            .map(|c| self.arrange(c, numeric[c], &(0..self.labels[c].len()).map(|i| i as f64).collect::<Vec<_>>()))
            .collect();
        let mut best: Option<(f64, Vec<Vec<usize>>)> = None;
        for start in [by_size, as_in_table] {
            let mut order = self.sweep(start, &numeric, g);
            self.sift(&mut order, &numeric);
            let cost = self.crossings(&order);
            if best.as_ref().is_none_or(|(b, _)| cost < *b - 1e-9) {
                best = Some((cost, order));
            }
        }
        best.map(|b| b.1).unwrap_or_default()
    }

    /// Barycentre sweeps back and forth; the order with the fewest crossings.
    fn sweep(&self, mut order: Vec<Vec<usize>>, numeric: &[bool], g: &Geometry) -> Vec<Vec<usize>> {
        let k = order.len();
        let mut best = order.clone();
        let mut best_cost = self.crossings(&best);
        for _ in 0..8 {
            for c in (0..k - 1).rev() {
                if !numeric[c] {
                    let bary = self.barycentres(c, &self.centres(c + 1, &order[c + 1], g), false);
                    order[c] = self.arrange(c, false, &bary);
                }
            }
            for c in 1..k {
                if !numeric[c] {
                    let bary = self.barycentres(c, &self.centres(c - 1, &order[c - 1], g), true);
                    order[c] = self.arrange(c, false, &bary);
                }
            }
            let cost = self.crossings(&order);
            if cost < best_cost - 1e-9 {
                best_cost = cost;
                best = order.clone();
            }
        }
        best
    }

    /// Moves each box (not a catch-all) to the place in its column where its
    /// flows cross the fewest others, until no move removes crossings.
    fn sift(&self, order: &mut [Vec<usize>], numeric: &[bool]) {
        let k = self.labels.len();
        // rows of crossings between a's and b's flows into one neighbouring column
        // with a above b: their boxes there (by rank, sorted) in the other order
        let above = |a: &[(usize, f64)], b: &[(usize, f64)]| -> f64 {
            let (mut j, mut lower, mut s) = (0, 0.0, 0.0);
            for &(rx, w) in a {
                while j < b.len() && b[j].0 < rx {
                    lower += b[j].1;
                    j += 1;
                }
                s += w * lower;
            }
            s
        };
        for _ in 0..8 {
            let mut better = false;
            for c in 0..k {
                if numeric[c] {
                    continue;
                }
                // per box: its flows' boxes in the columns before and after, as (rank, rows) by rank
                let n = self.labels[c].len();
                let (mut before, mut after) = (vec![Vec::new(); n], vec![Vec::new(); n]);
                if c > 0 {
                    let r = ranks(&order[c - 1]);
                    for &(u, v, x) in &self.edges[c - 1] {
                        before[v].push((r[u], x));
                    }
                }
                if c + 1 < k {
                    let r = ranks(&order[c + 1]);
                    for &(u, v, x) in &self.edges[c] {
                        after[u].push((r[v], x));
                    }
                }
                for l in before.iter_mut().chain(after.iter_mut()) {
                    l.sort_by_key(|&(r, _)| r);
                }
                // crossings of a's and b's flows with a above b
                let cross = |a: usize, b: usize| above(&before[a], &before[b]) + above(&after[a], &after[b]);
                let movable = order[c].iter().take_while(|&&i| catch_all(&self.labels[c][i]).is_none()).count();
                for v in order[c][..movable].to_vec() {
                    let i = order[c].iter().position(|&x| x == v).unwrap_or(0);
                    let (mut to, mut least, mut d) = (i, 0.0, 0.0);
                    for j in (0..i).rev() {
                        let u = order[c][j];
                        d += cross(v, u) - cross(u, v);
                        if d < least - 1e-9 {
                            (to, least) = (j, d);
                        }
                    }
                    d = 0.0;
                    for j in i + 1..movable {
                        let u = order[c][j];
                        d += cross(u, v) - cross(v, u);
                        if d < least - 1e-9 {
                            (to, least) = (j, d);
                        }
                    }
                    if to != i {
                        let x = order[c].remove(i);
                        order[c].insert(to, x);
                        better = true;
                    }
                }
            }
            if !better {
                break;
            }
        }
    }

    /// Each box's top (px from the plot's top): stacked in order, then moved
    /// toward the boxes it connects to as Plotly's own layout does, but
    /// without changing the order.
    fn place(&self, order: &[Vec<usize>], g: &Geometry) -> Vec<Vec<f64>> {
        let k = self.labels.len();
        let height = |c: usize, i: usize| self.sizes[c][i] * g.ky;
        let centre = |y0: &[Vec<f64>], c: usize, i: usize| y0[c][i] + height(c, i) / 2.0;
        let resolve = |y0: &mut [Vec<f64>]| {
            for c in 0..k {
                let ord = &order[c];
                let Some(&last) = ord.last() else { continue };
                // push overlapping boxes down
                let mut y = 0.0;
                for &i in ord {
                    if y0[c][i] < y {
                        y0[c][i] = y;
                    }
                    y = y0[c][i] + height(c, i) + g.py;
                }
                // and, past the bottom, back up
                let over = y - g.py - g.h;
                if over > 0.0 {
                    y0[c][last] -= over;
                    let mut y = y0[c][last];
                    for &i in ord[..ord.len() - 1].iter().rev() {
                        let d = y0[c][i] + height(c, i) + g.py - y;
                        if d > 0.0 {
                            y0[c][i] -= d;
                        }
                        y = y0[c][i];
                    }
                }
            }
        };
        let mut y0: Vec<Vec<f64>> = self.labels.iter().map(|l| vec![0.0; l.len()]).collect();
        resolve(&mut y0);
        let mut alpha = 1.0;
        for _ in 0..ITERATIONS {
            alpha *= 0.99;
            for c in (0..k.saturating_sub(1)).rev() {
                let n = self.labels[c].len();
                let (mut s, mut w) = (vec![0.0; n], vec![0.0; n]);
                for &(u, v, x) in &self.edges[c] {
                    s[u] += x * centre(&y0, c + 1, v);
                    w[u] += x;
                }
                for i in 0..n {
                    if w[i] > 0.0 {
                        let d = (s[i] / w[i] - centre(&y0, c, i)) * alpha;
                        y0[c][i] += d;
                    }
                }
            }
            resolve(&mut y0);
            for c in 1..k {
                let n = self.labels[c].len();
                let (mut s, mut w) = (vec![0.0; n], vec![0.0; n]);
                for &(u, v, x) in &self.edges[c - 1] {
                    s[v] += x * centre(&y0, c - 1, u);
                    w[v] += x;
                }
                for i in 0..n {
                    if w[i] > 0.0 {
                        let d = (s[i] / w[i] - centre(&y0, c, i)) * alpha;
                        y0[c][i] += d;
                    }
                }
            }
            resolve(&mut y0);
        }
        y0
    }

    /// The figure: `colour(label, i)` colours the flows of the first column's box
    /// with that label, the i-th biggest of its values.
    fn figure(&self, stage_names: &[&str], colour: impl Fn(&str, usize) -> String) -> Value {
        let k = self.labels.len();
        let g = self.geometry();
        let order = self.order(&g);
        let y0 = self.place(&order, &g);
        // Plotly takes a box's centre as a share of the plot (x of a nominal 1000 px)
        let x_of = |c: usize| if k > 1 { 0.01 + 0.98 * c as f64 / (k - 1) as f64 } else { 0.5 };
        let round = |v: f64| (v * 1e6).round() / 1e6;
        let mut index: Vec<Vec<usize>> = self.labels.iter().map(|l| vec![0; l.len()]).collect();
        let (mut labels, mut xs, mut ys, mut columns) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for c in 0..k {
            for &i in &order[c] {
                index[c][i] = labels.len();
                labels.push(self.labels[c][i].clone());
                columns.push(c);
                xs.push(round(x_of(c)));
                ys.push(round((y0[c][i] + self.sizes[c][i] * g.ky / 2.0) / g.h));
            }
        }
        // the first column's boxes: their colours (the palette from the biggest
        // box, whose flows fill most of the plot, on), and their order for the strands
        let mut colours = vec![String::new(); self.labels.first().map_or(0, Vec::len)];
        if let Some(first) = order.first() {
            let mut by_size = first.clone();
            by_size.sort_by(|&a, &b| self.sizes[0][b].total_cmp(&self.sizes[0][a]));
            let mut n = 0;
            for i in by_size {
                colours[i] = colour(&self.labels[0][i], n);
                if catch_all(&self.labels[0][i]).is_none() {
                    n += 1;
                }
            }
        }
        let rank0 = order.first().map(|o| ranks(o)).unwrap_or_default();
        let (mut source, mut target, mut value, mut link_colours) = (vec![], vec![], vec![], vec![]);
        for c in 0..self.strands.len() {
            let (ra, rb) = (ranks(&order[c]), ranks(&order[c + 1]));
            // Plotly draws flows in this order, and stacks the strands between the
            // same two boxes by it: flows to or from a catch-all first (beneath
            // the others), and between two boxes in the first column's order, so
            // that each colour keeps its place through every box
            let touches = |u: usize, v: usize| catch_all(&self.labels[c][u]).is_some() || catch_all(&self.labels[c + 1][v]).is_some();
            let mut s: Vec<(&(usize, usize, usize), &usize)> = self.strands[c].iter().collect();
            s.sort_by_key(|e| {
                let &(u, v, col) = e.0;
                (!touches(u, v), ra[u], rb[v], rank0[col])
            });
            for (&(u, v, col), &n) in s {
                source.push(index[c][u]);
                target.push(index[c + 1][v]);
                value.push(n);
                link_colours.push(colours[col].clone());
            }
        }
        let [l, r, t, b] = MARGIN;
        json!({
            "data": [{
                "type": "sankey",
                "arrangement": "snap",
                "textfont": {"family": "Arial, sans-serif", "size": 12, "color": "black"},
                "node": {
                    "label": labels,
                    "x": xs,
                    "y": ys,
                    // each box's column (the page filters by the box clicked)
                    "customdata": columns,
                    "color": vec!["#F2F2F2"; index.iter().map(Vec::len).sum()],
                    "pad": PAD, "thickness": THICKNESS,
                    "line": {"color": "black", "width": 0.5}
                },
                "link": {"source": source, "target": target, "value": value, "color": link_colours}
            }],
            "layout": {
                "height": (g.h + t + b).ceil(),
                "font": {"family": "Arial, sans-serif", "size": 12},
                "margin": {"l": l, "r": r, "t": t, "b": b},
                "annotations": stage_annotations(stage_names)
            }
        })
    }
}

/// A note in grey under a figure, a line for each of `lines` (a filtered
/// Sankey says which rows it shows); the figure grows by its height.
pub fn add_note(fig: &mut Value, lines: &[String]) {
    if lines.is_empty() {
        return;
    }
    let extra = 10.0 + 17.0 * lines.len() as f64;
    // the text Plotly reads as markup: <br> only
    let esc = |s: &str| s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;");
    let text = lines.iter().map(|l| esc(l)).collect::<Vec<_>>().join("<br>");
    let layout = &mut fig["layout"];
    let b = layout["margin"]["b"].as_f64().unwrap_or(0.0);
    layout["margin"]["b"] = json!(b + extra);
    if let Some(h) = layout["height"].as_f64() {
        layout["height"] = json!(h + extra);
    }
    let note = json!({
        "x": 0, "y": 0, "xref": "paper", "yref": "paper", "xanchor": "left", "yanchor": "top", "yshift": -6,
        "align": "left", "showarrow": false, "text": text, "font": {"size": 12, "color": "#555555"}
    });
    match layout["annotations"].as_array_mut() {
        Some(a) => a.push(note),
        None => layout["annotations"] = json!([note]),
    }
}

/// Column titles above the plot.
fn stage_annotations(names: &[&str]) -> Vec<Value> {
    let n = names.len().saturating_sub(1).max(1) as f64;
    names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            let xanchor = if i == 0 { "left" } else if i == names.len() - 1 { "right" } else { "center" };
            json!({
                "x": i as f64 / n, "y": 1, "xref": "paper", "yref": "paper",
                "yanchor": "bottom", "yshift": 8,
                "text": name, "showarrow": false,
                "font": {"size": 14, "color": "black"}, "xanchor": xanchor
            })
        })
        .collect()
}

/// A palette colour, or the grey of a catch-all, with an opacity.
fn palette(label: &str, i: usize, alpha: Option<f64>) -> String {
    let rgb = match catch_all(label) {
        Some(r) => CATCH_ALL_COLOURS[r],
        None => SAFE[i % SAFE.len()],
    };
    match alpha {
        Some(a) => rgb.replace("rgb", "rgba").replace(')', &format!(", {a})")),
        None => rgb.to_string(),
    }
}

/// The library Sankey's columns: the spectra's column, and its title in the diagram.
pub const LIBRARY_STAGES: [(&str, &str); 4] =
    [("msMassAnalyzer", "Mass Analyzer"), ("Ion_Mode", "Ion Mode"), ("Adduct", "Adduct"), ("collision_energy", "Collision Energy")];

/// Each stage's box of each spectrum: its value as a string, "unknown" when it is
/// missing or "nan" (or the spectra lack the column), ion modes in lower case
/// ("positive" and "Positive": one box).
fn library_boxes(df: &Table) -> Vec<Vec<String>> {
    LIBRARY_STAGES
        .iter()
        .map(|(col, _)| {
            if !df.has(col) {
                return vec!["unknown".to_string(); df.len()];
            }
            df.column_values(col)
                .iter()
                .map(|v| {
                    let s = value_to_string(v);
                    let s = if *col == "Ion_Mode" { s.to_lowercase() } else { s };
                    if v.is_null() || s == "nan" || s.trim().is_empty() { "unknown".to_string() } else { s }
                })
                .collect()
        })
        .collect()
}

/// The library spectra's boxes in the library Sankey, a column per stage named by
/// its title: what the diagram's filters name (`Group::filters`).
pub fn library_labels(df: &Table) -> Table {
    let boxes = library_boxes(df);
    Table {
        columns: LIBRARY_STAGES.iter().map(|(_, title)| title.to_string()).collect(),
        rows: (0..df.len()).map(|r| boxes.iter().map(|b| json!(b[r])).collect()).collect(),
    }
}

/// Sankey of the available library spectra: analyzer → ion mode → adduct → collision energy.
/// Returns None when one of the required columns is missing (as the Streamlit page did).
pub fn library_sankey(df: &Table) -> Option<Value> {
    if LIBRARY_STAGES.iter().any(|(col, _)| !df.has(col)) {
        return None;
    }
    let titles: Vec<&str> = LIBRARY_STAGES.iter().map(|(_, title)| *title).collect();
    Some(Flows::new(&library_boxes(df)).figure(&titles, |l, i| palette(l, i, Some(0.3))))
}

/// Port of `raw_data_sankey(df, col1, col2, col3, col4)`: each column's top 10
/// values and "others", of the table's `rows` (places in it; all without).
pub fn raw_data_sankey(df: &Table, cols: &[String], rows: Option<&[usize]>) -> Value {
    // 1) Collapse each column to its top 10 values + "others" (NaN → others).
    let stage_vals: Vec<Vec<String>> = cols
        .iter()
        .map(|c| {
            let vals = match rows {
                None => df.column_values(c),
                Some(rows) => {
                    let j = df.col(c);
                    rows.iter().map(|&i| j.and_then(|j| df.rows.get(i)?.get(j)).cloned().unwrap_or(Value::Null)).collect()
                }
            };
            let mut counts: Vec<(String, usize, usize)> = Vec::new(); // (key, count, first_seen)
            let mut pos: HashMap<String, usize> = HashMap::new();
            for (i, v) in vals.iter().enumerate() {
                if v.is_null() {
                    continue;
                }
                let k = value_to_string(v);
                match pos.get(&k) {
                    Some(&p) => counts[p].1 += 1,
                    None => {
                        pos.insert(k.clone(), counts.len());
                        counts.push((k, 1, i));
                    }
                }
            }
            counts.sort_by(|a, b| b.1.cmp(&a.1).then(a.2.cmp(&b.2)));
            let top: std::collections::HashSet<String> = counts.into_iter().take(10).map(|c| c.0).collect();
            vals.iter()
                .map(|v| {
                    let k = value_to_string(v);
                    if !v.is_null() && top.contains(&k) { k } else { "others".to_string() }
                })
                .collect()
        })
        .collect();
    let names: Vec<&str> = cols.iter().map(|s| s.as_str()).collect();
    Flows::new(&stage_vals).figure(&names, |l, i| palette(l, i, Some(RAW_ALPHA)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rows(r: &[&[&str]]) -> Vec<Vec<String>> {
        // rows to columns
        (0..r[0].len()).map(|c| r.iter().map(|row| row[c].to_string()).collect()).collect()
    }

    fn column(fig: &Value, x: f64) -> Vec<String> {
        // a column's labels from the top, by the positions given to Plotly
        let node = &fig["data"][0]["node"];
        let mut boxes: Vec<(f64, String)> = (0..node["label"].as_array().unwrap().len())
            .filter(|&i| (node["x"][i].as_f64().unwrap() - x).abs() < 1e-6)
            .map(|i| (node["y"][i].as_f64().unwrap(), node["label"][i].as_str().unwrap().to_string()))
            .collect();
        boxes.sort_by(|a, b| a.0.total_cmp(&b.0));
        boxes.into_iter().map(|b| b.1).collect()
    }

    #[test]
    fn raw_sankey_links() {
        let df = Table {
            columns: vec!["a".into(), "b".into()],
            rows: vec![
                vec![json!("x"), json!(1)],
                vec![json!("x"), json!(1)],
                vec![json!("y"), Value::Null],
            ],
        };
        let fig = raw_data_sankey(&df, &["a".to_string(), "b".to_string()], None);
        let labels = fig["data"][0]["node"]["label"].as_array().unwrap();
        assert_eq!(labels, &vec![json!("x"), json!("y"), json!("1"), json!("others")]);
        // each box says its column (what a click on it filters)
        assert_eq!(fig["data"][0]["node"]["customdata"], json!([0, 0, 1, 1]));
        // of some rows only: their values
        let some = raw_data_sankey(&df, &["a".to_string(), "b".to_string()], Some(&[2]));
        assert_eq!(some["data"][0]["node"]["label"], json!(["y", "others"]));
        // y's flow ends in "others", so it is drawn first (beneath)
        assert_eq!(fig["data"][0]["link"]["value"], json!([1, 2]));
        assert_eq!(fig["data"][0]["link"]["color"], json!(["rgba(204, 102, 119, 0.55)", "rgba(136, 204, 238, 0.55)"]));
    }

    #[test]
    fn boxes_are_ordered_so_that_flows_do_not_cross() {
        // in the order of the table "p" would be on top, and b's flow to q would
        // cross a's to p
        let f = Flows::new(&rows(&[&["a", "p"], &["b", "q"], &["b", "q"], &["b", "q"]]));
        let fig = f.figure(&["one", "two"], |l, i| palette(l, i, None));
        assert_eq!(column(&fig, 0.01), ["b", "a"], "the biggest box on top");
        assert_eq!(column(&fig, 0.99), ["q", "p"]);
        let g = f.geometry();
        assert_eq!(f.crossings(&f.order(&g)), 0.0);
        // a tangle of three columns comes out without crossings
        let t = rows(&[
            &["d1", "urine", "Primates"], &["d2", "leaf", "Plants"], &["d3", "urine", "Primates"],
            &["d1", "urine", "Primates"], &["d4", "fruit", "Plants"], &["d2", "leaf", "Plants"],
            &["d5", "serum", "Primates"], &["d4", "fruit", "Plants"], &["d5", "serum", "Primates"],
        ]);
        let f = Flows::new(&t);
        let order = f.order(&f.geometry());
        assert_eq!(f.crossings(&order), 0.0);
    }

    #[test]
    fn numbers_in_numeric_order_and_catch_alls_at_the_bottom() {
        let t = rows(&[
            &["orbitrap", "35.0"], &["unknown", "5.0"], &["orbitrap", "unknown"], &["qtof", "120.0"],
            &["orbitrap", "10.0"], &["others", "35.0"], &["qtof", "others"], &["qtof", "10.0"],
        ]);
        let f = Flows::new(&t);
        let fig = f.figure(&["Analyzer", "Energy"], |l, i| palette(l, i, Some(0.3)));
        assert_eq!(column(&fig, 0.99), ["5.0", "10.0", "35.0", "120.0", "others", "unknown"]);
        let first = column(&fig, 0.01);
        assert_eq!(&first[2..], ["others", "unknown"]);
        // catch-alls get greys, the values the palette from the top
        let link = &fig["data"][0]["link"];
        let node = &fig["data"][0]["node"];
        let colour_of = |label: &str| {
            let n = (0..node["label"].as_array().unwrap().len()).find(|&i| node["label"][i] == json!(label) && node["x"][i].as_f64().unwrap() < 0.5).unwrap();
            let l = (0..link["source"].as_array().unwrap().len()).find(|&j| link["source"][j] == json!(n)).unwrap();
            link["color"][l].as_str().unwrap().to_string()
        };
        assert_eq!(colour_of(&first[0]), "rgba(136, 204, 238, 0.3)");
        assert_eq!(colour_of(&first[1]), "rgba(204, 102, 119, 0.3)");
        assert_eq!(colour_of("others"), "rgba(176, 176, 176, 0.3)");
        assert_eq!(colour_of("unknown"), "rgba(208, 208, 208, 0.3)");
        // flows to or from a catch-all are drawn first, beneath the others
        let catch = |j: usize| ["others", "unknown"].iter().any(|c| node["label"][link["source"][j].as_u64().unwrap() as usize] == json!(c) || node["label"][link["target"][j].as_u64().unwrap() as usize] == json!(c));
        let drawn: Vec<bool> = (0..link["source"].as_array().unwrap().len()).map(catch).collect();
        assert!(drawn.contains(&true) && drawn.windows(2).all(|w| w[0] || !w[1]), "{drawn:?}");
    }

    #[test]
    fn strands_keep_the_first_columns_order_and_boxes_fit_the_plot() {
        // two colours meet in p and go on to x together
        let t = rows(&[&["a", "p", "x"], &["b", "p", "x"], &["a", "p", "x"], &["b", "q", "y"], &["c", "q", "x"]]);
        let f = Flows::new(&t);
        let fig = f.figure(&["1", "2", "3"], |l, i| palette(l, i, None));
        let first = column(&fig, 0.01);
        let node = &fig["data"][0]["node"];
        let link = &fig["data"][0]["link"];
        let id = |label: &str, x: f64| {
            (0..node["label"].as_array().unwrap().len())
                .find(|&i| node["label"][i] == json!(label) && (node["x"][i].as_f64().unwrap() - x).abs() < 1e-6)
                .unwrap()
        };
        let links = link["source"].as_array().unwrap().len();
        let colour_from = |b: usize| link["color"][(0..links).find(|&j| link["source"][j] == json!(b)).unwrap()].clone();
        let (p, x) = (id("p", 0.5), id("x", 0.99));
        // the strands p -> x, in the order Plotly stacks them (by index), are
        // a's and b's in the order of a and b in the first column
        let strands: Vec<Value> = (0..links)
            .filter(|&j| link["source"][j] == json!(p) && link["target"][j] == json!(x))
            .map(|j| link["color"][j].clone())
            .collect();
        let expect: Vec<Value> = first.iter().filter(|l| *l == "a" || *l == "b").map(|l| colour_from(id(l, 0.01))).collect();
        assert_eq!(strands, expect);
        // boxes do not overlap and stay inside the plot
        let g = f.geometry();
        let ord = f.order(&g);
        let y0 = f.place(&ord, &g);
        for c in 0..3 {
            let mut bottom = -g.py;
            for &i in &ord[c] {
                assert!(y0[c][i] >= bottom + g.py - 1e-6 && y0[c][i] >= -1e-6);
                bottom = y0[c][i] + f.sizes[c][i] * g.ky;
            }
            assert!(bottom <= g.h + 1e-6);
        }
        assert_eq!(fig["layout"]["height"], json!(460.0));
    }

    #[test]
    fn crossings_are_counted_as_pair_by_pair() {
        let mut seed: u64 = 3;
        let mut rnd = |n: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) % n) as usize
        };
        let t: Vec<Vec<String>> = (0..400).map(|_| vec![format!("a{}", rnd(7)), format!("b{}", rnd(9)), format!("c{}", rnd(5))]).collect();
        let t: Vec<Vec<&str>> = t.iter().map(|r| r.iter().map(String::as_str).collect()).collect();
        let t: Vec<&[&str]> = t.iter().map(|r| r.as_slice()).collect();
        let f = Flows::new(&rows(&t));
        for order in [f.order(&f.geometry()), f.labels.iter().map(|l| (0..l.len()).collect()).collect()] {
            for c in 0..2 {
                let (ra, rb) = (ranks(&order[c]), ranks(&order[c + 1]));
                let e = &f.edges[c];
                let mut brute = 0.0;
                for i in 0..e.len() {
                    for j in i + 1..e.len() {
                        if (ra[e[i].0] as i64 - ra[e[j].0] as i64) * (rb[e[i].1] as i64 - rb[e[j].1] as i64) < 0 {
                            brute += e[i].2 * e[j].2;
                        }
                    }
                }
                assert_eq!(f.gap_crossings(c, &order), brute);
            }
        }
    }

    #[test]
    fn capped_counts_read_as_numbers() {
        assert_eq!(number("9+"), Some(9.5));
        assert_eq!(number(" 35.0 "), Some(35.0));
        assert_eq!(number("CCMSLIB00005884023"), None);
        let t = rows(&[&["9+", "x"], &["0", "y"], &["2", "x"], &["9+", "y"], &["10", "x"]]);
        let fig = Flows::new(&t).figure(&["n", "m"], |l, i| palette(l, i, None));
        assert_eq!(column(&fig, 0.01), ["0", "2", "9+", "10"]);
    }

    #[test]
    fn many_boxes_make_a_taller_plot() {
        let energies: Vec<String> = (1..=26).map(|e| format!("{e}.0")).collect();
        let t: Vec<Vec<&str>> = energies.iter().map(|e| vec!["orbitrap", e.as_str()]).collect();
        let t: Vec<&[&str]> = t.iter().map(|r| r.as_slice()).collect();
        let f = Flows::new(&rows(&t));
        let g = f.geometry();
        assert_eq!((g.h, g.py), (575.0, 15.0), "25 gaps of 15 px and room for the flows");
    }
}
