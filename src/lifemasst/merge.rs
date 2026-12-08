//! LifeMASST's merge step: the MASST matches, the Wikidata organisms and ReDU's
//! sample counts onto the taxa of a tree (port of
//! external/LifeMASST/code/merging_wd_mt_rd.py as the app runs it: both
//! fallbacks on, the same match level for MASST and Wikidata).

use anyhow::{bail, Result};
use std::collections::{BTreeMap, HashMap, HashSet};

use super::frame::{unique_or_join, Cell, Frame};

pub const LEVELS: [&str; 7] = ["NCBISpecies", "NCBIGenus", "NCBIFamily", "NCBIOrder", "NCBIClass", "NCBIPhylum", "NCBIKingdom"];
const OTT: &str = "OpenTreeOfLifeTaxonomyID";
const SPECIAL_OTT: [(&str, &str); 6] =
    [("542509", "1053308"), ("271555", "182319"), ("770315", "5341349"), ("ott542509", "ott1053308"), ("ott271555", "ott182319"), ("ott770315", "ott5341349")];

/// The (score, matching peaks) pairs that decide whether anything of a set of
/// matches is left at a pair of thresholds: those no other match beats on both.
/// The tree page's strictness sliders keep a taxon when one of these passes.
pub fn frontier(mut pairs: Vec<(f64, i64)>) -> Vec<(f64, i64)> {
    pairs.retain(|p| p.0.is_finite());
    pairs.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)));
    let mut out: Vec<(f64, i64)> = Vec::new();
    for p in pairs {
        if out.last().is_none_or(|last| p.1 > last.1) {
            out.push(p);
        }
    }
    out
}

/// A frontier as text in a table cell ("0.91:9;0.85:12"), and back; joined cells
/// ("a, b") read as one list.
pub fn frontier_text(f: &[(f64, i64)]) -> String {
    f.iter().map(|(s, p)| format!("{}:{p}", (s * 1000.0).round() / 1000.0)).collect::<Vec<_>>().join(";")
}

pub fn parse_frontier(s: &str) -> Vec<(f64, i64)> {
    s.split([';', ',', ' '])
        .filter_map(|t| {
            let (a, b) = t.split_once(':')?;
            Some((a.trim().parse().ok()?, b.trim().parse().ok()?))
        })
        .collect()
}

/// Per tree taxon and molecule, the frontier of the matches behind each level it
/// is painted at (the page's sliders choose the level from these).
pub type Frontiers = BTreeMap<String, BTreeMap<String, BTreeMap<String, Vec<(f64, i64)>>>>;

pub fn level_label(level: &str) -> &'static str {
    match level {
        "NCBISpecies" => "species",
        "NCBIGenus" => "genus",
        "NCBIFamily" => "family",
        "NCBIOrder" => "order",
        "NCBIClass" => "class",
        "NCBIPhylum" => "phylum",
        "NCBIKingdom" => "kingdom",
        _ => "",
    }
}

fn match_key(level: &str) -> String {
    match level {
        OTT | "NCBI_ID" => level.to_string(),
        l => format!("NCBI_ID_{}", l.trim_start_matches("NCBI")),
    }
}

fn remap(f: &mut Frame, col: &str) {
    if let Some(c) = f.col(col) {
        for r in f.rows.iter_mut() {
            if let Cell::Str(s) = &r[c] {
                if let Some((_, to)) = SPECIAL_OTT.iter().find(|(from, _)| *from == s) {
                    r[c] = Cell::Str(to.to_string());
                }
            }
        }
    }
}

fn add_prefix(f: &mut Frame, col: &str, prefix: &str) {
    if let Some(c) = f.col(col) {
        for r in f.rows.iter_mut() {
            if !r[c].is_na() {
                let s = r[c].py_str();
                if !s.starts_with(prefix) {
                    r[c] = Cell::Str(format!("{prefix}{s}"));
                }
            }
        }
    }
}

fn numeric(f: &mut Frame, col: &str, ints: bool) {
    if let Some(c) = f.col(col) {
        for r in f.rows.iter_mut() {
            r[c] = match r[c].num() {
                Some(x) if ints && x.fract() == 0.0 => Cell::Int(x as i64),
                Some(x) => Cell::Float(x),
                None => Cell::Na,
            };
        }
    }
}

fn cols_with(f: &Frame, prefix: &str) -> Vec<String> {
    f.columns.iter().filter(|c| c.starts_with(prefix)).cloned().collect()
}

#[derive(Clone, Copy)]
enum Agg {
    Max,
    NanSum,
    Present,
    Join,
    Sum,
}

/// `df.groupby(key, as_index=False).agg(...)`: missing keys dropped, groups in key order.
/// Returns the frame and, per aggregated column, whether pandas would hold it as floats.
fn group(f: &Frame, key: &str, aggs: &[(String, Agg)]) -> (Frame, HashMap<String, bool>) {
    let k = f.col(key).expect("group key");
    let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, r) in f.rows.iter().enumerate() {
        if let Some(kv) = r[k].key() {
            groups.entry(kv).or_default().push(i);
        }
    }
    let mut out = Frame::new(std::iter::once(key.to_string()).chain(aggs.iter().map(|a| a.0.clone())).collect());
    let mut floats: HashMap<String, bool> = HashMap::new();
    let idx: Vec<usize> = aggs.iter().map(|(c, _)| f.col(c).expect("aggregated column")).collect();
    for rows in groups.values() {
        let mut row = vec![f.rows[rows[0]][k].clone()];
        for ((name, how), &c) in aggs.iter().zip(&idx) {
            let vals: Vec<&Cell> = rows.iter().map(|&i| &f.rows[i][c]).collect();
            let nums: Vec<f64> = vals.iter().filter_map(|v| v.num()).collect();
            let cell = match how {
                Agg::Max => nums.iter().copied().reduce(f64::max).map(Cell::Float).unwrap_or(Cell::Na),
                Agg::NanSum | Agg::Present => {
                    if nums.is_empty() {
                        Cell::Na
                    } else {
                        Cell::Int(nums.iter().sum::<f64>() as i64)
                    }
                }
                Agg::Sum => Cell::Int(nums.iter().sum::<f64>() as i64),
                Agg::Join => unique_or_join(&vals),
            };
            if cell.is_na() && matches!(how, Agg::NanSum | Agg::Present) {
                floats.insert(name.clone(), true);
            }
            row.push(cell);
        }
        out.rows.push(row);
    }
    (out, floats)
}

/// The levels of the lineage, for the rows of `f`, by `key` (when `f` lacks them).
fn with_levels(f: &Frame, lineage: &Frame, key: &str) -> Result<Frame> {
    let missing: Vec<&str> = LEVELS.iter().copied().filter(|l| !f.has(l)).collect();
    if missing.is_empty() {
        return Ok(f.clone());
    }
    let mut need = vec![key];
    need.extend(&missing);
    if let Some(m) = need.iter().find(|c| !lineage.has(c)) {
        bail!("Missing required lineage column {m}");
    }
    Ok(f.merge_left(&lineage.select(&need).drop_duplicates(key), key))
}

/// Each source row's most specific level whose taxon is somewhere in the tree.
fn best_levels(src: &Frame, valid: &HashMap<&str, HashSet<String>>) -> Vec<Option<&'static str>> {
    (0..src.len())
        .map(|r| {
            LEVELS.iter().copied().find(|l| {
                let v = src.get(r, l);
                !v.is_na() && valid.get(l).map(|s| s.contains(&v.py_str())).unwrap_or(false)
            })
        })
        .collect()
}

fn tree_backbone(tf: &Frame, cols: &[&str], tree_key: &str, lineage: &Frame, key: &str) -> Result<Frame> {
    let mut want: Vec<&str> = Vec::new();
    for c in cols {
        if tf.has(c) && !want.contains(c) {
            want.push(c);
        }
    }
    let out = tf.select(&want).drop_duplicates(tree_key);
    with_levels(&out, lineage, key)
}

fn present(cell: &Cell) -> bool {
    cell.num().unwrap_or(0.0) > 0.0
}

/// A MASST match of a taxon: its best score, or 0 for matches without one (a
/// MassQL query's). No value where the molecule was not found.
fn masst_present(cell: &Cell) -> bool {
    cell.num().is_some_and(|x| x >= 0.0)
}

/// `build_wd_fallback_table`: per tree taxon, the most specific level at which
/// Wikidata reports the molecule there.
fn wd_fallback(df_wd: &Frame, lineage: &Frame, tf: &Frame, key: &str, tree_key: &str) -> Result<Frame> {
    let wd_cols = cols_with(df_wd, "wd_");
    let wd = with_levels(df_wd, lineage, key)?;
    let mut out = tree_backbone(tf, &[&[tree_key, key][..], &LEVELS[..]].concat(), tree_key, lineage, key)?;
    let valid: HashMap<&str, HashSet<String>> = LEVELS
        .iter()
        .map(|&l| (l, (0..out.len()).filter_map(|r| out.get(r, l).key()).collect()))
        .collect();
    let best = best_levels(&wd, &valid);
    for col in &wd_cols {
        let mut labels = vec![Cell::Na; out.len()];
        let c = wd.col(col).unwrap();
        for &level in LEVELS.iter().rev() {
            let taxa: HashSet<String> = (0..wd.len())
                .filter(|&r| present(&wd.rows[r][c]) && best[r] == Some(level))
                .filter_map(|r| wd.get(r, level).key())
                .collect();
            if taxa.is_empty() {
                continue;
            }
            for (i, lab) in labels.iter_mut().enumerate() {
                if out.get(i, level).key().map(|v| taxa.contains(&v)).unwrap_or(false) {
                    *lab = Cell::Str(level_label(level).into());
                }
            }
        }
        out.set(col, labels);
    }
    let mut cols = vec![tree_key];
    cols.extend(wd_cols.iter().map(String::as_str));
    Ok(out.select(&cols))
}

/// `build_masst_fallback_table`: per tree taxon, the most specific level at which
/// a MASST match lies, and the matched taxa that put it there.
fn masst_fallback(df_masst: &Frame, lineage: &Frame, tf: &Frame, key: &str, tree_key: &str) -> Result<(Frame, Frontiers)> {
    let mut frontiers = Frontiers::new();
    let cos_cols = cols_with(df_masst, "masstCosine_");
    if cos_cols.is_empty() {
        return Ok((tf.select(&[tree_key]).drop_duplicates(tree_key), frontiers));
    }
    let masst = with_levels(df_masst, lineage, key)?;
    let out = tree_backbone(tf, &[&[tree_key, key, "NCBI_ID", "ItemRank"][..], &LEVELS[..]].concat(), tree_key, lineage, key)?;
    let rank = |r: usize| out.get(r, "ItemRank").py_str();
    let has_rank = out.has("ItemRank");
    let mut valid: HashMap<&str, HashSet<String>> = LEVELS
        .iter()
        .map(|&l| (l, (0..out.len()).filter_map(|r| out.get(r, l).key()).collect()))
        .collect();
    if has_rank {
        let species: HashSet<String> = (0..out.len()).filter(|&r| rank(r) != "subspecies").filter_map(|r| out.get(r, "NCBISpecies").key()).collect();
        valid.insert("NCBISpecies", species);
    }
    let best = best_levels(&masst, &valid);
    let node = |i: usize| out.get(i, tree_key).py_str();
    let mut flexible: Vec<(String, Vec<Cell>)> = Vec::new();
    for col in &cos_cols {
        let suffix = col.trim_start_matches("masstCosine_");
        let c = masst.col(col).unwrap();
        let fc = masst.col(&format!("masstFrontier_{suffix}"));
        let mut labels = vec![Cell::Na; out.len()];
        let obs: Vec<usize> = (0..masst.len()).filter(|&r| masst_present(&masst.rows[r][c]) && best[r].is_some()).collect();
        if !obs.is_empty() {
            for &level in LEVELS.iter().rev() {
                let taxa: HashSet<String> = obs.iter().filter(|&&r| best[r] == Some(level)).filter_map(|&r| masst.get(r, level).key()).collect();
                if taxa.is_empty() {
                    continue;
                }
                // the matches behind each taxon at this level, for the page's sliders
                let mut behind: HashMap<String, Vec<(f64, i64)>> = HashMap::new();
                if let Some(fc) = fc {
                    for &r in obs.iter().filter(|&&r| best[r] == Some(level)) {
                        if let Some(v) = masst.get(r, level).key() {
                            behind.entry(v).or_default().extend(parse_frontier(&masst.rows[r][fc].py_str()));
                        }
                    }
                }
                for (i, lab) in labels.iter_mut().enumerate() {
                    let mut hit = out.get(i, level).key().map(|v| taxa.contains(&v)).unwrap_or(false);
                    if level == "NCBISpecies" && has_rank {
                        hit &= out.get(i, "ItemRank").is_na() || rank(i) != "subspecies";
                    }
                    if hit {
                        *lab = Cell::Str(level_label(level).into());
                        if let Some(f) = out.get(i, level).key().and_then(|v| behind.get(&v)).filter(|f| !f.is_empty()) {
                            frontiers.entry(node(i)).or_default().entry(suffix.to_string()).or_default().insert(level_label(level).to_string(), frontier(f.clone()));
                        }
                    }
                }
            }
        }
        flexible.push((format!("masstFlexibleMatch_{suffix}"), labels));
    }
    // subspecies nodes the matches name directly
    if has_rank && out.has("NCBI_ID") && masst.has("NCBI_ID") {
        let subsp: HashSet<String> = (0..out.len()).filter(|&r| rank(r) == "subspecies").filter_map(|r| out.get(r, "NCBI_ID").key()).collect();
        if !subsp.is_empty() {
            for (col, (_, labels)) in cos_cols.iter().zip(flexible.iter_mut()) {
                let c = masst.col(col).unwrap();
                let suffix = col.trim_start_matches("masstCosine_");
                let fc = masst.col(&format!("masstFrontier_{suffix}"));
                let mut hit: HashMap<String, Vec<(f64, i64)>> = HashMap::new();
                for r in (0..masst.len()).filter(|&r| masst_present(&masst.rows[r][c])) {
                    let Some(id) = masst.get(r, "NCBI_ID").key().filter(|id| subsp.contains(id)) else { continue };
                    let pairs = fc.map(|fc| parse_frontier(&masst.rows[r][fc].py_str())).unwrap_or_default();
                    hit.entry(id).or_default().extend(pairs);
                }
                for (i, lab) in labels.iter_mut().enumerate() {
                    if rank(i) == "subspecies" {
                        if let Some(pairs) = hit.get(&out.get(i, "NCBI_ID").py_str()) {
                            *lab = Cell::Str("subspecies".into());
                            if !pairs.is_empty() {
                                frontiers.entry(node(i)).or_default().entry(suffix.to_string()).or_default().insert("subspecies".into(), frontier(pairs.clone()));
                            }
                        }
                    }
                }
            }
        }
    }
    // masstTopTaxa_*: the three matched taxa (by files) behind each painted node
    let names: Vec<String> = (0..masst.len()).map(|r| best[r].map(|l| masst.get(r, l).py_str()).unwrap_or_default()).collect();
    let tk = out.col(tree_key).unwrap();
    let mut top_cols: Vec<(String, Vec<Cell>)> = Vec::new();
    for (col, (_, labels)) in cos_cols.iter().zip(&flexible) {
        let suffix = col.trim_start_matches("masstCosine_");
        let mut top = vec![Cell::Na; out.len()];
        let c = masst.col(col).unwrap();
        let count_c = masst.col(&format!("masstCounts_{suffix}"));
        let obs: Vec<usize> = (0..masst.len()).filter(|&r| best[r].is_some() && masst_present(&masst.rows[r][c])).collect();
        for &level in LEVELS.iter() {
            if !out.has(level) || !masst.has(level) || obs.is_empty() {
                continue;
            }
            let label = level_label(level);
            let src: Vec<usize> = obs.iter().copied().filter(|&r| best[r] == Some(level) && !masst.get(r, level).is_na()).collect();
            if src.is_empty() {
                continue;
            }
            let nodes: Vec<usize> = (0..out.len()).filter(|&i| labels[i] == Cell::Str(label.into())).collect();
            if nodes.is_empty() {
                continue;
            }
            // (node, name, level) -> files, in key order
            let mut by_src: HashMap<String, Vec<usize>> = HashMap::new();
            for &r in &src {
                by_src.entry(masst.get(r, level).py_str()).or_default().push(r);
            }
            let mut agg: BTreeMap<(String, String, String), i64> = BTreeMap::new();
            for &i in &nodes {
                let Some(v) = out.get(i, level).key() else { continue };
                for &r in by_src.get(&v).map(|v| v.as_slice()).unwrap_or(&[]) {
                    let cnt = count_c.and_then(|cc| masst.rows[r][cc].num()).map(|x| x as i64).unwrap_or(1);
                    *agg.entry((out.rows[i][tk].py_str(), names[r].clone(), level.to_string())).or_default() += cnt;
                }
            }
            let mut per_node: HashMap<String, Vec<(String, String, i64)>> = HashMap::new();
            for ((node, name, lv), n) in agg {
                per_node.entry(node).or_default().push((name, lv, n));
            }
            for &i in &nodes {
                if let Some(entries) = per_node.get(&out.rows[i][tk].py_str()) {
                    let mut e = entries.clone();
                    e.sort_by(|a, b| b.2.cmp(&a.2)); // nlargest(3): ties keep their order
                    let s: Vec<String> = e.iter().take(3).map(|(name, lv, n)| format!("{name} ({n}, {})", level_label(lv))).collect();
                    top[i] = Cell::Str(s.join("; "));
                }
            }
        }
        top_cols.push((format!("masstTopTaxa_{suffix}"), top));
    }
    let mut result = Frame::new(vec![tree_key.to_string()]);
    result.rows = out.rows.iter().map(|r| vec![r[tk].clone()]).collect();
    for (name, values) in flexible.into_iter().chain(top_cols) {
        result.set(&name, values);
    }
    Ok((result, frontiers))
}

/// The merged table (merged_metadata.tsv) and how many kingdoms it spans.
pub fn merge(redu: &Frame, masst_in: &Frame, wd_in: &Frame, lineage_in: &Frame, tf_in: &Frame, tax_id: &str, prefix: &str, level: &str) -> Result<(Frame, usize, Frontiers)> {
    let ott = tax_id == "ott" || tax_id == OTT;
    let key = if ott { OTT } else { "NCBI_ID" };
    let tree_key = if ott { OTT } else { tax_id };
    let mk = match_key(level);
    let prefixing = !prefix.is_empty() && prefix != "true";
    let (mut masst, mut wd, mut lineage, mut tf) = (masst_in.clone(), wd_in.clone(), lineage_in.clone(), tf_in.clone());
    if ott {
        remap(&mut lineage, OTT);
        remap(&mut tf, OTT);
    }
    let cos_cols = cols_with(&masst, "masstCosine_");
    let mc: Vec<Cell> = (0..masst.len()).map(|r| Cell::Int(cos_cols.iter().filter(|c| !masst.get(r, c).is_na()).count() as i64)).collect();
    masst.set("MoleculeCount", mc);
    if prefixing && ott {
        add_prefix(&mut lineage, key, prefix);
    }
    if ott {
        remap(&mut lineage, OTT);
        // one row per tree taxon: MASST
        masst = masst.merge_left(&lineage.select(&[OTT, "NCBI_ID"]), "NCBI_ID");
        remap(&mut masst, OTT);
        let cos = cols_with(&masst, "masstCosine_");
        let counts = cols_with(&masst, "masstCounts_");
        for c in &cos {
            numeric(&mut masst, c, false);
        }
        for c in &counts {
            numeric(&mut masst, c, true);
        }
        let mut aggs: Vec<(String, Agg)> = cos.iter().map(|c| (c.clone(), Agg::Max)).collect();
        aggs.extend(counts.iter().map(|c| (c.clone(), Agg::NanSum)));
        aggs.extend(masst.columns.iter().filter(|c| !cos.contains(c) && !counts.contains(c) && c.as_str() != tree_key).map(|c| (c.clone(), Agg::Join)));
        masst = group(&masst, tree_key, &aggs).0;
        // and Wikidata
        wd = wd.merge_left(&lineage.select(&[OTT, "NCBI_ID"]), "NCBI_ID");
        remap(&mut wd, OTT);
        for c in cols_with(&wd, "wd_") {
            numeric(&mut wd, &c, true);
        }
        let wd_cols = cols_with(&wd, "wd_");
        let mut aggs: Vec<(String, Agg)> = wd_cols.iter().map(|c| (c.clone(), Agg::Join)).collect();
        aggs.extend(wd.columns.iter().filter(|c| c.as_str() != tree_key && !wd_cols.contains(c)).map(|c| (c.clone(), Agg::Join)));
        wd = group(&wd, tree_key, &aggs).0;
    }
    if prefixing && tree_key == OTT {
        add_prefix(&mut masst, tree_key, prefix);
        add_prefix(&mut wd, tree_key, prefix);
    }
    let masst_for_fallback = masst.clone();
    let wd_table = wd_fallback(&wd, &lineage, &tf, key, tree_key)?;

    // MASST by the match level
    if !masst.has(&mk) {
        masst = masst.merge_left(&lineage.select(&[key, &mk]), key);
    }
    let cos = cols_with(&masst, "masstCosine_");
    let counts = cols_with(&masst, "masstCounts_");
    for c in &cos {
        numeric(&mut masst, c, false);
    }
    for c in &counts {
        numeric(&mut masst, c, false);
    }
    for c in &cos {
        let ci = masst.col(c).unwrap();
        let org: Vec<Cell> = masst.rows.iter().map(|r| Cell::Int(if masst_present(&r[ci]) { 1 } else { 0 })).collect();
        masst.set(&c.replacen("masstCosine_", "masstOrganismCount_", 1), org);
    }
    let aggs: Vec<(String, Agg)> = masst
        .columns
        .iter()
        .filter_map(|c| {
            if c.starts_with("masstCosine_") {
                Some((c.clone(), Agg::Max))
            } else if c.starts_with("masstCounts_") {
                Some((c.clone(), Agg::NanSum))
            } else if c.starts_with("masstOrganismCount_") {
                Some((c.clone(), Agg::Present))
            } else {
                None
            }
        })
        .collect();
    let (mut masst2, mut floats) = group(&masst, &mk, &aggs);
    let cos2 = cols_with(&masst2, "masstCosine_");
    let ccount: Vec<Cell> = (0..masst2.len()).map(|r| Cell::Int(cos2.iter().filter(|c| !masst2.get(r, c).is_na()).count() as i64)).collect();
    masst2.set("masstCosineColumnCount", ccount);

    let (masst_table, frontiers) = masst_fallback(&masst_for_fallback, &lineage, &tf, key, tree_key)?;

    // ReDU's sample counts by the match level
    let mut redu = redu.select(&[key, "file_count"]);
    if prefixing && ott {
        add_prefix(&mut redu, key, prefix);
    }
    if ott {
        remap(&mut redu, key);
    }
    if !redu.has(&mk) {
        redu = redu.merge_left(&lineage.select(&[key, &mk]), key);
    }
    numeric(&mut redu, "file_count", true);
    let (redu, _) = group(&redu, &mk, &[("file_count".to_string(), Agg::Sum)]);

    let tf = tf.drop_duplicates(key);
    let mut merged = tf.merge_left(&masst2, &mk).merge_left(&wd_table, tree_key).merge_left(&redu, &mk).merge_left(&masst_table, tree_key);
    let keep: Vec<String> = merged.columns.iter().filter(|c| !c.contains("NCBI_ID_")).cloned().collect();
    let mut order = vec![tree_key.to_string()];
    order.extend(keep.into_iter().filter(|c| c != tree_key));
    merged = merged.select(&order.iter().map(String::as_str).collect::<Vec<_>>());
    // Counts print as integers where pandas holds them as nullable integers (Int64):
    // the organism counts always, the file counts when they went through the
    // per-taxon grouping of an OTT tree. Otherwise they are floats once a value is
    // missing, which the left joins onto the tree almost always make them.
    for c in merged.columns.clone() {
        if c.starts_with("masstCounts_") && !ott {
            let ci = merged.col(&c).unwrap();
            let as_float = floats.remove(&c).unwrap_or(false) || merged.rows.iter().any(|r| r[ci].is_na());
            if as_float {
                for r in merged.rows.iter_mut() {
                    if let Cell::Int(i) = r[ci] {
                        r[ci] = Cell::Float(i as f64);
                    }
                }
            }
        }
    }
    let kingdoms: HashSet<String> = (0..merged.len()).filter_map(|r| merged.get(r, "NCBIKingdom").key()).collect();
    Ok((merged, kingdoms.len(), frontiers))
}

#[cfg(test)]
mod strictness_tests {
    use super::*;

    fn frame(cols: &[&str], rows: Vec<Vec<Cell>>) -> Frame {
        Frame { columns: cols.iter().map(|c| c.to_string()).collect(), rows }
    }

    #[test]
    fn a_match_without_a_score_paints_its_taxon_and_no_slider_removes_it() {
        let s = |v: &str| Cell::Str(v.into());
        let lineage_row = |id: i64, species: &str| {
            let mut r = vec![Cell::Int(id), s(species), s("G"), s("F"), s("O"), s("C"), s("P"), s("K")];
            r.truncate(1 + LEVELS.len());
            r
        };
        let mut cols = vec!["NCBI_ID"];
        cols.extend(LEVELS);
        let lineage = frame(&cols, vec![lineage_row(1, "A a"), lineage_row(2, "B b"), lineage_row(3, "C c")]);
        let tree = frame(&["NCBI_ID"], vec![vec![Cell::Int(1)], vec![Cell::Int(2)], vec![Cell::Int(3)]]);
        // q: a MassQL query (no score: 0) found in taxon 1; m: a molecule's spectra, 0.9 in taxon 2
        let masst = frame(
            &["NCBI_ID", "masstCosine_q", "masstCounts_q", "masstCosine_m", "masstCounts_m", "masstFrontier_q", "masstFrontier_m"],
            vec![
                vec![Cell::Int(1), Cell::Float(0.0), Cell::Int(5), Cell::Na, Cell::Na, Cell::Na, Cell::Na],
                vec![Cell::Int(2), Cell::Na, Cell::Na, Cell::Float(0.9), Cell::Int(3), Cell::Na, s("0.9:6")],
            ],
        );
        let wd = frame(&["NCBI_ID", "wd_q", "wd_m"], vec![]);
        let redu = frame(&["NCBI_ID", "file_count"], vec![vec![Cell::Int(1), Cell::Int(10)], vec![Cell::Int(2), Cell::Int(4)], vec![Cell::Int(3), Cell::Int(1)]]);
        let (merged, _, frontiers) = merge(&redu, &masst, &wd, &lineage, &tree, "NCBI_ID", "", "NCBI_ID").unwrap();
        let row = |id: &str| (0..merged.len()).find(|&r| merged.get(r, "NCBI_ID").py_str() == id).unwrap();
        let (one, two, three) = (row("1"), row("2"), row("3"));
        assert_eq!(merged.get(one, "masstFlexibleMatch_q").py_str(), "species");
        assert_eq!(merged.get(one, "masstOrganismCount_q").num(), Some(1.0));
        assert_eq!(merged.get(two, "masstFlexibleMatch_m").py_str(), "species");
        assert!(merged.get(three, "masstFlexibleMatch_q").is_na() && merged.get(two, "masstFlexibleMatch_q").is_na());
        // the sliders' frontiers: the molecule's match only
        assert!(frontiers.values().all(|m| !m.contains_key("q")), "{frontiers:?}");
        assert_eq!(frontiers.get("2").and_then(|m| m.get("m")).and_then(|l| l.get("species")), Some(&vec![(0.9, 6)]));
    }

    #[test]
    fn a_frontier_keeps_the_matches_no_other_beats_on_both() {
        // (0.9, 10) beats (0.7, 5); (0.95, 4) and (0.9, 12) each win on one count
        let f = frontier(vec![(0.9, 10), (0.7, 5), (0.95, 4), (0.9, 12), (f64::NAN, 30)]);
        assert_eq!(f, vec![(0.95, 4), (0.9, 12)]);
        assert_eq!(frontier_text(&f), "0.95:4;0.9:12");
        // cells joined by a grouping read back as one list
        assert_eq!(parse_frontier("0.95:4;0.9:12, 0.8:20"), vec![(0.95, 4), (0.9, 12), (0.8, 20)]);
        assert!(parse_frontier("nan").is_empty() && frontier(vec![]).is_empty());
    }
}
