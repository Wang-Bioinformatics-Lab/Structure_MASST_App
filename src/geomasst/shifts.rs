//! What a mass shift between a molecule and its analogue most likely is
//! (port of external/GeoMASST/geomasst/shifts.py; see there for the reasoning).
//! A shift is named when the exact masses of most of its matches fall within
//! TOLERANCE of one entry of the table, and only suggested ("?") otherwise.

use std::sync::LazyLock;

use crate::pyfmt;

/// FASST reports shifts to two decimals; the rounding alone is 0.005.
pub const TOLERANCE: f64 = 0.02;

fn mono(el: &str) -> f64 {
    match el {
        "H" => 1.00782503207,
        "D" => 2.01410177812,
        "C" => 12.0,
        "N" => 14.0030740048,
        "O" => 15.99491461956,
        "S" => 31.97207100,
        "P" => 30.97376163,
        "F" => 18.99840322,
        "Cl" => 34.96885268,
        "Br" => 78.9183371,
        "Na" => 22.9897692809,
        "K" => 38.96370668,
        _ => panic!("unknown element {el}"),
    }
}

const C13: f64 = 13.0033548378 - 12.0;

fn n15() -> f64 {
    15.0001088982 - mono("N")
}

fn dh() -> f64 {
    mono("D") - mono("H")
}

/// Broad kinds of change, each with one colour, in the legend's order.
pub const CLASSES: [(&str, &str, &str); 9] = [
    ("parent", "unmodified", "#7a5ea7"),
    ("redox", "oxidation / reduction", "#d1495b"),
    ("addition", "group added", "#e09f3e"),
    ("loss", "group lost", "#2e86ab"),
    ("alkyl", "alkyl chain (±CH₂)", "#2a9d8f"),
    ("halogen", "halogen exchange", "#6a994e"),
    ("series", "repeating unit", "#9c6644"),
    ("artefact", "adduct, isotope or label", "#6f7b88"),
    ("unassigned", "unassigned", "#aab3bc"),
];

/// (label, colour) of a class.
pub fn class(key: &str) -> (&'static str, &'static str) {
    CLASSES.iter().find(|c| c.0 == key).map(|c| (c.1, c.2)).unwrap_or(("unassigned", "#aab3bc"))
}

#[derive(Clone, Debug)]
pub struct Shift {
    pub mass: f64,
    pub formula: String,
    pub name: String,
    pub cls: &'static str,
    pub prior: f64,
}

/// Element counts of a formula part ("C6H8O6"), in order.
fn elements(part: &str) -> Vec<(String, i64)> {
    let b = part.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_uppercase() {
            let mut el = (b[i] as char).to_string();
            i += 1;
            if i < b.len() && b[i].is_ascii_lowercase() {
                el.push(b[i] as char);
                i += 1;
            }
            let start = i;
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
            let n = if start < i { part[start..i].parse().unwrap() } else { 1 };
            out.push((el, n));
        } else {
            i += 1;
        }
    }
    out
}

/// (sign, part) pieces of a signed composition such as "+O+H-Cl".
fn pieces(formula: &str) -> Vec<(char, String)> {
    let mut out: Vec<(char, String)> = Vec::new();
    let mut cur: Option<(char, String)> = None;
    for c in formula.chars() {
        if c == '+' || c == '-' {
            if let Some(p) = cur.take() {
                if !p.1.is_empty() {
                    out.push(p);
                }
            }
            cur = Some((c, String::new()));
        } else if let Some(p) = cur.as_mut() {
            p.1.push(c);
        }
    }
    if let Some(p) = cur {
        if !p.1.is_empty() {
            out.push(p);
        }
    }
    out
}

/// Mass of a signed composition such as "+O+H-Cl" or "-H2O".
pub fn formula_mass(formula: &str) -> f64 {
    let mut total = 0.0;
    for (sign, part) in pieces(formula) {
        let mut m = 0.0;
        for (el, n) in elements(&part) {
            m += mono(&el) * n as f64;
        }
        total += if sign == '+' { m } else { -m };
    }
    total
}

fn invert(formula: &str) -> String {
    formula.chars().map(|c| match c {
        '+' => '-',
        '-' => '+',
        c => c,
    }).collect()
}

fn subscript(s: &str) -> String {
    s.chars()
        .map(|c| match c {
            '0'..='9' => char::from_u32('₀' as u32 + (c as u32 - '0' as u32)).unwrap(),
            c => c,
        })
        .collect()
}

/// "+O+H-Cl" -> "+OH −Cl": gains together, then losses, digits as subscripts.
fn pretty(formula: &str) -> String {
    let parts = pieces(formula);
    let gain: String = parts.iter().filter(|p| p.0 == '+').map(|p| p.1.as_str()).collect();
    let lost: String = parts.iter().filter(|p| p.0 == '-').map(|p| p.1.as_str()).collect();
    let mut bits = Vec::new();
    if !gain.is_empty() {
        bits.push(format!("+{gain}"));
    }
    if !lost.is_empty() {
        bits.push(format!("−{lost}"));
    }
    subscript(&bits.join(" "))
}

/// formula gained, reading when gained, reading when lost, class gained, class lost
const TABLE: &[(&str, &str, &str, &str, &str)] = &[
    ("+O", "hydroxylation", "deoxygenation", "redox", "redox"),
    ("+O2", "dihydroxylation", "loss of two O", "redox", "redox"),
    ("+O3", "trihydroxylation", "loss of three O", "redox", "redox"),
    ("+H2", "hydrogenation", "dehydrogenation", "redox", "redox"),
    ("+H4", "two hydrogenations", "two dehydrogenations", "redox", "redox"),
    ("+O-H2", "oxidation to a carbonyl", "carbonyl reduction", "redox", "redox"),
    ("+O2-H2", "oxidation to an acid", "nitro reduction to an amine", "redox", "redox"),
    ("+H2O", "hydration or hydrolysis", "dehydration", "addition", "loss"),
    ("+CO2", "carboxylation", "decarboxylation", "addition", "loss"),
    ("+CO", "formylation", "loss of CO", "addition", "loss"),
    ("+NH3", "NH₃ (or ammonium adduct)", "deamination", "addition", "loss"),
    ("+O-NH", "deamidation", "amidation", "addition", "loss"),
    ("+C2H2O", "acetylation", "deacetylation", "addition", "loss"),
    ("+C6H8O6", "glucuronidation", "loss of glucuronic acid", "addition", "loss"),
    ("+SO3", "sulfation", "loss of sulfate", "addition", "loss"),
    ("+HPO3", "phosphorylation", "loss of phosphate", "addition", "loss"),
    ("+C6H10O5", "hexose (e.g. glucoside)", "loss of a hexose", "addition", "loss"),
    ("+C5H8O4", "pentose", "loss of a pentose", "addition", "loss"),
    ("+C6H10O4", "deoxyhexose (e.g. rhamnoside)", "loss of a deoxyhexose", "addition", "loss"),
    ("+C3H2O3", "malonylation", "loss of malonyl", "addition", "loss"),
    ("+C10H15N3O6S", "glutathione conjugate", "loss of glutathione", "addition", "loss"),
    ("+C3H5NO2S", "cysteine S-conjugate", "loss of cysteine", "addition", "loss"),
    ("+C5H7NO3S", "N-acetylcysteine conjugate", "loss of N-acetylcysteine", "addition", "loss"),
    ("+C2H3NO", "glycine conjugate", "loss of glycine", "addition", "loss"),
    ("+C2H5NO2S", "taurine conjugate", "loss of taurine", "addition", "loss"),
    ("+C3H5NO", "alanine conjugate", "loss of alanine", "addition", "loss"),
    ("+C3H5NO2", "serine conjugate", "loss of serine", "addition", "loss"),
    ("+C5H7NO", "proline conjugate", "loss of proline", "addition", "loss"),
    ("+C5H9NO", "valine conjugate", "loss of valine", "addition", "loss"),
    ("+C4H7NO2", "threonine conjugate", "loss of threonine", "addition", "loss"),
    ("+C3H5NOS", "cysteine conjugate", "loss of cysteine", "addition", "loss"),
    ("+C6H11NO", "leucine/isoleucine conjugate", "loss of leucine/isoleucine", "addition", "loss"),
    ("+C4H6N2O2", "asparagine conjugate", "loss of asparagine", "addition", "loss"),
    ("+C4H5NO3", "aspartate conjugate", "loss of aspartate", "addition", "loss"),
    ("+C5H8N2O2", "glutamine conjugate", "loss of glutamine", "addition", "loss"),
    ("+C6H12N2O", "lysine conjugate", "loss of lysine", "addition", "loss"),
    ("+C5H7NO3", "glutamate conjugate", "loss of glutamate", "addition", "loss"),
    ("+C5H9NOS", "methionine conjugate", "loss of methionine", "addition", "loss"),
    ("+C6H7N3O", "histidine conjugate", "loss of histidine", "addition", "loss"),
    ("+C9H9NO", "phenylalanine conjugate", "loss of phenylalanine", "addition", "loss"),
    ("+C6H12N4O", "arginine conjugate", "loss of arginine", "addition", "loss"),
    ("+C9H9NO2", "tyrosine conjugate", "loss of tyrosine", "addition", "loss"),
    ("+C11H10N2O", "tryptophan conjugate", "loss of tryptophan", "addition", "loss"),
    ("+H-Cl", "dechlorination (Cl → H)", "chlorination (H → Cl)", "halogen", "halogen"),
    ("+O+H-Cl", "Cl → OH", "OH → Cl", "halogen", "halogen"),
    ("+H-Br", "debromination (Br → H)", "bromination (H → Br)", "halogen", "halogen"),
    ("+H-F", "defluorination (F → H)", "fluorination (H → F)", "halogen", "halogen"),
    ("+Br-Cl", "Cl → Br", "Br → Cl", "halogen", "halogen"),
    ("+Na-H", "[M+Na]⁺ instead of [M+H]⁺", "[M+H]⁺ instead of [M+Na]⁺", "artefact", "artefact"),
    ("+K-H", "[M+K]⁺ instead of [M+H]⁺", "[M+H]⁺ instead of [M+K]⁺", "artefact", "artefact"),
    ("+K-Na", "[M+K]⁺ instead of [M+Na]⁺", "[M+Na]⁺ instead of [M+K]⁺", "artefact", "artefact"),
    ("+CH4O", "methanol adduct", "loss of methanol", "artefact", "loss"),
    ("+C2H3N", "acetonitrile adduct", "loss of acetonitrile", "artefact", "loss"),
    ("+CH2O2", "formic acid adduct", "loss of formic acid", "artefact", "loss"),
];

/// rarer than what usually sits within 0.02 Da of them
fn rare(formula: &str) -> Option<f64> {
    match formula {
        "+H-F" | "+Br-Cl" => Some(0.3),
        "+K-Na" => Some(0.5),
        _ => None,
    }
}

fn shift(mass: f64, formula: String, name: String, cls: &'static str, prior: f64) -> Shift {
    Shift { mass, formula, name, cls, prior }
}

fn singles() -> Vec<Shift> {
    let mut out = Vec::new();
    for &(formula, gained, lost, cg, cl) in TABLE {
        let m = formula_mass(formula);
        let prior = rare(formula).unwrap_or(if gained.contains("conjugate") && !gained.contains("S-") { 0.7 } else { 1.0 });
        out.push(shift(m, pretty(formula), gained.into(), cg, prior));
        out.push(shift(-m, pretty(&invert(formula)), lost.into(), cl, prior));
    }
    for n in 1..15 {
        let f = format!("+C{}H{}", if n == 1 { String::new() } else { n.to_string() }, 2 * n);
        let up = match n {
            1 => "methylation".to_string(),
            2 => "ethylation".to_string(),
            3 => "propylation".to_string(),
            n => format!("{n} CH₂ longer (homologue)"),
        };
        let down = match n {
            1 => "demethylation".to_string(),
            2 => "de-ethylation".to_string(),
            3 => "depropylation".to_string(),
            n => format!("{n} CH₂ shorter (homologue)"),
        };
        out.push(shift(formula_mass(&f), pretty(&f), up, "alkyl", 1.0));
        out.push(shift(-formula_mass(&f), pretty(&invert(&f)), down, "alkyl", 1.0));
    }
    for (unit, label, top) in [("C2H4O", "ethoxy (EO)", 12), ("C3H6O", "propoxy (PO)", 8), ("CF2", "CF₂ (fluorinated homologue)", 10)] {
        for n in 1..=top {
            let m = formula_mass(&format!("+{unit}")) * n as f64;
            let u: String = pretty(&format!("+{unit}")).chars().skip(1).collect();
            let k = if n == 1 { String::new() } else { n.to_string() };
            out.push(shift(m, format!("+{k}{u}"), format!("{n} more {label}"), "series", 1.0));
            out.push(shift(-m, format!("−{k}{u}"), format!("{n} fewer {label}"), "series", 1.0));
        }
    }
    out.push(shift(C13, "+¹³C".into(), "M+1 isotope peak".into(), "artefact", 1.0));
    out.push(shift(-C13, "−¹³C".into(), "monoisotopic instead of M+1".into(), "artefact", 1.0));
    out.push(shift(2.0 * C13, "+2 ¹³C".into(), "M+2 isotope peak".into(), "artefact", 0.5));
    for n in 2..13 {
        let p = if n <= 4 { 0.5 } else { 1.0 };
        out.push(shift(n as f64 * dh(), subscript(&format!("+D{n}")), format!("d{n}-labelled standard"), "artefact", p));
        out.push(shift(-(n as f64) * dh(), subscript(&format!("−D{n}")), format!("unlabelled (query is d{n})"), "artefact", p));
    }
    for n in 3..13 {
        out.push(shift(n as f64 * C13, subscript(&format!("+¹³C{n}")), subscript(&format!("¹³C{n}-labelled standard")), "artefact", 0.5));
    }
    for n in 2..5 {
        out.push(shift(n as f64 * n15(), subscript(&format!("+¹⁵N{n}")), subscript(&format!("¹⁵N{n}-labelled standard")), "artefact", 0.3));
    }
    out
}

/// Two common steps at once; only consulted when no single change explains a
/// shift, and never named without a "?".
const CORE: [&str; 11] = [
    "hydroxylation",
    "dihydroxylation",
    "hydrogenation",
    "dehydrogenation",
    "demethylation",
    "hydration or hydrolysis",
    "dehydration",
    "glucuronidation",
    "sulfation",
    "hexose (e.g. glucoside)",
    "acetylation",
];

fn combos(singles: &[Shift]) -> Vec<Shift> {
    let core: Vec<&Shift> = singles.iter().filter(|s| CORE.contains(&s.name.as_str())).collect();
    let mut out = Vec::new();
    for (i, a) in core.iter().enumerate() {
        for (j, b) in core.iter().enumerate().skip(i) {
            let m = a.mass + b.mass;
            if m.abs() < 0.5 {
                continue;
            }
            let big = if a.mass.abs() >= b.mass.abs() { a } else { b };
            if i == j {
                out.push(shift(m, format!("{} ×2", a.formula), format!("2× {}", a.name), a.cls, 1.0));
            } else {
                out.push(shift(m, format!("{} {}", a.formula, b.formula), format!("{} + {}", a.name, b.name), big.cls, 1.0));
            }
        }
    }
    out
}

static SINGLES: LazyLock<Vec<Shift>> = LazyLock::new(singles);
static COMBOS: LazyLock<Vec<Shift>> = LazyLock::new(|| combos(&SINGLES));

fn near(pool: &[Shift], unit: i64, tol: f64) -> Vec<&Shift> {
    pool.iter().filter(|s| (s.mass - unit as f64).abs() <= 0.5 + tol).collect()
}

/// The entries most matches agree with: (ranked (shift, weight), support of the first).
fn vote<'a>(vals: &[f64], pool: &[&'a Shift], tol: f64) -> (Vec<(&'a Shift, f64)>, f64) {
    if pool.is_empty() || vals.is_empty() {
        return (Vec::new(), 0.0);
    }
    let n = pool.len();
    let mut any = false;
    let mut w = vec![0.0f64; n];
    let mut hits = vec![0usize; n];
    for &v in vals {
        let mut g = vec![0.0f64; n];
        for (j, s) in pool.iter().enumerate() {
            let dist = (v - s.mass).abs();
            if dist <= tol + 1e-9 {
                any = true;
                hits[j] += 1;
                g[j] = s.prior * (-(dist / (tol / 2.0)).powi(2)).exp();
            }
        }
        let total: f64 = g.iter().sum::<f64>().max(1e-12);
        for j in 0..n {
            w[j] += g[j] / total;
        }
    }
    if !any {
        return (Vec::new(), 0.0);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| (-w[a]).total_cmp(&(-w[b]))); // stable
    let ranked: Vec<(&Shift, f64)> = order.iter().filter(|&&i| w[i] > 0.0).map(|&i| (pool[i], w[i])).collect();
    let support = hits[order[0]] as f64 / vals.len() as f64;
    (ranked, support)
}

/// One shift (all matches with this nominal delta), as the map shows it.
#[derive(Clone, Debug, Default)]
pub struct Info {
    pub d: i64,
    /// median exact shift
    pub x: Option<f64>,
    pub formula: String,
    pub name: String,
    pub cls: &'static str,
    pub sure: bool,
    pub support: Option<f64>,
    pub n_exact: usize,
}

fn join_unique<'a>(items: impl Iterator<Item = &'a str>) -> String {
    let mut seen: Vec<&str> = Vec::new();
    for s in items {
        if !seen.contains(&s) {
            seen.push(s);
        }
    }
    seen.join(" or ")
}

fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        (s[n / 2 - 1] + s[n / 2]) / 2.0
    }
}

pub fn describe(unit: i64, exact: &[f64], tol: f64) -> Info {
    if unit == 0 {
        return Info { d: 0, x: Some(0.0), formula: String::new(), name: "unmodified".into(), cls: "parent", sure: true, support: None, n_exact: 0 };
    }
    let vals: Vec<f64> = exact.iter().copied().filter(|v| v.is_finite() && v.abs() >= 0.5).collect();
    let mut out = Info {
        d: unit,
        x: if vals.is_empty() { None } else { Some(pyfmt::round(median(&vals), 3)) },
        cls: "unassigned",
        n_exact: vals.len(),
        ..Default::default()
    };
    if !vals.is_empty() {
        let (single, s_sup) = vote(&vals, &near(&SINGLES, unit, tol), tol);
        let (mut ranked, mut support, mut two_steps) = (single, s_sup, false);
        if s_sup < 0.5 {
            let (combo, c_sup) = vote(&vals, &near(&COMBOS, unit, tol), tol);
            if c_sup > s_sup {
                (ranked, support, two_steps) = (combo, c_sup, true);
            }
        }
        if ranked.is_empty() {
            return out;
        }
        let mut top = vec![ranked[0].0];
        if ranked.len() > 1 && ranked[1].1 >= 0.5 * ranked[0].1 {
            top.push(ranked[1].0);
        }
        out.formula = join_unique(top.iter().map(|s| s.formula.as_str()));
        out.name = join_unique(top.iter().map(|s| s.name.as_str()));
        out.cls = top[0].cls;
        out.sure = support >= 0.5 && !two_steps;
        out.support = Some(pyfmt::round(support, 2));
        return out;
    }
    // only the nominal mass: the table's order says which reading is likelier
    let pool: Vec<&Shift> = SINGLES.iter().filter(|s| s.mass.round_ties_even() as i64 == unit).take(2).collect();
    if !pool.is_empty() {
        out.formula = join_unique(pool.iter().map(|s| s.formula.as_str()));
        out.name = join_unique(pool.iter().map(|s| s.name.as_str()));
        out.cls = if pool.iter().all(|s| s.cls == pool[0].cls) { pool[0].cls } else { "unassigned" };
    }
    out
}

/// describe() for every nominal delta: (delta, description), by delta.
pub fn describe_all(deltas: &[f64], exact: Option<&[f64]>, tol: f64) -> std::collections::BTreeMap<i64, Info> {
    let mut groups: std::collections::BTreeMap<i64, Vec<f64>> = std::collections::BTreeMap::new();
    for (i, d) in deltas.iter().enumerate() {
        let k = d.round_ties_even() as i64;
        let x = exact.map(|e| e[i]).unwrap_or(f64::NAN);
        groups.entry(k).or_default().push(x);
    }
    groups.into_iter().map(|(k, xs)| (k, describe(k, &xs, tol))).collect()
}

/// "+H₂O · hydration or hydrolysis", with a "?" when the masses do not settle it.
pub fn short_label(info: Option<&Info>) -> String {
    match info {
        Some(i) if !i.formula.is_empty() => format!("{}{} · {}", i.formula, if i.sure { "" } else { "?" }, i.name),
        _ => String::new(),
    }
}

fn signed(f: f64, prec: usize) -> String {
    let s = pyfmt::fixed(f, prec);
    if s.starts_with('-') {
        s
    } else {
        format!("+{s}")
    }
}

/// What the tooltip and the details panel say about one shift.
pub fn long_label(info: Option<&Info>, tol: f64) -> String {
    let Some(i) = info else { return String::new() };
    if i.d == 0 {
        return "unmodified parent".into();
    }
    let head = match i.x {
        Some(x) => format!("Δ {} Da", signed(x, 3)),
        None => format!("Δ {}{} Da (nominal)", if i.d >= 0 { "+" } else { "" }, i.d),
    };
    if i.formula.is_empty() {
        return if i.x.is_some() { format!("{head} · no common change within {} Da", pyfmt::fixed(tol, 2)) } else { head };
    }
    let body = format!("{} · {} ({})", i.formula, i.name, class(i.cls).0);
    if i.x.is_none() {
        return format!("{head} · perhaps {body}; exact masses unknown");
    }
    let agree = match i.support {
        Some(s) => format!("; {}% of {} matches within {} Da", (100.0 * s).round_ties_even() as i64, i.n_exact, pyfmt::fixed(tol, 2)),
        None => String::new(),
    };
    format!("{head} · {body}{agree}")
}

#[cfg(test)]
mod tests {
    use super::*;

    // the cases of external/GeoMASST/tests/test_analogue_views.py
    #[test]
    fn compositions_have_their_monoisotopic_mass() {
        assert!((formula_mass("+C6H8O6") - 176.0321).abs() < 1e-4);
        assert!((formula_mass("+O+H-Cl") - -17.9661).abs() < 1e-4);
        assert!((formula_mass("-H2O") - -18.0106).abs() < 1e-4);
    }

    #[test]
    fn a_shift_is_named_from_its_exact_masses() {
        for (delta, exact, formula, cls) in [
            (18, vec![18.01, 18.01, 18.02], "+H₂O", "addition"),
            (-18, vec![-17.97, -17.97], "+OH −Cl", "halogen"),
            (16, vec![15.99, 16.0], "+O", "redox"),
            (10, vec![10.06], "+D₁₀", "artefact"),
            (-22, vec![-21.98], "+H −Na", "artefact"),
            (2, vec![2.01, 2.02], "+H₂", "redox"),
            (-14, vec![-14.02], "−CH₂", "alkyl"),
            (176, vec![176.03], "+C₆H₈O₆", "addition"),
        ] {
            let info = describe(delta, &exact, TOLERANCE);
            assert_eq!((info.formula.as_str(), info.cls, info.sure), (formula, cls, true), "delta {delta}");
            assert!(short_label(Some(&info)).starts_with(&format!("{formula} · ")));
        }
        let both = describe(80, &[79.96, 79.97, 79.96], TOLERANCE);
        let mut names: Vec<&str> = both.formula.split(" or ").collect();
        names.sort();
        assert_eq!(names, vec!["+HPO₃", "+SO₃"]);
        let two = describe(192, &[192.03], TOLERANCE);
        assert!(two.name.contains("glucuronidation") && !two.sure && short_label(Some(&two)).contains('?'));
        let nominal = describe(16, &[], TOLERANCE);
        assert!(nominal.formula.starts_with("+O") && !nominal.sure && long_label(Some(&nominal), TOLERANCE).contains("nominal"));
        assert_eq!(describe(1, &[0.0], TOLERANCE).n_exact, 0);
        let unknown = describe(33, &[33.03], TOLERANCE);
        assert_eq!((unknown.formula.as_str(), unknown.cls, short_label(Some(&unknown)).as_str()), ("", "unassigned", ""));
    }
}
