//! A convenient name for a structure, chosen from the names its library spectra
//! were given.
//!
//! Submitters name spectra in many ways: a database ID before the name
//! (MassBank, MoNA), synonyms after "|", "Spectral Match to … from NIST14",
//! notes in brackets ("[IIN-based …]", "(known isomers: …)", "(delta mass …)"),
//! collision energies and adducts after the name, dereplicator output
//! ("Surfactin_C1;_Analysin;_…_27199_dereplictor_pv_3.4e-30") and catalog
//! numbers (Z…, AKOS…, CHEMBL…, CAS numbers). Each name is cleaned of these and
//! ranked: a plain name before a hedged one ("Putative …", a NIST or ion
//! identity match), before one a pipeline made (a dereplicator hit, a synthesis
//! library's, "Conjugate of …", "Candidate …"), before an identifier. Among the
//! names of the best rank, the one the most libraries agree on wins (the
//! positive and negative parts of a library count once), then the one on the
//! most spectra.

use regex::Regex;
use std::collections::{BTreeSet, HashMap};
use std::sync::LazyLock;

/// How much a cleaned name says about the structure: the first is the best.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Tier {
    /// a name of the compound
    Name,
    /// the compound's name, given with doubt or by matching ("Putative X", a NIST match)
    Hedged,
    /// a description a pipeline made (a dereplicator hit, "Conjugate of X", a synthesis product)
    Derived,
    /// a catalog or registry number
    Identifier,
}

#[derive(Debug, PartialEq)]
pub struct Cleaned {
    pub text: String,
    pub tier: Tier,
}

fn re(pattern: &str) -> Regex {
    Regex::new(pattern).expect("a valid pattern")
}

static MISSING: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)^(?:n/?a|nan|null|none|unknown|-+|\?+)$"));
static IIN: LazyLock<Regex> = LazyLock::new(|| re(r"\s*\[IIN-based[^\]]*\]"));
static CCS: LazyLock<Regex> = LazyLock::new(|| re(r"\s*\[CCS=[^\]]*\]"));
static NIST: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)^Spectral Match to (.+?) from NIST\d*$"));
static DATABASE_ID: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\b(?:Massbank|MoNA|ReSpect|MSBNK|RIKEN):\S*\s+"));
/// "NCGC00386059-01_C20H28O3_" or "NCGC00347635-02!" before the name
static NCGC: LazyLock<Regex> = LazyLock::new(|| re(r"^((?:NCGC|MLS)\d+-\d+)(?:_C\d+H\d+[A-Za-z0-9]*_|!)"));
/// synonyms separated by ";", a number, "_dereplictor_pv_" (sic) and a p-value
static DEREPLICATOR: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)^(.*?)(?:_\d+)?_derepli\w*?_pv_\S*$"));
static FOUR_LETTERS: LazyLock<Regex> = LazyLock::new(|| re(r"[A-Za-z]{4}"));
static SYNTHESIS: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\s*\(known (?:structural )?isomers[^)]*\)"));
/// a note in brackets about how the spectrum was annotated
static NOTE: LazyLock<Regex> =
    LazyLock::new(|| re(r"(?i)\s*\([^()]*\b(?:delta m(?:ass|/z)|sirius|buddy|predicted|putative|chimeric)\b[^()]*\)"));
static WITH_DELTA: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\s+with delta m/z.*$"));
static TAIL: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\s*;\s*(?:potential|spectral (?:library )?match|putative|possible)\b.*$"));
/// " - 30.00 eV"
static ENERGY_DASH: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\s*-\s*\d+(?:\.\d+)?\s*eV\b"));
/// " CollisionEnergy:102040"
static ENERGY_KEY: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\s*CollisionEnergy:\s*\d+"));
/// "(10-30V+35V)" at the end
static ENERGY_BRACKET: LazyLock<Regex> =
    LazyLock::new(|| re(r"(?i)\s*\(\s*\d[\d.]*\s*(?:-\s*\d[\d.]*\s*)?e?V(?:\s*\+\s*\d[\d.]*\s*e?V)*\s*\)\s*$"));
/// "_CE45", " CE 40", " 35eV" at the end ("CE 18:1", a cholesteryl ester, is not one)
static ENERGY_TAIL: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)[\s_]+(?:CE\s?\d+(?:\.\d+)?(?:\s?eV)?|\d+(?:\.\d+)?\s?eV)\s*$"));
/// "; [M+H]+ C39H78N2O6P1" or " [M+NH4]+" at the end
static ADDUCT: LazyLock<Regex> = LazyLock::new(|| re(r"\s*;?\s*\[M[+-][^\]]*\]\d*[+-]*(?:\s+C\d+H\d+[A-Za-z0-9]*)?\s*$"));
/// "(LMST02030264)" at the end
static ID_BRACKET: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)\s*\((?:LM[A-Z]{2}\d+|CHEBI:\d+|HMDB\d+|CID:?\s?\d+)\)\s*$"));
static SPACES: LazyLock<Regex> = LazyLock::new(|| re(r"\s+"));
static HEDGE: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)^(?:possible|probable|putative|tentative|likely)\s+"));
static DERIVED: LazyLock<Regex> = LazyLock::new(|| {
    re(r"(?i)^(?:candidate|conjugate of|suspect|related spectra of|analog of|isomer of)\b|_metabolite_\d+$|\bunknown\b|^\[BA_core")
});
/// Z2004650368, AKOS031276412, CHEMBL3973505, CHEBI:182797, MLS001140664-01,
/// Oprea1_239492, a CAS number, a bare number
static IDENTIFIER: LazyLock<Regex> =
    LazyLock::new(|| re(r"^(?:[A-Za-z]{1,10}\d?[-_:]?\d{4,}(?:-\d+)?|\d{2,7}-\d{2}-\d|\d+)$"));
static ALL_CAPS: LazyLock<Regex> = LazyLock::new(|| re(r"^[A-Z]+(?: [A-Z]+)*$"));
/// the parts of a library listed apart: by ion mode, partition or round
static LIBRARY_PART: LazyLock<Regex> =
    LazyLock::new(|| re(r"(?i)[-_](?:POSITIVE|NEGATIVE|POS|NEG|(?:ALL-|FILTERED-)?PARTITION-\d+|PART\d+|ROUND\d+)$"));

/// A library name as submitted, cleaned, and how much it says; None where it
/// names nothing ("", "N/A", "unknown").
pub fn clean(raw: &str) -> Option<Cleaned> {
    let mut s = raw.trim().to_string();
    if s.len() >= 2 && s.starts_with('"') && s.ends_with('"') {
        s = s[1..s.len() - 1].replace("\"\"", "\"");
    }
    if MISSING.is_match(s.trim()) {
        return None;
    }
    let mut tier = Tier::Name;
    let mut identifier = false;

    if IIN.is_match(&s) {
        s = IIN.replace_all(&s, "").into_owned();
        tier = tier.max(Tier::Hedged);
    }
    s = CCS.replace_all(&s, "").into_owned();
    if let Some(c) = NIST.captures(s.trim()) {
        s = c[1].to_string();
        tier = tier.max(Tier::Hedged);
    }
    s = DATABASE_ID.replace_all(&s, "").into_owned();
    if let Some(c) = NCGC.captures(&s) {
        let id = c[1].to_string();
        let rest = s[c[0].len()..].trim().to_string();
        if rest.is_empty() {
            s = id;
            identifier = true;
        } else {
            s = rest;
        }
    }
    s = NOTE.replace_all(&s, "").into_owned();
    if let Some(first) = s.split('|').map(str::trim).find(|p| !p.is_empty()) {
        s = first.to_string();
    }
    if let Some(c) = DEREPLICATOR.captures(s.trim()) {
        // the first synonym that reads as a name ("A_21978_C0;_Daptomycin" → Daptomycin)
        let synonyms: Vec<String> =
            c[1].split(';').map(|p| p.replace('_', " ").trim().to_string()).filter(|p| !p.is_empty()).collect();
        if let Some(name) = synonyms.iter().find(|p| FOUR_LETTERS.is_match(p)).or(synonyms.first()) {
            s = name.clone();
        }
        tier = tier.max(Tier::Derived);
    }
    if SYNTHESIS.is_match(&s) {
        s = SYNTHESIS.replace_all(&s, "").into_owned();
        tier = tier.max(Tier::Derived);
    }
    for strip in [&WITH_DELTA, &TAIL, &ENERGY_DASH, &ENERGY_KEY, &ENERGY_BRACKET, &ENERGY_TAIL, &ADDUCT, &ID_BRACKET] {
        s = strip.replace_all(&s, "").into_owned();
    }
    let s = SPACES.replace_all(&s, " ");
    let s = s.trim_matches(|c: char| c.is_whitespace() || matches!(c, ';' | ',' | '|' | '!' | '_'));
    let mut text = s.to_string();
    if let Some(m) = HEDGE.find(&text) {
        text = text[m.end()..].to_string();
        tier = tier.max(Tier::Hedged);
    }
    if text.is_empty() || MISSING.is_match(&text) {
        return None;
    }
    if DERIVED.is_match(&text) {
        tier = tier.max(Tier::Derived);
    }
    if identifier || IDENTIFIER.is_match(&text) || !text.chars().any(char::is_alphabetic) {
        tier = Tier::Identifier;
    }
    Some(Cleaned { text, tier })
}

/// A library and its parts (positive and negative, partitions) as one source.
fn library_family(library: &str) -> String {
    let mut s = library.trim().to_uppercase();
    loop {
        let shorter = LIBRARY_PART.replace(&s, "").into_owned();
        if shorter == s {
            return s;
        }
        s = shorter;
    }
}

/// "CAFFEINE" → "Caffeine": a name in capitals only, of words of letters only
/// and long enough not to be an abbreviation ("NADPH", "DMSO" stay).
fn readable_case(name: &str) -> String {
    if ALL_CAPS.is_match(name) && name.chars().filter(char::is_ascii_alphabetic).count() >= 7 {
        let lower = name.to_lowercase();
        let mut chars = lower.chars();
        return chars.next().map(|c| c.to_uppercase().chain(chars).collect()).unwrap_or_default();
    }
    name.to_string()
}

/// The name to show for a structure, from the (name, library) of each of its
/// spectra, and the place in that list of a spectrum named so. Where no name
/// cleans to anything, the first name as given; None where no spectrum has one.
pub fn pick<'a>(spectra: impl IntoIterator<Item = (Option<&'a str>, Option<&'a str>)>) -> Option<(String, usize)> {
    struct Group {
        key: String,
        tier: Tier,
        libraries: BTreeSet<String>,
        spectra: usize,
        /// each way of writing it: (text, spectra, the place of the first of the
        /// best rank, that rank)
        variants: Vec<(String, usize, usize, Tier)>,
    }
    let mut groups: Vec<Group> = Vec::new();
    let mut by_key: HashMap<String, usize> = HashMap::new();
    let mut first_given: Option<(String, usize)> = None;
    for (i, (name, library)) in spectra.into_iter().enumerate() {
        let Some(raw) = name.map(str::trim).filter(|s| !s.is_empty()) else { continue };
        first_given.get_or_insert_with(|| (raw.to_string(), i));
        let Some(c) = clean(raw) else { continue };
        let key = c.text.to_lowercase();
        let g = *by_key.entry(key.clone()).or_insert_with(|| {
            groups.push(Group { key, tier: c.tier, libraries: BTreeSet::new(), spectra: 0, variants: Vec::new() });
            groups.len() - 1
        });
        let g = &mut groups[g];
        g.tier = g.tier.min(c.tier);
        g.libraries.insert(library_family(library.unwrap_or("")));
        g.spectra += 1;
        match g.variants.iter_mut().find(|v| v.0 == c.text) {
            Some(v) => {
                v.1 += 1;
                if c.tier < v.3 {
                    (v.2, v.3) = (i, c.tier);
                }
            }
            None => g.variants.push((c.text, 1, i, c.tier)),
        }
    }
    let best = groups.iter().min_by(|a, b| {
        a.tier
            .cmp(&b.tier)
            .then(b.libraries.len().cmp(&a.libraries.len()))
            .then(b.spectra.cmp(&a.spectra))
            .then(a.key.len().cmp(&b.key.len()))
            .then(a.key.cmp(&b.key))
    });
    let Some(best) = best else { return first_given };
    // written with small letters where some spectra have it so, then the most common way
    let has_lower = |t: &str| t.chars().any(char::is_lowercase);
    let (text, _, place, _) = best
        .variants
        .iter()
        .max_by(|a, b| has_lower(&a.0).cmp(&has_lower(&b.0)).then(a.1.cmp(&b.1)).then(b.2.cmp(&a.2)))
        .expect("a group has a variant");
    Some((readable_case(text), *place))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cleaned(raw: &str) -> (String, Tier) {
        let c = clean(raw).unwrap_or_else(|| panic!("{raw:?} names nothing"));
        (c.text, c.tier)
    }

    fn named(names: &[(&str, &str)]) -> Option<(String, usize)> {
        pick(names.iter().map(|&(n, l)| (Some(n), Some(l))))
    }

    #[test]
    fn database_prefixes_synonyms_and_matches_are_cleaned_off() {
        let cefalexin = "Massbank:EQ301456 Cefalexin|7-[(2-amino-1-oxo-2-phenylethyl)amino]-3-methyl-8-oxo-5-thia";
        assert_eq!(cleaned(cefalexin), ("Cefalexin".into(), Tier::Name));
        assert_eq!(cleaned("ReSpect:PM018175 Spermidine-dihydroxyferuloyl-sinapyl").0, "Spermidine-dihydroxyferuloyl-sinapyl");
        assert_eq!(cleaned("Spectral Match to trans-Ferulic acid from NIST14"), ("trans-Ferulic acid".into(), Tier::Hedged));
        assert_eq!(cleaned("Massbank:FIO00570 Caffeine [IIN-based on: CCMSLIB00000214467]"), ("Caffeine".into(), Tier::Hedged));
        let nist_iin = "Spectral Match to Sulfamethizole from NIST14 [IIN-based: Match]";
        assert_eq!(cleaned(nist_iin), ("Sulfamethizole".into(), Tier::Hedged));
        assert_eq!(cleaned("Possible Lac-Phe"), ("Lac-Phe".into(), Tier::Hedged));
        assert_eq!(cleaned("Putative orfamide C"), ("orfamide C".into(), Tier::Hedged));
    }

    #[test]
    fn notes_energies_and_adducts_are_cleaned_off() {
        assert_eq!(cleaned("Hesperin (Chimeric precursor selection)"), ("Hesperin".into(), Tier::Name));
        assert_eq!(cleaned("SM(d18:2/16:0); [M+H]+ C39H78N2O6P1").0, "SM(d18:2/16:0)");
        assert_eq!(cleaned("TAG(18:0/18:0/22:6) [M+NH4]+").0, "TAG(18:0/18:0/22:6)");
        assert_eq!(cleaned("Dihydroergosine_CE45").0, "Dihydroergosine");
        assert_eq!(cleaned("\"Monocrotaline 12,13 acetal_CE45\"").0, "Monocrotaline 12,13 acetal");
        assert_eq!(cleaned("Octanoylcarnitine - 30.00 eV").0, "Octanoylcarnitine");
        assert_eq!(cleaned("Saponarin CollisionEnergy:205060").0, "Saponarin");
        assert_eq!(cleaned("Preterramide C(10-30V+35V)").0, "Preterramide C");
        assert_eq!(cleaned("20alpha-Pregnanediol (LMST02030264)").0, "20alpha-Pregnanediol");
        assert_eq!(cleaned("\"1,3-Propanediol, 2-methyl- [CCS=190.189]\"").0, "1,3-Propanediol, 2-methyl-");
        // a cholesteryl ester and a name with brackets of its own keep them
        assert_eq!(cleaned("CE 18:1").0, "CE 18:1");
        assert_eq!(cleaned("Lovastatin (Mevacor)").0, "Lovastatin (Mevacor)");
        assert_eq!(cleaned("Putative Digalactosyl Diacylglycerol (DGDG); 14:0/18:5").0, "Digalactosyl Diacylglycerol (DGDG); 14:0/18:5");
    }

    #[test]
    fn pipeline_names_are_cleaned_and_ranked_after_names() {
        let surfactin = "Surfactin_C1;_Analysin;_Staphylococca;_S_27199_dereplictor_pv_3.44051e-30";
        assert_eq!(cleaned(surfactin), ("Surfactin C1".into(), Tier::Derived));
        let daptomycin = "A_21978_C0;_Daptomycin;_LY-146032_26724_dereplictor_pv_2.93789e-26";
        assert_eq!(cleaned(daptomycin), ("Daptomycin".into(), Tier::Derived));
        assert_eq!(cleaned("Esperin_25136_dereplictor_pv_2.4944e-30"), ("Esperin".into(), Tier::Derived));
        assert_eq!(cleaned("Cholic acid (known isomers: 0; isobaric peaks: 2)"), ("Cholic acid".into(), Tier::Derived));
        let carnitine = "carnitine_Malic acid (known structural isomers: 0; isobaric peaks in run: 1)";
        assert_eq!(cleaned(carnitine), ("carnitine_Malic acid".into(), Tier::Derived));
        let conjugate = "Conjugate of DL-Normetanephrine (delta mass: 130.0424 Da; putative annotation: N/A; putative formula: C9H6O)";
        assert_eq!(cleaned(conjugate), ("Conjugate of DL-Normetanephrine".into(), Tier::Derived));
        let candidate = "Candidate bile acid C24_trihydroxy_combined (delta mass -18.0094; sirius atomic difference: -2H, -1O); \
                         potential ISF; spectral match to CCMSLIB00010103350, cholic acid";
        assert_eq!(cleaned(candidate), ("Candidate bile acid C24_trihydroxy_combined".into(), Tier::Derived));
        let suspect = "Suspect related to Massbank:LQB00414 Cer[NS] d32:1 (predicted molecular formula SIRIUS: unknown / \
                       BUDDY: C37H73NO3) with delta m/z 70.078 (putative explanation: Labeling)";
        assert_eq!(cleaned(suspect), ("Suspect related to Cer[NS] d32:1".into(), Tier::Derived));
        assert_eq!(cleaned("METOPROLOL_metabolite_016").1, Tier::Derived);
        assert_eq!(cleaned("Unknown Tolaasin analog").1, Tier::Derived);
    }

    #[test]
    fn identifiers_and_ncgc_names() {
        for id in ["Z2004650368", "AKOS031276412", "CHEMBL3973505", "SCHEMBL11985597", "773865-05-7", "CHEBI:182797", "MEGxp0_001968"] {
            assert_eq!(cleaned(id), (id.to_string(), Tier::Identifier), "{id}");
        }
        assert_eq!(cleaned("Oprea1_239492 (Chimeric precursor selection)"), ("Oprea1_239492".into(), Tier::Identifier));
        assert_eq!(cleaned("NCGC00384805-01!"), ("NCGC00384805-01".into(), Tier::Identifier));
        assert_eq!(cleaned("MLS001333745-01!13292-46-1"), ("13292-46-1".into(), Tier::Identifier));
        let ncgc = "NCGC00386059-01_C20H28O3_(5xi,9xi)-12-Oxoabieta-7,13-dien-18-oic acid";
        assert_eq!(cleaned(ncgc), ("(5xi,9xi)-12-Oxoabieta-7,13-dien-18-oic acid".into(), Tier::Name));
        let ncgc_iin = "NCGC00347635-02![5-acetyloxy-2-oxocyclohex-3-en-1-yl] 3-methylpentanoate [IIN-based on: CCMSLIB00000848998]";
        assert_eq!(cleaned(ncgc_iin), ("[5-acetyloxy-2-oxocyclohex-3-en-1-yl] 3-methylpentanoate".into(), Tier::Hedged));
        for nothing in ["", "  ", "N/A", "nan", "unknown", "[IIN-based: Match]"] {
            assert_eq!(clean(nothing), None, "{nothing:?}");
        }
    }

    #[test]
    fn the_name_most_libraries_agree_on() {
        // surfactin C: the dereplicator's name came first in the table
        let surfactin = [
            ("Surfactin_C1;_Analysin;_Staphylococca;_S_27199_dereplictor_pv_3.44051e-30", "DEREPLICATOR_IDENTIFIED_LIBRARY"),
            ("Surfactin", "MSNLIB-POSITIVE"),
            ("Surfactin", "MSNLIB-NEGATIVE"),
            ("Surfactin", "MSNLIB-POSITIVE"),
            ("Surfactin C", "GNPS-LIBRARY"),
            ("Surfactin C", "MASSBANK"),
        ];
        assert_eq!(named(&surfactin), Some(("Surfactin C".into(), 4)));
        let glycocholic = [
            ("N-Choloylglycine", "BMDMS-NP"),
            ("N-Choloylglycine", "BMDMS-NP"),
            ("Glycocholic acid", "BERKELEY-LAB"),
            ("glycocholic acid", "GNPS-LIBRARY"),
            ("Glycocholic acid", "BILELIB19"),
        ];
        assert_eq!(named(&glycocholic), Some(("Glycocholic acid".into(), 2)));
        let cholic = [("Candidate bile acid C24_trihydroxy (delta mass 1.0)", "X"), ("Cholic acid (known isomers: 0; isobaric peaks: 0)", "Y"), ("Cholic acid", "Z")];
        assert_eq!(named(&cholic).unwrap().0, "Cholic acid");
        assert_eq!(named(&[("Z2004650368", "MSNLIB-POSITIVE"), ("Imatinib", "GNPS-LIBRARY")]).unwrap().0, "Imatinib");
        assert_eq!(named(&[("Possible Lac-Phe", "A"), ("Lac-Phe", "B")]), Some(("Lac-Phe".into(), 1)));
        assert_eq!(named(&[("Possible Lac-Phe", "A")]).unwrap().0, "Lac-Phe");
    }

    #[test]
    fn capitals_and_what_is_left() {
        let imatinib = [("IMATINIB", "A"), ("IMATINIB", "A"), ("Imatinib", "A")];
        assert_eq!(named(&imatinib), Some(("Imatinib".into(), 2)));
        assert_eq!(named(&[("CAFFEINE", "A")]).unwrap().0, "Caffeine");
        assert_eq!(named(&[("MEGESTROL ACETATE", "A")]).unwrap().0, "Megestrol acetate");
        for kept in ["NADPH", "SQDG 16:0/16:2", "L-TRYPTOPHAN"] {
            assert_eq!(named(&[(kept, "A")]).unwrap().0, kept);
        }
        assert_eq!(named(&[("unknown", "A")]), Some(("unknown".into(), 0)));
        assert_eq!(pick([(None, Some("A")), (Some(" "), None)]), None);
        assert_eq!(pick([(None, None), (Some("Caffeine"), None)]), Some(("Caffeine".into(), 1)));
        assert_eq!(library_family("MULTIPLEX-SYNTHESIS-LIBRARY-ALL-PARTITION-2"), "MULTIPLEX-SYNTHESIS-LIBRARY");
        assert_eq!(library_family("GNPS-NIH-NATURALPRODUCTSLIBRARY_ROUND2_POSITIVE"), "GNPS-NIH-NATURALPRODUCTSLIBRARY");
        assert_eq!(library_family("BIRMINGHAM-UHPLC-MS-NEG"), "BIRMINGHAM-UHPLC-MS");
    }
}
