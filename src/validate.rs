//! Server-side checks on everything a user can type or upload, before it
//! reaches the Python worker, SQL, FASST or the filesystem. The browser UI does
//! not need to be trusted for any of these.

use anyhow::{bail, Result};

/// Longest SMILES/SMARTS/USI/class label accepted.
pub const MAX_QUERY_LEN: usize = 2000;
/// Longest name (PubChem search text, batch names).
pub const MAX_NAME_LEN: usize = 200;

/// Upper bound on queries in one batch file - molecules or spectra, CSV rows or
/// MGF spectra alike (override with MAX_BATCH_QUERIES, e.g. for a local install).
pub fn max_batch() -> usize {
    std::env::var("MAX_BATCH_QUERIES").ok().and_then(|v| v.parse().ok()).filter(|n| *n > 0).unwrap_or(100)
}

/// Largest batch file in MB (override with MAX_BATCH_MB). 100 spectra take a few
/// MB even with many peaks; whole-run MGF exports are far larger.
pub fn max_batch_mb() -> usize {
    std::env::var("MAX_BATCH_MB").ok().and_then(|v| v.parse().ok()).filter(|n| *n > 0).unwrap_or(10)
}

pub fn batch_file_size(bytes: usize) -> Result<()> {
    let limit = max_batch_mb();
    if bytes > limit * 1024 * 1024 {
        bail!("The batch file is {:.1} MB; the limit is {limit} MB.", bytes as f64 / 1024.0 / 1024.0);
    }
    Ok(())
}

fn no_control(s: &str, what: &str) -> Result<()> {
    if s.chars().any(|c| c.is_control()) {
        bail!("{what} contains control characters.");
    }
    Ok(())
}

/// SMILES / SMARTS text.
pub fn structure(s: &str) -> Result<()> {
    if s.len() > MAX_QUERY_LEN {
        bail!("SMILES/SMARTS is too long (max {MAX_QUERY_LEN} characters).");
    }
    if s.chars().any(char::is_whitespace) {
        bail!("SMILES/SMARTS must not contain spaces.");
    }
    no_control(s, "SMILES/SMARTS")
}

/// A spectrum USI: `mzspec:` followed by printable, space-free text.
pub fn usi(s: &str) -> Result<()> {
    if !s.starts_with("mzspec:") {
        bail!("A USI starts with 'mzspec:'.");
    }
    if s.len() > MAX_QUERY_LEN || s.chars().any(char::is_whitespace) {
        bail!("Not a valid USI.");
    }
    no_control(s, "USI")
}

/// Longest MassQL query accepted (conditions with OR lists, comments).
pub const MAX_MASSQL_LEN: usize = 5000;

/// Most queries one MassQL query joins with `|||` (each is a FASST2 run).
pub const MAX_MASSQL_JOINED: usize = 10;

/// The queries a MassQL query joins with `|||`, whose matches MassQL merges
/// (e.g. the rules a MassQL Compendium entry classifies by), as written.
pub fn massql_joined(s: &str) -> Vec<&str> {
    s.split("|||").map(str::trim).filter(|r| !r.is_empty()).collect()
}

/// Is this text a MassQL query? Its first word, past blank lines and `#`
/// comments, is QUERY (`QUERY scaninfo(MS2DATA) WHERE ...`).
pub fn is_massql(s: &str) -> bool {
    s.lines()
        .map(str::trim)
        .find(|l| !l.is_empty() && !l.starts_with('#'))
        .and_then(|l| l.split_whitespace().next())
        .is_some_and(|w| w.eq_ignore_ascii_case("QUERY"))
}

/// A MassQL query as typed. Its syntax and conditions are FASST2's to check
/// (its message reaches the user); here: the length, no control characters but
/// line breaks and tabs, and that it is a query at all, as is each query it
/// joins with `|||`.
pub fn massql(s: &str) -> Result<()> {
    if s.len() > MAX_MASSQL_LEN {
        bail!("The MassQL query is too long (max {MAX_MASSQL_LEN} characters).");
    }
    if s.chars().any(|c| c.is_control() && !matches!(c, '\n' | '\r' | '\t')) {
        bail!("The MassQL query contains control characters.");
    }
    if !is_massql(s) {
        bail!("A MassQL query starts with QUERY, e.g. QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.0739:TOLERANCEMZ=0.01");
    }
    let joined = massql_joined(s);
    if joined.len() > MAX_MASSQL_JOINED {
        bail!("A MassQL query can join at most {MAX_MASSQL_JOINED} queries with |||.");
    }
    if let Some(k) = joined.iter().position(|r| !is_massql(r)) {
        bail!("Each query ||| joins starts with QUERY, and query {} of {} does not.", k + 1, joined.len());
    }
    Ok(())
}

/// Free-text names (PubChem search, batch names).
pub fn name(s: &str) -> Result<()> {
    if s.chars().count() > MAX_NAME_LEN {
        bail!("Name is too long (max {MAX_NAME_LEN} characters).");
    }
    no_control(s, "Name")
}

/// Fixed molecular formula / allowed element difference / modification formula:
/// letters and digits only ("any" and "" mean no filter).
pub fn formula_like(s: &str, what: &str) -> Result<()> {
    if s.len() > 100 || !s.chars().all(|c| c.is_ascii_alphanumeric()) {
        bail!("{what} may only contain letters and digits (e.g. C8H10N4O2 or NO).");
    }
    Ok(())
}

/// Numbers typed into text boxes.
pub fn number(s: &str, what: &str) -> Result<f64> {
    let v: f64 = s.trim().parse().map_err(|_| anyhow::anyhow!("{what} must be a number."))?;
    if !v.is_finite() {
        bail!("{what} must be a number.");
    }
    Ok(v)
}

pub fn one_of(s: &str, allowed: &[&str], what: &str) -> Result<()> {
    if !allowed.contains(&s) {
        bail!("Invalid {what}.");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch_limits() {
        assert_eq!((max_batch(), max_batch_mb()), (100, 10));
        assert!(batch_file_size(10 * 1024 * 1024).is_ok());
        let err = batch_file_size(10 * 1024 * 1024 + 1).unwrap_err().to_string();
        assert_eq!(err, "The batch file is 10.0 MB; the limit is 10 MB.");
    }

    #[test]
    fn rejects_injection_shaped_input() {
        assert!(usi("mzspec:MSV1:a.mzML:scan:1").is_ok());
        assert!(usi("mzspec:MSV1:../../etc/passwd x").is_err());
        assert!(usi("http://evil").is_err());
        assert!(structure("CCO").is_ok());
        assert!(structure("CCO; rm -rf /").is_err());
        assert!(formula_like("C8H10N4O2", "f").is_ok());
        assert!(formula_like("' OR 1=1 --", "f").is_err());
        assert!(name("caffeine\u{0}").is_err());
        assert!(number("0.8", "t").is_ok());
        assert!(number("NaN", "t").is_err());
    }

    #[test]
    fn massql_queries_are_told_from_other_input() {
        let q = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.0739:TOLERANCEMZ=0.01";
        assert!(is_massql(q) && massql(q).is_ok());
        // lower case, a comment and blank lines before it, line breaks and tabs inside
        let commented = "\n# phosphocholine\n\n  query scaninfo(MS2DATA)\n\tWHERE MS2PROD=184.0739:TOLERANCEMZ=0.01\r\n";
        assert!(is_massql(commented) && massql(commented).is_ok());
        for other in ["CCO", "mzspec:MSV1:a.mzML:scan:1", "# QUERY only in a comment", "", "QUERYX scaninfo(MS2DATA)", "SELECT * WHERE 1"] {
            assert!(!is_massql(other), "{other:?}");
            assert!(massql(other).unwrap_err().to_string().starts_with("A MassQL query starts with QUERY"), "{other:?}");
        }
        assert!(massql("QUERY scaninfo(MS2DATA) WHERE MS2PROD=184\u{0}").unwrap_err().to_string().contains("control characters"));
        assert!(massql(&format!("QUERY scaninfo(MS2DATA) WHERE {}", "MS2PROD=184.07 AND ".repeat(400))).unwrap_err().to_string().contains("too long"));
    }

    #[test]
    fn a_massql_query_can_join_queries_whose_matches_are_merged() {
        let joined = "# glycoalkaloids\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=396.32\n|||\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22 |||";
        assert!(massql(joined).is_ok());
        assert_eq!(massql_joined(joined), ["# glycoalkaloids\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=396.32", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22"]);
        assert_eq!(massql_joined("QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07"), ["QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07"]);
        let half = "QUERY scaninfo(MS2DATA) WHERE MS2PROD=396.32 ||| MS2PROD=273.22";
        assert_eq!(massql(half).unwrap_err().to_string(), "Each query ||| joins starts with QUERY, and query 2 of 2 does not.");
        let many = ["QUERY scaninfo(MS2DATA) WHERE MS2PROD=184.07"; MAX_MASSQL_JOINED + 1].join(" ||| ");
        assert!(massql(&many).unwrap_err().to_string().contains("at most 10 queries"));
    }
}
