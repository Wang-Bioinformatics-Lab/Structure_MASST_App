//! Structure clean-up with oxidane (pure Rust, github.com/um-univie/oxidane):
//! a query is searched as the parent compound a spectral library records -
//! bonds from alkali and alkaline-earth metals broken, the canonical tautomer,
//! the neutral protonation state, counterions and solvents of crystallization
//! dropped - so that a sodium salt, a hydrochloride or a zwitterion finds the
//! compound's spectra. It replaces RDKit's tautomer canonicalization and
//! neutralization (bin/match_smiles.py), about a hundred times faster.

use oxidane::molecule::mass_spec::{parent_smiles, ParentOptions};

/// The parent compound of a SMILES, or None when oxidane cannot read it.
pub fn parent(smiles: &str) -> Option<String> {
    parent_smiles(smiles, &ParentOptions::default()).ok().filter(|s| !s.trim().is_empty())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn salts_and_charged_forms_give_their_parent() {
        assert_eq!(parent("[Na+].CC(=O)[O-]").as_deref(), Some("OC(=O)C"));
        assert_eq!(parent("Oc1ccccn1").as_deref(), parent("O=c1cccc[nH]1").as_deref());
        assert!(parent("C[NH3+].[Cl-]").map(|p| !p.contains("Cl") && !p.contains('+')).unwrap_or(false));
        assert_eq!(parent("not a smiles"), None);
    }
}
