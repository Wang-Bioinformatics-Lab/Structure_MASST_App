"""SMILES or SMARTS: the heuristic for strings that parse as both."""
import pytest

from bin.match_smiles import detect_smiles_or_smarts


@pytest.mark.parametrize("text, kind", [
    ("CC(=O)O", "smiles"),
    ("c1ccccc1", "smiles"),
    # element symbols with an a or A are no aromatic/aliphatic atom queries
    ("O=C([O-])c1ccccc1O.[Na+]", "smiles"),
    ("[Ca+2].CC(=O)[O-].CC(=O)[O-]", "smiles"),
    ("[#6]C(=O)[OX2H1]", "smarts"),
    ("[CX3](=O)[OX2H1]", "smarts"),
    ("a1aaaaa1", "smarts"),
    ("nonsense(((", "Invalid"),
])
def test_smiles_or_smarts(text, kind):
    assert detect_smiles_or_smarts(text) == kind


def test_library_usis_and_adducts_of_either_library_version():
    from bin.linkouts import adduct_key, library_usi
    assert library_usi("CCMSLIB00005435899") == "mzspec:GNPS:GNPS-LIBRARY:accession:CCMSLIB00005435899"
    # the GNPS2 library's ids resolve in the GNPS library too
    assert library_usi("GNPS2LIB00000005023") == "mzspec:GNPS:GNPS-LIBRARY:accession:GNPS2LIB00000005023"
    assert library_usi("MSBNK-RIKEN-PR100121") == "mzspec:MASSBANK::accession:MSBNK-RIKEN-PR100121"
    assert library_usi("mzspec:MSV1:a.mzML:scan:1") == "mzspec:MSV1:a.mzML:scan:1"
    assert adduct_key("[M+H]1+") == adduct_key("[M+H]+") == "[M+H]+"
    assert adduct_key("[M+2H]2+") == "[M+2H]2+"
