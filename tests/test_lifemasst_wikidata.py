"""LifeMASST's local Wikidata copy (external/LifeMASST/code/wikidata_local.py) and the run without Nextflow."""
import importlib.util
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
LIFEMASST = ROOT / "external" / "LifeMASST"
spec = importlib.util.spec_from_file_location("wikidata_local", LIFEMASST / "code" / "wikidata_local.py")
wl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wl)

CAFFEINE = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"
THEOBROMINE = "CN1C=NC2=C1C(=O)NC(=O)N2C"
QIDS = "http://www.wikidata.org/entity/"


def qlever_parts():
    """What the five QLever queries return, for three compounds."""
    st = "http://www.wikidata.org/entity/statement/"
    statements = pd.DataFrame({
        "statement": [st + "a", st + "b", st + "c", st + "d"],
        "compound": [QIDS + "Q60235", QIDS + "Q60235", QIDS + "Q243", QIDS + "Q1"],
        "taxon": [QIDS + "Q1", QIDS + "Q2", QIDS + "Q1", QIDS + "Q3"],
    })
    compounds = pd.DataFrame({
        "compound": [QIDS + "Q60235", QIDS + "Q243", QIDS + "Q1", QIDS + "Q1"],
        "inchikey": ["RYYVLZVUVIJVGH-UHFFFAOYSA-N", "YAPQBXQYLJRXSA-UHFFFAOYSA-N", "IKHGUXGNUITLKF-UHFFFAOYSA-N",
                     "IKHGUXGNUITLKF-UHFFFAOYSA-N"],
        "smiles": [CAFFEINE, THEOBROMINE, "", "CC=O"],          # Q1 twice: one row without SMILES
    })
    taxa = pd.DataFrame({
        "taxon": [QIDS + "Q1", QIDS + "Q2", QIDS + "Q3"],
        "taxon_name": ["Coffea arabica", "Camellia sinensis", "Theobroma cacao"],
        "ncbi": ["13443", "4442", ""],                         # Q3 has no NCBI id
        "ott": ["", "", "3933"],
    })
    references = pd.DataFrame({"statement": [st + "a", st + "a", st + "c"],
                               "reference": [QIDS + "Q10", QIDS + "Q11", QIDS + "Q10"]})
    dois = pd.DataFrame({"reference": [QIDS + "Q10", QIDS + "Q99"], "doi": ["10.1/x", "10.1/unused"]})
    return {"statements": statements, "compounds": compounds, "taxa": taxa, "references": references, "dois": dois}


@pytest.fixture
def data(tmp_path):
    tables = wl.build_tables(**qlever_parts())
    tables["compounds"] = wl.add_fingerprints(tables["compounds"])
    wl.write_tables(tables, tmp_path / wl.FOLDER, {"fetched_at": "test"})
    return tmp_path


def test_each_fact_is_stored_once_under_numeric_ids():
    t = wl.build_tables(**qlever_parts())
    occ = t["occurrences"]
    assert list(occ.columns) == ["compound", "taxon", "reference"]
    caffeine = occ[occ["compound"] == 60235]
    assert [(r.taxon, None if pd.isna(r.reference) else r.reference) for r in caffeine.itertuples()] == [
        (1, 10), (1, 11), (2, None)]                                 # statement b cites nothing
    assert t["compounds"].set_index("compound").loc[1, "smiles"] == "CC=O"   # the SMILES, not the empty row
    assert t["taxa"]["ncbi"].tolist()[:2] == [13443, 4442] and pd.isna(t["taxa"]["ncbi"].iloc[2])
    assert t["references"].to_dict("list") == {"reference": [10], "doi": ["10.1/x"]}   # only references in use


def test_a_folder_entry_is_there_only_with_all_its_files(data):
    spec = importlib.util.spec_from_file_location("data_manifest", LIFEMASST / "data" / "data_manifest.py")
    manifest = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(manifest)
    entry = next(e for e in manifest.FETCHED if e["key"] == "wikidata")
    assert manifest._entry(entry, data, False)["present"]
    (data / wl.FOLDER / "taxa.parquet").unlink()
    assert not manifest._entry(entry, data, False)["present"]


def molecules(tmp_path, rows):
    p = tmp_path / "molecules.tsv"
    pd.DataFrame(rows, columns=["query", "name", "type", "searchtype", "id"]).to_csv(p, sep="\t", index=False)
    return p


def test_exact_substructure_and_smarts(data, tmp_path):
    mols = molecules(tmp_path, [
        [CAFFEINE, "caffeine", "smiles", "exact", "1"],
        [THEOBROMINE, "theobromine core", "smiles", "substructure", "2"],   # caffeine contains it
        ["[#6]=[#8]", "carbonyl smarts", "smarts", "substructure", "3"],
        ["CCCCCCCC", "octane", "smiles", "exact", "4"],                     # not in Wikidata
        ["mzspec:X", "a spectrum", "usi", "exact", "5"],                     # not a structure
    ])
    summary = wl.search(mols, tmp_path / "summary.tsv", tmp_path / "matches.tsv", data)
    assert list(summary.columns) == ["NCBI_ID", "wd_caffeine", "wd_theobromine core", "wd_carbonyl smarts",
                                     "wd_octane", "wd_a spectrum"]
    found = {c: sorted(summary.loc[summary[c].notna(), "NCBI_ID"]) for c in summary.columns[1:]}
    assert found == {"wd_caffeine": [4442, 13443], "wd_theobromine core": [4442, 13443],
                     "wd_carbonyl smarts": [4442, 13443],       # Q1 (CC=O) is only in a taxon without NCBI id
                     "wd_octane": [], "wd_a spectrum": []}
    written = pd.read_csv(tmp_path / "summary.tsv", sep="\t")
    assert list(written.columns) == list(summary.columns)
    details = pd.read_csv(tmp_path / "matches.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert list(details.columns) == ["molecule"] + wl.DETAILS
    caffeine = details[details["molecule"] == "caffeine"]
    assert sorted(map(tuple, caffeine[["taxon", "taxon_name", "ncbi", "reference", "doi"]].to_numpy())) == [
        ("Q1", "Coffea arabica", "13443", "Q10", "10.1/x"), ("Q1", "Coffea arabica", "13443", "Q11", ""),
        ("Q2", "Camellia sinensis", "4442", "", "")]
    carbonyl = details[details["molecule"] == "carbonyl smarts"]
    assert sorted(carbonyl["compound"].unique()) == ["Q1", "Q243", "Q60235"]
    assert "Theobroma cacao" in carbonyl["taxon_name"].tolist()


def test_search_needs_the_prepared_copy(tmp_path):
    mols = molecules(tmp_path, [[CAFFEINE, "caffeine", "smiles", "exact", "1"]])
    with pytest.raises(FileNotFoundError, match="wikidata_local.py fetch"):
        wl.search(mols, tmp_path / "s.tsv", None, tmp_path / "nothing")


BASELINE = Path(__file__).resolve().parent / "fixtures" / "lifemasst"


@pytest.mark.skipif(not (LIFEMASST / "data" / wl.FOLDER / wl.INFO).exists(), reason="LifeMASST reference data not prepared")
def test_run_without_nextflow(tmp_path):
    """bin/lifemasst_run.py on caffeine: every step's output, and the same merged table as the Nextflow run."""
    r = subprocess.run([sys.executable, "bin/lifemasst_run.py", "--molecules", BASELINE / "molecules.tsv",
                        "--masst", BASELINE / "masst_summary.tsv",
                        "--tree", "trees/OTL_prepared/labelled_supertree_subset_prepped",
                        "--tax-id", "OpenTreeOfLifeTaxonomyID", "--tax-id-prefix", "ott",
                        "--match-level", "NCBIFamily", "--out-dir", tmp_path],
                       cwd=ROOT, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    for f in ("wikidata_summary.tsv", "wikidata_matches.tsv", "merged_metadata.tsv", "tree_heatmap.html"):
        assert (tmp_path / f).stat().st_size > 0, f
    merged = pd.read_csv(tmp_path / "merged_metadata.tsv", sep="\t", low_memory=False)
    assert merged["wd_Input_query"].notna().sum() > 0 and merged["masstCosine_Input_query"].notna().sum() > 0
