#!/usr/bin/env python3
"""
Run LifeMASST for a set of molecules: the steps its Nextflow workflow used to run,
now one after another in the app's own Python environment.

  1. Wikidata: the organisms each molecule is reported in, from the local copy
     made during setup (external/LifeMASST/code/wikidata_local.py)
  2. merge the Wikidata organisms, the MASST matches and ReDU onto the tree's taxa
     (external/LifeMASST/code/merging_wd_mt_rd.py)
  3. the tree viewer (bin/make_tree_heatmap.py)
  4. with --plant-maps, the map of plant distributions
     (external/LifeMASST/code/make_map_integration.py); a failure here is a
     warning, as it was in the workflow. Off by default for now (as in the app,
     where LIFEMASST_PLANT_MAPS=1 turns it on) while it is decided what it is for.

Each step runs as its own process in the output folder and writes its files there.
Lines starting with "[progress] " become the app job's status, lines starting
with "[warning] " its warnings.

    python bin/lifemasst_run.py --molecules structuremasst_input_unique.tsv \\
        --masst lifemasst_input_summary.tsv --tree trees/OTL_prepared/labelled_supertree_subset_prepped \\
        --tax-id OpenTreeOfLifeTaxonomyID --tax-id-prefix ott --match-level NCBIFamily --out-dir <session>/lifemasst [--min-specificity genus]
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIFEMASST = ROOT / "external" / "LifeMASST"
CODE = LIFEMASST / "code"
DATA = LIFEMASST / "data"

# what a run writes; removed first, so a run never shows another run's results
OUTPUTS = ["wikidata_summary.tsv", "wikidata_matches.tsv", "merged_metadata.tsv", "*.report",
           "tree_heatmap.html", "*_map*.html",
           # left behind by the Nextflow workflow
           "empress_results.zip", "nf_override.config", "sparql_*"]
MATCH_LEVELS = ["OpenTreeOfLifeTaxonomyID", "NCBI_ID", "NCBIGenus", "NCBISpecies", "NCBIClass",
                "NCBIOrder", "NCBIFamily", "NCBIPhylum", "NCBIKingdom"]


def step(title: str, cmd: list, cwd: Path) -> int:
    print(f"[progress] Running LifeMASST: {title}…", flush=True)
    print(f"\n== {title}", flush=True)
    t0 = time.time()
    code = subprocess.run([str(c) for c in cmd], cwd=cwd).returncode
    print(f"== {title}: {'done' if code == 0 else f'failed (exit {code})'} in {time.time() - t0:.0f}s", flush=True)
    return code


def data_note(data_dir: Path) -> str:
    """How current the tree's data is, for its legend (as the web server says it)."""
    import json
    from datetime import datetime, timezone
    parts = []
    try:
        fetched = json.loads((data_dir / "wikidata" / "info.json").read_text())["fetched_at"][:10]
        parts.append(f"Wikidata as of {fetched}")
    except (OSError, KeyError, ValueError):
        pass
    try:
        t = (data_dir / "redu_organisms.tsv").stat().st_mtime
        parts.append(f"ReDU sample counts as of {datetime.fromtimestamp(t, timezone.utc):%Y-%m-%d}")
    except OSError:
        pass
    return " \u00b7 ".join(parts)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--molecules", required=True, type=Path, help="molecule table (id, name, type, query, searchtype)")
    ap.add_argument("--masst", required=True, type=Path, help="MASST matches per taxon (lifemasst_input_summary.tsv)")
    ap.add_argument("--tree", required=True, help="tree under external/LifeMASST/data, without .nwk/.tsv")
    ap.add_argument("--tax-id", required=True, help="the tree features column its labels are (OpenTreeOfLifeTaxonomyID, Native_tree_label)")
    ap.add_argument("--tax-id-prefix", default="")
    ap.add_argument("--match-level", required=True, choices=MATCH_LEVELS,
                    help="taxonomic level MASST and Wikidata organisms are matched at")
    ap.add_argument("--min-specificity", default="")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--plant-maps", action="store_true", help="also make the maps of plant distributions")
    ap.add_argument("--data-dir", type=Path, default=DATA)
    a = ap.parse_args(argv)

    out = a.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    molecules, masst = a.molecules.resolve(), a.masst.resolve()
    tree_nwk, tree_tsv = a.data_dir / f"{a.tree}.nwk", a.data_dir / f"{a.tree}.tsv"
    for f in (molecules, masst, tree_nwk, tree_tsv, a.data_dir / "redu_organisms.tsv", a.data_dir / "wd_lineage.tsv"):
        if not f.exists():
            sys.exit(f"Missing input: {f}")
    for pattern in OUTPUTS:
        for old in out.glob(pattern):
            if old.is_file():
                old.unlink()

    py = [sys.executable, "-u"]
    if step("Wikidata organisms of the molecules", py + [
            CODE / "wikidata_local.py", "search", molecules, "--output", "wikidata_summary.tsv",
            "--details", "wikidata_matches.tsv", "--data-dir", a.data_dir], out):
        return 1
    if step("Merging Wikidata, MASST and ReDU onto the tree", py + [
            CODE / "merging_wd_mt_rd.py", a.data_dir / "redu_organisms.tsv", masst, "wikidata_summary.tsv",
            "--lineage_file", a.data_dir / "wd_lineage.tsv", "--tree_features", tree_tsv,
            "--tax_id", a.tax_id, "--match_level_wd", a.match_level, "--match_level_masst", a.match_level,
            "--tax_id_prefix", a.tax_id_prefix, "--wd_match_fallback", "--masst_match_fallback"], out):
        return 1
    if not (out / "merged_metadata.tsv").exists():
        sys.exit("The merge step wrote no merged_metadata.tsv.")

    heatmap = py + [ROOT / "bin" / "make_tree_heatmap.py", "--metadata", "merged_metadata.tsv",
                    "--tree", tree_nwk, "--molecules", molecules, "--output", "tree_heatmap.html",
                    "--data-note", data_note(a.data_dir)]
    if a.min_specificity:
        heatmap += ["--min-specificity", a.min_specificity]
    if step("Tree viewer", heatmap, out):
        return 1

    distribution = a.data_dir / "organism_metadata" / "wcvp_distribution_with_ncbi_opentree.tsv"
    regions = a.data_dir / "organism_metadata" / "wgsrpd_level3_used.geojson"
    if not a.plant_maps:
        pass
    elif distribution.exists() and regions.exists():
        if step("Map of plant distributions", py + [
                CODE / "make_map_integration.py", "--organism-table", "merged_metadata.tsv",
                "--distribution-table", distribution, "--wgsrpd-l3", regions,
                "--ncbi-level", "NCBIOrder", "--remove-introduced"], out):
            print("[warning] The map of plant distributions could not be made; the tree is complete. See the log.",
                  flush=True)
    else:
        print("[warning] No map of plant distributions: its reference data is not prepared "
              "(python bin/dependency_prep.py lifemasst).", flush=True)
    print("\nLifeMASST completed.", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
