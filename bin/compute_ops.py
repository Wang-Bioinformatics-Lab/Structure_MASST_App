"""
Operations executed by the Python compute worker (see bin/compute_worker.py).

These are the calls the Streamlit pages and tasks.py used to make: the RDKit,
masst_records, FASST, LifeMASST and GeoMASST work stays in the existing bin/
and external/ modules; this file only adapts arguments and results.

Kept in an importable module (not __main__) so that the worker processes,
which are forked from a single-threaded forkserver, can resolve them.
"""

import base64
import importlib.util
import io
import json
import os
import sys
import traceback

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
for extra in (
    ROOT,
    os.path.join(ROOT, "external", "GNPSDataPackage"),
    os.path.join(ROOT, "external", "GeoMASST"),
    os.path.join(ROOT, "external", "LifeMASST", "code"),
):
    if extra not in sys.path:
        sys.path.insert(0 if extra == ROOT else 1, extra)


def _load_config():
    spec = importlib.util.spec_from_file_location("config", os.path.join(ROOT, "config.py"))
    config = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(config)
    return config


CONFIG = _load_config()


# ---------------------------------------------------------------------------
# Table helpers: tables travel as {"columns": [...], "rows": [[...], ...]}
# ---------------------------------------------------------------------------

def _df_to_table(df):
    if df is None or not hasattr(df, "to_json"):
        return {"columns": [], "rows": []}
    split = json.loads(df.to_json(orient="split", index=False, date_format="iso"))
    return {"columns": split.get("columns", []), "rows": split.get("data", [])}


def _table_to_df(table):
    import pandas as pd
    df = pd.DataFrame(table.get("rows", []), columns=table.get("columns", []))
    # Mirror pd.read_json's dtype inference used by the old Celery round trip
    return df.infer_objects()


# ---------------------------------------------------------------------------
# Structures
# ---------------------------------------------------------------------------

def op_ping(args):
    return "pong"


def _standardize(smiles):
    """Tautomerize and neutralize a SMILES string (same as the Streamlit app)."""
    from bin.match_smiles import neutralize_atoms, tautomerize_smiles
    try:
        smi = tautomerize_smiles(smiles)
    except Exception as e:
        print(f"Tautomerization failed: {e}")
        smi = smiles
    try:
        smi = neutralize_atoms(smi)
    except Exception as e:
        print(f"Neutralization failed: {e}")
    return smi


def op_detect(args):
    from bin.match_smiles import detect_smiles_or_smarts
    return [detect_smiles_or_smarts(s) for s in args["items"]]


def op_prepare_queries(args):
    """
    For each {"query", "type"?}: infer the type when missing (USI, SMILES, SMARTS)
    and, unless "standardize" is false, harmonize SMILES (tautomerize + neutralize;
    the server cleans structures itself with oxidane and asks for detection only).
    Returns [{"query", "type", "original_smiles"}].
    """
    from bin.match_smiles import detect_smiles_or_smarts
    standardize = args.get("standardize", True)
    out = []
    for q in args["queries"]:
        query = str(q["query"]).strip()
        typ = q.get("type")
        if not typ:
            typ = "usi" if query.startswith("mzspec:") else detect_smiles_or_smarts(query)
        original = ""
        if typ == "smiles":
            original = query
            if standardize:
                query = _standardize(query)
        out.append({"query": query, "type": typ, "original_smiles": original})
    return out


def op_render(args):
    """Render SMILES to PNG (base64). Returns null for unparsable input."""
    from rdkit import Chem
    from rdkit.Chem import Draw
    size = int(args.get("size", 300))
    mol = Chem.MolFromSmiles(args["smiles"])
    if mol is None:
        return None
    img = Draw.MolToImage(mol, size=(size, size))
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode("ascii")


def op_formulas(args):
    """Molecular formula per SMILES ("" when it does not parse)."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    out = []
    for smi in args["items"]:
        mol = Chem.MolFromSmiles(smi) if smi else None
        out.append(rdMolDescriptors.CalcMolFormula(mol) if mol else "")
    return out


def op_formula_mass(args):
    from formula_validation.Formula import Formula
    return Formula.formula_from_str(args["formula"]).get_monoisotopic_mass()


def op_parse_mgf(args):
    from bin.mgf_utils import parse_mgf_bytes
    spectra = parse_mgf_bytes(base64.b64decode(args["data"]))
    return [
        {"spectrum_id": s["spectrum_id"], "name": s["name"],
         "precursor_mz": s["precursor_mz"], "peaks": s["peaks"]}
        for s in spectra
    ]


def op_read_tsv(args):
    import pandas as pd
    return _df_to_table(pd.read_csv(args["path"], sep="\t"))


def op_prep_status(args):
    """Reference-data status for LifeMASST / GeoMASST (bin/dependency_prep.py)."""
    from bin import dependency_prep
    tool = args["tool"]
    report = dependency_prep.status(tool)
    return {
        "label": dependency_prep.LABELS[tool],
        "ready": bool(report["ready"]),
        "available": bool(report.get("available", True)),
        "missing_shipped": bool(report.get("missing_shipped")),
        "note": report.get("note") or "",
        "download_mb": dependency_prep.download_estimate(tool),
        "entries": [
            {
                "Data": e.get("label", e["key"]),
                "Status": "present" if e.get("present") else "missing",
                "Delivered by": "git" if e.get("shipped") else e.get("source", ""),
                "Size (MB)": e.get("size_mb", 0.0),
            }
            for e in report["entries"]
        ],
    }


# ---------------------------------------------------------------------------
# Searches
# ---------------------------------------------------------------------------

def op_library_table(args):
    """Library spectra of a substructure or similarity search (RDKit). Exact and
    class searches run in the server (src/library.rs)."""
    from bin.run_masstRecords_queries import get_library_table
    df = get_library_table(
        smiles=args["smiles"],
        searchtype=args["searchtype"],
        tanimoto_threshold=args.get("tanimoto_threshold"),
        allowed_formula=args.get("allowed_formula"),
        allowed_elements=args.get("allowed_elements"),
        sqlite_path=CONFIG.FASSTRECORDS_DB,
    )
    return _df_to_table(df)


# ---------------------------------------------------------------------------
# Downstream tools
# ---------------------------------------------------------------------------

def op_lifemasst_setup(args):
    """prepare_lifemasst_input() + setup_lifemasst_files(), as the Setup LifeMASST button did."""
    from bin.lifemasst_input import prepare_lifemasst_input, setup_lifemasst_files
    from bin.scores import as_cosine
    query_table = prepare_lifemasst_input(_table_to_df(args["query_table"]))
    # LifeMASST knows a match's score as Cosine, whichever score FASST used
    redu_tables = {k: as_cosine(_table_to_df(t)) for k, t in args["redu_tables"].items()}
    in_path, out_path = setup_lifemasst_files(
        input_file=query_table,
        structureMASST_op_folder=args["session_dir"],
        redu_tables=redu_tables,
    )
    return {"in_path": in_path, "out_path": out_path}


def op_dedup_molecules(args):
    """Deduplicate the LifeMASST molecule file by name (before the LifeMASST run)."""
    import pandas as pd
    df = pd.read_csv(args["in_path"], sep="\t")
    df.drop_duplicates(subset=["name"]).to_csv(args["out_path"], sep="\t", index=False)
    return args["out_path"]


def op_mol_pngs(args):
    """RDKit drawings as base64 PNG ([{smiles, w, h}] -> [base64 or None]), drawn
    as LifeMASST's tree viewer shows them (the server builds the viewer itself,
    src/lifemasst/tree_viewer.rs; bin/make_tree_heatmap.py draws them the same way)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Draw
    RDLogger.DisableLog("rdApp.*")
    out = []
    for item in args.get("items") or []:
        smiles = item.get("smiles")
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None:
            out.append(None)
            continue
        try:
            img = Draw.MolToImage(mol, size=(int(item["w"]), int(item["h"])))
            buf = io.BytesIO()
            img.save(buf, "PNG")
            out.append(base64.b64encode(buf.getvalue()).decode())
        except Exception as e:
            print(f"Could not draw {smiles}: {e}", flush=True)
            out.append(None)
    return out


def op_exact_keys(args):
    """What the exact library search looks a structure up by: its InChIKey block
    and its monoisotopic mass (as get_library_table computed them), for "smiles",
    or a list of them for "items" (None for one that does not parse)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, inchi
    RDLogger.DisableLog("rdApp.*")

    def keys(smi):
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            return None
        return {"block": inchi.MolToInchiKey(mol).split("-")[0], "mass": Descriptors.ExactMolWt(mol)}

    if "items" in args:
        return [keys(s) for s in args["items"]]
    k = keys(args["smiles"])
    if k is None:
        raise ValueError(f"Invalid SMILES: {args['smiles']}")
    return k


def op_inchikey_blocks(args):
    """First InChIKey block (connectivity) per SMILES, "" when it does not parse."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    out = []
    for smi in args["items"]:
        mol = Chem.MolFromSmiles(smi) if smi else None
        out.append(Chem.MolToInchiKey(mol).split("-")[0] if mol is not None else "")
    return out


def _query_mol(query, kind):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    return Chem.MolFromSmarts(query) if kind == "smarts" else Chem.MolFromSmiles(query)


def op_pattern_fp(args):
    """The query's pattern fingerprint as LifeMASST's Wikidata copy stores it (hex), or None."""
    sys.path.insert(0, os.path.join(ROOT, "external", "LifeMASST", "code"))
    from wikidata_local import _fingerprint
    q = _query_mol(args["query"], args.get("kind"))
    return None if q is None else _fingerprint(q).hex()


def op_substructure_hits(args):
    """Indices of the SMILES that contain the query (after the server's fingerprint screen)."""
    from rdkit import Chem
    q = _query_mol(args["query"], args.get("kind"))
    if q is None:
        return []
    hits = []
    for i, smi in enumerate(args.get("smiles") or []):
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is not None and mol.HasSubstructMatch(q):
            hits.append(i)
    return hits


def op_structure_svgs(args):
    """RDKit drawings of the GeoMASST map's molecules ({name: smiles} -> {name: markup})."""
    from geomasst.map import _structure_svg
    return {name: _structure_svg(smiles) for name, smiles in (args.get("items") or {}).items()}


LIGHT_OPS = {
    "ping": op_ping,
    "detect": op_detect,
    "prepare_queries": op_prepare_queries,
    "render": op_render,
    "formulas": op_formulas,
    "formula_mass": op_formula_mass,
    "parse_mgf": op_parse_mgf,
    "read_tsv": op_read_tsv,
    "prep_status": op_prep_status,
    "structure_svgs": op_structure_svgs,
    "inchikey_blocks": op_inchikey_blocks,
    "exact_keys": op_exact_keys,
    "pattern_fp": op_pattern_fp,
}
HEAVY_OPS = {
    "library_table": op_library_table,
    "lifemasst_setup": op_lifemasst_setup,
    "dedup_molecules": op_dedup_molecules,
    "substructure_hits": op_substructure_hits,
    "mol_pngs": op_mol_pngs,
}


def run_op(op, args):
    """Executed inside a pool process. Exceptions become error responses."""
    fn = LIGHT_OPS.get(op) or HEAVY_OPS.get(op)
    if fn is None:
        return False, f"unknown op: {op}"
    try:
        return True, fn(args)
    except Exception as e:
        traceback.print_exc()
        return False, f"{type(e).__name__}: {e}"
    finally:
        import gc
        gc.collect()
