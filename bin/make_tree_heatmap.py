#!/usr/bin/env python3
"""
make_tree_heatmap.py

Generate a standalone HTML file showing the phylogenetic tree + MetaboTree
molecule hit columns (MASST red + Wikidata blue), mirroring the empress
"Load MetaboTree format" view without requiring Empress.

The page is bin/assets/tree_viewer.html. This script fills it for the command
line (bin/lifemasst_run.py); the web server builds the same page itself
(src/lifemasst/tree_viewer.rs), so a change of content goes in both.

Tree rendering follows the same logic as make_tree_plot_file_count.py:
  - Bio.Phylo for parsing
  - Pruned to leaves that have at least one data hit
  - Ladderized (smaller clades first)
  - Actual branch lengths used for x positions (phylogram)

Usage:
    python bin/make_tree_heatmap.py \
        --metadata  <lifemasst_dir>/merged_metadata.tsv \
        --tree      <work_dir>/labelled_supertree_subset_prepped.nwk \
        --output    tree_heatmap.html \
        [--row-height 0.3]     pixels per leaf row
        [--cell-width 10]      pixels per data column
        [--tree-width 2000]    pixels for the tree panel
        [--kingdom animalia]   filter to one NCBIKingdom (case-insensitive)
        [--min-hits 1]         prune leaves with fewer hits
"""

import argparse
import base64
import copy
import io
import json
import math
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from PIL import Image
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist

try:
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    _RDKIT = True
except ImportError:
    _RDKIT = False

# ── Colour maps (those of LifeMASST's former Empress view) ───────────────────

_KINGDOM_HEX = {
    "plantae":        "#3a9e3a",
    "animalia":       "#e06400",
    "fungi":          "#9b59b6",
    "bacillati":      "#2980b9",
    "pseudomonadati": "#1abc9c",
    "bacteria":       "#2980b9",
    "protozoa":       "#e74c3c",
    "chromista":      "#f39c12",
    "fusobacteriati": "#8e44ad",
}
_KINGDOM_DEFAULT_HEX = "#aaaaaa"

_MASST_HEX = {     # red gradient – darkest = most specific
    "subspecies": "#ff0000",  # bright pure red – direct subspecies hit
    "species": "#cc0000",
    "genus":   "#e05050",
    "family":  "#eb8080",
    "order":   "#f0a0a0",
    "class":   "#f5c0c0",
    "phylum":  "#fae0e0",
    "kingdom": "#fdf0f0",
}

_WD_HEX = {        # blue gradient
    "species": "#0000cc",
    "genus":   "#5050e0",
    "family":  "#8080eb",
    "order":   "#a0a0f0",
    "class":   "#c0c0f5",
    "phylum":  "#e0e0fa",
    "kingdom": "#f0f0fd",
}

# Categorical palette for NCBIClass (ColorBrewer Set1 + Dark2 extended)
_CLASS_PALETTE = [
    "#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00",
    "#a65628", "#f781bf", "#1b9e77", "#d95f02", "#7570b3",
    "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666",
    "#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3",
    "#fdb462", "#b3de69", "#fccde5",
]
_CLASS_DEFAULT_HEX = "#cccccc"


def _h2rgb(h: str) -> tuple:
    h = h.lstrip("#")
    return (int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16))


_KG_RGB = {k: _h2rgb(v) for k, v in _KINGDOM_HEX.items()}
_KG_DEF = _h2rgb(_KINGDOM_DEFAULT_HEX)
_MS_RGB = {k: _h2rgb(v) for k, v in _MASST_HEX.items()}
_WD_RGB = {k: _h2rgb(v) for k, v in _WD_HEX.items()}
_LGRAY  = (238, 238, 238)


def _build_strip_colormap(df: pd.DataFrame, col: str,
                          min_leaves: int = 4) -> tuple[dict[str, str], set[str], str]:
    """Assign colours to values of *col* that have >= min_leaves leaves.

    For NCBIKingdom the fixed _KINGDOM_HEX palette is used (every value is
    'common').  For all other columns the categorical _CLASS_PALETTE is used and
    values with < min_leaves leaves are collected in *rare*.

    Returns:
        colormap  – {value_lowercase: hex_color} for common values
        rare      – set of lowercase values with too few leaves (empty for kingdom)
        default_hex – hex string for values not in colormap
    """
    if col not in df.columns:
        return {}, set(), _KINGDOM_DEFAULT_HEX

    if col == "NCBIKingdom":
        colormap = {k: v for k, v in _KINGDOM_HEX.items()}
        return colormap, set(), _KINGDOM_DEFAULT_HEX

    # leaves per value; a Series even when the column holds no value at all (a tree
    # whose features leave a level empty, e.g. no species names), where
    # groupby().apply() returned an empty DataFrame and the loops below failed
    counts  = pd.Series(df.index, index=df.index).groupby(df[col]).nunique()
    rare    = {str(v).lower() for v, n in counts.items() if n < min_leaves}
    common  = sorted(str(v) for v, n in counts.items() if n >= min_leaves)
    colormap = {v: _CLASS_PALETTE[i % len(_CLASS_PALETTE)] for i, v in enumerate(common)}
    return colormap, rare, _CLASS_DEFAULT_HEX


def _build_class_colormap(df: pd.DataFrame,
                          min_leaves: int = 4) -> tuple[dict[str, str], set[str]]:
    """Legacy wrapper kept for backward compatibility."""
    cm, rare, _ = _build_strip_colormap(df, "NCBIClass", min_leaves)
    return cm, rare


def _load_smiles_map(metadata_path: str, molecules_path: str | None = None) -> dict[str, str]:
    """Load name→SMILES from an explicit molecules file or from a sibling structuremasst_input.tsv."""
    if molecules_path:
        candidates = [Path(molecules_path)]
    else:
        parent = Path(metadata_path).parent
        candidates = [
            parent / "structuremasst_input_unique.tsv",
            parent / "structuremasst_input.tsv",
        ]
    for p in candidates:
        if not p.exists():
            continue
        df = pd.read_csv(p, sep="\t", low_memory=False)
        if "name" not in df.columns or "query" not in df.columns:
            continue
        mask = df.get("type", pd.Series(["smiles"] * len(df))).str.lower() == "smiles"
        return dict(zip(df.loc[mask, "name"].astype(str),
                        df.loc[mask, "query"].astype(str)))
    return {}


def _render_mol_images(smiles_map: dict, pairs: list,
                       width: int, height: int,
                       render_scale: int = 10) -> dict[str, str]:
    """Render each molecule as a base64 PNG string (suffix → b64). Requires RDKit.

    Renders at render_scale × the display size so the browser downscales to a
    sharp image. Atom labels are made small and the minimum font floor is removed
    so they don't dominate tiny display sizes.
    """
    if not _RDKIT:
        print("  RDKit not available — molecule images skipped")
        return {}
    from rdkit.Chem import Draw
    rw = width  * render_scale
    rh = height * render_scale
    result = {}
    for suf, _, _ in pairs:
        smiles = smiles_map.get(suf)
        if not smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        try:
            pil_img = Draw.MolToImage(mol, size=(rw, rh))
            buf = io.BytesIO()
            pil_img.save(buf, "PNG")
            result[suf] = base64.b64encode(buf.getvalue()).decode()
        except Exception as e:
            print(f"  Warning: could not render {suf}: {e}")
    print(f"  Rendered {len(result)}/{len(pairs)} molecule images ({rw}×{rh} px each)")
    return result


# ── Tree handling (Bio.Phylo, matching make_tree_plot_file_count.py) ──────────

def _normalize_ott(x) -> str | None:
    if not x:
        return None
    s = str(x).strip()
    m = re.fullmatch(r"ott(\d+)", s, re.I)
    if m:
        return f"ott{m.group(1)}"
    m = re.fullmatch(r"(\d+)", s)
    if m:
        return f"ott{m.group(1)}"
    return s


def _prune(tree, keep_ids: set):
    """Remove all leaves whose normalized OTT ID is not in keep_ids."""
    tree = copy.deepcopy(tree)
    for term in list(tree.get_terminals()):
        if _normalize_ott(term.name) not in keep_ids:
            tree.prune(term)
    return tree


def _ladderize(tree):
    """Sort children at each node so smaller clades come first."""
    tree = copy.deepcopy(tree)

    # (number of tips, first tip name or None) per clade, each worked out once
    # from its children rather than by listing its tips again at every level
    info = {}

    def _sort(clade):
        if not clade.clades:
            info[id(clade)] = (1, str(clade.name) if clade.name else None)
            return
        for c in clade.clades:
            _sort(c)
        clade.clades.sort(key=lambda c: (info[id(c)][0], info[id(c)][1] or ""))
        names = [info[id(c)][1] for c in clade.clades if info[id(c)][1] is not None]
        info[id(clade)] = (sum(info[id(c)][0] for c in clade.clades), min(names) if names else None)

    _sort(tree.root)
    return tree


def _layout(tree):
    """
    Compute node positions for a rectangular phylogram.

    Returns:
        leaf_names : list[str]   – OTT IDs in top-to-bottom leaf order
        x_map      : dict[int, float]  – id(clade) → cumulative branch length
        y_map      : dict[int, float]  – id(clade) → leaf-index y (0-based)
        max_x      : float
    """
    depths = tree.depths(unit_branch_lengths=False)
    max_x  = max(depths.values()) if depths else 1.0
    if max_x == 0.0:
        depths = tree.depths(unit_branch_lengths=True)
        max_x  = max(depths.values()) or 1.0
    x_map = {id(c): d for c, d in depths.items()}

    leaves     = tree.get_terminals()
    leaf_y     = {id(lf): float(i) for i, lf in enumerate(leaves)}
    leaf_names = [_normalize_ott(lf.name) for lf in leaves]

    y_map: dict[int, float] = {}

    def _set_y(clade):
        if not clade.clades:
            y_map[id(clade)] = leaf_y[id(clade)]
        else:
            for c in clade.clades:
                _set_y(c)
            ys = [y_map[id(c)] for c in clade.clades]
            y_map[id(clade)] = (min(ys) + max(ys)) / 2

    _set_y(tree.root)
    return leaf_names, x_map, y_map, max_x


def _tree_to_json(tree, x_map, max_x: float) -> dict:
    """Convert the Bio.Phylo tree to a compact nested dict for JS re-layout.

    Each leaf node:      {"x": <depth_frac>, "i": <leaf_index>}
    Each internal node:  {"x": <depth_frac>, "id": <unique_int>, "ch": [...]}

    Leaf indices match the order returned by _layout() (top-to-bottom).
    """
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 20000))
    counters = {"leaf": 0, "node": 0}

    def to_node(clade):
        xf = round(x_map[id(clade)] / max_x, 6)
        if not clade.clades:
            i = counters["leaf"]
            counters["leaf"] += 1
            return {"x": xf, "i": i}
        nid = counters["node"]
        counters["node"] += 1
        return {"x": xf, "id": nid, "ch": [to_node(c) for c in clade.clades]}

    return to_node(tree.root)


def _tree_svg(tree, x_map, y_map, max_x, tree_w: int, n_leaves: int,
              display_h: int, name_map: dict | None = None,
              leaf_hit_colors: dict | None = None,
              label_col_w: int = 120) -> str:
    """Rectangular phylogram SVG whose viewBox includes the leaf-label area.

    Labels live at x = tree_w + 4, inside the viewBox (0 to tree_w +
    label_col_w), so no overflow is needed and the SVG width directly
    controls how far right the heatmap starts.
    leaf_hit_colors: {ott_id: fill_hex} — red/blue/orange by hit type.
    """
    row_px   = display_h / n_leaves if n_leaves > 0 else 1.0
    font_sz  = max(2.0, min(6.0, row_px * 0.7))
    total_w  = tree_w + label_col_w

    segs  = []
    texts = []

    for clade in tree.find_clades():
        px = x_map[id(clade)] / max_x * tree_w
        py = (y_map[id(clade)] + 0.5) * row_px

        for child in clade.clades:
            cx = x_map[id(child)] / max_x * tree_w
            cy = (y_map[id(child)] + 0.5) * row_px
            segs.append(f"M{px:.2f},{py:.2f}L{px:.2f},{cy:.2f}L{cx:.2f},{cy:.2f}")

        if not clade.clades and name_map:
            ott_id = _normalize_ott(clade.name)
            label  = name_map.get(ott_id, "")
            if label:
                safe = (label.replace("&", "&amp;")
                             .replace("<", "&lt;")
                             .replace(">", "&gt;"))
                fill = (leaf_hit_colors or {}).get(ott_id, "#555555")
                texts.append(
                    f'<text x="{tree_w + 4:.1f}" y="{py:.1f}" '
                    f'font-size="{font_sz:.1f}" data-base-fs="{font_sz:.1f}" '
                    f'font-family="sans-serif" '
                    f'dominant-baseline="middle" fill="{fill}">{safe}</text>'
                )

    d = " ".join(segs)
    return (
        f'<svg id="tree-svg" xmlns="http://www.w3.org/2000/svg" '
        f'viewBox="0 0 {total_w} {display_h}" '
        f'width="{total_w}" height="{display_h}" '
        f'style="display:block;flex:none;">'
        f'<path d="{d}" fill="none" stroke="#444444" stroke-width="0.4"/>'
        + "".join(texts)
        + "</svg>"
    )


# ── Molecule order ───────────────────────────────────────────────────────────

def _order_from_molecules(pairs: list, molecules_path: str | None) -> list | None:
    """
    Put the molecules in the order the input file lists them.

    The pair list is built from dataframe column order, which follows the merge
    rather than anything the user chose, and was then reordered again by
    similarity clustering. When a batch file exists it states an order, and that
    is the one worth keeping: it is how the person reading the tree expects to
    find their molecules, and it is the same order in both heatmaps.

    Returns None when there is no usable file, so the caller can fall back.
    """
    if not molecules_path:
        return None
    path = Path(molecules_path)
    if not path.exists():
        return None
    try:
        df = pd.read_csv(path, sep="\t", low_memory=False)
    except Exception:
        return None
    if "name" not in df.columns:
        return None

    def key(name: str) -> str:
        return re.sub(r"[\s\W]+", "_", str(name)).strip("_")

    rank, seen = {}, set()
    for name in df["name"].astype(str):
        for form in (name, key(name)):
            if form and form not in seen:
                seen.add(form)
                rank.setdefault(form, len(rank))
    if not rank:
        return None

    known = [pr for pr in pairs if pr[0] in rank or key(pr[0]) in rank]
    rest = [pr for pr in pairs if pr not in known]
    known.sort(key=lambda pr: rank.get(pr[0], rank.get(key(pr[0]), 0)))
    return known + rest


# ── Molecule reordering by Animalia MASST similarity ─────────────────────────

def _reorder_by_animalia(df: pd.DataFrame, pairs: list) -> list:
    """Reorder molecule pairs by Jaccard similarity of Animalia MASST profiles."""
    if "NCBIKingdom" not in df.columns or len(pairs) < 2:
        return pairs

    anim = df[df["NCBIKingdom"].str.lower() == "animalia"]
    if len(anim) < 2:
        return pairs

    masst_cols = [fc for _, fc, _ in pairs if fc and fc in anim.columns]
    if len(masst_cols) < 2:
        return pairs

    # binary hit matrix: rows = molecules, cols = animalia leaves
    M = anim[masst_cols].notna().values.T.astype(float)  # (n_molecules, n_leaves)

    row_sums   = M.sum(axis=1)
    valid_mask = row_sums > 0
    if valid_mask.sum() < 2:
        return pairs

    valid_idx = np.where(valid_mask)[0]
    inval_idx = np.where(~valid_mask)[0]

    try:
        D = pdist(M[valid_mask], metric="jaccard")
        Z = linkage(D, method="average")
        clustered = valid_idx[leaves_list(Z)]
        full_order = list(clustered) + list(inval_idx)
        return [pairs[i] for i in full_order]
    except Exception:
        return pairs


def _cluster_leaf_order(leaf_names: list, df: pd.DataFrame, pairs: list) -> list:
    """Return list of indices into leaf_names sorted by MASST hit similarity.

    Leaves with no MASST hits at all are appended at the end in original order.
    """
    masst_cols = [fc for _, fc, _ in pairs if fc and fc in df.columns]
    n = len(leaf_names)
    if not masst_cols or n < 2:
        return list(range(n))

    if df.index.is_unique:
        M = df[masst_cols].notna().reindex(leaf_names, fill_value=False).to_numpy(dtype=float)
    else:
        in_df = set(df.index)
        M = np.zeros((n, len(masst_cols)), dtype=float)
        for i, ott in enumerate(leaf_names):
            if ott not in in_df:
                continue
            row = df.loc[ott, masst_cols]
            for j, v in enumerate(row):
                if not (v is None or v is pd.NA or (isinstance(v, float) and math.isnan(v))):
                    M[i, j] = 1.0

    valid_mask = M.sum(axis=1) > 0
    valid_idx  = np.where(valid_mask)[0]
    zero_idx   = np.where(~valid_mask)[0]

    if valid_mask.sum() < 2:
        return list(range(n))
    try:
        D = pdist(M[valid_mask], metric="jaccard")
        Z = linkage(D, method="average")
        clustered = valid_idx[leaves_list(Z)]
        return [int(x) for x in clustered] + [int(x) for x in zero_idx]
    except Exception:
        return list(range(n))


# ── Column helpers ────────────────────────────────────────────────────────────

_CAT_RE = re.compile(r"^(db|nodb|iso|co|st|an)_", re.I)


def _display(col: str, max_len: int = 32) -> str:
    s = col
    for pre in ("masstFlexibleMatch_", "wd_"):
        if s.startswith(pre):
            s = s[len(pre):]
            break
    s = _CAT_RE.sub("", s)
    return s if len(s) <= max_len else s[:max_len - 1] + "…"


def _dedup_pairs_by_smiles(pairs: list, smiles_map: dict) -> tuple[list, dict]:
    """Remove pairs whose SMILES duplicates an earlier pair.

    Returns (deduped_pairs, label_overrides) where label_overrides maps
    primary suffix → combined display label (only populated when ≥2 entries
    share a SMILES).
    """
    seen: dict[str, str] = {}     # smiles → primary suf
    label_groups: dict[str, list] = {}
    deduped: list = []

    for suf, fc, wc in pairs:
        smi = smiles_map.get(suf)
        if smi and smi in seen:
            label_groups[seen[smi]].append(_display(fc or wc or suf))
        else:
            deduped.append((suf, fc, wc))
            label_groups[suf] = [_display(fc or wc or suf)]
            if smi:
                seen[smi] = suf

    label_overrides = {
        suf: " / ".join(names)
        for suf, names in label_groups.items()
        if len(names) > 1
    }
    return deduped, label_overrides


def _get_pairs(df: pd.DataFrame):
    """[(suffix, masst_col, wd_col), ...] in column order."""
    flex   = [c for c in df.columns if c.startswith("masstFlexibleMatch_")]
    wd_map = {c[3:]: c for c in df.columns if c.startswith("wd_")}
    pairs, seen = [], set()
    for fc in flex:
        suf = fc[len("masstFlexibleMatch_"):]
        if suf in seen:
            continue
        seen.add(suf)
        pairs.append((suf, fc, wd_map.get(suf)))
    return pairs


# ── PhyloPic helpers ─────────────────────────────────────────────────────────

_PHYLOPIC_TAX_LEVELS = ['NCBIKingdom', 'NCBIPhylum', 'NCBIClass', 'NCBIOrder',
                        'NCBIFamily', 'NCBIGenus', 'NCBISpecies']
_LEVEL_DISPLAY = {
    'NCBISpecies': 'Species', 'NCBIGenus': 'Genus', 'NCBIFamily': 'Family',
    'NCBIOrder': 'Order', 'NCBIClass': 'Class', 'NCBIPhylum': 'Phylum',
    'NCBIKingdom': 'Kingdom',
}

# Specificity ordering: a match at level L only counts as evidence at resolution L.
# Used to avoid crediting kingdom-level MASST hits when evaluating family enrichment.
_TAX_FINENESS: dict[str, int] = {
    "kingdom": 0, "phylum": 1, "class": 2, "order": 3,
    "family": 4, "genus": 5, "species": 6, "subspecies": 7,
}
_PHYLOPIC_COL_TO_FINENESS: dict[str, int] = {
    "NCBIKingdom": 0, "NCBIPhylum": 1, "NCBIClass": 2, "NCBIOrder": 3,
    "NCBIFamily": 4, "NCBIGenus": 5, "NCBISpecies": 6,
}

# Maximum level index (into _PHYLOPIC_TAX_LEVELS) for decomposition / enrichment per kingdom.
# Kingdoms not listed here use the full range (NCBISpecies = index 6).
# Bacteria and fungi have too much taxonomic noise below family to be useful.
_KINGDOM_MAX_LV_IDX: dict[str, int] = {
    "bacteria":       4,   # NCBIFamily
    "bacillati":      4,
    "pseudomonadati": 4,
    "fusobacteriati": 4,
    "fungi":          4,
}
_KINGDOM_MIN_SAMPLES = 10   # kingdoms with fewer total tree leaves stay at kingdom level

# Curated PhyloPic lookup overrides for broad / commonly misidentified taxa.
# Keys are lowercase taxon names as they appear in the data; values are the
# search term sent to the PhyloPic autocomplete API.
_PHYLOPIC_NAME_OVERRIDES: dict[str, str] = {
    "animalia":       "Vertebrata",
    "plantae":        "arabidopsis",
    "fungi":          "Ascomycota",
    "bacteria":       "Bacteria",
    "bacillati":      "Bacteria",
    "pseudomonadati": "Pseudomonas",
    "chromista":      "Diatom",
    "protozoa":       "Amoeba",
    "fusobacteriati": "Fusobacterium",
}


_PUBLIC_DOMAIN_LICENSES = (
    "https://creativecommons.org/publicdomain/zero/1.0/",   # CC0
    "https://creativecommons.org/publicdomain/mark/1.0/",   # PDM
)

# Silhouettes are kept on disk, so a taxon is asked from PhyloPic once. The folder
# is PHYLOPIC_CACHE_DIR, else phylopic/ in the app's cache (STRUCTUREMASST_CACHE_DIR,
# else cache/ next to bin/), which docker-compose keeps on the host, so the cache
# survives rebuilding the container. The former cache in the home folder is not
# read: it was filled before the licence filter worked (see step 4 below).
_PHYLOPIC_CACHE_DIR = Path(
    os.environ.get("PHYLOPIC_CACHE_DIR")
    or Path(os.environ.get("STRUCTUREMASST_CACHE_DIR")
            or Path(__file__).resolve().parent.parent / "cache") / "phylopic"
)
# "PhyloPic has no public-domain silhouette for this taxon" is asked again after
# this long, as images are added over time; a failed request is never cached.
_PHYLOPIC_NONE_DAYS = 30
_PHYLOPIC_PARALLEL = 6


def _phylopic_cache_path(taxon_name: str, size: int) -> Path:
    slug = re.sub(r"[^\w]+", "_", taxon_name.lower()).strip("_")
    return _PHYLOPIC_CACHE_DIR / f"{slug}_{size}.b64"


def _cache_write(path: Path, data: str) -> None:
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
        tmp.write_text(data)
        os.replace(tmp, path)
    except OSError as exc:
        print(f"  PhyloPic cache write failed: {exc}")


def _cached(taxon_name: str, size: int):
    """(hit, image): hit is False when PhyloPic has to be asked."""
    path = _phylopic_cache_path(taxon_name, size)
    try:
        data = path.read_text().strip()
    except OSError:
        return False, None
    if data == "NONE":
        if time.time() - path.stat().st_mtime > _PHYLOPIC_NONE_DAYS * 86400:
            return False, None
        return True, None
    return True, data


def _public_domain(href) -> bool:
    h = str(href or "").strip().replace("http://", "https://")
    return (h if h.endswith("/") else h + "/") in _PUBLIC_DOMAIN_LICENSES


@lru_cache(maxsize=1)
def _phylopic_build(base: str) -> int:
    import requests as _req
    return _req.get(base, headers={"Accept": "application/json"}, timeout=8).json().get("build", 538)


def _fetch_phylopic_b64(taxon_name: str, size: int = 40) -> str | None:
    """Fetch a CC0/PDM PhyloPic silhouette. Returns base64 PNG or None if none available.

    Tries taxon_name first, then falls back to the genus (first word) if the
    species is not in PhyloPic. Only public-domain images are used (CC0 or the
    Public Domain Mark): PhyloPic is asked for those licences only, and the
    image's own licence is checked again before it is taken. Results are cached
    (see _PHYLOPIC_CACHE_DIR); 'NONE' records that PhyloPic answered and has no
    such image, and is asked again after _PHYLOPIC_NONE_DAYS.
    """
    hit, data = _cached(taxon_name, size)
    if hit:
        return data

    # Build list of names to try: specific name first, then genus if multi-word
    names_to_try = [taxon_name]
    parts = taxon_name.strip().split()
    if len(parts) > 1:
        names_to_try.append(parts[0])   # genus fallback

    # --- Fetch from API ---
    result: str | None = None
    failed = False
    try:
        import requests as _req
        base = "https://api.phylopic.org"
        hdrs = {"Accept": "application/json"}

        def get_json(url, **kw):
            r = _req.get(url, headers=hdrs, timeout=8, **kw)
            if r.status_code == 404:   # PhyloPic's answer when nothing matches
                return {}
            r.raise_for_status()
            return r.json()

        # 1. Get current build (shared across all name attempts)
        build = _phylopic_build(base)

        for attempt_name in names_to_try:
            # 2. Autocomplete → only accept an exact case-insensitive match.
            # Prefix matches (e.g. "Mino" → "minog morski" = sea lamprey) return
            # completely wrong taxa; fall back to the raw lowercase name instead.
            ac = get_json(f"{base}/autocomplete", params={"query": attempt_name}).get("matches", [])
            exact = next((m for m in ac if m.lower() == attempt_name.lower()), None)
            lookup = exact if exact else attempt_name.lower()

            # 3. Find node UUID
            nd = get_json(f"{base}/nodes", params={"filter_name": lookup, "build": build, "page": 0})
            node_hrefs = nd.get("_links", {}).get("items", [])
            if not node_hrefs:
                if attempt_name == names_to_try[-1]:
                    print(f"  PhyloPic '{taxon_name}': node not found — skipping")
                continue
            node_uuid = node_hrefs[0]["href"].split("/nodes/")[-1].split("?")[0]

            # 3b. Verify the returned node actually carries the queried name.
            # filter_name can return synonym nodes whose canonical name is
            # completely different; if our name isn't listed, the image is wrong.
            node_info = get_json(f"{base}/nodes/{node_uuid}", params={"build": build})
            node_names_lower = {
                n["text"].lower()
                for name_list in node_info.get("names", [])
                for n in name_list
            }
            if attempt_name.lower() not in node_names_lower:
                print(f"  PhyloPic '{attempt_name}': node name mismatch "
                      f"(got {sorted(node_names_lower)[:4]}) — skipping")
                continue

            # 4. A public-domain image: one whose licence asks for no attribution
            # (BY), forbids no commercial use (NC) and asks no sharing alike (SA) -
            # CC0 or the Public Domain Mark. PhyloPic ignores a `filter_license`
            # parameter, which the viewer used to send, and returned CC BY and
            # CC BY-SA images for it; these three flags are the filter it has.
            im = get_json(f"{base}/images", params={"filter_node": node_uuid, "build": build, "page": 0,
                                                    "filter_license_by": "false", "filter_license_nc": "false",
                                                    "filter_license_sa": "false"})
            items = im.get("_links", {}).get("items", [])
            img_uuid = items[0]["href"].split("/images/")[-1].split("?")[0] if items else None

            if img_uuid is None:
                if attempt_name == names_to_try[-1]:
                    print(f"  PhyloPic '{taxon_name}': no CC0/PDM image — skipping")
                continue

            # 5. Fetch thumbnail closest to requested size, once its own licence
            # says public domain too
            meta = get_json(f"{base}/images/{img_uuid}", params={"build": build})
            licence = meta.get("_links", {}).get("license", {}).get("href")
            if not _public_domain(licence):
                print(f"  PhyloPic '{attempt_name}': image licence {licence!r} is not public domain — skipping")
                continue
            thumbs = meta.get("_links", {}).get("thumbnailFiles", [])
            if thumbs:
                best = min(thumbs,
                           key=lambda t: abs(int(t["sizes"].split("x")[0]) - size))
                r_img = _req.get(best["href"], timeout=8)
                r_img.raise_for_status()
                result = base64.b64encode(r_img.content).decode()
                if attempt_name != taxon_name:
                    print(f"  PhyloPic '{taxon_name}': found via genus '{attempt_name}'")
                break   # success — stop trying fallbacks

    except Exception as exc:
        failed = True
        print(f"  PhyloPic '{taxon_name}': {exc} (not cached; asked again next time)")

    # --- Write to disk cache: an image, or PhyloPic's answer that it has none ---
    if result is not None or not failed:
        _cache_write(_phylopic_cache_path(taxon_name, size), result if result is not None else "NONE")

    return result


def _fetch_group_images(groups: list, size: int) -> None:
    """Every group's silhouette, several at a time (most come from the cache)."""
    def one(g):
        img = _fetch_phylopic_b64(g["lookup_name"], size=size)
        # If the specific lookup (e.g. a species name) has no PhyloPic entry,
        # fall back to the group label (e.g. the class name) which is more
        # likely to have a silhouette.
        if img is None and g["lookup_name"].lower() != g["label"].lower():
            print(f"    '{g['lookup_name']}' → falling back to group label '{g['label']}'")
            img = _fetch_phylopic_b64(g["label"], size=size)
        return img or ""

    with ThreadPoolExecutor(max_workers=_PHYLOPIC_PARALLEL) as pool:
        for g, img in zip(groups, pool.map(one, groups)):
            g["img"] = img


def _select_phylopic_groups(df: pd.DataFrame, leaf_names: list,
                             leaf_hits: list, n_max: int = 20) -> list:
    """
    Pick ≤ n_max taxonomic groups to annotate with PhyloPic silhouettes.

    Algorithm:
      1. For every MASST-hit leaf, create an initial silhouette at the level
         matching the MASST specificity of that hit (kingdom→kingdom,
         family→family, leaf-level→species/subspecies).  Skip kingdoms with
         < 20 leaves in the tree.
      2. For each silhouette, try to move it to the next coarser level as long
         as ≥ 50% of all leaves in that coarser group have any MASST hit.
      3. Deduplicate — many individual groups converge to the same taxon.
      4. If the count still exceeds n_max, repeatedly find the merge that moves
         one silhouette one level coarser and introduces the smallest fraction
         of non-hit leaves (relative to the new group's total leaves).  Prefer
         merges that immediately combine with an existing silhouette (count -1)
         over moves that only broaden an isolated group.  Repeat until ≤ n_max.

    Returns list of dicts:
      label       – group taxon name (for display)
      lookup_name – taxon name to use for PhyloPic API query
      leaves      – all leaf indices in this group (for Y-span)
      level       – human-readable rank label
    """
    _KINGDOM_MIN_LEAF = 20   # skip kingdoms with fewer total tree leaves
    _DENSITY_THRESHOLD = 0.80

    masst_hit_set = {i for i, hits in enumerate(leaf_hits) if any(h[1] for h in hits)}
    if not masst_hit_set:
        return []

    # ── Build OTT→taxonomy value dicts for each level ────────────────────────
    def _level_dict(level: str) -> dict:
        if level not in df.columns:
            return {}
        d: dict[str, str] = {}
        for k, v in df[level].items():
            s = str(v).strip()
            if s and s.lower() not in ("nan", "na", "none", ""):
                nk = _normalize_ott(str(k))
                if nk:
                    d[nk] = s
        return d

    ldicts = [_level_dict(lv) for lv in _PHYLOPIC_TAX_LEVELS]

    # ── Identify small kingdoms (< 20 tree leaves) ───────────────────────────
    king_ld = ldicts[0]
    kingdoms_all: dict[str, list] = {}
    for i, ott in enumerate(leaf_names):
        kv = king_ld.get(ott, "").strip()
        if kv:
            kingdoms_all.setdefault(kv, []).append(i)
    small_kingdoms: set[str] = {
        kv for kv, idxs in kingdoms_all.items() if len(idxs) < _KINGDOM_MIN_LEAF
    }

    # ── Precompute taxon→{all_leaves, hit_leaves} for each (lv_idx, taxon) ──
    # Excludes leaves from small kingdoms so density denominators stay clean.
    TaxInfo = dict  # {"all": list[int], "hits": list[int]}
    taxon_info: dict[tuple, TaxInfo] = {}
    for i, ott in enumerate(leaf_names):
        kg = king_ld.get(ott, "").strip()
        if kg in small_kingdoms:
            continue
        is_hit = i in masst_hit_set
        for lv_idx, lv_ld in enumerate(ldicts):
            taxon = lv_ld.get(ott, "").strip()
            if not taxon:
                continue
            key = (lv_idx, taxon)
            if key not in taxon_info:
                taxon_info[key] = {"all": [], "hits": []}
            taxon_info[key]["all"].append(i)
            if is_hit:
                taxon_info[key]["hits"].append(i)

    def _density(lv_idx: int, taxon: str) -> float:
        info = taxon_info.get((lv_idx, taxon))
        if not info or not info["all"]:
            return 0.0
        return len(info["hits"]) / len(info["all"])

    def _parent_taxon(leaf_idx: int, parent_lv: int) -> str | None:
        ott = leaf_names[leaf_idx]
        t = ldicts[parent_lv].get(ott, "").strip()
        return t if t and t.lower() not in ("nan", "na", "none", "") else None

    # ── Map MASST fineness → _PHYLOPIC_TAX_LEVELS index ──────────────────────
    # subspecies (7) collapses to species (6), the finest NCBI column we have.
    _fin_to_lvidx = {0: 0, 1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 7: 6}

    # ── Step 1: Initial silhouette per (lv_idx, taxon) ───────────────────────
    groups: set[tuple[int, str]] = set()   # (lv_idx, taxon_name)
    for i in masst_hit_set:
        ott = leaf_names[i]
        kg = king_ld.get(ott, "").strip()
        if kg in small_kingdoms:
            continue
        # Finest MASST level for this leaf
        best_f = max(
            (_TAX_FINENESS.get(h[1], -1) for h in leaf_hits[i] if h[1]),
            default=-1,
        )
        if best_f < 0:
            continue
        target_lv = _fin_to_lvidx[best_f]
        # Walk down from target_lv to find the finest level that has a valid taxon
        for lv in range(target_lv, -1, -1):
            t = ldicts[lv].get(ott, "").strip()
            if t and t.lower() not in ("nan", "na", "none", ""):
                groups.add((lv, t))
                break

    if not groups:
        return []

    # ── Step 2: Move each group coarser while parent ≥ 50 % hit density ──────
    # Additional stopping criteria per upward step:
    #   a) The parent must gain ≥ 20 % more MASST hits relative to the current
    #      group (e.g. 10 hits at family → order must add ≥ 2 hits).
    #   b) Exception to (a): if the parent adds ≥ 1 new hit AND the density
    #      does not drop by more than 5 pp, the move is still allowed.
    expanded: set[tuple[int, str]] = set()
    for lv_idx, taxon in groups:
        cur_lv, cur_tax = lv_idx, taxon
        while cur_lv > 0:
            info = taxon_info.get((cur_lv, cur_tax))
            if not info or not info["all"]:
                break
            parent_lv = cur_lv - 1
            pt = _parent_taxon(info["all"][0], parent_lv)
            if not pt:
                break
            pinfo = taxon_info.get((parent_lv, pt))
            if not pinfo or not pinfo["all"]:
                break

            # Check 1: density threshold
            cur_density = len(info["hits"]) / len(info["all"])
            par_density = len(pinfo["hits"]) / len(pinfo["all"])
            if par_density < _DENSITY_THRESHOLD:
                break

            # Check 2: coarsening must add ≥ 20 % more MASST hits
            cur_hits = len(info["hits"])
            new_hits = len(pinfo["hits"]) - cur_hits
            if new_hits < 0.20 * cur_hits:
                # Pass-through: parent covers exactly the same leaves (just a
                # higher-rank label for the same set) — always allow.
                same_leaves = len(pinfo["all"]) == len(info["all"])
                # Exception: ≥ 1 new hit and density drop ≤ 5 pp
                exc = new_hits >= 1 and (cur_density - par_density) <= 0.05
                if not same_leaves and not exc:
                    break

            # Check 3: when promoting to Kingdom, the current group must
            # account for ≥ 5 % of the Kingdom's hits — prevents a small
            # phylum from claiming a Kingdom whose density is driven almost
            # entirely by a sibling phylum (e.g. Mollusca free-riding on
            # Chordata's density within Animalia).
            if parent_lv == 0 and cur_hits < 0.05 * len(pinfo["hits"]):
                break

            cur_lv, cur_tax = parent_lv, pt
        expanded.add((cur_lv, cur_tax))

    groups = expanded

    # ── Step 3-4: Reduce to ≤ n_max by greedy upward merges ─────────────────
    # Each iteration picks the single move (current → parent) that introduces
    # the smallest non-hit fraction in the parent group, preferring moves that
    # immediately merge with an existing group (guaranteed count reduction).
    max_iters = len(groups) * (len(_PHYLOPIC_TAX_LEVELS) + 1)
    for _ in range(max_iters):
        if len(groups) <= n_max:
            break

        best: tuple | None = None
        best_reduces = False
        best_cost = float("inf")

        for lv_idx, taxon in list(groups):
            if lv_idx == 0:
                continue  # can't move kingdom higher
            info = taxon_info.get((lv_idx, taxon))
            if not info or not info["all"]:
                continue
            parent_lv = lv_idx - 1
            pt = _parent_taxon(info["all"][0], parent_lv)
            if not pt:
                continue
            pinfo = taxon_info.get((parent_lv, pt))
            if not pinfo or not pinfo["all"]:
                continue
            non_hit_frac = 1.0 - len(pinfo["hits"]) / len(pinfo["all"])
            reduces = (parent_lv, pt) in groups
            # Never create a new Kingdom-level group in step 4.  If a Kingdom
            # group is warranted it will already be present from step 1/2.
            # Allowing it here lets Chordata "prepare" an Animalia group that
            # small phyla then flood into via reduces=True (bypassing the
            # coverage check), which is exactly the over-promotion we want to
            # prevent.
            if not reduces and parent_lv == 0:
                continue
            # Prefer: (1) moves that reduce count, (2) lower non-hit fraction
            if (reduces and not best_reduces) or \
               (reduces == best_reduces and non_hit_frac < best_cost):
                best = (lv_idx, taxon, parent_lv, pt)
                best_reduces = reduces
                best_cost = non_hit_frac

        if best is None:
            break
        lv, tax, plv, pt = best
        groups.discard((lv, tax))
        groups.add((plv, pt))

    # ── Build result ──────────────────────────────────────────────────────────
    result = []
    for lv_idx, taxon in sorted(groups, key=lambda g: (g[0], g[1])):
        level_name = _PHYLOPIC_TAX_LEVELS[lv_idx]
        info = taxon_info.get((lv_idx, taxon), {})
        leaves = info.get("all") or info.get("hits") or []

        override = _PHYLOPIC_NAME_OVERRIDES.get(taxon.lower())
        lookup_name = override if override else taxon

        result.append({
            "label":       taxon,
            "lookup_name": lookup_name,
            "leaves":      leaves,
            "level":       _LEVEL_DISPLAY.get(level_name, level_name or ""),
            "lv_idx":      lv_idx,
        })

    # ── Remove nested groups ───────────────────────────────────────────────────
    # Group i is suppressed when either:
    #   (a) i is at a strictly finer taxonomic level AND shares at least one
    #       leaf with coarser group j  (handles NaN taxonomy rows via intersection
    #       rather than strict subset), OR
    #   (b) i's leaf-index range [min, max] is fully contained within j's range
    #       and j spans a strictly wider range — covers paraphylogenetic cases
    #       where an organism has NaN at the intermediate rank but still lands
    #       visually inside a broader group's bracket.
    if len(result) > 1:
        leaf_sets  = [frozenset(g["leaves"]) for g in result]
        idx_ranges = [(min(g["leaves"]), max(g["leaves"])) for g in result]
        to_remove: set[int] = set()
        for i in range(len(result)):
            if i in to_remove:
                continue
            for j in range(len(result)):
                if i == j or j in to_remove:
                    continue
                # (a) finer level shares leaves with coarser group
                if result[i]["lv_idx"] > result[j]["lv_idx"] and leaf_sets[i] & leaf_sets[j]:
                    to_remove.add(i)
                    break
                # (b) i's index range is strictly inside j's broader range
                min_i, max_i = idx_ranges[i]
                min_j, max_j = idx_ranges[j]
                if (max_j - min_j > max_i - min_i
                        and min_i >= min_j and max_i <= max_j):
                    to_remove.add(i)
                    break
        result = [g for i, g in enumerate(result) if i not in to_remove]

    # ── Family cap: ≤ 2 silhouettes per NCBIFamily when total ≥ 10 ────────────
    # Look up the NCBIFamily of each group via its first leaf.  Groups at Order
    # level or coarser (lv_idx ≤ 3) span many families so we don't cap them;
    # groups at Family, Genus or Species level that share a family are capped.
    _FAM_LV = 4   # index of NCBIFamily in _PHYLOPIC_TAX_LEVELS
    if len(result) >= 10:
        family_ld = ldicts[_FAM_LV]

        def _group_family(g: dict) -> str | None:
            if not g["leaves"]:
                return None
            ott = leaf_names[g["leaves"][0]]
            fam = family_ld.get(ott, "").strip()
            return fam if fam and fam.lower() not in ("nan", "na", "none", "") else None

        from collections import defaultdict
        fam_buckets: dict[str, list[int]] = defaultdict(list)
        for i, g in enumerate(result):
            fam = _group_family(g)
            if fam:
                fam_buckets[fam].append(i)

        cap_remove: set[int] = set()
        for fam, idxs in fam_buckets.items():
            if len(idxs) <= 2:
                continue
            # Keep the 2 coarsest (lowest lv_idx); ties broken by most leaves.
            ranked = sorted(idxs, key=lambda i: (result[i]["lv_idx"], -len(result[i]["leaves"])))
            for i in ranked[2:]:
                cap_remove.add(i)

        result = [g for i, g in enumerate(result) if i not in cap_remove]

    return result


# ── PNG heatmap ───────────────────────────────────────────────────────────────

def _val(v) -> str | None:
    if v is None or v is pd.NA:
        return None
    if isinstance(v, float) and math.isnan(v):
        return None
    s = str(v).strip()
    return None if s in ("", "nan", "NA", "no_data", "<NA>") else s.lower()


def _build_png(leaf_names: list, df: pd.DataFrame, pairs: list,
               row_h: float, cell_w: int,
               strip1_w: int, strip2_w: int,
               strip1_col: str, strip2_col: str,
               strip1_hex_map: dict, strip1_rare: set, strip1_def_hex: str,
               strip2_hex_map: dict, strip2_rare: set, strip2_def_hex: str,
               display_h: int | None = None,
               col_gap: int = 2, strip_gap: int = 0,
               # legacy compat (ignored when strip* args supplied)
               king_w: int = 0, class_w: int = 0,
               class_hex_map: dict | None = None, rare_classes: set | None = None,
               ) -> tuple[bytes, int, int]:
    """
    Returns (png_bytes, total_pixel_width, display_height_px).
    Builds at 1 px/row internally, then resizes with NEAREST (no blending).
    Nearest-neighbour picks the exact source leaf for each output row, so
    there is no colour bleed between adjacent leaves.

    Column layout: [strip1 | strip2 | mol_1_masst | mol_1_wd | ...]
    """
    total_w  = strip1_w + strip_gap + strip2_w + strip_gap + len(pairs) * (cell_w * 2 + col_gap)
    n_leaves = len(leaf_names)
    img      = np.full((n_leaves, total_w, 3), 255, dtype=np.uint8)

    in_meta   = set(df.index)
    s1_dict   = df[strip1_col].to_dict() if strip1_col and strip1_col in df.columns else {}
    s2_dict   = df[strip2_col].to_dict() if strip2_col and strip2_col in df.columns else {}
    ms_dicts  = {fc: df[fc].to_dict() for _, fc, _ in pairs if fc and fc in df.columns}
    wd_dicts  = {wc: df[wc].to_dict() for _, _, wc in pairs if wc and wc in df.columns}

    s1_rgb_map = {k.lower(): _h2rgb(v) for k, v in strip1_hex_map.items()}
    s1_rgb_def = _h2rgb(strip1_def_hex)
    s2_rgb_map = {k.lower(): _h2rgb(v) for k, v in strip2_hex_map.items()}
    s2_rgb_def = _h2rgb(strip2_def_hex)

    for i, ott in enumerate(leaf_names):
        if ott not in in_meta:
            img[i] = _LGRAY
            continue

        sv1 = _val(s1_dict.get(ott))
        img[i, 0:strip1_w] = s1_rgb_map.get((sv1 or "").lower(), s1_rgb_def)

        sv2 = _val(s2_dict.get(ott))
        if sv2 and sv2.lower() not in strip2_rare:
            s2_color = s2_rgb_map.get(sv2.lower(), s2_rgb_def)
        else:
            s2_color = s2_rgb_def
        img[i, strip1_w + strip_gap:strip1_w + strip_gap + strip2_w] = s2_color

        for j, (_, fc, wc) in enumerate(pairs):
            x0 = strip1_w + strip_gap + strip2_w + strip_gap + j * (cell_w * 2 + col_gap)

            mv = _val(ms_dicts.get(fc, {}).get(ott)) if fc else None
            if mv and mv in _MS_RGB:
                img[i, x0:x0 + cell_w] = _MS_RGB[mv]

            wv = _val(wd_dicts.get(wc, {}).get(ott)) if wc else None
            if wv and wv in _WD_RGB:
                img[i, x0 + cell_w:x0 + cell_w * 2] = _WD_RGB[wv]

    if display_h is None:
        display_h = max(1, round(n_leaves * row_h))
    display_h = max(1, display_h)

    if display_h >= n_leaves:
        # Upscale: NEAREST — each leaf expands cleanly, no blending needed
        pil_img = Image.fromarray(img, "RGB")
        if display_h != n_leaves:
            pil_img = pil_img.resize((total_w, display_h), Image.NEAREST)
    else:
        # Downscale: for each output row collect all contributing input rows and
        # pick the darkest pixel per column (lowest RGB sum = most colourful hit).
        # This preserves real hits rather than silently dropping leaves that
        # happen to fall between NEAREST sample points.
        out_img = np.full((display_h, total_w, 3), 255, dtype=np.uint8)
        col_idx = np.arange(total_w)
        for out_y in range(display_h):
            in_start = int(out_y * n_leaves / display_h)
            in_end   = max(in_start + 1,
                           int(math.ceil((out_y + 1) * n_leaves / display_h)))
            in_end   = min(in_end, n_leaves)
            chunk    = img[in_start:in_end]              # (k, W, 3)
            best     = chunk.sum(axis=2).argmin(axis=0)  # (W,) — darkest row per column
            out_img[out_y] = chunk[best, col_idx]
        pil_img = Image.fromarray(out_img, "RGB")

    buf = io.BytesIO()
    pil_img.save(buf, "PNG", compress_level=6)
    return buf.getvalue(), total_w, display_h


# ── Column-header SVG ─────────────────────────────────────────────────────────

def _header_svg(pairs: list, cell_w: int,
                strip1_w: int, strip2_w: int,
                strip1_label: str, strip2_label: str,
                header_h: int, img_w: int,
                mol_imgs: dict | None = None,
                label_overrides: dict | None = None,
                col_gap: int = 2,
                font_sz: int = 9,
                strip_gap: int = 0,
                # legacy compat
                king_w: int = 0, class_w: int = 0,
                ) -> str:
    """
    mol_imgs: dict suffix → base64 PNG string, rendered at 2*cell_w wide.
    Images are placed in the top portion of the header; text labels rotate
    up from the bottom; colour squares sit at the very bottom edge.
    """
    els = []
    mol_img_w   = cell_w * 2 + col_gap
    sq_reserved = 12                       # pixels at the bottom for colour squares
    img_h       = max(10, header_h // 3)  # height of molecule image strip
    img_top     = header_h - sq_reserved - img_h   # images sit just above the squares
    label_y     = img_top - 6             # text anchor; labels rotate upward from here

    # ── rotated text labels (anchored above the image strip) ─────────────
    def label(x_center, text, color="#333333"):
        safe = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        return (
            f'<text transform="translate({x_center},{label_y}) rotate(-90)" '
            f'text-anchor="start" dominant-baseline="middle" '
            f'font-size="{font_sz}" font-family="sans-serif" fill="{color}">{safe}</text>'
        )

    els.append(label(strip1_w / 2, strip1_label))
    if strip2_w > 0:
        els.append(label(strip1_w + strip_gap + strip2_w / 2, strip2_label))

    for j, (suf, fc, wc) in enumerate(pairs):
        cx   = strip1_w + strip_gap + strip2_w + strip_gap + j * (cell_w * 2 + col_gap) + cell_w
        name = (label_overrides or {}).get(suf) or _display(fc or wc or suf)
        els.append(label(cx, name))

    # ── molecule structure images (below labels, above squares) ──────────
    if mol_imgs:
        for j, (suf, _, _) in enumerate(pairs):
            b64 = mol_imgs.get(suf)
            if not b64:
                continue
            x = strip1_w + strip_gap + strip2_w + strip_gap + j * (cell_w * 2 + col_gap)
            els.append(
                f'<image href="data:image/png;base64,{b64}" '
                f'x="{x}" y="{img_top}" width="{mol_img_w}" height="{img_h}" '
                f'preserveAspectRatio="xMidYMid meet"/>'
            )

    # ── coloured squares at bottom edge ───────────────────────────────────
    for j in range(len(pairs)):
        xm = strip1_w + strip_gap + strip2_w + strip_gap + j * (cell_w * 2 + col_gap) + cell_w // 2
        xw = xm + cell_w
        for xpos, col in ((xm, "#cc0000"), (xw, "#0000cc")):
            els.append(
                f'<rect x="{xpos - 3}" y="{header_h - 5}" '
                f'width="6" height="4" fill="{col}" rx="1"/>'
            )

    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'width="{img_w}" height="{header_h}" '
        f'style="display:block;overflow:visible;">'
        + "".join(els)
        + "</svg>"
    )


# ── Legend ────────────────────────────────────────────────────────────────────

def _legend_html(strip1_hex_map: dict, strip1_label: str, strip1_rare: set | None = None,
                 strip2_hex_map: dict | None = None, strip2_label: str = "",
                 strip2_rare: set | None = None, strip2_def_hex: str = _CLASS_DEFAULT_HEX,
                 present_kingdoms: set | None = None,
                 # legacy compat
                 class_hex_map: dict | None = None, rare_classes: set | None = None,
                 ) -> str:
    def swatches(hexd, attr):
        return "".join(
            f'<div class="lr" {attr}="{k}"><div class="sw" style="background:{hexd[k]}"></div>'
            f'<span>{k}</span></div>'
            for k in ("subspecies", "species", "genus", "family", "order", "class")
            if k in hexd
        )

    def strip_rows(hex_map, attr, rare, def_hex, max_items=15):
        items = sorted(hex_map.items())[:max_items]
        more  = len(hex_map) - len(items)
        rows  = "".join(
            f'<div class="lr" {attr}="{k.lower()}"><div class="sw" style="background:{v}"></div>'
            f'<span>{k.capitalize() if len(k) < 20 else k}</span></div>'
            for k, v in items
        )
        if more > 0:
            rows += f'<div class="lr"><span style="color:#999">+{more} more…</span></div>'
        if rare:
            rows += (
                f'<div class="lr" {attr}="__other__"><div class="sw" style="background:{def_hex};'
                f'border:1px solid #aaa"></div><span>Other (&lt;4 leaves)</span></div>'
            )
        return rows

    # Filter strip1 if it is the kingdom strip and present_kingdoms is given
    if strip1_hex_map is _KINGDOM_HEX or set(strip1_hex_map.keys()) == set(_KINGDOM_HEX.keys()):
        s1_filtered = {k: v for k, v in strip1_hex_map.items()
                       if present_kingdoms is None or k in present_kingdoms}
    else:
        s1_filtered = strip1_hex_map

    s1_rows = strip_rows(s1_filtered, 'data-leg-s1', strip1_rare or set(),
                         _KINGDOM_DEFAULT_HEX if not strip1_rare else _CLASS_DEFAULT_HEX)
    s1_section = f'<b data-leg-hdr="s1">{strip1_label}</b>{s1_rows}' if s1_rows else ""

    s2_section = ""
    if strip2_hex_map is not None:
        s2_rows = strip_rows(strip2_hex_map, 'data-leg-s2', strip2_rare or set(), strip2_def_hex)
        if s2_rows:
            s2_section = f'<b data-leg-hdr="s2">{strip2_label}</b>{s2_rows}'

    return f"""<div id="leg">
  <b data-leg-hdr="masst">MASST hit (red)</b>{swatches(_MASST_HEX, 'data-leg-masst')}
  <b data-leg-hdr="wd">Wikidata (blue)</b>{swatches(_WD_HEX, 'data-leg-wd')}
  <div id="leg-s1-section">{s1_section}</div>
  <div id="leg-s2-section">{s2_section}</div>
  <div class="lr" style="margin-top:4px">
    <div class="sw" style="background:#eeeeee;border:1px solid #aaa"></div>
    <span>not in data</span>
  </div>
</div>"""


# ── HTML template ─────────────────────────────────────────────────────────────
# The page is bin/assets/tree_viewer.html, which the server fills as well
# (src/lifemasst/tree_viewer.rs); __NAME__ marks where the value `name` goes.

_TEMPLATE = Path(__file__).resolve().parent / "assets" / "tree_viewer.html"


def _fill(template: str, values: dict) -> str:
    """The template with each __NAME__ replaced by values["name"] (in one pass,
    so that no value is read for markers)."""
    def one(m):
        key = m.group(1).lower()
        return str(values[key]) if key in values else m.group(0)
    return re.sub(r"__([A-Z][A-Z0-9_]*?)__", one, template)


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Generate MetaboTree HTML heatmap")
    ap.add_argument("--metadata",      required=True,  help="merged_metadata.tsv")
    ap.add_argument("--tree",          required=True,  help="labelled_supertree_subset_prepped.nwk")
    ap.add_argument("--molecules",     default=None,
                    help="structuremasst_input_unique.tsv: the SMILES source, and "
                         "the order the molecules appear in on the tree")
    ap.add_argument("--output",        default="tree_heatmap.html")
    ap.add_argument("--row-height",    type=float, default=0.45, dest="row_h",    metavar="PX")
    ap.add_argument("--cell-width",    type=int,   default=10,   dest="cell_w",   metavar="PX")
    ap.add_argument("--tree-width",    type=int,   default=2000, dest="tree_w",   metavar="PX")
    ap.add_argument("--strip1",        default="NCBIKingdom", dest="strip1",
                    help="Column for the first (leftmost) lineage colour strip (default: NCBIKingdom)")
    ap.add_argument("--strip2",        default="NCBIClass",   dest="strip2",
                    help="Column for the second lineage colour strip (default: NCBIClass)")
    ap.add_argument("--kingdom-width", type=int,   default=15,   dest="strip1_w", metavar="PX")
    ap.add_argument("--class-width",   type=int,   default=15,   dest="strip2_w", metavar="PX")
    ap.add_argument("--header-height", type=int,   default=200,  dest="header_h", metavar="PX")
    ap.add_argument("--min-hits",      type=int,   default=0,    dest="min_hits",
                    help="Prune leaves with fewer hits (0 = keep all)")
    ap.add_argument("--kingdom",       default=None,
                    help="Filter to one NCBIKingdom, e.g. --kingdom animalia")
    ap.add_argument("--min-specificity", default="", dest="min_specificity",
                    choices=["", "subspecies", "species", "genus", "family", "order", "class", "phylum", "kingdom"],
                    help="Only retain flexible MASST matches at this taxonomic level or finer.")
    ap.add_argument("--sampling", default=None,
                    help="JSON with ReDU's files per tree tip and the files each molecule was matched in "
                         "({level, files, matched}, as the web server makes it), for the page's "
                         "'matched in 3 of 120 files of this species'")
    ap.add_argument("--data-note", default="", dest="data_note",
                    help="how current Wikidata and ReDU are, for the legend")
    ap.add_argument("--file-stem", default=None, dest="file_stem",
                    help="name (without extension) of the SVG, PNG and HTML the page saves "
                         "(default: lifemasst_<tree file name>)")
    ap.add_argument("--strictness", default=None,
                    help="JSON from the LifeMASST step: the score and matching peaks behind each "
                         "MASST hit, for the page's strictness sliders")
    args = ap.parse_args()

    # the matches behind each MASST hit, per level, so the page's sliders can
    # filter by score and matching peaks without building the page again
    strict, strict_nodes = None, {}
    if args.strictness and os.path.exists(args.strictness):
        try:
            with open(args.strictness, encoding="utf-8") as fh:
                strict = json.load(fh)
        except (OSError, ValueError) as e:
            print(f"  strictness data not read: {e}")
    if strict:
        strict_nodes = {_normalize_ott(str(k)): v for k, v in (strict.get("nodes") or {}).items()}
    strict_min_fin = _TAX_FINENESS.get(args.min_specificity.lower(), 0) if args.min_specificity else 0

    # ── metadata ──────────────────────────────────────────────────────────────
    print("Loading metadata …")
    df_full = pd.read_csv(args.metadata, sep="\t", low_memory=False, index_col=0)
    print(f"  {len(df_full):,} rows loaded")

    if args.min_specificity:
        _min_fin = _TAX_FINENESS.get(args.min_specificity.lower(), 0)
        _flex_cols = [c for c in df_full.columns if c.startswith("masstFlexibleMatch_")]
        for _col in _flex_cols:
            df_full[_col] = df_full[_col].where(
                df_full[_col].map(
                    lambda v: _TAX_FINENESS.get(str(v).strip().lower(), -1) >= _min_fin
                              if pd.notna(v) else False
                ),
                other=pd.NA,
            )
        print(f"  Applied min_specificity={args.min_specificity!r} to {len(_flex_cols)} columns")

    # keep_ids for the full tree (all kingdoms) — used to set reference height
    hit_cols_all = [c for c in df_full.columns
                    if c.startswith("masstFlexibleMatch_") or c.startswith("wd_")]
    if args.min_hits > 0 and hit_cols_all:
        keep_ids_all = {_normalize_ott(str(x))
                        for x in df_full.index[df_full[hit_cols_all].notna().any(axis=1)]}
    else:
        keep_ids_all = {_normalize_ott(str(x)) for x in df_full.index}

    # kingdom-filtered working df
    if args.kingdom:
        df = df_full[df_full["NCBIKingdom"].str.lower() == args.kingdom.lower()].copy()
        print(f"  Filtered to NCBIKingdom={args.kingdom}: {len(df):,} rows")
        keep_ids_kingdom = {_normalize_ott(str(x)) for x in df.index}
    else:
        df = df_full
        keep_ids_kingdom = None

    pairs = _get_pairs(df_full)   # pair list from full dataset so all molecules appear
    print(f"  {len(pairs)} molecule pairs found")

    ordered = _order_from_molecules(pairs, args.molecules)
    if ordered is not None:
        pairs = ordered
        print("  Molecules ordered as listed in the input file")
    else:
        # no input file to take an order from - fall back to grouping molecules
        # that hit the same animals
        print("  Reordering molecules by Animalia MASST similarity …")
        pairs = _reorder_by_animalia(df_full, pairs)

    strip1_hex_map, strip1_rare, strip1_def_hex = _build_strip_colormap(df, args.strip1)
    strip2_hex_map, strip2_rare, strip2_def_hex = _build_strip_colormap(df, args.strip2)
    print(f"  Strip1 ({args.strip1}): {len(strip1_hex_map)} values")
    print(f"  Strip2 ({args.strip2}): {len(strip2_hex_map)} common + {len(strip2_rare)} rare")

    # kingdoms present — used only for legend filtering when strip1 is NCBIKingdom
    if args.strip1 == "NCBIKingdom" and "NCBIKingdom" in df.columns:
        present_kingdoms = {str(v).lower() for v in df["NCBIKingdom"].dropna().unique()}
    else:
        present_kingdoms = None

    # Leaf label map: use the finest available taxonomic name for each OTT.
    # Build from coarse→fine so finer names overwrite coarser ones.
    _FINEST_NAME_COLS = [
        "NCBIKingdom", "NCBIPhylum", "NCBIClass", "NCBIOrder",
        "NCBIFamily", "NCBIGenus", "NCBISpecies",
    ]
    name_map: dict[str, str] = {}
    for _col in _FINEST_NAME_COLS:
        if _col not in df.columns:
            continue
        for _raw_ott, _raw_v in df[_col].items():
            _v = str(_raw_v).strip()
            if _v and _v.lower() not in ("nan", "na", "none", ""):
                name_map[_normalize_ott(str(_raw_ott))] = _v

    # Disambiguate any duplicate labels by appending the OTT ID
    _label_count: dict[str, int] = {}
    for _lbl in name_map.values():
        _label_count[_lbl] = _label_count.get(_lbl, 0) + 1
    _dupes = {_lbl for _lbl, _cnt in _label_count.items() if _cnt > 1}
    if _dupes:
        name_map = {
            ott: (f"{lbl} [{ott}]" if lbl in _dupes else lbl)
            for ott, lbl in name_map.items()
        }

    # ── molecule structure images ──────────────────────────────────────────────
    print("Loading SMILES for molecule images …")
    smiles_map = _load_smiles_map(args.metadata, args.molecules)

    # Deduplicate pairs that share the same SMILES
    pairs, label_overrides = _dedup_pairs_by_smiles(pairs, smiles_map)
    if label_overrides:
        print(f"  Deduplicated {len(label_overrides)} molecule group(s) with identical SMILES:")
        for suf, lbl in label_overrides.items():
            print(f"    {lbl}")

    # ── Auto-size column width and header based on number of pairs ───────────
    n_pairs = len(pairs)
    if args.cell_w == 10 and n_pairs > 0:
        # Target ~600 px total data width; stride = 2*cell_w + COL_GAP(2)
        auto_cw = max(10, min(60, (600 // n_pairs - 2) // 2))
        args.cell_w = max(10, (auto_cw // 5) * 5 or auto_cw)
        print(f"  Auto cell width: {args.cell_w} px  ({n_pairs} pairs)")

    font_sz = max(9, min(18, args.cell_w))
    max_label_chars = max(
        (len(label_overrides.get(suf) or _display(fc or wc or suf))
         for suf, fc, wc in pairs),
        default=10,
    )
    min_hdr = int(max_label_chars * font_sz * 0.62) + 70
    args.header_h = max(150, min_hdr)

    mol_img_w  = args.cell_w * 2
    mol_img_h  = max(10, args.header_h // 3)   # matches img_h in _header_svg
    mol_imgs   = _render_mol_images(smiles_map, pairs, mol_img_w, mol_img_h)

    # ── tree ──────────────────────────────────────────────────────────────────
    print("Parsing tree …")
    tree  = Phylo.read(args.tree, "newick")
    n_raw = len(tree.get_terminals())
    print(f"  {n_raw:,} leaves in raw tree")

    # First prune: retain all hit leaves PLUS (when a kingdom is requested) all
    # kingdom leaves regardless of hits, so the default view shows the full kingdom.
    keep_ids_for_tree = keep_ids_all | keep_ids_kingdom if keep_ids_kingdom else keep_ids_all
    print("  Pruning tree …")
    tree = _prune(tree, keep_ids_for_tree)
    n_all_leaves = len(tree.get_terminals())
    print(f"  {n_all_leaves:,} leaves retained (reference for height)")

    # Second prune: further filter to the requested kingdom
    if keep_ids_kingdom is not None:
        tree = _prune(tree, keep_ids_kingdom)
        print(f"  {len(tree.get_terminals()):,} leaves after kingdom filter")

    print("  Ladderizing …")
    tree = _ladderize(tree)

    print("  Computing layout …")
    leaf_names, x_map, y_map, max_x = _layout(tree)
    n_leaves = len(leaf_names)
    print(f"  {n_leaves:,} leaves · max depth {max_x:.4f}")

    # display_h is based on n_all_leaves so kingdom views fill the same vertical space.
    # Enforce a minimum of tree_w // 3 so that small trees (e.g. a plant-only tree
    # with few leaves) are not rendered as an extremely flat strip — the tree width
    # is fixed at 2000 px but the height would otherwise be only n_leaves * 0.45 px.
    display_h = max(1, round(n_all_leaves * args.row_h))
    min_display_h = args.tree_w // 2
    if display_h < min_display_h:
        display_h = min_display_h
        print(f"  Display height: {display_h} px  (raised to tree_w/2 minimum; {n_all_leaves} ref leaves)")
    else:
        print(f"  Display height: {display_h} px  ({n_all_leaves} ref leaves × {args.row_h} px/leaf)")

    # ── Layout constants ──────────────────────────────────────────────────────
    SPACER_W  = 40
    PHYLO_W   = 120
    COL_GAP   = 4
    STRIP_GAP = 3

    # ── heatmap PNG ───────────────────────────────────────────────────────────
    _png_strip_kwargs = dict(
        strip1_w=args.strip1_w, strip2_w=args.strip2_w,
        strip1_col=args.strip1, strip2_col=args.strip2,
        strip1_hex_map=strip1_hex_map, strip1_rare=strip1_rare, strip1_def_hex=strip1_def_hex,
        strip2_hex_map=strip2_hex_map, strip2_rare=strip2_rare, strip2_def_hex=strip2_def_hex,
        col_gap=COL_GAP, strip_gap=STRIP_GAP,
    )
    print("Building PNG heatmap …")
    png_bytes, img_w, img_h = _build_png(
        leaf_names, df, pairs,
        row_h=args.row_h, cell_w=args.cell_w,
        display_h=display_h,
        **_png_strip_kwargs,
    )
    png_b64 = base64.b64encode(png_bytes).decode()
    print(f"  {img_w}×{img_h} px  ({len(png_bytes) // 1024} KB PNG)")

    # ── leaf metadata + hit data for JS click handler ─────────────────────────
    # All available NCBI taxonomy levels (ordered coarse→fine)
    _NCBI_LEVEL_DEFS = [
        ("NCBIKingdom", "k", "Kingdom"),
        ("NCBIPhylum",  "p", "Phylum"),
        ("NCBIClass",   "c", "Class"),
        ("NCBIOrder",   "o", "Order"),
        ("NCBIFamily",  "f", "Family"),
        ("NCBIGenus",   "g", "Genus"),
        ("NCBISpecies", "s", "Species"),
    ]
    avail_levels  = [(col, sh, lbl) for col, sh, lbl in _NCBI_LEVEL_DEFS if col in df.columns]
    ncbi_dicts_js = {sh: df[col].to_dict() for col, sh, _ in avail_levels}

    # Strip column dictionaries for JS (keyed by OTT)
    _s1_dict_js = df[args.strip1].to_dict() if args.strip1 in df.columns else {}
    _s2_dict_js = df[args.strip2].to_dict() if args.strip2 in df.columns else {}

    leaf_meta = [
        dict(
            {sh: str(ncbi_dicts_js[sh].get(ott, "") or "") for _, sh, _ in avail_levels},
            ott=ott,   # OTT ID needed for LEAF_HIT_COLORS lookup in JS
            s1=str(_s1_dict_js.get(ott, "") or ""),
            s2=str(_s2_dict_js.get(ott, "") or ""),
        )
        for ott in leaf_names
    ]
    leaves_json      = json.dumps(leaf_meta, ensure_ascii=False)
    ncbi_levels_json = json.dumps([[sh, lbl] for _, sh, lbl in avail_levels], ensure_ascii=False)
    pairs_json       = json.dumps(
        [{"l": label_overrides.get(suf) or _display(fc or wc or suf)} for suf, fc, wc in pairs],
        ensure_ascii=False,
    )

    # sparse hit list per leaf: [[pair_idx, masst_level|null, wd_level|null, top_taxa|""], ...]
    ms_dicts_js = {fc: df[fc].to_dict() for _, fc, _ in pairs if fc and fc in df.columns}
    wd_dicts_js = {wc: df[wc].to_dict() for _, _, wc in pairs if wc and wc in df.columns}
    tt_dicts_js = {suf: df[f"masstTopTaxa_{suf}"].to_dict()
                   for suf, fc, _ in pairs if fc and f"masstTopTaxa_{suf}" in df.columns}
    leaf_hits = []
    for ott in leaf_names:
        hits = []
        for j, (suf, fc, wc) in enumerate(pairs):
            mv = _val(ms_dicts_js.get(fc, {}).get(ott)) if fc else None
            wv = _val(wd_dicts_js.get(wc, {}).get(ott)) if wc else None
            if mv or wv:
                _tt_raw = tt_dicts_js.get(suf, {}).get(ott) if suf in tt_dicts_js else None
                tt = ("" if (_tt_raw is None or str(_tt_raw) in ("nan", "None", "NA", "<NA>", ""))
                      else str(_tt_raw))
                # per level this hit can be painted at, the (score, peaks) that decide it
                fr = (strict_nodes.get(ott) or {}).get(suf) if (mv and strict_nodes) else None
                if fr and strict_min_fin:
                    fr = {lv: ps for lv, ps in fr.items() if _TAX_FINENESS.get(lv, -1) >= strict_min_fin}
                hits.append([j, mv, wv, tt, fr or None])
        leaf_hits.append(hits)
    leaf_hits_json = json.dumps(leaf_hits, ensure_ascii=False)

    # ReDU's files per tip and how many of them each molecule was matched in: the
    # web server works them out from ReDU and the matches; here only from a file
    # in the page's own form ({"level", "files", "matched"}), else left out
    sampling = None
    if args.sampling and os.path.exists(args.sampling):
        with open(args.sampling, encoding="utf-8") as fh:
            sampling = json.load(fh)
    sampling_json = json.dumps(sampling, ensure_ascii=False)
    thr_json = json.dumps({k: strict.get(k) for k in ("score", "sMin", "sMax", "pMin", "pMax")}
                          if (strict and strict_nodes) else None)

    # Per-leaf label fill color: orange=both, blue=WD-only,
    # MASST-only → finest match level color from _MASST_HEX
    _MASST_LEVEL_ORDER = ["subspecies", "species", "genus", "family",
                          "order", "class", "phylum", "kingdom"]
    leaf_hit_colors: dict[str, str] = {}
    for ott, hits in zip(leaf_names, leaf_hits):
        has_masst = any(h[1] for h in hits)
        has_wd    = any(h[2] for h in hits)
        if has_masst and has_wd:
            leaf_hit_colors[ott] = "#cc6600"
        elif has_masst:
            best = min(
                (h[1] for h in hits if h[1]),
                key=lambda lv: _MASST_LEVEL_ORDER.index(lv)
                               if lv in _MASST_LEVEL_ORDER else 99,
            )
            leaf_hit_colors[ott] = _MASST_HEX.get(best, "#cc0000")
        elif has_wd:
            leaf_hit_colors[ott] = "#0000cc"

    # popup-sized molecule images (square, separate from header renders)
    print("Rendering popup molecule images …")
    mol_imgs_popup = _render_mol_images(smiles_map, pairs,
                                        width=60, height=60, render_scale=4)
    mol_imgs_json  = json.dumps(
        [mol_imgs_popup.get(suf, "") for suf, _, _ in pairs],
        ensure_ascii=False,
    )

    # ── Label column width ────────────────────────────────────────────────────
    # Estimate space needed for leaf labels at the base font size so the
    # heatmap starts far enough right that labels don't overlap it.
    _row_px_tree = img_h / n_leaves if n_leaves > 0 else 1.0
    _font_sz_tree = max(2.0, min(6.0, _row_px_tree * 0.7))
    _max_label_chars = max((len(v) for v in name_map.values()), default=20) if name_map else 20
    LABEL_COL_W = max(80, int(_max_label_chars * _font_sz_tree * 0.62))

    # ── SVG tree ──────────────────────────────────────────────────────────────
    print("Building tree SVG …")
    tree_svg = _tree_svg(
        tree, x_map, y_map, max_x,
        args.tree_w, n_leaves, img_h,
        name_map=name_map,
        leaf_hit_colors=leaf_hit_colors,
        label_col_w=LABEL_COL_W,
    )

    # ── column headers ────────────────────────────────────────────────────────
    print("Building column headers …")
    header_svg = _header_svg(
        pairs, args.cell_w,
        strip1_w=args.strip1_w, strip2_w=args.strip2_w,
        strip1_label=args.strip1, strip2_label=args.strip2,
        header_h=args.header_h, img_w=img_w,
        mol_imgs=mol_imgs, label_overrides=label_overrides,
        col_gap=COL_GAP, font_sz=font_sz, strip_gap=STRIP_GAP,
    )
    header_svg2 = header_svg

    # ── Second heatmap — leaves clustered by MASST hit profile ───────────────
    print("Computing clustered leaf order …")
    clust_order = _cluster_leaf_order(leaf_names, df, pairs)
    clust_leaf_names = [leaf_names[i] for i in clust_order]
    print(f"  {len(clust_order)} leaves ordered")
    print("Building clustered PNG heatmap …")
    png2_bytes, _, _ = _build_png(
        clust_leaf_names, df, pairs,
        row_h=args.row_h, cell_w=args.cell_w,
        display_h=display_h,
        **_png_strip_kwargs,
    )
    png2_b64 = base64.b64encode(png2_bytes).decode()
    clust_order_json = json.dumps(clust_order)
    print(f"  {len(png2_bytes) // 1024} KB")

    # ── Tree JSON for client-side re-layout ──────────────────────────────────
    print("Building tree JSON for JS …")
    tree_data      = _tree_to_json(tree, x_map, max_x)
    tree_data_json = json.dumps(tree_data, ensure_ascii=False)
    name_arr_json  = json.dumps(
        [name_map.get(ott, "") for ott in leaf_names], ensure_ascii=False
    )
    print(f"  tree JSON: {len(tree_data_json) // 1024} KB")

    # ── Color maps for JS canvas rendering ───────────────────────────────────
    strip1_colors_json = json.dumps(
        {k.lower(): list(_h2rgb(v)) for k, v in strip1_hex_map.items()}
    )
    strip1_def_json    = json.dumps(list(_h2rgb(strip1_def_hex)))
    strip2_colors_json = json.dumps(
        {k.lower(): list(_h2rgb(v)) for k, v in strip2_hex_map.items()}
    )
    strip2_def_json    = json.dumps(list(_h2rgb(strip2_def_hex)))
    strip2_rare_json   = json.dumps(list(strip2_rare))
    strip1_label_json  = json.dumps(args.strip1)
    strip2_label_json  = json.dumps(args.strip2)

    # Precompute color maps for ALL available NCBI levels so the in-HTML dropdowns
    # can switch strips interactively without regenerating the file.
    _sh_by_col = {col: sh for col, sh, _ in avail_levels}
    _all_strip_maps: dict = {}
    for _col, _sh, _lbl in avail_levels:
        _hm, _rare, _def = _build_strip_colormap(df, _col)
        _all_strip_maps[_sh] = {
            "colors":    {k.lower(): list(_h2rgb(v)) for k, v in _hm.items()},
            "hexColors": {k.lower(): v for k, v in _hm.items()},
            "rare":      list(_rare),
            "def":       list(_h2rgb(_def)),
            "defHex":    _def,
            "label":     _col,
        }
    all_strip_maps_json   = json.dumps(_all_strip_maps, ensure_ascii=False)
    strip1_init_sh_json   = json.dumps(_sh_by_col.get(args.strip1, ""))
    strip2_init_sh_json   = json.dumps(_sh_by_col.get(args.strip2, ""))

    masst_colors_json    = json.dumps({k: list(v) for k, v in _MS_RGB.items()})
    wd_colors_json       = json.dumps({k: list(v) for k, v in _WD_RGB.items()})
    leaf_hit_colors_json = json.dumps(leaf_hit_colors, ensure_ascii=False)

    # ── PhyloPic silhouettes ─────────────────────────────────────────────────
    # Allow ~1 silhouette per 48 px of display height (44 px icon + 4 px gap),
    # so the column fills naturally without overcrowding.  Hard-cap at 80.
    _phys_n_max = max(20, img_h // 48)
    _n_max      = min(_phys_n_max, 80)
    print(f"Selecting PhyloPic groups (n_max={_n_max}) …")
    phylo_groups = _select_phylopic_groups(df, leaf_names, leaf_hits, n_max=_n_max)
    print(f"  {len(phylo_groups)} groups selected")
    sz = (PHYLO_W - 4) * 2
    _t_phylo = time.time()
    _fetch_group_images(phylo_groups, sz)
    print(f"  PhyloPic silhouettes for {len(phylo_groups)} groups in {time.time() - _t_phylo:.1f}s")

    # Deduplicate silhouettes — two groups that resolved to the same PhyloPic
    # image get the image cleared on the lower-priority duplicate so the visual
    # is distinct while the label + bracket still appear.
    _seen_imgs: set[str] = set()
    for g in phylo_groups:
        if g["img"]:
            if g["img"] in _seen_imgs:
                print(f"  Duplicate silhouette for '{g['label']}' — showing label only")
                g["img"] = ""
            else:
                _seen_imgs.add(g["img"])
    phylopic_json = json.dumps(
        [{"img": g["img"], "label": g["label"], "level": g.get("level", ""),
          "leaves": g["leaves"]}
         for g in phylo_groups if g["img"]],
        ensure_ascii=False,
    )

    # ── HTML ──────────────────────────────────────────────────────────────────
    print("Writing HTML …")
    html = _fill(_TEMPLATE.read_text(encoding="utf-8"), dict(
        header_h         = args.header_h,
        tree_w           = args.tree_w,
        tree_and_label_w = args.tree_w + LABEL_COL_W,
        content_w        = args.tree_w + LABEL_COL_W + PHYLO_W + img_w + SPACER_W + img_w,
        label_col_w      = LABEL_COL_W,
        content_h  = args.header_h + img_h,
        spacer_w   = SPACER_W,
        png2_b64   = png2_b64,
        clust_order_json = clust_order_json,
        tree_svg   = tree_svg,
        header_svg = header_svg,
        header_svg2 = header_svg2,
        png_b64    = png_b64,
        img_w      = img_w,
        img_h      = img_h,
        n_leaves   = n_leaves,
        strip1_w   = args.strip1_w,
        strip2_w   = args.strip2_w,
        strip1_label_json = strip1_label_json,
        strip2_label_json = strip2_label_json,
        cell_w     = args.cell_w,
        leaves_json      = leaves_json,
        ncbi_levels_json = ncbi_levels_json,
        pairs_json       = pairs_json,
        leaf_hits_json   = leaf_hits_json,
        mol_imgs_json    = mol_imgs_json,
        tree_data_json   = tree_data_json,
        name_arr_json    = name_arr_json,
        strip1_colors_json = strip1_colors_json,
        strip1_def_json    = strip1_def_json,
        strip2_colors_json = strip2_colors_json,
        strip2_def_json    = strip2_def_json,
        strip2_rare_json   = strip2_rare_json,
        all_strip_maps_json  = all_strip_maps_json,
        strip1_init_sh_json  = strip1_init_sh_json,
        strip2_init_sh_json  = strip2_init_sh_json,
        masst_colors_json    = masst_colors_json,
        wd_colors_json       = wd_colors_json,
        leaf_hit_colors_json = leaf_hit_colors_json,
        thr_json = thr_json,
        sampling_json = sampling_json,
        data_note_json = json.dumps(args.data_note, ensure_ascii=False),
        file_stem_json = json.dumps(args.file_stem or "lifemasst_" + Path(args.tree).stem, ensure_ascii=False),
        masst_hex_json = json.dumps(_MASST_HEX),
        phylo_w      = PHYLO_W,
        col_gap      = COL_GAP,
        strip_gap    = STRIP_GAP,
        phylopic_json = phylopic_json,
        legend         = _legend_html(
            strip1_hex_map=strip1_hex_map, strip1_label=args.strip1, strip1_rare=strip1_rare,
            strip2_hex_map=strip2_hex_map, strip2_label=args.strip2,
            strip2_rare=strip2_rare, strip2_def_hex=strip2_def_hex,
            present_kingdoms=present_kingdoms,
        ),
    ))
    Path(args.output).write_text(html, encoding="utf-8")
    print(f"Done → {args.output}")


if __name__ == "__main__":
    main()
