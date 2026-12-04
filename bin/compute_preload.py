"""
Imported once in the multiprocessing forkserver (see bin/compute_worker.py).

The heavy modules (RDKit, pandas) are imported here once and inherited
copy-on-write by every worker process forked from the forkserver.

The ReDU table and the class labels are not loaded here: the Rust server holds
them, once, for every search (src/redu.rs, src/records.rs). Only without a local
FASSTrecords database do the Python ops fall back to the remote API, and they
load what they need then; PRELOAD_REDU=1 loads the ReDU table up front for that case.
"""

import os

import bin.compute_ops as ops  # noqa: F401  (also imports RDKit/pandas)
import bin.run_masstRecords_queries  # noqa: F401

# What LifeMASST's tree viewer and plant map import, so a run does not start
# Python and import them again (each process inherits them from here).
for _mod in ("Bio.Phylo", "scipy.cluster.hierarchy", "scipy.spatial.distance", "PIL.Image",
             "geopandas", "folium", "branca.colormap", "rdkit.Chem.Draw"):
    try:
        __import__(_mod)
    except Exception as e:  # a missing package only matters when LifeMASST runs
        print(f"[INIT] could not preload {_mod}: {e}", flush=True)

if os.environ.get("PRELOAD_REDU", "0") == "1":
    try:
        ops.preload_redu_table()
    except Exception as e:  # keep serving; the table loads lazily instead
        print(f"[INIT] ReDU preload failed, continuing without it: {e}", flush=True)
