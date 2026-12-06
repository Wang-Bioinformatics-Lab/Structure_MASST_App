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

# RDKit's drawing, for the structures the server shows (LifeMASST's tree viewer
# and map of plant distributions are made by the server itself, src/lifemasst/,
# so Biopython, SciPy, geopandas and folium are not needed here)
for _mod in ("rdkit.Chem.Draw",):
    try:
        __import__(_mod)
    except Exception as e:
        print(f"[INIT] could not preload {_mod}: {e}", flush=True)

if os.environ.get("PRELOAD_REDU", "0") == "1":
    try:
        ops.preload_redu_table()
    except Exception as e:  # keep serving; the table loads lazily instead
        print(f"[INIT] ReDU preload failed, continuing without it: {e}", flush=True)
