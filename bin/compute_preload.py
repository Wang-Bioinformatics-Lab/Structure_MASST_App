"""
Imported once in the multiprocessing forkserver (see bin/compute_worker.py).

The heavy modules (RDKit, pandas) are imported here once and inherited
copy-on-write by every worker process forked from the forkserver.

The ReDU table and the class labels are not loaded here: the Rust server holds
them, once, for every search (src/redu.rs, src/records.rs). The FASSTrecords
database is not opened here either: a DuckDB connection does not survive a
fork, so each worker process opens its own when a search needs it.
"""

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
