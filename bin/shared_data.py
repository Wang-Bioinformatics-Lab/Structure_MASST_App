import hashlib
import json
import os
from pathlib import Path

import pandas as pd

# Global in-memory cache
_redu_df_cache = None
_molecule_classes_cache = None

# The full ReDU table is over a million rows of strings. As plain Python strings it
# took 5.5 GB per process, loaded in a minute through LIMIT/OFFSET pages that each
# re-scan the table from the start, and a forked worker touching it copied it again.
# Held as categories - most columns repeat a few hundred values - it takes about a
# tenth of that, and a copy on disk (CACHE_DIR, Arrow feather, rebuilt whenever the
# database file changes) loads in about a second. Feather rather than parquet: it
# keeps one dictionary per column, so loading it peaks at well under half the
# memory and leaves less behind. Callers take the rows they need and turn
# only those back into plain columns (decategorize), so what they hand on is what it
# always was.
CACHE_DIR = Path(os.environ.get("STRUCTUREMASST_CACHE_DIR")
                 or Path(__file__).resolve().parent.parent / "cache")
KEY_COLUMNS = ("USI", "mri")   # unique per row: plain strings, merge keys

# ReDU columns the result tables leave out (the server's list: src/redu.rs EXCLUDED)
REDU_EXCLUDED = (
    "filename", "TermsofPosition", "ComorbidityListDOIDIndex", "ENVOBroadScale", "ENVOLocalScale",
    "ENVOMediumScale", "qiita_sample_name", "UniqueSubjectID", "UBERONOntologyIndex",
    "DOIDOntologyIndex", "ENVOEnvironmentBiomeIndex", "ENVOEnvironmentMaterialIndex",
    "ENVOLocalScaleIndex", "ENVOBroadScaleIndex", "ENVOMediumScaleIndex", "classification",
    "MS2spectra_count", "InternalStandardsUsed", "HumanPopulationDensity", "HPOOntologyIndex",
    "ExposureIndex", "OrganismExposureAgentIndex", "CellLineIndex", "FoodOntologyIndex",
    "IsolationSourceUBERONOntologyIndex", "IsolationSourceENVOEnvironmentMaterialIndex", "redu_link",
)


def decategorize(df):
    """The frame with its category columns as plain object columns again."""
    cats = [c for c in df.columns if isinstance(df[c].dtype, pd.CategoricalDtype)]
    if not cats:
        return df
    df = df.copy()
    for c in cats:
        df[c] = df[c].astype(object)
    return df


def _compact(df):
    """Repeated string columns as categories (the key columns stay plain)."""
    for c in df.columns:
        if df[c].dtype == object and c not in KEY_COLUMNS:
            df[c] = df[c].astype("category")
    return df


def _cache_path(db_path, columns):
    st = os.stat(db_path)
    key = json.dumps([str(Path(db_path).resolve()), st.st_size, st.st_mtime_ns, list(columns)])
    return CACHE_DIR / f"redu_table_{hashlib.sha1(key.encode()).hexdigest()[:16]}.feather"


def _read_db_compact(db_path, columns, chunk_rows):
    """
    One pass over ReDU's rows in chunks, each typed like _fetch_duckdb and then
    compacted: redu_table (the rows linked to a file FASSTrecords indexed), then
    redu_unlinked (rows of files it has not indexed, mri_id_int NULL), which FASST
    mode needs. pandas types each chunk by its own content (an integer column
    with a NULL in it becomes "368.0" and "nan", without one "368").

    One row per ReDU sample (USI): copies of one acquisition that FASSTrecords
    indexed under other paths each have ReDU's row, under ReDU's USI; the first
    of them stands for the sample (as in the server, src/redu.rs).
    """
    from pandas.api.types import union_categoricals
    from bin.run_masstRecords_queries import _coerce_types_except_blobs, _duckdb_ro_connect

    quote = lambda c: '"' + c.replace('"', '""') + '"'
    con = _duckdb_ro_connect(db_path).cursor()
    parts = []
    try:
        unlinked = {r[0] for r in con.execute(
            "SELECT column_name FROM information_schema.columns WHERE table_name = 'redu_unlinked'").fetchall()}
        queries = (
            "SELECT " + ", ".join(quote(c) for c in columns) + " FROM redu_table",
            "SELECT " + ", ".join(quote(c) if c in unlinked and c != "mri_id_int" else f"CAST(NULL AS BIGINT) AS {quote(c)}"
                                  for c in columns) + " FROM redu_unlinked",
        )
        for sql in queries:
            for batch in con.execute(sql).fetch_record_batch(chunk_rows):
                parts.append(_compact(_coerce_types_except_blobs(batch.to_pandas())))
                print(f"[INIT] ReDU rows read: {sum(len(p) for p in parts):,}", flush=True)
    finally:
        con.close()
    if not parts:
        return pd.DataFrame(columns=list(columns))
    out = {}
    for c in parts[0].columns:
        pieces = [p[c] for p in parts]
        if all(isinstance(s.dtype, pd.CategoricalDtype) for s in pieces):
            out[c] = pd.Series(union_categoricals([s.array for s in pieces]))
        else:
            out[c] = pd.concat(pieces, ignore_index=True)
    df = pd.DataFrame(out)
    if "USI" in df.columns:
        df = df[~df["USI"].duplicated()].reset_index(drop=True)
    return df


def _give_back_memory():
    """Return what loading freed to the system, so processes forked later start small."""
    import gc
    gc.collect()
    try:
        import pyarrow as pa
        pa.default_memory_pool().release_unused()
    except Exception:
        pass
    try:
        import ctypes
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except Exception:   # not glibc (macOS, Windows): nothing to trim
        pass


def _load_redu_table(fetch_func, columns, sqlite_path, page_size):
    if not (sqlite_path and os.path.isfile(sqlite_path)):
        raise FileNotFoundError(f"no FASSTrecords database at {sqlite_path!r}: set FASSTRECORDS_DB (see config.py)")

    cache = _cache_path(sqlite_path, columns)
    if cache.exists():
        try:
            df = pd.read_feather(cache)
            if list(df.columns) == list(columns):
                print(f"[INIT] ReDU table from {cache}", flush=True)
                return df
        except Exception as e:
            print(f"[INIT] ReDU cache unreadable ({e}); reading the database", flush=True)
    df = _read_db_compact(sqlite_path, columns, page_size)
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        tmp = cache.with_name(f"{cache.name}.{os.getpid()}.tmp")
        df.to_feather(tmp, compression="zstd")
        os.replace(tmp, cache)
        for old in CACHE_DIR.glob("redu_table_*"):   # copies of an earlier database
            if old != cache:
                old.unlink(missing_ok=True)
        print(f"[INIT] ReDU table cached at {cache}", flush=True)
    except OSError as e:
        print(f"[INIT] could not cache the ReDU table ({e}); it is read from the database each start", flush=True)
    return df


def get_redu_table_cached(fetch_func, redu_columns_list, sqlite_path, page_size=50000):
    """
    ReDU's samples, indexed by FASSTrecords or not (one row each, see
    _read_db_compact), loaded once per process and reused for all later tasks.
    Columns repeating a few values are categories: select rows, then decategorize.
    """
    global _redu_df_cache

    if _redu_df_cache is None:
        print("[INIT] Loading full ReDU table into memory (shared per worker)...")
        _redu_df_cache = _load_redu_table(fetch_func, list(redu_columns_list), sqlite_path, page_size)
        _give_back_memory()
        mb = _redu_df_cache.memory_usage(deep=True).sum() / 1e6
        print(f"[INIT] Loaded ReDU table with {_redu_df_cache.shape[0]:,} rows ({mb:,.0f} MB).", flush=True)
    return _redu_df_cache

def clear_redu_cache():
    """Force the ReDU cache to reload on next access."""
    global _redu_df_cache
    _redu_df_cache = None
    print("[CACHE] Cleared ReDU table cache.")


def get_molecule_classes_cached(fetch_func, page_size=50000):
    """
    Loads molecule classes with unique molecule counts into memory once per Celery worker process.
    Reuses it for all subsequent tasks.
    """

    global _molecule_classes_cache

    if _molecule_classes_cache is None:
        print("[INIT] Loading molecule classes into memory (shared per worker)...")
        from bin.run_masstRecords_queries import _batched_fetch

        sql = """
            SELECT class_label, COUNT(DISTINCT InChIKey_smiles_firstBlock) AS unique_molecule_count
            FROM (
                SELECT classyfire_class AS class_label, InChIKey_smiles_firstBlock FROM library_table
            UNION ALL
            SELECT classyfire_subclass AS class_label, InChIKey_smiles_firstBlock FROM library_table
            UNION ALL
            SELECT classyfire_direct_parent AS class_label, InChIKey_smiles_firstBlock FROM library_table
        )
        WHERE class_label IS NOT NULL AND class_label != ''
        GROUP BY class_label
        ORDER BY unique_molecule_count DESC
        """
    
        _molecule_classes_cache  = _batched_fetch(
            sql,
            None,
            fetch_func,
            chunk_size=0,
            paginate=True,
            page_size=page_size,
            max_pages=50000
            )
        print(f"[INIT] Loaded {_molecule_classes_cache.shape[0]:,} molecule classes.")
    
    return _molecule_classes_cache

def clear_molecule_classes_cache():
    """Force the molecule classes cache to reload on next access."""
    global _molecule_classes_cache
    _molecule_classes_cache = None
    print("[CACHE] Cleared molecule classes cache.")