"""The shared ReDU table (bin/shared_data.py): compact in memory, cached on disk, same data as before."""
import importlib
import os
import time

import duckdb
import pandas as pd
from pandas.testing import assert_frame_equal

from bin.run_masstRecords_queries import _batched_fetch, _get_fetcher, close_connections

COLS = ["USI", "SampleType", "Country", "mri_id_int"]


def make_db(path, n=1200, unlinked=300, copies=0):
    """ReDU's rows as a release keeps them: redu_table (linked to an indexed file;
    `copies` more rows for converted copies of the first files, under the same
    USI) and redu_unlinked (files FASSTrecords has not indexed)."""
    close_connections()
    for f in (path, path.with_name(path.name + ".wal")):
        f.unlink(missing_ok=True)
    con = duckdb.connect(str(path))
    con.execute('CREATE TABLE redu_table ("USI" VARCHAR, "SampleType" VARCHAR, "Country" VARCHAR, "mri_id_int" BIGINT, redu_link VARCHAR)')
    con.executemany("INSERT INTO redu_table VALUES (?, ?, ?, ?, 'exact')", [
        (f"mzspec:MSV1:peak/f{i}.mzML", ["environmental", "animal", "plant"][i % 3],
         None if i % 7 == 0 else ["Peru", "Austria", "Burkina Faso", "Kenya"][i % 4], i)
        for i in range(n)])
    for i in range(copies):
        con.execute("INSERT INTO redu_table VALUES (?, 'environmental', 'Peru', ?, 'same_acquisition')",
                    [f"mzspec:MSV1:peak/f{i}.mzML", 100000 + i])
    con.execute('CREATE TABLE redu_unlinked ("USI" VARCHAR, "SampleType" VARCHAR, "Country" VARCHAR, unlinked_reason VARCHAR)')
    con.executemany("INSERT INTO redu_unlinked VALUES (?, ?, ?, 'dataset_not_indexed')", [
        (f"mzspec:MSV2:g{i}.mzML", "animal", "Peru") for i in range(unlinked)])
    con.close()


def fresh(tmp_path, monkeypatch):
    monkeypatch.setenv("STRUCTUREMASST_CACHE_DIR", str(tmp_path / "cache"))
    import bin.shared_data as sd
    return importlib.reload(sd)


def test_linked_then_unlinked_rows_compact(tmp_path, monkeypatch):
    db = tmp_path / "masst_records.duckdb"
    make_db(db, copies=2)
    fetch = _get_fetcher(str(db))
    old = _batched_fetch(f"SELECT {', '.join(COLS)} FROM redu_table", None, fetch,
                         chunk_size=0, paginate=True, page_size=300)
    sd = fresh(tmp_path, monkeypatch)
    new = sd.get_redu_table_cached(fetch, COLS, str(db), page_size=300)   # several chunks: categories unioned
    assert isinstance(new["SampleType"].dtype, pd.CategoricalDtype)
    assert new["USI"].dtype == object                      # the merge key stays plain
    plain = sd.decategorize(new)
    assert len(plain) == 1500                                       # a sample once: its copies' rows are left out
    assert_frame_equal(old.iloc[:1200], plain.iloc[:1200].reset_index(drop=True))   # NULL is the string "None", as before
    assert plain.iloc[0]["mri_id_int"] == "0"                       # the first file of the sample stands for it
    assert (plain["Country"] == "None").sum() == len(range(0, 1200, 7))
    assert (plain.iloc[1200:]["mri_id_int"] == "nan").all()            # files not indexed: no mri_id_int
    assert plain.iloc[1200]["USI"] == "mzspec:MSV2:g0.mzML"
    close_connections()


def test_cached_on_disk_and_rebuilt_when_the_database_changes(tmp_path, monkeypatch):
    db = tmp_path / "masst_records.duckdb"
    make_db(db)
    fetch = _get_fetcher(str(db))
    sd = fresh(tmp_path, monkeypatch)
    first = sd.decategorize(sd.get_redu_table_cached(fetch, COLS, str(db)))
    files = list((tmp_path / "cache").glob("redu_table_*.feather"))
    assert len(files) == 1

    sd.clear_redu_cache()
    monkeypatch.setattr(sd, "_read_db_compact", lambda *a: (_ for _ in ()).throw(AssertionError("read the database")))
    again = sd.decategorize(sd.get_redu_table_cached(fetch, COLS, str(db)))   # from the copy on disk
    assert_frame_equal(first, again)

    monkeypatch.undo()
    sd = fresh(tmp_path, monkeypatch)
    time.sleep(0.01)
    make_db(db, n=600)          # a new release in its place
    os.utime(db)
    changed = sd.get_redu_table_cached(fetch, COLS, str(db))
    assert len(changed) == 900
    assert len(list((tmp_path / "cache").glob("redu_table_*"))) == 1   # the old copy is gone
    close_connections()


def test_representatives_not_searched_come_from_the_release(tmp_path):
    from bin.run_masstRecords_queries import representatives_not_searched
    db = tmp_path / "masst_records.duckdb"
    con = duckdb.connect(str(db))
    con.execute("CREATE TABLE library_table (spectrum_id_int BIGINT, representative_spectrum_int BIGINT)")
    con.execute("INSERT INTO library_table VALUES (1, 1), (2, 1), (3, 3), (4, 4)")
    assert representatives_not_searched(con, [1, 3, 4]) == []                  # the release does not say
    con.execute("CREATE TABLE fasst_search_log (spectrum_id_int BIGINT, retrieve_error VARCHAR)")
    con.execute("INSERT INTO fasst_search_log VALUES (1, NULL), (3, 'timed out')")
    assert representatives_not_searched(con, [1, 3, 4, 4]) == [3, 4]          # an unfinished search is no search
    con.execute("ALTER TABLE library_table ADD COLUMN representative_searched BOOLEAN")
    con.execute("UPDATE library_table SET representative_searched = representative_spectrum_int <> 4")
    assert representatives_not_searched(con, [1, 3, 4]) == [4]                # the release's column decides
    con.close()
