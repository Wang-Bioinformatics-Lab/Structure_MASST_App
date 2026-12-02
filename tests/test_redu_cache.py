"""The shared ReDU table (bin/shared_data.py): compact in memory, cached on disk, same data as before."""
import importlib
import os
import sqlite3
import time

import pandas as pd
from pandas.testing import assert_frame_equal

from bin.run_masstRecords_queries import _batched_fetch, _get_fetcher

COLS = ["USI", "SampleType", "Country", "mri_id_int"]


def make_db(path, n=1200):
    con = sqlite3.connect(path)
    con.execute('CREATE TABLE redu_table ("USI" TEXT, "SampleType" TEXT, "Country" TEXT, "mri_id_int" INTEGER)')
    rows = [(f"mzspec:MSV1:peak/f{i}.mzML", ["environmental", "animal", "plant"][i % 3],
             None if i % 7 == 0 else ["Peru", "Austria", "Burkina Faso", "Kenya"][i % 4],
             None if i % 5 == 0 else i)
            for i in range(n)]
    con.executemany("INSERT INTO redu_table VALUES (?, ?, ?, ?)", rows)
    con.commit()
    con.close()


def fresh(tmp_path, monkeypatch):
    monkeypatch.setenv("STRUCTUREMASST_CACHE_DIR", str(tmp_path / "cache"))
    import bin.shared_data as sd
    return importlib.reload(sd)


def test_same_table_as_the_paged_loader_but_compact(tmp_path, monkeypatch):
    db = tmp_path / "masst_records.sqlite"
    make_db(db)
    fetch = _get_fetcher(str(db), "http://unused", 1)
    old = _batched_fetch(f"SELECT {', '.join(COLS)} FROM redu_table", None, fetch,
                         chunk_size=0, paginate=True, page_size=300)
    sd = fresh(tmp_path, monkeypatch)
    new = sd.get_redu_table_cached(fetch, COLS, str(db), page_size=300)   # several chunks: categories unioned
    assert isinstance(new["SampleType"].dtype, pd.CategoricalDtype)
    assert new["USI"].dtype == object                      # the merge key stays plain
    assert_frame_equal(old, sd.decategorize(new))           # NULL is the string "None", as before
    assert (sd.decategorize(new)["Country"] == "None").sum() == len(range(0, 1200, 7))


def test_cached_on_disk_and_rebuilt_when_the_database_changes(tmp_path, monkeypatch):
    db = tmp_path / "masst_records.sqlite"
    make_db(db)
    fetch = _get_fetcher(str(db), "http://unused", 1)
    sd = fresh(tmp_path, monkeypatch)
    first = sd.decategorize(sd.get_redu_table_cached(fetch, COLS, str(db)))
    files = list((tmp_path / "cache").glob("redu_table_*.feather"))
    assert len(files) == 1

    sd.clear_redu_cache()
    monkeypatch.setattr(sd, "_read_sqlite_compact", lambda *a: (_ for _ in ()).throw(AssertionError("read the database")))
    again = sd.decategorize(sd.get_redu_table_cached(fetch, COLS, str(db)))   # from the copy on disk
    assert_frame_equal(first, again)

    monkeypatch.undo()
    sd = fresh(tmp_path, monkeypatch)
    time.sleep(0.01)
    con = sqlite3.connect(db)
    con.execute("DELETE FROM redu_table WHERE rowid % 2 = 0")
    con.commit()
    con.close()
    os.utime(db)
    changed = sd.get_redu_table_cached(fetch, COLS, str(db))
    assert len(changed) == 600
    assert len(list((tmp_path / "cache").glob("redu_table_*"))) == 1   # the old copy is gone
