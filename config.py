import os

# The FASSTrecords database (release 1.1 or later, a DuckDB file): FASSTRECORDS_DB
# when set, else database/masst_records.duckdb of this checkout (the folder
# docker-compose mounts at /app/database), else the in-container path. The Rust
# server (src/db.rs) uses the same rule. A database kept elsewhere is named with
#   export FASSTRECORDS_DB=/your/path/masst_records.duckdb
# There is no remote fallback: the app runs on its local database.
_CHECKOUT_DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "database", "masst_records.duckdb")
FASSTRECORDS_DB = (os.environ.get("FASSTRECORDS_DB", "").strip()
                   or (_CHECKOUT_DB if os.path.isfile(_CHECKOUT_DB) else "/app/database/masst_records.duckdb"))

# Names the Streamlit-era modules (structureMASST.py, pages/, tasks.py) and the
# command-line scripts pass on: the same local database, no remote endpoint.
PATH_TO_SQLITE = FASSTRECORDS_DB
MASSTRECORDS_ENDPOINT = None
MASSTRECORDS_TIMEOUT = 1000
MASSTRECORDS_ROWLIMIT = 1000000

# Set to True in Docker (workers preload ReDU table). False for local Streamlit runs.
# Docker overrides this via USE_CELERY=true environment variable in docker-compose.
USE_CELERY = False
