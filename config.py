import os

# Path to the local masst_records SQLite copy: PATH_TO_SQLITE when set, else
# database/masst_records.sqlite of this checkout (the folder docker-compose mounts
# at /app/database), else the in-container path. The Rust server (src/db.rs) uses
# the same rule. A database kept elsewhere is named with
#   export PATH_TO_SQLITE=/your/path/masst_records.sqlite
# If the file does not exist, _get_fetcher() silently falls back to MASSTRECORDS_ENDPOINT,
# which is much slower.
_CHECKOUT_DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "database", "masst_records.sqlite")
PATH_TO_SQLITE = (os.environ.get("PATH_TO_SQLITE", "").strip()
                  or (_CHECKOUT_DB if os.path.isfile(_CHECKOUT_DB) else "/app/database/masst_records.sqlite"))

MASSTRECORDS_ENDPOINT =  "https://masst-records.gnps2.org/masst_records"
MASSTRECORDS_TIMEOUT = 1000
MASSTRECORDS_ROWLIMIT = 1000000

# Set to True in Docker (workers preload ReDU table). False for local Streamlit runs.
# Docker overrides this via USE_CELERY=true environment variable in docker-compose.
USE_CELERY = False
