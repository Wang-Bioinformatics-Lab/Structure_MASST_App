## Structure MASST

### Architecture

The web app is a Rust server (`src/`, axum) that serves the browser UI
(`static/`) and a JSON API. Chemistry and data work stays in Python: the server
starts one long-lived compute worker (`bin/compute_worker.py`) that calls the
existing `bin/` and `external/` modules (RDKit, masst_records, FASST, LifeMASST,
GeoMASST) over a JSON-lines pipe. Worker processes are forked from a forkserver
that preloads the ReDU table and the class labels, like the former Celery
worker did, so Redis and the separate worker container are no longer needed.

| Former (Streamlit)                              | Now                                                   |
|-------------------------------------------------|-------------------------------------------------------|
| `structureMASST.py`, `pages/*`                  | `static/*.html`, `static/app.js`, `static/pages.js`   |
| `bin/streamlit_search_ui.py`, `streamlit_prepare.py` | `static/search.js` + `src/workflows.rs`          |
| `st.session_state`                              | `src/session.rs` (`sessionoutput/<sid>/state.json`)   |
| Celery + Redis (`tasks.py`, `run_worker.sh`)    | `bin/compute_worker.py`, `bin/compute_ops.py`, `src/worker.rs` |
| spinners blocking the page                      | background jobs with live logs (`src/jobs.rs`)        |
| `streamlit_ketcher`                             | Ketcher standalone in an iframe (`static/ketcher/`)   |

Pages: `/` (StructureMASST), `/domainmasst`, `/geomasst`, `/lifemasst`.

Environment: `PORT` (5000), `STRUCTUREMASST_PYTHON` (the conda env's python),
`SESSION_DIR`, `WORKER_PROCESSES` (4), `PRELOAD_REDU` (1), `SMARTS_API_KEY` (or
`keys.env`), `MAX_BATCH_QUERIES` (100) and `MAX_BATCH_MB` (10) - the most
molecules or spectra, and MB, a batch file (CSV or MGF) may have -
`STRUCTUREMASST_CACHE_DIR` (`cache/`), plus `PATH_TO_SQLITE` and
`LIFEMASST_SCRATCH` below.

The compute worker keeps the whole ReDU table in memory, shared by its
processes. It holds repeated values as categories (about 0.6 GB for 1.4 million
rows, instead of 5.5 GB as plain strings) and keeps a copy (Arrow feather) in
`STRUCTUREMASST_CACHE_DIR`: the first start after the database file changes reads
the database (about a minute), every later start reads the copy in seconds.

Development: `make ketcher` (download the structure editor), `make test`,
`make run-local` (with `StructureMASST_env` active). After `requirements.yml`
changes, update the environment: `mamba env update -n StructureMASST_env -f requirements.yml`.

### Reference data for LifeMASST and GeoMASST

Both tools need reference data that a MASST search does not produce. **You no
longer need to prepare it by hand**: the first time somebody runs LifeMASST or
GeoMASST from the app, the missing pieces are fetched and built, with the log on
screen, before the run starts. Every run after that reuses them.

What that involves differs between the two:

- **GeoMASST** downloads nothing. Its basemap assets are committed to its
  repository, so preparing it only verifies them.
- **LifeMASST** already ships every tree it offers, so nothing downloads those
  either. It does fetch the ReDU organism, Wikidata lineage and plant
  distribution tables, and Wikidata's compound-organism-reference statements
  (about 210 MB downloaded, 20 MB stored, plus a 30 MB structure search index built
  from it) - a few minutes, once. LifeMASST runs then look molecules up in that
  copy instead of querying Wikidata.

FASSTrecords is deliberately not covered: that database is installed by hand.

To do it up front instead - a headless install, or a docker image build:

```bash
python bin/dependency_prep.py --status      # what this checkout has and needs
python bin/dependency_prep.py lifemasst
python bin/dependency_prep.py geomasst
```

Both pages also carry a "reference data" panel showing the same thing, with a
button to build it without starting a search.

Two environment variables matter for a local (non-docker) checkout:

| variable | what for |
|---|---|
| `PATH_TO_SQLITE` | where `masst_records.sqlite` actually is |
| `LIFEMASST_SCRATCH` | somewhere off the repo volume for bulky intermediates (the WCVP tables are ~500 MB of CSV, read once) |

`external/LifeMASST/data/README.md` documents exactly what ships in git versus
what is fetched, and why.

With docker-compose the prepared reference data stays on the host in `external/`,
### PhyloPic silhouettes in LifeMASST's tree viewer

The tree viewer draws silhouettes from PhyloPic for groups of the tree, and only
public-domain ones (CC0 or the Public Domain Mark), which need no attribution:
PhyloPic is asked for images without attribution, non-commercial or share-alike
terms (`filter_license_by/nc/sa=false`), and each image's own licence is checked
again before it is used. (Before 2026-12-04 the viewer sent a `filter_license`
parameter PhyloPic ignores, so it could show CC BY and CC BY-SA images without
their attribution.) Silhouettes are cached in `phylopic/` of the app's cache
folder (`STRUCTUREMASST_CACHE_DIR`, `cache/`; `PHYLOPIC_CACHE_DIR` to put them
elsewhere), which docker-compose keeps on the host; "no public-domain image" is
cached too and asked again after 30 days, a failed request is not cached.

which is mounted into the container, so it survives rebuilds. LifeMASST no longer
uses Nextflow: the `work/` folder earlier versions mounted for Nextflow's work
directory and conda environments (often several GB) is not used any more and can
be deleted.

### Updating ReDU in the FASSTrecords database

`bin/update_redu_table.py` replaces `redu_table` in the FASSTrecords database
(`masst_records.sqlite`) with a fresh ReDU dump and links each ReDU row to the
file FASSTrecords indexed: by exact path, and for converted copies
(`ccms_peak/`, `gnps2_converted/`) of files ReDU lists under their original path
(`peak/`, `raw/`, `updates/`) with the same rule FASST mode uses. It is a manual
tool; neither the app nor its workflows run it.

```bash
curl -L -o redu_dump.tsv https://redu.gnps2.org/dump      # ~1.7 GB
python bin/update_redu_table.py --dump redu_dump.tsv --keep-unmatched --drop-empty --dry-run
python bin/update_redu_table.py --dump redu_dump.tsv --keep-unmatched --drop-empty
```

- The database path comes from `config.py` (`PATH_TO_SQLITE`, which the
  environment variable of that name overrides), or `--db`.
- `--keep-unmatched` keeps the ReDU rows of files FASSTrecords has not indexed
  (FASST mode needs them); `--dry-run` reports what would change and writes nothing.
- The previous table stays as `redu_table_bak_<date>`; renaming it back to
  `redu_table` undoes the update.
- With docker-compose the database is mounted read-only into the containers: run
  the script on the host against `database/masst_records.sqlite`, then restart the
  containers (the server preloads the ReDU table, and datasette opens the file as
  immutable).

### Links: session and search settings in the address

The address bar always describes the page, so it can be bookmarked or shared:

```
https://<host>/?session=<id>&smiles=CN1C%3DNC2C1C(%3DO)N(C(%3DO)N2C)C&searchtype=substructure&mode=FASST&cosine=0.8
```

- `session` reopens that session - its results and files - for as long as its
  folder in `sessionoutput/` exists. A session that is gone is ignored: a new one is
  started and the search settings from the link are filled in.
- Search settings: `name`, `smiles`, `class`, `usi` (structure input); `searchtype`,
  `tanimoto`, `formula`, `elements` (library search); `mode`, `score`, `reverse`,
  `cosine` (the minimum score), `peaks`, `rank`, `prectol`, `fragtol`, `modsearch`,
  `elimination`, `addition`, `analogues`, `modformula`, `modmass`, `modcondition`
  (raw data search); `source=search` (GeoMASST). A link fills the form in; it never
  starts a search by itself.
- Whoever has a link with a session in it can see and change that session.
- **↺ New session** in the menu starts an empty session (results and form); the
  previous session stays available under its address, which the new page links to.

### Scores in FASST mode

FASST mode scores matches by one of FASST's similarity scores (**Score** in the raw
data search options):

- `cosine` (default): GNPS cosine, modified cosine in modification searches;
- `entropy`: spectral entropy similarity (Li et al. 2021);
- `reverse_cosine`: cosine that ignores the peaks of one spectrum without a match in
  the other - of the raw data spectrum (`reverse=index`, the default, e.g. for
  co-isolated ions) or of the query spectrum (`reverse=query`).

The minimum applies to the chosen score, and the results column is named after it
(`Cosine`, `Entropy`, `Reverse Cosine`). DomainMASST, LifeMASST and GeoMASST get
the chosen score as their `Cosine`. FASSTrecords holds precomputed cosine scores
only.

Cosine searches use FASST's production-compatible API (`/search`) as before; the
other scores exist only in its v2 API (`/api/v2/search`, `bin/run_fasst.py:search_v2`).
There, clients that are not FASST collaborators may run only a few searches at a
time (8 exact, 2 modification searches; `GET /api/v2/limits`). StructureMASST stays
within that, so large entropy or reverse cosine searches take longer unless the
server's address is registered with the FASST operators as a collaborator.

### Searching from the LifeMASST and GeoMASST pages

Neither page requires a StructureMASST run first: both offer the StructureMASST
search controls directly — name, SMILES/SMARTS, class label or USI, a batch CSV,
and the same advanced options — and run the same search behind them. Those
controls live in `static/search.js` (keyed by a page prefix) and the search
behind them in `src/workflows.rs`, so all three pages share one implementation
instead of each growing its own subset of the options.

After a run, both pages offer sliders for the minimum score (Cosine, Entropy or
Reverse Cosine) and the minimum number of matching peaks, to see how stricter
matches change the map or the tree. They count the matched samples kept while
they move and rebuild the outcome when released, from the matches already found:
they can only narrow those down, so the search's own thresholds are the lowest
settings. A search started on these pages is stored in the session and reused
while its input and settings stay the same.

Once a page shows molecules, "Add to existing" next to its Run button adds the
next search's molecules to them instead of replacing them, each as a molecule of
its own, as in a batch search: a search for one structure is named after what was
typed into the name field (otherwise Input_query), and a name another search
already uses gets a number (Input_query_2). Repeating a search - the sliders do -
only refreshes its own molecules. What a page shows is kept in the session folder
(`geomasst_matches.json`, `lifemasst/matches.json`); the last search run from it
separately (`geomasst_search.json`, `lifemasst/search.json`).

An analogue search (modification search on) gets a bar of switches on the GeoMASST
map, to try out ways of reading one before we settle on some: names for the mass
shifts from their exact masses, a mass-shift spectrum above the maps, fading by
score, only analogues found where the parent was, and colouring by kind of
transformation or by the share of analogues at a site (see the GeoMASST README).
### Finding text in tables

Every table has a find field above it, which looks in all its text columns, and one
under each column header, which looks in that column only. Typing jumps to the
first row containing the text (in any case), Enter to the next one, Shift+Enter to
the previous one, Esc clears the field. Several fields narrow down together: a row
has to contain each text. What was found is marked, the cell jumped to is outlined,
and a count ("3 of 17") shows where you are. Nothing is hidden, and the order
follows the table's sorting. Columns of links or structure images have no field
(`tableFind` in `static/common.js`).

