## Structure MASST

### Architecture

The web app is a Rust server (`src/`, axum) that serves the browser UI
(`static/`) and a JSON API, and does most of the work itself:

| step | where |
|---|---|
| library search, exact structure and class (an index of the library table) | `src/library.rs` |
| FASSTrecords search | `src/records.rs` (the release, a DuckDB file, through read-only pooled connections, `src/db.rs`) |
| FASST search | `src/fasst.rs` |
| ReDU annotation of the matches | `src/redu.rs` |
| GeoMASST map | `src/geomasst/` (GeoMASST's own template and layers, `external/GeoMASST/geomasst/assets/`) |
| LifeMASST setup, Wikidata organisms, merge onto the tree | `src/lifemasst/` |
| LifeMASST tree viewer | `src/lifemasst/tree_viewer.rs` (its page, `bin/assets/tree_viewer.html`, is also filled by the command line's `bin/make_tree_heatmap.py`) |
| LifeMASST map of plant distributions | `src/lifemasst/plant_map.rs` |

Structures are cleaned up in the server with oxidane (pure Rust,
github.com/um-univie/oxidane, `src/chem.rs`): a query is searched as the parent
compound a spectral library records - metal salts disconnected, the canonical
tautomer, the neutral protonation state, counterions and solvents dropped - so a
sodium salt or a hydrochloride finds the compound's spectra (formerly RDKit's
tautomer canonicalization and neutralization, which kept salts and took ~60 ms a
structure; oxidane takes ~0.5 ms). The exact search looks up the InChIKey block of
the cleaned structure and of the structure as typed, so nothing that was found
before is missed. What needs RDKit runs in Python - telling SMILES from SMARTS,
drawing structures (also the molecules of LifeMASST's tree viewer), InChIKeys,
substructure and similarity matching. The server starts one long-lived compute
worker (`bin/compute_worker.py`) that calls the `bin/` and `external/` modules
over a JSON-lines pipe, from worker processes forked from a forkserver that has
imported them (RDKit, pandas) once, so no step starts a Python interpreter of
its own. Redis and the separate worker
container of the Celery era are no longer needed.

Data everyone's searches use is held once, by the server, and shared by every
search of every user:

- ReDU's metadata (1.46 million rows: `redu_table`, a row per file FASSTrecords
  indexed, and `redu_unlinked`, the files it has not, which FASST mode needs),
  kept compact (each column a dictionary of its values and a one- or two-byte
  code per row). Copies of one acquisition that FASSTrecords indexed under other
  paths (an mzML and an mzXML of the same raw file) have a row each under ReDU's
  USI; they are one sample, which the results show once, with its best match;
- an index of the library table by InChIKey block and ClassyFire class: an exact
  or class search reads only its own rows instead of the whole
  2.7-million-row table. It also counts the
  molecules a search for each class finds (at any of the four levels, with the
  spectra the search keeps), which the class list shows in grey and is sorted by;
- LifeMASST's reference tables and local Wikidata copy, GeoMASST's template and
  map layers (cut once into the pieces maps ask for, see below).

A FASST search waits minutes for FASST without occupying anything but a little
memory, and what FASST limits per client - its pacing after a 429, the v2 API's
searches at once - is counted for the whole server, so many people can search at
the same time. A session's results stay in memory while it is used and leave it
after `SESSION_IDLE_MINUTES` (20) without a request; they are read from the
session folder again when the session is reopened.

Session folders keep their JSON compressed (`src/store.rs`): the state
(`state.json.zst`) and the matches LifeMASST and GeoMASST keep
(`lifemasst/matches.json.zst`, `geomasst_matches.json.zst`, and the searches run
from those pages). A search of a few molecules took about 50 MB per file as plain
JSON, compressed about 1 MB; folders from before (plain `state.json`) are still
read and compressed when next saved. When LifeMASST or GeoMASST use the session's
own StructureMASST results, their matches file only names them (`from_session`,
a few hundred bytes) and the results are taken from the session when read, so
rows removed there later are left out there too. The molecule names sit in a
small file of their own (`*.names.json`) for the pages to list without reading
the matches.

| Former (Streamlit)                              | Now                                                   |
|-------------------------------------------------|-------------------------------------------------------|
| `structureMASST.py`, `pages/*`                  | `static/*.html`, `static/app.js`, `static/pages.js`   |
| `bin/streamlit_search_ui.py`, `streamlit_prepare.py` | `static/search.js` + `src/workflows.rs`          |
| `st.session_state`                              | `src/session.rs` (`sessionoutput/<sid>/state.json.zst`) |
| Celery + Redis (`tasks.py`, `run_worker.sh`)    | `bin/compute_worker.py`, `bin/compute_ops.py`, `src/worker.rs` |
| spinners blocking the page                      | background jobs with live logs (`src/jobs.rs`)        |
| `streamlit_ketcher`                             | Ketcher standalone in an iframe (`static/ketcher/`)   |

Pages: `/` (StructureMASST), `/domainmasst`, `/geomasst`, `/lifemasst`.

Environment: `PORT` (5000), `STRUCTUREMASST_PYTHON` (the conda env's python),
`SESSION_DIR`, `WORKER_PROCESSES` (4), `SMARTS_API_KEY` (or `keys.env`),
`MAX_BATCH_QUERIES` (100) and `MAX_BATCH_MB` (10) - the most molecules or
spectra, and MB, a batch file (CSV or MGF) may have - `STRUCTUREMASST_CACHE_DIR`
(`cache/`), `DB_CONNECTIONS` (8, database queries at once), `DB_THREADS` (the
cores, at most 8: threads of one database query), `DB_MEMORY_LIMIT` (4GB, DuckDB's
memory in the server; beyond it a query spills to `cache/duckdb_tmp`),
`FASST_API_SERVER_URL`
(`https://fasst2.gnps2.org`), `FASST_COMPAT_IN_FLIGHT` (100, FASST searches in
flight at once for the whole server), `FASST_MASSQL_MAX_MATCHES` (unset: every
scan a MassQL query matches; else the most to keep of each query, see "MassQL
queries" below),
`SESSION_IDLE_MINUTES` (20), `TABLE_INLINE_ROWS` (10000, the most rows of a table
the page gets whole; see "Big tables" below),
`WORLDCOVER_CACHE_MB` (2048, GeoMASST's 10 m land cover images on disk),
`WIKIDATA_REFRESH_DAYS` (30, see below; 0 keeps the copy as it is),
`LIFEMASST_PLANT_MAPS` (off; 1 makes LifeMASST's maps of plant distributions
again), `GNPS2_AI_BASE` (`https://ai.gnps2.org`, the AI service of the pages' AI
box; `off` turns the box off, see "The AI box" below), plus `FASSTRECORDS_DB` and
`LIFEMASST_SCRATCH` below.

The server keeps copies of the compact ReDU table and of the library index in
`STRUCTUREMASST_CACHE_DIR`: the first start after the database file changes
reads the database, every later start reads the copies in about a second. The
app does not run without the database: the server refuses to start, saying where
it looked.

Development: `make ketcher` (download the structure editor), `make test`,
`make run-local` (with `StructureMASST_env` active), `make massql-compendium`
(the MassQL Compendium queries the search offers, see [MassQL
queries](#massql-queries)). After `requirements.yml` changes, update the
environment: `mamba env update -n StructureMASST_env -f requirements.yml`.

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

### LifeMASST's tree viewer and map of plant distributions

The maps of plant distributions are not made for now (2026-12-05): nothing showed
them, and what they are good for is still to be decided. The code stays
(`src/lifemasst/plant_map.rs`; `LIFEMASST_PLANT_MAPS=1` for the server,
`--plant-maps` for `bin/lifemasst_run.py`).

The tree viewer has, under "Filter rows":

- **min. match specificity**: a MASST match counts only when it names this level
  or a finer one (a match of a genus or family reaches every organism below it).
  It used to be a setting of the run; now it filters the page like the score and
  peaks sliders, without a new run, and together with them.
- **Grey: no ReDU samples** (off by default): the MASST cells of organisms ReDU
  has no file of turn grey, telling "searched, not found" (white) from "never
  sampled". Hovering an organism gives its ReDU files and, per molecule, "matched
  in 3 of 120 ReDU files of this species" (of this family on the Open Tree of
  Life tree, whose tips are matched by family). Both numbers come from ReDU's own
  lineage columns - the files per taxon from the shared ReDU table, the matched
  files from the matches - so a file of several organisms counts for each on both sides and the
  second never exceeds the first. (`masstCounts_*` and `file_count` of the merged
  table are not used for this: the first counts matched spectra, the second leaves
  out files of several organisms.) The command line's pages leave this out.

The legend says how current the data is: the date of the local Wikidata copy and
of ReDU's counts per organism (made when LifeMASST was set up). The server fetches
the Wikidata copy again when it is older than `WIKIDATA_REFRESH_DAYS` (30): it
looks every 12 hours, runs `external/LifeMASST/code/wikidata_local.py fetch` (a
few minutes), keeps serving the old copy until the new one is complete, and runs
after that read the new one.

The merged table under the tree is loaded when opened, with only the organisms
that have a MASST match or a Wikidata report (the download has every row): on a
fish tree it has over 11,000 rows, nearly all without either.

The server makes the tree page itself (`src/lifemasst/tree_viewer.rs`,
`src/lifemasst/plant_map.rs`) - the tree viewer in 0.03 to 0.6 s besides the
molecule drawings (RDKit, in the worker) and any PhyloPic lookups, the maps in
about 0.1 s, where the Python scripts took about 3 s each in a worker process -
with the same content as the scripts, which
the command line (`bin/lifemasst_run.py`) still runs: the tree read, pruned and
ladderized as Biopython does, the heatmaps pixel for pixel, the grouped heatmap
in SciPy's average-linkage order, the same silhouettes, regions, counts and
colours. Two differences:

- With more than 6,000 organisms with MASST hits (a fish tree whose hits reach
  a whole class), the grouped heatmap puts organisms with the same hits together
  in tree order and orders those groups by average linkage, instead of SciPy's
  linkage of every organism, whose distance matrix takes 0.5 GB for 11,000.
- The map of plant distributions (when switched on) draws the WGSRPD regions as
  its background: CARTO's light tiles, which folium used, now show "API key
  required".

Where several PhyloPic groups are equally good, the script's choice depends on
Python's hash seed and changes from run to run; the server's is always the same.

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

Two environment variables matter for a local (non-docker) checkout:

| variable | what for |
|---|---|
| `FASSTRECORDS_DB` | where the FASSTrecords release (`masst_records.duckdb`) is, when not in `database/` of the checkout (the folder docker mounts at `/app/database`). The server, the Python worker and LifeMASST's setup all read it from there. |
| `LIFEMASST_SCRATCH` | somewhere off the repo volume for bulky intermediates (the WCVP tables are ~500 MB of CSV, read once) |

`external/LifeMASST/data/README.md` documents exactly what ships in git versus
what is fetched, and why.

With docker-compose the prepared reference data stays on the host in `external/`,
which is mounted into the container, so it survives rebuilds. LifeMASST no longer
uses Nextflow: the `work/` folder earlier versions mounted for Nextflow's work
directory and conda environments (often several GB) is not used any more and can
be deleted.

### A new FASSTrecords database

The database is built outside this repository (masst_records_make_database);
the app reads a release (1.1 or later) as it is, opened read-only with the
DuckDB version that wrote it (1.4.5: the `duckdb` crate in `Cargo.toml`, the
`duckdb` package in `requirements.yml`). Its `version_table` names the release
and its date, which the search form shows (`/api/records`).

To install a release, put it at `database/masst_records.duckdb` (or point
`FASSTRECORDS_DB` at it) by moving a complete copy into place, and restart the
server. A release is patched in place for point versions; do that to a copy, not
to the file the server has open (DuckDB lets a file be written only while no
one reads it). At the next start the server's copies of the ReDU table and of the
library index are rebuilt (they are named after the database file's size and
modification time) and the old ones removed. Nothing else needs to be done, as
long as the tables keep these columns:

| table | columns the app reads |
|---|---|
| `library_table` | `spectrum_id`, `spectrum_id_int`, `representative_spectrum_int` (one spectrum per cluster is searched), `InChIKey_smiles_firstBlock` (exact search), `classyfire_superclass/_class/_subclass/_direct_parent` (class search and list), `Smiles`, `Compound_Name`, `Adduct`, `Precursor_MZ`, `ExactMass`, `ppmBetweenExpAndThMass` (signed: 20 ppm either way is kept), `msMassAnalyzer`, `Ion_Mode`, `collision_energy`, `GNPS_library_membership`; `fp_pattern`, `fp_morgan`, `fp_morgan_popcnt` (RDKit fingerprints, substructure and similarity search); `representative_searched` where the release has it (whether FASSTrecords searched the cluster's representative). Its other columns are shown as they are, except `cluster_medoid` (the build's). |
| `hits_by_spectrum` | `spectrum_id_int`, `mri_id_int`, `scan_id`, `cosine_pct` (the cosine in whole percents), `matching_peaks`, `annotation_rank`; ordered by spectrum |
| `scan_table` | `mri_id_int`, `scan_id`, `precursor_mz`, only for a precursor tolerance in ppm; ordered by file |
| `mri_table` | `mri_id_int`, `mri` (the path FASST indexed a file under: the scan links point there) |
| `redu_table` | `USI`, `mri_id_int`, the ReDU columns: a row per indexed file (copies of one acquisition share ReDU's `USI`) |
| `redu_unlinked` | `USI`, the ReDU columns: ReDU's files FASSTrecords has not indexed |
| `fasst_search_log` | `spectrum_id_int`, `retrieve_error`: the representatives FASSTrecords searched (a row without `retrieve_error`), for releases without `representative_searched` |
| `version_table` | `type`, `value`: `version`, `date`, `redu_last_modified` |

FASST searched each representative with a precursor tolerance of 0.02 Da. A
FASSTrecords search with a precursor tolerance in ppm keeps the matches whose raw
data scan has a precursor m/z within that many ppm of the `Precursor_MZ` of the
library spectrum in the result row: the one that stands for the cluster, which is
also the one FASST mode searches. The pages search with 30 ppm (**Precursor m/z
Tolerance (ppm)**, as in FASST mode) unless another tolerance is entered: 0.0054 Da
at m/z 181 and 0.03 Da at m/z 1,000. A cluster's representative can be another
compound's spectrum, and a suspect spectrum's precursor m/z has only three
decimals, so it would be a poorer reference. Where the row is the representative
(for most clusters), a tolerance wider than 0.02 Da keeps every match: 0.02 Da is
110 ppm at m/z 181 and 20 ppm at m/z 1,000. The scans' precursor m/z come from
`scan_table`, read for the files the matches are in (about 0.3 s more for aspirin's
18,000 matches in 3,476 files, 1.5 s for caffeine's 210,000 in 26,550) or, past
50,000 files, for the scans near the library spectra's precursor m/z (5 s more for
phenylalanine's 1.4 million matches in 274,000 files). A search without a tolerance
in ppm (an API client's that sends no `prec_ppm`) keeps every match within the 0.02
Da and does not read the table.

A library spectrum has FASSTrecords matches only through its cluster's
representative, and not every representative has been searched (release 1.1
postponed the MassQL-derived spectra: 631,428 representatives). A FASSTrecords
search names the spectra of each query whose representative was not searched, so
that no matches for them reads as not searched rather than absent; FASST mode
searches them.

Values in either library's spelling are understood: spectrum ids `CCMSLIB...` and
the GNPS2 library's `GNPS2LIB...` (both linked and searched in FASST as GNPS
library USIs) and MassBank's `MSBNK-...`; adducts written `[M+H]1+` or `[M+H]+`;
mass analyzers in any case (`ion trap`, `Ion Trap`; quadrupoles, ion traps and
`QQQ` are left out of the exact and class searches as before); ion modes in any
case.

### Updating ReDU in the FASSTrecords database

ReDU's metadata is part of the release: the build links each ReDU row to the file
FASSTrecords indexed (by exact path, and for converted copies of one acquisition
under other paths), and keeps the rows it cannot link in `redu_unlinked` with the
reason. To bring a finished release up to date with ReDU, its
`refresh_release_redu.py` relinks a fresh ReDU dump and records a new point
version; then install the release as above. The app does not change ReDU itself.

### Links: session and search settings in the address

The address bar always describes the page, so it can be bookmarked or shared:

```
https://<host>/?session=<id>&smiles=CN1C%3DNC2C1C(%3DO)N(C(%3DO)N2C)C&searchtype=substructure&mode=FASST&cosine=0.8
```

- `session` reopens that session - its results and files - for as long as its
  folder in `sessionoutput/` exists. A session that is gone is ignored: a new one is
  started and the search settings from the link are filled in.
- Search settings: `name`, `smiles`, `class`, `usi`, `spectrum` and `pmz` (a
  pasted spectrum of up to 8,000 characters and its precursor m/z), `massql`
  (what to search for); `searchtype`, `tanimoto`, `formula`, `elements` (library search),
  `synthesis=include` (library search on the DomainMASST, LifeMASST and GeoMASST
  pages); `mode`,
  `score`, `reverse`, `cosine` (the minimum score), `peaks`, `rank`, `ppm` (the
  precursor m/z tolerance in ppm: FASSTrecords narrows its 0.02 Da with it, FASST
  searches with it, 30 by default), `fragtol`, `modsearch`, `elimination`,
  `addition`, `modformula`, `modmass`, `maxmod` (the maximum modification mass),
  `modcondition` (raw data search; `analogues=1`, only analogues found in a
  dataset with the unmodified compound, is read as
  `modcondition=ATTRIBUTE_DatasetAccession`); `findanalogues` and `source=search`
  (GeoMASST). A link fills the form in; it never starts a search by itself.
- Whoever has a link with a session in it can see and change that session.
- **↺ New session** in the menu starts an empty session (results and form); the
  previous session stays available under its address, which the new page links to.

### Usage counts

Every page loads GNPS2's Umami trackers (`static/*.html`): GNPS2's global one, the
one of its Streamlit apps and StructureMASST's own. They count page views, one per
page load. The address the pages keep up to date (`syncUrl` in `static/common.js`)
is written with the browser's own `History.prototype.replaceState`: the trackers
wrap `history.replaceState` and would count each change of a setting as a visit.

The run buttons are counted by the server, one event per press, when the request
the button sends arrives (`external::track_event`), on StructureMASST's Umami
website:

| event | button | request |
|---|---|---|
| Get Available Spectra Clicked | 🔍 Get Available Spectra (StructureMASST page) | `POST /api/search/library` |
| Do Search Button Clicked | 🔍 Search Raw Data (StructureMASST page) | `POST /api/search/raw` |
| DomainMASST Button Clicked | Run DomainMASST | `POST /api/domainmasst`, `POST /api/domainmasst/run` |
| LifeMASST Button Clicked | Run LifeMASST | `POST /api/lifemasst/run` |
| GeoMASST Button Clicked | Run GeoMASST | `POST /api/geomasst` |

A search started on the DomainMASST, LifeMASST or GeoMASST page counts as that
page's event alone. Events go out with a browser's User-Agent, as the Python
`umami` package sends them. Umami's bot check (the isbot list) takes an agent that
names a program - "server", "bot", "http" and the like - for a bot's, answers its
events with a 200 and counts none of them; the server logs a warning when Umami
answers so.

### Downloading a session's results

**⬇ Download results** in the menu (every page) saves everything the session has
to show as one ZIP file (`GET /api/session/archive`, built in memory by
`src/archive.rs`; about a second and a few MB for a session with every tool run):

- `structuremasst/`: `queries.csv`, and per query `library_molecules/`,
  `library_spectra/` (all its molecules' spectra in one table) and
  `raw_data_matches/` (with the samples' ReDU information), as CSV with every column
  of the stored tables.
- `domainmasst/`: the trees as pages (`.html`) and as data (`.json`), and their
  tables (`.tsv`), `topic_masst_` taken off their names; those of molecules
  searched on the DomainMASST page in `domainmasst/searched_here/`, with their
  `library_molecules/` and `library_spectra/`.
- `lifemasst/`: the tree viewer, plant maps if made, `merged_metadata.tsv`,
  `wikidata_matches.tsv`, `wikidata_summary.tsv`, `lifemasst_input_summary.tsv`.
- `geomasst/geomasst_map.html`: the last map, with GeoMASST's base map
  (`world_basemap_lod.json`, as the Python package's pages carry it) put in, since
  a page opened from a file cannot load layers from the app; the other layers
  (ocean depth, ice, reefs, state borders, place names, 10 m land cover) are missing
  there.
- `lifemasst/searched_here/`, `geomasst/searched_here/`: molecules searched on those
  pages, `queries.csv`, `library_molecules/`, `library_spectra/` and
  `raw_data_matches/`. Molecules taken from the
  StructureMASST results are not repeated (nor, in sessions from before origins were
  stored, matches equal to the session's own result of the same name).
- `README.txt` says what is where, with the session, the date and the ReDU date.

The session's own files (state, stored matches, settings, the inputs written for
the tools) are left out. A session without results gets "This session has no
results yet." ZIP responses are not gzipped again.

### Batch files

"⬆ Add batch file" takes a CSV file of molecules, families of molecules and
queries, one per row, on every page, and on the StructureMASST page also an MGF
file of spectra (at most `MAX_BATCH_QUERIES` rows or spectra and `MAX_BATCH_MB`
MB). A CSV row has a `name` and a `query`: a SMILES, a SMARTS pattern, a class
label, a USI or a MassQL query (a `smiles` column serves as the query column
too; `csv_query_table`). Optional columns:
- `type`: `smiles`, `smarts`, `class_label`, `usi` or `massql`. Each is
  recognised by itself except a class label, which needs `class_label`.
- `searchtype`: `exact`, `substructure` or `tanimoto`, and `class_label`, `usi`
  or `massql` for those rows; with the column, every row needs one. Without it,
  structures are searched exact on the StructureMASST page and as the search type
  chosen on the others. A row searching by similarity takes the page's Tanimoto
  threshold, 0.8 unless set (`tanimoto_threshold`).
- `formula` and `allowed_elements`: the fixed formula and the allowed element
  difference of a substructure search.

In an MGF file, a spectrum's NAME names its molecule (spectra with the same NAME
are one molecule), PEPMASS is its precursor m/z and SCANS its number
(`parse_mgf`). Only FASST can search USIs, MGF spectra and MassQL queries: the
StructureMASST page switches to it for them, and on the DomainMASST, LifeMASST
and GeoMASST pages it is chosen under "Advanced search options".

The popover offers an example of each (`static/examples/`, what each holds on
hover). The times are this server's, with the database's blocks in memory:
- `structuremasst_batch_example.csv`, on every page: eleven rows from drugs
  (carbamazepine), bacteria (desferrioxamine B, acyl homoserine lactones),
  algae and cyanobacteria (mycosporine-like amino acids), fungi (aflatoxin B1),
  plants (ferulic acid, genistein, chlorins), the gut (indole-3-propionic acid),
  personal care (avobenzone) and industry (PFOS), with each kind of library
  search: exact, Tanimoto similarity, substructure by a SMARTS pattern, with an
  allowed element difference (C: acyl chains of other lengths) and with a fixed
  formula (C11H11NO2), and class (Chlorins). On the StructureMASST page "Get
  Available Spectra" takes 23 s and the FASSTrecords search 20 s, and ferulic
  acid has spectra of synthesis libraries set aside. GeoMASST maps 3,667 samples
  of 8 of the queries in 23 s (desferrioxamine B, aflatoxin B1 and the acyl
  homoserine lactones match no sample with coordinates and an environment
  material); LifeMASST takes 73 s.
- `structuremasst_batch_example_usi_massql.csv`, on the StructureMASST page: a
  GNPS library spectrum and a raw data scan (shinorine in a *Nostoc* culture,
  MSV000078891) by their USIs, and two queries of the MassQL Compendium (acyl
  homoserine lactones, cupriachelins). FASST searches them in 11 s.
- `structuremasst_batch_example.mgf`, on the StructureMASST page: eight GNPS
  library spectra of seven molecules in both ion modes, desferrioxamine B's two
  under one NAME. FASST searches them in 12 s.

### Synthesis libraries

The spectra of libraries made by chemical synthesis are left out unless asked
for: those whose `GNPS_library_membership` names SYNTHESIS, the multiplexed
synthesis library's partitions (`MULTIPLEX-SYNTHESIS-LIBRARY-ALL-…` and
`-FILTERED-…`, about 760,000 spectra) and `GNPS-SYNTHESIS-CARNITINES`
(`library::synthesis_library`). Every library search (exact, substructure,
similarity, class) sets them aside for each molecule as the spectra arrive
(`Group::synthesis`, filled by `library_groups` when the search has
`exclude_synthesis`), where they are neither listed nor searched.

On the StructureMASST page, a molecule's spectra that include any of them have
the box "Exclude synthesis libraries (516 spectra)", ticked, next to "Remove
selected spectra" and "Keep only selected spectra". Unticked, the molecule's
synthesis spectra join its other spectra, in the table and in the raw data
search; ticked, they are set aside again (`/api/library/synthesis`,
`workflows::synthesis_action`). The session keeps the choice, and spectra a later
search adds for the molecule follow it. The query's heading says how many
spectra are set aside: "Retrieved 392 spectra for molecule (…), leaving out 516
of synthesis libraries." (ferulic acid). A molecule with synthesis spectra only
keeps its tab, with an empty table and the box. "Remove selected spectra" leaves
the set-aside spectra as they are; "Keep only selected spectra" keeps only the
ones selected, so none stay aside. Removing or splitting molecules takes their
set-aside spectra along.

The diagram of a query's library spectra (mass analyzer → ion mode → adduct →
collision energy) chooses the spectra the raw data search takes: a bar clicked
keeps only its spectra, double-clicked leaves them out, each a chip above the
diagram whose × lets them back in. The server keeps the filters with the query
(`Group::filters`; `/api/library/filters`, `workflows::library_filters`) and sets
the spectra they leave out aside, per molecule and where they were
(`Group::filtered`), where they are neither listed nor searched. The diagram shows
the spectra kept, with a note under it ("Filtered to 140 of 392 spectra: Ion Mode =
positive"), and the query's heading says how many are left out ("…, leaving out 252
by the filters of the diagram below."). The filters name the diagram's boxes, in
which ion modes are in lower case and a missing value is "unknown"
(`plots::library_labels`). Spectra a later search adds for the query, and synthesis
spectra put back, are sorted by them as they come; "Keep only selected spectra"
keeps none aside; removing or splitting molecules takes their set-aside spectra
along, and the queries split off keep the filters.

On the DomainMASST, LifeMASST and GeoMASST pages, whose searches go on to the raw
data at once, the box is a search option, ticked, under "Advanced search options";
unticked, a link says so with `synthesis=include`. A query whose spectra are all in
synthesis libraries is not searched: the raw data search names it in a note, or
counts them when there are several (a split search can skip hundreds), that says
where to untick "Exclude synthesis libraries" to search them: under "Advanced
search options" on these pages, under a molecule's spectra on the StructureMASST
page (`nothing_to_search_notes`; queries left without spectra for another reason
get a note of their own). None of these pages
shows the box for a USI, a pasted spectrum or a MassQL query, which have no library
spectra. The server sets synthesis spectra aside only when the search asks for it
(`exclude_synthesis`), as the pages do.

### The raw data results

The raw data results have a tab per molecule or MassQL query, each with a Sankey
diagram of its matching samples and their table. The diagram's four columns are
chosen above it, or with one of its suggested views; both offer only columns in
which some row has a value, none where every row says "missing value"
(`emptyColumns` in `static/common.js`, the rule by which the table hides such
columns: see Big tables). Where a choice kept from before names a column without
values, the first column offered and not chosen yet takes its place.

A bar of a results diagram clicked shows only its rows, in the diagram and in the
table under it, and double-clicked all rows but its (the "others" bar: the rows of
none of the bars beside it). Each filter is a chip above the diagram, removed with
its ×, and several narrow the rows down together. They stay when the diagram's
columns change and while the browser tab stays in the session, until the next raw
data search (`sankeyViews` in `static/app.js`; the server draws and counts the rows
they keep: `paging::RowFilter`, `/api/results/sankey`, `/api/table/match`). They
are a view: the table's CSV has the rows shown, while the DomainMASST, LifeMASST and
GeoMASST pages take all of the molecule's rows. Rows are removed or kept for good ("Remove
selected rows", "Keep only selected rows": the rows chosen in the table, or those
with a column's values, for one molecule or for all of them) when several molecules
were searched; with one, the results have no row actions.

When a raw data search ends, the page shows the Sankey diagram of the tab open,
with its column choices at the top of the window (`showRawSankey` in
`static/app.js`). While it builds its parts anew, the page keeps its height
(`loadState`), so the window stays where it is until then.

### Several molecules or queries: the Consensus tab

When more than one molecule or query matched, a first tab, "Consensus", shows
all of them together: its Sankey starts with the molecule or query
(`query_name`), then body part, division and organism
(`query_name → UBERONBodyPartName → NCBIDivision → NCBITaxonomy`), and the other
suggested views and columns can be chosen as in the other tabs. Its table has
every result set's rows, `query_name` first and every column any of them has: a
sample that several molecules matched has a row for each. The server makes that
table once after each change of the results (`all_results` in
`src/workflows.rs`, kept in the session's memory but not saved); a big one comes
in pages as any big table does. Rows are removed or kept in the molecules' own
tabs, so the Consensus tab has no row actions.

### Saving plots

- **Sankey diagrams** (StructureMASST): "⬇ SVG" and "⬇ PNG" under each diagram
  (`plot()` in `static/app.js`), named after the query and what it shows
  (`sankey_<query>_library_spectra`, `sankey_<query>_<the four columns>`, and
  `sankey_all_<the four columns>` in the Consensus tab); the PNG
  is three times the size on screen. The Plotly toolbar's camera saves the same
  SVG; its select tools are left out (they do nothing on a Sankey).
- **LifeMASST's tree viewer**: "HTML", "Print", "SVG" and "PNG" at its top right,
  of the whole figure with its current filters, named `lifemasst_<tree>` or, with
  one molecule, `lifemasst_<molecule>_<tree>` (`FILE_STEM`, from `TreeInfo::name`;
  on the command line `--file-stem`, by default `lifemasst_<tree file>`). The PNG is
  the SVG drawn at three times its size, or less where a browser could not hold
  the image (16,384 pixels a side, 40 million pixels).
- **DomainMASST's trees**: "Save SVG" and "Save PNG" beside the tree's controls, of
  the whole tree as it is expanded, whatever part is on screen. microbe_masst's
  pages have no working export of their own: after each run the app puts
  `bin/assets/domainmasst_export.js` into the session's tree pages
  (`add_tree_exports` in `src/workflows.rs`), so pages made before get the buttons
  when DomainMASST runs again.
- **GeoMASST's map**: its "Export" menu (SVG, PNG, CSV of the sites).

### Finding text in tables

Every table has a find field above it, which looks in all its text columns, and one
under each column header, which looks in that column only. Typing jumps to the
first row containing the text (in any case), Enter to the next one, Shift+Enter to
the previous one, Esc clears the field. Several fields narrow down together: a row
has to contain each text. What was found is marked, the cell jumped to is outlined,
and a count ("3 of 17") shows where you are. Nothing is hidden, and the order
follows the table's sorting. Columns of links or structure images have no field
(`tableFind` in `static/common.js`).

### Big tables

A table of more than `TABLE_INLINE_ROWS` (10,000) rows, such as the raw data
matches of a broad molecule class (Benzenoids: 275,689 rows, 830 MB as JSON),
comes to the page a page at a time (100 rows; 50 to 1,000 with the selector under
the table), which the server sorts and filters (`src/paging.rs`, `POST
/api/table/rows`). Smaller tables come whole, as the rest of the session does. In
a big table the find fields show only the rows that contain their text, with how
many of all rows do, instead of jumping between them. Rows chosen stay chosen from
page to page, and the row actions apply to all of them (the box in the header
chooses the rows of the page shown). "Download CSV" has the server write the whole
table into the session folder's `tables/` (`POST /api/table/csv`) and downloads it
from there; those files go after 10 minutes once another is written, when the
session leaves the memory, and when the server starts. A molecule's library
spectra come for the first 100 InChIKeys, the ones the page shows.

The raw data results hide the columns in which no row has a value, where every
row says "missing value" (how ReDU marks metadata that was not given): usually
15 to 23 of their 79 columns. Next to the row count it says how many are hidden,
and pointing at that lists them. The CSV download still has them; the column
choice for selecting rows by value leaves them out (`hideEmpty` of `makeTable`),
as do the column choices of the Sankey diagram above the table.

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

### Tolerances in FASST mode

FASST2 takes the precursor and fragment tolerances in Da (`pm_tolerance`,
`fragment_tolerance`), one value per search; only its MassQL queries take ppm
(`TOLERANCEPPM`). FASST mode takes the precursor tolerance in ppm (**Precursor m/z
Tolerance (ppm)**, `prec_ppm`, 30 by default) and turns it into Da query by query:
each query is searched within that many ppm of its precursor m/z
(`Params::precursor_window` in `src/fasst.rs`; 30 ppm is 0.0054 Da at m/z 181 and
0.03 Da at m/z 1,000). FASST2 applies an exact search's `pm_tolerance` twice: to
the hits' unrounded precursor m/z, and again to the Delta Mass it reports, which it
rounds to 0.01 Da (both APIs). Where the two disagree the window narrows: a width
between 0.005 and 0.01 Da keeps the hits within 0.005 Da, one between 0.015 and
0.02 Da those within 0.015 Da, and so on (measured with an aspirin spectrum against
the hits' precursor m/z in FASSTrecords' `scan_table`). At 30 ppm that narrows the
window for precursors at m/z 167–333 (to 0.005 Da, 15–30 ppm), 500–667 and
833–1,000. FASST2 does not hold a modification search's hits to `pm_tolerance`: the
app holds them, and their mass shifts, to the window plus the 0.005 Da the rounding
can hide (`DELTA_MASS_ROUNDING`), so a shift is matched no more finely than that.
FASST2 centres the window on its own reading of the query's precursor m/z; the app
sets only its width, from the library row's `Precursor_MZ`, the MassBank record's,
the uploaded or pasted spectrum's, or, for a USI typed in, what metabolomics-usi
gives. A search without `prec_ppm` (an API client's) uses `prec_tol`, in Da (0.02
when not given). The fragment tolerance stays in Da: in ppm it would differ from
fragment to fragment, which FASST2's single Da value per search cannot express.

A modification search looks for mass shifts up to **Maximum modification mass
(Da)** either way (`max_modification_mass`, 100 by default, also for an API
client that gives none). FASST2 takes that window in whole daltons below and above
the query's precursor m/z (`lower_delta`, `upper_delta`, truncated): the app asks
for the next whole dalton above the maximum, the query's precursor window and the
rounding together (`Params::delta_window` in `src/fasst.rs`), and holds the hits to
the maximum plus the window (`filter_hits`). Modification formula, modification
mass and maximum modification mass are alternatives, side by side with an "or"
between them: typing in one clears the others, and the maximum shows 100 again
when the formula and the mass are left empty. With a formula or a mass the window
is that shift's, whatever its size (`largest_shift` in `src/workflows.rs`), and the
page sends the maximum only without one.

### MassQL queries

The search input also takes a MassQL query: typed into the MassQL box, picked
from the MassQL Compendium in the list under it, or as a batch CSV row whose
query starts with `QUERY` (or whose `type` is `massql`). FASST2 runs it as
written over all the public raw data it indexes (`src/fasst.rs`): the query's
own conditions decide what matches, so it has no library spectra, only FASST
mode searches it, and the score, peak, tolerance and modification settings do
not apply to it. A query is named by its first comment line (`# caffeine`),
otherwise `MassQL_Query`, and is a result set of its own: a name a molecule or
another query already uses gets a number (`MassQL_Query_2`). As in MassQL, a
query can join up to 10 queries with `|||` and finds what any of them finds: a
scan two of them match counts once, with what the first of them matched.

Every scan a query matches counts. For a server whose address is registered with
the FASST operators as a collaborator, FASST2 exports them all
(`POST /api/v2/export`, kind `massql_batch`: one pass over the index for all the
queries a query joins), as Parquet parts of up to a million scans.
StructureMASST downloads each part as soon as FASST2 lists it, while the search
goes on, and DuckDB reads the parts into one row per file: the file's first
matching scan and how many of its scans matched. The parts stay on disk
(`cache/massql_export`) only while they are read. Caffeine's fragment
(`MS2PREC=195.0877 AND MS2PROD=138.0662`) matches 1.4 million scans in 105,000
files, 47,000 samples with ReDU metadata; the search takes about 25 seconds.
FASST2 exports at most 100,000,000 scans of a search and stops one after 4
hours; `FASST_MASSQL_MAX_MATCHES` keeps fewer of each query. Other clients get
FASST2's MassQL jobs (`/api/v2/massql`, one per query joined), which return the
first 100,000 matching scans in the index at most (fewer with
`FASST_MASSQL_MAX_MATCHES`) and stop after 15 minutes: StructureMASST uses them
when FASST2 refuses it an export, and asks for none again until it restarts.
When a limit cuts a search short, the results are the samples of the scans found
until then, and the page says so.

Its results are a molecule's: a row per sample with ReDU metadata, for the first
of the sample's matching scans in the index, with what that scan matched (`MassQL
Match`: the observed m/z of each condition and, for a fragment, its relative
intensity), how many `MS2PROD` conditions it met (`Matched Fragments`) and how
many of the sample's scans matched (`Matching Scans`); for a query of several,
`MassQL Match` starts with the one that matched (`query 2: ...`). DomainMASST
takes `Matched Fragments` as the matching peaks of a match without a cosine, and
keeps a query's matches whatever their number of peaks. In LifeMASST and
GeoMASST the matches have no score, so the score and peaks sliders leave them as
they are.

FASST2 runs only selective queries of MS2 scans (it stores no MS1 scans):
product ion windows of at most 10 Da together, or precursor windows of at most 2
Da. It does not run neutral loss (`MS2NL`) conditions yet (December 2026), and
says so when it refuses a query. A query sees the peaks FASST2 keeps of each
spectrum, the 6 largest per 50 Da with none within 17 Da of the precursor. The
page shows FASST2's own warnings, except its note that queries see the stored
peaks, which the MassQL box's help gives. FASST2 makes two exports at a time for
all its clients and starts the next when one ends; meanwhile the page says the
search waits for FASST2. Clients that are not FASST collaborators may run one
MassQL job at a time (`GET /api/v2/limits`); StructureMASST queues its users'
queries to stay within that.

The MassQL box is one line high, as the other boxes of the search input; clicked,
it opens over their row as a larger editor, with a list under it that offers the
queries of the [MassQL
Compendium](https://github.com/Wang-Bioinformatics-Lab/MassQL_Dashboard)
(`assets/compendium.xlsx`, the queries GNPS2's MassQL dashboard collects) that
use MS2 scans only, with MS2PROD, MS2NL and MS2PREC conditions (the precursor
m/z the one MS1 value), and that FASST2 runs. Picking one puts it into the
box, named after its description (a ChemEcho query after its class and
ionization mode), and the page names its authors and its example analysis; the
box, closed, shows that first line. The
list is `static/massql_compendium.json`, which `bin/update_massql_compendium.py`
writes (`make massql-compendium`): it reads the workbook at its latest commit,
leaves out the queries with MS1 data or conditions or ion mobility, and asks
FASST2 whether it runs each query of the rest (its stream endpoint refuses a
query before any row, and the script closes the request as soon as FASST2
accepts one, which stops that search). The file keeps the queries FASST2
refuses, with its reason, and the page does not offer them; run the script again
when the compendium changes or FASST2 runs more, such as neutral losses.

### A pasted spectrum

The Spectrum box takes one MS/MS spectrum, pasted, with its precursor m/z, on
all three pages. FASST searches it as it searches a spectrum of an uploaded MGF
file, so only FASST mode searches it, and the library search does not apply to
it. Like the MassQL box, it is one line high and, clicked, opens over its
neighbours, with the precursor m/z under the peaks. The server reads the text
(`src/spectrum.rs`) as tools and web pages give spectra:

- one peak per line, m/z and intensity separated by spaces, tabs, commas or
  semicolons; further columns (a relative intensity, an annotation) and lines
  that do not begin with a number (headers) are left aside;
- m/z:intensity pairs (MS-DIAL, MoNA), several peaks on a line separated by
  semicolons (NIST MSP), or one line of numbers, m/z and intensity in turn;
- JSON: `[[m/z, intensity], ...]` (GNPS), a list of `{"mz": ..., "intensity":
  ...}`, or the GNPS USI resolver's download (`peaks`, `precursor_mz`);
- one spectrum of an MGF or MSP file or a MassBank record, whose precursor m/z
  (`PEPMASS`, `PrecursorMZ`, `MS$FOCUSED_ION: PRECURSOR_M/Z`) is searched when
  none is typed. A text with several spectra is refused.

Decimal commas (`138,0662`, as a spreadsheet in German writes numbers) are read
as such where no peak has a decimal point, and a spreadsheet's thousands
separators (`1,250` between tabs) are dropped. Peaks with an intensity of 0 are
left out, and a spectrum may have at most 2,000 peaks. The spectrum is named after
the text's `NAME` (MSP `Name:`, MassBank `CH$NAME:`), else after a first line `#
name`, else after its precursor m/z (`Spectrum_195_0877`). Under the row the page
shows what the server read: the name, the number of peaks and their m/z range,
the precursor m/z, a stick plot of the peaks, and what keeps the spectrum from
being searched (no precursor m/z, no peaks).

### GeoMASST's map layers

A GeoMASST map page carries its matches and background sites, not its map
layers (about 1.3 MB instead of 6.6 MB). The server cuts GeoMASST's layers once
(`src/geomasst/layers.rs`): small ones whole, big ones (base map, detailed land,
ocean depth, state borders) into a coarse world view and groups of 4x4 grid
cells, at `/geomasst/layer/<version>/<piece>`. A map asks for the pieces it shows
and the layers switched on in its "Layers" menu; the map page is sandboxed, so
the GeoMASST page around it fetches each piece once per visit and hands it over
(`autoFrame` in `static/pages.js`). The version changes with the pieces, so the
browser keeps them across visits.

### GeoMASST's molecule maps, export, and the page around the map

With several molecules the server sends one map of them all, and the side list
offers every molecule: picking one shows its own map, drawn in the page from the
combined one and the matches (`#matchData`) - the sites where it was matched,
counted from its own matches (files, date and depth span), with the links,
datasets, sample type and dataset colours of its own matches there (`data-obs`
carries every molecule of a site). There is no limit on how many molecules get a
map any more (the "Maximum separate molecule maps" slider is gone). A molecule's
detection rate divides by every file at the site, each once, whichever molecules
matched it (`data-nhere`); the maps the server drew before, like the GeoMASST
package's, left out files only other molecules were matched in. The combined map
is as before: its markers count a file once per molecule matched in it.

"Export" over the map saves the maps on screen as an image (SVG, or PNG at twice
the screen's size) - the view, colours and filters as they are, each map's title,
the legend and the credits; land cover at 10 m is left out - or their sites as a
table (CSV: coordinates, material, matched files, files at the site, detection
rate, molecules, dates, depths, datasets, whether in view, links). The credits
give the date of the ReDU metadata: the day of the ReDU dump the release was
linked with (`version_table`'s `redu_last_modified`), else the database file's
date.

The GeoMASST page shows the session's last map again when it is opened, and asks
only for what it shows (`/api/geomasst/status`: the session's result names, the
molecules mapped and the last map), not for the session's tables.

### GeoMASST's land cover at 10 m

Zoomed in on a region (a view under about 2.5 degrees across), "Land cover here"
on a GeoMASST map draws ESA WorldCover's land cover at 10 m for the view on screen
(CC BY 4.0; the map prints its credit and a legend while it is shown): water,
built-up land, trees, cropland, grassland, wetland, mangroves and the rest, down to
channels and ponds that Natural Earth leaves out. It is drawn on request, not live:
the images stay while the map is moved or zoomed, nothing is fetched then, and the
button again draws the view on screen (a new set loads over the old one, so the map
shows no gap); x hides it. Its colours are a pale wash over the land colour, so the
sites' markers stay the strongest colour. `src/geomasst/worldcover.rs` draws 256x256 PNGs at
`/geomasst/wc/<version>/<light|dark>/<z>/<x>/<y>` (z 8 to 13, from 300 m to 10 m
pixels) from WorldCover's own files on ESA's public bucket (AWS Open Data, no
account or key): each file is a cloud-optimised GeoTIFF, so an image needs only
its header and the few compressed blocks around it, at the resolution it shows.
Images are kept in `cache/worldcover/` (about 10 kB each) and served from there to
everyone; the oldest go when the folder passes `WORLDCOVER_CACHE_MB` (checked
hourly). At most four are drawn at once, and the server keeps up to 32 blocks
(32 MB) and 512 file headers (about 15 MB) in memory. The images are opaque (each
class already laid over the map's land colour), so the map draws borders, reefs
and the circles of latitude over them, and Natural Earth's generalised rivers and
lakes lie under them.

### Searching from the DomainMASST, LifeMASST and GeoMASST pages

Each of these pages starts from this session's StructureMASST results (on the
GeoMASST and LifeMASST pages all of them or one query, on the DomainMASST page one
query or the samples all of them matched) or from a search of its own: the results
page has no buttons for them, a page is opened from the menu and run there. In a
session without StructureMASST results a page shows its search alone, with no
choice of source (`sourcePicker` in `static/pages.js`).
GeoMASST and LifeMASST take the session's results the same way
(`session_results_for`) and keep them in the session rather than copying them. None
of the pages requires a StructureMASST run first: each offers the StructureMASST
search controls directly — name, SMILES/SMARTS, class label, USI, a pasted spectrum
or a MassQL query, a batch CSV, the library search type and the raw data search
options — and runs the same search behind them. Those controls live in
`static/search.js` (keyed by a page prefix) and the search behind them in
`src/workflows.rs`, so all four pages share one implementation instead of each
growing its own subset of the options. On every page the library search type sits
under the input, with the Tanimoto threshold or the substructure filters beside it;
on these three pages "Advanced search options", collapsed, holds "Exclude synthesis
libraries" and the raw data search options (`searchControls` in `static/pages.js`).
On the GeoMASST page "Find chemical analogues" sits beside "Exclude synthesis
libraries" for an exact structure search. Ticked, it sets FASST, Modification
search and "Unmodified found in same: Raw file", and keeps them so while it applies
(`FIND_SETS` in `static/search.js`); unticked, or with another search type, the
options it replaced come back. A link made while it applies holds what it set, and
the defaults come back in their place. Its maps give each mass shift a map of its
own. The LifeMASST and DomainMASST pages do not offer it: their trees count the
files a molecule was found in, and the analogues it keeps are all in files that
count already, so neither tree would change.
The library search type is offered only where the input leaves a choice: a SMARTS
pattern is always searched as a substructure, and a class label, a USI, a pasted
spectrum or a MassQL query has no structure to compare (the class search takes
every library molecule in the class), so for those the search is stated instead.
The fixed formula and the allowed element difference show only for substructure
searches, the one kind that applies them, and only then are they sent.

A search from one of these pages runs the library search and the raw data search in
one go, without stopping at the library entries as the StructureMASST page does.
The page shows them all the same, under the Run button: "Available Library
Entries", collapsed, as on the StructureMASST page (one tab per query: its spectra,
their library Sankey, its molecules, their spectra by InChIKey;
`SearchUI.libraryTab` in `static/search.js`, which the StructureMASST page uses
too), but without what changes them there (the Sankey's filters, the Remove, Keep
and Split buttons, a molecule's synthesis box): the raw data are searched already.
They are the entries of the molecules searched on the page that it shows, kept with
its matches (`StoredMatches::library`, beside the matches as
`matches.library.json`; DomainMASST, whose trees stay for every molecule searched
there, in `domainmasst/library.json`) and served by `GET /api/<page>/library`. A
stored search from before searches kept their entries finds them again the first
time it is reused, without searching raw data again.

The LifeMASST and GeoMASST pages count a query's matches as one molecule: a class,
substructure or similarity search is one column of the tree and one molecule on the
map, found wherever any of its molecules was. "Split each molecule into a separate
search", under the search controls of these two pages (shown for a class, a
substructure or a similarity search and for a batch file), searches each library
molecule found on its own instead (`split_queries`, the StructureMASST page's
"Split each molecule into separate query" before the raw data search), so each is a
molecule of its own with its own matches: named `<Compound_Name>_<n>`, as that
button names them, with a further number where a query already has the name. The
numbers follow the order of the library entries, which is the same each time a
search runs: substructure and similarity searches, which the library database
returns in no fixed order, list the molecules with most spectra first
(`in_stable_order`). A link keeps the split (`split=1`).

The map and the tree carry sliders of their own for the minimum score (Cosine,
Entropy or Reverse Cosine) and the minimum number of matching peaks, to see how
stricter matches change them. They filter in the page, without building it
again, from the matches already found: they can only narrow those down, so the
search's own thresholds are the lowest settings.

- GeoMASST: the map holds every match with its score and peaks (`#matchData`,
  sorted so each marker's matches are one slice, `MatchIndex` in
  `src/geomasst/mod.rs`); a marker shows when any of its matches is kept and
  counts only those (size, detection rate, date and depth span, the colours that
  follow them). Colours by dataset or sample type, the shift classes and a
  site's list of molecules stay the site's over all its matches. A match without
  a score (or peaks) is kept only at the lowest setting, as on the server, unless
  its molecule has none at all - a MassQL query's matches stay at every setting.
- LifeMASST: each NCBI taxon keeps the (score, peaks) pairs no other of its
  matches beats on both (`masstFrontier_*` in `lifemasst_input_summary.tsv`); the
  merge collects them per tree taxon and level it is painted at
  (`tree_strictness.json`, beside `merged_metadata.tsv`, which stays as it was),
  and the tree viewer paints the finest level left, under "Filter rows". A MassQL
  query's matches have no pairs, so the tree paints them at every setting; a tree
  of MassQL queries alone has no sliders.

A search from the GeoMASST page keeps only the matched samples its map can draw,
the ones with coordinates on the globe and an environment material
(`geomasst::mappable`, the rule by which the map leaves out the rest), as early as
each kind of search allows: FASSTrecords before it builds the samples' table
(`Samples::Mappable` in `records::search`), MassQL before its results are made,
FASST last (after "only analogues found where the parent was", which counts all
of the parent's samples). Mapping the session's StructureMASST results applies
the same rule. The map is the one all samples give, and its caption counts the
samples on it. For cholic acid (21.3 million FASSTrecords matches in 127,235
samples, 3,299 of them on the map) the search took 16 s instead of 65 s, with
the database's blocks in memory both times. A search stored before the page kept
only these samples is stored again without the others the first time it is
reused.

The DomainMASST page draws microbe_masst's trees (microbes, microbiomes, tissues,
foods, plants, personal care products, and all of them combined when two or more
have matches) of each molecule its search finds, into the session's `domainmasst/`
folder (`workflows::domainmasst_search`, `POST /api/domainmasst/run`), and those of
the session's StructureMASST results, of one query or of the samples all of them
matched (`POST /api/domainmasst`), into the session folder itself, so a name can
have both. A molecule drawn again gets new trees, the others' stay, and the page
shows one tree at a time, picked by molecule (a grey "searched here" after one
searched on the page) and tree; the tree chosen stays for the next molecule and the
next run.

Under StructureMASST's paper, the menu's "Cite" names the paper of the tree shown
(`DOMAINS` in `static/pages.js`, `SMA.citeAlso`): microbeMASST (Nature Microbiology
2024), microbiomeMASST (bioRxiv 2026), tissueMASST (bioRxiv 2025), foodMASST (npj
Science of Food 2022) and plantMASST (bioRxiv 2024). The trees of personal care
products and the trees combined have none. While a tree is shown, the menu's
"Contributors" add its people after Yasin El Abiead (`SMA.contributorsAlso`):
Simone Zuffa and Robin Schmid for microbeMASST, Vincent Charron-Lamoureux for
microbiomeMASST, Simone Zuffa for tissueMASST, and Paulo Wender P. Gomes, Helena
Mannochio-Russo and Robin Schmid for plantMASST.

A search started on these pages is stored in the session and reused while its
input and settings stay the same. A name typed and not yet looked up is looked
up on PubChem when Run is clicked, and its first suggestion searched, in the
same click (also for "Get Available Spectra").

Once a page shows molecules, "Add to existing" next to its Run button adds the
next search's molecules to them instead of replacing them, each as a molecule of
its own, as in a batch search: a search for one structure is named after what was
typed into the name field (otherwise Input_query), and a name another search
already uses gets a number (Input_query_2). Repeating a search - the sliders do -
only refreshes its own molecules. What a page shows is kept in the session folder
(`geomasst_matches.json`, `lifemasst/matches.json`); the last search run from it
separately (`geomasst_search.json`, `lifemasst/search.json`,
`domainmasst/search.json`). Molecules added
from different kinds of search share the map as they are: one searched without
modifications counts as exact matches (mass shift 0) beside an analogue
search's molecule, and with different scores (Cosine, Entropy, Reverse Cosine)
the map's slider reads "min. score" and applies to each match's own score.

An analogue search (modification search on) gets a bar of switches on the GeoMASST
map, to try out ways of reading one before we settle on some: names for the mass
shifts from their exact masses, a mass-shift spectrum above the maps, fading by
score, only analogues found where the parent was, and colouring by kind of
transformation or by the share of analogues at a site (see the GeoMASST README).

### The AI box

Every page's row of input boxes ends with an "AI" box (`static/ai.js`). It opens a
chat, docked at the bottom right of the window, in which a visitor describes a search
in words: GNPS2's AI fills in the page's boxes and settings, presses its buttons and
says what it did and what the page reported, each step listed in the chat with its
arguments and result under it. While a page's row of boxes is hidden (a DomainMASST,
LifeMASST or GeoMASST page taking this session's StructureMASST results), a "✦ AI"
button at the window's corner opens the chat; the same button brings a minimized
chat back.

The browser talks to GNPS2's AI service, `https://ai.gnps2.org`, directly, through
the lab's shared client (`https://apps.gnps2.org/static/gnps2ai/gnps2ai.js`, loaded
when the chat is first opened), as the AI apps of
[NextGenWebApps](https://github.com/Wang-Bioinformatics-Lab/NextGenWebApps) do. The
visitor signs in there with their GNPS2 account, and the replies count against that
account's hourly AI quota; this server never sees the password, the sign-in or the
chat. The menu at the top of the chat lists the service's models, one hosted at UCR
(its model or label starting with "ucr") chosen first, as the lab's apps have it; the
one picked is remembered. The conversation is kept for the browser tab and page
(`sessionStorage`) until **Clear**.

`GNPS2_AI_BASE` chooses the service: `https://ai.gnps2.org` when unset, another
http(s) address for another one, and empty, `off`, `0`, `false` or `no` for none: the
row of boxes then has no AI box. `GET /api/limits` tells the pages (`"ai"`: the
address, or null), and the pages' Content-Security-Policy lets them load scripts from
`https://apps.gnps2.org` and connect to the service only while the box is on.

**The service has to accept this site.** It answers browsers only from the origins in
its CORS settings (`CORS_ORIGINS` of the service, in WebAgentPrototype), which list
`https://apps.gnps2.org`. Until `https://structure-masst.gnps2.org` is added there
(and the address of any other server of StructureMASST that should have the box, such
as `http://localhost:5077`), the chat says "GNPS2's AI service could not be reached
from this page".

**The AI can do on a page what its visitor can do there, through the page's own
controls, and nothing else.** It has no endpoint on this server and no access to the
session's files: the searches it starts are sent by the page's code, with the same
checks, limits and usage counts as the visitor's own. The service streams text only,
so the AI asks for a tool in a fenced block (```` ```tool ```` holding one JSON
object); the page runs the reply's blocks in order, each on the page as the one
before left it, skips those after one that failed, sends the results back and asks
again, at most 8 times for one message:

| tool | what the page does |
|---|---|
| `set_input` | fills one input box (name, SMILES/SMARTS, class label, USI, MassQL query, MassQL Compendium query, or spectrum and precursor m/z) through the box's own code: a name is looked up on PubChem as typing it does, and another of PubChem's suggestions can be taken |
| `set_batch`, `clear_batch` | adds a batch CSV as "Add batch file" does, with its limits; a row's name without a query is looked up on PubChem; the file can be downloaded from the line that names it |
| `find_class`, `find_massql` | looks through the options of the class label and MassQL Compendium menus |
| `set` | changes settings: only controls marked `data-ai`, while shown and enabled, to a value the control offers or a number within its limits, through the events a click or typing fires (a collapsed section is opened first) |
| `run` | presses a run button the page registers (`SearchAI.attach` in `static/app.js` and `static/pages.js`), while it is shown and enabled, at most 4 times for one message, and waits until the page is done |

The prompt (`systemPrompt` in `static/ai.js`) describes StructureMASST, the page,
the tools, the settings and the buttons, and ends with what the page shows: the input
boxes, each setting shown with its value and what it allows, the buttons, the results
in short, and the input and settings each run button was last pressed with (by the AI
or by hand), so that results are not taken for those of settings changed since. The
results in short are the library entries and, on the StructureMASST page, the
matching samples of each molecule with where they are from: the largest bars of the
results' Sankey diagram for sample type, organism, body part, disease, country,
environment material, health status and sex, and the number of datasets (of all
molecules together beyond three); on the other pages, what is on the map or tree.
The AI is told never to write SMILES, USIs or MassQL queries for a named compound
from memory, but to let the page look the name up and to check what PubChem found. **Stop** stops waiting for the AI or for a search; a search already sent goes
on, and the page shows it when it ends.

A setting is offered to the AI by marking its control: `data-ai="<key>"`, with
`data-ai-value` for an option whose value is an internal one, and `data-ai-min`,
`data-ai-max` or `data-ai-number` for a text box that takes a number, plus a line for
the key in `KEY_DOCS` (`static/ai.js`) and the key in the page's `keys`.

To try the box without a GNPS2 account, run the stand-in service
`tests/gnps2ai_standin.py` (it signs in `tester` with `pw`) and start the server with
`GNPS2_AI_BASE=http://127.0.0.1:8791`. It replies with text queued by
`POST /_script`, or, started with `--human <dir>`, with what is written into
`<dir>/reply_<n>.txt` for each request it saves as `<dir>/req_<n>.json`.
