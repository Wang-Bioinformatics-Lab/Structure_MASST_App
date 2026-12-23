//! StructureMASST web server.
//!
//! Serves the browser UI (static/), the JSON API (src/api.rs) and runs the
//! chemistry/pandas work in a Python compute worker (bin/compute_worker.py).

mod api;
mod archive;
mod chem;
mod db;
mod external;
mod fasst;
mod geomasst;
mod jobs;
mod library;
mod lifemasst;
mod links;
mod names;
mod paging;
mod plots;
mod pyfmt;
mod records;
mod redu;
mod session;
mod spectrum;
mod store;
mod table;
mod validate;
mod worker;
mod workflows;

/// mimalloc gives memory back to the system when big sessions and results are
/// dropped; glibc's allocator keeps most of it in its per-thread arenas.
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

use axum::routing::get_service;
use axum::Router;
use base64::Engine;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use std::time::Duration;
use tower_http::compression::predicate::{DefaultPredicate, NotForContentType, Predicate};
use tower_http::compression::CompressionLayer;
use tower_http::services::{ServeDir, ServeFile};
use tower_http::set_header::SetResponseHeaderLayer;
use tower_http::trace::TraceLayer;
use axum::http::{header, HeaderValue};

/// GNPS2's AI service, which the search form's "AI" box calls from the browser
/// (static/ai.js) on the visitor's GNPS2 account, unless GNPS2_AI_BASE names
/// another (a development copy) or turns the box off ("off").
pub const AI_DEFAULT: &str = "https://ai.gnps2.org";
/// Where the lab's shared client for it is served (static/gnps2ai/gnps2ai.js there).
const AI_CLIENT_ORIGIN: &str = "https://apps.gnps2.org";

/// The AI service's address from GNPS2_AI_BASE: the default when unset, None
/// (no AI box) for "off" or anything that is not an http(s) address.
fn ai_base_from(v: Option<&str>) -> Option<String> {
    let v = match v.map(str::trim) {
        None => return Some(AI_DEFAULT.into()),
        Some(v) => v,
    };
    if matches!(v.to_ascii_lowercase().as_str(), "" | "off" | "0" | "false" | "no") {
        return None;
    }
    match reqwest::Url::parse(v) {
        Ok(u) if matches!(u.scheme(), "http" | "https") && u.host_str().is_some() => Some(v.trim_end_matches('/').to_string()),
        _ => {
            tracing::warn!("GNPS2_AI_BASE {v:?} is not an http(s) address: the AI box is off");
            None
        }
    }
}

/// Content Security Policy for the app pages: only this server's scripts, the
/// pinned CDN libraries (Tabulator, Plotly) and the GNPS analytics may run; with
/// the AI box on, also the lab's AI client, which may call the AI service.
fn page_csp(ai_base: Option<&str>) -> String {
    let ai = ai_base.and_then(|b| reqwest::Url::parse(b).ok()).map(|u| u.origin().ascii_serialization());
    let (script, connect) = match &ai {
        Some(origin) => (format!(" {AI_CLIENT_ORIGIN}"), format!(" {origin}")),
        None => (String::new(), String::new()),
    };
    format!(
        "default-src 'self'; \
script-src 'self' https://unpkg.com https://cdn.jsdelivr.net https://analytics.gnps2.org https://analytics-api.gnps2.org{script}; \
style-src 'self' 'unsafe-inline' https://unpkg.com https://fonts.googleapis.com; \
font-src 'self' https://fonts.gstatic.com; img-src 'self' data: blob:; \
connect-src 'self' https://analytics.gnps2.org https://analytics-api.gnps2.org{connect}; \
frame-src 'self'; worker-src 'self' blob:; object-src 'none'; base-uri 'self'; form-action 'self'; frame-ancestors 'self'"
    )
}

/// A day as 2026-12-05 (UTC).
pub fn iso_date(t: std::time::SystemTime) -> String {
    let days = t.duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() / 86_400).unwrap_or(0) as i64;
    let (y, m, d) = civil_from_days(days);
    format!("{y:04}-{m:02}-{d:02}")
}

/// Days since 1970-01-01 to (year, month, day) (Howard Hinnant's civil_from_days).
pub fn civil_from_days(days: i64) -> (i64, i64, i64) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    (yoe + era * 400 + i64::from(m <= 2), m, d)
}

/// Days since 1970-01-01 of a date written 2026-12-05 (anything after the day is ignored).
pub fn days_from_iso(s: &str) -> Option<i64> {
    let d = s.get(..10)?;
    let (y, m, dd): (i64, i64, i64) = (d.get(..4)?.parse().ok()?, d.get(5..7)?.parse().ok()?, d.get(8..10)?.parse().ok()?);
    if !(1..=12).contains(&m) || !(1..=31).contains(&dd) {
        return None;
    }
    // Howard Hinnant's days_from_civil
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let mp = (m + 9) % 12;
    let doy = (153 * mp + 2) / 5 + dd - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    Some(era * 146_097 + doe - 719_468)
}

/// The date in an index name bin/update_redu_table.py gives the ReDU table's index
/// (idx_redu_mri_id_int_20261125 -> 2026-11-25).
/// The day of the ReDU dump a release was linked with: its `redu_last_modified`
/// ("Mon, 07 Dec 2026 02:28:17 GMT", the dump's Last-Modified) as 2026-12-07.
fn redu_day(last_modified: &str) -> Option<String> {
    fasst::httpdate_parse(last_modified.trim()).map(iso_date)
}

#[cfg(test)]
mod date_tests {
    #[test]
    fn the_redu_date_is_the_day_of_the_dump() {
        assert_eq!(super::redu_day("Mon, 07 Dec 2026 02:28:17 GMT").as_deref(), Some("2026-12-07"));
        assert_eq!(super::redu_day(""), None);
        assert_eq!(super::redu_day("2026-12-07"), None);
    }
}

pub struct Config {
    pub root: PathBuf,
    pub python: String,
    pub host: String,
    pub port: u16,
    pub session_dir: PathBuf,
    pub smarts_api_key: String,
    /// LifeMASST's maps of plant distributions (src/lifemasst/plant_map.rs): off
    /// unless LIFEMASST_PLANT_MAPS=1, while it is being decided what they are for
    pub plant_maps: bool,
    /// the AI service the search form's "AI" box calls (GNPS2_AI_BASE); None: no AI box
    pub ai_base: Option<String>,
}

impl Config {
    fn from_env() -> Self {
        let root = std::env::var("STRUCTUREMASST_ROOT")
            .map(PathBuf::from)
            .unwrap_or_else(|_| std::env::current_dir().expect("cwd"));
        // keys.env holds SMARTS_API_KEY (same file the Streamlit app read)
        let _ = dotenvy::from_path(root.join("keys.env"));
        Config {
            python: std::env::var("STRUCTUREMASST_PYTHON").unwrap_or_else(|_| "python".into()),
            host: std::env::var("HOST").unwrap_or_else(|_| "0.0.0.0".into()),
            port: std::env::var("PORT").ok().and_then(|p| p.parse().ok()).unwrap_or(5000),
            session_dir: std::env::var("SESSION_DIR").map(PathBuf::from).unwrap_or_else(|_| root.join("sessionoutput")),
            smarts_api_key: std::env::var("SMARTS_API_KEY").unwrap_or_default(),
            plant_maps: std::env::var("LIFEMASST_PLANT_MAPS").is_ok_and(|v| matches!(v.trim(), "1" | "true" | "yes")),
            ai_base: ai_base_from(std::env::var("GNPS2_AI_BASE").ok().as_deref()),
            root,
        }
    }
}

pub struct AppState {
    pub cfg: Config,
    pub sessions: session::SessionStore,
    pub jobs: jobs::JobStore,
    pub worker: worker::PyWorker,
    pub http: reqwest::Client,
    /// ClassyFire class labels (loaded once from the worker)
    pub classes: tokio::sync::OnceCell<Vec<String>>,
    render_cache: Mutex<HashMap<(String, u32), Vec<u8>>>,
    /// The FASSTrecords database (`FASSTRECORDS_DB`, src/db.rs).
    pub db: Arc<db::Db>,
    /// The ReDU table, loaded once and shared by every search (src/redu.rs).
    redu: tokio::sync::OnceCell<Arc<redu::Redu>>,
    /// FASST client shared by every search (its pacing and limits are per server)
    pub fasst: fasst::Fasst,
    /// GeoMASST's map template and basemap layers, read once
    geo_assets: tokio::sync::OnceCell<Arc<geomasst::Assets>>,
    /// structure drawings for GeoMASST's maps, by SMILES
    svg_cache: Mutex<HashMap<String, String>>,
    /// LifeMASST's reference tables, read once
    life: tokio::sync::OnceCell<Arc<lifemasst::LifeData>>,
    /// the library table's index by InChIKey block and class (src/library.rs)
    lib_index: tokio::sync::OnceCell<Arc<library::LibIndex>>,
    /// how current the ReDU sample metadata is (see redu_date)
    redu_date: tokio::sync::OnceCell<String>,
    /// ReDU's files per taxon, per lineage level (see files_per_taxon)
    taxon_files: Mutex<HashMap<String, Arc<HashMap<String, i64>>>>,
    /// tools whose reference data was found complete (checked once per server)
    ready_tools: Mutex<std::collections::HashSet<String>>,
    /// ESA WorldCover at 10 m for zoomed-in GeoMASST maps (drawn once, kept on disk)
    pub worldcover: Arc<geomasst::worldcover::WorldCover>,
}

impl AppState {
    /// The shared ReDU table. It is loaded when the server starts; a search that
    /// needs it earlier waits for it.
    pub async fn redu(&self) -> anyhow::Result<Arc<redu::Redu>> {
        let db = self.db.clone();
        let cache = redu::cache_dir(&self.cfg.root);
        let r = self
            .redu
            .get_or_try_init(|| async move {
                let path = db.path().to_path_buf();
                let r = db.run(move |conn| redu::load(conn, &path, &cache)).await?;
                tracing::info!("ReDU table ready: {} rows, about {} MB", r.len(), r.memory_bytes() / 1_000_000);
                anyhow::Ok(Arc::new(r))
            })
            .await?;
        Ok(r.clone())
    }

    /// ClassyFire class labels for the class search (from the library index).
    pub async fn classes(&self) -> anyhow::Result<&Vec<String>> {
        self.classes.get_or_try_init(|| async { anyhow::Ok(self.lib_index().await?.class_labels.clone()) }).await
    }

    /// The library table's index (built at start, or read from its copy on disk).
    pub async fn lib_index(&self) -> anyhow::Result<Arc<library::LibIndex>> {
        let db = self.db.clone();
        let cache = redu::cache_dir(&self.cfg.root);
        let ix = self
            .lib_index
            .get_or_try_init(|| async move {
                let path = db.path().to_path_buf();
                let ix = db.run(move |conn| library::LibIndex::load(conn, &path, &cache)).await?;
                anyhow::Ok(Arc::new(ix))
            })
            .await?;
        Ok(ix.clone())
    }

    /// GeoMASST's background layer - ReDU's environmental samples with coordinates
    /// and a material - without the files among the matches (from the shared ReDU table).
    pub async fn geo_background(&self, hit_files: &std::collections::HashSet<String>) -> anyhow::Result<table::Table> {
        Ok(self.redu().await?.background_table(hit_files))
    }

    /// The date of the ReDU sample metadata the maps show, for their credits: the
    /// day of the ReDU dump the release was linked with (`redu_last_modified` of
    /// its version_table), else the database file's date.
    pub async fn redu_date(&self) -> String {
        self.redu_date
            .get_or_init(|| async {
                self.db.release("redu_last_modified").and_then(redu_day).unwrap_or_else(|| {
                    std::fs::metadata(self.db.path()).and_then(|m| m.modified()).map(iso_date).unwrap_or_default()
                })
            })
            .await
            .clone()
    }

    /// ReDU's files per taxon of a lineage level (NCBISpecies, NCBIFamily, …), for
    /// the tree page's "matched in 3 of 120 files" (from the shared ReDU table).
    pub async fn files_per_taxon(&self, level: &str) -> anyhow::Result<Arc<HashMap<String, i64>>> {
        if let Some(m) = self.taxon_files.lock().unwrap().get(level) {
            return Ok(m.clone());
        }
        let redu = self.redu().await?;
        let level_name = level.to_string();
        let counts = tokio::task::spawn_blocking(move || redu.files_per_taxon(&level_name)).await?;
        let counts = Arc::new(counts);
        self.taxon_files.lock().unwrap().insert(level.to_string(), counts.clone());
        Ok(counts)
    }

    /// Whether a tool's reference data was found complete before (see ensure_ready).
    pub fn tool_ready(&self, tool: &str) -> bool {
        self.ready_tools.lock().map(|s| s.contains(tool)).unwrap_or(false)
    }

    pub fn set_tool_ready(&self, tool: &str) {
        if let Ok(mut s) = self.ready_tools.lock() {
            s.insert(tool.to_string());
        }
    }

    /// GeoMASST's template and basemap layers (loaded on first use, then shared).
    pub async fn geo_assets(&self) -> anyhow::Result<Arc<geomasst::Assets>> {
        let dir = self.cfg.root.join("external/GeoMASST/geomasst");
        let a = self
            .geo_assets
            .get_or_try_init(|| async move { tokio::task::spawn_blocking(move || geomasst::Assets::load(&dir).map(Arc::new)).await? })
            .await?;
        Ok(a.clone())
    }

    /// LifeMASST's reference tables (loaded on first use, then shared).
    pub async fn life_data(&self) -> anyhow::Result<Arc<lifemasst::LifeData>> {
        let dir = self.cfg.root.join("external/LifeMASST/data");
        let d = self
            .life
            .get_or_try_init(|| async move { tokio::task::spawn_blocking(move || lifemasst::LifeData::load(&dir).map(Arc::new)).await? })
            .await?;
        Ok(d.clone())
    }

    /// RDKit drawings of molecules (name -> SMILES) for GeoMASST's cards, cached by SMILES.
    pub async fn structure_svgs(&self, items: &indexmap::IndexMap<String, String>) -> indexmap::IndexMap<String, String> {
        let mut out = indexmap::IndexMap::new();
        let mut missing = serde_json::Map::new();
        {
            let cache = self.svg_cache.lock().unwrap();
            for (name, smi) in items {
                match cache.get(smi) {
                    Some(svg) => {
                        out.insert(name.clone(), svg.clone());
                    }
                    None => {
                        missing.insert(name.clone(), serde_json::json!(smi));
                    }
                }
            }
        }
        if !missing.is_empty() {
            let drawn: HashMap<String, String> =
                self.worker.call_as("structure_svgs", serde_json::json!({"items": missing})).await.unwrap_or_default();
            let mut cache = self.svg_cache.lock().unwrap();
            if cache.len() > 5000 {
                cache.clear();
            }
            for (name, smi) in items {
                if let Some(svg) = drawn.get(name) {
                    cache.insert(smi.clone(), svg.clone());
                    out.insert(name.clone(), svg.clone());
                }
            }
        }
        // in the order asked for
        items.keys().filter_map(|k| out.get(k).map(|v| (k.clone(), v.clone()))).collect()
    }

    /// RDKit depiction of a SMILES (cached).
    pub async fn render_png(&self, smiles: &str, size: u32) -> Option<Vec<u8>> {
        let key = (smiles.to_string(), size);
        if let Some(png) = self.render_cache.lock().unwrap().get(&key) {
            return Some(png.clone());
        }
        let v = self.worker.call("render", serde_json::json!({"smiles": smiles, "size": size})).await.ok()?;
        let png = base64::engine::general_purpose::STANDARD.decode(v.as_str()?).ok()?;
        let mut cache = self.render_cache.lock().unwrap();
        if cache.len() > 5000 {
            cache.clear();
        }
        cache.insert(key, png.clone());
        Some(png)
    }
}

#[tokio::main]
async fn main() -> anyhow::Result<()> {
    tracing_subscriber::fmt()
        .with_env_filter(tracing_subscriber::EnvFilter::try_from_default_env().unwrap_or_else(|_| "info,tower_http=warn".into()))
        .init();

    let cfg = Config::from_env();
    std::fs::create_dir_all(&cfg.session_dir)?;
    let addr = format!("{}:{}", cfg.host, cfg.port);
    let static_dir = cfg.root.join("static");

    let db_path = db::configured_path(&cfg.root);
    let db = db::Db::open(&db_path, &redu::cache_dir(&cfg.root).join("duckdb_tmp"))?;
    tracing::info!(
        "FASSTrecords database: {} (release {}, {})",
        db_path.display(),
        db.release("version").unwrap_or("?"),
        db.release("date").unwrap_or("undated")
    );
    let http = reqwest::Client::builder().build()?;
    let worldcover = Arc::new(geomasst::worldcover::WorldCover::new(http.clone(), &redu::cache_dir(&cfg.root)));
    let state = Arc::new(AppState {
        db,
        redu: tokio::sync::OnceCell::new(),
        fasst: fasst::Fasst::new()?.with_export_dir(redu::cache_dir(&cfg.root).join("massql_export")),
        geo_assets: tokio::sync::OnceCell::new(),
        svg_cache: Mutex::new(HashMap::new()),
        life: tokio::sync::OnceCell::new(),
        lib_index: tokio::sync::OnceCell::new(),
        redu_date: tokio::sync::OnceCell::new(),
        taxon_files: Mutex::new(HashMap::new()),
        ready_tools: Mutex::new(Default::default()),
        sessions: session::SessionStore::new(cfg.session_dir.clone()),
        jobs: jobs::JobStore::default(),
        worker: worker::PyWorker::new(cfg.python.clone(), cfg.root.clone()),
        http,
        worldcover,
        classes: tokio::sync::OnceCell::new(),
        render_cache: Mutex::new(HashMap::new()),
        cfg,
    });
    state.worker.start().await?;
    {
        // tables written for download before the server stopped (src/paging.rs),
        // and the parts of MassQL exports read then (src/fasst.rs)
        let root = state.cfg.session_dir.clone();
        let st = state.clone();
        tokio::task::spawn_blocking(move || {
            let n = paging::clear_all_downloads(&root);
            if n > 0 {
                tracing::info!("Tables written for download removed from {n} session folders");
            }
            st.fasst.clear_exports();
        });
    }
    // LifeMASST's local Wikidata copy, fetched again when it gets old
    lifemasst::keep_wikidata_current(state.clone());
    {
        let st = state.clone();
        tokio::spawn(async move {
            if let Err(e) = st.redu().await {
                tracing::error!("could not load the ReDU table: {e:#}");
            }
            if let Err(e) = st.lib_index().await {
                tracing::error!("could not index the library table: {e:#}");
            }
            // the first query of a fresh DuckDB instance reads the tables'
            // metadata (seconds on a cold disk): done now, not in the first search
            let started = std::time::Instant::now();
            let warm = st
                .db
                .run(|conn| {
                    conn.query_row("SELECT count(*) FROM library_table WHERE rowid = 0", [], |r| r.get::<_, i64>(0))?;
                    conn.query_row("SELECT count(*) FROM hits_by_spectrum WHERE spectrum_id_int = 1", [], |r| r.get::<_, i64>(0))?;
                    anyhow::Ok(())
                })
                .await;
            match warm {
                Ok(()) => tracing::info!("FASSTrecords database ready ({:.1}s)", started.elapsed().as_secs_f64()),
                Err(e) => tracing::error!("could not read the FASSTrecords database: {e:#}"),
            }
        });
    }

    // Housekeeping: sessions nobody used for SESSION_IDLE_MINUTES (20) leave the
    // memory (they stay on disk and are read again when reopened), so memory
    // follows the people active now, not everyone of the last hours; old
    // finished jobs are dropped.
    {
        let st = state.clone();
        let idle = std::env::var("SESSION_IDLE_MINUTES").ok().and_then(|v| v.parse::<u64>().ok()).unwrap_or(20).max(1);
        // GeoMASST's 10 m land cover images stay under WORLDCOVER_CACHE_MB (2048) on disk
        let wc_cap = std::env::var("WORLDCOVER_CACHE_MB").ok().and_then(|v| v.parse::<u64>().ok()).unwrap_or(2048) * 1_000_000;
        tokio::spawn(async move {
            let mut tick = tokio::time::interval(Duration::from_secs(60));
            let mut minutes: u64 = 0;
            loop {
                tick.tick().await;
                st.sessions.evict_idle(Duration::from_secs(idle * 60));
                st.jobs.cleanup(Duration::from_secs(3600));
                minutes += 1;
                if minutes % 60 == 0 {
                    let wc = st.worldcover.clone();
                    tokio::task::spawn_blocking(move || match wc.prune(wc_cap) {
                        Ok((removed, kept)) if removed > 0 => tracing::info!("WorldCover images: {removed} removed, {} MB kept", kept / 1_000_000),
                        Err(e) => tracing::warn!("WorldCover images not pruned: {e:#}"),
                        _ => {}
                    });
                }
            }
        });
    }

    match &state.cfg.ai_base {
        Some(base) => tracing::info!("AI box: {base}"),
        None => tracing::info!("AI box: off"),
    }
    let page_csp = HeaderValue::from_str(&page_csp(state.cfg.ai_base.as_deref())).expect("a header value");
    let page = |f: &str| {
        use tower::Layer;
        let csp = SetResponseHeaderLayer::overriding(header::CONTENT_SECURITY_POLICY, page_csp.clone());
        let xfo = SetResponseHeaderLayer::overriding(header::X_FRAME_OPTIONS, HeaderValue::from_static("SAMEORIGIN"));
        get_service(xfo.layer(csp.layer(ServeFile::new(static_dir.join(f)))))
    };
    let app = Router::new()
        .merge(api::router())
        .route_service("/", page("index.html"))
        .route_service("/domainmasst", page("domainmasst.html"))
        .route_service("/lifemasst", page("lifemasst.html"))
        .route_service("/geomasst", page("geomasst.html"))
        .route_service("/logo.png", get_service(ServeFile::new(state.cfg.root.join("logo.png"))))
        .nest_service("/static", ServeDir::new(&static_dir))
        // Pages and scripts: the browser asks every time whether its copy is still
        // current (a cheap 304 when it is), so an update reaches everybody at once
        // instead of after hours of heuristic caching. API responses set their own.
        .layer(SetResponseHeaderLayer::if_not_present(header::CACHE_CONTROL, HeaderValue::from_static("no-cache")))
        .layer(SetResponseHeaderLayer::if_not_present(header::X_CONTENT_TYPE_OPTIONS, HeaderValue::from_static("nosniff")))
        .layer(SetResponseHeaderLayer::if_not_present(header::REFERRER_POLICY, HeaderValue::from_static("strict-origin-when-cross-origin")))
        // (not ZIP files: they are compressed already)
        .layer(CompressionLayer::new().compress_when(DefaultPredicate::new().and(NotForContentType::const_new("application/zip"))))
        .layer(TraceLayer::new_for_http())
        .with_state(state.clone());

    tracing::info!("StructureMASST listening on http://{addr}");
    let listener = tokio::net::TcpListener::bind(&addr).await?;
    axum::serve(listener, app).await?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_ai_box_calls_gnps2s_ai_unless_told_otherwise() {
        assert_eq!(ai_base_from(None).as_deref(), Some("https://ai.gnps2.org"));
        assert_eq!(ai_base_from(Some("http://localhost:8765/")).as_deref(), Some("http://localhost:8765"));
        for off in ["off", "OFF", "", "  ", "0", "no", "ftp://ai.gnps2.org", "ai.gnps2.org"] {
            assert_eq!(ai_base_from(Some(off)), None, "{off:?}");
        }
    }

    #[test]
    fn the_pages_may_reach_the_ai_service_only_when_the_box_is_on() {
        let on = page_csp(Some("https://ai.gnps2.org"));
        assert!(on.contains("connect-src 'self' https://analytics.gnps2.org https://analytics-api.gnps2.org https://ai.gnps2.org;"), "{on}");
        assert!(on.contains("https://analytics-api.gnps2.org https://apps.gnps2.org;"), "{on}");
        // a development copy: its origin only
        assert!(page_csp(Some("http://localhost:8765/v1")).contains(" http://localhost:8765;"));
        let off = page_csp(None);
        assert!(!off.contains("ai.gnps2.org") && !off.contains("apps.gnps2.org"), "{off}");
        assert!(off.starts_with("default-src 'self'; script-src 'self' https://unpkg.com"));
        assert!(HeaderValue::from_str(&on).is_ok());
    }
}
