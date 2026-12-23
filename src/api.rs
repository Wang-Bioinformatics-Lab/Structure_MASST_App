//! JSON API used by the browser UI.

use axum::body::Body;
use axum::extract::{FromRequestParts, Multipart, Path as AxPath, Query, State};
use axum::http::{header, request::Parts, HeaderValue, StatusCode};
use axum::response::{IntoResponse, Response};
use axum::routing::{get, post};
use axum::{Json, Router};
use serde::de::DeserializeOwned;
use serde::Deserialize;
use serde_json::{json, Value};
use std::sync::Arc;

use crate::external;
use crate::paging;
use crate::plots;
use crate::session::SessionRef;
use crate::spectrum;
use crate::table::Table;
use crate::validate;
use crate::workflows::{self, RowAction, Upload};
use crate::AppState;

// ---------------------------------------------------------------------------
// Errors and the session extractor
// ---------------------------------------------------------------------------

pub struct ApiError(StatusCode, String);

impl ApiError {
    fn bad(msg: impl Into<String>) -> Self {
        ApiError(StatusCode::BAD_REQUEST, msg.into())
    }
}

impl<E: Into<anyhow::Error>> From<E> for ApiError {
    fn from(e: E) -> Self {
        ApiError(StatusCode::BAD_REQUEST, format!("{:#}", e.into()))
    }
}

impl IntoResponse for ApiError {
    fn into_response(self) -> Response {
        (self.0, Json(json!({"error": self.1}))).into_response()
    }
}

type ApiResult<T> = Result<T, ApiError>;

/// Session from the `X-Session-Id` header (or `?sid=` for links/iframes).
pub struct Sess(pub String, pub SessionRef);

impl FromRequestParts<Arc<AppState>> for Sess {
    type Rejection = ApiError;

    async fn from_request_parts(parts: &mut Parts, app: &Arc<AppState>) -> Result<Self, Self::Rejection> {
        let from_header = parts.headers.get("x-session-id").and_then(|v| v.to_str().ok()).map(String::from);
        // ?sid= only for downloading session files (links, iframes); every other
        // call must send the header, which cross-site forms cannot set
        let file_get = parts.method == axum::http::Method::GET && parts.uri.path().starts_with("/api/files/");
        let from_query = if file_get {
            parts.uri.query().and_then(|q| q.split('&').find_map(|kv| kv.strip_prefix("sid=").map(String::from)))
        } else {
            None
        };
        let sid = from_header.or(from_query).ok_or_else(|| ApiError(StatusCode::UNAUTHORIZED, "missing session".into()))?;
        let s = app.sessions.get(&sid).ok_or_else(|| ApiError(StatusCode::UNAUTHORIZED, "invalid session".into()))?;
        Ok(Sess(sid, s))
    }
}

/// Requests that may carry a batch file (CSV / MGF): the file limit plus room for
/// the form fields. Other requests keep axum's 2 MB default.
fn upload_limit() -> usize {
    validate::max_batch_mb() * 1024 * 1024 + 1024 * 1024
}

pub fn router() -> Router<Arc<AppState>> {
    let upload_limit = upload_limit();
    Router::new()
        .route("/api/health", get(|| async { Json(json!({"ok": true})) }))
        // what the batch file may hold, so the page can say so and check the size first
        .route("/api/limits", get(limits))
        .route("/api/session", post(new_session))
        .route("/api/state", get(state))
        .route("/api/classes", get(classes))
        .route("/api/records", get(records_release))
        .route("/api/pubchem/suggest", get(pubchem_suggest))
        .route("/api/pubchem/resolve", get(pubchem_resolve))
        .route("/api/preview", post(preview))
        .route("/api/preview/spectrum", post(preview_spectrum))
        .route("/api/render", get(render))
        .route("/api/search/library", post(search_library).layer(axum::extract::DefaultBodyLimit::max(upload_limit)))
        .route("/api/jobs/{id}", get(job))
        .route("/api/library/molecules", post(library_molecules))
        .route("/api/library/spectra", post(library_spectra))
        .route("/api/library/synthesis", post(library_synthesis))
        .route("/api/library/filters", post(library_filters))
        .route("/api/search/raw", post(search_raw))
        .route("/api/results/rows", post(result_rows))
        .route("/api/results/remove-unmatched", post(remove_unmatched))
        .route("/api/results/values", get(result_values))
        .route("/api/results/sankey", post(result_sankey))
        .route("/api/table/rows", post(table_rows))
        .route("/api/table/match", post(table_match))
        .route("/api/table/csv", post(table_csv))
        .route("/api/domainmasst", post(domainmasst))
        .route("/api/domainmasst/files", get(domainmasst_files))
        .route("/api/domainmasst/run", post(domainmasst_run).layer(axum::extract::DefaultBodyLimit::max(upload_limit)))
        .route("/api/domainmasst/library", get(|sess: Sess| page_library(sess, "domainmasst")))
        .route("/api/lifemasst/library", get(|sess: Sess| page_library(sess, "lifemasst")))
        .route("/api/geomasst/library", get(|sess: Sess| page_library(sess, "geomasst")))
        .route("/api/prep/{tool}", get(prep_status).post(prep_run))
        .route("/api/lifemasst/status", get(lifemasst_status))
        .route("/api/lifemasst/metadata", get(lifemasst_metadata))
        .route("/api/lifemasst/run", post(lifemasst_run).layer(axum::extract::DefaultBodyLimit::max(upload_limit)))
        .route("/api/geomasst", post(geomasst).layer(axum::extract::DefaultBodyLimit::max(upload_limit)))
        .route("/api/geomasst/status", get(geomasst_status))
        .route("/geomasst/layer/{version}/{*path}", get(geomasst_layer))
        .route("/geomasst/wc/{version}/{theme}/{z}/{x}/{y}", get(worldcover_image))
        .route("/api/files/{*path}", get(session_file))
        .route("/api/session/archive", get(session_archive))
        // The session travels in a header, so one address (e.g. /api/state) answers
        // differently per session: the browser must not keep these answers, or Back
        // shows another session's (or an older) state. Responses that set their own
        // caching (the structure images) keep it.
        .layer(tower_http::set_header::SetResponseHeaderLayer::if_not_present(
            header::CACHE_CONTROL,
            HeaderValue::from_static("no-store"),
        ))
}

// ---------------------------------------------------------------------------
// Session + state
// ---------------------------------------------------------------------------

/// A new session, or the one asked for with `{"resume": "<id>"}` while the server
/// still has it. Links carry their session (?session=<id>); one that is gone or
/// malformed is ignored and a new session is started instead.
async fn new_session(State(app): State<Arc<AppState>>, body: axum::body::Bytes) -> ApiResult<Json<Value>> {
    let wanted = serde_json::from_slice::<Value>(&body)
        .ok()
        .and_then(|v| v.get("resume").and_then(Value::as_str).map(str::to_owned));
    if let Some(id) = wanted.filter(|id| app.sessions.exists(id)) {
        return Ok(Json(json!({"sid": id, "resumed": true})));
    }
    Ok(Json(json!({"sid": app.sessions.create()?, "resumed": false})))
}

/// The session for the page. A table of more than TABLE_INLINE_ROWS rows comes
/// without its rows, which the page asks /api/table/rows for (src/paging.rs),
/// and a molecule's library spectra only for the InChIKeys the page shows.
/// A query's "Available Library Entries", as the pages draw them: its molecules,
/// the spectra of its first IK_TABS InChIKeys (each table as `table` gives it),
/// and the library Sankey of its spectra with the filters set on it.
fn group_view(name: &str, g: &crate::session::Group, table: impl Fn(&str, &Table) -> Value) -> Value {
    let all = Table::concat(&g.spectra.values().collect::<Vec<_>>());
    // the spectra the library Sankey's filters leave out
    let filtered = g.filtered.values().map(|a| a.spectra.len()).sum::<usize>();
    let sankey = (!all.is_empty()).then(|| plots::library_sankey(&all)).flatten().map(|mut fig| {
        if !g.filters.is_empty() {
            plots::add_note(&mut fig, &paging::filters_note_of(&g.filters, all.len(), all.len() + filtered, "spectra"));
        }
        fig
    });
    json!({
        "name": name,
        "overview": g.overview,
        "spectra": g.spectra.iter().take(paging::IK_TABS)
            .map(|(ik, t)| json!({
                "ik": ik,
                "table": table(ik, t),
                // "Exclude synthesis libraries" of the molecule, where it has such spectra
                "synthesis": workflows::synthesis_state(g, ik).map(|(excluded, n)| json!({"excluded": excluded, "spectra": n})),
            }))
            .collect::<Vec<_>>(),
        "ik_total": g.spectra.len(),
        "total_spectra": all.len(),
        "synthesis_aside": g.synthesis.values().map(Table::len).sum::<usize>(),
        "sankey": sankey,
        // its columns' titles, which the filters name, and the filters
        "sankey_columns": plots::LIBRARY_STAGES.iter().map(|(_, title)| *title).collect::<Vec<_>>(),
        "filters": g.filters,
        "filtered": filtered,
    })
}

/// The library entries of the molecules searched on the DomainMASST, LifeMASST or
/// GeoMASST page that it shows, with their tables whole.
async fn page_library(Sess(_, s): Sess, page: &'static str) -> ApiResult<Json<Value>> {
    let dir = s.lock().await.dir.clone();
    let groups = tokio::task::spawn_blocking(move || {
        workflows::page_library(&dir, page).iter().map(|(name, g)| group_view(name, g, |_, t| json!(t))).collect::<Vec<_>>()
    })
    .await
    .map_err(anyhow::Error::from)?;
    Ok(Json(json!({"groups": groups})))
}

async fn state(Sess(sid, s): Sess) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    let groups: Vec<Value> =
        s.data.groups.iter().map(|(name, g)| group_view(name, g, |ik, t| paging::state_table(t, paging::TableRef::spectra(name, ik)))).collect();
    let raw = s.data.raw_results.as_ref().map(|r| {
        r.iter().map(|(name, t)| json!({"name": name, "table": paging::state_table(t, paging::TableRef::raw(name))})).collect::<Vec<_>>()
    });
    // the results' first tab when there are several (made once: seconds for hundreds of thousands of rows)
    let all = tokio::task::block_in_place(|| s.data.all_results().map(|t| paging::state_table(t, paging::TableRef::all())));
    Ok(Json(json!({
        "sid": sid,
        "query_table": s.data.query_table,
        "groups": groups,
        "direct_spectra": workflows::has_direct_spectra(&s.data.groups, &s.data.mgf_store),
        "massql": workflows::massql_groups(&s.data.groups),
        "raw_mode": s.data.raw_mode,
        "raw_results": raw,
        "all_results": all,
        "unmatched_molecules": workflows::unmatched(&s.data).molecules(&s.data),
    })))
}

/// What the search form needs to know of this server: the batch file limits, and
/// the AI service its "AI" box calls (null: no AI box).
async fn limits(State(app): State<Arc<AppState>>) -> Json<Value> {
    Json(json!({"batch_queries": validate::max_batch(), "batch_mb": validate::max_batch_mb(), "ai": app.cfg.ai_base}))
}

/// ClassyFire class labels for the "Class Label" dropdown (loaded once), with the
/// number of molecules a search for each finds.
async fn classes(State(app): State<Arc<AppState>>) -> ApiResult<Json<Value>> {
    let labels = app.classes().await?;
    let ix = app.lib_index().await?;
    let counts = (ix.class_labels.len() == labels.len()).then_some(ix.class_counts.as_slice());
    Ok(Json(offered_classes(labels, counts)))
}

/// The class labels the search form offers, each with the molecules a search for
/// it finds. A class with none (no molecule of it has a spectrum the search
/// keeps) would find nothing, so it is left out; a batch file may still name it.
/// Without the numbers, every label.
fn offered_classes(labels: &[String], counts: Option<&[u64]>) -> Value {
    match counts {
        Some(counts) => {
            let (classes, counts): (Vec<&String>, Vec<u64>) = labels.iter().zip(counts.iter().copied()).filter(|(_, n)| *n > 0).unzip();
            json!({"classes": classes, "counts": counts})
        }
        None => json!({"classes": labels, "counts": null}),
    }
}

/// The FASSTrecords release the server reads (its version_table): the search
/// form says how current it is.
async fn records_release(State(app): State<Arc<AppState>>) -> Json<Value> {
    Json(json!({
        "version": app.db.release("version"),
        "date": app.db.release("date"),
        "redu_date": app.redu_date().await,
    }))
}

// ---------------------------------------------------------------------------
// Structure input helpers
// ---------------------------------------------------------------------------

#[derive(Deserialize)]
struct SuggestQ {
    q: String,
}

async fn pubchem_suggest(State(app): State<Arc<AppState>>, Query(q): Query<SuggestQ>) -> ApiResult<Json<Value>> {
    validate::name(&q.q)?;
    let suggestions = external::pubchem_autocomplete(&app.http, q.q.trim()).await;
    let (smiles, warning) = match suggestions.first() {
        Some(top) => external::resolve_name(&app.http, top).await,
        None => (String::new(), None),
    };
    Ok(Json(json!({"suggestions": suggestions, "smiles": smiles, "warning": warning})))
}

#[derive(Deserialize)]
struct ResolveQ {
    name: String,
}

async fn pubchem_resolve(State(app): State<Arc<AppState>>, Query(q): Query<ResolveQ>) -> ApiResult<Json<Value>> {
    validate::name(&q.name)?;
    let (smiles, warning) = external::resolve_name(&app.http, &q.name).await;
    Ok(Json(json!({"smiles": smiles, "warning": warning})))
}

#[derive(Deserialize)]
struct PreviewReq {
    text: String,
}

/// Detect SMILES vs SMARTS and return a structure image.
async fn preview(State(app): State<Arc<AppState>>, Json(req): Json<PreviewReq>) -> ApiResult<Json<Value>> {
    use base64::Engine;
    let text = req.text.trim().to_string();
    if text.is_empty() {
        return Ok(Json(json!({"type": null})));
    }
    validate::structure(&text)?;
    let types: Vec<String> = app.worker.call_as("detect", json!({"items": [text]})).await?;
    let typ = types.into_iter().next().unwrap_or_else(|| "Invalid".into());
    let b64 = |png: Vec<u8>| format!("data:image/png;base64,{}", base64::engine::general_purpose::STANDARD.encode(png));
    let (image, warning) = match typ.as_str() {
        "smiles" => match app.render_png(&text, 300).await {
            Some(png) => (Some(b64(png)), None),
            None => (None, Some("Could not parse SMILES for rendering.".to_string())),
        },
        "smarts" => match external::smarts_image(&app.http, &text, &app.cfg.smarts_api_key, &crate::session::new_sid()).await {
            Some(png) => (Some(b64(png)), None),
            None => (None, Some("Failed to retrieve SMARTS image from the API. You can still go ahead.".to_string())),
        },
        _ => (None, Some("Not a valid SMILES/SMARTS".to_string())),
    };
    Ok(Json(json!({"type": typ, "image": image, "warning": warning})))
}

#[derive(Deserialize)]
struct SpectrumPreviewReq {
    text: String,
    #[serde(default)]
    precursor_mz: String,
}

/// A pasted spectrum as the server reads it (src/spectrum.rs), for the form to
/// show before it is searched: its peaks, the precursor m/z and the name it is
/// searched with, and why it cannot be searched yet (`problem`).
async fn preview_spectrum(Json(req): Json<SpectrumPreviewReq>) -> ApiResult<Json<Value>> {
    spectrum::check_text(&req.text)?;
    let p = spectrum::read(&req.text);
    let q = spectrum::query(&p, &req.precursor_mz);
    let typed = spectrum::typed(&req.precursor_mz).ok().flatten();
    let from = if typed.is_some() { Some("typed") } else { p.precursor_mz.map(|_| "text") };
    Ok(Json(json!({
        "peaks": p.peaks,
        "text_precursor_mz": p.precursor_mz,
        "precursor_mz": q.as_ref().ok().map(|q| q.precursor_mz),
        "precursor_from": from,
        "name": q.as_ref().ok().map(|q| q.name.clone()),
        "unread": p.unread,
        "empty": p.empty,
        "problem": q.err().map(|e| e.to_string()),
    })))
}

#[derive(Deserialize)]
struct RenderQ {
    smiles: String,
    size: Option<u32>,
}

/// PNG of a SMILES (molecule overview table images).
async fn render(State(app): State<Arc<AppState>>, Query(q): Query<RenderQ>) -> Response {
    let size = q.size.unwrap_or(500).clamp(50, 1000);
    if validate::structure(&q.smiles).is_err() {
        return StatusCode::BAD_REQUEST.into_response();
    }
    match app.render_png(&q.smiles, size).await {
        Some(png) => (
            [(header::CONTENT_TYPE, HeaderValue::from_static("image/png")), (header::CACHE_CONTROL, HeaderValue::from_static("public, max-age=86400"))],
            png,
        )
            .into_response(),
        None => StatusCode::NOT_FOUND.into_response(),
    }
}

// ---------------------------------------------------------------------------
// Multipart: a JSON field plus an optional batch file
// ---------------------------------------------------------------------------

fn multipart_error(e: axum::extract::multipart::MultipartError) -> ApiError {
    if e.status() == StatusCode::PAYLOAD_TOO_LARGE {
        ApiError(StatusCode::PAYLOAD_TOO_LARGE, format!("The batch file is too large; the limit is {} MB.", validate::max_batch_mb()))
    } else {
        ApiError::bad(e.body_text())
    }
}

async fn read_multipart<T: DeserializeOwned>(mut mp: Multipart, field: &str) -> ApiResult<(T, Option<Upload>)> {
    let mut json_text = None;
    let mut upload = None;
    while let Some(f) = mp.next_field().await.map_err(multipart_error)? {
        let name = f.name().unwrap_or("").to_string();
        if name == "file" {
            let filename = f.file_name().unwrap_or("upload.csv").to_string();
            let bytes = f.bytes().await.map_err(multipart_error)?;
            validate::batch_file_size(bytes.len()).map_err(|e| ApiError(StatusCode::PAYLOAD_TOO_LARGE, e.to_string()))?;
            if !bytes.is_empty() {
                upload = Some(Upload { filename, bytes: bytes.to_vec() });
            }
        } else if name == field {
            json_text = Some(f.text().await.map_err(multipart_error)?);
        }
    }
    let text = json_text.ok_or_else(|| ApiError::bad(format!("missing field {field}")))?;
    let value: T = serde_json::from_str(&text).map_err(|e| ApiError::bad(format!("invalid {field}: {e}")))?;
    Ok((value, upload))
}

// ---------------------------------------------------------------------------
// Library search
// ---------------------------------------------------------------------------

async fn search_library(State(app): State<Arc<AppState>>, Sess(sid, s): Sess, mp: Multipart) -> ApiResult<Json<Value>> {
    let (input, upload): (workflows::SearchInput, _) = read_multipart(mp, "search").await?;
    if let Some(id) = app.jobs.running(&sid, "library") {
        return Ok(Json(json!({"job": id})));
    }
    external::track_event(&app.http, "Get Available Spectra Clicked");
    let app2 = app.clone();
    let id = app.jobs.spawn(&sid, "library", move |ctx| workflows::library_search(app2, s, ctx, input, upload));
    Ok(Json(json!({"job": id})))
}

async fn job(State(app): State<Arc<AppState>>, Sess(sid, _): Sess, AxPath(id): AxPath<String>) -> ApiResult<Json<Value>> {
    let v = app.jobs.view(&sid, &id).ok_or_else(|| ApiError(StatusCode::NOT_FOUND, "unknown job".into()))?;
    Ok(Json(serde_json::to_value(v)?))
}

#[derive(Deserialize)]
struct RowsReq {
    name: String,
    #[serde(default)]
    ik: Option<String>,
    action: RowAction,
    #[serde(default)]
    rows: Vec<usize>,
    /// select by column value(s) instead of rows
    #[serde(default)]
    column: Option<String>,
    #[serde(default)]
    values: Vec<String>,
    #[serde(default)]
    apply_all: bool,
}

async fn library_molecules(Sess(_, s): Sess, Json(req): Json<RowsReq>) -> ApiResult<Json<Value>> {
    let mut s = s.lock().await;
    workflows::molecule_action(&mut s.data, &req.name, req.action, &req.rows)?;
    s.save()?;
    Ok(Json(json!({"ok": true})))
}

/// "Remove molecules without raw data matches" (library entries and results).
async fn remove_unmatched(Sess(_, s): Sess) -> ApiResult<Json<Value>> {
    let mut s = s.lock().await;
    let removed = workflows::remove_unmatched(&mut s.data);
    s.save()?;
    Ok(Json(json!({"removed": removed})))
}

#[derive(Deserialize)]
struct SynthesisReq {
    name: String,
    ik: String,
    exclude: bool,
}

/// "Exclude synthesis libraries" of one molecule's spectra, ticked or unticked.
async fn library_synthesis(Sess(_, s): Sess, Json(req): Json<SynthesisReq>) -> ApiResult<Json<Value>> {
    let mut s = s.lock().await;
    workflows::synthesis_action(&mut s.data.groups, &req.name, &req.ik, req.exclude)?;
    s.save()?;
    Ok(Json(json!({"ok": true})))
}

#[derive(Deserialize)]
struct LibraryFiltersReq {
    name: String,
    /// all of the query's filters (none: every spectrum back)
    #[serde(default)]
    filters: Vec<paging::RowFilter>,
}

async fn library_filters(Sess(_, s): Sess, Json(req): Json<LibraryFiltersReq>) -> ApiResult<Json<Value>> {
    let mut s = s.lock().await;
    workflows::library_filters(&mut s.data.groups, &req.name, req.filters)?;
    s.save()?;
    Ok(Json(json!({"ok": true})))
}

async fn library_spectra(Sess(_, s): Sess, Json(req): Json<RowsReq>) -> ApiResult<Json<Value>> {
    let ik = req.ik.clone().ok_or_else(|| ApiError::bad("missing ik"))?;
    let mut s = s.lock().await;
    workflows::spectra_action(&mut s.data.groups, &req.name, &ik, req.action, &req.rows)?;
    s.save()?;
    Ok(Json(json!({"ok": true})))
}

// ---------------------------------------------------------------------------
// Raw data search + results
// ---------------------------------------------------------------------------

async fn search_raw(State(app): State<Arc<AppState>>, Sess(sid, s): Sess, Json(p): Json<workflows::RawSearchParams>) -> ApiResult<Json<Value>> {
    if !["FASSTrecords", "FASST"].contains(&p.mode.as_str()) {
        return Err(ApiError::bad("invalid mode"));
    }
    if let Some(id) = app.jobs.running(&sid, "raw") {
        return Ok(Json(json!({"job": id})));
    }
    external::track_event(&app.http, "Do Search Button Clicked");
    let app2 = app.clone();
    let id = app.jobs.spawn(&sid, "raw", move |ctx| workflows::raw_search(app2, s, ctx, p));
    Ok(Json(json!({"job": id})))
}

async fn result_rows(Sess(_, s): Sess, Json(req): Json<RowsReq>) -> ApiResult<Json<Value>> {
    let mut s = s.lock().await;
    let results = s.data.raw_results_mut().as_mut().ok_or_else(|| ApiError::bad("no results"))?;
    let by_value = req.column.as_deref().filter(|c| *c != "None" && !req.values.is_empty()).map(|c| (c, req.values.as_slice()));
    workflows::result_action(results, &req.name, req.action, &req.rows, by_value, req.apply_all)?;
    s.save()?;
    Ok(Json(json!({"ok": true})))
}

#[derive(Deserialize)]
struct ValuesQ {
    name: String,
    col: String,
}

async fn result_values(Sess(_, s): Sess, Query(q): Query<ValuesQ>) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    let t = s.data.raw_results.as_ref().and_then(|r| r.get(&q.name)).ok_or_else(|| ApiError::bad("no results"))?;
    Ok(Json(json!({"values": workflows::column_values(t, &q.col)})))
}

#[derive(Deserialize)]
struct SankeyReq {
    #[serde(default)]
    name: String,
    /// of every result set's matches (`all_results`) instead of `name`'s
    #[serde(default)]
    all: bool,
    cols: Vec<String>,
    /// of the rows these keep only (bars of the diagram clicked)
    #[serde(default)]
    filters: Vec<paging::RowFilter>,
}

async fn result_sankey(Sess(_, s): Sess, Json(req): Json<SankeyReq>) -> ApiResult<Json<Value>> {
    if req.cols.len() != 4 {
        return Err(ApiError::bad("need four columns"));
    }
    let s = s.lock().await;
    let t = if req.all {
        tokio::task::block_in_place(|| s.data.all_results())
    } else {
        s.data.raw_results.as_ref().and_then(|r| r.get(&req.name))
    };
    let t = t.ok_or_else(|| ApiError::bad("no results"))?;
    // `kept`: how many rows it shows
    let fig = tokio::task::block_in_place(|| -> anyhow::Result<Value> {
        if req.filters.is_empty() {
            let mut fig = plots::raw_data_sankey(t, &req.cols, None);
            fig["kept"] = json!(t.len());
            return Ok(fig);
        }
        let kept = paging::kept(t, &req.filters)?;
        let mut fig = plots::raw_data_sankey(t, &req.cols, Some(&kept));
        plots::add_note(&mut fig, &paging::filters_note(&req.filters, kept.len(), t.len()));
        fig["kept"] = json!(kept.len());
        Ok(fig)
    })?;
    Ok(Json(fig))
}

#[derive(Deserialize)]
struct MatchReq {
    #[serde(flatten)]
    at: paging::TableRef,
    filters: Vec<paging::RowFilter>,
    /// with the places of the rows kept (for a table the page has whole)
    #[serde(default)]
    index: bool,
}

/// The rows of a table the filters keep: how many (`kept` of `total`), the
/// columns none of them has a value in (`empty_columns`: the Sankey does not
/// offer those while the filters are on), with `index` where they are in it.
async fn table_match(Sess(_, s): Sess, Json(req): Json<MatchReq>) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    let t = tokio::task::block_in_place(|| req.at.find(&s.data)).ok_or_else(|| ApiError::bad("This table is no longer in the session."))?;
    let kept = tokio::task::block_in_place(|| paging::kept(t, &req.filters))?;
    let empty = tokio::task::block_in_place(|| paging::empty_columns_in(t, &kept));
    let mut out = json!({"kept": kept.len(), "total": t.len(), "empty_columns": empty});
    if req.index {
        out["index"] = json!(kept);
    }
    Ok(Json(out))
}

/// One page of a table /api/state sent without its rows, sorted and filtered.
async fn table_rows(Sess(_, s): Sess, Json(req): Json<paging::PageReq>) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    let t = tokio::task::block_in_place(|| req.at.find(&s.data)).ok_or_else(|| ApiError::bad("This table is no longer in the session."))?;
    Ok(Json(paging::page(t, &req)?))
}

#[derive(Deserialize)]
struct CsvReq {
    #[serde(flatten)]
    at: paging::TableRef,
    /// what the file is called (made safe and at most 200 characters long)
    file_name: String,
    /// of the rows these keep only
    #[serde(default)]
    filters: Vec<paging::RowFilter>,
}

/// A table /api/state sent without its rows, as a CSV file in the session
/// folder: the page downloads it from /api/files/ like the session's other files.
async fn table_csv(Sess(_, s): Sess, Json(req): Json<CsvReq>) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    let t = req.at.find(&s.data).ok_or_else(|| ApiError::bad("This table is no longer in the session."))?;
    let file = tokio::task::block_in_place(|| -> anyhow::Result<String> {
        if req.filters.is_empty() {
            return paging::write_csv(t, &s.dir, &req.file_name);
        }
        paging::write_csv(&t.take_rows(&paging::kept(t, &req.filters)?), &s.dir, &req.file_name)
    })?;
    Ok(Json(json!({"file": file})))
}

// ---------------------------------------------------------------------------
// Downstream tools
// ---------------------------------------------------------------------------

#[derive(Deserialize)]
struct NameReq {
    #[serde(default)]
    name: Option<String>,
}

async fn domainmasst(State(app): State<Arc<AppState>>, Sess(sid, s): Sess, Json(req): Json<NameReq>) -> ApiResult<Json<Value>> {
    external::track_event(&app.http, "DomainMASST Button Clicked");
    let app2 = app.clone();
    let id = match req.name {
        Some(name) => app.jobs.spawn(&sid, "domainmasst", move |ctx| workflows::domainmasst(app2, s, ctx, name)),
        None => app.jobs.spawn(&sid, "domainmasst", move |ctx| workflows::domainmasst_intersection(app2, s, ctx)),
    };
    Ok(Json(json!({"job": id})))
}

/// The DomainMASST page's start: its trees and the session's results it can draw
/// trees of (`workflows::domainmasst_status`).
async fn domainmasst_files(Sess(_, s): Sess) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    Ok(Json(workflows::domainmasst_status(&s.dir, &s.data)))
}

/// "Run DomainMASST" with a search from the DomainMASST page.
async fn domainmasst_run(State(app): State<Arc<AppState>>, Sess(sid, s): Sess, mp: Multipart) -> ApiResult<Json<Value>> {
    let (p, upload): (workflows::DomainRunParams, _) = read_multipart(mp, "params").await?;
    // one run at a time per session (a second tab would write the same files)
    if let Some(id) = app.jobs.running(&sid, "domainmasst") {
        return Ok(Json(json!({"job": id})));
    }
    external::track_event(&app.http, "DomainMASST Button Clicked");
    let app2 = app.clone();
    let id = app.jobs.spawn(&sid, "domainmasst", move |ctx| workflows::domainmasst_search(app2, s, ctx, p, upload));
    Ok(Json(json!({"job": id})))
}

fn check_tool(tool: &str) -> ApiResult<()> {
    if ["lifemasst", "geomasst"].contains(&tool) { Ok(()) } else { Err(ApiError::bad("unknown tool")) }
}

/// Reference data panel ("what this checkout has, and what it still needs").
async fn prep_status(State(app): State<Arc<AppState>>, AxPath(tool): AxPath<String>) -> ApiResult<Json<Value>> {
    check_tool(&tool)?;
    Ok(Json(app.worker.call("prep_status", json!({"tool": tool})).await?))
}

/// "Prepare … data now".
async fn prep_run(State(app): State<Arc<AppState>>, Sess(sid, _): Sess, AxPath(tool): AxPath<String>) -> ApiResult<Json<Value>> {
    check_tool(&tool)?;
    let app2 = app.clone();
    let id = app.jobs.spawn(&sid, &format!("prep_{tool}"), move |ctx| async move {
        workflows::ensure_ready(&app2, &ctx, &tool, true).await?;
        Ok(json!({"message": "Reference data is ready."}))
    });
    Ok(Json(json!({"job": id})))
}

async fn lifemasst_status(Sess(_, s): Sess) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    let dir = s.dir.join("lifemasst");
    let status = workflows::LifeStatus {
        results: s.data.raw_results.as_ref().map(|r| r.keys().cloned().collect()).unwrap_or_default(),
        tree_heatmap: dir.join("tree_heatmap.html").exists(),
        metadata_rows: workflows::count_rows(&dir.join("merged_metadata.tsv")),
        wikidata_matches: dir.join("wikidata_matches.tsv").exists(),
        current: workflows::current_molecules(&dir.join(workflows::MATCHES)),
    };
    Ok(Json(serde_json::to_value(status)?))
}

/// LifeMASST's merged table, when the page asks for it: the organisms with a match
/// or a report (the download has every row).
async fn lifemasst_metadata(Sess(_, s): Sess) -> ApiResult<Json<Value>> {
    let dir = s.lock().await.dir.join("lifemasst");
    let (table, total) = tokio::task::spawn_blocking(move || workflows::lifemasst_metadata(&dir)).await.map_err(anyhow::Error::from)?.ok_or_else(|| ApiError::bad("no merged table yet"))?;
    Ok(Json(json!({"table": table, "total": total})))
}

async fn lifemasst_run(State(app): State<Arc<AppState>>, Sess(sid, s): Sess, mp: Multipart) -> ApiResult<Json<Value>> {
    let (p, upload): (workflows::LifeRunParams, _) = read_multipart(mp, "params").await?;
    if p.source.as_deref().is_some_and(|src| !["results", "search"].contains(&src)) {
        return Err(ApiError::bad("invalid source"));
    }
    if let Some(id) = app.jobs.running(&sid, "lifemasst") {
        return Ok(Json(json!({"job": id})));
    }
    external::track_event(&app.http, "LifeMASST Button Clicked");
    let app2 = app.clone();
    let id = app.jobs.spawn(&sid, "lifemasst", move |ctx| workflows::lifemasst_run(app2, s, ctx, p, upload));
    Ok(Json(json!({"job": id})))
}

/// A piece of GeoMASST's map layers (src/geomasst/layers.rs): the same for every
/// session. The version in the path changes with the pieces, so the browser may
/// keep the current one for good.
async fn geomasst_layer(State(app): State<Arc<AppState>>, AxPath((version, path)): AxPath<(String, String)>) -> Response {
    let assets = match app.geo_assets().await {
        Ok(a) => a,
        Err(e) => return (StatusCode::SERVICE_UNAVAILABLE, e.to_string()).into_response(),
    };
    match assets.layers.get(&path) {
        Some(body) => {
            let cache = if version == assets.layers.version { "public, max-age=31536000, immutable" } else { "no-cache" };
            ([(header::CONTENT_TYPE, HeaderValue::from_static("application/json")), (header::CACHE_CONTROL, HeaderValue::from_static(cache))], body).into_response()
        }
        None => StatusCode::NOT_FOUND.into_response(),
    }
}

/// An image of ESA WorldCover's 10 m land cover for a zoomed-in GeoMASST map
/// (src/geomasst/worldcover.rs): the same for everyone and for good.
async fn worldcover_image(State(app): State<Arc<AppState>>, AxPath((version, theme, z, x, y)): AxPath<(String, String, u32, u64, u64)>) -> Response {
    use crate::geomasst::worldcover;
    if version != worldcover::VERSION || !matches!(theme.as_str(), "light" | "dark") || !worldcover::valid(z, x, y) {
        return StatusCode::NOT_FOUND.into_response();
    }
    match app.worldcover.image(z, x, y, theme == "dark").await {
        Ok(png) => ([(header::CONTENT_TYPE, HeaderValue::from_static("image/png")), (header::CACHE_CONTROL, HeaderValue::from_static("public, max-age=31536000, immutable"))], png).into_response(),
        Err(e) => {
            tracing::warn!("WorldCover image {z}/{x}/{y}: {e:#}");
            (StatusCode::BAD_GATEWAY, "WorldCover is not reachable").into_response()
        }
    }
}

/// The GeoMASST page's start: the session's results to pick from, the molecules
/// mapped now (what "Add to existing" adds to) and the last map.
async fn geomasst_status(Sess(_, s): Sess) -> ApiResult<Json<Value>> {
    let s = s.lock().await;
    Ok(Json(workflows::geomasst_status(&s.dir, &s.data)))
}

async fn geomasst(State(app): State<Arc<AppState>>, Sess(sid, s): Sess, mp: Multipart) -> ApiResult<Json<Value>> {
    let (p, upload): (workflows::GeoParams, _) = read_multipart(mp, "params").await?;
    if !["results", "search"].contains(&p.source.as_str()) {
        return Err(ApiError::bad("invalid source"));
    }
    // one map at a time per session (a second tab would write the same files)
    if let Some(id) = app.jobs.running(&sid, "geomasst") {
        return Ok(Json(json!({"job": id})));
    }
    external::track_event(&app.http, "GeoMASST Button Clicked");
    let app2 = app.clone();
    let id = app.jobs.spawn(&sid, "geomasst", move |ctx| workflows::geomasst(app2, s, ctx, p, upload));
    Ok(Json(json!({"job": id})))
}

/// Files produced in the session folder (DomainMASST/GeoMASST html, LifeMASST outputs).
/// "Download results": every result of the session in one ZIP file
/// (src/archive.rs).
async fn session_archive(State(app): State<Arc<AppState>>, Sess(sid, s): Sess) -> ApiResult<Response> {
    let redu_date = app.redu_date().await;
    let basemap = app.cfg.root.join("external/GeoMASST/geomasst/assets/world_basemap_lod.json");
    // the session is held while its results are read: a second or two for a big one
    let session = s.lock_owned().await;
    let id = sid.clone();
    let built = tokio::task::spawn_blocking(move || {
        let facts = crate::archive::Facts { sid: &id, redu_date: &redu_date, basemap: &basemap };
        crate::archive::session_archive(&session.dir, &session.data, &facts)
    })
    .await??;
    let Some(bytes) = built else {
        return Err(ApiError(StatusCode::NOT_FOUND, "This session has no results yet.".into()));
    };
    let name = format!("StructureMASST_results_{}_{}.zip", &sid[..sid.len().min(8)], crate::iso_date(std::time::SystemTime::now()));
    let mut resp = Response::new(Body::from(bytes));
    let h = resp.headers_mut();
    h.insert(header::CONTENT_TYPE, HeaderValue::from_static("application/zip"));
    h.insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
    if let Ok(v) = HeaderValue::from_str(&format!("attachment; filename=\"{name}\"")) {
        h.insert(header::CONTENT_DISPOSITION, v);
    }
    Ok(resp)
}

async fn session_file(Sess(_, s): Sess, AxPath(path): AxPath<String>) -> Response {
    let dir = s.lock().await.dir.clone();
    let rel = std::path::Path::new(&path);
    // the session state (state.json, state.json.zst, …) is never served
    let state_file = rel.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with(crate::session::STATE));
    if rel.components().any(|c| !matches!(c, std::path::Component::Normal(_))) || state_file {
        return StatusCode::NOT_FOUND.into_response();
    }
    let full = dir.join(rel);
    if full.extension().is_some_and(|e| e == "csv") {
        // a table written for download (src/paging.rs) can be hundreds of MB: it
        // is sent as it is read, not read into memory first
        use tower::ServiceExt;
        let resp = match tower_http::services::ServeFile::new(&full).oneshot(axum::http::Request::new(Body::empty())).await {
            Ok(r) => r,
            Err(e) => match e {},
        };
        let mut resp = resp.map(Body::new);
        let fname = full.file_name().and_then(|n| n.to_str()).unwrap_or("table.csv");
        if let (true, Ok(v)) = (resp.status().is_success(), HeaderValue::from_str(&format!("attachment; filename=\"{fname}\""))) {
            resp.headers_mut().insert(header::CONTENT_DISPOSITION, v);
        }
        return resp;
    }
    let Ok(bytes) = tokio::fs::read(&full).await else { return StatusCode::NOT_FOUND.into_response() };
    let ctype = match full.extension().and_then(|e| e.to_str()).unwrap_or("") {
        "html" => "text/html; charset=utf-8",
        "png" => "image/png",
        "svg" => "image/svg+xml",
        "zip" => "application/zip",
        "tsv" | "txt" => "text/plain; charset=utf-8",
        _ => "application/octet-stream",
    };
    let mut resp = Response::new(Body::from(bytes));
    resp.headers_mut().insert(header::CONTENT_TYPE, HeaderValue::from_static(ctype));
    if ctype.starts_with("text/html") || ctype == "image/svg+xml" {
        // Reports are generated from user input (names, queries). Serve them in a
        // sandbox with an opaque origin: their scripts run, but cannot read this
        // app's session or call its API.
        resp.headers_mut().insert(
            header::CONTENT_SECURITY_POLICY,
            HeaderValue::from_static("sandbox allow-scripts allow-popups allow-popups-to-escape-sandbox allow-downloads"),
        );
    }
    if ctype == "application/zip" {
        let fname = full.file_name().and_then(|n| n.to_str()).unwrap_or("download.zip");
        if let Ok(v) = HeaderValue::from_str(&format!("attachment; filename=\"{fname}\"")) {
            resp.headers_mut().insert(header::CONTENT_DISPOSITION, v);
        }
    }
    resp
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classes_that_find_nothing_are_not_offered() {
        let labels: Vec<String> = ["Glycerophospholipids", "Enones", "Bilirubins"].iter().map(|s| s.to_string()).collect();
        let offered = offered_classes(&labels, Some(&[1086, 0, 6]));
        assert_eq!(offered, json!({"classes": ["Glycerophospholipids", "Bilirubins"], "counts": [1086, 6]}));
        // without the numbers nothing can be told apart: every label
        assert_eq!(offered_classes(&labels, None)["classes"].as_array().unwrap().len(), 3);
    }
}
