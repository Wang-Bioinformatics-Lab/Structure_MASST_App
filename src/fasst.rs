//! FASST mode: searching the public raw data with FASST (fasst2.gnps2.org) and
//! annotating the matches with ReDU.
//!
//! Port of the Python FASST path (bin/workflow_stepwise.py retrieve_raw_data_matches
//! and _from_peaks, bin/run_fasst.py, bin/fasst_rate.py, bin/massbank_spectra.py).
//! A FASST search spends minutes waiting for FASST; here that waiting costs no
//! worker process, so any number of people can search at once. What FASST
//! limits per client is shared by all of them:
//!
//! - submissions are paced together: a 429/503 answer slows every search down,
//!   and successes speed them up again (`Gate`);
//! - the v2 API (entropy, reverse cosine) lets a client run only a few searches at
//!   once; one count of them is kept for the whole server (`v2_slots`);
//! - the compatible API's searches in flight are capped server-wide as well
//!   (`FASST_COMPAT_IN_FLIGHT`, default 100).
//!
//! A search never waits for a slot while it holds others it has not collected
//! (it collects first), so searches cannot block each other for good.

use anyhow::{anyhow, bail, Context, Result};
use serde_json::{json, Map, Value};
use std::collections::{HashMap, HashSet, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering as AtomicOrdering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tokio::sync::{OnceCell, OwnedSemaphorePermit, Semaphore};

use crate::links::py_quote_plus;
use crate::pyfmt::thousands;
use crate::redu::Redu;
use crate::table::{format_float, value_as_f64, value_as_i64, value_to_string, Table};

const USER_AGENT: &str = "StructureMASST (+https://github.com/Wang-Bioinformatics-Lab/Structure_MASST_App)";
/// Statuses FASST reports while a search is still running.
const NONTERMINAL: [&str; 5] = ["PENDING", "RUNNING", "QUEUED", "STARTED", "PROGRESS"];
/// How long one search may take on FASST before it counts as failed.
const SEARCH_TIMEOUT: Duration = Duration::from_secs(900);
/// A compat search not collected within this long is submitted again (its token goes stale).
const COMPAT_TTL: Duration = Duration::from_secs(5 * 60 - 15);
/// New compat searches submitted at once by one search.
const COMPAT_BATCH: usize = 50;
/// v2 searches at once when FASST's limits cannot be read: exact, analog.
const V2_PUBLIC_IN_FLIGHT: (usize, usize) = (8, 2);
/// FASST collaborators have no cap: as many as the compat path submits.
const V2_UNCAPPED_IN_FLIGHT: usize = 50;
/// A v2 result FASST dropped before it was read is searched again this often.
const V2_RESUBMITS: u32 = 2;
/// Retrying one 429/503-limited submission gives up after this much waiting.
const MAX_TOTAL_WAIT: f64 = 600.0;
/// The column of a MassQL match that says what the scan matched, which tells
/// MassQL rows from spectrum matches.
pub const MASSQL_MATCH: &str = "MassQL Match";
/// The number of MS2PROD conditions a MassQL match met.
pub const MATCHED_FRAGMENTS: &str = "Matched Fragments";

/// The most scans one MassQL job returns (servers FASST2 makes no exports for):
/// FASST2's own limit, 100,000, unless FASST_MASSQL_MAX_MATCHES asks for fewer.
pub fn massql_max_matches() -> i64 {
    export_max_matches().map_or(100_000, |n| n.min(100_000))
}

/// The most scans a MassQL export keeps per query: every one unless
/// FASST_MASSQL_MAX_MATCHES sets a limit (FASST2 exports at most 100,000,000).
pub fn export_max_matches() -> Option<i64> {
    std::env::var("FASST_MASSQL_MAX_MATCHES").ok().and_then(|v| v.trim().parse().ok()).filter(|n: &i64| *n > 0)
}

/// MassQL jobs at once when FASST does not say: its limit for the public.
const MASSQL_PUBLIC_IN_FLIGHT: usize = 1;
/// How long a MassQL job is followed (FASST2 stops a run after 900 s itself).
const MASSQL_MAX_WAIT: Duration = Duration::from_secs(960);
/// How long FASST2 may leave a MassQL job's status unanswered.
const MASSQL_UNCLEAR: Duration = Duration::from_secs(120);
/// How long a MassQL export is followed (FASST2 stops one after 4 hours itself).
const EXPORT_MAX_WAIT: Duration = Duration::from_secs(4 * 3600 + 1800);
const MAX_BACKOFF: f64 = 30.0;
const MAX_INTERVAL: f64 = 5.0;
/// Adducts the ModiFinder app (apps.gnps2.org/modifinder) computes right: it knows
/// H, Na and K as charge carriers and deprotonation, and would take an ammonium or
/// halide adduct for a protonated or deprotonated molecule.
const MODIFINDER_ADDUCTS: [&str; 4] = ["[M+H]+", "[M-H]-", "[M+Na]+", "[M+K]+"];
/// m/z tolerance handed to ModiFinder (as the former link did).
const MODIFINDER_PPM: u32 = 25;

/// An adduct without the "1" of a single charge ("[M+H]1+" -> "[M+H]+"), so the
/// library's notation and the GNPS2 library's compare equal.
fn adduct_key(a: &str) -> String {
    let a = a.trim();
    match a.strip_suffix("1+").or_else(|| a.strip_suffix("1-")) {
        Some(head) if head.ends_with(']') => format!("{head}{}", &a[a.len() - 1..]),
        _ => a.to_string(),
    }
}

// ---------------------------------------------------------------------------
// Errors FASST answers with
// ---------------------------------------------------------------------------

/// An HTTP error answer (kept apart so that 429/503 can be retried).
#[derive(Debug)]
struct HttpStatus {
    status: u16,
    retry_after: Option<f64>,
    text: String,
}

impl std::fmt::Display for HttpStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.text)
    }
}

impl std::error::Error for HttpStatus {}

/// FASST refused the search parameters themselves, so every spectrum would fail alike.
#[derive(Debug)]
struct Rejected(String);

impl std::fmt::Display for Rejected {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::error::Error for Rejected {}

/// A v2 result that is gone (410).
#[derive(Debug)]
struct Expired;

impl std::fmt::Display for Expired {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "expired")
    }
}

impl std::error::Error for Expired {}

/// FASST2 makes no exports for this server (it is not a FASST collaborator, or
/// the FASST2 server has no exports).
#[derive(Debug)]
struct ExportRefused(String);

impl std::fmt::Display for ExportRefused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::error::Error for ExportRefused {}

/// Seconds from a Retry-After header (delta-seconds or an HTTP date).
fn retry_after(headers: &reqwest::header::HeaderMap) -> Option<f64> {
    let v = headers.get(reqwest::header::RETRY_AFTER)?.to_str().ok()?.trim().to_string();
    if let Ok(s) = v.parse::<f64>() {
        return Some(s.max(0.0));
    }
    let when = httpdate_parse(&v)?;
    Some(when.duration_since(std::time::SystemTime::now()).map(|d| d.as_secs_f64()).unwrap_or(0.0))
}

/// RFC 7231 date ("Sun, 06 Nov 1994 08:49:37 GMT").
pub fn httpdate_parse(s: &str) -> Option<std::time::SystemTime> {
    let parts: Vec<&str> = s.split_whitespace().collect();
    if parts.len() != 6 {
        return None;
    }
    let day: u64 = parts[1].parse().ok()?;
    let month = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"].iter().position(|m| *m == parts[2])? as u64 + 1;
    let year: u64 = parts[3].parse().ok()?;
    let hms: Vec<u64> = parts[4].split(':').filter_map(|x| x.parse().ok()).collect();
    if hms.len() != 3 {
        return None;
    }
    // days since the epoch (civil calendar)
    let (y, m) = if month <= 2 { (year - 1, month + 9) } else { (year, month - 3) };
    let era = y / 400;
    let yoe = y - era * 400;
    let doy = (153 * m + 2) / 5 + day - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    let days = era * 146097 + doe - 719468;
    Some(std::time::UNIX_EPOCH + Duration::from_secs(days * 86400 + hms[0] * 3600 + hms[1] * 60 + hms[2]))
}

/// What FASST said about an error answer.
async fn error_text(r: reqwest::Response) -> String {
    let code = r.status().as_u16();
    let text = r.text().await.unwrap_or_default();
    match serde_json::from_str::<Value>(&text) {
        Ok(Value::Object(d)) => {
            let v = d.get("detail").filter(|v| truthy(v)).or_else(|| d.get("error").filter(|v| truthy(v)));
            match v {
                Some(Value::String(s)) => s.clone(),
                Some(v) => v.to_string(),
                None => Value::Object(d).to_string(),
            }
        }
        Ok(v) => v.to_string(),
        Err(_) => format!("HTTP {code}: {}", text.chars().take(200).collect::<String>()),
    }
}

fn truthy(v: &Value) -> bool {
    !matches!(v, Value::Null | Value::Bool(false)) && v.as_str().map(|s| !s.is_empty()).unwrap_or(true)
}

// ---------------------------------------------------------------------------
// Pacing shared by every submission of the server
// ---------------------------------------------------------------------------

struct GateState {
    interval: f64,
    next_at: Instant,
}

/// No pacing while FASST accepts everything; after a 429/503 submissions are
/// spaced apart (doubling, capped) and every success shrinks the spacing again.
struct Gate(Mutex<GateState>);

impl Gate {
    fn new() -> Self {
        Gate(Mutex::new(GateState { interval: 0.0, next_at: Instant::now() }))
    }

    async fn wait(&self) {
        let at = {
            let mut g = self.0.lock().unwrap();
            let at = g.next_at.max(Instant::now());
            g.next_at = at + Duration::from_secs_f64(g.interval);
            at
        };
        tokio::time::sleep_until(at.into()).await;
    }

    fn limited(&self, pause: f64) {
        let mut g = self.0.lock().unwrap();
        g.interval = if g.interval == 0.0 { 0.1 } else { (g.interval * 2.0).clamp(0.1, MAX_INTERVAL) };
        g.next_at = g.next_at.max(Instant::now() + Duration::from_secs_f64(pause));
    }

    fn ok(&self) {
        let mut g = self.0.lock().unwrap();
        if g.interval > 0.0 {
            g.interval *= 0.7;
            if g.interval < 0.02 {
                g.interval = 0.0;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// The client
// ---------------------------------------------------------------------------

/// Thresholds and options of a FASST search.
#[derive(Clone, Debug)]
pub struct Params {
    pub database: String,
    pub analog: bool,
    pub precursor_mz_tol: f64,
    pub fragment_mz_tol: f64,
    /// The precursor tolerance in ppm of each query's precursor m/z, in place of
    /// `precursor_mz_tol` (FASST2 takes Da: each query gets its own).
    pub precursor_ppm: Option<f64>,
    /// the minimum of the chosen score
    pub min_score: f64,
    pub matching_peaks: i64,
    pub modimass: Option<f64>,
    /// The largest mass shift (Da) a modification search keeps, either way: FASST
    /// is asked for shifts this large (`delta_window`), and the hits are held to
    /// it as far as their reported Delta Mass shows it.
    pub max_delta: f64,
    pub elimination: bool,
    pub addition: bool,
    pub modification_condition: Option<String>,
    /// cosine | entropy | reverse_cosine
    pub score: String,
    /// reverse_cosine only: index | query
    pub reverse: String,
    /// where error answers are written (the session folder)
    pub output_folder: Option<PathBuf>,
}

impl Params {
    /// The precursor m/z tolerance (Da) a query is searched with: the tolerance in
    /// ppm of the query's precursor m/z (`mz`), or, without one, the search's in
    /// Da. FASST2 centres the window on its own reading of the query's precursor
    /// m/z: `mz` only sets the width. An error with a tolerance in ppm but no `mz`.
    pub fn precursor_window(&self, mz: Option<f64>) -> Result<f64, &'static str> {
        match (self.precursor_ppm, mz.filter(|m| m.is_finite() && *m > 0.0)) {
            (None, _) => Ok(self.precursor_mz_tol),
            (Some(ppm), Some(mz)) => Ok(mz * ppm * 1e-6),
            (Some(_), None) => Err("its precursor m/z, which the tolerance in ppm is measured from, is not known"),
        }
    }

    /// The mass-shift window FASST is asked for below and above a query's
    /// precursor m/z, in whole daltons (FASST2 truncates): wide enough for every
    /// shift `filter_hits` keeps in this precursor window (`tol`), a reported
    /// Delta Mass being up to 0.005 Da off the shift FASST compares.
    pub fn delta_window(&self, tol: f64) -> i64 {
        (self.max_delta + tol + 2.0 * DELTA_MASS_ROUNDING).ceil() as i64
    }
}

/// What FASST searches for: a USI it resolves itself, or peaks.
#[derive(Clone, Debug)]
pub enum Query {
    Usi(String),
    Spectrum { precursor_mz: Value, peaks: Value },
}

/// One FASST search: the query's id, what FASST searches for, and the precursor
/// m/z tolerance (Da) it is searched with (`Params::precursor_window`).
struct Search {
    id: String,
    query: Query,
    pm_tol: f64,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct Failure {
    pub spectrum: String,
    pub error: String,
}

/// What a MassQL query found (`Fasst::massql_matches`).
#[derive(Debug, Default)]
pub struct MassqlOutcome {
    /// one row per ReDU sample with a matching scan, with its ReDU metadata
    pub table: Table,
    /// the matching scans FASST2 returned, in files with ReDU metadata or not
    /// (each once, however many of the joined queries matched it)
    pub scans: usize,
    /// how many queries the query joins with `|||` (1: it is one query)
    pub joined: usize,
    /// those of them (counted from 1) FASST2 stopped at `max_matches` scans
    pub truncated: Vec<usize>,
    /// the most scans FASST2 returns for one query
    pub max_matches: Option<i64>,
    /// the runs FASST2 did not complete (their scans until then are kept)
    pub stopped: Vec<MassqlStop>,
    /// what FASST2 says about how it ran the queries (e.g. that it sees the
    /// stored peaks only), each once
    pub warnings: Vec<String>,
    /// the scans came from an export of every match (else from MassQL jobs,
    /// which return at most 100,000 per query)
    pub exported: bool,
    /// the export stopped at FASST2's limit of this many scans in all
    pub export_cut: Option<i64>,
}

/// A run of a MassQL query that FASST2 did not complete.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct MassqlStop {
    /// which of the queries the MassQL query joins with `|||` (counted from 1)
    pub query: usize,
    /// how it ended: FAILED or CANCELLED
    pub status: String,
    /// why FASST2 stopped it early (`timeout`)
    pub stop_reason: Option<String>,
    /// FASST2's error, for a run that failed
    pub error: Option<String>,
}

pub struct Fasst {
    http: reqwest::Client,
    host: String,
    gate: Gate,
    compat_slots: Arc<Semaphore>,
    /// (exact, analog) v2 searches this server may run at once, read from FASST once
    v2_slots: OnceCell<(Arc<Semaphore>, Arc<Semaphore>)>,
    /// MassQL jobs this server may run at once, read from FASST once
    massql_slots: OnceCell<Arc<Semaphore>>,
    /// the last health check that passed
    healthy_at: Mutex<Option<Instant>>,
    massbank_dir: PathBuf,
    /// where MassQL exports are read (their parts, and what DuckDB spills)
    export_dir: PathBuf,
    /// FASST2 refused this server an export: MassQL queries go to its jobs
    exports_refused: AtomicBool,
    /// exports combined one at a time (DuckDB's memory)
    reduce_turn: Semaphore,
}

impl Fasst {
    pub fn new() -> Result<Self> {
        let host = std::env::var("FASST_API_SERVER_URL").ok().filter(|s| !s.trim().is_empty()).unwrap_or_else(|| "https://fasst2.gnps2.org".into());
        Self::with_host(&host)
    }

    pub fn with_host(host: &str) -> Result<Self> {
        let compat = std::env::var("FASST_COMPAT_IN_FLIGHT").ok().and_then(|v| v.parse().ok()).filter(|&n: &usize| n > 0).unwrap_or(100);
        let massbank_dir = std::env::var("MASSBANK_CACHE_DIR")
            .ok()
            .filter(|s| !s.is_empty())
            .map(PathBuf::from)
            .unwrap_or_else(|| std::env::temp_dir().join("structuremasst_massbank"));
        Ok(Fasst {
            http: reqwest::Client::builder().user_agent(USER_AGENT).connect_timeout(Duration::from_secs(15)).build()?,
            host: host.trim_end_matches('/').to_string(),
            gate: Gate::new(),
            compat_slots: Arc::new(Semaphore::new(compat)),
            v2_slots: OnceCell::new(),
            massql_slots: OnceCell::new(),
            healthy_at: Mutex::new(None),
            massbank_dir,
            export_dir: std::env::temp_dir().join("structuremasst_massql_export"),
            exports_refused: AtomicBool::new(false),
            reduce_turn: Semaphore::new(1),
        })
    }

    /// Where MassQL exports are read (the server's cache folder).
    pub fn with_export_dir(mut self, dir: PathBuf) -> Self {
        self.export_dir = dir;
        self
    }

    /// Removes what MassQL exports left behind (at start: none is being read).
    pub fn clear_exports(&self) {
        let _ = std::fs::remove_dir_all(&self.export_dir);
    }

    /// Submit with the shared pacing, retrying 429/503 answers.
    async fn submit<T, F, Fut>(&self, mut f: F) -> Result<T>
    where
        F: FnMut() -> Fut,
        Fut: std::future::Future<Output = Result<T>>,
    {
        let mut waited = 0.0;
        let mut attempt = 0;
        loop {
            self.gate.wait().await;
            match f().await {
                Ok(v) => {
                    self.gate.ok();
                    return Ok(v);
                }
                Err(e) => {
                    let Some(h) = e.downcast_ref::<HttpStatus>() else { return Err(e) };
                    if !(h.status == 429 || h.status == 503) || waited >= MAX_TOTAL_WAIT {
                        return Err(e);
                    }
                    let pause = h.retry_after.unwrap_or_else(|| MAX_BACKOFF.min(0.5 * 2f64.powi(attempt)) * (0.75 + rand::random::<f64>() / 2.0));
                    attempt += 1;
                    waited += pause;
                    tracing::info!("FASST answered {}, retrying in {pause:.1}s (attempt {attempt})", h.status);
                    self.gate.limited(pause);
                }
            }
        }
    }

    // ---- the compatible API (cosine) ----------------------------------------

    async fn compat_submit(&self, query: &Query, p: &Params, pm_tol: f64, lower_upper_delta: i64) -> Result<String> {
        let mut body = Map::new();
        body.insert("library".into(), json!(p.database));
        match query {
            Query::Usi(u) => {
                body.insert("usi".into(), json!(u));
            }
            Query::Spectrum { precursor_mz, peaks } => {
                // as json.dumps({"peaks": ..., "precursor_mz": ...}) wrote it
                let spec = format!("{{\"peaks\": {}, \"precursor_mz\": {}}}", py_json(peaks), py_json(precursor_mz));
                body.insert("query_spectrum".into(), json!(spec));
            }
        }
        body.insert("analog".into(), json!(if p.analog { "Yes" } else { "No" }));
        body.insert("cache".into(), json!("No"));
        body.insert("lower_delta".into(), json!(lower_upper_delta));
        body.insert("upper_delta".into(), json!(lower_upper_delta));
        body.insert("pm_tolerance".into(), json!(pm_tol));
        body.insert("fragment_tolerance".into(), json!(p.fragment_mz_tol));
        body.insert("cosine_threshold".into(), json!(p.min_score));
        let r = self.http.post(format!("{}/search", self.host)).json(&Value::Object(body)).timeout(Duration::from_secs(5)).send().await?;
        if !r.status().is_success() {
            let status = r.status().as_u16();
            let retry_after = retry_after(r.headers());
            let text = error_text(r).await;
            return Err(HttpStatus { status, retry_after, text: format!("{status} error from FASST: {text}") }.into());
        }
        let v: Value = r.json().await?;
        match &v["id"] {
            Value::String(s) => Ok(s.clone()),
            Value::Number(n) => Ok(n.to_string()),
            _ => Err(anyhow!("FASST gave no task id: {v}")),
        }
    }

    /// Wait for a compat search and return its result rows.
    async fn compat_collect(&self, task_id: &str, qid: &str, output_folder: Option<&Path>) -> Result<Vec<Value>> {
        let deadline = Instant::now() + SEARCH_TIMEOUT;
        let mut not_found = 0;
        loop {
            let resp = self.http.get(format!("{}/search/result/{task_id}", self.host)).timeout(Duration::from_secs(30)).send().await;
            let json = match resp {
                Ok(r) if r.status().is_success() => r.json::<Value>().await.ok(),
                _ => None,
            };
            let Some(json) = json else {
                if Instant::now() >= deadline {
                    return Err(anyhow!("Timed out after {}s waiting for FASST task {task_id}", SEARCH_TIMEOUT.as_secs()));
                }
                tokio::time::sleep(Duration::from_secs(1)).await;
                continue;
            };
            if let Some(rows) = json.get("results") {
                return Ok(rows.as_array().cloned().unwrap_or_default());
            }
            let status = json["status"].as_str().unwrap_or_default();
            if status == "NOT_FOUND" && json["error"] == "Invalid Task ID" && not_found < 10 {
                not_found += 1; // not registered yet, right after the submission
                tokio::time::sleep(Duration::from_secs(1)).await;
                continue;
            }
            if NONTERMINAL.contains(&status) {
                if Instant::now() >= deadline {
                    return Err(anyhow!("Timed out after {}s waiting for FASST task {task_id} (last status {status})", SEARCH_TIMEOUT.as_secs()));
                }
                tokio::time::sleep(Duration::from_secs(if status == "PENDING" { 1 } else { 2 })).await;
                continue;
            }
            if let Some(err) = json.get("error") {
                if let Some(dir) = output_folder {
                    let name: String = qid.chars().map(|c| if c.is_ascii_alphanumeric() || "._-".contains(c) { c } else { '_' }).take(150).collect();
                    let _ = std::fs::write(dir.join(format!("{name}_error.log")), json.to_string());
                }
                return Err(anyhow!("{}", err.as_str().map(String::from).unwrap_or_else(|| err.to_string())));
            }
            return Err(anyhow!("No results in response"));
        }
    }

    async fn compat_search(&self, queries: &[Search], p: &Params, failures: &mut Vec<Failure>) -> Vec<(String, Vec<Value>)> {
        let mut out = Vec::new();
        let mut to_request: VecDeque<usize> = (0..queries.len()).collect();
        let mut done: HashSet<usize> = HashSet::new();
        while done.len() < queries.len() {
            let mut in_flight: Vec<(usize, String, Instant, OwnedSemaphorePermit)> = Vec::new();
            while in_flight.len() < COMPAT_BATCH {
                let Some(&i) = to_request.front() else { break };
                if done.contains(&i) {
                    to_request.pop_front();
                    continue;
                }
                // never wait for a slot while holding searches of our own: collect those first
                let permit = if in_flight.is_empty() {
                    self.compat_slots.clone().acquire_owned().await.expect("semaphore closed")
                } else {
                    match self.compat_slots.clone().try_acquire_owned() {
                        Ok(p) => p,
                        Err(_) => break,
                    }
                };
                to_request.pop_front();
                let s = &queries[i];
                match self.submit(|| self.compat_submit(&s.query, p, s.pm_tol, p.delta_window(s.pm_tol))).await {
                    Ok(token) => in_flight.push((i, token, Instant::now(), permit)),
                    Err(e) => {
                        failures.push(Failure { spectrum: s.id.clone(), error: format!("{e:#}") });
                        done.insert(i);
                    }
                }
            }
            for (i, token, at, _permit) in in_flight {
                let qid = &queries[i].id;
                if at.elapsed() >= COMPAT_TTL {
                    to_request.push_front(i); // its token went stale before its turn
                    continue;
                }
                match self.compat_collect(&token, qid, p.output_folder.as_deref()).await {
                    Ok(rows) => {
                        let hits = filter_hits(rows, qid, p, queries[i].pm_tol);
                        tracing::info!("FASST: {} hits for {qid}", hits.len());
                        if !hits.is_empty() {
                            out.push((qid.clone(), hits));
                        }
                    }
                    Err(e) => failures.push(Failure { spectrum: qid.clone(), error: format!("{e:#}") }),
                }
                done.insert(i);
            }
        }
        out
    }

    // ---- the v2 API (entropy, reverse cosine) -------------------------------

    async fn v2_cap(&self, analog: bool) -> usize {
        let read = async {
            let r = self.http.get(format!("{}/api/v2/limits", self.host)).timeout(Duration::from_secs(15)).send().await?.error_for_status()?;
            let v: Value = r.json().await?;
            let search = &v["you"]["features"]["search"];
            let cap = &search[if analog { "analog_in_flight" } else { "exact_in_flight" }];
            anyhow::Ok(if cap.is_null() { V2_UNCAPPED_IN_FLIGHT } else { (value_as_i64(cap).unwrap_or(1).max(1)) as usize })
        };
        match read.await {
            Ok(c) => c,
            Err(e) => {
                tracing::warn!("could not read FASST's v2 limits ({e:#}); assuming the public ones");
                if analog {
                    V2_PUBLIC_IN_FLIGHT.1
                } else {
                    V2_PUBLIC_IN_FLIGHT.0
                }
            }
        }
    }

    async fn v2_slots(&self, analog: bool) -> Arc<Semaphore> {
        let (exact, analog_slots) = self
            .v2_slots
            .get_or_init(|| async {
                let (e, a) = (self.v2_cap(false).await, self.v2_cap(true).await);
                tracing::info!("FASST v2: at most {e} exact and {a} analog searches at once for this server");
                (Arc::new(Semaphore::new(e)), Arc::new(Semaphore::new(a)))
            })
            .await;
        if analog { analog_slots.clone() } else { exact.clone() }
    }

    async fn v2_submit(&self, body: &Value) -> Result<Value> {
        let r = self.http.post(format!("{}/api/v2/search", self.host)).json(body).timeout(Duration::from_secs(60)).send().await?;
        let status = r.status().as_u16();
        if status == 429 || status == 503 {
            let retry_after = retry_after(r.headers());
            let text = error_text(r).await;
            return Err(HttpStatus { status, retry_after, text }.into());
        }
        if status >= 400 {
            let text = r.text().await.unwrap_or_default();
            let parsed: Option<Value> = serde_json::from_str(&text).ok();
            let message = match &parsed {
                Some(Value::Object(d)) => {
                    let v = d.get("detail").filter(|v| truthy(v)).or_else(|| d.get("error").filter(|v| truthy(v)));
                    match v {
                        Some(Value::String(s)) => s.clone(),
                        Some(v) => v.to_string(),
                        None => Value::Object(d.clone()).to_string(),
                    }
                }
                Some(v) => v.to_string(),
                None => format!("HTTP {status}: {}", text.chars().take(200).collect::<String>()),
            };
            if status == 422 && parsed.as_ref().and_then(|v| v.get("code")).and_then(|c| c.as_str()) == Some("param_limit") {
                return Err(Rejected(format!("FASST refused the search parameters: {message}")).into());
            }
            return Err(anyhow!(message));
        }
        Ok(r.json().await?)
    }

    async fn v2_status(&self, job: &Value) -> Value {
        let url = format!("{}{}", self.host, job["status_url"].as_str().unwrap_or_default());
        match self.http.get(url).timeout(Duration::from_secs(30)).send().await {
            Ok(r) if r.status().as_u16() == 429 => json!({"status": "WAIT"}),
            Ok(r) => {
                let code = r.status().as_u16();
                r.json::<Value>().await.unwrap_or_else(|_| json!({"status": "UNKNOWN", "error": format!("HTTP {code}")}))
            }
            Err(e) => json!({"status": "UNKNOWN", "error": e.to_string()}),
        }
    }

    /// Every hit of a finished v2 search (JSON lines carry all of them).
    async fn v2_rows(&self, job: &Value) -> Result<Vec<Value>> {
        let url = format!("{}{}", self.host, job["result_url"].as_str().unwrap_or_default());
        let r = self.http.get(url).query(&[("format", "jsonl")]).timeout(Duration::from_secs(300)).send().await?;
        if r.status().as_u16() == 410 {
            return Err(Expired.into());
        }
        if r.status().as_u16() >= 400 {
            return Err(anyhow!(error_text(r).await));
        }
        let text = r.text().await?;
        let mut rows = Vec::new();
        let mut end: Option<Value> = None;
        for line in text.lines() {
            if line.trim().is_empty() {
                continue;
            }
            let record: Value = serde_json::from_str(line)?;
            match record.as_object() {
                Some(o) if o.len() == 1 && o.contains_key("end") => end = Some(o["end"].clone()),
                _ => rows.push(record),
            }
        }
        let end = end.ok_or_else(|| anyhow!("the FASST result ended early"))?;
        if end.get("complete").and_then(Value::as_bool) == Some(false) {
            tracing::warn!("FASST returned {} of {} hits ({})", end["results"], end["total_results"], end["truncated_reason"]);
        }
        Ok(rows)
    }

    async fn v2_search(&self, queries: &[Search], p: &Params, failures: &mut Vec<Failure>) -> Result<Vec<(String, Vec<Value>)>> {
        let mut body = json!({
            "library": p.database, "analog": p.analog, "score": p.score,
            "pm_tolerance": p.precursor_mz_tol, "fragment_tolerance": p.fragment_mz_tol,
            "cosine_threshold": p.min_score, "min_matched_peaks": p.matching_peaks, "async": true,
        });
        if p.score == "reverse_cosine" {
            body["reverse"] = json!(p.reverse);
        }
        let slots = self.v2_slots(p.analog).await;
        struct Running {
            i: usize,
            job: Value,
            since: Instant,
            _permit: OwnedSemaphorePermit,
        }
        let mut waiting: VecDeque<usize> = (0..queries.len()).collect();
        let mut running: Vec<Running> = Vec::new();
        let mut resubmits: HashMap<usize, u32> = HashMap::new();
        let mut downloads: HashMap<usize, u32> = HashMap::new();
        let mut out = Vec::new();
        let fail = |failures: &mut Vec<Failure>, i: usize, msg: String| {
            tracing::info!("FASST v2: {}: {msg}", queries[i].id);
            failures.push(Failure { spectrum: queries[i].id.clone(), error: msg });
        };
        while !waiting.is_empty() || !running.is_empty() {
            while let Some(&i) = waiting.front() {
                let permit = if running.is_empty() {
                    slots.clone().acquire_owned().await.expect("semaphore closed")
                } else {
                    match slots.clone().try_acquire_owned() {
                        Ok(p) => p,
                        Err(_) => break,
                    }
                };
                waiting.pop_front();
                let mut b = body.clone();
                b["pm_tolerance"] = json!(queries[i].pm_tol);
                let window = p.delta_window(queries[i].pm_tol);
                b["lower_delta"] = json!(window);
                b["upper_delta"] = json!(window);
                match &queries[i].query {
                    Query::Usi(u) => b["usi"] = json!(u),
                    Query::Spectrum { precursor_mz, peaks } => b["spectrum"] = json!({"precursor_mz": precursor_mz, "peaks": peaks}),
                }
                match self.submit(|| self.v2_submit(&b)).await {
                    Ok(job) => running.push(Running { i, job, since: Instant::now(), _permit: permit }),
                    Err(e) if e.is::<Rejected>() => return Err(e),
                    Err(e) => fail(failures, i, format!("{e:#}")),
                }
            }
            tokio::time::sleep(Duration::from_secs(1)).await; // FASST asks for at most one status poll per second
            let mut still = Vec::new();
            for run in running.drain(..) {
                let st = if run.job.get("results").is_some() { run.job.clone() } else { self.v2_status(&run.job).await };
                let mut status = st["status"].as_str().unwrap_or_default().to_string();
                if st.get("results").is_some() || status == "COMPLETED" {
                    let rows = match st.get("results") {
                        Some(r) => Ok(r.as_array().cloned().unwrap_or_default()),
                        None => self.v2_rows(&run.job).await,
                    };
                    match rows {
                        Ok(rows) => {
                            let q = &queries[run.i];
                            let hits = filter_hits(rows, &q.id, p, q.pm_tol);
                            tracing::info!("FASST v2: {} hits for {}", hits.len(), q.id);
                            if !hits.is_empty() {
                                out.push((q.id.clone(), hits));
                            }
                            continue;
                        }
                        Err(e) if e.is::<Expired>() => status = "EXPIRED".into(),
                        Err(e) if e.is::<reqwest::Error>() => {
                            // the download broke off: fetch it again
                            let n = downloads.entry(run.i).or_default();
                            *n += 1;
                            if *n < 3 {
                                still.push(run);
                            } else {
                                fail(failures, run.i, format!("{e:#}"));
                            }
                            continue;
                        }
                        Err(e) => {
                            fail(failures, run.i, format!("{e:#}"));
                            continue;
                        }
                    }
                }
                if status == "EXPIRED" || status == "NOT_FOUND" {
                    let n = resubmits.entry(run.i).or_default();
                    *n += 1;
                    if *n <= V2_RESUBMITS {
                        waiting.push_front(run.i); // dropped before it was read: search again
                    } else {
                        fail(failures, run.i, format!("FASST dropped the result before it could be read ({status})"));
                    }
                } else if status == "FAILED" || status == "CANCELLED" {
                    let msg = st.get("error").filter(|v| truthy(v)).map(|v| v.as_str().map(String::from).unwrap_or_else(|| v.to_string())).unwrap_or(status);
                    fail(failures, run.i, msg);
                } else if run.since.elapsed() > SEARCH_TIMEOUT {
                    fail(failures, run.i, format!("timed out after {}s (last status {status})", SEARCH_TIMEOUT.as_secs()));
                } else {
                    still.push(run);
                }
            }
            running = still;
        }
        Ok(out)
    }

    /// FASST's hit rows per query, filtered as StructureMASST keeps them, plus the
    /// queries FASST could not search.
    async fn search_all(&self, queries: &[Search], p: &Params) -> Result<(Vec<(String, Vec<Value>)>, Vec<Failure>)> {
        let mut failures = Vec::new();
        let hits = if p.score == "cosine" {
            self.compat_search(queries, p, &mut failures).await
        } else {
            self.v2_search(queries, p, &mut failures).await?
        };
        Ok((hits, failures))
    }

    // ---- health and MassBank --------------------------------------------------

    /// Whether FASST answers: a small search must come back with hits. A passing
    /// check is trusted for two minutes, so busy servers do not search it each time.
    pub async fn healthy(&self) -> bool {
        if self.healthy_at.lock().unwrap().map(|t| t.elapsed() < Duration::from_secs(120)).unwrap_or(false) {
            return true;
        }
        let p = Params {
            database: "metabolomicspanrepo_index".into(),
            analog: false,
            precursor_mz_tol: 0.05,
            fragment_mz_tol: 0.05,
            precursor_ppm: None,
            min_score: 0.7,
            matching_peaks: 0,
            modimass: None,
            max_delta: 100.0,
            elimination: false,
            addition: false,
            modification_condition: None,
            score: "cosine".into(),
            reverse: "index".into(),
            output_folder: None,
        };
        let check = async {
            let q = Query::Usi("mzspec:GNPS:GNPS-LIBRARY:accession:CCMSLIB00005435899".into());
            let token = self.submit(|| self.compat_submit(&q, &p, p.precursor_mz_tol, 100)).await?;
            let deadline = Instant::now() + Duration::from_secs(120);
            let mut not_found = 0;
            loop {
                if Instant::now() >= deadline {
                    return Err(anyhow!("Timeout waiting for results from FASST API"));
                }
                let r = self.http.get(format!("{}/search/result/{token}", self.host)).timeout(Duration::from_secs(30)).send().await;
                let json = match r {
                    Ok(r) if r.status().is_success() => r.json::<Value>().await.ok(),
                    _ => None,
                };
                let Some(json) = json else {
                    tokio::time::sleep(Duration::from_secs(1)).await;
                    continue;
                };
                if let Some(rows) = json.get("results") {
                    return anyhow::Ok(rows.as_array().map(|a| a.len()).unwrap_or(0));
                }
                let status = json["status"].as_str().unwrap_or_default();
                if NONTERMINAL.contains(&status) || (status == "NOT_FOUND" && { not_found += 1; not_found < 15 }) {
                    tokio::time::sleep(Duration::from_secs(1)).await;
                    continue;
                }
                return Ok(0);
            }
        };
        match check.await {
            Ok(n) if n > 5 => {
                *self.healthy_at.lock().unwrap() = Some(Instant::now());
                true
            }
            Ok(n) => {
                tracing::warn!("FASST health check: only {n} hits");
                false
            }
            Err(e) => {
                tracing::warn!("FASST health check failed: {e:#}");
                false
            }
        }
    }

    /// Precursor m/z and peaks of a MassBank record (the GNPS USI resolver does
    /// not resolve MassBank USIs, so FASST gets their peaks). Records are kept on disk.
    async fn massbank_spectrum(&self, id: &str) -> Option<(f64, Vec<[f64; 2]>)> {
        let acc = massbank_accession(id)?;
        let file = self.massbank_dir.join(format!("{acc}.txt"));
        if let Ok(text) = std::fs::read_to_string(&file) {
            return parse_massbank(&text);
        }
        let folder = acc.split('-').nth(1)?;
        let url = format!("https://raw.githubusercontent.com/MassBank/MassBank-data/main/{folder}/{acc}.txt");
        let r = self.http.get(url).timeout(Duration::from_secs(30)).send().await.ok()?;
        if r.status().as_u16() != 200 {
            return None;
        }
        let text = r.text().await.ok()?;
        if std::fs::create_dir_all(&self.massbank_dir).is_ok() {
            let tmp = self.massbank_dir.join(format!("{acc}.txt.{}.tmp", std::process::id()));
            if std::fs::write(&tmp, &text).is_ok() {
                let _ = std::fs::rename(&tmp, &file);
            }
        }
        parse_massbank(&text)
    }

    /// What FASST is asked for a library spectrum id: MassBank spectra by their peaks, others by USI.
    /// A USI's precursor m/z, as metabolomics-usi (which FASST2 reads USIs from)
    /// gives it.
    async fn usi_precursor(&self, usi: &str) -> Result<f64> {
        let r = self.http.get("https://metabolomics-usi.gnps2.org/json/").query(&[("usi1", usi)]).timeout(Duration::from_secs(30)).send().await?;
        let v: Value = r.error_for_status()?.json().await?;
        value_as_f64(&v["precursor_mz"]).filter(|m| m.is_finite() && *m > 0.0).ok_or_else(|| anyhow!("metabolomics-usi gave no precursor m/z"))
    }

    async fn library_query(&self, id: &str) -> Query {
        if let Some((mz, peaks)) = self.massbank_spectrum(id).await {
            return Query::Spectrum { precursor_mz: json!(mz), peaks: json!(peaks) };
        }
        Query::Usi(as_usi(id))
    }

    // ---- the two entry points --------------------------------------------------

    /// FASST matches of a query's library spectra (`query_spectrum_id`), with
    /// their ReDU metadata and library columns (retrieve_raw_data_matches).
    pub async fn library_matches(&self, redu: &Redu, library: &Table, p: &Params) -> Result<(Table, Vec<Failure>)> {
        let mut ids: Vec<String> = Vec::new();
        for v in library.column_values("query_spectrum_id") {
            let s = value_to_string(&v);
            if !ids.contains(&s) {
                ids.push(s);
            }
        }
        // each query's precursor m/z, which a tolerance in ppm is measured from: its
        // library row's, the MassBank record's, or, for a USI typed in, metabolomics-usi's
        let mut precursor: HashMap<String, f64> = HashMap::new();
        for r in 0..library.len() {
            if let Some(mz) = library.cell(r, "Precursor_MZ").and_then(value_as_f64) {
                precursor.entry(library.cell(r, "query_spectrum_id").map(value_to_string).unwrap_or_default()).or_insert(mz);
            }
        }
        let mut queries = Vec::with_capacity(ids.len());
        let mut failures = Vec::new();
        for id in ids {
            let query = self.library_query(&id).await;
            let mut mz = match &query {
                Query::Spectrum { precursor_mz, .. } => value_as_f64(precursor_mz),
                Query::Usi(_) => precursor.get(&id).copied(),
            };
            if let (Some(_), None, Query::Usi(u)) = (p.precursor_ppm, mz.filter(|m| m.is_finite() && *m > 0.0), &query) {
                match self.usi_precursor(u).await {
                    Ok(m) => mz = Some(m),
                    Err(e) => {
                        let error = format!("its precursor m/z, which the tolerance in ppm is measured from, could not be read: {e:#}");
                        failures.push(Failure { spectrum: id, error });
                        continue;
                    }
                }
            }
            match p.precursor_window(mz) {
                Ok(pm_tol) => queries.push(Search { id, query, pm_tol }),
                Err(e) => failures.push(Failure { spectrum: id, error: e.into() }),
            }
        }
        let (hits, more) = self.search_all(&queries, p).await?;
        failures.extend(more);
        if hits.is_empty() {
            return Ok((Table::default(), failures));
        }
        let mut t = add_redu(hits, redu, p.modification_condition.as_deref());
        add_library_columns(&mut t, library);
        let lib_usi: Vec<Value> = t.column_values("query_spectrum_id").iter().map(|v| json!(lib_usi(&value_to_string(v)))).collect();
        t.set_column("lib_usi", lib_usi);
        if t.has("Modified") {
            add_modification_links(&mut t);
        }
        Ok((t, failures))
    }

    /// FASST matches of uploaded spectra, searched by their peaks (retrieve_raw_data_matches_from_peaks).
    pub async fn peak_matches(&self, redu: &Redu, spectra: &[(String, Value, Value)], p: &Params) -> Result<(Table, Vec<Failure>)> {
        let mut queries = Vec::with_capacity(spectra.len());
        let mut failures = Vec::new();
        for (id, mz, peaks) in spectra {
            match p.precursor_window(value_as_f64(mz)) {
                Ok(pm_tol) => queries.push(Search { id: id.clone(), query: Query::Spectrum { precursor_mz: mz.clone(), peaks: peaks.clone() }, pm_tol }),
                Err(e) => failures.push(Failure { spectrum: id.clone(), error: e.into() }),
            }
        }
        let (hits, more) = self.search_all(&queries, p).await?;
        failures.extend(more);
        if hits.is_empty() {
            return Ok((Table::default(), failures));
        }
        let mut t = add_redu(hits, redu, p.modification_condition.as_deref());
        let lib_usi: Vec<Value> = if t.has("spectrum_id") {
            t.column_values("spectrum_id")
                .iter()
                .map(|v| {
                    json!(match v {
                        Value::String(s) if !s.trim().is_empty() => crate::links::library_usi(s),
                        _ => String::new(),
                    })
                })
                .collect()
        } else {
            vec![json!(""); t.len()]
        };
        t.set_column("lib_usi", lib_usi);
        Ok((t, failures))
    }

    // ---- MassQL (v2) ---------------------------------------------------------

    async fn massql_cap(&self) -> usize {
        let read = async {
            let r = self.http.get(format!("{}/api/v2/limits", self.host)).timeout(Duration::from_secs(15)).send().await?.error_for_status()?;
            let v: Value = r.json().await?;
            let cap = &v["you"]["features"]["massql_job"]["bulk_in_flight"];
            anyhow::Ok(if cap.is_null() { V2_UNCAPPED_IN_FLIGHT } else { (value_as_i64(cap).unwrap_or(1).max(1)) as usize })
        };
        match read.await {
            Ok(c) => c,
            Err(e) => {
                tracing::warn!("could not read FASST's MassQL limits ({e:#}); assuming the public one");
                MASSQL_PUBLIC_IN_FLIGHT
            }
        }
    }

    /// FASST2 runs few MassQL jobs per client at once (one for the public), and
    /// every search of this server is the same client: they take turns here.
    async fn massql_slots(&self) -> Arc<Semaphore> {
        self.massql_slots
            .get_or_init(|| async {
                let n = self.massql_cap().await;
                tracing::info!("FASST MassQL: at most {n} queries at once for this server");
                Arc::new(Semaphore::new(n))
            })
            .await
            .clone()
    }

    async fn massql_submit(&self, body: &Value, what: &str) -> Result<Value> {
        let r = self.http.post(format!("{}/api/v2/massql", self.host)).json(body).timeout(Duration::from_secs(60)).send().await?;
        let status = r.status().as_u16();
        if status == 429 || status == 503 {
            let retry_after = retry_after(r.headers());
            let text = error_text(r).await;
            return Err(HttpStatus { status, retry_after, text }.into());
        }
        if status >= 400 {
            // a syntax error, a condition FASST2 does not support, no selective
            // condition, or no MassQL on this server: its own words
            let text = error_text(r).await;
            return Err(Rejected(format!("FASST2 cannot run {what}: {text}")).into());
        }
        Ok(r.json().await?)
    }

    async fn massql_cancel(&self, job: &Value) {
        let url = format!("{}{}", self.host, job["status_url"].as_str().unwrap_or_default());
        if let Err(e) = self.http.delete(url).timeout(Duration::from_secs(15)).send().await {
            tracing::warn!("could not cancel FASST MassQL job {}: {e}", job["id"]);
        }
    }

    /// A MassQL job's status: WAIT when FASST2 asks to poll more slowly, EXPIRED
    /// for a job it no longer knows (404: evicted, or the server restarted),
    /// UNKNOWN when it gave no answer.
    async fn massql_status(&self, job: &Value) -> Value {
        let url = format!("{}{}", self.host, job["status_url"].as_str().unwrap_or_default());
        match self.http.get(url).timeout(Duration::from_secs(30)).send().await {
            Ok(r) if r.status().as_u16() == 429 => json!({"status": "WAIT"}),
            Ok(r) if matches!(r.status().as_u16(), 404 | 410) => json!({"status": "EXPIRED"}),
            Ok(r) => {
                let code = r.status().as_u16();
                r.json::<Value>().await.unwrap_or_else(|_| json!({"status": "UNKNOWN", "error": format!("HTTP {code}")}))
            }
            Err(e) => json!({"status": "UNKNOWN", "error": e.to_string()}),
        }
    }

    /// The job's status once it has ended, telling `progress` how far it is meanwhile.
    async fn massql_wait(&self, job: &Value, progress: &(dyn Fn(String) + Send + Sync)) -> Result<Value> {
        let start = Instant::now();
        let mut interval = 1.0; // FASST asks for at most one status poll per second
        let mut unclear_since: Option<Instant> = None;
        loop {
            let st = self.massql_status(job).await;
            match st["status"].as_str().unwrap_or("UNKNOWN") {
                "COMPLETED" | "FAILED" | "CANCELLED" => return Ok(st),
                "EXPIRED" | "NOT_FOUND" => return Err(Expired.into()),
                "PENDING" | "RUNNING" => {
                    unclear_since = None;
                    let p = &st["progress"];
                    let (matches, datasets) = (value_as_i64(&p["matches"]).unwrap_or(0), value_as_i64(&p["datasets"]).unwrap_or(0));
                    let share = match (value_as_i64(&p["shards_done"]), value_as_i64(&p["shards_total"])) {
                        (Some(d), Some(t)) if t > 0 => format!(", {}% of the index searched", d * 100 / t),
                        _ => String::new(),
                    };
                    progress(format!("{matches} matching scans in {datasets} datasets so far{share}"));
                }
                "WAIT" => {}
                _ => {
                    // no answer, or one without a status: ask again, for a while
                    let since = *unclear_since.get_or_insert_with(Instant::now);
                    if since.elapsed() > MASSQL_UNCLEAR {
                        self.massql_cancel(job).await;
                        let said = st.get("error").filter(|e| truthy(e)).map(value_to_string).unwrap_or_else(|| st.to_string());
                        return Err(anyhow!("FASST2 gave no status for the MassQL query for {} s ({said}).", MASSQL_UNCLEAR.as_secs()));
                    }
                }
            }
            if start.elapsed() > MASSQL_MAX_WAIT {
                self.massql_cancel(job).await;
                return Err(anyhow!("FASST2 did not finish the MassQL query in {} minutes.", MASSQL_MAX_WAIT.as_secs() / 60));
            }
            tokio::time::sleep(Duration::from_secs_f64(interval)).await;
            interval = (interval * 1.5).min(MAX_INTERVAL);
        }
    }

    /// The matching scans of an ended job, each as a hit (`massql_hit`), and the
    /// error line a failed or cancelled run ends with. Read as they arrive: a
    /// query can match 100,000 scans.
    async fn massql_rows(&self, job: &Value, query_id: &str) -> Result<(Vec<Value>, Option<String>)> {
        let url = format!("{}{}", self.host, job["result_url"].as_str().unwrap_or_default());
        let mut r = self.http.get(url).query(&[("format", "jsonl")]).timeout(Duration::from_secs(900)).send().await?;
        if matches!(r.status().as_u16(), 404 | 410) {
            return Err(Expired.into());
        }
        if r.status().as_u16() >= 400 {
            return Err(anyhow!("FASST2 could not return the MassQL results: {}", error_text(r).await));
        }
        let (mut hits, mut error) = (Vec::new(), None);
        let mut buf: Vec<u8> = Vec::new();
        let mut line = |l: &[u8]| -> Result<()> {
            if l.iter().all(u8::is_ascii_whitespace) {
                return Ok(());
            }
            let v: Value = serde_json::from_slice(l).context("FASST2 sent a MassQL result line that is not JSON")?;
            match v.get("error") {
                Some(e) if v.get("usi").is_none() => error = Some(value_to_string(e)),
                _ => hits.extend(massql_hit(&v, query_id)),
            }
            Ok(())
        };
        while let Some(chunk) = r.chunk().await? {
            buf.extend_from_slice(&chunk);
            while let Some(i) = buf.iter().position(|&b| b == b'\n') {
                line(&buf[..i])?;
                buf.drain(..=i);
            }
        }
        line(&buf)?;
        if error.as_deref() == Some("EXPIRED") {
            return Err(Expired.into());
        }
        Ok((hits, error))
    }

    /// One run of a MassQL query (`body`; `what` it is, for FASST2's refusal):
    /// its final status, matching scans (as hits of `query`) and error line. A run
    /// FASST2 drops before its rows are read is run again; a download that breaks
    /// off is read again.
    async fn massql_run(
        &self,
        body: &Value,
        query: &str,
        what: &str,
        progress: &(dyn Fn(String) + Send + Sync),
    ) -> Result<(Value, Value, Vec<Value>, Option<String>)> {
        let mut resubmits = 0;
        loop {
            progress("submitting the query to FASST2".into());
            let job = self.submit(|| self.massql_submit(body, what)).await?;
            let run = async {
                let end = self.massql_wait(&job, progress).await?;
                let mut downloads = 0;
                loop {
                    match self.massql_rows(&job, query).await {
                        Err(e) if e.is::<reqwest::Error>() && downloads < 2 => downloads += 1,
                        rows => return rows.map(|(hits, error)| (end, hits, error)),
                    }
                }
            };
            match run.await {
                Ok((end, hits, error)) => return Ok((job, end, hits, error)),
                Err(e) if e.is::<Expired>() && resubmits < V2_RESUBMITS => {
                    resubmits += 1;
                    tracing::info!("FASST MassQL job {} was dropped before it was read: running it again", job["id"]);
                }
                Err(e) if e.is::<Expired>() => bail!("FASST2 dropped the MassQL results before they could be read. Please search again."),
                Err(e) => return Err(e),
            }
        }
    }

    /// The samples a MassQL query finds: FASST2 runs it over the index
    /// (POST /api/v2/massql) and returns every matching scan; here they become one
    /// row per ReDU sample (as `add_redu` makes of spectrum matches), with how many
    /// of the sample's scans matched. Queries it joins with `|||` run one after
    /// the other, and their scans are merged, as MassQL merges them; each row says
    /// which of them matched its scan.
    pub async fn massql_matches(
        &self,
        redu: &Arc<Redu>,
        query: &str,
        database: &str,
        max_matches: i64,
        progress: &(dyn Fn(String) + Send + Sync),
    ) -> Result<MassqlOutcome> {
        let _turn = self.massql_slots().await.acquire_owned().await?;
        let joined = crate::validate::massql_joined(query);
        let n = joined.len();
        let mut o = MassqlOutcome { joined: n, ..Default::default() };
        let (mut hits, mut seen): (Vec<Value>, HashSet<String>) = (Vec::new(), HashSet::new());
        for (i, part) in joined.iter().enumerate() {
            let k = i + 1;
            let what = if n > 1 { format!("query {k} of {n} of this MassQL query") } else { "this MassQL query".into() };
            let told = |m: String| progress(if n > 1 { format!("query {k} of {n}: {m}") } else { m });
            let body = json!({"library": database, "query": part, "max_matches": max_matches});
            let (job, end, found, error) = match self.massql_run(&body, query, &what, &told).await {
                Ok(run) => run,
                Err(e) if n > 1 && !e.is::<Rejected>() => return Err(e.context(format!("query {k} of {n} of the MassQL query"))),
                Err(e) => return Err(e),
            };
            for mut h in found {
                let Some(usi) = h["USI"].as_str().map(str::to_string) else { continue };
                if !seen.insert(usi) {
                    continue;
                }
                if n > 1 {
                    h[MASSQL_MATCH] = json!(format!("query {k}: {}", h[MASSQL_MATCH].as_str().unwrap_or_default()));
                }
                hits.push(h);
            }
            let p = &end["progress"];
            if p["truncated"].as_bool().unwrap_or(false) && p["stop_reason"].as_str() != Some("cancelled") {
                o.truncated.push(k);
            }
            o.max_matches = o.max_matches.or_else(|| value_as_i64(&end["max_matches"])).or_else(|| value_as_i64(&job["max_matches"]));
            let status = end["status"].as_str().unwrap_or_default();
            if status != "COMPLETED" {
                o.stopped.push(MassqlStop {
                    query: k,
                    status: status.to_string(),
                    stop_reason: p["stop_reason"].as_str().filter(|s| !s.is_empty()).map(str::to_string),
                    error: error.or_else(|| end.get("error").filter(|e| truthy(e)).map(value_to_string)),
                });
            }
            for w in p["stats"]["warnings"].as_array().into_iter().flatten().filter_map(|w| w.as_str()) {
                if !o.warnings.iter().any(|x| x == w) {
                    o.warnings.push(w.to_string());
                }
            }
        }
        o.scans = hits.len();
        let (query, redu) = (query.to_string(), redu.clone());
        o.table = tokio::task::spawn_blocking(move || massql_samples(hits.into_iter().map(|h| (h, 1)).collect(), &query, &redu)).await?;
        Ok(o)
    }

    /// The samples of a MassQL query's matching scans: every one of them from a
    /// bulk export (`massql_export`), which FASST2 makes for FASST collaborators;
    /// on other servers from its MassQL jobs (`massql_matches`), at most 100,000
    /// scans per query. Once FASST2 refuses this server an export, the jobs it is.
    pub async fn massql_search(&self, redu: &Arc<Redu>, query: &str, database: &str, progress: &(dyn Fn(String) + Send + Sync)) -> Result<MassqlOutcome> {
        if !self.exports_refused.load(AtomicOrdering::Relaxed) {
            match self.massql_export(redu, query, database, progress).await {
                Err(e) if e.is::<ExportRefused>() => {
                    self.exports_refused.store(true, AtomicOrdering::Relaxed);
                    tracing::warn!("FASST2 makes no MassQL exports for this server ({e}): its MassQL jobs return at most {} scans per query", massql_max_matches());
                }
                done => return done,
            }
        }
        self.massql_matches(redu, query, database, massql_max_matches(), progress).await
    }

    /// Every scan a MassQL query matches, from a bulk export (POST /api/v2/export,
    /// kind massql_batch): FASST2 searches the index once for all the queries the
    /// query joins with `|||` and writes their matching scans as Parquet parts,
    /// which are downloaded as it lists them, while it searches on. DuckDB then
    /// makes one row per file of them (`reduce_export`), and those one row per
    /// ReDU sample, as for MassQL jobs.
    async fn massql_export(&self, redu: &Arc<Redu>, query: &str, database: &str, progress: &(dyn Fn(String) + Send + Sync)) -> Result<MassqlOutcome> {
        let joined = crate::validate::massql_joined(query);
        let n = joined.len();
        let mut body = json!({"kind": "massql_batch", "library": database, "queries": joined, "format": "parquet"});
        if let Some(cap) = export_max_matches() {
            body["max_matches_per_query"] = json!(cap);
        }
        progress("submitting the query to FASST2".into());
        let job = self.submit(|| self.export_submit(&body, n)).await?;
        let mut run = ExportRun::new(self, &job)?;
        let start = Instant::now();
        let mut interval = 1.0; // FASST asks for at most one status poll per second
        let mut unclear_since: Option<Instant> = None;
        let end = loop {
            let st = self.massql_status(&job).await;
            match st["status"].as_str().unwrap_or("UNKNOWN") {
                "COMPLETED" | "FAILED" | "CANCELLED" => break st,
                "EXPIRED" | "NOT_FOUND" => bail!("FASST2 dropped the MassQL search before it could be read. Please search again."),
                "PENDING" => {
                    unclear_since = None;
                    progress("waiting for FASST2 to start the search (it runs a few at once)".into());
                }
                "RUNNING" => {
                    unclear_since = None;
                    let e = &st["export"];
                    let share = match (value_as_i64(&e["shards"]["done"]), value_as_i64(&e["shards"]["total"])) {
                        (Some(d), Some(t)) if t > 0 => format!(", {}% of the index searched", d * 100 / t),
                        _ => String::new(),
                    };
                    progress(format!("{} matching scans so far{share}", thousands(value_as_i64(&e["found"]).unwrap_or(0))));
                    // the parts it has written: downloaded while it searches on
                    run.fetch(&e["parts"], progress).await?;
                }
                "WAIT" => {}
                _ => {
                    let since = *unclear_since.get_or_insert_with(Instant::now);
                    if since.elapsed() > MASSQL_UNCLEAR {
                        let said = st.get("error").filter(|e| truthy(e)).map(value_to_string).unwrap_or_else(|| st.to_string());
                        bail!("FASST2 gave no status for the MassQL search for {} s ({said}).", MASSQL_UNCLEAR.as_secs());
                    }
                }
            }
            if start.elapsed() > EXPORT_MAX_WAIT {
                bail!("FASST2 did not finish the MassQL search in {} hours.", EXPORT_MAX_WAIT.as_secs() / 3600);
            }
            tokio::time::sleep(Duration::from_secs_f64(interval)).await;
            interval = (interval * 1.5).min(MAX_INTERVAL);
        };
        let e = &end["export"];
        run.fetch(&e["parts"], progress).await?;
        let mut o = MassqlOutcome { joined: n, exported: true, max_matches: export_max_matches(), ..Default::default() };
        let status = end["status"].as_str().unwrap_or_default();
        if status != "COMPLETED" {
            // a failed or cancelled export keeps the parts it closed
            let error = end.get("error").or_else(|| e.get("error")).filter(|v| truthy(v)).map(value_to_string);
            let timeout = error.as_deref().is_some_and(|t| t.contains("timeout") || t.contains("timed out"));
            o.stopped.push(MassqlStop { query: 0, status: status.to_string(), stop_reason: timeout.then(|| "timeout".into()), error });
        }
        for q in e["per_query"].as_array().into_iter().flatten() {
            if q["truncated"].as_bool() == Some(true) {
                o.truncated.extend(value_as_i64(&q["index"]).map(|i| i as usize + 1));
            }
        }
        // FASST2 stopped writing at its limit of rows (100,000,000)
        if !e["truncated_query"].is_null() || (e["truncated"].as_bool() == Some(true) && o.truncated.is_empty()) {
            o.export_cut = Some(value_as_i64(&e["max_rows"]).unwrap_or(100_000_000));
        }
        progress(format!("combining {} matching scans by sample", thousands(value_as_i64(&e["rows"]).unwrap_or(0))));
        let t = Instant::now();
        let files = {
            let _turn = self.reduce_turn.acquire().await?;
            let (dir, temp) = (run.dir.clone(), self.export_dir.join("duckdb_tmp"));
            tokio::task::spawn_blocking(move || reduce_export(&dir, &temp, n)).await??
        };
        run.finish().await;
        let reduced = t.elapsed().as_secs_f64();
        // half a million files take seconds: not on the server's async threads
        let (query, redu) = (query.to_string(), redu.clone());
        let (scans, files, table) = tokio::task::spawn_blocking(move || {
            let mut scans = 0;
            let mut hits = Vec::with_capacity(files.len());
            for f in files {
                scans += f.scans;
                let Some(mut h) = massql_hit(&f.row, &query) else { continue };
                if n > 1 {
                    h[MASSQL_MATCH] = json!(format!("query {}: {}", f.query + 1, h[MASSQL_MATCH].as_str().unwrap_or_default()));
                }
                hits.push((h, f.scans));
            }
            (scans, hits.len(), massql_samples(hits, &query, &redu))
        })
        .await?;
        (o.scans, o.table) = (scans, table);
        tracing::info!(
            "FASST2 MassQL export: {} scans in {} parts; {files} files ({reduced:.1}s), {} samples ({:.1}s)",
            o.scans,
            run.have.len(),
            o.table.len(),
            t.elapsed().as_secs_f64() - reduced
        );
        Ok(o)
    }

    async fn export_submit(&self, body: &Value, n: usize) -> Result<Value> {
        let r = self.http.post(format!("{}/api/v2/export", self.host)).json(body).timeout(Duration::from_secs(60)).send().await?;
        let status = r.status().as_u16();
        match status {
            429 | 503 => {
                let retry_after = retry_after(r.headers());
                let text = error_text(r).await;
                Err(HttpStatus { status, retry_after, text }.into())
            }
            // not a collaborator (403), or a FASST2 without exports
            403 | 404 | 405 | 501 => Err(ExportRefused(format!("HTTP {status}: {}", error_text(r).await)).into()),
            422 => {
                // the queries it cannot run, each in its own words; nothing ran
                let text = r.text().await.unwrap_or_default();
                let v: Value = serde_json::from_str(&text).unwrap_or(Value::Null);
                let which = |i: i64| if n > 1 { format!("query {} of {n} of this MassQL query", i + 1) } else { "this MassQL query".into() };
                let said: Vec<String> = v["errors"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .map(|e| format!("FASST2 cannot run {}: {}", which(value_as_i64(&e["index"]).unwrap_or(0)), value_to_string(&e["error"])))
                    .collect();
                let said = if said.is_empty() { format!("FASST2 cannot run this MassQL query: {}", v.get("error").map(value_to_string).unwrap_or(text)) } else { said.join(" ") };
                Err(Rejected(said).into())
            }
            s if s >= 400 => Err(anyhow!("FASST2 could not start the MassQL search (HTTP {s}): {}", error_text(r).await)),
            _ => Ok(r.json().await?),
        }
    }
}

/// One row per ReDU sample of a MassQL query's matching scans (`hits`, each with
/// the number of scans it stands for: one, or all a file's for the file's first
/// scan), as `add_redu` makes of spectrum matches: a sample's row is its first
/// hit's, with how many of the sample's scans matched (`Matching Scans`); copies
/// of a file count as the file. Each file's sample is found once, and only a
/// sample's first hit goes on to `add_redu`.
fn massql_samples(hits: Vec<(Value, usize)>, query: &str, redu: &Redu) -> Table {
    let files: Vec<Option<String>> = hits.iter().map(|(h, _)| h["USI"].as_str().and_then(|u| u.split_once(":scan:")).map(|(f, _)| f.to_string())).collect();
    let named: Vec<String> = files.iter().flatten().cloned().collect();
    let to_redu = align_files_to_redu(&named, redu);
    drop(named);
    // each sample's first hit (none for a file without ReDU metadata) and the scans of all its hits
    let mut first: HashMap<&str, Option<usize>> = HashMap::new();
    let mut scans = vec![0usize; hits.len()];
    for (i, f) in files.iter().enumerate() {
        let Some(f) = f else { continue };
        let sample = to_redu.get(f).unwrap_or(f).as_str();
        if let Some(at) = *first.entry(sample).or_insert_with(|| redu.has_usi(sample).then_some(i)) {
            scans[at] += hits[i].1;
        }
    }
    let firsts: HashSet<usize> = first.into_values().flatten().collect();
    let hits: Vec<Value> = hits
        .into_iter()
        .enumerate()
        .filter(|(i, _)| firsts.contains(i))
        .map(|(i, (mut h, _))| {
            h["Matching Scans"] = json!(scans[i]);
            h
        })
        .collect();
    if hits.is_empty() { Table::default() } else { add_redu_aligned(vec![(query.to_string(), hits)], redu, None, Some(&to_redu)) }
}

/// A MassQL export being read: the parts downloaded so far, in a folder of their
/// own, removed with it. Dropped before `finish` (the search failed or was
/// abandoned here), it also cancels the export at FASST2.
struct ExportRun {
    http: reqwest::Client,
    host: String,
    /// /api/v2/jobs/{id}: its status, and DELETE cancels or deletes it
    status_url: String,
    /// /api/v2/jobs/{id}/files: its parts are under it
    files_url: String,
    dir: PathBuf,
    have: HashSet<String>,
    finished: bool,
}

impl ExportRun {
    fn new(f: &Fasst, job: &Value) -> Result<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let dir = f.export_dir.join(format!("{}-{}", std::process::id(), NEXT.fetch_add(1, AtomicOrdering::Relaxed)));
        std::fs::create_dir_all(&dir).with_context(|| format!("cannot make {}", dir.display()))?;
        let url = |k: &str| job[k].as_str().unwrap_or_default().to_string();
        Ok(ExportRun { http: f.http.clone(), host: f.host.clone(), status_url: url("status_url"), files_url: url("result_url"), dir, have: HashSet::new(), finished: false })
    }

    /// Downloads the parts in `parts` (FASST2's listing) it does not have yet.
    async fn fetch(&mut self, parts: &Value, progress: &(dyn Fn(String) + Send + Sync)) -> Result<()> {
        for p in parts.as_array().into_iter().flatten() {
            let Some(name) = p["name"].as_str() else { continue };
            if self.have.contains(name) {
                continue;
            }
            // a plain file name: it becomes a path here and in the URL
            if !name.ends_with(".parquet") || name.starts_with('.') || !name.chars().all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c)) {
                bail!("FASST2 listed a part of the MassQL search named {name:?}.");
            }
            progress(format!("downloading the matching scans (part {})", self.have.len() + 1));
            let mut tries = 0;
            loop {
                match self.download(name, value_as_i64(&p["bytes"])).await {
                    Ok(()) => break,
                    Err(e) if tries < 2 => {
                        tries += 1;
                        tracing::info!("FASST2 export part {name}: {e:#}; downloading it again");
                    }
                    Err(e) => return Err(e.context(format!("could not download part {name} of the MassQL search from FASST2"))),
                }
            }
            self.have.insert(name.to_string());
        }
        Ok(())
    }

    async fn download(&self, name: &str, bytes: Option<i64>) -> Result<()> {
        use tokio::io::AsyncWriteExt;
        let mut r = self.http.get(format!("{}{}/{name}", self.host, self.files_url)).timeout(Duration::from_secs(3600)).send().await?;
        if !r.status().is_success() {
            bail!("HTTP {}", r.status().as_u16());
        }
        let mut out = tokio::fs::File::create(self.dir.join(name)).await?;
        let mut got: i64 = 0;
        while let Some(chunk) = r.chunk().await? {
            got += chunk.len() as i64;
            out.write_all(&chunk).await?;
        }
        out.flush().await?;
        match bytes {
            Some(b) if b != got => bail!("{got} of its {b} bytes arrived"),
            _ => Ok(()),
        }
    }

    /// Read: FASST2 may delete the export now (it would keep it an hour).
    async fn finish(&mut self) {
        self.finished = true;
        if let Err(e) = self.http.delete(format!("{}{}", self.host, self.status_url)).timeout(Duration::from_secs(15)).send().await {
            tracing::info!("could not delete a FASST2 export: {e}");
        }
    }
}

impl Drop for ExportRun {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
        if !self.finished {
            if let Ok(rt) = tokio::runtime::Handle::try_current() {
                let (http, url) = (self.http.clone(), format!("{}{}", self.host, self.status_url));
                rt.spawn(async move {
                    let _ = http.delete(url).timeout(Duration::from_secs(15)).send().await;
                });
            }
        }
    }
}

/// A file's first matching scan in a MassQL export (a MassqlRow), which query
/// (from 0) it is of, and how many scans of the file matched.
struct ExportFile {
    row: Value,
    query: usize,
    scans: usize,
}

/// One row per file of the scans in an export's parts (`dir`): its first scan,
/// by query, then by FASST2's spectrum id (the order MassQL jobs return scans
/// in), and how many of its scans matched, a scan several of the `joined`
/// queries match counting once, as the first of them. DuckDB reads the parts and
/// spills to `temp` what does not fit its memory; a query of tens of millions of
/// scans takes seconds.
fn reduce_export(dir: &Path, temp: &Path, joined: usize) -> Result<Vec<ExportFile>> {
    let mut parts: Vec<PathBuf> = std::fs::read_dir(dir)?.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "parquet")).collect();
    if parts.is_empty() {
        return Ok(Vec::new());
    }
    parts.sort();
    std::fs::create_dir_all(temp)?;
    let c = crate::db::scratch_connection(temp)?;
    let list: Vec<String> = parts.iter().map(|p| format!("'{}'", p.to_string_lossy().replace('\'', "''"))).collect();
    let src = format!("read_parquet([{}])", list.join(", "));
    let file = "split_part(usi, ':scan:', 1)";
    let sql = if joined > 1 {
        // a scan several of the queries match counts once: the scans first, then the files
        format!(
            "WITH scans AS (SELECT any_value({file}) AS f, spectrum_id, min(query_index) AS q FROM {src} WHERE usi <> '' GROUP BY spectrum_id), \
                  per_file AS (SELECT count(*) AS n, min({{'q': q, 's': spectrum_id}}) AS first FROM scans GROUP BY f) \
             SELECT p.n, r.query_index::UBIGINT, r.usi, r.precursor_mz::DOUBLE, r.rt::DOUBLE, r.charge::INTEGER, r.polarity, r.x::DOUBLE, r.matched::VARCHAR \
             FROM per_file p JOIN {src} r ON r.spectrum_id = p.first.s AND r.query_index = p.first.q \
             ORDER BY p.first"
        )
    } else {
        // one query: each row is a scan, and one pass makes the files (twice as fast)
        let row = "{'q': query_index::UBIGINT, 'usi': usi, 'pmz': precursor_mz::DOUBLE, 'rt': rt::DOUBLE, 'charge': charge::INTEGER, \
                   'pol': polarity, 'x': x::DOUBLE, 'm': matched::VARCHAR}";
        format!(
            "SELECT n, r.q, r.usi, r.pmz, r.rt, r.charge, r.pol, r.x, r.m FROM \
               (SELECT count(*) AS n, arg_min({row}, spectrum_id) AS r, min(spectrum_id) AS k FROM {src} WHERE usi <> '' GROUP BY {file}) \
             ORDER BY k"
        )
    };
    let mut stmt = c.prepare(&sql).context("could not read FASST2's MassQL export")?;
    let rows = stmt.query_map([], |r| {
        let matched: Option<String> = r.get(8)?;
        Ok(ExportFile {
            scans: r.get::<_, i64>(0)? as usize,
            query: r.get::<_, u64>(1)? as usize,
            row: json!({
                "usi": r.get::<_, String>(2)?,
                "precursor_mz": r.get::<_, Option<f64>>(3)?,
                "rt": r.get::<_, Option<f64>>(4)?,
                "charge": r.get::<_, Option<i32>>(5)?,
                "polarity": r.get::<_, Option<String>>(6)?,
                "x": r.get::<_, Option<f64>>(7)?,
                "matched": matched.and_then(|m| serde_json::from_str::<Value>(&m).ok()).unwrap_or_else(|| json!([])),
            }),
        })
    })?;
    rows.collect::<std::result::Result<Vec<_>, _>>().context("could not read FASST2's MassQL export")
}

/// One matching scan of a MassQL query (a `MassqlRow`) as a hit row: the scan,
/// what it matched, and the query it matched.
fn massql_hit(row: &Value, query_id: &str) -> Option<Value> {
    let usi = row["usi"].as_str().filter(|u| !u.is_empty())?;
    let matched = row["matched"].as_array().cloned().unwrap_or_default();
    let fragments = matched.iter().filter(|m| m["type"].as_str() == Some("MS2PROD")).count();
    let text: Vec<String> = matched
        .iter()
        .map(|m| {
            let what = m["type"].as_str().unwrap_or("?");
            let at = num(m.get("observed")).or_else(|| num(m.get("mz"))).map(|v| format!(" {v:.4}")).unwrap_or_default();
            let share = num(m.get("intensity_percent")).map(|v| format!(" ({}%)", (v * 10.0).round() / 10.0)).unwrap_or_default();
            format!("{what}{at}{share}")
        })
        .collect();
    let mut o = Map::new();
    o.insert("USI".into(), json!(usi));
    o.insert("Precursor_MZ".into(), row["precursor_mz"].clone());
    o.insert("RT (min)".into(), row["rt"].clone());
    o.insert("Charge".into(), row["charge"].clone());
    o.insert("Polarity".into(), row["polarity"].clone());
    if let Some(x) = row.get("x").filter(|x| !x.is_null()) {
        o.insert("MassQL X".into(), x.clone());
    }
    o.insert(MASSQL_MATCH.into(), json!(text.join("; ")));
    o.insert(MATCHED_FRAGMENTS.into(), json!(fragments));
    o.insert("query_spectrum_id".into(), json!(query_id));
    Some(Value::Object(o))
}

/// Python's json.dumps of a value (", " and ": " separators), for the compat API's
/// query_spectrum string.
fn py_json(v: &Value) -> String {
    match v {
        Value::Array(a) => format!("[{}]", a.iter().map(py_json).collect::<Vec<_>>().join(", ")),
        Value::Object(o) => format!("{{{}}}", o.iter().map(|(k, v)| format!("{}: {}", Value::String(k.clone()), py_json(v))).collect::<Vec<_>>().join(", ")),
        Value::Number(n) if n.is_f64() => format_float(n.as_f64().unwrap_or(f64::NAN)),
        other => other.to_string(),
    }
}

fn as_usi(id: &str) -> String {
    crate::links::library_usi(id)
}

/// The library-side USI of a match, for the links (a USI stays as it is).
fn lib_usi(id: &str) -> String {
    as_usi(id)
}

/// The MassBank accession behind a library id or a mzspec:MASSBANK USI.
fn massbank_accession(x: &str) -> Option<String> {
    let mut x = x.trim();
    if let Some(rest) = x.strip_prefix("mzspec:MASSBANK::accession:") {
        x = rest;
    }
    let mut parts = x.splitn(3, '-');
    let ok = parts.next() == Some("MSBNK")
        && parts.next().map(|f| !f.is_empty() && f.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')).unwrap_or(false)
        && parts.next().map(|r| !r.is_empty() && r.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')).unwrap_or(false);
    ok.then(|| x.to_string())
}

/// Precursor m/z and peaks of a MassBank record.
fn parse_massbank(text: &str) -> Option<(f64, Vec<[f64; 2]>)> {
    let mut precursor = None;
    let mut peaks = Vec::new();
    let mut in_peaks = false;
    for line in text.lines() {
        if in_peaks {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if line.starts_with("//") || !line.starts_with(' ') || parts.len() < 2 {
                break;
            }
            match (parts[0].parse::<f64>(), parts[1].parse::<f64>()) {
                (Ok(mz), Ok(i)) => peaks.push([mz, i]),
                _ => break,
            }
        } else if line.starts_with("PK$PEAK:") {
            in_peaks = true;
        } else if precursor.is_none() {
            if let Some(rest) = line.strip_prefix("MS$FOCUSED_ION: PRECURSOR_M/Z") {
                let first = rest.split_whitespace().next().unwrap_or_default();
                let numeric = !first.is_empty() && first.split('.').count() <= 2 && first.chars().all(|c| c.is_ascii_digit() || c == '.') && !first.starts_with('.') && !first.ends_with('.');
                if rest.starts_with(char::is_whitespace) && numeric {
                    precursor = first.parse::<f64>().ok();
                }
            }
        }
    }
    match precursor {
        Some(p) if !peaks.is_empty() => Some((p, peaks)),
        _ => None,
    }
}

// ---------------------------------------------------------------------------
// From FASST's hits to the results table
// ---------------------------------------------------------------------------

fn num(v: Option<&Value>) -> Option<f64> {
    v.and_then(value_as_f64).filter(|f| !f.is_nan())
}

/// FASST2 reports a hit's Delta Mass rounded to 0.01 Da (both APIs). It holds an
/// exact search's hits to the window itself (by the unrounded precursor m/z, and
/// again by the rounded Delta Mass), but not a modification search's. A hit is
/// held to its window widened by the 0.005 Da the rounding can hide: narrower, an
/// unmodified hit or a mass shift within the window could be dropped (an
/// unmodified hit 0.006 Da off, reported as 0.01, in a 0.009 Da window).
const DELTA_MASS_ROUNDING: f64 = 0.005 + 1e-9;

/// The hits of one FASST search StructureMASST keeps (filter_hits), labelled
/// with the query (`query_spectrum_id`); `tol`: the precursor m/z tolerance the
/// query was searched with (`Params::precursor_window`), held to as far as the
/// reported Delta Mass shows it (`DELTA_MASS_ROUNDING`). Rows stay JSON objects
/// in FASST's column order; the columns added here go to the end.
pub fn filter_hits(rows: Vec<Value>, qid: &str, p: &Params, tol: f64) -> Vec<Value> {
    let tol = tol + DELTA_MASS_ROUNDING;
    let mut rows: Vec<Map<String, Value>> = rows.into_iter().filter_map(|r| match r {
        Value::Object(o) => Some(o),
        _ => None,
    }).collect();
    if rows.is_empty() {
        return Vec::new();
    }
    if rows.iter().any(|r| r.contains_key("Charge")) {
        for r in rows.iter_mut() {
            let c = num(r.get("Charge")).map(|f| f.trunc() as i64).unwrap_or(0);
            r.insert("Charge".into(), json!(c));
        }
        rows.retain(|r| r["Charge"].as_i64().unwrap_or(0).abs() <= 1);
    }
    if !p.analog {
        rows.retain(|r| num(r.get("Delta Mass")).map(|d| d.abs() <= tol).unwrap_or(false));
    } else {
        if rows.first().and_then(|r| r.get("USI")).and_then(Value::as_str).map(|u| u.ends_with(".0")).unwrap_or(false) {
            for r in rows.iter_mut() {
                if let Some(Value::String(u)) = r.get_mut("USI") {
                    let keep = u.chars().count().saturating_sub(2);
                    *u = u.chars().take(keep).collect();
                }
            }
        }
        let mut kept = Vec::with_capacity(rows.len());
        for mut r in rows {
            let Some(d) = num(r.get("Delta Mass")).map(|d| -d) else { continue };
            r.insert("Delta Mass".into(), json!(d));
            r.insert("Unit Delta Mass".into(), json!(d.round_ties_even() as i64));
            if !(d.abs() >= 0.5 || d.abs() <= tol) {
                continue;
            }
            // beyond the largest shift asked for (FASST searched up to the next whole Da)
            if d.abs() > p.max_delta + tol {
                continue;
            }
            let modified = if d.abs() <= tol {
                "no"
            } else if d > 0.0 {
                "addition"
            } else {
                "elimination"
            };
            r.insert("Modified".into(), json!(modified));
            let d = if d.abs() < 1.0 { 0.0 } else { d };
            r.insert("Delta Mass".into(), json!(d));
            if let Some(m) = p.modimass {
                if !(d.abs() <= tol || (d.abs() - m).abs() <= tol) {
                    continue;
                }
            }
            if p.elimination && !p.addition && !(d.abs() <= tol || d < 0.0) {
                continue;
            }
            if p.addition && !p.elimination && !(d.abs() <= tol || d > 0.0) {
                continue;
            }
            kept.push(r);
        }
        rows = kept;
    }
    rows.retain(|r| num(r.get("Matching Peaks")).map(|m| m >= p.matching_peaks as f64).unwrap_or(false));
    rows.into_iter()
        .map(|mut r| {
            r.insert("query_spectrum_id".into(), json!(qid));
            Value::Object(r)
        })
        .collect()
}

/// (dataset, path without copy folders and extension, file name, folder names) of a file USI, in lower case.
#[derive(Clone, Debug, PartialEq)]
struct FileKey {
    dataset: String,
    path: String,
    name: String,
    folders: std::collections::BTreeSet<String>,
}

const COPY_DIRS: [&str; 4] = ["ccms_peak/", "gnps2_converted/", "peak/", "raw/"];

fn file_key(usi: &str) -> Option<FileKey> {
    let parts: Vec<&str> = usi.splitn(3, ':').collect();
    if parts.len() < 3 || parts[2].is_empty() {
        return None;
    }
    let mut path = parts[2].replace('\\', "/").trim_matches('/').to_lowercase();
    if path.starts_with("updates/") && path.matches('/').count() >= 2 {
        path = path.splitn(3, '/').nth(2).unwrap_or_default().to_string();
    }
    let mut stripped = true;
    while stripped {
        stripped = false;
        for d in COPY_DIRS {
            if let Some(rest) = path.strip_prefix(d) {
                path = rest.to_string();
                stripped = true;
            }
        }
    }
    let segs: Vec<&str> = path.split('/').collect();
    let last = segs[segs.len() - 1];
    let name = match last.rfind('.') {
        Some(i) => &last[..i],
        None => last,
    };
    let copy_folders: Vec<&str> = COPY_DIRS.iter().map(|d| d.trim_end_matches('/')).collect();
    let folders = segs[..segs.len() - 1].iter().filter(|s| !s.is_empty() && !copy_folders.contains(s)).map(|s| s.to_string()).collect();
    let mut joined: Vec<&str> = segs[..segs.len() - 1].to_vec();
    joined.push(name);
    Some(FileKey { dataset: parts[1].to_string(), path: joined.join("/"), name: name.to_string(), folders })
}

/// Matched file USIs tied to the ReDU file USI they stand for (align_files_to_redu):
/// FASST indexes converted copies (ccms_peak/....mzML, gnps2_converted/...) of
/// files ReDU lists under their original path. Exact matches stay; otherwise a
/// file is tied to the ReDU file of the same dataset with the same file name,
/// when that is unambiguous (see bin/workflow_stepwise.py for the rules).
fn align_files_to_redu(files: &[String], redu: &Redu) -> HashMap<String, String> {
    let mut mapping = HashMap::new();
    let mut uniq: Vec<&String> = Vec::new();
    let mut seen = HashSet::new();
    for f in files {
        if seen.insert(f.as_str()) {
            uniq.push(f);
        }
    }
    let exact: HashSet<&str> = uniq.iter().filter(|u| redu.has_usi(u)).map(|u| u.as_str()).collect();
    let keys: Vec<(&String, Option<FileKey>)> = uniq.iter().map(|u| (*u, file_key(u))).collect();
    // the dataset and file name of each file not in ReDU as it is
    let mut wanted: HashMap<&str, HashSet<&str>> = HashMap::new();
    for (u, k) in &keys {
        if let Some(k) = k.as_ref().filter(|_| !exact.contains(u.as_str())) {
            wanted.entry(k.dataset.as_str()).or_default().insert(k.name.as_str());
        }
    }
    if wanted.is_empty() {
        return mapping;
    }
    // the ReDU files of those datasets with such a name, by (dataset, file name)
    let mut redu_by_name: HashMap<(&str, &str), Vec<(String, FileKey)>> = HashMap::new();
    for ds in wanted.keys() {
        for &r in redu.rows_in_dataset(ds) {
            let u = redu.usi(r);
            let Some(k) = file_key(&u) else { continue };
            let Some((&dataset, names)) = wanted.get_key_value(k.dataset.as_str()) else { continue };
            if let Some(&name) = names.get(k.name.as_str()) {
                redu_by_name.entry((dataset, name)).or_default().push((u, k));
            }
        }
    }
    // the files of each (dataset, file name), in the order met
    type SameName<'a> = ((&'a str, &'a str), Vec<(&'a String, &'a FileKey)>);
    let mut matched_by_name: Vec<SameName> = Vec::new();
    let mut index: HashMap<(&str, &str), usize> = HashMap::new();
    for (u, k) in &keys {
        if let Some(k) = k {
            let key = (k.dataset.as_str(), k.name.as_str());
            let i = *index.entry(key).or_insert_with(|| {
                matched_by_name.push((key, Vec::new()));
                matched_by_name.len() - 1
            });
            matched_by_name[i].1.push((u, k));
        }
    }
    let fit = |fk: &FileKey, rk: &FileKey| -> f64 { if fk.path == rk.path { f64::INFINITY } else { fk.folders.intersection(&rk.folders).count() as f64 } };
    for (key, same_name) in &matched_by_name {
        let Some(redu_files) = redu_by_name.get(key) else { continue };
        let todo: Vec<(&String, &FileKey)> = same_name.iter().filter(|(u, _)| !exact.contains(u.as_str())).copied().collect();
        if todo.is_empty() {
            continue;
        }
        let folder_sets: HashSet<Vec<&String>> = same_name.iter().map(|(_, k)| k.folders.iter().collect()).collect();
        if redu_files.len() == 1 && folder_sets.len() == 1 {
            for (u, _) in &todo {
                mapping.insert((*u).clone(), redu_files[0].0.clone()); // one file, or copies of one file
            }
            continue;
        }
        for &(u, k) in &todo {
            // the folders decide
            let scores: Vec<f64> = redu_files.iter().map(|(_, rk)| fit(k, rk)).collect();
            let best = scores.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            if best <= 0.0 || scores.iter().filter(|&&s| s == best).count() != 1 {
                continue;
            }
            let pos = scores.iter().position(|&s| s == best).unwrap();
            let (r, rk) = &redu_files[pos];
            let rivals_lower = same_name.iter().filter(|&&(o, ok)| o != u && ok.folders != k.folders).all(|&(_, ok)| fit(ok, rk) < best);
            if rivals_lower {
                mapping.insert(u.clone(), r.clone());
            }
        }
    }
    if !mapping.is_empty() {
        tracing::info!("FASST: {} matched file(s) tied to their ReDU entry under another path", mapping.len());
    }
    mapping
}

fn sort_key(v: &Value) -> Option<f64> {
    num(Some(v))
}

/// FASST's hits with their ReDU metadata (add_redu): the best hit per file (per
/// file and mass shift in analogue searches), inner-joined with ReDU on the file.
fn add_redu(hits: Vec<(String, Vec<Value>)>, redu: &Redu, modification_condition: Option<&str>) -> Table {
    add_redu_aligned(hits, redu, modification_condition, None)
}

/// `add_redu`, with the hits' files tied to their ReDU entries already
/// (`align_files_to_redu` of all of them) when `aligned` is given.
fn add_redu_aligned(hits: Vec<(String, Vec<Value>)>, redu: &Redu, modification_condition: Option<&str>, aligned: Option<&HashMap<String, String>>) -> Table {
    // the hit columns in order of first appearance (as pandas builds the frame)
    let mut columns: Vec<String> = Vec::new();
    let mut known: HashSet<String> = HashSet::new();
    let mut rows: Vec<Map<String, Value>> = Vec::new();
    for (_, hs) in hits {
        for h in hs {
            if let Value::Object(mut o) = h {
                if let Some(v) = o.remove("GNPSLibraryAccession") {
                    o.insert("spectrum_id".into(), v);
                }
                for k in o.keys() {
                    if !known.contains(k) {
                        known.insert(k.clone());
                        columns.push(k.clone());
                    }
                }
                rows.push(o);
            }
        }
    }
    // the file and scan of each hit
    let mut kept = Vec::with_capacity(rows.len());
    for mut r in rows {
        let usi = r.get("USI").and_then(Value::as_str).unwrap_or_default().to_string();
        let Some((file, scan)) = usi.split_once(":scan:") else { continue };
        let Some(scan) = scan.trim().parse::<f64>().ok().filter(|s| s.is_finite()) else { continue };
        r.insert("mri".into(), json!(file));
        r.insert("scan_id".into(), json!(scan as i64));
        kept.push(r);
    }
    let mut rows = kept;
    for c in ["mri", "scan_id"] {
        if known.insert(c.to_string()) {
            columns.push(c.to_string());
        }
    }
    // converted copies tied to their ReDU file
    let computed;
    let mapping = match aligned {
        Some(m) => m,
        None => {
            let files: Vec<String> = rows.iter().map(|r| r["mri"].as_str().unwrap_or_default().to_string()).collect();
            computed = align_files_to_redu(&files, redu);
            &computed
        }
    };
    for r in rows.iter_mut() {
        let f = r["mri"].as_str().unwrap_or_default().to_string();
        if let Some(to) = mapping.get(&f) {
            r.insert("mri".into(), json!(to));
        }
    }
    // best first: score, then matching peaks (missing values last)
    let score = ["Cosine", "Entropy", "Reverse Cosine"].into_iter().find(|c| known.contains(*c)).unwrap_or("Cosine");
    let key = |r: &Map<String, Value>, c: &str| r.get(c).and_then(sort_key);
    // (hits without a score, as MassQL's, keep their order)
    if known.contains(score) || known.contains("Matching Peaks") {
        rows.sort_by(|a, b| {
            let desc = |x: Option<f64>, y: Option<f64>| match (x, y) {
                (Some(x), Some(y)) => y.total_cmp(&x),
                (Some(_), None) => std::cmp::Ordering::Less,
                (None, Some(_)) => std::cmp::Ordering::Greater,
                (None, None) => std::cmp::Ordering::Equal,
            };
            desc(key(a, score), key(b, score)).then(desc(key(a, "Matching Peaks"), key(b, "Matching Peaks")))
        });
    }
    // one row per file (and mass shift), counting the query spectra that matched it
    let modified = known.contains("Modified");
    let delta_col = if known.contains("Unit Delta Mass") { "Unit Delta Mass" } else { "Delta Mass" };
    let group = |r: &Map<String, Value>| -> (String, String) {
        let file = r["mri"].as_str().unwrap_or_default().to_string();
        let shift = if modified { r.get(delta_col).map(value_to_string).unwrap_or_default() } else { String::new() };
        (file, shift)
    };
    let mut spectra: HashMap<(String, String), HashSet<String>> = HashMap::new();
    for r in &rows {
        if let Some(q) = r.get("query_spectrum_id").filter(|v| !v.is_null()) {
            spectra.entry(group(r)).or_default().insert(value_to_string(q));
        }
    }
    let mut seen = HashSet::new();
    rows.retain(|r| seen.insert(group(r)));
    columns.push("unique_spectra_in_mri".into());
    // inner join with ReDU on the file
    let usi_col = redu.col("USI");
    let redu_cols: Vec<usize> = (0..redu.columns.len()).filter(|&c| Some(c) != usi_col).collect();
    let mut out = Table::new(columns.clone());
    out.columns.extend(redu_cols.iter().map(|&c| redu.columns[c].clone()));
    for r in &rows {
        let file = r["mri"].as_str().unwrap_or_default();
        let matches = redu.rows_with_usi(file);
        if matches.is_empty() {
            continue;
        }
        let n = spectra.get(&group(r)).map(|s| s.len()).unwrap_or(0);
        let mut base: Vec<Value> = columns[..columns.len() - 1].iter().map(|c| r.get(c).cloned().unwrap_or(Value::Null)).collect();
        base.push(json!(n));
        for row in matches {
            let mut values = base.clone();
            values.extend(redu_cols.iter().map(|&c| redu.value(row, c)));
            out.rows.push(values);
        }
    }
    // analogues only where the parent was found (in the same file, dataset or organism)
    if let (true, Some(cond)) = (out.has("Modified"), modification_condition.filter(|c| !c.is_empty())) {
        let cond = if cond == "Raw file" { "mri" } else { cond };
        if let (Some(m), Some(c)) = (out.col("Modified"), out.col(cond)) {
            let valid: HashSet<String> = out.rows.iter().filter(|r| r[m] == "no").map(|r| value_to_string(&r[c])).collect();
            out.rows.retain(|r| valid.contains(&value_to_string(&r[c])));
        }
    }
    out
}

/// The query's library columns next to its matches: SMILES (as query_smiles),
/// adduct, precursor m/z, how many similar spectra stand behind the match, and
/// the InChIKey block.
fn add_library_columns(t: &mut Table, library: &Table) {
    let defaults: [(&str, Value); 5] = [
        ("Smiles", json!("")),
        ("Adduct", json!("Unknown")),
        ("Precursor_MZ", Value::Null),
        ("similar_library_spectra", json!(0)),
        ("inchikey_first_block", json!("UNKNOWN")),
    ];
    let lib_col = |c: &str| library.col(c);
    let mut by_id: HashMap<String, Vec<usize>> = HashMap::new();
    if let Some(q) = lib_col("query_spectrum_id") {
        for (i, row) in library.rows.iter().enumerate() {
            by_id.entry(value_to_string(&row[q])).or_default().push(i);
        }
    }
    let q = t.col("query_spectrum_id");
    let unique = t.col("unique_spectra_in_mri");
    let mut rows = Vec::with_capacity(t.len());
    for row in t.rows.drain(..) {
        let id = q.map(|c| value_to_string(&row[c])).unwrap_or_default();
        let lib_rows: Vec<Option<usize>> = match by_id.get(&id) {
            Some(v) => v.iter().map(|&i| Some(i)).collect(),
            None => vec![None],
        };
        for lr in lib_rows {
            let mut r = row.clone();
            for (c, default) in &defaults {
                let v = match (lr, lib_col(c)) {
                    (Some(i), Some(ci)) => library.rows[i][ci].clone(),
                    (Some(_), None) => default.clone(),
                    (None, _) => Value::Null,
                };
                r.push(v);
            }
            // similar_library_spectra: how many more spectra stand behind it, "0" … "9+"
            let n = r.len();
            let similar = value_as_i64(&r[n - 2]);
            let uniq = unique.and_then(|c| value_as_i64(&r[c]));
            r[n - 2] = match (similar, uniq) {
                (Some(s), Some(u)) => {
                    let x = (s + u - 2).min(9);
                    json!(if x >= 9 { "9+".to_string() } else { x.to_string() })
                }
                _ => Value::Null,
            };
            rows.push(r);
        }
    }
    t.rows = rows;
    for c in ["query_smiles", "Adduct", "Precursor_MZ", "similar_library_spectra", "inchikey_first_block"] {
        t.columns.push(c.to_string());
    }
}

/// ModiFinder (apps.gnps2.org/modifinder) for an analogue: the query's structure
/// and library spectrum (the known compound) against the matched raw data
/// spectrum (the modified one, whose structure is unknown, so no smilesMod).
fn modifinder_link(smiles: &str, library_usi: &str, match_usi: &str, adduct: &str) -> String {
    format!(
        "https://apps.gnps2.org/modifinder?smiles={}&usiK={}&usiM={}&adduct={}&ppm={MODIFINDER_PPM}",
        py_quote_plus(smiles),
        py_quote_plus(library_usi),
        py_quote_plus(match_usi),
        py_quote_plus(adduct)
    )
}

/// Analogue searches: the ModiFinder link (where it can place the modification)
/// and the LC peak link at both masses.
fn add_modification_links(t: &mut Table) {
    let get = |r: &Vec<Value>, c: Option<usize>| c.map(|c| r[c].clone()).unwrap_or(Value::Null);
    let (usi, lib, smiles, adduct, modified, pmz, delta) = (t.col("USI"), t.col("lib_usi"), t.col("query_smiles"), t.col("Adduct"), t.col("Modified"), t.col("Precursor_MZ"), t.col("Delta Mass"));
    let mut sites = Vec::with_capacity(t.len());
    let mut lc = Vec::with_capacity(t.len());
    for r in &t.rows {
        let usi_s = value_to_string(&get(r, usi));
        let add = value_to_string(&get(r, adduct));
        let key = adduct_key(&add);
        let site = if value_to_string(&get(r, modified)) != "no" && MODIFINDER_ADDUCTS.contains(&key.as_str()) {
            modifinder_link(&value_to_string(&get(r, smiles)), &value_to_string(&get(r, lib)), &usi_s, &key)
        } else {
            String::new()
        };
        sites.push(json!(site));
        let p = get(r, pmz);
        let mz_modi = format_float(value_as_f64(&p).unwrap_or(f64::NAN) + value_as_f64(&get(r, delta)).unwrap_or(f64::NAN));
        let mz_unmodi = value_to_string(&p);
        lc.push(json!(format!(
            "https://dashboard.gnps2.org//?xic_mz={mz_modi}%3B{mz_unmodi}&xic_formula=&xic_peptide=&xic_tolerance=0.01&xic_ppm_tolerance=10\
             &xic_tolerance_unit=Da&xic_rt_window=&xic_norm=False&xic_file_grouping=FILE&xic_integration_type=AUC&show_ms2_markers=True\
             &ms2marker_color=blue&ms2marker_size=5&ms2_identifier=MS2%3A1939&show_lcms_2nd_map=False&map_plot_zoom=%7B%7D\
             &polarity_filtering=None&polarity_filtering2=None&tic_option=TIC&overlay_usi=None&overlay_mz=None&overlay_rt=None\
             &overlay_color=&overlay_size=&overlay_hover=&overlay_filter_column=&overlay_filter_value=&feature_finding_type=Off\
             &feature_finding_ppm=10&feature_finding_noise=10000&feature_finding_min_peak_rt=0.05&feature_finding_max_peak_rt=1.5\
             &feature_finding_rt_tolerance=0.3&massql_statement=QUERY+scaninfo%28MS2DATA%29&sychronization_session_id=4843dbcfa45a4411996350ee24062088\
             &chromatogram_options=%5B%5D&comment=&map_plot_color_scale=Hot_r&map_plot_quantization_level=Medium&plot_theme=plotly_white\
             #%7B%22usi%22%3A%20%22{}%22%2C%20%22usi2%22%3A%20%22%22%7D",
            py_quote_plus(&usi_s)
        )));
    }
    t.set_column("modification_site", sites);
    t.set_column("Check LC peak", lc);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(analog: bool) -> Params {
        Params {
            database: "db".into(),
            analog,
            precursor_mz_tol: 0.05,
            fragment_mz_tol: 0.05,
            precursor_ppm: None,
            min_score: 0.7,
            matching_peaks: 5,
            modimass: None,
            max_delta: 100.0,
            elimination: false,
            addition: false,
            modification_condition: None,
            score: "cosine".into(),
            reverse: "index".into(),
            output_folder: None,
        }
    }

    fn hit(usi: &str, delta: f64, cos: f64, peaks: i64, charge: i64) -> Value {
        json!({"Delta Mass": delta, "USI": usi, "Charge": charge, "Cosine": cos, "Matching Peaks": peaks, "Unit Delta Mass": 0, "Dataset": "MSV1"})
    }

    #[test]
    fn exact_hits_are_filtered_like_filter_hits() {
        let rows = vec![
            hit("mzspec:MSV1:a.mzML:scan:1", 0.01, 0.9, 6, 1),
            hit("mzspec:MSV1:a.mzML:scan:2", 0.2, 0.9, 6, 1),   // delta beyond the tolerance
            hit("mzspec:MSV1:a.mzML:scan:3", 0.0, 0.9, 4, 1),   // too few peaks
            hit("mzspec:MSV1:a.mzML:scan:4", 0.0, 0.9, 6, 2),   // charge 2
        ];
        let kept = filter_hits(rows, "CCMSLIB1", &params(false), 0.05);
        assert_eq!(kept.len(), 1);
        assert_eq!(kept[0]["query_spectrum_id"], "CCMSLIB1");
        let keys: Vec<&String> = kept[0].as_object().unwrap().keys().collect();
        assert_eq!(keys.last().unwrap().as_str(), "query_spectrum_id");
    }

    #[test]
    fn a_tolerance_in_ppm_sets_each_query_s_window() {
        let mut p = params(false);
        assert_eq!(p.precursor_window(None), Ok(0.05), "no ppm: the search's tolerance in Da");
        p.precursor_ppm = Some(5.0);
        let w = p.precursor_window(Some(181.0495)).unwrap();
        assert!((w - 0.000905).abs() < 1e-6, "5 ppm of aspirin's [M+H]+: {w}");
        let wide = p.precursor_window(Some(20000.0)).unwrap();
        assert!((wide - 0.1).abs() < 1e-9, "in place of the 0.05 Da, also where wider: {wide}");
        assert!(p.precursor_window(None).is_err() && p.precursor_window(Some(f64::NAN)).is_err());
        // the hits are held to the query's window as far as FASST2's Delta Mass,
        // rounded to 0.01 Da, shows it: in a 0.0009 Da window 0.01 is out...
        let usi = |n: u32| format!("mzspec:MSV1:a.mzML:scan:{n}");
        let kept = filter_hits(vec![hit(&usi(1), 0.0, 0.9, 6, 1), hit(&usi(2), -0.01, 0.9, 6, 1)], "q", &p, w);
        assert_eq!(kept.iter().map(|r| r["USI"].as_str().unwrap()).collect::<Vec<_>>(), [usi(1)]);
        // ...while in a 0.009 Da window (30 ppm at m/z 300) it is a hit FASST2
        // found 0.005 to 0.009 Da off, and stays; 0.02 is out
        p.precursor_ppm = Some(30.0);
        let w300 = p.precursor_window(Some(300.0)).unwrap();
        let kept = filter_hits(vec![hit(&usi(1), 0.01, 0.9, 6, 1), hit(&usi(2), -0.02, 0.9, 6, 1)], "q", &p, w300);
        assert_eq!(kept.iter().map(|r| r["USI"].as_str().unwrap()).collect::<Vec<_>>(), [usi(1)]);
        // an analogue's shift too: 16.00 and 15.99 can be within 0.0009 Da of
        // 15.9949, 16.01 cannot; 0.01 is neither unmodified nor a modification
        let mut m = params(true);
        m.modimass = Some(15.9949);
        let rows = [(3, -16.0), (4, -15.99), (5, -16.01), (6, 0.0), (7, 0.01)].map(|(n, d)| hit(&usi(n), d, 0.9, 6, 1)).to_vec();
        let kept = filter_hits(rows, "q", &m, w);
        let got: Vec<(&str, &str)> = kept.iter().map(|r| (r["USI"].as_str().unwrap(), r["Modified"].as_str().unwrap())).collect();
        assert_eq!(got, [(usi(3).as_str(), "addition"), (usi(4).as_str(), "addition"), (usi(6).as_str(), "no")]);
    }

    #[test]
    fn analogue_hits_get_their_shift_and_kind() {
        let rows = vec![
            hit("mzspec:MSV1:a.mzML:scan:1", -18.0106, 0.9, 6, 1), // FASST's sign: an addition of water
            hit("mzspec:MSV1:a.mzML:scan:2", 0.3, 0.9, 6, 1),     // between tolerance and 0.5: dropped
            hit("mzspec:MSV1:a.mzML:scan:3", 0.01, 0.9, 6, 1),
            hit("mzspec:MSV1:a.mzML:scan:4", 2.5, 0.9, 6, 1),     // -2.5: rounds half to even
        ];
        let kept = filter_hits(rows, "q", &params(true), 0.05);
        assert_eq!(kept.len(), 3);
        assert_eq!((kept[0]["Delta Mass"].as_f64(), kept[0]["Unit Delta Mass"].as_i64(), kept[0]["Modified"].as_str()), (Some(18.0106), Some(18), Some("addition")));
        assert_eq!((kept[1]["Delta Mass"].as_f64(), kept[1]["Modified"].as_str()), (Some(0.0), Some("no")));
        assert_eq!((kept[2]["Unit Delta Mass"].as_i64(), kept[2]["Modified"].as_str()), (Some(-2), Some("elimination")));
        let mut only_additions = params(true);
        only_additions.addition = true;
        let kept = filter_hits(vec![hit("mzspec:MSV1:a.mzML:scan:4", 2.5, 0.9, 6, 1)], "q", &only_additions, 0.05);
        assert!(kept.is_empty());
    }

    #[test]
    fn a_modification_search_keeps_shifts_up_to_its_maximum() {
        let usi = |n: u32| format!("mzspec:MSV1:a.mzML:scan:{n}");
        let p = params(true); // at most 100 Da
        // FASST's sign: -100.0 is an addition of 100 Da; 100.06 is past 100 Da and
        // the 0.055 the 0.05 Da window and the rounding allow
        let rows = [(1, -100.0), (2, 100.04), (3, -100.06), (4, 150.0), (5, 0.0)].map(|(n, d)| hit(&usi(n), d, 0.9, 6, 1)).to_vec();
        let kept = filter_hits(rows, "q", &p, 0.05);
        let got: Vec<(&str, f64)> = kept.iter().map(|r| (r["USI"].as_str().unwrap(), r["Delta Mass"].as_f64().unwrap())).collect();
        assert_eq!(got, [(usi(1).as_str(), 100.0), (usi(2).as_str(), -100.04), (usi(5).as_str(), 0.0)]);
        // FASST is asked for the whole daltons above all of them
        assert_eq!(p.delta_window(0.05), 101);
        assert_eq!(p.delta_window(0.0), 101, "a shift reported as 100.00 can be 100.005 Da");
        let mut q = p.clone();
        q.max_delta = 42.5;
        assert_eq!(q.delta_window(0.0009), 43);
    }

    #[test]
    fn converted_copies_find_their_redu_file() {
        assert_eq!(file_key("mzspec:MSV1:ccms_peak/Pos/A1.mzML").map(|k| (k.path, k.name)), Some(("pos/a1".into(), "a1".into())));
        assert_eq!(file_key("mzspec:MSV1:updates/2020-01-01/peak/pos/A1.mzXML").map(|k| k.path), Some("pos/a1".into()));
        // A1 is indexed (and linked); the other files are ReDU rows of files the release has not indexed
        let redu = crate::redu::tests::redu_from(
            "CREATE TABLE mri_table (mri VARCHAR, mri_id_int BIGINT);
             INSERT INTO mri_table VALUES ('mzspec:MSV1:peak/pos/A1.mzXML', 1);
             CREATE TABLE redu_table (USI VARCHAR, mri_id_int BIGINT, SampleType VARCHAR, redu_link VARCHAR);
             INSERT INTO redu_table VALUES ('mzspec:MSV1:peak/pos/A1.mzXML', 1, 'x', 'exact');
             CREATE TABLE redu_unlinked (USI VARCHAR, SampleType VARCHAR, unlinked_reason VARCHAR);
             INSERT INTO redu_unlinked VALUES ('mzspec:MSV1:peak/pos/B.mzXML', 'y', 'file_not_indexed'),
               ('mzspec:MSV1:peak/neg/B.mzXML', 'z', 'file_not_indexed'), ('mzspec:MSV2:x.mzML', 'w', 'dataset_not_indexed');",
        );
        let files: Vec<String> = ["mzspec:MSV1:ccms_peak/pos/A1.mzML", "mzspec:MSV1:ccms_peak/pos/B.mzML", "mzspec:MSV1:ccms_peak/B.mzML", "mzspec:MSV2:x.mzML"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let m = align_files_to_redu(&files, &redu);
        assert_eq!(m.get("mzspec:MSV1:ccms_peak/pos/A1.mzML").map(String::as_str), Some("mzspec:MSV1:peak/pos/A1.mzXML"));
        assert_eq!(m.get("mzspec:MSV1:ccms_peak/pos/B.mzML").map(String::as_str), Some("mzspec:MSV1:peak/pos/B.mzXML"), "the folders decide");
        assert_eq!(m.get("mzspec:MSV1:ccms_peak/B.mzML"), None, "no folder to tell pos from neg");
        assert_eq!(m.get("mzspec:MSV2:x.mzML"), None, "an exact match stays");

        let hits = vec![(
            "q".to_string(),
            vec![
                json!({"USI": "mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5", "Cosine": 0.8, "Matching Peaks": 6, "query_spectrum_id": "q"}),
                json!({"USI": "mzspec:MSV1:peak/pos/A1.mzXML:scan:9", "Cosine": 0.9, "Matching Peaks": 6, "query_spectrum_id": "q2"}),
                json!({"USI": "mzspec:MSV9:nowhere.mzML:scan:1", "Cosine": 0.99, "Matching Peaks": 6, "query_spectrum_id": "q"}),
            ],
        )];
        let t = add_redu(hits, &redu, None);
        assert_eq!(t.len(), 1, "a copy and its original count once; files without ReDU drop out");
        assert_eq!(t.cell(0, "scan_id"), Some(&json!(9)));
        assert_eq!(t.cell(0, "unique_spectra_in_mri"), Some(&json!(2)));
        assert_eq!(t.cell(0, "SampleType"), Some(&json!("x")));
        assert_eq!(t.cell(0, "mri_id_int"), Some(&json!(1)));
        assert!(!t.has("USI_y") && t.columns.iter().filter(|c| *c == "mri").count() == 1);
    }

    /// A ReDU table with one sample, MSV1's pos/A1 (also indexed as a converted copy).
    const MASSQL_REDU: &str = "
        CREATE TABLE mri_table (mri VARCHAR, mri_id_int BIGINT);
        INSERT INTO mri_table VALUES ('mzspec:MSV1:peak/pos/A1.mzXML', 1);
        CREATE TABLE redu_table (USI VARCHAR, mri_id_int BIGINT, SampleType VARCHAR, redu_link VARCHAR);
        INSERT INTO redu_table VALUES ('mzspec:MSV1:peak/pos/A1.mzXML', 1, 'x', 'exact');
        CREATE TABLE redu_unlinked (USI VARCHAR, SampleType VARCHAR, unlinked_reason VARCHAR);";

    /// A MassqlRow as FASST2 sends it.
    fn massql_row(usi: &str, scan: i64) -> Value {
        json!({"spectrum_id": scan, "usi": usi, "file": usi.split_once(":scan:").unwrap().0, "dataset": "MSV1", "scan": scan,
               "rt": 0.26393333, "precursor_mz": 195.077702360312, "charge": 0, "polarity": "positive",
               "matched": [{"condition": 0, "type": "MS2PREC", "value": 195.0877, "observed": 195.077702360312, "mz": null, "intensity_percent": null},
                           {"condition": 1, "type": "MS2PROD", "value": 138.0662, "observed": 138.06023, "mz": 138.06023, "intensity_percent": 94.1616, "intensity": 48.7}]})
    }

    #[test]
    fn a_massql_row_says_what_the_scan_matched() {
        let h = massql_hit(&massql_row("mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5", 5), "QUERY q").unwrap();
        assert_eq!(h[MASSQL_MATCH], json!("MS2PREC 195.0777; MS2PROD 138.0602 (94.2%)"));
        assert_eq!(h[MATCHED_FRAGMENTS], json!(1));
        assert_eq!((h["USI"].as_str(), h["Precursor_MZ"].as_f64(), h["RT (min)"].as_f64()), (Some("mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5"), Some(195.077702360312), Some(0.26393333)));
        assert_eq!((h["Polarity"].as_str(), h["query_spectrum_id"].as_str()), (Some("positive"), Some("QUERY q")));
        assert!(h.get("MassQL X").is_none(), "no X in the query, no column");
        assert!(massql_hit(&json!({"error": "timeout"}), "q").is_none(), "the line a failed run ends with is no scan");
    }

    /// FASST2's MassQL API, as far as `massql_matches` uses it. A query naming
    /// MS1DATA is refused, one with "slow" times out (its rows stay readable), the
    /// first job of one with "gone" is dropped before it is read, one with "second"
    /// finds a scan the others find and a new one; others run once and stop at
    /// max_matches.
    ///
    /// Its exports (`/api/v2/export`, `/api/v2/jobs/...`) hold part-00000 (query
    /// 0: scans 5, 9 and 20 of three files, one of them the copy of another) and,
    /// for two queries, part-00001 (query 1: scan 5 again and a new one). The
    /// first status lists part-00000 while running; an export with "slow" fails
    /// with that part only; a query naming MS1DATA is refused; with
    /// `refuse_exports` every export is (as for a client that is no collaborator).
    #[derive(Default)]
    struct FakeFasst2 {
        bodies: std::sync::Mutex<Vec<Value>>,
        polls: std::sync::Mutex<HashMap<String, usize>>,
        refuse_exports: bool,
        exports: std::sync::Mutex<Vec<Value>>,
        downloads: std::sync::Mutex<Vec<String>>,
        deleted: std::sync::Mutex<Vec<String>>,
        parts: PathBuf,
    }

    /// A folder of its own under the system's temporary one.
    fn test_dir(what: &str) -> PathBuf {
        static N: AtomicU64 = AtomicU64::new(0);
        let d = std::env::temp_dir().join(format!("sm_{what}_{}_{}", std::process::id(), N.fetch_add(1, AtomicOrdering::Relaxed)));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// A Parquet part of a MassQL export as FASST2 writes them: (query_index,
    /// spectrum id, USI) and the MassqlRow columns of `massql_row`.
    fn export_part(path: &Path, rows: &[(u32, u64, &str)]) {
        let values: Vec<String> = rows
            .iter()
            .map(|(q, id, usi)| {
                let m = massql_row(usi, *id as i64)["matched"].to_string().replace('\'', "''");
                let file = usi.split_once(":scan:").unwrap().0;
                format!("({q}::UINTEGER, {id}::UBIGINT, '{usi}', '{file}', 'MSV1', {id}::UINTEGER, 0.26393333::DOUBLE, 195.077702360312::DOUBLE, 0::INTEGER, 'positive', NULL::DOUBLE, '{m}')")
            })
            .collect();
        let c = duckdb::Connection::open_in_memory().unwrap();
        c.execute_batch(&format!(
            "COPY (SELECT * FROM (VALUES {}) t(query_index, spectrum_id, usi, file, dataset, scan, rt, precursor_mz, charge, polarity, x, matched)) \
             TO '{}' (FORMAT parquet)",
            values.join(", "),
            path.display()
        ))
        .unwrap();
    }

    const A1: &str = "mzspec:MSV1:ccms_peak/pos/A1.mzML";

    async fn fake_fasst2() -> (Arc<FakeFasst2>, String) {
        fake_fasst2_with(false).await
    }

    async fn fake_fasst2_with(refuse_exports: bool) -> (Arc<FakeFasst2>, String) {
        use axum::extract::{Path, State};
        use axum::http::StatusCode;
        use axum::routing::{get, post};
        use axum::{Json, Router};
        type S = State<Arc<FakeFasst2>>;
        let query_of = |f: &FakeFasst2, id: &str| -> String {
            let n: usize = id.trim_start_matches("job").parse().unwrap();
            f.bodies.lock().unwrap()[n - 1]["query"].as_str().unwrap().to_string()
        };
        let submit = |State(f): S, Json(b): Json<Value>| async move {
            let mut bodies = f.bodies.lock().unwrap();
            bodies.push(b.clone());
            if b["query"].as_str().unwrap().contains("MS1DATA") {
                return (StatusCode::UNPROCESSABLE_ENTITY, Json(json!({"detail": "MS1 data and conditions are not supported"})));
            }
            let id = format!("job{}", bodies.len());
            (StatusCode::ACCEPTED, Json(json!({"id": id, "kind": "massql", "status": "PENDING", "status_url": format!("/api/v2/massql/{id}"),
                "result_url": format!("/api/v2/massql/{id}/result"), "query": b["query"], "max_matches": b["max_matches"]})))
        };
        let status = move |State(f): S, Path(id): Path<String>| async move {
            let q = query_of(&f, &id);
            let polls = { let mut p = f.polls.lock().unwrap(); let n = p.entry(id.clone()).or_default(); *n += 1; *n };
            if q.contains("gone") && id == "job1" {
                return (StatusCode::NOT_FOUND, Json(json!({"detail": "unknown MassQL job"})));
            }
            let body = |status: &str, progress: Value| Json(json!({"id": id, "kind": "massql", "status": status, "max_matches": 50, "progress": progress}));
            if polls == 1 && !q.contains("gone") {
                return (StatusCode::OK, body("RUNNING", json!({"matches": 2, "datasets": 1, "shards_done": 344, "shards_total": 1376, "finished": false})));
            }
            if q.contains("slow") {
                return (StatusCode::OK, body("FAILED", json!({"matches": 4, "datasets": 2, "finished": true, "truncated": false, "stop_reason": "timeout"})));
            }
            if q.contains("second") {
                return (StatusCode::OK, body("COMPLETED", json!({"matches": 2, "datasets": 1, "finished": true, "truncated": false,
                    "stats": {"warnings": ["queries see the stored peaks"]}})));
            }
            (StatusCode::OK, body("COMPLETED", json!({"matches": 4, "datasets": 2, "finished": true, "truncated": true, "stop_reason": "max_matches",
                "stats": {"warnings": ["queries see the stored peaks"]}})))
        };
        let result = move |State(f): S, Path(id): Path<String>| async move {
            let q = query_of(&f, &id);
            if q.contains("second") {
                let rows = [("mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5", 5), ("mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:30", 30)];
                return rows.iter().map(|(u, s)| massql_row(u, *s).to_string() + "\n").collect::<String>();
            }
            let mut lines: Vec<String> = [
                ("mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5", 5),
                ("mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:9", 9),
                ("mzspec:MSV1:peak/pos/A1.mzXML:scan:2", 12), // the original of the copy above
                ("mzspec:MSV9:nowhere.mzML:scan:1", 20),     // no ReDU metadata
            ]
            .iter()
            .map(|(u, s)| massql_row(u, *s).to_string())
            .collect();
            if q.contains("slow") {
                lines.push(json!({"error": "timeout after 900 s"}).to_string());
            }
            lines.join("\n") + "\n"
        };
        let export = |State(f): S, Json(b): Json<Value>| async move {
            let mut exports = f.exports.lock().unwrap();
            exports.push(b.clone());
            if f.refuse_exports {
                return (StatusCode::FORBIDDEN, Json(json!({"error": "exports are for whitelisted clients", "code": "not_whitelisted"})));
            }
            let qs: Vec<String> = b["queries"].as_array().unwrap().iter().map(|q| q.as_str().unwrap().to_string()).collect();
            let bad: Vec<Value> = qs.iter().enumerate().filter(|(_, q)| q.contains("MS1DATA")).map(|(i, _)| json!({"index": i, "error": "MS1DATA is not supported on this index"})).collect();
            if !bad.is_empty() {
                return (StatusCode::UNPROCESSABLE_ENTITY, Json(json!({"error": "invalid queries; nothing was run", "code": "invalid_queries", "errors": bad})));
            }
            let id = format!("exp{}", exports.len());
            (StatusCode::ACCEPTED, Json(json!({"id": id, "kind": "export", "status": "PENDING", "status_url": format!("/api/v2/jobs/{id}"),
                "result_url": format!("/api/v2/jobs/{id}/files"), "export": "massql_batch", "format": "parquet"})))
        };
        let export_status = move |State(f): S, Path(id): Path<String>| async move {
            let n: usize = id.trim_start_matches("exp").parse().unwrap();
            let b = f.exports.lock().unwrap()[n - 1].clone();
            let (joined, slow) = (b["queries"].as_array().unwrap().len(), b.to_string().contains("slow"));
            let polls = { let mut p = f.polls.lock().unwrap(); let k = p.entry(id.clone()).or_default(); *k += 1; *k };
            let part = |name: &str, rows: i64| json!({"name": name, "rows": rows, "bytes": std::fs::metadata(f.parts.join(name)).unwrap().len(),
                "url": format!("/api/v2/jobs/{id}/files/{name}")});
            let first = part("part-00000.parquet", 4);
            if polls == 1 {
                return Json(json!({"id": id, "kind": "export", "status": "RUNNING", "export": {"phase": "searching", "found": 4, "rows": 4,
                    "shards": {"done": 344, "total": 1376}, "parts": [first], "max_rows": 100_000_000, "truncated": false}}));
            }
            if slow {
                return Json(json!({"id": id, "kind": "export", "status": "FAILED", "error": "export timed out after 14400 s",
                    "export": {"phase": "done", "found": 4, "rows": 4, "parts": [first], "max_rows": 100_000_000, "truncated": false}}));
            }
            let mut parts = vec![first];
            let mut per_query = vec![json!({"index": 0, "matches": 4, "truncated": false})];
            if joined > 1 {
                parts.push(part("part-00001.parquet", 2));
                per_query.push(json!({"index": 1, "matches": 2, "truncated": false}));
            }
            Json(json!({"id": id, "kind": "export", "status": "COMPLETED", "export": {"phase": "done", "found": 6, "rows": 6, "parts": parts,
                "per_query": per_query, "max_rows": 100_000_000, "truncated": false, "shards": {"done": 1376, "total": 1376}}}))
        };
        let export_file = move |State(f): S, Path((_, name)): Path<(String, String)>| async move {
            f.downloads.lock().unwrap().push(name.clone());
            match std::fs::read(f.parts.join(&name)) {
                Ok(bytes) => (StatusCode::OK, bytes),
                Err(_) => (StatusCode::NOT_FOUND, Vec::new()),
            }
        };
        let export_delete = move |State(f): S, Path(id): Path<String>| async move {
            f.deleted.lock().unwrap().push(id);
            Json(json!({"status": "DELETED"}))
        };
        let parts = test_dir("export_parts");
        export_part(&parts.join("part-00000.parquet"), &[
            (0, 5, "mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5"),
            (0, 9, "mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:9"),
            (0, 12, "mzspec:MSV1:peak/pos/A1.mzXML:scan:2"), // the original of the copy above
            (0, 20, "mzspec:MSV9:nowhere.mzML:scan:1"),      // no ReDU metadata
        ]);
        export_part(&parts.join("part-00001.parquet"), &[(1, 5, "mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:5"), (1, 30, "mzspec:MSV1:ccms_peak/pos/A1.mzML:scan:30")]);
        let fake = Arc::new(FakeFasst2 { refuse_exports, parts, ..Default::default() });
        let app = Router::new()
            .route("/api/v2/limits", get(|| async { Json(json!({"you": {"features": {"massql_job": {"bulk_in_flight": 1}}}})) }))
            .route("/api/v2/massql", post(submit))
            .route("/api/v2/massql/{id}", get(status))
            .route("/api/v2/massql/{id}/result", get(result))
            .route("/api/v2/export", post(export))
            .route("/api/v2/jobs/{id}", get(export_status).delete(export_delete))
            .route("/api/v2/jobs/{id}/files/{name}", get(export_file))
            .with_state(fake.clone());
        let listener = tokio::net::TcpListener::bind("127.0.0.1:0").await.unwrap();
        let addr = listener.local_addr().unwrap();
        tokio::spawn(async move { axum::serve(listener, app).await.unwrap() });
        (fake, format!("http://{addr}"))
    }

    #[tokio::test]
    async fn a_massql_query_finds_its_samples_at_fasst2() {
        let (fake, host) = fake_fasst2().await;
        let fasst = Fasst::with_host(&host).unwrap();
        let redu = Arc::new(crate::redu::tests::redu_from(MASSQL_REDU));
        let said = std::sync::Mutex::new(Vec::new());
        let progress = |m: String| said.lock().unwrap().push(m);
        let q = "QUERY scaninfo(MS2DATA) WHERE MS2PREC=195.0877:TOLERANCEMZ=0.01 AND MS2PROD=138.0662:TOLERANCEMZ=0.01";

        let o = fasst.massql_matches(&redu, q, "metabolomicspanrepo_index", 50, &progress).await.unwrap();
        assert_eq!(fake.bodies.lock().unwrap()[0], json!({"library": "metabolomicspanrepo_index", "query": q, "max_matches": 50}));
        assert_eq!((o.scans, o.joined, o.truncated.clone(), o.max_matches), (4, 1, vec![1], Some(50)));
        assert!(o.stopped.is_empty());
        assert_eq!(o.warnings, vec!["queries see the stored peaks".to_string()]);
        assert_eq!(o.table.len(), 1, "one row per ReDU sample: a copy counts as its original, a file without ReDU drops out");
        assert_eq!(o.table.cell(0, "Matching Scans"), Some(&json!(3)));
        assert_eq!(o.table.cell(0, "SampleType"), Some(&json!("x")));
        assert_eq!(o.table.cell(0, "query_spectrum_id"), Some(&json!(q)));
        assert_eq!(o.table.cell(0, MASSQL_MATCH), Some(&json!("MS2PREC 195.0777; MS2PROD 138.0602 (94.2%)")));
        assert!(!o.table.has("Cosine") && !o.table.has("Matching Peaks"), "a MassQL match has no score");
        assert!(said.lock().unwrap().iter().any(|m| m == "2 matching scans in 1 datasets so far, 25% of the index searched"), "{:?}", said.lock().unwrap());

        // a run FASST2 stopped at its time limit keeps the scans it found
        let o = fasst.massql_matches(&redu, &format!("{q} AND RTMIN=0 # slow"), "metabolomicspanrepo_index", 50, &progress).await.unwrap();
        let stop = MassqlStop { query: 1, status: "FAILED".into(), stop_reason: Some("timeout".into()), error: Some("timeout after 900 s".into()) };
        assert_eq!((o.stopped, o.scans, o.table.len(), o.truncated.len()), (vec![stop], 4, 1, 0));

        // FASST2's own words when it cannot run a query
        let e = fasst.massql_matches(&redu, "QUERY scaninfo(MS1DATA) WHERE MS1MZ=195.0877", "metabolomicspanrepo_index", 50, &progress).await.unwrap_err();
        assert_eq!(e.to_string(), "FASST2 cannot run this MassQL query: MS1 data and conditions are not supported");
        assert_eq!(fake.bodies.lock().unwrap().len(), 3, "a refused query is not sent again");
    }

    #[tokio::test]
    async fn queries_joined_by_bars_run_one_by_one_and_their_scans_are_merged() {
        let (fake, host) = fake_fasst2().await;
        let fasst = Fasst::with_host(&host).unwrap();
        let redu = Arc::new(crate::redu::tests::redu_from(MASSQL_REDU));
        let said = std::sync::Mutex::new(Vec::new());
        let progress = |m: String| said.lock().unwrap().push(m);
        let q = "# two rules\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662\n|||\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22 # second";
        let o = fasst.massql_matches(&redu, q, "metabolomicspanrepo_index", 50, &progress).await.unwrap();
        let sent: Vec<String> = fake.bodies.lock().unwrap().iter().map(|b| b["query"].as_str().unwrap().to_string()).collect();
        assert_eq!(sent, ["# two rules\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22 # second"]);
        // the first finds 4 scans, the second one of those again and a new one
        assert_eq!((o.joined, o.scans, o.truncated.clone(), o.stopped.len()), (2, 5, vec![1], 0));
        assert_eq!(o.table.len(), 1);
        assert_eq!(o.table.cell(0, "Matching Scans"), Some(&json!(4)), "the sample's 3 scans and the new one");
        assert_eq!(o.table.cell(0, "query_spectrum_id"), Some(&json!(q)));
        assert_eq!(o.table.cell(0, MASSQL_MATCH), Some(&json!("query 1: MS2PREC 195.0777; MS2PROD 138.0602 (94.2%)")));
        assert!(said.lock().unwrap().iter().any(|m| m.starts_with("query 2 of 2: ")), "{:?}", said.lock().unwrap());
        assert_eq!(o.warnings, vec!["queries see the stored peaks".to_string()], "each warning once");

        // which of them FASST2 refuses, in its words
        let e = fasst
            .massql_matches(&redu, "QUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662 ||| QUERY scaninfo(MS1DATA) WHERE MS1MZ=195.0877", "metabolomicspanrepo_index", 50, &progress)
            .await
            .unwrap_err();
        assert_eq!(e.to_string(), "FASST2 cannot run query 2 of 2 of this MassQL query: MS1 data and conditions are not supported");
    }

    #[test]
    fn an_export_becomes_each_files_first_scan_and_its_number_of_scans() {
        let dir = test_dir("export_reduce");
        export_part(&dir.join("part-00000.parquet"), &[(0, 5, &format!("{A1}:scan:5")), (0, 9, &format!("{A1}:scan:9")), (0, 20, "mzspec:MSV9:x.mzML:scan:1")]);
        // scan 5 again (counts once, as query 0's), a new scan, and a file only query 1 matches
        export_part(&dir.join("part-00001.parquet"), &[(1, 3, &format!("{A1}:scan:3")), (1, 5, &format!("{A1}:scan:5")), (1, 7, "mzspec:MSV1:B2.mzML:scan:7")]);
        let files = reduce_export(&dir, &dir.join("tmp"), 2).unwrap();
        let got: Vec<(&str, usize, usize)> = files.iter().map(|f| (f.row["usi"].as_str().unwrap(), f.query, f.scans)).collect();
        // by query, then by spectrum id: A1's first is query 0's scan 5, though query 1 matched scan 3 before it
        // A1: scans 5, 9 and 3 (5 once)
        assert_eq!(got, [(format!("{A1}:scan:5").as_str(), 0, 3), ("mzspec:MSV9:x.mzML:scan:1", 0, 1), ("mzspec:MSV1:B2.mzML:scan:7", 1, 1)]);
        let h = massql_hit(&files[0].row, "q").unwrap();
        assert_eq!(h[MASSQL_MATCH], json!("MS2PREC 195.0777; MS2PROD 138.0602 (94.2%)"));
        assert_eq!((h["Precursor_MZ"].as_f64(), h["Charge"].as_i64(), h["Polarity"].as_str()), (Some(195.077702360312), Some(0), Some("positive")));
        // one query: each row is a scan of its own
        let one = test_dir("export_reduce_one");
        export_part(&one.join("part-00000.parquet"), &[(0, 9, &format!("{A1}:scan:9")), (0, 5, &format!("{A1}:scan:5"))]);
        let files = reduce_export(&one, &one.join("tmp"), 1).unwrap();
        assert_eq!((files.len(), files[0].scans, files[0].row["usi"].as_str()), (1, 2, Some(format!("{A1}:scan:5").as_str())));
        assert!(reduce_export(&test_dir("export_reduce_none"), &dir.join("tmp"), 1).unwrap().is_empty(), "no parts, no files");
        for d in [dir, one] {
            std::fs::remove_dir_all(d).unwrap();
        }
    }

    /// Times the steps from a MassQL export's parts to samples, on real parts
    /// (MASSQL_BENCH_PARTS) and the real ReDU table (FASSTRECORDS_DB,
    /// STRUCTUREMASST_CACHE_DIR): `cargo test --release bench_export -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn bench_export_to_samples() {
        let var = |k: &str| PathBuf::from(std::env::var(k).unwrap_or_else(|_| panic!("set {k}")));
        let (parts, db, cache) = (var("MASSQL_BENCH_PARTS"), var("FASSTRECORDS_DB"), var("STRUCTUREMASST_CACHE_DIR"));
        let conn = crate::db::open_connection(&db, None).unwrap();
        let redu = crate::redu::load(&conn, &db, &cache).unwrap();
        let joined = std::env::var("MASSQL_BENCH_JOINED").ok().and_then(|v| v.parse().ok()).unwrap_or(2);
        let t = Instant::now();
        let lap = |what: &str, t: &mut Instant| {
            eprintln!("{what}: {:.2}s", t.elapsed().as_secs_f64());
            *t = Instant::now();
        };
        let mut t = t;
        let files = reduce_export(&parts, &cache.join("bench_tmp"), joined).unwrap();
        lap(&format!("reduce_export: {} files", files.len()), &mut t);
        let hits: Vec<(Value, usize)> = files.into_iter().filter_map(|f| massql_hit(&f.row, "q").map(|h| (h, f.scans))).collect();
        lap("massql_hit", &mut t);
        let names: Vec<String> = hits.iter().filter_map(|(h, _)| h["USI"].as_str()?.split_once(":scan:").map(|(f, _)| f.to_string())).collect();
        let m = align_files_to_redu(&names, &redu);
        lap(&format!("align_files_to_redu: {} tied", m.len()), &mut t);
        let table = massql_samples(hits, "q", &redu);
        lap(&format!("massql_samples: {} samples", table.len()), &mut t);
        drop(table);
        lap("drop", &mut t);
    }

    #[tokio::test]
    async fn a_collaborator_gets_every_match_from_an_export() {
        let (fake, host) = fake_fasst2().await;
        let exports = test_dir("exports");
        let fasst = Fasst::with_host(&host).unwrap().with_export_dir(exports.clone());
        let redu = Arc::new(crate::redu::tests::redu_from(MASSQL_REDU));
        let said = std::sync::Mutex::new(Vec::new());
        let progress = |m: String| said.lock().unwrap().push(m);
        let q = "# two rules\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662\n|||\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22";
        let o = fasst.massql_search(&redu, q, "metabolomicspanrepo_index", &progress).await.unwrap();
        assert_eq!(fake.exports.lock().unwrap()[0], json!({"kind": "massql_batch", "library": "metabolomicspanrepo_index", "format": "parquet",
            "queries": ["# two rules\nQUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662", "QUERY scaninfo(MS2DATA) WHERE MS2PROD=273.22"]}));
        assert!(fake.bodies.lock().unwrap().is_empty(), "no MassQL jobs");
        // the scans of both queries, scan 5 once: the same samples as from MassQL jobs, from every match
        assert_eq!((o.exported, o.joined, o.scans, o.truncated.clone(), o.export_cut, o.stopped.len()), (true, 2, 5, vec![], None, 0));
        assert_eq!(o.table.len(), 1, "one row per ReDU sample: a copy counts as its original, a file without ReDU drops out");
        assert_eq!(o.table.cell(0, "Matching Scans"), Some(&json!(4)));
        assert_eq!(o.table.cell(0, MASSQL_MATCH), Some(&json!("query 1: MS2PREC 195.0777; MS2PROD 138.0602 (94.2%)")));
        assert_eq!(o.table.cell(0, "SampleType"), Some(&json!("x")));
        assert_eq!(o.table.cell(0, "query_spectrum_id"), Some(&json!(q)));
        let said = said.lock().unwrap().clone();
        for m in ["4 matching scans so far, 25% of the index searched", "downloading the matching scans (part 1)", "downloading the matching scans (part 2)", "combining 6 matching scans by sample"] {
            assert!(said.iter().any(|s| s == m), "{m:?} not in {said:?}");
        }
        // each part downloaded once, though listed twice; the export deleted at FASST2 and here
        assert_eq!(*fake.downloads.lock().unwrap(), ["part-00000.parquet", "part-00001.parquet"]);
        assert_eq!(*fake.deleted.lock().unwrap(), ["exp1"]);
        let left: Vec<_> = std::fs::read_dir(&exports).unwrap().flatten().map(|e| e.file_name()).filter(|n| n != "duckdb_tmp").collect();
        assert!(left.is_empty(), "{left:?}");

        // FASST2's words for a query it cannot run; nothing runs
        let e = fasst.massql_search(&redu, "QUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662 ||| QUERY scaninfo(MS1DATA) WHERE MS1MZ=195.0877", "metabolomicspanrepo_index", &progress).await.unwrap_err();
        assert_eq!(e.to_string(), "FASST2 cannot run query 2 of 2 of this MassQL query: MS1DATA is not supported on this index");
        assert!(fake.bodies.lock().unwrap().is_empty(), "a refused query is not sent as jobs either");
        let _ = std::fs::remove_dir_all(&exports);
    }

    #[tokio::test]
    async fn an_export_fasst2_stops_keeps_the_scans_it_wrote() {
        let (fake, host) = fake_fasst2().await;
        let exports = test_dir("exports");
        let fasst = Fasst::with_host(&host).unwrap().with_export_dir(exports.clone());
        let redu = Arc::new(crate::redu::tests::redu_from(MASSQL_REDU));
        let o = fasst.massql_search(&redu, "QUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662 # slow", "metabolomicspanrepo_index", &|_| {}).await.unwrap();
        let stop = MassqlStop { query: 0, status: "FAILED".into(), stop_reason: Some("timeout".into()), error: Some("export timed out after 14400 s".into()) };
        assert_eq!((o.stopped, o.scans, o.table.len()), (vec![stop], 4, 1));
        assert_eq!(o.table.cell(0, "Matching Scans"), Some(&json!(3)));
        assert_eq!(o.table.cell(0, MASSQL_MATCH), Some(&json!("MS2PREC 195.0777; MS2PROD 138.0602 (94.2%)")), "one query: no 'query 1:'");
        assert_eq!(*fake.deleted.lock().unwrap(), ["exp1"]);
        let _ = std::fs::remove_dir_all(&exports);
    }

    #[tokio::test]
    async fn a_server_fasst2_makes_no_exports_for_gets_its_capped_jobs() {
        let (fake, host) = fake_fasst2_with(true).await;
        let fasst = Fasst::with_host(&host).unwrap().with_export_dir(test_dir("exports"));
        let redu = Arc::new(crate::redu::tests::redu_from(MASSQL_REDU));
        let q = "QUERY scaninfo(MS2DATA) WHERE MS2PREC=195.0877:TOLERANCEMZ=0.01 AND MS2PROD=138.0662:TOLERANCEMZ=0.01";
        let o = fasst.massql_search(&redu, q, "metabolomicspanrepo_index", &|_| {}).await.unwrap();
        assert_eq!((o.exported, o.scans, o.truncated.clone(), o.max_matches), (false, 4, vec![1], Some(50)));
        assert_eq!(o.table.cell(0, "Matching Scans"), Some(&json!(3)));
        // asked once: later queries go to the jobs straight away
        fasst.massql_search(&redu, q, "metabolomicspanrepo_index", &|_| {}).await.unwrap();
        assert_eq!((fake.exports.lock().unwrap().len(), fake.bodies.lock().unwrap().len()), (1, 2));
    }

    #[tokio::test]
    async fn a_massql_job_fasst2_drops_is_run_again() {
        let (fake, host) = fake_fasst2().await;
        let fasst = Fasst::with_host(&host).unwrap();
        let redu = Arc::new(crate::redu::tests::redu_from(MASSQL_REDU));
        let o = fasst.massql_matches(&redu, "QUERY scaninfo(MS2DATA) WHERE MS2PROD=138.0662 # gone", "metabolomicspanrepo_index", 50, &|_| {}).await.unwrap();
        assert_eq!(fake.bodies.lock().unwrap().len(), 2);
        assert_eq!((o.stopped.len(), o.table.len()), (0, 1));
    }

    #[test]
    fn massbank_records_and_dates_are_read() {
        let rec = "ACCESSION: MSBNK-X-1\nMS$FOCUSED_ION: PRECURSOR_M/Z 195.0877\nPK$NUM_PEAK: 2\nPK$PEAK: m/z int. rel.int.\n  50.1 10 100\n  60 20 200\n//\n";
        assert_eq!(parse_massbank(rec), Some((195.0877, vec![[50.1, 10.0], [60.0, 20.0]])));
        assert_eq!(massbank_accession("mzspec:MASSBANK::accession:MSBNK-RIKEN-PR100001").as_deref(), Some("MSBNK-RIKEN-PR100001"));
        assert_eq!(massbank_accession("CCMSLIB00000001547"), None);
        assert_eq!(massbank_accession("MSBNK-../x-1"), None);
        let t = httpdate_parse("Thu, 01 Jan 1970 00:01:40 GMT").unwrap();
        assert_eq!(t.duration_since(std::time::UNIX_EPOCH).unwrap().as_secs(), 100);
        assert_eq!(py_json(&json!([[50.0, 10.5]])), "[[50.0, 10.5]]");
        assert_eq!(adduct_key("[M+H]1+"), adduct_key("[M+H]+"));
        assert_eq!(adduct_key("[M+Cl]1-"), "[M+Cl]-");
        assert_eq!(adduct_key("[M+2H]2+"), "[M+2H]2+");
        assert_eq!(adduct_key("[M+NH4]+"), "[M+NH4]+");
        let link = modifinder_link("CC(=O)O", "mzspec:GNPS:GNPS-LIBRARY:accession:CCMSLIB1", "mzspec:MSV1:a b.mzML:scan:5", &adduct_key("[M+H]1+"));
        assert_eq!(
            link,
            "https://apps.gnps2.org/modifinder?smiles=CC%28%3DO%29O&usiK=mzspec%3AGNPS%3AGNPS-LIBRARY%3Aaccession%3ACCMSLIB1\
             &usiM=mzspec%3AMSV1%3Aa+b.mzML%3Ascan%3A5&adduct=%5BM%2BH%5D%2B&ppm=25"
        );
        assert!(MODIFINDER_ADDUCTS.contains(&adduct_key("[M-H]1-").as_str()));
        assert!(!MODIFINDER_ADDUCTS.contains(&adduct_key("[M+NH3+H]1+").as_str()));
    }
}
