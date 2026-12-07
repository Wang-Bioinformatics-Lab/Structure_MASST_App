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

use anyhow::{anyhow, Result};
use serde_json::{json, Map, Value};
use std::collections::{HashMap, HashSet, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tokio::sync::{OnceCell, OwnedSemaphorePermit, Semaphore};

use crate::links::py_quote_plus;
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
    /// the minimum of the chosen score
    pub min_score: f64,
    pub matching_peaks: i64,
    pub modimass: Option<f64>,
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

/// What FASST searches for: a USI it resolves itself, or peaks.
#[derive(Clone, Debug)]
pub enum Query {
    Usi(String),
    Spectrum { precursor_mz: Value, peaks: Value },
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct Failure {
    pub spectrum: String,
    pub error: String,
}

pub struct Fasst {
    http: reqwest::Client,
    host: String,
    gate: Gate,
    compat_slots: Arc<Semaphore>,
    /// (exact, analog) v2 searches this server may run at once, read from FASST once
    v2_slots: OnceCell<(Arc<Semaphore>, Arc<Semaphore>)>,
    /// the last health check that passed
    healthy_at: Mutex<Option<Instant>>,
    massbank_dir: PathBuf,
}

impl Fasst {
    pub fn new() -> Result<Self> {
        let host = std::env::var("FASST_API_SERVER_URL").ok().filter(|s| !s.trim().is_empty()).unwrap_or_else(|| "https://fasst2.gnps2.org".into());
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
            healthy_at: Mutex::new(None),
            massbank_dir,
        })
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

    async fn compat_submit(&self, query: &Query, p: &Params, lower_upper_delta: i64) -> Result<String> {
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
        body.insert("pm_tolerance".into(), json!(p.precursor_mz_tol));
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

    async fn compat_search(&self, queries: &[(String, Query)], p: &Params, failures: &mut Vec<Failure>) -> Vec<(String, Vec<Value>)> {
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
                let (qid, query) = &queries[i];
                match self.submit(|| self.compat_submit(query, p, 170)).await {
                    Ok(token) => in_flight.push((i, token, Instant::now(), permit)),
                    Err(e) => {
                        failures.push(Failure { spectrum: qid.clone(), error: format!("{e:#}") });
                        done.insert(i);
                    }
                }
            }
            for (i, token, at, _permit) in in_flight {
                let qid = &queries[i].0;
                if at.elapsed() >= COMPAT_TTL {
                    to_request.push_front(i); // its token went stale before its turn
                    continue;
                }
                match self.compat_collect(&token, qid, p.output_folder.as_deref()).await {
                    Ok(rows) => {
                        let hits = filter_hits(rows, qid, p);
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

    async fn v2_search(&self, queries: &[(String, Query)], p: &Params, failures: &mut Vec<Failure>) -> Result<Vec<(String, Vec<Value>)>> {
        let mut body = json!({
            "library": p.database, "analog": p.analog, "score": p.score,
            "pm_tolerance": p.precursor_mz_tol, "fragment_tolerance": p.fragment_mz_tol,
            "cosine_threshold": p.min_score, "min_matched_peaks": p.matching_peaks,
            "lower_delta": 170, "upper_delta": 170, "async": true,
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
            tracing::info!("FASST v2: {}: {msg}", queries[i].0);
            failures.push(Failure { spectrum: queries[i].0.clone(), error: msg });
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
                match &queries[i].1 {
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
                            let hits = filter_hits(rows, &queries[run.i].0, p);
                            tracing::info!("FASST v2: {} hits for {}", hits.len(), queries[run.i].0);
                            if !hits.is_empty() {
                                out.push((queries[run.i].0.clone(), hits));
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
    async fn search_all(&self, queries: &[(String, Query)], p: &Params) -> Result<(Vec<(String, Vec<Value>)>, Vec<Failure>)> {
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
            min_score: 0.7,
            matching_peaks: 0,
            modimass: None,
            elimination: false,
            addition: false,
            modification_condition: None,
            score: "cosine".into(),
            reverse: "index".into(),
            output_folder: None,
        };
        let check = async {
            let q = Query::Usi("mzspec:GNPS:GNPS-LIBRARY:accession:CCMSLIB00005435899".into());
            let token = self.submit(|| self.compat_submit(&q, &p, 100)).await?;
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
        let mut queries = Vec::with_capacity(ids.len());
        for id in ids {
            let q = self.library_query(&id).await;
            queries.push((id, q));
        }
        let (hits, failures) = self.search_all(&queries, p).await?;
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
        let queries: Vec<(String, Query)> = spectra
            .iter()
            .map(|(id, mz, peaks)| (id.clone(), Query::Spectrum { precursor_mz: mz.clone(), peaks: peaks.clone() }))
            .collect();
        let (hits, failures) = self.search_all(&queries, p).await?;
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

/// The hits of one FASST search StructureMASST keeps (filter_hits), labelled
/// with the query (`query_spectrum_id`). Rows stay JSON objects in FASST's
/// column order; the columns added here go to the end.
pub fn filter_hits(rows: Vec<Value>, qid: &str, p: &Params) -> Vec<Value> {
    let mut rows: Vec<Map<String, Value>> = rows.into_iter().filter_map(|r| match r {
        Value::Object(o) => Some(o),
        _ => None,
    }).collect();
    if rows.is_empty() {
        return Vec::new();
    }
    let tol = p.precursor_mz_tol;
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
            let modified = if d.abs() <= tol {
                "no"
            } else if d > tol {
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
    let datasets: HashSet<&str> = keys.iter().filter(|(u, k)| k.is_some() && !exact.contains(u.as_str())).map(|(_, k)| k.as_ref().unwrap().dataset.as_str()).collect();
    if datasets.is_empty() {
        return mapping;
    }
    // ReDU files of those datasets, by (dataset, file name)
    let mut redu_by_name: HashMap<(String, String), Vec<(String, FileKey)>> = HashMap::new();
    for ds in &datasets {
        for &r in redu.rows_in_dataset(ds) {
            let u = redu.usi(r);
            if let Some(k) = file_key(&u) {
                redu_by_name.entry((k.dataset.clone(), k.name.clone())).or_default().push((u, k));
            }
        }
    }
    let mut matched_by_name: Vec<((String, String), Vec<(&String, FileKey)>)> = Vec::new();
    let mut index: HashMap<(String, String), usize> = HashMap::new();
    for (u, k) in &keys {
        if let Some(k) = k {
            let key = (k.dataset.clone(), k.name.clone());
            let i = *index.entry(key.clone()).or_insert_with(|| {
                matched_by_name.push((key, Vec::new()));
                matched_by_name.len() - 1
            });
            matched_by_name[i].1.push((u, k.clone()));
        }
    }
    let fit = |fk: &FileKey, rk: &FileKey| -> f64 { if fk.path == rk.path { f64::INFINITY } else { fk.folders.intersection(&rk.folders).count() as f64 } };
    for (key, same_name) in &matched_by_name {
        let Some(redu_files) = redu_by_name.get(key) else { continue };
        let todo: Vec<&(&String, FileKey)> = same_name.iter().filter(|(u, _)| !exact.contains(u.as_str())).collect();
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
        for (u, k) in &todo {
            // the folders decide
            let scores: Vec<f64> = redu_files.iter().map(|(_, rk)| fit(k, rk)).collect();
            let best = scores.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            if best <= 0.0 || scores.iter().filter(|&&s| s == best).count() != 1 {
                continue;
            }
            let pos = scores.iter().position(|&s| s == best).unwrap();
            let (r, rk) = &redu_files[pos];
            let rivals_lower = same_name.iter().filter(|(o, ok)| o != u && ok.folders != k.folders).all(|(_, ok)| fit(ok, rk) < best);
            if rivals_lower {
                mapping.insert((*u).clone(), r.clone());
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
                    if known.insert(k.clone()) {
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
    let files: Vec<String> = rows.iter().map(|r| r["mri"].as_str().unwrap_or_default().to_string()).collect();
    let mapping = align_files_to_redu(&files, redu);
    for r in rows.iter_mut() {
        let f = r["mri"].as_str().unwrap_or_default().to_string();
        if let Some(to) = mapping.get(&f) {
            r.insert("mri".into(), json!(to));
        }
    }
    // best first: score, then matching peaks (missing values last)
    let score = ["Cosine", "Entropy", "Reverse Cosine"].into_iter().find(|c| known.contains(*c)).unwrap_or("Cosine");
    let key = |r: &Map<String, Value>, c: &str| r.get(c).and_then(sort_key);
    rows.sort_by(|a, b| {
        let desc = |x: Option<f64>, y: Option<f64>| match (x, y) {
            (Some(x), Some(y)) => y.total_cmp(&x),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => std::cmp::Ordering::Equal,
        };
        desc(key(a, score), key(b, score)).then(desc(key(a, "Matching Peaks"), key(b, "Matching Peaks")))
    });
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
            min_score: 0.7,
            matching_peaks: 5,
            modimass: None,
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
        let kept = filter_hits(rows, "CCMSLIB1", &params(false));
        assert_eq!(kept.len(), 1);
        assert_eq!(kept[0]["query_spectrum_id"], "CCMSLIB1");
        let keys: Vec<&String> = kept[0].as_object().unwrap().keys().collect();
        assert_eq!(keys.last().unwrap().as_str(), "query_spectrum_id");
    }

    #[test]
    fn analogue_hits_get_their_shift_and_kind() {
        let rows = vec![
            hit("mzspec:MSV1:a.mzML:scan:1", -18.0106, 0.9, 6, 1), // FASST's sign: an addition of water
            hit("mzspec:MSV1:a.mzML:scan:2", 0.3, 0.9, 6, 1),     // between tolerance and 0.5: dropped
            hit("mzspec:MSV1:a.mzML:scan:3", 0.01, 0.9, 6, 1),
            hit("mzspec:MSV1:a.mzML:scan:4", 2.5, 0.9, 6, 1),     // -2.5: rounds half to even
        ];
        let kept = filter_hits(rows, "q", &params(true));
        assert_eq!(kept.len(), 3);
        assert_eq!((kept[0]["Delta Mass"].as_f64(), kept[0]["Unit Delta Mass"].as_i64(), kept[0]["Modified"].as_str()), (Some(18.0106), Some(18), Some("addition")));
        assert_eq!((kept[1]["Delta Mass"].as_f64(), kept[1]["Modified"].as_str()), (Some(0.0), Some("no")));
        assert_eq!((kept[2]["Unit Delta Mass"].as_i64(), kept[2]["Modified"].as_str()), (Some(-2), Some("elimination")));
        let mut only_additions = params(true);
        only_additions.addition = true;
        let kept = filter_hits(vec![hit("mzspec:MSV1:a.mzML:scan:4", 2.5, 0.9, 6, 1)], "q", &only_additions);
        assert!(kept.is_empty());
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
