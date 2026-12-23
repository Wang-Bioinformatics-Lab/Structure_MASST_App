//! Per-session state (the Rust counterpart of `st.session_state`).
//!
//! A session id is 32 hex characters (12 for sessions from the Streamlit app),
//! and every session has its folder `sessionoutput/<sid>/`. The state is kept in
//! memory and written to `sessionoutput/<sid>/state.json.zst` (compressed JSON;
//! older folders have a plain `state.json`, still read) after each change, so it
//! survives server restarts and idle eviction, and a link (?session=<sid>) can
//! reopen it for as long as the folder is kept.

use anyhow::Result;
use indexmap::IndexMap;
use rand::RngCore;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};
use tokio::sync::Mutex;

use crate::table::Table;

/// Library entries of one structure query: molecule overview + spectra per 2D InChIKey.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Group {
    pub overview: Table,
    pub spectra: IndexMap<String, Table>,
    /// Spectra of synthesis libraries set aside, per 2D InChIKey: neither shown
    /// with `spectra` nor searched ("Exclude synthesis libraries", ticked for the
    /// molecule; `workflows::synthesis_action`)
    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    pub synthesis: IndexMap<String, Table>,
    /// The filters of the query's library Sankey (its bars clicked on the page;
    /// `workflows::library_filters`), naming the diagram's columns and boxes
    /// (`plots::library_labels`)
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub filters: Vec<crate::paging::RowFilter>,
    /// Spectra those filters leave out, per 2D InChIKey: neither shown with
    /// `spectra` nor searched, until the filters let them back in
    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    pub filtered: IndexMap<String, Aside>,
}

/// A molecule's spectra its query's library Sankey filters leave out, and where
/// they were among its spectra (`at`, ascending: places in all of them as they
/// were then), to come back there.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Aside {
    pub at: Vec<usize>,
    pub spectra: Table,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SessionData {
    /// smiles, name, type, searchtype (the former `query_table`)
    pub query_table: Option<Table>,
    /// query name -> library entries (the former `grouped_results` + `molecule_overview`)
    pub groups: IndexMap<String, Group>,
    /// query name -> ReDU-annotated raw data matches (the former `raw_results[name]["redu"]`);
    /// changed through `raw_results_mut`, which keeps `all_results` in step
    pub raw_results: Option<IndexMap<String, Table>>,
    /// Mode used for the last raw data search ("FASSTrecords" | "FASST")
    pub raw_mode: Option<String>,
    /// query behind each result name (the former `query_by_name`)
    #[serde(default)]
    pub query_by_name: IndexMap<String, String>,
    /// peaks of uploaded MGF spectra by spectrum id (the former `mgf_spectra_store`)
    #[serde(default)]
    pub mgf_store: IndexMap<String, MgfSpectrum>,
    /// the raw data matches of every result set in one table, made when first
    /// asked for (`all_results`) and not saved
    #[serde(skip)]
    pub(crate) all_results: std::sync::OnceLock<Table>,
}

impl SessionData {
    /// The raw data matches of every result set in one table, for the results'
    /// first tab when there are several: a row per sample and result set, which
    /// `query_name` names (first). Made once, after each change of the results.
    pub fn all_results(&self) -> Option<&Table> {
        let r = self.raw_results.as_ref().filter(|r| r.len() > 1)?;
        Some(self.all_results.get_or_init(|| crate::workflows::all_results(r)))
    }

    /// The raw data matches, to change (the table of all of them is made again).
    pub fn raw_results_mut(&mut self) -> &mut Option<IndexMap<String, Table>> {
        self.all_results = std::sync::OnceLock::new();
        &mut self.raw_results
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct MgfSpectrum {
    pub precursor_mz: serde_json::Value,
    pub peaks: serde_json::Value,
}

pub struct Session {
    pub sid: String,
    pub dir: PathBuf,
    pub data: SessionData,
    last_access: Instant,
}

/// The session state's file (kept compressed: `state.json.zst`, see src/store.rs).
pub const STATE: &str = "state.json";

impl Session {
    pub fn save(&self) -> Result<()> {
        std::fs::create_dir_all(&self.dir)?;
        crate::store::write_json(&self.dir.join(STATE), &self.data)
    }
}

pub type SessionRef = Arc<Mutex<Session>>;

pub struct SessionStore {
    root: PathBuf,
    sessions: std::sync::Mutex<HashMap<String, SessionRef>>,
}

/// 32 hex characters (128 bits, unguessable); 12-character ids from the
/// Streamlit era are still accepted for existing session folders.
pub fn valid_sid(sid: &str) -> bool {
    (sid.len() == 32 || sid.len() == 12) && sid.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

pub fn new_sid() -> String {
    let mut bytes = [0u8; 16];
    rand::thread_rng().fill_bytes(&mut bytes);
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

impl SessionStore {
    pub fn new(root: PathBuf) -> Self {
        SessionStore { root, sessions: std::sync::Mutex::new(HashMap::new()) }
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    pub fn create(&self) -> Result<String> {
        let sid = new_sid();
        std::fs::create_dir_all(self.root.join(&sid))?;
        Ok(sid)
    }

    /// Whether a session can be reopened from a link: its folder is still there
    /// (old sessions are removed on the server by deleting their folders).
    pub fn exists(&self, sid: &str) -> bool {
        valid_sid(sid) && self.root.join(sid).is_dir()
    }

    /// Get (or lazily load/create) a session. Returns None for malformed ids.
    pub fn get(&self, sid: &str) -> Option<SessionRef> {
        if !valid_sid(sid) {
            return None;
        }
        let mut map = self.sessions.lock().unwrap();
        if let Some(s) = map.get(sid) {
            if let Ok(mut g) = s.try_lock() {
                g.last_access = Instant::now();
            }
            return Some(s.clone());
        }
        let dir = self.root.join(sid);
        let data = crate::store::read_json::<SessionData>(&dir.join(STATE)).unwrap_or_default();
        let _ = std::fs::create_dir_all(&dir);
        let s = Arc::new(Mutex::new(Session { sid: sid.to_string(), dir, data, last_access: Instant::now() }));
        map.insert(sid.to_string(), s.clone());
        Some(s)
    }

    /// Drop sessions from memory that were idle for longer than `max_idle` (state
    /// stays on disk; tables written for download do not). A session a running job still holds stays, so that the
    /// job's results land in the same session object a later request sees.
    pub fn evict_idle(&self, max_idle: Duration) {
        let mut map = self.sessions.lock().unwrap();
        map.retain(|_, s| {
            if Arc::strong_count(s) > 1 {
                return true;
            }
            match s.try_lock() {
                Ok(g) => {
                    let keep = g.last_access.elapsed() < max_idle;
                    if !keep {
                        // tables written for download stay only while the session is in use
                        crate::paging::clear_downloads(&g.dir);
                    }
                    keep
                }
                Err(_) => true,
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_existing_well_formed_sessions_can_be_reopened() {
        let root = std::env::temp_dir().join(format!("sm_sessions_{}", new_sid()));
        let store = SessionStore::new(root.clone());
        let sid = store.create().unwrap();
        assert!(store.exists(&sid));
        assert!(!store.exists(&new_sid()), "an id the server never issued");
        std::fs::remove_dir_all(root.join(&sid)).unwrap();
        assert!(!store.exists(&sid), "a session whose folder was deleted");
        assert!(!store.exists("../../etc"));
        assert!(!store.exists(""));
        let _ = std::fs::remove_dir_all(&root);
    }
}
