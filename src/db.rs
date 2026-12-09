//! Read-only access to the FASSTrecords database (`masst_records.duckdb`,
//! release 1.1 or later).
//!
//! The file is opened once, read-only, when the server starts: one DuckDB
//! instance, whose connections share its catalog and buffer pool. The pool's
//! connections are clones of the first, every query runs on tokio's blocking
//! threads, so a slow query never holds up other requests, and a semaphore bounds
//! how many queries run at once (`DB_CONNECTIONS`). DuckDB itself is bounded by
//! `DB_MEMORY_LIMIT` (buffer pool) and `DB_THREADS` (threads all queries share).
//!
//! The release is patched in place (point versions, `version_table`); the
//! server's copies of the ReDU table and the library index are named after the
//! file's size and modification time, so a restart after a patch rebuilds them.

use anyhow::{bail, Context, Result};
use duckdb::{AccessMode, Config, Connection};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use tokio::sync::Semaphore;

/// The file name the app looks for in `database/` (docker: `/app/database/`).
pub const FILE_NAME: &str = "masst_records.duckdb";

/// Tables the app reads; a file without them is not a FASSTrecords 1.1 release.
const REQUIRED: [&str; 6] = ["library_table", "hits_by_spectrum", "redu_table", "redu_unlinked", "mri_table", "version_table"];

pub struct Db {
    path: PathBuf,
    /// the first connection: the pool's connections are cloned from it
    root: Mutex<Connection>,
    idle: Mutex<Vec<Connection>>,
    permits: Semaphore,
    /// `version_table` (version, date, redu_last_modified, …)
    release: HashMap<String, String>,
}

/// Where the database is: `FASSTRECORDS_DB` when set, else `database/` of the
/// checkout (the folder docker mounts at /app/database), else docker's path.
/// config.py follows the same rule, so the Python worker opens the same file.
pub fn configured_path(root: &Path) -> PathBuf {
    resolve_path(std::env::var("FASSTRECORDS_DB").ok(), root)
}

fn resolve_path(var: Option<String>, root: &Path) -> PathBuf {
    if let Some(p) = var.filter(|s| !s.trim().is_empty()) {
        return PathBuf::from(p.trim());
    }
    let local = root.join("database").join(FILE_NAME);
    if local.is_file() {
        return local;
    }
    PathBuf::from("/app/database").join(FILE_NAME)
}

fn env_number(name: &str) -> Option<usize> {
    std::env::var(name).ok().and_then(|v| v.trim().parse().ok()).filter(|&n: &usize| n > 0)
}

fn max_connections() -> usize {
    env_number("DB_CONNECTIONS").unwrap_or(8)
}

/// DuckDB's threads, shared by all queries: `DB_THREADS`, else the cores, at most 8.
fn threads() -> usize {
    env_number("DB_THREADS").unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4).min(8))
}

/// DuckDB's buffer pool: `DB_MEMORY_LIMIT` (e.g. "4GB"), else 4 GB. Without a
/// limit DuckDB takes up to 80% of the memory it sees, which the container shares
/// with the compute workers.
fn memory_limit() -> String {
    std::env::var("DB_MEMORY_LIMIT").ok().map(|v| v.trim().to_string()).filter(|v| !v.is_empty()).unwrap_or_else(|| "4GB".into())
}

/// Open the release read-only, with the server's limits. `temp` is where DuckDB
/// may spill (the database's own folder is read-only in docker).
pub fn open_connection(path: &Path, temp: Option<&Path>) -> Result<Connection> {
    let mut config = Config::default()
        .access_mode(AccessMode::ReadOnly)?
        .threads(threads() as i64)?
        .max_memory(&memory_limit())?
        .enable_autoload_extension(false)?
        .with("autoinstall_known_extensions", "false")?;
    // before external access is turned off: DuckDB refuses the setting after it
    if let Some(t) = temp {
        config = config.with("temp_directory", t.to_string_lossy())?;
    }
    let config = config.enable_external_access(false)?;
    Connection::open_with_flags(path, config).with_context(|| format!("cannot open the FASSTrecords database {}", path.display()))
}

/// An in-memory database with the server's limits, for work on files the server
/// itself wrote (the parts of FASST2's MassQL exports): unlike the release's
/// connections it reads files. `temp` is where it may spill.
pub fn scratch_connection(temp: &Path) -> Result<Connection> {
    let config = Config::default()
        .threads(threads() as i64)?
        .max_memory(&memory_limit())?
        .enable_autoload_extension(false)?
        .with("autoinstall_known_extensions", "false")?
        .with("temp_directory", temp.to_string_lossy())?;
    Connection::open_in_memory_with_flags(config).context("cannot open a scratch database")
}

impl Db {
    /// Open the database. The app does not run without it: every search reads it.
    pub fn open(path: &Path, temp: &Path) -> Result<Arc<Db>> {
        if !path.is_file() {
            bail!(
                "no FASSTrecords database at {}: set FASSTRECORDS_DB to the release file ({FILE_NAME}, release 1.1 or later), \
                 or put it in database/ of the checkout (docker mounts that folder at /app/database)",
                path.display()
            );
        }
        let _ = std::fs::create_dir_all(temp);
        let temp = temp.is_dir().then_some(temp);
        let conn = open_connection(path, temp)?;
        let tables = table_names(&conn)?;
        let missing: Vec<&str> = REQUIRED.iter().copied().filter(|t| !tables.iter().any(|x| x == t)).collect();
        if !missing.is_empty() {
            bail!("{} is not a FASSTrecords release 1.1 or later: it has no {}", path.display(), missing.join(", "));
        }
        let release = key_values(&conn, "SELECT type, value FROM version_table")?;
        let idle = Mutex::new(vec![conn.try_clone()?]);
        Ok(Arc::new(Db { path: path.to_path_buf(), root: Mutex::new(conn), idle, permits: Semaphore::new(max_connections()), release }))
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// A value of `version_table` (`version`, `date`, `redu_last_modified`, …).
    pub fn release(&self, key: &str) -> Option<&str> {
        self.release.get(key).map(String::as_str)
    }

    /// Run `f` with a pooled connection on a blocking thread.
    pub async fn run<R, F>(self: &Arc<Self>, f: F) -> Result<R>
    where
        R: Send + 'static,
        F: FnOnce(&Connection) -> Result<R> + Send + 'static,
    {
        let _permit = self.permits.acquire().await?;
        let db = self.clone();
        tokio::task::spawn_blocking(move || {
            let pooled = db.idle.lock().unwrap().pop();
            let conn = match pooled {
                Some(c) => c,
                None => db.root.lock().unwrap().try_clone()?,
            };
            let out = f(&conn);
            db.idle.lock().unwrap().push(conn);
            out
        })
        .await?
    }

    /// Column names of a table, in their order.
    pub fn columns_of(conn: &Connection, table: &str) -> Result<Vec<String>> {
        let mut st = conn.prepare(
            "SELECT column_name FROM information_schema.columns WHERE table_schema = 'main' AND table_name = ?1 ORDER BY ordinal_position",
        )?;
        let cols = st.query_map([table], |r| r.get::<_, String>(0))?.collect::<duckdb::Result<Vec<_>>>()?;
        Ok(cols)
    }
}

fn table_names(conn: &Connection) -> Result<Vec<String>> {
    let mut st = conn.prepare("SELECT table_name FROM information_schema.tables WHERE table_schema = 'main'")?;
    let names = st.query_map([], |r| r.get::<_, String>(0))?.collect::<duckdb::Result<Vec<_>>>()?;
    Ok(names)
}

/// A two-column key/value table (version_table, initiate_state) as a map.
pub fn key_values(conn: &Connection, sql: &str) -> Result<HashMap<String, String>> {
    let mut st = conn.prepare(sql)?;
    let rows = st.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, Option<String>>(1)?)))?;
    let mut out = HashMap::new();
    for row in rows {
        let (k, v) = row?;
        out.insert(k, v.unwrap_or_default());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn database_path_is_the_variable_then_the_checkout_then_docker() {
        let dir = std::env::temp_dir().join(format!("smdb_path_{}", std::process::id()));
        std::fs::create_dir_all(dir.join("database")).unwrap();
        let docker = PathBuf::from("/app/database/masst_records.duckdb");
        assert_eq!(resolve_path(Some("/x/records.duckdb".into()), &dir), PathBuf::from("/x/records.duckdb"));
        assert_eq!(resolve_path(None, &dir), docker, "no file in the checkout");
        std::fs::write(dir.join("database/masst_records.duckdb"), b"").unwrap();
        assert_eq!(resolve_path(None, &dir), dir.join("database/masst_records.duckdb"));
        assert_eq!(resolve_path(Some("  ".into()), &dir), dir.join("database/masst_records.duckdb"), "an empty variable is unset");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_file_that_is_no_release_is_refused() {
        let dir = std::env::temp_dir().join(format!("smdb_open_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("other.duckdb");
        {
            let c = Connection::open(&file).unwrap();
            c.execute_batch("CREATE TABLE library_table (x INTEGER); CREATE TABLE version_table (type VARCHAR, value VARCHAR);").unwrap();
        }
        let err = Db::open(&file, &dir.join("tmp")).err().expect("refused").to_string();
        assert!(err.contains("hits_by_spectrum") && err.contains("redu_unlinked"), "{err}");
        assert!(Db::open(&dir.join("missing.duckdb"), &dir).err().unwrap().to_string().contains("FASSTRECORDS_DB"));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_release_is_opened_read_only_with_its_version() {
        let dir = std::env::temp_dir().join(format!("smdb_release_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join(FILE_NAME);
        {
            let c = Connection::open(&file).unwrap();
            for t in REQUIRED.iter().filter(|t| **t != "version_table") {
                c.execute_batch(&format!("CREATE TABLE {t} (x INTEGER);")).unwrap();
            }
            c.execute_batch(
                "CREATE TABLE version_table (type VARCHAR, value VARCHAR);
                 INSERT INTO version_table VALUES ('version', '1.1.2'), ('date', '2026-12-07'),
                   ('redu_last_modified', 'Mon, 07 Dec 2026 02:28:17 GMT');",
            )
            .unwrap();
        }
        let db = Db::open(&file, &dir.join("tmp")).unwrap();
        assert_eq!(db.release("version"), Some("1.1.2"));
        assert_eq!(db.release("redu_last_modified"), Some("Mon, 07 Dec 2026 02:28:17 GMT"));
        assert_eq!(db.release("missing"), None);
        let conn = db.root.lock().unwrap().try_clone().unwrap();
        assert!(conn.execute_batch("CREATE TABLE y (x INTEGER);").is_err(), "read-only");
        drop(conn);
        drop(db);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
