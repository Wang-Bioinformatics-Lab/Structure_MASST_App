//! Read-only access to the FASSTrecords database (`masst_records.sqlite`).
//!
//! The file is opened read-only and immutable: it is replaced by hand, never
//! written while the app runs. Connections are pooled and every query runs on
//! tokio's blocking threads, so a slow query never holds up other requests, and a
//! semaphore bounds how many queries run at once (`DB_CONNECTIONS`), which bounds
//! the memory and disk load however many people search at the same time. The
//! pages SQLite reads stay in the operating system's file cache, shared by all
//! connections.

use anyhow::{Context, Result};
use rusqlite::{Connection, OpenFlags};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use tokio::sync::Semaphore;

pub struct Db {
    path: PathBuf,
    idle: Mutex<Vec<Connection>>,
    permits: Semaphore,
}

/// Where the database is: `PATH_TO_SQLITE` when set, else `database/` of the
/// checkout (the folder docker mounts at /app/database), else docker's path.
/// config.py follows the same rule, so the Python worker opens the same file.
pub fn configured_path(root: &Path) -> PathBuf {
    resolve_path(std::env::var("PATH_TO_SQLITE").ok(), root)
}

fn resolve_path(var: Option<String>, root: &Path) -> PathBuf {
    if let Some(p) = var.filter(|s| !s.trim().is_empty()) {
        return PathBuf::from(p);
    }
    let local = root.join("database").join("masst_records.sqlite");
    if local.is_file() {
        return local;
    }
    PathBuf::from("/app/database/masst_records.sqlite")
}

fn max_connections() -> usize {
    std::env::var("DB_CONNECTIONS").ok().and_then(|v| v.parse().ok()).filter(|&n: &usize| n > 0).unwrap_or(8)
}

impl Db {
    /// Open the database if the file is there (None without it: the app then
    /// leaves these steps to the Python worker, which falls back to the remote API).
    pub fn open(path: &Path) -> Result<Option<Arc<Db>>> {
        if !path.is_file() {
            return Ok(None);
        }
        let db = Db { path: path.to_path_buf(), idle: Mutex::new(Vec::new()), permits: Semaphore::new(max_connections()) };
        let conn = db.connect()?;
        db.idle.lock().unwrap().push(conn);
        Ok(Some(Arc::new(db)))
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    fn connect(&self) -> Result<Connection> {
        let abs = std::fs::canonicalize(&self.path).unwrap_or_else(|_| self.path.clone());
        let uri = format!("file:{}?mode=ro&immutable=1", crate::links::py_quote_slash(&abs.to_string_lossy()));
        let conn = Connection::open_with_flags(
            &uri,
            OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_URI | OpenFlags::SQLITE_OPEN_NO_MUTEX,
        )
        .with_context(|| format!("cannot open {}", self.path.display()))?;
        conn.execute_batch("PRAGMA query_only = ON;")?;
        Ok(conn)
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
                None => db.connect()?,
            };
            let out = f(&conn);
            db.idle.lock().unwrap().push(conn);
            out
        })
        .await?
    }

    /// Column names of a table, in their order.
    pub fn columns_of(conn: &Connection, table: &str) -> Result<Vec<String>> {
        let mut st = conn.prepare("SELECT name FROM pragma_table_info(?1)")?;
        let cols = st.query_map([table], |r| r.get::<_, String>(0))?.collect::<rusqlite::Result<Vec<_>>>()?;
        Ok(cols)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn database_path_is_the_variable_then_the_checkout_then_docker() {
        let dir = std::env::temp_dir().join(format!("smdb_path_{}", std::process::id()));
        std::fs::create_dir_all(dir.join("database")).unwrap();
        let docker = PathBuf::from("/app/database/masst_records.sqlite");
        assert_eq!(resolve_path(Some("/x/records.sqlite".into()), &dir), PathBuf::from("/x/records.sqlite"));
        assert_eq!(resolve_path(None, &dir), docker, "no file in the checkout");
        std::fs::write(dir.join("database/masst_records.sqlite"), b"").unwrap();
        assert_eq!(resolve_path(None, &dir), dir.join("database/masst_records.sqlite"));
        assert_eq!(resolve_path(Some("  ".into()), &dir), dir.join("database/masst_records.sqlite"), "an empty variable is unset");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
