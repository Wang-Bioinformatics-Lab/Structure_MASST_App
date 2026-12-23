//! JSON files of a session folder, kept zstd-compressed.
//!
//! The session state and the matches LifeMASST and GeoMASST keep are tables with
//! long, repetitive text (USIs, links, ReDU metadata): as plain JSON one search of
//! a few molecules took about 50 MB per file, compressed about 1 MB. Files are
//! written to a temporary name and renamed, so a reader never sees half a file.

use anyhow::Result;
use serde::de::DeserializeOwned;
use serde::Serialize;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// `<path>.zst`: where the compressed copy of a JSON file lives.
pub fn zst_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".zst");
    PathBuf::from(s)
}

/// Write `value` as zstd-compressed JSON to `path` (the name as given).
pub fn write_zst<T: Serialize + ?Sized>(path: &Path, value: &T) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    {
        let file = std::fs::File::create(&tmp)?;
        let mut w = BufWriter::with_capacity(1 << 20, zstd::Encoder::new(file, 3)?.auto_finish());
        serde_json::to_writer(&mut w, value)?;
        w.flush()?;
    }
    std::fs::rename(&tmp, path)?;
    Ok(())
}

/// Read zstd-compressed JSON from `path`.
pub fn read_zst<T: DeserializeOwned>(path: &Path) -> Option<T> {
    let bytes = zstd::decode_all(std::fs::File::open(path).ok()?).ok()?;
    serde_json::from_slice(&bytes).ok()
}

/// A JSON file that is now kept compressed: the compressed copy (`<path>.zst`),
/// or the plain file an earlier version of the server wrote.
pub fn read_json<T: DeserializeOwned>(path: &Path) -> Option<T> {
    let z = zst_path(path);
    if z.exists() {
        return read_zst(&z);
    }
    serde_json::from_slice(&std::fs::read(path).ok()?).ok()
}

/// Write a JSON file compressed (`<path>.zst`) and drop the plain file an
/// earlier version wrote, so the two cannot disagree.
pub fn write_json<T: Serialize + ?Sized>(path: &Path, value: &T) -> Result<()> {
    write_zst(&zst_path(path), value)?;
    if path.exists() {
        let _ = std::fs::remove_file(path);
    }
    Ok(())
}

/// Remove what write_json (or an older plain write) left at `path`.
pub fn remove_json(path: &Path) {
    for p in [zst_path(path), path.to_path_buf()] {
        if p.exists() {
            let _ = std::fs::remove_file(&p);
        }
    }
}

/// A small plain JSON file (written whole, then renamed).
pub fn write_plain<T: Serialize + ?Sized>(path: &Path, value: &T) -> Result<()> {
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    std::fs::write(&tmp, serde_json::to_vec(value)?)?;
    std::fs::rename(&tmp, path)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compressed_files_replace_plain_ones_and_old_plain_files_still_read() {
        let dir = std::env::temp_dir().join(format!("sm_store_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("state.json");
        // a session folder from before: plain JSON
        std::fs::write(&p, br#"{"a": [1, 2, 3]}"#).unwrap();
        let v: serde_json::Value = read_json(&p).unwrap();
        assert_eq!(v["a"][2], 3);
        // written again: compressed, and the plain file is gone
        write_json(&p, &serde_json::json!({"a": "x".repeat(10_000)})).unwrap();
        assert!(!p.exists());
        let z = zst_path(&p);
        assert_eq!(z.file_name().unwrap(), "state.json.zst");
        assert!(std::fs::metadata(&z).unwrap().len() < 200, "long repeated text compresses");
        let v: serde_json::Value = read_json(&p).unwrap();
        assert_eq!(v["a"].as_str().unwrap().len(), 10_000);
        assert!(read_json::<serde_json::Value>(&dir.join("missing.json")).is_none());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
