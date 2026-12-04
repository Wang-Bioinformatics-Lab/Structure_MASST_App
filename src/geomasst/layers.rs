//! GeoMASST's map layers, served in pieces instead of written into every map.
//!
//! A map page used to carry its base map, land cover and river basins: 5.4 of
//! its 6.6 MB, read in full by the browser on every map, switched on or not.
//! Here the layers are cut once per server: small ones whole, big ones (base
//! map, detailed land, ocean depth, state borders) into a coarse world view and
//! groups of 4 x 4 grid cells (45 x 45 degrees), so a map asks only for the part
//! of the world it shows, and only for the layers switched on. The map's page is
//! sandboxed, so the page around it (static/pages.js) fetches each piece once
//! per visit and hands it over. URLs carry a version that changes with the
//! pieces, so the browser can keep them.

use anyhow::{Context, Result};
use axum::body::Bytes;
use serde_json::{json, Map, Value};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::path::Path;

/// Grid cells per side of a group (a cell is 11.25 degrees).
pub const GROUP: usize = 4;

/// (name, file in GeoMASST's assets, served in groups of cells)
const FILES: [(&str, &str, bool); 9] = [
    ("basemap", "world_basemap_lod.json", true),
    ("land10", "world_land10_lod.json", true),
    ("depth", "world_depth_lod.json", true),
    ("admin1", "world_admin1_lod.json", true),
    ("ice", "world_ice_lod.json", false),
    ("reefs", "world_reefs_lod.json", false),
    ("names", "world_names_equirect.json", false),
    ("landcover", "world_landcover_equirect.json", false),
    ("basins", "world_basins_equirect.json", false),
];

/// The layers a map offers in its "Layers" menu, when their file is there.
const EXTRA: [&str; 5] = ["depth", "ice", "reefs", "admin1", "names"];

pub struct Layers {
    /// changes with any piece: part of the URLs, so a browser may keep them
    pub version: String,
    /// of the layers a map can switch on, those present
    pub extra: Vec<String>,
    /// detailed land for zoomed-in maps is present
    pub land10: bool,
    pieces: HashMap<String, Bytes>,
    /// tiled layer -> its grid of groups
    groups: HashMap<String, (usize, usize)>,
}

impl Layers {
    /// The layers in GeoMASST's assets folder (a missing file is a layer not offered).
    pub fn load(dir: &Path) -> Result<Layers> {
        let mut pieces = HashMap::new();
        let mut groups = HashMap::new();
        for (name, file, tiled) in FILES {
            let path = dir.join(file);
            let Ok(raw) = std::fs::read(&path) else { continue };
            if !tiled {
                pieces.insert(name.to_string(), Bytes::from(raw));
                continue;
            }
            let v: Value = serde_json::from_slice(&raw).with_context(|| format!("{} is not readable JSON", path.display()))?;
            let grid = v.get("grid").cloned().unwrap_or(json!([32, 16]));
            let (gx, gy) = (grid[0].as_u64().unwrap_or(32) as usize, grid[1].as_u64().unwrap_or(16) as usize);
            let coarse = v.get("coarse").cloned().unwrap_or(json!({}));
            pieces.insert(format!("{name}/coarse"), Bytes::from(serde_json::to_vec(&json!({"grid": grid, "coarse": coarse}))?));
            let mut by_group: HashMap<(usize, usize), Map<String, Value>> = HashMap::new();
            if let Some(Value::Object(cells)) = v.get("cells") {
                for (k, cell) in cells {
                    let Some((i, j)) = k.split_once('_').and_then(|(a, b)| Some((a.parse::<usize>().ok()?, b.parse::<usize>().ok()?))) else {
                        continue;
                    };
                    by_group.entry((i / GROUP, j / GROUP)).or_default().insert(k.clone(), cell.clone());
                }
            }
            for ((gi, gj), cells) in by_group {
                pieces.insert(format!("{name}/g/{gi}_{gj}"), Bytes::from(serde_json::to_vec(&json!({"cells": cells}))?));
            }
            groups.insert(name.to_string(), (gx.div_ceil(GROUP), gy.div_ceil(GROUP)));
        }
        let mut keys: Vec<&String> = pieces.keys().collect();
        keys.sort();
        let mut h = std::collections::hash_map::DefaultHasher::new();
        for k in keys {
            k.hash(&mut h);
            pieces[k].hash(&mut h);
        }
        let version = format!("{:012x}", h.finish() & 0xffff_ffff_ffff);
        let extra = EXTRA.iter().filter(|n| pieces.contains_key(**n) || groups.contains_key(**n)).map(|n| n.to_string()).collect();
        let land10 = groups.contains_key("land10");
        Ok(Layers { version, extra, land10, pieces, groups })
    }

    /// A piece by its path (`names`, `depth/coarse`, `depth/g/3_1`). A group of a
    /// tiled layer with nothing in it is an empty piece, not a missing one.
    pub fn get(&self, path: &str) -> Option<Bytes> {
        if let Some(b) = self.pieces.get(path) {
            return Some(b.clone());
        }
        let (name, rest) = path.split_once("/g/")?;
        let &(gx, gy) = self.groups.get(name)?;
        let (a, b) = rest.split_once('_')?;
        let (gi, gj) = (a.parse::<usize>().ok()?, b.parse::<usize>().ok()?);
        (gi < gx && gj < gy).then(|| Bytes::from_static(b"{\"cells\":{}}"))
    }

    /// Where a map asks for the pieces.
    pub fn url(&self) -> String {
        format!("/geomasst/layer/{}/", self.version)
    }

    /// What a map is told about them (its `CFG.layers`).
    pub fn config(&self) -> Value {
        json!({"url": self.url(), "group": GROUP, "extra": self.extra, "land10": self.land10, "wc": super::worldcover::config()})
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layers_are_cut_into_a_world_view_and_groups_of_cells() {
        let dir = std::env::temp_dir().join(format!("gm_layers_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let lod = json!({"grid": [32, 16], "coarse": {"z200": "M0,0L1,1Z"},
                         "cells": {"0_0": {"z200": "M1,1L2,2Z"}, "5_1": {"z200": "M3,3L4,4Z"}, "31_15": {"z5000": "M9,9L8,8Z"}}});
        std::fs::write(dir.join("world_depth_lod.json"), lod.to_string()).unwrap();
        std::fs::write(dir.join("world_names_equirect.json"), b"[[1,2,\"Sahara\",\"land\",3]]").unwrap();
        let l = Layers::load(&dir).unwrap();
        assert_eq!(l.extra, vec!["depth".to_string(), "names".to_string()]);
        assert!(!l.land10);
        let world: Value = serde_json::from_slice(&l.get("depth/coarse").unwrap()).unwrap();
        assert_eq!(world, json!({"grid": [32, 16], "coarse": {"z200": "M0,0L1,1Z"}}));
        let g: Value = serde_json::from_slice(&l.get("depth/g/1_0").unwrap()).unwrap();
        assert_eq!(g, json!({"cells": {"5_1": {"z200": "M3,3L4,4Z"}}}), "cell 5_1 is in group 1_0");
        assert_eq!(&l.get("depth/g/7_3").unwrap()[..], br#"{"cells":{"31_15":{"z5000":"M9,9L8,8Z"}}}"#);
        assert_eq!(&l.get("depth/g/2_2").unwrap()[..], b"{\"cells\":{}}", "an empty group is an empty piece");
        assert!(l.get("depth/g/8_0").is_none(), "outside the grid");
        assert!(l.get("basemap/coarse").is_none() && l.get("../x").is_none());
        assert_eq!(&l.get("names").unwrap()[..], b"[[1,2,\"Sahara\",\"land\",3]]");
        assert!(l.url().starts_with("/geomasst/layer/") && l.url().len() == "/geomasst/layer/".len() + 13);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
