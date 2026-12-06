//! LifeMASST's map of plant distributions, one page per molecule
//! (`<molecule>_<level>_MASST_vs_WD_map_noIntroduced.html`): the WGSRPD level-3
//! regions where the plants grow in which MASST found the molecule, filled by
//! their number of taxa at a level, and those of the plants Wikidata reports it
//! from, outlined.
//!
//! The page LifeMASST's code/make_map_integration.py makes with folium (which
//! the command line still runs): the same regions, counts, species lists,
//! colours (branca's YlOrRd_09 scale) and legend, on the same Leaflet map.

use anyhow::{anyhow, bail, Context, Result};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::PathBuf;

use super::frame::{Cell, Frame};
use crate::pyfmt;

/// What the map is made from (the arguments of make_map_integration.py).
pub struct Inputs {
    /// merged_metadata.tsv of the run
    pub organisms: PathBuf,
    /// wcvp_distribution_with_ncbi_opentree.tsv: plant (NCBI_ID) -> region (area_code_l3)
    pub distribution: PathBuf,
    /// wgsrpd_level3_used.geojson: the regions
    pub regions: PathBuf,
    /// the level whose taxa are counted per region (NCBIOrder)
    pub level: String,
    /// leave out where a plant is introduced
    pub remove_introduced: bool,
    pub out_dir: PathBuf,
}

/// branca's `linear.YlOrRd_09`.
const YLORRD_09: [[u8; 3]; 9] = [[255, 255, 204], [255, 237, 160], [254, 217, 118], [254, 178, 76], [253, 141, 60], [252, 78, 42], [227, 26, 28], [189, 0, 38], [128, 0, 38]];

/// branca's LinearColormap `linear.YlOrRd_09.scale(0, vmax)`.
struct Scale {
    vmax: f64,
    index: Vec<f64>,
    colors: Vec<[f64; 4]>,
}

impl Scale {
    fn new(vmax: i64) -> Scale {
        let n = YLORRD_09.len();
        let index = (0..n).map(|i| 0.0 + vmax as f64 * (i as f64 * 1.0 / (n - 1) as f64 - 0.0) * 1.0 / (1.0 - 0.0)).collect();
        let colors = YLORRD_09.iter().map(|c| [c[0] as f64 / 255.0, c[1] as f64 / 255.0, c[2] as f64 / 255.0, 1.0]).collect();
        Scale { vmax: vmax as f64, index, colors }
    }

    /// `rgba_hex_str(x)`: "#rrggbbaa", linear between the two nearest colours.
    fn hex(&self, x: f64) -> String {
        let (first, last) = (self.index[0], self.index[self.index.len() - 1]);
        let rgba = if x <= first {
            self.colors[0]
        } else if x >= last {
            self.colors[self.colors.len() - 1]
        } else {
            let i = self.index.iter().filter(|&&u| u < x).count();
            let p = if self.index[i - 1] < self.index[i] { (x - self.index[i - 1]) * 1.0 / (self.index[i] - self.index[i - 1]) } else { 1.0 };
            let (a, b) = (self.colors[i - 1], self.colors[i]);
            [0, 1, 2, 3].map(|j| (1.0 - p) * a[j] + p * b[j])
        };
        let byte = |u: f64| (u * 255.9999) as u8;
        format!("#{:02x}{:02x}{:02x}{:02x}", byte(rgba[0]), byte(rgba[1]), byte(rgba[2]), byte(rgba[3]))
    }

    /// The legend: 500 steps from 0 to vmax, their colours, and the ticks.
    fn legend(&self, caption: &str) -> Value {
        let domain: Vec<Value> = (0..500).map(|k| pyfmt::json_f64((self.vmax as i64 * k) as f64 / 499.0)).collect();
        let range: Vec<Value> = (0..500).map(|k| json!(self.hex((self.vmax as i64 * k) as f64 / 499.0))).collect();
        json!({
            "domain": domain,
            "range": range,
            "x": [pyfmt::json_f64(0.0), pyfmt::json_f64(self.vmax)],
            "ticks": self.index.iter().map(|&t| pyfmt::json_f64(t)).collect::<Vec<_>>(),
            "caption": caption,
        })
    }
}

/// A JSON value with every object's keys sorted and every number of a geometry
/// a float, as folium writes the GeoJSON it is given.
fn sorted(v: &Value, floats: bool) -> Value {
    match v {
        Value::Object(o) => {
            let mut keys: Vec<&String> = o.keys().collect();
            keys.sort();
            Value::Object(keys.into_iter().map(|k| (k.clone(), sorted(&o[k], floats || k == "coordinates"))).collect())
        }
        Value::Array(a) => Value::Array(a.iter().map(|x| sorted(x, floats)).collect()),
        Value::Number(n) if floats => pyfmt::json_f64(n.as_f64().unwrap_or(f64::NAN)),
        other => other.clone(),
    }
}

/// Plants, per region, found with a molecule: (taxa at the level, species).
type ByRegion = BTreeMap<String, (HashSet<String>, HashSet<String>)>;

/// Make the maps; returns the pages written.
pub fn build(inp: &Inputs) -> Result<Vec<PathBuf>> {
    let org = Frame::read_tsv(&inp.organisms, None)?;
    let mut dist = Frame::read_tsv(&inp.distribution, Some(&["NCBI_ID", "area_code_l3", "introduced"]))?;
    if inp.remove_introduced {
        let c = dist.col("introduced").ok_or_else(|| anyhow!("Column 'introduced' not found in distribution table"))?;
        dist.rows.retain(|r| r[c].py_str() != "1");
    }
    let regions: Value = serde_json::from_str(&std::fs::read_to_string(&inp.regions).with_context(|| format!("cannot read {}", inp.regions.display()))?)
        .with_context(|| format!("{} is no GeoJSON", inp.regions.display()))?;
    let features = regions.get("features").and_then(Value::as_array).ok_or_else(|| anyhow!("{} has no features", inp.regions.display()))?;

    // the molecules: suffixes of both a masstCosine_ and a wd_ column
    let masst: BTreeSet<String> = org.columns.iter().filter(|c| c.starts_with("masstCosine_")).map(|c| c.replace("masstCosine_", "")).collect();
    let wd: HashSet<String> = org.columns.iter().filter(|c| c.starts_with("wd_")).map(|c| c.replace("wd_", "")).collect();
    let molecules: Vec<String> = masst.into_iter().filter(|m| wd.contains(m)).collect();
    if molecules.is_empty() {
        bail!("No matching masstCosine_<molecule> / wd_<molecule> column pairs found");
    }
    let need = |name: &str| org.col(name).ok_or_else(|| anyhow!("{} has no column {name}", inp.organisms.display()));
    let (id_col, species_col, level_col) = (need("NCBI_ID")?, need("NCBISpecies")?, need(&inp.level)?);

    // a plant's regions (the merge on NCBI_ID, missing ids matching each other as pandas matches them)
    let (di, da) = (dist.col("NCBI_ID").ok_or_else(|| anyhow!("the distribution table has no NCBI_ID"))?, dist.col("area_code_l3").ok_or_else(|| anyhow!("the distribution table has no area_code_l3"))?);
    let mut regions_of: HashMap<Option<String>, Vec<&str>> = HashMap::new();
    for r in &dist.rows {
        if let Cell::Str(area) = &r[da] {
            regions_of.entry(r[di].key()).or_default().push(area);
        }
    }

    // every region's outline (the map's background, and the shape of each
    // region a layer shows), written once
    let outlines = script_json(&Value::Array(
        features.iter().map(|f| json!({"g": sorted(f.get("geometry").unwrap_or(&Value::Null), false), "n": f.pointer("/properties/LEVEL3_NAM"), "c": f.pointer("/properties/LEVEL3_COD")})).collect(),
    ));
    let fields = json!(["LEVEL3_NAM", "LEVEL3_COD", "count", "species_list"]);
    let aliases = json!(["Region", "Code", format!("{} count", inp.level), "Species"]);
    let mut written = Vec::new();
    for molecule in &molecules {
        let (Some(mc), Some(wc)) = (org.col(&format!("masstCosine_{molecule}")), org.col(&format!("wd_{molecule}"))) else { continue };
        let mut layers: Vec<(&str, ByRegion)> = Vec::new();
        for (name, col) in [("MASST", mc), ("WD", wc)] {
            let mut by_region: ByRegion = BTreeMap::new();
            let mut any = false;
            for r in org.rows.iter().filter(|r| !r[col].is_na() && !r[col].py_str().is_empty()) {
                any = true;
                for area in regions_of.get(&r[id_col].key()).into_iter().flatten() {
                    let e = by_region.entry(area.to_string()).or_default();
                    if !r[level_col].is_na() {
                        e.0.insert(r[level_col].py_str());
                    }
                    if !r[species_col].is_na() {
                        e.1.insert(r[species_col].py_str());
                    }
                }
            }
            if any && !by_region.is_empty() {
                layers.push((name, by_region));
            }
        }
        let Some(vmax) = layers.iter().flat_map(|(_, b)| b.values().map(|(t, _)| t.len() as i64)).max() else { continue };
        let scale = Scale::new(vmax);

        let mut drawn = Vec::new();
        for (name, by_region) in &layers {
            let mut out_features = Vec::new();
            let mut styles = Map::new();
            for (r, f) in features.iter().enumerate() {
                let props = f.get("properties").and_then(Value::as_object).cloned().unwrap_or_default();
                let Some(code) = props.get("LEVEL3_COD").and_then(Value::as_str).map(str::to_string) else { continue };
                let Some((taxa, species)) = by_region.get(&code) else { continue };
                let id = out_features.len().to_string();
                let mut species: Vec<String> = species.iter().map(|s| pyfmt::escape(s)).collect();
                species.sort();
                let mut p = props;
                p.insert("area_code_l3".into(), json!(code));
                p.insert("count".into(), json!(taxa.len()));
                p.insert("species_list".into(), json!(species.join("<br>")));
                // the region's outline is in REGIONS once, for every layer
                out_features.push(json!({"id": id, "r": r, "properties": sorted(&Value::Object(p), false)}));
                let style = if *name == "MASST" {
                    json!({"color": "#333333", "fillColor": scale.hex(taxa.len() as f64), "fillOpacity": 0.7, "weight": 1})
                } else {
                    json!({"color": "#2166ac", "fillColor": "none", "fillOpacity": 0.0, "weight": 3})
                };
                styles.insert(id, style);
            }
            drawn.push(json!({"name": name, "features": out_features, "styles": styles}));
        }
        let mut values = HashMap::new();
        values.insert("TITLE", pyfmt::escape(&format!("{molecule}: plant distributions")));
        values.insert("REGIONS", outlines.clone());
        values.insert("FIELDS", script_json(&fields));
        values.insert("ALIASES", script_json(&aliases));
        values.insert("LEGEND", script_json(&scale.legend(&format!("Unique {} count", inp.level))));
        values.insert("LAYERS", script_json(&Value::Array(drawn)));
        let page = super::tree_viewer::fill(PAGE, &values)?;
        let mut name = format!("{molecule}_{}_MASST_vs_WD_map.html", inp.level);
        if inp.remove_introduced {
            name = name.replace(".html", "_noIntroduced.html");
        }
        let path = inp.out_dir.join(name);
        std::fs::write(&path, page).with_context(|| format!("cannot write {}", path.display()))?;
        written.push(path);
    }
    Ok(written)
}

/// JSON for a script block, with "<", ">" and "&" escaped as folium escapes them.
fn script_json(v: &Value) -> String {
    pyfmt::json_dumps(v, false, false).replace('<', "\\u003c").replace('>', "\\u003e").replace('&', "\\u0026")
}

/// The page: folium's map (the regions with their tooltips, branca's legend and
/// the layer switch) on a background of all the regions, drawn here: CARTO's
/// light tiles, which folium used, now show "API key required".
const PAGE: &str = r##"<!DOCTYPE html>
<html>
<head>
<meta http-equiv="content-type" content="text/html; charset=UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0, maximum-scale=1.0, user-scalable=no" />
<title>__TITLE__</title>
<script src="https://cdn.jsdelivr.net/npm/leaflet@1.9.4/dist/leaflet.js"></script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/d3/3.5.5/d3.min.js"></script>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/leaflet@1.9.4/dist/leaflet.css"/>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/bootstrap@5.2.2/dist/css/bootstrap.min.css"/>
<style>
#map { position: relative; width: 100.0vw; height: 100.0vh; left: 0.0%; top: 0.0%; background: #dfe7ec; }
.leaflet-container { font-size: 1rem; }
html, body { width: 100%; height: 100%; margin: 0; padding: 0; }
.foliumtooltip table { margin: auto; }
.foliumtooltip tr { text-align: left; }
.foliumtooltip th { padding: 2px; padding-right: 8px; }
</style>
</head>
<body>
<div class="folium-map" id="map"></div>
<script>
(function () {
  const REGIONS = __REGIONS__;
  const LAYERS = __LAYERS__;
  const FIELDS = __FIELDS__;
  const ALIASES = __ALIASES__;
  const LEGEND = __LEGEND__;

  const map = L.map("map", {center: [0.0, 0.0], crs: L.CRS.EPSG3857, zoom: 1, zoomControl: true, preferCanvas: false});
  map.attributionControl.addAttribution("Regions: WGSRPD level 3 (TDWG)");
  // the background: every region, light, not interactive
  L.geoJson({type: "FeatureCollection", features: REGIONS.map(r => ({type: "Feature", properties: {}, geometry: r.g}))},
    {style: {color: "#c4c4c4", weight: 0.6, fillColor: "#f8f8f6", fillOpacity: 1}, interactive: false}).addTo(map);

  const value = v => v === null || v === undefined ? "" : (typeof v === "object" ? JSON.stringify(v) : v);
  const overlays = {};
  for (const layer of LAYERS) {
    const geo = L.geoJson(null, {style: f => layer.styles[f.id]});
    geo.addData({type: "FeatureCollection", features: layer.features.map(f => ({type: "Feature", id: f.id, properties: f.properties, geometry: REGIONS[f.r].g}))});
    geo.bindTooltip(function (l) {
      const div = L.DomUtil.create("div");
      div.innerHTML = "<table>" + FIELDS.map((f, i) =>
        `<tr><th>${ALIASES[i]}</th><td>${value(l.feature.properties[f])}</td></tr>`).join("") + "</table>";
      return div;
    }, {sticky: true, className: "foliumtooltip"});
    geo.addTo(map);
    overlays[layer.name] = geo;
  }

  // the legend (branca's colour scale)
  const color = d3.scale.threshold().domain(LEGEND.domain).range(LEGEND.range);
  const x = d3.scale.linear().domain(LEGEND.x).range([0, 450 - 50]);
  const legend = L.control({position: "topright"});
  legend.onAdd = function () { return L.DomUtil.create("div", "legend"); };
  legend.addTo(map);
  const axis = d3.svg.axis().scale(x).orient("top").tickSize(1).tickValues(LEGEND.ticks);
  const svg = d3.select(".legend.leaflet-control").append("svg").attr("id", "legend").attr("width", 450).attr("height", 40);
  const g = svg.append("g").attr("class", "key").attr("fill", "black").attr("transform", "translate(25,16)");
  g.selectAll("rect")
    .data(color.range().map(function (d, i) {
      return {
        x0: i ? x(color.domain()[i - 1]) : x.range()[0],
        x1: i < color.domain().length ? x(color.domain()[i]) : x.range()[1],
        z: d,
      };
    }))
    .enter().append("rect")
    .attr("height", 40 - 30)
    .attr("x", d => d.x0)
    .attr("width", d => d.x1 - d.x0)
    .style("fill", d => d.z);
  g.call(axis).append("text").attr("class", "caption").attr("y", 21).attr("fill", "black").text(LEGEND.caption);

  L.control.layers(null, overlays, {position: "topright", collapsed: false, autoZIndex: true}).addTo(map);
})();
</script>
</body>
</html>
"##;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colours_as_branca_gives_them() {
        // branca: linear.YlOrRd_09.scale(0, 37)(x) for these counts
        let s = Scale::new(37);
        assert_eq!(s.hex(0.0), "#ffffccff");
        assert_eq!(s.hex(37.0), "#800026ff");
        assert_eq!(s.index[1], 4.625);
        let one = Scale::new(1);
        assert_eq!(one.hex(1.0), "#800026ff");
        assert_eq!(one.hex((1 * 3) as f64 / 499.0), "#ffffcaff");
    }

    /// The maps of one run, from the environment (TV_ORGANISMS, TV_OUT_DIR), to
    /// compare with make_map_integration.py's.
    #[test]
    #[ignore]
    fn maps_from_env() {
        let data = PathBuf::from("external/LifeMASST/data/organism_metadata");
        let inp = Inputs {
            organisms: std::env::var("TV_ORGANISMS").expect("TV_ORGANISMS").into(),
            distribution: data.join("wcvp_distribution_with_ncbi_opentree.tsv"),
            regions: data.join("wgsrpd_level3_used.geojson"),
            level: "NCBIOrder".into(),
            remove_introduced: true,
            out_dir: std::env::var("TV_OUT_DIR").expect("TV_OUT_DIR").into(),
        };
        let t = std::time::Instant::now();
        let pages = build(&inp).unwrap();
        eprintln!("{} maps in {:?}", pages.len(), t.elapsed());
    }

    #[test]
    fn geojson_sorted_with_float_coordinates() {
        let v = json!({"type": "Polygon", "coordinates": [[[1, 2.5], [3, 4]]]});
        assert_eq!(pyfmt::json_dumps(&sorted(&v, false), false, false), r#"{"coordinates": [[[1.0, 2.5], [3.0, 4.0]]], "type": "Polygon"}"#);
    }
}
