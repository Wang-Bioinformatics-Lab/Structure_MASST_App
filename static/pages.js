// DomainMASST, LifeMASST and GeoMASST pages.
"use strict";

const { api, runJob, h, msg, spinner, jobProgress, jobOutcome, makeTable, fileUrl } = SMA;
const { StructureInput, LibraryOptions, RawOptions, logProgress, showLog, prepPanel } = SearchUI;

// Reports are built from user input: run them without access to this app (the
// server also serves them with a sandbox CSP). Full screen is a separate
// permission (allowfullscreen), not a sandbox flag; the GeoMASST map uses it.
const SANDBOX = "allow-scripts allow-popups allow-popups-to-escape-sandbox allow-downloads";


// "Add to existing" next to a Run button, as next to "Get Available Spectra":
// shown once the page has molecules (current), and ticked or not as it was.
function appendToggle() {
  const box = h("span");
  let on = false;
  const show = (current) => {
    box.replaceChildren();
    if (!current || !current.length) return;
    const names = current.length > 4 ? current.slice(0, 4).join(", ") + ", …" : current.join(", ");
    box.append(h("label", { class: "check", title: `Molecules searched here are added to the ones shown now (${names}), rather than replacing them.` },
      h("input", { type: "checkbox", checked: on, onchange: (e) => { on = e.target.checked; } }), "Add to existing"));
  };
  return { box, show, checked: () => on && box.childNodes.length > 0 };
}

function header(main, title, text) {
  main.append(h("h1", {}, title));
  if (text) main.append(h("p", {}, text));
}

// GeoMASST maps ask this page for their layers (src/geomasst/layers.rs): fetched
// here once per visit, whichever map asks. A map's page is sandboxed, so the
// browser would not keep what it fetched itself from one map to the next.
const LAYER_URL = /^\/geomasst\/layer\/[0-9a-f]+\/[a-z0-9_]+(\/(coarse|g\/\d+_\d+))?$/;
const layerTexts = new Map();
function layerText(url) {
  if (!layerTexts.has(url)) {
    const p = fetch(url).then((r) => (r.ok ? r.text() : Promise.reject(new Error(`HTTP ${r.status}`))));
    layerTexts.set(url, p);
    p.catch(() => layerTexts.delete(url));
  }
  return layerTexts.get(url);
}

// An iframe that follows the height its document asks for (the GeoMASST map and
// the LifeMASST tree heatmap post Streamlit's setFrameHeight message).
function autoFrame(src, height, title) {
  const frame = h("iframe", { class: "report-frame", src, title, style: `height:${height}px`, sandbox: SANDBOX, allowfullscreen: true });
  window.addEventListener("message", (e) => {
    const d = e.data;
    if (e.source !== frame.contentWindow || !d) return;
    if (d.type === "streamlit:setFrameHeight" && d.height) frame.style.height = `${Math.ceil(d.height)}px`;
    if (d.geomasst === "layer" && typeof d.url === "string" && LAYER_URL.test(d.url)) {
      const reply = (text) => e.source.postMessage({ geomasst: "layer", url: d.url, text }, "*");
      layerText(d.url).then(reply, () => reply(null));
    }
    // a map's display settings ("Advanced"): kept here, handed to the next map
    if (d.geomasst === "look") {
      if (d.look && typeof d.look === "object") {
        try { localStorage.setItem("geomasst-look", JSON.stringify(d.look)); } catch (_) { /* storage off */ }
      } else {
        let kept = null;
        try { kept = JSON.parse(localStorage.getItem("geomasst-look") || "null"); } catch (_) { kept = null; }
        if (kept) e.source.postMessage({ geomasst: "look", look: kept }, "*");
      }
    }
  });
  return frame;
}

// The shared search controls plus their "Advanced search options".
function searchControls(container, prefix) {
  const input = new StructureInput(container, prefix, { mgf: false });
  const advBody = h("div", { class: "body" });
  container.append(h("details", { class: "expander" }, h("summary", {}, "Advanced search options"), advBody));
  const lib = new LibraryOptions(advBody, prefix, input, { label: "Library search type", synthesisBox: true });
  const raw = new RawOptions(advBody, prefix, {});
  // a USI's spectrum, a pasted spectrum and a MassQL query have no library spectrum ids: FASST only
  input.onChange((t) => raw.setForceFasst(["usi", "spectrum", "massql"].includes(t), t === "massql" ? "all" : null));
  return {
    input,
    ready: () => input.ready(),
    hasInput: () => input.hasInput(),
    search: () => ({ input: Object.assign(input.input(), lib.values()), raw: raw.params() }),
    file: () => input.file,
  };
}

// ---------------------------------------------------------------------------
// DomainMASST
// ---------------------------------------------------------------------------
async function domainPage(main) {
  header(main, "Domain MASST (preview)",
    "This page lets you further explore your StructureMASST results in the context of different DomainMASST analyses. " +
    "You can compare and contextualize findings across plants, microbes, human and mouse tissues, foods, and other domains of interest.");
  const { files } = await api("/api/domainmasst/files");
  if (!files.length) {
    main.append(msg("warning", "This is a downstream tool. Run StructureMASST first and press the populate DomainMASST button to generate DomainMASST results."));
    return;
  }
  const sel = h("select", {}, files.map((f) => h("option", { value: f }, f)));
  const chosen = h("p");
  const frame = h("iframe", { class: "report-frame", title: "DomainMASST result", sandbox: SANDBOX, allowfullscreen: true });
  const show = () => { chosen.textContent = `You selected: ${sel.value}`; frame.src = fileUrl(sel.value); };
  sel.addEventListener("change", show);
  main.append(h("div", { style: "max-width:520px" }, h("label", { class: "field" }, "Choose a file"), sel), chosen, frame);
  SMA.searchable(sel, "Type to search files…");
  show();
}

// ---------------------------------------------------------------------------
// LifeMASST
// ---------------------------------------------------------------------------
const TREES = [
  ["trees/OTL_prepared/labelled_supertree_subset_prepped", "Open Tree of Life",
    "Open Tree of Life (subset with available metabolomics data)<br/>→ Subsetted comprehensive tree of life from Open Tree of Life, based on a synthesis of published phylogenies and taxonomies.<br/>Source: OpenTree et al. Open Tree of Life Synthetic Tree https://doi.org/10.5281/zenodo.3937741"],
  ["trees/timetree_prepared/TimeTree_subset_prepped", "TimeTree",
    "TimeTree<br/>→ Time-calibrated tree of life from TimeTree database, based on published divergence time estimates.<br/>Source: Kumar et al. (2022), <i>Molecular Biology and Evolution</i> 39(8). https://doi.org/10.1093/molbev/msac174"],
  ["trees/avian_prepared/OW2019_timetree_alltaxa_with_root_constraint", "Bird Tree (time tree)",
    "Rooted timetree from Kimball et al. (2019)<br/>→ Branch lengths represent absolute divergence times estimated with fossil calibrations.<br/>Source: Kimball et al. (2019), <i>Diversity</i> 11, 109. https://doi.org/10.3390/d11070109"],
  ["trees/avian_prepared/OW2019_CYB_ND2_estBL_alltaxa", "Bird Tree (molecular tree)",
    "CYB+ND2 supertree from Kimball et al. (2019)<br/>→ Branch lengths represent molecular substitution distances based on mitochondrial gene data.<br/>Source: Kimball et al. (2019), <i>Diversity</i> 11, 109. https://doi.org/10.3390/d11070109"],
  ["trees/mammalian_prepared/Foley2022_Concatenation_HRA_neutral_241_10miss_rooted", "Mammal Tree (molecular tree)",
    "Concatenated phylogeny from Foley et al. (2023)<br/>→ Branch lengths represent molecular substitution distances based on genome-wide nearly neutral sites.<br/>Source: Foley et al. (2023), <i>Science</i> 380, eabl8189. https://doi.org/10.1126/science.abl8189"],
  ["trees/fish_prepared/fish_raxml_12k", "Fish Tree (molecular tree)",
    "Molecular phylogram (Actinopterygii 12k; RAxML)<br/>→ Branch lengths represent molecular substitution distances (substitutions per site) from maximum-likelihood inference.<br/>Source: Rabosky et al. (2018), <i>Nature</i> 559, 392–395. https://doi.org/10.1038/s41586-018-0273-1"],
  ["trees/fish_prepared/fish_treepl_12k", "Fish Tree (time tree)",
    "Time-calibrated tree (Actinopterygii 12k; treePL)<br/>→ Branch lengths represent absolute divergence times (millions of years) estimated via fossil-calibrated treePL.<br/>Source: Rabosky et al. (2018), <i>Nature</i> 559, 392–395. https://doi.org/10.1038/s41586-018-0273-1"],
  ["trees/plants_prepared/1kp_astral_alltaxa_FAA", "Plant Tree (molecular tree)",
    "Molecular phylogeny from One Thousand Plant Transcriptomes Initiative (1KP, 2019)<br/>→ Branch lengths represent molecular substitution distances inferred from large-scale transcriptome data.<br/>Source: One Thousand Plant Transcriptomes Initiative (2019), <i>Nature</i> 574, 679–685. https://doi.org/10.1038/s41586-019-1693-2"],
];

async function lifePage(main) {
  header(main, "LifeMASST", null);
  const status = await api("/api/lifemasst/status");

  let controls;
  let fresh = null; // the "start fresh" expander when input came from StructureMASST
  if (status.prepared_from_structuremasst) {
    main.append(msg("info", "LifeMASST input has already been prepared from StructureMASST for this session. Simply select a tree from the dropdown and hit Run LifeMASST!"));
    const body = h("div", { class: "body" });
    // a link with a structure to search opens it
    fresh = h("details", { class: "expander", open: SMA.linkHas("input") }, h("summary", {}, "Search from here"), body);
    main.append(fresh);
    controls = searchControls(body, "lm");
  } else {
    controls = searchControls(main, "lm");
  }

  const treeSel = h("select", {}, TREES.map(([k, l]) => h("option", { value: k }, l)));
  const message = h("div");
  const rest = h("div");
  main.append(
    h("div", { class: "row", style: "margin-top:1rem" },
      h("div", { class: "col" }, h("label", { class: "field", title: "Select the phylogenetic or taxonomic tree to use for LifeMASST analysis." }, "Select a tree for LifeMASST"), treeSel),
      h("div", { class: "col" }), h("div", { class: "col" }), h("div", { class: "col" })),
    message, rest);

  const runBtn = h("button", { type: "button" }, "Run LifeMASST");
  const lifeAppend = appendToggle();
  lifeAppend.show(status.current);
  const runStatus = h("div");
  const strictBox = h("div");
  const results = h("div");
  const prepBox = h("div"); // the reference data panel, below the results
  // the minimum match specificity and the strictness sliders are in the tree viewer
  rest.append(h("div", { class: "btn-row" }, runBtn, lifeAppend.box), runStatus, strictBox, results, prepBox);

  const update = () => {
    const t = TREES.find((x) => x[0] === treeSel.value);
    message.replaceChildren(t[2] ? h("div", { class: "lifebox", html: t[2] }) : "");
  };
  treeSel.addEventListener("change", update);
  update();

  const showResults = (st) => {
    results.replaceChildren();
    if (st.tree_heatmap) results.append(autoFrame(fileUrl("lifemasst/tree_heatmap.html") + `&t=${Date.now()}`, 900, "LifeMASST tree heatmap"));
    if (st.metadata_rows) {
      // the table is loaded when opened: on a big tree it has thousands of rows
      const body = h("div", { class: "body" });
      const box = h("details", { class: "expander" },
        h("summary", {}, `Merged metadata (${st.metadata_rows.toLocaleString()} organisms of the tree)`), body);
      let loaded = false;
      box.addEventListener("toggle", async () => {
        if (!box.open || loaded) return;
        loaded = true;
        body.replaceChildren(spinner("Loading…"));
        try {
          const m = await api("/api/lifemasst/metadata");
          body.replaceChildren(h("p", { class: "caption" },
            `The ${m.table.rows.length.toLocaleString()} organisms with a MASST match or a Wikidata report, of ${m.total.toLocaleString()}. `,
            h("a", { href: fileUrl("lifemasst/merged_metadata.tsv"), download: "merged_metadata.tsv" }, "Download all rows (TSV)"), "."));
          makeTable(body, m.table, { name: "merged_metadata" });
        } catch (e) {
          loaded = false;
          body.replaceChildren(msg("error", e.message));
        }
      });
      results.append(box);
    }
    if (st.wikidata_matches) {
      results.append(h("div", { class: "btn-row" },
        h("a", { class: "btn", href: fileUrl("lifemasst/wikidata_matches.tsv"), download: "wikidata_matches.tsv" },
          "📥 Download Wikidata organisms and references"),
        h("span", { class: "small muted" }, "Every compound, organism and publication Wikidata reports for the molecules.")));
    }
  };
  showResults(status);

  // one run: the parameters, the batch file, and thresholds from the sliders (strict)
  let panel = null;
  const run = async (params, file, strict) => {
    const fd = new FormData();
    fd.append("params", JSON.stringify(Object.assign({}, params, strict || {})));
    if (file) fd.append("file", file);
    runBtn.disabled = true;
    if (panel) panel.disable(true);
    try {
      // the current step while it runs; the workflow's own output only when it failed
      const v = await runJob("/api/lifemasst/run", fd, jobProgress(runStatus, "Running LifeMASST…"));
      if (v.status === "error") { jobOutcome(runStatus, v); showLog(runStatus, v); } else {
        runStatus.replaceChildren(...(v.warnings || []).map((w) => msg("warning", w)));
        // the match strictness sliders are in the tree viewer itself (they filter it there)
        if (v.result) lifeAppend.show(v.result.current);
      }
      showResults(await api("/api/lifemasst/status"));
    } catch (e) {
      runStatus.replaceChildren(msg("error", e.message));
    } finally {
      runBtn.disabled = false;
      if (panel) panel.disable(false);
    }
  };

  runBtn.addEventListener("click", async () => {
    panel = null; // a new run starts at the search's own thresholds
    strictBox.replaceChildren();
    const here = !fresh || fresh.open;
    if (here) {
      // a name just typed is looked up first: one click searches it and runs
      runBtn.disabled = true;
      await controls.ready();
      runBtn.disabled = false;
    }
    // use the controls on this page when they hold an input (when the input came
    // from StructureMASST, only if "start fresh" is open)
    const useSearch = controls.hasInput() && here;
    run({ tree: treeSel.value, search: useSearch ? controls.search() : null,
      append: useSearch && lifeAppend.checked() },
      useSearch ? controls.file() : null, null);
  });
  await prepPanel(prepBox, "lifemasst", { log: false });
}

// ---------------------------------------------------------------------------
// GeoMASST
// ---------------------------------------------------------------------------
const ALL = "All molecules";

async function geoPage(main) {
  header(main, "GeoMASST (preview)",
    "This page maps where a molecule was found. Use the StructureMASST results from this session, or search here directly.");
  // the session's results to pick from, what is mapped now, and the last map
  const geo = await api("/api/geomasst/status");
  const names = geo.results || [];
  const hasResults = names.length > 0;
  const SRC_RESULTS = "This session's StructureMASST results";
  const SRC_SEARCH = "Search from here";
  const sources = hasResults ? [SRC_RESULTS, SRC_SEARCH] : [SRC_SEARCH];
  const fromLink = SMA.linkParams("page"); // ?source=search
  let source = fromLink && fromLink.source === "search" ? SRC_SEARCH : sources[0];

  const srcBox = h("div", { class: "radio-group" });
  main.append(h("div", {}, h("label", { class: "field" }, "Matches to map"), srcBox));
  const resultsBox = h("div");
  const searchBox = h("div", { class: "hidden" });
  main.append(resultsBox, searchBox);

  // results source (with several molecules, one map shows them all; the map's
  // side list gives any of them a map of its own)
  const options = names.length > 1 ? [ALL, ...names] : names;
  const nameSel = h("select", {}, options.map((n) => h("option", { value: n }, n)));
  if (hasResults) {
    resultsBox.append(h("div", { style: "max-width:520px" }, h("label", { class: "field" }, "Select chemical"), nameSel));
    SMA.searchable(nameSel, "Type to search molecules…");
  }

  // search source
  if (!hasResults) searchBox.append(h("p", { class: "caption" }, "No StructureMASST results in this session - search here instead."));
  const controls = searchControls(searchBox, "geo");

  const setSource = (s) => {
    source = s;
    resultsBox.classList.toggle("hidden", s !== SRC_RESULTS);
    searchBox.classList.toggle("hidden", s !== SRC_SEARCH);
    SMA.syncUrl();
  };
  srcBox.append(...sources.map((s) => h("label", {}, h("input", { type: "radio", name: "geo_source", value: s, checked: s === source, onchange: () => setSource(s) }), s)));
  SMA.trackUrl("page", () => ({ source: hasResults && source === SRC_SEARCH ? "search" : "" }));
  setSource(source);

  const btn = h("button", { type: "button" }, "Run GeoMASST");
  const status = h("div");
  const strictBox = h("div");
  const mapBox = h("div");
  const geoAppend = appendToggle();
  main.append(h("div", { class: "btn-row" }, btn, geoAppend.box), status, strictBox, mapBox);
  geoAppend.show(geo.current);
  // the session's last map, as it was left
  const showMap = (file, caption) => {
    status.replaceChildren(...(caption ? [h("p", { class: "caption" }, caption)] : []));
    mapBox.replaceChildren(autoFrame(fileUrl(file) + `&t=${Date.now()}`, 1100, "GeoMASST map"));
  };
  if (geo.file) showMap(geo.file, geo.caption);

  // one run: the parameters, the batch file, and thresholds from the sliders (strict)
  let panel = null;
  const run = async (params, file, strict) => {
    const fd = new FormData();
    fd.append("params", JSON.stringify(Object.assign({}, params, strict || {})));
    if (file) fd.append("file", file);
    btn.disabled = true;
    if (panel) panel.disable(true);
    try {
      const v = await runJob("/api/geomasst", fd, logProgress(status, "Running GeoMASST…"));
      if (jobOutcome(status, v) && v.result) {
        if (v.result.caption) status.append(h("p", { class: "caption" }, v.result.caption));
        // the match strictness sliders are in the map itself (they filter it there)
        mapBox.replaceChildren(autoFrame(fileUrl(v.result.file) + `&t=${Date.now()}`, 1100, "GeoMASST map"));
        geoAppend.show(v.result.current);
      }
      showLog(status, v);
    } catch (e) {
      status.replaceChildren(msg("error", e.message));
    } finally {
      btn.disabled = false;
      if (panel) panel.disable(false);
    }
  };

  btn.addEventListener("click", async () => {
    panel = null; // a new run starts at the search's own thresholds
    strictBox.replaceChildren();
    mapBox.replaceChildren();
    if (source === SRC_SEARCH) {
      // a name just typed is looked up first: one click searches it and maps it
      btn.disabled = true;
      await controls.ready();
      btn.disabled = false;
      if (!controls.hasInput()) { status.replaceChildren(msg("warning", "Enter a name, SMILES/SMARTS, class, USI, spectrum or MassQL query to search for.")); return; }
      run({ source: "search", search: controls.search(), append: geoAppend.checked() }, controls.file(), null);
    } else {
      run({ source: "results", name: nameSel.value, append: geoAppend.checked() }, null, null);
    }
  });
}

(async function init() {
  const page = document.body.dataset.page;
  SMA.shell("/" + page);
  await SMA.ensureSession();
  const main = document.getElementById("main");
  try {
    if (page === "domainmasst") await domainPage(main);
    else if (page === "lifemasst") await lifePage(main);
    else if (page === "geomasst") await geoPage(main);
  } catch (e) {
    main.append(msg("error", e.message));
  }
})();
