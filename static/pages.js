// DomainMASST, LifeMASST and GeoMASST pages.
"use strict";

const { api, runJob, h, msg, spinner, jobProgress, jobOutcome, makeTable, fileUrl, tabs } = SMA;
const { StructureInput, LibraryOptions, RawOptions, logProgress, showLog, libraryTab } = SearchUI;

// Reports are built from user input: run them without access to this app (the
// server also serves them with a sandbox CSP). Full screen is a separate
// permission (allowfullscreen), not a sandbox flag; the GeoMASST map uses it.
const SANDBOX = "allow-scripts allow-popups allow-popups-to-escape-sandbox allow-downloads";

// The choice of all of the session's results (LifeMASST, GeoMASST), as the server knows it.
const ALL = "All molecules";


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
      h("input", { type: "checkbox", checked: on, "data-ai": "add_to_existing", onchange: (e) => { on = e.target.checked; } }), "Add to existing"));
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

// The search controls of a page, as the StructureMASST page has them: the input,
// the library search type under it (with its threshold or filters), with
// `opts.split` "Split each molecule into a separate search" (LifeMASST and
// GeoMASST), then "Advanced search options": "Exclude synthesis libraries" (with
// `opts.analogues` "Find chemical analogues" beside it, for an exact structure
// search: GeoMASST, whose maps show each mass shift) and the raw data search options.
function searchControls(container, prefix, opts = {}) {
  const input = new StructureInput(container, prefix, { mgf: false });
  const libBox = h("div", { class: "search-options" });
  const splitBox = opts.split ? h("div", { class: "split-box" }) : null;
  container.append(libBox);
  if (splitBox) container.append(splitBox);
  const synthesisBox = h("div", { class: "synthesis-box" });
  const findBox = opts.analogues ? h("div", { class: "find-box" }) : null;
  const advBody = h("div", { class: "body" }, h("div", { class: "library-checks" }, synthesisBox, findBox));
  container.append(h("details", { class: "expander" }, h("summary", {}, "Advanced search options"), advBody));
  // the raw data options first: the search type offers them "Find chemical analogues"
  const raw = new RawOptions(advBody, prefix, { findBox });
  const lib = new LibraryOptions(libBox, prefix, input, { label: "Library search type", synthesisBox, splitBox,
    onRender: (l) => raw.offerFindAnalogues(l.exactStructure()) });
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

// "Available Library Entries" of the molecules searched on a page ("domainmasst",
// "lifemasst", "geomasst") that it shows, as the StructureMASST page has them:
// collapsed (opened, built and left open), drawn again by load() after a run.
function libraryEntries(page) {
  const box = h("div");
  let open = false;
  const openIks = new Set();
  const load = async () => {
    let lib;
    try {
      lib = await api(`/api/${page}/library`);
    } catch (e) {
      box.replaceChildren();
      return;
    }
    box.replaceChildren();
    if (!lib.groups.length) return;
    const body = h("div", { class: "body" }, h("h3", {}, "Available Library Entries"));
    const section = h("details", { class: "expander library-entries" }, h("summary", {}, "Available Library Entries"), body);
    box.append(section);
    let built = false;
    const build = () => {
      if (built) return;
      built = true;
      tabs(body, `${page}_library`, lib.groups.map((g) => ({ key: g.name, label: g.name, render: (tab) => libraryTab(tab, g, null, openIks) })));
    };
    section.addEventListener("toggle", () => {
      open = section.open;
      if (open) build();
    });
    if (open) { section.open = true; build(); }
  };
  return { box, load };
}

// Where a page's molecules come from: this session's StructureMASST results, a
// "Select chemical" of `choices` ([value, label] pairs; none when the session has
// no results), or a search from the page (its controls, keyed by `prefix`, with
// `opts` for them). A link with ?source=search opens at the search. Without
// results the page shows the search alone, with no choice to make.
function sourcePicker(main, label, choices, prefix, opts = {}) {
  const SRC_RESULTS = "This session's StructureMASST results";
  const SRC_SEARCH = "Search from here";
  const hasResults = choices.length > 0;
  const sources = hasResults ? [SRC_RESULTS, SRC_SEARCH] : [SRC_SEARCH];
  const fromLink = SMA.linkParams("page");
  let source = fromLink && fromLink.source === "search" ? SRC_SEARCH : sources[0];

  const srcBox = h("div", { class: "radio-group" });
  if (hasResults) main.append(h("div", {}, h("label", { class: "field" }, label), srcBox));
  const resultsBox = h("div");
  const searchBox = h("div", { class: "hidden" });
  main.append(resultsBox, searchBox);

  const nameSel = h("select", { "data-ai": "molecule" }, choices.map(([v, l]) => h("option", { value: v, "data-ai-value": l }, l)));
  if (hasResults) {
    resultsBox.append(h("div", { style: "max-width:520px" }, h("label", { class: "field" }, "Select chemical"), nameSel));
    SMA.searchable(nameSel, "Type to search molecules…");
  }
  const controls = searchControls(searchBox, prefix, opts);

  const setSource = (s) => {
    source = s;
    resultsBox.classList.toggle("hidden", s !== SRC_RESULTS);
    searchBox.classList.toggle("hidden", s !== SRC_SEARCH);
    SMA.syncUrl();
  };
  srcBox.append(...sources.map((s) => h("label", {},
    h("input", { type: "radio", name: `${prefix}_source`, value: s, checked: s === source, onchange: () => setSource(s),
      "data-ai": "source", "data-ai-value": s === SRC_RESULTS ? "results" : "search" }), s)));
  SMA.trackUrl("page", () => ({ source: hasResults && source === SRC_SEARCH ? "search" : "" }));
  setSource(source);

  return {
    controls,
    searching: () => source === SRC_SEARCH,
    chosen: () => nameSel.value,
    // a name just typed is looked up first, so one click searches it and runs;
    // false, with a warning in `status`, when there is nothing to search for
    readySearch: async (btn, status) => {
      btn.disabled = true;
      await controls.ready();
      btn.disabled = false;
      if (controls.hasInput()) return true;
      status.replaceChildren(msg("warning", "Enter a name, SMILES/SMARTS, class, USI, spectrum or MassQL query to search for."));
      return false;
    },
  };
}

// The settings of a page's search controls that the "AI" box may change
// (static/ai.js; data-ai on the controls), before and after the page's own.
const AI_SEARCH_KEYS = ["search_type", "tanimoto_threshold", "fixed_formula", "allowed_element_difference"];
const AI_RAW_KEYS = ["exclude_synthesis_libraries", "mode", "min_score", "min_matching_peaks", "min_annotation_rank", "precursor_ppm",
  "score", "ignore_unmatched_peaks_of", "fragment_tolerance_da", "modification_search", "elimination_search", "addition_search",
  "modification_formula", "modification_mass_da", "max_modification_mass_da", "only_report_modified_if_unmodified_found", "unmodified_found_in_same"];
const AI_NOT_SHOWN = "The search settings are shown while the page searches from here (source search, or always when this session " +
  "has no StructureMASST results), and molecule while it takes the results (source results). FASST's settings are shown once mode is " +
  "FASST; the modification search's once modification_search is on; tanimoto_threshold with search_type tanimoto, fixed_formula and " +
  "allowed_element_difference with substructure.";
const AI_SOURCE = "Where the molecules come from: with this session's StructureMASST results the page offers them (source results, " +
  "molecule) or a search from here (source search, the input boxes and settings); without results it searches from here. " +
  "One run searches (library and raw data, with the settings under \"Advanced search options\") and draws.";

// ---------------------------------------------------------------------------
// DomainMASST
// ---------------------------------------------------------------------------
// microbe_masst's trees (topic_masst_<molecule>_<tree>.html): what the page calls
// each, the paper to cite for it (none for personal care products, nor for the
// trees combined), and who the sidebar adds to the contributors for it, after
// the first ([name, affiliation] pairs)
const DOMAINS = [
  ["microbe", "microbeMASST", "microbeMASST: a taxonomically informed mass spectrometry search tool for microbial metabolomics data",
    "https://www.nature.com/articles/s41564-023-01575-9", "Nature Microbiology (2024)",
    [["Simone Zuffa", "UCSD"], ["Robin Schmid", "IOCB Prague"]]],
  ["microbiome", "microbiomeMASST", "A searchable metadata network graph for microbiome metabolomics",
    "https://www.biorxiv.org/content/10.64898/2026.02.04.703849v1", "bioRxiv (2026)",
    [["Vincent Charron-Lamoureux", "UCSD"]]],
  ["tissue", "tissueMASST", "A Multi-Organ Murine Metabolomics Atlas Reveals Molecular Dysregulations in Alzheimer’s Disease",
    "https://www.biorxiv.org/content/10.1101/2025.04.28.651123v1", "bioRxiv (2025)",
    [["Simone Zuffa", "UCSD"]]],
  ["food", "foodMASST", "foodMASST a mass spectrometry search tool for foods and beverages",
    "https://www.nature.com/articles/s41538-022-00137-3", "npj Science of Food (2022)", []],
  ["plant", "plantMASST", "plantMASST - Community-driven chemotaxonomic digitization of plants",
    "https://www.biorxiv.org/content/10.1101/2024.05.13.593988v1", "bioRxiv (2024)",
    [["Paulo Wender P. Gomes", "UCSD"], ["Helena Mannochio-Russo", "UCSD"], ["Robin Schmid", "IOCB Prague"]]],
  ["personalCareProduct", "personalCareProductMASST", null, null, null],
  ["combined", "All trees combined", null, null, null], // drawn when two or more trees have matches
];
const COOCCURRENCE = "moleculeIntersection"; // the main page's "Molecule Co-occurrence"
const SEARCHED_HERE = "domainmasst/";        // trees of molecules searched on this page

// A tree's file: its molecule (searched here or one of the session's results),
// its tree, and whether it is of the analogues found by a modification search.
function treeFile(path) {
  const here = path.startsWith(SEARCHED_HERE);
  let rest = (here ? path.slice(SEARCHED_HERE.length) : path).replace(/^topic_masst_+/, "").replace(/\.html$/, "");
  const d = DOMAINS.find(([key]) => rest.endsWith("_" + key));
  const tree = d ? d[0] : rest.slice(rest.lastIndexOf("_") + 1);
  rest = rest.slice(0, Math.max(0, rest.length - tree.length - 1));
  const analog = rest.endsWith("_analog");
  if (analog) rest = rest.slice(0, -"_analog".length);
  return { path, here, molecule: rest, tree, analog, key: `${here ? "here" : "results"}:${rest}` };
}

async function domainPage(main) {
  header(main, "Domain MASST",
    "This page lets you explore a molecule's matches in public data in the context of different DomainMASST analyses: " +
    "microbes, microbiomes, human and mouse tissues, foods, plants and personal care products. " +
    "Use the StructureMASST results from this session, or search here directly.");
  let st = await api("/api/domainmasst/files");
  // results source: a query's matches, or the samples all of them matched
  const choices = st.results.map((n) => [n, n]);
  if (st.cooccurrence) choices.push([COOCCURRENCE, "Molecule co-occurrence (samples all of them matched)"]);
  const pick = sourcePicker(main, "Matches to analyze", choices, "dm");

  const btn = h("button", { type: "button" }, "Run DomainMASST");
  const status = h("div");
  const trees = h("div");
  const library = libraryEntries("domainmasst");
  main.append(h("div", { class: "btn-row" }, btn), status, library.box, trees);
  library.load();

  // the trees drawn so far: a molecule, then one of its trees (the tree chosen
  // last, when it has it: for the next molecule and after the next run too)
  let chosenTree = null;
  const showTrees = (pick) => {
    trees.replaceChildren();
    const files = st.files.map(treeFile);
    if (!files.length) { SMA.citeAlso(null); SMA.contributorsAlso(null); return; }
    const molecules = [];
    for (const f of files) if (!molecules.some((m) => m.key === f.key)) molecules.push(f);
    const label = (m) => (m.molecule === COOCCURRENCE ? "Molecule co-occurrence" : m.molecule);
    const molSel = h("select", { "data-ai": "show_molecule" }, molecules.map((m) => h("option",
      { value: m.key, "data-note": m.here ? "searched here" : "", "data-ai-value": label(m) + (m.here ? " (searched here)" : "") }, label(m))));
    const treeSel = h("select", { "data-ai": "show_tree" });
    const frame = h("iframe", { class: "report-frame", title: "DomainMASST result", sandbox: SANDBOX, allowfullscreen: true });
    const order = (f) => { const i = DOMAINS.findIndex(([k]) => k === f.tree); return (i < 0 ? DOMAINS.length : i) * 2 + (f.analog ? 1 : 0); };
    const domainOf = (f) => DOMAINS.find(([k]) => k === f.tree);
    const showTree = () => {
      const f = files.find((x) => x.path === treeSel.value);
      if (!f) return;
      frame.src = fileUrl(f.path);
      if (!f.analog) chosenTree = f.tree;
      const d = domainOf(f);
      SMA.citeAlso(d && d[2] ? { tool: d[1], title: d[2], url: d[3], venue: d[4] } : null);
      SMA.contributorsAlso(d && d[5]);
    };
    const fillTrees = () => {
      const mine = files.filter((f) => f.key === molSel.value).sort((a, b) => order(a) - order(b));
      treeSel.replaceChildren(...mine.map((f) => {
        const d = domainOf(f);
        const name = (d ? d[1] : f.tree) + (f.analog ? " (analogues)" : "");
        return h("option", { value: f.path, "data-ai-value": name }, name);
      }));
      const same = mine.find((f) => f.tree === chosenTree && !f.analog);
      if (same) treeSel.value = same.path;
      SMA.refreshSelect(treeSel);
      showTree();
    };
    if (pick && molecules.some((m) => m.key === pick)) molSel.value = pick;
    molSel.addEventListener("change", fillTrees);
    treeSel.addEventListener("change", showTree);
    trees.append(h("div", { class: "row" },
      h("div", { class: "col" }, h("label", { class: "field" }, "Molecule"), molSel),
      h("div", { class: "col" }, h("label", { class: "field" }, "DomainMASST tree"), treeSel)), frame);
    SMA.searchable(molSel, "Type to search molecules…");
    SMA.searchable(treeSel, "Type to search trees…");
    fillTrees();
  };
  showTrees(null);

  const run = async (path, body, pick) => {
    btn.disabled = true;
    try {
      const v = await runJob(path, body, logProgress(status, "Running DomainMASSTs…"));
      if (jobOutcome(status, v)) {
        st = await api("/api/domainmasst/files");
        showTrees(pick(v.result || {}));
        library.load();
      }
      showLog(status, v);
    } catch (e) {
      status.replaceChildren(msg("error", e.message));
    } finally {
      btn.disabled = false;
    }
  };

  const go = async () => {
    if (pick.searching()) {
      if (!(await pick.readySearch(btn, status))) return;
      const fd = new FormData();
      fd.append("params", JSON.stringify({ search: pick.controls.search() }));
      const file = pick.controls.file();
      if (file) fd.append("file", file);
      await run("/api/domainmasst/run", fd, (r) => `here:${(r.names || [])[0]}`);
    } else {
      const name = pick.chosen();
      await run("/api/domainmasst", name === COOCCURRENCE ? {} : { name }, () => `results:${name}`);
    }
  };
  btn.addEventListener("click", go);

  if (typeof SearchAI === "object") SearchAI.attach({
    page: "DomainMASST",
    about: "This page draws a molecule's raw data matches on DomainMASST trees: microbeMASST, microbiomeMASST, tissueMASST, foodMASST, " +
      "plantMASST and personalCareProductMASST, with one combining them. " + AI_SOURCE + " After a run, show_molecule and show_tree choose the tree shown.",
    examples: ["Run DomainMASST for tryptophan.", "Search the class Taurinated bile acids and derivatives and show its tissueMASST tree."],
    keys: ["source", "molecule", ...AI_SEARCH_KEYS, ...AI_RAW_KEYS, "show_molecule", "show_tree"],
    batchDefault: "the search_type chosen",
    notShown: AI_NOT_SHOWN,
    runners: {
      run: { label: "Run DomainMASST", doc: "searches (or takes the results chosen) and draws the DomainMASST trees.",
        button: () => btn, status: () => status, run: go },
    },
    summary: async () => {
      const trees = [];
      for (const f of st.files.map(treeFile)) {
        const name = f.molecule === COOCCURRENCE ? "Molecule co-occurrence" : f.molecule;
        let m = trees.find((x) => x.molecule === name && x.searched_here === f.here);
        if (!m) trees.push((m = { molecule: name, searched_here: f.here, trees: [] }));
        const d = DOMAINS.find(([k]) => k === f.tree);
        m.trees.push((d ? d[1] : f.tree) + (f.analog ? " (analogues)" : ""));
      }
      return { trees_drawn: trees, library_entries: await SearchAI.libraryOf("domainmasst") };
    },
  });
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
  ["trees/plants_prepared/1kp_concatenation_alltaxa_FAA", "Plant Tree (molecular tree)",
    "Concatenated phylogeny (CAML-FAA) from the One Thousand Plant Transcriptomes Initiative (1KP, 2019)<br/>→ Branch lengths represent molecular substitution distances from maximum-likelihood inference on the concatenated amino-acid alignment of the transcriptome data.<br/>Source: One Thousand Plant Transcriptomes Initiative (2019), <i>Nature</i> 574, 679–685. https://doi.org/10.1038/s41586-019-1693-2"],
];

async function lifePage(main) {
  header(main, "LifeMASST", "This page places molecules on a tree of life by the organisms they were found in. Use the StructureMASST results from this session, or search here directly.");
  const status = await api("/api/lifemasst/status");
  // the session's results: all of them or one
  const names = status.results || [];
  const pick = sourcePicker(main, "Molecules to place on the tree", (names.length > 1 ? [ALL, ...names] : names).map((n) => [n, n]), "lm", { split: true });

  const treeSel = h("select", { "data-ai": "tree" }, TREES.map(([k, l]) => h("option", { value: k, "data-ai-value": l }, l)));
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
  const library = libraryEntries("lifemasst");
  // the minimum match specificity and the strictness sliders are in the tree viewer
  rest.append(h("div", { class: "btn-row" }, runBtn, lifeAppend.box), runStatus, library.box, strictBox, results);
  library.load();

  const update = () => {
    const t = TREES.find((x) => x[0] === treeSel.value);
    message.replaceChildren(t[2] ? h("div", { class: "lifebox", html: t[2] }) : "");
  };
  treeSel.addEventListener("change", update);
  update();

  let shown = status; // what the page shows: the tree drawn and its molecules
  const showResults = (st) => {
    shown = st;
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
      library.load();
    } catch (e) {
      runStatus.replaceChildren(msg("error", e.message));
    } finally {
      runBtn.disabled = false;
      if (panel) panel.disable(false);
    }
  };

  const go = async () => {
    panel = null; // a new run starts at the search's own thresholds
    strictBox.replaceChildren();
    if (pick.searching()) {
      if (!(await pick.readySearch(runBtn, runStatus))) return;
      await run({ tree: treeSel.value, source: "search", search: pick.controls.search(), append: lifeAppend.checked() }, pick.controls.file(), null);
    } else {
      await run({ tree: treeSel.value, source: "results", name: pick.chosen(), append: lifeAppend.checked() }, null, null);
    }
  };
  runBtn.addEventListener("click", go);

  if (typeof SearchAI === "object") SearchAI.attach({
    page: "LifeMASST",
    about: "This page places molecules on a tree of life by the organisms of the samples they were found in (tree chooses the tree). " + AI_SOURCE,
    examples: ["Place caffeine and theobromine on the TimeTree.", "Run LifeMASST for quercetin on the Plant Tree (molecular tree)."],
    keys: ["source", "molecule", "tree", ...AI_SEARCH_KEYS, "split_molecules", ...AI_RAW_KEYS, "add_to_existing"],
    batchDefault: "the search_type chosen",
    notShown: AI_NOT_SHOWN,
    runners: {
      run: { label: "Run LifeMASST", doc: "searches (or takes the results chosen) and draws the tree; it replaces the molecules on the tree unless add_to_existing is on.",
        button: () => runBtn, status: () => runStatus, run: go },
    },
    summary: async () => ({
      on_the_tree: shown.current || [],
      tree_drawn: !!shown.tree_heatmap,
      organisms_of_the_tree_with_data: shown.metadata_rows || 0,
      library_entries: await SearchAI.libraryOf("lifemasst"),
    }),
  });
}

// ---------------------------------------------------------------------------
// GeoMASST
// ---------------------------------------------------------------------------

async function geoPage(main) {
  header(main, "GeoMASST (preview)",
    "This page maps where a molecule was found. Use the StructureMASST results from this session, or search here directly.");
  // the session's results to pick from, what is mapped now, and the last map
  const geo = await api("/api/geomasst/status");
  // the session's results: with several molecules, one map shows them all (the
  // map's side list gives any of them a map of its own)
  const names = geo.results || [];
  const pick = sourcePicker(main, "Matches to map", (names.length > 1 ? [ALL, ...names] : names).map((n) => [n, n]), "geo", { split: true, analogues: true });

  const btn = h("button", { type: "button" }, "Run GeoMASST");
  const status = h("div");
  const strictBox = h("div");
  const mapBox = h("div");
  const geoAppend = appendToggle();
  const library = libraryEntries("geomasst");
  main.append(h("div", { class: "btn-row" }, btn, geoAppend.box), status, library.box, strictBox, mapBox);
  geoAppend.show(geo.current);
  library.load();
  // the session's last map, as it was left
  const showMap = (file, caption) => {
    status.replaceChildren(...(caption ? [h("p", { class: "caption" }, caption)] : []));
    mapBox.replaceChildren(autoFrame(fileUrl(file) + `&t=${Date.now()}`, 1100, "GeoMASST map"));
  };
  if (geo.file) showMap(geo.file, geo.caption);
  let mapped = { caption: geo.caption || (geo.file ? "a map" : null), current: geo.current || [] }; // the map shown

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
        mapped = { caption: v.result.caption || "a map", current: v.result.current || [] };
        library.load();
      }
      showLog(status, v);
    } catch (e) {
      status.replaceChildren(msg("error", e.message));
    } finally {
      btn.disabled = false;
      if (panel) panel.disable(false);
    }
  };

  const go = async () => {
    panel = null; // a new run starts at the search's own thresholds
    strictBox.replaceChildren();
    mapBox.replaceChildren();
    mapped = { caption: null, current: [] };
    if (pick.searching()) {
      if (!(await pick.readySearch(btn, status))) return;
      await run({ source: "search", search: pick.controls.search(), append: geoAppend.checked() }, pick.controls.file(), null);
    } else {
      await run({ source: "results", name: pick.chosen(), append: geoAppend.checked() }, null, null);
    }
  };
  btn.addEventListener("click", go);

  if (typeof SearchAI === "object") SearchAI.attach({
    page: "GeoMASST",
    about: "This page maps where molecules were found: the places of the samples they matched. It counts only samples with a known " +
      "place, so its numbers can be lower than the StructureMASST page's. " + AI_SOURCE,
    examples: ["Map where diclofenac was found, with its chemical analogues.", "Map caffeine and paraxanthine with a tolerance of 10 ppm."],
    keys: ["source", "molecule", ...AI_SEARCH_KEYS, "split_molecules", "find_chemical_analogues", ...AI_RAW_KEYS, "add_to_existing"],
    batchDefault: "the search_type chosen",
    notShown: AI_NOT_SHOWN,
    runners: {
      run: { label: "Run GeoMASST", doc: "searches (or takes the results chosen) and draws the map; it replaces the molecules on the map unless add_to_existing is on.",
        button: () => btn, status: () => status, run: go },
    },
    summary: async () => ({
      map_shown: mapped.caption,
      molecules_mapped: mapped.current,
      library_entries: await SearchAI.libraryOf("geomasst"),
    }),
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
