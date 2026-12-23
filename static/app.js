// StructureMASST main page.
"use strict";

const { api, runJob, h, msg, md, spinner, jobProgress, jobOutcome, makeTable, tabs, plot } = SMA;
const { StructureInput, LibraryOptions, RawOptions, libraryTab, massqlOf } = SearchUI;

// UI-only state kept per tab (Sankey choices and the like)
const UI_KEY = "structuremasst_ui";
const ui = Object.assign(
  { appendMode: false, sankeyCols: {}, defaultSankeyVals: null, rowFilters: null },
  (() => { try { return JSON.parse(sessionStorage.getItem(UI_KEY) || "{}"); } catch (e) { return {}; } })(),
);
function saveUi() { try { sessionStorage.setItem(UI_KEY, JSON.stringify(ui)); } catch (e) { /* ignore */ } }

let state = null;
let input, libOpts, rawOpts;
// the queries whose "Molecules by InChIKey" is open (collapsed by default)
const openInchikeys = new Set();
// "Available Library Entries" open or collapsed as last left; null: collapsed
// where there are raw data matches (a raw data search done collapses it)
let libraryOpen = null;
const $ = (id) => document.getElementById(id);

// ---------------------------------------------------------------------------
// Library search ("Get Available Spectra")
// ---------------------------------------------------------------------------
function renderAppendToggle() {
  const box = $("append-box");
  box.replaceChildren();
  if (state && state.groups.length) {
    box.append(h("label", { class: "check", title: "Molecule will be added to previous ones as additional query, rather than replacing previously requested molecules." },
      h("input", { type: "checkbox", checked: ui.appendMode, "data-ai": "add_to_existing", onchange: (e) => { ui.appendMode = e.target.checked; saveUi(); } }), "Add to existing"));
  }
}

async function getSpectra() {
  const box = $("library-status");
  // a name just typed is looked up first: one click searches it
  $("get-spectra").disabled = true;
  await input.ready();
  $("get-spectra").disabled = false;
  if (!input.hasInput()) {
    box.replaceChildren(msg("warning", "Please enter a USI, a spectrum, a MassQL query, SMILES/SMARTS, upload a CSV, or select a class label."));
    return;
  }
  const fd = new FormData();
  fd.append("search", JSON.stringify(Object.assign(input.input(), libOpts.values(), { append: ui.appendMode && !!(state && state.groups.length) })));
  if (input.file) fd.append("file", input.file);
  $("get-spectra").disabled = true;
  box.replaceChildren(spinner("Finding spectra..."));
  try {
    const v = await runJob("/api/search/library", fd, jobProgress(box, "Finding spectra..."));
    openInchikeys.clear(); // a new search's molecules start collapsed
    libraryOpen = true;
    jobOutcome(box, v);
    await loadState();
  } catch (e) {
    box.replaceChildren(msg("error", e.message));
  } finally {
    $("get-spectra").disabled = false;
  }
}

// ---------------------------------------------------------------------------
// Available library entries
// ---------------------------------------------------------------------------
async function tableAction(path, body, statusBox) {
  try {
    await api(path, { body });
    await loadState();
  } catch (e) {
    statusBox.replaceChildren(msg("warning", e.message));
  }
}

// Rows of a table: a big one comes without them (its `total`; the page asks for them a page at a time).
const nRows = (t) => (t.paged ? t.total : t.rows.length);

// A query's library Sankey, whose bars choose the spectra the raw data search
// takes: a bar clicked keeps only its spectra, double-clicked leaves them out.
// The server keeps the filters with the query (`g.filters`, POST
// /api/library/filters) and sets the spectra they leave out aside (`g.filtered`
// of them), neither listed nor searched, until a filter's × lets them back in.
// The diagram shows the spectra kept.
function librarySankey(tab, g) {
  const filters = g.filters || [];
  const status = h("div");
  const set = (list) => tableAction("/api/library/filters", { name: g.name, filters: list }, status);
  const bar = h("div", { class: "row-filters" });
  if (!filters.length) {
    bar.append(h("span", { class: "small muted" }, "Click a bar of the diagram to search only its spectra, double-click it to leave them out."));
  } else {
    const n = (k) => k.toLocaleString("en-US");
    bar.append(...filters.map((f, i) => filterChip(f, () => set(filters.filter((x, k) => k !== i)))),
      h("span", { class: "small muted" }, `${n(g.total_spectra)} of ${n(g.total_spectra + (g.filtered || 0))} spectra searched`));
    if (filters.length > 1) bar.append(h("button", { type: "button", class: "row-filters-clear", onclick: () => set([]) }, "Remove all"));
  }
  tab.append(bar, status);
  if (!g.sankey) {
    tab.append(msg("info", "No spectra pass these filters."));
    return;
  }
  const el = h("div", { class: "plot" });
  tab.append(el);
  clickableBars(el);
  plot(el, g.sankey, `sankey_${g.name}_library_spectra${filters.length ? "_filtered" : ""}`);
  const drawn = { cols: g.sankey_columns, node: g.sankey.data[0].node };
  el.on("plotly_click", barClicks(el, `lib:${g.name}`, () => drawn, (f) => {
    const list = withFilter(filters, f);
    if (list !== filters) set(list);
  }));
}

// What changes a query's library entries on this page (SearchUI.libraryTab).
const libraryEdits = {
  sankey: librarySankey,
  molecules: (g, action, rows, status) => tableAction("/api/library/molecules", { name: g.name, action, rows }, status),
  spectra: (g, ik, action, rows, status) => tableAction("/api/library/spectra", { name: g.name, ik, action, rows }, status),
  synthesis: (g, ik, exclude, status) => tableAction("/api/library/synthesis", { name: g.name, ik, exclude }, status),
};

function renderLibrary() {
  const sec = $("library-section");
  sec.replaceChildren();
  if (!state || !state.groups.length) return;
  // collapsed once raw data matches are there (libraryOpen), and built when open
  const hasMatches = !!(state.raw_results && state.raw_results.some((r) => nRows(r.table) > 0));
  const body = h("div", { class: "body" }, h("h3", {}, "Available Library Entries"));
  const section = h("details", { class: "expander" }, h("summary", {}, "Available Library Entries"), body);
  sec.append(section);
  let built = false;
  const build = () => {
    if (built) return;
    built = true;
    tabs(body, "library", state.groups.map((g) => ({
      key: g.name, label: g.name, render: (tab) => libraryTab(tab, g, libraryEdits, openInchikeys),
    })));
  };
  section.addEventListener("toggle", () => {
    libraryOpen = section.open;
    if (section.open) build();
  });
  if (libraryOpen === null ? !hasMatches : libraryOpen) { section.open = true; build(); }
}

// ---------------------------------------------------------------------------
// Raw data search panel
// ---------------------------------------------------------------------------
// Created once: the status box and running flag outlive re-renders of the panel,
// so the outcome of a search stays visible after the page reloads its state.
const rawPanel = h("div");
const rawStatus = h("div");
let rawRunning = false;

function renderRawPanel() {
  const sec = $("raw-section");
  if (!state || !state.groups.length) { sec.replaceChildren(); return; }
  const molecules = state.groups.filter((g) => massqlOf(g) === null);
  const nQueries = state.groups.length - molecules.length;
  const nSpectra = molecules.reduce((a, g) => a + g.total_spectra, 0);
  if (!rawOpts) rawOpts = new RawOptions(rawPanel, "main", { cards: true });
  rawOpts.setForceFasst(!!state.direct_spectra, state.massql || null);
  const btn = h("button", { type: "button", disabled: rawRunning, onclick: () => searchRaw() }, "🔍 Search Raw Data");
  const what = [
    molecules.length ? `search all ${nSpectra} spectra of ${molecules.length} molecule(s)` : "",
    nQueries ? `run ${nQueries === 1 ? "the MassQL query" : `the ${nQueries} MassQL queries`}` : "",
  ].filter(Boolean).join(" and ");
  sec.replaceChildren(
    h("h5", {}, `Next, ${what} across public metabolomics raw data to retrieve matching samples:`),
    rawPanel, h("div", { class: "btn-row" }, btn), rawStatus);
}

async function searchRaw() {
  const setRunning = (v) => {
    rawRunning = v;
    const b = document.querySelector("#raw-section > .btn-row button");
    if (b) b.disabled = v;
  };
  setRunning(true);
  pruneStatus.replaceChildren();
  rawStatus.replaceChildren(spinner("Searching raw data…"));
  try {
    const v = await runJob("/api/search/raw", rawOpts.params(), jobProgress(rawStatus, "Searching raw data…"));
    jobOutcome(rawStatus, v);
    if (v.status === "done") {
      libraryOpen = null; // matches received: the library entries collapse
      ui.rowFilters = null; // and the new results start without filters
      saveUi();
      await loadState();
      await showRawSankey();
    }
  } catch (e) {
    rawStatus.replaceChildren(msg("error", e.message));
  } finally {
    setRunning(false);
  }
}

// ---------------------------------------------------------------------------
// Raw data results
// ---------------------------------------------------------------------------
const REMOVE_COLS = ["best_spectral_match", "lib_usi", "USI", "scan_id", "spectrum_id_int", "representative_spectrum_int",
  "spectrum_difference", "unique_spectra_in_mri", "Check LC peak", "mri", "mri_id_int"];

const PRESETS = [
  [["ATTRIBUTE_DatasetAccession", "UBERONBodyPartName", "NCBIDivision", "NCBITaxonomy"],
    "Understand biological distributions at a glance while not losing sight of the number of datasets confirming an observed pattern."],
  [["similar_library_spectra", "query_spectrum_id", "NCBIDivision", "NCBITaxonomy"],
    "Explore if matches to suspicious sample types are driven by different <em>query_spectrum_ids</em> than those for expected sample types."],
  [["inchikey_first_block", "Compound_Name", "UBERONBodyPartName", "NCBITaxonomy"],
    "After substructure or Tanimoto similarity searches, investigate if molecules differ by sample types."],
  // only for modification (analogue) searches: only they mark matches as Modified
  [["Delta Mass", "Modified", "UBERONBodyPartName", "DOIDCommonName"],
    "Explore if specific modifications differ by body part and disease (especially interesting for drugs)."],
];

// The results' first tab when several molecules or queries were searched: all
// their matches together, the molecule or query first.
const ALL_TAB = "\u0001all";
const ALL_PRESETS = [
  [["query_name", "UBERONBodyPartName", "NCBIDivision", "NCBITaxonomy"],
    "Compare the molecules and queries at a glance: the body parts, divisions and organisms of the samples each of them matched."],
  ...PRESETS,
];

// "Remove selected rows" and "Keep only selected rows" of a molecule's results
// (`t`, its table), with the rows chosen in the table or by column value(s), for
// this molecule or all of them: when several molecules were searched.
function rowActions(tab, name, table, t) {
  // selection by column value(s); the values come from the server so they match its rules
  // (columns the table hides for having no values are not offered)
  const colSel = h("select", {}, ["None", ...table.columns.filter((c) => !t.hidden.includes(c))].map((c) => h("option", { value: c }, c)));
  const valSel = h("select", { multiple: true, disabled: true });
  const applyAll = h("input", { type: "checkbox", disabled: true });
  const updateApplyAll = () => {
    const use = colSel.value !== "None" && valSel.selectedOptions.length > 0;
    applyAll.disabled = !use;
    if (!use) applyAll.checked = false;
  };
  colSel.addEventListener("change", async () => {
    valSel.replaceChildren();
    valSel.disabled = true;
    SMA.refreshSelect(valSel);
    if (colSel.value !== "None") {
      const r = await api(`/api/results/values?name=${encodeURIComponent(name)}&col=${encodeURIComponent(colSel.value)}`);
      valSel.replaceChildren(...r.values.map((v) => h("option", { value: v }, v)));
      valSel.disabled = false;
      SMA.refreshSelect(valSel);
    }
    updateApplyAll();
  });
  valSel.addEventListener("change", updateApplyAll);
  tab.append(h("div", { class: "row" },
    h("div", { class: "col", style: "flex:2" }, h("label", { class: "field" }, "Column"), colSel),
    h("div", { class: "col", style: "flex:3" }, h("label", { class: "field" }, "Value(s)"), valSel),
    h("div", { class: "col", style: "flex:5" })));
  SMA.searchable(colSel, "Type to search columns…");
  SMA.searchable(valSel);
  const st = h("div");
  const act = (action) => {
    const vals = [...valSel.selectedOptions].map((o) => o.value);
    const byValue = colSel.value !== "None" && vals.length > 0;
    tableAction("/api/results/rows", {
      name, action, rows: byValue ? [] : t.selected(),
      column: byValue ? colSel.value : null, values: byValue ? vals : [], apply_all: byValue && applyAll.checked,
    }, st);
  };
  tab.append(h("div", { class: "btn-row" },
    h("button", { onclick: () => act("remove") }, "Remove selected rows"),
    h("button", { onclick: () => act("keep") }, "Keep only selected rows"),
    h("label", { class: "check", title: "Applies the column/value filter above to every molecule, not just this one. Only available when a column + value(s) are selected." },
      applyAll, "Apply to all molecules")), st);
}

function renderResultTab(tab, name, table, multi) {
  const n = nRows(table);
  tab.append(h("p", { html: md(`Retrieved **${n}** matching samples with ReDU metadata for **${name}**.`) }));
  if (!(table.columns.includes("mri_id_int") || table.columns.includes("mri")) || n === 0) {
    tab.append(msg("warning", "No ReDU metadata matches found."));
    return;
  }

  if (!ui.defaultSankeyVals) ui.defaultSankeyVals = PRESETS[0][0];
  const views = sankeyViews(tab, name, { name }, table, PRESETS, ui.defaultSankeyVals);

  const t = makeTable(tab, table, {
    selectable: multi, name: `${name}_raw_matches`,
    links: { best_spectral_match: "View MS/MS match", modification_site: "View Modification Site", "Check LC peak": "View LC peak" },
    hideEmpty: ["missing value"],
  });
  views.attach(t);

  // with several molecules: rows removed or kept for good, for all of them at once
  // too (with one, the diagram's filters above choose the rows shown)
  if (multi) rowActions(tab, name, table, t);
}

// The Sankey of the results tab shown being drawn (it waits for the server).
let resultsSankey = Promise.resolve();

// After a raw data search: that Sankey once drawn, its column choices at the top
// of the window (or what the results say instead of one).
async function showRawSankey() {
  await resultsSankey;
  const sec = $("results-section");
  const at = sec.querySelector(".sankey-cols") || sec;
  requestAnimationFrame(() => at.scrollIntoView({ block: "start" }));
}

// The filters on a results tab's rows (bars of its Sankey clicked), by the tab's
// key: [{column, values, exclude, others}] as /api/results/sankey and
// /api/table/* take them (`others`: made from the "others" bar, whose `values`
// are the bars beside it). They stay while the browser tab stays in the
// session, until the next raw data search.
function rowFiltersOf(key) {
  const f = ui.rowFilters;
  return f && f.sid === SMA.sid && Array.isArray(f.tabs[key]) ? f.tabs[key] : [];
}

function setRowFilters(key, list) {
  if (!ui.rowFilters || ui.rowFilters.sid !== SMA.sid) ui.rowFilters = { sid: SMA.sid, tabs: {} };
  if (list.length) ui.rowFilters.tabs[key] = list;
  else delete ui.rowFilters.tabs[key];
  saveUi();
}

// Whether two filters are the same.
function sameFilter(a, b) {
  return a.column === b.column && !!a.exclude === !!b.exclude && !!a.others === !!b.others &&
    a.values.length === b.values.length && a.values.every((v) => b.values.includes(v));
}

// The filter that leaves out what `f` keeps, and the other way round.
const negated = (f) => Object.assign({}, f, { exclude: !f.exclude });

// Whether a filter leaves out the bar clicked (a double click), rather than
// keeping only its rows: for "others" that keeps the values beside it.
const leavesOut = (f) => !!f.exclude !== !!f.others;

// `list` with the filter `f` added. Values kept replace the column's other
// filters, which they imply; "others" kept again leaves out the values it
// stood beside both times (one filter); a value left out replaces keeping
// only that value (a bar clicked, then double-clicked).
function withFilter(list, f) {
  if (list.some((g) => sameFilter(g, f))) return list; // there already
  const col = (g) => g.column === f.column;
  let merged = f;
  let replaces;
  if (!f.exclude) {
    replaces = col;
  } else if (f.others) {
    if (list.some((g) => col(g) && !g.exclude)) return list; // the column keeps some values: no "others" to click
    const before = list.filter((g) => col(g) && g.others && g.exclude);
    merged = Object.assign({}, f, { values: [...new Set(before.flatMap((g) => g.values).concat(f.values))] });
    replaces = (g) => col(g) && g.others && g.exclude;
  } else {
    replaces = (g) => sameFilter(g, negated(f));
  }
  const out = [];
  let placed = false;
  for (const g of list) {
    if (!replaces(g)) out.push(g);
    else if (!placed) { out.push(merged); placed = true; }
  }
  if (!placed) out.push(merged);
  return out;
}

// Plotly lets the mouse drag a Sankey's bars, and a bar it has started to drag
// gets no click (it moves the bar's element on top on the press). Here a press
// on a bar starts the drag only once the mouse moves: a bar clicked is a click
// (plotly_click), pressed and moved it is dragged.
function clickableBars(plotEl) {
  let press = null; // where the mouse went down on a bar
  let replaying = false;
  const stop = () => {
    press = null;
    window.removeEventListener("mousemove", moved, true);
    window.removeEventListener("mouseup", stop, true);
  };
  const moved = (e) => {
    if (Math.hypot(e.clientX - press.x, e.clientY - press.y) <= 4) return;
    const { target, init } = press;
    stop();
    replaying = true; // the press again, for Plotly's drag
    try { target.dispatchEvent(new MouseEvent("mousedown", init)); } finally { replaying = false; }
  };
  plotEl.addEventListener("mousedown", (e) => {
    if (replaying || e.button !== 0 || !(e.target instanceof Element) || !e.target.closest(".sankey-node")) return;
    e.stopPropagation();
    e.preventDefault(); // no text selected meanwhile
    if (press) stop();
    press = {
      x: e.clientX, y: e.clientY, target: e.target,
      init: { bubbles: true, cancelable: true, view: window, button: 0, buttons: 1, clientX: e.clientX, clientY: e.clientY,
        screenX: e.screenX, screenY: e.screenY, shiftKey: e.shiftKey, ctrlKey: e.ctrlKey, altKey: e.altKey, metaKey: e.metaKey },
    };
    window.addEventListener("mousemove", moved, true);
    window.addEventListener("mouseup", stop, true);
  }, true);
}

// The clicks on a Sankey's bars (its plot `plotEl`, made clickable by
// clickableBars) as filters: a bar clicked keeps only its rows ("others": those
// of none of the other bars of its column), double-clicked leaves them out. A
// click waits DOUBLE_MS for a second one; a second one coming later (the diagram
// drawn again by then) turns the filter of the first into its opposite.
// `drawn()`: the plot's columns and bars ({cols, node}), or null; `add(f)`: a
// filter made. The clicks under way are kept by `key`, so that a diagram drawn
// anew in another element (the library's, after each filter) goes on with them.
// Returns the handler of the plot's plotly_click.
const DOUBLE_MS = 300;
const barClickState = {};
function barClicks(plotEl, key, drawn, add) {
  // pending: the first click of a double click maybe, {f, timer}; kept: the
  // filter a click made last, and when
  const st = barClickState[key] || (barClickState[key] = { pending: null, kept: null });
  let clicks = 0; // the count of the click under way (its event's detail)
  plotEl.addEventListener("click", (e) => {
    clicks = e.detail;
    if (e.detail !== 2) return;
    if (st.pending) {
      clearTimeout(st.pending.timer);
      const f = st.pending.f;
      st.pending = null;
      add(negated(f));
    } else if (st.kept && Date.now() - st.kept.at < 1500) {
      const f = st.kept.f;
      st.kept = null;
      add(negated(f)); // in its place
    }
  }, true);
  return (ev) => {
    const pt = ev && ev.points && ev.points[0];
    const d = drawn();
    if (!d || !pt || pt.sourceLinks === undefined || clicks > 1) return; // a flow, or a double click's second click
    const { cols, node } = d;
    const c = node.customdata[pt.pointNumber];
    const label = node.label[pt.pointNumber];
    if (cols[c] === undefined || label === undefined) return;
    const f = label === "others"
      ? { column: cols[c], values: node.label.filter((l, j) => node.customdata[j] === c && l !== "others"), exclude: true, others: true }
      : { column: cols[c], values: [label], exclude: false };
    if (st.pending) { // another bar clicked before: its click counts
      clearTimeout(st.pending.timer);
      add(st.pending.f);
    }
    st.pending = {
      f,
      timer: setTimeout(() => {
        st.pending = null;
        st.kept = { f, at: Date.now() };
        add(f);
      }, DOUBLE_MS),
    };
  };
}

// A filter as a chip: its column and the label of the bar clicked ("not" before
// it where the bar's rows are left out, the chip red), and an × that removes it.
function filterChip(f, remove) {
  const not = leavesOut(f);
  const value = `${not ? "not " : ""}${f.others ? "others" : f.values.join(", ")}`;
  const said = f.others ? `${f.column}: ${f.exclude ? "none" : "one"} of ${f.values.join(", ")}` : `${f.column}: ${value}`;
  return h("span", { class: `row-filter${not ? " not" : ""}`, title: said },
    h("span", { class: "row-filter-text" }, h("span", { class: "row-filter-col" }, `${f.column}: `), value),
    h("button", { type: "button", class: "row-filter-x", title: "Remove this filter", "aria-label": `Remove the filter ${said}`, onclick: remove }, "×"));
}

// A results tab's Sankey: the suggested views (`presets` whose columns it offers),
// a choice of four columns, the filters on its rows and the plot. It offers the
// columns in which some row has a value (where every row says "missing value"
// there is nothing to show), of the rows the filters keep while there are any.
// A bar clicked adds a filter (a chip above the plot, whose × removes it): the
// plot, and the table given to attach(), show only the rows every filter keeps;
// a choice of other columns keeps them. `key` keeps
// the choice (`defaults` before there is one) and the filters; `req` says whose
// matches /api/results/sankey draws.
function sankeyViews(tab, key, req, table, presets, defaults) {
  const empty = new Set(SMA.emptyColumns(table));
  const options = table.columns.filter((c) => !REMOVE_COLS.includes(c) && !empty.has(c));
  // a choice with each column not offered replaced by the first one offered and not chosen yet
  const fit = (vals) => {
    const out = vals.map((v) => (options.includes(v) ? v : null));
    out.forEach((v, i) => { if (v === null) out[i] = options.find((o) => !out.includes(o)) || options[0]; });
    return out;
  };
  ui.sankeyCols[key] = fit(ui.sankeyCols[key] || defaults);
  saveUi();

  tab.append(h("h5", {}, "Suggested views"));
  const presetBox = h("div", { class: "presetbox" });
  const selects = [];
  // the columns offered: those of the table with a value, or while filters are on,
  // those of them the rows kept have a value in (the server says which have none,
  // /api/table/match). A box keeps the column chosen in it in its list.
  let offered = options;
  const fill = (s, i) => {
    const cur = ui.sankeyCols[key][i];
    s.replaceChildren(...options.filter((o) => o === cur || offered.includes(o))
      .map((o) => h("option", { value: o, selected: o === cur }, o)));
    SMA.refreshSelect(s);
  };
  const offer = (none) => {
    const next = options.filter((o) => !none.includes(o));
    if (next.join("\n") === offered.join("\n")) return;
    offered = next;
    selects.forEach(fill);
  };
  const plotEl = h("div", { class: "plot" });
  clickableBars(plotEl);
  const plotMsg = h("div");
  const filterBar = h("div", { class: "row-filters" });
  const fileName = req.all ? "all" : req.name;
  // the table the filters are on, as /api/table/match names it
  const at = req.all ? { kind: "all", name: "" } : { kind: "raw", name: req.name };
  let rows = null;  // the table showing the rows (attach)
  let drawn = null; // the plot's columns and bars
  let drawing = 0, matching = 0; // the last asked for: an earlier answer coming later is dropped
  const drawSankey = async () => {
    const cols = ui.sankeyCols[key].slice();
    const filters = rowFiltersOf(key);
    const ask = ++drawing;
    plotMsg.replaceChildren();
    if (new Set(cols).size !== 4) {
      Plotly.purge(plotEl);
      drawn = null;
      plotMsg.append(msg("warning", "Warning: Some selected columns have the same value."));
      return;
    }
    try {
      const fig = await api("/api/results/sankey", { body: Object.assign({}, req, { cols, filters }) });
      if (ask !== drawing) return;
      if (fig.kept === 0) {
        Plotly.purge(plotEl);
        drawn = null;
        plotMsg.append(msg("info", "No rows pass these filters."));
        return;
      }
      drawn = { cols, node: fig.data[0].node };
      plot(plotEl, fig, `sankey_${fileName}_${cols.join("-")}${filters.length ? "_filtered" : ""}`);
      if (plotEl.removeAllListeners) plotEl.removeAllListeners("plotly_click");
      plotEl.on("plotly_click", barClicked);
    } catch (e) { if (ask === drawing) plotMsg.append(msg("error", e.message)); }
  };
  const add = (f) => {
    const list = withFilter(rowFiltersOf(key), f);
    if (list !== rowFiltersOf(key)) setFilters(list);
  };
  const barClicked = barClicks(plotEl, `raw:${key}`, () => drawn, add);
  const setFilters = (list) => {
    setRowFilters(key, list);
    showFilters();
    drawSankey();
  };
  // the filters as chips above the plot and how many rows they keep; the table
  // shows those rows
  const showFilters = async () => {
    const list = rowFiltersOf(key);
    const ask = ++matching;
    if (!list.length) {
      filterBar.replaceChildren(h("span", { class: "small muted" }, "Click a bar of the diagram to show only its rows, double-click it to leave them out."));
      if (rows) rows.filterRows([]);
      offer([]);
      return;
    }
    const count = h("span", { class: "small muted" });
    filterBar.replaceChildren(...list.map((f, i) => filterChip(f, () => setFilters(list.filter((g, k) => k !== i)))), count);
    if (list.length > 1) {
      filterBar.append(h("button", { type: "button", class: "row-filters-clear", onclick: () => setFilters([]) }, "Remove all"));
    }
    try {
      const r = await api("/api/table/match", { body: Object.assign({}, at, { filters: list, index: !table.paged }) });
      if (ask !== matching) return;
      count.textContent = `${r.kept.toLocaleString("en-US")} of ${r.total.toLocaleString("en-US")} rows`;
      if (rows) rows.filterRows(list, r.index);
      offer(r.kept ? r.empty_columns || [] : []); // with no row kept, there is nothing to tell
    } catch (e) {
      if (ask === matching) count.replaceChildren(msg("error", e.message));
    }
  };
  // a view only where its columns are offered (Modified: modification searches;
  // spectra and molecule names: not for a MassQL query's scans)
  for (const [vals, sub] of presets.filter(([vals]) => vals.every((v) => options.includes(v)))) {
    presetBox.append(h("div", { class: "preset-row" },
      h("div", { class: "preset-text" }, h("span", { class: "preset-title" }, vals.join(" → ")), h("span", { class: "preset-sub", html: sub })),
      h("button", { type: "button", onclick: () => {
        ui.sankeyCols[key] = fit(vals); saveUi();
        selects.forEach(fill);
        drawSankey();
      } }, "Apply")));
  }
  tab.append(presetBox);
  const selRow = h("div", { class: "row sankey-cols" });
  for (let i = 0; i < 4; i++) {
    const s = h("select", { onchange: () => {
      const was = ui.sankeyCols[key][i];
      ui.sankeyCols[key][i] = s.value; saveUi(); drawSankey();
      // the column left, when the filters do not offer it, leaves the list (once
      // the box has closed)
      if (!offered.includes(was)) setTimeout(() => fill(s, i), 0);
    } });
    selects.push(s);
    fill(s, i);
    selRow.append(h("div", { class: "col" }, h("label", { class: "field" }, `Column ${i + 1}`), s));
  }
  tab.append(selRow, filterBar, plotMsg, plotEl);
  selects.forEach((s) => SMA.searchable(s, "Type to search columns…"));
  showFilters();
  resultsSankey = drawSankey();
  return {
    // the table of the rows: it shows those the filters keep
    attach(t) {
      rows = t;
      const list = rowFiltersOf(key);
      if (list.length) t.filterRows(list); // a table in pages asks for its first page with them
    },
  };
}

// The first tab when several molecules or queries were searched: their matches
// together, a row per sample and molecule or query (`query_name`).
function renderAllTab(tab, table, k) {
  const [what, one] = { all: ["queries", "query"], some: ["molecules and queries", "molecule or query"] }[state.massql] || ["molecules", "molecule"];
  tab.append(h("p", { html: md(`**${nRows(table)}** matching samples with ReDU metadata of all ${k} ${what} together. ` +
    `A sample that several of them matched has a row for each; the column query_name gives the ${one} of a row.`) }));
  const views = sankeyViews(tab, ALL_TAB, { all: true }, table, ALL_PRESETS, ALL_PRESETS[0][0]);
  views.attach(makeTable(tab, table, {
    name: "all_raw_matches",
    links: { best_spectral_match: "View MS/MS match", modification_site: "View Modification Site", "Check LC peak": "View LC peak" },
    hideEmpty: ["missing value"],
  }));
}

// Outcome of "Remove molecules without raw data matches"; outlives re-renders.
const pruneStatus = h("div");

async function removeUnmatched(n) {
  const s = n === 1 ? "" : "s";
  if (!confirm(`Remove ${n} molecule${s} without raw data matches from the library entries and the raw data results?`)) return;
  pruneStatus.replaceChildren(spinner("Removing…"));
  try {
    const r = await api("/api/results/remove-unmatched", { body: {} });
    pruneStatus.replaceChildren(msg("success", `Removed ${r.removed} molecule${r.removed === 1 ? "" : "s"} without raw data matches.`));
    await loadState();
  } catch (e) {
    pruneStatus.replaceChildren(msg("error", e.message));
  }
}

function renderResults() {
  const sec = $("results-section");
  sec.replaceChildren();
  if (!state || !state.raw_results || !state.groups.length) return;
  const results = state.raw_results;
  if (!results.some((r) => nRows(r.table) > 0)) {
    sec.append(msg("warning", "No raw data matches found. Please try a different query structure or adjust your search parameters."));
    return;
  }
  const body = h("div", { class: "body" }, h("h3", {}, "Metabolomics Raw Data Matches"));
  sec.append(h("details", { class: "expander", open: true }, h("summary", {}, "Metabolomics Raw Data Matches"), body));
  const nUnmatched = state.unmatched_molecules || 0;
  if (nUnmatched > 0) {
    const s = nUnmatched === 1 ? "" : "s";
    body.append(h("div", { class: "btn-row" },
      h("button", { type: "button", onclick: () => removeUnmatched(nUnmatched) }, `Remove the ${nUnmatched} molecule${s} without raw data matches`),
      h("span", { class: "small muted" }, "from the library entries and from the results below")));
  }
  body.append(pruneStatus);
  const items = results.map((r) => ({ key: r.name, label: r.name, render: (tab) => renderResultTab(tab, r.name, r.table, results.length > 1) }));
  const withRows = results.filter((r) => nRows(r.table) > 0).length;
  if (state.all_results && withRows > 1) {
    items.unshift({ key: ALL_TAB, label: "Consensus", render: (tab) => renderAllTab(tab, state.all_results, withRows) });
  }
  tabs(body, "results", items);
}

// ---------------------------------------------------------------------------
// boot
// ---------------------------------------------------------------------------
// The page from the server's state. Its sections are built anew, so the page
// keeps its height until they are (the results' Sankey waits for the server):
// what is on screen stays there, instead of the window jumping to whatever was
// left at its place while they were empty.
async function loadState() {
  state = await api("/api/state");
  const main = $("main");
  main.style.minHeight = `${main.offsetHeight}px`;
  resultsSankey = Promise.resolve();
  try {
    renderAppendToggle();
    renderLibrary();
    renderRawPanel();
    renderResults();
  } finally {
    resultsSankey.then(() => requestAnimationFrame(() => { main.style.minHeight = ""; }));
  }
}

// ---------------------------------------------------------------------------
// The "AI" box (static/ai.js): what it may do here, which is what the visitor
// can: the settings marked data-ai, and these two buttons
// ---------------------------------------------------------------------------
function aiSurface() {
  return {
    page: "StructureMASST",
    about: "A matching sample is a raw data file, with its ReDU metadata, in which a spectrum matched. This page searches in two steps, each with its button. \"Get Available Spectra\" finds the library spectra of the input and shows them " +
      "(Available Library Entries); then \"Search Raw Data\" appears, with the raw data settings, and finds those spectra in public raw data: " +
      "the matching samples of each molecule, in Sankey diagrams and tables. What the input boxes hold is listed as Input_query, a batch " +
      "file's rows by their names. The LifeMASST, GeoMASST and DomainMASST pages (in the menu) " +
      "show this session's results on trees of life, on a map and on DomainMASST trees; they have AI boxes of their own.",
    examples: [
      "Where has caffeine been found? Use a tolerance of 10 ppm.",
      "Search the class Tropane alkaloids, with a minimum cosine of 0.8.",
      "Find modified forms of diclofenac: a FASST modification search for shifts up to 50 Da.",
    ],
    keys: ["search_type", "tanimoto_threshold", "fixed_formula", "allowed_element_difference", "add_to_existing",
      "mode", "min_score", "min_matching_peaks", "min_annotation_rank", "precursor_ppm", "score", "ignore_unmatched_peaks_of",
      "fragment_tolerance_da", "modification_search", "elimination_search", "addition_search", "modification_formula",
      "modification_mass_da", "max_modification_mass_da", "only_report_modified_if_unmodified_found", "unmodified_found_in_same"],
    batchDefault: "exact structure searches",
    notShown: "The raw data settings (mode and those after it) are shown once \"Get Available Spectra\" has found library spectra; " +
      "FASST's settings once mode is FASST; the modification search's once modification_search is on; tanimoto_threshold with search_type " +
      "tanimoto, fixed_formula and allowed_element_difference with substructure.",
    runners: {
      library: {
        label: "Get Available Spectra",
        doc: "the library search: finds the library spectra of what the input boxes or the batch file hold (it replaces the page's molecules " +
          "unless add_to_existing is on). The raw data settings appear after it.",
        button: () => $("get-spectra"), status: () => $("library-status"), run: getSpectra,
      },
      raw: {
        label: "Search Raw Data",
        doc: "the raw data search: finds the spectra of the page's molecules in public raw data, with the raw data settings " +
          "(mode, minimum score and peaks, tolerance, modification search). It is shown once the library search has found spectra.",
        when: "it appears once the library search has found spectra",
        button: () => document.querySelector("#raw-section > .btn-row button"), status: () => rawStatus, run: searchRaw,
      },
    },
    summary: aiSummary,
  };
}

// Where a raw data result's matches are from, by a few metadata columns: the bars
// of its Sankey diagram (each column's most frequent values, "others" and
// "missing value", as /api/results/sankey draws them) with their samples, the 5
// largest of each, and its number of datasets. Asked once per result shown (or
// for all of them together: r null).
const AI_COLUMNS = [["SampleType", "NCBITaxonomy", "UBERONBodyPartName", "DOIDCommonName"],
  ["Country", "ENVOEnvironmentMaterial", "HealthStatus", "BiologicalSex"]];
const aiWhere = new WeakMap();
function aiBreakdown(r) {
  const key = r ? r.table : state.raw_results;
  if (!aiWhere.has(key)) {
    aiWhere.set(key, (async () => {
      const out = {};
      for (const cols of AI_COLUMNS) {
        const fig = await api("/api/results/sankey", { body: r ? { name: r.name, cols } : { all: true, cols } });
        const n = fig.data[0].node, l = fig.data[0].link;
        const into = n.label.map(() => 0), from = n.label.map(() => 0);
        l.source.forEach((src, i) => { from[src] += l.value[i]; into[l.target[i]] += l.value[i]; });
        cols.forEach((c, k) => {
          const bars = n.label.map((label, i) => [label, Math.max(into[i], from[i]), n.customdata[i]])
            .filter((b) => b[2] === k && b[1] > 0).sort((a, b) => b[1] - a[1]);
          const top = bars.slice(0, 5).map(([label, count]) => [label, count]);
          const rest = bars.slice(5).reduce((sum, b) => sum + b[1], 0);
          out[c] = rest ? top.concat([["(the other bars)", rest]]) : top;
        });
      }
      if (r) {
        try {
          const v = await api(`/api/results/values?name=${encodeURIComponent(r.name)}&col=ATTRIBUTE_DatasetAccession`);
          out.datasets = v.values.filter((x) => x && x !== "missing value").length;
        } catch (e) { /* left out */ }
      }
      return out;
    })().catch(() => null));
  }
  return aiWhere.get(key);
}

// The page's results, short, as the AI is told them: the library entries and the
// raw data search's matching samples, with where they are from.
async function aiSummary() {
  if (!state || !state.groups.length) return { library_entries: "none yet" };
  const short = (list) => (list.length > 40 ? list.slice(0, 40).concat([`… and ${list.length - 40} more`]) : list);
  const out = {
    library_entries: short(state.groups.map((g) => (massqlOf(g) !== null ? { name: g.name, massql_query: true }
      : Object.assign({ name: g.name, library_spectra: g.total_spectra, molecules: g.overview.rows.length },
        g.synthesis_aside ? { synthesis_spectra_set_aside: g.synthesis_aside } : {},
        g.filtered ? { spectra_left_out_by_diagram_filters: g.filtered } : {})))),
  };
  if (state.raw_results) {
    out.raw_data_search = {
      mode: state.raw_mode,
      matching_samples: short(state.raw_results.map((r) => ({ name: r.name, samples: nRows(r.table) }))),
    };
    if (state.unmatched_molecules) out.raw_data_search.molecules_without_matches = state.unmatched_molecules;
    const found = state.raw_results.filter((r) => nRows(r.table) > 0);
    if (found.length && found.length <= 3) {
      out.raw_data_search.where_the_samples_are_from = await Promise.all(found.map(async (r) => Object.assign({ name: r.name }, await aiBreakdown(r))));
    } else if (found.length) {
      out.raw_data_search.where_the_samples_of_all_together_are_from = await aiBreakdown(null);
    }
  }
  return out;
}

(async function init() {
  SMA.shell("/");
  await SMA.ensureSession();
  $("sid").textContent = SMA.sid;
  input = new StructureInput($("search-input"), "main", { mgf: true, batchBelowName: true });
  libOpts = new LibraryOptions($("search-options"), "main", input);
  $("get-spectra").addEventListener("click", getSpectra);
  if (typeof SearchAI === "object") SearchAI.attach(aiSurface());
  try { await loadState(); } catch (e) { $("library-status").replaceChildren(msg("error", e.message)); }
})();
