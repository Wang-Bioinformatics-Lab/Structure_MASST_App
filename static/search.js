// The StructureMASST search controls, shared by the StructureMASST, LifeMASST
// and GeoMASST pages (formerly structureMASST.py + bin/streamlit_search_ui.py).
// Every control keeps its state under a page prefix, so pages do not collide.
"use strict";

const SearchUI = (() => {
  const { api, h, msg, spinner, runJob, jobProgress, jobOutcome, makeTable } = SMA;

  function loadState(key, defaults) {
    let saved = {};
    try { saved = JSON.parse(sessionStorage.getItem(key) || "{}"); } catch (e) { /* ignore */ }
    return Object.assign({}, defaults, saved);
  }
  function saveState(key, st) {
    try { sessionStorage.setItem(key, JSON.stringify(st)); } catch (e) { /* ignore */ }
    SMA.syncUrl(); // the address bar mirrors the search settings
  }

  // Whether a link's settings are what this tab already has. Then the tab keeps
  // its state as it is (name suggestions, an open editor), so a refresh, whose
  // address mirrors the form, changes nothing.
  function sameSettings(a, b) {
    const norm = (o) => JSON.stringify(Object.entries(o || {})
      .filter(([, v]) => v !== null && v !== undefined && String(v) !== "")
      .map(([k, v]) => [k, String(v)]).sort());
    return norm(a) === norm(b);
  }

  // what a batch file may hold (GET /api/limits); the server checks it again
  let limitsPromise = null;
  function limits() {
    if (!limitsPromise) limitsPromise = api("/api/limits").catch(() => ({ batch_queries: 100, batch_mb: 10 }));
    return limitsPromise;
  }

  // the FASSTrecords release the server reads: {version, date, redu_date}
  let releasePromise = null;
  function release() {
    if (!releasePromise) releasePromise = api("/api/records").catch(() => ({}));
    return releasePromise;
  }

  // the class labels, and how many molecules a search for each finds (null when
  // the server cannot tell)
  let classesPromise = null;
  function classes() {
    if (!classesPromise) {
      classesPromise = api("/api/classes")
        .then((r) => ({ labels: r.classes || [], counts: Array.isArray(r.counts) ? r.counts : null }))
        .catch(() => ({ labels: [], counts: null }));
    }
    return classesPromise;
  }

  // how to write a MassQL query
  const MASSQL_DOCS = "https://mwang87.github.io/MassQueryLanguage_Documentation/";

  // The MassQL Compendium's queries of MS2 scans that FASST2 runs, by name
  // (static/massql_compendium.json, written by bin/update_massql_compendium.py):
  // each as the MassQL box holds it, its name in a first comment line.
  let compendiumPromise = null;
  function compendium() {
    if (!compendiumPromise) {
      compendiumPromise = fetch("/static/massql_compendium.json")
        .then((r) => (r.ok ? r.json() : null))
        .then((c) => {
          if (!c || !Array.isArray(c.queries)) return null;
          const offered = c.queries.filter((q) => q.fasst2 !== "refused")
            .map((q) => Object.assign({}, q, { text: `# ${q.name}\n${q.query}` }))
            .sort((a, b) => a.name.localeCompare(b.name, "en", { sensitivity: "base" }));
          return Object.assign({}, c, { offered });
        })
        .catch(() => null);
    }
    return compendiumPromise;
  }

  // what the compendium lists, and what it leaves out
  function compendiumHelp(c) {
    const refused = c.queries.filter((q) => q.fasst2 === "refused");
    const kinds = {};
    refused.forEach((q) => { const k = q.refused_kind || "for another reason"; kinds[k] = (kinds[k] || 0) + 1; });
    const why = Object.entries(kinds).sort((x, y) => y[1] - x[1]).map(([k, n]) => `${n} ${k}`).join(", ");
    const runs = c.fasst2 ? ` and that FASST2 runs (checked ${c.fasst2.checked})` : "";
    return `MassQL queries the community collected in the GNPS2 MassQL Compendium (as of ${c.source.date}), each with its ` +
      `authors in grey. Listed are those that use MS2 scans only (MS2PROD, MS2NL and MS2PREC conditions, the precursor m/z ` +
      `the one MS1 value)${runs}. Of its ${c.entries} queries, ${c.left_out.length} use MS1 data or ion mobility` +
      (refused.length ? `, and FASST2 does not run ${refused.length} more: ${why}` : "") + ". " +
      "Picking one puts it into the box below, named after it, where it can be changed before searching. " +
      "A query of several (joined with |||) finds what any of them finds.";
  }

  // who wrote the query in the box, and what it is for
  function compendiumAbout(q, c) {
    const said = /[.!?]$/.test(q.description) ? q.description : `${q.description}.`;
    const out = [h("a", { href: c.source.url, target: "_blank", rel: "noopener" }, "MassQL Compendium"),
      q.by ? ` query by ${q.by}: ` : " query: ", said];
    if (q.rules > 1) out.push(` Its ${q.rules} queries, joined with |||, run one after the other, and the scans any of them matches are its results.`);
    if (q.example && /^https?:\/\//i.test(q.example)) out.push(" ", h("a", { href: q.example, target: "_blank", rel: "noopener" }, "Example analysis"));
    return out;
  }

  // -------------------------------------------------------------------------
  // Name | SMILES/SMARTS | Class label | USI, batch file, structure preview/editor
  // -------------------------------------------------------------------------
  // A mouse button that is down: the page must not move under it, or the click it
  // is making lands beside the button and is lost. Leaving an input box by
  // pressing "Run…" changes the input (a name starts its PubChem lookup), so what
  // that shows waits for the release, and for the click that follows it.
  let pressed = false;
  addEventListener("pointerdown", () => { pressed = true; }, true);
  addEventListener("pointerup", () => { pressed = false; }, true);
  addEventListener("pointercancel", () => { pressed = false; }, true);
  const released = () => new Promise((resolve) => {
    const later = () => setTimeout(resolve, 0); // after the click, which comes with the release
    if (!pressed) { later(); return; }
    let timer = null;
    const go = () => {
      clearTimeout(timer);
      removeEventListener("pointerup", go, true);
      removeEventListener("pointercancel", go, true);
      pressed = false;
      later();
    };
    addEventListener("pointerup", go, true);
    addEventListener("pointercancel", go, true);
    timer = setTimeout(go, 2000); // a release this page did not see (outside the window)
  });

  // -------------------------------------------------------------------------
  // A pasted spectrum (src/spectrum.rs reads it)
  // -------------------------------------------------------------------------
  const SPECTRUM_FORMATS = "One peak per line, its m/z and intensity separated by a space, tab, comma or semicolon " +
    "(other columns and lines that do not begin with a number are left aside), or m/z:intensity pairs (MS-DIAL, MoNA), " +
    "[[m/z, intensity], …] (GNPS) or one spectrum of an MGF or MSP file, whose PEPMASS or PrecursorMZ is searched " +
    "when no precursor m/z is entered. Its NAME, or a first line '# name', names the spectrum.";
  // the longest peak list the address bar mirrors (SMA.syncUrl)
  const SPECTRUM_IN_LINK = 8000;

  const fmtMz = (v) => String(Math.round(v * 10000) / 10000);

  // What the preview shows: the spectrum's name, peaks and precursor m/z, a stick
  // plot of its peaks, and what keeps it from being searched.
  function spectrumPreviewParts(r) {
    const peaks = r.peaks || [];
    const out = [];
    if (peaks.length) {
      const n = peaks.length;
      const range = n > 1 ? `, m/z ${fmtMz(peaks[0][0])} to ${fmtMz(peaks[n - 1][0])}` : `, m/z ${fmtMz(peaks[0][0])}`;
      const prec = r.precursor_mz !== null && r.precursor_mz !== undefined
        ? `; precursor m/z ${fmtMz(r.precursor_mz)}${r.precursor_from === "text" ? " (from the pasted text)" : ""}` : "";
      const name = r.name ? `**${r.name}**: ` : "";
      out.push(h("div", { class: "small", html: SMA.md(`${name}${n} peak${n === 1 ? "" : "s"}${range}${prec}`) }));
      const marked = [r.precursor_mz, r.text_precursor_mz].find((v) => v !== null && v !== undefined);
      out.push(spectrumPlot(peaks, marked === undefined ? null : marked));
    }
    if (r.problem) out.push(msg("warning", r.problem));
    const notes = [];
    if (r.unread) notes.push(`${r.unread} line${r.unread === 1 ? " that begins" : "s that begin"} with a number could not be read as a peak.`);
    if (r.empty) notes.push(`${r.empty} peak${r.empty === 1 ? "" : "s"} with an intensity or m/z of 0 ${r.empty === 1 ? "was" : "were"} left out.`);
    if (r.precursor_from === "typed" && r.text_precursor_mz !== null && r.text_precursor_mz !== undefined &&
        Math.abs(r.text_precursor_mz - r.precursor_mz) > 0.001) {
      notes.push(`The pasted text gives precursor m/z ${fmtMz(r.text_precursor_mz)}; the one entered, ${fmtMz(r.precursor_mz)}, is searched.`);
    }
    if (peaks.length && peaks.length < 5 && !r.problem) {
      notes.push(`A match needs at least the Minimum Matching Peaks of the search (5 by default), and the spectrum has ${peaks.length}.`);
    }
    if (notes.length) out.push(msg("info", notes.join(" ")));
    return out;
  }

  // The peaks as a stick plot: relative intensity over m/z, every peak drawn, the
  // precursor m/z marked. Hovering a peak gives its m/z and intensity.
  function spectrumPlot(peaks, precursor) {
    const NS = "http://www.w3.org/2000/svg";
    const el = (tag, attrs, ...kids) => {
      const e = document.createElementNS(NS, tag);
      for (const [k, v] of Object.entries(attrs || {})) e.setAttribute(k, String(v));
      kids.forEach((c) => e.append(c));
      return e;
    };
    const W = 640, H = 180, L = 44, R = 14, T = 24, B = 30;
    const hasPrec = Number.isFinite(precursor);
    const mzs = peaks.map((p) => p[0]);
    const lo0 = Math.min(...mzs, hasPrec ? precursor : Infinity);
    const hi0 = Math.max(...mzs, hasPrec ? precursor : -Infinity);
    const pad = Math.max((hi0 - lo0) * 0.04, 1);
    const lo = Math.max(0, lo0 - pad), hi = hi0 + pad;
    const top = Math.max(...peaks.map((p) => p[1]));
    const x = (mz) => L + ((mz - lo) / (hi - lo)) * (W - L - R);
    const y = (rel) => H - B - rel * (H - T - B);
    const svg = el("svg", { class: "spectrum-plot", viewBox: `0 0 ${W} ${H}`, role: "img",
      "aria-label": `Pasted spectrum: ${peaks.length} peaks, relative intensity over m/z` });
    // gridlines and the intensity axis (0, 50 and 100 % of the highest peak)
    for (const rel of [0, 0.5, 1]) {
      svg.append(el("line", { x1: L, x2: W - R, y1: y(rel), y2: y(rel), class: rel ? "grid" : "axis" }));
      svg.append(el("text", { x: L - 6, y: y(rel) + 4, "text-anchor": "end", class: "tick" }, `${rel * 100}%`));
    }
    // m/z ticks at round steps
    const raw = (hi - lo) / 6;
    const mag = 10 ** Math.floor(Math.log10(raw));
    const step = [1, 2, 5, 10].map((f) => f * mag).find((s) => s >= raw);
    for (let t = Math.ceil(lo / step) * step; t <= hi; t += step) {
      svg.append(el("text", { x: x(t), y: H - B + 16, "text-anchor": "middle", class: "tick" }, fmtMz(t)));
    }
    svg.append(el("text", { x: W - R, y: H - 2, "text-anchor": "end", class: "tick" }, "m/z"));
    if (hasPrec) {
      const px = x(precursor);
      svg.append(el("line", { x1: px, x2: px, y1: T - 8, y2: H - B, class: "precursor" }));
      const right = px > W - 150;
      svg.append(el("text", { x: right ? px - 4 : px + 4, y: T - 10, "text-anchor": right ? "end" : "start", class: "tick" },
        `precursor ${fmtMz(precursor)}`));
    }
    for (const [mz, int] of peaks) {
      const px = x(mz), py = y(int / top);
      svg.append(el("g", { class: "peak" },
        el("title", {}, `m/z ${fmtMz(mz)}: ${Math.round((int / top) * 1000) / 10}% (intensity ${int.toLocaleString("en-US")})`),
        el("line", { x1: px, x2: px, y1: H - B, y2: py, class: "stick" }),
        el("line", { x1: px, x2: px, y1: H - B, y2: Math.min(py, H - B - 6), class: "hit" })));
    }
    return h("div", { class: "spectrum-plot-box" }, svg);
  }

  class StructureInput {
    constructor(container, prefix, opts = {}) {
      this.prefix = prefix;
      this.opts = Object.assign({ mgf: false, batchBelowName: false }, opts);
      this.key = `sm_input_${prefix}`;
      this.st = loadState(this.key, {
        nameQuery: "", lastFetched: null, suggestions: [], nameChoice: null, nameWarning: null,
        smiles: "", newSmiles: "", editorOpen: false, classLabel: "", usi: "", massql: "", spectrum: "", precursorMz: "",
      });
      this.file = null;
      this.type = null; // smiles | smarts | Invalid | class_label | usi | spectrum | massql | null
      this.listeners = [];
      this.lookup = null; // the name lookup under way (track)
      const link = SMA.linkParams("input");
      if (link && !sameSettings(link, this.urlParams())) this.fromLink(link);
      this.render(container);
      SMA.trackUrl("input", () => this.urlParams());
      if (this.lookUpName) this.onName(); // a link with only a name: look it up as if typed
    }

    save() { saveState(this.key, this.st); }

    // A link's ?usi= / ?spectrum= (with ?pmz=) / ?massql= / ?smiles= (with ?name=
    // when it came from a name search) / ?class= / ?name= replaces this tab's input.
    fromLink(p) {
      if (!p) return;
      const v = (k) => String(p[k] || "").trim();
      Object.assign(this.st, { nameQuery: "", lastFetched: null, suggestions: [], nameChoice: null, nameWarning: null,
        smiles: "", newSmiles: "", editorOpen: false, classLabel: "", usi: "", massql: "", spectrum: "", precursorMz: "" });
      if (v("usi")) this.st.usi = v("usi");
      else if (v("spectrum")) Object.assign(this.st, { spectrum: v("spectrum"), precursorMz: v("pmz") });
      else if (v("massql")) this.st.massql = v("massql");
      else if (v("smiles")) Object.assign(this.st, { smiles: v("smiles"), nameQuery: v("name") });
      else if (v("class")) this.st.classLabel = v("class");
      else if (v("name")) { this.st.nameQuery = v("name"); this.lookUpName = true; }
      this.save();
    }

    urlParams() {
      const s = this.st;
      if (s.usi) return { usi: s.usi };
      // a long peak list stays out of the address (the tab keeps it)
      if (s.spectrum) return s.spectrum.length <= SPECTRUM_IN_LINK ? { spectrum: s.spectrum, pmz: s.precursorMz } : {};
      if (s.massql) return { massql: s.massql };
      if (s.classLabel) return { class: s.classLabel };
      return { name: s.nameQuery, smiles: s.smiles.trim() ? this.effective() : "" };
    }
    onChange(fn) { this.listeners.push(fn); }
    emit() { this.listeners.forEach((fn) => fn(this.type)); }
    effective() { return (this.st.newSmiles || this.st.smiles || "").trim(); }

    // The search input sent to the server (see workflows::SearchInput).
    input() {
      const spectrum = this.st.spectrum.trim();
      return {
        usi: this.st.usi.trim(),
        spectrum,
        precursor_mz: spectrum ? this.st.precursorMz.trim() : "",
        massql: this.st.massql.trim(),
        smiles: this.st.smiles.trim() ? this.effective() : "",
        class_label: this.st.classLabel,
        name_query: this.st.nameQuery,
      };
    }
    hasInput() {
      const i = this.input();
      return !!(i.usi || i.spectrum || i.massql || i.smiles || i.class_label || i.name_query.trim() || this.file);
    }

    render(container) {
      const p = this.prefix;
      const id = (s) => `${p}${s}`;
      const nameInput = h("input", { type: "text", id: id("name"), placeholder: "e.g., diazepam, caffeine, etc.", autocomplete: "off" });
      const nameSuggest = h("div", { class: "hidden", style: "margin-top:0.5rem" },
        h("label", { class: "field" }, "Suggestions"), h("select", { id: id("choice") }));
      const nameStatus = h("div");
      const smilesInput = h("input", { type: "text", id: id("smiles"), placeholder: "Enter SMILES or SMARTS", autocomplete: "off", spellcheck: "false" });
      const classSel = h("select", { id: id("class") }, h("option", { value: "" }, ""));
      const usiInput = h("input", { type: "text", id: id("usi"), placeholder: "mzspec:...", autocomplete: "off", spellcheck: "false" });
      // MassQL: a box like the others, one line high; clicked, it opens over the
      // row of boxes, as wide as the row, with the compendium's queries to pick from
      const massqlHint = { closed: "Write a query…",
        open: "QUERY scaninfo(MS2DATA) WHERE MS2PREC=195.0877:TOLERANCEMZ=0.01 AND MS2PROD=138.0662:TOLERANCEMZ=0.01" };
      const massqlInput = h("textarea", { id: id("massql"), class: "code", rows: 1, autocomplete: "off", spellcheck: "false",
        placeholder: massqlHint.closed });
      const compSel = h("select", { id: id("compendium"), "aria-label": "MassQL Compendium query" }, h("option", { value: "" }, ""));
      const compHelp = h("span", { class: "help", title: "The GNPS2 MassQL Compendium's queries of MS2 scans." }, " ⓘ");
      const compPick = h("div", { class: "massql-pick hidden" }, compSel, compHelp);
      const compAbout = h("div", { class: "small muted massql-about" });
      // the MassQL documentation, on the compendium's line (there also without it)
      const massqlDocs = h("a", { class: "massql-docs", href: MASSQL_DOCS, target: "_blank", rel: "noopener" }, "MassQL documentation");
      const massqlPop = h("div", { class: "massql-pop" }, massqlInput,
        h("div", { class: "massql-more" }, h("div", { class: "massql-tools" }, compPick, massqlDocs), compAbout));
      const massqlBox = h("div", { class: "massql-box" }, massqlPop);
      // a pasted spectrum: a box like the others, one line high; clicked, it opens
      // over its neighbours, the precursor m/z under the peaks
      const spectrumHint = { closed: "Paste peaks…", open: "138.0662 100\n110.0713 12.5\n…" };
      const spectrumInput = h("textarea", { id: id("spectrum"), class: "code", rows: 1, autocomplete: "off", spellcheck: "false",
        placeholder: spectrumHint.closed });
      const pmzInput = h("input", { type: "text", id: id("pmz"), inputmode: "decimal", autocomplete: "off", spellcheck: "false",
        placeholder: "e.g., 195.0877" });
      const spectrumPop = h("div", { class: "spectrum-pop" }, spectrumInput,
        h("div", { class: "spectrum-more" },
          h("label", { class: "field", for: id("pmz") }, "Precursor m/z"), pmzInput,
          h("p", { class: "small muted" }, SPECTRUM_FORMATS)));
      const spectrumBox = h("div", { class: "spectrum-box" }, spectrumPop);
      const fileInput = h("input", { type: "file", accept: this.opts.mgf ? ".csv,.mgf,text/csv" : ".csv,text/csv" });
      const fileName = h("div", { class: "small muted", style: "margin-top:0.4rem" });
      // examples of the batch files the page takes (static/examples), what each
      // holds on hover; the limits on hover of ⓘ. USIs and MassQL queries go to
      // FASST, which the StructureMASST page (the one taking MGF files) switches
      // to by itself, so their example is offered there.
      const example = (file, label, about) => h("a", { href: `/static/examples/${file}`, download: file, title: about }, label);
      const examples = [
        example("structuremasst_batch_example.csv", "structures (CSV)",
          "Molecules and families of molecules from drugs, microbes, algae, fungi, plants and industry, " +
          "with each kind of library search: exact, Tanimoto similarity, substructure (a SMARTS pattern, " +
          "allowed element differences, a fixed formula) and class."),
        this.opts.mgf ? example("structuremasst_batch_example_usi_massql.csv", "USIs and MassQL queries (CSV)",
          "A library spectrum and a raw data scan by their USIs, and two MassQL queries from the MassQL Compendium; " +
          "searched with FASST.") : null,
        this.opts.mgf ? example("structuremasst_batch_example.mgf", "spectra (MGF)",
          "Eight library spectra of seven molecules in both ion modes; spectra with the same NAME are searched as one molecule.") : null,
      ].filter(Boolean).flatMap((a, i) => (i ? [" · ", a] : [a]));
      const limitHelp = h("span", { class: "help" }, " ⓘ");
      limits().then((l) => {
        limitHelp.title = `Up to ${l.batch_queries} ${this.opts.mgf ? "molecules or spectra" : "molecules"} and ${l.batch_mb} MB per file; for more, reach out to us to run it locally.`;
      });
      // what a CSV row holds (csv_query_table): rows without a searchtype are exact
      // searches on the StructureMASST page and of the type chosen on the others
      const csvHelp = "Each CSV row has a name and a query: a SMILES, SMARTS or class label" +
        (this.opts.mgf ? ", a USI or a MassQL query" : " (a USI or a MassQL query with FASST, under Advanced search options)") +
        ". Optional columns: type (class_label for a class label), searchtype (exact, substructure or tanimoto; " +
        (this.opts.mgf ? "exact" : "the search type chosen") + " when left out), and formula and allowed_elements for substructure searches.";
      const pop = h("div", { class: this.opts.batchBelowName ? "popover-body left hidden" : "popover-body hidden" },
        h("p", { class: "small", style: "margin-top:0" }, "Download an example: ", examples, limitHelp),
        h("p", { class: "small muted" }, csvHelp),
        fileInput,
        h("div", { class: "btn-row" }, h("button", { type: "button", onclick: () => { this.file = null; fileInput.value = ""; fileName.textContent = ""; } }, "Remove file")));
      const batch = h("div", { style: this.opts.batchBelowName ? "margin-top:0.8rem" : "" },
        h("div", { class: "popover" }, h("button", { type: "button", onclick: () => pop.classList.toggle("hidden") }, "⬆ Add batch file"), pop),
        fileName);
      document.addEventListener("click", (e) => { if (!e.target.closest(".popover")) pop.classList.add("hidden"); });
      fileInput.addEventListener("change", async () => {
        const file = fileInput.files[0] || null;
        const l = await limits();
        if (file && file.size > l.batch_mb * 1024 * 1024) {
          // refused here, before it is uploaded
          this.file = null;
          fileInput.value = "";
          fileName.replaceChildren(msg("error", `${file.name} is ${(file.size / 1024 / 1024).toFixed(1)} MB; batch files can be at most ${l.batch_mb} MB.`));
          return;
        }
        this.file = file;
        fileName.replaceChildren(this.file ? `Batch file: ${this.file.name}` : "");
        if (this.file) pop.classList.add("hidden"); // do not leave it covering the search button
      });

      const col = (...c) => h("div", {}, ...c);
      const or = () => h("div", { class: "or" }, "or");
      const help = (t) => h("span", { class: "help", title: t }, " ⓘ");
      const row = h("div", { class: "input-row input-row-6" },
        col(h("label", { class: "field", for: id("name") }, "Chemical name", help("Type a chemical name to search PubChem for its structure.")), nameInput, nameSuggest, nameStatus,
            this.opts.batchBelowName ? batch : ""),
        or(),
        col(h("label", { class: "field", for: id("smiles") }, "SMILES/SMARTS",
              help("Enter a valid SMILES or SMARTS string. For SMARTS string creation, you can use third-party tools like SMARTSPlus https://smarts.plus/create")),
            smilesInput),
        or(),
        col(h("label", { class: "field", for: id("class") }, "Class Label",
              help("Select a (Classyfire) molecule class to find spectra for all molecules in this class. The grey number is how many molecules with spectra the library has in the class. This is under development and not comprehensive yet.")),
            classSel),
        or(),
        col(h("label", { class: "field", for: id("usi") }, "USI", help("Provide a USI to directly search this spectrum. No structure is required.")), usiInput),
        or(),
        col(h("label", { class: "field", for: id("spectrum") }, "Spectrum",
          help("Paste one MS/MS spectrum, its peaks and its precursor m/z, to search it with FASST as a USI's spectrum is. " +
            "No structure is required. " + SPECTRUM_FORMATS)),
          spectrumBox),
        or(),
        col(h("label", { class: "field", for: id("massql") }, "MassQL query",
          help("Search all public raw data with a MassQL query, run by FASST2 as written. No structure is required. " +
            "FASST2 runs MS2PROD and MS2PREC conditions with their qualifiers (neutral losses, MS2NL, not yet) and needs a narrow one: " +
            "MS2PROD windows of at most 10 Da in all, or MS2PREC windows of at most 2 Da. It sees the peaks it indexes " +
            "(the 6 most intense per 50 Da, none within 17 Da of the precursor) and finds every scan that matches, " +
            "so a broad query takes a few minutes. A first line '# name' names the query. " +
            "With queries joined by |||, the scans any of them matches are the results.")),
          massqlBox));
      container.append(row);
      if (!this.opts.batchBelowName) container.append(batch);
      this.preview = h("div");
      container.append(this.preview);

      this.el = { nameInput, nameSuggest, nameStatus, smilesInput, classSel, usiInput, spectrumInput, pmzInput, spectrumPop,
        massqlInput, massqlPop, compSel, compPick, compAbout };
      const isOpen = () => massqlPop.classList.contains("open");
      // as wide as the row, the box's padding over its edges (style.css)
      const fit = () => { massqlPop.style.width = `${row.getBoundingClientRect().width + 18}px`; };
      const openMassql = () => {
        if (isOpen()) return;
        massqlBox.style.height = `${massqlBox.getBoundingClientRect().height}px`; // the row keeps its height
        fit();
        massqlPop.classList.add("open");
        massqlInput.placeholder = massqlHint.open;
        this.sizeMassql();
      };
      const closeMassql = () => {
        if (!isOpen()) return;
        massqlPop.classList.remove("open");
        massqlPop.style.width = "";
        massqlBox.style.height = "";
        massqlInput.placeholder = massqlHint.closed;
        this.sizeMassql();
        massqlInput.scrollTop = 0; // its first line: a compendium query's name
        massqlInput.scrollLeft = 0;
      };
      massqlInput.addEventListener("focus", openMassql);
      massqlInput.addEventListener("input", () => this.sizeMassql());
      massqlInput.addEventListener("keydown", (e) => {
        if (e.key === "Escape") { e.preventDefault(); massqlInput.blur(); closeMassql(); }
      });
      // it closes when the page is clicked elsewhere or the keyboard moves on; it
      // covers what is under it, so closing it moves nothing on the page
      document.addEventListener("pointerdown", (e) => { if (isOpen() && !e.composedPath().includes(massqlBox)) closeMassql(); });
      massqlBox.addEventListener("focusout", (e) => { if (e.relatedTarget && !massqlBox.contains(e.relatedTarget)) closeMassql(); });
      window.addEventListener("resize", () => { if (isOpen()) fit(); });
      // the spectrum box: as wide as the row, up to a peak list's width, and at
      // least as wide as the box itself (one box to a line on a narrow screen)
      const spectrumOpen = () => spectrumPop.classList.contains("open");
      const fitSpectrum = () => {
        const own = spectrumBox.getBoundingClientRect().width + 18;
        spectrumPop.style.width = `${Math.max(own, Math.min(row.getBoundingClientRect().width + 18, 560))}px`;
      };
      const openSpectrum = () => {
        if (spectrumOpen()) return;
        spectrumBox.style.height = `${spectrumBox.getBoundingClientRect().height}px`;
        fitSpectrum();
        spectrumPop.classList.add("open");
        spectrumInput.placeholder = spectrumHint.open;
        this.sizeSpectrum();
      };
      const closeSpectrum = () => {
        if (!spectrumOpen()) return;
        spectrumPop.classList.remove("open");
        spectrumPop.style.width = "";
        spectrumBox.style.height = "";
        spectrumInput.placeholder = spectrumHint.closed;
        this.sizeSpectrum();
        spectrumInput.scrollTop = 0;
        spectrumInput.scrollLeft = 0;
      };
      spectrumInput.addEventListener("focus", openSpectrum);
      spectrumInput.addEventListener("input", () => this.sizeSpectrum());
      spectrumPop.addEventListener("keydown", (e) => {
        if (e.key === "Escape") { e.preventDefault(); document.activeElement.blur(); closeSpectrum(); }
      });
      document.addEventListener("pointerdown", (e) => { if (spectrumOpen() && !e.composedPath().includes(spectrumBox)) closeSpectrum(); });
      spectrumBox.addEventListener("focusout", (e) => { if (e.relatedTarget && !spectrumBox.contains(e.relatedTarget)) closeSpectrum(); });
      window.addEventListener("resize", () => { if (spectrumOpen()) fitSpectrum(); });
      nameInput.addEventListener("change", () => this.onName());
      nameSuggest.querySelector("select").addEventListener("change", (e) => this.onChoice(e.target.value));
      smilesInput.addEventListener("change", () => this.onSmiles());
      classSel.addEventListener("change", () => this.onClass());
      usiInput.addEventListener("change", () => this.onUsi());
      spectrumInput.addEventListener("change", () => this.onSpectrum());
      pmzInput.addEventListener("change", () => this.onSpectrum());
      massqlInput.addEventListener("change", () => this.onMassql());
      compSel.addEventListener("change", () => this.onCompendium());
      SMA.searchable(classSel, "Type to search class labels…");
      SMA.searchable(compSel, "Pick a query from the GNPS2 MassQL Compendium…", { searchField: ["text", "note", "about"] });
      compendium().then((c) => {
        if (!c || !c.offered.length) return; // no compendium: the box alone
        this.comp = c;
        compSel.append(...c.offered.map((q) => h("option", { value: q.name, "data-note": q.by || null, "data-about": q.description }, q.name)));
        compHelp.title = compendiumHelp(c);
        compPick.classList.remove("hidden");
        massqlHint.closed = "Write a query or pick one…";
        if (!isOpen()) massqlInput.placeholder = massqlHint.closed;
        this.syncCompendium(); // only these: the other boxes may be being typed in
        released().then(() => this.syncAbout());
      });

      classes().then(({ labels, counts }) => {
        // each with its number of molecules, shown in grey (SMA.searchable)
        classSel.append(...labels.map((l, i) => h("option", { value: l, selected: l === this.st.classLabel,
          "data-count": counts && Number.isFinite(counts[i]) ? String(counts[i]) : null }, l)));
        SMA.refreshSelect(classSel);
      });
      this.sync();
      this.updatePreview();
    }

    sync() { this.syncValues(); this.syncLayout(); }

    // what the boxes hold: at once, as it does not move the page (later, it could
    // undo what is typed into a box meanwhile)
    syncValues() {
      const { nameInput, smilesInput, classSel, usiInput, spectrumInput, pmzInput, massqlInput } = this.el;
      nameInput.value = this.st.nameQuery;
      smilesInput.value = this.st.smiles;
      usiInput.value = this.st.usi;
      spectrumInput.value = this.st.spectrum;
      pmzInput.value = this.st.precursorMz;
      massqlInput.value = this.st.massql;
      classSel.value = this.st.classLabel;
      SMA.refreshSelect(classSel);
      this.syncCompendium();
    }

    // the compendium's query the MassQL box holds, if it holds one as picked
    compendiumQuery() {
      return (this.comp && this.comp.offered.find((q) => q.text === this.st.massql)) || null;
    }

    syncCompendium() {
      const q = this.compendiumQuery();
      this.el.compSel.value = q ? q.name : "";
      SMA.refreshSelect(this.el.compSel);
    }

    // who wrote the query, and the box's height for it
    syncAbout() {
      const q = this.compendiumQuery();
      this.el.compAbout.replaceChildren(...(q ? compendiumAbout(q, this.comp) : []));
      this.sizeMassql();
    }

    // one line high, as the other boxes; opened, as high as the peaks (8 to 16 lines)
    sizeSpectrum() {
      const { spectrumInput: ta, spectrumPop } = this.el;
      if (!spectrumPop.classList.contains("open")) { ta.rows = 1; return; }
      ta.rows = 8;
      while (ta.rows < 16 && ta.scrollHeight > ta.clientHeight) ta.rows += 1;
    }

    // one line high, as the other boxes; opened, as high as the query with its
    // wrapped lines (4 to 12 lines)
    sizeMassql() {
      const { massqlInput: ta, massqlPop } = this.el;
      if (!massqlPop.classList.contains("open")) { ta.rows = 1; return; }
      ta.rows = 4;
      while (ta.rows < 12 && ta.scrollHeight > ta.clientHeight) ta.rows += 1;
    }

    // the suggestions and the name's warning, which change the page's height
    syncLayout() {
      const { nameSuggest, nameStatus } = this.el;
      this.syncAbout();
      const sel = nameSuggest.querySelector("select");
      if (this.st.suggestions.length) {
        nameSuggest.classList.remove("hidden");
        sel.replaceChildren(...this.st.suggestions.map((s) => h("option", { value: s, selected: s === this.st.nameChoice }, s)));
      } else {
        nameSuggest.classList.add("hidden");
      }
      nameStatus.replaceChildren(this.st.nameWarning ? msg("warning", this.st.nameWarning) : "");
    }

    // The input changes at once (a click on "Run…" that left the box searches
    // it), and so do the boxes; what changes the page's layout waits until the
    // click is over (see released).
    redraw() {
      this.syncValues();
      released().then(() => { this.syncLayout(); this.updatePreview(); });
    }

    // Before a search: a name still being looked up (or a suggestion being
    // resolved) is waited for, so that one click on "Run…" searches its structure.
    async ready() {
      while (this.lookup) await this.lookup.done;
    }

    // One lookup at a time: a newer one, or another kind of input, replaces it
    // (what it finds later is dropped). Resolves when it is done.
    track(q, work) {
      const mine = (this.lookup = { q });
      const current = () => this.lookup === mine;
      mine.done = work(current)
        .catch((e) => { if (current()) { this.st.nameWarning = e.message; this.redraw(); } })
        .finally(() => { if (current()) this.lookup = null; });
      return mine.done;
    }

    // A name: its PubChem suggestions, and the structure of the first.
    onName() {
      const q = this.el.nameInput.value;
      if (this.lookup && this.lookup.q === q) return this.lookup.done; // under way
      if (q === this.st.nameQuery && (!q || q === this.st.lastFetched)) return Promise.resolve(); // nothing new
      Object.assign(this.st, { nameQuery: q, editorOpen: false, newSmiles: "", smiles: "", classLabel: "", usi: "", massql: "",
        spectrum: "", precursorMz: "" });
      if (!q) {
        this.lookup = null;
        Object.assign(this.st, { suggestions: [], lastFetched: null, nameWarning: null });
        this.save(); this.redraw();
        return Promise.resolve();
      }
      this.save();
      return this.track(q, async (current) => {
        const asked = api(`/api/pubchem/suggest?q=${encodeURIComponent(q)}`);
        asked.catch(() => {}); // read below
        await released();
        if (!current()) return;
        this.el.nameStatus.replaceChildren(spinner("Searching PubChem…"));
        let r;
        try { r = await asked; } catch (e) {
          if (current()) { this.st.nameWarning = e.message; this.save(); this.redraw(); }
          return;
        }
        if (!current()) return;
        Object.assign(this.st, { suggestions: r.suggestions || [], lastFetched: q, nameWarning: null });
        if (this.st.suggestions.length) Object.assign(this.st, { nameChoice: this.st.suggestions[0], smiles: r.smiles || "", nameWarning: r.warning });
        this.save(); this.redraw();
      });
    }

    onChoice(choice) {
      this.st.nameChoice = choice;
      return this.track(null, async (current) => {
        this.el.nameStatus.replaceChildren(spinner("Resolving structure…"));
        let r = null, warning = null;
        try { r = await api(`/api/pubchem/resolve?name=${encodeURIComponent(choice)}`); } catch (e) { warning = e.message; }
        if (!current()) return;
        Object.assign(this.st, r ? { smiles: r.smiles || "", nameWarning: r.warning } : { smiles: "", nameWarning: warning });
        Object.assign(this.st, { editorOpen: false, newSmiles: this.st.smiles });
        this.save(); this.redraw();
      });
    }

    onSmiles() {
      this.lookup = null;
      Object.assign(this.st, { smiles: this.el.smilesInput.value.trim(), editorOpen: false, newSmiles: "", nameQuery: "",
        suggestions: [], lastFetched: null, nameWarning: null, classLabel: "", usi: "", massql: "", spectrum: "", precursorMz: "" });
      this.save(); this.redraw();
    }

    onClass() {
      this.lookup = null;
      Object.assign(this.st, { classLabel: this.el.classSel.value, editorOpen: false, newSmiles: "", smiles: "", usi: "", massql: "",
        spectrum: "", precursorMz: "" });
      this.save(); this.redraw();
    }

    onUsi() {
      this.lookup = null;
      Object.assign(this.st, { usi: this.el.usiInput.value.trim(), massql: "", spectrum: "", precursorMz: "", smiles: "", newSmiles: "",
        editorOpen: false, classLabel: "", nameQuery: "", suggestions: [], lastFetched: null, nameWarning: null });
      this.save(); this.redraw();
    }

    // the peaks or the precursor m/z changed: the spectrum is the input
    onSpectrum() {
      this.lookup = null;
      Object.assign(this.st, { spectrum: this.el.spectrumInput.value.trim(), precursorMz: this.el.pmzInput.value.trim(),
        usi: "", massql: "", smiles: "", newSmiles: "", editorOpen: false, classLabel: "",
        nameQuery: "", suggestions: [], lastFetched: null, nameWarning: null });
      this.save(); this.redraw();
    }

    // a query picked from the compendium goes into the box; clearing the pick
    // clears the box, if it still holds that query
    onCompendium() {
      const q = this.comp && this.comp.offered.find((e) => e.name === this.el.compSel.value);
      if (q) this.el.massqlInput.value = q.text;
      else if (this.compendiumQuery()) this.el.massqlInput.value = "";
      else return;
      this.onMassql();
    }

    onMassql() {
      this.lookup = null;
      Object.assign(this.st, { massql: this.el.massqlInput.value.trim(), usi: "", spectrum: "", precursorMz: "", smiles: "", newSmiles: "",
        editorOpen: false, classLabel: "", nameQuery: "", suggestions: [], lastFetched: null, nameWarning: null });
      this.save(); this.redraw();
    }

    async updatePreview() {
      const area = this.preview;
      const seq = (this.seq = (this.seq || 0) + 1);
      if (this.st.usi) { this.type = "usi"; area.replaceChildren(); this.emit(); return; }
      if (this.st.spectrum) { this.type = "spectrum"; this.emit(); this.spectrumPreview(area, seq); return; }
      if (this.st.massql) { this.type = "massql"; area.replaceChildren(); this.emit(); return; }
      if (!this.st.smiles) {
        if (this.st.classLabel) {
          this.type = "class_label";
          area.replaceChildren(msg("info", `Class Label selected: ${this.st.classLabel}. Proceed to find spectra for molecules in this class.`));
        } else {
          this.type = null;
          area.replaceChildren();
        }
        this.emit();
        return;
      }
      area.replaceChildren(spinner("Reading structure…"));
      let r;
      try { r = await api("/api/preview", { body: { text: this.effective() } }); } catch (e) {
        if (seq === this.seq) area.replaceChildren(msg("error", e.message));
        return;
      }
      if (seq !== this.seq) return;
      this.type = r.type;
      area.replaceChildren();
      if (r.type === "smiles") {
        area.append(h("div", { class: "btn-row" },
          h("button", { type: "button", onclick: () => { this.st.editorOpen = true; this.save(); this.updatePreview(); } }, "✎ Edit Structure")));
        if (this.st.editorOpen) area.append(this.editorBlock(this.effective()));
        if (r.image) area.append(h("img", { class: "structure-img", src: r.image, alt: "structure", width: 300, height: 300 }));
        else if (r.warning) area.append(msg("warning", r.warning));
      } else if (r.type === "smarts") {
        if (r.image) area.append(h("img", { class: "structure-img", src: r.image, alt: "SMARTS", style: "max-width:500px" }));
        else area.append(msg("warning", r.warning || "Failed to retrieve SMARTS image from the API. You can still go ahead."));
      } else {
        area.append(msg("warning", "Not a valid SMILES/SMARTS"));
      }
      this.emit();
    }

    // the pasted spectrum as the server reads it: what it is searched as, its peaks
    // drawn, and what keeps it from being searched
    async spectrumPreview(area, seq) {
      area.replaceChildren(spinner("Reading the spectrum…"));
      let r;
      try {
        r = await api("/api/preview/spectrum", { body: { text: this.st.spectrum, precursor_mz: this.st.precursorMz } });
      } catch (e) {
        if (seq === this.seq) area.replaceChildren(msg("error", e.message));
        return;
      }
      if (seq !== this.seq) return;
      area.replaceChildren(...spectrumPreviewParts(r));
    }

    editorBlock(smiles) {
      const frame = h("iframe", { class: "editor-frame", src: "/static/ketcher/index.html", title: "Structure editor" });
      const status = h("div");
      const ketcher = async () => {
        for (let i = 0; i < 100; i++) {
          const k = frame.contentWindow && frame.contentWindow.ketcher;
          if (k) return k;
          await new Promise((r) => setTimeout(r, 150));
        }
        throw new Error("The structure editor did not load.");
      };
      frame.addEventListener("load", async () => {
        try { (await ketcher()).setMolecule(smiles); } catch (e) { status.replaceChildren(msg("error", e.message)); }
      });
      const apply = h("button", {
        type: "button", class: "primary",
        onclick: async () => {
          try {
            this.st.newSmiles = await (await ketcher()).getSmiles();
            this.save(); this.updatePreview();
          } catch (e) { status.replaceChildren(msg("error", e.message)); }
        },
      }, "Apply");
      const close = h("button", { type: "button", title: "Warning: You will lose your changes",
        onclick: () => { this.st.editorOpen = false; this.save(); this.updatePreview(); } }, "✕ Close Structure Editor");
      return h("details", { class: "expander", open: true }, h("summary", {}, "Structure Editor"),
        h("div", { class: "body" }, msg("info", "You can edit the structure below and click Apply to update it."),
          h("div", { class: "btn-row" }, apply, close), frame, status));
    }
  }

  // -------------------------------------------------------------------------
  // Library search type + optional formula / element filters / Tanimoto
  // -------------------------------------------------------------------------
  const SEARCH_OPTIONS = [["exact", "Exact structure match"], ["substructure", "Substructure match"], ["tanimoto", "Tanimoto similarity"]];
  // Inputs that leave no choice get the search stated instead of a lone radio
  // button: a SMARTS pattern can only be searched as a substructure, and a class
  // label or a USI has no structure to compare (the server takes every library
  // molecule in the class, or the USI's spectrum as it is). The choice made for
  // a structure is kept for the next one.
  const FIXED_SEARCH = {
    smarts: ["substructure", "Substructure match (a SMARTS pattern is always searched as a substructure)"],
    class_label: ["exact", "Class search: all library molecules in the class (a class has no structure to compare)"],
    usi: ["exact", "None: the spectrum the USI points to is searched as it is"],
    spectrum: ["exact", "None: the pasted spectrum is searched as it is"],
    massql: ["exact", "None: FASST2 runs the MassQL query as written"],
  };

  // the libraries "Exclude synthesis libraries" leaves out (library::synthesis_library):
  // on the LifeMASST and GeoMASST pages a search option, on the StructureMASST page
  // a choice for each molecule's spectra
  const SYNTHESIS_LIBRARIES = "libraries made by chemical synthesis: those whose name says SYNTHESIS, " +
    "the multiplexed synthesis library (MULTIPLEX-SYNTHESIS-LIBRARY-ALL-… and -FILTERED-… partitions) and GNPS-SYNTHESIS-CARNITINES";
  const SYNTHESIS_HELP = {
    search: `Leave out the spectra of ${SYNTHESIS_LIBRARIES}.`,
    spectra: `Set this molecule's spectra of ${SYNTHESIS_LIBRARIES} aside: they are neither listed nor searched. Untick to put them back.`,
  };

  class LibraryOptions {
    constructor(container, prefix, input, opts = {}) {
      this.key = `sm_lib_${prefix}`;
      // synthesis: "exclude" (the default) or "include" the spectra of synthesis libraries
      const defaults = { searchtype: "exact", tanimoto: "0.8", formula: "", elements: "", synthesis: "exclude" };
      this.st = loadState(this.key, defaults);
      this.input = input;
      const p = SMA.linkParams("lib");
      if (p && !sameSettings(p, this.urlParams())) {
        this.st = Object.assign({}, defaults, {
          searchtype: SEARCH_OPTIONS.some((o) => o[0] === p.searchtype) ? p.searchtype : defaults.searchtype,
          tanimoto: p.tanimoto !== undefined && Number(p.tanimoto) >= 0 && Number(p.tanimoto) <= 1 ? p.tanimoto : defaults.tanimoto,
          formula: p.formula || "", elements: p.elements || "", synthesis: p.synthesis === "include" ? "include" : "exclude",
        });
        saveState(this.key, this.st);
      }
      this.label = opts.label || "Find available MS/MS spectra";
      // the box "Exclude synthesis libraries"; without it (StructureMASST) their
      // spectra are set aside, and each molecule's spectra have the box
      this.synthesisBox = !!opts.synthesisBox;
      this.root = h("div");
      container.append(this.root);
      input.onChange(() => this.render());
      this.render();
      SMA.trackUrl("lib", () => this.urlParams());
    }

    // The search type that applies to what was entered.
    current() {
      const fixed = FIXED_SEARCH[this.input.type];
      return fixed ? fixed[0] : this.st.searchtype;
    }

    // Whether what was entered finds library spectra (a USI's spectrum, a pasted
    // spectrum and a MassQL query are searched as they are).
    findsLibrary() { return !["usi", "spectrum", "massql"].includes(this.input.type); }

    // Leave out the spectra of synthesis libraries, where there are library spectra.
    excludesSynthesis() { return this.findsLibrary() && (!this.synthesisBox || this.st.synthesis !== "include"); }

    urlParams() {
      if (!this.input.hasInput()) return {}; // nothing entered yet: keep the address short
      const { tanimoto, formula, elements } = this.st;
      const t = this.current();
      return { searchtype: t, tanimoto: t === "tanimoto" ? tanimoto : "",
        formula: t === "substructure" ? formula : "", elements: t === "substructure" ? elements : "",
        synthesis: this.synthesisBox && !this.excludesSynthesis() ? "include" : "" }; // the default needs no word
    }

    render() {
      const fixed = FIXED_SEARCH[this.input.type];
      const t = this.current();
      const set = (k) => (e) => { this.st[k] = e.target.value; saveState(this.key, this.st); };
      const text = (label, k, helpText) => h("div", { class: "col" },
        h("label", { class: "field", title: helpText || "" }, label),
        h("input", { type: "text", value: this.st[k], onchange: set(k) }));
      const row = h("div", { class: "row" },
        h("div", { class: "col", style: "flex:2" },
          h("label", { class: "field" }, this.label),
          h("div", { class: "radio-group" }, fixed ? h("span", {}, fixed[1]) : SEARCH_OPTIONS.map(([v, label]) => h("label", {},
            h("input", { type: "radio", name: `${this.key}_st`, value: v, checked: v === t,
              onchange: () => { this.st.searchtype = v; saveState(this.key, this.st); this.render(); } }), label))),
          this.synthesisBox && this.findsLibrary() ? h("label", { class: "check synthesis", title: SYNTHESIS_HELP.search },
            h("input", { type: "checkbox", checked: this.st.synthesis !== "include",
              onchange: (e) => { this.st.synthesis = e.target.checked ? "exclude" : "include"; saveState(this.key, this.st); } }),
            "Exclude synthesis libraries") : null));
      // the formula and element filters are applied by substructure searches only
      if (t === "substructure") {
        row.append(text("Fixed molecular formula (optional)", "formula", "Specify a fixed molecular formula that must be matched by returned molecules."));
      }
      if (t === "tanimoto") row.append(text("Tanimoto threshold", "tanimoto"));
      if (t === "substructure") {
        row.append(text("Allowed element difference (optional)", "elements",
          "Specify what elements can differ between input structure (if specied as SMILES) and library structures (e.g. 'NO' allows for difference in nitrogen and oxygen content)"));
      }
      row.append(h("div", { class: "col", style: "flex:2" }));
      this.root.replaceChildren(row);
      SMA.syncUrl(); // the search type may have been narrowed to fit the input
    }

    // What is sent: filters the search does not apply are left out, so a value
    // left in a hidden field neither fails the search nor makes it a new one.
    values() {
      const t = this.current();
      return { searchtype: t, tanimoto: this.st.tanimoto,
        allowed_formula: t === "substructure" ? this.st.formula : "", allowed_elements: t === "substructure" ? this.st.elements : "",
        exclude_synthesis: this.excludesSynthesis() };
    }
  }

  // -------------------------------------------------------------------------
  // Raw data search options (mode, cosine, peaks, rank, FASST + modifications)
  // -------------------------------------------------------------------------
  const MOD_CONDITIONS = ["Raw file", "ATTRIBUTE_DatasetAccession", "NCBITaxonomy"];
  // What FASST can score matches by; `column` is the results column it fills and
  // the name of the minimum. FASSTrecords holds cosine scores only.
  const SCORES = {
    cosine: { label: "Cosine", column: "Cosine", help: "GNPS cosine; modified cosine in modification searches." },
    entropy: { label: "Spectral entropy", column: "Entropy", help: "Spectral entropy similarity (Li et al. 2021)." },
    reverse_cosine: { label: "Reverse cosine", column: "Reverse Cosine",
      help: "Cosine that ignores the peaks of one spectrum which have no match in the other." },
  };
  const REVERSE_SIDES = {
    index: ["Raw data spectrum", "Peaks of the raw data spectrum without a match in the query are ignored, e.g. co-isolated ions."],
    query: ["Query spectrum", "Peaks of the query spectrum without a match in the raw data spectrum are ignored."],
  };
  // FASSTrecords keeps a match when its library spectrum ranks at most this high
  // among the library spectra matching that scan (annotation_rank; 1 is the best
  // match, 0 keeps every rank)
  const DEFAULT_RANK = 1;

  class RawOptions {
    constructor(container, prefix, opts = {}) {
      // "raw2": the annotation rank's default is 1 since 2026-12-09 (it was 0), which
      // the settings a tab kept from before would otherwise hold on to
      this.key = `sm_raw2_${prefix}`;
      this.opts = Object.assign({ cards: false, analogues: false, forceFasst: false }, opts);
      const defaults = {
        mode: "FASSTrecords", minCos: 0.7, minPeaks: 5, minRank: DEFAULT_RANK, precTol: "0.02", fragTol: "0.02",
        modSearch: false, elimination: true, addition: true, analoguesSameDataset: false,
        modFormula: "", modMass: "", subsetMod: false, modCondition: "Raw file",
        score: "cosine", reverse: "index",
      };
      this.st = loadState(this.key, defaults);
      const p = SMA.linkParams("raw");
      if (p && !sameSettings(p, this.urlParams())) {
        // numbers are checked here and clamped to the allowed range in render()
        const num = (k, d) => (p[k] !== undefined && p[k] !== "" && Number.isFinite(Number(p[k])) ? Number(p[k]) : d);
        const flag = (k, d) => (p[k] === undefined ? d : p[k] === "1" || p[k] === "true");
        this.st = Object.assign({}, defaults, {
          mode: ["FASSTrecords", "FASST"].includes(p.mode) ? p.mode : defaults.mode,
          minCos: num("cosine", defaults.minCos), minPeaks: Math.round(num("peaks", defaults.minPeaks)),
          minRank: Math.min(10, Math.max(0, Math.round(num("rank", DEFAULT_RANK)))),
          precTol: p.prectol || defaults.precTol, fragTol: p.fragtol || defaults.fragTol,
          modSearch: flag("modsearch", false), elimination: flag("elimination", true), addition: flag("addition", true),
          analoguesSameDataset: flag("analogues", false), modFormula: p.modformula || "", modMass: p.modmass || "",
          subsetMod: MOD_CONDITIONS.includes(p.modcondition),
          modCondition: MOD_CONDITIONS.includes(p.modcondition) ? p.modcondition : defaults.modCondition,
          score: SCORES[p.score] ? p.score : defaults.score,
          reverse: REVERSE_SIDES[p.reverse] ? p.reverse : defaults.reverse,
        });
        saveState(this.key, this.st);
      }
      this.root = h("div");
      container.append(this.root);
      this.render();
      SMA.trackUrl("raw", () => this.urlParams());
    }

    urlParams() {
      const s = this.st;
      const mode = this.mode();
      const out = { mode };
      if (mode === "FASST" && s.score !== "cosine") {
        out.score = s.score;
        if (s.score === "reverse_cosine") out.reverse = s.reverse;
      }
      Object.assign(out, { cosine: s.minCos, peaks: s.minPeaks });
      if (mode === "FASSTrecords") out.rank = this.minRank(); // 0 too: a link without it means the default
      if (mode === "FASST") {
        Object.assign(out, { prectol: s.precTol, fragtol: s.fragTol });
        if (s.modSearch) {
          Object.assign(out, { modsearch: "1", elimination: s.elimination ? "1" : "0", addition: s.addition ? "1" : "0",
            analogues: this.opts.analogues && s.analoguesSameDataset ? "1" : "",
            modformula: s.modFormula, modmass: s.modMass, modcondition: s.subsetMod ? s.modCondition : "" });
        }
      }
      return out;
    }

    // FASST only, for USI, MGF and MassQL input. `massql` says whether "all" or
    // "some" of the queries are MassQL queries, which use none of the settings
    // below: they are left out when all are.
    setForceFasst(v, massql = null) { this.opts.forceFasst = v; this.massql = v ? massql : null; this.render(); SMA.syncUrl(); }
    mode() { return this.opts.forceFasst ? "FASST" : this.st.mode; }
    // the rank as a search takes it: 0 to 10, the default where the box is empty
    minRank() {
      const r = parseInt(this.st.minRank, 10);
      return Number.isFinite(r) ? Math.min(10, Math.max(0, r)) : DEFAULT_RANK;
    }

    render() {
      const mode = this.mode();
      const [minCosAllowed, minPeaksAllowed] = mode === "FASST" ? [0.3, 1] : [0.7, 3];
      this.st.minCos = Math.min(1, Math.max(minCosAllowed, Number(this.st.minCos) || 0.7));
      this.st.minPeaks = Math.max(minPeaksAllowed, parseInt(this.st.minPeaks, 10) || 5);
      if (!SCORES[this.st.score]) this.st.score = "cosine";
      if (!REVERSE_SIDES[this.st.reverse]) this.st.reverse = "index";
      const score = mode === "FASST" ? this.st.score : "cosine";
      const save = () => saveState(this.key, this.st);
      const set = (k) => (e) => { this.st[k] = e.target.type === "checkbox" ? e.target.checked : e.target.value; save(); };
      const rerender = (k) => (e) => { set(k)(e); this.render(); };
      const root = h("div");

      root.append(h("div", {}, h("label", { class: "field" }, "Mode"),
        h("div", { class: "radio-group" }, ["FASSTrecords", "FASST"].map((m) => h("label", {},
          h("input", { type: "radio", name: `${this.key}_mode`, value: m, checked: mode === m, disabled: this.opts.forceFasst, onchange: rerender("mode") }), m)))));
      if (this.opts.forceFasst) root.append(h("div", { class: "small muted" }, "USIs, pasted or MGF spectra and MassQL queries have no library spectrum ids, so only FASST can search them."));
      const massqlNote = this.massql === "all"
        ? "A MassQL query is run by FASST2 as written: its own conditions decide what matches, so it takes no score, peak, tolerance or modification settings."
        : "MassQL queries are run by FASST2 as written: the settings below apply to the other queries.";
      if (this.massql) root.append(h("div", { class: "small muted" }, massqlNote));

      if (this.opts.cards) {
        const records = h("div", { class: "col card", html: `<h4><strong>FASSTrecords</strong></h4><p>This generally takes less than 1 minute even for hundreds of spectra as it relies on precomputed annotations, and is therefore especially recommended for large numbers of spectra or molecules expected in large numbers of samples.</p>` });
        release().then((r) => {
          if (!r.version) return;
          const line = [h("br"), "Release: ", h("strong", {}, r.version), r.date ? ` of ${r.date}` : ""];
          if (r.redu_date && r.redu_date !== r.date) line.push(`, ReDU metadata of ${r.redu_date}`);
          records.querySelector("p").append(...line, ".");
        });
        root.append(h("div", { class: "row" },
          records,
          h("div", { class: "col card orange", html: `<h4><strong>FASST</strong></h4><p>Can be slow especially for molecules expected to be present in many datasets or large numbers of spectra. Searches can take several minutes and even fail depending on current traffic.<br/>Allows the discovery of unknown chemical analogues through modification search, and scoring by cosine, spectral entropy or reverse cosine.</p>` })));
      }
      if (this.massql === "all") { this.root.replaceChildren(root); return; }

      const num = (label, key, attrs) => h("div", { class: "col" }, h("label", { class: "field" }, label),
        h("input", Object.assign({ type: "number", value: this.st[key], onchange: set(key) }, attrs)));
      const help = (t) => h("span", { class: "help", title: t }, " ⓘ");
      const pick = (label, key, options, helpText) => h("div", {},
        h("label", { class: "field" }, label, help(helpText)),
        h("select", { onchange: rerender(key) },
          Object.entries(options).map(([v, text]) => h("option", { value: v, selected: this.st[key] === v }, text))));
      let scoreCol = h("div", { class: "col" });
      if (mode === "FASST") {
        scoreCol = h("div", { class: "col" }, pick("Score", "score",
          Object.fromEntries(Object.entries(SCORES).map(([v, s]) => [v, s.label])), SCORES[score].help));
        if (score === "reverse_cosine") {
          scoreCol.append(h("div", { style: "margin-top:0.5rem" }, pick("Ignore unmatched peaks of", "reverse",
            Object.fromEntries(Object.entries(REVERSE_SIDES).map(([v, [text]]) => [v, text])), REVERSE_SIDES[this.st.reverse][1])));
        }
      }
      const minimums = [
        num(`Minimum ${SCORES[score].column}`, "minCos", { min: minCosAllowed, max: 1, step: 0.01 }),
        num("Minimum Matching Peaks", "minPeaks", { min: minPeaksAllowed, step: 1 }),
      ];
      // the annotation rank is FASSTrecords' own (annotation_rank of its matches);
      // FASST has none. The row keeps four columns, as the one under it.
      if (mode === "FASST") root.append(h("div", { class: "row" }, scoreCol, ...minimums, h("div", { class: "col" })));
      else root.append(h("div", { class: "row" }, ...minimums, num("Minimum Annotation Rank (0 disables)", "minRank", { min: 0, max: 10, step: 1 }), scoreCol));

      if (mode === "FASST") {
        const text = (label, key, ph) => h("div", {}, h("label", { class: "field" }, label),
          h("input", { type: "text", value: this.st[key], placeholder: ph || "", onchange: set(key) }));
        const check = (label, key, onchange, title) => h("label", { class: "check", title: title || "" },
          h("input", { type: "checkbox", checked: this.st[key], onchange: onchange || set(key) }), label);
        const left = h("div", { class: "col" }, text("Fragment Tolerance (Da)", "fragTol"));
        const right = h("div", { class: "col" }, text("Precursor Tolerance (Da)", "precTol"),
          h("div", { style: "margin-top:0.5rem" }, check("Modification search", "modSearch", rerender("modSearch"))));
        if (this.st.modSearch) {
          left.append(h("div", { class: "row", style: "margin-top:0.5rem" },
            h("div", { class: "col" }, check("Elimination search", "elimination")),
            h("div", { class: "col" }, check("Addition search", "addition"))));
          if (this.opts.analogues) {
            left.append(h("div", { style: "margin-top:0.5rem" }, check("Only analogues found in a dataset that also contains the unmodified compound",
              "analoguesSameDataset", null, "A modification is more credible when the parent compound is present in the same study. Unmodified matches are always kept.")));
          }
          left.append(h("div", { style: "display:grid;grid-template-columns:2fr 0.5fr 2fr;gap:0.5rem" },
            text("Modification formula", "modFormula", "O for hydroxylation"), h("div", { class: "or" }, "or"),
            text("Modification mass (Da)", "modMass", "15.9949 for O")));
          left.append(h("div", { style: "margin-top:0.5rem" }, check("Only report modified molecules if <condition>", "subsetMod", rerender("subsetMod"))));
          if (this.st.subsetMod) {
            left.append(h("div", { style: "margin-top:0.5rem" }, h("label", { class: "field" }, "Unmodified found in same"),
              h("select", { onchange: set("modCondition") },
                MOD_CONDITIONS.map((o) => h("option", { value: o, selected: this.st.modCondition === o }, o)))));
          }
        }
        root.append(h("div", { class: "row", style: "margin-top:0.5rem" }, left, right, h("div", { class: "col" }), h("div", { class: "col" })));
      }
      this.root.replaceChildren(root);
    }

    params() {
      const mode = this.mode();
      const mod = mode === "FASST" && this.st.modSearch;
      return {
        mode, min_cosine: Number(this.st.minCos), min_peaks: parseInt(this.st.minPeaks, 10),
        min_rank: mode === "FASSTrecords" ? this.minRank() : 0,
        score: mode === "FASST" ? this.st.score : "cosine", reverse: this.st.reverse,
        prec_tol: this.st.precTol, frag_tol: this.st.fragTol,
        modification_search: mod, elimination: this.st.elimination, addition: this.st.addition,
        modification_formula: this.st.modFormula, modification_mass: this.st.modMass,
        modification_condition: mod && this.st.subsetMod ? this.st.modCondition : null,
        analogues_same_dataset: mod && this.opts.analogues && this.st.analoguesSameDataset,
      };
    }
  }

  // -------------------------------------------------------------------------
  // Live job log (data preparation, GeoMASST)
  // -------------------------------------------------------------------------
  function logProgress(box, label) {
    const head = h("div");
    const pre = h("pre", { class: "joblog hidden" });
    box.replaceChildren(head, pre);
    return (v) => {
      head.replaceChildren(spinner(v.message || label));
      if (v.log && v.log.length) {
        pre.classList.remove("hidden");
        pre.textContent = v.log.slice(-40).join("\n");
        pre.scrollTop = pre.scrollHeight;
      }
    };
  }

  function showLog(box, v) {
    if (v.log && v.log.length) {
      box.append(h("details", {}, h("summary", {}, "Show log"), h("pre", { class: "joblog" }, v.log.slice(-200).join("\n"))));
    }
  }

  // -------------------------------------------------------------------------
  // Reference data panel (bin/dependency_prep.py)
  // -------------------------------------------------------------------------
  // opts.log: false shows the current step instead of the preparation's output,
  // and that output only when it failed
  async function prepPanel(container, tool, opts = {}) {
    const withLog = opts.log !== false;
    const box = h("div");
    container.append(box);
    let st;
    try { st = await api(`/api/prep/${tool}`); } catch (e) { box.append(msg("error", e.message)); return; }
    const body = h("div", { class: "body" });
    box.append(h("details", { class: "expander" }, h("summary", {}, `${st.ready ? "✅" : "⚠️"} ${st.label} reference data`), body));
    if (st.note) body.append(h("p", { class: "small muted" }, st.note));
    makeTable(body, { columns: ["Data", "Status", "Delivered by", "Size (MB)"], rows: st.entries.map((e) => [e.Data, e.Status, e["Delivered by"], e["Size (MB)"]]) }, { name: `${tool}_reference_data` });
    if (st.download_mb) body.append(h("p", { class: "small muted" }, `About ${Math.round(st.download_mb)} MB will be fetched the first time you run ${st.label}.`));
    const status = h("div");
    const btn = h("button", {
      type: "button",
      onclick: async () => {
        btn.disabled = true;
        try {
          const label = `Preparing ${st.label} reference data…`;
          const v = await runJob(`/api/prep/${tool}`, {}, withLog ? logProgress(status, label) : jobProgress(status, label));
          jobOutcome(status, v, v.status === "done" ? `${st.label} data is ready.` : null);
          if (withLog || v.status === "error") showLog(status, v);
        } catch (e) { status.replaceChildren(msg("error", e.message)); }
        btn.disabled = false;
      },
    }, `Prepare ${st.label} data now`);
    body.append(h("div", { class: "btn-row" }, btn), status);
  }

  return { StructureInput, LibraryOptions, RawOptions, logProgress, showLog, prepPanel, SYNTHESIS_HELP };
})();
