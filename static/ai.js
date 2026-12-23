// The "AI" box: a search described in words, set up and run by GNPS2's AI.
//
// The row of input boxes on every page (search.js, StructureInput) ends with an
// "AI" box (box()). It opens a chat docked at the bottom right of the window, as
// the AI assistant of the lab's GNPS2 Molecular Networking Browser
// (NextGenWebApps) has it. The browser talks to GNPS2's AI service directly
// (ai.gnps2.org, or the server's GNPS2_AI_BASE: /api/limits says which, and null
// when the box is off) through the lab's shared client, loaded from
// apps.gnps2.org the first time the box is opened. The visitor signs in there
// with their GNPS2 account, and the replies count against that account's hourly
// AI quota. This server never sees the password, the sign-in or the chat.
//
// The AI can do on a page what its visitor can do there, and nothing more. The
// service streams text only, so the AI asks for a tool in a fenced ```tool
// block; the page runs it, sends the result back and asks again, at most
// MAX_ROUNDS times per message. The tools work the page's own controls:
//   - set_input types into one of the input boxes through the box's own code
//     (a name is looked up on PubChem as typing it does), and set_batch adds a
//     CSV file as "Add batch file" does, its rows' names looked up the same way;
//   - set changes the settings a page marks with data-ai: only those shown and
//     enabled, only to a value the control offers or a number within its
//     limits, through the events a click or typing fires;
//   - run presses a button the page registers (attach), only while it is shown
//     and enabled, and waits for it to finish as the visitor would;
//   - find_class and find_massql look through the options of two dropdowns.
// The searches go through the page's code to the server, with the same checks
// and limits as the visitor's own. Every step is listed in the chat.
"use strict";

const SearchAI = (() => {
  const { api, h } = SMA;
  // the lab's shared client of the AI service (window.GNPS2AI)
  const CLIENT = "https://apps.gnps2.org/static/gnps2ai/gnps2ai.js";
  const DEFAULT_BASE = "https://ai.gnps2.org";
  const MAX_ROUNDS = 8;          // replies of the AI to one message
  const MAX_RUNS = 4;            // buttons it presses for one message
  const RESULT_CHARS = 6000;     // of a tool's result sent back
  const HISTORY_CHARS = 60000;   // of the conversation sent: older turns are left out
  const PAGE = document.body.dataset.page || "structuremasst";
  const STORE_KEY = `sm_ai_${PAGE}`;   // this tab's conversation on this page
  const TIER_KEY = "sm_ai_tier";       // the model picked last

  const HELP = "Describe in words what to search for and how. GNPS2's AI then fills in these boxes and the settings, " +
    "and presses the search buttons, as you could yourself, and says what it did. " +
    "It needs a GNPS2 account; what you type goes to GNPS2's AI service.";
  const NOTE = "What you type, and what this page shows the AI, goes to GNPS2's AI service on your GNPS2 account's hourly quota. " +
    "The AI can be wrong: check what it set.";

  // What each setting is, for the AI (the controls marked data-ai with this key).
  const KEY_DOCS = {
    source: "where the molecules come from: results (this session's StructureMASST results) or search (searched from here with the input boxes; one run searches and draws)",
    molecule: "which of this session's results (source results): a molecule's name, or All molecules",
    tree: "the tree of life to place the molecules on",
    search_type: "the library search: exact (the molecule itself), substructure (library molecules that contain the structure; a SMARTS is always searched so) or tanimoto (molecules similar to it). A class label, USI, spectrum or MassQL query fixes it",
    tanimoto_threshold: "the Tanimoto similarity threshold, 0 to 1 (search_type tanimoto)",
    fixed_formula: "a molecular formula the molecules found must have, e.g. C9H8O4 (search_type substructure)",
    allowed_element_difference: "elements whose count may differ from the input structure's, e.g. NO (search_type substructure)",
    split_molecules: "search each molecule a class, substructure, similarity search or batch file finds on its own, rather than all of them as one",
    exclude_synthesis_libraries: "leave out the spectra of synthesis libraries (on by default)",
    find_chemical_analogues: "also find modified forms (chemical analogues) with a FASST modification search; exact structure searches only. While on, it sets mode FASST, modification_search and unmodified_found_in_same Raw file",
    add_to_existing: "add the molecules searched to those the page has, rather than replacing them",
    mode: "the raw data search: FASSTrecords (precomputed matches, fast; the default) or FASST (searched live, minutes; needed for modification searches and for other scores). A USI, spectrum or MassQL query is always searched with FASST. Each mode has its own precursor_ppm; min_score and min_matching_peaks carry over, raised to the mode's minimum",
    min_score: "the minimum cosine (or of the score chosen): FASSTrecords 0.7 to 1, FASST 0.3 to 1",
    min_matching_peaks: "the minimum number of matching peaks: FASSTrecords at least 3, FASST at least 1",
    min_annotation_rank: "FASSTrecords: keep a match only when its library spectrum ranks at most this high among those matching the scan (1 the best; 0 keeps every rank), 0 to 10",
    precursor_ppm: "the precursor m/z tolerance in ppm (default 30)",
    score: "FASST: cosine, entropy (spectral entropy) or reverse_cosine",
    ignore_unmatched_peaks_of: "score reverse_cosine: index (the raw data spectrum's unmatched peaks are ignored) or query (the query spectrum's)",
    fragment_tolerance_da: "FASST: the fragment m/z tolerance in Da (default 0.02)",
    modification_search: "FASST: also match spectra whose precursor m/z differs by a mass shift (modified molecules)",
    elimination_search: "modification search: shifts that lose mass",
    addition_search: "modification search: shifts that add mass",
    modification_formula: "modification search: one shift, as a formula, e.g. O (empties the two mass boxes)",
    modification_mass_da: "modification search: one shift, as a mass in Da, e.g. 15.9949",
    max_modification_mass_da: "modification search: any shift up to this mass in Da (default 100), when neither a formula nor a mass is given",
    only_report_modified_if_unmodified_found: "modification search: report a modified molecule only where the unmodified one was found too",
    unmodified_found_in_same: "where the unmodified one must have been found: Raw file, ATTRIBUTE_DatasetAccession (the dataset) or NCBITaxonomy (the organism)",
    show_molecule: "the molecule whose DomainMASST trees are shown",
    show_tree: "the DomainMASST tree shown",
  };

  const TOOL_DOC = `Tools. To use them, write one or more blocks exactly like this, each with one JSON object, and nothing after the last block:
\`\`\`tool
{"name": "set_input", "args": {"name": "caffeine"}}
\`\`\`
The page runs them in order, each on the page as the one before left it (so a setting that a run brings up can be set after that run, in the same reply), and answers with "Tool results:", one line per call; then go on. If a call fails, or the page shows an error after it, the calls after it are not run. Never make up a result.
- set_input {name | smiles | class_label | usi | massql | compendium | spectrum with precursor_mz}: fill ONE input box, as typing into it does (the other boxes and a batch file are emptied). A name is looked up on PubChem: the result says which compound and SMILES it found; add "suggestion" to take another of the names PubChem suggested. class_label must be one find_class lists. compendium: the name of a MassQL Compendium query (find_massql). spectrum: one peak per line, "m/z intensity".
- set_batch {rows: [{name, query?, type?, searchtype?, formula?, allowed_elements?}]}: several queries at once, as a CSV file added with "Add batch file" (at most BATCH_MAX rows). query: a SMILES, SMARTS, class label, USI or MassQL query; a row without one is looked up on PubChem by its name. type: class_label for a class label. searchtype for every row or none: exact, substructure, tanimoto, class_label, usi or massql (left out: BATCH_DEFAULT). formula and allowed_elements: as fixed_formula and allowed_element_difference, for substructure rows.
- clear_batch {}: remove the batch file.
- find_class {text}: the class labels (ClassyFire) that contain the text, with the number of molecules each finds.
- find_massql {text}: the MassQL Compendium queries whose name, authors or description contain the text.
- set {setting: value, ...}: change settings listed below, as clicking or typing does. A setting shown only once another is set (e.g. FASST's once mode is FASST) can be in the same call.
- run {button}: press a button listed below and wait until it is done (a raw data search can take minutes). The result says what the page showed.`;

  const RULES = `Rules:
- Read "The page now" before acting. Change only what the user asks for; leave the other settings as they are.
- For a compound the user names, use set_input name, or set_batch rows with a name and no query: the page looks the name up on PubChem. Never write SMILES, USIs or MassQL queries for named compounds from memory. You may write a SMILES or SMARTS for a structure or substructure the user describes in words; say what you wrote.
- Check what PubChem found. If it is not the compound meant, take another suggestion or ask.
- When the user asks for a search, set it up and press the run button(s). Don't run again what already ran with the same input and settings.
- If a step fails, or the page shows an error or warning, say so plainly and suggest a fix. Don't repeat a failing step more than once.
- After a run, say briefly what was searched, with which settings, and what the page reported, with its numbers. Don't claim more than the results say: you see only the counts they list, not the plots, tables, maps or trees.
- If you can't do what the user asks with these tools, say so and say what the page offers instead. Ask when a request is unclear.
- Answer briefly, in Markdown, in the user's language.`;

  const DOMAIN = `StructureMASST finds where a molecule occurs in public mass spectrometry data, in two steps. The library search finds the molecule's MS/MS spectra in GNPS2's public spectral libraries: of the exact structure, of library molecules that contain a substructure (a SMARTS pattern), of a ClassyFire class's molecules, or of molecules similar by Tanimoto score. The raw data search then finds those spectra in public metabolomics raw data and lists the matching samples with their metadata (ReDU: body part, organism, disease, ...). A USI, a pasted spectrum or a MassQL query has no library search: it is searched as it is.`;

  // ---------------------------------------------------------------- state
  let input = null;          // the page's StructureInput
  let surface = null;        // what the page registered (attach)
  let resolveAttached = null;
  const attached = new Promise((r) => { resolveAttached = r; });
  const limitsP = api("/api/limits").catch(() => ({}));
  let aiOn = false;          // the server has the box on
  limitsP.then((l) => { aiOn = !!l.ai; });
  let history = [];          // [{role, content}], without the system message
  let items = [];            // what the chat shows, kept with the conversation
  let busy = null;           // the AbortController of the message being answered
  let runsLeft = MAX_RUNS;
  let aiFile = null;         // the batch file the AI made: {file, rows}
  let lastRuns = {};         // each run button: the input and settings it was last pressed with
  const ui = {};

  // this tab's conversation on this page, as it was left (run at the end, once
  // everything it uses is defined)
  function restoreKept() {
    try {
      const kept = JSON.parse(sessionStorage.getItem(STORE_KEY) || "null");
      if (kept && Array.isArray(kept.history) && Array.isArray(kept.items)) { history = kept.history; items = kept.items; }
      if (kept && kept.lastRuns && typeof kept.lastRuns === "object") lastRuns = kept.lastRuns;
    } catch (e) { /* nothing kept */ }
    const last = history[history.length - 1];
    if (last && last.role === "user") {
      let start = history.length - 1;
      while (start > 0 && isResults(history[start])) start--;
      closeTurn(start, "Interrupted: the page was left");
    }
  }

  function save() {
    try { sessionStorage.setItem(STORE_KEY, JSON.stringify({ history, items: items.slice(-200), lastRuns })); } catch (e) { /* storage full or off */ }
  }

  const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
  const tick = () => sleep(30); // after the page's handlers and what they draw
  const hiddenEl = (el) => !el || !el.isConnected || !!el.closest(".hidden, [hidden]");
  const clip = (s, n) => (s.length > n ? `${s.slice(0, n)}…` : s);
  const shownText = (el) => (el ? clip((el.innerText || el.textContent || "").replace(/\s+\n/g, "\n").replace(/[ \t]+/g, " ").trim(), 1500) : "");

  // ---------------------------------------------------------------- the box
  // The "AI" column of the row of input boxes; removed again where the server
  // has the box off.
  function box(inp) {
    input = inp;
    ui.launch = h("button", { type: "button", class: "ai-launch", onclick: () => open(true) }, launchText());
    const col = h("div", { class: "ai-col" },
      h("label", { class: "field" }, "AI", h("span", { class: "help", title: HELP }, " ⓘ")), ui.launch);
    const launch = ui.launch;
    limitsP.then((l) => {
      if (!l.ai) {
        const row = col.parentElement;
        const or = col.previousElementSibling;
        if (or && or.classList.contains("or")) or.remove();
        col.remove();
        if (row) row.classList.replace("input-row-7", "input-row-6");
        return;
      }
      makePill();
      // the row hidden (a tool page taking the session's results) or shown again
      if (window.ResizeObserver) new ResizeObserver(showPill).observe(launch);
      if (items.length) buildPanel();
      showPill();
    });
    return col;
  }

  // The chat's button at the window's corner: while the chat is minimized with a
  // conversation, or while the row of boxes (and the AI box in it) is not shown.
  function makePill() {
    if (ui.pill) return;
    ui.pill = h("button", { type: "button", class: "ai-pill hidden", title: "Describe a search to the AI", onclick: () => open(true) }, "✦ AI");
    document.body.append(ui.pill);
  }

  function launchText() {
    return busy ? "The AI is working…" : history.length ? "Continue the chat…" : "Describe a search…";
  }

  // The page's controls and buttons, once it has them (see the pages' scripts).
  function attach(s) {
    surface = s;
    resolveAttached(s);
    // a press of a run button by the visitor: what it was pressed with (before
    // the page's own handler, so as the page was)
    document.addEventListener("click", (e) => {
      const b = e.target && e.target.closest ? e.target.closest("button") : null;
      if (!aiOn || !b || b.disabled) return;
      for (const [key, r] of Object.entries(surface.runners)) if (r.button() === b) noteRun(key);
    }, true);
  }

  // what a run button was pressed with: the input boxes, in short, and the
  // settings shown, kept for this tab and page
  function noteRun(key) {
    const s = inputState() || {};
    const what = {};
    for (const k of ["batch_file", "usi", "spectrum", "massql", "name", "smiles", "class_label"]) if (s[k] !== undefined) what[k] = s[k];
    if (s.pubchem) what.smiles = s.pubchem.edited_smiles || s.pubchem.smiles;
    const settings = {};
    for (const [k, els] of controls()) settings[k] = describe(els).value;
    lastRuns[key] = Object.assign(s.boxes_shown === false ? {} : { input: what }, { settings });
    save();
  }

  // ---------------------------------------------------------------- the client
  let clientP = null;
  function loadClient() {
    if (!clientP) {
      clientP = limitsP.then((l) => {
        if (!l.ai) throw new Error("The AI box is turned off on this server.");
        if (window.GNPS2AI) return;
        if (l.ai !== DEFAULT_BASE) window.GNPS2AI_BASE = l.ai;
        return new Promise((resolve, reject) => {
          const s = document.createElement("script");
          s.src = CLIENT;
          s.onload = () => (window.GNPS2AI ? resolve() : reject(new Error("GNPS2's AI client did not start.")));
          s.onerror = () => reject(new Error("GNPS2's AI client could not be loaded from apps.gnps2.org."));
          document.head.append(s);
        });
      });
      clientP.catch(() => { clientP = null; }); // tried again at the next opening
    }
    return clientP;
  }
  const signedIn = () => !!(window.GNPS2AI && GNPS2AI.current);

  // ---------------------------------------------------------------- the panel
  function buildPanel() {
    if (ui.panel) return;
    ui.model = h("select", { class: "ai-model hidden", title: "The AI model that answers", "aria-label": "AI model",
      onchange: () => { try { localStorage.setItem(TIER_KEY, ui.model.value); } catch (e) { /* off */ } } });
    ui.signin = h("div", { class: "ai-signin" });
    ui.log = h("div", { class: "ai-log", "aria-live": "polite" });
    ui.text = h("textarea", { rows: 2, placeholder: "Describe a search… (Enter sends, Shift+Enter starts a new line)", "aria-label": "Message to the AI" });
    ui.text.addEventListener("keydown", (e) => {
      if (e.key === "Enter" && !e.shiftKey && !e.isComposing) { e.preventDefault(); send(); }
    });
    ui.send = h("button", { type: "submit", class: "primary" }, "Send");
    ui.stop = h("button", { type: "button", class: "hidden", onclick: () => { if (busy) busy.abort(); } }, "Stop");
    ui.clear = h("button", { type: "button", title: "Start a new conversation", onclick: clearChat }, "Clear");
    const form = h("form", { class: "ai-form", onsubmit: (e) => { e.preventDefault(); send(); } },
      ui.text, h("div", { class: "ai-actions" }, ui.send, ui.stop, ui.clear), h("div", { class: "ai-note" }, NOTE));
    ui.panel = h("section", { class: "ai-panel", role: "dialog", "aria-label": "AI search" },
      h("div", { class: "ai-head" }, h("span", { class: "ai-title" }, "✦ AI search"), ui.model,
        h("button", { type: "button", class: "ai-min", title: "Minimize", "aria-label": "Minimize", onclick: minimize }, "−")),
      ui.signin, ui.log, form);
    ui.panel.addEventListener("keydown", (e) => { if (e.key === "Escape") minimize(); });
    makePill();
    document.body.append(ui.panel);
    ui.log.addEventListener("click", (e) => {
      const ex = e.target.closest(".ai-example");
      if (ex && !ui.text.disabled) { ui.text.value = ex.textContent; ui.text.focus(); }
    });
    window.addEventListener("gnps2ai:change", () => {
      if (signedIn() && !ui.modelsLoaded) loadModels();
      if (!signedIn()) { ui.modelsLoaded = false; ui.model.classList.add("hidden"); }
      refresh();
    });
    if (items.length) items.forEach(drawItem); else intro();
    refresh();
  }

  async function open(focus) {
    buildPanel();
    ui.panel.classList.add("open");
    ui.pill.classList.add("hidden");
    try {
      await loadClient();
    } catch (e) {
      ui.signin.replaceChildren(h("div", { class: "msg error" }, e.message));
      return;
    }
    if (!ui.mounted) { ui.mounted = true; GNPS2AI.mount(ui.signin, { blurb: "to describe searches to the AI" }); }
    refresh();
    if (focus && !ui.text.disabled) ui.text.focus();
    scroll();
  }

  function minimize() {
    ui.panel.classList.remove("open");
    showPill();
    if (!rowGone()) ui.launch.focus();
    else if (!ui.pill.classList.contains("hidden")) ui.pill.focus();
  }

  const rowGone = () => !ui.launch || !ui.launch.isConnected || ui.launch.offsetParent === null;
  function showPill() {
    if (!ui.pill) return;
    const opened = ui.panel && ui.panel.classList.contains("open");
    ui.pill.classList.toggle("hidden", opened || !(history.length || busy || rowGone()));
  }

  function refresh() {
    if (ui.launch) ui.launch.textContent = launchText();
    if (!ui.panel) return;
    const on = signedIn();
    ui.text.disabled = !on;
    ui.send.disabled = !on || !!busy;
    ui.stop.classList.toggle("hidden", !busy);
    ui.clear.disabled = !!busy;
    ui.model.disabled = !!busy;
    ui.signin.classList.toggle("hidden", on);
    if (ui.pill) ui.pill.textContent = busy ? "✦ The AI is working…" : "✦ AI";
    showPill();
  }

  // the models of the service; one whose id or label starts with "ucr" (hosted
  // at UCR) first, as the lab's apps have it, unless another was picked here
  function loadModels() {
    GNPS2AI.models().then((m) => {
      ui.model.replaceChildren(...(m.tiers || []).map((t) => {
        const mult = Number(t.quota_multiplier);
        return h("option", { value: t.tier, title: t.model }, (t.label || t.model) + (mult && mult !== 1 ? ` (${mult}× quota)` : ""));
      }));
      let kept = null;
      try { kept = localStorage.getItem(TIER_KEY); } catch (e) { kept = null; }
      const ucr = (m.tiers || []).find((t) => /^ucr/i.test(t.model || "") || /^ucr/i.test(t.label || ""));
      const tiers = (m.tiers || []).map((t) => t.tier);
      ui.model.value = kept && tiers.includes(kept) ? kept : ucr ? ucr.tier : m.default_tier;
      ui.modelsLoaded = ui.model.options.length > 0;
      ui.model.classList.toggle("hidden", !ui.modelsLoaded || m.tiers_enabled === false);
    }, (e) => addItem({ k: "err", t: e.message }));
  }

  // ---------------------------------------------------------------- the chat log
  function scroll() { if (ui.log) ui.log.scrollTop = ui.log.scrollHeight; }

  function intro() {
    const ex = (surface && surface.examples) || [];
    ui.log.replaceChildren(h("div", { class: "ai-intro" },
      h("p", {}, "Describe what to search for, and how. The AI fills in this page's boxes and settings and presses its buttons, as you could yourself, and lists each step here."),
      ex.length ? h("p", {}, "For example:") : null,
      ...ex.map((t) => h("button", { type: "button", class: "ai-example" }, t))));
    if (!surface) attached.then(() => { if (!items.length && ui.log.querySelector(".ai-intro")) intro(); });
  }

  // an entry of the chat: k user | bot | step | err | meta
  function addItem(it) {
    if (ui.log.querySelector(".ai-intro")) ui.log.replaceChildren();
    items.push(it);
    const el = drawItem(it);
    save();
    return el;
  }

  function drawItem(it) {
    let el;
    if (it.k === "user") el = h("div", { class: "ai-msg ai-user" }, it.t);
    else if (it.k === "bot") { el = h("div", { class: "ai-msg ai-bot" }); renderMd(el, it.t); }
    else if (it.k === "step") {
      el = h("div", { class: `ai-step${it.ok === false ? " failed" : ""}` },
        h("details", {}, h("summary", { title: it.t }, `${it.ok === false ? "✗" : "✓"} ${it.t}`), h("pre", {}, it.d || "")));
    } else if (it.k === "err") el = h("div", { class: "ai-msg ai-err" }, it.t);
    else el = h("div", { class: "ai-meta" }, it.t);
    ui.log.append(el);
    scroll();
    return el;
  }

  // Small safe Markdown: the text is escaped first, then a few rules apply.
  function esc(s) { return s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;"); }
  function inline(s) {
    return esc(s).replace(/`([^`]+)`/g, "<code>$1</code>").replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");
  }
  function renderMd(host, src) {
    host.replaceChildren();
    const lines = src.replace(/\r\n/g, "\n").split("\n");
    let para = [], list = null;
    const flush = () => {
      if (!para.length) return;
      const p = document.createElement("p");
      p.innerHTML = para.map(inline).join("<br>");
      host.append(p);
      para = [];
    };
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i];
      if (/^\s*```/.test(l)) {
        flush(); list = null;
        const code = [];
        for (i++; i < lines.length && !/^\s*```/.test(lines[i]); i++) code.push(lines[i]);
        host.append(h("pre", {}, h("code", {}, code.join("\n"))));
        continue;
      }
      const head = l.match(/^\s*#{1,6}\s+(.*)$/);
      if (head) { flush(); list = null; const e = document.createElement("h4"); e.innerHTML = inline(head[1]); host.append(e); continue; }
      const ul = l.match(/^\s*[-*+]\s+(.*)$/), ol = l.match(/^\s*\d+[.)]\s+(.*)$/);
      if (ul || ol) {
        flush();
        const tag = ol ? "OL" : "UL";
        if (!list || list.tagName !== tag) { list = document.createElement(tag); host.append(list); }
        const li = document.createElement("li");
        li.innerHTML = inline((ul || ol)[1]);
        list.append(li);
        continue;
      }
      if (!l.trim()) { flush(); continue; }
      list = null;
      para.push(l);
    }
    flush();
  }

  function clearChat() {
    if (busy) return;
    history = [];
    items = [];
    runsLeft = MAX_RUNS;
    save();
    intro();
    refresh();
    ui.text.focus();
  }

  // ---------------------------------------------------------------- the AI's replies
  // The text shown: without the tool blocks (and one half-written at the end).
  function visibleText(t) {
    t = t.replace(/```tool\s*\n[\s\S]*?```/g, "");
    const open = t.indexOf("```tool");
    if (open >= 0) t = t.slice(0, open);
    return t.trim();
  }

  function toolCalls(t) {
    const out = [];
    const re = /```tool\s*\n([\s\S]*?)```/g;
    let m;
    while ((m = re.exec(t))) {
      try {
        const j = JSON.parse(m[1].trim());
        const args = j.args || j.arguments || {};
        out.push({ name: String(j.name || j.tool || ""), args: args && typeof args === "object" && !Array.isArray(args) ? args : {} });
      } catch (e) {
        out.push({ name: "(not readable)", args: {}, error: `The tool block was not valid JSON: ${e.message}` });
      }
    }
    return out;
  }

  // The conversation as sent: older turns left out beyond HISTORY_CHARS (a turn
  // starts with a message of the user's, not with tool results).
  function sentHistory() {
    let start = 0;
    const size = (from) => history.slice(from).reduce((n, m) => n + m.content.length, 0);
    while (size(start) > HISTORY_CHARS) {
      let next = start + 1;
      while (next < history.length && !(history[next].role === "user" && !isResults(history[next]))) next++;
      if (next >= history.length - 1) break; // the current turn stays whole
      start = next;
    }
    return history.slice(start);
  }
  function isResults(m) { return m.role === "user" && m.content.startsWith("Tool results:"); }

  // A turn that did not end with an answer (stopped, or failed): its steps are
  // kept as one message of the AI's, so the conversation goes on from there; a
  // turn without steps is taken back, its text put back in the box.
  function closeTurn(start, why) {
    const steps = [];
    for (let i = start + 1; i < history.length; i++) {
      if (isResults(history[i])) steps.push(history[i].content.replace(/^Tool results:\n/, ""));
    }
    if (!steps.length) {
      if (!/^Failed/.test(why)) {
        history.splice(start + 1, history.length, { role: "assistant", content: `(${why}, before any step.)` });
        return null;
      }
      const text = history[start].content;
      history.splice(start);
      return text;
    }
    history.splice(start + 1, history.length, { role: "assistant", content: `(${why}. The steps done before:\n${clip(steps.join("\n"), 4000)})` });
    return null;
  }

  async function send() {
    const text = ui.text.value.trim();
    if (!text || busy || !signedIn()) return;
    await attached;
    ui.text.value = "";
    const start = history.length;
    history.push({ role: "user", content: text });
    addItem({ k: "user", t: text });
    busy = new AbortController();
    const signal = busy.signal;
    runsLeft = MAX_RUNS;
    refresh();
    let usedIn = 0, usedOut = 0, model = "", left = null, answered = false;
    let bubble = null, partial = "", line = null; // the reply being written, the step under way
    let results = null; // the results of this round's steps, until they are sent
    const t0 = performance.now();
    try {
      for (let round = 0; ; round++) {
        if (round >= MAX_ROUNDS) {
          addItem({ k: "err", t: `Stopped after ${MAX_ROUNDS} rounds of steps. Send a message to go on.` });
          closeTurn(start, `Stopped after ${MAX_ROUNDS} rounds`);
          break;
        }
        bubble = h("div", { class: "ai-msg ai-bot" }, "…");
        partial = "";
        if (ui.log.querySelector(".ai-intro")) ui.log.replaceChildren();
        ui.log.append(bubble);
        scroll();
        const r = await GNPS2AI.chat({
          messages: [{ role: "system", content: await systemPrompt() }].concat(sentHistory()),
          tier: ui.modelsLoaded ? ui.model.value : undefined,
          signal,
          onDelta: (d, soFar) => {
            const v = visibleText(soFar);
            partial = v;
            if (v) renderMd(bubble, v); else bubble.textContent = "…";
            scroll();
          },
        });
        const u = r.usage || {};
        usedIn += u.prompt_tokens || 0;
        usedOut += u.completion_tokens || 0;
        model = r.model;
        left = r.tokens_remaining_this_hour;
        history.push({ role: "assistant", content: r.text });
        bubble.remove();
        bubble = null;
        const shown = visibleText(r.text);
        if (shown) addItem({ k: "bot", t: shown });
        const calls = toolCalls(r.text);
        if (!calls.length) { answered = true; break; }
        results = [];
        let failed = null; // the first step that failed: the ones after it are not run
        for (const c of calls) {
          if (signal.aborted) throw new DOMException("Stopped", "AbortError");
          if (failed) {
            results.push(`${c.name}: ${JSON.stringify({ skipped: `not run: ${failed} failed before it` })}`);
            addItem({ k: "step", t: `${stepTitle(c, null)}: not run`, ok: false, d: JSON.stringify({ args: c.args }, null, 1).slice(0, 6000) });
            continue;
          }
          line = h("div", { class: "ai-step running" }, `… ${stepTitle(c, null)}`);
          ui.log.append(line);
          scroll();
          const res = await runTool(c, signal);
          line.remove();
          line = null;
          const ok = !(res.error || res.errors || res.page_shows_an_error);
          if (!ok) failed = c.name;
          addItem({ k: "step", t: stepTitle(c, res), ok, d: JSON.stringify({ args: c.args, result: res }, null, 1).slice(0, 6000) });
          let json = JSON.stringify(res);
          if (json.length > RESULT_CHARS) json = `${json.slice(0, RESULT_CHARS)} …(cut)`;
          results.push(`${c.name}: ${json}`);
        }
        history.push({ role: "user", content: `Tool results:\n${results.join("\n")}` });
        results = null;
        save();
      }
      if (answered) {
        addItem({ k: "meta", t: `${model} · ${usedIn.toLocaleString("en-US")} in / ${usedOut.toLocaleString("en-US")} out · ${((performance.now() - t0) / 1000).toFixed(1)} s` +
          (left !== null && left !== undefined ? ` · ${Number(left).toLocaleString("en-US")} tokens left this hour` : "") });
      }
    } catch (e) {
      if (line) line.remove();
      if (bubble) bubble.remove();
      // the steps of the round it stopped in count as done (see closeTurn)
      if (results && results.length) history.push({ role: "user", content: `Tool results:\n${results.join("\n")}` });
      if (e && e.name === "AbortError") {
        if (bubble && partial) addItem({ k: "bot", t: partial });
        addItem({ k: "meta", t: "Stopped." });
        closeTurn(start, "Stopped by the user");
      } else {
        let m = e && e.message ? e.message : String(e);
        if (e && e.code === "unreachable") m = "GNPS2's AI service could not be reached from this page.";
        else if (/pick a different model/i.test(m)) m = m.replace(/from the Model menu at the top right/i, "from the menu at the top of this chat");
        addItem({ k: "err", t: m });
        const back = closeTurn(start, `Failed: ${m}`);
        if (back !== null && !ui.text.value) ui.text.value = back;
      }
    } finally {
      busy = null;
      save();
      refresh();
      if (ui.panel.classList.contains("open") && !ui.text.disabled) ui.text.focus();
    }
  }

  async function runTool(c, signal) {
    if (c.error) return { error: c.error };
    const fn = Object.prototype.hasOwnProperty.call(TOOLS, c.name) ? TOOLS[c.name] : null;
    if (!fn) return { error: `There is no tool "${c.name}". The tools: ${Object.keys(TOOLS).join(", ")}.` };
    try {
      const r = await fn(c.args, signal);
      return r && typeof r === "object" ? r : { done: true };
    } catch (e) {
      if (e && e.name === "AbortError") throw e;
      return { error: e && e.message ? e.message : String(e) };
    }
  }

  // ---------------------------------------------------------------- the page as the AI sees it
  // The settings the AI may change: the controls marked data-ai that are shown,
  // by key, in the page's order.
  function controls() {
    const out = new Map();
    for (const el of document.querySelectorAll("#main [data-ai]")) {
      if (hiddenEl(el)) continue;
      const key = el.dataset.ai;
      if (!out.has(key)) out.set(key, []);
      out.get(key).push(el);
    }
    return out;
  }

  const kindOf = (el) => (el.type === "radio" ? "radio" : el.type === "checkbox" ? "check" : el.tagName === "SELECT" ? "select" : "text");
  const aiValue = (el) => el.dataset.aiValue || el.value;
  const optionsOf = (sel) => [...sel.options].filter((o) => o.value !== "");
  const isNumber = (el) => el.type === "number" || el.hasAttribute("data-ai-number") || numAttr(el, "min") !== null || numAttr(el, "max") !== null;
  function numAttr(el, name) {
    const v = el.getAttribute(name) !== null ? el.getAttribute(name) : el.getAttribute(`data-ai-${name}`);
    return v !== null && v !== "" && Number.isFinite(Number(v)) ? Number(v) : null;
  }

  function describe(els) {
    const el = els[0];
    const kind = kindOf(el);
    const d = {};
    if (kind === "radio") {
      const on = els.find((e) => e.checked);
      d.value = on ? aiValue(on) : null;
      d.allowed = els.map(aiValue);
      if (els.every((e) => e.disabled)) d.fixed = true;
    } else if (kind === "check") {
      d.value = el.checked;
      if (el.disabled) d.fixed = true;
    } else if (kind === "select") {
      const on = el.selectedOptions[0];
      d.value = on && on.value !== "" ? aiValue(on) : null;
      const all = optionsOf(el).map(aiValue);
      d.allowed = all.length > 40 ? all.slice(0, 40).concat([`… and ${all.length - 40} more`]) : all;
      if (el.disabled) d.fixed = true;
    } else {
      d.value = isNumber(el) && el.value !== "" && Number.isFinite(Number(el.value)) ? Number(el.value) : el.value;
      const lo = numAttr(el, "min"), hi = numAttr(el, "max");
      if (lo !== null) d.min = lo;
      if (hi !== null) d.max = hi;
      if (el.disabled) d.fixed = true;
    }
    return d;
  }

  // what the input boxes hold, as the page shows it
  function inputState() {
    if (!input) return null;
    const s = input.st;
    const out = {};
    if (hiddenEl(input.el.nameInput)) out.boxes_shown = false;
    if (input.file) {
      out.batch_file = input.file.name;
      if (aiFile && aiFile.file === input.file) out.batch_rows = aiFile.rows;
    }
    if (s.usi) out.usi = s.usi;
    else if (s.spectrum) out.spectrum = { lines: s.spectrum.split("\n").length, precursor_mz: s.precursorMz || null };
    else if (s.massql) {
      const q = input.compendiumQuery();
      out.massql = q ? { compendium: q.name } : clip(s.massql, 300);
    } else if (s.nameQuery) {
      out.name = s.nameQuery;
      out.pubchem = { suggestions: (s.suggestions || []).slice(0, 8), chosen: s.nameChoice, smiles: s.smiles || null };
      if (s.newSmiles && s.newSmiles !== s.smiles) out.pubchem.edited_smiles = s.newSmiles;
      if (s.nameWarning) out.pubchem.warning = s.nameWarning;
    } else if (s.smiles) out.smiles = input.effective();
    else if (s.classLabel) out.class_label = s.classLabel;
    if (input.type) out.read_as = input.type;
    const notes = [...input.preview.querySelectorAll(".msg")].map((m) => shownText(m)).filter(Boolean);
    if (notes.length) out.page_says = notes;
    return out;
  }

  async function snapshot() {
    const settings = {};
    for (const [key, els] of controls()) settings[key] = describe(els);
    const buttons = {};
    for (const [key, r] of Object.entries(surface.runners)) {
      const b = r.button();
      buttons[key] = !b || hiddenEl(b) ? "not shown" : b.disabled ? "busy" : "ready";
    }
    let results = null;
    try { results = await surface.summary(); } catch (e) { results = { error: e.message }; }
    const out = { input: inputState(), settings, buttons, results };
    if (Object.keys(lastRuns).length) out.buttons_last_pressed_with = lastRuns;
    return out;
  }

  async function systemPrompt() {
    const s = surface;
    const l = await limitsP;
    const keys = s.keys.map((k) => `- ${k}: ${KEY_DOCS[k] || ""}`).join("\n");
    const buttons = Object.entries(s.runners).map(([k, r]) => `- ${k}: "${r.label}": ${r.doc}`).join("\n");
    return [
      `You are the AI box of ${s.page === "StructureMASST" ? "StructureMASST's main page" : `StructureMASST's ${s.page} page`} (structure-masst.gnps2.org, by the Wang lab of GNPS2). You set up and run searches for the user with the tools below. They work this page's own input boxes, settings and buttons, exactly as the user could by hand, and you can do nothing else: no other pages, websites, files or data, and no changes to results.`,
      "",
      DOMAIN,
      s.about,
      "",
      TOOL_DOC.replace("BATCH_MAX", String(l.batch_queries || 100)).replace("BATCH_DEFAULT", s.batchDefault),
      "",
      "Settings (set), when shown:",
      keys,
      s.notShown || "",
      "",
      "Buttons (run):",
      buttons,
      "",
      RULES,
      "",
      "The page now (input boxes, settings shown with their values and what they allow, buttons, results, and what each button was last pressed with: the results are of those runs, not of settings changed since):",
      JSON.stringify(await snapshot()),
    ].join("\n");
  }

  // a line of the chat for a step: what was done, in the page's words
  function stepTitle(c, res) {
    const a = c.args || {};
    const err = res && res.error ? `: ${res.error}` : "";
    const val = (v) => clip(typeof v === "string" ? v : JSON.stringify(v), 80);
    switch (c.name) {
      case "set_input": {
        const k = ["name", "smiles", "class_label", "usi", "massql", "compendium", "spectrum"].find((x) => a[x] !== undefined);
        const label = { name: "Chemical name", smiles: "SMILES/SMARTS", class_label: "Class Label", usi: "USI", massql: "MassQL query",
          compendium: "MassQL Compendium query", spectrum: "Spectrum" }[k] || "Input";
        let found = "";
        if (res && !res.error && k === "name" && res.pubchem) found = res.pubchem.smiles ? ` → PubChem: ${res.pubchem.chosen} (${clip(res.pubchem.smiles, 60)})` : " → PubChem found no structure";
        return `${label}: ${k === "spectrum" ? `${String(a.spectrum).split("\n").length} peaks` : val(a[k] === undefined ? "" : a[k])}${found}${err}`;
      }
      case "set_batch": {
        const n = Array.isArray(a.rows) ? a.rows.length : 0;
        return `Batch file of ${n} row${n === 1 ? "" : "s"}${res && !res.error ? `: ${res.batch_file}` : ""}${err}`;
      }
      case "clear_batch": return `Remove the batch file${err}`;
      case "find_class": return `Find class labels with "${val(a.text || "")}"${res && !res.error ? `: ${res.found} found` : ""}${err}`;
      case "find_massql": return `Find MassQL Compendium queries with "${val(a.text || "")}"${res && !res.error ? `: ${res.found} found` : ""}${err}`;
      case "set": {
        const done = res && res.set ? Object.entries(res.set) : Object.entries(a);
        const parts = done.map(([k, v]) => `${k} = ${val(v)}`);
        const bad = res && res.errors ? `${parts.length ? "; " : ""}not set: ${Object.keys(res.errors).join(", ")}` : "";
        return `Settings: ${clip(parts.join(", "), 160)}${bad}${err}`;
      }
      case "run": {
        const r = surface && surface.runners[a.button];
        return `Press "${r ? r.label : a.button}"${res && res.stopped ? ": stopped waiting" : ""}${err}`;
      }
      default: return `${c.name} ${val(a)}${err}`;
    }
  }

  // ---------------------------------------------------------------- the tools
  function needInput() {
    if (!input) throw new Error("This page has no input boxes.");
    if (hiddenEl(input.el.nameInput)) {
      throw new Error("The input boxes are not shown: they belong to searching from here (set source to search first).");
    }
    return input;
  }

  // a value the control offers: its value, or its label, in any case
  function pick(options, wanted, key) {
    const w = String(wanted).trim().toLowerCase();
    const hit = options.find((o) => o.value === String(wanted)) ||
      options.find((o) => o.value.toLowerCase() === w || o.label.toLowerCase() === w);
    if (!hit) throw new Error(`${JSON.stringify(wanted)} is not offered for ${key}; it takes ${options.map((o) => o.value).join(", ")}.`);
    return hit;
  }

  function asBool(v, key) {
    if (v === true || v === false) return v;
    const s = String(v).trim().toLowerCase();
    if (["true", "yes", "on", "1"].includes(s)) return true;
    if (["false", "no", "off", "0"].includes(s)) return false;
    throw new Error(`${key} takes true or false.`);
  }

  function labelOf(el) {
    const l = el.closest("label");
    return l ? l.textContent.trim() : el.value;
  }

  // Change one setting as the visitor would, and say what the page holds after.
  async function setControl(key, els, value) {
    const el = els[0];
    const kind = kindOf(el);
    const fixed = `${key} cannot be changed now: the page fixes it (see the notes under it).`;
    const section = el.closest("details");
    if (section && !section.open) section.open = true;
    if (kind === "radio") {
      const hit = pick(els.map((e) => ({ value: aiValue(e), label: labelOf(e), el: e })), value, key);
      if (hit.el.disabled) throw new Error(fixed);
      if (!hit.el.checked) { hit.el.click(); await tick(); }
    } else if (kind === "check") {
      const v = asBool(value, key);
      if (el.disabled) throw new Error(fixed);
      if (el.checked !== v) { el.click(); await tick(); }
    } else if (kind === "select") {
      const hit = pick(optionsOf(el).map((o) => ({ value: aiValue(o), label: o.textContent.trim(), el: o })), value, key);
      if (el.disabled) throw new Error(fixed);
      if (el.value !== hit.el.value) {
        el.value = hit.el.value;
        SMA.refreshSelect(el);
        el.dispatchEvent(new Event("change", { bubbles: true }));
        await tick();
      }
    } else {
      if (el.disabled || el.readOnly) throw new Error(fixed);
      let text = value === null || value === undefined ? "" : String(value).trim();
      if (text.length > 200) throw new Error(`${key}: at most 200 characters.`);
      const lo = numAttr(el, "min"), hi = numAttr(el, "max");
      if (isNumber(el)) {
        const n = Number(text);
        if (text === "" || !Number.isFinite(n)) throw new Error(`${key} takes a number.`);
        if ((lo !== null && n < lo) || (hi !== null && n > hi)) {
          throw new Error(`${key} takes a number from ${lo === null ? "any" : lo} to ${hi === null ? "any" : hi}.`);
        }
        text = String(n);
      }
      el.value = text;
      el.dispatchEvent(new Event("input", { bubbles: true }));
      el.dispatchEvent(new Event("change", { bubbles: true }));
      await tick();
    }
    const now = controls().get(key);
    return now ? describe(now).value : "(set; no longer shown)";
  }

  // the batch file's text: RFC 4180 quoting
  const csvCell = (v) => (/[",\n\r]/.test(v) ? `"${v.replace(/"/g, '""')}"` : v);
  const BATCH_TYPES = ["class_label", "massql", "usi", "smiles", "smarts"];
  const SEARCH_TYPES = ["exact", "substructure", "tanimoto", "class_label", "usi", "massql"];

  const TOOLS = {
    async set_input(a) {
      const kinds = ["name", "smiles", "class_label", "usi", "massql", "compendium", "spectrum"];
      const given = kinds.filter((k) => a[k] !== undefined && a[k] !== null && String(a[k]).trim() !== "");
      if (given.length !== 1) throw new Error(`Give exactly one of ${kinds.join(", ")}.`);
      const k = given[0];
      const v = String(a[k]).trim();
      if (v.length > 20000) throw new Error("That is too long for a box.");
      const inp = needInput();
      if (inp.file) await inp.setFile(null); // the box is the input, as with "Remove file"
      const el = inp.el;
      if (k === "name") {
        el.nameInput.value = v;
        await inp.onName();
        if (a.suggestion) {
          const s = inp.st.suggestions.find((x) => x.toLowerCase() === String(a.suggestion).trim().toLowerCase());
          if (!s) throw new Error(`"${a.suggestion}" is not one of PubChem's suggestions: ${inp.st.suggestions.join("; ") || "none"}.`);
          el.nameSuggest.querySelector("select").value = s;
          await inp.onChoice(s);
        }
      } else if (k === "smiles") {
        el.smilesInput.value = v;
        inp.onSmiles();
      } else if (k === "class_label") {
        for (let i = 0; i < 50 && el.classSel.options.length < 2; i++) await sleep(100);
        const o = optionsOf(el.classSel).find((x) => x.value.toLowerCase() === v.toLowerCase());
        if (!o) throw new Error(`"${v}" is not one of the class labels (find_class lists them).`);
        el.classSel.value = o.value;
        SMA.refreshSelect(el.classSel);
        inp.onClass();
      } else if (k === "usi") {
        el.usiInput.value = v;
        inp.onUsi();
      } else if (k === "massql") {
        el.massqlInput.value = v;
        inp.onMassql();
      } else if (k === "compendium") {
        const q = inp.comp && inp.comp.offered.find((x) => x.name.toLowerCase() === v.toLowerCase());
        if (!q) throw new Error(`"${v}" is not a query of the MassQL Compendium (find_massql lists them).`);
        el.compSel.value = q.name;
        SMA.refreshSelect(el.compSel);
        inp.onCompendium();
      } else {
        el.spectrumInput.value = v;
        el.pmzInput.value = a.precursor_mz === undefined || a.precursor_mz === null ? "" : String(a.precursor_mz).trim();
        inp.onSpectrum();
      }
      await (inp.settled || null);
      return inputState();
    },

    async set_batch(a) {
      const rows = Array.isArray(a.rows) ? a.rows : null;
      if (!rows || !rows.length) throw new Error("rows: a list of {name, query?, ...}.");
      const lim = await limitsP;
      const max = lim.batch_queries || 100;
      if (rows.length > max) throw new Error(`A batch file takes at most ${max} rows.`);
      const inp = needInput();
      const done = [];
      for (let i = 0; i < rows.length; i++) {
        const r = typeof rows[i] === "string" ? { name: rows[i] } : rows[i] || {};
        const name = String(r.name || "").trim();
        let query = String(r.query || r.smiles || "").trim();
        if (!name && !query) throw new Error(`Row ${i + 1} has neither a name nor a query.`);
        const row = { name: name || `Input_${i + 1}` };
        if (!query) {
          // as typing the name into the name box: PubChem's first suggestion
          let p;
          try { p = await api(`/api/pubchem/suggest?q=${encodeURIComponent(name)}`); } catch (e) { p = { warning: e.message }; }
          if (!p.smiles) { done.push(Object.assign(row, { left_out: p.warning || "PubChem found no structure for this name" })); continue; }
          query = p.smiles;
          row.pubchem = (p.suggestions || [])[0] || name;
        }
        if (query.length > 20000) throw new Error(`Row ${i + 1}: the query is too long.`);
        row.query = query;
        for (const [k, allowed] of [["type", BATCH_TYPES], ["searchtype", SEARCH_TYPES]]) {
          if (r[k] === undefined || r[k] === null || r[k] === "") continue;
          const v = String(r[k]).trim().toLowerCase();
          if (!allowed.includes(v)) throw new Error(`Row ${i + 1}: ${k} takes ${allowed.join(", ")}.`);
          row[k] = v;
        }
        for (const k of ["formula", "allowed_elements"]) if (r[k]) row[k] = clip(String(r[k]).trim(), 100);
        done.push(row);
      }
      const ok = done.filter((r) => !r.left_out);
      if (!ok.length) return { error: "No row has a query.", rows: done };
      const withType = ok.filter((r) => r.searchtype).length;
      if (withType && withType !== ok.length) throw new Error("Give searchtype for every row, or for none.");
      const cols = ["name", "query", "type", "searchtype", "formula", "allowed_elements"].filter((c) => ok.some((r) => r[c]));
      const csv = [cols.join(","), ...ok.map((r) => cols.map((c) => csvCell(r[c] || "")).join(","))].join("\n") + "\n";
      const file = new File([csv], "ai_batch.csv", { type: "text/csv" });
      inp.clearBoxes(); // the file is the input (a box with a structure would come first)
      const link = h("a", { href: URL.createObjectURL(file), download: file.name }, "download it");
      if (!(await inp.setFile(file, h("span", { class: "small muted" }, " (made by the AI: ", link, ")")))) {
        throw new Error("The page refused the batch file (see the message under the boxes).");
      }
      aiFile = { file, rows: ok.length };
      return { batch_file: file.name, rows: done, columns: cols };
    },

    async clear_batch() {
      const inp = needInput();
      if (!inp.file) return { batch_file: null, note: "There was none." };
      await inp.setFile(null);
      return { batch_file: null };
    },

    async find_class(a) {
      const inp = needInput();
      const sel = inp.el.classSel;
      for (let i = 0; i < 50 && sel.options.length < 2; i++) await sleep(100);
      const q = String(a.text || "").trim().toLowerCase();
      if (!q) throw new Error("Give a text to look for.");
      const hits = optionsOf(sel).filter((o) => o.value.toLowerCase().includes(q))
        .map((o) => ({ class_label: o.value, molecules: o.dataset.count ? Number(o.dataset.count) : null }));
      hits.sort((x, y) => (x.class_label.toLowerCase() === q ? -1 : 0) - (y.class_label.toLowerCase() === q ? -1 : 0) ||
        x.class_label.length - y.class_label.length);
      return { found: hits.length, classes: hits.slice(0, 25) };
    },

    async find_massql(a) {
      const inp = needInput();
      for (let i = 0; i < 50 && !inp.comp; i++) await sleep(100);
      if (!inp.comp) throw new Error("The MassQL Compendium is not available now.");
      const q = String(a.text || "").trim().toLowerCase();
      if (!q) throw new Error("Give a text to look for.");
      const hits = inp.comp.offered.filter((x) => [x.name, x.by, x.description].some((t) => t && String(t).toLowerCase().includes(q)));
      return { found: hits.length, queries: hits.slice(0, 15).map((x) => ({ name: x.name, by: x.by || null, about: clip(String(x.description || ""), 200) })) };
    },

    async set(a) {
      const wanted = Object.entries(a);
      if (!wanted.length) throw new Error("Name the settings to change, e.g. {\"precursor_ppm\": 10}.");
      const done = {}, errors = {};
      let left = wanted;
      // a setting can be shown only once another is set: it is tried again after the others
      for (let pass = 0; pass < 3 && left.length; pass++) {
        const later = [];
        for (const [key, value] of left) {
          const els = controls().get(key);
          if (!els) { later.push([key, value]); continue; }
          try { done[key] = await setControl(key, els, value); } catch (e) { errors[key] = e.message; }
        }
        if (later.length === left.length) { left = later; break; }
        left = later;
      }
      for (const [key] of left) {
        errors[key] = surface.keys.includes(key)
          ? `${key} is not shown now. ${surface.notShown || ""}`.trim()
          : `This page has no setting ${key}.`;
      }
      return Object.assign({ set: done }, Object.keys(errors).length ? { errors } : {});
    },

    async run(a, signal) {
      const key = String(a.button || "");
      const r = Object.prototype.hasOwnProperty.call(surface.runners, key) ? surface.runners[key] : null;
      if (!r) throw new Error(`There is no button "${key}". The buttons: ${Object.keys(surface.runners).join(", ")}.`);
      const btn = r.button();
      if (!btn || hiddenEl(btn)) throw new Error(`"${r.label}" is not on the page now${r.when ? `: ${r.when}` : ""}.`);
      if (btn.disabled) throw new Error(`"${r.label}" cannot be pressed now: something is still running.`);
      if (runsLeft <= 0) throw new Error(`No more than ${MAX_RUNS} button presses for one message; tell the user what is left to run.`);
      runsLeft -= 1;
      refresh();
      noteRun(key);
      btn.scrollIntoView({ block: "nearest", behavior: "smooth" });
      const running = Promise.resolve(r.run()).then(() => "done");
      const stopped = new Promise((resolve) => signal.addEventListener("abort", () => resolve("stopped"), { once: true }));
      if ((await Promise.race([running, stopped])) === "stopped") {
        return { stopped: true, note: "The page goes on with it and shows the outcome when it ends." };
      }
      await tick();
      const st = r.status();
      return Object.assign({ pressed: r.label, page_says: shownText(st) || "(nothing)" },
        st && st.querySelector(".msg.error") ? { page_shows_an_error: true } : {},
        { results: await surface.summary() });
    },
  };

  // The library entries of a page's own searches, short (DomainMASST, LifeMASST, GeoMASST).
  async function libraryOf(page) {
    const lib = await api(`/api/${page}/library`);
    const list = (lib.groups || []).map((g) => ({ name: g.name, library_spectra: g.total_spectra }));
    return list.length > 40 ? list.slice(0, 40).concat([`… and ${list.length - 40} more`]) : list;
  }

  restoreKept();
  return { box, attach, libraryOf };
})();
