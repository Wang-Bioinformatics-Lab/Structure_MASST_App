// Shared helpers for all StructureMASST pages.
"use strict";

const SMA = (() => {
  // ---------- session (per browser tab; a link can carry one: ?session=<id>) ----------
  const SID_KEY = "structuremasst_sid";
  const PREV_KEY = "structuremasst_prev"; // address of the session left with "New session"
  const SID_RE = /^([0-9a-f]{12}|[0-9a-f]{32})$/;

  function storageGet(k) { try { return sessionStorage.getItem(k); } catch (e) { return null; } }
  function storageSet(k, v) { try { sessionStorage.setItem(k, v); } catch (e) { /* ignore */ } }
  function storageRemove(k) { try { sessionStorage.removeItem(k); } catch (e) { /* ignore */ } }

  // What the page was opened with, read before the address bar is rewritten.
  const linkQuery = new URLSearchParams(location.search);
  const linkSession = (linkQuery.get("session") || "").trim().toLowerCase();

  let sid = null;
  let ready = null;

  // The session in the link, else this tab's own - reopened if the server still
  // has it. One that is gone (old sessions are deleted on the server) is ignored
  // and a new session is started.
  function ensureSession() {
    if (!ready) {
      ready = (async () => {
        const wanted = linkSession || storageGet(SID_KEY) || "";
        const r = await fetch("/api/session", {
          method: "POST", headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ resume: SID_RE.test(wanted) ? wanted : null }),
        });
        if (!r.ok) throw new Error(`Could not start a session (${r.status}).`);
        const d = await r.json();
        sid = d.sid;
        storageSet(SID_KEY, sid);
        const prev = storageGet(PREV_KEY);
        if (prev) { storageRemove(PREV_KEY); sessionStarted(prev); }
        else if (wanted && !d.resumed) sessionGone(!!linkSession);
        syncUrl();
        return sid;
      })();
      ready.catch(() => { ready = null; });
    }
    return ready;
  }

  // "New session": an empty session and an empty form, as a browser refresh gave
  // under Streamlit. The session left behind stays on the server; its address
  // (offered on the new page, and in the browser history) reopens it.
  function newSession() {
    const prev = location.pathname + location.search;
    try { sessionStorage.clear(); } catch (e) { /* ignore */ }
    storageSet(PREV_KEY, prev);
    location.assign(location.pathname);
  }

  // "Download results": the server puts every result of the session into one
  // ZIP file (src/archive.rs); fetched here so the button can say what happens.
  async function downloadResults(e) {
    const btn = e.currentTarget;
    const note = document.getElementById("download-note");
    const label = btn.textContent;
    btn.disabled = true;
    btn.textContent = "Preparing…";
    note.textContent = "";
    try {
      await ensureSession();
      const r = await fetch("/api/session/archive", { headers: { "X-Session-Id": sid } });
      if (!r.ok) {
        let text = `The download failed (${r.status}).`;
        try { const d = await r.json(); if (d && d.error) text = d.error; } catch (_) { /* not JSON */ }
        note.textContent = text;
        return;
      }
      const blob = await r.blob();
      const m = /filename="([^"]+)"/.exec(r.headers.get("Content-Disposition") || "");
      const a = h("a", { href: URL.createObjectURL(blob), download: m ? m[1] : "StructureMASST_results.zip" });
      document.body.append(a);
      a.click();
      a.remove();
      setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    } catch (err) {
      note.textContent = err.message;
    } finally {
      btn.disabled = false;
      btn.textContent = label;
    }
  }

  function sessionStarted(prev) {
    const main = document.getElementById("main");
    if (!main) return;
    const back = /^\/(?!\/)/.test(prev) ? h("a", { href: prev }, "Back to the previous session") : "";
    main.prepend(msg("info", "Started a new, empty session. ", back));
  }

  function sessionGone(fromLink) {
    const main = document.getElementById("main");
    if (!main) return;
    main.prepend(msg("warning", (fromLink
      ? "The session in this link is no longer available, so a new session was started."
      : "Your previous session is no longer available, so a new session was started.")
      + (fromLink && linkHasSearch ? " The search settings from the link are filled in." : "")));
  }

  // ---------- address bar: ?session=<id>&<search settings> ----------
  // The address always describes the page, so it can be bookmarked or shared and
  // a refresh keeps what is on screen. Each kind of search control reports its
  // settings (trackUrl); a link's settings are handed to it once (linkParams).
  const LINK_KEYS = {
    input: ["name", "smiles", "class", "usi", "spectrum", "pmz", "massql"],
    lib: ["searchtype", "tanimoto", "formula", "elements", "synthesis", "split"],
    raw: ["mode", "score", "reverse", "cosine", "peaks", "rank", "ppm", "fragtol", "modsearch", "elimination", "addition",
          "analogues", "modformula", "modmass", "maxmod", "modcondition", "findanalogues"],
    page: ["source"], // GeoMASST: map this session's results or search from there
  };
  const linkHasSearch = Object.values(LINK_KEYS).flat().some((k) => linkQuery.has(k));
  const linkOf = (kind) => Object.fromEntries(LINK_KEYS[kind].filter((k) => linkQuery.has(k)).map((k) => [k, linkQuery.get(k)]));
  const urlState = {};
  const linkTaken = {};

  // The link's settings for one kind of control, the first time it asks: null
  // when the link has no search settings (the tab keeps its own), otherwise the
  // values given for this kind (missing ones mean the defaults).
  function linkParams(kind) {
    if (linkTaken[kind] || !linkHasSearch) return null;
    linkTaken[kind] = true;
    return linkOf(kind);
  }

  // Whether the link gives any value of this kind (without taking it).
  function linkHas(kind) { return LINK_KEYS[kind].some((k) => (linkQuery.get(k) || "").trim() !== ""); }

  function trackUrl(kind, settings) { urlState[kind] = settings; syncUrl(); }

  function syncUrl() {
    const q = new URLSearchParams();
    if (sid || SID_RE.test(linkSession)) q.set("session", sid || linkSession);
    for (const kind of Object.keys(LINK_KEYS)) {
      // a control that is not on the page yet keeps the link's settings
      const vals = urlState[kind] ? urlState[kind]() : linkTaken[kind] ? {} : linkOf(kind);
      for (const [k, v] of Object.entries(vals || {})) {
        if (v !== null && v !== undefined && String(v) !== "") q.set(k, String(v));
      }
    }
    const s = q.toString();
    const url = location.pathname + (s ? `?${s}` : "") + location.hash;
    if (url !== location.pathname + location.search + location.hash) {
      // the browser's own replaceState: the analytics scripts wrap history's and
      // count each change of address as a page view, which this is not
      try { History.prototype.replaceState.call(history, history.state, "", url); } catch (e) { /* ignore */ }
    }
    // the menu links keep the session too, so a page opened in a new tab shares it
    if (sid) {
      document.querySelectorAll("#sidebar a[href^='/']").forEach((a) => {
        a.setAttribute("href", `${a.getAttribute("href").split("?")[0]}?session=${sid}`);
      });
    }
  }

  // ---------- API ----------
  async function api(path, opts = {}) {
    await ensureSession();
    const headers = Object.assign({ "X-Session-Id": sid }, opts.headers || {});
    let body = opts.body;
    if (body && !(body instanceof FormData) && typeof body !== "string") {
      body = JSON.stringify(body);
      headers["Content-Type"] = "application/json";
    }
    const r = await fetch(path, { method: opts.method || (body ? "POST" : "GET"), headers, body });
    let data = null;
    try { data = await r.json(); } catch (e) { /* non-JSON */ }
    if (!r.ok) throw new Error((data && data.error) || `Request failed (${r.status})`);
    return data;
  }

  // Start a job and poll it; onProgress(jobView) is called while it runs.
  async function runJob(path, body, onProgress) {
    const { job } = await api(path, { body: body || {} });
    for (;;) {
      const v = await api(`/api/jobs/${job}`);
      if (onProgress) onProgress(v);
      if (v.status !== "running") return v;
      await new Promise((res) => setTimeout(res, 1000));
    }
  }

  function fileUrl(name) {
    return `/api/files/${name.split("/").map(encodeURIComponent).join("/")}?sid=${sid}`;
  }

  // ---------- DOM helpers ----------
  function h(tag, attrs = {}, ...children) {
    const el = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (v === null || v === undefined || v === false) continue;
      if (k === "class") el.className = v;
      else if (k === "html") el.innerHTML = v;
      else if (k.startsWith("on") && typeof v === "function") el.addEventListener(k.slice(2), v);
      else if (v === true) el.setAttribute(k, "");
      else el.setAttribute(k, v);
    }
    for (const c of children.flat()) {
      if (c === null || c === undefined || c === false) continue;
      el.append(c instanceof Node ? c : document.createTextNode(String(c)));
    }
    return el;
  }

  function escapeHtml(text) {
    return String(text).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  }

  // A dataset accession's page in its repository: MassIVE (MSV...), Metabolomics
  // Workbench (ST...), MetaboLights (MTBLS...) or NORMAN's Digital Sample Freezing
  // Platform (NORMAN-<its dataset id>); null for any other text. GeoMASST's map
  // links the datasets of a site the same way (map_template.html, dsLink).
  function datasetPage(accession) {
    const s = String(accession === null || accession === undefined ? "" : accession).trim();
    const id = s.toUpperCase();
    if (/^MSV\d{9}$/.test(id)) return { url: `https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=${id}`, repo: "MassIVE" };
    if (/^ST\d{6,}$/.test(id)) return { url: `https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=${id}`, repo: "Metabolomics Workbench" };
    if (/^MTBLS\d+$/.test(id)) return { url: `https://www.ebi.ac.uk/metabolights/${id}`, repo: "MetaboLights" };
    const m = /^NORMAN-([0-9A-F]{8}(?:-[0-9A-F]{4}){3}-[0-9A-F]{12})$/.exec(id);
    if (m) return { url: `https://dsfp.norman-data.eu/dataset/${m[1].toLowerCase()}`, repo: "NORMAN's Digital Sample Freezing Platform" };
    return null;
  }
  // the table columns of dataset accessions: each links to its dataset's page
  const DATASET_COLS = new Set(["ATTRIBUTE_DatasetAccession", "Dataset"]);
  // A dataset accession's cell: its text (`html`, with what was found marked), as
  // a link to the dataset's page when it has one.
  function datasetCell(value, html) {
    const page = datasetPage(value);
    if (!page) return html;
    const a = document.createElement("a");
    a.className = "dataset-link";
    a.href = page.url; a.target = "_blank"; a.rel = "noopener noreferrer";
    a.title = `Open ${String(value).trim()} on ${page.repo}`;
    a.innerHTML = html;
    selectableLink(a);
    return a;
  }

  // the text position under a point of the window: [node, offset], or null
  function caretAt(x, y) {
    if (document.caretPositionFromPoint) {
      const p = document.caretPositionFromPoint(x, y);
      return p && p.offsetNode ? [p.offsetNode, p.offset] : null;
    }
    const r = document.caretRangeFromPoint ? document.caretRangeFromPoint(x, y) : null;
    return r ? [r.startContainer, r.startOffset] : null;
  }

  // Browsers drag a link instead of selecting its text (Chrome selects it only
  // with Alt held). For a link made with this a click still opens it, and a drag
  // over it selects its text to copy, as in any other cell; the click that ends
  // such a drag opens nothing.
  function selectableLink(a) {
    let dragged = false;
    a.addEventListener("mousedown", (e) => {
      if (e.button !== 0 || e.detail > 1 || e.altKey || e.ctrlKey || e.metaKey || e.shiftKey) return;
      e.preventDefault(); // no drag of the link: the text is selected below
      dragged = false;
      const sel = window.getSelection();
      sel.removeAllRanges();
      const from = caretAt(e.clientX, e.clientY);
      const move = (ev) => {
        if (!(ev.buttons & 1)) { up(); return; } // released outside the window
        if (!dragged && Math.hypot(ev.clientX - e.clientX, ev.clientY - e.clientY) <= 4) return;
        dragged = true;
        const to = caretAt(ev.clientX, ev.clientY);
        if (from && to) sel.setBaseAndExtent(from[0], from[1], to[0], to[1]);
      };
      const up = () => {
        document.removeEventListener("mousemove", move);
        document.removeEventListener("mouseup", up);
        setTimeout(() => { dragged = false; }, 0); // after this release's click
      };
      document.addEventListener("mousemove", move);
      document.addEventListener("mouseup", up);
    });
    a.addEventListener("click", (e) => { if (dragged) e.preventDefault(); });
  }

  // Minimal **bold** support for messages (as st.markdown did); everything else is escaped.
  function md(text) {
    return escapeHtml(text).replace(/\*\*(.+?)\*\*/g, "<strong>$1</strong>");
  }

  function msg(kind, text, extra) {
    const el = h("div", { class: `msg ${kind}`, html: md(text) });
    if (extra) el.append(extra);
    return el;
  }

  function spinner(text) {
    return h("div", { class: "spinner" }, text || "Running…");
  }

  // Renders a job's progress into `box`; returns a callback for runJob.
  function jobProgress(box, label) {
    return (v) => {
      box.replaceChildren(spinner(v.message || label));
    };
  }

  // Show the outcome of a finished job: warnings, error (with logs) or success.
  function jobOutcome(box, v, successText) {
    box.replaceChildren();
    for (const w of v.warnings || []) box.append(msg("warning", w));
    if (v.status === "error") {
      const err = v.error || "Failed.";
      const nl = err.indexOf("\n");
      if (nl > 0) {
        const det = h("details", {}, h("summary", {}, "Show logs"), h("pre", {}, err.slice(nl + 1)));
        box.append(msg("error", err.slice(0, nl), det));
      } else {
        box.append(msg("error", err));
      }
      return false;
    }
    const text = successText || (v.result && v.result.message);
    if (text) box.append(msg("success", text));
    return true;
  }

  // ---------- page shell (sidebar like the Streamlit app) ----------
  const PAGES = [
    ["/", "StructureMASST"],
    ["/domainmasst", "domainMASST"],
    ["/geomasst", "geoMASST (under construction)"],
    ["/lifemasst", "lifeMASST"],
  ];

  function shell(active) {
    const main = document.getElementById("main");
    const sidebar = h("aside", { class: "sidebar", id: "sidebar" },
      h("a", { href: "/" }, h("img", { class: "logo", src: "/logo.png", alt: "StructureMASST" })),
      h("nav", {}, PAGES.map(([href, label]) => h("a", { href, class: href === active ? "active" : null }, label))),
      h("button", { type: "button", class: "new-session", onclick: newSession,
        title: "Start over with an empty session. The current one stays available under its address." }, "↺ New session"),
      h("button", { type: "button", class: "download-results", onclick: downloadResults,
        title: "Every result of this session (tables, trees, maps) in one compressed ZIP file." }, "⬇ Download results"),
      h("div", { class: "download-note small muted", id: "download-note" }),
      h("div", { class: "contributors", id: "contributors" }, contributorLines([])),
      h("div", { class: "cite" },
        h("strong", {}, "Cite:"), h("br"),
        "If you use StructureMASST in your research and want its development to continue, please cite:", h("br"),
        h("a", { href: "https://www.nature.com/articles/s41587-026-03082-8", target: "_blank", rel: "noopener" },
          "Structure-centric searching enables global mapping of the public metabolome"),
        ". Nature Biotechnology (2026).",
        h("div", { class: "cite-also", id: "cite-also" })),
    );
    const toggle = h("button", { class: "sidebar-toggle", onclick: () => sidebar.classList.toggle("open") }, "☰ Menu");
    const wrapper = h("div", { class: "shell" }, sidebar, h("div", { class: "main-col", style: "flex:1;min-width:0" }, toggle, main));
    main.classList.add("main");
    document.body.prepend(wrapper);
  }

  // A file name made of what a plot shows (letters, digits, . _ - only).
  const fileStem = (s) => String(s).replace(/[^A-Za-z0-9._-]+/g, "_").replace(/^_+|_+$/g, "").slice(0, 120) || "plot";

  // A Plotly figure, with buttons under it that save it as SVG or PNG under
  // `stem`. (The toolbar's camera saves the SVG too; its select tools are left
  // out, they do nothing on these diagrams.)
  function plot(el, fig, stem) {
    el.dataset.stem = fileStem(stem);
    Plotly.newPlot(el, fig.data, fig.layout, {
      responsive: true, displaylogo: false, modeBarButtonsToRemove: ["select2d", "lasso2d"],
      toImageButtonOptions: { format: "svg", filename: el.dataset.stem },
    });
    if (el.nextElementSibling && el.nextElementSibling.classList.contains("plot-tools")) return;
    const save = (format) => () => {
      if (!el.data || !el.data.length) return; // nothing drawn
      Plotly.downloadImage(el, { format, filename: el.dataset.stem, scale: format === "png" ? 3 : 1 });
    };
    el.after(h("div", { class: "plot-tools" },
      h("button", { type: "button", onclick: save("svg"), title: "The diagram as an SVG drawing (for editing; sharp at any size)" }, "⬇ SVG"),
      h("button", { type: "button", onclick: save("png"), title: "The diagram as a PNG image, three times its size on screen" }, "⬇ PNG")));
  }

  // StructureMASST's contributors, and after the first those of what the page
  // shows (the DomainMASST tree chosen): [name, affiliation] pairs.
  const CONTRIBUTORS = [["Yasin El Abiead", "BOKU University"], ["Wilhan Nunes", "UCSD"], ["Mingxun Wang", "UCR"]];
  function contributorLines(also) {
    return [h("strong", {}, "Contributors"), h("br"),
      ...[CONTRIBUTORS[0], ...also, ...CONTRIBUTORS.slice(1)].flatMap(([name, place]) => [`${name} (${place})`, h("br")])];
  }
  function contributorsAlso(people) {
    const box = document.getElementById("contributors");
    if (box) box.replaceChildren(...contributorLines(people || []));
  }

  // A second paper to cite under StructureMASST's, for what the page shows (the
  // DomainMASST tree chosen): {tool, title, url, venue}, or null for none.
  function citeAlso(paper) {
    const box = document.getElementById("cite-also");
    if (!box) return;
    box.replaceChildren();
    if (!paper) return;
    box.append(`If you use the ${paper.tool} tree, please also cite:`, h("br"),
      h("a", { href: paper.url, target: "_blank", rel: "noopener" }, paper.title), `. ${paper.venue}.`);
  }

  // ---------- dropdowns you can type in (like Streamlit's selectbox/multiselect) ----------
  // Tom Select draws the control; the <select> stays the source of truth, so code
  // keeps reading .value / .selectedOptions and listening to "change". After code
  // changes a select's options, value or disabled state, call refreshSelect().
  // An option's number (its data-count, e.g. the molecules of a class) or note
  // (its data-note, e.g. a query's authors), in grey after its name; options
  // without one look as before.
  const withCount = (d, esc) => {
    const n = d.count === undefined || d.count === "" ? null : Number(d.count);
    const grey = Number.isFinite(n) ? n.toLocaleString("en-US") : d.note || "";
    return `<div>${esc(d.text)}${grey ? ` <span class="opt-count">${esc(grey)}</span>` : ""}</div>`;
  };

  // `more`: further Tom Select settings (e.g. the option fields a search looks in)
  function searchable(select, placeholder, more = {}) {
    if (typeof TomSelect === "undefined" || select.tomselect) return select; // without the library: a plain select
    // an empty choice ("") shows the hint instead, and × clears the box back to it
    const clearable = !select.multiple && [...select.options].some((o) => o.value === "");
    const ts = new TomSelect(select, {
      maxOptions: null, // every match, as a plain select would list them
      allowEmptyOption: false,
      placeholder: placeholder || "Type to search…",
      plugins: select.multiple ? ["remove_button"] : clearable ? ["clear_button"] : [],
      render: { no_results: () => '<div class="no-results">No matches</div>', option: withCount, item: withCount },
      ...more,
    });
    // one choice: what is typed takes the place of the choice shown (style.css),
    // which comes back if the box closes without a new one. Tom Select empties
    // the text when the box closes or a choice is made, and says so with "update".
    if (!select.multiple) {
      const typing = () => ts.wrapper.classList.toggle("typing", ts.control_input.value !== "");
      ts.control_input.addEventListener("input", typing);
      ts.control_input.addEventListener("update", typing);
    }
    return select;
  }

  // Tom Select's sync() only adds options: its list is emptied first, so an
  // option taken out of the select is no longer offered either. Setting the value
  // again, it puts an empty choice into a one-choice select that has none; that
  // goes again.
  function refreshSelect(select) {
    const ts = select && select.tomselect;
    if (!ts) return;
    const hadEmpty = !!select.querySelector('option[value=""]');
    ts.clearOptions(() => false);
    ts.sync();
    const added = !hadEmpty && select.querySelector('option[value=""]');
    if (added && !added.selected) added.remove();
  }

  // ---------- finding text in a table ----------
  // The field above a table looks in all its text columns, the field under a
  // column header in that column only. Together they narrow down: a row has to
  // contain each text typed (in any case). Typing jumps to the first such row in
  // the table's current order, Enter to the next one, Shift+Enter to the previous
  // one, Esc clears the field. What was found is marked in those rows, the cell
  // jumped to is outlined. Nothing is hidden: it finds, it does not filter.
  const NONE = '<span style="color:#aaa">None</span>';
  const textHtml = (s) => s.replace(/[&<>]/g, (ch) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;" }[ch]));
  const reEscape = (s) => s.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
  const markHtml = (s, re) => (re
    ? s.split(re).map((p, k) => (k % 2 ? `<mark class="find-mark">${textHtml(p)}</mark>` : textHtml(p))).join("")
    : textHtml(s));

  // fields: the columns whose cells show their value as text, in table order;
  // data: the table's rows, data[i].__i === i
  function tableFind(fields, data) {
    const ALL = "*";
    const terms = {};                      // ALL or a field -> the text typed for it
    let colRe = {}, allRe = null;          // what a row must contain
    let marks = {}, keys = {};             // per field: what its cells mark, and for which texts
    let hits = [], hitSet = new Set(), pos = -1, cur = null, lastField = null;
    let tab = null, host = null, used = false, jump = 0, paintFrame = 0;
    const fieldSet = new Set(fields);
    const str = (v) => (v === null || v === undefined ? null : String(v));

    const status = h("span", { class: "find-status muted" });
    const prev = h("button", { class: "find-nav", title: "Previous match (Shift+Enter)", onclick: () => go(pos - 1) }, "▲");
    const next = h("button", { class: "find-nav", title: "Next match (Enter)", onclick: () => go(pos + 1) }, "▼");
    const box = h("input", {
      type: "search", class: "find-all", placeholder: "Find in table…", "aria-label": "Find in table",
      title: "Jumps to the rows containing this text, in any column. Enter: next, Shift+Enter: previous, Esc: clear. "
        + "The fields under the column headers look in one column each.",
    });
    bind(box, ALL);

    const active = () => Object.keys(terms).length > 0;

    function compile() {
      colRe = {}; marks = {}; keys = {};
      allRe = terms[ALL] ? new RegExp(reEscape(terms[ALL]), "i") : null;
      for (const f of fields) {
        if (terms[f]) colRe[f] = new RegExp(reEscape(terms[f]), "i");
        const ts = [terms[ALL], terms[f]].filter(Boolean);
        if (ts.length) {
          marks[f] = new RegExp(`(${ts.map(reEscape).join("|")})`, "gi");
          keys[f] = JSON.stringify(ts);
        }
      }
    }

    function rowMatches(d) {
      for (const f in colRe) {
        const s = str(d[f]);
        if (s === null || !colRe[f].test(s)) return false;
      }
      return !allRe || fields.some((f) => { const s = str(d[f]); return s !== null && allRe.test(s); });
    }

    // the column to show in a row: the one typed in last, else where the text above the table is
    function fieldOf(row) {
      if (lastField && colRe[lastField]) return lastField;
      const d = row.getData();
      if (allRe) {
        const f = fields.find((x) => { const s = str(d[x]); return s !== null && allRe.test(s); });
        if (f) return f;
      }
      return Object.keys(colRe)[0] || fields[0];
    }

    function show() {
      const on = active();
      status.textContent = !on ? "" : hits.length ? `${pos + 1} of ${hits.length}` : "no match";
      prev.style.display = next.style.display = on ? "" : "none";
      prev.disabled = next.disabled = hits.length < 2;
    }

    function setCurrent(row, field) {
      if (cur) {
        cur.row.getElement().classList.remove("find-cur");
        const c = cur.row.getCell(cur.field);
        if (c) c.getElement().classList.remove("find-cur-cell");
      }
      cur = row ? { row, field } : null;
      if (cur) {
        row.getElement().classList.add("find-cur");
        const c = row.getCell(field);
        if (c) c.getElement().classList.add("find-cur-cell");
      }
    }

    function go(k) {
      if (!tab || !hits.length) return;
      pos = ((k % hits.length) + hits.length) % hits.length;
      const row = hits[pos];
      const field = fieldOf(row);
      const token = ++jump;
      show();
      // Tabulator brings the row into the table; the cell is then scrolled into view
      // sideways (and the page, if needed) by the browser: Tabulator's scrollToColumn
      // never settles for a column already in view
      tab.scrollToRow(row, "center", false)
        .catch(() => {})
        .then(() => {
          if (token !== jump) return; // a later jump took over
          setCurrent(row, field);
          paint();
          const c = row.getCell(field);
          if (c) c.getElement().scrollIntoView({ block: "nearest", inline: "nearest" });
        });
    }

    function search() {
      used = true;
      compile();
      hits = active() ? tab.getRows("active").filter((r) => rowMatches(r.getData())) : [];
      hitSet = new Set(hits.map((r) => r.getData().__i));
      pos = -1;
      setCurrent(null);
      if (hits.length) go(0);
      else { jump++; show(); }
      paint();
    }

    function setTerm(key, value) {
      const v = value.trim();
      if ((terms[key] || "") === v) return false;
      if (v) terms[key] = v;
      else delete terms[key];
      if (key !== ALL) lastField = v ? key : lastField === key ? null : lastField;
      if (tab) search();
      return true;
    }

    // keys typed in a find field are not the table's (Tabulator's own shortcuts)
    function bind(input, key) {
      let timer = 0;
      input.addEventListener("input", () => {
        clearTimeout(timer);
        timer = setTimeout(() => setTerm(key, input.value), 180);
      });
      input.addEventListener("keydown", (e) => {
        e.stopPropagation();
        if (e.key === "Enter") {
          e.preventDefault();
          clearTimeout(timer);
          if (!setTerm(key, input.value)) go(pos + (e.shiftKey ? -1 : 1)); // a new text starts at its first match
        } else if (e.key === "Escape" && input.value) {
          e.preventDefault();
          clearTimeout(timer);
          input.value = "";
          setTerm(key, "");
        }
      });
      input.addEventListener("keyup", (e) => e.stopPropagation());
      input.addEventListener("mousedown", (e) => e.stopPropagation());
      input.addEventListener("click", (e) => e.stopPropagation());
    }

    // marks what was found in the rows Tabulator has in the page (it renders only
    // those around the visible ones); rows rendered later are marked as they come
    function paint() {
      if (!host || !used) return;
      for (const rowEl of host.querySelectorAll(".tabulator-tableholder .tabulator-row")) {
        const d = data[rowEl.findI];
        if (!d) continue;
        const hit = hitSet.has(d.__i);
        for (const el of rowEl.children) {
          const f = el.getAttribute("tabulator-field");
          if (!fieldSet.has(f)) continue;
          const key = hit ? keys[f] || "" : "";
          if ((el.findKey || "") === key) continue;
          el.findKey = key;
          const s = str(d[f]);
          const link = el.firstElementChild && el.firstElementChild.classList.contains("dataset-link") ? el.firstElementChild : null;
          (s !== null && link ? link : el).innerHTML = s === null ? NONE : markHtml(s, key ? marks[f] : null); // a dataset keeps its link
        }
      }
    }
    const paintSoon = () => {
      if (!paintFrame) paintFrame = requestAnimationFrame(() => { paintFrame = 0; paint(); });
    };

    show();
    return {
      tools: [box, status, prev, next],
      // a text column's cell, with what was found marked
      format(cell) {
        const s = str(cell.getValue());
        const f = cell.getField();
        const key = hitSet.has(cell.getData().__i) ? keys[f] || "" : "";
        cell.getElement().findKey = key;
        return s === null ? NONE : markHtml(s, key ? marks[f] : null);
      },
      // the field under a column header
      input(field, title) {
        const el = h("input", { type: "search", size: 1, class: "find-col", "aria-label": `Find in ${title}`,
          title: `Jumps to the rows whose ${title} contains this text. Enter: next, Shift+Enter: previous, Esc: clear.` });
        bind(el, field);
        return el;
      },
      // Tabulator's rowFormatter: which data row a row element shows
      row(r) { r.getElement().findI = r.getData().__i; },
      attach(t, el) {
        tab = t;
        host = el;
        tab.on("scrollVertical", paintSoon);
        tab.on("renderComplete", paintSoon);
        // a filter on the rows changes which rows are there to match
        tab.on("dataFiltered", () => requestAnimationFrame(() => {
          if (!active()) return;
          hits = tab.getRows("active").filter((r) => rowMatches(r.getData()));
          hitSet = new Set(hits.map((r) => r.getData().__i));
          pos = cur ? hits.indexOf(cur.row) : -1;
          if (pos < 0) setCurrent(null);
          show();
          paint();
        }));
        // sorting changes the order of the matches, not which rows match
        tab.on("dataSorted", () => requestAnimationFrame(() => {
          if (!active()) return;
          hits = tab.getRows("active").filter((r) => hitSet.has(r.getData().__i));
          pos = cur ? hits.indexOf(cur.row) : -1;
          show();
          paint();
        }));
      },
    };
  }

  // The columns of `table` in which no row has a value: none, an empty text or
  // one of `texts` (ReDU's "missing value"). A table sent without its rows comes
  // with them (`empty_columns`, by the same rule).
  function emptyColumns(table, texts = ["missing value"]) {
    if (table.paged) return table.empty_columns || [];
    const rows = table.rows || [];
    if (!rows.length) return [];
    const none = new Set(["", ...texts.map((s) => s.toLowerCase())]);
    return (table.columns || []).filter((c, j) => rows.every((r) => r[j] === null || r[j] === undefined || none.has(String(r[j]).trim().toLowerCase())));
  }

  // ---------- tables (Tabulator) ----------
  // table = {columns:[...], rows:[[...]]}
  // opts: selectable, titles: {col: header}, links: {col: displayText}, images: {col: {width, height}}, height, name,
  //   hideEmpty: [texts] hides the columns in which every row is empty or one of these texts
  //   (e.g. ReDU's "missing value"); they stay in the CSV download
  // A column's width from its text, measured on a canvas in the table's fonts,
  // so that Tabulator ("fitData") does not measure every cell in the page, which
  // takes seconds for a table of 70 columns: the header with its sort arrow, the
  // longest values, and at most the 420 px every column has (a longer text is
  // cut there; the column can be dragged wider).
  let tableFonts = null; // [cells, headers]
  let canvas = null;
  function textWidth(title, values) {
    if (!tableFonts) {
      const cell = h("div", { class: "tabulator-cell" });
      const head = h("div", { class: "tabulator-col-title" });
      const probe = h("div", { class: "tabulator", style: "position:absolute; visibility:hidden" },
        h("div", { class: "tabulator-header" }, h("div", { class: "tabulator-col" }, head)),
        h("div", { class: "tabulator-row" }, cell));
      document.body.append(probe);
      const font = (el) => { const s = getComputedStyle(el); return `${s.fontStyle} ${s.fontWeight} ${s.fontSize} ${s.fontFamily}`; };
      tableFonts = [font(cell), font(head)];
      probe.remove();
      canvas = document.createElement("canvas").getContext("2d");
    }
    const text = (v) => (v === null || v === undefined ? "None" : String(v));
    let longest = 0;
    for (const v of values) longest = Math.max(longest, text(v).length);
    // the longest texts, each once: a long text of narrow letters can be narrower than a shorter one
    const texts = new Set();
    for (const v of values) if (text(v).length >= longest * 0.8) texts.add(text(v));
    canvas.font = tableFonts[1];
    let w = canvas.measureText(String(title)).width + 36; // the header, its padding and sort arrow
    canvas.font = tableFonts[0];
    for (const t of texts) w = Math.max(w, canvas.measureText(t).width + 12);
    return Math.max(48, Math.min(420, Math.ceil(w)));
  }

  // Rows are chosen with a click, but the text of a cell can be selected and
  // copied: Tabulator's own click selection clears the page's text selection on
  // every click. A click chooses or unchooses its row; a drag (the pointer moved
  // between press and release) selects text and leaves the row as it was, and so
  // does the double click that selects a word.
  function selectOnClick(tab) {
    let down = null;
    tab.element.addEventListener("mousedown", (e) => { down = [e.clientX, e.clientY]; }, true);
    tab.on("rowClick", (e, row) => {
      if (e.target.closest("a, button, input, select, textarea, label")) return;
      if (e.detail === 2) { row.toggleSelect(); return; } // the second click of a double click: undo the first
      if (e.detail > 2) return;
      if (down && Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return; // a drag over text
      row.toggleSelect();
    });
  }

  function makeTable(container, table, opts = {}) {
    if (table.paged) return makePagedTable(container, table, opts);
    const wrap = h("div", { class: "table-wrap" });
    const tools = h("div", { class: "table-tools" });
    const target = h("div");
    wrap.append(tools, target);
    container.append(wrap);

    const cols = table.columns || [];
    const data = (table.rows || []).map((r, i) => {
      const o = { __i: i };
      cols.forEach((c, j) => { o["c" + j] = r[j]; });
      return o;
    });
    const links = opts.links || {};
    const images = opts.images || {};
    const hidden = new Set(); // fields of the columns with nothing to show
    if (opts.hideEmpty) {
      const empty = new Set(emptyColumns(table, opts.hideEmpty));
      cols.forEach((c, j) => { if (empty.has(c)) hidden.add("c" + j); });
    }
    const find = tableFind(cols.map((c, j) => (links[c] || images[c] || hidden.has("c" + j) ? null : "c" + j)).filter(Boolean), data);
    const columns = cols.map((c, j) => {
      // column names can come from uploaded files: escape them
      const def = { title: escapeHtml((opts.titles || {})[c] || c), field: "c" + j, headerTooltip: true, maxWidth: 420 };
      if (hidden.has(def.field)) {
        Object.assign(def, { visible: false, download: true }); // not shown, but in the CSV
      } else if (links[c]) {
        // only real web links become clickable (never javascript: or data: URLs)
        def.formatter = (cell) => {
          const v = cell.getValue();
          if (typeof v !== "string" || !/^https?:\/\//i.test(v)) return "";
          const a = document.createElement("a");
          a.href = v; a.target = "_blank"; a.rel = "noopener noreferrer"; a.textContent = links[c];
          return a;
        };
        def.headerSort = false;
        def.width = textWidth((opts.titles || {})[c] || c, [links[c]]);
      } else if (images[c]) {
        def.formatter = (cell) => {
          const v = cell.getValue();
          if (!v) return "";
          const img = document.createElement("img");
          img.src = v; img.loading = "lazy";
          img.width = images[c].width; img.height = images[c].height;
          return img;
        };
        def.headerSort = false;
        def.width = images[c].width + 16;
        def.maxWidth = undefined;
      } else {
        def.formatter = DATASET_COLS.has(c) ? (cell) => datasetCell(cell.getValue(), find.format(cell)) : (cell) => find.format(cell);
        // a find field under the header: Tabulator places it, it never filters (no success() call)
        const title = (opts.titles || {})[c] || c;
        def.width = textWidth(title, data.map((o) => o[def.field]));
        Object.assign(def, { headerFilter: () => find.input(def.field, title), headerFilterLiveFilter: false, headerFilterPlaceholder: "find…" });
      }
      return def;
    });
    if (opts.selectable) {
      columns.unshift({
        formatter: "rowSelection", titleFormatter: "rowSelection", hozAlign: "center",
        headerSort: false, width: 40, frozen: true,
      });
    }
    const tab = new Tabulator(target, {
      data,
      columns,
      layout: "fitData",
      height: opts.height || (data.length > 12 ? 440 : false),
      selectableRows: opts.selectable ? "highlight" : false, // chosen with selectOnClick
      rowHeight: opts.rowHeight,
      rowFormatter: find.row,
      placeholder: "No rows",
      columnDefaults: { resizable: true },
    });
    if (opts.selectable) selectOnClick(tab);
    const csvBtn = h("button", {
      onclick: () => tab.download("csv", (opts.name || "table") + ".csv"),
    }, "Download CSV");
    const hiddenNames = cols.filter((c, j) => hidden.has("c" + j));
    const countText = h("span", {}, `${data.length} rows`);
    const count = h("span", { class: "muted", style: "margin-right:auto" }, countText);
    if (hiddenNames.length) {
      const n = hiddenNames.length;
      count.append(" · ", h("span", {
        class: "hidden-cols",
        title: `Not shown because no row has a value in ${n === 1 ? "it" : "them"} (the CSV download has ${n === 1 ? "it" : "them"}): ${hiddenNames.join(", ")}`,
      }, `${n} empty column${n === 1 ? "" : "s"} hidden`));
    }
    find.attach(tab, target);
    tools.append(count, ...find.tools, csvBtn);
    // filters on the rows (filterRows) wait for the table to be built
    let built = false;
    const whenBuilt = [];
    tab.on("tableBuilt", () => { built = true; whenBuilt.splice(0).forEach((f) => f()); });
    let filtered = "[]";
    return {
      tabulator: tab,
      hidden: hiddenNames,
      selected: () => tab.getSelectedData().map((d) => d.__i).sort((a, b) => a - b),
      // Only the rows `filters` keep, at `index` (their places in the table, as
      // POST /api/table/match gives them); without filters every row. Rows
      // chosen are no longer. The CSV download has the rows shown.
      filterRows(filters, index) {
        const on = !!(filters && filters.length);
        if (on && !index) return; // which rows is not known yet
        const key = JSON.stringify(on ? filters : []);
        if (key === filtered) return;
        filtered = key;
        const apply = () => {
          if (opts.selectable) tab.deselectRow();
          if (on) {
            const keep = new Set(index);
            tab.setFilter((d) => keep.has(d.__i));
            countText.textContent = `${keep.size.toLocaleString("en-US")} of ${data.length.toLocaleString("en-US")} rows`;
          } else {
            tab.clearFilter();
            countText.textContent = `${data.length} rows`;
          }
        };
        if (built) apply(); else whenBuilt.push(apply);
      },
    };
  }

  // A table too big for /api/state to send whole: it gave the table's columns,
  // `total`, `empty_columns` and `paged` (which table it is). Tabulator shows one
  // page at a time, which the server sorts and filters (POST /api/table/rows); the
  // find fields show only the rows containing their text. Rows chosen stay chosen
  // from page to page, by their place in the table (what row actions name).
  function makePagedTable(container, table, opts = {}) {
    const wrap = h("div", { class: "table-wrap" });
    const tools = h("div", { class: "table-tools" });
    const target = h("div");
    const problem = h("div");
    wrap.append(tools, target, problem);
    container.append(wrap);

    const cols = table.columns || [];
    const links = opts.links || {};
    const images = opts.images || {};
    const hidden = new Set(opts.hideEmpty ? table.empty_columns || [] : []); // column names
    const textCols = cols.filter((c) => !links[c] && !images[c] && !hidden.has(c));
    const str = (v) => (v === null || v === undefined ? null : String(v));

    const terms = {}; // "*" or a column name -> the text typed for it
    let marks = {};   // column name -> what its cells mark
    const compile = () => {
      marks = {};
      for (const c of textCols) {
        const ts = [terms["*"], terms[c]].filter(Boolean);
        if (ts.length) marks[c] = new RegExp(`(${ts.map(reEscape).join("|")})`, "gi");
      }
    };
    let tab = null;
    const findTip = (where) => `Shows only the rows whose ${where} contains this text (case ignored). Esc: clear.`;
    function bind(input, key) {
      let timer = 0;
      const apply = () => {
        const v = input.value.trim();
        if ((terms[key] || "") === v) return;
        if (v) terms[key] = v;
        else delete terms[key];
        compile();
        if (tab) tab.setPage(1);
      };
      input.addEventListener("input", () => { clearTimeout(timer); timer = setTimeout(apply, 300); });
      input.addEventListener("keydown", (e) => {
        e.stopPropagation(); // keys typed here are not the table's
        if (e.key === "Enter") { e.preventDefault(); clearTimeout(timer); apply(); }
        else if (e.key === "Escape" && input.value) { e.preventDefault(); clearTimeout(timer); input.value = ""; apply(); }
      });
      for (const ev of ["keyup", "mousedown", "click"]) input.addEventListener(ev, (e) => e.stopPropagation());
      return input;
    }

    const columns = cols.map((c, j) => {
      const title = (opts.titles || {})[c] || c;
      const def = { title: escapeHtml(title), field: "c" + j, headerTooltip: true, maxWidth: 420 };
      if (hidden.has(c)) {
        def.visible = false;
      } else if (links[c]) {
        def.formatter = (cell) => {
          const v = cell.getValue();
          if (typeof v !== "string" || !/^https?:\/\//i.test(v)) return "";
          const a = document.createElement("a");
          a.href = v; a.target = "_blank"; a.rel = "noopener noreferrer"; a.textContent = links[c];
          return a;
        };
        def.headerSort = false;
        def.width = textWidth((opts.titles || {})[c] || c, [links[c]]);
      } else if (images[c]) {
        def.formatter = (cell) => {
          const v = cell.getValue();
          if (!v) return "";
          const img = document.createElement("img");
          img.src = v; img.loading = "lazy";
          img.width = images[c].width; img.height = images[c].height;
          return img;
        };
        def.headerSort = false;
        def.width = images[c].width + 16;
        def.maxWidth = undefined;
      } else {
        def.formatter = (cell) => {
          const s = str(cell.getValue());
          if (s === null) return NONE;
          const html = markHtml(s, marks[c] || null);
          return DATASET_COLS.has(c) ? datasetCell(s, html) : html;
        };
        def.width = textWidth(title, []); // the first page's text sets it (ajaxRequestFunc)
        // a field under the header: Tabulator places it; the server filters (no success() call)
        def.headerFilter = () => bind(h("input", { type: "search", size: 1, class: "find-col", "aria-label": `Find in ${title}`,
          title: findTip(title) }), c);
        Object.assign(def, { headerFilterLiveFilter: false, headerFilterPlaceholder: "find…" });
      }
      return def;
    });
    if (opts.selectable) {
      columns.unshift({
        formatter: "rowSelection", titleFormatter: "rowSelection", hozAlign: "center",
        headerSort: false, width: 40, frozen: true,
      });
    }

    const total = table.total || 0;
    const countText = h("span", {}, `${total.toLocaleString("en-US")} rows`);
    const count = h("span", { class: "muted", style: "margin-right:auto" }, countText);
    const chosen = new Set(); // places in the table of the rows chosen, on any page
    let loading = false;      // while a page replaces the last, its rows' selection events are not the user's
    let sized = false;        // the columns' widths are set from the first page's text
    let rowFilters = [];      // the rows looked in: those these keep (filterRows)
    let asked = null;         // the filters of the page asked for last
    let built = false;
    tab = new Tabulator(target, {
      columns,
      layout: "fitData",
      height: opts.height || 440,
      pagination: true,
      paginationMode: "remote",
      paginationSize: 100,
      paginationSizeSelector: [50, 100, 500, 1000],
      paginationCounter: "rows",
      sortMode: "remote",
      filterMode: "remote",
      ajaxURL: "/api/table/rows",
      ajaxRequestFunc: async (url, config, params) => {
        loading = true;
        problem.replaceChildren();
        const filters = rowFilters;
        asked = filters;
        try {
          const r = await api("/api/table/rows", { body: Object.assign({}, table.paged, {
            page: params.page, size: params.size,
            sort: (params.sort || []).map((s) => ({ col: cols[Number(s.field.slice(1))], desc: s.dir === "desc" })),
            find: terms, fields: textCols, filters,
          }) });
          const n = (x) => x.toLocaleString("en-US");
          const base = r.filtered === undefined ? r.total : r.filtered; // the rows the filters keep
          countText.textContent = Object.keys(terms).length
            ? `${n(r.matched)} of ${n(base)} rows contain the text`
            : filters.length ? `${n(base)} of ${n(r.total)} rows` : `${n(r.total)} rows`;
          if (!sized && tab) {
            sized = true;
            cols.forEach((c, j) => {
              const col = !hidden.has(c) && !images[c] && tab.getColumn("c" + j);
              if (!col) return;
              const w = textWidth((opts.titles || {})[c] || c, links[c] ? [links[c]] : r.rows.map((row) => row[j]));
              col.getDefinition().width = w; // Tabulator goes back to it when it lays the table out again
              col.setWidth(w);
            });
          }
          const data = r.rows.map((row, k) => {
            const o = { __i: r.index[k] };
            row.forEach((v, j) => { o["c" + j] = v; });
            return o;
          });
          return { last_page: r.last_page, last_row: r.matched, data };
        } catch (e) {
          loading = false;
          problem.replaceChildren(msg("error", e.message));
          return { last_page: 1, last_row: 0, data: [] };
        }
      },
      selectableRows: opts.selectable ? "highlight" : false, // chosen with selectOnClick
      rowHeight: opts.rowHeight,
      placeholder: "No rows",
      columnDefaults: { resizable: true },
    });
    if (opts.selectable) selectOnClick(tab);
    tab.on("tableBuilt", () => {
      built = true;
      if (asked !== null && asked !== rowFilters) tab.setPage(1); // filters set while the first page came
    });
    tab.on("rowSelected", (row) => { if (!loading) chosen.add(row.getData().__i); });
    tab.on("rowDeselected", (row) => { if (!loading) chosen.delete(row.getData().__i); });
    tab.on("dataProcessed", () => {
      const again = tab.getRows().filter((row) => chosen.has(row.getData().__i));
      if (again.length) tab.selectRow(again);
      loading = false;
    });

    // the whole table as a CSV file, written by the server (a page has only its rows)
    const csvBtn = h("button", {
      onclick: async () => {
        const label = csvBtn.textContent;
        csvBtn.disabled = true;
        csvBtn.textContent = "Preparing…";
        problem.replaceChildren();
        try {
          const r = await api("/api/table/csv", { body: Object.assign({}, table.paged, { file_name: opts.name || "table", filters: rowFilters }) });
          const a = h("a", { href: fileUrl(r.file), download: r.file.split("/").pop() });
          document.body.append(a);
          a.click();
          a.remove();
        } catch (e) {
          problem.replaceChildren(msg("error", e.message));
        } finally {
          csvBtn.disabled = false;
          csvBtn.textContent = label;
        }
      },
    }, "Download CSV");
    const hiddenNames = cols.filter((c) => hidden.has(c));
    if (hiddenNames.length) {
      const n = hiddenNames.length;
      count.append(" · ", h("span", {
        class: "hidden-cols",
        title: `Not shown because no row has a value in ${n === 1 ? "it" : "them"} (the CSV download has ${n === 1 ? "it" : "them"}): ${hiddenNames.join(", ")}`,
      }, `${n} empty column${n === 1 ? "" : "s"} hidden`));
    }
    const findAll = bind(h("input", { type: "search", class: "find-all", placeholder: "Find in table…", "aria-label": "Find in table",
      title: findTip("text, in any column,") + " The fields under the column headers look in one column each." }), "*");
    tools.append(count, findAll, csvBtn);
    return {
      tabulator: tab,
      hidden: hiddenNames,
      selected: () => [...chosen].sort((a, b) => a - b),
      // Only the rows `filters` keep (the server applies them to every page,
      // and to the CSV download); without filters every row. Rows chosen are no longer.
      filterRows(filters) {
        const next = filters && filters.length ? filters : [];
        if (JSON.stringify(next) === JSON.stringify(rowFilters)) return;
        rowFilters = next;
        chosen.clear();
        if (!built) return; // the first page is asked for with them
        if (opts.selectable) tab.deselectRow();
        tab.setPage(1);
      },
    };
  }

  // ---------- tabs ----------
  // items: [{key, label, render(container)}]; remembers the active tab by `id`.
  const activeTabs = {};
  function tabs(container, id, items) {
    const bar = h("div", { class: "tabs" });
    const body = h("div");
    container.append(bar, body);
    if (!items.length) return;
    let active = activeTabs[id];
    if (!items.some((it) => it.key === active)) active = items[0].key;
    const show = (key) => {
      activeTabs[id] = key;
      for (const b of bar.children) b.classList.toggle("active", b.dataset.key === key);
      body.replaceChildren();
      const it = items.find((x) => x.key === key);
      if (it) it.render(body);
    };
    for (const it of items) {
      const b = h("button", { onclick: () => show(it.key) }, it.label);
      b.dataset.key = it.key;
      bar.append(b);
    }
    show(active);
  }

  return { ensureSession, api, runJob, fileUrl, h, md, msg, spinner, jobProgress, jobOutcome, shell, makeTable, emptyColumns, datasetPage, tabs,
           linkParams, linkHas, trackUrl, syncUrl, searchable, refreshSelect, citeAlso, contributorsAlso, plot, get sid() { return sid; } };
})();
