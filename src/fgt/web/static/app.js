/* Fetal Genetic Triage UI. Plain JS, no build step, no third-party code.
   All text from the server is inserted with textContent, never as HTML. */
"use strict";

const $ = (s, el = document) => el.querySelector(s);
const state = { config: null, result: null, findings: [], ga: null, edited: false, busy: false, open: new Set(), tab: "main",
  cand: "", readText: null, lock: { checked: false, noResult: false, who: "" } };

function h(tag, attrs = {}, ...kids) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k === "class") el.className = v;
    else if (k.startsWith("on")) el.addEventListener(k.slice(2), v);
    else if (k === "text") el.textContent = v;
    else el.setAttribute(k, v === true ? "" : v);
  }
  for (const c of kids.flat()) if (c != null && c !== false) el.append(c instanceof Node ? c : document.createTextNode(String(c)));
  return el;
}
const svg = (path, cls = "ico") => {
  const s = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  s.setAttribute("viewBox", "0 0 20 20"); s.setAttribute("class", cls); s.setAttribute("aria-hidden", "true");
  s.innerHTML = path; // static strings only
  return s;
};
const ICON = {
  warn: '<path d="M10 2.5 18 17H2L10 2.5Z" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linejoin="round"/><path d="M10 8v4" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/><circle cx="10" cy="14.6" r=".9" fill="currentColor"/>',
  info: '<circle cx="10" cy="10" r="7.5" fill="none" stroke="currentColor" stroke-width="1.6"/><path d="M10 9v5" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/><circle cx="10" cy="6.3" r=".9" fill="currentColor"/>',
  x: '<path d="M5.5 5.5l9 9m0-9-9 9" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/>',
  search: '<circle cx="8.5" cy="8.5" r="5.5" fill="none" stroke="currentColor" stroke-width="1.6"/><path d="m13 13 4 4" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/>',
};

const nSteps = (l) => { const n = l.filter((s) => s.order).length; return `${n} step${n === 1 ? "" : "s"}`; };
// Whole percentages round exact halves to even, as the server and the PDF do.
const pct = (x, d = 0) => {
  const v = x * 100, r = Math.round(v);
  return d ? `${v.toFixed(d)}%` : `${v % 1 === 0.5 && r % 2 ? r - 1 : r}%`;
};
function gaText(w) {
  if (w == null) return "not stated";
  const wk = Math.floor(w), d = Math.round((w - wk) * 7);
  return d === 7 ? `${wk + 1}+0 weeks` : `${wk}+${d} weeks`;
}
function toast(msg) {
  const t = h("div", { class: "toast", role: "status", text: msg });
  document.body.append(t); setTimeout(() => t.remove(), 2200);
}
function download(name, text, type = "application/json") {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = h("a", { href: url, download: name }); document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function caseContext() {
  const num = (id) => { const v = $(id).value.trim(); if (v === "") return null; const n = Number(v); return Number.isFinite(n) ? n : null; };
  const pi = $("#c-pi").value;
  return {
    funded_genome: state.tab === "funded", trio_available: $("#trio").checked,
    nt_mm: num("#c-nt"), long_bone_centile: num("#c-lb"), growth_centile: num("#c-gr"),
    placental_insufficiency: pi === "" ? null : pi === "yes",
    nongenetic_cause: $("#c-ng").checked, malformation_complex: $("#c-mc").checked,
  };
}

async function api(path, body) {
  const opt = body ? { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) } : {};
  const r = await fetch(path, opt);
  if (!r.ok) {
    let msg = `${r.status} ${r.statusText}`;
    try { const j = await r.json(); msg = typeof j.detail === "string" ? j.detail : (j.detail?.[0]?.msg || msg); } catch (_) {}
    throw new Error(msg);
  }
  return r.json();
}

/* ---------------------------------------------------------------- boot */
async function boot() {
  const report = $("#report");
  report.addEventListener("input", reportChanged);
  report.addEventListener("keydown", (e) => { if ((e.ctrlKey || e.metaKey) && e.key === "Enter") { e.preventDefault(); analyse(); } });
  $("#form").addEventListener("submit", (e) => { e.preventDefault(); analyse(); });
  $("#clear").addEventListener("click", () => { report.value = ""; report.dispatchEvent(new Event("input")); showEmpty(); report.focus(); });
  $("#cma").addEventListener("change", () => { if (state.result) rescore(); });
  $("#cfdna").addEventListener("change", () => { if (state.result) rescore(); });
  for (const id of ["#trio", "#c-nt", "#c-lb", "#c-gr", "#c-pi", "#c-ng", "#c-mc"])
    $(id).addEventListener("change", () => { if (state.result) rescore(); });
  for (const id of ["#p-name", "#p-dob", "#p-scan", "#p-clin", "#caseid"])
    $(id).addEventListener("change", () => { if (state.result) render(state.result, true); });
  setupUpload();

  try {
    const cfg = await api("/api/config");
    state.config = cfg;
    renderMode(cfg);
    $("#attribution").textContent = cfg.attribution;
    const kb = cfg.knowledge_base || {};
    $("#build").textContent = `v${cfg.version} · ${kb.hpo_version || "HPO"} · ${cfg.sources.join(", ")}`;
    report.maxLength = cfg.max_report_chars;
  } catch (err) {
    const m = $("#mode"); m.dataset.state = "down"; $(".mode__text", m).textContent = "Server not reachable";
  }
}

/* Agreeing to AI reading covers one report: a different text needs a new tick. */
function reportChanged() {
  const v = $("#report").value;
  if (state.readText != null && v.trim() !== state.readText) { showEmpty(); const ai = $("#ai"); if (ai) ai.checked = false; state.readText = null; }
}
const remoteAI = () => !!(state.config?.llm.enabled && state.config.llm.remote);
const useAI = () => remoteAI() && $("#ai").checked;
/* The patient's name from the form, if any part of it is still in the text that would be sent. */
function nameInText(text) {
  const words = $("#p-name").value.toLowerCase().split(/[^\p{L}\p{N}]+/u).filter((w) => w.length > 2);
  const inText = new Set(text.toLowerCase().split(/[^\p{L}\p{N}]+/u));
  return words.find((w) => inText.has(w)) || null;
}

function renderMode(cfg) {
  const m = $("#mode"), t = $(".mode__text", m);
  if (cfg.llm.enabled && cfg.llm.remote) {
    m.dataset.state = "local"; t.textContent = "Rules on this server, AI reading optional.";
    m.title = `AI reading sends the report text to ${cfg.llm.host}, only for reports where you tick the box.`;
    $("#ai-box").hidden = false;
    const short = $("#ai-short");
    if (short) short.textContent = `Finds more, but sends the text to ${cfg.llm.host}. Remove names first.`;
    $("#ai-note").textContent = `Sends the report text to ${cfg.llm.host}, which passes it to a company that runs the AI models (${cfg.llm.models.join(", ")}). `
      + "We ask for companies that do not keep the text or train on it. The patient boxes above are not sent. Remove names, dates of birth and record numbers from the text first.";
    $("#privacy").textContent = "Processed in memory and never stored here. The text stays on this server unless you tick AI reading.";
    $("#drop-meta").textContent = "PDF, Word (.docx) or text. Opened on this server.";
  } else if (cfg.llm.enabled) {
    m.dataset.state = "local"; t.textContent = `${cfg.extractor} · local model`;
    m.title = `Models: ${cfg.llm.models.join(", ")} at ${cfg.llm.host}`;
  } else {
    m.dataset.state = "local"; t.textContent = "Reports are read on this server only.";
    m.title = "No language model configured. Deterministic rule extractor.";
  }
}

/* ---------------------------------------------------------------- actions */
let rescoreTimer = null, reqSeq = 0; // reqSeq drops replies that a newer request has overtaken
function setBusy(b) {
  state.busy = b;
  const btn = $("#run"); btn.disabled = b; btn.classList.toggle("is-busy", b);
  $(".btn__label", btn).textContent = b ? "Analysing…" : "Analyse report";
}
function formError(msg) { const e = $("#form-error"); e.hidden = !msg; e.textContent = msg || ""; }

async function analyse() {
  const text = $("#report").value.trim();
  const caseId = $("#caseid").value.trim() || "case-1";
  if (!text) { formError("Add a report first."); $("#report").focus(); return; }
  if (!/^[A-Za-z0-9._-]+$/.test(caseId)) { const more = $("#fund"); if (more) more.open = true; formError("Case reference may use letters, numbers, dot, dash and underscore only."); return; }
  const ai = useAI(), named = ai ? nameInText(text) : null;
  if (named) { formError(`The report text still contains the patient's name ("${named}"). Remove it before using AI reading, or untick AI reading.`); $("#report").focus(); return; }
  formError(""); setBusy(true); showEmpty();
  state.tab = "main"; // a new report opens on the main answers
  const my = ++reqSeq;
  try {
    const res = await api("/api/triage", { report: text, cma_done: $("#cma").checked, cfdna_low_risk: $("#cfdna").checked, context: caseContext(), case_id: caseId, allow_remote: ai });
    if (my !== reqSeq) return;
    if (text !== $("#report").value.trim()) return;
    state.findings = res.findings.map((f) => ({ ...f }));
    state.ga = res.gestational_age_weeks; state.edited = false; state.cand = ""; state.readText = text;
    state.lock.checked = state.lock.noResult = false; // a new report needs a new check
    render(res);
    if (window.matchMedia("(max-width: 1279px)").matches) $("#results").scrollIntoView({ behavior: "smooth", block: "start" });
  } catch (err) {
    formError(`Analysis failed: ${err.message}`);
  } finally { setBusy(false); }
}

function rescore() {
  clearTimeout(rescoreTimer);
  rescoreTimer = setTimeout(async () => {
    if (state.busy) { rescore(); return; } // wait for the running analysis, then update it
    const my = ++reqSeq;
    try {
      const res = await api("/api/rescore", {
        findings: state.findings.map(({ hpo_id, status, evidence, ga_weeks, source }) => ({ hpo_id, status, evidence: evidence || "", ga_weeks, source })),
        ga_weeks: state.ga, cma_done: $("#cma").checked, cfdna_low_risk: $("#cfdna").checked, context: caseContext(), case_id: $("#caseid").value.trim() || "case-1",
        candidate_genes: state.cand, cardiac_protocol: state.result.scan_context?.cardiac_protocol ?? null,
        extractor: state.edited ? `${state.result.extractor_orig || state.result.extractor} + clinician edits` : (state.result.extractor_orig || state.result.extractor),
      });
      if (my !== reqSeq) return; // a newer analysis or update has started
      res.extractor_orig = state.result.extractor_orig || state.result.extractor;
      res.warnings = state.result.warnings;
      state.findings = res.findings.map((f) => ({ ...f }));
      render(res, true);
    } catch (err) { toast(`Could not update: ${err.message}`); }
  }, 150);
}
function edit(fn) { fn(); state.edited = true; state.lock.checked = false; rescore(); } // changed findings need a new check

function showEmpty() { clearTimeout(rescoreTimer); ++reqSeq; $("#empty").hidden = false; $("#out").hidden = true; state.result = null; }

/* ---------------------------------------------------------------- render */
/* Layout: three plain answers on top, everything else in closed sections. */
function render(res, keepFocus = false) {
  state.result = res;
  const active = keepFocus ? document.activeElement?.dataset?.key : null;
  const out = $("#out");
  const tp = res.test_pathway;
  const funded = state.tab === "funded" && tp?.msac;
  const review = () => [
    h("section", { class: "answers" }, card("1", "Review required", h("p", {text: tp.summary}))),
    h("div", { class: "folds" }, fold("findings", "Check or add findings", [findingsBody()], findingsHint()))];
  const main = () => [
    answers(res),
    h("div", { class: "folds" },
      fold("findings", "Findings", [findingsBody(), sub("look", "What to look for next on the scan", lookBody(res))], findingsHint()),
      fold("plan", "Test plan", tp ? [
        planBody(tp.steps, tp.group),
        sub("guides", "Guidelines and limits", guidesBody(res)),
        tp.msac ? h("button", { type: "button", class: "linkish", onclick: () => show("funded") }, "Compare with the deferred MSAC 1793 proposal") : null] : null,
        tp ? nSteps(tp.steps) : ""),
      fold("conditions", "Conditions and genes", [
        driversBody(res),
        res.gene_list.given ? sub("genes", `Gene list before testing (${res.gene_list.n_genes} genes)`, genesBody(res)) : null,
        sub("after", "After sequencing: rank candidate genes", afterBody(res))]),
      fold("numbers", "How this was worked out", [
        numbersBody(res),
        sub("case", "Case details", meta(res)),
        sub("files", "Other file formats", exportsBody(res), "exports-sec")]))];
  const fund = () => [
    fundedAnswers(res),
    h("div", { class: "folds" },
      fold("f-plan", "Funded test plan", tp.funded.applied ? planBody(tp.funded.steps, tp.group) : null,
        nSteps(tp.funded.steps)),
      fold("f-rules", "Funding rules check", msacDetail(tp.msac)))];
  out.replaceChildren(...[
    head(res),
    funded ? h("div", { class: "back" }, h("button", { type: "button", class: "linkish", id: "back", onclick: () => show("main") }, "← Back to the main result")) : null,
    h("div", { class: "alerts" }, ...alerts(res)),
    ...(tp?.withheld ? review() : funded ? fund() : main()),
    funded ? h("p", { class: "limits-note", text: "MSAC deferred application 1793. This comparison does not establish funding eligibility." }) : null].filter(Boolean));
  $("#empty").hidden = true; out.hidden = false;
  if (active) out.querySelector(`[data-key="${CSS.escape(active)}"]`)?.focus();
}

/* The funded genome check is a separate view, opened from the test plan. */
function show(view) {
  state.tab = view;
  render(state.result);
  $("#results").scrollIntoView({ block: "start" });
  (view === "funded" ? $("#back") : $("#fold-plan summary"))?.focus({ preventScroll: true });
}

/* A lighter section inside a section. */
function sub(id, title, body, cls) {
  if (!body) return null;
  const d = h("details", { class: `sub ${cls || ""}`, id: `fold-${id}`, open: state.open.has(id) },
    h("summary", { text: title }), h("div", { class: "sub__body" }, body));
  d.addEventListener("toggle", () => { if (d.open) state.open.add(id); else state.open.delete(id); });
  return d;
}

function fold(id, title, body, hint, cls) {
  if (!body) return null;
  const d = h("details", { class: `fold ${cls || ""}`, id: `fold-${id}`, open: state.open.has(id) },
    h("summary", { class: "fold__sum" },
      h("span", { class: "fold__t", text: title }),
      hint ? h("span", { class: "fold__hint", text: hint }) : null,
      svg('<path d="m6 8 4 4 4-4" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"/>', "fold__chev")),
    h("div", { class: "fold__body" }, body));
  d.addEventListener("toggle", () => { if (d.open) state.open.add(id); else state.open.delete(id); });
  return d;
}

function head(res) {
  return h("header", { class: "sheet__head" },
    h("h2", { class: "h2", id: "out-title", text: "Result" }),
    h("span", { class: "sheet__status", text: `${res.gestational_age_weeks == null ? "Weeks not stated" : gaText(res.gestational_age_weeks)} · ${res.case_id}` }));
}

function patient() {
  return { name: $("#p-name").value.trim(), dob: $("#p-dob").value, scan_date: $("#p-scan").value, clinician: $("#p-clin").value.trim() };
}
function fmtDate(iso) {
  if (!iso) return "Not given";
  const d = new Date(`${iso}T00:00:00`);
  return isNaN(d) ? iso : d.toLocaleDateString(undefined, { day: "numeric", month: "short", year: "numeric" });
}

function meta(res) {
  const p = patient();
  const item = (k, v, cls) => h("div", {}, h("dt", { class: "label", text: k }), h("dd", { class: cls, text: v }));
  return h("dl", { class: "meta" },
    item("Patient", p.name || "Not given"),
    item("Date of birth", fmtDate(p.dob)),
    item("Scan date", fmtDate(p.scan_date)),
    item("Gestational age", gaText(res.gestational_age_weeks)),
    item("Case", res.case_id, "mono"),
    item("Read by", res.extractor));
}

function alerts(res) {
  const out = [];
  const uncoded = [], warns = [];
  for (const w of res.warnings || []) { const m = /^No suitable HPO term for '(.*)'$/.exec(w); if (m) uncoded.push(m[1]); else warns.push(w); }
  if (uncoded.length) out.push(h("div", { class: "alert alert--info" }, svg(ICON.info),
    h("span", { text: `AI reading could not match these words to a coded finding: ${[...new Set(uncoded)].join("; ")}. Check that nothing important is missing from the findings list.` })));
  for (const w of warns) out.push(h("div", { class: "alert alert--warn" }, svg(ICON.warn), h("span", { text: w })));
  const p = res.score.nongenetic_pattern;
  if (p) out.push(h("div", { class: "alert alert--info" }, svg(ICON.info), h("span", {}, h("strong", { text: "Known low-yield pattern: " }), p)));
  const dom = res.score.dominance, top = res.score.drivers?.[0];
  if (dom?.limited && top) out.push(h("div", { class: "alert alert--info" }, svg(ICON.info), h("span", {}, h("strong", { text: "Estimate limited: " }),
    `one rare condition (${top.name}) makes up ${pct(dom.top_share)} of the fit, so its effect on the expected yield was capped.`)));
  if (!res.findings.some((f) => f.status !== "absent"))
    out.push(h("div", { class: "alert alert--warn" }, svg(ICON.warn), h("span", { text: "No abnormal findings were recognised. Check the report text, or add terms below." })));
  if (state.edited)
    out.push(h("div", { class: "alert alert--info" }, svg(ICON.info), h("span", { text: "Scores reflect your edits to the phenotype, not the original extraction." }),
      h("button", { class: "btn btn--quiet btn--sm", type: "button", onclick: () => analyse() }, "Discard edits")));
  return out;
}

/* ---------------------------------------------------------------- the three answers */
const cap = (s) => (s ? s[0].toUpperCase() + s.slice(1) : s);
const card = (n, q, ...body) => h("article", { class: "ans", "aria-labelledby": `ans-${n}` },
  h("p", { class: "ans__q", id: `ans-${n}` }, h("span", { class: "ans__n", text: n }), q), ...body);
const verdictRow = (a, y) => h("div", { class: "ans__row" },
  h("p", { class: `verdict verdict--${a.tone}`, text: a.word }),
  h("p", { class: "ans__yield" }, y.label.includes(" to ") ? "Expected yield " : "Expected yield about ", h("b", { text: y.label }), h("span", { class: "ans__sub", text: y.meaning })));
const dlCard = (n, note) => card(n, "Draft laboratory referral",
  h("div", { class: "ans__row ans__row--dl" },
    h("button", { class: "btn btn--primary", type: "button", onclick: (e) => downloadPdf(e.currentTarget) }, "Download referral packet (PDF)"),
    h("p", { class: "ans__fine", text: note })));

/* The gene list made before testing: shown only when exome or genome sequencing is part of the plan. */
function geneCard(n, gl) {
  return card(n, "Genes to look at first",
    gl.given ? h("div", { class: "genes" }, ...gl.genes.slice(0, 10).map((g) => h("span", { class: "gene", title: g.condition || "", text: g.gene }))) : null,
    h("p", { class: "ans__fine", text: gl.given ? `${gl.reliability.text} ${gl.note}` : gl.reason }),
    gl.warning ? h("div", { class: "alert alert--warn" }, svg(ICON.warn), h("span", {}, h("strong", { text: "Few findings. " }), gl.warning,
      gl.check_on_scan.length ? ` Not mentioned: ${gl.check_on_scan.join(", ")}.` : "")) : null);
}

/* One confirmed file for the analysis after sequencing. */
function lockCard(n) {
  const box = (key, text) => {
    const input = h("input", { type: "checkbox", id: `lock-${key}`, checked: state.lock[key] });
    input.addEventListener("change", () => { state.lock[key] = input.checked; });
    return h("label", { class: "check" }, input, h("span", { class: "check__box", "aria-hidden": "true" }), h("span", { text }));
  };
  const who = h("input", { type: "text", id: "lock-who", maxlength: "60", autocomplete: "off", value: state.lock.who });
  who.addEventListener("input", () => { state.lock.who = who.value; });
  return card(n, "Confirm and lock the case file",
    h("p", { class: "ans__fine", text: "Check the findings list below against the report, then lock it. The analysis after sequencing reads this file, so nobody enters the findings again. The words quoted from the report are in the file: check them for names." }),
    box("checked", "I have checked every finding against the report."),
    box("noResult", "No genetic result is known for this pregnancy yet."),
    h("label", { class: "field" }, h("span", { class: "label", text: "Your role or initials" }), who),
    h("button", { class: "btn btn--primary", type: "button", onclick: (e) => downloadCaseFile(e.currentTarget) }, "Download case file"));
}

/* Where the estimate sits between No, Maybe and Yes. The axis is stretched at the low end, where the cut-offs are. */
const AXIS = [[0, 0], [0.05, 20], [0.1, 40], [0.25, 60], [0.5, 80], [1, 100]];
function axisPos(x) {
  for (let i = 1; i < AXIS.length; i++) {
    const [x0, y0] = AXIS[i - 1], [x1, y1] = AXIS[i];
    if (x <= x1) return y0 + ((x - x0) / (x1 - x0)) * (y1 - y0);
  }
  return 100;
}
const CHANGE = {
  not_confirmed: (l) => `If ${l} is not confirmed`, confirmed: (l) => `If ${l} is confirmed`,
  ruled_out: (l) => `If ${l} is ruled out`, also_seen: (l) => `If a scan also shows ${l}`,
};
function decisionBlock(d) {
  if (!d) return null;
  const at = (cls, x) => { const e = h("i", { class: cls }); e.style.left = `${axisPos(x)}%`; return e; };
  const range = at("dl__range", d.low); range.style.width = `${Math.max(1, axisPos(d.high) - axisPos(d.low))}%`;
  const rank = { not_confirmed: 0, confirmed: 1, ruled_out: 1, also_seen: 2 };
  const ch = [...d.changes].sort((a, b) => rank[a.kind] - rank[b.kind]);
  const li = (c) => h("li", {}, `${CHANGE[c.kind](c.label)}: `, h("b", { text: c.answer }), ` (${pct(c.probability)})`);
  const said = d.level === "insufficient" ? `Chance of a single-gene cause: ${pct(d.low)} to ${pct(d.high)}`
    : `Chance of a single-gene cause: ${pct(d.probability)}, range ${pct(d.low)} to ${pct(d.high)}`;
  return h("div", { class: "dl" },
    h("p", { class: "dl__say" }, h("b", { class: `dl__tag dl__tag--${d.level}`, text: d.title }), " ", d.text),
    h("div", { class: "dl__bar", role: "img", "aria-label": `${said}. Cut-offs at ${pct(d.consider)} and ${pct(d.sequence)}.` },
      h("div", { class: "dl__zones" }, h("span", { text: "No" }), h("span", { text: "Maybe" }), h("span", { text: "Yes" })),
      range, d.level === "insufficient" ? null : at("dl__pt", d.probability),
      h("div", { class: "dl__axis" }, ...AXIS.map(([x, y]) => { const s = h("span", { text: pct(x) }); s.style.left = `${y}%`; return s; }))),
    h("p", { class: "ans__fine", text: `${said}.` }),
    ch.length ? h("p", { class: "dl__h", text: "What would change the answer" }) : null,
    ch.length ? h("ul", { class: "dl__ch" }, ...ch.slice(0, 3).map(li)) : null,
    ch.length > 3 ? h("details", { class: "more dl__more" }, h("summary", { text: `${ch.length - 3} more` }), h("ul", { class: "dl__ch" }, ...ch.slice(3).map(li))) : null);
}

function answers(res) {
  const tp = res.test_pathway;
  const out = [];
  if (tp) {
    out.push(card("1", "Sequencing triage for review", verdictRow(tp.answer, tp.yield),
      h("p", { class: "ans__why", text: tp.answer.reason }), decisionBlock(tp.decision)));
    out.push(card("2", "Proposed tests for review",
      h("p", { class: "ans__test", text: tp.summary }),
      /trio/i.test(tp.summary) ? h("p", { class: "ans__fine", text: "Trio means the baby and both parents are tested together." }) : null));
  }
  out.push(geneCard(String(out.length + 1), res.gene_list));
  out.push(dlCard(String(out.length + 1), "Findings, test plan and gene list in one file."));
  out.push(lockCard(String(out.length + 1)));
  return h("section", { class: "answers", "aria-label": "Answers" }, ...out);
}

function fundedAnswers(res) {
  const tp = res.test_pathway, m = tp.msac, f = tp.funded;
  return h("section", { class: "answers", "aria-label": "Funded genome answers" },
    h("p", { class: "tab-intro" }, "This checks the case against the draft Medicare item for prenatal exome or genome sequencing (MSAC Application 1793, deferred). It is separate from the main pathway. ",
      h("a", { href: m.source.url, rel: "noreferrer noopener", target: "_blank", text: "Read the draft (PDF)" })),
    card("1", "Does the draft funding rule apply?", verdictRow(m.answer, tp.yield), h("p", { class: "ans__why", text: m.answer.reason })),
    card("2", "Which test under the funded route?",
      h("p", { class: "ans__test", text: f.applied ? f.summary : "Does not apply." }),
      h("p", { class: "ans__fine", text: f.applied ? (/trio/i.test(f.summary) ? "Trio means the baby and both parents are tested together. Measurements can be added in the form." : "Measurements can be added in the form.") : f.note })),
    dlCard("3", "The PDF has the main pathway first and the deferred MSAC comparison on its last page."));
}

/* ---------------------------------------------------------------- details */
const ACTION = {
  first: ["Do first", "act--go"], next: ["Then", "act--go"], parallel: ["Same time as microarray", "act--go"],
  if_normal: ["If the previous test is normal", "act--then"], consider: ["Consider", "act--maybe"],
  optional: ["Optional", "act--maybe"], not_needed: ["Not suggested now", "act--no"], done: ["Done or covered", "act--no"],
  with_exome: ["Only with exome (option B)", "act--then"],
};
const CAUSE = {
  aneuploidy: "Whole chromosome extra or missing",
  cnv: "Small missing or extra piece (CNV)",
  monogenic: "Single-gene (monogenic) cause",
  not_found: "Not found by these tests",
};
const doiLink = (doi) => h("a", { href: `https://doi.org/${doi}`, rel: "noreferrer noopener", target: "_blank", text: `doi:${doi}` });

function planBody(stepList, group) {
  const steps = stepList.map((st) => {
    const [lab, cls] = ACTION[st.action] || [st.action, ""];
    return h("li", { class: `step ${st.order ? "" : "step--off"}` },
      h("div", { class: "step__n mono", text: st.order ? String(st.order) : "–" }),
      h("div", { class: "step__body" },
        h("div", { class: "step__top" },
          h("h4", { class: "step__t", text: st.test }),
          h("span", { class: `act ${cls}`, text: lab }),
          st.finds_cause != null ? h("span", { class: "step__p mono", title: "Chance this step finds the cause if earlier steps were normal", text: `finds cause ≈ ${pct(st.finds_cause)}` }) : null),
        h("ul", { class: "step__why" }, ...st.reasons.map((r) => h("li", { text: r }))),
        st.sources.length ? h("p", { class: "step__src" }, "Sources: ", ...st.sources.flatMap((d, i) => [i ? ", " : "", doiLink(d)])) : null));
  });
  return h("div", { class: "tp" },
    h("p", { class: "note note--top", text: `Phenotype group: ${group}. "Finds cause" is the chance that step finds the cause if the earlier steps were normal.` }),
    h("ol", { class: "steps-tp" }, ...steps));
}

function msacDetail(m) {
  const list = (title, xs) => xs.length ? [h("p", { class: "label pk-sub", text: title }), h("ul", { class: "plain-list" }, ...xs.map((x) => h("li", { text: x })))] : [];
  return h("div", { class: "tp" },
    h("p", { class: "note note--top" }, h("b", { text: `${m.label}. ` }), m.yield_text, " ", m.test ? `${m.test}. ` : "",
      h("a", { href: m.source.url, rel: "noreferrer noopener", target: "_blank", text: "MSAC 1793 PICO (PDF)" })),
    ...list("Findings that qualify (PICO p.27 to 28)", m.met),
    ...list("Depends on the clinical geneticist", m.grey),
    ...list("Does not meet", m.not_met),
    ...list("Possible exclusions (PreGen study rules, PICO p.8)", m.exclusions),
    m.guideline ? h("p", { class: "note" }, h("b", { text: `${m.guideline.body}: ` }), m.guideline.text) : null,
    h("ul", { class: "caveats" }, h("li", { text: m.status }), ...m.notes.map((x) => h("li", { text: x }))));
}

function scoreBlock(lk) {
  const clamp = (x) => Math.max(0, Math.min(100, x * 100));
  const band = h("div", { class: "scale__band" }); band.style.left = `${clamp(lk.low)}%`; band.style.width = `${clamp(lk.high) - clamp(lk.low)}%`;
  const pt = h("div", { class: "scale__pt" }); pt.style.left = `${clamp(lk.probability)}%`;
  const tick = h("div", { class: "scale__tick", title: `Published group yield ${pct(lk.group_yield)}` }); tick.style.left = `${clamp(lk.group_yield)}%`;
  return h("div", { class: "lk" },
    h("p", { class: "label", text: "Phenotype score" }),
    h("p", { class: "lk__line" }, "Calibrated score for how well the findings fit single-gene conditions: ",
      h("b", { text: pct(lk.probability) }), ` (95% range ${pct(lk.low)} to ${pct(lk.high)}), against a ${lk.group} group average of ${pct(lk.group_yield)}. It moves the single-gene estimate above up or down. It is not a separate yield.`),
    h("div", { class: "scale", role: "img", "aria-label": `Likelihood ${pct(lk.probability)}, range ${pct(lk.low)} to ${pct(lk.high)}, group yield ${pct(lk.group_yield)}` },
      h("div", { class: "scale__track" }), band, tick, pt,
      h("div", { class: "scale__axis" }, ...["0", "25", "50", "75", "100%"].map((x) => h("span", { text: x })))),
    h("div", { class: "legend" },
      h("span", {}, h("i", { class: "l-band" }), "95% range"),
      h("span", {}, h("i", { class: "l-tick" }), `${lk.group} group yield ${pct(lk.group_yield)}`)),
    h("p", { class: "note", text: lk.note }));
}

function numbersBody(res) {
  const tp = res.test_pathway, lk = res.likelihood;
  const kids = [];
  if (tp) {
    const sh = tp.shares, mono = tp.monogenic;
    const keys = ["aneuploidy", "cnv", "monogenic", "not_found"];
    kids.push(
      h("p", { class: "note note--top", text: tp.yield.per100 }),
      h("p", { class: "label", text: !sh.aneuploidy_known ? "Likely type of cause, if the chromosome count is normal"
        : sh.after_low_chance_nipt ? "Likely type of cause, before any test (the low-chance NIPT is not included)" : "Likely type of cause, before any test" }),
      h("div", { class: "cause-bar", role: "img", "aria-label": keys.map((k) => `${CAUSE[k]} ${sh[k] == null ? "unknown" : pct(sh[k])}`).join(", ") },
        ...keys.map((k) => { const seg = h("span", { class: `cb cb--${k}` }); seg.style.width = `${Math.max(0, (sh[k] || 0) * 100)}%`; return seg; })),
      h("ul", { class: "cause-leg" }, ...keys.map((k) => h("li", {},
        h("i", { class: `cb cb--${k}` }), h("span", { text: CAUSE[k] }),
        h("b", { class: "mono", text: sh[k] == null ? "not estimated" : pct(sh[k]) })))),
      h("p", { class: "note", text: `Single-gene estimate ${pct(mono.probability)} (range ${pct(mono.low)} to ${pct(mono.high)}). ${mono.how} ${mono.note}` }));
  }
  if (!lk.fixed) kids.push(scoreBlock(lk));  // soft markers alone use a published rate, not the phenotype score
  if (tp) {
    kids.push(h("p", { class: "label pk-sub", text: "Published studies behind each number" }),
      ...["aneuploidy", "cnv", "monogenic"].map((k) => {
        const c = tp.causes[k];
        const hd = c.value == null ? "no combined estimate" : `${pct(c.value)} (95% interval ${pct(c.low)} to ${pct(c.high)})`;
        return h("details", { class: "evsrc" },
          h("summary", {}, h("b", { text: CAUSE[k] }), ` · ${hd} · ${c.agreement}`),
          c.estimates.length ? h("table", { class: "evsrc__t" },
            h("thead", {}, h("tr", {}, ...["Estimate", "95% interval", "n", "Population", "Source", "Used"].map((x) => h("th", { text: x })))),
            h("tbody", {}, ...c.estimates.map((e) => h("tr", {},
              h("td", { class: "mono", text: pct(e.value, 1) }),
              h("td", { class: "mono", text: e.low == null ? "–" : `${pct(e.low)}–${pct(e.high)}` }),
              h("td", { class: "mono", text: e.n == null ? "–" : String(e.n) }),
              h("td", { text: e.note || "" }),
              h("td", {}, e.cite.split(".")[0] + ". ", doiLink(e.doi)),
              h("td", { text: e.pooled ? "yes" : "not used" }))))) : h("p", { class: "note", text: "No published estimate collected yet for this group." }));
      }));
  }
  return h("div", { class: "tp" }, ...kids);
}

function guidesBody(res) {
  const tp = res.test_pathway;
  const items = [...(res.recommendation.caveats || []), ...(tp ? tp.limits : [])];
  return h("div", {},
    tp ? h("ul", { class: "plain-list" }, ...tp.guidelines.map((g) => h("li", {}, h("b", { text: g.body + ": " }), g.text, " ",
      g.doi ? doiLink(g.doi) : h("a", { href: g.url, rel: "noreferrer noopener", target: "_blank", text: new URL(g.url).hostname.replace(/^www\./, "") })))) : null,
    h("ul", { class: "caveats" }, ...[...new Set(items)].map((l) => h("li", { text: l }))));
}

function findingsHint() {
  const n = (s) => state.findings.filter((f) => f.status === s).length;
  return `${n("present")} present, ${n("absent")} looked for and not seen${n("uncertain") ? `, ${n("uncertain")} uncertain` : ""}`;
}

function findingsBody() {
  const order = { present: 0, uncertain: 1, absent: 2 };
  const rows = state.findings.map((f, i) => ({ f, i })).sort((a, b) => order[a.f.status] - order[b.f.status] || a.i - b.i);
  const tbody = h("tbody", {}, ...rows.map(({ f, i }) => {
    const sel = h("select", { class: "status", "data-v": f.status, "data-key": `st-${f.hpo_id}`, "aria-label": `Status of ${f.label}`,
      onchange: (e) => edit(() => { state.findings[i].status = e.target.value; state.findings[i].source = "clinician"; }) },
      ...["present", "uncertain", "absent"].map((s) => h("option", { value: s, selected: s === f.status, text: s[0].toUpperCase() + s.slice(1) })));
    return h("tr", { class: `is-${f.status}` },
      h("td", { class: "c-status" }, sel),
      h("td", { class: "c-term" }, h("div", { class: "term", text: f.label }),
        h("div", { class: "hpo" }, h("a", { href: `https://hpo.jax.org/browse/term/${f.hpo_id}`, target: "_blank", rel: "noreferrer noopener", text: f.hpo_id }))),
      h("td", { class: "c-grp" }, h("span", { class: "grp", text: f.group || "Other" })),
      h("td", { class: "c-evid" }, f.evidence ? h("span", { class: "evid", text: f.evidence }) : h("span", { class: "src", text: "added by clinician" })),
      h("td", { class: "c-src" }, h("span", { class: "src", text: f.source })),
      h("td", { class: "c-del" }, h("button", { class: "icon-btn", type: "button", "aria-label": `Remove ${f.label}`, title: "Remove",
        onclick: () => edit(() => state.findings.splice(i, 1)) }, svg(ICON.x))));
  }));
  const table = state.findings.length
    ? h("table", { class: "tbl" }, h("thead", {}, h("tr", {}, ...["Status", "Finding and HPO code", "Body system", "Words in the report", "Read by", ""].map((t) => h("th", { scope: "col", text: t })))), tbody)
    : h("p", { class: "note", text: "No findings. Add one below." });
  return h("div", {},
    h("p", { class: "note note--top", text: "Each finding is coded with the Human Phenotype Ontology (HPO), the standard list labs use. Change a status or add a finding and the answers update." }),
    table, addTerm());
}

function addTerm() {
  const input = h("input", { type: "text", placeholder: "Add an HPO term, e.g. cleft lip or HP:0000204", autocomplete: "off", "aria-label": "Search HPO terms to add",
    role: "combobox", "aria-expanded": "false", "aria-controls": "hpo-suggest", "aria-autocomplete": "list", "data-key": "add-term" });
  const list = h("ul", { class: "suggest", id: "hpo-suggest", role: "listbox", hidden: true });
  let items = [], sel = -1, timer = null, seq = 0;
  const close = () => { list.hidden = true; input.setAttribute("aria-expanded", "false"); sel = -1; };
  const choose = (it) => {
    if (state.findings.some((f) => f.hpo_id === it.hpo_id)) { toast(`${it.label} is already listed`); return; }
    edit(() => state.findings.push({ hpo_id: it.hpo_id, label: it.label, status: "present", evidence: "", ga_weeks: state.ga, source: "clinician", group: it.group }));
    setTimeout(() => document.querySelector('[data-key="add-term"]')?.focus(), 400);
  };
  const paint = () => {
    list.replaceChildren(...items.map((it, j) => h("li", { role: "option", id: `opt-${j}`, "aria-selected": String(j === sel),
      onmousedown: (e) => { e.preventDefault(); choose(it); } }, h("span", { text: it.match }), h("span", { class: "hpo", text: it.hpo_id }))));
    list.hidden = !items.length; input.setAttribute("aria-expanded", String(!!items.length));
    if (sel >= 0) input.setAttribute("aria-activedescendant", `opt-${sel}`); else input.removeAttribute("aria-activedescendant");
  };
  input.addEventListener("input", () => {
    clearTimeout(timer);
    const q = input.value.trim();
    if (q.length < 2) { items = []; paint(); return; }
    timer = setTimeout(async () => {
      const my = ++seq;
      try { const r = await api(`/api/hpo/search?q=${encodeURIComponent(q)}&k=8`); if (my === seq) { items = r; sel = -1; paint(); } } catch (_) {}
    }, 160);
  });
  input.addEventListener("keydown", (e) => {
    if (e.key === "ArrowDown" && items.length) { e.preventDefault(); sel = (sel + 1) % items.length; paint(); }
    else if (e.key === "ArrowUp" && items.length) { e.preventDefault(); sel = (sel - 1 + items.length) % items.length; paint(); }
    else if (e.key === "Enter") { e.preventDefault(); if (items[sel >= 0 ? sel : 0]) choose(items[sel >= 0 ? sel : 0]); }
    else if (e.key === "Escape") close();
  });
  input.addEventListener("blur", () => setTimeout(close, 100));
  return h("div", { class: "add" }, svg(ICON.search), input, list);
}

function lookBody(res) {
  const nl = res.next_look && { ...res.next_look, items: [...res.next_look.items].sort((a, b) => !!b.changes_answer - !!a.changes_answer) };
  if (!nl?.items.length) return null;
  return h("div", {},
    h("p", { class: "note note--top", text: "Not mentioned in the report so far, and the most likely to show something given the conditions that fit." }),
    h("ol", { class: "drivers" }, ...nl.items.map((x, i) => h("li", { class: "drv" },
      h("div", {}, h("div", { class: "drv__share", text: String(i + 1) })),
      h("div", {},
        h("div", {}, h("span", { class: "drv__name", text: x.structure }), h("span", { class: "src", text: ` look for: ${x.label.toLowerCase()}` }),
          x.changes_answer ? h("span", { class: "act act--then look__tag", text: "could change the answer" }) : null),
        x.if_seen.length ? h("p", { class: "matched" }, h("b", { text: "If seen, more likely: " }),
          x.if_seen.map((d) => `${d.name} (${pct(d.share_now, 1)} to ${pct(d.share_then, 1)} of the fit)`).join("; ")) : null)))),
    h("p", { class: "note", text: nl.note }));
}

/* Candidate genes come from the lab after sequencing. They reorder genes only; the yield does not change. */
function afterBody(res) {
  const cand = res.candidate_genes, ranked = res.score.gene_ranking || [];
  const box = h("textarea", { class: "cand", rows: "3", maxlength: "20000", spellcheck: "false", "data-key": "cand",
    "aria-label": "Candidate genes", placeholder: "e.g. FGFR3, COL2A1, SLC26A2" });
  box.value = state.cand;
  const go = h("button", { class: "btn btn--quiet btn--sm", type: "button", onclick: () => { state.cand = box.value.trim(); rescore(); } }, "Rank these genes");
  const missing = cand?.not_in_knowledge_base || [];
  return h("div", {},
    h("p", { class: "note note--top", text: "Use this once the lab has a list of genes with possible disease-causing variants. It orders them by how well each fits the findings. It does not judge the variants." }),
    box, h("div", { class: "exports cand__go" }, go),
    cand ? (ranked.length ? h("ol", { class: "drivers" }, ...ranked.map((g, i) => h("li", { class: "drv" },
      h("div", {}, h("div", { class: "drv__share", text: String(i + 1) })),
      h("div", {}, h("span", { class: "gene", text: g.gene }), " ", h("span", { class: "drv__name", text: g.disease_name }))))) : h("p", { class: "note", text: "None of these genes is linked to a condition in the database." })) : null,
    cand && cand.genes.length - missing.length > ranked.length ? h("p", { class: "note", text: `Showing the top ${ranked.length} of ${cand.genes.length - missing.length} known genes.` }) : null,
    missing.length ? h("p", { class: "note", text: `Not in the database, so not ranked: ${missing.join(", ")}. This does not rule them out.` }) : null);
}

function driversBody(res) {
  const d = res.score.drivers || [];
  const sc = res.score;
  const body = d.length
    ? h("ol", { class: "drivers" }, ...d.map((x) => {
        const bar = h("span"); bar.style.width = `${Math.max(2, x.share * 100)}%`;
        const genes = x.genes.slice(0, 8);
        return h("li", { class: "drv" },
          h("div", {}, h("div", { class: "drv__share", text: pct(x.share, x.share < 0.1 ? 1 : 0) }), h("div", { class: "drv__bar" }, bar)),
          h("div", {},
            h("div", {}, h("span", { class: "drv__name", text: x.name }),
              h("a", { class: "hpo drv__id", href: x.disease_id.startsWith("ORPHA:") ? `https://www.orpha.net/en/disease/detail/${x.disease_id.slice(6)}` : `https://hpo.jax.org/browse/disease/${x.disease_id}`, target: "_blank", rel: "noreferrer noopener", text: x.disease_id })),
            h("div", { class: "genes", "aria-label": "Genes" }, ...genes.map((g) => h("span", { class: "gene", text: g })),
              x.genes.length > 8 ? h("span", { class: "src", text: `+${x.genes.length - 8} more` }) : null),
            x.matched.length ? h("p", { class: "matched" }, h("b", { text: "Matches " }), x.matched.join(", ")) : null));
      }))
    : h("p", { class: "note", text: "No conditions match the current findings." });
  return h("div", {},
    h("p", { class: "note note--top", text: `Share of the fit among single-gene conditions in public databases (Orphanet and OMIM). A ranking aid, not a diagnosis.${sc.systems.length ? ` Body systems: ${sc.systems.join(", ")}.` : ""}` }),
    body);
}

function genesBody(res) {
  const gl = res.gene_list, top = gl.genes.slice(0, gl.top_group);
  const inh = Object.entries(res.referral_packet.inheritance_share || {});
  return h("div", {},
    h("p", { class: "note note--top", text: `The PanelApp fetal anomaly genes, put in order for this fetus${gl.n_outside_panel ? `, and ${gl.n_outside_panel} other strong match${gl.n_outside_panel === 1 ? "" : "es"}` : ""}. ${gl.reliability.text}` }),
    inh.length ? h("p", { class: "label", text: "How the findings fit each inheritance pattern" }) : null,
    inh.length ? h("ul", { class: "inh" }, ...inh.map(([mo, v]) => {
      const bar = h("span"); bar.style.width = `${Math.max(1, v * 100)}%`;
      return h("li", {}, h("span", { class: "inh__m", text: mo }), h("span", { class: "inh__bar" }, bar), h("span", { class: "inh__v mono", text: pct(v) }));
    })) : null,
    h("p", { class: "label pk-sub", text: `First ${top.length} genes` }),
    h("ol", { class: "drivers" }, ...top.map((x) => h("li", { class: "drv" },
      h("div", {}, h("div", { class: "drv__share", text: String(x.position) })),
      h("div", {},
        h("div", {}, h("span", { class: "gene", text: x.gene }), " ", h("span", { class: "drv__name", text: x.condition || "No catalogued condition" }),
          x.inheritance?.length ? h("span", { class: "src", text: ` ${x.inheritance.join(", ")}` }) : null,
          x.on_fetal_panel ? null : h("span", { class: "src", text: " Outside the fetal panel" })),
        x.matched_findings?.length ? h("p", { class: "matched" }, h("b", { text: "Matches " }), x.matched_findings.join(", ")) : null)))),
    h("div", { class: "exports pk-dl" },
      h("button", { class: "btn btn--quiet btn--sm", type: "button", onclick: () => download(`${res.case_id}.gene-list.tsv`, panelTsv(res), "text/tab-separated-values") }, `Download all ${gl.n_genes} genes (TSV)`)),
    h("p", { class: "note", text: gl.note }));
}

function panelTsv(res) {
  return ["position\tgene\ton_fetal_panel\trank_among_all_genes\tscore\tcondition\tinheritance\tmatched_findings",
    ...res.gene_list.genes.map((g) => [g.position, g.gene, g.on_fetal_panel ? "yes" : "no", g.rank_all_genes, g.score, g.condition || "",
      (g.inheritance || []).join("; "), (g.matched_findings || []).join("; ")].join("\t"))].join("\n") + "\n";
}

function exportsBody(res) {
  const id = res.case_id;
  const tsv = () => ["hpo_id\tlabel\tstatus\tga_weeks\tevidence",
    ...state.findings.map((f) => [f.hpo_id, f.label, f.status, f.ga_weeks ?? "", (f.evidence || "").replace(/[\t\n]/g, " ")].join("\t"))].join("\n");
  const btn = (label, fn) => h("button", { class: "btn btn--quiet btn--sm", type: "button", onclick: fn }, label);
  return h("div", {},
    h("p", { class: "note note--top", text: "For the lab's software. Phenopacket is the GA4GH standard file for a patient's findings; TSV opens in Excel." }),
    h("div", { class: "exports" },
      btn("Referral packet (JSON)", () => download(`${id}.referral-packet.json`, JSON.stringify({ ...res.referral_packet, phenopacket: res.phenopacket }, null, 2))),
      res.gene_list.given ? btn("Gene list (TSV)", () => download(`${id}.gene-list.tsv`, panelTsv(res), "text/tab-separated-values")) : null,
      btn("Phenopacket v2 (JSON)", () => download(`${id}.phenopacket.json`, JSON.stringify(res.phenopacket, null, 2))),
      btn("HPO list (TSV)", () => download(`${id}.hpo.tsv`, tsv(), "text/tab-separated-values")),
      btn("Full result (JSON)", () => download(`${id}.triage.json`, JSON.stringify(res, null, 2))),
      btn("Copy present HPO codes", async () => {
        const ids = state.findings.filter((f) => f.status === "present").map((f) => f.hpo_id).join(", ");
        try { await navigator.clipboard.writeText(ids); toast("Copied"); } catch (_) { toast(ids); }
      }),
      h("button", { class: "btn btn--quiet btn--sm", type: "button", onclick: (e) => printPdf(e.currentTarget) }, "Print the PDF")),
    h("p", { class: "note", text: "Phenopackets have no 'uncertain' status, so uncertain findings are left out of that file and kept in the TSV and full JSON." }));
}

/* ---------------------------------------------------------------- PDF */
const currentCase = () => ({
    findings: state.findings.map(({ hpo_id, status, evidence, ga_weeks, source }) => ({ hpo_id, status, evidence: evidence || "", ga_weeks, source })),
    ga_weeks: state.ga, cma_done: $("#cma").checked, cfdna_low_risk: $("#cfdna").checked, context: caseContext(), case_id: $("#caseid").value.trim() || "case-1",
    cardiac_protocol: state.result.scan_context?.cardiac_protocol ?? null,
    extractor: state.result.extractor,
});

function downloadCaseFile(button) {
  if (!state.lock.checked) { toast("Tick the box when you have checked the findings."); $("#lock-checked").focus(); return null; }
  if (!state.lock.who.trim()) { toast("Add your role or initials."); $("#lock-who").focus(); return null; }
  return withBusy(button, "Locking…", async () => {
    const file = await api("/api/case-file", { ...currentCase(), findings_confirmed: true, confirmed_by: state.lock.who.trim(), no_result_known: state.lock.noResult });
    download(`${file.case_id}.case-file.json`, JSON.stringify(file));
    toast("Case file locked. Keep it for the VCF analysis.");
  });
}

async function pdfBlob() {
  const body = { ...currentCase(), patient: patient(), report_text: $("#report").value.slice(0, 20000) };
  const r = await fetch("/api/report.pdf", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
  if (!r.ok) { let m = `${r.status}`; try { const j = await r.json(); m = typeof j.detail === "string" ? j.detail : (j.detail?.[0]?.msg || m); } catch (_) {} throw new Error(m); }
  return { blob: await r.blob(), caseId: body.case_id };
}

async function withBusy(button, busyLabel, fn) {
  if (!state.result) return;
  const label = button.textContent; button.disabled = true; button.textContent = busyLabel;
  try { await fn(); } catch (err) { toast(`${err.message}`); }
  finally { button.disabled = false; button.textContent = label; }
}

function downloadPdf(button) {
  return withBusy(button, "Preparing PDF…", async () => {
    const { blob, caseId } = await pdfBlob();
    const safe = (patient().name || caseId).replace(/[^A-Za-z0-9._-]+/g, "-").replace(/^-+|-+$/g, "") || "case";
    const url = URL.createObjectURL(blob);
    const a = h("a", { href: url, download: `triage-report-${safe}.pdf` }); document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  });
}

/* Print the same clean PDF, not the web page. Falls back to opening it in a new tab. */
function printPdf(button) {
  return withBusy(button, "Preparing…", async () => {
    const { blob } = await pdfBlob();
    const url = URL.createObjectURL(blob);
    document.getElementById("print-frame")?.remove();
    const frame = h("iframe", { id: "print-frame", src: url, title: "Report for printing", class: "print-frame" });
    let printed = false;
    frame.addEventListener("load", () => {
      setTimeout(() => {
        try { frame.contentWindow.focus(); frame.contentWindow.print(); printed = true; }
        catch (_) { window.open(url, "_blank", "noopener"); }
      }, 250);
    });
    document.body.append(frame);
    setTimeout(() => { if (!printed) window.open(url, "_blank", "noopener"); }, 4000);
    setTimeout(() => URL.revokeObjectURL(url), 120000);
  });
}

/* ---------------------------------------------------------------- upload */
function setupUpload() {
  const drop = $("#drop"), input = $("#file"), meta = $("#drop-meta");
  const original = meta.textContent;
  async function load(file) {
    if (!file) return;
    if (file.size > 10 * 1024 * 1024) { formError("File is larger than 10 MB."); return; }
    formError(""); drop.classList.add("is-busy"); meta.textContent = `Reading ${file.name}…`;
    try {
      const r = await fetch(`/api/extract-text?filename=${encodeURIComponent(file.name)}`, { method: "POST", headers: { "Content-Type": "application/octet-stream" }, body: file });
      const j = await r.json().catch(() => ({}));
      if (!r.ok) throw new Error(typeof j.detail === "string" ? j.detail : `${r.status}`);
      const report = $("#report");
      report.value = j.text; reportChanged();
      drop.classList.add("is-loaded"); meta.textContent = `${file.name} · ${j.chars.toLocaleString()} characters loaded. Check the text below, then analyse.`;
      report.focus();
    } catch (err) {
      drop.classList.remove("is-loaded"); meta.textContent = original; formError(err.message);
    } finally { drop.classList.remove("is-busy"); input.value = ""; }
  }
  input.addEventListener("change", () => load(input.files[0]));
  ["dragenter", "dragover"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add("is-drag"); }));
  ["dragleave", "drop"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.remove("is-drag"); }));
  drop.addEventListener("drop", (e) => load(e.dataTransfer?.files?.[0]));
  drop.addEventListener("click", (e) => { if (e.target === drop) input.click(); });
}

boot();
