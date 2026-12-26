/* VCF analysis page: upload, scan findings, run, result. Server text is inserted with textContent only. */
(() => {
  "use strict";
  const $ = (id) => document.getElementById(id);
  const words = (s) => String(s).replace(/_/g, " ");
  const ROLES = ["fetus", "mother", "father"];
  const API = "/api/v1/vcf";
  const SAVED = "fgt-vcf-job";
  const state = { info: null, job: null, files: {}, samples: {}, sent: {}, findings: new Map(), caseFile: "", busy: false };

  function el(tag, text, className) {
    const node = document.createElement(tag);
    if (text !== undefined && text !== null) node.textContent = text;
    if (className) node.className = className;
    return node;
  }
  function list(items) {
    const ul = el("ul");
    items.forEach((t) => ul.append(el("li", t)));
    return ul;
  }
  function table(headings, rows) {
    const box = el("div", null, "vcf__scroll");
    const t = el("table");
    const head = t.createTHead().insertRow();
    headings.forEach((h) => { const th = el("th", h); th.scope = "col"; head.append(th); });
    const body = t.createTBody();
    rows.forEach((cells) => {
      const row = body.insertRow();
      cells.forEach((c) => { row.insertCell().append(c instanceof Node ? c : document.createTextNode(String(c))); });
    });
    box.append(t);
    return box;
  }
  function fold(title, ...body) {
    const d = el("details", null, "sub");
    const inner = el("div", null, "sub__body");
    inner.append(...body);
    d.append(el("summary", title), inner);
    return d;
  }

  async function call(url, options) {
    const response = await fetch(url, options);
    if (response.status === 204) return null;
    const body = await response.json().catch(() => ({}));
    if (!response.ok) {
      const detail = Array.isArray(body.detail) ? body.detail[0]?.msg : body.detail;
      const error = new Error(detail || `The server answered with error ${response.status}.`);
      error.status = response.status;
      throw error;
    }
    return body;
  }
  function send(url, file, onProgress) {
    return new Promise((resolve, reject) => {
      const x = new XMLHttpRequest();
      x.open("PUT", url);
      x.setRequestHeader("Content-Type", "application/octet-stream");
      x.upload.onprogress = (e) => { if (e.lengthComputable) onProgress(Math.round((e.loaded / e.total) * 100)); };
      x.onerror = () => reject(new Error("The upload was interrupted. Check the connection and try again."));
      x.onload = () => {
        let body = {};
        try { body = JSON.parse(x.responseText); } catch (_) { /* a proxy error page is not JSON */ }
        if (x.status < 300) return resolve(body);
        const text = typeof body.detail === "string" ? body.detail : `The upload failed with error ${x.status}.`;
        reject(new Error(text));
      };
      x.send(file);
    });
  }
  function fail(message) {
    $("vcf-error").textContent = message || "";
    $("vcf-error").hidden = !message;
  }
  function setBusy(on) {
    state.busy = on;
    $("vcf-run").disabled = on;
    $("vcf-run").classList.toggle("is-busy", on);
  }

  /* ---------- step 1: files ---------- */
  async function openJob() {
    if (state.job) return;
    const headers = state.info.access_code_required ? { "X-Access-Code": $("access-code").value.trim() } : {};
    state.job = (await call(`${API}/jobs`, { method: "POST", headers })).job_id;
    state.sent = {};
  }
  async function upload(role) {
    const file = state.files[role];
    const note = $(`note-${role}`);
    if (!file || state.sent[role]) return;
    note.classList.remove("is-bad");
    try {
      await openJob();
      const found = await send(`${API}/jobs/${state.job}/files/${role}`, file, (p) => { note.textContent = `Uploading ${file.name}: ${p}%`; });
      state.sent[role] = true;
      state.samples[role] = found.samples;
      note.textContent = `${file.name} is ready.` + (found.genome_build ? ` ${found.genome_build}.` : "");
    } catch (error) {
      state.samples[role] = null;
      note.textContent = `${file.name}: ${error.message}`;
      note.classList.add("is-bad");
      throw error;
    }
  }
  function fillSamples(role) {
    const own = state.samples[role];
    const shared = role !== "fetus" && !state.files[role] ? state.samples.fetus : null;
    const names = own || (shared && shared.length > 1 ? shared : null);
    const select = $(`sample-${role}`);
    const before = select.value;
    select.replaceChildren();
    $(`sample-box-${role}`).hidden = !names || names.length < 2;
    if (!names) return;
    if (names.length > 1) select.append(new Option(shared ? "Not included" : "Choose", ""));
    names.forEach((n) => select.append(new Option(n, n)));
    if (names.includes(before)) select.value = before;
  }
  function refreshSamples() {
    ROLES.forEach(fillSamples);
    if ((state.samples.fetus || []).length > 1) $("parents").open = true;
    $("relations-box").hidden = !member("mother") && !member("father");
  }
  async function chosen(role, file) {
    if (state.sent[role]) await dropJob();
    state.files[role] = file || null;
    state.samples[role] = null;
    fail("");
    if (!file) $(`note-${role}`).textContent = "No file chosen.";
    else if (file.size > state.info.max_mb * 1024 * 1024) {
      state.files[role] = null;
      fail(`${file.name} is larger than ${state.info.max_mb} MB. Compress it with bgzip and try again.`);
    } else if (!state.info.access_code_required || $("access-code").value.trim()) {
      setBusy(true);
      try { await upload(role); } catch (_) { /* shown next to the file */ } finally { setBusy(false); }
    } else fail("Enter the access code, then choose the file again.");
    refreshSamples();
  }
  function member(role) {
    const sample = $(`sample-${role}`).value;
    if (!sample) return null;
    const affected = $(`affected-${role}`)?.value;
    return { file: state.files[role] ? role : "fetus", sample, affected: affected ? affected === "yes" : null };
  }
  async function dropJob() {
    const job = state.job;
    state.job = null;
    state.sent = {};
    sessionStorage.removeItem(SAVED);
    if (job) await call(`${API}/jobs/${job}`, { method: "DELETE" }).catch(() => {});
  }

  /* ---------- step 2: findings ---------- */
  async function caseFileChosen(file) {
    const note = $("note-case");
    state.caseFile = "";
    note.classList.remove("is-bad");
    $("typed").hidden = false;
    if (!file) { note.textContent = "No case file chosen."; return; }
    try {
      const text = await file.text();
      const c = JSON.parse(text);
      if (c.schema_version !== "fetal_case_file_v1") throw new Error("not a case file");
      state.caseFile = text;
      const n = c.examination.findings.filter((f) => f.status === "present").length;
      note.textContent = `Case ${c.case_id}: ${n} present finding${n === 1 ? "" : "s"}, locked ${new Date(c.locked_at).toLocaleString()}, confirmed by ${c.confirmation.confirmed_by}.`;
      $("typed").hidden = true;
    } catch (_) {
      note.textContent = `${file.name} is not a case file. Download it from the scan report page.`;
      note.classList.add("is-bad");
    }
  }
  function showPicked() {
    $("hpo-picked").replaceChildren(...[...state.findings].map(([id, label]) => {
      const b = el("button", `${label} ×`, "chip-btn");
      b.type = "button";
      b.setAttribute("aria-label", `Remove ${label}`);
      b.addEventListener("click", () => { state.findings.delete(id); showPicked(); });
      return b;
    }));
  }
  let searchTimer = null, searchNo = 0;
  function search() {
    clearTimeout(searchTimer);
    const q = $("hpo-q").value.trim();
    const mine = ++searchNo;
    if (q.length < 2) { $("hpo-hits").replaceChildren(); return; }
    searchTimer = setTimeout(async () => {
      const hits = await call(`/api/hpo/search?k=6&q=${encodeURIComponent(q)}`).catch(() => []);
      if (mine !== searchNo) return;
      if (!hits.length) { $("hpo-hits").replaceChildren(el("p", "No matching finding.", "field__meta")); return; }
      $("hpo-hits").replaceChildren(...hits.map((hit) => {
        const b = el("button", `+ ${hit.label}`, "hit");
        b.type = "button";
        b.addEventListener("click", () => {
          state.findings.set(hit.hpo_id, hit.label);
          $("hpo-q").value = "";
          $("hpo-hits").replaceChildren();
          showPicked();
          $("hpo-q").focus();
        });
        return b;
      }));
    }, 200);
  }

  /* ---------- step 3: run ---------- */
  function problem() {
    if (!state.files.fetus) return "Step 1: choose the fetus VCF.";
    const typed = !state.caseFile;
    if (typed && !$("scan-report").value.trim() && !state.findings.size) return "Step 2: add the case file, or enter the findings.";
    if (typed && !$("ga").checkValidity()) return "Step 2: weeks of pregnancy must be between 4 and 44.";
    if (!$("same-fetus").checked) return "Step 3: confirm that the VCF and the scan are from the same fetus.";
    return "";
  }
  async function run(event) {
    event.preventDefault();
    if (state.busy) return;
    fail(problem());
    if (!$("vcf-error").hidden) return;
    setBusy(true);
    try {
      for (const role of ROLES) await upload(role);
      refreshSamples();
      for (const role of ROLES) {
        if (state.files[role] && !member(role)) throw new Error(`Step 1: choose which sample is the ${role}.`);
      }
      const yesNo = (id) => ($(id).value ? $(id).value === "yes" : null);
      await call(`${API}/jobs/${state.job}/run`, {
        method: "POST", headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          fetus: member("fetus"), mother: member("mother"), father: member("father"),
          fetal_sex: $("sex").value || null,
          ...(state.caseFile ? { case_file: state.caseFile } : {
            report: $("scan-report").value, present: [...state.findings.keys()], exam_type: $("exam-type").value,
            ga_weeks: $("ga").value ? Number($("ga").value) : null, findings_before_result: yesNo("before") }),
          same_fetus_confirmed: true, relationships_confirmed: $("relations").checked,
        }),
      });
      sessionStorage.setItem(SAVED, state.job);
      follow();
    } catch (error) {
      if (error.status === 404) { state.job = null; state.sent = {}; }
      fail(error.message);
    } finally {
      setBusy(false);
    }
  }
  function view(name) {
    $("vcf-form").hidden = name !== "form";
    $("vcf-progress").hidden = name !== "progress";
    $("vcf-result").hidden = name !== "result";
  }
  async function follow() {
    view("progress");
    const job = state.job;
    const started = Date.now();
    let misses = 0;
    for (;;) {
      let status;
      try {
        status = await call(`${API}/jobs/${job}`);
        misses = 0;
      } catch (error) {
        if (error.status === 404 || ++misses > 10) status = { state: "failed", error: error.message };
        else status = { state: "running" };
      }
      if (status.state === "done") { show(job, status.result); return; }
      if (status.state !== "queued" && status.state !== "running") {
        await dropJob();
        view("form");
        fail(status.error || "The analysis did not start. Please run it again.");
        return;
      }
      const minutes = Math.floor((Date.now() - started) / 60000);
      $("vcf-progress-text").textContent = (status.state === "queued" ? "Waiting for another analysis to finish." : "Reading and annotating variants. This can take several minutes.")
        + (minutes ? ` ${minutes} min so far.` : "") + " You can leave this tab open.";
      await new Promise((r) => setTimeout(r, 3000));
    }
  }

  /* ---------- result ---------- */
  function variantText(variant, gene) {
    const effect = variant.effects[gene] || {};
    const freq = variant.filter_frequency === null ? "frequency unavailable" : `frequency ${variant.filter_frequency}`;
    const clinvar = variant.clinvar ? `ClinVar ${words(variant.clinvar.significance)} (${variant.clinvar.stars} stars)` : "";
    return [variant.allele, variant.fetus.genotype, effect.hgvsc, effect.hgvsp, words((effect.consequences || []).join(", ")),
      freq, clinvar, ...variant.flags].filter(Boolean).join("; ");
  }
  const matched = (g) => (g.phenotype.matched_findings || []).map((m) => m.label).join(", ");
  function geneCard(g) {
    const li = el("li", null, "gene-card");
    const before = el("p", null, "gene-card__before");
    before.append(el("b", g.before_testing.text));
    li.append(el("h3", g.gene), before,
      el("p", matched(g) ? `Fits: ${matched(g)}` : "No direct match with the scan findings."),
      el("p", `Variant: ${g.variant_evidence.text}`),
      ...(g.pp4 ? [el("p", `PP4 check: ${g.pp4.text}`)] : []),
      list(g.models.map((m) => `${words(m.model)} (${m.support}): ${m.detail}`)),
      fold(`Variants (${g.variants.length})`, list(g.variants.map((v) => variantText(v, g.gene)))));
    return li;
  }
  function link(text, href, className) {
    const a = el("a", text, className);
    a.href = href;
    return a;
  }
  function show(job, r) {
    const listed = r.outcome.decision === "shortlist";
    const base = `${API}/jobs/${job}`;
    const actions = el("div", null, "vcf__actions");
    const remove = el("button", "Delete result and start again", "btn btn--quiet btn--sm");
    remove.type = "button";
    remove.addEventListener("click", async () => { await dropJob(); location.reload(); });
    actions.append(link("Download PDF", `${base}/report.pdf`, "btn btn--primary"), link("All variants (TSV)", `${base}/alleles.tsv`, "btn btn--quiet btn--sm"), remove);

    const genes = el("ol", null, "gene-cards");
    r.ranked_genes.filter((g) => r.outcome.genes.includes(g.gene)).forEach((g) => genes.append(geneCard(g)));
    const counts = { ...r.filtering.input_counts, ...r.filtering.stage_counts, candidate_genes: r.filtering.candidate_genes };
    const cautions = [...r.cautions, r.pp4];
    const p = r.provenance;
    const out = $("vcf-result");
    const b = r.before_testing;
    out.replaceChildren(
      el("h2", listed ? `${r.outcome.genes.length} gene${r.outcome.genes.length === 1 ? "" : "s"} to review` : "No shortlist: a scientist should review this case", "h2"),
      ...(listed ? [genes] : [el("p", "This is not a negative result. Reasons:"), list(r.outcome.deferral_reasons)]),
      el("p", b.available ? `Compared with the list of ${b.n_genes} genes locked on ${new Date(b.locked_at).toLocaleString()}, before testing.` : b.reason, "muted"),
      el("p", r.outcome.filter_loss_note, "muted"),
      actions,
      el("h3", "Read before using this"), list(cautions),
      fold(`Findings used (${r.phenotype.findings.length})`, table(["Finding", "HPO", "Status"], r.phenotype.findings.map((f) => [f.label, f.hpo_id, f.status]))),
      fold(`All ranked genes (${r.ranked_genes.length})`, table(["Gene", "Before testing", "Fits", "Score: findings + variant", "Variants"],
        r.ranked_genes.map((g) => [`${g.rank}. ${g.gene}`, g.before_testing.text, matched(g) || "none",
          `${g.ranking_score.toFixed(2)}: ${g.phenotype_score.toFixed(2)} ${g.variant_evidence.added_to_score < 0 ? "-" : "+"} ${Math.abs(g.variant_evidence.added_to_score).toFixed(2)}`, list(g.variants.map((v) => variantText(v, g.gene)))]))),
      fold("How variants were filtered", table(["Step", "Count"], Object.entries(counts).map(([k, v]) => [words(k), v]))),
      fold("Case and software versions", list([
        `Case ${r.case.case_id}, ${words(r.case.family_structure)}, ${r.case.genome_build}`,
        `Fetal sex: ${r.case.fetal_sex || "not supplied"}`, `Weeks: ${r.phenotype.ga_weeks ?? "not stated"}`,
        `Family relationships: ${r.case.relationships_verified ? "confirmed by the uploader" : "not verified"}`,
        `Software ${p.software_version}, filter settings ${p.filter_config.version}`,
        `VEP ${p.annotation.vep_version}, cache ${p.annotation.vep_cache}`, p.annotation.clinvar_use, `HPO ${p.ranking.hpo_version}`])),
    );
    view("result");
    out.focus();
  }

  /* ---------- start ---------- */
  document.addEventListener("DOMContentLoaded", async () => {
    call("/api/config").then((c) => {
      $("attribution").textContent = c.attribution;
      $("build").textContent = `v${c.version}`;
    }).catch(() => {});
    try {
      state.info = await call(API);
    } catch (error) {
      $("vcf-off").textContent = `The server cannot be reached. ${error.message}`;
      return;
    }
    const info = state.info;
    $("vcf-off").hidden = info.available;
    $("vcf-off").textContent = info.message;
    if (!info.available) return;
    $("vcf-limits").textContent = `This server accepts ${info.genome_build} files up to ${info.max_mb} MB each.`;
    $("vcf-privacy").textContent = `Your files are deleted from this server when the run ends. The result is deleted after ${info.result_kept_hours} hours, or when you delete it.`;
    $("code-box").hidden = !info.access_code_required;
    ROLES.forEach((role) => {
      $(`file-${role}`).addEventListener("change", (e) => chosen(role, e.target.files[0]));
      $(`sample-${role}`).addEventListener("change", refreshSamples);
    });
    $("case-file").addEventListener("change", (e) => caseFileChosen(e.target.files[0]));
    $("hpo-q").addEventListener("input", search);
    $("hpo-q").addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); $("hpo-hits").querySelector("button")?.click(); } });
    $("vcf-form").addEventListener("submit", run);
    state.job = sessionStorage.getItem(SAVED);
    if (state.job) follow(); else view("form");
  });
})();
