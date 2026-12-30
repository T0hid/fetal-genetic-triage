/* Switches between the scan report and the gene check on the home page, and runs the gene check. */
(() => {
  const $ = (id) => document.getElementById(id);
  const esc = (s) =>
    String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

  const tab1 = $("stage1-tab");
  const tab2 = $("stage2-tab");
  const TITLES = {
    1: ["Scan report to draft genetic referral", "Add a fetal scan report. See whether sequencing is worth considering, which test, and a PDF for the lab."],
    2: ["Which genes fit the scan?", "Add the scan report and any genes with a variant of uncertain significance. See how well each gene fits, then check research PP4 evidence."],
  };

  function setStage(stage) {
    [tab1, tab2].forEach((tab, i) => {
      if (i + 1 === stage) tab.setAttribute("aria-current", "page");
      else tab.removeAttribute("aria-current");
    });
    $("main").hidden = stage === 2;
    $("stage2-main").hidden = stage === 1;
    [$("intro-title").textContent, $("intro-lead").textContent] = TITLES[stage];
    $("crumb").textContent = stage === 2 ? "Gene check" : "Scan report";
    history.replaceState(null, "", stage === 2 ? "#stage2" : "#stage1");
    if (stage === 2 && !$("v2-report").value.trim()) $("v2-report").value = $("report").value.trim();
  }
  // The menu stays on screen, so a tab can be tapped from far down: open the other tool at its top.
  const openStage = (stage) => { setStage(stage); window.scrollTo({ top: 0, behavior: "instant" }); };
  tab1.addEventListener("click", () => openStage(1));
  tab2.addEventListener("click", () => openStage(2));
  if (window.location.hash === "#stage2" || new URLSearchParams(window.location.search).get("stage") === "2") setStage(2);

  const form = $("v2-form");

  const errEl = $("v2-form-error");
  const emptyEl = $("v2-empty");
  const outEl = $("v2-out");
  const pp4El = $("v2-pp4-detail");
  const fileIn = $("v2-file");
  const dropBox = $("v2-drop");
  const dropMeta = $("v2-drop-meta");
  const runBtn = $("v2-run");

  let lastRankRes = null;
  let lastPresent = [];
  let lastAbsent = [];
  let lastGa = null;

  function showErr(msg) {
    if (!errEl) return;
    errEl.textContent = msg || "";
    errEl.hidden = !msg;
  }

  function splitCsv(v) {
    return (v || "")
      .split(/[,\s;]+/)
      .map((x) => x.trim())
      .filter(Boolean);
  }

  function badgeForTier(tier) {
    if (!tier) return "badge";
    if (tier === "PP4_Moderate_Plus") return "badge badge--ok";
    if (tier === "PP4_Supporting") return "badge badge--info";
    if (tier.includes("Caution") || tier.includes("NotEligible")) return "badge badge--warn";
    return "badge";
  }

  function badgeForReviewKind(kind) {
    if (kind === "Same code and status") return "badge badge--ok";
    if (kind === "Status differs" || kind === "Mixed statements") return "badge badge--danger";
    if (kind === "Scan only" || kind === "Referral only") return "badge badge--warn";
    return "badge";
  }

  // Sync Hybrid AI availability with server /api/config
  fetch("/api/config")
    .then((r) => (r.ok ? r.json() : null))
    .then((cfg) => {
      const box = $("v2-ai-box");
      if (!cfg || !box) return;
      if (cfg.llm && cfg.llm.enabled) {
        box.hidden = false;
        const shortEl = $("v2-ai-short");
        if (shortEl && cfg.llm.remote) {
          shortEl.textContent = `Sends the text to ${cfg.llm.host || "an outside company"}. Remove names first.`;
        } else if (shortEl) {
          shortEl.textContent = "Runs on this server.";
        }
      }
    })
    .catch(() => {});

  // File upload & drag-drop via /api/extract-text
  async function handleFile(f) {
    if (!f) return;
    if (dropMeta) dropMeta.textContent = `Reading ${f.name}`;
    if (dropBox) dropBox.classList.add("is-busy");
    showErr("");
    try {
      const buf = await f.arrayBuffer();
      const resp = await fetch(`/api/extract-text?filename=${encodeURIComponent(f.name)}`, {
        method: "POST",
        body: buf,
      });
      if (!resp.ok) {
        const d = await resp.json().catch(() => ({}));
        throw new Error(d.detail || `Upload failed (${resp.status})`);
      }
      const data = await resp.json();
      $("v2-report").value = data.text || "";
      $("v2-hpo-present").value = "";
      $("v2-hpo-absent").value = "";
      if (dropMeta) dropMeta.textContent = `${f.name} loaded. Check the text below.`;
      if (dropBox) dropBox.classList.add("is-loaded");
    } catch (e) {
      showErr(e.message);
      if (dropMeta) dropMeta.textContent = "PDF, Word or text file";
    } finally {
      if (dropBox) dropBox.classList.remove("is-busy");
    }
  }

  if (fileIn) {
    fileIn.addEventListener("change", () => handleFile(fileIn.files?.[0]));
  }
  if (dropBox) {
    dropBox.addEventListener("dragover", (e) => {
      e.preventDefault();
      dropBox.classList.add("is-drag");
    });
    dropBox.addEventListener("dragleave", () => dropBox.classList.remove("is-drag"));
    dropBox.addEventListener("drop", (e) => {
      e.preventDefault();
      dropBox.classList.remove("is-drag");
      const f = e.dataTransfer?.files?.[0];
      if (f) handleFile(f);
    });
  }

  const clearBtn = $("v2-clear");
  if (clearBtn) {
    clearBtn.addEventListener("click", () => {
      form.reset();
      outEl.hidden = true;
      pp4El.hidden = true;
      emptyEl.hidden = false;
      showErr("");
      if (dropMeta) dropMeta.textContent = "PDF, Word or text file";
      if (dropBox) dropBox.classList.remove("is-loaded");
    });
  }

  async function assessGene(gene) {
    showErr("");
    pp4El.hidden = false;
    pp4El.innerHTML = `<div class="v2-body"><p class="muted">Checking ${esc(gene)}</p></div>`;
    pp4El.scrollIntoView({ behavior: "smooth", block: "start" });
    const acmgRaw = $("v2-acmg-codes")?.value?.trim() || "";
    const pp1Raw = $("v2-pp1-pts")?.value?.trim() || "";
    const otherRaw = $("v2-other-pts")?.value?.trim() || "";
    const moiRaw = $("v2-moi")?.value?.trim() || "";
    const payload = {
      gene,
      present: lastPresent,
      absent: lastAbsent,
      ga_weeks: lastGa,
      acmg_codes: acmgRaw || null,
      pp1_points: pp1Raw === "" ? null : parseInt(pp1Raw, 10),
      other_non_pp1_pp4_points: otherRaw === "" ? null : parseInt(otherRaw, 10),
      inheritance: moiRaw || null,
      pp4_feature_scope: "human_clinical_only",
      enforce_clingen_validity: true,
    };
    try {
      const resp = await fetch("/api/v1/pp4", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload),
      });
      const data = await resp.json();
      if (!resp.ok) throw new Error(data.detail || `PP4 request failed (${resp.status})`);
      renderPP4(data, payload);
    } catch (e) {
      showErr(e.message);
      pp4El.hidden = true;
    }
  }

  const TIERS = { PP4_Moderate_Plus: "Moderate plus", PP4_Supporting: "Supporting", PP4_NotMet: "Not met" };
  const items = (rows) => `<ul class="v2-list">${rows.map((x) => `<li>${x}</li>`).join("")}</ul>`;
  const fold = (title, html) => (html ? `<details class="sub"><summary>${esc(title)}</summary><div class="sub__body">${html}</div></details>` : "");

  function renderPP4(d, reqPayload) {
    const p = d.pp4 || {};
    const tier = p.pp4_tier || "PP4_NotMet";
    const la = d.locus_accounting || {};
    const matched = d.matched_findings || [];
    const studies = (d.fetal_cohort_studies || []).map((s) => `${s.study} (${s.n_cases})`).join(", ");
    const warning = p.guardrail_note || (d.pp4_safety_cautions || []).join(" ");
    const alleles = la.status && la.status !== "not_requested" ? la.alleles || [] : [];
    const cp = d.compared_with_panel;

    const body = `
      ${warning ? `<p class="alert alert--warn">${esc(warning)}</p>` : ""}
      <p class="v2-meta">${esc(d.clingen_pp4_eligible ? "The gene has an established link to disease." : "The gene does not have an established link to disease, so PP4 is not given.")}
        ${d.fetal_cohort_cases ? `Published fetal cases in our data: ${esc(d.fetal_cohort_cases)}${studies ? `, from ${esc(studies)}` : ""}.` : "No published fetal cases in our data."}</p>
      ${cp ? `<p class="v2-meta">By fit to the scan findings, this gene is number ${esc(cp.place)} when compared with the ${esc(cp.n_panel_genes)} genes on the fetal panel.</p>` : ""}
      <div><h3 class="v2-h">Scan findings compared</h3>
        ${matched.length ? items(matched.map((m) => `${esc(m.label || m.hpo_id)} (${esc(m.status || "present")})`)) : `<p class="muted">None matched.</p>`}</div>
      ${alleles.length ? `<div><h3 class="v2-h">Research point count</h3>
        ${items(alleles.map((a) => `Allele ${esc(a.allele_index)}: other ${esc(a.other_non_pp1_pp4_points)}, PP1 ${esc(a.pp1_points)}, PP4 ${esc(a.pp4_points_applied_after_cap)}${a.locus_cap_applied ? " (capped)" : ""}. Total <strong>${esc(a.research_points_with_capped_pp4)}</strong>`))}</div>` : ""}
      <p class="muted">This check does not change the class of any variant.</p>
      <div class="v2-actions"><button type="button" class="btn btn--primary" id="v2-dl-pdf">Download PDF</button></div>
      <div>
        ${fold("What else to look for on a scan", (d.targeted_scan_cues || []).length ? items(d.targeted_scan_cues.slice(0, 5).map((c) => `<strong>${esc(c.structure)}</strong>: ${esc(c.label)}. ${esc(c.reason)}`)) : "")}
        ${fold("Expected features not reported", (d.unseen_expected_features || []).length ? items(d.unseen_expected_features.slice(0, 6).map((u) => `<strong>${esc(u.label || u.hpo_id)}</strong>. ${esc(u.guidance || "")}`)) : "")}
        ${fold("How this was scored", `
          <p class="v2-meta">${esc(p.status_reason || "")}</p>
          <p class="v2-meta">${esc(d.clingen_pp4_eligibility_note || "")}</p>
          ${la.reason && alleles.length ? `<p class="v2-meta">${esc(la.reason)}</p>` : ""}
          <table class="v2-tbl"><thead><tr><th>Part</th><th>Score</th></tr></thead><tbody>
            <tr><td>Score of this gene</td><td class="mono">${Number(d.v2_pure_phenotype_score ?? 0).toFixed(3)}</td></tr>
            ${cp ? `<tr><td>Fit compared with the panel</td><td class="mono">${Number(cp.relative_fit).toFixed(3)}</td></tr>` : ""}
            ${Object.entries(d.layer_scores || {}).map(([k, v]) => `<tr><td>${esc(k)}</td><td class="mono">${Number(v).toFixed(3)}</td></tr>`).join("")}
          </tbody></table>`)}
      </div>
    `;

    pp4El.innerHTML = `
      <header class="sheet__head">
        <h2 class="h2">PP4 check: ${esc(d.gene)}</h2>
        <span class="${badgeForTier(tier)}">${esc(TIERS[tier] || tier.replace(/^PP4_/, "").replace(/_/g, " "))}, ${esc(p.pp4_points ?? 0)} ${p.pp4_points === 1 ? "point" : "points"}</span>
      </header>
      <div class="v2-body">${body}</div>
    `;

    const pdfBtn = $("v2-dl-pdf");
    if (pdfBtn) {
      pdfBtn.addEventListener("click", async () => {
        const pdfBody = { ...reqPayload, case_id: $("v2-caseid").value.trim() || "case-1" };
        const r = await fetch("/api/v1/pp4/pdf", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(pdfBody),
        });
        if (!r.ok) return showErr("The PDF could not be made.");
        const blob = await r.blob();
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = `pp4-check-${d.gene}-${pdfBody.case_id}.pdf`;
        a.click();
        URL.revokeObjectURL(url);
      });
    }
  }

  const TOP = 10;

  function renderRanking(res) {
    lastRankRes = res;
    emptyEl.hidden = true;
    outEl.hidden = false;
    pp4El.hidden = true;

    const cands = res.candidates || [];
    const found = res.extracted_findings || [];
    const cautions = res.pp4_safety_cautions || [];
    const review = res.referral_review;
    const look = res.next_look_v2;
    const row = (c) => `
      <tr>
        <td class="mono">${esc(c.rank)}</td>
        <td><strong>${esc(c.gene)}</strong><br><span class="muted">${esc(c.best_catalog_disease || "")}</span></td>
        <td class="mono">${Number(c.v2_ranking_score).toFixed(2)}</td>
        <td><button type="button" class="btn btn--quiet btn--sm v2-pp4-btn" data-gene="${esc(c.gene)}">Check PP4</button></td>
      </tr>`;
    const table = (rows) => `<div class="v2-tbl-wrap"><table class="v2-tbl">
      <thead><tr><th>Rank</th><th>Gene and best matching condition</th><th>Fit score</th><th></th></tr></thead><tbody>${rows.map(row).join("")}</tbody></table></div>`;

    let reviewHtml = "";
    if (review && Array.isArray(review.rows) && review.rows.length) {
      const flagged = review.rows.filter((r) => r.kind !== "Same code and status" && r.kind !== "Negative finding").length;
      reviewHtml = `<div><h3 class="v2-h">Scan compared with referral</h3>
        <p class="v2-meta">${flagged ? `${flagged} finding${flagged === 1 ? " differs" : "s differ"}. Check before sending.` : "No differences found."}</p>
        <div class="v2-tbl-wrap"><table class="v2-tbl"><thead><tr><th>Finding</th><th>Result</th><th>Scan</th><th>Referral</th></tr></thead><tbody>
        ${review.rows.map((r) => `<tr><td>${esc(r.label)}</td><td><span class="${badgeForReviewKind(r.kind)}">${esc(r.kind)}</span></td><td>${esc(r.scan ? r.scan.status : "not found")}</td><td>${esc(r.referral ? r.referral.status : "not found")}</td></tr>`).join("")}
        </tbody></table></div><p class="muted">${esc((review.notes || []).join(" "))}</p></div>`;
    }

    outEl.innerHTML = `
      <header class="sheet__head"><h2 class="h2">Genes that fit the scan</h2></header>
      <div class="v2-body">
        ${cautions.length ? `<p class="alert alert--warn">${esc(cautions.join(" "))}</p>` : ""}
        ${found.length ? `<div><h3 class="v2-h">Findings read from the report</h3>
          <div class="v2-actions">${found.map((f) => `<span class="badge ${f.status === "present" ? "badge--info" : ""}">${esc(f.label)}${f.status === "present" ? "" : ` (${esc(f.status)})`}</span>`).join(" ")}</div>
          <p class="muted">Check that nothing is missing or wrong. ${esc((res.warnings || []).join(" "))}</p></div>` : ""}
        ${reviewHtml}
        ${cands.length ? table(cands.slice(0, TOP)) : `<p class="muted">No gene matched.</p>`}
        <p class="muted">Compared ${esc(res.n_candidates_evaluated)} genes. A high rank is not a diagnosis.</p>
        <div class="v2-lookup">
          <label for="v2-lookup-gene">Check another gene</label>
          <input id="v2-lookup-gene" type="text" maxlength="30">
          <button type="button" class="btn btn--quiet btn--sm" id="v2-lookup-go">Check PP4</button>
        </div>
        <div>
          ${fold(`More genes (${cands.length - TOP})`, cands.length > TOP ? table(cands.slice(TOP)) : "")}
          ${fold("What to look for next on the scan", look && (look.items || []).length ? `${items(look.items.map((x) => `<strong>${esc(x.structure)}</strong>: ${esc(x.label)}`))}<p class="muted">${esc(look.note || "")}</p>` : "")}
          ${fold("Files for lab software", `<button type="button" class="btn btn--quiet btn--sm" id="v2-dl-pkt">Phenopacket v2 (JSON)</button>`)}
        </div>
      </div>
    `;

    outEl.querySelectorAll(".v2-pp4-btn").forEach((btn) => {
      btn.addEventListener("click", () => assessGene(btn.dataset.gene));
    });

    const lookupIn = $("v2-lookup-gene");
    const lookupBtn = $("v2-lookup-go");
    if (lookupBtn && lookupIn) {
      const runLookup = () => {
        const g = lookupIn.value.trim().toUpperCase();
        if (g) assessGene(g);
      };
      lookupBtn.addEventListener("click", runLookup);
      lookupIn.addEventListener("keydown", (e) => {
        if (e.key === "Enter") {
          e.preventDefault();
          runLookup();
        }
      });
    }

    const dlPkt = $("v2-dl-pkt");
    if (dlPkt) {
      dlPkt.addEventListener("click", () => {
        if (!lastRankRes?.phenopacket) return;
        const blob = new Blob([JSON.stringify(lastRankRes.phenopacket, null, 2)], { type: "application/json" });
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = `${$("v2-caseid").value.trim() || "case-1"}-phenopacket.json`;
        a.click();
        URL.revokeObjectURL(url);
      });
    }
  }

  form.addEventListener("submit", async (ev) => {
    ev.preventDefault();
    showErr("");
    const hpoPresent = splitCsv($("v2-hpo-present").value);
    const hpoAbsent = splitCsv($("v2-hpo-absent").value);
    const report = $("v2-report").value.trim();
    const referral = $("v2-referral") ? $("v2-referral").value.trim() : "";
    const genes = splitCsv($("v2-genes").value);
    const gaRaw = $("v2-ga").value.trim();
    const ga = gaRaw === "" ? null : parseFloat(gaRaw);
    const allowRemote = Boolean($("v2-ai") && $("v2-ai").checked);

    if (!hpoPresent.length && !report) {
      showErr("Add a report first.");
      return;
    }

    const topK = parseInt($("v2-topk")?.value || "50", 10) || 50;
    const payload = {
      report: hpoPresent.length ? "" : report,
      referral_text: hpoPresent.length ? "" : referral,
      allow_remote: allowRemote,
      present: hpoPresent,
      absent: hpoAbsent,
      candidate_genes: genes,
      ga_weeks: ga,
      use_fetal_prior: $("v2-use-priors").checked,
      top_k: topK,
      case_id: $("v2-caseid").value.trim() || "case-1",
    };

    if (runBtn) {
      runBtn.disabled = true;
      runBtn.classList.add("is-busy");
    }
    try {
      const resp = await fetch("/api/v1/fetal-rank-v2", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload),
      });
      const data = await resp.json();
      if (!resp.ok) throw new Error(data.detail || `Request failed (${resp.status})`);

      if (hpoPresent.length) {
        lastPresent = hpoPresent;
        lastAbsent = hpoAbsent;
      } else {
        const ext = data.extracted_findings || [];
        lastPresent = ext.filter((f) => f.status === "present").map((f) => f.hpo_id);
        lastAbsent = ext.filter((f) => f.status === "absent").map((f) => f.hpo_id);
      }
      lastGa = data.scan_context?.ga_weeks ?? ga;
      renderRanking(data);
    } catch (e) {
      showErr(e.message);
    } finally {
      if (runBtn) {
        runBtn.disabled = false;
        runBtn.classList.remove("is-busy");
      }
    }
  });
})();
