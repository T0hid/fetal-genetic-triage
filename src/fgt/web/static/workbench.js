/* Unified 2-Stage Workflow Tabs & FetalPP4 v2 Post-Sequencing Workbench (strict CSP, zero inline scripts). */
(() => {
  const $ = (id) => document.getElementById(id);
  const esc = (s) =>
    String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

  // ---------------- 2-Stage Tab Switcher (present on index.html) ----------------
  const tab1 = $("stage1-tab");
  const tab2 = $("stage2-tab");
  const main1 = $("main");
  const main2 = $("stage2-main");
  const introTitle = $("intro-title");

  function setStage(stage) {
    if (!tab1 || !tab2 || !main1 || !main2) return;
    const isTwo = stage === 2;
    tab1.setAttribute("aria-selected", String(!isTwo));
    tab2.setAttribute("aria-selected", String(isTwo));
    main1.hidden = isTwo;
    main2.hidden = !isTwo;
    if (introTitle) {
      introTitle.innerHTML = isTwo
        ? "From a fetal imaging report to <em>research-only</em> VUS ranking &amp; PP4."
        : "From a fetal imaging report to a <em>draft</em> genetic referral.";
    }
    try {
      const targetHash = isTwo ? "#stage2" : "#stage1";
      if (window.location.hash !== targetHash) {
        history.replaceState(null, "", targetHash);
      }
    } catch (_) {}
  }

  if (tab1 && tab2) {
    tab1.addEventListener("click", () => setStage(1));
    tab2.addEventListener("click", () => setStage(2));
    const params = new URLSearchParams(window.location.search);
    if (window.location.hash === "#stage2" || params.get("stage") === "2") {
      setStage(2);
    }
  }

  // Carry report text & case ID from Stage 1 directly into Stage 2
  const carryBtn = $("carry-to-stage2");
  if (carryBtn) {
    carryBtn.addEventListener("click", () => {
      const s1Report = $("report")?.value?.trim() || "";
      const s1Case = $("caseid")?.value?.trim() || "";
      if (s1Report && $("v2-report")) {
        $("v2-report").value = s1Report;
        if ($("v2-hpo-present")) $("v2-hpo-present").value = "";
        if ($("v2-hpo-absent")) $("v2-hpo-absent").value = "";
      }
      if (s1Case && $("v2-caseid")) {
        $("v2-caseid").value = s1Case;
      }
      setStage(2);
      $("v2-report")?.focus();
    });
  }

  // ---------------- Stage 2 FetalPP4 v2 Workbench ----------------
  const form = $("v2-form");
  if (!form) return;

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
    if (tier === "PP4_Strong" || tier === "PP4_Moderate") return "badge badge--ok";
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
          shortEl.textContent = `Uses ${cfg.llm.provider || "configured LLM"} + rules. Remove patient identifiers first.`;
        } else if (shortEl) {
          shortEl.textContent = "Runs locally on this server (Hybrid Rules + local LLM).";
        }
      }
    })
    .catch(() => {});

  // File upload & drag-drop via /api/extract-text
  async function handleFile(f) {
    if (!f) return;
    if (dropMeta) dropMeta.textContent = `Reading ${f.name} in memory...`;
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
      if (dropMeta) dropMeta.textContent = `Loaded ${f.name} (${data.chars} chars) in memory.`;
      if (dropBox) dropBox.classList.add("is-loaded");
    } catch (e) {
      showErr(e.message);
      if (dropMeta) dropMeta.textContent = "PDF, Word (.docx) or text. Extracted in memory on this server only.";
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

  // Demo 1: Classic FGFR3 skeletal dysplasia VUS (PP4 upgrade)
  const demoFgfr3 = $("v2-demo-fgfr3");
  if (demoFgfr3) {
    demoFgfr3.addEventListener("click", () => {
      $("v2-report").value =
        "Detailed fetal anatomy scan at 20+2 weeks. Severe micromelia, macrocephaly, and platyspondyly. No hydrops.";
      if ($("v2-referral")) {
        $("v2-referral").value = "20 weeks gestation. Short limbs and macrocephaly.";
        const rb = $("v2-referral-box");
        if (rb) rb.open = true;
      }
      $("v2-hpo-present").value = "";
      $("v2-hpo-absent").value = "";
      $("v2-genes").value = "FGFR3, COL2A1, L1CAM, PKHD1, KMT2D, TSC2";
      $("v2-ga").value = "20";
      if ($("v2-acmg-codes")) $("v2-acmg-codes").value = "PM2_Supporting, PP3_Moderate";
      if ($("v2-moi")) $("v2-moi").value = "AD";
      $("v2-caseid").value = "demo-fgfr3-20w";
      showErr("");
    });
  }

  // Demo 2: Soft-marker / nonspecific negative-sample safety demonstration
  const demoNeg = $("v2-demo-negative");
  if (demoNeg) {
    demoNeg.addEventListener("click", () => {
      $("v2-report").value =
        "Anatomy scan at 21+0 weeks. Isolated echogenic intracardiac focus and mild intrauterine growth restriction. No structural brain or skeletal anomalies.";
      if ($("v2-referral")) {
        $("v2-referral").value = "21 weeks. Intrauterine growth restriction.";
        const rb = $("v2-referral-box");
        if (rb) rb.open = true;
      }
      $("v2-hpo-present").value = "";
      $("v2-hpo-absent").value = "";
      $("v2-genes").value = "FGFR3, PTPN11, COL1A1, KMT2D";
      $("v2-ga").value = "21";
      if ($("v2-acmg-codes")) $("v2-acmg-codes").value = "";
      if ($("v2-moi")) $("v2-moi").value = "";
      $("v2-caseid").value = "demo-softmarker-21w";
      showErr("");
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
      if (dropMeta) dropMeta.textContent = "Extracted in memory on this server only.";
      if (dropBox) dropBox.classList.remove("is-loaded");
    });
  }

  async function assessGene(gene) {
    showErr("");
    pp4El.hidden = false;
    pp4El.innerHTML = `<div class="v2-body"><p class="muted">Assessing research PP4 evidence for <strong>${esc(gene)}</strong>...</p></div>`;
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

  function renderPP4(d, reqPayload) {
    const p = d.pp4 || {};
    const rc = d.acmg_reclassification;
    const layers = d.layer_scores || {};
    const matched = d.matched_findings || [];
    const unseen = d.unseen_expected_features || [];
    const cues = d.targeted_scan_cues || [];
    const cautions = d.pp4_safety_cautions || [];
    const studies = d.fetal_cohort_studies || [];

    const tier = p.pp4_tier || "PP4_NotMet";
    const pts = p.pp4_points ?? 0;

    let body = `
      <div class="v2-kpi">
        <div class="v2-kpi__item">
          <span class="v2-kpi__lbl">Calibrated PP4</span>
          <span class="v2-kpi__val"><span class="${badgeForTier(tier)}">${esc(tier)} (+${esc(pts)} pts)</span></span>
          <span class="v2-kpi__sub">${p.cutoff_used != null ? `Cutoff ≥ ${Number(p.cutoff_used).toFixed(3)}` : "Capped at Strong (+4)"}</span>
        </div>
        <div class="v2-kpi__item">
          <span class="v2-kpi__lbl">Pure Phenotype Score</span>
          <span class="v2-kpi__val">${Number(d.v2_pure_phenotype_score ?? 0).toFixed(3)}</span>
          <span class="v2-kpi__sub">${d.omim_free ? "OMIM-free v2" : "Plug-in v2"}</span>
        </div>
        <div class="v2-kpi__item">
          <span class="v2-kpi__lbl">ClinGen / PanelApp</span>
          <span class="v2-kpi__val">${d.clingen_pp4_eligible ? "Established" : "Unestablished"}</span>
          <span class="v2-kpi__sub">${esc(d.clingen_pp4_eligibility_note || "")}</span>
        </div>
        <div class="v2-kpi__item">
          <span class="v2-kpi__lbl">Curated Fetal Cohort</span>
          <span class="v2-kpi__val">${esc(d.fetal_cohort_cases ?? 0)} cases</span>
          <span class="v2-kpi__sub">${studies.length ? esc(studies.slice(0, 3).join(", ")) : "No prior cohort cases"}</span>
        </div>
      </div>
    `;

    if (p.guardrail_note) {
      body += `<p class="alert alert--warn"><strong>Safety Guardrail Active:</strong> ${esc(p.guardrail_note)}</p>`;
    } else if (cautions.length) {
      body += `<p class="alert alert--warn"><strong>Negative-Sample Clinical Caution:</strong> ${esc(cautions.join(" "))}</p>`;
    }

    const la = d.locus_accounting || {};
    if (la && la.status && la.status !== "not_requested") {
      const alleleHtml = (la.alleles || [])
        .map(
          (al) =>
            `<li><strong>Allele ${esc(al.allele_index)}</strong> (${esc(al.inheritance)}, phase=${esc(al.phase)}): ` +
            `other=${esc(al.other_non_pp1_pp4_points)}, PP1=${esc(al.pp1_points)}, ` +
            `PP4 applied=+${esc(al.pp4_points_applied_after_cap)} ` +
            `(PP1+PP4 cap=${esc(al.locus_cap_limit)}, capped=${al.locus_cap_applied ? "yes" : "no"}) → ` +
            `research total=<strong>${esc(al.research_points_with_capped_pp4)}</strong> ` +
            `<span class="badge badge--warn">Clinical upgrade suppressed</span></li>`
        )
        .join("");
      body += `
        <div class="v2-card">
          <h3>Locus-Level PP1/PP4 Accounting (Research Preview — Clinical Upgrades Suppressed)</h3>
          <p class="v2-meta"><strong>Status:</strong> ${esc(la.status)} — ${esc(la.reason || "")}</p>
          ${alleleHtml ? `<ul class="v2-list">${alleleHtml}</ul>` : ""}
        </div>
      `;
    }

    const layerRows = Object.entries(layers)
      .map(([k, v]) => `<tr><td class="mono">${esc(k)}</td><td class="mono">${Number(v).toFixed(4)}</td></tr>`)
      .join("");
    body += `
      <div class="v2-card">
        <h3>Multi-Modal Pure Phenotype Layer Breakdown</h3>
        <div class="v2-tbl-wrap">
          <table class="v2-tbl">
            <thead><tr><th>Phenotype Layer</th><th>Score Contribution</th></tr></thead>
            <tbody>${layerRows}</tbody>
          </table>
        </div>
      </div>
    `;

    if (matched.length) {
      const mRows = matched
        .slice(0, 8)
        .map(
          (m) =>
            `<li><strong>${esc(m.label || m.hpo_id)}</strong> (<span class="mono">${esc(m.hpo_id)}</span>) — ${esc(m.source || "match")}</li>`
        )
        .join("");
      body += `<div class="v2-card"><h3>Matched Prenatal Findings</h3><ul class="v2-list">${mRows}</ul></div>`;
    }

    if (unseen.length) {
      const uRows = unseen
        .slice(0, 6)
        .map(
          (u) =>
            `<li><strong>${esc(u.label || u.hpo_id)}</strong> (${esc(u.status || "not yet visible")}; typical min GA ${esc(u.min_ga_weeks ?? "—")}w): ${esc(u.explanation || "")}</li>`
        )
        .join("");
      body += `
        <div class="v2-card">
          <h3>Gestational-Age Visibility Audit (Unseen Expected Features)</h3>
          <ul class="v2-list">${uRows}</ul>
        </div>
      `;
    }

    if (cues.length) {
      const cueRows = cues
        .slice(0, 5)
        .map(
          (c) =>
            `<li><strong>${esc(c.structure)}</strong> (${esc(c.label)}, min GA ${esc(c.ga_min || "any")}w): ${esc(c.reason)}</li>`
        )
        .join("");
      body += `<div class="v2-card"><h3>Gene-Specific Follow-Up Scan Cues</h3><ul class="v2-list">${cueRows}</ul></div>`;
    }

    body += `
      <div class="v2-actions">
        <button type="button" class="btn btn--primary" id="v2-dl-pdf">Download Research PP4 Evidence PDF</button>
      </div>
      <p class="muted">${esc(d.advisory_note)}</p>
    `;

    pp4El.innerHTML = `
      <header class="sheet__head">
        <h2 class="h2">Bayesian PP4 Evidence: ${esc(d.gene)}</h2>
        <span class="${badgeForTier(tier)}">${esc(tier)} (+${esc(pts)} pts)</span>
      </header>
      <div class="v2-body">${body}</div>
    `;

    const pdfBtn = $("v2-dl-pdf");
    if (pdfBtn) {
      pdfBtn.addEventListener("click", async () => {
        const pdfBody = { ...reqPayload, case_id: $("v2-caseid").value.trim() || "case-v2-1" };
        const r = await fetch("/api/v1/pp4/pdf", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(pdfBody),
        });
        if (!r.ok) return showErr("Could not generate Clinical PP4 PDF.");
        const blob = await r.blob();
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = `fetalpp4-v2-${d.gene}-${pdfBody.case_id}.pdf`;
        a.click();
        URL.revokeObjectURL(url);
      });
    }
  }

  function renderRanking(res) {
    lastRankRes = res;
    emptyEl.hidden = true;
    outEl.hidden = false;

    const sc = res.scan_context || {};
    const cands = res.candidates || [];
    const organsD = (sc.mapped_descartes_fetal_organs || []).join(", ") || "None mapped";
    const organsM = (sc.mapped_mgi_dev_organs || []).join(", ") || "None mapped";
    const cautions = res.pp4_safety_cautions || [];
    const extFindings = res.extracted_findings || [];
    const rev = res.referral_review || null;
    const nl = res.next_look_v2 || null;

    let body = "";

    // Part 4: Non-Genetic / Soft-Marker Safety Banner
    if (cautions.length) {
      body += `<p class="alert alert--warn"><strong>Negative-Sample / Soft-Marker PP4 Safety Flag:</strong> ${esc(cautions.join(" "))}</p>`;
    }

    // Part 1: Scan-vs-Referral Discrepancy Check (review.py)
    if (rev && Array.isArray(rev.rows) && rev.rows.length) {
      const flagged = rev.rows.filter((r) => r.kind !== "Same code and status" && r.kind !== "Negative finding");
      const revRows = rev.rows
        .map(
          (r) => `
          <tr>
            <td><strong>${esc(r.label)}</strong> <span class="mono muted">${esc(r.id)}</span></td>
            <td><span class="${badgeForReviewKind(r.kind)}">${esc(r.kind)}</span></td>
            <td>${r.scan ? esc(r.scan.status) : "—"}</td>
            <td>${r.referral ? esc(r.referral.status) : "—"}</td>
          </tr>`
        )
        .join("");
      const revAlert = flagged.length
        ? `<p class="alert alert--warn"><strong>${flagged.length} discrepancy(ies) between scan report and lab referral:</strong> check omitted or altered findings before finalising PP4.</p>`
        : `<p class="alert alert--info"><strong>Scan vs Referral check:</strong> all positive findings match between ultrasound report and lab referral.</p>`;
      body += `
        <div class="v2-card">
          <h3>Scan vs Lab Referral Audit</h3>
          ${revAlert}
          <div class="v2-tbl-wrap">
            <table class="v2-tbl">
              <thead><tr><th>Finding</th><th>Audit Status</th><th>Ultrasound</th><th>Lab Referral</th></tr></thead>
              <tbody>${revRows}</tbody>
            </table>
          </div>
          ${rev.notes && rev.notes.length ? `<p class="muted">${esc(rev.notes.join(" "))}</p>` : ""}
        </div>
      `;
    }

    // Extracted HPO findings summary (when report text was parsed)
    if (extFindings.length) {
      const fChips = extFindings
        .map(
          (f) =>
            `<span class="badge ${f.status === "present" ? "badge--info" : ""}">${esc(f.label)} (${esc(f.hpo_id)} · ${esc(f.status)})</span>`
        )
        .join(" ");
      body += `
        <div class="v2-card">
          <h3>Extracted Prenatal Phenotypes (${extFindings.length}) · <span class="mono">${esc(res.extractor || "rules")}</span></h3>
          <div class="v2-actions">${fChips}</div>
          ${res.warnings && res.warnings.length ? `<p class="muted">${esc(res.warnings.join(" "))}</p>` : ""}
        </div>
      `;
    }

    // Developmental biological context strip
    body += `
      <p class="v2-meta">
        <strong>Descartes fetal organs (72–129 pcd):</strong> ${esc(organsD)} &nbsp;·&nbsp;
        <strong>MGI developmental domains:</strong> ${esc(organsM)} &nbsp;·&nbsp;
        <strong>GA:</strong> ${esc(sc.ga_weeks ?? "not stated")}w
      </p>
    `;

    // Ranked candidate genes table
    const rows = cands
      .map(
        (c) => `
      <tr>
        <td class="mono">${esc(c.rank)}</td>
        <td><strong>${esc(c.gene)}</strong></td>
        <td class="mono">${Number(c.v2_ranking_score).toFixed(3)}</td>
        <td class="mono">${Number(c.v2_pure_phenotype_score).toFixed(3)}</td>
        <td class="mono">${esc(c.fetal_cohort_cases ?? 0)}</td>
        <td><span class="badge ${c.clingen_pp4_eligible ? "badge--ok" : "badge--warn"}">${c.clingen_pp4_eligible ? "Valid" : "Novel"}</span></td>
        <td><button type="button" class="btn btn--quiet btn--sm v2-pp4-btn" data-gene="${esc(c.gene)}">Assess PP4</button></td>
      </tr>
    `
      )
      .join("");

    body += `
      <div class="v2-lookup">
        <label for="v2-lookup-gene">Check PP4 for any gene</label>
        <input id="v2-lookup-gene" type="text" placeholder="e.g. MAP2K1" maxlength="30">
        <button type="button" class="btn btn--quiet btn--sm" id="v2-lookup-go">Assess PP4</button>
      </div>
      <div class="v2-tbl-wrap">
        <table class="v2-tbl">
          <thead><tr><th>#</th><th>Gene</th><th>v2 Rank</th><th>Pure Pheno</th><th>Fetal Cases</th><th>ClinGen</th><th>PP4</th></tr></thead>
          <tbody>${rows}</tbody>
        </table>
      </div>
    `;

    // Part 5: Upgraded NextLook v2 reverse-phenotyping scan cues driven by v2 top VUS genes
    if (nl && Array.isArray(nl.items) && nl.items.length) {
      const nlRows = nl.items
        .map((it) => {
          const drives = (it.if_seen || []).map((x) => x.name).join(", ");
          return `<li><strong>${esc(it.structure)}</strong> — look for <em>${esc(it.label)}</em> (<span class="mono">${esc(it.hpo_id)}</span>; p_seen ${Math.round(Number(it.p_seen || 0) * 100)}%${drives ? `; supports ${esc(drives)}` : ""})</li>`;
        })
        .join("");
      body += `
        <div class="v2-card">
          <h3>NextLook v2 · Gene-Driven Reverse-Phenotyping Scan Cues</h3>
          <ul class="v2-list">${nlRows}</ul>
          <p class="muted">${esc(nl.note || "")}</p>
        </div>
      `;
    }

    body += `
      <div class="v2-actions">
        <button type="button" class="btn btn--quiet btn--sm" id="v2-dl-pkt">Download GA4GH Phenopacket v2 JSON</button>
      </div>
    `;

    outEl.innerHTML = `
      <header class="sheet__head">
        <h2 class="h2">Ranked Candidate Genes (${cands.length} of ${esc(res.n_candidates_evaluated)})</h2>
        <span class="sheet__status">${res.omim_free ? "OMIM-free v2" : "Plug-in v2"}</span>
      </header>
      <div class="v2-body">${body}</div>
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
        a.download = `${$("v2-caseid").value.trim() || "case-v2-1"}-phenopacket.json`;
        a.click();
        URL.revokeObjectURL(url);
      });
    }

    if (cands.length > 0 && lastPresent.length > 0) {
      assessGene(cands[0].gene);
    } else {
      pp4El.hidden = true;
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
      showErr("Upload/paste a fetal imaging report or enter at least one present HPO ID.");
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
      case_id: $("v2-caseid").value.trim() || "case-v2-1",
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
