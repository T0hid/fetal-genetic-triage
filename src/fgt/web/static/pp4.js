/* FetalPP4 v2 Stage 2 Workbench client (CSP-clean, zero inline scripts). */
(() => {
  const $ = (id) => document.getElementById(id);
  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

  let lastRankRes = null;
  let lastPresent = [];
  let lastAbsent = [];
  let lastGa = null;

  const form = $("pp4-form");
  const errEl = $("form-error");
  const emptyEl = $("empty");
  const outEl = $("out");
  const pp4El = $("pp4-detail");
  const fileIn = $("file");
  const dropMeta = $("drop-meta");

  function showErr(msg) {
    errEl.textContent = msg;
    errEl.hidden = !msg;
  }

  function splitCsv(v) {
    return (v || "").split(/[,\s;]+/).map((x) => x.trim()).filter(Boolean);
  }

  // Upload PDF/DOCX/TXT via existing in-memory /api/extract-text endpoint
  fileIn.addEventListener("change", async () => {
    const f = fileIn.files?.[0];
    if (!f) return;
    dropMeta.textContent = `Reading ${f.name}...`;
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
      $("report").value = data.text || "";
      dropMeta.textContent = `Loaded ${f.name} (${data.chars} chars) in memory.`;
    } catch (e) {
      showErr(e.message);
      dropMeta.textContent = "PDF, Word (.docx) or text. Extracted in memory only.";
    }
  });

  $("load-demo").addEventListener("click", () => {
    $("report").value = "";
    $("hpo-present").value = "HP:0000256, HP:0002983, HP:0000926";
    $("hpo-absent").value = "HP:0001789";
    $("genes").value = "FGFR3, COL2A1, L1CAM, PKHD1, KMT2D, TSC2";
    $("ga").value = "20";
    $("non-pp4-pts").value = "4";
    showErr("");
  });

  $("clear").addEventListener("click", () => {
    form.reset();
    outEl.hidden = true;
    pp4El.hidden = true;
    emptyEl.hidden = false;
    showErr("");
  });

  async function assessGene(gene) {
    showErr("");
    pp4El.hidden = false;
    pp4El.innerHTML = `<p class="muted">Assessing calibrated Bayesian PP4 for <strong>${esc(gene)}</strong>...</p>`;
    const nonPtsRaw = $("non-pp4-pts").value.trim();
    const payload = {
      gene,
      present: lastPresent,
      absent: lastAbsent,
      ga_weeks: lastGa,
      existing_non_pp4_points: nonPtsRaw === "" ? null : parseInt(nonPtsRaw, 10),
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
    const cues = d.targeted_scan_cues || [];
    const cautions = d.pp4_safety_cautions || [];

    let html = `
      <header class="sheet__head">
        <h2 class="h2">Bayesian PP4 Assessment: ${esc(d.gene)}</h2>
        <span class="sheet__status">${esc(p.pp4_tier)} (+${esc(p.pp4_points)} pts)</span>
      </header>
      <p><strong>Pure phenotype score:</strong> ${Number(d.v2_pure_phenotype_score).toFixed(3)}
        · <strong>ClinGen/PanelApp valid:</strong> ${d.clingen_pp4_eligible ? "Yes" : "No (blocked)"}
        · <strong>Mode:</strong> ${d.omim_free ? "OMIM-free" : "Plug-in (ORPHA+OMIM)"}
        · <strong>Curated fetal cohort cases:</strong> ${esc(d.fetal_cohort_cases)}</p>
    `;

    if (p.guardrail_note) {
      html += `<p class="alert alert--warn"><strong>Safety Guardrail:</strong> ${esc(p.guardrail_note)}</p>`;
    } else if (cautions.length) {
      html += `<p class="alert alert--warn"><strong>Caution:</strong> ${esc(cautions.join(" "))}</p>`;
    }

    if (rc) {
      html += `<p><strong>ACMG Bayesian point preview:</strong> ${esc(rc.non_pp4_points)} (${esc(rc.class_without_pp4)}) → <strong>${esc(rc.total_points_with_pp4)} (${esc(rc.class_with_pp4)})</strong>${rc.upgraded_to_lp_or_p ? " — <em>VUS upgraded</em>" : ""}</p>`;
    }

    const layerRows = Object.entries(layers)
      .map(([k, v]) => `<tr><td>${esc(k)}</td><td>${Number(v).toFixed(4)}</td></tr>`)
      .join("");
    html += `<h3>Multi-modal phenotype layers</h3><table><thead><tr><th>Layer</th><th>Score</th></tr></thead><tbody>${layerRows}</tbody></table>`;

    if (cues.length) {
      const cueRows = cues.slice(0, 5).map((c) => `<li><strong>${esc(c.structure)}</strong> (${esc(c.label)}, min GA ${esc(c.ga_min || "any")}w): ${esc(c.reason)}</li>`).join("");
      html += `<h3>Targeted follow-up scan cues</h3><ul>${cueRows}</ul>`;
    }

    html += `
      <div class="actions">
        <button type="button" class="btn btn--primary" id="dl-pp4-pdf">Download Clinical PP4 PDF</button>
      </div>
      <p class="muted">${esc(d.advisory_note)}</p>
    `;
    pp4El.innerHTML = html;

    $("dl-pp4-pdf").addEventListener("click", async () => {
      const pdfBody = { ...reqPayload, case_id: $("caseid").value.trim() || "case-v2-1" };
      const r = await fetch("/api/v1/pp4/pdf", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(pdfBody),
      });
      if (!r.ok) return showErr("Could not generate PDF.");
      const blob = await r.blob();
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = `fetalpp4-v2-${d.gene}-${pdfBody.case_id}.pdf`;
      a.click();
      URL.revokeObjectURL(url);
    });
  }

  function renderRanking(res) {
    lastRankRes = res;
    emptyEl.hidden = true;
    outEl.hidden = false;
    const sc = res.scan_context || {};
    const cands = res.candidates || [];
    const organsD = (sc.mapped_descartes_fetal_organs || []).join(", ") || "None mapped";
    const organsM = (sc.mapped_mgi_dev_organs || []).join(", ") || "None mapped";

    const rows = cands.map((c) => `
      <tr>
        <td>${esc(c.rank)}</td>
        <td><strong>${esc(c.gene)}</strong></td>
        <td>${Number(c.v2_ranking_score).toFixed(3)}</td>
        <td>${Number(c.v2_pure_phenotype_score).toFixed(3)}</td>
        <td>${esc(c.fetal_cohort_cases ?? 0)}</td>
        <td>${c.clingen_pp4_eligible ? "Valid" : "Novel"}</td>
        <td><button type="button" class="btn btn--quiet pp4-btn" data-gene="${esc(c.gene)}">Assess PP4</button></td>
      </tr>
    `).join("");

    outEl.innerHTML = `
      <header class="sheet__head">
        <h2 class="h2">Ranked Candidate Genes (${cands.length} shown of ${esc(res.n_candidates_evaluated)})</h2>
        <span class="sheet__status">${res.omim_free ? "OMIM-free v2" : "Plug-in v2"}</span>
      </header>
      <p class="muted"><strong>Descartes fetal organs (72–129 pcd):</strong> ${esc(organsD)} · <strong>MGI developmental domains:</strong> ${esc(organsM)} · <strong>GA:</strong> ${esc(sc.ga_weeks ?? "not stated")}w</p>
      <table>
        <thead><tr><th>#</th><th>Gene</th><th>v2 Rank</th><th>Pure Pheno</th><th>Fetal Cases</th><th>ClinGen</th><th>PP4</th></tr></thead>
        <tbody>${rows}</tbody>
      </table>
      <div class="actions">
        <button type="button" class="btn btn--quiet" id="dl-pkt">Download GA4GH Phenopacket v2 JSON</button>
      </div>
    `;

    outEl.querySelectorAll(".pp4-btn").forEach((btn) => {
      btn.addEventListener("click", () => assessGene(btn.dataset.gene));
    });
    $("dl-pkt").addEventListener("click", () => {
      if (!lastRankRes?.phenopacket) return;
      const blob = new Blob([JSON.stringify(lastRankRes.phenopacket, null, 2)], { type: "application/json" });
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = `${$("caseid").value.trim() || "case-v2-1"}-phenopacket.json`;
      a.click();
      URL.revokeObjectURL(url);
    });

    if (cands.length > 0 && lastPresent.length > 0) {
      assessGene(cands[0].gene);
    }
  }

  form.addEventListener("submit", async (ev) => {
    ev.preventDefault();
    showErr("");
    const hpoPresent = splitCsv($("hpo-present").value);
    const hpoAbsent = splitCsv($("hpo-absent").value);
    const report = $("report").value.trim();
    const genes = splitCsv($("genes").value);
    const gaRaw = $("ga").value.trim();
    const ga = gaRaw === "" ? null : parseFloat(gaRaw);

    if (!hpoPresent.length && !report) {
      showErr("Enter either fetal imaging report text or at least one HPO ID.");
      return;
    }

    const payload = {
      report: hpoPresent.length ? "" : report,
      present: hpoPresent,
      absent: hpoAbsent,
      candidate_genes: genes,
      ga_weeks: ga,
      use_fetal_prior: $("use-priors").checked,
      top_k: 20,
      case_id: $("caseid").value.trim() || "case-v2-1",
    };

    try {
      const resp = await fetch("/api/v1/fetal-rank-v2", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload),
      });
      const data = await resp.json();
      if (!resp.ok) throw new Error(data.detail || `Request failed (${resp.status})`);
      // Capture resolved present/absent HPO IDs (from manual input or extracted report)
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
    }
  });
})();
