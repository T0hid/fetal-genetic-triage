(() => {
  "use strict";
  const $ = (id) => document.getElementById(id);
  const words = (s) => String(s).replace(/_/g, " ");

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
    const box = el("div", null, "case-review__scroll");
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

  function variantText(variant, gene) {
    const effect = variant.effects[gene] || {};
    const freq = variant.filter_frequency === null ? "frequency unavailable" : `frequency ${variant.filter_frequency}`;
    const clinvar = variant.clinvar ? `ClinVar ${words(variant.clinvar.significance)} (${variant.clinvar.stars} stars)` : "";
    return [variant.allele, variant.fetus.genotype, effect.hgvsc, effect.hgvsp, words((effect.consequences || []).join(", ")),
      freq, clinvar, ...variant.flags].filter(Boolean).join("; ");
  }

  function scoreText(gene) {
    const sum = (part) => Object.values(part).reduce((a, b) => a + b, 0).toFixed(2);
    return `${gene.ranking_score.toFixed(2)} (phenotype match ${sum(gene.score_parts.phenotype_match)}, ` +
      `general gene priors ${sum(gene.score_parts.general_gene_priors)})`;
  }

  function show(name, r) {
    const out = $("case-result");
    const listed = r.outcome.decision === "shortlist";
    const pdf = el("a", "Download PDF", "btn btn--quiet btn--sm");
    pdf.href = `/api/v1/cases/${encodeURIComponent(name)}/report.pdf`;
    const counts = { ...r.filtering.input_counts, ...r.filtering.stage_counts, candidate_genes: r.filtering.candidate_genes };
    out.replaceChildren(
      el("h2", listed ? "Shortlist for review" : "Deferred to scientist review", "h2"),
      listed ? el("p", r.outcome.genes.join(", ")) : list(r.outcome.deferral_reasons),
      el("p", r.outcome.filter_loss_note),
      el("p", `Review status: ${r.review.status}`), pdf,
      el("h3", "Case"),
      table(["Case", "Samples", "Build", "Fetal sex", "Family relationships", "Weeks"], [[r.case.case_id,
        words(r.case.family_structure), r.case.genome_build, r.case.fetal_sex || "not supplied",
        r.case.relationships_verified ? "verified" : "not verified", r.phenotype.ga_weeks ?? "not stated"]]),
      el("h3", "Prenatal findings"),
      table(["Finding", "HPO", "Status"], r.phenotype.findings.map((f) => [f.label, f.hpo_id, f.status])),
      el("h3", "Filtering counts"),
      table(["Step", "Count"], Object.entries(counts).map(([k, v]) => [words(k), v])),
      el("h3", listed ? "Ranked candidates" : "Ranked candidates (not a shortlist)"),
      table(["Gene", "Variants", "Inheritance", "Score", "Matched findings"], r.ranked_genes.map((g) => [
        `${g.rank}. ${g.gene}`,
        list(g.variants.map((v) => variantText(v, g.gene))),
        list(g.models.map((m) => `${words(m.model)} (${m.support}): ${m.detail}`)),
        scoreText(g),
        (g.phenotype.matched_findings || []).map((m) => m.label).join(", ") || "none",
      ])),
      el("h3", "Cautions"), list([...r.cautions, r.pp4]),
      el("h3", "Versions"),
      list([`Software ${r.provenance.software_version}`, `Filter settings ${r.provenance.filter_config.version}`,
        `VEP ${r.provenance.annotation.vep_version}, cache ${r.provenance.annotation.vep_cache}`,
        r.provenance.annotation.clinvar_use, `HPO ${r.provenance.ranking.hpo_version}`]),
    );
    out.hidden = false;
  }

  async function call(url, options) {
    const response = await fetch(url, options);
    const body = await response.json().catch(() => ({}));
    if (!response.ok) throw new Error(typeof body.detail === "string" ? body.detail : `Request failed (${response.status})`);
    return body;
  }

  function fail(error) {
    $("case-error").textContent = error.message;
    $("case-error").hidden = false;
  }

  document.addEventListener("DOMContentLoaded", async () => {
    try {
      const { enabled, cases } = await call("/api/v1/cases");
      $("case-state").textContent = !enabled ? "The VCF case workflow is off. Set FGT_CASE_DIR to a folder with case manifests."
        : cases.length ? "" : "No case manifest in the configured folder.";
      cases.forEach((name) => $("case-name").append(new Option(name, name)));
      $("case-form").hidden = !cases.length;
    } catch (error) {
      $("case-state").textContent = "";
      fail(error);
    }
  });

  $("case-form").addEventListener("submit", async (event) => {
    event.preventDefault();
    const button = $("case-run");
    const name = $("case-name").value;
    $("case-error").hidden = true;
    $("case-result").hidden = true;
    button.disabled = true;
    button.classList.add("is-busy");
    try {
      show(name, await call(`/api/v1/cases/${encodeURIComponent(name)}/run`, { method: "POST" }));
    } catch (error) {
      fail(error);
    } finally {
      button.disabled = false;
      button.classList.remove("is-busy");
    }
  });
})();
