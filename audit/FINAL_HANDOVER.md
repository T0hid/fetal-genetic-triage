# Final Handover — Fetal Genetic Triage & FetalPP4 v2 (`v0.6.0-rc1`)

- **Date:** 2026-12-26
- **Repository:** `C:\Users\z5537966\OneDrive - UNSW\Desktop\fetal genetic triage\1_updated_pipeline_for_website`
- **Baseline Anchor Commit:** `039f986d7cace7bafcf7b6e94d4214ad13c3f4e6` (Git history untouched; no pushes, releases, or external transmissions performed)
- **Overall Release Readiness Status:** **PARTIALLY COMPLETE — Research Release Candidate (`v0.6.0-rc1`) ready for academic/internal reproducibility review; CLINICAL DEPLOYMENT REMAINS WITHHELD / BLOCKED.**

---

## 1. Baseline-to-Final Diff Summary

- **Modified tracked files:** 22 files (`+1,827` insertions, `-562` deletions):
  - Core engine & calibration: `src/fgt/pp4.py`, `src/fgt/multimodal.py`, `src/fgt/fetal_kb.py`, `src/fgt/fetal_intel.py`, `src/fgt/pipeline.py`, `src/fgt/cli.py`
  - Web/API/PDF/UI/config: `src/fgt/web/app.py`, `src/fgt/web/config.py`, `src/fgt/web/report_pdf.py`, `src/fgt/web/static/{index.html,pp4.html,pp4.js,workbench.js}`
  - Packaging/deployment/docs/tests: `pyproject.toml`, `Dockerfile`, `compose.yaml`, `docs/DEPLOY.md`, `README.md`, `README_WEBSITE_DEPLOYMENT.md`, `scripts/fetch_data.py`, `tests/test_multimodal_v2.py`, `tests/test_web.py`
- **New modules, schemas, validation runners, audit reports & docs:**
  - Source modules: `src/fgt/skeletal_atlas.py`, `src/fgt/interop.py`, `src/fgt/jurisdictions/__init__.py`, `src/fgt/shadow.py`
  - Schemas & examples: `schemas/candidate_batch.schema.json`, `examples/interop/{synthetic_candidates.tsv,synthetic_filtered.vcf}`
  - Calibration & results: `data/dev/pp4_v2_calibration_v3.json`, `results/paired_ablations.json`, `results/comparator_benchmark_v3.json`, `docs/figures/{fig1_pp4_calibration_exclusive_vs_cumulative,fig2_ablation_ladder,fig3_comparator_matched_tradeoff}.svg`
  - Validation & verification scripts: `validation/{audit_cohort_provenance,audit_pp4_calibration,recalibrate_pp4_v2,run_paired_ablations,run_comparator_benchmark,bench_concurrency,cohort_eval,label_review,fetch_developmental_layers}.py`, `scripts/{verify_data_bundle,check_repo_hygiene,package_data_bundle,generate_figures,run_cleanroom_verification}.py`
  - CI & lockfile: `.github/workflows/ci.yml`, `requirements-lock.txt`, `CHANGELOG.md`
  - Tests: `tests/test_research_safety_and_pp4_v3.py`, `tests/test_workflow_and_privacy.py`
  - Audits & documentation: `audit/{REQUIREMENTS_MATRIX,CHECKPOINT_LOG,BASELINE_RUN_LOG,COHORT_PROVENANCE_AND_SPLIT_AUDIT,PP4_CALIBRATION_AUDIT,VALIDATION_REPORT,DEPLOYMENT_AND_PRIVACY_REPORT,LICENSING_INVENTORY,FINAL_HANDOVER}.md`, `audit/{cohort_provenance_audit,pp4_tier_reproduction,pp4_recalibration_report,concurrency_benchmark,cleanroom_verification}.json`, `docs/{SCIENTIFIC_TARGET_AND_METHODOLOGY,JURISDICTION_RULES,SHADOW_STUDY_PROTOCOL,METHODS_AND_MANUSCRIPT_OUTLINE,MODEL_CARD,DATASET_DOCUMENTATION,PRIOR_ART_AND_IP_RECORD,test_pathway,accuracy_improvements}.md`

---

## 2. Executed Commands & Verification Outcomes

| Gate / Script | Command | Result | Duration | Output Artifact |
|---|---|---|---:|---|
| Baseline pre-edit `pytest` | `pytest -v --tb=short` (at `039f986`) | `101 passed, 4 failed` (pre-existing missing `validation/`) | 233.4s | `audit/BASELINE_RUN_LOG.md` |
| Cohort provenance audit | `python validation/audit_cohort_provenance.py` | **PASS** | ~2s | `audit/cohort_provenance_audit.json` |
| Historical PP4 reproduction | `python validation/audit_pp4_calibration.py` | **PASS** (exact match) | 124.2s | `audit/pp4_tier_reproduction.json` |
| v3 Exclusive-interval recalibration | `python validation/recalibrate_pp4_v2.py` | **PASS** | 174.7s | `data/dev/pp4_v2_calibration_v3.json` |
| Leak-free paired ablations | `python validation/run_paired_ablations.py` | **PASS** (`leakage_invariance=True`) | 194.3s | `results/paired_ablations.json` |
| Exomiser `15.1.0` bytecode check | `javap -c ...Acmg2015EvidenceAssigner` | **PASS** (`>=0.70f` Mod, `>=0.51f` Supp) | <1s | `results/comparator_benchmark_v3.json` |
| Fair comparator benchmark | `python validation/run_comparator_benchmark.py` | **PASS** | 86.8s | `results/comparator_benchmark_v3.json` |
| Concurrency & memory benchmark | `python validation/bench_concurrency.py` | **PASS** (`493.8 MB` RSS, `38.6 req/s`) | 69.0s | `audit/concurrency_benchmark.json` |
| Clean-room verification (9 gates) | `python scripts/run_cleanroom_verification.py` | **9/9 PASS** (`122 passed, 0 failed, 0 skipped`, `SDIST_OK`) | 321.5s | `audit/cleanroom_verification.json` |
| Docker runtime smoke test | `docker` CLI check | **BLOCKED** (`docker` not installed on Windows host) | — | `audit/cleanroom_verification.json` |

---

## 3. Verified Scientific & Engineering Findings (Including Negative Results)

1. **Historical PP4 calibration bug confirmed & fixed:** Independently reproduced exact historical exclusive LRs (OMIM-free `0.617 / 2.675 / 23.008`, Supporting-only `59/383` vs `1,431/5,731`; OMIM-enabled `0.629 / 2.599 / 23.032`). Even historical Strong (`lo95 = 18.867`) dropped below `18.70` on a fresh deterministic draw (`16.270` ORPHA / `15.192` plugin). Replaced with post-guardrail exclusive-interval cluster-bootstrap calibration (`v3`) + PAV monotone local LR; deprecated cumulative files are now refused (`withheld_uncalibrated`).
2. **Cohort provenance reconciled:** 386 → 383 curation drop was caused by 3 `Sparks 2020` cases (`H025` `PTPN11`, `H119` `HRAS`, `H109` `SUZ12`) whose findings were all placed in `uncertain` (`present == []`). `5,731` negatives came from `383 × 15 - 14` overlaps using process-salted `hash()`; `ga_weeks` is 0% present in curation (`0/386`).
3. **Human clinical phenotype model beats multimodal for PP4 calibration:** Adding Descartes+MGI inside PP4 collapsed `PP4_Supporting` to **WITHHELD** in both modes and degraded gene-cluster stability. Default PP4 is now `human_clinical_only`; developmental layers remain in exploratory ranking only.
4. **Ablation answers (leak-free nested 6-study LOSO):** Fetal EB LR drives seen-gene MRR (`+0.103` ORPHA); **MGI structural morphology** (`+3.7%` ORPHA / `+2.5%` Plug-in `p100_unseen`) and **IMPC lethality + gnomAD constraint** (`+3.1%` ORPHA `p100_unseen`) genuinely improve unseen-gene ranking. The historical `57.41% → 55.56%` unseen dip was caused by adding `panel_green`/`gencc_strong` (`A8` vs `A7`) inside an already-green PanelApp-100 pool.
5. **Holdout comparator reality & negative findings:**
   - Historical `039f986` Supporting cutoff (`0.969`) flagged **81.6%** (271/332) of unsolved fetuses — worse than Exomiser `>=0.51` (`70.8%`).
   - At matched **30% sensitivity**, unsolved-5 pair alert rate is **1.81%** (`v3 ORPHA human_only`) and **0.90%** (`v3 Plug-in human_only`), vs `7.77%` Exomiser hiPHIVE, `4.88%` Phenix, `3.86%` LIRICAL, `2.95%` Phen2Gene, `2.23%` Phrank.
   - **Critical Negative Finding:** Against competing solved genes (`1,010` post-guardrail pairs), holdout `PP4_Strong` exclusive interval LR is only **`6.047`** (`95% CI [3.818, 9.048]`, `< 18.70`), and `PP4_Moderate` is **`1.098`** (ORPHA) / **`2.414`** (Plug-in). Unsolved alert burden also scales with candidate gene count (`15–22%` at `k = 20`).
6. **Clinical safeguards & engineering hardened:** Biesecker 2024 `PP1 + PP4 <= +5` locus cap verified (`+4 PP1 + +4 PP4` caps at `+5 VUS`); `enforce_clingen_validity=False` bypass removed (HTTP 422 / `ValueError`); gene–disease–MOI mismatch rejected; hardened per-allele ACMG parser exposed across CLI/API/UI/PDF; default `ORPHA` enforced everywhere; concurrency race fixed (`493.8 MB` RSS, `23.0 ms` PP4 p50, `38.6 req/s` mixed-mode parity PASS); AU/UK/US/neutral jurisdiction modules, safe interop importer, and default-off governed shadow audit harness built and tested.

---

## 4. Explicit External & Host Blockers (Not Resolved Locally)

1. **Code `LICENSE` file (Req 24 — `BLOCKED`):** Repository has no `LICENSE`. Options documented in `audit/LICENSING_INVENTORY.md`; requires owner decision.
2. **Docker runtime smoke test (Req 26 — `BLOCKED`):** `docker` CLI/daemon is not installed on this Windows workstation; `Dockerfile` and `compose.yaml` were reviewed statically.
3. **Real VCF-filtered VUS cohort evaluation (Req 15 — `BLOCKED`):** Uniform PanelApp draws (`k = 3..20`) are simulated proxies; authorized rare-variant-filtered VCF VUS lists from unsolved and solved prenatal exomes are required.
4. **Prospective multicentre shadow enrollment (Req 23 — `BLOCKED`):** Local governed harness (`src/fgt/shadow.py`) and frozen protocol (`docs/SHADOW_STUDY_PROTOCOL.md`) are ready; enrollment requires HREC/IRB and site governance approval.
5. **Patent records `WO2026241449A1` and `WO2020086433A1` (Req 25):** Not retrievable from public Google Patents / web indexes as of 2026-12-26; flagged in `docs/PRIOR_ART_AND_IP_RECORD.md` for direct WIPO PATENTSCOPE lookup by patent counsel.

---

## 5. Separate Scientific Verdicts

| Domain | Verdict | Evidence Basis & Remaining Gate |
|---|---|---|
| **(a) Exploratory Research Gene Ranking** | **SUPPORTED (Research Use)** | Leak-free nested-LOSO ablations and frozen holdout benchmarks (`122/122` tests PASS) demonstrate reproducible, competitive phenotype-driven gene prioritization in both OMIM-free (`ORPHA`) and Plug-in (`ORPHA+OMIM`) modes, with clear documentation of unseen-gene performance (`39.2%` ORPHA / `54.9%` Plug-in `panel_100` Top 10 on holdout) and MGI/IMPC ranking contributions. |
| **(b) Research PP4 Calibration** | **PARTIALLY SUPPORTED (Research Prototype Only)** | Exclusive-interval cluster-bootstrap calibration (`v3`) repairs the cumulative-vs-exclusive statistical flaw on the development cohort and reduces unsolved-fetus alert burden at matched sensitivity. However, holdout exclusive-interval LRs against competing wrong solved genes fall short of Tavtigian Strong/Moderate targets (`Strong LR = 6.047 < 18.70`), and development-to-holdout gene overlap + simulated uniform decoy sampling limit generalization claims. |
| **(c) Clinical Deployment / Automatic VUS Upgrades** | **NOT SUPPORTED — WITHHELD / BLOCKED** | Automatic VUS-to-LP/P upgrades remain suppressed across all interfaces (`clinical_use_allowed = false`). Clinical deployment requires: (1) validation on real VCF-filtered rare VUS cohorts from solved and unsolved prenatal exomes, (2) blinded prospective multicentre shadow evaluation under HREC governance, (3) resolution of competing wrong-gene specificity limits, and (4) institutional regulatory/legal sign-off. |
