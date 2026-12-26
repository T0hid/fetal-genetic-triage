# Checkpoint Log — Fetal Genetic Triage & FetalPP4 v2 Implementation

## Checkpoint 0 — Initialization (Pre-Edit Baseline)
- **Timestamp:** 2026-12-26 (local AEDT)
- **Working Repo:** `C:\Users\z5537966\OneDrive - UNSW\Desktop\fetal genetic triage\1_updated_pipeline_for_website`
- **Git Reference Commit:** `039f986d7cace7bafcf7b6e94d4214ad13c3f4e6` (clean working tree; history preserved untouched)
- **Baseline Test Suite:** `101 passed, 4 failed` in 233.42s (`audit/BASELINE_RUN_LOG.md`, `requirements-lock.txt`). All 4 baseline failures (`test_zero_leakage_holdout_integrity`, `test_metrics_match_known_values`, `test_cohort_file_is_checked`, `test_label_sheet_round_trip`) were pre-existing defects caused by missing `validation/` files in commit `039f986`.
- **Host Constraints Noted:** Python 3.11.9 venv, OpenJDK 21.0.13.1, local Exomiser `15.1.0` & LIRICAL `2.4.2` jars verified; Docker CLI not installed on Windows workstation (`BLOCKED` for Docker runtime smoke test).

## Checkpoint 1 — Phase 1 Complete (Reqs 01–03)
- **Completed:**
  - Saved `audit/BASELINE_RUN_LOG.md` and `requirements-lock.txt` with SHA-256 checksums of all 19 `data/` files + source workbook.
  - Restored literature-only validation files into `validation/` (`cohort_eval.py`, `label_review.py`, `option1_holdout_cases.json`, `option1_all_prenatal_cases.json`, `published_tune.json`, `published_test.json`, `fetch_developmental_layers.py`).
  - Executed `validation/audit_cohort_provenance.py` → `audit/cohort_provenance_audit.json` & `audit/COHORT_PROVENANCE_AND_SPLIT_AUDIT.md`. Reconciled 386 → 383 curation cases (3 `Sparks 2020` comma-bleed cases with `present == []`), 5,731 negatives (`383 × 15 - 14` overlaps, non-deterministic `hash()`), 332 unsolved holdout fetuses, 1,050 wrong-gene pairs, missingness (`ga_weeks` 0% in curation, `absent` <1%), and data dictionary.
  - Implemented Research-Use Safety Hold & overclaim scrub across `src/fgt/pp4.py`, `multimodal.py`, `cli.py`, `web/app.py`, `web/report_pdf.py`, `web/static/*`, `README.md`, `README_WEBSITE_DEPLOYMENT.md`, `Dockerfile`, `compose.yaml`, `pyproject.toml`.

## Checkpoint 2 — Phase 2 Complete (Reqs 04–10)
- **Completed:**
  - Executed `validation/audit_pp4_calibration.py` → `audit/pp4_tier_reproduction.json` (reproduced historical OMIM-free `0.617 / 2.675 / 23.008` and OMIM-enabled `0.629 / 2.599 / 23.032` by both subtraction and raw LOSO reconstruction; confirmed historical Strong `18.867` lower bound drops to `16.270` OMIM-free / `15.192` plugin on a fresh deterministic negative draw).
  - Authored `docs/SCIENTIFIC_TARGET_AND_METHODOLOGY.md` (Req 05).
  - Upgraded `src/fgt/fetal_kb.py` (`GeneValidity.established_mois`, disease-MOI records, Disputed/Refuted flag), `src/fgt/pp4.py` (strict full-input per-allele `parse_acmg_codes`, `compute_locus_accounting` with Biesecker 2024 `PP1 + PP4 <= +5` cap, exclusive-interval cluster bootstrap + PAV monotone local LR, rejection of legacy cumulative calibration), and `src/fgt/multimodal.py` (gene–disease–MOI eligibility, removal of `enforce_clingen_validity=False` bypass, `human_clinical_only` default PP4 feature scope).
  - Executed `validation/recalibrate_pp4_v2.py` (174.7s) → `data/dev/pp4_v2_calibration_v3.json`, `audit/pp4_recalibration_report.json`, `audit/PP4_CALIBRATION_AUDIT.md`.

## Checkpoint 3 — Phase 3 Complete (Reqs 11–14)
- **Completed:**
  - Implemented optional disabled-by-default `src/fgt/skeletal_atlas.py` adapter (Zhang et al. *Nature* 2024 `10.1038/s41586-023-06806-x`, separating limb/cartilage/ossification/muscle from uncovered axial skeletal domains).
  - Executed `validation/run_paired_ablations.py` (194.3s) → `results/paired_ablations.json`. Leakage invariance PASSED; full ladder `A0`–`A8` + `LOCO` + skeletal proxy vs no-proxy vs organ-mismatch controls executed in both `omim_free` and `plugin` modes. Identified `A8` (`panel_green`/`gencc_strong`) as root cause of the historical `57.41% → 55.56%` OMIM-free P100 unseen Top-10 decline.

## Checkpoint 4 — Phase 4 Complete (Reqs 15–17)
- **Completed:**
  - Bytecode-verified Exomiser `15.1.0` `Acmg2015EvidenceAssigner.assignPP4` (`>= 0.70f` Moderate, `>= 0.51f` Supporting) via `javap`.
  - Executed `validation/run_comparator_benchmark.py` (86.8s) → `results/comparator_benchmark_v3.json` and `audit/VALIDATION_REPORT.md` (including matched operating points, legacy `>= 0.60`, repeated 5-seed varied burden `k = 3, 5, 10, 20`, holdout exclusive intervals, and stratified performance).
  - Documented candid negative finding: holdout wrong-gene `PP4_Strong` interval LR is `6.047` (CI `[3.818, 9.048]`, `< 18.70`), requiring continued clinical hold.

## Checkpoint 5 — Phase 5 Complete (Reqs 18–23)
- **Completed:**
  - Aligned default `FGT_SOURCES=ORPHA` across `config.py`, `pipeline.py`, `cli.py`, `Dockerfile`, `compose.yaml`, `docs/DEPLOY.md` with explicit `FGT_ALLOW_OMIM=1` / `--allow-omim` opt-in.
  - Replaced mutable `eng.use_fetal_prior` with request-scoped parameter, added thread-safe cache locks, pre-warmed FastAPI `lifespan`, added `/readyz`, and measured concurrency/latency/memory via `validation/bench_concurrency.py` → `audit/concurrency_benchmark.json` (cold start 34.1s, RSS 493.8 MB, warm PP4 p50 23.0 ms, 38.6 req/s concurrent parity PASS).
  - Wrote `audit/DEPLOYMENT_AND_PRIVACY_REPORT.md` and `tests/test_workflow_and_privacy.py`.
  - Implemented `src/fgt/interop.py`, `schemas/candidate_batch.schema.json`, `examples/interop/*`, `/api/v1/interop/import` (Req 21).
  - Implemented `src/fgt/jurisdictions/__init__.py` & `docs/JURISDICTION_RULES.md` (`neutral`, `au_msac1793` [deferred 30 Jul 2026], `uk_nhs_r21`, `us_smfm_acmg`) (Req 22).
  - Implemented `src/fgt/shadow.py` & `docs/SHADOW_STUDY_PROTOCOL.md` (default-off local governed shadow audit with `<5` small-cell suppression and close-call disagreement test) (Req 23).

## Checkpoint 6 — Phase 6 & Clean-Room Verification (Reqs 24–26)
- **Completed:**
  - Built `scripts/verify_data_bundle.py`, `scripts/check_repo_hygiene.py`, `scripts/package_data_bundle.py`, upgraded `scripts/fetch_data.py`, added `.github/workflows/ci.yml`, `docs/test_pathway.md`, `docs/accuracy_improvements.md`, `audit/LICENSING_INVENTORY.md`, `docs/METHODS_AND_MANUSCRIPT_OUTLINE.md`, `docs/MODEL_CARD.md`, `docs/DATASET_DOCUMENTATION.md`, `docs/PRIOR_ART_AND_IP_RECORD.md`, `CHANGELOG.md`, `scripts/generate_figures.py` (generated 3 SVG figures in `docs/figures/`).
  - Fixed 5 test diagnostics discovered in initial targeted run (`PKHD1` genuinely has both AD+AR in GenCC -> switched AR-only MOI test to strictly AR `MKS1`; `_validate_gene` checks `alias_map` before regex; `_has_ancestor` catches `KeyError` & uses `Enlarged kidney`; `test_web.py` & `test_multimodal_v2.py` CHD assertions updated for default `ORPHA`-only mode using Orphanet-annotated `GATA4` instead of OMIM-only `SMAD2` heterotaxy).
  - Executed `scripts/run_cleanroom_verification.py` → **`all_executable_steps_passed=True` (9/9 executable gates PASS)**:
    - `data_bundle_verify`: PASS (15/15 files, 165.69 MB)
    - `repo_hygiene`: PASS
    - `bundle_dry_run`: PASS (20 files, 173.75 MB)
    - `generate_figures`: PASS (3 SVGs in `docs/figures/`)
    - `cli_triage_neutral`, `cli_fetal_rank_v2`, `cli_pp4_capped` (`+4 PP1 + +4 PP4 -> capped +5, clinical upgrade suppressed`): ALL PASS
    - `pytest_full_suite`: **122 passed, 0 failed, 0 skipped** (263.70s)
    - `cleanroom_isolated_install`: PASS (`SDIST_OK fetal-genetic-triage-0.6.0rc1.tar.gz`, isolated import verified)
  - Re-read `FetalPP4_Implementation_Prompt.md` in full, audited every row of `audit/REQUIREMENTS_MATRIX.md`, and finalized `audit/FINAL_HANDOVER.md`.
- **Explicitly Blocked / External Dependencies:**
  - `LICENSE` file choice awaiting repository owner decision (Req 24).
  - Docker runtime smoke test blocked — Docker CLI/daemon is not installed on this Windows workstation (Req 26).
  - Real VCF-filtered VUS evaluation blocked pending authorized clinical VCF cohort access (Req 15).
  - Prospective shadow-mode clinical enrollment blocked pending HREC/site governance approval (Req 23).
  - `WO2026241449A1` and `WO2020086433A1` inaccessible via public search indexes — require patent-counsel WIPO PATENTSCOPE lookup (Req 25).
