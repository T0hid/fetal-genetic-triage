# Fetal Genetic Triage & FetalPP4 v2 — Research Prototype

> **RESEARCH USE ONLY — NOT CLINICALLY VALIDATED.** Do not use for patient care, clinical decision-making, or automatic VUS reclassification. Automatic VUS upgrades are suppressed by default across Python, CLI, API, UI, and PDF exports pending prospective variant-level validation and clinical governance review.

This repository contains a unified **two-stage prenatal genomics research prototype**:
- **Stage 1 (Pre-Sequencing Referral Triage — `/`):** In-memory PDF/DOCX/TXT ultrasound/MRI report parsing, Rules + optional local/explicit-opt-in LLM HPO extraction, Mellis 2022 expected diagnostic yield calibration, single-finding sensitivity/fragility analysis, pluggable jurisdiction pathway modules (`neutral` default, `au_msac1793` [deferred July 2026 PSD], `uk_nhs_r21`, `us_smfm_acmg`), scan-vs-referral discrepancy audit (`/static/review.html`), virtual gene panel, GA4GH Phenopacket v2 export, and draft research referral PDF.
- **Stage 2 (Post-Sequencing Exploratory VUS Ranking & Safeguarded Research PP4 — `/static/pp4.html`):** Multi-modal prenatal gene ranking (`Full-HPO Fetal-Bridged Phrank`, Empirical-Bayes curated prenatal cohorts across 6 curation studies, Descartes human fetal single-cell organ alignment [Cao et al., *Science* 2020], MGI/IMPC embryonic lethality & structural organ morphology, and gnomAD v4.1 constraint) paired with a safeguarded research `PP4` calibrator.

## Key Methodological Safeguards (v0.6.0-rc1)
1. **OMIM-free default everywhere:** Defaults to `FGT_SOURCES=ORPHA` across `config.py`, CLI, direct Uvicorn, Docker, and Compose. Enabling `OMIM` requires explicit `FGT_ALLOW_OMIM=1` / `--allow-omim` authorization.
2. **Exclusive-interval PP4 calibration (replacing legacy cumulative PLRs):** Mutually exclusive evidence tiers are calibrated via exclusive interval LRs and fetus-clustered bootstrap 95% lower bounds on post-guardrail nested-LOSO predictions (`audit/PP4_CALIBRATION_AUDIT.md`), with `PP4_VeryStrong` permanently disabled.
3. **Human-clinical-only default for PP4:** Unvalidated biological layers (`Descartes`, `MGI`) default to **exploratory gene ranking only**; global priors (`embryo_lethal`, `gnomad_constraint`, `panel_green`, `gencc_strong`) never enter `PP4`.
4. **Gene–Disease–Inheritance eligibility & Biesecker 2024 locus cap:** Informed by Biesecker et al. (*AJHG* 2024, `10.1016/j.ajhg.2023.11.009`), `PP4` enforces gene-disease-MOI eligibility (no API/PDF bypass permitted), project nonspecific/soft-marker withholding safeguards, strict per-allele ACMG parsing (`parse_acmg_codes`), and the combined `PP1 + PP4 <= +5` locus cap.
5. **Governed Interoperability & Shadow-Mode Harness:** Validated JSON/TSV/VCF research batch import (`POST /api/v1/interop/import`) and a default-off local governed prospective shadow-evaluation harness (`src/fgt/shadow.py`) with small-cell suppression.

## Quick Start (Local Research Server)
```bash
pip install -e ".[web]"
python scripts/verify_data_bundle.py
uvicorn fgt.web.app:app --host 127.0.0.1 --port 8000
```
Open in browser:
- Stage 1 (Pre-Sequencing Referral Triage): `http://127.0.0.1:8000/`
- Stage 2 (Exploratory VUS Ranking & Research PP4): `http://127.0.0.1:8000/static/pp4.html`
- Scan vs Referral Discrepancy Review: `http://127.0.0.1:8000/static/review.html`
- Interactive OpenAPI Docs: `http://127.0.0.1:8000/api/docs`

## Key API Endpoints
- `GET /healthz`, `GET /readyz`, `GET /api/config`
- `POST /api/triage`, `POST /api/rescore`, `POST /api/extract-text`, `POST /api/review`, `POST /api/report.pdf`
- `POST /api/v1/fetal-rank-v2` — Exploratory multi-modal gene ranking + GA4GH Phenopacket v2
- `POST /api/v1/pp4` — Research-only safeguarded Bayesian `PP4` + locus-level `PP1+PP4` accounting
- `POST /api/v1/pp4/pdf` — Research-only `PP4` Evidence Sheet PDF
- `POST /api/v1/interop/import` — Validated research batch JSON/TSV/VCF candidate importer

## CLI Commands
```bash
fgt triage examples/skeletal_dysplasia.txt --jurisdiction neutral
fgt fetal-rank --v2 --hpo "HP:0000256,HP:0002983,HP:0000926" --genes "FGFR3,COL2A1,L1CAM,PKHD1" --ga 20
fgt pp4 --gene FGFR3 --hpo "HP:0000256,HP:0002983,HP:0000926" --ga 20 --acmg-codes "PM2_Supporting, PP3_Moderate" --inheritance AD
```

## Verification & Reproducibility
```bash
pytest -q
python scripts/verify_data_bundle.py
python validation/audit_cohort_provenance.py
python validation/audit_pp4_calibration.py
python validation/recalibrate_pp4_v2.py
python validation/run_paired_ablations.py
python validation/run_comparator_benchmark.py
```
See `audit/REQUIREMENTS_MATRIX.md`, `audit/PP4_CALIBRATION_AUDIT.md`, `audit/VALIDATION_REPORT.md`, and `docs/METHODS_AND_MANUSCRIPT_OUTLINE.md`.
