# Fetal Genetic Triage + FetalPP4 v2 — Unified Website & API Deployment Package

This folder contains the **complete, clean, production-ready unified pipeline** combining:
- **Stage 1 (Pre-Sequencing Referral Triage — `/`):** Hospital ultrasound/MRI report upload (PDF/DOCX/TXT, processed strictly in memory), Rules + optional local LLM HPO extraction, Mellis 2022 expected diagnostic yield, Australian MSAC 1793 pathway check, scan-vs-referral discrepancy review (`/static/review.html`), virtual gene panel, GA4GH Phenopacket v2 export, and clinical draft referral PDF.
- **Stage 2 (Post-Sequencing VUS Ranking & Negative-Safe Bayesian PP4 Workbench — `/static/pp4.html`):** Multi-modal prenatal engine (`FetalPP4 v2`) combining Full-HPO Fetal-Bridged Phrank, Empirical-Bayes curated prenatal cohorts (6 studies, `n = 386`), Descartes human fetal single-cell organs (Cao et al., *Science* 2020; 15 organs, 172 organ-specific annotations / 77 main cell types, 72–129 pcd), MGI/IMPC embryonic lethality & structural organ morphology (excluding adult behavior/metabolic noise), and gnomAD v4.1 developmental constraint.

## Negative-Sample Clinical Safety Focus
Unlike postnatal tools calibrated only on positive diagnoses, **FetalPP4 v2 is specifically designed and audited around real genotype-negative prenatal exomes (`n = 332`) and competing wrong-gene controls (`1,050` pairs)**:
1. **Pure phenotype-specific layers only enter `PP4`:** Global developmental priors (`IMPC` lethality, `gnomAD` constraint, `PanelApp`/`GenCC`) are used ONLY for gene ranking and NEVER inside `PP4`.
2. **ClinGen Gene–Disease Validity Guardrail (Biesecker et al., *AJHG* 2024):** `PP4` is strictly blocked (`PP4_NotEligible_NovelGene`, `0 pts`) unless the gene has established validity (`GenCC Definitive/Strong` or `PanelApp AU/UK Fetal Green`).
3. **Nonspecific / Soft-Marker / Non-Genetic Safety Guardrail:** Automatically withholds `PP4` (`PP4_Caution_NonspecificOrNongenetic`, `0 pts`) when findings match known non-genetic patterns or consist solely of ultrasound soft markers / isolated nonspecific findings (e.g., isolated FGR).
4. **Hard Evidence Cap:** `PP4` is capped at `PP4_Strong` (`+4` points; `PP4_VeryStrong` disabled per Biesecker *AJHG* 2024 `+5` locus cap).
5. **Verified False-Alarm Reduction on Real Negative Fetuses (`n = 332`):** Cuts negative fetuses receiving ≥1 false `PP4` flag (per 5 incidental fetal-panel genes) from **70.8%** (`Exomiser 15.1.0 hiPHIVE >= 0.51`), **25.3%** (`Exomiser >= 0.70`), **30.4%** (`LIRICAL v2.4.2 Moderate`), and **19.9%** (`LIRICAL Strong`) down to **4.2%–4.8%** (`FetalPP4 v2`).

## Quick Start (Local Website / API)
```bash
pip install -e .
uvicorn fgt.web.app:app --host 127.0.0.1 --port 8000
```
Open in browser:
- Stage 1 (Pre-Sequencing Referral Triage): `http://127.0.0.1:8000/`
- Stage 2 (Post-Sequencing VUS & Negative-Safe PP4 Workbench): `http://127.0.0.1:8000/static/pp4.html`
- Scan vs Referral Discrepancy Review: `http://127.0.0.1:8000/static/review.html`
- Interactive OpenAPI Docs: `http://127.0.0.1:8000/api/docs`

## Key API Endpoints
- `POST /api/triage` — Stage 1 pre-sequencing referral packet
- `POST /api/extract-text` — In-memory PDF / DOCX / TXT report text extraction
- `POST /api/review` — Scan-vs-referral discrepancy comparison
- `POST /api/report.pdf` — Stage 1 draft referral PDF
- `POST /api/v1/fetal-rank-v2` — Stage 2 multi-modal VUS gene ranking + Phenopacket v2
- `POST /api/v1/pp4` — Stage 2 ClinGen-guarded, negative-safe Bayesian `PP4` / ACMG v4 assessment
- `POST /api/v1/pp4/pdf` — Stage 2 auditable Clinical `PP4` Evidence Sheet PDF

## CLI Commands
```bash
fgt fetal-rank --v2 --hpo "HP:0000256,HP:0002983,HP:0000926" --genes "FGFR3,COL2A1,L1CAM,PKHD1" --ga 20
fgt pp4 --gene FGFR3 --hpo "HP:0000256,HP:0002983,HP:0000926" --ga 20 --non-pp4-points 4
```

## Verification
```bash
pytest -q tests/test_multimodal_v2.py tests/test_fetal_intel.py tests/test_py_compat.py tests/test_scoring.py tests/test_web.py
```
