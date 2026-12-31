# Fetal Genetic Triage & FetalPP4 v2 — Research Prototype

> **RESEARCH USE ONLY — NOT CLINICALLY VALIDATED.** Do not use for patient care, clinical decision-making, or automatic VUS reclassification. Automatic VUS upgrades are suppressed by default across Python, CLI, API, UI, and PDF exports pending prospective variant-level validation and clinical governance review.

This repository contains a unified **two-stage prenatal genomics research prototype**:
- **Stage 1 (Pre-Sequencing Referral Triage — `/`):** In-memory PDF/DOCX/TXT ultrasound/MRI report parsing, Rules + optional local/explicit-opt-in LLM HPO extraction, Mellis 2022 expected diagnostic yield calibration, single-finding sensitivity/fragility analysis, pluggable jurisdiction pathway modules (`neutral` default, `au_msac1793` [deferred July 2026 PSD], `uk_nhs_r21`, `us_smfm_acmg`), scan-vs-referral discrepancy audit (`/static/review.html`), gene list before testing, one locked case file for the analysis after sequencing, GA4GH Phenopacket v2 export, and draft research referral PDF.
- **Stage 2 (Post-Sequencing Exploratory VUS Ranking & Safeguarded Research PP4, `/?stage=2`):** Multi-modal prenatal gene ranking (`Full-HPO Fetal-Bridged Phrank`, Empirical-Bayes curated prenatal cohorts across 6 curation studies, Descartes human fetal single-cell organ alignment [Cao et al., *Science* 2020], MGI/IMPC embryonic lethality & structural organ morphology, and gnomAD v4.1 constraint) paired with a safeguarded research `PP4` calibrator.

## Key Methodological Safeguards (v0.6.0-rc1)
1. **OMIM-free default everywhere:** Defaults to `FGT_SOURCES=ORPHA` across `config.py`, CLI, direct Uvicorn, Docker, and Compose. Enabling `OMIM` requires explicit `FGT_ALLOW_OMIM=1` / `--allow-omim` authorization.
2. **PP4 set against other fetal disease genes:** the score compares a gene with the whole fetal panel, the cutoffs were set against other genes solved in published fetuses, and the top level gives 3 points, not 4 (`docs/MODEL_CARD.md`, `validation/calibrate_pp4_relative.py`). `PP4_VeryStrong` stays disabled. The earlier calibration is described in `audit/PP4_CALIBRATION_AUDIT.md`.
3. **Human-clinical-only default for PP4:** Unvalidated biological layers (`Descartes`, `MGI`) default to **exploratory gene ranking only**; global priors (`embryo_lethal`, `gnomad_constraint`, `panel_green`, `gencc_strong`) never enter `PP4`.
4. **Gene–Disease–Inheritance eligibility & Biesecker 2024 locus cap:** Informed by Biesecker et al. (*AJHG* 2024, `10.1016/j.ajhg.2023.11.009`), `PP4` enforces gene-disease-MOI eligibility (no API/PDF bypass permitted), project nonspecific/soft-marker withholding safeguards, strict per-allele ACMG parsing (`parse_acmg_codes`), and the combined `PP1 + PP4 <= +5` locus cap.
5. **Governed Interoperability & Shadow-Mode Harness:** Validated JSON/TSV research batch import (`POST /api/v1/interop/import`) and a default-off local governed prospective shadow-evaluation harness (`src/fgt/shadow.py`) with small-cell suppression.

## Quick Start (Local Research Server)
```bash
pip install -e ".[web]"
python scripts/verify_data_bundle.py
uvicorn fgt.web.app:app --host 127.0.0.1 --port 8000
```
Open in browser:
- Stage 1 (Pre-Sequencing Referral Triage): `http://127.0.0.1:8000/`
- Gene check (ranking and research PP4): `http://127.0.0.1:8000/?stage=2`
- VCF analysis: `http://127.0.0.1:8000/static/cases.html`
- Scan vs Referral Discrepancy Review: `http://127.0.0.1:8000/static/review.html`
- Interactive OpenAPI Docs: `http://127.0.0.1:8000/api/docs`

## One case, before and after sequencing
```mermaid
flowchart LR
  A[Scan report] --> B[Coded findings<br>checked by a clinician]
  B --> C[Which test suits]
  C -->|exome or genome| D[Gene list in order<br>for this fetus]
  D --> E[(Case file, locked)]
  E --> F[VCF filters and<br>inheritance]
  F --> G[Final order: findings<br>plus variant pattern]
  G --> H[Lab scientist reviews]
```
1. **Read and check.** The scan report is coded to HPO terms and a clinician checks them once.
2. **Test advice.** The page says which test suits these findings. The gene list appears only when exome or genome sequencing is part of the plan.
3. **Gene list** (`src/fgt/pretest.py`): every green gene of the PanelApp fetal anomaly panels, put in order for this fetus, plus genes outside the panels that rank in the first 50. It sets an order and never limits the analysis. With one or two findings the page warns and names structures the report does not mention.
4. **Case file** (`src/fgt/case/casefile.py`): findings, test plan and gene list with the time, the confirming role and a SHA-256 digest. A changed file is refused. The digest shows accidental or careless changes; it is not a signature.
5. **After sequencing**, the VCF workflow below takes its findings from that file. Each final gene is marked as in the first 25 of the earlier list, further down it, or new. The label never adds or removes a gene.

```bash
fgt triage report.txt --case-id c1 --case-file c1.case.json --confirmed-by MFM --no-result-known
```

## VCF case workflow
One case goes from a fetal VCF (parental calls optional) and the same fetus's case file to a gene shortlist, or to a deferral with reasons. The command line, API, web page and PDF share `src/fgt/case/workflow.py`.

1. **Read calls** (`variants.py`): one supported allele per row, REF checked against the reference, left-aligned. Missing genotypes stay missing. A parent with no record is not treated as reference. Symbolic, breakend, spanning-deletion and mitochondrial alleles are listed as unsupported.
2. **Annotate** (`annotate.py`): offline Ensembl VEP and an optional local ClinVar VCF. Nothing leaves the machine.
3. **Filter and assess inheritance** (`candidates.py`): settings and their sources are in `src/fgt/resources/case_filter.json`. Every allele ends in one stage with a reason, and the counts must reconcile.
4. **Rank** the resulting genes: the findings score plus an amount for the variant pattern (`variant_evidence.py`), for example new in the fetus and predicted to stop the gene. No candidate list is entered by hand, and an empty list is never replaced by all genes.
5. **Shortlist or defer** (`shortlist.py`): the shortlist holds every gene within a calibrated score margin of the leader. A set above 10 genes is deferred, not cut short.
6. **PP4 check beside each gene.** It uses the scan findings only and does not change the order.

No variant is classified. The workflow has been tested on simulated cases only (`validation/whole_path_eval.py`): published findings and genes, known pathogenic variants, and healthy family exomes. No accessible prenatal VCF was available. See `docs/MODEL_CARD.md`.

For the website, `scripts/setup_vcf.sh` does the setup below on a Linux server that runs the app with systemd. See `docs/DEPLOY.md`.

For the command line: Python 3.11 or later on Linux, macOS or WSL. GRCh37 example, about 28 GB of reference data:
```bash
pip install -e ".[web,case]"
micromamba create -n vep -c conda-forge -c bioconda ensembl-vep=115
mkdir -p ref && curl -o ref/hs37d5.fa.gz https://1000genomes.s3.amazonaws.com/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz
gzip -dc ref/hs37d5.fa.gz > ref/hs37d5.fa
python -c "import pysam; pysam.faidx('ref/hs37d5.fa')"
aws s3 cp --no-sign-request --recursive s3://annotation-cache/vep_cache/115_GRCh37/ ref/vep_cache/

export FGT_GENOME_BUILD=GRCh37 FGT_REFERENCE_FASTA=$PWD/ref/hs37d5.fa
export FGT_VEP_CACHE=$PWD/ref/vep_cache FGT_VEP_CACHE_VERSION=115
export FGT_VEP_COMMAND="micromamba run -n vep vep"
fgt case /secure/case/manifest.json --output-dir /secure/results
```
`gzip` reports trailing garbage in the published reference file and exits with a warning; the sequence is complete. The manifest format is `schemas/fetal_case_manifest.schema.json`. It must name the record that ties the VCF to the scan findings, and it has no field for the diagnosis. Keep manifests, calls and results outside this repository.

## Key API Endpoints
- `GET /healthz`, `GET /readyz`, `GET /api/config`
- `POST /api/triage`, `POST /api/rescore`, `POST /api/extract-text`, `POST /api/review`, `POST /api/report.pdf`
- `POST /api/case-file`: confirmed findings in, locked case file out
- `POST /api/v1/fetal-rank-v2` — Exploratory multi-modal gene ranking + GA4GH Phenopacket v2
- `POST /api/v1/pp4` — Research-only safeguarded Bayesian `PP4` + locus-level `PP1+PP4` accounting
- `POST /api/v1/pp4/pdf` — Research-only `PP4` Evidence Sheet PDF
- `POST /api/v1/interop/import` — Validated research batch JSON/TSV candidate importer
- `GET /api/v1/vcf`: whether VCF analysis is on, and what it accepts. It is off unless `FGT_VCF_UPLOAD=1`
- `POST /api/v1/vcf/jobs`, then `PUT .../{id}/files/{fetus|mother|father}`, `POST .../{id}/run`, `GET .../{id}`, `GET .../{id}/report.pdf`, `GET .../{id}/alleles.tsv`, `DELETE .../{id}`: one VCF analysis

## CLI Commands
```bash
fgt triage examples/skeletal_dysplasia.txt --jurisdiction neutral --gene-list genes.tsv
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
python validation/run_comparator_benchmark.py --caches FOLDER   # needs three files that are not in this repository
python validation/compare_readers.py rules tune                 # the rule reader alone, no API key
```
The checks that need outside data name it at the top of each script: `pretest_list_eval.py` (gene list before testing), `whole_path_eval.py` (simulated cases from start to end) and `compare_readers.py` (which AI model reads reports best; the `tune` and `test` steps need your own API key).

See `audit/REQUIREMENTS_MATRIX.md`, `audit/PP4_CALIBRATION_AUDIT.md`, `audit/VALIDATION_REPORT.md`, and `docs/METHODS_AND_MANUSCRIPT_OUTLINE.md`.
