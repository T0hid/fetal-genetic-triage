# Changelog

## Unreleased
- On phones the menu now stays at the top of the screen while the page scrolls, and switching between tools opens the new one at its top.
- The website now has the layout of GSP Severity Studio (side menu, breadcrumb bar, cards and tables) in the colours of algorome.com, with IBM Plex fonts in place of Schibsted Grotesk and Martian Mono. It opens in light mode unless the visitor picks another theme. The PDF report is unchanged.
- PP4 now asks whether the scan findings fit a gene better than the other fetal disease genes. The score is relative to the whole fetal panel, the levels were set against other solved fetal genes, and the top level is "moderate plus" with 3 points instead of "strong" with 4. The second level is "supporting" with 1 point. Fewer fetuses reach a level. Calibration files made before this change are not accepted. See "PP4 levels" in `docs/MODEL_CARD.md`.
- One case file now joins the two halves. A clinician confirms the coded findings once, the file is locked with a SHA-256 digest, and `fgt case` and the VCF page read their findings from it (`--case-file`, `/api/case-file`). Typed findings still work.
- The gene list before testing starts from the PanelApp fetal panels, is ordered for the fetus, and adds strong matches from outside them. It replaces the virtual panel (`--panel` is now `--gene-list`; `virtual_panel` in the referral packet is now `gene_list`). It is given only when exome or genome sequencing is in the test plan.
- With one or two findings, the page warns and names structures the report does not mention.
- A variant's pattern now moves its gene in the final order. Before, variants only filtered. A variant counts as new only when relationships are verified and no parent has reads with the allele.
- A heterozygous call on the only X of a male fetus is no longer reported as supported.
- Each final gene shows its place in the list from before testing and the research PP4 check. Neither changes the order.
- Shortlist cutoffs are now set on simulated cases, separately with and without parents (`validation/whole_path_eval.py`), and the target is 95% instead of 90%, so more cases are deferred. Case results use schema `fetal_case_result_v2`.
- The case PDF shows the first 20 genes instead of every ranked gene. The full list stays on the page and in the result file.
- The rules reader keeps "mild" when words stand between it and ventriculomegaly ("mild unilateral ventriculomegaly"). It was read as plain ventriculomegaly, which led to exome being advised.
- AI reading asks for answers in a fixed format, refuses answers that were cut off, and has a new suggested model pair with a script to check it (`validation/compare_readers.py`).
- Added the VCF case workflow (`fgt case`, `/api/v1/vcf`, `/static/cases.html`, PDF): local VEP annotation, filtering, inheritance, automatic candidate genes, ranking with the same fetus's findings, and a calibrated shortlist or a deferral. Not yet run on a prenatal VCF.
- VCF analysis on the website takes uploads. Each analysis has an unguessable id, uploads are deleted when the run ends, and results are deleted after 2 hours. It is off by default and can require an access code. `scripts/setup_vcf.sh` sets it up on a server.
- Simplified the website: one menu with three tools, shorter forms, results first and technical detail in closed sections. `/static/pp4.html` now opens the gene check on the home page. The invented example reports are no longer offered on these pages.
- Removed the research-use notice from the pages, PDFs and command line output, at the project owner's request. The API keeps its `disclaimer` and `research_use_only` fields. The software is still not clinically validated.
- Removed the VCF option of the batch importer. It read only the first sample and first alternate allele, labelled every phased genotype as cis, and needed gene names already in the file.
- An empty candidate list no longer falls back to ranking all genes, and gene text without a usable symbol is an error.
- PanelApp genes listed as both monoallelic and biallelic now keep both modes. They were recorded as recessive only, which changes PP4 eligibility for 8 genes when a dominant mode is supplied.

## v0.6.0-rc1 (2026-12-26) — Research Release Candidate (Full Statistical, Safety & Engineering Audit)
- **Safety Hold (Req 02):** Enforced `research_use_only=True` and `clinical_use_allowed=False` across Python, CLI, API, UI, and PDFs; suppressed automatic VUS upgrades; added explicit `evidence_status` taxonomy; removed unsupported clinical/compliance claims.
- **PP4 Recalibration (Reqs 04–07, 12):** Replaced deprecated cumulative-PLR i.i.d. calibration with post-guardrail nested-LOSO exclusive-interval + PAV monotone local LR calibration (`data/dev/pp4_v2_calibration_v3.json`) with fetus-clustered and gene-clustered bootstrap; defaulted `PP4` to `human_clinical_only` (Descartes/MGI in ranking only).
- **Eligibility, Locus Cap & Parser (Reqs 08–10):** Added gene–disease–MOI eligibility verification; removed `enforce_clingen_validity=False` API/PDF bypass; implemented strict full-input per-allele `parse_acmg_codes()` and Biesecker 2024 `PP1 + PP4 <= +5` locus cap (`compute_locus_accounting`); prohibited inferring `PP1` from undifferentiated `existing_non_pp4_points`.
- **Ablations, Skeletal Adapter & Comparators (Reqs 11–17):** Added leak-free paired ablation suite (`validation/run_paired_ablations.py`), optional disabled-by-default Zhang et al. skeletal/limb atlas adapter (`src/fgt/skeletal_atlas.py`), and fair holdout comparator suite (`validation/run_comparator_benchmark.py`) with bytecode-verified Exomiser 15.1.0 rules and matched-operating-point metrics.
- **Config, Concurrency, Interop, Jurisdictions & Shadow Mode (Reqs 18–23):** Aligned default `ORPHA` everywhere with explicit `FGT_ALLOW_OMIM=1` gate; removed shared mutable `use_fetal_prior` and added pre-warmed `/readyz`; added JSON/TSV/VCF research importer (`src/fgt/interop.py`), pluggable jurisdiction modules (`neutral`, `au_msac1793`, `uk_nhs_r21`, `us_smfm_acmg`), and default-off governed shadow-mode harness (`src/fgt/shadow.py`).
- **Hygiene & Reproducibility (Reqs 24–26):** Restored missing `validation/` and `docs/` files, added SHA-256 verification/packaging scripts, CI workflow, licensing inventory, model/dataset cards, and prior-art/IP record.

## v0.5.1 (2026-12-25, commit `039f986`)
- Historical reference release: unified Stage 1 & Stage 2 web UI, initial FetalPP4 v2 cumulative calibration.
