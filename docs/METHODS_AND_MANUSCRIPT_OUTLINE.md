# Methods Report & Manuscript-Ready Outline (Requirement 25)

## Recommended Manuscript Title
**Exclusive-Interval Calibration and Negative-Sample Safety Auditing of Prenatal Phenotype Specificity (`PP4`) and Gene Prioritization Across Official Clinical Exome Tools**

## Target Journals (Prioritized)
1. ***Prenatal Diagnosis*** — strongest immediate translational fit (Stage 1 + Stage 2 prenatal safety audit + exclusive-interval recalibration).
2. ***Genetics in Medicine*** — strong fit once real VCF-filtered VUS controls from ≥1 clinical prenatal cohort (e.g., PreGen) are added alongside the 4-study holdout.

## Core Thesis (Evidence-Aligned)
Lead with the **clinical safety problem**: postnatal phenotype prioritizers (`Exomiser 15.1.0`, `LIRICAL v2.4.2`) and naive cumulative-PLR calibration (`039f986`) generate excessive false `PP4` flags on unsolved prenatal referrals and award positive points to score intervals whose true exclusive LR is `< 1.0`. Rebuilding calibration with **exclusive-interval LRs, fetus-clustered uncertainty, human-clinical-only default features for `PP4`, gene–disease–MOI eligibility, and the Biesecker 2024 `PP1+PP4 <= +5` cap** cuts unsolved-fetus alert rates by 4–8× at matched 30% sensitivity while preserving transparent, auditable failure boundaries.

## Manuscript Outline (Earned Emphasis Only)
1. **Introduction:** High stakes of prenatal VUS reclassification; failure of postnatal tools on sparse, evolving fetal ultrasound phenotypes; why cumulative-PLR calibration misleads exclusive ACMG tier assignment.
2. **Methods:**
   - 10-study prenatal-only corpus (`n = 386` curation / `383` with present HPOs across 6 studies; frozen 4-study external holdout `n = 105` diagnostic + `332` unsolved + `1,050` wrong-gene controls; exact reconciliation of all exclusions in `audit/COHORT_PROVENANCE_AND_SPLIT_AUDIT.md`).
   - Strict separation of Target A (exploratory gene ranking), Target B (locus phenotype specificity `PP4`), and Target C (variant pathogenicity).
   - Nested 6-study LOSO leak-free training & calibration (`exclusive_interval_cluster_bootstrap` + PAV monotone local LR + gene-cluster & study-level sensitivity).
   - Bytecode-verified official Java comparators (`Exomiser 15.1.0` hiPHIVE & Phenix, `LIRICAL v2.4.2`, `Phen2Gene`, `Phrank`) evaluated at native cutoffs, legacy `>=0.60`, and matched-sensitivity / matched-alert operating points.
3. **Results:**
   - **Result 1 (Calibration Audit):** Cumulative vs exclusive LR failure (`0.617` Supporting, `2.675` Moderate) and threshold-selection optimism on `Strong` (`18.87` → `16.27` on fresh deterministic draw); post-guardrail nested-LOSO exclusive recalibration (`2.79 / 5.47 / 25.36` for OMIM-free `human_clinical_only`).
   - **Result 2 (Paired Ablations — Honest Biological Emphasis):** Fetal cohort EB LR drives seen-gene MRR (`+0.10`); MGI developmental structural morphology (`+3.7%` ORPHA / `+2.5%` Plug-in unseen Top-10) and IMPC lethality + gnomAD constraint (`+3.1%` ORPHA unseen Top-10) improve **exploratory ranking of unseen genes**, whereas adding Descartes/MGI to `PP4` degrades `PP4` tier separability (causing `Supporting` to be withheld) — justifying **ranking-only default** for developmental biology layers.
   - **Result 3 (Matched Comparator Safety Audit):** At matched 30% sensitivity, unsolved-5 pair alert rate drops from `7.77%` (Exomiser hiPHIVE) / `4.88%` (Phenix) / `3.86%` (LIRICAL) / `2.23%` (Phrank) to `1.81%` (OMIM-free `human_only`) and `0.90%` (Plug-in `human_only`). At `PP4_Strong`, unsolved fetuses flagged drops from `25.3%` (Exomiser `>=0.70`) and `19.9%` (LIRICAL Strong) to `3.0%–3.9%`.
   - **Result 4 (Honest Failure Modes):** Competing wrong-gene `PP4_Strong` ceiling (`PLR 5.9–7.0 < 18.7` across all tools), gene-cluster sensitivity (`gene_lo95 = 16.95 < 18.70`), and skeletal/axial atlas gaps.
4. **Discussion & Clinical Governance:** Why automatic VUS upgrades must remain withheld until prospective shadow-mode validation (`docs/SHADOW_STUDY_PROTOCOL.md`) on real VCF-filtered VUSs with blinded scientist adjudication.
