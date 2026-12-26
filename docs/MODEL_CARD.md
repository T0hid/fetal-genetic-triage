# Model Card — Fetal Genetic Triage & FetalPP4 v2 (`v0.6.0-rc1`)

- **Intended Use:** **Research use only** — exploratory prenatal phenotype extraction, candidate gene ranking, reverse-phenotyping scan cue generation, and safeguarded research `PP4` calibration auditing.
- **Out-of-Scope / Prohibited Use:** Direct clinical patient care, automated VUS-to-LP/P reclassification, pregnancy termination/management decisions without accredited clinical genetics curation, or bypassing gene–disease–inheritance validity checks.
- **Default Configuration:** OMIM-free (`FGT_SOURCES=ORPHA`), jurisdiction-neutral (`FGT_JURISDICTION=neutral`), rules-only local extraction (`FGT_LLM_URL` unset), `pp4_feature_scope="human_clinical_only"`, `enable_skeletal_atlas=False`, `clinical_use_allowed=False`.
- **Training Data:** 6 published prenatal exome studies (`n = 383` diagnostic cases with present HPOs; `Fu 2022` 58.8%, `Jiang 2026` 20.5%, `Sparks 2020`, `Qin 2023`, `Lord 2019`, `Vora 2017`) + open databases (HPO 2026-09-01, Orphanet, GenCC, PanelApp AU/UK, Descartes GSE156793, MGI/IMPC, gnomAD v4.1).
- **Evaluation Data:** Frozen 4-study external holdout (`n = 105` diagnostic [54 seen / 51 unseen], `332` unsolved fetuses, `1,050` competing wrong-gene pairs).
- **Key Known Limitations:**
  1. Retrospective literature cohorts carry diagnostic circularity and spectrum bias (`Fu 2022` dominance; 0% GA in curation; <1% explicit absent HPOs).
  2. Gene-clustered `PP4_Strong` `lo95` (`16.95`) falls slightly below `18.70` due to recurrent skeletal/cardiac genes (`FGFR3`, `COL1A1`), and competing wrong-gene `PP4_Strong` PLR on holdout is `5.9–7.0` (`< 18.7`).
  3. Unsolved-fetus negative controls use simulated PanelApp gene draws rather than real VCF-filtered rare VUSs.
  4. The VCF case workflow (`src/fgt/case/`) has not been run on a prenatal VCF. Call reading, inheritance assessment, end-to-end recovery and deferral burden are unmeasured.
  5. Descartes lacks dedicated fetal bone/cartilage tissues (proxies skeletal/limb HPOs to `Muscle`).

## Shortlist calibration (VCF case workflow)
- **Rule:** split conformal on the score margin between the leading gene and the lowest-scoring causal gene. The cutoff is the `ceil((n + 1) x 0.90)`-th smallest margin; ties are kept. One unit is one solved fetus. Target coverage (0.90) and review limit (10 genes) were set before the results were seen.
- **Calibration:** 104 solved fetuses from the four holdout studies, cutoff `5.1621` (`data/dev/shortlist_calibration.json`). These studies are no longer untouched evaluation data for the shortlist.
- **Choice of rule:** on 383 fitting-study fetuses, each scored without its own study in the cohort layer, margin and absolute score behaved alike (346 and 351 covered). The ranking weights had seen these fetuses, so the figures are optimistic. The margin was kept because it always returns at least the leading gene.
- **Later cohorts, phenotype only, all catalogue genes ranked:**

| Cohort | Fetuses | Causal gene inside the cutoff | Top 1 | Top 5 | Top 10 | Median set size |
|---|---|---|---|---|---|---|
| Graham et al. 2026 | 39 | 35 | 5 | 17 | 20 | 1,425 |
| Smogavec et al. 2022 | 31 | 30 | 0 | 7 | 8 | 2,225 |
| Yao et al. 2026 (findings include fetal MRI) | 36 | 36 | 3 | 4 | 5 | 2,301 |

- **What this means:** scan findings alone never gave a set of 10 genes or fewer. A shortlist depends on the VCF leaving few candidates, and larger lists will be deferred.
- **Limits:** all fetuses here are solved and published, HPO and gene databases are newer than the cases and may include them, and loss of the causal gene during filtering is not measured.
