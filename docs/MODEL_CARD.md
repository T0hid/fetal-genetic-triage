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
  4. Descartes lacks dedicated fetal bone/cartilage tissues (proxies skeletal/limb HPOs to `Muscle`).
