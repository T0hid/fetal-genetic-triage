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
  4. The VCF case workflow (`src/fgt/case/`) has been tested on simulated cases only, not on a prenatal VCF.
  5. The rules reader misses half or more of the findings in published reports (recall 0.51 on the tuning reports, 0.37 on the test reports). A clinician must check the coded findings.
  6. Descartes lacks dedicated fetal bone/cartilage tissues (proxies skeletal/limb HPOs to `Muscle`).

## Gene list before testing
- **Rule:** all green genes of the PanelApp fetal anomaly panels (Australia and UK, 1,938 genes), ordered for the fetus, plus genes outside the panels that rank in the first 50 of all genes. The number 50 was picked on the 383 fitting-study fetuses, where it added one causal gene.
- **Independent check** on 210 solved fetuses from seven studies never used to fit the ranker (`results/gene_list_before_testing.json`):

| | Causal gene in the list | In the first 10 | In the first 25 |
|---|---|---|---|
| Previous virtual panel (median 371 to 373 genes) | 121 | 39 | 54 |
| Fixed PanelApp panel, no order | 202 | | |
| New list | 202 | 59 | 77 |

- The new list holds no more causal genes than the fixed panel. What it adds is the order.
- With one finding the causal gene was in the first 10 in 10 of 53 fetuses, with two in 13 of 46, with three or more in 36 of 111.
- PanelApp curators read published prenatal studies, probably including some of these, so the 202 is optimistic.

## Final order: findings plus variant pattern
- **Rule:** `final score = findings score + 0.75 x ln(P(pattern | causal gene) / P(pattern | other candidate))`. A pattern is where the variant came from and whether it is predicted to stop the gene. Counts are in `data/dev/variant_evidence.json`: 306 published solved fetuses with ACMG codes, and the candidate genes of four healthy families.
- **Why not the full ratio:** with the table from one family and the full ratio, the causal gene was first less often than without any variant evidence (35% against 39%), because one healthy child carries a new gene-stopping variant in *RYR2*. Families differ in how many new or doubtful variants they carry. The share was then picked on the holdout studies (`results/whole_path_choose.json`); 0.5 and 0.75 were nearly equal.
- PP4 uses the findings only. It is shown beside each gene and is not in the sum.

## Whole path on simulated cases
No accessible prenatal exome comes with its scan findings, so each case joins a published solved fetus, a ClinVar pathogenic variant in its gene, and the exome of a healthy family (`validation/whole_path_eval.py`). For each family, the variant table and cutoffs come from the other three families and the holdout studies. The fetuses are 101 (sons) or 99 (daughters) of 106 from three later studies: Graham 2026, Smogavec 2022, Yao 2026. The rest have no usable ClinVar variant, or an X-linked variant from the mother that would not affect a daughter.

Change from findings alone to findings plus variant pattern, both parents sequenced:

| Family | Candidate genes | Ranked first | In first 3 | In first 10 | Shortlist given | Causal gene on it | On it, or deferred |
|---|---|---|---|---|---|---|---|
| Ashkenazi (HG002) | 159 | 50% to 51% | 69% to 86% | 88% to 89% | 45% | 92% | 96% |
| Han Chinese (HG005) | 409 | 39% to 39% | 62% to 84% | 78% to 89% | 83% | 89% | 91% |
| European, Utah (NA12878) | 147 | 35% to 34% | 62% to 62% | 83% to 85% | 48% | 91% | 95% |
| Yoruba (NA19240) | 167 | 35% to 76% | 65% to 84% | 85% to 92% | 38% | 100% | 100% |
| **Mean, both parents** | | 40% to 50% | 64% to 79% | 84% to 88% | 54% | 93% | 96% |
| **Mean, fetus only** | | 49% to 60% | 73% to 77% | 89% to 92% | 58% | 95% | 96% |

- The filters kept the causal gene in 98% of cases with both parents and 97% without.
- **These figures are optimistic.** Causal variants were chosen because ClinVar already calls them pathogenic. Where a paper did not say how the variant was inherited, that was drawn at the rate seen in the fitting studies, the same studies the variant table comes from. Copy number changes, sequencing errors at the causal site and unsolved fetuses are not in the test.
- Four families are few, and results differ between them. Their DNA came from cell lines, which carry more new variants than fetal samples should.

## Shortlist calibration (VCF case workflow)
- **Rule:** split conformal on the final score margin between the leading gene and the causal gene, separately with and without both parents. One unit is one solved fetus; its simulated runs share its weight. A set above 10 genes is deferred.
- **Cutoffs:** 3.6553 with both parents, 2.9006 without, from 102 holdout fetuses in four families (`data/dev/shortlist_calibration.json`). These studies are no longer untouched evaluation data for the shortlist.
- **Target:** 0.95. It was 0.90 at first. On the later studies that gave 87% with both parents and 91% without, listed or deferred. The target was then raised because a missed gene costs more than a deferral and the study plan asks for 95%. The price is more deferrals: 46% of cases with both parents instead of 19%. The later studies were therefore seen once before the final setting.
- **Choice of rule:** on 383 fitting-study fetuses, margin and absolute score behaved alike. The margin was kept because it always returns at least the leading gene.
- **Findings alone are not enough.** Ranking all catalogue genes from the findings of the later studies never gave a set of 10 genes or fewer. A shortlist depends on the variants.
