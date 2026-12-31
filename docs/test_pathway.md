# Test Pathway & Clinical Guideline Provenance (`docs/test_pathway.md`)

- **Verified Date:** 2026-12-26
- **Evidence Table:** `src/fgt/resources/test_pathway_evidence.json` (every pooled yield carries a primary publication DOI; verified by `tests/test_pathway.py::test_every_estimate_has_a_logged_source_with_doi`).
- **Jurisdiction Modules:** `src/fgt/jurisdictions/__init__.py` (see `docs/JURISDICTION_RULES.md`).

## Soft markers (added 31 December 2026)
- **List:** HPO's soft markers, the RANZCOG C-Obs 35 list (p.28), and the markers in SMFM Consult 57 (`10.1016/j.ajog.2021.06.079`) that HPO files elsewhere. A stomach that is not seen is left out, because it can mean oesophageal atresia. The PP4 safeguard keeps the HPO list it was calibrated with.
- **One or several soft markers, nothing else:** exome is not suggested. Microarray over karyotype: 78 of 3,633 for one marker, 22 of 639 for several (Mastromoro 2022, `10.3390/diagnostics12030575`). Exome: no single-gene cause in 14 fetuses at one centre, 7 of them with increased nuchal translucency (Zeng 2025, `10.1186/s40246-025-00745-6`). That is too few for a figure, so the answer follows the guidelines.
- **Short femur or humerus, alone or with other soft markers:** the answer is Maybe. Zeng 2025 found a single-gene cause in 8 of 40 fetuses with only a short femur, but these had been referred for exome. Under the 1st centile the bone counts as a skeletal finding. The 1st centile comes from the draft MSAC 1793 item and is for clinical review.
- **Isolated mild ventriculomegaly** keeps its own evidence (Fu 2026).

## Chromosome rates of single findings (added 31 December 2026)
| Finding | Count | Source | Caution |
|---|---|---|---|
| Holoprosencephaly | 51 of 127 | Karaman 2021, `10.26650/IUITFD.2020.0071` | Trisomy 13, trisomy 18 and triploidy; one centre; not split by isolated cases |
| Omphalocele alone | 1 of 12 | Nitzsche 2021, `10.1038/s41598-021-88245-0` | One centre, very small |
| Omphalocele with other findings | 15 of 22 | Nitzsche 2021 | One centre, small |
| Duodenal atresia | 28 of 132 | Meng 2022, `10.1186/s12884-022-04401-y` | One centre; a second found 10 of 43 (Wu 2022, `10.3389/fped.2022.918130`) |

These rates are in fetuses who had an invasive test, and none is adjusted for a NIPT result.

## Guideline Alignment Summary
1. **Australia — RANZCOG C-Obs 35 v3.0 (approved October 2024):**
   - Professional clinical guidance for screening and diagnosis of fetal structural anomalies and chromosome conditions.
   - Stepwise evaluation: rapid aneuploidy testing (QF-PCR / FISH) + chromosomal microarray (CMA), with prenatal exome/genome sequencing considered when standard testing is normal and a monogenic cause is suspected.
2. **Australia — MSAC Application 1793 (*Diagnostic genomic testing for fetal anomalies*):**
   - Ratified PICO Confirmation (April 2025 PASC meeting): proposed MBS items `AAAA` (trio) and `BBBB` (singleton).
   - **Public Summary Document (30 July 2026): DEFERRED.** MSAC acknowledged clinical need but deferred funding pending stronger clinical utility, turnaround-time, and downstream management evidence. Therefore MSAC 1793 is a **deferred policy proposal, NOT an active funded item**.
3. **United Kingdom — NHS National Genomic Test Directory R21:**
   - Rapid prenatal exome sequencing for fetal anomalies with a likely monogenic cause after normal QF-PCR/CMA, subject to NHS Clinical Genetics MDT review.
4. **United States — ACMG (Monaghan et al., *Genet Med* 2020) & SMFM / ISPD (2022):**
   - Professional clinical guidance recommending prenatal ES/GS consideration for `>= 1` major structural fetal anomaly or non-immune hydrops when karyotype/CMA is uninformative, with mandatory pre/post-test counseling. Distinct from US payer coverage.
5. **International Neutral Core (`neutral` default):**
   - Applies Mellis et al. (2022, *Prenat Diagn* `10.1002/pd.6115`) group yields and `test_pathway_evidence.json` without country-specific reimbursement claims.
