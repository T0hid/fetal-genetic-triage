# Test Pathway & Clinical Guideline Provenance (`docs/test_pathway.md`)

- **Verified Date:** 2026-12-26
- **Evidence Table:** `src/fgt/resources/test_pathway_evidence.json` (every pooled yield carries a primary publication DOI; verified by `tests/test_pathway.py::test_every_estimate_has_a_logged_source_with_doi`).
- **Jurisdiction Modules:** `src/fgt/jurisdictions/__init__.py` (see `docs/JURISDICTION_RULES.md`).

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
