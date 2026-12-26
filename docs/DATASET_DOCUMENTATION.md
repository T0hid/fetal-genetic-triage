# Dataset Documentation (`v0.6.0-rc1`)

See `audit/COHORT_PROVENANCE_AND_SPLIT_AUDIT.md`, `audit/cohort_provenance_audit.json`, `audit/LICENSING_INVENTORY.md`, and `SOURCES.md`.

## Runtime Knowledge Base Datasets (`data/`)
- **HPO (`hp.obo`, `phenotype.hpoa`, `genes_to_disease.txt`):** Release `2026-09-01`. Default runtime uses `ORPHA` rows only; `OMIM` rows disabled unless `FGT_ALLOW_OMIM=1`.
- **Orphanet (`en_product6.xml`, `en_product9_ages.xml`, `en_product9_prev.xml`):** CC BY 4.0; germline causal gene links, onset ages, inheritance modes, and prevalence.
- **GenCC (`gencc_submissions.tsv`) & PanelApp AU (3763) / UK R21 (478):** Gene–disease–MOI validity assertions.
- **Curated Fetal Cohort KB (`fetal_cohort_kb.json`):** Aggregate per-gene prenatal HPO counts derived strictly from the 6 curation studies (zero overlap with the 4 holdout studies; verified by `tests/test_fetal_intel.py`).
- **Developmental Layers (`data/dev/`):**
  - `descartes_fetal_organs.json`: Derived from Cao et al. (*Science* 2020, DOI `10.1126/science.aba7721`, GSE156793; 15 human fetal organs, 72–129 postconception days). Used in ranking only by default.
  - `impc_mgi_embryo.json`: Derived from IMPC Solr + MGI (`HOM_MouseHumanSequence.rpt`, `MGI_GenePheno.rpt`, `VOC_MammalianPhenotype.rpt`), explicitly filtering structural/developmental MP terms and excluding adult behavioral/metabolic noise. Used in ranking only by default.
  - `gnomad_v4_constraint.json`: Derived from gnomAD v4.1 (`LOEUF`, `pLI`, `mis_z`). Strictly ranking only; NEVER enters `PP4`.
  - `pp4_v2_calibration_v3.json`: Post-guardrail nested-LOSO exclusive-interval calibration (`research_use_only: true`).
  - `shortlist_calibration.json`: Margin cutoffs for the VCF case shortlist, with and without parents, from simulated cases built on the solved holdout fetuses. Aggregate values only; made by `validation/whole_path_eval.py calibrate`.
  - `pretest_list_evidence.json`: How often the causal gene was in the gene list, by number of findings. Shown on the page. Made by `validation/pretest_list_eval.py --test`.
  - `variant_evidence.json`: Ratio for each variant pattern, with both sets of counts. Made by `validation/calibrate_variant_evidence.py`.
  - `pp4_v2_calibration.json`: Historical commit `039f986` cumulative-PLR file retained ONLY for reproducible historical comparison (rejected by `assign_pp4_tier()`).

## Validation Datasets (`validation/`)
- `option1_all_prenatal_cases.json`: 982 anonymized literature cases across 10 prenatal-only studies (all with DOIs; zero patient identifiers).
- `option1_holdout_cases.json` + `.sha256`: 456 cases from 4 disjoint holdout studies (105 Diagnostic, 332 Unsolved/Negative, 19 VUS).
- `published_tune.json` & `published_test.json` + `.sha256`: 46 published open-access imaging excerpts for NLP extraction evaluation.
- External phenotype-to-gene cohorts for the shortlist (not bundled): `inputs_manual/external_cases.csv` from https://github.com/huulocmedvnu/prenatal-hpo-ranking (Tran and Tran, DOI `10.1002/pd.70335`, data CC BY 4.0). Graham 2026, Smogavec 2022 and Yao 2026 only; its Fu 2022 cohort overlaps the fitting data and is not used. No genotypes.
- Four healthy families, GRCh37, cut to the exome targets (not bundled): Genome in a Bottle Ashkenazi (HG002, HG003, HG004) and Han Chinese (HG005, HG006, HG007; called as NA24631, NA24694, NA24695), and the 1000 Genomes high-coverage trios from Utah (NA12878, NA12891, NA12892) and Yoruba (NA19240, NA19239, NA19238; folder `technical/working/20140625_high_coverage_trios_broad`). None is a fetus. The installed variant table and cutoffs use all four; in testing, each family gets settings made from the other three.
- ClinVar GRCh37 VCF (not bundled): pathogenic and likely pathogenic variants with two or more stars, placed into the family exomes.

## Prenatal VCF sources
- PAGE (EGA study `EGAS00001001713`) has fetal and parental VCFs under controlled access through the Sanger Data Access Committee (`EGAC00001000205`). None has been obtained. PAGE cases published by Lord et al. 2019 are part of the fitting data, so a PAGE evaluation is independent only after the ranker is rebuilt without them.
