# Prior-Art, Literature, and Internal IP Disclosure Record (Requirement 25)

- **Search & Verification Date:** 2026-12-26
- **Disclaimer:** Technical prior-art comparison only — **NOT a legal patentability or freedom-to-operate (FTO) opinion.** All IP decisions require review by qualified patent counsel / institutional tech-transfer offices. No patent filings or external disclosures have been initiated.

---

## 1. Verified Prior-Art & Literature Comparison

| System / Reference | Verified Identifier / Source | Domain & Core Mechanism | Technical Overlap with This Project | Key Technical Distinctions & Caveats |
|---|---|---|---|---|
| **Aminbeidokhti et al. (2026)** | *Genome Medicine* 2026, DOI `10.1186/s13073-026-01817-5` (verified via search) | Genome sequencing of 118 families with recurrent euploid pregnancy loss (RPL); integrates prenatal/developmental annotations, embryonic lethality, fetal expression, constraint | Uses developmental essentiality/fetal scRNA/constraint for prenatal/reproductive variant interpretation | RPL cohort largely lacks major structural fetal anomalies; does not calibrate exclusive-interval ACMG `PP4` or audit unsolved structural-anomaly exomes |
| **Schilder et al. (2026)** | *Genome Medicine* 18:2 (2026), DOI `10.1186/s13073-026-01692-0` (verified) | Maps HPO terms to whole-body developmental single-cell atlases (including Descartes) for cell-type contextualization of rare diseases | Maps HPO → Descartes fetal single-cell expression | Broad rare-disease/therapeutic contextualization; not a prenatal ultrasound triage or `PP4` calibration engine |
| **STIGMA** | Published scRNA-seq congenital anomaly gene prioritization tool (verified via NIH/PMC search) | ML over embryonic/fetal single-cell temporal dynamics (mouse limb & human fetal heart) for congenital limb/heart defects | Single-cell developmental prioritization for structural birth defects | Focused on gene discovery / variant prioritization in limb/CHD cohorts; does not implement two-stage referral triage or exclusive-interval `PP4` |
| **Dawes / Cacheiro / Smedley** | Cross-species IMPC embryonic lethality & prenatal genomics studies (verified via NIH/PMC search) | Integrates IMPC knockout mouse lethality/embryo morphology with OMIM/HPO to identify human embryonic lethal / prenatal genes | Uses IMPC/MGI developmental lethality & morphology for prenatal gene prioritization | Demonstrated in this repo's ablations that MGI structural morphology boosts unseen-gene ranking, but shuffled MGI retains AUROC 0.706 so it is kept out of default `PP4` |
| **Exomiser `15.1.0`** | Official JAR `exomiser-rest-prioritiser-15.1.0.jar` (`hiPHIVE` + `Phenix`); bytecode-verified `Acmg2015EvidenceAssigner.assignPP4` | Cross-species phenotype-driven variant prioritizer + native ACMG assignment (`>=0.51` Supp, `>=0.70` Mod) | Direct post-sequencing comparator | Native postnatal thresholds flag 70.8% (`>=0.51`) / 25.3% (`>=0.70`) of unsolved prenatal fetuses (vs 3.0%–3.9% for recalibrated `PP4_Strong` at comparable sensitivity) |
| **LIRICAL `v2.4.2`** | Robinson et al., *AJHG* 2020 (`10.1016/j.ajhg.2020.06.021`); official `lirical-cli-2.4.2.jar` | Bayesian phenotype likelihood ratios across HPO + OMIM/Orphanet | Direct LR methodology precedent & comparator | Postnatal frequencies without gestational-age detectability or prenatal cohort EB shrinkage; 3.86% alert rate at 30% sens vs 0.90%–1.81% here |
| **Berrylyzer** | Preprint (medRxiv, 2026; verified via search) | Agentic modular scoring workflow for prenatal genetic diagnosis variant prioritization | Prenatal variant prioritization & stepwise scoring | Agentic LLM workflow; distinct from deterministic exclusive-interval Bayesian `PP4` calibration & negative-sample audit |
| **DeepBD** | Li et al. (arXiv, 2026; verified via search) | Grounded agentic workflow for variant prioritization of genetic birth defects | Fetal/infant birth defect variant interpretation | LLM-orchestrated specialist modules; distinct from transparent OMIM-free Bayesian calibration & locus-cap accounting |
| **SHEPHERD** | Alsentzer et al. (Zitnik Lab; verified via NIH/Harvard search) | Few-shot deep learning over biomedical knowledge graphs for rare disease gene discovery | Phenotype-driven causal gene prioritization | General rare-disease GNN; not prenatal-ultrasound-calibrated or `PP4` interval-calibrated |
| **CAVaLRi** | Published LR framework (verified via NIH/GitHub search) | Clinical assessment of variants by combining phenotype, variant impact, and segregation LRs | Quantitative Bayesian LR integration | General germline LR framework; not prenatal gestational-age-aware or audited on unsolved prenatal exomes |
| **Sonio (Detect / Suspect / Expert)** | Commercial prenatal ultrasound AI (`sonio.ai`; Stirnemann et al. *UOG* 2023 `10.1002/uog.26242`) | Prenatal ultrasound image quality, anomaly detection, and next-finding decision support (`Sonio Expert`) | Next-finding ultrasound cueing (`NextLook`) overlaps conceptually with `Sonio Expert` — **must NOT claim novelty for next-finding suggestion** | Sonio focuses on ultrasound imaging & syndrome lookup; does not implement post-sequencing `PP4` exclusive-interval calibration or ACMG locus accounting |
| **`WO2026241449A1`** | **INACCESSIBLE / NOT FOUND** in public Google Patents / web index as of 2026-12-26 | Listed in review prompt; could not retrieve patent text, claims, applicant, or filing date via public search | Unknown — **cannot assess overlap or FTO** | Flagged as inaccessible source requiring direct WIPO PATENTSCOPE / patent attorney lookup |
| **`WO2020086433A1`** | **INACCESSIBLE / NOT FOUND** in public Google Patents / web index as of 2026-12-26 | Listed in review prompt; could not retrieve patent text, claims, applicant, or filing date via public search | Unknown — **cannot assess overlap or FTO** | Flagged as inaccessible source requiring direct WIPO PATENTSCOPE / patent attorney lookup |

---

## 2. Claims Explicitly Avoided
- Do **NOT** claim "first AI for prenatal genetic diagnosis", "first to suggest next ultrasound findings" (prior art: Sonio Expert, Stirnemann 2023), "first to combine fetal scRNA/IMPC/constraint with HPO" (prior art: Aminbeidokhti 2026, Schilder 2026, STIGMA, Cacheiro/Dawes), or "clinically validated / ClinGen-compliant".
- Do **NOT** make patentability or freedom-to-operate assertions.

## 3. Internal Disclosure Timeline (For Authorized Legal / Tech-Transfer Review Only)

| Date | Event | Public Disclosure Status |
|---|---|---|
| 2026-11-20 to 2026-12-23 | Internal prototype development (Stage 1 triage, Option 1 fetal KB, Stage 2 multimodal engine) | Private local development |
| 2026-12-25 (`547345c` → `039f986`) | Public GitHub repository `https://github.com/T0hid/fetal-genetic-triage` pushed (5 commits) | **PUBLIC DISCLOSURE** (affects absolute-novelty jurisdictions; grace-period rules vary by country — consult patent counsel) |
| 2026-12-26 (`v0.6.0-rc1` local) | Research-use safety hold, exclusive-interval PP4 recalibration, nested-LOSO ablations, jurisdiction & shadow modules | Local uncommitted working changes (not pushed/published) |
