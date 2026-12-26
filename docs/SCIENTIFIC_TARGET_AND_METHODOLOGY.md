# Scientific Target Definition, Bias Audit, and Statistical Methodology (Requirement 05)

- **Document Version:** 1.0 (2026-12-26)
- **Applies To:** `fetal-genetic-triage` / `FetalPP4 v2`

---

## 1. Separation of Three Distinct Scientific Targets

A core methodological failure of prior prenatal phenotype scoring systems—including the baseline `039f986` release of `FetalPP4 v2`—is conflating three distinct statistical estimation problems:

| Target | Formal Quantity | What It Supports | What It Does **NOT** Support |
|---|---|---|---|
| **Target A: Causal-Gene Discrimination (Ranking)** | Ranking probability / score ordering $S(g, Q)$ across a candidate gene pool $\mathcal{G}$ given prenatal phenotype $Q$ | Prioritizing genes/VUSs for scientist review and reverse-phenotyping scan cues | Assigning quantitative ACMG `PP4` evidence points or reclassifying a VUS |
| **Target B: Locus Phenotype Specificity (`PP4`)** | Interval-specific likelihood ratio $LR(B) = \frac{P(S(g,Q) \in B \mid \text{causal established } (g, d, \text{MOI}))}{P(S(g,Q) \in B \mid \text{non-causal established } (g', d', \text{MOI}'))}$ | Quantifying *phenotype specificity for an established gene–disease–inheritance relationship* under Biesecker et al. (*AJHG* 2024, `10.1016/j.ajhg.2023.11.009`), capped within `PP1 + PP4 <= +5` points | Standalone variant pathogenicity classification, novel-gene `PP4`, or bypassing disease/MOI matching |
| **Target C: Variant Pathogenicity Classification** | Posterior probability $P(\text{variant pathogenic} \mid \text{molecular, population, segregation, phenotype evidence})$ | Clinical reporting only after accredited molecular + segregation + phenotype integration | Automated reclassification from phenotype scores alone or unverified `existing_non_pp4_points` |

### What the Available Retrospective Literature Design Actually Estimates
- **Positive sampling scheme (`n = 383/386` curation, `n = 105` holdout):** Published monogenic diagnostic cases from 10 prenatal exome cohorts. Each positive observation is a `(fetus_phenotype, causal_gene)` pair.
- **Negative sampling schemes:**
  1. *Simulated PanelApp decoys in solved fetuses* (10 random PanelApp Fetal Green genes + 5 wrong solved genes per curation fetus): Estimates **within-fetus causal-vs-incidental gene discrimination**, NOT variant-level benign-vs-pathogenic classification.
  2. *Competing wrong genes from other solved fetuses* (`1,050` pairs in holdout): Estimates **gene specificity among severe syndromic fetuses** (hardest negative control for cross-gene bleed).
  3. *Incidental PanelApp genes in unsolved prenatal exomes* (`332` unsolved fetuses × 5 genes = `1,660` pairs): Estimates **alert burden on unsolved referrals under simulated uniform panel draws**, NOT confirmed benign variant FPR (unsolved fetuses contain an unknown fraction of missed genetic diagnoses, and uniform panel draws do not mirror real VCF rare-VUS gene-length distributions).

**Scope Restriction Adopted in This Release:**
Because the available datasets lack blinded prospective variant-level adjudication and real VCF-derived benign/VUS controls across all cohorts, **this repository restricts all outputs to Research Use Only**:
- Exploratory gene ranking (`Target A`) is supported and benchmarked.
- `PP4` calibration (`Target B`) is rebuilt with interval-specific LRs, fetus-clustered uncertainty, and strict guardrails as a **research calibration output**—automatic clinical VUS upgrades (`Target C`) remain **withheld** until prospective variant-level validation and clinical governance sign-off are completed.

---

## 2. Systematic Bias and Confounding Audit

| Bias / Confounder | Mechanism in Prenatal Literature Cohorts | Direction of Distortion | Mitigation in This Release |
|---|---|---|---|
| **Ascertainment & Spectrum Bias** | Published pES cohorts (`Fu 2022`, `Jiang 2026`, `Sparks 2020`) over-represent severe, multisystem, skeletal, and hydrops cases (`Fu 2022` = 58.8% of curation). | Inflates apparent sensitivity and LR on classic syndromic phenotypes; degrades performance on isolated/mild anomalies. | Stratified reporting by study, organ system, isolated vs. multisystem, and nonspecific/soft-marker withholding guardrail. |
| **Phenotype-Based Diagnostic Circularity (`PP4` Reuse)** | Original cohort labs frequently used the prenatal ultrasound phenotype itself to prioritize and classify the causal variant (sometimes invoking human `PP4` to reach LP/P). | Overestimates positive phenotype scores relative to an unbiased diagnostic gold standard. | Disclosed as an irreducible retrospective limitation; `parse_acmg_codes()` strips human `PP4` when parsing ACMG strings to prevent double-counting; prospective blinded shadow protocol (`src/fgt/shadow.py`) required for unbiased clinical validation. |
| **Prevalence & Diagnostic Yield Heterogeneity** | Prior probability of a monogenic cause varies from <5% (isolated mild VM / soft markers) to >50% (skeletal dysplasias / multisystem). | A fixed LR yields wildly different posterior probabilities depending on referral yield; Tavtigian prior `0.10` is a variant-level convention, not universal across referral strata. | Explicit separation of Stage 1 referral yield (Mellis 2022) from Stage 2 phenotype specificity; nonspecific/low-yield patterns withhold `PP4`. |
| **Partial Penetrance & Gestational-Age Evolution** | Many syndromic features are absent or sonographically undetectable before 20–24 weeks; `ga_weeks` is 0% populated in curation and `absent` HPOs are <1%. | Retrospective cohorts cannot validate GA-aware absence penalties; false reassurance if unassessable features are penalized. | Absence before expected GA visibility is never penalized; GA visibility audit explicitly labeled as an unvalidated clinical heuristic where retrospective `absent` data are absent. |
| **Gene–Disease–MOI Conflation** | Checking only whether a gene is `GenCC Definitive/Strong` or `PanelApp Green` ignores whether the disease phenotype and inheritance mode (AD vs. AR vs. XL) match the candidate variant. | Assigns inappropriate `PP4` to heterozygous variants in AR-only genes or unrelated allelic disorders. | Eligibility requires gene, disease, and compatible mode-of-inheritance verification (conservative withholding on mismatch or missing MOI). |
| **Correlated Evidence (`PP1+PP4` & Biological Priors)** | (a) `PP1` co-segregation and `PP4` phenotype specificity share locus-level evidence (Biesecker 2024 `+5` combined cap). (b) `gnomAD LOEUF/mis_z` and `IMPC` lethality correlate with `PVS1`/`PM2`/`PP2`. (c) `MGI` structural KO and `Descartes` fetal scRNA may correlate with gene pleiotropy/annotation density (observed shuffled MGI AUROC = 0.706!). | Double-counting inflates ACMG points and causes false-positive upgrades on constrained/pleiotropic genes. | (a) Explicit `pp1_points` tracking and combined `PP1+PP4 <= +5` cap. (b) Global gene priors strictly excluded from `PP4`. (c) Biological layers (`Descartes`, `MGI`) explicitly ablated against human-only clinical phenotype models and defaulted to **ranking only** unless validated for `PP4`. |
| **Candidate-Pool Selection & Gene-Length Bias** | Uniform sampling from PanelApp excludes real VCF mutation-rate enrichment in large genes (`TTN`, `PKHD1`, `COL*`, `RYR1`, `USH2A`). | Underestimates real-world false-flag burden on clinical exomes. | Documented explicitly; benchmark runner supports variable candidate burdens and real VCF-filtered candidate imports (`src/fgt/interop.py`). |
| **Clustered Observations (Fetus, Gene, Study)** | Multiple negative candidates per fetus (14–15 pairs/fetus), recurrent genes (`FGFR3` n=31, `COL1A1` n=24), and only 6 studies (`Fu 2022` = 59%). | Naive i.i.d. binomial CIs are too narrow and overstate statistical confidence in tier cutoffs. | Fetus-clustered bootstrap, gene-clustered & study-level sensitivity analyses, and nested LOSO threshold reselection. |

---

## 3. Primary Guidance & Reference Framework Verification

- **Tavtigian et al. (2018, *Genet Med*; 2020, *Hum Mutat*):** Bayesian point system (`prior = 0.10`, `O_PVSt = 350`) yielding standard point-to-strength odds thresholds: Supporting (`+1`, LR `>= 2.08`), Moderate (`+2`, LR `>= 4.33`), Strong (`+4`, LR `>= 18.70`), Very Strong (`+8`, LR `>= 350.0`).
- **Pejaver et al. (2022, *AJHG*, ClinGen SVI):** Established empirical local/interval LR calibration with one-sided 95% lower confidence bounds for computational predictors (`PP3`/`BP4`). Treated here as a **methodological precedent** for local/interval calibration—**not** as a ClinGen SVI mandate for computational `PP4`.
- **Biesecker et al. (2024, *AJHG* 111(1):24–38, DOI `10.1016/j.ajhg.2023.11.009`):** ClinGen SVI guidance for `PP1`/`BS4` and `PP4`:
  - Applies only to established gene–disease relationships (valid gene, disease, mechanism, and inheritance).
  - Enforces a **combined `+5` point cap** across `PP1 + PP4` locus-level evidence.
  - Individual `PP4` Very Strong (`+8`) is disabled in this project.
