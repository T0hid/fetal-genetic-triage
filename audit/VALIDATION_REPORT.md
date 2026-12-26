# Validation Report — Leak-Free Paired Ablations, Skeletal Audit & Fair Comparator Benchmarks (Requirements 11–17)

- **Generated:** 2026-12-26
- **Status:** Completed retrospective literature-cohort benchmarks (`n = 383` curation LOSO, `n = 105` frozen holdout diagnostic, `n = 332` unsolved fetuses, `1,050` wrong-gene pairs). **Prospective clinical / real VCF-VUS validation is NOT completed** (protocol & harness ready in `docs/SHADOW_STUDY_PROTOCOL.md` and `src/fgt/shadow.py`).
- **Machine-Readable Aggregates:**
  - `results/paired_ablations.json` (`validation/run_paired_ablations.py`)
  - `results/comparator_benchmark_v3.json` (`validation/run_comparator_benchmark.py`)
  - `audit/pp4_recalibration_report.json` (`validation/recalibrate_pp4_v2.py`)
  - `audit/cohort_provenance_audit.json` (`validation/audit_cohort_provenance.py`)

---

## 1. Leakage Invariance & Gene-Universe Coverage Audit (Req 11)

- **Leakage Invariance Test:** **PASSED.** Perturbing held-out study (`Sparks 2020`) records produced a byte-identical training-fold `fetal_kb` hash (`train_fkb_sha256` invariant). All feature scaling, `fetal_kb`, `FullHpoPhrank`, and logistic weights were rebuilt strictly inside each 5-study training fold.
- **Terminology Separated:**
  - *Unseen in training fold:* causal gene absent from the 5 training studies (`162/383` in curation LOSO).
  - *Unseen in curation cohort:* causal gene absent from all 6 curation studies (`51/105` in frozen holdout).
  - *Novel gene–disease relationship:* gene lacking `GenCC Definitive/Strong` or `PanelApp AU/UK Fetal Green` validity (retained for exploratory ranking only; ineligible for `PP4`).

---

## 2. Paired Ablation Ladder in Both Modes (Strict Nested 6-Study LOSO, `n = 383`, `unseen = 162`, `skeletal = 145`) (Reqs 12–14)

### 2A. Standalone OMIM-Free (`ORPHA`) Mode

| Configuration | `panel_100` Top 10 | `panel_100` MRR | `panel_100` Unseen Top 10 | `hard_50` Top 10 | Skeletal Top 10 | Wrong-Gene AUROC |
|---|---:|---:|---:|---:|---:|---:|
| `A0_eligibility_only` | 0.0% | 0.020 | 0.0% | 0.0% | 0.0% | 0.5000 |
| `A1_hpo_catalog_phrank_only` | 64.5% | 0.303 | 50.0% | 42.3% | 76.5% | 0.7668 |
| `A2_catalog_phrank_plus_lr` | 64.0% | 0.350 | 50.0% | 46.2% | 73.1% | 0.7930 |
| `A3_add_fetal_eb_lr_only` | 66.6% | 0.453 | 50.0% | 53.8% | 73.1% | 0.8262 |
| `A4_human_clinical_full` (+ Phrank cohort aug) | 69.7% | 0.472 | 50.6% | 56.9% | 77.2% | 0.8181 |
| `A5_add_descartes` (with Muscle skeletal proxy) | 68.9% | 0.476 | 51.2% | 59.3% | 75.9% | 0.8184 |
| `A5b_add_descartes_no_skel_proxy` (no Muscle proxy) | 68.7% | 0.471 | 50.0% | 58.2% | 75.2% | 0.8199 |
| `A5c_descartes_organ_mismatch_ctrl` (control) | 69.7% | 0.472 | 50.6% | 56.9% | 77.2% | 0.8181 |
| `A6_add_mgi_struct` | 71.5% | 0.477 | 54.9% | 62.4% | 75.9% | 0.8267 |
| `A7_add_lethal_constraint` (no PanelApp/GenCC) | **73.4%** | **0.494** | **58.0%** | 66.3% | 75.9% | 0.8264 |
| `A8_full_dev_priors` (+ PanelApp + GenCC) | 73.1% | 0.490 | 57.4% | **68.4%** | 75.9% | 0.8243 |
| `LOCO_no_descartes` (from A6) | 72.9% | 0.474 | 54.3% | 60.8% | 77.9% | 0.8264 |
| `LOCO_no_mgi` (from A6) | 68.9% | 0.476 | 51.2% | 59.3% | 75.9% | 0.8184 |
| `LOCO_no_fetal_kb` (from A6) | 69.7% | 0.419 | 54.3% | 59.5% | 77.2% | 0.8006 |

### 2B. Plug-In (`ORPHA+OMIM`) Mode

| Configuration | `panel_100` Top 10 | `panel_100` MRR | `panel_100` Unseen Top 10 | `hard_50` Top 10 | Skeletal Top 10 | Wrong-Gene AUROC |
|---|---:|---:|---:|---:|---:|---:|
| `A1_hpo_catalog_phrank_only` | 70.5% | 0.323 | 59.3% | 46.0% | 77.2% | 0.8118 |
| `A2_catalog_phrank_plus_lr` | 69.2% | 0.368 | 56.2% | 46.0% | 73.8% | 0.8329 |
| `A3_add_fetal_eb_lr_only` | 68.9% | 0.465 | 57.4% | 54.3% | 73.1% | 0.8470 |
| `A4_human_clinical_full` | 71.0% | 0.487 | 56.8% | 57.4% | 75.2% | 0.8441 |
| `A5_add_descartes` (with Muscle skeletal proxy) | 72.9% | 0.493 | 61.1% | 57.7% | 79.3% | 0.8424 |
| `A5b_add_descartes_no_skel_proxy` (no Muscle proxy) | 72.3% | 0.491 | 61.1% | 57.2% | 75.9% | 0.8436 |
| `A5c_descartes_organ_mismatch_ctrl` (control) | 70.8% | 0.487 | 56.2% | 57.4% | 75.2% | 0.8440 |
| `A6_add_mgi_struct` | 75.7% | 0.483 | 63.6% | 64.0% | **82.1%** | 0.8437 |
| `A7_add_lethal_constraint` | 76.2% | 0.514 | 63.0% | 66.3% | 78.6% | 0.8450 |
| `A8_full_dev_priors` | **76.8%** | **0.517** | **64.2%** | **67.4%** | 78.6% | 0.8434 |

### 2C. Direct Answers to Ablation & Skeletal Questions (Reqs 13 & 14)
1. **What drives ranking gain?** Fetal cohort EB LR drives the largest seen-gene MRR jump (`+0.103` in ORPHA, `+0.097` in Plug-in). **MGI structural developmental morphology** drives the largest phenotype-conditioned unseen-gene jump (`+3.7%` ORPHA, `+2.5%` Plug-in on `p100_unseen`; `+3.1%` / `+6.3%` on `h50`). **IMPC lethality + gnomAD constraint (`A7`)** adds another `+3.1%` unseen Top-10 in ORPHA.
2. **Root cause of historical `57.41% → 55.56%` unseen Top-10 dip:** Adding `panel_green` + `gencc_strong` (`A8` vs `A7`) slightly **degrades** OMIM-free `panel_100` unseen Top-10 (`58.0% → 57.4%`) because all 100 genes in `panel_100` are already `panel_green`, so adding strong panel/GenCC priors dilutes phenotype discrimination without adding signal inside the panel.
3. **Descartes skeletal proxy audit (Req 14):** Mapping `HP:0000924`/`HP:0040064` → `Muscle` helped in Plug-in skeletal cases (`79.3%` vs `75.9%` without proxy) and was near-neutral in ORPHA (`75.9%` vs `75.2%`), while organ-mismatch control (`A5c`) dropped right back to `A4`. An optional, disabled-by-default adapter (`src/fgt/skeletal_atlas.py`) is implemented for Zhang et al. (*Nature* 2024, `10.1038/s41586-023-06806-x`, E-MTAB-8813), explicitly separating limb/cartilage/ossification/muscle from uncovered axial skeletal domains.

---

## 3. Fair Head-to-Head Comparators on Frozen Holdout (`n = 105` diag, `332` unsolved, `1,050` wrong-gene) (Reqs 15–17)

- **Exomiser `15.1.0` Bytecode Proof:** Disassembly of `exomiser-core-15.1.0.jar` (`Acmg2015EvidenceAssigner.assignPP4`) independently confirmed native thresholds `>= 0.70f` (`PP4_MODERATE`) and `>= 0.51f` (`PP4_SUPPORTING`). The legacy documented `>= 0.60` cutoff is also evaluated below.
- **LIRICAL `v2.4.2`:** Investigator-defined Tavtigian `log10(LR)` conversions (`0.318` / `0.636` / `1.272`), NOT native LIRICAL ACMG labels.

### 3A. Matched-Operating-Point Comparison (Apples-to-Apples)

| Tool | AUROC (vs Unsolved-5) | AUROC (vs Wrong-Gene-10) | **Sens @ ≤1% Unsolved-5 Alert** | **Unsolved-5 Pair Alert @ 30% Sens** | `panel_100` Top 10 (Unseen 51) |
|---|---:|---:|---:|---:|---:|
| Exomiser 15.1.0 hiPHIVE (Official Java) | 0.780 | 0.708 | 3.8% | 7.77% | 59.1% (52.9%) |
| Exomiser 15.1.0 Phenix (Official Java, human-only) | 0.806 | 0.679 | 0.0% | 4.88% | 56.2% (49.0%) |
| LIRICAL v2.4.2 (Official Java) | 0.770 | 0.721 | 19.1% | 3.86% | 56.2% (49.0%) |
| Phen2Gene (Official API) | 0.769 | 0.651 | 16.2% | 2.95% | 53.3% (49.0%) |
| Phrank (Catalog OMIM) | 0.851 | 0.671 | 18.1% | 2.23% | **65.7%** (**58.8%**) |
| **FetalPP4 v3 OMIM-free (`human_clinical_only`, DEFAULT)** | 0.772 | 0.712 | **28.6%** | **1.81%** | 54.3% (39.2%) |
| FetalPP4 v3 OMIM-free (`multimodal_pure`) | 0.804 | 0.713 | 27.6% | 1.08% | 56.2% (39.2%) |
| **FetalPP4 v3 Plug-in (`human_clinical_only`)** | 0.865 | **0.783** | **32.4%** | **0.90%** | 64.8% (54.9%) |
| FetalPP4 v3 Plug-in (`multimodal_pure`) | **0.874** | 0.774 | **35.2%** | **0.66%** | **65.7%** (52.9%) |

### 3B. Operating Rules Audit (Unsolved Alert Burden Separated from Wrong-Gene FPR)

| Operating Rule | Diagnostic Sens (`n=105`) | Wrong-Gene FPR (`n=1,050`) | **Unsolved Fetuses ≥1 Flag (`n=332`, `k=5`)** |
|---|---:|---:|---:|
| Exomiser 15.1.0 hiPHIVE `>= 0.51` (native Supporting) | 81.9% (86/105) | 51.0% | **70.8%** (235/332) |
| Exomiser 15.1.0 hiPHIVE `>= 0.60` (legacy docs) | 61.0% (64/105) | 24.3% | **43.1%** (143/332) |
| Exomiser 15.1.0 hiPHIVE `>= 0.70` (native Moderate) | 32.4% (34/105) | 11.1% | **25.3%** (84/332) |
| Exomiser 15.1.0 Phenix `>= 0.70` (native Moderate) | 36.2% (38/105) | 14.3% | **17.5%** (58/332) |
| LIRICAL v2.4.2 `>= 0.636` (investigator Moderate) | 41.9% (44/105) | 15.1% | **30.4%** (101/332) |
| LIRICAL v2.4.2 `>= 1.272` (investigator Strong) | 34.3% (36/105) | 10.5% | **19.9%** (66/332) |
| *HISTORICAL `039f986` OMIM-free Supporting `>= 0.969`* | *75.2% (79/105)* | *54.0%* | ***81.6%** (271/332)* |
| **FetalPP4 v3 OMIM-free `human_only` Supporting (`>= 2.133`)** | 50.5% (53/105) | 20.0% | **28.9%** (96/332) |
| **FetalPP4 v3 OMIM-free `human_only` Moderate (`>= 2.932`)** | 33.3% (35/105) | 12.0% | **12.0%** (40/332) |
| **FetalPP4 v3 OMIM-free `human_only` Strong (`>= 3.599`)** | 24.8% (26/105) | **4.2%** | **3.6%** (12/332) |
| **FetalPP4 v3 Plug-in `human_only` Strong (`>= 4.200`)** | 27.6% (29/105) | 4.7% | **3.9%** (13/332) |
| FetalPP4 v3 Plug-in `multimodal` Strong (`>= 4.656`) | **32.4%** (34/105) | 4.6% | **3.0%** (10/332) |

### 3C. Holdout Exclusive-Interval LR Audit (`n = 101` Post-Guardrail Diagnostic vs `1,010` Wrong Solved-Gene Pairs)

| Model | Exclusive Interval | Pos Hits (`/101`) | Wrong-Gene Hits (`/1,010`) | Holdout Interval LR | 95% Case-Cluster CI | One-Sided `lo95` | Meets Target? |
|---|---|---:|---:|---:|---|---:|---|
| `OMIM-free human_only` | `PP4_Strong` (`>= 3.599`) | 26 (25.7%) | 43 (4.3%) | **6.047** | `[3.818, 9.048]` | 4.130 | ❌ `< 18.70` |
| `OMIM-free human_only` | `PP4_Moderate` (`[2.932, 3.599)`) | 9 (8.9%) | 82 (8.1%) | **1.098** | `[0.485, 1.948]` | 0.543 | ❌ `< 4.33` |
| `OMIM-free human_only` | `PP4_Supporting` (`[2.133, 2.932)`) | 18 (17.8%) | 82 (8.1%) | **2.195** | `[1.209, 3.378]` | 1.358 | ❌ `lo95 < 2.08` |
| `OMIM-free human_only` | Below Supporting (`< 2.133`) | 48 (47.5%) | 803 (79.5%) | **0.598** | `[0.476, 0.726]` | 0.494 | (null band) |
| `Plug-in human_only` | `PP4_Strong` (`>= 4.200`) | 29 (28.7%) | 48 (4.8%) | **6.042** | `[4.117, 8.837]` | 4.406 | ❌ `< 18.70` |
| `Plug-in human_only` | `PP4_Moderate` (`[3.436, 4.200)`) | 21 (20.8%) | 87 (8.6%) | **2.414** | `[1.566, 3.506]` | 1.666 | ❌ `< 4.33` |
| `Plug-in human_only` | `PP4_Supporting` (`[3.112, 3.436)`) | 11 (10.9%) | 38 (3.8%) | **2.895** | `[1.395, 5.143]` | 1.569 | ❌ `lo95 < 2.08` |
| `Plug-in human_only` | Below Supporting (`< 3.112`) | 40 (39.6%) | 837 (82.9%) | **0.478** | `[0.366, 0.588]` | 0.386 | (null band) |

### 3D. Unsolved-Fetus Alert Burden Across Varied Candidate-Gene Counts (`k = 3, 5, 10, 20`, 5 Deterministic Seeds, `n = 332` Unsolved Fetuses)

| Rule (`PP4_Strong`) | `k = 3` Mean (min–max) | `k = 5` Mean (min–max) | `k = 10` Mean (min–max) | `k = 20` Mean (min–max) |
|---|---:|---:|---:|---:|
| `FetalPP4 v3 OMIM-free human_only` (`>= 3.599`) | 2.3% (0.9–3.3%) | 4.4% (3.9–5.7%) | 8.2% (6.9–9.6%) | 15.4% (14.5–17.2%) |
| `FetalPP4 v3 OMIM-free multimodal` (`>= 4.005`) | 2.3% (2.1–2.7%) | 4.5% (3.9–5.1%) | 9.2% (8.4–10.5%) | 16.9% (15.7–19.0%) |
| `FetalPP4 v3 Plug-in human_only` (`>= 4.200`) | 3.1% (1.8–4.2%) | 5.8% (4.2–7.5%) | 12.2% (10.8–13.0%) | 22.2% (19.3–24.4%) |
| `FetalPP4 v3 Plug-in multimodal` (`>= 4.656`) | 2.5% (1.8–3.0%) | 4.5% (3.6–5.1%) | 9.5% (8.1–10.2%) | 18.4% (16.9–19.9%) |

*Interpretation:* Alert burden scales approximately linearly with the number of incidental candidate genes evaluated per unsolved fetus (reaching `15–22%` at `k = 20`). Unsolved fetuses are **not** confirmed genetic-negative ground truth, and uniform PanelApp sampling is a simulated proxy rather than real VCF-filtered VUS lists.

### 3E. Stratified Holdout Performance (`FetalPP4 v3 OMIM-Free human_clinical_only`, `n = 105`)

| Stratum | `n` | Sparse? | `panel_100` Top 1 | `panel_100` Top 10 | `panel_100` MRR | `hard_50` Top 10 |
|---|---:|:---:|---:|---:|---:|---:|
| Study: `de Koning 2026` | 34 | No | 20.6% | 50.0% | 0.304 | 41.2% |
| Study: `Tran Mau-Them 2023` | 43 | No | 18.6% | 51.2% | 0.281 | 37.2% |
| Study: `Drexler 2023` | 20 | No | 25.0% | 60.0% | 0.330 | 55.0% |
| Study: `Quinlan-Jones 2019` | 8 | **Yes** (`n<10`) | 37.5% | 75.0% | 0.457 | 50.0% |
| Skeletal phenotypes | 50 | No | 22.0% | 48.0% | 0.288 | 44.0% |
| Non-skeletal phenotypes | 55 | No | 21.8% | 60.0% | 0.332 | 41.8% |
| Isolated (1 organ system) | 40 | No | 20.0% | 60.0% | 0.306 | 27.5% |
| Multisystem (≥2 systems) | 65 | No | 23.1% | 50.8% | 0.314 | 52.3% |
| GA reported | 47 | No | 19.2% | 53.2% | 0.288 | 38.3% |
| GA not reported | 58 | No | 24.1% | 55.2% | 0.330 | 46.6% |
| Gene seen in curation | 54 | No | 33.3% | 68.5% | 0.437 | 59.3% |
| Gene unseen in curation | 51 | No | 9.8% | 39.2% | 0.178 | 25.5% |

### 3F. Candid Scientific Limitations Revealed by Holdout Evaluation
1. **Historical Supporting cutoff (`0.969`) was unsafe:** It flagged **81.6%** of unsolved fetuses (worse than Exomiser `>= 0.51`'s `70.8%`). Recalibrating to exclusive intervals (`>= 2.133`) cut unsolved Supporting alerts from `81.6%` to `28.9%`.
2. **Wrong-gene `PP4_Strong` ceiling persists across ALL tools:** Against competing solved genes (`1,010` post-guardrail pairs), even our recalibrated `PP4_Strong` yields `interval LR = 6.047` (95% CI `[3.818, 9.048]`, well below `18.7`). Thus `PP4_Strong` holds against incidental panel decoys in unsolved referrals, **not** against competing syndromic genes sharing the same organ presentation.
3. **Real VCF-filtered VUS lists remain an external dependency:** All `k = 3, 5, 10, 20` unsolved-fetus sweeps in `results/comparator_benchmark_v3.json` use uniform PanelApp draws; real rare-variant-filtered VCF VUSs from unsolved prenatal exomes are required before clinical deployment.
