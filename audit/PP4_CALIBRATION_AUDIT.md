# PP4 Calibration Audit: Historical Failure Reproduction, Recalibration, and Cluster Uncertainty (Requirements 04–07 & 12)

> **Replaced.** This report describes the v3 calibration, which the tool no longer loads. The levels in use are in `data/dev/pp4_calibration_v4.json` and are explained under "PP4 levels" in `docs/MODEL_CARD.md`.

- **Audit Date:** 2026-12-26
- **Historical Reference Commit:** `039f986d7cace7bafcf7b6e94d4214ad13c3f4e6`
- **Reproducible Scripts:**
  - `validation/audit_pp4_calibration.py` → `audit/pp4_tier_reproduction.json`
  - `validation/recalibrate_pp4_v2.py` → `audit/pp4_recalibration_report.json` & `data/dev/pp4_v2_calibration_v3.json`

---

## 1. Exact Reproduction of the Historical Cumulative-vs-Exclusive Calibration Error (Req 04)

### 1A. Aggregate Subtraction from Historical `data/dev/pp4_v2_calibration.json` (`n_pos = 383`, `n_neg = 5,731`)

| Mode | Exclusive Interval | Cutoff Range | Pos Hits | Neg Hits | Reported Cumulative PLR | **True Exclusive Interval LR** | Tavtigian Target | Meets Target? |
|---|---|---|---:|---:|---:|---:|---:|---|
| **OMIM-free** | Below Supporting | `< 0.969` | 41 / 383 | 3,424 / 5,731 | — | **0.179** | — | — |
| **OMIM-free** | `PP4_Supporting` only | `[0.969, 2.001)` | 59 / 383 | 1,431 / 5,731 | 2.218 | **0.617** | 2.08 | **FAIL** (< 1.0!) |
| **OMIM-free** | `PP4_Moderate` only | `[2.001, 3.586)` | 140 / 383 | 783 / 5,731 | 4.834 | **2.675** | 4.33 | **FAIL** (Supporting only) |
| **OMIM-free** | `PP4_Strong` | `>= 3.586` | 143 / 383 | 93 / 5,731 | 23.008 | **23.008** | 18.70 | Historical draw only (see 1B) |
| **OMIM-enabled** | Below Supporting | `< 1.319` | 28 / 383 | 3,516 / 5,731 | — | **0.119** | — | — |
| **OMIM-enabled** | `PP4_Supporting` only | `[1.319, 2.269)` | 54 / 383 | 1,284 / 5,731 | 2.398 | **0.629** | 2.08 | **FAIL** (< 1.0!) |
| **OMIM-enabled** | `PP4_Moderate` only | `[2.269, 3.771)` | 144 / 383 | 829 / 5,731 | 4.838 | **2.599** | 4.33 | **FAIL** (Supporting only) |
| **OMIM-enabled** | `PP4_Strong` | `>= 3.771` | 157 / 383 | 102 / 5,731 | 23.032 | **23.032** | 18.70 | Historical draw only (see 1B) |

> **Important Note:** An exclusive interval LR of `0.617` does **not** justify assigning a benign (`BP4`) criterion; it demonstrates that the historical Supporting cutoff swept in low-specificity background noise whose cumulative PLR only exceeded `2.08` by averaging over higher tiers.

### 1B. Raw 6-Study LOSO Reconstruction & Threshold-Selection Optimism (Reqs 04 & 07)

Replacing the historical process-salted Python `hash(case_id)` sampling with a fresh deterministic SHA-256 negative draw (`10` PanelApp Green + `5` curation solved genes per fetus; `n_neg = 5,730`, `10` curation cases safety-blocked by `check_pp4_safety_cautions`) revealed that **even `PP4_Strong` fails at the historical cutoffs**:

| Mode | Historical Cutoff (`PP4_Strong`) | Historical `lo95` (i.i.d.) | Reconstructed Exclusive LR | i.i.d. `lo95` | **Fetus-Cluster `lo95`** | Fetus-Cluster 95% CI | Clears `18.70`? |
|---|---:|---:|---:|---:|---:|---|---|
| OMIM-free | `3.586` | `18.867` | `19.809` | `16.299` | **`16.270`** | `[15.662, 24.860]` | **NO** |
| OMIM-enabled | `3.771` | `18.928` | `18.068` | `15.063` | **`15.192`** | `[14.653, 22.367]` | **NO** |

Because the historical script selected the lowest grid threshold barely clearing `18.70` (`18.867` / `18.928`) on one non-deterministic draw without post-guardrail filtering or nested reselection, threshold selection optimism caused `PP4_Strong` to fail on a fresh negative sample.

---

## 2. Defensible Recalibration Results (Reqs 06, 07, 12)

Using `validation/recalibrate_pp4_v2.py` with:
- Strict **nested 6-study LOSO** (both `fetal_kb` / `FullHpoPhrank` AND logistic feature weights refit strictly inside each 5-study training fold),
- Post-guardrail filtering applied BEFORE calibration (`n = 373` eligible fetuses, `5,583` eligible negative gene-fetus pairs; `10` nonspecific/soft-marker curation cases excluded),
- Top-down **exclusive-interval calibration** (`min_pos_hits = 15`, fetus-clustered one-sided 95% lower bound `>= target`),
- Independent **PAV monotone local LR** estimator with fetus-clustered bootstrap,
- Direct comparison of **`human_clinical_only`** (Phrank + catalog LR + fetal cohort EB LR) vs. **`multimodal_pure`** (+ Descartes + MGI organ morphology):

### 2A. Exclusive-Interval Calibration Summary (Post-Guardrail Nested LOSO, `n = 373` fetuses / `5,583` pairs)

| Model Scope | Tier | Cutoff Range | Pos Hits | Neg Hits | Exclusive LR | Fetus-Cluster `lo95` | Gene-Cluster `lo95` | PAV Local-LR Cutoff (`lo95`) |
|---|---|---|---:|---:|---:|---:|---:|---|
| **OMIM-free `human_clinical_only` (DEFAULT)** | `PP4_Strong` (+4) | `>= 3.599` | 122 / 373 | 72 / 5,583 | **25.362** | **20.238** | `16.949`* | `>= 4.840` (`49.11`) |
| **OMIM-free `human_clinical_only` (DEFAULT)** | `PP4_Moderate` (+2) | `[2.932, 3.599)` | 68 / 373 | 186 / 5,583 | **5.472** | **4.409** | `4.207` | `>= 3.407` (`5.74`) |
| **OMIM-free `human_clinical_only` (DEFAULT)** | `PP4_Supporting` (+1) | `[2.133, 2.932)` | 57 / 373 | 306 / 5,583 | **2.788** | **2.185** | `2.239` | `>= 2.596` (`2.10`) |
| OMIM-free `multimodal_pure` (+Descartes/MGI) | `PP4_Strong` (+4) | `>= 4.005` | 132 / 373 | 85 / 5,583 | 23.244 | 18.943 | `15.153`* | `>= 5.000` (`32.94`) |
| OMIM-free `multimodal_pure` (+Descartes/MGI) | `PP4_Moderate` (+2) | `[2.927, 4.005)` | 96 / 373 | 274 / 5,583 | 5.244 | 4.407 | `4.260` | `>= 3.579` (`4.38`) |
| OMIM-free `multimodal_pure` (+Descartes/MGI) | `PP4_Supporting` (+1) | **WITHHELD** | — | — | — | — | — | `>= 3.022` (`2.56`) |
| **Plug-in `human_clinical_only`** | `PP4_Strong` (+4) | `>= 4.200` | 130 / 373 | 85 / 5,583 | **22.892** | **18.868** | `16.835`* | `>= 5.097` (`21.50`) |
| **Plug-in `human_clinical_only`** | `PP4_Moderate` (+2) | `[3.436, 4.200)` | 98 / 373 | 283 / 5,583 | **5.183** | **4.396** | `4.305` | `>= 3.868` (`4.61`) |
| **Plug-in `human_clinical_only`** | `PP4_Supporting` (+1) | `[3.112, 3.436)` | 35 / 373 | 178 / 5,583 | **2.943** | **2.139** | `2.070` | `>= 3.327` (`2.21`) |
| Plug-in `multimodal_pure` (+Descartes/MGI) | `PP4_Strong` (+4) | `>= 4.656` | 133 / 373 | 85 / 5,583 | 23.420 | 19.112 | `16.583`* | `>= 5.637` (`40.29`) |
| Plug-in `multimodal_pure` (+Descartes/MGI) | `PP4_Moderate` (+2) | `[3.575, 4.656)` | 114 / 373 | 335 / 5,583 | 5.094 | 4.358 | `4.226` | `>= 4.380` (`4.60`) |
| Plug-in `multimodal_pure` (+Descartes/MGI) | `PP4_Supporting` (+1) | **WITHHELD** | — | — | — | — | — | `>= 3.591` (`2.10`) |

*\*Critical Gene-Clustering Limitation (Req 07):* Even after recalibration, when resampling by **gene cluster** instead of fetus cluster, `PP4_Strong` `gene_lo95` falls to `15.15–16.95` (below `18.70`) because recurrent skeletal/cardiac genes (`FGFR3` n=31, `COL1A1` n=24) account for a large share of `PP4_Strong` hits. Furthermore, **PAV monotone local LR** requires substantially higher thresholds (`4.84–5.64`) to guarantee pointwise local `LR >= 18.70`.

### 2B. Key Scientific Decisions Supported by These Findings
1. **Default PP4 scope set to `human_clinical_only` (Req 12):** Adding Descartes and MGI organ alignment to `PP4` degraded gene-clustered `Strong` stability and caused the `Supporting` exclusive tier to fail calibration (withheld) in both modes. Biological layers remain in exploratory ranking only by default.
2. **Research-Use-Only Hold Preserved (Req 02):** Although the recalibrated exclusive intervals fix the historical mathematical error (`0.617` / `2.675` → `2.788` / `5.472` / `25.362`), gene-clustering sensitivity, retrospective diagnostic circularity, and lack of real VCF-derived benign/VUS adjudication require keeping automatic clinical VUS upgrades **suppressed** pending external prospective clinical validation.
