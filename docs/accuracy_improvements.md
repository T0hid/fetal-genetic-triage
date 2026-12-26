# Accuracy work, round 2 (20 Nov 2026)

What was changed to make the tool more accurate, how each change was chosen, and what it did on data that was not used to choose it. No patient data. All LLM calls went through OpenRouter on published or synthetic text; total spend on the key across both rounds of work was $0.35.

## 1. A bigger held-out set of published cases

- 46 open-access fetal case reports with prenatal imaging descriptions, found through PubMed Central. Each entry keeps the DOI, PMCID and a licence note (`validation/published_tune.json`, `validation/published_test.json`).
- Split at random (seed 20261120) into 15 tune cases (82 gold findings) and 31 test cases (146 gold findings; includes the 5 earlier cases).
- The test file is frozen by sha256 (`validation/published_test.sha256`). `extraction_compare.py` refuses to score it if the hash differs.
- The gold labels were written by Claude, not by a clinician. They were corrected once (a case-sensitivity bug in the term search had hidden some HPO terms) before any test run. A fetal medicine specialist should review them before any number is quoted outside the team.

## 2. Extraction: rules plus LLMs

Design follows three published observations:
- dictionary matching is precise but misses free-text phrasing, and adding a learned model improves recall (PhenoTagger, doi:10.1093/bioinformatics/btab019; dictionary NLP plus LLM, doi:10.1186/s12911-024-02698-7);
- LLMs map phrases to HPO far better when they choose among retrieved terms than when they write IDs (RAG-HPO, doi:10.1186/s13073-025-01521-w).

Changes:
- The LLM step that picks HPO terms now sees rule-dictionary hits first, then BM25 hits, then fetal-specific child terms (for example "Short fetal femur length" under "Short femur").
- General terms with a fetal-specific HPO term are mapped to it (`FETAL_PREFERRED` in `extract/__init__.py`), and the score bridges those fetal terms back to the disease annotations.
- `HybridExtractor` (`extract/hybrid.py`): keeps LLM findings that enough models agree on, then adds rule findings that no kept LLM finding covers. Optional yes/no verification of single-source findings.
- Bug fixed: candidate search depended on Python's per-process hash seed, so the prompt (and the LLM answer) could change between runs. Search order is now fixed; a replay from cache gives identical numbers.

### Choosing the set-up (dev, holdout and tune only)

Exact term and status F1. Dev and holdout are the synthetic sets; dev was used to write the rules, so rules look near perfect there.

| Set-up | Dev | Holdout | Tune | Mean |
|---|---|---|---|---|
| Rules only | 0.993 | 0.815 | 0.480 | 0.763 |
| Gemma 4 31B alone | 0.685 | 0.786 | 0.605 | 0.692 |
| Gemma 3 27B alone | 0.753 | 0.712 | 0.603 | 0.689 |
| Qwen3 32B alone | 0.701 | 0.750 | 0.606 | 0.686 |
| Rules + Gemma 4 31B | 0.810 | 0.806 | 0.655 | 0.757 |
| **Rules + Gemma 4 31B + Gemma 3 27B, both LLMs agree** | 0.921 | 0.828 | 0.688 | **0.812** |
| Rules + Gemma 4 31B + Qwen3 32B, both agree | 0.870 | 0.814 | 0.671 | 0.785 |
| Rules + three LLMs, 2 of 3 agree | 0.865 | 0.774 | 0.690 | 0.776 |
| Rules + three LLMs, all 3 agree | 0.927 | 0.828 | 0.680 | 0.812 |
| Rules + two Gemmas agree, with verification | 0.859 | 0.762 | 0.696 | 0.772 |

The two-Gemma vote tied with the three-LLM vote and was chosen as the simpler one. The choice was written down (`extraction_runs/test_run_declaration.txt`) before the test run.

### Frozen test set, run once (31 reports, 146 findings)

| Set-up | Precision | Recall | F1 |
|---|---|---|---|
| Rules only | 0.712 | 0.356 | 0.475 |
| Gemma 4 31B alone | 0.622 | 0.699 | 0.658 |
| Gemma 3 27B alone | 0.466 | 0.610 | 0.528 |
| Qwen3 32B alone | 0.669 | 0.582 | 0.623 |
| Rules + Gemma 4 31B | 0.589 | 0.705 | 0.642 |
| **Chosen: rules + two Gemmas agree** | 0.633 | 0.603 | **0.618** |
| Rules + three LLMs, all agree | 0.729 | 0.534 | 0.617 |
| Rules + two Gemmas, with verification | 0.541 | 0.719 | 0.618 |

Paired bootstrap over reports (5,000 draws, `validation/bootstrap_test.py`):
- chosen minus rules: +0.14 (95% interval +0.07 to +0.22). The hybrid is clearly better than rules on published text.
- chosen minus Gemma 4 31B alone: -0.04 (-0.08 to 0.00). On the test set the single model did as well or slightly better. The tuning data pointed the other way, so the 15 tune cases were not enough to separate these set-ups.
- chosen minus the other hybrids: all within plus or minus 0.06, intervals cross zero.

Honest reading: adding LLMs lifts F1 on real published phrasing from about 0.48 to about 0.62 to 0.66. Which LLM combination is best is not settled by this data. Recall allowing a parent or child term is higher (0.66 to 0.80), so many misses are near misses in term depth.

## 3. Score

- **Isolated FGR.** Growth restriction and small abdominal circumference no longer earn a "hallmark" bonus (`resources/nonspecific_findings.json`). Reason: most isolated FGR is placental, with low genetic yield (4% in placental-insufficiency FGR, Mone et al. 2023, doi:10.1016/j.ajog.2022.09.045; 12% in isolated FGR, Pauta et al. 2023, doi:10.1002/pd.6339).
- **Weights.** `validation/fit_weights.py` chooses the weights on half the typical profiles and tests on the other half. Cross-validated Spearman rho 0.62 (folds 0.57 and 0.67). The current hand-set weights score 0.63 and 0.57 on the same folds, so refitting brings no gain and they are kept. With 13 groups this only shows the weights are not tuned to noise.
- **Test 1 after these changes:** rho 0.65 (p 0.01) with ORPHA, 0.79 (p 0.002) with ORPHA + OMIM.
- **Low-yield rule.** Still an explicit, cited policy rule. Without it, the score gives those patterns a median of 12% (ORPHA). Exome meta-analyses do not support a yield below 5% for every pattern in that list (isolated CHD about 9%, Reilly et al. 2024, doi:10.1002/pd.6581; isolated single CNS anomaly about 16%, Blayney et al. 2024, doi:10.1002/pd.6466), so the rule list should be reviewed by a clinician, not tuned further by us.

## 4. Gene ranking

- Prior multipliers for antenatal or neonatal onset (Orphanet product 9 ages; HPO onset for OMIM rows) and for an Orphanet-assessed causal gene (product 6) were chosen on half of the phenopacket-store cases (`validation/tune_prior.py`) and tested on the other half.
- ORPHA only: no setting helped (top-10 gene 12.3% on the test half, n = 65). Factor stays 1.
- ORPHA + OMIM: onset factor 2 chosen. Test half top-10 27.5% to 29.2%, top-1 13.3% to 14.2% (n = 120). This is within noise.
- Gene validity factor: no gain. GenCC could not be downloaded from this environment, so it was not tested.
- Full Test 2 now: causal gene in top 10 drivers 14% (ORPHA) and 34% (ORPHA + OMIM).

## Update, 26 Dec 2026

- Rules only, rescored with the current code and counting fetal and general forms of a finding as one: tune precision 0.79, recall 0.51, F1 0.62; test precision 0.74, recall 0.37, F1 0.49.
- The suggested hosted pair is now Claude Sonnet 5.6 and Kimi K3.1 Pro (`docs/DEPLOY.md`, section 5). It was chosen from published results and provider privacy terms. **It has not been scored on these reports**, because that needs an API key. `validation/compare_readers.py` does it.
- The tables above used older models and prompts. Answers now follow a fixed JSON format, so those figures should not be compared with new ones one to one.

## What would most improve accuracy next

1. Clinician-written gold labels for the 46 published cases, and ideally de-identified real reports under ethics approval. Every extraction number above depends on labels written by the same system that is being tested.
2. More tuning cases (50 or more) so set-ups can actually be told apart before the test run.
3. A local model run (MedGemma 27B or Gemma 4 31B on a USyd GPU) so real reports never leave the hospital network.
