# Baseline Run Log — Commit `039f986d7cace7bafcf7b6e94d4214ad13c3f4e6`

- **Captured:** 2026-12-26 (local AEDT) prior to any source code modifications
- **Repository:** `C:\Users\z5537966\OneDrive - UNSW\Desktop\fetal genetic triage\1_updated_pipeline_for_website`
- **Origin:** `https://github.com/T0hid/fetal-genetic-triage.git`
- **Git HEAD:** `039f986d7cace7bafcf7b6e94d4214ad13c3f4e6` (clean working tree)
- **OS:** Microsoft Windows NT 10.0.26200.0
- **Python Runtime:** `Python 3.11.9` (`C:\Users\z5537966\.venvs\fetal-triage\Scripts\python.exe`)
- **Java Runtime (external benchmark tools):** OpenJDK 21.0.13.1 (`C:\Program Files\Eclipse Adoptium\jdk-21.0.13.10002-hotspot\bin\java.exe`)
- **Docker CLI:** Not installed on PATH on this workstation (recorded for Docker smoke-test dependency)
- **Notable Pre-Existing Venv State:** `pip freeze` showed `-e c:\users\z5537966\onedrive - unsw\desktop\fetal genetic triage` (v0.2.0) in the shared venv; `pyproject.toml` sets `pythonpath = ["src"]` so `pytest` resolved the repo's `src/fgt`, while standalone `fgt` CLI required `PYTHONPATH=<repo>\src`.

## Dependency Lock (`pip freeze` at baseline)
Recorded verbatim in `requirements-lock.txt`. Key versions: `numpy==2.4.6`, `fastapi==0.165.0`, `uvicorn==0.54.0`, `pydantic==2.14.4`, `starlette==1.10.0`, `reportlab==5.1.0`, `pypdf==7.1.1`, `httpx==0.28.1`, `pytest==9.2.0`.

## Tracked Data, Weights & Calibration SHA-256 Inventory (Baseline)

| Relative Path | Bytes | SHA-256 |
|---|---:|---|
| `data/dev/descartes_fetal_organs.json` | 43,238,836 | `7705dd83cfaa3de1d54a11c20c9bf9717915bfbadb59deff71ff3d9d25f188af` |
| `data/dev/gnomad_v4_constraint.json` | 1,359,625 | `3a26d021a559aa00ad79486c8b462c4bb4f4ab81cea2771e9a1105eaf3133f0c` |
| `data/dev/impc_mgi_embryo.json` | 2,976,975 | `69ec59371934b530dce0a0cbe0b41b2aae281f01fd450867cc153bfd7ef18610` |
| `data/dev/pp4_v2_calibration.json` | 3,169 | `f0d07ebf0c83439fac93e3f29f77c147e5bc01f6291c917a4df27ead8b20191d` |
| `data/dev/v2_locked_weights.json` | 3,862 | `7e6328463b84d0fd73f0be5877778befdc43c3503fb8349cbd472e89b06f11b3` |
| `data/fetal_cohort_kb.json` | 171,566 | `3ae5424e290e1d8ff3f1ed40b8a10e2a5b3f6bb78f15678b896a044aec7836c4` |
| `data/manifest.json` | 1,202 | `3c3d32aa3af3af16d1b18d8b01776a1010390e071bb8839ed33ef829` |
| `data/manifest_dev_layers.json` | 1,909 | `1362c16a83c746a4f679096026508bb7e5cf463e72826424aedee2f01af236c5` |
| `data/manifest_option1.json` | 1,081 | `c19127697c5488fc1e013170b460ef586d9f0b02520f1fc36c892e40b54aa63f` |
| `data/pp4_calibration.json` | 4,442 | `defcf66b096c0ecdfbab376ea21bb60bf6ee54c23f8255b1c4f8caebfa40bf44` |
| `data/raw/en_product6.xml` | 22,612,034 | `f1c039f78683beea7ca5b34d1c01c4ec98f80e8ca488eee69770074db1020e39` |
| `data/raw/en_product9_ages.xml` | 6,948,952 | `38fef7e9e398addb147e57df7bb523e5ef072e03c0208ae81b37a2fd200af1ab` |
| `data/raw/en_product9_prev.xml` | 16,178,169 | `6b492b3cc61e5a0327de12f59386a07a071760a938d0bbd8f525bc4a5f71b7f0` |
| `data/raw/gencc_submissions.tsv` | 27,548,769 | `020c236eebeb57792b11d11b228807e4f39fe64ff46e0c3a88a5ca9cc9762e8b` |
| `data/raw/genes_to_disease.txt` | 1,492,039 | `7937a1b92779dc8614e39ace623b443c7c71dd15e4de11d5e52b14e331ab5978` |
| `data/raw/hp.obo` | 10,863,613 | `93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22` |
| `data/raw/panelapp_au_fetal.json` | 2,100,074 | `8c5eff29f0553eb501005abf5bd573b0db39a31faa915087811d823113019454` |
| `data/raw/panelapp_uk_r21_478.json` | 2,407,204 | `bfff16a71f04b44490da98b8d84cf4dcc27637ec728cde73239a18861336bb15` |
| `data/raw/phenotype.hpoa` | 35,816,037 | `e89aa39c8f97bf5a52c5d160f9250a603681d630ade8ec2679d84ac5aece1f72` |
| Companion workbook `../prenatal_case_level_extraction_v2.xlsx` | 261,775 | `304eb0ca62ba1119df96f875dd718957be67b4bb1452649e3247f819456982f8` |

## Full Baseline Test Suite Result (`pytest -v --tb=short`)
- **Command:** `& "C:\Users\z5537966\.venvs\fetal-triage\Scripts\pytest.exe" -v --tb=short`
- **Outcome:** **101 passed, 4 failed**, 1 deprecation warning (`StarletteDeprecationWarning`), duration `233.42s`, exit code `1`.
- **Pre-Existing Baseline Defects (4/4 caused by missing `validation/` directory in commit `039f986`):**
  1. `tests/test_fetal_intel.py::test_zero_leakage_holdout_integrity` — `FileNotFoundError: validation\option1_holdout_cases.sha256`
  2. `tests/test_update_2026_12.py::test_metrics_match_known_values` — `ModuleNotFoundError: No module named 'cohort_eval'`
  3. `tests/test_update_2026_12.py::test_cohort_file_is_checked` — `ModuleNotFoundError: No module named 'cohort_eval'`
  4. `tests/test_update_2026_12.py::test_label_sheet_round_trip` — `ModuleNotFoundError: No module named 'label_review'`

## Baseline CLI Example Workflows (`PYTHONPATH=src`)
1. `python -m fgt.cli triage examples\skeletal_dysplasia.txt --sources ORPHA`
   - Extracted 5 present HPO terms (`HP:0011428`, `HP:0003026`, `HP:0002980`, `HP:0000773`, `HP:0001561`) and 6 absent terms; GA `20.57 weeks`; expected diagnostic yield `About 72%`.
2. `python -m fgt.cli fetal-rank --v2 --hpo "HP:0000256,HP:0002983,HP:0000926" --genes "FGFR3,COL2A1,L1CAM,PKHD1" --ga 20`
   - Ranked `1. FGFR3 (+7.094 / pure +5.282)`, `2. COL2A1 (+7.072 / pure +4.975)`, `3. PKHD1 (+1.321 / pure -0.448)`, `4. L1CAM (+1.130 / pure -0.265)`; Descartes organs `['Muscle']`.
3. `python -m fgt.cli pp4 --gene FGFR3 --hpo "HP:0000256,HP:0002983,HP:0000926" --ga 20 --non-pp4-points 4`
   - Emitted unguarded clinical reclassification: `tier=PP4_Strong (+4 pts) | pure_score=5.282 | ClinGen_valid=True` and `ACMG points: 4 (VUS) -> 8 (Likely Pathogenic)`.

## Missing Files & Private Scripts Inventory (Baseline)
- Missing from git repo (referenced by docs/tests): `validation/` (all scripts & `option1_holdout_cases.json`), `docs/test_pathway.md`, `docs/accuracy_improvements.md`, `.github/workflows/` CI, `LICENSE`.
- Located locally in companion directory `..\2_paper_materials_and_benchmarks\`: full historical `code/validation/` scripts, `data_and_manifests/` (frozen holdout, 10-study corpus, official Java tool caches), `reports_and_tables/`, `results/`.
- Located locally in `..\docs\`: `accuracy_improvements.md`, `llm_comparison.md`, `validation_*.md`.
