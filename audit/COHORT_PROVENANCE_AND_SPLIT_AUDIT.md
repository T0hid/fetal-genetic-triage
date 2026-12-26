# Cohort Provenance, Count Reconciliation, and Split Integrity Audit (Requirement 03)

- **Audit Date:** 2026-12-26
- **Reproducible Script:** `validation/audit_cohort_provenance.py`
- **Machine-Readable Ledger:** `audit/cohort_provenance_audit.json`
- **Primary Inputs Verified:**
  - `prenatal_case_level_extraction_v2.xlsx` (SHA-256: `304eb0ca62ba1119df96f875dd718957be67b4bb1452649e3247f819456982f8`)
  - `option1_all_prenatal_cases.json` (SHA-256: `0d98cda71b06baaa0f87562bf0403a506710dd7dbdcfcad6d1130281eed479f4`)
  - `option1_holdout_cases.json` (SHA-256: `0e9e892b137820264c171ba5b4c6886b18e7cf28d9d23d272a6c3fb837b0fe0b`)

---

## 1. Cohort Flow Diagram

```mermaid
flowchart TD
    A["Raw workbook: prenatal_case_level_extraction_v2.xlsx<br/>13 literature study sheets (1,972 non-empty data rows)"] --> B["Study-level exclusion (3 studies, 252 rows):<br/>Byrne 2023 (200, mixed postmortem)<br/>Normand 2018 (48, n=2 diagnostic w/ phenotypes)<br/>Albert 2026 (4, postnatal diagnoses)"]
    A --> C["10 clean prenatal-only studies (1,720 workbook rows)<br/>-> 982 parsed cases in option1_all_prenatal_cases.json<br/>(738 rows excluded at parse: CNVs/aneuploidies/no per-case phenotype)"]
    C --> D["6 Curation / Development Studies (526 parsed cases)<br/>Fu 2022, Jiang 2026, Sparks 2020, Qin 2023, Lord 2019 (PAGE), Vora 2017"]
    C --> E["4 Frozen External Holdout Studies (456 parsed cases)<br/>de Koning 2026, Tran Mau-Them 2023, Drexler 2023, Quinlan-Jones 2019"]
    D --> D1["Diagnostic: 386 cases<br/>(194 unique genes, 5 multi-gene)"]
    D --> D2["Non-Diagnostic in curation:<br/>136 VUS + 4 Negative (not used in v2 calibration)"]
    D1 --> D3["Filter c.get('present') non-empty:<br/>383 calibrated diagnostic cases<br/>(3 Sparks 2020 cases dropped: H025, H119, H109)"]
    D3 --> D4["Historical Calibration Negatives:<br/>5,731 gene-fetus pairs<br/>(383 x 15 decoys minus 14 overlaps)"]
    E --> E1["Diagnostic: 105 cases<br/>(88 unique genes: 54 seen / 51 unseen cases;<br/>1 case Tran Mau-Them 2023:Fetus 89 has empty present)"]
    E --> E2["Unsolved / Negative: 332 fetuses<br/>(3 have empty present; 332 x 5 = 1,660 simulated pairs)"]
    E --> E3["VUS: 19 cases (not in primary diagnostic/negative eval)"]
    E1 --> E4["Wrong-Gene Controls: 1,050 pairs<br/>(105 solved fetuses x 10 other holdout solved genes)"]
```

---

## 2. Study-Level Inclusion / Exclusion Ledger

### Curation Studies (6 studies — used for `fetal_cohort_kb.json`, LOSO weights, and PP4 calibration)

| Study | DOI | Workbook Rows | Parsed Diagnostic | Parsed VUS | Parsed Negative | Share of 386 Diag |
|---|---|---:|---:|---:|---:|---:|
| Fu 2022 | `10.1186/s13073-022-01130-x` | 373 | 227 | 127 | 0 | 58.8% |
| Jiang 2026 | `10.1002/pd.70006` | 118 | 79 | 0 | 0 | 20.5% |
| Sparks 2020 | `10.1056/NEJMoa2023643` | 49 | 36 | 0 | 0 | 9.3% |
| Qin 2023 | `10.1186/s12920-023-01697-3` | 39 | 32 | 0 | 0 | 8.3% |
| Lord 2019 (PAGE) | `10.1016/S0140-6736(18)31940-8` | 610 | 10 | 2 | 0 | 2.6% |
| Vora 2017 | `10.1038/gim.2017.33` | 15 | 2 | 7 | 4 | 0.5% |
| **Subtotal** | — | **1,204** | **386** | **136** | **4** | **100.0%** |

> **Imbalance Note:** `Fu 2022` (58.8%) and `Jiang 2026` (20.5%) account for **79.3%** of all curation diagnostic cases, while `Vora 2017` has only 2 diagnostic cases and `Lord 2019 (PAGE)` has 10. Study-level resampling and LOSO-CV are heavily influenced by `Fu 2022`.

### Frozen External Holdout Studies (4 disjoint studies — strictly excluded from `fetal_cohort_kb.json`)

| Study | DOI | Workbook Rows | Parsed Diagnostic | Parsed VUS | Parsed Negative | Share of 332 Neg |
|---|---|---:|---:|---:|---:|---:|
| de Koning 2026 | `10.21203/rs.3.rs-9634215/v1` | 233 | 34 | 10 | 183 | 55.1% |
| Tran Mau-Them 2023 | `10.3389/fgene.2023.1099995` | 150 | 43 | 4 | 84 | 25.3% |
| Drexler 2023 | `10.1016/j.gim.2023.100915` | 76 | 20 | 5 | 51 | 15.4% |
| Quinlan-Jones 2019 | `10.1038/s41436-018-0298-8` | 27 | 8 | 0 | 14 | 4.2% |
| **Subtotal** | — | **486** | **105** | **19** | **332** | **100.0%** |

### Excluded Studies (3 studies — never parsed into `option1_all_prenatal_cases.json`)

| Study | DOI | Workbook Rows | Exclusion Reason |
|---|---|---:|---|
| Byrne 2023 | `10.1038/s41591-022-02142-1` | 200 | Combines prenatal and postmortem findings in one column without separation |
| Normand 2018 | `10.1186/s13073-018-0582-x` | 48 | Per-case phenotypes published for only 2 diagnostic cases |
| Albert 2026 | `10.1002/pd.70244` | 4 | Postnatal diagnoses of nondiagnostic prenatal exomes (`n = 3`) |

---

## 3. Exact Reconciliation of Reported Counts

1. **386 curated diagnostic cases vs. 383 calibrated diagnostic cases:**
   - **Exact cause verified:** Three `Sparks 2020` cases (`Sparks 2020:H025` [`PTPN11`], `Sparks 2020:H119` [`HRAS`], `Sparks 2020:H109` [`SUZ12`]) had `present == []` and all extracted HPO terms placed in `uncertain` because the pre-`699a889` uncertainty parser bled `"suspected ..."` backward across commas. Both `refine_loso_weights.py` and `build_v2_pp4_calibration.py` filtered `if c.get("present")`, dropping these 3 cases (`386 - 3 = 383`).
   - Similarly, in the 105-case holdout diagnostic set, `Tran Mau-Them 2023:Fetus 89` (`COL4A1`) has `present == []` (104/105 have present HPOs), and 3 of 332 holdout negative fetuses have `present == []`.

2. **5,731 calibration negatives:**
   - **Exact mechanism verified (`build_v2_pp4_calibration.py` lines 64–66):** For each of the 383 fetuses, the historical script sampled 10 genes from `panel_pool` (PanelApp AU/UK Fetal Green, excluding true gene) and 5 genes from `all_diag_genes` (194 curation diagnostic genes, excluding true gene), then deduplicated via `dict.fromkeys(tgenes + dec_panel + dec_wg)`.
   - $383 \times 15 = 5,745$; subtracting 14 per-fetus overlaps between the PanelApp draw and the curation-solved draw yields `5,731`.
   - **Critical statistical defects discovered:**
     1. The 5,731 pairs are **NOT independent observations**—they are clustered within 383 fetuses (14–15 pairs per fetus) and share candidate genes across fetuses.
     2. The historical script seeded each fetus with `random.Random(770000 + hash(c["case_id"]) % 100000)`. Because Python's built-in `hash()` is salted per process (`PYTHONHASHSEED`), the historical 5,731 draw is **not reproducible across Python sessions** unless the exact process salt is known. All new scripts replace `hash()` with deterministic SHA-256 seeding.

3. **332 unsolved fetuses & 1,660 negative-fetus pairs:**
   - 332 `category == "Negative"` fetuses across the 4 holdout studies (`de Koning 2026`: 183, `Tran Mau-Them 2023`: 84, `Drexler 2023`: 51, `Quinlan-Jones 2019`: 14).
   - Historical protocol drew 5 uniform random PanelApp Fetal Green genes per fetus (`random.Random(80000 + i).sample(panel_pool, 5)`) → $332 \times 5 = 1,660$ simulated gene-fetus pairs.
   - **Caveat:** Unsolved fetuses are **not** confirmed non-genetic ground truth, and uniform random PanelApp draws do not reflect the gene-length/mutational-burden distribution of real VCF-filtered VUSs.

4. **1,050 wrong-gene pairs from solved fetuses:**
   - For each of the 105 holdout diagnostic fetuses, the historical protocol sampled 10 genes from the 88 unique holdout solved genes excluding the fetus's own true gene(s) (`random.Random(90000 + idx_c).sample(other_solved, 10)`) → $105 \times 10 = 1,050$ pairs.

---

## 4. Overlap, Duplicate, Family, and Gene Sharing Audit

- **Unique `case_id`s:** `982 / 982` (0 duplicate IDs).
- **Study split disjointness:** Strictly disjoint (0 studies shared between curation and holdout; 0 excluded studies present).
- **Cross-split exact `(present, genes)` duplicates:** `0`.
- **Within-curation identical `(study, present, genes)` patterns:** 14 patterns accounting for 22 extra rows (e.g., 6 `Fu 2022` `TSC2` cases with a single identical HPO term; 3 `Fu 2022` `FGFR3` cases with 1 HPO term). These have distinct published `case_id`s and reflect recurrent single-feature presentations, **not** proven duplicate records, though published tables do **not** contain family/kinship IDs so covert relatedness (e.g., recurrent affected pregnancies in the same family) cannot be ruled out.
- **Gene sharing across splits:** 194 unique genes in curation (`FGFR3`: 31, `COL1A1`: 24, `KMT2D`: 15, `TSC2`: 10, `PTPN11`: 9), 88 unique genes in holdout (`KMT2D`: 5, `PTPN11`: 4, `COL4A1`: 3, `CHD7`: 2, `EFTUD2`: 2). **37 genes** overlap between curation and holdout → 54 holdout cases involve a seen gene, 51 holdout cases involve an unseen gene.
- **Multi-gene cases:** 5 in curation (`386`), 1 in holdout (`105`).

---

## 5. Missingness Table

| Field | Curation Diag (`n=386`) | Curation Calibrated (`n=383`) | Holdout Diag (`n=105`) | Holdout Unsolved (`n=332`) |
|---|---:|---:|---:|---:|
| `study`, `doi`, `case_id`, `category`, `pheno_source` | 100.0% | 100.0% | 100.0% | 100.0% |
| `genes` | 100.0% | 100.0% | 100.0% | 0.0% (expected) |
| `present` (HPO IDs) | 99.2% (383/386) | 100.0% (383/383) | 99.0% (104/105) | 99.1% (329/332) |
| `absent` (HPO IDs) | **0.3%** (1/386) | **0.3%** (1/383) | **0.0%** (0/105) | **0.6%** (2/332) |
| `uncertain` (HPO IDs) | 1.6% (6/386) | 0.8% (3/383) | 4.8% (5/105) | 3.0% (10/332) |
| `ga_weeks` | **0.0%** (0/386) | **0.0%** (0/383) | 44.8% (47/105) | 25.9% (86/332) |
| `inheritance` | 16.3% (63/386) | 15.7% (60/383) | 33.3% (35/105) | 0.3% (1/332) |
| `acmg` | 100.0% | 100.0% | 92.4% (97/105) | 19.9% (66/332) |
| `verbatim` | 100.0% | 100.0% | 67.6% (71/105) | 44.9% (149/332) |

> **Key Consequence of Missingness:** Because `ga_weeks` is 0% present in curation and `absent` HPOs are <1% across all splits, retrospective benchmark performance **does not validate** gestational-age-aware absence scoring in production.

---

## 6. Dated Data Dictionary (`2026-12-26`)

| Field | Type | Definition & Provenance |
|---|---|---|
| `study` | `str` | First-author + year identifier matching `STUDY_DOIS` in `src/fgt/fetal_kb.py` |
| `doi` | `str` | Publication DOI |
| `case_id` | `str` | Unique composite `<study>:<published_case_identifier>` (no patient names/MRNs/DOBs) |
| `category` | `enum` | `Diagnostic` (monogenic P/LP), `VUS`, or `Negative` (unsolved prenatal exome) |
| `genes` | `list[str]` | HGNC gene symbol(s) parsed by `parse_monogenic_genes()` (CNVs/aneuploidies excluded) |
| `ga_weeks` | `float \| null` | Gestational age in weeks at prenatal scan, when reported in source table |
| `present` | `list[str]` | HPO IDs (`HP:xxxxxxx`) reported as present (author HPOs or rule-extracted verbatim text) |
| `absent` | `list[str]` | HPO IDs explicitly reported absent |
| `uncertain` | `list[str]` | HPO IDs extracted with uncertainty markers |
| `pheno_source` | `str` | `author_hpo` or `rules_verbatim` |
| `inheritance` | `list[str]` | Reported inheritance mode(s) when present in source table |
| `acmg` | `str` | Published variant classification / ACMG evidence string if reported |
| `verbatim` | `str` | Short published phenotype text from source supplementary table |
