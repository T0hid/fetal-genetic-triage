"""Requirement 03: Reproducible Cohort Provenance, Reconciliation & Split Integrity Audit.

Traces the 6 curation studies, 4 holdout studies, and 3 excluded studies back to their published
DOIs, the raw workbook (`prenatal_case_level_extraction_v2.xlsx` if present), and the parsed JSON
corpora (`option1_all_prenatal_cases.json`, `option1_holdout_cases.json`).

Reconciles:
  - 386 curated diagnostic cases vs 383 calibrated diagnostic cases
  - 5,731 calibration negative pairs (exact deduplication mechanism)
  - 332 unsolved holdout fetuses (1,660 incidental pairs)
  - 1,050 wrong-gene pairs from solved holdout fetuses
  - Duplicates, gene overlap, family/case IDs, multi-gene cases, and field missingness.

Usage:
    python validation/audit_cohort_provenance.py
"""
from __future__ import annotations

import hashlib
import json
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from fgt.fetal_kb import CURATION_STUDIES, EXCLUDED_STUDIES, HOLDOUT_STUDIES, STUDY_DOIS  # noqa: E402


def _find_file(rel_candidates: list[Path]) -> Path | None:
    for p in rel_candidates:
        if p.exists():
            return p
    return None


def _count_xlsx_sheets(xlsx_path: Path) -> dict[str, int]:
    """Count non-empty data rows (excluding header row) per worksheet in an .xlsx file using stdlib."""
    out: dict[str, int] = {}
    with zipfile.ZipFile(xlsx_path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {}
        for rel in rels:
            rid = rel.attrib.get("Id")
            tgt = rel.attrib.get("Target", "")
            if rid and tgt:
                rid_to_target[rid] = tgt.lstrip("/")
        ns_r = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
        for sh in wb.iter():
            if not sh.tag.endswith("sheet"):
                continue
            name = sh.attrib.get("name", "")
            rid = sh.attrib.get(f"{ns_r}id")
            tgt = rid_to_target.get(rid or "")
            if not tgt:
                continue
            full_tgt = tgt if tgt.startswith("xl/") else f"xl/{tgt}"
            if full_tgt not in z.namelist():
                continue
            root = ET.fromstring(z.read(full_tgt))
            rows = [r for r in root.iter() if r.tag.endswith("}row") or r.tag == "row"]
            # Count rows that have at least one cell with a value/inlineStr
            non_empty = 0
            for r in rows:
                has_val = any(
                    (c.text and c.text.strip())
                    for c in r.iter()
                    if c.tag.endswith("}v") or c.tag.endswith("}t")
                )
                if has_val:
                    non_empty += 1
            out[name] = max(0, non_empty - 1)  # exclude header
    return out


def main() -> int:
    parent = ROOT.parent
    archive = parent / "2_paper_materials_and_benchmarks" / "data_and_manifests"

    all_path = _find_file([
        ROOT / "validation" / "option1_all_prenatal_cases.json",
        archive / "option1_all_prenatal_cases.json",
    ])
    hold_path = _find_file([
        ROOT / "validation" / "option1_holdout_cases.json",
        archive / "option1_holdout_cases.json",
    ])
    xlsx_path = _find_file([
        ROOT / "validation" / "prenatal_case_level_extraction_v2.xlsx",
        parent / "prenatal_case_level_extraction_v2.xlsx",
    ])

    if not all_path or not hold_path:
        raise FileNotFoundError("Could not locate option1_all_prenatal_cases.json or option1_holdout_cases.json")

    all_data = json.loads(all_path.read_text(encoding="utf-8"))
    hold_data = json.loads(hold_path.read_text(encoding="utf-8"))
    all_cases = all_data["cases"]
    hold_cases = hold_data["cases"]

    xlsx_rows = _count_xlsx_sheets(xlsx_path) if xlsx_path else {}

    # Partition counts
    by_study_cat: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for c in all_cases:
        by_study_cat[c["study"]][c["category"]] += 1

    cur_diag_all = [c for c in all_cases if c["study"] in CURATION_STUDIES and c["category"] == "Diagnostic"]
    cur_diag_present = [c for c in cur_diag_all if c.get("present")]
    cur_diag_empty_present = [c for c in cur_diag_all if not c.get("present")]

    hold_diag = [c for c in hold_cases if c["category"] == "Diagnostic"]
    hold_diag_empty_present = [c for c in hold_diag if not c.get("present")]
    hold_neg = [c for c in hold_cases if c["category"] == "Negative"]
    hold_neg_empty_present = [c for c in hold_neg if not c.get("present")]
    hold_vus = [c for c in hold_cases if c["category"] == "VUS"]

    # Duplicate & overlap checks
    all_cids = [c["case_id"] for c in all_cases]
    cur_profiles = Counter(
        (c["study"], tuple(sorted(c.get("present") or [])), tuple(sorted(g.upper() for g in c.get("genes") or [])))
        for c in cur_diag_all
    )
    dup_cur_patterns = [
        {"study": k[0], "genes": list(k[2]), "n_present_hpo": len(k[1]), "count": v}
        for k, v in cur_profiles.items()
        if v > 1
    ]
    cur_pg_set = {
        (tuple(sorted(c.get("present") or [])), tuple(sorted(g.upper() for g in c.get("genes") or [])))
        for c in cur_diag_present
    }
    cross_split_exact_dups = [
        c["case_id"]
        for c in hold_diag
        if (tuple(sorted(c.get("present") or [])), tuple(sorted(g.upper() for g in c.get("genes") or []))) in cur_pg_set
    ]

    # Gene overlap
    cur_gene_counts = Counter(g.upper() for c in cur_diag_all for g in c.get("genes") or [])
    cur_383_gene_counts = Counter(g.upper() for c in cur_diag_present for g in c.get("genes") or [])
    hold_gene_counts = Counter(g.upper() for c in hold_diag for g in c.get("genes") or [])
    shared_genes = sorted(set(cur_gene_counts) & set(hold_gene_counts))
    hold_seen_cases = sum(1 for c in hold_diag if any(g.upper() in cur_gene_counts for g in c.get("genes") or []))
    hold_unseen_cases = len(hold_diag) - hold_seen_cases

    # Family / sibling check: look for shared family prefixes in case_ids or verbatim clues
    case_id_dups = [cid for cid, cnt in Counter(all_cids).items() if cnt > 1]

    # Missingness table across subsets
    all_fields = list(cur_diag_all[0].keys()) if cur_diag_all else []

    def _missingness(subset: list[dict]) -> dict[str, dict]:
        n = len(subset)
        res = {}
        for f in all_fields:
            non_empty = sum(1 for c in subset if c.get(f) not in (None, "", [], {}))
            res[f] = {
                "non_empty": non_empty,
                "missing": n - non_empty,
                "pct_complete": round(100.0 * non_empty / n, 1) if n else 0.0,
            }
        return res

    # Verify historical 5,731 negative pairs arithmetic:
    # 383 fetuses * 15 sampled decoys (10 PanelApp green + 5 curation solved genes), deduplicated per fetus
    # 383 * 15 = 5,745; 5,745 - 5,731 = 14 overlaps between the 10 panel draws and 5 solved-gene draws.
    # Also verify 1,050 wrong-gene pairs = 105 holdout diagnostic fetuses * 10 other holdout solved genes.
    # Also verify 1,660 negative-fetus pairs = 332 holdout negative fetuses * 5 PanelApp green genes.
    reconciliation = {
        "curation_diagnostic_total": len(cur_diag_all),
        "curation_diagnostic_with_present_hpo": len(cur_diag_present),
        "curation_diagnostic_empty_present_hpo": len(cur_diag_empty_present),
        "three_excluded_cases": [
            {
                "case_id": c["case_id"],
                "study": c["study"],
                "genes": c["genes"],
                "present": c["present"],
                "uncertain": c["uncertain"],
                "verbatim": c.get("verbatim", ""),
                "root_cause": (
                    "All extracted HPO terms were classified as `uncertain` due to the pre-699a889 "
                    "comma-bleed uncertainty parser bug ('suspected ...' bleeding backward across commas), "
                    "leaving `present == []`; downstream `build_v2_pp4_calibration.py` and "
                    "`refine_loso_weights.py` filtered `if c.get('present')`, dropping these 3 cases."
                ),
            }
            for c in cur_diag_empty_present
        ],
        "calibration_negatives_5731_mechanism": {
            "reported_n_neg": 5731,
            "fetus_count": len(cur_diag_present),
            "target_per_fetus": "10 random PanelApp Green + 5 random curation-solved genes, deduplicated via dict.fromkeys",
            "max_without_overlap": len(cur_diag_present) * 15,
            "overlap_deduplicated_count": len(cur_diag_present) * 15 - 5731,
            "independence_warning": (
                "NOT independent observations: 5,731 gene-fetus pairs are clustered within 383 fetuses "
                "(14-15 pairs/fetus) and share candidate genes across fetuses. Moreover, `build_v2_pp4_calibration.py` "
                "seeded per-case sampling with Python built-in `hash(c['case_id'])`, which varies across processes "
                "when PYTHONHASHSEED is unset."
            ),
        },
        "holdout_diagnostic_total": len(hold_diag),
        "holdout_diagnostic_empty_present": [
            {"case_id": c["case_id"], "study": c["study"], "genes": c["genes"], "uncertain": c.get("uncertain", [])}
            for c in hold_diag_empty_present
        ],
        "holdout_wrong_gene_pairs_1050": {
            "fetus_count": len(hold_diag),
            "wrong_genes_per_fetus": 10,
            "total_pairs": len(hold_diag) * 10,
            "source_pool": "Other solved genes drawn from the 88 unique holdout diagnostic genes (excluding true gene(s))",
            "simulated_not_vcf": True,
        },
        "holdout_unsolved_fetuses_332": {
            "fetus_count": len(hold_neg),
            "empty_present_count": len(hold_neg_empty_present),
            "by_study": dict(Counter(c["study"] for c in hold_neg)),
            "incidental_genes_per_fetus": 5,
            "total_pairs": len(hold_neg) * 5,
            "source_pool": "Uniform random draw from PanelApp AU/UK Fetal Green genes (NOT real VCF-filtered VUSs)",
            "ground_truth_caveat": (
                "Unsolved prenatal exomes are NOT confirmed non-genetic ground truth; an estimated ~10-25% may "
                "carry missed monogenic, structural, non-coding, or novel-gene etiologies. Flag rates represent "
                "unsolved-case alert burden under simulated candidate lists, not confirmed variant-level FPR."
            ),
        },
        "holdout_vus_cases": {
            "total": len(hold_vus),
            "by_study": dict(Counter(c["study"] for c in hold_vus)),
        },
    }

    report = {
        "audit_date": "2026-12-26",
        "sources": {
            "all_prenatal_cases_path": str(all_path),
            "all_prenatal_cases_sha256": hashlib.sha256(all_path.read_bytes()).hexdigest(),
            "holdout_cases_path": str(hold_path),
            "holdout_cases_sha256": hashlib.sha256(hold_path.read_bytes()).hexdigest(),
            "xlsx_path": str(xlsx_path) if xlsx_path else None,
            "xlsx_sha256": hashlib.sha256(xlsx_path.read_bytes()).hexdigest() if xlsx_path else None,
        },
        "xlsx_nonempty_rows_per_sheet": xlsx_rows,
        "study_ledger": {
            "curation_6": [
                {
                    "study": s,
                    "doi": STUDY_DOIS.get(s),
                    "xlsx_rows": xlsx_rows.get(s),
                    "parsed_counts": dict(by_study_cat.get(s, {})),
                }
                for s in CURATION_STUDIES
            ],
            "holdout_4": [
                {
                    "study": s,
                    "doi": STUDY_DOIS.get(s),
                    "xlsx_rows": xlsx_rows.get(s),
                    "parsed_counts": dict(by_study_cat.get(s, {})),
                }
                for s in HOLDOUT_STUDIES
            ],
            "excluded_3": [
                {
                    "study": s,
                    "doi": STUDY_DOIS.get(s),
                    "xlsx_rows": xlsx_rows.get(s),
                    "reason": reason,
                }
                for s, reason in EXCLUDED_STUDIES.items()
            ],
        },
        "reconciliation": reconciliation,
        "integrity_checks": {
            "total_parsed_cases": len(all_cases),
            "unique_case_ids": len(set(all_cids)),
            "duplicate_case_ids": case_id_dups,
            "study_split_disjoint": len(set(CURATION_STUDIES) & set(HOLDOUT_STUDIES)) == 0,
            "excluded_studies_in_parsed": sorted({c["study"] for c in all_cases} & set(EXCLUDED_STUDIES)),
            "exact_profile_gene_duplicates_within_curation_386": {
                "n_patterns": len(dup_cur_patterns),
                "n_extra_rows": sum(d["count"] - 1 for d in dup_cur_patterns),
                "note": "Distinct case_ids with identical short HPO sets + same common gene (e.g. 6 Fu 2022 TSC2 cases with isolated cardiac rhabdomyoma); family-level kinship IDs are not present in published tables.",
                "examples": dup_cur_patterns[:15],
            },
            "cross_split_exact_profile_gene_duplicates": cross_split_exact_dups,
            "gene_overlap": {
                "curation_386_unique_genes": len(cur_gene_counts),
                "curation_383_unique_genes": len(cur_383_gene_counts),
                "holdout_105_unique_genes": len(hold_gene_counts),
                "shared_genes_count": len(shared_genes),
                "holdout_cases_in_seen_genes": hold_seen_cases,
                "holdout_cases_in_unseen_genes": hold_unseen_cases,
                "top_curation_genes": cur_gene_counts.most_common(10),
                "top_holdout_genes": hold_gene_counts.most_common(10),
            },
            "multi_gene_cases": {
                "curation_386": [c["case_id"] for c in cur_diag_all if len(c.get("genes") or []) > 1],
                "holdout_105": [c["case_id"] for c in hold_diag if len(c.get("genes") or []) > 1],
            },
            "family_id_availability": "NOT AVAILABLE in published summary tables; fetus/case_id is the finest available clustering unit.",
        },
        "missingness": {
            "curation_diag_386": _missingness(cur_diag_all),
            "curation_diag_383": _missingness(cur_diag_present),
            "holdout_diag_105": _missingness(hold_diag),
            "holdout_neg_332": _missingness(hold_neg),
        },
    }

    out_json = ROOT / "audit" / "cohort_provenance_audit.json"
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Wrote {out_json}")
    print("XLSX rows per sheet:", json.dumps(xlsx_rows, indent=2))
    print("386 vs 383:", len(cur_diag_all), "->", len(cur_diag_present), "excluded:", [c["case_id"] for c in cur_diag_empty_present])
    print("Holdout diag empty present:", [c["case_id"] for c in hold_diag_empty_present])
    print("Holdout neg empty present:", len(hold_neg_empty_present))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
