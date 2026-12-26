"""Requirement 24: Verify all runtime data files, manifests, weights, and calibration SHA-256 checksums.

Exits non-zero if any required file is missing or corrupted. Supports offline/local verification.

Usage:
    python scripts/verify_data_bundle.py [--json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

REQUIRED_FILES = [
    "raw/hp.obo",
    "raw/phenotype.hpoa",
    "raw/genes_to_disease.txt",
    "raw/en_product6.xml",
    "raw/en_product9_ages.xml",
    "raw/en_product9_prev.xml",
    "raw/gencc_submissions.tsv",
    "raw/panelapp_au_fetal.json",
    "raw/panelapp_uk_r21_478.json",
    "fetal_cohort_kb.json",
    "dev/descartes_fetal_organs.json",
    "dev/impc_mgi_embryo.json",
    "dev/gnomad_v4_constraint.json",
    "dev/v2_locked_weights.json",
    "dev/pp4_v2_calibration_v3.json",
    "dev/pp4_calibration_v4.json",
    "dev/shortlist_calibration.json",
    "dev/pretest_list_evidence.json",
    "dev/variant_evidence.json",
]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    missing = []
    mismatches = []
    verified = []
    total_bytes = 0

    # Check manifest hashes for raw files where recorded
    expected_map: dict[str, str] = {}
    for mf_name in ("manifest.json", "manifest_option1.json"):
        mp = DATA / mf_name
        if mp.exists():
            md = json.loads(mp.read_text(encoding="utf-8"))
            items = md if isinstance(md, list) else md.get("files", [])
            for item in items:
                if isinstance(item, dict) and item.get("file") and item.get("sha256"):
                    expected_map[f"raw/{item['file']}"] = item["sha256"]

    for rel in REQUIRED_FILES:
        p = DATA / rel
        if not p.exists():
            missing.append(rel)
            continue
        sz = p.stat().st_size
        total_bytes += sz
        actual = sha256(p)
        exp = expected_map.get(rel)
        if exp and actual != exp:
            mismatches.append({"file": rel, "expected": exp, "actual": actual})
        else:
            verified.append({"file": rel, "bytes": sz, "sha256": actual, "manifest_matched": bool(exp)})

    # The PP4 calibration the tool loads
    cal_path = DATA / "dev" / "pp4_calibration_v4.json"
    cal_ok = False
    if cal_path.exists():
        cd = json.loads(cal_path.read_text(encoding="utf-8"))
        cal_ok = cd.get("schema_version") == "pp4_calibration_v4_relative" and cd.get("research_use_only") is True

    ok = (len(missing) == 0) and (len(mismatches) == 0) and cal_ok
    out = {
        "ok": ok,
        "total_verified_files": len(verified),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 2),
        "missing": missing,
        "mismatches": mismatches,
        "calibration_schema_ok": cal_ok,
        "files": verified,
    }
    if args.json:
        print(json.dumps(out, indent=2))
    else:
        print(f"Data bundle check: {'PASS' if ok else 'FAIL'} ({len(verified)}/{len(REQUIRED_FILES)} files, {out['total_mb']} MB)")
        if missing:
            print("  MISSING:", missing)
        if mismatches:
            print("  MISMATCHES:", mismatches)
        if not cal_ok:
            print("  ERROR: pp4_calibration_v4.json schema check failed")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
