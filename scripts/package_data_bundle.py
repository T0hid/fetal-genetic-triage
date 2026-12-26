"""Requirement 24: Prepare a versioned local data bundle archive & SHA-256 manifest for GitHub Releases / Zenodo.

NEVER uploads anything automatically and NEVER rewrites Git history.
Verifies clean restore into a temporary directory before reporting success.

Usage:
    python scripts/package_data_bundle.py --version v0.6.0-rc1 --out-dir dist/
"""
from __future__ import annotations

import argparse
import hashlib
import json
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

REDISTRIBUTABLE_INCLUDE = [
    "manifest.json",
    "manifest_dev_layers.json",
    "manifest_option1.json",
    "fetal_cohort_kb.json",
    "dev/descartes_fetal_organs.json",
    "dev/impc_mgi_embryo.json",
    "dev/gnomad_v4_constraint.json",
    "dev/v2_locked_weights.json",
    "dev/pp4_v2_calibration_v3.json",
    "dev/pp4_calibration_v4.json",
    "dev/pp4_v2_calibration.json",
    "dev/shortlist_calibration.json",
    "dev/pretest_list_evidence.json",
    "dev/variant_evidence.json",
    "pp4_calibration.json",
    "raw/hp.obo",
    "raw/phenotype.hpoa",
    "raw/genes_to_disease.txt",
    "raw/en_product6.xml",
    "raw/en_product9_ages.xml",
    "raw/en_product9_prev.xml",
    "raw/gencc_submissions.tsv",
    "raw/panelapp_au_fetal.json",
    "raw/panelapp_uk_r21_478.json",
]


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="v0.6.0-rc1")
    ap.add_argument("--out-dir", type=Path, default=ROOT / "dist")
    ap.add_argument("--dry-run", action="store_true", help="Inventory and verify manifest without writing tarball")
    args = ap.parse_args()

    entries = []
    missing = []
    for rel in REDISTRIBUTABLE_INCLUDE:
        p = DATA / rel
        if not p.exists():
            missing.append(rel)
            continue
        entries.append({"file": rel, "bytes": p.stat().st_size, "sha256": _sha256(p)})

    if missing:
        raise SystemExit(f"Cannot package bundle; missing files: {missing}")

    manifest = {
        "bundle_version": args.version,
        "redistribution_note": (
            "Check SOURCES.md and audit/LICENSING_INVENTORY.md before public upload (especially HPO "
            "custom licence terms and OMIM-keyed rows inside phenotype.hpoa)."
        ),
        "n_files": len(entries),
        "total_bytes": sum(e["bytes"] for e in entries),
        "files": entries,
    }
    if args.dry_run:
        print(json.dumps({"dry_run": True, "n_files": len(entries), "total_mb": round(manifest["total_bytes"] / 1e6, 2)}, indent=2))
        return 0

    args.out_dir.mkdir(parents=True, exist_ok=True)
    tar_path = args.out_dir / f"fgt-data-bundle-{args.version}.tar.gz"
    man_path = args.out_dir / f"fgt-data-bundle-{args.version}.manifest.json"

    with tarfile.open(tar_path, "w:gz") as tf:
        for e in entries:
            tf.add(DATA / e["file"], arcname=f"data/{e['file']}")

    # Verify clean restore into temp directory
    with tempfile.TemporaryDirectory(prefix="fgt_restore_check_") as td:
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(td)
        for e in entries:
            restored = Path(td) / "data" / e["file"]
            assert restored.exists() and _sha256(restored) == e["sha256"], f"Restore mismatch: {e['file']}"

    manifest["archive_file"] = tar_path.name
    manifest["archive_bytes"] = tar_path.stat().st_size
    manifest["archive_sha256"] = _sha256(tar_path)
    man_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Packaged & verified clean restore: {tar_path} ({round(tar_path.stat().st_size / 1e6, 2)} MB, sha256={manifest['archive_sha256'][:16]}...)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
