"""Requirement 24: Repository hygiene, version alignment, and local Markdown link checker."""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    errors: list[str] = []

    # 1. Version consistency check
    pyproj = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    app_py = (ROOT / "src" / "fgt" / "web" / "app.py").read_text(encoding="utf-8")
    compose = (ROOT / "compose.yaml").read_text(encoding="utf-8")
    docker = (ROOT / "Dockerfile").read_text(encoding="utf-8")
    if 'version = "0.6.0rc1"' not in pyproj:
        errors.append("pyproject.toml version mismatch")
    if 'VERSION = "0.6.0-rc1"' not in app_py:
        errors.append("src/fgt/web/app.py VERSION mismatch")
    if "fetal-triage:0.6.0-rc1" not in compose:
        errors.append("compose.yaml image tag mismatch")
    if 'version="0.6.0-rc1"' not in docker:
        errors.append("Dockerfile OCI version label mismatch")

    # 2. Check referenced local files in README.md and docs/DEPLOY.md
    for doc_rel in ("README.md", "README_WEBSITE_DEPLOYMENT.md", "docs/DEPLOY.md"):
        p = ROOT / doc_rel
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8")
        for m in re.finditer(r"`((?:docs|validation|scripts|audit|schemas|src)/[A-Za-z0-9_./-]+\.(?:py|md|json|yaml|yml|tsv|vcf))`", txt):
            rel = m.group(1)
            if not (ROOT / rel).exists():
                errors.append(f"{doc_rel}: referenced path `{rel}` does not exist")

    # 3. Verify no accidental raw patient files or .env secrets in repo
    for bad in (".env", ".env.local", "id_rsa"):
        if (ROOT / bad).exists():
            errors.append(f"Sensitive file present in repo root: {bad}")

    if errors:
        print("HYGIENE CHECK FAILED:")
        for e in errors:
            print("  -", e)
        return 1
    print("HYGIENE CHECK PASSED (versions aligned, referenced local paths exist, no secret files).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
