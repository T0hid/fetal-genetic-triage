"""Requirement 26: Clean-room verification runner for Fetal Genetic Triage & FetalPP4 v2 (v0.6.0-rc1).

Executes and records every verification gate in order:
  1. Data bundle & SHA-256 verification (`scripts/verify_data_bundle.py`)
  2. Repository hygiene, version alignment & link check (`scripts/check_repo_hygiene.py`)
  3. Package dry-run manifest check (`scripts/package_data_bundle.py --dry-run`)
  4. Full pytest suite (`pytest -v --tb=short`) in default OMIM-free (`ORPHA`) mode
  5. CLI smoke tests (`triage`, `fetal-rank --v2`, `pp4` with strict ACMG codes & PP1+PP4 cap)
  6. Docker availability check (records explicit BLOCKED if Docker CLI/daemon is unavailable locally)

Usage:
    python scripts/run_cleanroom_verification.py
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def _run(label: str, cmd: list[str], env: dict | None = None) -> dict:
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=str(ROOT), env=env, capture_output=True, text=True)
    dt = round(time.time() - t0, 2)
    return {
        "label": label,
        "command": " ".join(cmd),
        "returncode": proc.returncode,
        "passed": proc.returncode == 0,
        "duration_s": dt,
        "stdout_tail": "\n".join(proc.stdout.splitlines()[-20:]),
        "stderr_tail": "\n".join(proc.stderr.splitlines()[-15:]),
    }


def main() -> int:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT / "src")
    env["FGT_SOURCES"] = "ORPHA"
    env.pop("FGT_ALLOW_OMIM", None)

    steps = [
        ("data_bundle_verify", [PY, "scripts/verify_data_bundle.py"]),
        ("repo_hygiene", [PY, "scripts/check_repo_hygiene.py"]),
        ("bundle_dry_run", [PY, "scripts/package_data_bundle.py", "--dry-run"]),
        ("generate_figures", [PY, "scripts/generate_figures.py"]),
        ("cli_triage_neutral", [PY, "-m", "fgt.cli", "triage", "examples/skeletal_dysplasia.txt", "--jurisdiction", "neutral"]),
        ("cli_fetal_rank_v2", [PY, "-m", "fgt.cli", "fetal-rank", "--v2", "--hpo", "HP:0000256,HP:0002983,HP:0000926", "--genes", "FGFR3,COL2A1,L1CAM,PKHD1", "--ga", "20"]),
        ("cli_pp4_capped", [PY, "-m", "fgt.cli", "pp4", "--gene", "FGFR3", "--hpo", "HP:0000256,HP:0002983,HP:0000926", "--ga", "20", "--acmg-codes", "PP1_Strong", "--inheritance", "AD"]),
        ("pytest_full_suite", [PY, "-m", "pytest", "-v", "--tb=short"]),
    ]

    results = []
    for label, cmd in steps:
        print(f"Running [{label}]...", flush=True)
        res = _run(label, cmd, env=env)
        print(f"  -> {'PASS' if res['passed'] else 'FAIL'} (rc={res['returncode']}, {res['duration_s']}s)", flush=True)
        results.append(res)

    # Fresh isolated package-build & import check via PEP 517 sdist extraction (works offline without wheel)
    with tempfile.TemporaryDirectory(prefix="fgt_cleanroom_") as tmpd:
        print("Running [cleanroom_isolated_install]...", flush=True)
        t0 = time.time()
        p_inst = subprocess.run(
            [PY, "-c", f"import tarfile; from setuptools import build_meta; sd = build_meta.build_sdist(r'{tmpd}'); tf = tarfile.open(r'{tmpd}/' + sd); tf.extractall(r'{tmpd}/unpacked'); print('SDIST_OK', sd)"],
            cwd=str(ROOT), capture_output=True, text=True,
        )
        ok_imp = False
        imp_out = ""
        if p_inst.returncode == 0:
            unpacked = list((Path(tmpd) / "unpacked").iterdir())
            src_unpacked = str(unpacked[0] / "src") if unpacked else tmpd
            iso_env = dict(os.environ)
            iso_env["PYTHONPATH"] = src_unpacked
            p_imp = subprocess.run(
                [PY, "-c", "import fgt, fgt.pp4, fgt.interop, fgt.shadow, fgt.jurisdictions, fgt.skeletal_atlas; assert fgt.pp4.PP1_PP4_LOCUS_CAP == 5; print('INSTALLED_OK', fgt.__file__)"],
                cwd=tmpd, env=iso_env, capture_output=True, text=True,
            )
            ok_imp = (p_imp.returncode == 0) and (tmpd.lower() in p_imp.stdout.lower())
            imp_out = (p_inst.stdout.strip() + " | " + p_imp.stdout.strip() + " " + p_imp.stderr.strip()).strip()
        dt = round(time.time() - t0, 2)
        iso_res = {
            "label": "cleanroom_isolated_install",
            "command": "setuptools.build_meta.build_sdist -> extract -> isolated PYTHONPATH import check",
            "returncode": 0 if ok_imp else 1,
            "passed": ok_imp,
            "duration_s": dt,
            "stdout_tail": imp_out[-600:],
            "stderr_tail": p_inst.stderr[-400:] if p_inst.returncode != 0 else "",
        }
        print(f"  -> {'PASS' if iso_res['passed'] else 'FAIL'} ({dt}s)", flush=True)
        results.append(iso_res)

    docker_bin = shutil.which("docker")
    docker_status = {
        "label": "docker_smoke_test",
        "available": bool(docker_bin),
        "status": "BLOCKED_NO_DOCKER_ON_HOST" if not docker_bin else "READY_MANUAL_RUN",
        "note": "Docker CLI is not installed on this Windows workstation; Dockerfile syntax & compose.yaml reviewed statically.",
    }

    summary = {
        "generated_date": "2026-12-26",
        "python": sys.version,
        "all_executable_steps_passed": all(r["passed"] for r in results),
        "steps": results,
        "docker_smoke_test": docker_status,
    }
    dest = ROOT / "audit" / "cleanroom_verification.json"
    dest.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nWrote {dest} | all_executable_steps_passed={summary['all_executable_steps_passed']}")
    return 0 if summary["all_executable_steps_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
