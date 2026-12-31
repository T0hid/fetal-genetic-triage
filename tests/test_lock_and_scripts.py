"""The lock file must name versions that can exist, and a script that needs outside files must say so."""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_typing_extensions_meets_what_the_other_packages_ask_for():
    pins = dict(re.findall(r"^([A-Za-z0-9_.-]+)==([\w.]+)$", (ROOT / "requirements-lock.txt").read_text(encoding="utf-8"), re.M))
    assert int(pins["typing_extensions"].split(".")[0]) >= 4  # pydantic needs 4.x; no 0.x release has this number


def test_the_benchmark_says_which_files_are_missing(tmp_path):
    done = subprocess.run([sys.executable, str(ROOT / "validation" / "run_comparator_benchmark.py"), "--caches", str(tmp_path)],
                          capture_output=True, text=True, check=False)
    assert done.returncode == 1
    assert "exomiser_official_holdout.json" in done.stderr and "--caches" in done.stderr and "Traceback" not in done.stderr
