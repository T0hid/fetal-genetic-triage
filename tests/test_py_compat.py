"""Lowest supported Python (requires-python in pyproject.toml) must compile every file.

tower1 runs Python 3.11, which rejects syntax that 3.12 accepts (for example the
same quote type nested inside an f-string). This test runs the 3.11 compiler when
one is installed; CI runs the whole suite on 3.11 as well.
"""
import sys
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MIN = "3.11"
COMPILER = sys.executable if sys.version_info[:2] == (3, 11) else shutil.which(f"python{MIN}")


def test_requires_python_matches_minimum():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert f'requires-python = ">={MIN}"' in text


@pytest.mark.skipif(COMPILER is None, reason=f"python{MIN} not installed")
def test_all_code_compiles_on_minimum_python():
    dirs = [str(ROOT / d) for d in ("src", "scripts", "tests", "validation") if (ROOT / d).exists()]
    r = subprocess.run([COMPILER, "-m", "compileall", "-q", "-f", "-d", "chk", *dirs],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
