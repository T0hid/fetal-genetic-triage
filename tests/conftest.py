import pytest

from fgt.kb import build_kb
from fgt.score import Scorer
from fgt.calibrate import Calibrator


@pytest.fixture(scope="session")
def kb():
    return build_kb()


@pytest.fixture(scope="session")
def scorer(kb):
    return Scorer(kb)


@pytest.fixture(scope="session")
def calibrator(scorer):
    return Calibrator(scorer)
