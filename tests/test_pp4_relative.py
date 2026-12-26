"""PP4 compares a gene with the whole fetal panel, and its top level gives 3 points."""
import json
import math
from pathlib import Path

import pytest

from fgt.multimodal import MultiModalFetalEngine, load_multimodal_engine
from fgt.pp4 import RELATIVE_METHOD, RELATIVE_PP4_LEVELS, assign_pp4_tier, relative_fit

ROOT = Path(__file__).resolve().parents[1]
THANATOPHORIC = ["HP:0000256", "HP:0002983", "HP:0000926"]


@pytest.fixture(scope="module")
def engine() -> MultiModalFetalEngine:
    return load_multimodal_engine()


def test_relative_fit_is_the_share_of_the_panel():
    panel = {"A": 1.0, "B": 1.0, "C": 1.0, "D": 1.0}
    assert math.exp(relative_fit(1.0, panel, "A")) == pytest.approx(0.25)
    assert math.exp(relative_fit(1.0, panel, "OFF_PANEL")) == pytest.approx(0.2)
    # The same score is worth less when more genes fit as well.
    assert relative_fit(3.0, {"A": 3.0, "B": 0.0}, "A") > relative_fit(3.0, {"A": 3.0, "B": 3.0}, "A")


def test_levels_give_fewer_points_than_their_cutoff_was_set_for():
    points = {"PP4_Strong": 4, "PP4_Moderate": 2}
    for level in RELATIVE_PP4_LEVELS:
        assert level["points"] < points[level["set_at"]]
        assert level["points_lr"] == pytest.approx(2.08 ** level["points"], abs=0.01)
    cal = json.loads((ROOT / "data" / "dev" / "pp4_calibration_v4.json").read_text(encoding="utf-8"))
    for model in cal["models"].values():
        assert model["method"] == RELATIVE_METHOD
        assert set(model["tiers"]) == {level["level"] for level in RELATIVE_PP4_LEVELS}
        for level in RELATIVE_PP4_LEVELS:
            entry = model["tiers"][level["level"]]
            if entry:
                assert entry["points"] == level["points"] and entry["interval_lo95_onesided"] >= level["set_at_lr"]


def test_level_follows_the_cutoffs():
    cal = {"method": RELATIVE_METHOD, "tiers": {
        "PP4_Moderate_Plus": {"points": 3, "threshold": -2.0, "upper_threshold": None, "interval_lr": 25.0, "interval_lo95_onesided": 19.0},
        "PP4_Supporting": {"points": 1, "threshold": -4.0, "upper_threshold": -2.0, "interval_lr": 6.0, "interval_lo95_onesided": 4.4}}}
    assert [assign_pp4_tier(x, cal)["pp4_points"] for x in (-1.0, -2.0, -2.01, -4.0, -4.01)] == [3, 3, 1, 1, 0]
    assert assign_pp4_tier(-9.0, cal)["pp4_tier"] == "PP4_NotMet"


def test_the_tool_reports_the_place_on_the_panel(engine: MultiModalFetalEngine):
    good = engine.assess_pp4(THANATOPHORIC, "FGFR3", ga_weeks=20.0)
    poor = engine.assess_pp4(THANATOPHORIC, "PKD1", ga_weeks=20.0)
    assert good["compared_with_panel"]["n_panel_genes"] == len(engine.fkb.panel_green_genes)
    assert good["compared_with_panel"]["place"] < poor["compared_with_panel"]["place"]
    assert good["pp4"]["score"] == good["compared_with_panel"]["relative_fit"]
    assert good["pp4"]["pp4_points"] <= 3 and poor["pp4"]["pp4_points"] == 0
    assert good["clinical_use_allowed"] is False


def test_an_older_calibration_file_is_not_accepted(engine: MultiModalFetalEngine, tmp_path: Path):
    dev = tmp_path / "dev"
    dev.mkdir()
    for f in (ROOT / "data" / "dev").glob("*.json"):
        if f.name != "pp4_calibration_v4.json":
            (dev / f.name).symlink_to(f)
    (dev / "pp4_calibration_v4.json").symlink_to(ROOT / "data" / "dev" / "pp4_v2_calibration_v3.json")
    (tmp_path / "raw").symlink_to(ROOT / "data" / "raw")
    old = MultiModalFetalEngine(engine.kb, engine.fkb, data_dir=tmp_path)
    found = old.assess_pp4(THANATOPHORIC, "FGFR3", ga_weeks=20.0)["pp4"]
    assert found["pp4_tier"] == "PP4_Withheld_Uncalibrated" and found["pp4_points"] == 0
