"""The pp4 step of validation/whole_path_eval.py: PP4 among the genes that carry a candidate variant."""
import math
import sys
from pathlib import Path

import pytest

pytest.importorskip("pysam")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))

from calibrate_pp4_relative import causal_found  # noqa: E402
from whole_path_eval import found_when_flagged, mean_over, pp4_figures, scored_run  # noqa: E402

from fgt.pp4 import RELATIVE_METHOD  # noqa: E402

PANEL = {"A", "B", "C", "D"}
Z = {"A": 2.0, "B": 2.0, "C": 0.0, "D": 0.0, "OFF": 2.0, "NOVEL": 9.0}
CAL = {"method": RELATIVE_METHOD, "tiers": {
    "PP4_Moderate_Plus": {"points": 3, "threshold": -1.0, "upper_threshold": None, "interval_lr": 25.0, "interval_lo95_onesided": 19.0},
    "PP4_Supporting": {"points": 1, "threshold": -2.0, "upper_threshold": -1.0, "interval_lr": 6.0, "interval_lo95_onesided": 4.4}}}


def can(gene: str) -> bool:
    return gene != "NOVEL"


def test_a_gene_is_compared_only_with_panel_genes_that_carry_a_candidate():
    run = scored_run(Z, PANEL, ["A", "C", "NOVEL"], "A", set(), can)
    whole, among = run["causal"]
    assert math.exp(whole) == pytest.approx(math.exp(2) / (2 * math.exp(2) + 2))
    assert math.exp(among) == pytest.approx(math.exp(2) / (math.exp(2) + 1))    # B and D carry nothing, so they are left out
    assert among > whole
    assert len(run["wrong"]) == 1                                               # C; the tool gives NOVEL no PP4


def test_a_gene_off_the_panel_is_added_and_a_lone_gene_has_the_whole_share():
    run = scored_run(Z, PANEL, ["OFF", "A"], "OFF", set(), can)
    assert math.exp(run["causal"][1]) == pytest.approx(0.5)
    assert scored_run(Z, PANEL, ["A"], "A", set(), can)["causal"][1] == pytest.approx(0.0)


def test_lost_causal_gene_and_unsolved_fetus_have_no_causal_score():
    assert scored_run(Z, PANEL, ["B", "C"], "A", set(), can)["causal"] is None
    unsolved = scored_run(Z, PANEL, ["B", "C"], None, set(), can)
    assert unsolved["causal"] is None and len(unsolved["wrong"]) == 2
    assert scored_run(Z, PANEL, ["A", "B"], "A", {"A", "B"}, can)["wrong"] == []     # a second causal gene is not a wrong gene


def test_found_when_flagged_is_causal_found_when_every_weight_is_one():
    causal = [3.0, 2.5, 1.0, 0.2, -0.5, 2.5]
    wrong = [2.9, 2.0, 1.5, 1.0, 0.9, 0.5, 0.1, 0.0, -1.0, -2.0] * 10
    for share in (0.01, 0.1, 0.2, 0.5):
        weighted = found_when_flagged([(x, 1.0) for x in causal], [(x, 1.0) for x in wrong], share)
        assert weighted == pytest.approx(causal_found(causal, wrong, share) / len(causal))


def test_runs_of_one_fetus_share_its_weight_and_a_lost_gene_is_never_found():
    wrong = [(0.0, 1.0)] * 99 + [(5.0, 1.0)]
    assert found_when_flagged([(6.0, 0.5), (6.0, 0.5), (-math.inf, 1.0)], wrong, 0.0) == pytest.approx(0.5)
    assert found_when_flagged([(6.0, 0.5), (1.0, 0.5), (1.0, 1.0)], wrong, 0.0) == pytest.approx(0.25)
    assert found_when_flagged([(-math.inf, 1.0)], [], 0.01) == 0.0
    # Weights decide the share flagged: the wrong gene at 5.0 is half of the weight in the first line, a tenth in the second.
    assert found_when_flagged([(4.0, 1.0)], [(0.0, 1.0), (5.0, 1.0)], 0.4) == 0.0
    assert found_when_flagged([(4.0, 1.0)], [(0.0, 9.0), (5.0, 1.0)], 0.4) == 1.0


def test_figures_for_a_family():
    solved = [{"weight": 0.5, "causal": (-0.5, -0.1), "wrong": [(-3.0, -2.0), (-1.5, -1.0)]},
              {"weight": 0.5, "causal": None, "wrong": [(-3.0, -2.0)]},
              {"weight": 1.0, "causal": (-1.5, -0.2), "wrong": [(-0.5, -0.3)]}]
    unsolved = [{"weight": 1.0, "causal": None, "wrong": [(-0.9, 0.0), (-4.0, -3.0)]},
                {"weight": 1.0, "causal": None, "wrong": [(-4.0, 0.0)]}]
    out = pp4_figures(solved, unsolved, CAL)
    top, low = out["pp4_now_at_its_cutoffs"]["PP4_Moderate_Plus"], out["pp4_now_at_its_cutoffs"]["PP4_Supporting"]
    assert top["causal_gene"] == pytest.approx(0.25) and low["causal_gene"] == pytest.approx(0.5)
    assert top["wrong_genes_in_solved_fetuses"] == pytest.approx(1 / 2.5) and low["wrong_genes_in_solved_fetuses"] == pytest.approx(0.5 / 2.5)
    assert top["wrong_genes_in_unsolved_fetuses"] == pytest.approx(1 / 3, abs=1e-4)
    assert top["unsolved_fetuses_with_such_a_gene"] == pytest.approx(0.5) and low["unsolved_fetuses_with_such_a_gene"] == 0.0
    found = out["causal_genes_found_when_this_share_of_wrong_genes_is_flagged"]
    assert set(found) == {"wrong_genes_in_solved_fetuses", "wrong_genes_in_unsolved_fetuses"}
    assert all(set(v) == {"whole_panel", "among_candidates"} for by_share in found.values() for v in by_share.values())
    # No cutoff on the share among candidates keeps both unsolved fetuses clear, because a lone gene has the whole share.
    assert found["wrong_genes_in_unsolved_fetuses"]["0.01"]["among_candidates"] == 0.0


def test_mean_over_families_keeps_the_shape():
    assert mean_over([{"a": {"b": 1.0, "c": 0.0}, "d": 2}, {"a": {"b": 0.0, "c": 1.0}, "d": 4}]) == {"a": {"b": 0.5, "c": 0.5}, "d": 3}
