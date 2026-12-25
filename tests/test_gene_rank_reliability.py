"""The tool must say what its gene ranking is worth for the case in front of it.

Measured on phenopacket-store 0.1.19 (validation/run_validation.py, test 2): with one present
finding the causal gene reached the top 5 in 7.4% of 81 cases, with three or more in 7 of 8.
A ranked list returned with the same apparent confidence either way would mislead.
"""
from fgt.score import GENE_RANK_RELIABILITY, gene_rank_reliability


def test_bands_are_ordered():
    tops = [GENE_RANK_RELIABILITY[k]["top5"] for k in (1, 2, 3)]
    assert tops == sorted(tops), "more findings must not rank worse"
    ranks = [GENE_RANK_RELIABILITY[k]["median_rank"] for k in (1, 2, 3)]
    assert ranks == sorted(ranks, reverse=True), "median rank must improve with more findings"


def test_tier_for_each_case_size():
    assert gene_rank_reliability(0)["tier"] == "low"
    assert gene_rank_reliability(1)["tier"] == "low"
    assert gene_rank_reliability(2)["tier"] == "moderate"
    assert gene_rank_reliability(3)["tier"] == "usable"
    assert gene_rank_reliability(9)["tier"] == "usable"


def test_low_band_warns_against_narrowing():
    note = gene_rank_reliability(1)["note"]
    assert "do not narrow" in note
    assert "7.4%" in note and "78 of 4,559" in note


def test_reliability_reaches_the_score_and_the_packet():
    from fgt.pipeline import Triage
    from fgt.packet import build_packet
    t = Triage()
    res = t.run_terms(["HP:0002119"])
    gr = res["score"]["gene_rank_reliability"]
    assert gr["n_present"] == 1 and gr["tier"] == "low"
    assert gr["gene_pool"] == 4559

    findings = [{"hpo_id": "HP:0002119", "label": "Ventriculomegaly", "status": "present"}]
    packet = build_packet("test", 20.0, findings, res["score"], res["likelihood"],
                          res["recommendation"], t.kb.group_of, res["test_pathway"])
    assert packet["virtual_panel"]["gene_rank_reliability"]["tier"] == "low"


def test_more_findings_lift_the_band():
    from fgt.pipeline import Triage
    t = Triage()
    one = t.run_terms(["HP:0011428"])["score"]["gene_rank_reliability"]
    many = t.run_terms(["HP:0011428", "HP:0003026", "HP:0002980"])["score"]["gene_rank_reliability"]
    assert one["tier"] == "low" and many["tier"] == "usable"
