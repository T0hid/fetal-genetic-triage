"""Four-step test pathway: evidence file integrity, pooling, and the suggested order."""
from pathlib import Path

import pytest

from fgt.kb import load_resource
from fgt.pathway import Estimate, PathwayModel, combine
from fgt.pipeline import Triage

EX = Path(__file__).resolve().parents[1] / "examples"
EV = load_resource("test_pathway_evidence.json")


@pytest.fixture(scope="module")
def triage():
    return Triage()


def _e(v, lo=None, hi=None, n=None, pooled=True):
    return Estimate("x", "x", "10.0/x", v, lo, hi, n, "", pooled)


def test_every_estimate_has_a_logged_source_with_doi():
    src = EV["sources"]
    assert all((s.get("doi", "").startswith("10.") or s.get("url", "").startswith("https://")) and s["cite"] for s in src.values())
    items = [e for g in EV["groups"].values() for k in ("aneuploidy", "cnv", "monogenic") for e in g[k]]
    items += EV["fallback"]["cnv"] + EV["hallmark_findings"]
    items += list(EV["panel_groups"].values()) + list(EV["not_panel"].values())
    assert items and all(e["src"] in src for e in items)
    for e in items:
        if "value" in e:
            assert 0 <= e["value"] <= 1
            if "ci" in e:
                assert e["ci"][0] <= e["value"] <= e["ci"][1]
        if "x" in e:
            assert 0 <= e["x"] <= e["n"]


def test_every_phenotype_group_has_evidence(kb):
    for g in kb.mellis["groups"]:
        assert g in EV["groups"], g
        assert EV["groups"][g]["monogenic"], g
    assert "Unclassified" in EV["groups"]


def test_hallmark_labels_resolve(kb):
    model = PathwayModel(kb)
    assert len(model.hallmarks) == len(EV["hallmark_findings"])


def test_combine_single_and_multiple_sources():
    one = combine("m", [_e(0.3, 0.2, 0.4)], "group")
    assert abs(one.value - 0.3) < 0.01 and one.low < 0.3 < one.high and "One source" in one.agreement
    two = combine("m", [_e(0.29, 0.22, 0.35), _e(0.33, 0.27, 0.40)], "group")
    assert 0.29 <= two.value <= 0.33 and "agree" in two.agreement
    far = combine("m", [_e(0.10, 0.05, 0.15, n=200), _e(0.50, 0.40, 0.60, n=200)], "group")
    assert "differ" in far.agreement and far.high - far.low > 0.2
    ctx = combine("m", [_e(0.2, pooled=False)], "group")
    assert ctx.value is None and ctx.estimates
    none = combine("m", [], "group")
    assert none.value is None and none.basis == "none"


def _run(triage, name, **kw):
    return triage.run((EX / name).read_text(), **kw)["test_pathway"]


def test_shares_add_up_and_steps_are_ordered(triage):
    for name in ("skeletal_dysplasia.txt", "multisystem.txt", "isolated_mild_vm.txt"):
        tp = _run(triage, name)
        sh = tp["shares"]
        tot = (sh["aneuploidy"] or 0) + sh["cnv"] + sh["monogenic"] + sh["not_found"]
        assert abs(tot - 1) < 0.005
        assert [s["tier"] for s in tp["steps"]] == [1, 2, 3, 4]
        orders = sorted(s["order"] for s in tp["steps"] if s["order"])
        assert orders == list(range(1, len(orders) + 1))
        assert tp["summary"].endswith(".") and tp["limits"] and tp["guidelines"]


def test_skeletal_points_to_sequencing(triage):
    tp = _run(triage, "skeletal_dysplasia.txt")
    st = {s["tier"]: s for s in tp["steps"]}
    assert tp["group"] == "Skeletal"
    assert st[4]["action"] in ("parallel", "if_normal") and st[4]["finds_cause"] >= 0.25
    assert tp["panel"]["suggested"] and tp["panel"]["genes_tier1"]
    # once microarray is done, a panel is offered before exome
    tp2 = _run(triage, "skeletal_dysplasia.txt", cma_done=True)
    st2 = {s["tier"]: s for s in tp2["steps"]}
    assert st2[2]["action"] == "done" and st2[1]["action"] == "done"
    assert 0 < st2[3]["order"] < st2[4]["order"]


def test_hallmark_finding_puts_rapid_test_first(triage):
    # The original example only suspects AVSD. The override requires confirmation.
    report = (EX / "multisystem.txt").read_text()
    assert _run(triage, "multisystem.txt")["causes"]["aneuploidy"]["basis"] == "group"
    tp = triage.run(report.replace("Possible atrioventricular", "Atrioventricular"))["test_pathway"]
    st = {s["tier"]: s for s in tp["steps"]}
    assert tp["causes"]["aneuploidy"]["basis"] == "finding"
    assert st[1]["action"] == "first" and st[1]["order"] == 1
    assert st[3]["action"] == "not_needed"  # several body systems


def test_cfdna_low_risk_makes_rapid_test_optional(triage):
    tp = _run(triage, "multisystem.txt", cfdna_low_risk=True)
    st = {s["tier"]: s for s in tp["steps"]}
    assert st[1]["action"] == "optional"
    assert any("Cell-free DNA" in r for r in st[1]["reasons"])


def test_mild_isolated_finding_does_not_push_exome(triage):
    tp = _run(triage, "isolated_mild_vm.txt")
    st = {s["tier"]: s for s in tp["steps"]}
    assert st[2]["action"] == "first"
    assert st[4]["action"] in ("consider", "not_needed")


def test_packet_carries_test_order(triage):
    res = triage.run((EX / "skeletal_dysplasia.txt").read_text())
    t = res["referral_packet"]["test"]
    assert t["suggestion"] == res["test_pathway"]["summary"]
    assert len(t["order"]) == 4 and "cause_shares" in t


def test_soft_marker_only_after_low_chance_nipt_makes_microarray_optional(triage):
    # RANZCOG C-Obs 35 p.28: soft markers after low-probability screening; diagnostic testing is a choice
    kb = triage.kb
    hid = kb.ont.id_for_label("Echogenic fetal bowel")
    out = triage.run_terms([hid], [], [], cfdna_low_risk=True)
    tp = out["test_pathway"]
    cma = next(s for s in tp["steps"] if s["tier"] == 2)
    assert cma["action"] == "optional"
    assert "p.28" in tp["summary"]
    out2 = triage.run_terms([hid], [], [])
    cma2 = next(s for s in out2["test_pathway"]["steps"] if s["tier"] == 2)
    assert cma2["action"] == "first"


def test_structural_anomaly_keeps_microarray_after_low_chance_nipt(triage):
    # RANZCOG C-Obs 35 Recommendation 9 (p.26) and p.27
    kb = triage.kb
    hid = kb.ont.id_for_label("Tetralogy of Fallot")
    tp = triage.run_terms([hid], [], [], cfdna_low_risk=True)["test_pathway"]
    cma = next(s for s in tp["steps"] if s["tier"] == 2)
    assert cma["action"] in ("first", "next")
    assert any("Recommendation 9" in r for r in cma["reasons"])
    assert any("p.27" in r for r in cma["reasons"])


def test_guidelines_cite_ranzcog_cobs35_with_pages(triage):
    kb = triage.kb
    tp = triage.run_terms([kb.ont.id_for_label("Tetralogy of Fallot")], [], [])["test_pathway"]
    g = next(x for x in tp["guidelines"] if "C-Obs 35" in x["body"])
    for page in ("p.2", "p.4", "p.26", "p.27", "p.28"):
        assert page in g["text"]
    assert "not yet checked" not in g["text"].lower()


def test_one_yield_and_plain_answer(triage):
    t = triage
    ids = [t.kb.ont.id_for_label(x) for x in ["Cystic hygroma", "Increased nuchal translucency",
                                                "Transposition of the great arteries", "Double outlet right ventricle"]]
    tp = t.run_terms(ids)["test_pathway"]
    c, m, sh = tp["causes"]["cnv"]["value"], tp["monogenic"]["probability"], tp["shares"]
    assert abs(tp["yield"]["value"] - (c + (1 - c) * m)) < 0.002
    # the bar and the yield agree: (cnv + monogenic share) / (1 - aneuploidy) is the yield
    assert abs((sh["cnv"] + sh["monogenic"]) / (1 - sh["aneuploidy"]) - tp["yield"]["value"]) < 0.01
    assert tp["answer"]["word"] in ("Yes", "Maybe", "No") and "Out of 100" in tp["yield"]["per100"]


def test_tetralogy_uses_its_own_microarray_yield(triage):
    t = triage
    tp = t.run_terms([t.kb.ont.id_for_label("Tetralogy of Fallot")])["test_pathway"]
    assert tp["causes"]["cnv"]["basis"] == "finding" and tp["causes"]["cnv"]["value"] > 0.1
