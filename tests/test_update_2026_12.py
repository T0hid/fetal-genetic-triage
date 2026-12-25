"""December 2026 changes: evidence limits, hygroma by gestation, next look, study tools, remote reading."""
import sys
from pathlib import Path

import numpy as np
import pytest

from fgt.calibrate import Calibrator
from fgt.nextlook import NextLook
from fgt.pathway import PathwayModel
from fgt.pipeline import Triage
from fgt.score import Scorer

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))


@pytest.fixture(scope="module")
def triage():
    return Triage()


def ids(kb, *labels):
    return [kb.ont.id_for_label(x) for x in labels]


def test_one_condition_cannot_carry_the_estimate(kb, scorer):
    free = Scorer(kb, dominance_cap=1.0)
    hit = ids(kb, "Abnormal clavicle morphology", "Split hand", "Abnormal cardiovascular system morphology", "Scoliosis")
    assert free.score(hit).dominance["top_share"] > 0.9
    a, b = free.score(hit), scorer.score(hit)
    assert b.dominance["limited"] and b.fit < a.fit and b.raw < a.raw
    assert [d.disease_id for d in a.drivers] == [d.disease_id for d in b.drivers]  # the order is untouched


def test_choroid_plexus_cyst_stays_near_measured_yield(triage):
    r = triage.run_terms(ids(triage.kb, "Choroid plexus cyst"), cma_done=True, ga_weeks=20)
    assert r["likelihood"]["probability"] <= 0.065
    assert r["test_pathway"]["monogenic"]["probability"] <= 0.065


def test_hygroma_rate_depends_on_gestation(triage):
    q = ids(triage.kb, "Cystic hygroma")
    rate = {ga: triage.run_terms(q, ga_weeks=ga)["test_pathway"]["causes"]["aneuploidy"]["value"] for ga in (12, 18)}
    assert rate[12] == pytest.approx(67 / 132, abs=0.01)
    assert rate[18] == pytest.approx(42 / 55, abs=0.01)


def test_lookup_arm_ignores_the_phenotype(scorer):
    c = Calibrator(scorer, phenotype_shift=False)
    assert c.calibrate(-2, "Skeletal").probability == c.calibrate(3, "Skeletal").probability
    assert c.calibrate(3, "Skeletal").probability == pytest.approx(c.groups["Skeletal"]["yield"], abs=0.001)


def test_next_look_skips_what_is_known(triage):
    kb = triage.kb
    pres, absn = ids(kb, "Ventriculomegaly", "Postaxial polydactyly"), ids(kb, "Agenesis of corpus callosum")
    items = triage.run_terms(pres, absn, ga_weeks=22)["next_look"]["items"]
    assert 0 < len(items) <= 5
    shown = {x["label"] for x in items}
    assert not shown & {"Ventriculomegaly", "Polydactyly", "Agenesis of corpus callosum"}
    assert [x["p_seen"] for x in items] == sorted((x["p_seen"] for x in items), reverse=True)
    assert triage.run_terms([])["next_look"]["items"] == []


def test_next_look_respects_gestation(triage):
    nl, s = triage.nextlook, triage.scorer.score(ids(triage.kb, "Micrognathia"))
    early = {r["structure"] for r in nl.rank(s.posterior, ids(triage.kb, "Micrognathia"), ga_weeks=12)}
    assert "Corpus callosum" not in early and "Hands and fingers" in early


def test_metrics_match_known_values():
    from cohort_eval import auc, brier, calibration, compare, net_benefit
    assert auc([0, 0, 1, 1], [.1, .4, .35, .8]) == 0.75
    assert auc([0, 1], [.5, .5]) == 0.5
    assert brier([1, 0], [1, 0]) == 0
    assert net_benefit([1, 0, 0, 0], [.9, .9, .1, .1], 0.2) == pytest.approx(0.25 - 0.25 * 0.25)
    rng = np.random.default_rng(0)
    p = rng.uniform(.05, .6, 6000)
    y = (rng.random(6000) < p).astype(int)
    c = calibration(y, p)
    assert abs(c["slope"] - 1) < 0.15 and abs(c["in_the_large"]) < 0.1
    flat = np.full(6000, p.mean())
    assert "improves" in compare(y, p, flat, n_boot=100)["verdict"]
    assert "worse" in compare(y, flat, p, n_boot=100)["verdict"]
    assert "No clear" in compare(y, p, p, n_boot=100)["verdict"]


def test_cohort_file_is_checked(tmp_path):
    from cohort_eval import COLUMNS, read_cohort
    f = tmp_path / "c.csv"
    f.write_text(",".join(COLUMNS) + "\na,20,HP:0002119;HP:0001274,,,1\n")
    assert read_cohort(f)[0]["present"] == ["HP:0002119", "HP:0001274"]
    f.write_text(",".join(COLUMNS) + "\na,20,HP:0002119,,,VUS\n")
    with pytest.raises(SystemExit):
        read_cohort(f)


def test_label_sheet_round_trip(tmp_path):
    import csv
    from label_review import COLUMNS as LC, rows, score
    rs = rows()
    assert sum(r["label"] == "MISSED" for r in rs) == 46
    rs[0]["agree"], rs[1]["agree"], rs[1]["corrected_term"] = "y", "No", "Cleft lip"
    f = tmp_path / "s.csv"
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, LC, restval="")
        w.writeheader()
        w.writerows(rs)
    s = score(f)
    assert s["reviewed"] == 2 and s["agreement"] == 0.5 and len(s["to_change"]) == 1


# ---------------------------------------------------------------- remote reading in the web app
@pytest.fixture()
def remote(monkeypatch):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    import fgt.web.app as web
    monkeypatch.setenv("FGT_LLM_URL", "https://llm.example.org/v1")
    monkeypatch.setenv("FGT_LLM_MODELS", "m1,m2")
    monkeypatch.setenv("FGT_ALLOW_REMOTE_LLM", "1")
    monkeypatch.setenv("FGT_REMOTE_DAILY_LIMIT", "1")
    with TestClient(web.app) as c:
        web.S.remote_day = None
        calls = []

        class Reader:
            def extract(self, text):
                calls.append(text)
                return web.S.triage.rules.extract(text)
        web.S.triage.extractor = Reader()
        yield c, calls


def test_report_is_sent_only_when_agreed(remote):
    c, calls = remote
    cfg = c.get("/api/config").json()["llm"]
    assert cfg["enabled"] and cfg["remote"]
    body = {"report": "Fetal scan at 21 weeks. Ventriculomegaly."}
    assert c.post("/api/triage", json=body).status_code == 200 and calls == []
    r = c.post("/api/triage", json={**body, "allow_remote": True}).json()
    assert len(calls) == 1 and not r["warnings"]
    r = c.post("/api/triage", json={**body, "allow_remote": True}).json()  # over the daily limit
    assert len(calls) == 1 and "limit" in r["warnings"][-1]


def test_openrouter_calls_ask_for_no_retention():
    import inspect
    from fgt.extract import llm
    src = inspect.getsource(llm)
    assert '"zdr": True' in src and '"data_collection": "deny"' in src


# ---------------------------------------------------------------- how firm the answer is
def test_no_diagnoses_in_a_small_group_keeps_a_wide_range():
    from fgt.pathway import Estimate, _estimate, combine
    src = {"s": {"cite": "c", "doi": "d"}}
    e = _estimate({"src": "s", "value": 0.0, "ci": [0.0, 0.31], "n": 7}, src)
    c = combine("monogenic", [e], "group")
    assert c.low == 0 and c.high == pytest.approx(0.41, abs=0.005)
    assert isinstance(e, Estimate)


def test_adding_an_overlapping_review_never_narrows_the_range():
    from fgt.pathway import Estimate, combine
    e = Estimate("a", "", "", 0.11, 0.07, 0.16, 773, "", True)
    one, two = combine("m", [e], "group", shared=True), combine("m", [e, e], "group", shared=True)
    assert two.high - two.low >= (one.high - one.low) * 0.97
    ind = combine("m", [e, e], "group")
    assert ind.high - ind.low < two.high - two.low


def test_reviews_that_contain_lord_are_not_pooled_with_it(triage):
    for g, v in triage.pathway.ev["groups"].items():
        src = [e["src"] for e in v["monogenic"] if e.get("pooled", True)]
        assert not ("mellis2022" in src and "lord2019" in src), g


def test_tiny_group_gets_no_yes_or_no(triage):
    r = triage.run_terms(ids(triage.kb, "Omphalocele"), cma_done=True)
    tp = r["test_pathway"]
    assert tp["answer"]["word"] == "Not enough evidence" == tp["decision"]["title"]
    assert "to" in tp["yield"]["label"]
    assert next(s for s in tp["steps"] if s["tier"] == 4)["action"] == "consider"


def test_clear_and_close_calls(triage):
    kb = triage.kb
    d = triage.run_terms(ids(kb, "Short long bone", "Narrow chest", "Bowing of the long bones"), cma_done=True)["test_pathway"]["decision"]
    assert d["level"] == "clear" and d["low"] >= d["sequence"]
    d = triage.run_terms(ids(kb, "Tetralogy of Fallot"), cma_done=True)["test_pathway"]["decision"]
    assert d["low"] <= d["probability"] <= d["high"]
    if d["low"] < 0.10 <= d["high"]:
        assert d["level"] == "close" and "10%" in d["text"]


def test_listed_changes_really_change_the_answer(triage):
    kb, seen = triage.kb, 0
    for case in (["Ventriculomegaly", "Ventricular septal defect"], ["Hydronephrosis", "Cleft lip"], ["Tetralogy of Fallot", "Micrognathia"]):
        q = ids(kb, *case)
        tp = triage.run_terms(q, ga_weeks=21, cma_done=True)["test_pathway"]
        for c in tp["decision"]["changes"]:
            p2 = [x for x in q if x != c["hpo_id"]] if c["kind"] == "not_confirmed" else [*q, c["hpo_id"]]
            t2 = triage.run_terms(p2, ga_weeks=21, cma_done=True)["test_pathway"]
            assert t2["answer"]["word"] == c["answer"] != tp["answer"]["word"]
            seen += 1
    assert seen


def test_no_findings_has_no_decision_line(triage):
    assert triage.run_terms([])["test_pathway"]["decision"] is None
