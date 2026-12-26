"""One case file from the scan report to the final gene: what is locked, what is refused, what the labels mean."""
import copy
import json

import pytest

from fgt.case.casefile import compare, digest, load_case_file, make_case_file, prediction
from fgt.case.manifest import CaseInputError, load_manifest
from fgt.pipeline import Triage
from fgt.pretest import OUTSIDE_TOP, build_gene_list, exome_advised, select

SKELETAL = "Ultrasound at 20+4 weeks. The long bones are short. The femora appear bowed. Short ribs. Polyhydramnios. No ventriculomegaly."


@pytest.fixture(scope="module")
def triage():
    return Triage()


@pytest.fixture(scope="module")
def result(triage):
    return triage.run(SKELETAL, case_id="c1")


@pytest.fixture
def case_file(result):
    return make_case_file(result, confirmed_by="MFM", no_result_known=True)


# ---------------------------------------------------------------- the gene list before testing
def test_list_keeps_every_panel_gene_and_adds_only_strong_outsiders():
    ranked = [f"G{i}" for i in range(1, 201)]
    panel = {"G3", "G150", "G199"}
    kept = select(ranked, panel, outside_top=5)
    assert [g for g, _, _ in kept] == ["G1", "G2", "G3", "G4", "G5", "G150", "G199"]
    assert [on for _, _, on in kept] == [False, False, True, False, False, True, True]


def test_list_is_given_only_when_exome_is_in_the_plan(triage):
    low = triage.run("Ultrasound at 21 weeks. Mild ventriculomegaly 10.5 mm.")
    step = next(s for s in low["test_pathway"]["steps"] if s["tier"] == 4)
    assert step["action"] == "not_needed"
    assert low["gene_list"]["given"] is False and low["gene_list"]["genes"] == []
    assert "not suggested" in low["gene_list"]["reason"]
    assert exome_advised(None)[0] is False
    assert exome_advised({"steps": [{"tier": 4, "action": "if_normal"}]})[0] is True


def test_same_engine_orders_the_list_before_and_after(triage, result):
    present = [f["hpo_id"] for f in result["findings"] if f["status"] == "present"]
    absent = [f["hpo_id"] for f in result["findings"] if f["status"] == "absent"]
    after = triage.engine.rank_candidates(present, absent, candidate_genes=["FGFR3", "PKHD1", "GATA4"],
                                          ga_weeks=result["gestational_age_weeks"], top_k=None)["candidates"]
    before = {g["gene"]: g for g in result["gene_list"]["genes"]}
    assert [c["gene"] for c in after] == sorted((c["gene"] for c in after), key=lambda g: before[g]["position"])
    assert all(c["v2_ranking_score"] == before[c["gene"]]["score"] for c in after)


def test_few_findings_give_a_warning_and_things_to_check(triage):
    plan = {"steps": [{"tier": 4, "action": "if_normal"}]}
    one = build_gene_list(triage.engine, ["HP:0001274"], ga_weeks=22, pathway=plan)
    assert one["few_findings"] and "Only 1 present finding." in one["warning"]
    assert one["check_on_scan"] and "Corpus callosum" not in one["check_on_scan"]
    many = build_gene_list(triage.engine, ["HP:0001274", "HP:0010442", "HP:0000238"], ga_weeks=22, pathway=plan)
    assert not many["few_findings"] and not many["warning"] and not many["check_on_scan"]


def test_accuracy_is_shown_only_for_the_engine_it_was_measured_on(triage, result, monkeypatch):
    assert result["gene_list"]["reliability"]["measured"] is True
    monkeypatch.setitem(triage.engine.rank_weights, "descartes", 9.9)
    again = triage.run(SKELETAL)["gene_list"]["reliability"]
    assert again["measured"] is False and "different data or settings" in again["text"]


# ---------------------------------------------------------------- the lock
def test_round_trip_and_tampering(case_file):
    text = json.dumps(case_file, indent=2, ensure_ascii=False)  # formatting does not matter
    assert load_case_file(text) == case_file
    for path, value in ((("examination", "findings", 0, "status"), "absent"), (("gene_list", "genes", 0, "gene"), "TTN"),
                        (("locked_at",), "2020-01-01T00:00:00+00:00"), (("confirmation", "no_result_known"), False)):
        changed = copy.deepcopy(case_file)
        target = changed
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value
        with pytest.raises(CaseInputError, match="changed after it was locked"):
            load_case_file(json.dumps(changed))


@pytest.mark.parametrize("text", ["", "[]", "{}", '{"schema_version": "fetal_case_file_v1"}', "not json"])
def test_other_files_are_refused(text):
    with pytest.raises(CaseInputError):
        load_case_file(text)


def test_a_file_with_a_valid_digest_but_bad_content_is_refused(case_file):
    bad = copy.deepcopy(case_file)
    bad["examination"]["findings"][0]["hpo_id"] = "FGFR3"
    bad["sha256"] = digest(bad)
    with pytest.raises(CaseInputError, match="invalid finding"):
        load_case_file(json.dumps(bad))


def test_lock_needs_a_name_and_a_present_finding(result):
    with pytest.raises(CaseInputError, match="role or initials"):
        make_case_file(result, confirmed_by="  ", no_result_known=True)
    none = {**result, "findings": [{**f, "status": "absent"} for f in result["findings"]]}
    with pytest.raises(CaseInputError, match="present finding"):
        make_case_file(none, confirmed_by="MFM", no_result_known=True)


def test_file_holds_no_report_text_or_patient_fields(case_file):
    assert set(case_file) == {"schema_version", "case_id", "locked_at", "confirmation", "examination", "test_plan",
                              "gene_list", "software", "sha256"}
    assert SKELETAL not in json.dumps(case_file)


# ---------------------------------------------------------------- the manifest
def _manifest(tmp_path, locked, **changes):
    (tmp_path / "f.vcf").write_text("##fileformat=VCFv4.2\n")
    (tmp_path / "case.json").write_text(json.dumps(locked))
    body = {"schema_version": "fetal_case_manifest_v1", "case_id": "c1", "purpose": "review", "genome_build": "GRCh37",
            "same_fetus": {"verified": True, "basis": "test"}, "relationships": {"verified": False, "basis": ""},
            "members": {"fetus": {"vcf": "f.vcf", "sample": "S"}}, "case_file": "case.json", **changes}
    path = tmp_path / "m.json"
    path.write_text(json.dumps({k: v for k, v in body.items() if v is not None}))
    return path


def test_manifest_takes_the_findings_from_the_case_file(tmp_path, case_file):
    m = load_manifest(_manifest(tmp_path, case_file))
    assert m.case_file["sha256"] == case_file["sha256"]
    (exam,) = m.examinations
    assert [(f.hpo_id, f.status) for f in exam.findings] == [(f["hpo_id"], f["status"]) for f in case_file["examination"]["findings"]]
    assert exam.before_molecular_result is True and "MFM" in exam.source


def test_manifest_refuses_two_sources_none_or_another_case(tmp_path, case_file):
    exam = [{"id": "a", "type": "ultrasound", "source": "x", "before_molecular_result": True,
             "findings": [{"hpo_id": "HP:0001274", "status": "present"}]}]
    with pytest.raises(CaseInputError, match="not both"):
        load_manifest(_manifest(tmp_path, case_file, examinations=exam))
    with pytest.raises(CaseInputError, match="not both"):
        load_manifest(_manifest(tmp_path, case_file, case_file=None))
    with pytest.raises(CaseInputError, match="for case c1, not c2"):
        load_manifest(_manifest(tmp_path, case_file, case_id="c2"))


# ---------------------------------------------------------------- predicted, listed or new
def test_labels_for_final_genes(case_file):
    before = prediction(case_file)
    assert before["available"]
    names = [g["gene"] for g in case_file["gene_list"]["genes"]]
    assert compare(names[0], before)["status"] == "predicted" and "number 1 " in compare(names[0], before)["text"]
    assert compare(names[-1], before)["status"] == "listed"
    assert compare("NOTAGENE", before)["status"] == "new"


def test_no_prediction_is_claimed_when_a_result_may_be_known(result):
    known = make_case_file(result, confirmed_by="MFM", no_result_known=False)
    before = prediction(known)
    assert before["available"] is False and "may already have been known" in before["reason"]
    assert compare("FGFR3", before)["status"] == "no_prediction"
    assert prediction(None)["available"] is False


def test_outside_top_matches_the_measured_rule(triage):
    data = json.loads((triage.engine.data_dir / "dev" / "pretest_list_evidence.json").read_text())
    assert data["rule"]["outside_top"] == OUTSIDE_TOP


# ---------------------------------------------------------------- web
def test_web_lock_needs_confirmation(result):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from fgt.web.app import app

    findings = [{k: f[k] for k in ("hpo_id", "status", "evidence")} for f in result["findings"]]
    body = {"findings": findings, "ga_weeks": 20.57, "case_id": "c1", "findings_confirmed": True, "confirmed_by": "MFM",
            "no_result_known": True}
    with TestClient(app) as client:
        made = client.post("/api/case-file", json=body)
        assert made.status_code == 200 and load_case_file(made.text)["case_id"] == "c1"
        assert client.post("/api/case-file", json={**body, "findings_confirmed": False}).status_code == 422
        assert client.post("/api/case-file", json={k: v for k, v in body.items() if k != "confirmed_by"}).status_code == 422
