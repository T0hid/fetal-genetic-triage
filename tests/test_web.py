"""Web API tests. Skipped when fastapi or the HPO data files are not installed."""
import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fgt.kb import DEFAULT_DATA  # noqa: E402
from fgt.web.config import Settings  # noqa: E402

if not (DEFAULT_DATA / "raw" / "hp.obo").exists():
    pytest.skip("HPO data not downloaded (python scripts/fetch_data.py)", allow_module_level=True)

from fastapi.testclient import TestClient  # noqa: E402

from fgt.web.app import app  # noqa: E402

REPORT = ("Fetal MRI at 23+1 weeks. Agenesis of the corpus callosum with colpocephaly. "
          "Postaxial polydactyly of both hands. No hydrops.")


@pytest.fixture(scope="module")
def client(monkeypatch_module):
    for k in ("FGT_LLM_URL", "FGT_LLM_MODELS", "FGT_SOURCES"):
        monkeypatch_module.delenv(k, raising=False)
    with TestClient(app) as c:
        yield c


@pytest.fixture(scope="module")
def monkeypatch_module():
    mp = pytest.MonkeyPatch()
    yield mp
    mp.undo()


def test_config_defaults_to_rules_only(client):
    r = client.get("/api/config").json()
    assert r["llm"]["enabled"] is False
    assert r["sources"] == ["ORPHA"]
    assert r["allow_omim"] is False
    assert r["research_use_only"] is True
    assert r["clinical_use_allowed"] is False
    assert "not clinically validated" in r["disclaimer"].lower()
    assert "Human Phenotype Ontology" in r["attribution"]


def test_triage_round_trip(client):
    r = client.post("/api/triage", json={"report": REPORT, "cma_done": True, "case_id": "t1"})
    assert r.status_code == 200
    d = r.json()
    labels = {f["label"]: f["status"] for f in d["findings"]}
    assert labels.get("Agenesis of corpus callosum") == "present"
    assert labels.get("Hydrops fetalis") == "absent"
    assert all("group" in f for f in d["findings"])
    assert 0 <= d["likelihood"]["low"] <= d["likelihood"]["probability"] <= d["likelihood"]["high"] <= 1
    assert d["phenopacket"]["id"] == "t1"
    assert d["gene_list"]["given"] and d["referral_packet"]["gene_list"]["n_genes"] == d["gene_list"]["n_genes"] > 0
    assert r.headers["cache-control"] == "no-store"


def test_triage_returns_test_pathway(client):
    r = client.post("/api/triage", json={"report": REPORT, "cma_done": False, "cfdna_low_risk": True})
    assert r.status_code == 200
    tp = r.json()["test_pathway"]
    assert [s["tier"] for s in tp["steps"]] == [1, 2, 3, 4] and tp["summary"]


def test_triage_context_funded_genome_and_validation(client):
    r = client.post("/api/triage", json={"report": REPORT, "context": {"funded_genome": True, "nt_mm": 5.5}})
    assert r.status_code == 200
    tp = r.json()["test_pathway"]
    assert tp["msac"]["line"] and tp["mode"] in ("funded_genome", "stepwise")
    assert client.post("/api/triage", json={"report": REPORT, "context": {"nt_mm": -1}}).status_code == 422
    pdf = client.post("/api/report.pdf", json={"findings": r.json()["findings"], "context": {"funded_genome": True}})
    assert pdf.status_code == 200 and pdf.content[:4] == b"%PDF"


def test_rescore_uses_edits(client):
    d = client.post("/api/triage", json={"report": REPORT, "cma_done": True}).json()
    edited = [{**f, "status": "absent"} for f in d["findings"]]
    r = client.post("/api/rescore", json={"findings": edited, "ga_weeks": d["gestational_age_weeks"], "cma_done": True})
    assert r.status_code == 200
    e = r.json()
    assert all(f["status"] == "absent" for f in e["findings"])
    assert e["likelihood"] is None and e["recommendation"] is None and not e["test_pathway"]["steps"]


def test_rescore_rejects_unknown_term(client):
    r = client.post("/api/rescore", json={"findings": [{"hpo_id": "HP:9999999", "status": "present"}]})
    assert r.status_code == 422


def test_bad_case_id_and_oversize_report(client):
    assert client.post("/api/triage", json={"report": REPORT, "case_id": "Jane Doe"}).status_code == 422
    assert client.post("/api/triage", json={"report": "x" * 20001}).status_code == 413


def test_hpo_search(client):
    hits = client.get("/api/hpo/search", params={"q": "cleft lip"}).json()
    assert any(h["label"] == "Cleft lip" for h in hits)
    assert client.get("/api/hpo/search", params={"q": "HP:0001274"}).json()[0]["hpo_id"] == "HP:0001274"


def test_ui_and_security_headers(client):
    r = client.get("/")
    assert r.status_code == 200 and "Fetal Genetic Triage" in r.text
    assert "default-src 'self'" in r.headers["content-security-policy"]


def test_remote_llm_needs_opt_in():
    s = Settings(llm_url="https://openrouter.ai/api/v1", llm_models=("m",))
    assert s.llm_remote
    with pytest.raises(RuntimeError):
        s.check()
    Settings(llm_url="https://openrouter.ai/api/v1", llm_models=("m",), allow_remote_llm=True).check()
    for local in ("http://localhost:11434/v1", "http://127.0.0.1:8080/v1", "http://10.0.0.5/v1", "http://ollama:11434/v1"):
        assert not Settings(llm_url=local, llm_models=("m",)).llm_remote


def _docx_bytes(text: str) -> bytes:
    import io
    import zipfile
    body = "".join(f"<w:p><w:r><w:t>{line}</w:t></w:r></w:p>" for line in text.split("\n"))
    xml = ('<?xml version="1.0" encoding="UTF-8"?><w:document xmlns:w="http://schemas.openxmlformats.org/'
           f'wordprocessingml/2006/main"><w:body>{body}</w:body></w:document>')
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("word/document.xml", xml)
    return buf.getvalue()


def _pdf_bytes(text: str) -> bytes:
    import io
    from reportlab.pdfgen import canvas
    buf = io.BytesIO()
    c = canvas.Canvas(buf)
    y = 800
    for line in text.split("\n"):
        c.drawString(40, y, line)
        y -= 14
    c.save()
    return buf.getvalue()


@pytest.mark.parametrize("name,maker", [("r.txt", lambda t: t.encode()), ("r.docx", _docx_bytes), ("r.pdf", _pdf_bytes)])
def test_extract_text_formats(client, name, maker):
    text = "Fetal MRI at 23 weeks.\nAgenesis of the corpus callosum."
    r = client.post("/api/extract-text", params={"filename": name}, content=maker(text))
    assert r.status_code == 200, r.text
    assert "corpus callosum" in r.json()["text"]


def test_extract_text_rejects_bad_files(client):
    assert client.post("/api/extract-text", params={"filename": "x.doc"}, content=b"\xd0\xcf\x11\xe0").status_code == 422
    assert client.post("/api/extract-text", params={"filename": "x.pdf"}, content=b"%PDF-1.4 broken").status_code == 422
    assert client.post("/api/extract-text", params={"filename": "x.txt"}, content=b"").status_code == 422


def test_report_pdf(client):
    d = client.post("/api/triage", json={"report": REPORT, "cma_done": True, "case_id": "MRN-1"}).json()
    body = {"findings": d["findings"], "ga_weeks": d["gestational_age_weeks"], "cma_done": True, "case_id": "MRN-1",
            "patient": {"name": "Test Patient", "dob": "1990-01-31", "scan_date": "2026-11-18", "clinician": "Dr X"},
            "report_text": REPORT}
    r = client.post("/api/report.pdf", json=body)
    assert r.status_code == 200 and r.headers["content-type"] == "application/pdf"
    assert r.content[:5] == b"%PDF-"
    import io
    from pypdf import PdfReader
    text = "".join(p.extract_text() for p in PdfReader(io.BytesIO(r.content)).pages)
    assert "Test Patient" in text and "Agenesis of corpus callosum" in text
    assert "Human Phenotype Ontology" in text
    bad = {**body, "patient": {**body["patient"], "dob": "31/01/1990"}}
    assert client.post("/api/report.pdf", json=bad).status_code == 422


def test_candidate_genes_restrict_gene_ranking(client):
    rep = "Fetal echo at 21 weeks: tricuspid atresia, hypoplastic right ventricle, VSD, transposition of the great arteries, heterotaxy."
    # Default mode is ORPHA-only (Req 18); GATA4 has Orphanet complex CHD annotations (SMAD2 heterotaxy OMIM:619656 is OMIM-only).
    r = client.post("/api/triage", json={"report": rep, "candidate_genes": "GATA4, TTN\nFAKEGENE1", "case_id": "c1"})
    assert r.status_code == 200
    j = r.json()
    genes = [g["gene"] for g in j["score"]["gene_ranking"]]
    assert set(genes) <= {"GATA4", "TTN"} and genes[0] == "GATA4"
    assert j["candidate_genes"]["not_in_knowledge_base"] == ["FAKEGENE1"]
    r2 = client.post("/api/triage", json={"report": rep, "case_id": "c2"}).json()
    assert r2["candidate_genes"] is None and len(r2["score"]["gene_ranking"]) == 20


def test_ui_assets_are_cache_busted(client):
    r = client.get("/")
    assert r.headers["cache-control"] == "no-cache"
    import re
    v = re.findall(r'/static/app\.js\?v=([0-9a-f]{12})"', r.text)
    assert v and f"/static/styles.css?v={v[0]}" in r.text
    js = client.get(f"/static/app.js?v={v[0]}")
    assert js.status_code == 200 and js.headers["cache-control"] == "no-cache"


def test_pdf_keeps_long_answer_words_whole(client):
    import io

    from pypdf import PdfReader
    r = client.post("/api/triage", json={"report": "Ultrasound at 20 weeks. Omphalocele. No hydrops.", "cma_done": True})
    assert r.json()["test_pathway"]["answer"]["word"] == "Not enough evidence"
    pdf = client.post("/api/report.pdf", json={"findings": r.json()["findings"], "cma_done": True})
    text = PdfReader(io.BytesIO(pdf.content)).pages[0].extract_text()
    assert "Not enough\nevidence" in text or "Not enough evidence\n" in text
    assert "nough\n" not in text.replace("Not enough\n", "")


@pytest.mark.parametrize("report", ["Ultrasound at 20 weeks. Normal anatomy.", "Heart normal. Kidneys normal.",
                                    "Possible atrioventricular septal defect."])
def test_poc_abstains_without_a_present_finding(client, report):
    from fgt.cli import _fmt
    from io import BytesIO
    from pypdf import PdfReader
    r = client.post("/api/triage", json={"report": report}).json()
    assert r["test_pathway"]["withheld"] and r["test_pathway"]["decision"] is None
    assert r["likelihood"] is None and r["recommendation"] is None
    assert not r["score"]["drivers"] and not r["score"]["gene_ranking"]
    packet = r["referral_packet"]
    assert packet["test"] is None and packet["expected_yield"] is None
    assert "Review required" in _fmt(r)
    pdf = client.post("/api/report.pdf", json={"findings": r["findings"]})
    assert pdf.status_code == 200
    text = PdfReader(BytesIO(pdf.content)).pages[0].extract_text()
    assert "Review required" in text and "Expected yield" not in text


def test_uncertain_heart_defect_cannot_trigger_an_override(client):
    from pathlib import Path
    report = (Path(__file__).parents[1] / "examples/multisystem.txt").read_text()
    r = client.post("/api/triage", json={"report": report}).json()
    possible = [f for f in r["findings"] if f["status"] == "uncertain"]
    assert [f["hpo_id"] for f in possible] == ["HP:0006695"]
    fixed = [f for f in r["findings"] if f["status"] != "uncertain"]
    def probability(findings):
        data = client.post("/api/rescore", json={"findings": findings, "ga_weeks": r["gestational_age_weeks"]}).json()
        assert data["test_pathway"]["summary"] == data["recommendation"]["test"]
        return data["test_pathway"]["shares"]["aneuploidy"]
    base = probability(fixed)
    assert base == r["test_pathway"]["shares"]["aneuploidy"]
    assert probability(fixed + [dict(possible[0], status="present")]) > base


def test_review_api_is_separate_from_scoring(client):
    data = client.get("/api/review/examples").json()
    r = client.post("/api/review", json=data[0])
    assert r.status_code == 200 and r.headers["cache-control"] == "no-store"
    assert r.json()["rows"][0]["kind"] == "Status differs"
    assert "recommendation" not in r.json()
    assert client.post("/api/review", json={"scan": " ", "referral": "abc"}).status_code == 422
    assert client.get("/static/review.html").status_code == 200
