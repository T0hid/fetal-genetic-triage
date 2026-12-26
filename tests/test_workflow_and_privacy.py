"""Requirement 20: End-to-end clinical workflow, privacy, upload validation, and GA-gating tests.

Uses synthetic fixtures ONLY (no patient data).
"""
from __future__ import annotations

import logging
import tempfile
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from fgt.web.app import app


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


def test_req20_privacy_no_temp_files_and_no_phi_in_logs(client: TestClient, caplog):
    caplog.set_level(logging.DEBUG)
    sentinel_text = "SYNTHETIC_SENTINEL_PHI_99887766: 20 week ultrasound showing severe micromelia and macrocephaly."
    tmp_dir = Path(tempfile.gettempdir())
    before = set(p.name for p in tmp_dir.iterdir()) if tmp_dir.exists() else set()

    r = client.post(
        "/api/extract-text",
        params={"filename": "synthetic_report.txt"},
        content=sentinel_text.encode("utf-8"),
    )
    assert r.status_code == 200
    assert "micromelia" in r.json()["text"].lower()

    r2 = client.post("/api/triage", json={"report": sentinel_text, "jurisdiction": "neutral"})
    assert r2.status_code == 200

    after = set(p.name for p in tmp_dir.iterdir()) if tmp_dir.exists() else set()
    # In-memory processing must not leave behind any synthetic upload temp file
    new_fgt_files = [n for n in (after - before) if "synthetic_report" in n.lower() or "fgt" in n.lower()]
    assert new_fgt_files == []

    # Clinical report sentinel string must NOT appear in application logs
    for rec in caplog.records:
        assert "SYNTHETIC_SENTINEL_PHI_99887766" not in rec.getMessage()


def test_req20_upload_validation_oversized_unsupported_malformed(client: TestClient):
    # Unsupported extension -> 422
    r_ext = client.post("/api/extract-text", params={"filename": "malware.exe"}, content=b"MZ1234")
    assert r_ext.status_code == 422

    # Oversized payload (> 10 MB MAX_BYTES) -> 422
    big = b"A" * (10 * 1024 * 1024 + 1024)
    r_big = client.post("/api/extract-text", params={"filename": "huge.txt"}, content=big)
    assert r_big.status_code == 422

    # Malformed PDF -> 422
    r_bad_pdf = client.post("/api/extract-text", params={"filename": "corrupt.pdf"}, content=b"%PDF-1.4 NOT_VALID")
    assert r_bad_pdf.status_code == 422

    # Malformed DOCX -> 422
    r_bad_docx = client.post("/api/extract-text", params={"filename": "corrupt.docx"}, content=b"NOT_A_ZIP_DOCX")
    assert r_bad_docx.status_code == 422


def test_req20_ga_visibility_and_missing_or_unknown_hpo_handling(client: TestClient):
    # Empty / missing phenotype terms -> API rejects with 422 (and Python engine withholds as missing_data)
    r_empty = client.post("/api/v1/pp4", json={"gene": "FGFR3", "present": []})
    assert r_empty.status_code == 422

    # Unknown / unsupported HPO IDs are strictly rejected by the API with HTTP 422
    r_unk = client.post("/api/v1/pp4", json={"gene": "FGFR3", "present": ["HP:9999999"]})
    assert r_unk.status_code == 422

    # Early GA (12w): Corpus callosum agenesis (visible ~18w) listed as absent must NOT incur a negative penalty
    r_ga12 = client.post("/api/v1/fetal-rank", json={
        "present": ["HP:0000256"],
        "absent": ["HP:0001274"],  # Agenesis of corpus callosum
        "candidate_genes": ["L1CAM", "FGFR3"],
        "ga_weeks": 12.0,
    })
    assert r_ga12.status_code == 200
    d12 = r_ga12.json()
    l1 = next(c for c in d12["candidates"] if c["gene"] == "L1CAM")
    for row in l1.get("absent_findings_impact", []):
        if row.get("hpo_id") == "HP:0001274":
            assert row.get("log10_lr", 0.0) >= 0.0
    # Verify absence of late-visible feature at 12w does NOT incur a negative penalty vs baseline
    r_ga12_no_abs = client.post("/api/v1/fetal-rank", json={
        "present": ["HP:0000256"],
        "candidate_genes": ["L1CAM", "FGFR3"],
        "ga_weeks": 12.0,
    })
    assert r_ga12_no_abs.status_code == 200
    l1_base = next(c for c in r_ga12_no_abs.json()["candidates"] if c["gene"] == "L1CAM")
    assert l1["combined_log10_score"] >= l1_base["combined_log10_score"]


def test_req20_ui_routes_interop_and_jurisdictions(client: TestClient):
    for route in ("/", "/static/pp4.html", "/static/review.html", "/healthz", "/readyz"):
        r = client.get(route)
        assert r.status_code == 200, f"Route {route} failed with {r.status_code}"

    # Jurisdiction selector on /api/triage
    for jur in ("neutral", "au_msac1793", "uk_nhs_r21", "us_smfm_acmg"):
        rt = client.post("/api/triage", json={
            "report": "20 week ultrasound showing severe micromelia and narrow chest.",
            "jurisdiction": jur,
            "cma_done": True,
        })
        assert rt.status_code == 200
        dj = rt.json()
        assert dj["jurisdiction_assessment"]["jurisdiction"] == jur
        assert dj["jurisdiction_assessment"]["clinical_approval_implied"] is False

    # Batch interop import endpoint
    ri = client.post("/api/v1/interop/import", json={
        "format": "json",
        "rows": [
            {"case_id": "syn1", "gene": "FGFR3", "genome_build": "GRCh38", "chrom": "chr4", "pos": 1806119, "ref": "G", "alt": "A", "zygosity": "het", "inheritance": "AD"},
        ],
    })
    assert ri.status_code == 200
    di = ri.json()
    assert di["unique_genes"] == ["FGFR3"]
    assert di["mapping_summary"]["n_valid"] == 1
    assert di["mapping_summary"]["n_errors"] == 0
