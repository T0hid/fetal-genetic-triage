"""Unit tests for Option 1: OMIM-free Fetal Knowledge Base & Prenatal VUS/Gene Intelligence API."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from fastapi.testclient import TestClient

from fgt.fetal_intel import FetalIntelEngine
from fgt.fetal_kb import HOLDOUT_STUDIES, load_fetal_kb, parse_monogenic_genes
from fgt.kb import build_kb
from fgt.web.app import app

ROOT = Path(__file__).resolve().parents[1]


def test_parse_monogenic_genes_rejects_cnvs():
    assert parse_monogenic_genes("Tetrasomy 12p") == []
    assert parse_monogenic_genes("del22q11.21") == []
    assert parse_monogenic_genes("Trisomy 17") == []
    assert parse_monogenic_genes("ARX(300382)") == ["ARX"]
    assert parse_monogenic_genes("HBA1 (NM_000558) | HBA2 (NM_000517)") == ["HBA1", "HBA2"]
    assert parse_monogenic_genes("FGFR3*") == ["FGFR3"]


def test_zero_leakage_holdout_integrity():
    fkb = load_fetal_kb(ROOT / "data")
    assert fkb.meta["omim_free"] is True
    assert not (set(fkb.studies_included) & set(HOLDOUT_STUDIES))
    h_path = ROOT / "validation" / "option1_holdout_cases.json"
    sha_path = ROOT / "validation" / "option1_holdout_cases.sha256"
    expected = sha_path.read_text(encoding="utf-8").split()[0]
    assert hashlib.sha256(h_path.read_bytes()).hexdigest() == expected


def test_omim_free_engine_ranking_and_ga_visibility():
    kb = build_kb(ROOT / "data", sources=("ORPHA",))
    fkb = load_fetal_kb(ROOT / "data")
    eng = FetalIntelEngine(kb, fkb)

    # Skeletal dysplasia presentation at 20 weeks with FGFR3 among 5 candidate genes
    res = eng.analyze_report(
        "Anomaly scan at 20 weeks. Short bowed femora, narrow chest, polyhydramnios. Heart normal.",
        candidate_genes=["FGFR3", "SCN5A", "BRCA1", "KMT2D", "L1CAM"],
        ga_weeks=20.0,
    )
    assert res["omim_free"] is True
    assert res["mode"] == "omim_free_standalone"
    assert res["candidates"][0]["gene"] == "FGFR3"
    assert res["candidates"][0]["fetal_cohort_cases"] > 0
    assert res["candidates"][0]["validity"]["panelapp_au_fetal"] == "Green"

    # Gestational-age visibility: early 12-week scan should flag late-assessable features (>= 20w)
    res_12w = eng.rank_candidates(
        present=[kb.ont.id_for_label("Increased nuchal translucency")],
        candidate_genes=["KMT2D", "ARID1B"],
        ga_weeks=12.0,
    )
    # Verify structured audit & cues exist and obey schema
    for c in res_12w["candidates"]:
        for u in c["unseen_expected_features"]:
            assert u["visibility_status"] in ("not_yet_assessable", "low_ultrasound_sensitivity", "assessable_at_current_ga")
        for cue in c["targeted_scan_cues"]:
            if cue["ga_min"] and cue["ga_min"] > 12:
                assert cue["assessable_now"] is False


def test_phenopacket_bridge_enrichment():
    kb = build_kb(ROOT / "data", sources=("ORPHA",))
    fkb = load_fetal_kb(ROOT / "data")
    eng = FetalIntelEngine(kb, fkb)
    hid = kb.ont.id_for_label("Short fetal femur length")
    enriched = eng.enrich_phenopacket([hid], ga_weeks=21.0, case_id="bridge-1")
    added = {x["to"] for x in enriched["bridged_terms_added"]}
    assert kb.ont.id_for_label("Short femur") in added
    pkt_ids = {f["type"]["id"] for f in enriched["phenopacket"]["phenotypicFeatures"]}
    assert hid in pkt_ids
    assert kb.ont.id_for_label("Short femur") in pkt_ids


def test_api_v1_fetal_rank_and_status():
    with TestClient(app) as client:
        st = client.get("/api/v1/fetal-kb/status")
        assert st.status_code == 200
        sdata = st.json()
        assert sdata["fetal_kb"]["omim_free"] is True

        r = client.post("/api/v1/fetal-rank", json={
            "report": "Ultrasound at 21 weeks. Hydrops fetalis, pleural effusion, increased nuchal translucency.",
            "candidate_genes": ["PTPN11", "FGFR3", "L1CAM", "BRCA1"],
            "ga_weeks": 21.0,
            "top_k": 4,
        })
        assert r.status_code == 200
        data = r.json()
        assert len(data["candidates"]) == 4
        assert data["candidates"][0]["gene"] == "PTPN11"
        assert data["phenopacket"]["phenotypicFeatures"]
