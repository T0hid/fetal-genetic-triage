"""End-to-end tests for FetalPP4 v2 Multi-Modal Engine, ClinGen validity guardrail, and API endpoints."""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from fgt.fetal_kb import load_fetal_kb
from fgt.kb import build_kb
from fgt.multimodal import MultiModalFetalEngine
from fgt.web.app import app


@pytest.fixture(scope="module")
def mm_orpha():
    kb = build_kb(sources=("ORPHA",))
    fkb = load_fetal_kb()
    return MultiModalFetalEngine(kb, fkb)


def test_multimodal_skeletal_dysplasia_ranks_fgfr3_first(mm_orpha: MultiModalFetalEngine):
    """FGFR3 should rank #1 over unrelated brain/heart genes on classic skeletal dysplasia HPOs."""
    res = mm_orpha.rank_candidates(
        present=["HP:0000256", "HP:0002983", "HP:0000926"],  # Macrocephaly, Micromelia, Platyspondyly
        candidate_genes=["FGFR3", "L1CAM", "KMT2D", "PKHD1", "TSC2"],
        ga_weeks=20.0,
        use_dev_priors=False,
    )
    assert res["omim_free"] is True
    assert res["candidates"][0]["gene"] == "FGFR3"
    assert res["candidates"][0]["v2_pure_phenotype_score"] > res["candidates"][1]["v2_pure_phenotype_score"]
    assert "Muscle" in res["scan_context"]["mapped_descartes_fetal_organs"]
    assert "skeleton" in res["scan_context"]["mapped_mgi_dev_organs"]


def test_clingen_validity_guardrail_blocks_novel_gene_pp4(mm_orpha: MultiModalFetalEngine):
    """Per Biesecker et al. (AJHG 2024), PP4 must NOT be assigned to unestablished/novel genes."""
    res_novel = mm_orpha.assess_pp4(
        present=["HP:0000256", "HP:0002983", "HP:0000926"],
        gene="FAKE_NOVEL_GENE_XYZ",
        ga_weeks=20.0,
    )
    assert res_novel["clingen_pp4_eligible"] is False
    assert res_novel["pp4"]["pp4_tier"] == "PP4_NotEligible_NovelGene"
    assert res_novel["pp4"]["pp4_points"] == 0

    res_fgfr3 = mm_orpha.assess_pp4(
        present=["HP:0000256", "HP:0002983", "HP:0000926"],
        gene="FGFR3",
        ga_weeks=20.0,
        existing_non_pp4_points=4,
    )
    assert res_fgfr3["clingen_pp4_eligible"] is True
    assert res_fgfr3["research_use_only"] is True
    assert res_fgfr3["clinical_use_allowed"] is False
    assert res_fgfr3["pp4"]["pp4_points"] in (1, 2, 4)
    assert res_fgfr3["pp4"]["pp4_tier"] != "PP4_VeryStrong"  # Hard capped at Strong (+4)
    # Legacy undifferentiated existing_non_pp4_points must withhold reclassification (never infer PP1!)
    assert res_fgfr3["locus_accounting"]["status"] == "withheld_pp1_untracked"
    assert res_fgfr3["acmg_reclassification"]["upgraded_to_lp_or_p"] is False


def test_api_v1_fetal_rank_v2_and_pp4():
    with TestClient(app) as client:
        r1 = client.post("/api/v1/fetal-rank-v2", json={
            "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
            "candidate_genes": ["FGFR3", "L1CAM", "PKHD1"],
            "ga_weeks": 20.0,
            "use_fetal_prior": True,
        })
        assert r1.status_code == 200
        d1 = r1.json()
        assert d1["engine"] == "FetalPP4_v2_multimodal"
        assert d1["candidates"][0]["gene"] == "FGFR3"

        r2 = client.post("/api/v1/pp4", json={
            "gene": "FGFR3",
            "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
            "ga_weeks": 20.0,
            "existing_non_pp4_points": 4,
        })
        assert r2.status_code == 200
        d2 = r2.json()
        assert d2["gene"] == "FGFR3"
        assert d2["clingen_pp4_eligible"] is True
        assert d2["pp4"]["pp4_points"] <= 4

        # Soft-marker / nonspecific negative-sample safety guardrail blocks isolated IUGR
        r_ns = client.post("/api/v1/pp4", json={
            "gene": "FGFR3",
            "present": ["HP:0001511"],  # Intrauterine growth retardation (isolated nonspecific)
            "ga_weeks": 20.0,
        })
        assert r_ns.status_code == 200
        dns = r_ns.json()
        assert dns["pp4_safety_blocked"] is True
        assert dns["pp4"]["pp4_tier"] == "PP4_Caution_NonspecificOrNongenetic"
        assert dns["pp4"]["pp4_points"] == 0

        # Clinical PP4 Evidence PDF export
        r_pdf = client.post("/api/v1/pp4/pdf", json={
            "gene": "FGFR3",
            "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
            "ga_weeks": 20.0,
            "existing_non_pp4_points": 4,
            "case_id": "test-case-1",
        })
        assert r_pdf.status_code == 200
        assert r_pdf.headers["content-type"] == "application/pdf"
        assert r_pdf.content.startswith(b"%PDF")

        # Stage 2 Web UI static page loads cleanly
        r_ui = client.get("/static/pp4.html")
        assert r_ui.status_code == 200
        assert "FetalPP4 v2" in r_ui.text

        # Unified 2-Stage main index page includes both Stage 1 & Stage 2 tabs + workbench
        r_home = client.get("/")
        assert r_home.status_code == 200
        assert 'id="stage1-tab"' in r_home.text
        assert 'id="stage2-tab"' in r_home.text
        assert 'id="v2-form"' in r_home.text
        assert "/static/workbench.js" in r_home.text

        # Hybrid report extraction + scan-vs-referral discrepancy audit + NextLook v2 cues
        r_rep = client.post("/api/v1/fetal-rank-v2", json={
            "report": "Detailed scan at 20+2 weeks. Severe micromelia, macrocephaly, platyspondyly. No hydrops.",
            "referral_text": "20 weeks. Macrocephaly.",
            "candidate_genes": ["FGFR3", "L1CAM", "PKHD1"],
            "use_fetal_prior": True,
        })
        assert r_rep.status_code == 200
        d_rep = r_rep.json()
        assert d_rep["candidates"][0]["gene"] == "FGFR3"
        assert d_rep["extractor"]
        assert len(d_rep["extracted_findings"]) >= 2
        assert "referral_review" in d_rep
        assert any(row["kind"] == "Scan only" for row in d_rep["referral_review"]["rows"])
        assert "next_look_v2" in d_rep
        assert isinstance(d_rep["next_look_v2"].get("items"), list)

        # Isolated VSD MUST remain safety-blocked, while complex CHD + VSD must NOT be blocked
        r_iso_vsd = client.post("/api/v1/pp4", json={
            "gene": "GATA4",
            "present": ["HP:0001629"],  # Isolated VSD
            "ga_weeks": 24.0,
        })
        assert r_iso_vsd.status_code == 200
        assert r_iso_vsd.json()["pp4_safety_blocked"] is True

        # Complex CHD + VSD is NOT safety-blocked (GATA4 has Orphanet complex CHD annotations in default ORPHA-only mode)
        r_complex_chd = client.post("/api/v1/pp4", json={
            "gene": "GATA4",
            "present": ["HP:0011662", "HP:0001629", "HP:0001669", "HP:0030853"],  # Tricuspid atresia + VSD + TGA + Heterotaxy
            "ga_weeks": 24.0,
        })
        assert r_complex_chd.status_code == 200
        d_chd = r_complex_chd.json()
        assert d_chd["pp4_safety_blocked"] is False
        assert d_chd["pp4"]["pp4_points"] >= 1

        # Comma-separated 'suspected ...' must not mark preceding finding as uncertain (PreGen 262)
        r_comma = client.post("/api/v1/fetal-rank-v2", json={
            "report": "Micrognathia, suspected stickler syndrome in mother",
            "candidate_genes": ["COL11A1", "FGFR3", "PKHD1"],
        })
        assert r_comma.status_code == 200
        d_comma = r_comma.json()
        assert any(f["hpo_id"] == "HP:0000347" and f["status"] == "present" for f in d_comma["extracted_findings"])
        assert d_comma["candidates"][0]["gene"] == "COL11A1"
