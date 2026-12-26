"""Comprehensive regression & acceptance test suite covering Requirements 02, 06-12, 14, 18-23, 26."""
from __future__ import annotations

import concurrent.futures
import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from fgt.fetal_kb import load_fetal_kb
from fgt.interop import export_generic_tsv, parse_candidate_batch_rows, parse_candidate_tsv, parse_filtered_vcf
from fgt.jurisdictions import SUPPORTED_JURISDICTIONS, evaluate_jurisdiction
from fgt.kb import build_kb
from fgt.multimodal import MultiModalFetalEngine
from fgt.pipeline import Triage
from fgt.pp4 import (
    PP1_PP4_LOCUS_CAP,
    assign_pp4_tier,
    calibrate_pp4_exclusive_intervals,
    cluster_bootstrap_interval_lr,
    compute_locus_accounting,
    fit_monotone_local_lr,
    parse_acmg_codes,
)
from fgt.shadow import GovernanceConfig, ShadowAuditStore, close_call_disagreement_audit
from fgt.skeletal_atlas import SkeletalLimbAtlasAdapter
from fgt.web.app import app
from fgt.web.config import Settings

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def kb_orpha():
    return build_kb(ROOT / "data", sources=("ORPHA",))


@pytest.fixture(scope="module")
def mm_orpha(kb_orpha):
    return MultiModalFetalEngine(kb_orpha, load_fetal_kb(ROOT / "data"), data_dir=ROOT / "data")


# ------------------------------------------------------------------ Req 02: Safety Hold & Forbidden Overclaims
def test_req02_no_unsupported_claims_in_user_facing_files():
    forbidden = ("production-ready", "negative-safe", "acmg v4", "clingen-compliant")
    files = [
        ROOT / "README.md",
        ROOT / "README_WEBSITE_DEPLOYMENT.md",
        ROOT / "src" / "fgt" / "web" / "static" / "index.html",
        ROOT / "src" / "fgt" / "web" / "static" / "pp4.html",
        ROOT / "src" / "fgt" / "web" / "static" / "workbench.js",
        ROOT / "src" / "fgt" / "web" / "static" / "pp4.js",
        ROOT / "src" / "fgt" / "web" / "report_pdf.py",
    ]
    for p in files:
        low = p.read_text(encoding="utf-8").lower()
        for phrase in forbidden:
            assert phrase not in low, f"Unsupported claim '{phrase}' still present in {p.name}"


def test_req02_status_taxonomy_and_suppressed_clinical_upgrade(mm_orpha: MultiModalFetalEngine):
    # 1. Missing data
    r_miss = mm_orpha.assess_pp4(present=[], gene="FGFR3")
    assert r_miss["pp4"]["evidence_status"] == "missing_data"
    assert r_miss["pp4"]["pp4_points"] == 0
    assert r_miss["clinical_use_allowed"] is False

    # 2. Ineligible novel gene
    r_nov = mm_orpha.assess_pp4(present=["HP:0000256", "HP:0002983"], gene="NOVEL_UNESTABLISHED_1")
    assert r_nov["pp4"]["evidence_status"] == "ineligible_gene_disease"
    assert r_nov["pp4"]["pp4_points"] == 0

    # 3. Safety guardrail (isolated FGR)
    r_fgr = mm_orpha.assess_pp4(present=["HP:0001511"], gene="FGFR3")
    assert r_fgr["pp4"]["evidence_status"] == "withheld_safety_guardrail"
    assert r_fgr["pp4"]["pp4_points"] == 0

    # 4. Deprecated cumulative calibration MUST be rejected as withheld_uncalibrated
    legacy_cal = json.loads((ROOT / "data" / "dev" / "pp4_v2_calibration.json").read_text(encoding="utf-8"))["omim_free"]
    res_legacy = assign_pp4_tier(5.0, legacy_cal)
    assert res_legacy["evidence_status"] == "withheld_uncalibrated"
    assert res_legacy["pp4_points"] == 0


# ------------------------------------------------------------------ Req 06 & 07: Exclusive Interval & Cluster Bootstrap
def test_req06_07_exclusive_interval_and_pav_local_lr_synthetic():
    # Synthetic software unit test ONLY (NOT clinical validation)
    recs = []
    for i in range(60):
        pos = 5.0 if i < 30 else (3.0 if i < 45 else 0.5)
        negs = [0.2] * 14 + ([3.1] if i % 10 == 0 else [0.3])
        recs.append({"case_id": f"SYN_{i}", "study": "S1", "gene_cluster": f"G_{i % 20}", "pos_score": pos, "neg_scores": negs})
    cal = calibrate_pp4_exclusive_intervals(recs, min_pos_hits=10, n_boot=300, seed=42)
    assert cal["method"] == "exclusive_interval_cluster_bootstrap"
    assert cal["tiers"]["PP4_VeryStrong"] is None
    assert cal["tiers"]["PP4_Strong"] is not None
    assert cal["tiers"]["PP4_Strong"]["interval_lo95_onesided"] >= 18.7

    pav = fit_monotone_local_lr(recs, n_boot=100, seed=42)
    assert pav["method"] == "pav_monotone_local_lr_cluster_bootstrap"
    assert pav["tier_cutoffs"]["PP4_VeryStrong"] is None

    st = cluster_bootstrap_interval_lr(recs, 4.0, None, cluster_key="case_id", n_boot=200, seed=42)
    assert st["n_clusters"] == 60 and st["interval_lr"] > 10.0


# ------------------------------------------------------------------ Req 08: Eligibility & No Bypass
def test_req08_gene_disease_moi_eligibility_and_no_bypass(mm_orpha: MultiModalFetalEngine):
    # Direct Python attempt to disable eligibility must raise ValueError
    with pytest.raises(ValueError):
        mm_orpha.assess_pp4(present=["HP:0000256", "HP:0002983"], gene="FAKE_GENE", enforce_clingen_validity=False)

    # MKS1 (Meckel syndrome) is strictly Autosomal recessive in GenCC (unlike PKHD1 which also has AD polycystic liver disease);
    # supplying AD must be rejected as an inheritance mismatch!
    r_moi_bad = mm_orpha.assess_pp4(
        present=["HP:0000113", "HP:0002084", "HP:0001162"],  # Polycystic kidney dysplasia + Encephalocele + Polydactyly
        gene="MKS1",
        inheritance="AD",
    )
    assert r_moi_bad["clingen_pp4_eligible"] is False
    assert r_moi_bad["pp4"]["evidence_status"] == "ineligible_inheritance_mismatch"
    assert r_moi_bad["pp4"]["pp4_points"] == 0

    r_moi_ok = mm_orpha.assess_pp4(
        present=["HP:0000113", "HP:0002084", "HP:0001162"],
        gene="MKS1",
        inheritance="AR",
    )
    assert r_moi_ok["clingen_pp4_eligible"] is True

    # API & PDF endpoints MUST reject enforce_clingen_validity=False with 422!
    with TestClient(app) as client:
        for ep in ("/api/v1/pp4", "/api/v1/pp4/pdf"):
            resp = client.post(ep, json={
                "gene": "FGFR3",
                "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
                "enforce_clingen_validity": False,
            })
            assert resp.status_code == 422


# ------------------------------------------------------------------ Req 09: Locus Accounting & PP1+PP4 <= +5 Cap
def test_req09_pp1_pp4_combined_locus_cap_regression():
    # CRITICAL REGRESSION TEST: +4 PP1 and +4 PP4 with 0 other points MUST cap at +5 (VUS), NEVER +8 / LP!
    la = compute_locus_accounting(
        pp4_points=4,
        pp4_tier="PP4_Strong",
        pp4_evidence_status="research_calibrated_tier",
        other_non_pp1_pp4_points=0,
        pp1_points=4,
        inheritance="AD",
        phase="de_novo",
        research_use_only=True,
    )
    assert la["locus_cap_limit"] == PP1_PP4_LOCUS_CAP == 5
    al = la["alleles"][0]
    assert al["combined_pp1_pp4_raw"] == 8
    assert al["combined_pp1_pp4_capped"] == 5
    assert al["pp4_points_applied_after_cap"] == 1
    assert al["locus_cap_applied"] is True
    assert al["research_points_with_capped_pp4"] == 5
    assert al["research_class_preview"] == "VUS"
    assert al["clinical_upgrade_suppressed"] is True

    # Must NEVER infer PP1 from legacy existing_non_pp4_points!
    la_legacy = compute_locus_accounting(
        pp4_points=4,
        pp4_tier="PP4_Strong",
        pp4_evidence_status="research_calibrated_tier",
        existing_non_pp4_points=4,
        research_use_only=True,
    )
    assert la_legacy["status"] == "withheld_pp1_untracked"
    assert la_legacy["alleles"] == []


# ------------------------------------------------------------------ Req 10: Hardened ACMG Parser
def test_req10_hardened_acmg_parser_edge_cases():
    # Multi-allele compound het retained independently, human PP4 stripped & audited, case/modifiers normalized
    p = parse_acmg_codes("LP | pm2_supporting, PP3_Moderate, PP1_Strong, PP4_Moderate || VUS | PVS1_VERY_STRONG, BP4_Supporting")
    assert p["valid"] is True
    assert p["n_alleles"] == 2
    assert p["had_human_pp4"] is True
    assert p["original_human_pp4"][0]["points"] == 2
    a1, a2 = p["alleles"]
    assert a1["points_without_pp4"] == 1 + 2 + 4  # PM2_Sup + PP3_Mod + PP1_Strong
    assert a1["pp1_points"] == 4
    assert a1["points_without_pp1_pp4"] == 3
    assert a2["points_without_pp4"] == 8 - 1  # PVS1_VeryStrong + BP4_Supporting

    # Strict full-input consumption: rejects unknown tokens, bad modifiers, duplicates, conflicts
    assert parse_acmg_codes("PM2, BOGUS_TOKEN")["valid"] is False
    assert parse_acmg_codes("PM2_InvalidStrength")["valid"] is False
    assert parse_acmg_codes("PM2, PM2")["valid"] is False
    assert parse_acmg_codes("PM2_Supporting, PM2_Moderate")["valid"] is False
    assert parse_acmg_codes("BA1, PVS1")["valid"] is False
    assert parse_acmg_codes("PP1, BS4")["valid"] is False
    assert parse_acmg_codes("PP3, BP4")["valid"] is False
    assert parse_acmg_codes("LP | PM2 || ")["valid"] is False


# ------------------------------------------------------------------ Req 12: Prior Isolation & Human-Only Default
def test_req12_global_priors_cannot_alter_pp4_score(mm_orpha: MultiModalFetalEngine):
    r1 = mm_orpha.assess_pp4(present=["HP:0000256", "HP:0002983", "HP:0000926"], gene="FGFR3", ga_weeks=20.0)
    assert r1["pp4_feature_scope"] == "human_clinical_only"
    assert "descartes" not in r1["layer_scores"]
    assert "mgi_organ" not in r1["layer_scores"]
    assert not (set(r1["layer_scores"]) & {"embryo_lethal", "gnomad_constraint", "panel_green", "gencc_strong"})

    # Mutate gnomAD/IMPC prior in memory (restored immediately) and verify PP4 score is IDENTICAL
    orig_gn = mm_orpha.dev.gnomad_genes.get("FGFR3")
    try:
        mm_orpha.dev.gnomad_genes["FGFR3"] = {"loeuf": 0.99, "mis_z": -5.0}
        r2 = mm_orpha.assess_pp4(present=["HP:0000256", "HP:0002983", "HP:0000926"], gene="FGFR3", ga_weeks=20.0)
        assert r2["v2_pure_phenotype_score"] == r1["v2_pure_phenotype_score"]
        assert r2["pp4"]["pp4_tier"] == r1["pp4"]["pp4_tier"]
    finally:
        if orig_gn is not None:
            mm_orpha.dev.gnomad_genes["FGFR3"] = orig_gn


# ------------------------------------------------------------------ Req 14: Skeletal Atlas Adapter
def test_req14_skeletal_atlas_adapter_default_off_and_axial_gap(kb_orpha, mm_orpha):
    assert mm_orpha.enable_skeletal_atlas is False
    assert mm_orpha.skeletal_atlas is None
    ad = SkeletalLimbAtlasAdapter(ROOT / "data", kb_orpha)
    assert ad.available is False  # no external Zhang atlas bundled by default
    info = ad.classify_skeletal_domains(["HP:0002983", "HP:0000926"])  # Micromelia + Platyspondyly
    assert "limb_morphogenesis" in info["domains"]
    assert "axial_skeleton" in info["domains"]
    assert "axial_skeleton" in info["uncovered_domains"]


# ------------------------------------------------------------------ Req 18: Configuration & OMIM Opt-In
def test_req18_orpha_default_and_omim_explicit_opt_in():
    s_def = Settings()
    assert s_def.sources == ("ORPHA",)
    assert s_def.allow_omim is False
    s_def.check()

    s_omim_unauth = Settings(sources=("ORPHA", "OMIM"), allow_omim=False)
    with pytest.raises(RuntimeError):
        s_omim_unauth.check()
    Settings(sources=("ORPHA", "OMIM"), allow_omim=True).check()

    with pytest.raises(ValueError):
        Triage(sources=("ORPHA", "OMIM"), allow_omim=False)


# ------------------------------------------------------------------ Req 19: Concurrency & Readiness
def test_req19_concurrent_mixed_modes_parity_and_readyz():
    with TestClient(app) as client:
        rz = client.get("/readyz")
        assert rz.status_code == 200
        assert rz.json()["ready"] is True

        def call(use_prior: bool):
            r = client.post("/api/v1/fetal-rank", json={
                "present": ["HP:0000256", "HP:0002983", "HP:0000926"],
                "candidate_genes": ["FGFR3", "COL2A1", "L1CAM"],
                "use_fetal_prior": use_prior,
                "ga_weeks": 20.0,
            })
            assert r.status_code == 200
            return use_prior, r.json()["candidates"][0]["log10_prior_fetal"]

        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(call, i % 2 == 0) for i in range(12)]
            results = [f.result() for f in futs]
        for use_p, prior_val in results:
            if not use_p:
                assert prior_val == 0.0
            else:
                assert prior_val > 0.0


# ------------------------------------------------------------------ Req 21: Safe Interoperability
def test_req21_interop_json_tsv_vcf_and_ambiguity_rejection():
    rows = [
        {"case_id": "c1", "gene": "FGFR3", "genome_build": "GRCh38", "chrom": "chr4", "pos": 1806119, "ref": "G", "alt": "A", "zygosity": "het", "phase": "de_novo", "inheritance": "AD", "family_structure": "trio"},
        {"case_id": "c1", "gene": "AMBIG_ALIAS", "zygosity": "het"},
        {"case_id": "c1", "gene": "COL2A1", "chrom": "chr12", "pos": 48366748, "ref": "C", "alt": "T"},  # missing genome_build -> rejected!
    ]
    res = parse_candidate_batch_rows(rows, known_genes={"FGFR3", "COL2A1"}, alias_map={"AMBIG_ALIAS": ["G1", "G2"]})
    assert len(res.records) == 1 and res.records[0]["gene"] == "FGFR3"
    assert len(res.errors) == 2
    assert "Ambiguous" in res.errors[0]["error"]
    assert "genome_build" in res.errors[1]["error"]

    tsv = export_generic_tsv(res.records)
    res_tsv = parse_candidate_tsv(tsv, known_genes={"FGFR3"})
    assert len(res_tsv.records) == 1 and len(res_tsv.errors) == 0

    vcf = (
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\n"
        "chr4\t1806119\t.\tG\tA\t100\tPASS\tGENE=FGFR3;MOI=AD;FAMILY=trio\tGT\t0/1\n"
        "chr1\t1000\t.\tA\tT\t100\tPASS\tGENE=GENE1,GENE2\tGT\t0/1\n"
    )
    res_vcf = parse_filtered_vcf(vcf, known_genes={"FGFR3"})
    assert len(res_vcf.records) == 1 and res_vcf.records[0]["zygosity"] == "het"
    assert len(res_vcf.errors) == 1 and "Ambiguous" in res_vcf.errors[0]["error"]


# ------------------------------------------------------------------ Req 22: Jurisdiction Modules
def test_req22_jurisdiction_modules_positive_negative_boundary(kb_orpha):
    assert set(SUPPORTED_JURISDICTIONS) == {"neutral", "au_msac1793", "uk_nhs_r21", "us_smfm_acmg"}
    skel = [kb_orpha.ont.id_for_label("Short long bone"), kb_orpha.ont.id_for_label("Narrow chest")]
    soft_only = [kb_orpha.ont.id_for_label("Choroid plexus cyst")]

    # Neutral
    jn = evaluate_jurisdiction("neutral", kb_orpha, skel)
    assert jn["verdict"] == "neutral_guidance" and jn["clinical_approval_implied"] is False

    # AU MSAC 1793 (must state deferred July 2026!)
    jau = evaluate_jurisdiction("au_msac1793", kb_orpha, skel, cma_done=True)
    assert jau["authority_type"] == "policy_proposal_deferred"
    assert "DEFERRED" in jau["status_summary"].upper()

    # UK NHS R21: skeletal without placental insufficiency -> meets; with placental insufficiency -> excluded; isolated NT 5mm -> not_eligible
    juk_ok = evaluate_jurisdiction("uk_nhs_r21", kb_orpha, skel, cma_done=True)
    assert juk_ok["verdict"] == "meets"
    juk_excl = evaluate_jurisdiction("uk_nhs_r21", kb_orpha, skel, context={"placental_insufficiency": True})
    assert juk_excl["verdict"] == "meets_excluded"
    juk_nt = evaluate_jurisdiction("uk_nhs_r21", kb_orpha, [kb_orpha.ont.id_for_label("Increased nuchal translucency")], context={"nt_mm": 5.0})
    assert juk_nt["verdict"] == "not_eligible"

    # US SMFM/ACMG: guidance != coverage; soft marker alone -> not_eligible
    jus_ok = evaluate_jurisdiction("us_smfm_acmg", kb_orpha, skel, cma_done=True)
    assert jus_ok["verdict"] == "meets" and jus_ok["authority_type"] == "professional_guidance"
    jus_no = evaluate_jurisdiction("us_smfm_acmg", kb_orpha, soft_only, cma_done=True)
    assert jus_no["verdict"] == "not_eligible"


# ------------------------------------------------------------------ Req 23: Shadow-Mode Governance & Small-Cell Suppression
def test_req23_shadow_mode_governance_and_small_cell_suppression(tmp_path):
    store_p = tmp_path / "shadow.jsonl"
    # Disabled by default -> must refuse
    with pytest.raises(PermissionError):
        ShadowAuditStore(store_p, GovernanceConfig(site_id="SITE1", ethics_approval_id="HREC-1", consent_model="waiver", enabled=False))

    gov = GovernanceConfig(site_id="SITE1", ethics_approval_id="HREC-2026-01", consent_model="written_consent", min_cell_size=5, enabled=True)
    st = ShadowAuditStore(store_p, gov)

    # Reject direct identifier in study_id
    with pytest.raises(ValueError):
        st.append(study_id="Jane Doe", model_version="0.6", kb_hash="abc", calibration_version="v3",
                  ga_weeks=20.0, n_present_hpo=2, organ_group="Skeletal", decision_level="close",
                  tool_answer="Maybe", blinded_clinician_verdict="Yes")

    # Log synthetic shadow records (6 close: 4 disagree; 6 clear: 1 disagree)
    for i in range(6):
        st.append(study_id=f"SYN-CLOSE-{i}", model_version="0.6", kb_hash="abc", calibration_version="v3",
                  ga_weeks=20.0, n_present_hpo=2, organ_group="CNS", decision_level="close",
                  tool_answer="Maybe", blinded_clinician_verdict=("Yes" if i < 4 else "Maybe"))
    for i in range(6):
        st.append(study_id=f"SYN-CLEAR-{i}", model_version="0.6", kb_hash="abc", calibration_version="v3",
                  ga_weeks=21.0, n_present_hpo=3, organ_group="Skeletal", decision_level="clear",
                  tool_answer="Yes", blinded_clinician_verdict=("No" if i == 0 else "Yes"))
    # Add 2 rare organ rows to test small-cell suppression (<5)
    for i in range(2):
        st.append(study_id=f"SYN-RARE-{i}", model_version="0.6", kb_hash="abc", calibration_version="v3",
                  ga_weeks=12.0, n_present_hpo=1, organ_group="Eye", decision_level="insufficient",
                  tool_answer="Not enough evidence", blinded_clinician_verdict="No")

    # Record-level export blocked without governance_review_approved=True
    with pytest.raises(PermissionError):
        st.load_records(governance_review_approved=False)
    assert len(st.load_records(governance_review_approved=True)) == 14

    agg = st.export_aggregate()
    assert agg["by_organ_group"]["Eye"] == "<5_suppressed"
    assert agg["by_ga_bucket"]["<14w"] == "<5_suppressed"
    cc = agg["close_call_disagreement_test"]
    assert cc["status"] == "computed"
    assert cc["close_disagreement_rate"] > cc["clear_disagreement_rate"]
