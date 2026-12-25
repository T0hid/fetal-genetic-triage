from pathlib import Path

from fgt.packet import panel_tsv
from fgt.pipeline import Triage

EX = Path(__file__).resolve().parents[1] / "examples"


def test_referral_packet_pre_sequencing():
    t = Triage()
    res = t.run((EX / "multisystem.txt").read_text(), cma_done=True)
    pk = res["referral_packet"]
    assert pk["stage"] == "pre-sequencing"
    ph = pk["phenotype"]
    assert ph["present_by_system"] and ph["looked_for_not_seen"]
    assert len(ph["organ_systems"]) > 1
    vp = pk["virtual_panel"]
    assert 0 < vp["n_tier1"] <= 25 and vp["n_genes"] >= vp["n_tier1"]
    genes = [g["gene"] for g in vp["genes"]]
    assert len(genes) == len(set(genes))
    # every panel gene's best disease features at least half of the present findings
    n_present = sum(len(v) for v in ph["present_by_system"].values())
    assert all(g["n_matched"] >= (n_present + 1) // 2 for g in vp["genes"])
    assert abs(sum(pk["inheritance_share"].values()) - 1) < 0.02
    ps = pk["phenotype_score"]
    assert ps["low"] <= ps["probability"] <= ps["high"] and "10.1002/pd.6115" in ps["source"]
    ey = pk["expected_yield"]
    assert ey is None or (0 <= ey["probability"] <= 1 and ey["meaning"])
    tsv = panel_tsv(pk).splitlines()
    assert len(tsv) == vp["n_genes"] + 1 and tsv[0].startswith("rank\tgene\ttier")


def test_inheritance_parsed(kb):
    modes = {m for d in kb.diseases.values() for m in d.inheritance}
    assert {"Autosomal dominant", "Autosomal recessive", "X-linked"} <= modes
