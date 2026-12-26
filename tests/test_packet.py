from pathlib import Path

from fgt.pipeline import Triage
from fgt.pretest import gene_list_tsv

EX = Path(__file__).resolve().parents[1] / "examples"


def test_referral_packet_pre_sequencing():
    t = Triage()
    res = t.run((EX / "multisystem.txt").read_text(), cma_done=True)
    pk = res["referral_packet"]
    assert pk["stage"] == "pre-sequencing"
    ph = pk["phenotype"]
    assert ph["present_by_system"] and ph["looked_for_not_seen"]
    assert len(ph["organ_systems"]) > 1
    gl = pk["gene_list"]
    genes = [g["gene"] for g in gl["genes"]]
    assert gl["given"] and gl["n_genes"] == len(genes) == len(set(genes))
    # every fetal panel gene is on the list, so an ordering error cannot hide one
    assert t.engine.fkb.panel_green_genes <= set(genes)
    assert [g["position"] for g in gl["genes"]] == list(range(1, len(genes) + 1))
    assert abs(sum(pk["inheritance_share"].values()) - 1) < 0.02
    ps = pk["phenotype_score"]
    assert ps["low"] <= ps["probability"] <= ps["high"] and "10.1002/pd.6115" in ps["source"]
    ey = pk["expected_yield"]
    assert ey is None or (0 <= ey["probability"] <= 1 and ey["meaning"])
    tsv = gene_list_tsv(gl).splitlines()
    assert len(tsv) == gl["n_genes"] + 1 and tsv[0].startswith("position\tgene")


def test_inheritance_parsed(kb):
    modes = {m for d in kb.diseases.values() for m in d.inheritance}
    assert {"Autosomal dominant", "Autosomal recessive", "X-linked"} <= modes
