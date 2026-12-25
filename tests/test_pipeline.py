from pathlib import Path

from fgt.pipeline import Triage

EX = Path(__file__).resolve().parents[1] / "examples"


def test_end_to_end_examples():
    t = Triage()
    skel = t.run((EX / "skeletal_dysplasia.txt").read_text(), cma_done=True)
    vm = t.run((EX / "isolated_mild_vm.txt").read_text(), cma_done=True)
    assert skel["likelihood"]["probability"] > vm["likelihood"]["probability"]
    assert vm["recommendation"]["test"] == vm["test_pathway"]["summary"]
    assert skel["recommendation"]["test"] == skel["referral_packet"]["test"]["suggestion"]
    pp = skel["phenopacket"]
    assert pp["phenotypicFeatures"] and pp["metaData"]["phenopacketSchemaVersion"] == "2.0"
    assert any(f.get("excluded") for f in pp["phenotypicFeatures"])
