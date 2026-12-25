"""Draft MSAC 1793 eligibility line and the funded genome pathway (PICO p.8, p.10, p.26 to 28)."""
import pytest

from fgt.pipeline import Triage


@pytest.fixture(scope="module")
def t():
    return Triage()


def run(t, labels, **ctx):
    ids = [t.kb.ont.id_for_label(x) for x in labels]
    return t.run_terms(ids, context=ctx)["test_pathway"]


def test_default_is_stepwise_and_always_has_eligibility_line(t):
    tp = run(t, ["Hydrops fetalis"])
    assert tp["mode"] == "stepwise"
    assert tp["msac"]["verdict"] == "meets"
    assert "Expected yield about" in tp["msac"]["line"] and "draft" not in tp["msac"]["line"].split(":")[-1]
    assert "deferred" in tp["msac"]["status"].lower()


def test_funded_genome_pathway_genome_alone_or_exome_with_microarray(t):
    tp = run(t, ["Hydrops fetalis"], funded_genome=True)
    assert tp["funded"]["applied"]
    main = {st["tier"]: st for st in tp["steps"]}
    assert main[2]["action"] != "with_exome" and "MSAC" not in tp["summary"]   # main pathway untouched
    s = {st["tier"]: st for st in tp["funded"]["steps"]}
    assert s[2]["action"] == "with_exome"          # microarray only with exome, not as triage (p.10)
    assert "genome sequencing alone" in s[4]["test"] and "Trio" in s[4]["test"]
    assert any("p.26" in r for r in s[2]["reasons"])  # not co-claimed with genome
    assert all("MSAC" not in g["body"] for g in tp["guidelines"])


def test_singleton_when_parents_unavailable(t):
    tp = run(t, ["Hydrops fetalis"], funded_genome=True, trio_available=False)
    s4 = next(st for st in tp["funded"]["steps"] if st["tier"] == 4)
    assert s4["test"].startswith("Singleton")
    assert tp["msac"]["test"].startswith("Singleton") and "AAAA" not in tp["msac"]["test"]


def test_nt_threshold(t):
    assert run(t, ["Increased nuchal translucency"], nt_mm=5.2)["msac"]["verdict"] == "meets"
    assert run(t, ["Increased nuchal translucency"], nt_mm=4.0)["msac"]["verdict"] == "meets"
    assert run(t, ["Increased nuchal translucency"], nt_mm=3.0)["msac"]["verdict"] == "not_eligible"
    assert run(t, ["Increased nuchal translucency"])["msac"]["verdict"] == "grey"


def test_growth_restriction_needs_centile_and_no_placental_insufficiency(t):
    fgr = ["Intrauterine growth retardation"]
    assert run(t, fgr, growth_centile=0.5, placental_insufficiency=False)["msac"]["verdict"] == "meets"
    assert run(t, fgr, growth_centile=0.5, placental_insufficiency=True)["msac"]["verdict"] == "not_eligible"
    assert run(t, fgr)["msac"]["verdict"] == "grey"


def test_short_long_bones_under_first_centile(t):
    assert run(t, ["Short femur"], long_bone_centile=0.5)["msac"]["verdict"] == "meets"
    assert run(t, ["Short femur"])["msac"]["verdict"] == "grey"


def test_pregen_exclusions_are_flags(t):
    tp = run(t, ["Ventricular septal defect"], funded_genome=True)
    assert tp["msac"]["verdict"] == "meets_excluded"
    assert not tp["funded"]["applied"]   # funded pathway not applied when an exclusion applies
    assert run(t, ["Mild fetal ventriculomegaly"])["msac"]["exclusions"]
    assert run(t, ["Duodenal atresia"], nongenetic_cause=True)["msac"]["verdict"] == "meets_excluded"


def test_multisystem_qualifies(t):
    tp = run(t, ["Ventricular septal defect", "Duodenal atresia"])
    assert tp["msac"]["verdict"] == "meets"
    assert "more than one organ system" in tp["msac"]["met"][0]


def test_cma_done_in_funded_mode(t):
    ids = [t.kb.ont.id_for_label("Hydrops fetalis")]
    tp = t.run_terms(ids, cma_done=True, context={"funded_genome": True})["test_pathway"]
    assert "microarray already normal" in tp["funded"]["summary"].lower()


def test_hygroma_and_nt_are_not_an_organ_system(t):
    m = run(t, ["Cystic hygroma", "Transposition of the great arteries"])["msac"]
    assert not any("more than one organ system" in x for x in m["met"])
    assert any("heart" in x for x in m["met"])


def test_great_vessel_anomaly_reads_as_heart(t):
    assert any("heart" in x for x in run(t, ["Hypoplastic aortic arch"])["msac"]["met"])
