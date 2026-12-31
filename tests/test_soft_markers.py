"""Soft markers alone must not lead to sequencing, and chromosome rates must come from the finding when one is known."""
from itertools import combinations

import pytest

from fgt.jurisdictions import evaluate_jurisdiction
from fgt.pathway import _wilson
from fgt.pipeline import Triage

ORDINARY = ["Echogenic intracardiac focus", "Fetal choroid plexus cysts", "Fetal pyelectasis", "Echogenic fetal bowel",
            "Single umbilical artery", "Mild fetal ventriculomegaly", "Thickened nuchal skin fold",
            "Aberrant right subclavian artery", "Hypoplasia of fetal nasal bone"]


@pytest.fixture(scope="module")
def triage():
    return Triage()


def plan(triage, *labels, **kw):
    out = triage.run_terms([triage.kb.ont.id_for_label(x) for x in labels], ga_weeks=20, **kw)
    return out["test_pathway"], out


def step(tp, tier):
    return next(s for s in tp["steps"] if s["tier"] == tier)


@pytest.mark.parametrize("labels", [*[(x,) for x in ORDINARY], *combinations(ORDINARY, 2)], ids=" + ".join)
def test_soft_markers_alone_do_not_lead_to_exome(triage, labels):
    tp, _ = plan(triage, *labels)
    assert tp["answer"]["word"] == "No"
    assert step(tp, 4)["action"] == "not_needed"
    assert tp["decision"]["level"] == "rule"


def test_soft_marker_figures_are_the_published_ones(triage):
    one, out = plan(triage, "Echogenic intracardiac focus")
    two, _ = plan(triage, "Echogenic intracardiac focus", "Fetal choroid plexus cysts")
    assert one["causes"]["cnv"]["value"] == pytest.approx(78 / 3633, abs=0.001)
    assert two["causes"]["cnv"]["value"] == pytest.approx(22 / 639, abs=0.001)
    assert out["likelihood"]["fixed"] and out["likelihood"]["probability"] == 0 and out["likelihood"]["high"] > 0.2
    assert "Zeng 2025" in one["yield"]["per100"]


def test_a_short_femur_depends_on_its_centile(triage):
    alone, _ = plan(triage, "Short fetal femur length")
    assert alone["answer"]["word"] == "Maybe" and "centile" in alone["answer"]["reason"]
    assert alone["monogenic"]["probability"] == pytest.approx(8 / 40)
    assert (alone["monogenic"]["low"], alone["monogenic"]["high"]) == pytest.approx(_wilson(8, 40), abs=0.002)
    very_short, _ = plan(triage, "Short fetal femur length", context={"long_bone_centile": 0.4})
    assert very_short["group"] == "Skeletal" and very_short["answer"]["word"] == "Yes"
    assert very_short["msac"]["verdict"] == "meets"
    ordinary, _ = plan(triage, "Short fetal femur length", context={"long_bone_centile": 4})
    assert ordinary["answer"]["word"] == "Maybe"


def test_a_structural_finding_still_counts_next_to_a_soft_marker(triage):
    alone, _ = plan(triage, "Ventricular septal defect")
    with_marker, out = plan(triage, "Ventricular septal defect", "Echogenic fetal bowel")
    assert alone["group"] == with_marker["group"] == "Cardiac"
    assert out["score"]["systems"] == ["Cardiac"]
    assert plan(triage, "Short fetal femur length", "Femoral bowing")[0]["group"] == "Skeletal"


def test_pp4_keeps_the_soft_marker_list_it_was_calibrated_with(triage):
    kb = triage.kb
    arsa = kb.ont.id_for_label("Aberrant right subclavian artery")
    assert arsa in kb.minor_markers and not kb.is_soft_marker(arsa)
    assert kb.ont.id_for_label("Hydronephrosis") not in kb.minor_markers


@pytest.mark.parametrize("label", ["Breech presentation", "Nuchal cord", "Placenta previa"])
def test_position_cord_and_placenta_are_no_reason_to_test(triage, label):
    tp, _ = plan(triage, label)
    assert tp["answer"]["word"] == "Review required" and "not a fetal anomaly" in tp["summary"]
    both, _ = plan(triage, label, "Echogenic intracardiac focus")
    assert both["answer"]["word"] == "No"


@pytest.mark.parametrize("labels, x, n, doi", [
    (("Holoprosencephaly",), 51, 127, "10.26650/IUITFD.2020.0071"),
    (("Alobar holoprosencephaly", "Omphalocele"), 15, 22, "10.1038/s41598-021-88245-0"),
    (("Omphalocele",), 1, 12, "10.1038/s41598-021-88245-0"),
    (("Omphalocele", "Ventricular septal defect"), 15, 22, "10.1038/s41598-021-88245-0"),
    (("Duodenal atresia",), 28, 132, "10.1186/s12884-022-04401-y"),
])
def test_chromosome_rate_comes_from_the_finding(triage, labels, x, n, doi):
    tp, _ = plan(triage, *labels)
    cause = tp["causes"]["aneuploidy"]
    assert cause["basis"] == "finding" and cause["value"] == pytest.approx(x / n, abs=0.001)
    assert cause["estimates"][0]["doi"] == doi
    assert step(tp, 1)["action"] == "first"


def test_a_low_chance_nipt_is_named_beside_the_chromosome_rate(triage):
    tp, _ = plan(triage, "Holoprosencephaly", cfdna_low_risk=True)
    assert tp["shares"]["after_low_chance_nipt"] and "NIPT" in tp["yield"]["per100"]
    assert not plan(triage, "Holoprosencephaly")[0]["shares"]["after_low_chance_nipt"]


@pytest.mark.parametrize("code", ["neutral", "au_msac1793", "uk_nhs_r21", "us_smfm_acmg"])
def test_country_modules_find_every_label_they_use(triage, code):
    """A label that HPO does not have used to count as "not found" without a word."""
    L = triage.kb.ont.id_for_label
    for labels in (["Mild fetal ventriculomegaly"], ["Talipes equinovarus"], ["Spina bifida"], ["Enlarged kidney"],
                   ["Hydrops fetalis"], ["Echogenic intracardiac focus", "Short fetal femur length"]):
        evaluate_jurisdiction(code, triage.kb, [L(x) for x in labels], cma_done=True, context={"nt_mm": 4.0}, ga_weeks=20)


def test_uk_rule_for_isolated_mild_ventriculomegaly(triage):
    L = triage.kb.ont.id_for_label

    def r21(*labels, **ctx):
        return evaluate_jurisdiction("uk_nhs_r21", triage.kb, [L(x) for x in labels], cma_done=True, context=ctx)
    mild = r21("Mild fetal ventriculomegaly")
    assert mild["verdict"] == "not_eligible" and "mild ventriculomegaly" in mild["not_met"][0]
    assert r21("Short fetal femur length")["verdict"] == "not_eligible"
    assert r21("Short fetal femur length", long_bone_centile=0.5)["verdict"] == "meets"
    assert r21("Ventriculomegaly")["verdict"] == "meets"
    arrhythmia = L("Arrhythmia")
    assert arrhythmia not in triage.kb.minor_markers  # its code had been listed as the echogenic focus
