from fgt.extract.rules import RuleExtractor, parse_ga


def by_label(ex):
    return {f.label: f.status for f in ex.findings}


def test_gestational_age_formats():
    assert parse_ga("scan at 21+3 weeks") == round(21 + 3 / 7, 2)
    assert parse_ga("22 weeks 4 days") == round(22 + 4 / 7, 2)
    assert parse_ga("at 20 weeks") == 20.0
    assert parse_ga("no dating") is None


def test_negation_and_uncertainty(kb):
    rx = RuleExtractor(kb)
    ex = rx.extract("No ventriculomegaly. Possible cleft lip. Polyhydramnios. Hydrops not seen.")
    s = by_label(ex)
    assert s["Ventriculomegaly"] == "absent"
    assert s["Cleft lip"] == "uncertain"
    assert s["Polyhydramnios"] == "present"
    assert s["Hydrops fetalis"] == "absent"


def test_measurements(kb):
    rx = RuleExtractor(kb)
    s = by_label(rx.extract("Lateral ventricle atrium 11 mm. NT measured 4.8 mm."))
    assert s.get("Mild fetal ventriculomegaly") == "present"
    assert s.get("Increased nuchal translucency") == "present"


def test_normal_statement_does_not_override_finding(kb):
    rx = RuleExtractor(kb)
    s = by_label(rx.extract("Heart normal. Kidneys normal."))
    assert s["Abnormal heart morphology"] == "absent"
    s = by_label(rx.extract("Tetralogy of Fallot. The heart is otherwise normal."))
    assert "Abnormal heart morphology" not in s


def test_abnormal_terms_need_abnormal_wording(kb):
    s = by_label(RuleExtractor(kb).extract("Normal four chamber view. Growth normal."))
    assert "Abnormal four chamber view of the fetal heart" not in s
    assert "Growth abnormality" not in s


def test_mild_is_kept_when_words_stand_between(kb):
    rx = RuleExtractor(kb)
    assert by_label(rx.extract("Mild unilateral ventriculomegaly.")) == {"Mild fetal ventriculomegaly": "present"}
    assert by_label(rx.extract("Mild left-sided ventriculomegaly.")) == {"Mild fetal ventriculomegaly": "present"}
    assert by_label(rx.extract("Severe bilateral ventriculomegaly.")) == {"Ventriculomegaly": "present"}
    assert by_label(rx.extract("No mild bilateral ventriculomegaly."))["Mild fetal ventriculomegaly"] == "absent"
