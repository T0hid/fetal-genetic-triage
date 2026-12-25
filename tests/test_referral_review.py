from fgt.extract.rules import RuleExtractor
from fgt.review import compare_documents, EXAMPLES


def test_discrepancies_and_limits(kb):
    rules = RuleExtractor(kb)
    pairs = [compare_documents(rules, e["scan"], e["referral"]) for e in EXAMPLES]
    assert any(x["kind"] == "Status differs" and x["scan"]["status"] == "uncertain"
               for x in pairs[0]["rows"])
    assert "Possible" in pairs[0]["rows"][0]["scan"]["evidence"][0]
    assert "No ventriculomegaly" in pairs[2]["rows"][0]["scan"]["evidence"][0]
    assert any(x["kind"] == "Scan only" for x in pairs[1]["rows"])
    assert any(x["kind"] == "Status differs" and x["scan"]["status"] == "absent"
               for x in pairs[2]["rows"])
    assert pairs[3]["notes"] and pairs[3]["rows"][0]["kind"] == "Referral only"
    for p in pairs:
        assert "recommendation" not in p and "likelihood" not in p
    empty = compare_documents(rules, "Scan at 19 weeks.", "Scan at 21 weeks.")
    assert not empty["rows"] and len(empty["notes"]) == 2
