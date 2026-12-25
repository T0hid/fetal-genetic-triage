"""Compare two documents from the same encounter. No probability or eligibility output."""
from collections import defaultdict
import re

EXAMPLES = [
    {"title": "Uncertainty lost", "scan": "Fetal ultrasound at 23+1 weeks. Agenesis of the corpus callosum. Possible atrioventricular septal defect. No hydrops.",
     "referral": "Agenesis of the corpus callosum. Atrioventricular septal defect."},
    {"title": "Missing detail", "scan": "Detailed scan at 20+4 weeks. Short ribs. Femoral bowing. Mild polyhydramnios.",
     "referral": "Short ribs."},
    {"title": "Conflicting status", "scan": "Anomaly scan at 21 weeks. No ventriculomegaly. Cleft lip.",
     "referral": "Ventriculomegaly. Cleft lip."},
    {"title": "Limited information", "scan": "Follow-up ultrasound at 23 weeks. Images limited. Repeat views planned.",
     "referral": "Ventriculomegaly."},
]


def compare_documents(rules, scan: str, referral: str) -> dict:
    left, right = rules.extract(scan), rules.extract(referral)

    def group(extraction):
        groups = defaultdict(list)
        for f in extraction.findings:
            groups[f.hpo_id].append(f)
        return groups

    def evidence_text(original, finding):
        # Show negation and uncertainty cues, not just the noun captured by the rule.
        # If the phrase occurs more than once, keep all possible source sentences.
        span = finding.evidence.strip()
        sentences = re.split(r"(?<=[.!?])\s+|[\r\n]+", original)
        return [line.strip() for line in sentences if span and span.casefold() in line.casefold()] or [span]

    def side(items, original):
        if not items:
            return None
        states = sorted({f.status for f in items})
        return {"status": states[0] if len(states) == 1 else "mixed",
                "evidence": list(dict.fromkeys(line for f in items for line in evidence_text(original, f)))}

    a, b = group(left), group(right)
    rows = []
    for code in dict.fromkeys([*a, *b]):
        x, y = side(a.get(code), scan), side(b.get(code), referral)
        if any(d and d["status"] == "mixed" for d in (x, y)):
            kind = "Mixed statements"
        elif not x:
            kind = "Referral only"
        elif not y:
            kind = "Negative finding" if x["status"] == "absent" else "Scan only"
        elif x["status"] != y["status"]:
            kind = "Status differs"
        else:
            kind = "Same code and status"
        rows.append({"id": code, "label": (a.get(code) or b[code])[0].label,
                     "scan": x, "referral": y, "kind": kind})
    order = ["Mixed statements", "Status differs", "Scan only", "Referral only",
             "Negative finding", "Same code and status"]
    rows.sort(key=lambda r: order.index(r["kind"]))
    notes = []
    if not left.findings or not right.findings:
        notes.append("At least one text has no recognised finding. Review both originals in full.")
    if left.ga_weeks is not None and right.ga_weeks is not None and left.ga_weeks != right.ga_weeks:
        notes.append("Gestational ages differ. Check that both texts refer to the same encounter.")
    return {"rows": rows, "notes": notes, "scan_weeks": left.ga_weeks, "referral_weeks": right.ga_weeks,
            "scope": "Exact HPO codes and status only. Missing matches can reflect wording, coding or extraction errors."}
