"""Lab referral packet: what a sequencing lab needs before the sample arrives.

This document is written before testing, so no variants are known. It holds:
1. the structured fetal phenotype (present findings by organ system, findings looked
   for and not seen, uncertain findings, gestational age);
2. a gene list ranked for this fetus (pretest.py), given only when exome or genome sequencing is part of the plan;
3. one expected diagnostic yield (from the test pathway), the calibrated phenotype score that
   feeds it (Mellis et al. 2022, doi:10.1002/pd.6115) and the phenotype fit by inheritance mode;
4. the suggested test order across the four steps (rapid chromosome test, microarray,
   gene panel, exome or genome), with the chance each step finds the cause.
"""
from __future__ import annotations

def build_packet(case_id: str, ga_weeks: float | None, findings: list[dict], score: dict,
                 likelihood: dict, recommendation: dict, group_of, pathway: dict | None = None,
                 gene_list: dict | None = None) -> dict:
    present: dict[str, list[dict]] = {}
    absent, uncertain = [], []
    for f in findings:
        item = {"hpo_id": f["hpo_id"], "label": f["label"]}
        if f["status"] == "present":
            present.setdefault(group_of(f["hpo_id"]) or "Other", []).append(item)
        elif f["status"] == "absent":
            absent.append(item)
        else:
            uncertain.append(item)
    if pathway and pathway.get("withheld"):
        return {"case_id": case_id, "stage": "review_required", "reason": pathway["summary"],
                "phenotype": {"gestational_age_weeks": ga_weeks, "organ_systems": [],
                              "present_by_system": present, "looked_for_not_seen": absent, "uncertain": uncertain},
                "expected_yield": None, "phenotype_score": None, "test": None, "inheritance_share": {},
                "gene_list": gene_list}
    reasons = [r for r in recommendation.get("reasons") or [] if not r.startswith("Calibrated")]
    return {
        "case_id": case_id,
        "stage": "pre-sequencing",
        "phenotype": {
            "gestational_age_weeks": ga_weeks,
            "organ_systems": score.get("systems", []),
            "present_by_system": present,
            "looked_for_not_seen": absent,
            "uncertain": uncertain,
        },
        # One yield for the lab (same number as the web page and PDF), from the test pathway.
        "expected_yield": ({"probability": pathway["yield"]["value"], "meaning": pathway["yield"]["meaning"],
                            "breakdown": pathway["yield"]["per100"]} if pathway and pathway.get("yield") else None),
        # Calibrated phenotype score: an input that moves the single-gene estimate, not a separate yield.
        "phenotype_score": {
            "probability": likelihood["probability"],
            "low": likelihood["low"],
            "high": likelihood["high"],
            "phenotype_group": likelihood["group"],
            "group_yield": likelihood["group_yield"],
            "group_ci": list(likelihood["group_ci"]),
            "group_yield_significant": likelihood.get("group_yield_significant", True),
            "group_p": likelihood.get("group_p", ""),
            "source": ("Published rate for soft markers, see note" if likelihood.get("fixed") else
                       "Mellis R, et al. Prenat Diagn 2022;42(6):662-685, Table 3. doi:10.1002/pd.6115"),
            "fixed": bool(likelihood.get("fixed")),
            "note": likelihood.get("note", ""),
        },
        "inheritance_share": score.get("inheritance_share", {}),
        "gene_list": gene_list,
        "test": ({"suggestion": pathway["summary"],
                  "order": [{"tier": st["tier"], "test": st["test"], "action": st["action"], "order": st["order"],
                             "finds_cause": st["finds_cause"]} for st in pathway["steps"]],
                  "decision": pathway.get("decision"),
                  "cause_shares": pathway["shares"], "mode": pathway.get("mode", "stepwise"),
                  # separate from the main pathway: the draft funding check and its own plan
                  "msac_1793_draft": ({**{k: pathway["msac"][k] for k in ("verdict", "line", "met", "grey", "exclusions")},
                                       "funded_plan": pathway.get("funded", {}).get("summary", "")}
                                      if pathway.get("msac") else None)} if pathway else
                 {"suggestion": recommendation["test"], "reason": reasons[-1] if reasons else "Expected yield is low for this phenotype."}),
    }
