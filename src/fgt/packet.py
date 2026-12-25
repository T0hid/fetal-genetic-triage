"""Lab referral packet: what a sequencing lab needs before the sample arrives.

The tool runs before sequencing, so no genes or variants are known. The packet holds:
1. the structured fetal phenotype (present findings by organ system, findings looked
   for and not seen, uncertain findings, gestational age);
2. a phenotype-derived virtual gene panel for filtering exome or genome data later;
3. one expected diagnostic yield (from the test pathway), the calibrated phenotype score that
   feeds it (Mellis et al. 2022, doi:10.1002/pd.6115) and the phenotype fit by inheritance mode;
4. the suggested test order across the four steps (rapid chromosome test, microarray,
   gene panel, exome or genome), with the chance each step finds the cause.
"""
from __future__ import annotations

PANEL_NOTE = ("Phenotype only. The panel helps prioritise variants; it does not replace "
              "genome-wide analysis. On 16 published fetal cases, half had no catalogued "
              "phenotype-gene match (docs/gene_ranking_pd70256.md). How well the ranking does "
              "depends on how many findings the report carries; the packet states which band this "
              "case falls in under gene_rank_reliability.")


def build_packet(case_id: str, ga_weeks: float | None, findings: list[dict], score: dict,
                 likelihood: dict, recommendation: dict, group_of, pathway: dict | None = None) -> dict:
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
    panel = score.get("virtual_panel") or []
    if pathway and pathway.get("withheld"):
        return {"case_id": case_id, "stage": "review_required", "reason": pathway["summary"],
                "phenotype": {"gestational_age_weeks": ga_weeks, "organ_systems": [],
                              "present_by_system": present, "looked_for_not_seen": absent, "uncertain": uncertain},
                "expected_yield": None, "phenotype_score": None, "test": None, "inheritance_share": {},
                "virtual_panel": {"genes": [], "n_genes": 0, "n_tier1": 0, "rule": pathway["summary"]}}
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
            "source": "Mellis R, et al. Prenat Diagn 2022;42(6):662-685, Table 3. doi:10.1002/pd.6115",
            "note": likelihood.get("note", ""),
        },
        "inheritance_share": score.get("inheritance_share", {}),
        "virtual_panel": {
            "rule": score.get("panel_rule", ""),
            "n_genes": len(panel),
            "n_tier1": sum(1 for g in panel if g["tier"] == 1),
            "genes": panel,
            "note": PANEL_NOTE,
            "gene_rank_reliability": score.get("gene_rank_reliability", {}),
        },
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


def panel_tsv(packet: dict) -> str:
    lines = ["rank\tgene\ttier\tshare\tinheritance\tbest_matching_disease\tdisease_id\tn_findings_matched"]
    for i, g in enumerate(packet["virtual_panel"]["genes"], 1):
        lines.append(f"{i}\t{g['gene']}\t{g['tier']}\t{g['share']:.6g}\t{'; '.join(g['inheritance'])}\t"
                     f"{g['disease_name']}\t{g['disease_id']}\t{g['n_matched']}")
    return "\n".join(lines) + "\n"
