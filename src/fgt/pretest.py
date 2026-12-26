"""Ranked gene list written before testing, from the fetal findings only. Research use only.

The list starts from the PanelApp fetal anomaly genes (green in Australia or England), so a gene that fetal
experts already look at is never missing. Genes outside that panel are added when the findings place them
among the first `OUTSIDE_TOP` of all genes. Everything is put in order by the engine that also ranks the genes
after sequencing, so the two lists can be compared.

The list is a prediction. It is fixed before the result is known and never used to remove a gene later.
How often it held the causal gene in published fetuses is in data/dev/pretest_list_evidence.json, written by
validation/pretest_list_eval.py for exactly this engine and these data.
"""
from __future__ import annotations

import json
from typing import Any

from .case.shortlist import engine_fingerprint
from .multimodal import MultiModalFetalEngine

SCHEMA_VERSION = "pretest_gene_list_v1"
EVIDENCE_FILE = "dev/pretest_list_evidence.json"
OUTSIDE_TOP = 50        # chosen on the fitting studies, see validation/pretest_list_eval.py
TOP_GROUP = 25          # genes named in the document; the rest go to the lab as a file
FEW_FINDINGS = 3        # fewer present findings than this: warn, and list what else to check on the scan
CHECKLIST_SHOWN = 8


def select(ranked: list[str], panel: frozenset[str] | set[str], outside_top: int = OUTSIDE_TOP) -> list[tuple[str, int, bool]]:
    """(gene, rank among all genes, on the panel) for the genes kept, in ranking order."""
    return [(g, i, g in panel) for i, g in enumerate(ranked, start=1) if g in panel or i <= outside_top]


def exome_advised(pathway: dict | None) -> tuple[bool, str]:
    """Whether the test plan includes exome or genome sequencing, and the reason in words."""
    if not pathway or pathway.get("withheld"):
        return False, "No test plan could be made, so no gene list is given."
    step = next((s for s in pathway["steps"] if s["tier"] == 4), None)
    action = step["action"] if step else "not_needed"
    if action == "consider":
        return True, "Exome or genome sequencing is an option to consider, so the list is given for that case."
    if action in ("first", "next", "parallel", "if_normal"):
        return True, "Exome or genome sequencing is part of the suggested test plan."
    return False, ("Exome or genome sequencing is not suggested for these findings, so no gene list is given. "
                   "A new scan finding can change this.")


def scan_checklist(engine: MultiModalFetalEngine, present: list[str], absent: list[str], uncertain: list[str],
                   ga_weeks: float | None) -> list[str]:
    """Structures the report does not mention, in a fixed order. A ranked order was no better (see nextlook.py)."""
    look = engine.nextlook
    out = []
    for structure, findings, ga_min in look.targets:
        if ga_weeks is not None and ga_weeks < ga_min:
            continue
        if not any(look._known(q, [*present, *uncertain], absent) for q in findings):
            out.append(structure)
    return out


def _evidence(engine: MultiModalFetalEngine) -> tuple[dict | None, str]:
    path = engine.data_dir / EVIDENCE_FILE
    if not path.is_file():
        return None, "How often this list holds the causal gene has not been measured on this installation."
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["engine"] != engine_fingerprint(engine) or data["rule"]["outside_top"] != OUTSIDE_TOP:
        return None, "The measured accuracy belongs to different data or settings, so it is not shown."
    return data, ""


def _reliability(engine: MultiModalFetalEngine, n_present: int) -> dict[str, Any]:
    data, problem = _evidence(engine)
    if data is None:
        return {"measured": False, "text": problem}
    key = "1" if n_present <= 1 else "2" if n_present == 2 else "3+"
    row = data["later_and_holdout"]["by_findings"][key]
    words = {"1": "one present finding", "2": "two present findings", "3+": "three or more present findings"}[key]
    return {"measured": True, "findings_group": key, **row,
            "text": (f"In {row['n']} published solved fetuses with {words}, the causal gene was somewhere in the list in "
                     f"{row['in_list']} and among the first {TOP_GROUP} in {row['top25']}.")}


def build_gene_list(engine: MultiModalFetalEngine, present: list[str], absent: list[str] = (),
                    uncertain: list[str] = (), ga_weeks: float | None = None, cardiac_protocol: str | None = None,
                    pathway: dict | None = None) -> dict[str, Any]:
    """The gene list for the pre-test document, or the reason there is none."""
    present, absent, uncertain = list(present), list(absent), list(uncertain)
    advised, reason = exome_advised(pathway)
    few = len(present) < FEW_FINDINGS
    out: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION, "given": bool(advised and present), "reason": reason, "n_present": len(present),
        "genes": [], "n_genes": 0, "n_panel": 0, "n_outside_panel": 0, "top_group": TOP_GROUP,
        "few_findings": few, "check_on_scan": [], "warning": "", "reliability": None,
        "note": ("A prediction from the scan findings alone. The laboratory should still analyse all genes: this list "
                 "sets an order, it does not limit the test."),
    }
    if few and present:
        checks = scan_checklist(engine, present, absent, uncertain, ga_weeks)
        out["check_on_scan"] = checks[:CHECKLIST_SHOWN]
        n = len(present)
        out["warning"] = (f"Only {n} present finding{'' if n == 1 else 's'}. "
                          + ("A gene list from so few findings is weak. " if out["given"] else "")
                          + "The report does not mention the structures listed here. A new finding there could change the "
                          + ("test plan and the gene order." if out["given"] else "test plan."))
    if not out["given"]:
        return out
    cards = engine.rank_candidates(present, absent, uncertain, ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
                                   top_k=None, include_details=False)["candidates"]
    score = {c["gene"]: c["v2_ranking_score"] for c in cards}
    chosen = select([c["gene"] for c in cards], engine.fkb.panel_green_genes)
    top = [g for g, _, _ in chosen[:TOP_GROUP]]
    detail = {c["gene"]: c for c in engine.rank_candidates(
        present, absent, uncertain, candidate_genes=top, ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
        top_k=None)["candidates"]}
    for position, (gene, overall, on_panel) in enumerate(chosen, start=1):
        row = {"position": position, "gene": gene, "rank_all_genes": overall, "on_fetal_panel": on_panel,
               "score": round(score[gene], 4)}
        if gene in detail:
            d = detail[gene]
            row |= {"condition": d.get("best_catalog_disease"), "condition_id": d.get("best_catalog_disease_id"),
                    "inheritance": d.get("established_mois") or [],
                    "matched_findings": [m["label"] for m in d.get("matched_findings") or []],
                    "published_fetuses": d.get("fetal_cohort_cases") or 0}
        out["genes"].append(row)
    out["n_genes"] = len(chosen)
    out["n_panel"] = sum(p for _, _, p in chosen)
    out["n_outside_panel"] = out["n_genes"] - out["n_panel"]
    out["reliability"] = _reliability(engine, len(present))
    out["engine"] = engine_fingerprint(engine)
    out["hpo_version"] = engine.kb.meta.get("hpo_version")
    return out


def gene_list_tsv(gene_list: dict) -> str:
    lines = ["position\tgene\ton_fetal_panel\trank_among_all_genes\tscore\tcondition\tinheritance\tmatched_findings"]
    for g in gene_list["genes"]:
        lines.append("\t".join(str(x) for x in (
            g["position"], g["gene"], "yes" if g["on_fetal_panel"] else "no", g["rank_all_genes"], g["score"],
            g.get("condition") or "", "; ".join(g.get("inheritance") or []), "; ".join(g.get("matched_findings") or []))))
    return "\n".join(lines) + "\n"
