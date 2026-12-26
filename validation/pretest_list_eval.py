"""How often the gene list written before testing holds the causal gene.

Compares four lists on published solved fetuses:
  current      the phenotype-disease panel used so far (score.py)
  fixed_panel  PanelApp fetal genes with no order, the usual practice
  ranked_panel the same genes, ordered for the fetus by the engine
  chosen       ranked_panel plus genes from outside it that rank in the first N of all genes

Step 1 looks at N on the fitting studies, each scored with its own study left out of the cohort layer. The
ranking weights were fitted on all fitting studies together, so those figures are optimistic and only used to
choose N. Step 2 applies the N set in fgt/pretest.py to studies that were never used to fit the ranker.

PanelApp was curated partly from published prenatal studies, possibly including these, so the coverage of the
panel is optimistic for every list that uses it.

    python validation/pretest_list_eval.py --choose OUT.json                 step 1
    python validation/pretest_list_eval.py --test [--external CSV] OUT.json  step 2, also writes the evidence file

CSV is inputs_manual/external_cases.csv from https://github.com/huulocmedvnu/prenatal-hpo-ranking
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import statistics
from collections import defaultdict
from pathlib import Path

from calibrate_shortlist import CASES, external_cases, solved_cases

from fgt.case.shortlist import engine_fingerprint
from fgt.fetal_kb import CURATION_STUDIES, HOLDOUT_STUDIES, build_fetal_kb, load_fetal_kb
from fgt.kb import DEFAULT_DATA, build_kb
from fgt.multimodal import MultiModalFetalEngine
from fgt.pretest import EVIDENCE_FILE, OUTSIDE_TOP, select
from fgt.score import Scorer

TRY = (0, 10, 25, 50, 100, 200)


def lists_for(engine: MultiModalFetalEngine, scorer: Scorer, case: dict) -> dict:
    """Position of the causal gene (0 = not in the list) and the size of each list."""
    causal = {g.upper() for g in case["genes"]}
    ranked = [c["gene"] for c in engine.rank_candidates(
        case["present"], case["absent"], case["uncertain"], ga_weeks=case["ga_weeks"], top_k=None,
        include_details=False)["candidates"]]
    panel = engine.fkb.panel_green_genes

    def place(genes: list[str]) -> dict:
        return {"position": next((i for i, g in enumerate(genes, 1) if g in causal), 0), "size": len(genes)}

    current = [g.gene.upper() for g in scorer.score(case["present"], case["absent"], case["uncertain"],
                                                    ga_weeks=case["ga_weeks"]).virtual_panel]
    out = {"current": place(current),
           "fixed_panel": {"position": 1 if causal & panel else 0, "size": len(panel)}}
    for n in TRY:
        out[f"top{n}"] = place([g for g, _, _ in select(ranked, panel, n)])
    out["n_present"] = len(case["present"])
    out["study"] = case["study"]
    return out


def summary(rows: list[dict], name: str) -> dict:
    at = [r[name]["position"] for r in rows]
    out = {"n": len(rows), "in_list": sum(p > 0 for p in at), "median_size": statistics.median(r[name]["size"] for r in rows)}
    if name != "fixed_panel":  # it has no order
        out |= {f"top{k}": sum(0 < p <= k for p in at) for k in (10, 25)}
    return out


def by_findings(rows: list[dict], name: str) -> dict:
    groups = defaultdict(list)
    for r in rows:
        groups["1" if r["n_present"] <= 1 else "2" if r["n_present"] == 2 else "3+"].append(r)
    return {k: summary(groups[k], name) for k in ("1", "2", "3+")}


def choose() -> dict:
    kb = build_kb()
    scorer = Scorer(kb)
    everything = json.loads(CASES.read_text(encoding="utf-8"))["cases"]
    rows = []
    for study in CURATION_STUDIES:
        fkb = build_fetal_kb(everything, kb, allowed_studies=set(CURATION_STUDIES) - {study})
        engine = MultiModalFetalEngine(kb, fkb)
        rows += [lists_for(engine, scorer, c) for c in solved_cases((study,))]
    return {"studies": list(CURATION_STUDIES),
            "lists": {n: summary(rows, n) for n in ("current", "fixed_panel", *(f"top{n}" for n in TRY))}}


def test(external: Path | None) -> dict:
    engine = MultiModalFetalEngine(build_kb(), load_fetal_kb())
    scorer = Scorer(engine.kb)
    chosen = f"top{OUTSIDE_TOP}"
    names = ("current", "fixed_panel", "top0", chosen)
    groups = {"holdout": solved_cases(HOLDOUT_STUDIES)}
    if external:
        groups["later"] = external_cases(external, engine)
    rows = {k: [lists_for(engine, scorer, c) for c in v] for k, v in groups.items()}
    pooled = [r for v in rows.values() for r in v]
    return {
        "generated_date": dt.date.today().isoformat(), "rule": {"outside_top": OUTSIDE_TOP},
        "studies": {k: sorted({r["study"] for r in v}) for k, v in rows.items()},
        "groups": {k: {n: summary(v, n) for n in names} for k, v in rows.items()},
        "later_and_holdout": {"all": summary(pooled, chosen), "by_findings": by_findings(pooled, chosen),
                              "current_by_findings": by_findings(pooled, "current")},
        "engine": engine_fingerprint(engine), "cases_sha256": hashlib.sha256(CASES.read_bytes()).hexdigest(),
        "external_sha256": hashlib.sha256(external.read_bytes()).hexdigest() if external else None,
        "limitations": ["Solved, published fetuses only.",
                        "PanelApp was curated partly from published prenatal studies, so its coverage is optimistic."],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--choose", action="store_true")
    mode.add_argument("--test", action="store_true")
    ap.add_argument("--external", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    result = choose() if a.choose else test(a.external)
    a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if a.test:
        (DEFAULT_DATA / EVIDENCE_FILE).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "engine"}, indent=2))


if __name__ == "__main__":
    main()
