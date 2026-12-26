"""Compare the rules for cutting the shortlist, and read the published case sets used in the other checks.

The rule is chosen on the fitting studies (CURATION_STUDIES), each scored with its own study left out of the
cohort layer. The ranking weights were fitted on all fitting studies together, so these figures are optimistic.
The cutoff in data/dev/shortlist_calibration.json is written by whole_path_eval.py calibrate.

    python validation/calibrate_shortlist.py OUT.json
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from pathlib import Path

from fgt.case.shortlist import conformal_cutoff
from fgt.fetal_kb import CURATION_STUDIES, build_fetal_kb
from fgt.kb import build_kb
from fgt.multimodal import MultiModalFetalEngine

CASES = Path(__file__).resolve().parent / "option1_all_prenatal_cases.json"
COVERAGE = 0.90
MAX_GENES = 10


def solved_cases(studies: tuple[str, ...]) -> list[dict]:
    cases = json.loads(CASES.read_text(encoding="utf-8"))["cases"]
    return [c for c in cases if c["study"] in studies and c["category"] == "Diagnostic" and c["genes"] and c["present"]]


def score_case(engine: MultiModalFetalEngine, case: dict) -> dict:
    causal = sorted({g.upper() for g in case["genes"]})
    pool = engine.all_genes + [g for g in causal if g not in set(engine.all_genes)]
    ranked = engine.rank_candidates(case["present"], case["absent"], case["uncertain"], candidate_genes=pool,
                                    ga_weeks=case["ga_weeks"], top_k=None, include_details=False)["candidates"]
    scores = [c["v2_ranking_score"] for c in ranked]
    lowest = min(c["v2_ranking_score"] for c in ranked if c["gene"] in causal)
    return {"study": case["study"], "rank": max(c["rank"] for c in ranked if c["gene"] in causal),
            "margin": round(scores[0] - lowest, 4), "score": lowest, "scores": scores,
            "outside_catalogue": any(g not in set(engine.all_genes) for g in causal)}


def set_sizes(row: dict, rule: str, cutoff: float) -> int:
    if rule == "margin":
        return sum(round(row["scores"][0] - s, 4) <= cutoff for s in row["scores"])
    return sum(s >= -cutoff for s in row["scores"])


def compare_rules() -> dict:
    kb = build_kb()
    cases = solved_cases(CURATION_STUDIES)
    everything = json.loads(CASES.read_text(encoding="utf-8"))["cases"]
    rows: list[dict] = []
    for study in CURATION_STUDIES:
        mine = [c for c in cases if c["study"] == study]
        fkb = build_fetal_kb(everything, kb, allowed_studies=set(CURATION_STUDIES) - {study})
        engine = MultiModalFetalEngine(kb, fkb)
        rows += [score_case(engine, c) for c in mine]
    out: dict = {"n_fetuses": len(rows), "target_coverage": COVERAGE, "rules": {}}
    for rule in ("margin", "absolute_score"):
        covered, sizes = 0, []
        for study in CURATION_STUDIES:
            value = (lambda r: r["margin"]) if rule == "margin" else (lambda r: -r["score"])
            cutoff = conformal_cutoff([value(r) for r in rows if r["study"] != study], COVERAGE)
            assert cutoff is not None
            for r in (r for r in rows if r["study"] == study):
                covered += value(r) <= cutoff
                sizes.append(set_sizes(r, rule, cutoff))
        out["rules"][rule] = {"covered": covered, "median_set_size": statistics.median(sizes),
                              "mean_set_size": round(statistics.mean(sizes), 1),
                              "sets_within_limit": sum(s <= MAX_GENES for s in sizes)}
    return out


def external_cases(path: Path, engine: MultiModalFetalEngine) -> list[dict]:
    """Later cohorts, in the same form as the published studies.

    The file is inputs_manual/external_cases.csv from https://github.com/huulocmedvnu/prenatal-hpo-ranking,
    one row for each finding (cohort, case, genes, hpo_id).
    """
    cases: dict[tuple[str, str], dict] = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            case = cases.setdefault((r["cohort"], r["case"]), {
                "study": r["cohort"], "genes": r["genes"].split(";"), "present": [], "absent": [], "uncertain": [],
                "ga_weeks": None, "inheritance": r.get("inheritance") or ""})
            term = engine.kb.ont.resolve(r["hpo_id"])
            if term is None:
                raise SystemExit(f"{r['hpo_id']} is not in the installed HPO release")
            case["present"].append(term)
    return list(cases.values())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    result = compare_rules()
    a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
