"""Calibrate the shortlist margin on published solved fetuses, and compare set rules on development cases.

Calibration uses the four studies that were never used to fit the ranker (HOLDOUT_STUDIES). The rule
is chosen on the fitting studies (CURATION_STUDIES), each scored with its own study left out of the
cohort layer. The ranking weights were fitted on all fitting studies together, so the development
figures are optimistic.

Usage:
    python validation/calibrate_shortlist.py                       write data/dev/shortlist_calibration.json
    python validation/calibrate_shortlist.py --development OUT     write the rule comparison to OUT
    python validation/calibrate_shortlist.py --external CSV OUT    apply the installed cutoff to later cohorts

CSV is inputs_manual/external_cases.csv from https://github.com/huulocmedvnu/prenatal-hpo-ranking
(one row per finding: cohort, case, genes, hpo_id).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import statistics
from pathlib import Path

from fgt.case.shortlist import CALIBRATION_FILE, SCHEMA_VERSION, conformal_cutoff, engine_fingerprint, load_calibration
from fgt.fetal_kb import CURATION_STUDIES, HOLDOUT_STUDIES, build_fetal_kb, load_fetal_kb
from fgt.kb import DEFAULT_DATA, build_kb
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


def calibrate() -> dict:
    engine = MultiModalFetalEngine(build_kb(), load_fetal_kb())
    overlap = set(engine.fkb.studies_included) & set(HOLDOUT_STUDIES)
    if overlap:
        raise SystemExit(f"Calibration studies are part of the cohort layer: {sorted(overlap)}")
    rows = [score_case(engine, c) for c in solved_cases(HOLDOUT_STUDIES)]
    cutoff = conformal_cutoff([r["margin"] for r in rows], COVERAGE)
    if cutoff is None:
        raise SystemExit("Too few solved fetuses for the coverage target")
    return {
        "schema_version": SCHEMA_VERSION,
        "generated_date": dt.date.today().isoformat(),
        "method": "split conformal, margin between the leading gene and the lowest-scoring causal gene",
        "unit": "one solved fetus",
        "target_coverage": COVERAGE,
        "max_genes": MAX_GENES,
        "margin_cutoff": cutoff,
        "n_fetuses": len(rows),
        "studies": {s: sum(r["study"] == s for r in rows) for s in HOLDOUT_STUDIES},
        "n_causal_gene_outside_catalogue": sum(r["outside_catalogue"] for r in rows),
        "median_all_gene_set_size": statistics.median(set_sizes(r, "margin", cutoff) for r in rows),
        "engine": engine_fingerprint(engine),
        "cases_sha256": hashlib.sha256(CASES.read_bytes()).hexdigest(),
        "limitations": [
            "Margins come from ranking all catalogue genes, because no matching VCF was available. For a candidate "
            "list that contains the causal gene the margin can only be smaller, so the cutoff is conservative.",
            "Calibration fetuses are published solved cases. Fetuses that differ from them, including unsolved and "
            "novel-gene cases, are not covered by the stated average.",
            "Coverage is an average over fetuses, not a probability for one fetus.",
        ],
    }


def evaluate_external(path: Path) -> dict:
    engine = MultiModalFetalEngine(build_kb(), load_fetal_kb())
    calibration, problem = load_calibration(engine)
    if calibration is None:
        raise SystemExit(problem)
    cases: dict[tuple[str, str], dict] = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            case = cases.setdefault((r["cohort"], r["case"]), {
                "study": r["cohort"], "genes": r["genes"].split(";"), "present": [], "absent": [], "uncertain": [],
                "ga_weeks": None})
            term = engine.kb.ont.resolve(r["hpo_id"])
            if term is None:
                raise SystemExit(f"{r['hpo_id']} is not in the installed HPO release")
            case["present"].append(term)
    out: dict = {"source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                 "margin_cutoff": calibration["margin_cutoff"], "cohorts": {}}
    rows = [score_case(engine, c) for c in cases.values()]
    for cohort in dict.fromkeys(r["study"] for r in rows):
        mine = [r for r in rows if r["study"] == cohort]
        sizes = [set_sizes(r, "margin", calibration["margin_cutoff"]) for r in mine]
        out["cohorts"][cohort] = {
            "fetuses": len(mine), **{f"top_{k}": sum(r["rank"] <= k for r in mine) for k in (1, 5, 10)},
            "covered": sum(r["margin"] <= calibration["margin_cutoff"] for r in mine),
            "median_all_gene_set_size": statistics.median(sizes),
            "sets_within_limit": sum(s <= calibration["max_genes"] for s in sizes),
            "causal_gene_outside_catalogue": sum(r["outside_catalogue"] for r in mine)}
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--development", type=Path, metavar="OUT", help="write the development rule comparison and stop")
    ap.add_argument("--external", type=Path, nargs=2, metavar=("CSV", "OUT"), help="evaluate later cohorts and stop")
    a = ap.parse_args()
    if a.development:
        result, target = compare_rules(), a.development
    elif a.external:
        result, target = evaluate_external(a.external[0]), a.external[1]
    else:
        result, target = calibrate(), DEFAULT_DATA / CALIBRATION_FILE
    target.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
