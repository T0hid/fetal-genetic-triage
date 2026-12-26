"""Does the phenotype score beat a simple lookup of the published group yield?

Both arms see the same coded findings and share every other rule. The only difference is
whether the phenotype score may move the published yield of the phenotype group.

    python validation/cohort_eval.py --template cohort.csv      # empty file with the columns
    python validation/cohort_eval.py cohort.csv --json out.json
    python validation/cohort_eval.py --simulate 400             # made-up outcomes, checks the code only

One row per fetus, consecutive cases, including those where sequencing found nothing:
  case_id    study code, never a name or record number
  ga_weeks   gestation at the scan (may be empty)
  present, absent, uncertain    HPO ids separated by ;
  diagnosed  1 = pathogenic or likely pathogenic single-gene finding that explains the fetus, 0 = none

Code findings from the scan report before looking at the sequencing result.
Protocol and decision rule: docs/validation_protocol.md
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

COLUMNS = ["case_id", "ga_weeks", "present", "absent", "uncertain", "diagnosed"]
THRESHOLDS = (0.05, 0.10, 0.15, 0.20, 0.30)


def auc(y, p) -> float:
    """Chance that a diagnosed case scores above an undiagnosed one; ties count half."""
    y, p = np.asarray(y, bool), np.asarray(p, float)
    pos, neg = p[y], np.sort(p[~y])
    if not len(pos) or not len(neg):
        return float("nan")
    return float((np.searchsorted(neg, pos, "left") + np.searchsorted(neg, pos, "right")).sum() / 2 / len(pos) / len(neg))


def brier(y, p) -> float:
    return float(np.mean((np.asarray(p, float) - np.asarray(y, float)) ** 2))


def net_benefit(y, p, t: float) -> float:
    """Net true positives per case when sequencing everyone at or above threshold t."""
    y, go = np.asarray(y, bool), np.asarray(p, float) >= t
    return float((go & y).mean() - (go & ~y).mean() * t / (1 - t))


def _logit(p):
    p = np.clip(np.asarray(p, float), 1e-4, 1 - 1e-4)
    return np.log(p / (1 - p))


def calibration(y, p, iters: int = 50) -> dict:
    """Slope (1 is ideal, below 1 is overconfident) and calibration-in-the-large (0 is ideal)."""
    y, x = np.asarray(y, float), _logit(p)
    out = {"expected": round(float(np.mean(p)), 4), "observed": round(float(y.mean()), 4), "slope": None, "in_the_large": None}
    if y.min() == y.max():
        return out
    a = 0.0
    for _ in range(iters):
        m = 1 / (1 + np.exp(-(a + x)))
        a += float(np.clip((y - m).sum() / max((m * (1 - m)).sum(), 1e-9), -2, 2))
    out["in_the_large"] = round(a, 3)
    if np.ptp(x) < 1e-9:
        return out
    X, b = np.column_stack([np.ones_like(x), x]), np.zeros(2)
    for _ in range(iters):
        m = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        H = X.T @ (X * (m * (1 - m))[:, None]) + 1e-9 * np.eye(2)
        b += np.clip(np.linalg.solve(H, X.T @ (y - m)), -2, 2)
    out["slope"] = round(float(b[1]), 3)
    return out


def compare(y, tool, group, n_boot: int = 2000, seed: int = 11) -> dict:
    """Paired bootstrap over cases of tool minus group. Brier is reported as group minus tool, so + favours the tool."""
    y, tool, group = np.asarray(y, int), np.asarray(tool, float), np.asarray(group, float)
    stats = {"auc": lambda i: auc(y[i], tool[i]) - auc(y[i], group[i]),
             "brier_improvement": lambda i: brier(y[i], group[i]) - brier(y[i], tool[i]),
             **{f"net_benefit_{t:.2f}": (lambda i, t=t: net_benefit(y[i], tool[i], t) - net_benefit(y[i], group[i], t))
                for t in THRESHOLDS}}
    rng = np.random.default_rng(seed)
    draws = [rng.integers(0, len(y), len(y)) for _ in range(n_boot)]
    diffs = {}
    for k, f in stats.items():
        v = np.array([f(i) for i in draws])
        lo, hi = np.nanpercentile(v, [2.5, 97.5])
        diffs[k] = {"difference": round(f(np.arange(len(y))), 4), "low": round(float(lo), 4), "high": round(float(hi), 4)}

    def arm(p):
        return {"auc": round(auc(y, p), 3), "brier": round(brier(y, p), 4), "calibration": calibration(y, p),
                "net_benefit": {f"{t:.2f}": round(net_benefit(y, p, t), 4) for t in THRESHOLDS}}
    better = diffs["auc"]["low"] > 0 and diffs["brier_improvement"]["low"] > 0
    worse = diffs["auc"]["high"] < 0 or diffs["brier_improvement"]["high"] < 0
    verdict = ("The phenotype score improves on the group yield." if better and not worse else
               "The phenotype score is worse than the group yield. Set FGT_PHENOTYPE_SHIFT=off and simplify." if worse else
               "No clear improvement over the group yield. Prefer the simpler lookup unless more cases change this.")
    prev = float(y.mean())
    return {"n": len(y), "diagnosed": int(y.sum()), "tool": arm(tool), "group_yield": arm(group),
            "sequence_everyone_net_benefit": {f"{t:.2f}": round(prev - (1 - prev) * t / (1 - t), 4) for t in THRESHOLDS},
            "tool_minus_group": diffs, "verdict": verdict}


def read_cohort(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        lost = [c for c in COLUMNS if c not in (rd.fieldnames or [])]
        if lost:
            raise SystemExit(f"Missing columns: {', '.join(lost)}")
        rows, seen = [], set()
        for n, r in enumerate(rd, 2):
            if (r["diagnosed"] or "").strip() not in ("0", "1"):
                raise SystemExit(f"Line {n}: diagnosed must be 0 or 1")
            if r["case_id"] in seen:
                raise SystemExit(f"Line {n}: case_id {r['case_id']} appears twice")
            seen.add(r["case_id"])
            ids = {k: [x.strip() for x in (r[k] or "").split(";") if x.strip()] for k in ("present", "absent", "uncertain")}
            rows.append({"case_id": r["case_id"], "ga": float(r["ga_weeks"]) if (r["ga_weeks"] or "").strip() else None,
                         "y": int(r["diagnosed"]), **ids})
    return rows


def predict(triage, rows: list[dict]) -> tuple[list[float], list[float]]:
    """Single-gene probability from both arms, after a normal microarray."""
    ont = triage.kb.ont
    out = {True: [], False: []}
    for r in rows:
        t = {}
        for k in ("present", "absent", "uncertain"):
            t[k] = [ont.resolve(x) for x in r[k]]
            bad = [x for x, y in zip(r[k], t[k]) if y is None]
            if bad:
                raise SystemExit(f"Case {r['case_id']}: unknown HPO id {', '.join(bad)}")
        if not t["present"]:
            raise SystemExit(f"Case {r['case_id']}: no present finding. Record this abstention and review coding before analysis.")
        flat = [h for terms in t.values() for h in terms]
        if len(flat) != len(set(flat)):
            raise SystemExit(f"Case {r['case_id']}: duplicate or conflicting HPO terms")
        s = triage.scorer.score(t["present"], t["absent"], t["uncertain"], ga_weeks=r["ga"])  # same score for both arms
        for shift in (True, False):
            original = triage.calibrator.phenotype_shift
            try:
                triage.calibrator.phenotype_shift = shift
                c = triage.calibrator.calibrate(s.raw, s.group, s.evidence_cap)
            finally:
                triage.calibrator.phenotype_shift = original
            path = triage.pathway.run(asdict(s), asdict(c), t["present"] + t["uncertain"], True, False, None,
                                      definite=t["present"], ga_weeks=r["ga"])
            out[shift].append(path["monogenic"]["probability"])
    return out[True], out[False]


def simulate(triage, n: int, seed: int = 5) -> list[dict]:
    """Typical profiles with outcomes drawn at the published group yield. Says nothing about real performance."""
    from fgt.kb import load_resource
    prof, groups = load_resource("mellis_typical_profiles.json")["profiles"], triage.kb.mellis["groups"]
    names, rng = [g for g in prof if g in groups], np.random.default_rng(seed)
    w = np.array([max(groups[g]["n"], 1) for g in names], float)
    rows = []
    for i in range(n):
        g = names[rng.choice(len(names), p=w / w.sum())]
        labels = prof[g][rng.integers(len(prof[g]))]
        rows.append({"case_id": f"sim-{i}", "ga": 21.0, "y": int(rng.random() < groups[g]["yield"]),
                     "present": [triage.kb.ont.id_for_label(x) for x in labels], "absent": [], "uncertain": []})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cohort", nargs="?")
    ap.add_argument("--template")
    ap.add_argument("--simulate", type=int)
    ap.add_argument("--json")
    a = ap.parse_args()
    if a.template:
        with open(a.template, "x", newline="") as fh:
            csv.writer(fh).writerow(COLUMNS)
        return 0
    if not a.cohort and not a.simulate:
        ap.error("give a cohort CSV, --template or --simulate")
    from fgt.pipeline import Triage
    triage = Triage()
    rows = simulate(triage, a.simulate) if a.simulate else read_cohort(Path(a.cohort))
    y = [r["y"] for r in rows]
    if len(set(y)) < 2:
        raise SystemExit("The cohort needs both diagnosed and undiagnosed cases.")
    res = compare(y, *predict(triage, rows))
    if a.simulate:
        res = {"warning": "SIMULATED OUTCOMES. This only shows that the code runs.", **res}
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
