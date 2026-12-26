"""Set the PP4 levels against other fetal disease genes, then test them on fetuses that were not used.

What changed from recalibrate_pp4_v2.py (v3), and why:
  1. Wrong genes. v3 used 10 random panel genes and 5 other solved genes for each fetus. Most were easy to rule out,
     so its top level held up poorly against other fetal disease genes. Here every other gene solved in the fitting
     studies is a wrong gene for each fetus.
  2. Score. v3 scored a gene on its own. Here the score is the gene's share of the fit across the whole fetal panel.
  3. Points. Each level gives fewer points than its cutoff was set for (RELATIVE_PP4_LEVELS in fgt/pp4.py), because
     likelihood ratios fell on fetuses from later studies.

The findings features of each fitting study are made with that study left out of the cohort layer. The weights are a
conditional logistic fit (one causal gene chosen from the panel). To score a study, they are fitted on the others.

    python validation/calibrate_pp4_relative.py features CACHE [--later external_cases.csv] [--extra extra_cases.json]
    python validation/calibrate_pp4_relative.py calibrate CACHE
    python validation/calibrate_pp4_relative.py test CACHE OUT.json
    python validation/calibrate_pp4_relative.py compare OUT.json

`features` is the slow step and writes a cache outside the repository. `calibrate` reads the fitting studies only.
`compare` puts the new score beside the other tools, on the fetuses and wrong genes of run_comparator_benchmark.py.
"""
from __future__ import annotations

import argparse
import json
import pickle
import random
from pathlib import Path

import numpy as np
from calibrate_shortlist import CASES, external_cases, solved_cases

from fgt.fetal_kb import (
    CURATION_STUDIES,
    HOLDOUT_STUDIES,
    build_fetal_kb,
    load_fetal_kb,
    load_open_validity,
)
from fgt.kb import DEFAULT_DATA, build_kb
from fgt.multimodal import (
    CALIBRATION_SCHEMA,
    MultiModalFetalEngine,
    load_multimodal_engine,
)
from fgt.pp4 import (
    RELATIVE_METHOD,
    RELATIVE_PP4_LEVELS,
    calibrate_pp4_exclusive_intervals,
    cluster_bootstrap_interval_lr,
    log_sum_exp,
    relative_fit,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "dev" / "pp4_calibration_v4.json"
MODES = {"omim_free": ("ORPHA",), "plugin": ("ORPHA", "OMIM")}
SCOPES = {"human_clinical_only": ("phrank_{}_norm", "phrank_{}_log", "cat_lr_{}", "fetal_eb_lr"),
          "multimodal_pure": ("phrank_{}_norm", "phrank_{}_log", "cat_lr_{}", "fetal_eb_lr", "descartes", "mgi_organ")}
L2 = 0.01
N_BOOT = 2000


def layers(mode: str, scope: str) -> list[str]:
    return [k.format("orpha" if mode == "omim_free" else "omim") for k in SCOPES[scope]]


def features(engine: MultiModalFetalEngine, case: dict) -> dict | None:
    """The layer values of every panel gene for one fetus, or None where the tool would not give PP4."""
    causal = sorted({g.upper() for g in case["genes"]})
    known = [g for g in causal if engine.is_established_gene(g)[0]]
    if not known or engine.check_pp4_safety_cautions(case["present"])[0]:
        return None
    genes = sorted(engine.fkb.panel_green_genes)
    genes += [g for g in causal if g not in engine.fkb.panel_green_genes]
    feats, _ = engine._feature_bundle(case["present"], case["absent"], case["uncertain"], genes, case["ga_weeks"], None)
    names = layers(engine.prefix, "multimodal_pure")
    return {"study": case["study"], "genes": genes, "n_panel": len(engine.fkb.panel_green_genes), "causal": causal, "known": known,
            "layers": names, "X": np.array([[feats[k].get(g, 0.0) for k in names] for g in genes])}


def make_features(a: argparse.Namespace) -> None:
    everything = json.loads(CASES.read_text(encoding="utf-8"))["cases"]
    fitting = solved_cases(CURATION_STUDIES)
    out: dict = {}
    for mode, sources in MODES.items():
        kb = build_kb(DEFAULT_DATA, sources=sources)
        shipped = MultiModalFetalEngine(kb, load_fetal_kb())
        validity = load_open_validity(DEFAULT_DATA)
        rows = []
        for study in CURATION_STUDIES:
            fkb = build_fetal_kb(everything, kb, allowed_studies=set(CURATION_STUDIES) - {study}, preloaded_validity=validity)
            engine = MultiModalFetalEngine(kb, fkb)
            rows += [features(engine, c) for c in fitting if c["study"] == study]
        sets = {"fitting": rows, "holdout": [features(shipped, c) for c in solved_cases(HOLDOUT_STUDIES)]}
        if a.later:
            sets["later"] = [features(shipped, c) for c in external_cases(a.later, shipped)]
        if a.extra:
            sets["extra"] = [features(shipped, c) for c in json.loads(a.extra.read_text(encoding="utf-8"))]
        solved = {g for r in rows if r for g in r["known"]}
        out[mode] = {"sets": {k: [r for r in v if r] for k, v in sets.items()}, "not_assessed": {k: sum(r is None for r in v) for k, v in sets.items()},
                     "established": sorted(g for g in {g for v in sets.values() for r in v if r for g in r["genes"]} if shipped.is_established_gene(g)[0]),
                     "solved_fitting": sorted(solved)}
        print(mode, {k: (len(v), out[mode]["not_assessed"][k]) for k, v in out[mode]["sets"].items()}, flush=True)
    a.cache.write_bytes(pickle.dumps(out))


def fit_weights(rows: list[dict], names: list[str]) -> np.ndarray:
    """Conditional logistic fit with no negative weight: the causal gene against the whole panel."""
    w = np.full(len(names), 0.5)
    data = []
    for r in rows:
        cols = [r["layers"].index(k) for k in names]
        data.append((r["X"][:, cols], next(i for i, g in enumerate(r["genes"]) if g in r["causal"])))
    for _ in range(100):
        grad, hess = L2 * w, L2 * np.eye(len(names))
        for X, y in data:
            z = X @ w
            p = np.exp(z - z.max())
            p /= p.sum()
            mean = p @ X
            grad = grad - (X[y] - mean) / len(data)
            hess = hess + ((X * p[:, None]).T @ X - np.outer(mean, mean)) / len(data)
        new = np.maximum(w - np.linalg.solve(hess, grad), 0.0)
        done = abs(new - w).max() < 1e-7
        w = new
        if done:
            break
    return w


def record(r: dict, i: int, names: list[str], w: np.ndarray, wrong: set[str], relative: bool = True) -> dict:
    """One fetus: the causal gene's score and the score of every wrong gene, as the tool would work them out."""
    z = r["X"][:, [r["layers"].index(k) for k in names]] @ w
    n = r["n_panel"]
    base = log_sum_exp(z[:n])
    fit = (lambda j: z[j] - (base if j < n else float(np.logaddexp(base, z[j])))) if relative else (lambda j: z[j])
    return {"case_id": f"{r['study']}:{i}", "study": r["study"], "gene_cluster": r["known"][0],
            "pos_score": max(float(fit(j)) for j, g in enumerate(r["genes"]) if g in r["known"]),
            "neg_scores": [float(fit(j)) for j, g in enumerate(r["genes"]) if g in wrong and g not in r["causal"]]}


def calibrate(a: argparse.Namespace) -> None:
    cache = pickle.loads(a.cache.read_bytes())
    models = {}
    for mode, data in cache.items():
        rows, wrong = data["sets"]["fitting"], set(data["solved_fitting"])
        for scope in SCOPES:
            names = layers(mode, scope)
            recs = []
            for study in sorted({r["study"] for r in rows}):
                w = fit_weights([r for r in rows if r["study"] != study], names)
                recs += [record(r, i, names, w, wrong) for i, r in enumerate(rows) if r["study"] == study]
            cal = calibrate_pp4_exclusive_intervals(recs, min_pos_hits=15, n_boot=N_BOOT, seed=2026)
            tiers = {}
            for level in RELATIVE_PP4_LEVELS:
                found = cal["tiers"][level["set_at"]]
                keep = ("threshold", "upper_threshold", "interval_lr", "interval_ci95", "interval_lo95_onesided",
                        "gene_cluster_lo95_onesided", "pos_hits", "n_pos", "neg_hits", "n_neg")
                tiers[level["level"]] = found and {"points": level["points"], "set_at_lr": level["set_at_lr"], **{k: found[k] for k in keep}}
            weights = fit_weights(rows, names)
            models[f"{mode}_{scope}"] = {"method": RELATIVE_METHOD, "weights": {k: round(float(v), 4) for k, v in zip(names, weights, strict=True)},
                                         "n_fetuses": len(recs), "n_wrong_genes": len(wrong), "tiers": tiers}
            print(mode, scope, models[f"{mode}_{scope}"]["weights"])
            for k, t in tiers.items():
                print("  ", k, t and {x: t[x] for x in ("points", "threshold", "interval_lr", "interval_lo95_onesided", "gene_cluster_lo95_onesided", "pos_hits", "n_pos")})
    OUT.write_text(json.dumps({
        "schema_version": CALIBRATION_SCHEMA, "generated_date": "2026-12-26", "research_use_only": True,
        "calibration_studies": list(CURATION_STUDIES), "script": "validation/calibrate_pp4_relative.py",
        "score": "natural log of the gene's share of the summed exp(weighted findings score) over the fetal panel",
        "wrong_genes": "every other established gene solved in the fitting studies",
        "note": "Each cutoff is the lowest score whose likelihood ratio has a one-sided 95% lower bound (fetuses resampled) at or "
                "above set_at_lr. The level gives fewer points than that, because ratios fell on fetuses from later studies.",
        "models": models}, indent=2) + "\n", encoding="utf-8")


def interval(recs: list[dict], lo: float, hi: float | None) -> dict:
    s = cluster_bootstrap_interval_lr(recs, lo, hi, n_boot=N_BOOT, seed=2026)
    g = cluster_bootstrap_interval_lr(recs, lo, hi, cluster_key="gene_cluster", n_boot=N_BOOT, seed=2026)
    return {"lr": s["interval_lr"], "ci95": s["ci95"], "lower95_one_sided": s["lo95_onesided"], "gene_resampled_lower95": g["lo95_onesided"],
            "causal": s["pos_hits"], "fetuses": s["n_pos"], "wrong": s["neg_hits"], "wrong_pairs": s["n_neg"]}


def test(a: argparse.Namespace) -> None:
    cache = pickle.loads(a.cache.read_bytes())
    new = json.loads(OUT.read_text(encoding="utf-8"))["models"]
    old = json.loads((ROOT / "data" / "dev" / "pp4_v2_calibration_v3.json").read_text(encoding="utf-8"))["models"]
    out: dict = {"calibration": OUT.name, "wrong_genes": "every other established gene solved in the same group of studies", "groups": {}, "models": {}}
    for mode, data in cache.items():
        sets = {k: v for k, v in data["sets"].items() if k != "fitting"}
        groups = {**{k: [k] for k in sets}, "holdout_and_later": [k for k in ("holdout", "later") if k in sets]}
        for scope in SCOPES:
            key, names = f"{mode}_{scope}", layers(mode, scope)
            res: dict = {}
            for group, members in groups.items():
                rows = [r for m in members for r in sets[m]]
                wrong = {g for r in rows for g in r["known"]} & set(data["established"])
                out["groups"][f"{mode}:{group}"] = {"fetuses": len(rows), "not_assessed": sum(data["not_assessed"][m] for m in members), "wrong_genes": len(wrong)}
                for name, cal, relative in (("now", new[key], True), ("before", old[key], False)):
                    w = np.array([cal["weights"][k] for k in names])
                    recs = [record(r, i, names, w, wrong, relative) for i, r in enumerate(rows)]
                    res.setdefault(group, {})[name] = {
                        t: {"points": e["points"], **interval(recs, e["threshold"], e["upper_threshold"])} for t, e in cal["tiers"].items() if e}
            out["models"][key] = res
    a.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    for g, r in out["models"]["omim_free_human_clinical_only"].items():
        for n, t in r.items():
            for k, v in t.items():
                print(f"{g:18s} {n:6s} {k:18s} {v['points']} points  LR {v['lr']:5.1f} ({v['ci95'][0]:.1f} to {v['ci95'][1]:.1f}), lower {v['lower95_one_sided']:.1f}, by gene {v['gene_resampled_lower95']:.1f}  {v['causal']}/{v['fetuses']}")


def causal_found(causal: list[float], wrong: list[float], share: float = 0.01) -> int:
    """Causal genes at or above the lowest cutoff that flags at most this share of the wrong genes."""
    p, n = np.array(causal), np.array(wrong)
    return next((int((p >= t).sum()) for t in np.unique(np.concatenate([p, n])) if (n >= t).mean() <= share), 0)


def compare(a: argparse.Namespace) -> None:
    engine = load_multimodal_engine()
    cal = engine.pp4_calibrations["human_clinical_only"]
    cases = json.loads((ROOT / "validation" / "option1_holdout_cases.json").read_text(encoding="utf-8"))["cases"]
    solved = [c for c in cases if c["category"] == "Diagnostic"]
    unsolved = [c for c in cases if c["category"] == "Negative"]
    panel = sorted(engine.fkb.panel_green_genes)
    genes = sorted({g.upper() for c in solved for g in c["genes"]})

    def scores(case: dict, wanted: list[str]) -> list[float]:
        if not case["present"]:
            return [-99.0] * len(wanted)
        pool = sorted({*panel, *wanted})
        feats, _ = engine._feature_bundle(case["present"], case.get("absent", []), case.get("uncertain", []), pool, case.get("ga_weeks"), None)
        z = {g: sum(w * feats[k].get(g, 0.0) for k, w in cal["weights"].items()) for g in pool}
        on_panel = {g: z[g] for g in panel}
        return [relative_fit(z[g], on_panel, g) for g in wanted]

    causal, others, random_genes = [], [], []
    for i, c in enumerate(solved):  # the seeds of run_comparator_benchmark.py, so the wrong genes are the same
        mine = [g.upper() for g in c["genes"]]
        causal.append(max(scores(c, mine)))
        others += scores(c, random.Random(90000 + i).sample([g for g in genes if g not in mine], 10))
    for i, c in enumerate(unsolved):
        random_genes += scores(c, random.Random(80000 + i).sample(panel, 5))
    tools = json.loads((ROOT / "results" / "comparator_benchmark_v3.json").read_text(encoding="utf-8"))["tool_summary"]
    out = {"solved_fetuses": len(solved), "note": "Causal genes found when 1% of the wrong genes are flagged. Other tools are read from comparator_benchmark_v3.json.",
           "other_solved_fetal_genes": {"pairs": len(others), "PP4_now": causal_found(causal, others),
                                        **{t: v["sens_at_1pct_wrong_gene_fpr"]["pos_hits"] for t, v in tools.items()}},
           "random_panel_genes_in_unsolved_fetuses": {"pairs": len(random_genes), "PP4_now": causal_found(causal, random_genes),
                                                      **{t: v["sens_at_1pct_unsolved_alert"]["pos_hits"] for t, v in tools.items()}}}
    a.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("features")
    f.add_argument("cache", type=Path)
    f.add_argument("--later", type=Path)
    f.add_argument("--extra", type=Path)
    f.set_defaults(run=make_features)
    c = sub.add_parser("calibrate")
    c.add_argument("cache", type=Path)
    c.set_defaults(run=calibrate)
    t = sub.add_parser("test")
    t.add_argument("cache", type=Path)
    t.add_argument("out", type=Path)
    t.set_defaults(run=test)
    m = sub.add_parser("compare")
    m.add_argument("out", type=Path)
    m.set_defaults(run=compare)
    a = ap.parse_args()
    a.run(a)


if __name__ == "__main__":
    main()
