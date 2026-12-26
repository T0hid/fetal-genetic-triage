"""Requirements 06, 07 & 12: Strictly Leak-Free Nested-LOSO Exclusive-Interval & Monotone Local LR Recalibration.

Eliminates ALL defects found in historical `build_v2_pp4_calibration.py`:
  1. Uses deterministic SHA-256 per-fetus seeding (never process-salted Python `hash()`).
  2. Rebuilds `fetal_kb`, `FullHpoPhrank`, feature scaling, and logistic weights STRICTLY inside
     each 5-study training fold (zero weight-averaging leakage across folds).
  3. Evaluates BOTH:
     - `human_clinical_only` (Full-HPO Phrank + catalog LR + fetal cohort EB LR — NO Descartes/MGI)
     - `multimodal_pure` (adds Descartes fetal scRNA + MGI developmental organ morphology)
     in BOTH `omim_free` (`ORPHA`) and `plugin` (`ORPHA+OMIM`) modes.
  4. Applies final pipeline guardrails (gene-disease validity + nonspecific/soft-marker filter) BEFORE calibration.
  5. Calibrates mutually exclusive intervals (`calibrate_pp4_exclusive_intervals`) AND monotone local LR
     (`fit_monotone_local_lr`) using fetus-clustered bootstrap (`n_boot = 2000`), plus:
     - Gene-clustered sensitivity
     - Leave-one-study-out threshold stability (nested LOSO threshold reselection!)
     - Direct comparison against legacy cumulative i.i.d. binomial calibration.
  6. Never touches `validation/option1_holdout_cases.json` during fitting/calibration.

Outputs:
  - `data/dev/pp4_v2_calibration_v3.json` (runtime exclusive-interval research calibration)
  - `audit/pp4_recalibration_report.json` (full diagnostic & nested-LOSO stability ledger)
"""
from __future__ import annotations

import hashlib
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from fgt.dev_layers import DevelopmentalLayers, FullHpoPhrank  # noqa: E402
from fgt.fetal_intel import FetalIntelEngine  # noqa: E402
from fgt.fetal_kb import CURATION_STUDIES, build_fetal_kb, load_fetal_kb  # noqa: E402
from fgt.kb import build_kb  # noqa: E402
from fgt.multimodal import MultiModalFetalEngine  # noqa: E402
from fgt.pp4 import (  # noqa: E402
    calibrate_pp4_exclusive_intervals,
    calibrate_pp4_thresholds_legacy_cumulative,
    cluster_bootstrap_interval_lr,
    fit_monotone_local_lr,
)
from fgt.score import Scorer  # noqa: E402


def _det_seed(salt: str, key: str) -> int:
    return int.from_bytes(hashlib.sha256(f"{salt}:{key}".encode("utf-8")).digest()[:8], "big")


def _fit_logreg_nonneg(X: np.ndarray, y: np.ndarray, l2: float = 30.0, n_iter: int = 30) -> np.ndarray:
    """Standardized L2-regularized logistic regression projected to non-negative monotonic weights."""
    mu = X.mean(axis=0)
    sd = X.std(axis=0) + 1e-6
    Xs = (X - mu) / sd
    n, d = Xs.shape
    w = np.zeros(d + 1, dtype=np.float64)
    Xa = np.hstack([Xs, np.ones((n, 1), dtype=np.float64)])
    reg = np.eye(d + 1, dtype=np.float64) * l2
    reg[-1, -1] = 0.0
    for _ in range(n_iter):
        z = np.clip(Xa @ w, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        grad = Xa.T @ (p - y) + reg @ w
        W = p * (1.0 - p) + 1e-8
        H = (Xa.T * W) @ Xa + reg
        step = np.linalg.solve(H, grad)
        w -= step
        if float(np.max(np.abs(step))) < 1e-6:
            break
    return np.maximum(0.0, w[:-1] / sd)


def main() -> int:
    t0 = time.time()
    all_cases = json.loads((ROOT / "validation" / "option1_all_prenatal_cases.json").read_text(encoding="utf-8"))["cases"]
    cur_cases = [c for c in all_cases if c["category"] == "Diagnostic" and c["study"] in CURATION_STUDIES and c.get("present")]
    studies = sorted({c["study"] for c in cur_cases})

    kb_orpha = build_kb(ROOT / "data", sources=("ORPHA",))
    kb_omim = build_kb(ROOT / "data", sources=("ORPHA", "OMIM"))
    kb_orpha.precompute_prop()
    kb_omim.precompute_prop()
    sc_orpha = Scorer(kb_orpha)
    sc_omim = Scorer(kb_omim)
    base_fkb = load_fetal_kb(ROOT / "data")
    preloaded_val = base_fkb.validity
    panel_pool = sorted(base_fkb.panel_green_genes)
    dev = DevelopmentalLayers(ROOT / "data", kb_omim)
    mm_guard = MultiModalFetalEngine(kb_orpha, base_fkb, data_dir=ROOT / "data", scorer=sc_orpha)

    hpoa = ROOT / "data" / "raw" / "phenotype.hpoa"
    g2d = ROOT / "data" / "raw" / "genes_to_disease.txt"
    orpha_xml = ROOT / "data" / "raw" / "en_product6.xml"
    all_diag_genes = sorted({g.upper() for c in cur_cases for g in c["genes"]})

    # Step 1: Extract out-of-fold LOSO per-fetus feature tables (strictly training-fold fetal_kb + Phrank)
    case_records: list[dict] = []
    for held in studies:
        train_c = [c for c in cur_cases if c["study"] != held]
        test_c = [c for c in cur_cases if c["study"] == held]
        fkb_fold = build_fetal_kb(train_c, kb_omim, preloaded_validity=(preloaded_val, {}))
        eng_o = FetalIntelEngine(kb_orpha, fkb_fold, sc_orpha, use_fetal_kb=True, use_fetal_prior=False)
        eng_m = FetalIntelEngine(kb_omim, fkb_fold, sc_omim, use_fetal_kb=True, use_fetal_prior=False)
        ph_o = FullHpoPhrank(kb_orpha, hpoa, g2d, sources=("ORPHA",), fetal_kb=fkb_fold, orpha_xml_path=orpha_xml)
        ph_m = FullHpoPhrank(kb_omim, hpoa, g2d, sources=("ORPHA", "OMIM"), fetal_kb=fkb_fold, orpha_xml_path=orpha_xml)

        for c in test_c:
            rng = random.Random(_det_seed("fgt_recal_v3_negs", c["case_id"]))
            tgenes = [g.upper() for g in c["genes"]]
            tset = set(tgenes)
            dec_panel = rng.sample([g for g in panel_pool if g not in tset], 10)
            dec_wg = rng.sample([g for g in all_diag_genes if g not in tset], 5)
            pool = list(dict.fromkeys(tgenes + dec_panel + dec_wg))
            negs = [g for g in pool if g not in tset]

            q_pres, q_abs, q_unc, ga = c["present"], c.get("absent", []), c.get("uncertain", []), c.get("ga_weeks")
            safety_block, _ = mm_guard.check_pp4_safety_cautions(q_pres)
            est_true = any(mm_guard.is_established_gene(g)[0] for g in tgenes)
            est_negs = [g for g in negs if mm_guard.is_established_gene(g)[0]]

            po_n = ph_o.score_genes(q_pres, pool, use_bridges=True, normalize=True)
            pm_n = ph_m.score_genes(q_pres, pool, use_bridges=True, normalize=True)
            po_l = {g: math.log1p(max(0.0, v)) for g, v in ph_o.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()}
            pm_l = {g: math.log1p(max(0.0, v)) for g, v in ph_m.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()}
            ro = eng_o.rank_candidates(q_pres, q_abs, q_unc, candidate_genes=pool, ga_weeks=ga, top_k=None, include_details=False)
            rm = eng_m.rank_candidates(q_pres, q_abs, q_unc, candidate_genes=pool, ga_weeks=ga, top_k=None, include_details=False)
            co = {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in ro["candidates"]}
            cm = {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in rm["candidates"]}
            fl = {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_fetal"]))) for r in rm["candidates"]}
            ds = dev.score_descartes_alignment(q_pres, pool)
            mg = dev.score_mgi_organ_alignment(q_pres, pool)

            case_records.append({
                "case_id": c["case_id"],
                "study": c["study"],
                "genes": tgenes,
                "gene_cluster": tgenes[0],
                "negs": negs,
                "est_negs": est_negs,
                "safety_block": safety_block,
                "est_true": est_true,
                "feats": {
                    "phrank_orpha_norm": po_n,
                    "phrank_orpha_log": po_l,
                    "cat_lr_orpha": co,
                    "phrank_omim_norm": pm_n,
                    "phrank_omim_log": pm_l,
                    "cat_lr_omim": cm,
                    "fetal_eb_lr": fl,
                    "descartes": ds,
                    "mgi_organ": mg,
                },
            })

    print(f"[{time.time()-t0:.1f}s] Extracted leak-free LOSO features for {len(case_records)} curation fetuses.", flush=True)

    # Step 2: Strictly nested LOSO weight fitting & out-of-fold scoring for 4 PP4 model scopes:
    model_specs = {
        "omim_free_human_clinical_only": ["phrank_orpha_norm", "phrank_orpha_log", "cat_lr_orpha", "fetal_eb_lr"],
        "omim_free_multimodal_pure": ["phrank_orpha_norm", "phrank_orpha_log", "cat_lr_orpha", "fetal_eb_lr", "descartes", "mgi_organ"],
        "plugin_human_clinical_only": ["phrank_omim_norm", "phrank_omim_log", "cat_lr_omim", "fetal_eb_lr"],
        "plugin_multimodal_pure": ["phrank_omim_norm", "phrank_omim_log", "cat_lr_omim", "fetal_eb_lr", "descartes", "mgi_organ"],
    }

    full_report: dict = {
        "generated_date": "2026-12-26",
        "calibration_studies": list(CURATION_STUDIES),
        "n_curation_fetuses_total": len(case_records),
        "n_post_guardrail_fetuses": sum(1 for r in case_records if (not r["safety_block"]) and r["est_true"]),
        "n_safety_blocked_in_curation": sum(1 for r in case_records if r["safety_block"]),
        "models": {},
    }
    runtime_cal: dict = {
        "schema_version": "pp4_calibration_v3_exclusive_interval",
        "generated_date": "2026-12-26",
        "calibration_studies": list(CURATION_STUDIES),
        "research_use_only": True,
        "clinical_validation_status": "UNVALIDATED_RESEARCH_ONLY_DO_NOT_USE_FOR_AUTOMATIC_VUS_UPGRADES",
        "default_pp4_feature_scope": "human_clinical_only",
        "note": (
            "Calibrated strictly on post-guardrail out-of-fold nested-LOSO predictions using exclusive "
            "interval LRs and fetus-clustered bootstrap one-sided 95% lower bounds. PP4_VeryStrong is "
            "permanently disabled per Biesecker et al. (AJHG 2024). Unsupported tiers are withheld."
        ),
        "models": {},
    }

    for mname, fkeys in model_specs.items():
        # Fit weights strictly inside each 5-study training fold; score held-out 6th study!
        fold_weights = []
        oof_post_records: list[dict] = []
        for held in studies:
            tr = [r for r in case_records if r["study"] != held]
            te = [r for r in case_records if r["study"] == held]
            X_rows, y_rows = [], []
            for r in tr:
                fm = r["feats"]
                for g in r["genes"]:
                    X_rows.append([fm[k].get(g, 0.0) for k in fkeys])
                    y_rows.append(1.0)
                for g in r["negs"]:
                    X_rows.append([fm[k].get(g, 0.0) for k in fkeys])
                    y_rows.append(0.0)
            w = _fit_logreg_nonneg(np.asarray(X_rows, dtype=np.float64), np.asarray(y_rows, dtype=np.float64), l2=30.0)
            fold_weights.append(w)

            for r in te:
                if r["safety_block"] or not r["est_true"]:
                    continue
                fm = r["feats"]
                p_sc = max(sum(float(w[j]) * fm[k].get(g, 0.0) for j, k in enumerate(fkeys)) for g in r["genes"])
                n_sc = [sum(float(w[j]) * fm[k].get(g, 0.0) for j, k in enumerate(fkeys)) for g in r["est_negs"]]
                oof_post_records.append({
                    "case_id": r["case_id"],
                    "study": r["study"],
                    "gene_cluster": r["gene_cluster"],
                    "pos_score": p_sc,
                    "neg_scores": n_sc,
                })

        mean_w = {k: round(float(np.mean([fw[j] for fw in fold_weights])), 4) for j, k in enumerate(fkeys)}

        # 1. Exclusive-interval calibration (fetus-clustered bootstrap, min_pos_hits=15)
        excl_cal = calibrate_pp4_exclusive_intervals(
            oof_post_records, min_pos_hits=15, min_neg_hits=3, n_boot=2000, seed=2026, strict_cluster_lo95=True
        )
        # 2. Monotone local LR (PAV isotonic + fetus-clustered bootstrap)
        pav_cal = fit_monotone_local_lr(oof_post_records, n_boot=400, seed=2026)

        # 3. Legacy cumulative comparator on the same post-guardrail OOF scores
        pos_flat = [r["pos_score"] for r in oof_post_records]
        neg_flat = [v for r in oof_post_records for v in r["neg_scores"]]
        legacy_cal = calibrate_pp4_thresholds_legacy_cumulative(pos_flat, neg_flat, min_pos_hits=10, strict_clingen_lo95=True)

        # 4. Nested LOSO threshold reselection stability (fit thresholds on 5 studies, evaluate on 6th!)
        loso_stability = {}
        for held in studies:
            tr_rec = [r for r in oof_post_records if r["study"] != held]
            te_rec = [r for r in oof_post_records if r["study"] == held]
            if not te_rec:
                continue
            sub_cal = calibrate_pp4_exclusive_intervals(
                tr_rec, min_pos_hits=12, min_neg_hits=3, n_boot=800, seed=2026, strict_cluster_lo95=True
            )
            fold_eval = {}
            upper = None
            for tn in ("PP4_Strong", "PP4_Moderate", "PP4_Supporting"):
                e = sub_cal["tiers"].get(tn)
                if e is None:
                    fold_eval[tn] = {"awarded_in_train": False}
                else:
                    thr = e["threshold"]
                    st_te = cluster_bootstrap_interval_lr(te_rec, thr, upper, cluster_key="case_id", n_boot=500, seed=2026)
                    fold_eval[tn] = {
                        "awarded_in_train": True,
                        "train_threshold": thr,
                        "test_n_pos": st_te["n_pos"],
                        "test_pos_hits": st_te["pos_hits"],
                        "test_neg_hits": st_te["neg_hits"],
                        "test_interval_lr": st_te["interval_lr"],
                    }
                    upper = thr
            loso_stability[held] = fold_eval

        full_report["models"][mname] = {
            "features": fkeys,
            "mean_loso_weights": mean_w,
            "exclusive_interval_calibration": excl_cal,
            "monotone_local_lr_pav": pav_cal,
            "legacy_cumulative_comparator": legacy_cal,
            "nested_loso_threshold_stability": loso_stability,
        }
        runtime_cal["models"][mname] = {
            "features": fkeys,
            "weights": mean_w,
            **excl_cal,
            "monotone_local_lr_cutoffs": pav_cal["tier_cutoffs"],
        }

        print(f"\n=== {mname} (OOF post-guardrail n={len(oof_post_records)}) ===", flush=True)
        print("  weights:", mean_w)
        for tn in ("PP4_Strong", "PP4_Moderate", "PP4_Supporting"):
            e = excl_cal["tiers"].get(tn)
            if e:
                print(f"  EXCL {tn:15s}: thr={e['threshold']:.3f}..{e['upper_threshold']} | intLR={e['interval_lr']} | cl_lo95={e['interval_lo95_onesided']} | gene_lo95={e['gene_cluster_lo95_onesided']} | pos={e['pos_hits']}/{e['n_pos']} neg={e['neg_hits']}/{e['n_neg']}")
            else:
                print(f"  EXCL {tn:15s}: WITHHELD ({excl_cal['withheld_reasons'].get(tn)})")
            pe = pav_cal["tier_cutoffs"].get(tn)
            print(f"  PAV  {tn:15s}: {pe}")

    (ROOT / "data" / "dev" / "pp4_v2_calibration_v3.json").write_text(json.dumps(runtime_cal, indent=2), encoding="utf-8")
    (ROOT / "audit" / "pp4_recalibration_report.json").write_text(json.dumps(full_report, indent=2), encoding="utf-8")
    print(f"\nSaved data/dev/pp4_v2_calibration_v3.json & audit/pp4_recalibration_report.json in {time.time()-t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
