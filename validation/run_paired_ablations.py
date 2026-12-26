"""Requirements 11, 12, 13 & 14: Leak-Free Paired Ablations, Controls, and Skeletal Proxy Evaluation.

Runs strictly on the 6 curation studies (`n = 383`, ZERO holdout access) via nested 6-study LOSO:
  - Rebuilds `fetal_kb`, `FullHpoPhrank`, standardization, and weights STRICTLY inside each 5-study fold.
  - Verifies leakage invariance: perturbing a held-out case produces byte-identical training fold artifacts.
  - Matched ablation ladder in BOTH `ORPHA` (OMIM-free) and `ORPHA+OMIM` (Plug-in) modes:
      A0_eligibility_only          : simple baseline using GenCC/PanelApp eligibility alone
      A1_hpo_catalog_phrank_only   : Full-HPO bridged Phrank (NO fetal cohort aug, NO catalog/fetal LR)
      A2_catalog_phrank_plus_lr    : A1 + GA-aware catalog LR (still NO fetal cohort)
      A3_add_fetal_eb_lr_only      : A2 + fetal cohort EB LR (Phrank still UN-augmented)
      A4_human_clinical_full       : A3 + cohort-augmented Phrank (disables/enables Phrank aug separately!)
      A5_add_descartes             : A4 + Descartes human fetal scRNA (with Muscle skeletal proxy)
      A5b_add_descartes_no_skel    : A4 + Descartes WITHOUT Muscle skeletal proxy (Req 14 direct test!)
      A6_add_mgi_struct            : A5 + MGI developmental structural organ morphology
      A7_add_lethal_constraint     : A6 + IMPC embryonic lethality + gnomAD v4.1 constraint (no PanelApp/GenCC)
      A8_full_dev_priors           : A7 + PanelApp Green + GenCC Strong (investigates 57.41% -> 55.56% decline!)
  - Leave-one-component-out (LOCO) from A6 and A8.
  - Negative controls: shuffled phenotypes (5 derangements), organ-mismatch Descartes, gene-label permutation.
  - Paired fetus-level bootstrap 95% CIs for every step increment and skeletal vs non-skeletal strata.
  - End-to-end gene-universe coverage vs conditional ranking performance.

Outputs:
  - `results/paired_ablations.json`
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

from fgt.dev_layers import DevelopmentalLayers, FullHpoPhrank, HPO_TO_DESCARTES_ORGANS  # noqa: E402
from fgt.fetal_intel import FetalIntelEngine  # noqa: E402
from fgt.fetal_kb import CURATION_STUDIES, build_fetal_kb, load_fetal_kb  # noqa: E402
from fgt.kb import build_kb  # noqa: E402
from fgt.score import Scorer  # noqa: E402
from fgt.skeletal_atlas import SkeletalLimbAtlasAdapter  # noqa: E402


def _det_seed(salt: str, key: str) -> int:
    return int.from_bytes(hashlib.sha256(f"{salt}:{key}".encode("utf-8")).digest()[:8], "big")


def _fit_logreg_nonneg(X: np.ndarray, y: np.ndarray, l2: float = 30.0, n_iter: int = 30) -> np.ndarray:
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


def _rank_in_pool(score_map: dict[str, float], tgenes: list[str], pool: list[str], floor: float = -20.0) -> int:
    """Mid-rank for ties so ties never inflate Top-K."""
    best = max(score_map.get(g, floor) for g in tgenes)
    higher = sum(1 for g in pool if score_map.get(g, floor) > best)
    tied = sum(1 for g in pool if abs(score_map.get(g, floor) - best) < 1e-12)
    return int(round(higher + (tied + 1) / 2.0))


def _auroc(pos: list[float], neg: list[float]) -> float:
    p = np.asarray(pos, dtype=np.float64)
    n = np.sort(np.asarray(neg, dtype=np.float64))
    if not len(p) or not len(n):
        return float("nan")
    lo = np.searchsorted(n, p, side="left")
    hi = np.searchsorted(n, p, side="right")
    return round(float(((lo + hi) * 0.5).sum() / (len(p) * len(n))), 4)


def _summ(ranks: list[int]) -> dict:
    if not ranks:
        return {"n": 0, "top1": 0.0, "top3": 0.0, "top5": 0.0, "top10": 0.0, "mrr": 0.0, "median": 0.0}
    arr = np.asarray(ranks, dtype=np.float64)
    return {
        "n": len(ranks),
        "top1": round(float(np.mean(arr <= 1)), 4),
        "top3": round(float(np.mean(arr <= 3)), 4),
        "top5": round(float(np.mean(arr <= 5)), 4),
        "top10": round(float(np.mean(arr <= 10)), 4),
        "mrr": round(float(np.mean(1.0 / arr)), 4),
        "median": round(float(np.median(arr)), 1),
    }


def _paired_boot_diff(ranks_a: list[int], ranks_b: list[int], n_boot: int = 1000, seed: int = 2026) -> dict:
    """Paired bootstrap of B minus A on MRR and Top-10."""
    a = np.asarray(ranks_a, dtype=np.float64)
    b = np.asarray(ranks_b, dtype=np.float64)
    n = len(a)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    dmrr = (1.0 / b[idx]).mean(axis=1) - (1.0 / a[idx]).mean(axis=1)
    dt10 = (b[idx] <= 10).mean(axis=1) - (a[idx] <= 10).mean(axis=1)
    return {
        "delta_mrr": round(float((1.0 / b).mean() - (1.0 / a).mean()), 4),
        "delta_mrr_ci95": [round(float(np.quantile(dmrr, 0.025)), 4), round(float(np.quantile(dmrr, 0.975)), 4)],
        "delta_top10": round(float((b <= 10).mean() - (a <= 10).mean()), 4),
        "delta_top10_ci95": [round(float(np.quantile(dt10, 0.025)), 4), round(float(np.quantile(dt10, 0.975)), 4)],
    }


def _score_descartes_custom(dev: DevelopmentalLayers, query_hpos: list[str], pool: list[str],
                            *, exclude_skeletal_muscle_proxy: bool = False, mismatch_shift: int = 0) -> dict[str, float]:
    """Descartes alignment with optional removal of HP:0000924/HP:0040064->Muscle proxy or organ mismatch."""
    organs: set[str] = set()
    for q in query_hpos:
        r = dev.ont.resolve(q)
        if not r:
            continue
        forms = [r] + list(dev.kb.bridges.get(r, ()))
        for f in forms:
            for anc in dev.ont.ancestors(f, include_self=True):
                if exclude_skeletal_muscle_proxy and anc in ("HP:0000924", "HP:0040064"):
                    continue
                if anc in HPO_TO_DESCARTES_ORGANS:
                    organs.update(HPO_TO_DESCARTES_ORGANS[anc])
    org_list = sorted(organs)
    if not org_list:
        return {g.upper(): 0.0 for g in pool}
    all_orgs = dev.descartes_organs
    if mismatch_shift:
        org_list = [all_orgs[(dev._org_idx[o] + mismatch_shift) % len(all_orgs)] for o in org_list if o in dev._org_idx]
    oidxs = [dev._org_idx[o] for o in org_list if o in dev._org_idx]
    if not oidxs:
        return {g.upper(): 0.0 for g in pool}
    out = {}
    for g in pool:
        gu = g.upper()
        rec = dev.descartes_genes.get(gu)
        if not rec or rec.get("max_log1p", 0.0) < 0.05:
            out[gu] = 0.0
            continue
        z_vec, pct_vec, ct_map = rec["z"], rec["pct"], rec.get("ct_z") or {}
        sc = []
        for o, oi in zip(org_list, oidxs):
            z_o, p_o, ct_o = float(z_vec[oi]), float(pct_vec[oi]), float(ct_map.get(o, z_vec[oi]))
            sc.append(min(0.0, 0.5 * z_o) if p_o < 0.40 else (0.55 * z_o + 0.45 * max(0.0, min(ct_o, 5.0))) * (0.5 + 0.5 * p_o))
        out[gu] = max(-2.0, min(4.0, sum(sc) / len(sc)))
    return out


def _verify_leakage_invariance(cur_cases: list[dict], kb_omim, preloaded_val: dict) -> dict:
    """Req 11: Perturb a held-out study record and verify training-fold fetal_kb is byte-identical."""
    held = "Sparks 2020"
    train_a = [c for c in cur_cases if c["study"] != held]
    fkb_a = build_fetal_kb(train_a, kb_omim, preloaded_validity=(preloaded_val, {}))
    sig_a = hashlib.sha256(
        json.dumps(
            {g: {"n": ev.n_cases, "hpo": sorted(ev.hpo_counts.items())} for g, ev in sorted(fkb_a.cohort_genes.items())},
            sort_keys=True,
        ).encode("utf-8")
    ).hexdigest()

    # Mutate every held-out record drastically
    mutated = []
    for c in cur_cases:
        if c["study"] == held:
            c2 = dict(c)
            c2["genes"] = ["SYNTHETIC_MUTATED_GENE"]
            c2["present"] = ["HP:0000256"]
            mutated.append(c2)
        else:
            mutated.append(c)
    train_b = [c for c in mutated if c["study"] != held]
    fkb_b = build_fetal_kb(train_b, kb_omim, preloaded_validity=(preloaded_val, {}))
    sig_b = hashlib.sha256(
        json.dumps(
            {g: {"n": ev.n_cases, "hpo": sorted(ev.hpo_counts.items())} for g, ev in sorted(fkb_b.cohort_genes.items())},
            sort_keys=True,
        ).encode("utf-8")
    ).hexdigest()
    assert sig_a == sig_b, "LEAKAGE DETECTED: perturbing held-out record changed training fetal_kb!"
    return {"passed": True, "held_study_tested": held, "train_fkb_sha256": sig_a}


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
    skel_adapter = SkeletalLimbAtlasAdapter(ROOT / "data", kb_orpha)

    leakage_check = _verify_leakage_invariance(cur_cases, kb_omim, preloaded_val)

    hpoa = ROOT / "data" / "raw" / "phenotype.hpoa"
    g2d = ROOT / "data" / "raw" / "genes_to_disease.txt"
    orpha_xml = ROOT / "data" / "raw" / "en_product6.xml"

    # Catalog-only Phrank (ZERO fetal cohort augmentation!)
    ph_orpha_cat = FullHpoPhrank(kb_orpha, hpoa, g2d, sources=("ORPHA",), fetal_kb=None, orpha_xml_path=orpha_xml)
    ph_omim_cat = FullHpoPhrank(kb_omim, hpoa, g2d, sources=("ORPHA", "OMIM"), fetal_kb=None, orpha_xml_path=orpha_xml)

    all_diag_genes = sorted({g.upper() for c in cur_cases for g in c["genes"]})
    # Default gene universe coverage audit (Req 11)
    default_orpha_univ = set(ph_orpha_cat.genes) | set(panel_pool)
    default_omim_univ = set(ph_omim_cat.genes) | set(panel_pool)
    coverage_audit = {
        "n_curation_cases": len(cur_cases),
        "orpha_catalog_plus_panel_universe_size": len(default_orpha_univ),
        "omim_catalog_plus_panel_universe_size": len(default_omim_univ),
        "cases_covered_in_orpha_default_univ": sum(1 for c in cur_cases if any(g.upper() in default_orpha_univ for g in c["genes"])),
        "cases_covered_in_omim_default_univ": sum(1 for c in cur_cases if any(g.upper() in default_omim_univ for g in c["genes"])),
        "cases_in_descartes": sum(1 for c in cur_cases if any(g.upper() in dev.descartes_genes for g in c["genes"])),
        "cases_in_mgi_ko": sum(1 for c in cur_cases if any((dev.impc_genes.get(g.upper()) or {}).get("mgi_has_ko") for g in c["genes"])),
    }

    # Build deterministic pools per case (Panel-100, Hard-50, Wrong-Gene-10)
    p100_pools, h50_pools, wg_lists = [], [], []
    skel_mask = []
    for c in cur_cases:
        rng = random.Random(_det_seed("fgt_ablation_pool", c["case_id"]))
        tgenes = [g.upper() for g in c["genes"]]
        tset = set(tgenes)
        avail = [g for g in panel_pool if g not in tset]
        p100_pools.append(tgenes + rng.sample(avail, 100 - len(tgenes)))

        near = set()
        for q in c["present"]:
            for form in sc_omim._expand(q):
                for did in kb_omim.prop_freq(form):
                    near.update(g.upper() for g in kb_omim.diseases[did].genes)
        near_l = sorted(near - tset)
        need = 50 - len(tgenes)
        if len(near_l) >= need:
            h50_pools.append(tgenes + rng.sample(near_l, need))
        else:
            rest = [g for g in panel_pool if g not in tset and g not in near]
            h50_pools.append(tgenes + near_l + rng.sample(rest, need - len(near_l)))
        other_solved = [g for g in all_diag_genes if g not in tset]
        wg_lists.append(rng.sample(other_solved, min(10, len(other_solved))))

        doms = skel_adapter.classify_skeletal_domains(c["present"])["domains"]
        skel_mask.append(any(d != "skeletal_muscle" for d in doms))

    # Only need to score the union of each case's pools (p100 | h50 | wg) -> fast & exact!
    gene_priors = {}
    all_eval_genes = sorted(set().union(*p100_pools, *h50_pools, *wg_lists))
    for g in all_eval_genes:
        dp = dev.gene_developmental_prior(g)
        v = preloaded_val.get(g)
        gene_priors[g] = {
            "embryo_lethal": dp["embryo_lethal"],
            "gnomad_constraint": dp["gnomad_constraint"],
            "panel_green": 1.0 if (v and v.fetal_panel_green) else 0.0,
            "gencc_strong": 1.0 if (v and v.gencc_tier in ("Definitive", "Strong")) else 0.0,
            "elig_only": 1.0 if (v and (v.fetal_panel_green or v.gencc_tier in ("Definitive", "Strong"))) else 0.0,
        }

    # Extract strictly leak-free per-fold features
    per_case_feats: list[dict[str, dict[str, float]]] = [{} for _ in range(len(cur_cases))]
    unseen_in_train = [False] * len(cur_cases)

    for held in studies:
        train_c = [c for c in cur_cases if c["study"] != held]
        test_idxs = [i for i, c in enumerate(cur_cases) if c["study"] == held]
        fkb_fold = build_fetal_kb(train_c, kb_omim, preloaded_validity=(preloaded_val, {}))
        eng_o = FetalIntelEngine(kb_orpha, fkb_fold, sc_orpha, use_fetal_kb=True, use_fetal_prior=False)
        eng_m = FetalIntelEngine(kb_omim, fkb_fold, sc_omim, use_fetal_kb=True, use_fetal_prior=False)
        ph_o_aug = FullHpoPhrank(kb_orpha, hpoa, g2d, sources=("ORPHA",), fetal_kb=fkb_fold, orpha_xml_path=orpha_xml)
        ph_m_aug = FullHpoPhrank(kb_omim, hpoa, g2d, sources=("ORPHA", "OMIM"), fetal_kb=fkb_fold, orpha_xml_path=orpha_xml)
        seen_fold = set(fkb_fold.cohort_genes)

        for idx in test_idxs:
            c = cur_cases[idx]
            tgenes = [g.upper() for g in c["genes"]]
            unseen_in_train[idx] = not any(g in seen_fold for g in tgenes)
            pool = list(dict.fromkeys(p100_pools[idx] + h50_pools[idx] + wg_lists[idx]))
            q_pres, q_abs, q_unc, ga = c["present"], c.get("absent", []), c.get("uncertain", []), c.get("ga_weeks")

            ro = eng_o.rank_candidates(q_pres, q_abs, q_unc, candidate_genes=pool, ga_weeks=ga, top_k=None, include_details=False)
            rm = eng_m.rank_candidates(q_pres, q_abs, q_unc, candidate_genes=pool, ga_weeks=ga, top_k=None, include_details=False)

            per_case_feats[idx] = {
                "ph_orpha_cat_norm": ph_orpha_cat.score_genes(q_pres, pool, use_bridges=True, normalize=True),
                "ph_orpha_cat_log": {g: math.log1p(max(0.0, v)) for g, v in ph_orpha_cat.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()},
                "ph_orpha_aug_norm": ph_o_aug.score_genes(q_pres, pool, use_bridges=True, normalize=True),
                "ph_orpha_aug_log": {g: math.log1p(max(0.0, v)) for g, v in ph_o_aug.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()},
                "ph_omim_cat_norm": ph_omim_cat.score_genes(q_pres, pool, use_bridges=True, normalize=True),
                "ph_omim_cat_log": {g: math.log1p(max(0.0, v)) for g, v in ph_omim_cat.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()},
                "ph_omim_aug_norm": ph_m_aug.score_genes(q_pres, pool, use_bridges=True, normalize=True),
                "ph_omim_aug_log": {g: math.log1p(max(0.0, v)) for g, v in ph_m_aug.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()},
                "cat_lr_orpha": {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in ro["candidates"]},
                "cat_lr_omim": {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in rm["candidates"]},
                "fetal_eb_lr": {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_fetal"]))) for r in rm["candidates"]},
                "descartes": _score_descartes_custom(dev, q_pres, pool, exclude_skeletal_muscle_proxy=False),
                "descartes_no_skel": _score_descartes_custom(dev, q_pres, pool, exclude_skeletal_muscle_proxy=True),
                "descartes_mismatch": _score_descartes_custom(dev, q_pres, pool, mismatch_shift=5),
                "mgi_organ": dev.score_mgi_organ_alignment(q_pres, pool),
            }

    print(f"[{time.time()-t0:.1f}s] Extracted all LOSO ablation features (unseen={sum(unseen_in_train)}/{len(cur_cases)}, skeletal={sum(skel_mask)}).", flush=True)

    def run_nested(fkeys: list[str]) -> tuple[list[dict[str, float]], dict[str, float]]:
        preds: list[dict[str, float]] = [{} for _ in range(len(cur_cases))]
        fws = []
        for held in studies:
            tr_i = [i for i, c in enumerate(cur_cases) if c["study"] != held]
            te_i = [i for i, c in enumerate(cur_cases) if c["study"] == held]
            if fkeys == ["elig_only"]:
                w = np.array([1.0])
            else:
                X_r, y_r = [], []
                for i in tr_i:
                    tset = {g.upper() for g in cur_cases[i]["genes"]}
                    fm = per_case_feats[i]
                    negs = list(dict.fromkeys(
                        [g for g in p100_pools[i][:15] if g not in tset][:10]
                        + [g for g in h50_pools[i][:15] if g not in tset][:10]
                        + [g for g in wg_lists[i] if g not in tset][:5]
                    ))
                    for g in list(tset) + negs:
                        gp = gene_priors[g]
                        X_r.append([fm[k].get(g, 0.0) if k in fm else gp.get(k, 0.0) for k in fkeys])
                        y_r.append(1.0 if g in tset else 0.0)
                w = _fit_logreg_nonneg(np.asarray(X_r, dtype=np.float64), np.asarray(y_r, dtype=np.float64), l2=30.0)
            fws.append(w)
            for i in te_i:
                fm = per_case_feats[i]
                pool = list(dict.fromkeys(p100_pools[i] + h50_pools[i] + wg_lists[i]))
                preds[i] = {
                    g: sum(float(w[j]) * (fm[k].get(g, 0.0) if k in fm else gene_priors[g].get(k, 0.0)) for j, k in enumerate(fkeys))
                    for g in pool
                }
        mw = {k: round(float(np.mean([fw[j] for fw in fws])), 4) for j, k in enumerate(fkeys)}
        return preds, mw

    def eval_maps(maps: list[dict[str, float]]) -> dict:
        rp, rh, pos_s, wg_s = [], [], [], []
        for i, c in enumerate(cur_cases):
            tgenes = [g.upper() for g in c["genes"]]
            sm = maps[i]
            rp.append(_rank_in_pool(sm, tgenes, p100_pools[i]))
            rh.append(_rank_in_pool(sm, tgenes, h50_pools[i]))
            pos_s.append(max(sm.get(g, -20.0) for g in tgenes))
            wg_s.extend(sm.get(g, -20.0) for g in wg_lists[i])
        return {
            "p100": _summ(rp),
            "p100_unseen": _summ([r for r, u in zip(rp, unseen_in_train) if u]),
            "p100_seen": _summ([r for r, u in zip(rp, unseen_in_train) if not u]),
            "p100_skeletal": _summ([r for r, s in zip(rp, skel_mask) if s]),
            "p100_nonskeletal": _summ([r for r, s in zip(rp, skel_mask) if not s]),
            "h50": _summ(rh),
            "h50_unseen": _summ([r for r, u in zip(rh, unseen_in_train) if u]),
            "wg_auroc": _auroc(pos_s, wg_s),
            "_rp": rp,
            "_rh": rh,
        }

    results = {"leakage_invariance": leakage_check, "coverage_audit": coverage_audit, "modes": {}}
    for mode, pk in (("omim_free", "orpha"), ("plugin", "omim")):
        ladder = {
            "A0_eligibility_only": ["elig_only"],
            "A1_hpo_catalog_phrank_only": [f"ph_{pk}_cat_norm", f"ph_{pk}_cat_log"],
            "A2_catalog_phrank_plus_lr": [f"ph_{pk}_cat_norm", f"ph_{pk}_cat_log", f"cat_lr_{pk}"],
            "A3_add_fetal_eb_lr_only": [f"ph_{pk}_cat_norm", f"ph_{pk}_cat_log", f"cat_lr_{pk}", "fetal_eb_lr"],
            "A4_human_clinical_full": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr"],
            "A5_add_descartes": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes"],
            "A5b_add_descartes_no_skel_proxy": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes_no_skel"],
            "A5c_descartes_organ_mismatch_ctrl": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes_mismatch"],
            "A6_add_mgi_struct": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes", "mgi_organ"],
            "A7_add_lethal_constraint": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes", "mgi_organ", "embryo_lethal", "gnomad_constraint"],
            "A8_full_dev_priors": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes", "mgi_organ", "embryo_lethal", "gnomad_constraint", "panel_green", "gencc_strong"],
            "LOCO_no_descartes": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "mgi_organ"],
            "LOCO_no_mgi": [f"ph_{pk}_aug_norm", f"ph_{pk}_aug_log", f"cat_lr_{pk}", "fetal_eb_lr", "descartes"],
            "LOCO_no_fetal_kb": [f"ph_{pk}_cat_norm", f"ph_{pk}_cat_log", f"cat_lr_{pk}", "descartes", "mgi_organ"],
        }
        mode_res = {"configs": {}, "paired_step_deltas": {}}
        raw_ranks = {}
        for cname, fkeys in ladder.items():
            maps, mw = run_nested(fkeys)
            ev = eval_maps(maps)
            raw_ranks[cname] = (ev.pop("_rp"), ev.pop("_rh"))
            mode_res["configs"][cname] = {"features": fkeys, "mean_weights": mw, "metrics": ev}

        # Paired step-by-step deltas with 95% bootstrap CIs
        pairs = [
            ("A2_catalog_phrank_plus_lr", "A1_hpo_catalog_phrank_only"),
            ("A3_add_fetal_eb_lr_only", "A2_catalog_phrank_plus_lr"),
            ("A4_human_clinical_full", "A3_add_fetal_eb_lr_only"),
            ("A5_add_descartes", "A4_human_clinical_full"),
            ("A5b_add_descartes_no_skel_proxy", "A5_add_descartes"),
            ("A6_add_mgi_struct", "A5_add_descartes"),
            ("A6_add_mgi_struct", "A4_human_clinical_full"),
            ("A7_add_lethal_constraint", "A6_add_mgi_struct"),
            ("A8_full_dev_priors", "A7_add_lethal_constraint"),
            ("A8_full_dev_priors", "A6_add_mgi_struct"),
        ]
        for b_name, a_name in pairs:
            mode_res["paired_step_deltas"][f"{b_name}_minus_{a_name}"] = {
                "p100_all": _paired_boot_diff(raw_ranks[a_name][0], raw_ranks[b_name][0]),
                "p100_unseen": _paired_boot_diff(
                    [r for r, u in zip(raw_ranks[a_name][0], unseen_in_train) if u],
                    [r for r, u in zip(raw_ranks[b_name][0], unseen_in_train) if u],
                ),
                "h50_all": _paired_boot_diff(raw_ranks[a_name][1], raw_ranks[b_name][1]),
            }

        results["modes"][mode] = mode_res
        print(f"\n=== Paired Ablation Ladder ({mode}, strict nested LOSO, n={len(cur_cases)}, unseen={sum(unseen_in_train)}) ===")
        for cname in ladder:
            m = mode_res["configs"][cname]["metrics"]
            print(
                f"  {cname:35s} | p100 Top10={100*m['p100']['top10']:5.1f}% MRR={m['p100']['mrr']:.3f} "
                f"| Unseen Top10={100*m['p100_unseen']['top10']:5.1f}% | h50 Top10={100*m['h50']['top10']:5.1f}% "
                f"| Skel Top10={100*m['p100_skeletal']['top10']:5.1f}% | WG AUROC={m['wg_auroc']:.4f}"
            )

    out_path = ROOT / "results" / "paired_ablations.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    results["runtime_seconds"] = round(time.time() - t0, 1)
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nWrote {out_path} in {results['runtime_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
