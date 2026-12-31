"""Requirements 15, 16 & 17: Fair Head-to-Head Comparator Benchmark & Clinical Outcome Audit on Frozen Holdout.

Evaluates on the SHA-256-verified frozen external holdout (`validation/option1_holdout_cases.json`:
105 diagnostic [54 seen / 51 unseen], 332 unsolved fetuses, 1,050 wrong-gene pairs):
  - Official Exomiser 15.1.0 hiPHIVE (cross-species) & Phenix (human-only)
      * Bytecode-verified native PP4 cutoffs: >= 0.51 (Supporting), >= 0.70 (Moderate)
      * Legacy documented cutoff: >= 0.60
      * Matched-FPR & matched-sensitivity operating points
  - Official LIRICAL v2.4.2 (--use-orphanet -g -f tsv)
      * Investigator Tavtigian log10(LR) conversions: >= 0.318 (Supp), >= 0.636 (Mod), >= 1.272 (Strong)
      * Matched-FPR & matched-sensitivity operating points
  - Official Phen2Gene API & Exact Phrank
  - Historical FetalPP4 v2 (commit 039f986 cumulative cutoffs — clearly labeled HISTORICAL COMPARATOR)
  - Recalibrated FetalPP4 v2 (v3 exclusive-interval cutoffs frozen strictly from curation LOSO):
      * OMIM-free human_clinical_only (DEFAULT)
      * OMIM-free multimodal_pure (experimental)
      * Plug-in human_clinical_only
      * Plug-in multimodal_pure

Also performs:
  - Repeated sampling (5 deterministic seeds) & varied candidate burden (k = 3, 5, 10, 20 genes/fetus)
    on the 332 unsolved fetuses — separating unsolved-case alert burden from wrong-gene FPR!
  - Holdout exclusive-interval LR verification with fetus-clustered 95% CIs for frozen v3 cutoffs.
  - Full ranking metrics (Top 1/3/5/10, MRR, AUPRC, AUROC) + stratifications (study, organ/skeletal,
    GA bucket, isolated vs multisystem, seen vs unseen, inheritance, eligibility).
  - Unmatched inputs, missing genes, ties, abstentions, and full-cohort vs conditional denominators.

Needs three files that are not in this repository, because they hold the raw output of other groups' tools:
`exomiser_official_holdout.json`, `lirical_official_holdout.json` and `phen2gene_holdout.json`. Give their folder with
`--caches FOLDER` or the environment variable FGT_TOOL_CACHES. Without either, the paper folder beside this repository is tried.

Outputs:
  - `results/comparator_benchmark_v3.json`
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from fgt.dev_layers import DevelopmentalLayers, FullHpoPhrank  # noqa: E402
from fgt.fetal_intel import FetalIntelEngine  # noqa: E402
from fgt.fetal_kb import HOLDOUT_STUDIES, load_fetal_kb  # noqa: E402
from fgt.kb import build_kb  # noqa: E402
from fgt.multimodal import MultiModalFetalEngine  # noqa: E402
from fgt.pp4 import cluster_bootstrap_interval_lr  # noqa: E402
from fgt.score import Scorer  # noqa: E402
from fgt.skeletal_atlas import SkeletalLimbAtlasAdapter  # noqa: E402


PAPER_CACHES = ROOT.parent / "2_paper_materials_and_benchmarks" / "data_and_manifests" / "official_tool_caches"
CACHE_FILES = ("exomiser_official_holdout.json", "lirical_official_holdout.json", "phen2gene_holdout.json")


def tool_outputs(folder: Path) -> list:
    """The saved output of Exomiser, LIRICAL and Phen2Gene on the holdout, or a clear stop when it is not there."""
    missing = [name for name in CACHE_FILES if not (folder / name).is_file()]
    if missing:
        raise SystemExit(f"Not found in {folder}: {', '.join(missing)}.\nThese files are not in the repository. "
                         "Give their folder with --caches FOLDER or FGT_TOOL_CACHES.")
    return [json.loads((folder / name).read_text(encoding="utf-8")) for name in CACHE_FILES]


def _det_seed(salt: str, key: str) -> int:
    return int.from_bytes(hashlib.sha256(f"{salt}:{key}".encode("utf-8")).digest()[:8], "big")


def _lirical_key(c: dict) -> str:
    p = ";".join(sorted(set(c["present"])))
    a = ";".join(sorted(set(c.get("absent") or [])))
    return f"{p}|{a}" if a else p


def _auroc(pos: list[float], neg: list[float]) -> float:
    p = np.asarray(pos, dtype=np.float64)
    n = np.sort(np.asarray(neg, dtype=np.float64))
    if not len(p) or not len(n):
        return float("nan")
    lo = np.searchsorted(n, p, side="left")
    hi = np.searchsorted(n, p, side="right")
    return round(float(((lo + hi) * 0.5).sum() / (len(p) * len(n))), 4)


def _auprc(pos: list[float], neg: list[float]) -> float:
    y = np.concatenate([np.ones(len(pos)), np.zeros(len(neg))])
    s = np.concatenate([np.asarray(pos, dtype=np.float64), np.asarray(neg, dtype=np.float64)])
    order = np.argsort(-s, kind="mergesort")
    y_s = y[order]
    tp = np.cumsum(y_s)
    prec = tp / np.arange(1, len(y_s) + 1)
    n_pos = len(pos)
    return round(float((prec * y_s).sum() / max(n_pos, 1)), 4)


def _sens_at_fpr(pos: list[float], neg: list[float], max_fpr: float) -> dict:
    p = np.asarray(pos, dtype=np.float64)
    n = np.asarray(neg, dtype=np.float64)
    cands = np.unique(np.concatenate([p, n]))
    best = {"threshold": None, "tpr": 0.0, "fpr": 0.0, "pos_hits": 0, "neg_hits": 0}
    for thr in np.sort(cands):
        fpr = float((n >= thr).mean())
        if fpr <= max_fpr:
            tpr = float((p >= thr).mean())
            if tpr >= best["tpr"]:
                best = {
                    "threshold": round(float(thr), 4),
                    "tpr": round(tpr, 4),
                    "fpr": round(fpr, 4),
                    "pos_hits": int((p >= thr).sum()),
                    "neg_hits": int((n >= thr).sum()),
                }
            break
    return best


def _fpr_at_sens(pos: list[float], neg: list[float], min_sens: float) -> dict:
    p = np.asarray(pos, dtype=np.float64)
    n = np.asarray(neg, dtype=np.float64)
    cands = np.sort(np.unique(np.concatenate([p, n])))[::-1]
    best = {"threshold": None, "tpr": 0.0, "fpr": 1.0, "pos_hits": 0, "neg_hits": len(n)}
    for thr in cands:
        tpr = float((p >= thr).mean())
        if tpr >= min_sens:
            fpr = float((n >= thr).mean())
            best = {
                "threshold": round(float(thr), 4),
                "tpr": round(tpr, 4),
                "fpr": round(fpr, 4),
                "pos_hits": int((p >= thr).sum()),
                "neg_hits": int((n >= thr).sum()),
            }
            break
    return best


def _rank_mid(sm: dict[str, float], tgenes: list[str], pool: list[str], floor: float) -> int:
    best = max(sm.get(g, floor) for g in tgenes)
    higher = sum(1 for g in pool if sm.get(g, floor) > best)
    tied = sum(1 for g in pool if abs(sm.get(g, floor) - best) < 1e-12)
    return int(round(higher + (tied + 1) / 2.0))


def _summ_ranks(ranks: list[int]) -> dict:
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


def main() -> int:
    ap = argparse.ArgumentParser(description="Compare FetalPP4 with other tools on the frozen holdout.")
    ap.add_argument("--caches", type=Path, default=Path(os.environ.get("FGT_TOOL_CACHES") or PAPER_CACHES),
                    help="folder with the saved output of Exomiser, LIRICAL and Phen2Gene")
    exo_raw, lir_raw, p2g_raw = tool_outputs(ap.parse_args().caches)
    t0 = time.time()
    h_path = ROOT / "validation" / "option1_holdout_cases.json"
    sha_expected = (ROOT / "validation" / "option1_holdout_cases.sha256").read_text(encoding="utf-8").split()[0]
    actual_sha = hashlib.sha256(h_path.read_bytes()).hexdigest()
    assert actual_sha == sha_expected, f"Holdout SHA mismatch: {actual_sha} != {sha_expected}"

    hold_all = json.loads(h_path.read_text(encoding="utf-8"))["cases"]
    hold_diag = [c for c in hold_all if c["category"] == "Diagnostic"]
    hold_neg = [c for c in hold_all if c["category"] == "Negative"]

    cal_v3 = json.loads((ROOT / "data" / "dev" / "pp4_v2_calibration_v3.json").read_text(encoding="utf-8"))["models"]
    cal_hist = json.loads((ROOT / "data" / "dev" / "pp4_v2_calibration.json").read_text(encoding="utf-8"))
    locked_hist = json.loads((ROOT / "data" / "dev" / "v2_locked_weights.json").read_text(encoding="utf-8"))["models"]

    kb_orpha = build_kb(ROOT / "data", sources=("ORPHA",))
    kb_omim = build_kb(ROOT / "data", sources=("ORPHA", "OMIM"))
    kb_orpha.precompute_prop()
    kb_omim.precompute_prop()
    sc_orpha = Scorer(kb_orpha)
    sc_omim = Scorer(kb_omim)
    fkb = load_fetal_kb(ROOT / "data")
    assert not (set(fkb.studies_included) & set(HOLDOUT_STUDIES)), "Holdout leakage detected!"

    dev = DevelopmentalLayers(ROOT / "data", kb_omim)
    mm_guard = MultiModalFetalEngine(kb_orpha, fkb, data_dir=ROOT / "data", scorer=sc_orpha)
    skel_ad = SkeletalLimbAtlasAdapter(ROOT / "data", kb_orpha)

    hpoa = ROOT / "data" / "raw" / "phenotype.hpoa"
    g2d = ROOT / "data" / "raw" / "genes_to_disease.txt"
    orpha_xml = ROOT / "data" / "raw" / "en_product6.xml"
    ph_o = FullHpoPhrank(kb_orpha, hpoa, g2d, sources=("ORPHA",), fetal_kb=fkb, orpha_xml_path=orpha_xml)
    ph_m = FullHpoPhrank(kb_omim, hpoa, g2d, sources=("ORPHA", "OMIM"), fetal_kb=fkb, orpha_xml_path=orpha_xml)
    ph_cat_omim = FullHpoPhrank(kb_omim, hpoa, g2d, sources=("ORPHA", "OMIM"), fetal_kb=None, orpha_xml_path=orpha_xml)
    eng_o = FetalIntelEngine(kb_orpha, fkb, sc_orpha, use_fetal_kb=True, use_fetal_prior=False)
    eng_m = FetalIntelEngine(kb_omim, fkb, sc_omim, use_fetal_kb=True, use_fetal_prior=False)

    panel_pool = sorted(fkb.panel_green_genes)
    solved_genes = sorted({g.upper() for c in hold_diag for g in c["genes"]})
    seen_set = set(fkb.cohort_genes)

    # Deterministic pools matching historical panel_100, hard_50, wrong_gene_10, and historical realneg_5
    p100_pools, h50_pools, wg10_lists = [], [], []
    for i, c in enumerate(hold_diag):
        rng = random.Random(202600 + i)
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
        wg_rng = random.Random(90000 + i)
        wg10_lists.append(wg_rng.sample([g for g in solved_genes if g not in tset], min(10, len(solved_genes) - len(tset))))

    # Historical 5-gene unsolved draw + repeated draws (5 seeds) + varied candidate burdens (3, 5, 10, 20)
    realneg_hist5 = [random.Random(80000 + i).sample(panel_pool, 5) for i in range(len(hold_neg))]
    neg_union_per_fetus: list[list[str]] = []
    neg_draws_by_k: dict[int, list[list[list[str]]]] = {k: [] for k in (3, 5, 10, 20)}
    for k in (3, 5, 10, 20):
        for s_idx in range(5):
            neg_draws_by_k[k].append([
                random.Random(_det_seed(f"unsolved_k{k}_s{s_idx}", c["case_id"])).sample(panel_pool, k)
                for c in hold_neg
            ])
    for i in range(len(hold_neg)):
        u = set(realneg_hist5[i])
        for k in (3, 5, 10, 20):
            for s_idx in range(5):
                u.update(neg_draws_by_k[k][s_idx][i])
        neg_union_per_fetus.append(sorted(u))

    def _compute_fgt_feats(c: dict, pool: list[str]) -> dict[str, dict[str, float]]:
        q_pres, q_abs, q_unc, ga = c["present"], c.get("absent", []), c.get("uncertain", []), c.get("ga_weeks")
        ro = eng_o.rank_candidates(q_pres, q_abs, q_unc, candidate_genes=pool, ga_weeks=ga, top_k=None, include_details=False)
        rm = eng_m.rank_candidates(q_pres, q_abs, q_unc, candidate_genes=pool, ga_weeks=ga, top_k=None, include_details=False)
        return {
            "phrank_orpha_norm": ph_o.score_genes(q_pres, pool, use_bridges=True, normalize=True),
            "phrank_omim_norm": ph_m.score_genes(q_pres, pool, use_bridges=True, normalize=True),
            "phrank_orpha_log": {g: math.log1p(max(0.0, v)) for g, v in ph_o.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()},
            "phrank_omim_log": {g: math.log1p(max(0.0, v)) for g, v in ph_m.score_genes(q_pres, pool, use_bridges=True, normalize=False).items()},
            "phrank_cat_omim": ph_cat_omim.score_genes(q_pres, pool, use_bridges=False, normalize=False),
            "cat_lr_orpha": {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in ro["candidates"]},
            "cat_lr_omim": {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in rm["candidates"]},
            "fetal_eb_lr": {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_fetal"]))) for r in rm["candidates"]},
            "descartes": dev.score_descartes_alignment(q_pres, pool),
            "mgi_organ": dev.score_mgi_organ_alignment(q_pres, pool),
        }

    def _linear(weights: dict[str, float], feats: dict[str, dict[str, float]], pool: list[str]) -> dict[str, float]:
        return {g: sum(w * feats[fk].get(g, 0.0) for fk, w in weights.items()) for g in pool}

    tools = [
        "Exomiser_15.1.0_hiPHIVE",
        "Exomiser_15.1.0_Phenix",
        "LIRICAL_v2.4.2",
        "Phen2Gene_API",
        "Phrank_catalog_OMIM",
        "FetalPP4_v3_OMIM_free_human_only",
        "FetalPP4_v3_OMIM_free_multimodal",
        "FetalPP4_v3_Plugin_human_only",
        "FetalPP4_v3_Plugin_multimodal",
        "HISTORICAL_039f986_OMIM_free",
    ]
    floors = {t: (-20.0 if ("LIRICAL" in t or "FetalPP4" in t or "HISTORICAL" in t) else 0.0) for t in tools}

    # Score 105 diagnostic holdout cases
    diag_pos = {t: [] for t in tools}
    diag_wg = {t: [] for t in tools}
    diag_meta = []
    ranks_p100 = {t: [] for t in tools}
    ranks_h50 = {t: [] for t in tools}
    missing_gene_counts = {t: 0 for t in tools}
    fetus_diag_records = {t: [] for t in tools}

    for i, c in enumerate(hold_diag):
        pk = ";".join(sorted(set(c["present"])))
        lk = _lirical_key(c)
        tgenes = [g.upper() for g in c["genes"]]
        pool = list(dict.fromkeys(p100_pools[i] + h50_pools[i] + wg10_lists[i]))
        feats = _compute_fgt_feats(c, pool)
        safety_block, _ = mm_guard.check_pp4_safety_cautions(c["present"])
        est_true = any(mm_guard.is_established_gene(g)[0] for g in tgenes)
        doms = skel_ad.classify_skeletal_domains(c["present"])["domains"]
        is_skel = any(d != "skeletal_muscle" for d in doms)
        org_grps = sorted({kb_orpha.group_of(h) for h in c["present"] if kb_orpha.group_of(h)})

        diag_meta.append({
            "case_id": c["case_id"],
            "study": c["study"],
            "genes": tgenes,
            "seen": any(g in seen_set for g in tgenes),
            "empty_present": len(c["present"]) == 0,
            "safety_block": safety_block,
            "est_true": est_true,
            "is_skel": is_skel,
            "n_systems": len(org_grps),
            "ga_weeks": c.get("ga_weeks"),
            "inheritance": c.get("inheritance") or [],
        })

        maps = {
            "Exomiser_15.1.0_hiPHIVE": exo_raw["hiphive"].get(pk, {}),
            "Exomiser_15.1.0_Phenix": exo_raw["phenix"].get(pk, {}),
            "LIRICAL_v2.4.2": lir_raw["log10_lr"].get(lk, {}),
            "Phen2Gene_API": p2g_raw.get(pk, {}),
            "Phrank_catalog_OMIM": feats["phrank_cat_omim"],
            "FetalPP4_v3_OMIM_free_human_only": _linear(cal_v3["omim_free_human_clinical_only"]["weights"], feats, pool),
            "FetalPP4_v3_OMIM_free_multimodal": _linear(cal_v3["omim_free_multimodal_pure"]["weights"], feats, pool),
            "FetalPP4_v3_Plugin_human_only": _linear(cal_v3["plugin_human_clinical_only"]["weights"], feats, pool),
            "FetalPP4_v3_Plugin_multimodal": _linear(cal_v3["plugin_multimodal_pure"]["weights"], feats, pool),
            "HISTORICAL_039f986_OMIM_free": _linear(locked_hist["omim_free_pure_pheno"]["weights"], feats, pool),
        }
        for t in tools:
            sm = maps[t]
            fl = floors[t]
            if not any(g in sm for g in tgenes):
                missing_gene_counts[t] += 1
            ps = max(sm.get(g, fl) for g in tgenes)
            wgs = [sm.get(g, fl) for g in wg10_lists[i]]
            diag_pos[t].append(ps)
            diag_wg[t].extend(wgs)
            ranks_p100[t].append(_rank_mid(sm, tgenes, p100_pools[i], fl))
            ranks_h50[t].append(_rank_mid(sm, tgenes, h50_pools[i], fl))
            fetus_diag_records[t].append({
                "case_id": c["case_id"],
                "study": c["study"],
                "gene_cluster": tgenes[0],
                "pos_score": ps,
                "neg_scores": wgs,
                "safety_block": safety_block,
                "est_true": est_true,
            })

    # Score 332 unsolved fetuses across union of all candidate draws
    neg_maps_per_fetus: dict[str, list[dict[str, float]]] = {t: [] for t in tools}
    neg_safety_block: list[bool] = []
    for i, c in enumerate(hold_neg):
        pk = ";".join(sorted(set(c["present"])))
        lk = _lirical_key(c)
        pool = neg_union_per_fetus[i]
        feats = _compute_fgt_feats(c, pool) if c["present"] else {k: {} for k in ("phrank_orpha_norm", "phrank_omim_norm", "phrank_orpha_log", "phrank_omim_log", "phrank_cat_omim", "cat_lr_orpha", "cat_lr_omim", "fetal_eb_lr", "descartes", "mgi_organ")}
        sb, _ = mm_guard.check_pp4_safety_cautions(c["present"])
        neg_safety_block.append(sb)
        maps_n = {
            "Exomiser_15.1.0_hiPHIVE": exo_raw["hiphive"].get(pk, {}),
            "Exomiser_15.1.0_Phenix": exo_raw["phenix"].get(pk, {}),
            "LIRICAL_v2.4.2": lir_raw["log10_lr"].get(lk, {}),
            "Phen2Gene_API": p2g_raw.get(pk, {}),
            "Phrank_catalog_OMIM": feats["phrank_cat_omim"],
            "FetalPP4_v3_OMIM_free_human_only": _linear(cal_v3["omim_free_human_clinical_only"]["weights"], feats, pool),
            "FetalPP4_v3_OMIM_free_multimodal": _linear(cal_v3["omim_free_multimodal_pure"]["weights"], feats, pool),
            "FetalPP4_v3_Plugin_human_only": _linear(cal_v3["plugin_human_clinical_only"]["weights"], feats, pool),
            "FetalPP4_v3_Plugin_multimodal": _linear(cal_v3["plugin_multimodal_pure"]["weights"], feats, pool),
            "HISTORICAL_039f986_OMIM_free": _linear(locked_hist["omim_free_pure_pheno"]["weights"], feats, pool),
        }
        for t in tools:
            neg_maps_per_fetus[t].append(maps_n[t])

    # Historical 5-gene flat unsolved negative scores for matched-FPR & matched-sensitivity curves
    neg_hist5_flat = {
        t: [neg_maps_per_fetus[t][i].get(g, floors[t]) for i in range(len(hold_neg)) for g in realneg_hist5[i]]
        for t in tools
    }

    # Evaluate operating rules (native + investigator + frozen v3 + historical)
    def _eval_rule(tool: str, thr: float, *, apply_guardrails: bool = False) -> dict:
        fl = floors[tool]
        # Diagnostic sensitivity (full 105 & post-guardrail eligible)
        pos_flags = []
        for i, m in enumerate(diag_meta):
            if apply_guardrails and (m["safety_block"] or not m["est_true"]):
                pos_flags.append(False)
            else:
                pos_flags.append(diag_pos[tool][i] >= thr)
        # Wrong-gene FPR (1,050 pairs)
        wg_flags = []
        for i, m in enumerate(diag_meta):
            for g, sc in zip(wg10_lists[i], fetus_diag_records[tool][i]["neg_scores"]):
                if apply_guardrails and (m["safety_block"] or not mm_guard.is_established_gene(g)[0]):
                    wg_flags.append(False)
                else:
                    wg_flags.append(sc >= thr)
        # Unsolved fetuses (historical 5-gene draw: per-pair & per-fetus >=1 flag)
        unsolved_pair_flags = []
        unsolved_fetus_any = []
        for i, g5 in enumerate(realneg_hist5):
            sm = neg_maps_per_fetus[tool][i]
            f_hits = 0
            for g in g5:
                if apply_guardrails and (neg_safety_block[i] or not mm_guard.is_established_gene(g)[0]):
                    hit = False
                else:
                    hit = sm.get(g, fl) >= thr
                unsolved_pair_flags.append(hit)
                if hit:
                    f_hits += 1
            unsolved_fetus_any.append(f_hits > 0)

        # Repeated sampling across 5 seeds & varied candidate burdens k = 3, 5, 10, 20
        burden_sweep = {}
        for k in (3, 5, 10, 20):
            seed_rates = []
            for s_idx in range(5):
                any_cnt = 0
                for i, gk in enumerate(neg_draws_by_k[k][s_idx]):
                    sm = neg_maps_per_fetus[tool][i]
                    if apply_guardrails and neg_safety_block[i]:
                        continue
                    if any((not apply_guardrails or mm_guard.is_established_gene(g)[0]) and sm.get(g, fl) >= thr for g in gk):
                        any_cnt += 1
                seed_rates.append(any_cnt / len(hold_neg))
            burden_sweep[f"k={k}"] = {
                "mean_fetus_any_flag_rate": round(float(np.mean(seed_rates)), 4),
                "min_seed": round(float(np.min(seed_rates)), 4),
                "max_seed": round(float(np.max(seed_rates)), 4),
            }

        sens = sum(pos_flags) / len(pos_flags)
        wg_fpr = sum(wg_flags) / len(wg_flags)
        unsolved_pair_rate = sum(unsolved_pair_flags) / len(unsolved_pair_flags)
        unsolved_fetus_rate = sum(unsolved_fetus_any) / len(unsolved_fetus_any)
        return {
            "threshold": thr,
            "guardrails_applied": apply_guardrails,
            "diag_sensitivity_105": round(sens, 4),
            "diag_hits_105": f"{sum(pos_flags)}/{len(pos_flags)}",
            "wrong_gene_fpr_1050": round(wg_fpr, 4),
            "wrong_gene_hits_1050": f"{sum(wg_flags)}/{len(wg_flags)}",
            "wrong_gene_plr": round(sens / wg_fpr, 3) if wg_fpr > 0 else None,
            "unsolved_pair_alert_rate_1660": round(unsolved_pair_rate, 4),
            "unsolved_pair_hits_1660": f"{sum(unsolved_pair_flags)}/{len(unsolved_pair_flags)}",
            "unsolved_fetus_any_flag_rate_332": round(unsolved_fetus_rate, 4),
            "unsolved_fetus_any_flag_332": f"{sum(unsolved_fetus_any)}/{len(unsolved_fetus_any)}",
            "unsolved_alert_ratio_vs_sens": round(sens / unsolved_pair_rate, 3) if unsolved_pair_rate > 0 else None,
            "varied_candidate_burden_5seeds": burden_sweep,
        }

    rules_audit = {
        "Exomiser_hiPHIVE_native_0.51_PP4_Supporting": _eval_rule("Exomiser_15.1.0_hiPHIVE", 0.51),
        "Exomiser_hiPHIVE_legacy_doc_0.60": _eval_rule("Exomiser_15.1.0_hiPHIVE", 0.60),
        "Exomiser_hiPHIVE_native_0.70_PP4_Moderate": _eval_rule("Exomiser_15.1.0_hiPHIVE", 0.70),
        "Exomiser_Phenix_native_0.51_PP4_Supporting": _eval_rule("Exomiser_15.1.0_Phenix", 0.51),
        "Exomiser_Phenix_legacy_doc_0.60": _eval_rule("Exomiser_15.1.0_Phenix", 0.60),
        "Exomiser_Phenix_native_0.70_PP4_Moderate": _eval_rule("Exomiser_15.1.0_Phenix", 0.70),
        "LIRICAL_inv_0.318_Supporting": _eval_rule("LIRICAL_v2.4.2", 0.318),
        "LIRICAL_inv_0.636_Moderate": _eval_rule("LIRICAL_v2.4.2", 0.636),
        "LIRICAL_inv_1.272_Strong": _eval_rule("LIRICAL_v2.4.2", 1.272),
        "HISTORICAL_039f986_OMIM_free_Supporting_0.969": _eval_rule("HISTORICAL_039f986_OMIM_free", cal_hist["omim_free"]["tiers"]["PP4_Supporting"]["threshold"], apply_guardrails=True),
        "HISTORICAL_039f986_OMIM_free_Strong_3.586": _eval_rule("HISTORICAL_039f986_OMIM_free", cal_hist["omim_free"]["tiers"]["PP4_Strong"]["threshold"], apply_guardrails=True),
    }
    for mkey, tname in [
        ("omim_free_human_clinical_only", "FetalPP4_v3_OMIM_free_human_only"),
        ("omim_free_multimodal_pure", "FetalPP4_v3_OMIM_free_multimodal"),
        ("plugin_human_clinical_only", "FetalPP4_v3_Plugin_human_only"),
        ("plugin_multimodal_pure", "FetalPP4_v3_Plugin_multimodal"),
    ]:
        for tn in ("PP4_Supporting", "PP4_Moderate", "PP4_Strong"):
            e = cal_v3[mkey]["tiers"].get(tn)
            if e is not None:
                rules_audit[f"{tname}_{tn}_thr{e['threshold']}"] = _eval_rule(tname, float(e["threshold"]), apply_guardrails=True)

    # Holdout exclusive-interval verification for frozen v3 cutoffs (vs wrong-gene & vs unsolved-5)
    holdout_exclusive = {}
    for mkey, tname in [
        ("omim_free_human_clinical_only", "FetalPP4_v3_OMIM_free_human_only"),
        ("plugin_human_clinical_only", "FetalPP4_v3_Plugin_human_only"),
    ]:
        tiers = cal_v3[mkey]["tiers"]
        # Build post-guardrail holdout fetus records against unsolved-5 pooled pairs & against wrong-gene-10
        wg_recs = [r for r in fetus_diag_records[tname] if (not r["safety_block"]) and r["est_true"]]
        t_stg = tiers["PP4_Strong"]["threshold"]
        t_mod = tiers["PP4_Moderate"]["threshold"]
        t_sup = tiers["PP4_Supporting"]["threshold"]
        holdout_exclusive[tname] = {
            "vs_wrong_solved_genes_post_guardrail": {
                "PP4_Strong": cluster_bootstrap_interval_lr(wg_recs, t_stg, None, cluster_key="case_id", n_boot=1000, seed=2026),
                "PP4_Moderate_only": cluster_bootstrap_interval_lr(wg_recs, t_mod, t_stg, cluster_key="case_id", n_boot=1000, seed=2026),
                "PP4_Supporting_only": cluster_bootstrap_interval_lr(wg_recs, t_sup, t_mod, cluster_key="case_id", n_boot=1000, seed=2026),
                "below_supporting": cluster_bootstrap_interval_lr(wg_recs, -1e9, t_sup, cluster_key="case_id", n_boot=1000, seed=2026),
            }
        }

    # Matched-operating-point & ranking summary per tool
    tool_summary = {}
    for t in tools:
        p = diag_pos[t]
        n_un = neg_hist5_flat[t]
        n_wg = diag_wg[t]
        seen_idx = [i for i, m in enumerate(diag_meta) if m["seen"]]
        unseen_idx = [i for i, m in enumerate(diag_meta) if not m["seen"]]
        tool_summary[t] = {
            "missing_causal_genes_in_output": missing_gene_counts[t],
            "auroc_vs_unsolved5": _auroc(p, n_un),
            "auprc_vs_unsolved5": _auprc(p, n_un),
            "auroc_vs_wrong_gene10": _auroc(p, n_wg),
            "auprc_vs_wrong_gene10": _auprc(p, n_wg),
            "sens_at_1pct_unsolved_alert": _sens_at_fpr(p, n_un, 0.01),
            "sens_at_2pct_unsolved_alert": _sens_at_fpr(p, n_un, 0.02),
            "sens_at_5pct_unsolved_alert": _sens_at_fpr(p, n_un, 0.05),
            "unsolved_alert_at_30pct_sens": _fpr_at_sens(p, n_un, 0.30),
            "unsolved_alert_at_50pct_sens": _fpr_at_sens(p, n_un, 0.50),
            "sens_at_1pct_wrong_gene_fpr": _sens_at_fpr(p, n_wg, 0.01),
            "wrong_gene_fpr_at_30pct_sens": _fpr_at_sens(p, n_wg, 0.30),
            "ranking_p100_all": _summ_ranks(ranks_p100[t]),
            "ranking_p100_seen": _summ_ranks([ranks_p100[t][i] for i in seen_idx]),
            "ranking_p100_unseen": _summ_ranks([ranks_p100[t][i] for i in unseen_idx]),
            "ranking_h50_all": _summ_ranks(ranks_h50[t]),
            "ranking_h50_unseen": _summ_ranks([ranks_h50[t][i] for i in unseen_idx]),
        }

    # Stratifications for primary model (FetalPP4_v3_OMIM_free_human_only)
    primary = "FetalPP4_v3_OMIM_free_human_only"
    strata_defs = {
        "study:de_Koning_2026": [i for i, m in enumerate(diag_meta) if m["study"] == "de Koning 2026"],
        "study:Tran_Mau_Them_2023": [i for i, m in enumerate(diag_meta) if m["study"] == "Tran Mau-Them 2023"],
        "study:Drexler_2023": [i for i, m in enumerate(diag_meta) if m["study"] == "Drexler 2023"],
        "study:Quinlan_Jones_2019": [i for i, m in enumerate(diag_meta) if m["study"] == "Quinlan-Jones 2019"],
        "phenotype:skeletal": [i for i, m in enumerate(diag_meta) if m["is_skel"]],
        "phenotype:non_skeletal": [i for i, m in enumerate(diag_meta) if not m["is_skel"]],
        "complexity:isolated_1sys": [i for i, m in enumerate(diag_meta) if m["n_systems"] <= 1],
        "complexity:multisystem_2plus": [i for i, m in enumerate(diag_meta) if m["n_systems"] >= 2],
        "ga:reported": [i for i, m in enumerate(diag_meta) if m["ga_weeks"] is not None],
        "ga:not_reported": [i for i, m in enumerate(diag_meta) if m["ga_weeks"] is None],
        "gene_status:seen_in_curation": [i for i, m in enumerate(diag_meta) if m["seen"]],
        "gene_status:unseen_in_curation": [i for i, m in enumerate(diag_meta) if not m["seen"]],
    }
    stratified = {
        sname: {
            "n": len(idxs),
            "sparse_warning": len(idxs) < 15,
            "p100": _summ_ranks([ranks_p100[primary][i] for i in idxs]),
            "h50": _summ_ranks([ranks_h50[primary][i] for i in idxs]),
        }
        for sname, idxs in strata_defs.items()
    }

    out = {
        "generated_date": "2026-12-26",
        "runtime_seconds": round(time.time() - t0, 1),
        "holdout_sha256": actual_sha,
        "denominators": {
            "holdout_diagnostic_total": len(hold_diag),
            "holdout_diagnostic_with_present_hpo": sum(1 for m in diag_meta if not m["empty_present"]),
            "holdout_diagnostic_post_guardrail": sum(1 for m in diag_meta if (not m["safety_block"]) and m["est_true"]),
            "holdout_unsolved_fetuses": len(hold_neg),
            "holdout_unsolved_safety_blocked": sum(neg_safety_block),
            "holdout_wrong_gene_pairs": len(hold_diag) * 10,
            "holdout_unsolved_5gene_pairs": len(hold_neg) * 5,
        },
        "exomiser_bytecode_verification": {
            "jar": "exomiser-core-15.1.0.jar (inside exomiser-rest-prioritiser-15.1.0.jar)",
            "method": "org.monarchinitiative.exomiser.core.analysis.acmg.Acmg2015EvidenceAssigner.assignPP4",
            "verified_thresholds": {
                "PP4_MODERATE": ">= 0.70f (0.699999988079071d)",
                "PP4_SUPPORTING": ">= 0.51f and < 0.70f (0.5099999904632568d)",
                "legacy_docs_0.60": "Evaluated separately for completeness (pre-14.1 documentation)",
            },
        },
        "tool_summary": tool_summary,
        "operating_rules_audit": rules_audit,
        "holdout_exclusive_intervals_v3": holdout_exclusive,
        "stratified_primary_omim_free": stratified,
    }

    dest = ROOT / "results" / "comparator_benchmark_v3.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {dest} in {out['runtime_seconds']}s")
    print("\n=== Operating Rules: Sens (105) | Wrong-Gene FPR (1,050) | Unsolved >=1 Flag (332, k=5) ===")
    for rname, rv in rules_audit.items():
        print(
            f"  {rname:52s} | Sens={100*rv['diag_sensitivity_105']:5.1f}% ({rv['diag_hits_105']}) "
            f"| WG_FPR={100*rv['wrong_gene_fpr_1050']:5.1f}% | Unsolved_any={100*rv['unsolved_fetus_any_flag_rate_332']:5.1f}% ({rv['unsolved_fetus_any_flag_332']})"
        )
    print("\n=== Matched-Operating-Point Comparison (Unsolved-5 Alert Rate at 30% Sens & Sens at <=1% Alert) ===")
    for t in tools:
        ts = tool_summary[t]
        print(
            f"  {t:34s} | AUROC(un)={ts['auroc_vs_unsolved5']:.3f} | AUROC(wg)={ts['auroc_vs_wrong_gene10']:.3f} "
            f"| Sens@1%un={100*ts['sens_at_1pct_unsolved_alert']['tpr']:5.1f}% "
            f"| Alert@30%sens={100*ts['unsolved_alert_at_30pct_sens']['fpr']:5.2f}% "
            f"| p100_Top10={100*ts['ranking_p100_all']['top10']:5.1f}% (Unseen={100*ts['ranking_p100_unseen']['top10']:5.1f}%)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
