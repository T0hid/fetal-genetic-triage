"""Quantitative Bayesian ACMG PP4 calibration and VUS evidence scoring for prenatal phenotypes.

Follows the Tavtigian et al. (Genet Med 2018; Hum Mutat 2020) and ClinGen SVI / Pejaver et al.
(AJHG 2022) Bayesian point framework (prior probability = 0.10, O_PVSt = 350):
  - PP4_Supporting  : +1 pt  (empirical Positive Likelihood Ratio >= 2.08)
  - PP4_Moderate    : +2 pts (empirical Positive Likelihood Ratio >= 4.33)
  - PP4_Strong      : +4 pts (empirical Positive Likelihood Ratio >= 18.70)
  - PP4_VeryStrong  : +8 pts (empirical Positive Likelihood Ratio >= 350.0)

CRITICAL SCIENTIFIC GUARDRAIL:
PP4 calibration ALWAYS uses pure phenotype likelihood ratio (`use_fetal_prior=False`), NEVER
gene incidence/popularity priors, so ACMG PP4 strictly reflects phenotype specificity without
double-counting disease prevalence.
"""
from __future__ import annotations

import json
import math
import re
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from .fetal_intel import FetalIntelEngine

# Exact Tavtigian / ClinGen SVI Bayesian PLR thresholds (O_PVSt = 350, prior = 0.10)
TAVTIGIAN_TIERS = (
    ("PP4_VeryStrong", 8, 350.0),
    ("PP4_Strong", 4, 18.7),
    ("PP4_Moderate", 2, 4.33),
    ("PP4_Supporting", 1, 2.08),
)

_STRENGTH_PTS = {
    "PVS": 8, "VERYSTRONG": 8, "VERY_STRONG": 8,
    "PS": 4, "STRONG": 4,
    "PM": 2, "MODERATE": 2,
    "PP": 1, "SUPPORTING": 1,
    "BA": -8, "BS": -4, "BP": -1,
}


def acmg_class_from_points(pts: int) -> str:
    """Tavtigian et al. (Hum Mutat 2020) Bayesian ACMG point classification."""
    if pts >= 10:
        return "Pathogenic"
    if pts >= 6:
        return "Likely Pathogenic"
    if pts >= 0:
        return "VUS"
    if pts >= -6:
        return "Likely Benign"
    return "Benign"


def parse_acmg_codes(raw: str) -> dict:
    """Parse per-variant ACMG code strings (e.g. 'LP | PM2, PP3, PM1_PP, PS2_PP' or 'PVS1, PM2_Supporting').

    Handles multi-allele rows separated by '||' by taking the allele with the highest non-PP4 score
    (or returning allele-level details). Separates PP4 cleanly so we never double-count phenotype evidence.
    """
    if not raw:
        return {"has_codes": False, "alleles": [], "points_with_pp4": None,
                "points_without_pp4": None, "had_human_pp4": False}

    alleles_out = []
    for allele_str in raw.split("||"):
        # Strip leading class label before '|' if present
        body = allele_str.split("|", 1)[1] if "|" in allele_str else allele_str
        tokens = re.findall(r"\b(PVS1|PS[1-4]|PM[1-6]|PP[1-5]|BA1|BS[1-4]|BP[1-7])(?:_([A-Za-z]+))?\b", body)
        if not tokens:
            continue
        pts_all = 0
        pts_no_pp4 = 0
        had_pp4 = False
        parsed = []
        for code, mod in tokens:
            base = re.match(r"^(PVS|PS|PM|PP|BA|BS|BP)", code).group(1)
            if mod:
                m_up = mod.upper()
                pts = _STRENGTH_PTS.get(m_up, _STRENGTH_PTS[base])
                if base.startswith("B") and pts > 0:
                    pts = -pts
            else:
                pts = _STRENGTH_PTS[base]
            parsed.append({"code": f"{code}_{mod}" if mod else code, "points": pts})
            pts_all += pts
            if code == "PP4":
                had_pp4 = True
            else:
                pts_no_pp4 += pts
        alleles_out.append({
            "codes": parsed,
            "points_with_pp4": pts_all,
            "points_without_pp4": pts_no_pp4,
            "had_human_pp4": had_pp4,
        })

    if not alleles_out:
        return {"has_codes": False, "alleles": [], "points_with_pp4": None,
                "points_without_pp4": None, "had_human_pp4": False}

    # For compound-het rows (2 alleles), pick the lower-scoring allele as the rate-limiting
    # allele OR report best allele; for clinical classification of a recessive diagnosis, the
    # weaker allele determines whether BOTH alleles reach LP/P, whereas for dominant there is 1 allele.
    # Keep both min and max so benchmark reports cleanly without ambiguity.
    primary = min(alleles_out, key=lambda a: a["points_without_pp4"])
    return {
        "has_codes": True,
        "n_alleles": len(alleles_out),
        "alleles": alleles_out,
        "points_with_pp4": primary["points_with_pp4"],
        "points_without_pp4": primary["points_without_pp4"],
        "max_allele_points_without_pp4": max(a["points_without_pp4"] for a in alleles_out),
        "had_human_pp4": any(a["had_human_pp4"] for a in alleles_out),
    }


def empirical_plr_ci(pos_scores: np.ndarray, neg_scores: np.ndarray, threshold: float,
                     n_boot: int = 2000, seed: int = 2026) -> dict:
    """Compute cumulative PLR = P(pos >= thr) / P(neg >= thr) with bootstrap 95% CI (Pejaver style).

    Uses Jeffreys (+0.5 / +1.0) continuity correction ONLY when neg_hits == 0 so PLR stays finite
    and conservative (never divides by 0).
    """
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    p_hit = pos_scores >= threshold
    n_hit = neg_scores >= threshold
    kp = int(p_hit.sum())
    kn = int(n_hit.sum())
    tpr = kp / n_pos if n_pos else 0.0
    fpr = kn / n_neg if n_neg else 0.0
    # Point estimate with conservative continuity correction if kn == 0
    eff_tpr = (kp + 0.5) / (n_pos + 1.0) if kn == 0 else tpr
    eff_fpr = (kn + 0.5) / (n_neg + 1.0) if kn == 0 else fpr
    plr = eff_tpr / eff_fpr if eff_fpr > 0 else 0.0

    rng = np.random.default_rng(seed)
    p_draws = rng.binomial(n_pos, max(min(tpr, 1.0), 0.0), size=n_boot)
    n_draws = rng.binomial(n_neg, max(min(fpr, 1.0), 0.0), size=n_boot)
    # Conservative Laplace smoothing in bootstrap when draws hit 0
    boot_tpr = np.where(n_draws == 0, (p_draws + 0.5) / (n_pos + 1.0), p_draws / n_pos)
    boot_fpr = np.where(n_draws == 0, (n_draws + 0.5) / (n_neg + 1.0), n_draws / n_neg)
    boot_plr = boot_tpr / np.maximum(boot_fpr, 1e-12)
    lo95, hi95 = np.quantile(boot_plr, [0.025, 0.975])
    # One-sided 95% lower bound (Pejaver et al. ClinGen SVI uses 5th percentile for one-sided 95% CI)
    lo95_onesided = float(np.quantile(boot_plr, 0.05))
    return {
        "threshold": round(float(threshold), 4),
        "n_pos": n_pos, "pos_hits": kp, "tpr": round(tpr, 4),
        "n_neg": n_neg, "neg_hits": kn, "fpr": round(fpr, 5),
        "plr": round(float(plr), 3),
        "plr_ci95": [round(float(lo95), 3), round(float(hi95), 3)],
        "plr_lo95_onesided": round(lo95_onesided, 3),
    }


def calibrate_pp4_thresholds(pos_scores: list[float], neg_scores: list[float],
                             min_pos_hits: int = 8, strict_clingen_lo95: bool = True,
                             n_boot: int = 2000) -> dict:
    """Find the lowest score cutoff achieving each Tavtigian PLR tier on calibration data.

    strict_clingen_lo95=True enforces Pejaver/ClinGen rule: one-sided 95% lower bound >= target PLR.
    Also requires >= min_pos_hits positive cases above cutoff to avoid noisy tail artifacts.
    """
    pos = np.asarray(pos_scores, dtype=np.float64)
    neg = np.asarray(neg_scores, dtype=np.float64)
    # Candidate thresholds on a clean grid spanning observed positive scores
    cand_grid = np.unique(np.round(np.quantile(pos, np.linspace(0.05, 0.98, 120)), 3))
    tiers_out: dict[str, dict] = {}

    for tier_name, pts, target_plr in TAVTIGIAN_TIERS:
        best = None
        for thr in cand_grid:
            if int((pos >= thr).sum()) < min_pos_hits:
                continue
            st = empirical_plr_ci(pos, neg, float(thr), n_boot=n_boot, seed=2026)
            metric = st["plr_lo95_onesided"] if strict_clingen_lo95 else st["plr"]
            if metric >= target_plr:
                best = {"tier": tier_name, "points": pts, "target_plr": target_plr, **st}
                break  # lowest threshold (highest sensitivity) meeting strict criterion
        tiers_out[tier_name] = best

    # Enforce strict monotonicity (higher tier threshold >= lower tier threshold)
    prev_thr = -1e9
    for tier_name in ("PP4_Supporting", "PP4_Moderate", "PP4_Strong", "PP4_VeryStrong"):
        entry = tiers_out.get(tier_name)
        if entry is not None:
            if entry["threshold"] < prev_thr:
                entry = None
                tiers_out[tier_name] = None
            else:
                prev_thr = entry["threshold"]
    return {
        "strict_clingen_lo95": strict_clingen_lo95,
        "min_pos_hits": min_pos_hits,
        "n_pos_cal": len(pos_scores),
        "n_neg_cal": len(neg_scores),
        "tiers": tiers_out,
    }


def assign_pp4_tier(score: float, calibration: dict) -> dict:
    """Assign calibrated Bayesian ACMG PP4 tier and points for a pure phenotype LR score."""
    tiers = calibration.get("tiers") or {}
    for tier_name, pts, target_plr in TAVTIGIAN_TIERS:
        entry = tiers.get(tier_name)
        if entry is not None and score >= float(entry["threshold"]):
            return {
                "pp4_tier": tier_name,
                "pp4_points": pts,
                "score": round(float(score), 4),
                "cutoff_used": entry["threshold"],
                "calibration_plr": entry["plr"],
                "calibration_plr_lo95": entry["plr_lo95_onesided"],
                "target_plr": target_plr,
            }
    return {
        "pp4_tier": "PP4_NotMet",
        "pp4_points": 0,
        "score": round(float(score), 4),
        "cutoff_used": None,
        "calibration_plr": None,
        "calibration_plr_lo95": None,
        "target_plr": 2.08,
    }


def assess_variant_pp4(engine: FetalIntelEngine, calibration: dict,
                       present: list[str], gene: str,
                       absent: list[str] = (), uncertain: list[str] = (),
                       ga_weeks: float | None = None,
                       cardiac_protocol: str | None = None,
                       existing_non_pp4_points: int | None = None) -> dict:
    """Evaluate one candidate gene/VUS for calibrated Bayesian ACMG PP4 evidence."""
    prev_prior = engine.use_fetal_prior
    engine.use_fetal_prior = False  # NEVER allow gene popularity into PP4!
    try:
        res = engine.rank_candidates(
            present, absent, uncertain,
            candidate_genes=[gene.strip().upper()],
            ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
            top_k=1, include_details=True,
        )
    finally:
        engine.use_fetal_prior = prev_prior

    card = res["candidates"][0]
    pure_lr = float(card["log10_lr_catalog"]) + float(card["log10_lr_fetal"])
    pp4 = assign_pp4_tier(pure_lr, calibration)

    reclass = None
    if existing_non_pp4_points is not None:
        before_cls = acmg_class_from_points(existing_non_pp4_points)
        after_pts = existing_non_pp4_points + pp4["pp4_points"]
        after_cls = acmg_class_from_points(after_pts)
        reclass = {
            "non_pp4_points": existing_non_pp4_points,
            "class_without_pp4": before_cls,
            "total_points_with_pp4": after_pts,
            "class_with_pp4": after_cls,
            "upgraded_to_lp_or_p": (before_cls == "VUS" and after_cls in ("Likely Pathogenic", "Pathogenic")),
        }

    return {
        "gene": card["gene"],
        "mode": res["mode"],
        "omim_free": res["omim_free"],
        "pure_phenotype_log10_lr": round(pure_lr, 4),
        "log10_lr_catalog": card["log10_lr_catalog"],
        "log10_lr_fetal": card["log10_lr_fetal"],
        "pp4": pp4,
        "acmg_reclassification": reclass,
        "fetal_cohort_cases": card["fetal_cohort_cases"],
        "fetal_cohort_studies": card["fetal_cohort_studies"],
        "matched_findings": card["matched_findings"],
        "unseen_expected_features": card["unseen_expected_features"],
        "targeted_scan_cues": card["targeted_scan_cues"],
        "validity": card["validity"],
        "advisory_note": (
            "Calibrated Bayesian PP4 evidence support (ClinGen/Tavtigian point framework). "
            "Requires accredited clinical scientist review alongside variant, segregation, and inheritance criteria."
        ),
    }
