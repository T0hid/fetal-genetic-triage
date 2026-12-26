"""Quantitative Bayesian ACMG PP4 calibration, hardened ACMG parser, and locus-level accounting.

Methodological References:
  - Tavtigian et al. (Genet Med 2018; Hum Mutat 2020): Bayesian ACMG point scale
    (prior = 0.10, O_PVSt = 350): Supporting (+1 pt, LR >= 2.08), Moderate (+2 pts, LR >= 4.33),
    Strong (+4 pts, LR >= 18.70), VeryStrong (+8 pts, LR >= 350.0; PERMANENTLY DISABLED here).
  - Pejaver et al. (AJHG 2022): Methodological precedent for empirical local/interval LR
    calibration with one-sided 95% lower confidence bounds (developed for PP3/BP4, NOT a PP4 mandate).
  - Biesecker et al. (AJHG 2024; DOI 10.1016/j.ajhg.2023.11.009): ClinGen SVI guidance for
    PP1/BS4 and PP4 — requires established gene-disease-inheritance validity and enforces a
    combined +5 point locus cap across PP1 + PP4.

CRITICAL CALIBRATION & CLINICAL SAFETY RULES:
  1. Mutually exclusive evidence tiers MUST be calibrated via exclusive interval LRs (or validated
     monotone local LRs) using fetus/family-clustered resampling — NEVER via cumulative PLRs alone.
  2. Legacy cumulative PLR functions are retained strictly for reproducible historical comparison.
  3. Research-use-only hold: automatic clinical VUS upgrades remain suppressed until prospective
     variant-level validation and clinical governance sign-off are completed.
"""
from __future__ import annotations

import math
import re
from collections.abc import Iterable
from typing import Any

import numpy as np

from .fetal_intel import FetalIntelEngine

# Tavtigian et al. (2018/2020) Bayesian point targets (PP4_VeryStrong disabled per Biesecker 2024 +5 locus cap)
TAVTIGIAN_TIERS = (
    ("PP4_VeryStrong", 8, 350.0),
    ("PP4_Strong", 4, 18.7),
    ("PP4_Moderate", 2, 4.33),
    ("PP4_Supporting", 1, 2.08),
)

ACTIVE_PP4_TIERS = (
    ("PP4_Strong", 4, 18.7),
    ("PP4_Moderate", 2, 4.33),
    ("PP4_Supporting", 1, 2.08),
)

# Levels used since the relative calibration (v4). A cutoff is set at the first ratio on the fitting studies, but the
# level gives the points of the second ratio, because likelihood ratios fell on fetuses from later studies.
RELATIVE_PP4_LEVELS = (
    {"level": "PP4_Moderate_Plus", "points": 3, "set_at": "PP4_Strong", "set_at_lr": 18.7, "points_lr": 9.0},
    {"level": "PP4_Supporting", "points": 1, "set_at": "PP4_Moderate", "set_at_lr": 4.33, "points_lr": 2.08},
)
RELATIVE_METHOD = "exclusive_interval_cluster_bootstrap_relative"

PP1_PP4_LOCUS_CAP = 5  # Biesecker et al. (AJHG 2024, DOI 10.1016/j.ajhg.2023.11.009)

# Valid ACMG/AMP 2015 base codes and default Tavtigian points
VALID_ACMG_BASE_POINTS: dict[str, int] = {
    "PVS1": 8,
    "PS1": 4, "PS2": 4, "PS3": 4, "PS4": 4,
    "PM1": 2, "PM2": 2, "PM3": 2, "PM4": 2, "PM5": 2, "PM6": 2,
    "PP1": 1, "PP2": 1, "PP3": 1, "PP4": 1, "PP5": 1,
    "BA1": -8,
    "BS1": -4, "BS2": -4, "BS3": -4, "BS4": -4,
    "BP1": -1, "BP2": -1, "BP3": -1, "BP4": -1, "BP5": -1, "BP6": -1, "BP7": -1,
}

# Explicit allowed strength modifiers (no silent fallback on invalid modifiers!)
_PATHOGENIC_MODIFIERS: dict[str, int] = {
    "PVS": 8, "VERYSTRONG": 8, "VERY_STRONG": 8, "VS": 8,
    "PS": 4, "STRONG": 4, "S": 4,
    "PM": 2, "MODERATE": 2, "MOD": 2, "M": 2,
    "PP": 1, "SUPPORTING": 1, "SUP": 1, "P": 1,
}

_BENIGN_MODIFIERS: dict[str, int] = {
    "BA": -8, "STANDALONE": -8, "STAND_ALONE": -8,
    "BS": -4, "STRONG": -4,
    "BM": -2, "MODERATE": -2, "MOD": -2,
    "BP": -1, "SUPPORTING": -1, "SUP": -1,
}

_CLASS_PREFIXES = frozenset({
    "P", "PATHOGENIC", "LP", "LIKELY PATHOGENIC", "LIKELY_PATHOGENIC",
    "VUS", "UNCERTAIN", "UNCERTAIN SIGNIFICANCE",
    "LB", "LIKELY BENIGN", "LIKELY_BENIGN", "B", "BENIGN",
})

_VALID_PHASES = frozenset({"cis", "trans", "unphased", "de_novo", "maternal", "paternal", "unknown", ""})
_VALID_INHERITANCE = frozenset({
    "AD", "AR", "XL", "XLD", "XLR", "MT",
    "Autosomal dominant", "Autosomal recessive", "X-linked", "Mitochondrial",
    "unknown", "",
})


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


def parse_acmg_codes(raw: str, *, strict: bool = True) -> dict[str, Any]:
    """Strict full-input ACMG evidence code parser retaining every allele independently (Req 10).

    Design guarantees:
      - Consumes the ENTIRE input string; never silently drops unknown tokens or falls back on invalid modifiers.
      - Supports optional classification prefixes before '|' (e.g. 'LP | PM2_Supporting, PP3_Moderate'),
        multi-allele strings separated by '||' (compound het / multiple variants), case insensitivity,
        whitespace, benign modifiers, and modifiers like '_Supporting', '_Moderate', '_Strong',
        '_VeryStrong', '_VERY_STRONG', '_PP', '_PM', '_PS', '_PVS'.
      - Retains EVERY allele independently in `alleles` — NEVER collapses compound heterozygosity into
        an automatic diagnosis or hides weaker/stronger alleles behind an ambiguous summary.
      - Separates `PP1` points, original human `PP4` (kept in `original_human_pp4` audit trail and
        excluded from `points_without_pp4` / `points_without_pp1_pp4` to prevent double-counting),
        and flags duplicate criteria, pathogenic/benign conflicts, and invalid combinations.
    """
    if raw is None or not str(raw).strip():
        return {
            "valid": False if strict else True,
            "has_codes": False,
            "n_alleles": 0,
            "alleles": [],
            "errors": ["Empty ACMG evidence string."],
            "warnings": [],
            "original_human_pp4": [],
            "had_human_pp4": False,
            "points_with_pp4": None,
            "points_without_pp4": None,
            "max_allele_points_without_pp4": None,
        }

    text = str(raw).strip()
    errors: list[str] = []
    warnings: list[str] = []
    alleles_out: list[dict[str, Any]] = []
    original_human_pp4: list[dict[str, Any]] = []

    raw_alleles = text.split("||")
    for a_idx, allele_raw in enumerate(raw_alleles, start=1):
        seg = allele_raw.strip()
        if not seg:
            errors.append(f"Allele {a_idx}: empty allele segment around '||'.")
            continue

        declared_class: str | None = None
        if "|" in seg:
            prefix, body = seg.split("|", 1)
            prefix_clean = re.sub(r"\s+", " ", prefix.strip()).upper()
            if "|" in body:
                errors.append(f"Allele {a_idx}: unexpected extra '|' separator in '{seg}'.")
                continue
            if prefix_clean not in _CLASS_PREFIXES:
                errors.append(f"Allele {a_idx}: unrecognized classification prefix '{prefix.strip()}'.")
            else:
                declared_class = prefix_clean
            body = body.strip()
        else:
            body = seg

        if not body:
            errors.append(f"Allele {a_idx}: no ACMG criteria present after prefix.")
            continue

        # Split tokens on commas, semicolons, plus signs, or whitespace
        tokens = [t.strip() for t in re.split(r"[,;+\s]+", body) if t.strip()]
        if not tokens:
            errors.append(f"Allele {a_idx}: no ACMG criteria tokens found.")
            continue

        parsed_codes: list[dict[str, Any]] = []
        seen_base: dict[str, int] = {}
        allele_errors: list[str] = []
        allele_warnings: list[str] = []
        pts_all = 0
        pts_no_pp4 = 0
        pts_no_pp1_pp4 = 0
        pp1_pts = 0
        human_pp4_pts = 0
        had_pp4 = False
        has_path = False
        has_benign = False
        base_set: set[str] = set()

        for tok in tokens:
            m = re.fullmatch(r"([A-Za-z]{2,3}\d)(?:_([A-Za-z_]+))?", tok)
            if not m:
                allele_errors.append(f"Allele {a_idx}: unrecognized token '{tok}'.")
                continue
            code = m.group(1).upper()
            mod_raw = m.group(2)
            if code not in VALID_ACMG_BASE_POINTS:
                allele_errors.append(f"Allele {a_idx}: unknown ACMG criterion '{code}' in token '{tok}'.")
                continue

            is_benign = code.startswith("B")
            if mod_raw is not None:
                mod_key = mod_raw.upper()
                if is_benign:
                    if mod_key not in _BENIGN_MODIFIERS:
                        allele_errors.append(
                            f"Allele {a_idx}: invalid benign strength modifier '{mod_raw}' on '{code}' (token '{tok}')."
                        )
                        continue
                    pts = _BENIGN_MODIFIERS[mod_key]
                else:
                    if mod_key not in _PATHOGENIC_MODIFIERS:
                        allele_errors.append(
                            f"Allele {a_idx}: invalid pathogenic strength modifier '{mod_raw}' on '{code}' (token '{tok}')."
                        )
                        continue
                    pts = _PATHOGENIC_MODIFIERS[mod_key]
            else:
                pts = VALID_ACMG_BASE_POINTS[code]

            if code in seen_base:
                if seen_base[code] != pts:
                    allele_errors.append(
                        f"Allele {a_idx}: conflicting duplicate criterion '{code}' with strengths {seen_base[code]} vs {pts}."
                    )
                else:
                    allele_errors.append(f"Allele {a_idx}: duplicate criterion '{code}' (token '{tok}').")
                continue

            seen_base[code] = pts
            base_set.add(code)
            if is_benign:
                has_benign = True
            else:
                has_path = True

            norm_code = f"{code}_{mod_raw}" if mod_raw else code
            parsed_codes.append({"code": norm_code, "base_code": code, "modifier": mod_raw, "points": pts})
            pts_all += pts
            if code == "PP4":
                had_pp4 = True
                human_pp4_pts += pts
                original_human_pp4.append({"allele_index": a_idx, "code": norm_code, "points": pts})
            else:
                pts_no_pp4 += pts
                if code == "PP1":
                    pp1_pts += pts
                else:
                    pts_no_pp1_pp4 += pts

        # Flag known invalid / conflicting combinations
        if "BA1" in base_set and any(c.startswith("P") for c in base_set):
            allele_errors.append(f"Allele {a_idx}: invalid/conflicting combination of stand-alone benign BA1 with pathogenic criteria.")
        if "PP4" in base_set and "BP5" in base_set:
            allele_warnings.append(f"Allele {a_idx}: both PP4 and BP5 present; verify independent clinical interpretation.")
        if "PP1" in base_set and "BS4" in base_set:
            allele_errors.append(f"Allele {a_idx}: conflicting segregation criteria PP1 and BS4 on the same allele.")
        if "PP3" in base_set and "BP4" in base_set:
            allele_errors.append(f"Allele {a_idx}: conflicting computational criteria PP3 and BP4 on the same allele.")
        if "PP5" in base_set or "BP6" in base_set:
            allele_warnings.append(f"Allele {a_idx}: legacy criterion PP5/BP6 is deprecated per ClinGen SVI (Biesecker & Harrison 2018).")
        if has_path and has_benign and "BA1" not in base_set:
            allele_warnings.append(f"Allele {a_idx}: mixed pathogenic and benign criteria present; review carefully.")

        errors.extend(allele_errors)
        warnings.extend(allele_warnings)
        alleles_out.append({
            "allele_index": a_idx,
            "declared_class": declared_class,
            "codes": parsed_codes,
            "points_with_human_pp4": pts_all,
            "points_without_pp4": pts_no_pp4,
            "points_without_pp1_pp4": pts_no_pp1_pp4,
            "pp1_points": pp1_pts,
            "human_pp4_points": human_pp4_pts,
            "had_human_pp4": had_pp4,
            "class_without_pp4": acmg_class_from_points(pts_no_pp4) if not allele_errors else None,
            "errors": allele_errors,
            "warnings": allele_warnings,
        })

    valid = len(errors) == 0 and len(alleles_out) > 0
    if len(alleles_out) > 1:
        warnings.append(
            "Multiple alleles supplied ('||'): each allele is reported independently and NEVER collapsed into an automatic compound-heterozygous diagnosis."
        )

    # Backward-compatible aggregate fields ONLY when valid & unambiguous (1 allele); for multi-allele, report min/max explicitly
    pts_with = alleles_out[0]["points_with_human_pp4"] if (valid and len(alleles_out) == 1) else None
    pts_without = min(a["points_without_pp4"] for a in alleles_out) if valid else None
    max_without = max(a["points_without_pp4"] for a in alleles_out) if valid else None

    return {
        "valid": valid,
        "has_codes": len(alleles_out) > 0 and valid,
        "n_alleles": len(alleles_out),
        "alleles": alleles_out,
        "errors": errors,
        "warnings": warnings,
        "original_human_pp4": original_human_pp4,
        "had_human_pp4": len(original_human_pp4) > 0,
        "points_with_pp4": pts_with,
        "points_without_pp4": pts_without,
        "max_allele_points_without_pp4": max_without,
    }


def compute_locus_accounting(
    *,
    pp4_points: int,
    pp4_tier: str,
    pp4_evidence_status: str,
    other_non_pp1_pp4_points: int | None = None,
    pp1_points: int | None = None,
    existing_non_pp4_points: int | None = None,
    acmg_codes_raw: str | None = None,
    inheritance: str | None = None,
    phase: str | None = None,
    research_use_only: bool = True,
) -> dict[str, Any]:
    """Locus-level PP1 + PP4 accounting enforcing Biesecker et al. (AJHG 2024) +5 cap (Req 09).

    Rules:
      - Tracks `pp1_points`, `pp4_points`, `other_points`, allele, phase, inheritance, and provenance separately.
      - NEVER infers `pp1_points` from an undifferentiated `existing_non_pp4_points` integer: if
        `existing_non_pp4_points` is supplied without explicit `pp1_points` (or parsed ACMG codes),
        reclassification preview is WITHHELD (`withheld_pp1_untracked`) so the +5 PP1+PP4 cap cannot be violated.
      - Enforces `effective_locus_points = min(PP1_PP4_LOCUS_CAP, pp1_points + pp4_points)` where `PP1_PP4_LOCUS_CAP = 5`.
        Example: `+4 PP1` + `+4 PP4` with 0 other points -> capped at `+5` (`VUS`), NEVER `+8` (`Likely Pathogenic`).
      - Under `research_use_only=True`, automatic clinical VUS upgrades remain suppressed (`clinical_upgrade_suppressed=True`).
    """
    inh_clean = (inheritance or "unknown").strip()
    phase_clean = (phase or "unknown").strip().lower()
    if phase_clean not in _VALID_PHASES:
        return {
            "status": "withheld_invalid_input",
            "reason": f"Unsupported phase '{phase}'.",
            "clinical_upgrade_suppressed": True,
            "research_use_only": research_use_only,
            "alleles": [],
        }

    # Case 1: Parsed ACMG codes supplied -> evaluate every allele independently
    if acmg_codes_raw is not None and str(acmg_codes_raw).strip():
        parsed = parse_acmg_codes(acmg_codes_raw, strict=True)
        if not parsed["valid"]:
            return {
                "status": "withheld_invalid_acmg_codes",
                "reason": "ACMG code input failed strict validation: " + "; ".join(parsed["errors"]),
                "parser_result": parsed,
                "clinical_upgrade_suppressed": True,
                "research_use_only": research_use_only,
                "alleles": parsed["alleles"],
            }
        per_allele = []
        for a in parsed["alleles"]:
            a_pp1 = int(a["pp1_points"])
            a_other = int(a["points_without_pp1_pp4"])
            raw_locus = a_pp1 + int(pp4_points)
            capped_locus = min(PP1_PP4_LOCUS_CAP, raw_locus) if raw_locus > 0 else raw_locus
            cap_applied = raw_locus > PP1_PP4_LOCUS_CAP
            marginal_pp4 = capped_locus - a_pp1 if pp4_points > 0 else 0
            pts_before = a_other + a_pp1
            pts_after = a_other + capped_locus
            per_allele.append({
                "allele_index": a["allele_index"],
                "inheritance": inh_clean,
                "phase": phase_clean,
                "other_non_pp1_pp4_points": a_other,
                "pp1_points": a_pp1,
                "pp4_points_proposed": int(pp4_points),
                "pp4_points_applied_after_cap": max(0, marginal_pp4),
                "combined_pp1_pp4_raw": raw_locus,
                "combined_pp1_pp4_capped": capped_locus,
                "locus_cap_applied": cap_applied,
                "locus_cap_limit": PP1_PP4_LOCUS_CAP,
                "original_human_pp4_stripped": a["human_pp4_points"],
                "points_without_pp4": pts_before,
                "research_points_with_capped_pp4": pts_after,
                "class_without_pp4": acmg_class_from_points(pts_before),
                "research_class_preview": (
                    acmg_class_from_points(pts_after)
                    if pp4_evidence_status == "research_calibrated_tier"
                    else "Withheld (unvalidated/ineligible PP4)"
                ),
                "clinical_upgrade_suppressed": True if research_use_only else False,
            })
        return {
            "status": "research_preview_only" if research_use_only else "evaluated",
            "reason": (
                "Per-allele research locus accounting with Biesecker 2024 PP1+PP4 <= +5 cap. "
                "Automatic clinical VUS upgrades are suppressed under research-use-only hold."
            ),
            "evidence_provenance": "parsed_acmg_codes",
            "inheritance": inh_clean,
            "phase": phase_clean,
            "locus_cap_limit": PP1_PP4_LOCUS_CAP,
            "had_original_human_pp4_stripped": parsed["had_human_pp4"],
            "original_human_pp4": parsed["original_human_pp4"],
            "warnings": parsed["warnings"],
            "alleles": per_allele,
            "clinical_upgrade_suppressed": True,
            "research_use_only": research_use_only,
        }

    # Case 2: Structured explicit `other_non_pp1_pp4_points` and `pp1_points`
    if other_non_pp1_pp4_points is not None or pp1_points is not None:
        if other_non_pp1_pp4_points is None or pp1_points is None:
            return {
                "status": "withheld_insufficient_input",
                "reason": "Both `other_non_pp1_pp4_points` and `pp1_points` are required for locus-capped accounting.",
                "clinical_upgrade_suppressed": True,
                "research_use_only": research_use_only,
                "alleles": [],
            }
        a_pp1 = int(pp1_points)
        a_other = int(other_non_pp1_pp4_points)
        raw_locus = a_pp1 + int(pp4_points)
        capped_locus = min(PP1_PP4_LOCUS_CAP, raw_locus) if raw_locus > 0 else raw_locus
        cap_applied = raw_locus > PP1_PP4_LOCUS_CAP
        marginal_pp4 = max(0, capped_locus - a_pp1) if pp4_points > 0 else 0
        pts_before = a_other + a_pp1
        pts_after = a_other + capped_locus
        allele_rec = {
            "allele_index": 1,
            "inheritance": inh_clean,
            "phase": phase_clean,
            "other_non_pp1_pp4_points": a_other,
            "pp1_points": a_pp1,
            "pp4_points_proposed": int(pp4_points),
            "pp4_points_applied_after_cap": marginal_pp4,
            "combined_pp1_pp4_raw": raw_locus,
            "combined_pp1_pp4_capped": capped_locus,
            "locus_cap_applied": cap_applied,
            "locus_cap_limit": PP1_PP4_LOCUS_CAP,
            "points_without_pp4": pts_before,
            "research_points_with_capped_pp4": pts_after,
            "class_without_pp4": acmg_class_from_points(pts_before),
            "research_class_preview": (
                acmg_class_from_points(pts_after)
                if pp4_evidence_status == "research_calibrated_tier"
                else "Withheld (unvalidated/ineligible PP4)"
            ),
            "clinical_upgrade_suppressed": True,
        }
        return {
            "status": "research_preview_only" if research_use_only else "evaluated",
            "reason": (
                "Structured locus accounting with Biesecker 2024 PP1+PP4 <= +5 cap. "
                "Automatic clinical VUS upgrades are suppressed under research-use-only hold."
            ),
            "evidence_provenance": "structured_points",
            "inheritance": inh_clean,
            "phase": phase_clean,
            "locus_cap_limit": PP1_PP4_LOCUS_CAP,
            "alleles": [allele_rec],
            "clinical_upgrade_suppressed": True,
            "research_use_only": research_use_only,
        }

    # Case 3: Legacy `existing_non_pp4_points` ONLY (PP1 is unknown -> NEVER infer PP1!)
    if existing_non_pp4_points is not None:
        return {
            "status": "withheld_pp1_untracked",
            "reason": (
                "Cannot apply PP4 points to an undifferentiated `existing_non_pp4_points` integer because "
                "PP1 co-segregation points are untracked; inferring PP1=0 could violate the Biesecker 2024 "
                "combined PP1+PP4 <= +5 locus cap. Supply explicit `pp1_points` + `other_non_pp1_pp4_points` "
                "or structured `acmg_codes`."
            ),
            "evidence_provenance": "legacy_undifferentiated_points",
            "legacy_non_pp4_points_supplied": int(existing_non_pp4_points),
            "class_without_pp4": acmg_class_from_points(int(existing_non_pp4_points)),
            "locus_cap_limit": PP1_PP4_LOCUS_CAP,
            "alleles": [],
            "clinical_upgrade_suppressed": True,
            "research_use_only": research_use_only,
        }

    return {
        "status": "not_requested",
        "reason": "No variant ACMG criteria or points supplied.",
        "clinical_upgrade_suppressed": True,
        "research_use_only": research_use_only,
        "alleles": [],
    }


# ---------------------------------------------------------------------------
# Calibration: Legacy cumulative comparator + Corrected Interval & Local LR
# ---------------------------------------------------------------------------
def empirical_plr_ci(pos_scores: np.ndarray, neg_scores: np.ndarray, threshold: float,
                     n_boot: int = 2000, seed: int = 2026) -> dict:
    """HISTORICAL COMPARATOR ONLY: cumulative PLR with naive i.i.d. binomial bootstrap.

    Retained strictly to reproduce commit 039f986 findings. Do NOT use for exclusive tier calibration.
    """
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    kp = int((pos_scores >= threshold).sum())
    kn = int((neg_scores >= threshold).sum())
    tpr = kp / n_pos if n_pos else 0.0
    fpr = kn / n_neg if n_neg else 0.0
    eff_tpr = (kp + 0.5) / (n_pos + 1.0) if kn == 0 else tpr
    eff_fpr = (kn + 0.5) / (n_neg + 1.0) if kn == 0 else fpr
    plr = eff_tpr / eff_fpr if eff_fpr > 0 else 0.0

    rng = np.random.default_rng(seed)
    p_draws = rng.binomial(n_pos, max(min(tpr, 1.0), 0.0), size=n_boot)
    n_draws = rng.binomial(n_neg, max(min(fpr, 1.0), 0.0), size=n_boot)
    boot_tpr = np.where(n_draws == 0, (p_draws + 0.5) / (n_pos + 1.0), p_draws / max(n_pos, 1))
    boot_fpr = np.where(n_draws == 0, (n_draws + 0.5) / (n_neg + 1.0), n_draws / max(n_neg, 1))
    boot_plr = boot_tpr / np.maximum(boot_fpr, 1e-12)
    lo95, hi95 = np.quantile(boot_plr, [0.025, 0.975])
    lo95_onesided = float(np.quantile(boot_plr, 0.05))
    return {
        "threshold": round(float(threshold), 4),
        "n_pos": n_pos, "pos_hits": kp, "tpr": round(tpr, 4),
        "n_neg": n_neg, "neg_hits": kn, "fpr": round(fpr, 5),
        "plr": round(float(plr), 3),
        "plr_ci95": [round(float(lo95), 3), round(float(hi95), 3)],
        "plr_lo95_onesided": round(lo95_onesided, 3),
    }


def calibrate_pp4_thresholds_legacy_cumulative(
    pos_scores: list[float], neg_scores: list[float],
    min_pos_hits: int = 8, strict_clingen_lo95: bool = True, n_boot: int = 2000,
) -> dict:
    """HISTORICAL COMPARATOR ONLY (commit 039f986 cumulative-PLR calibration)."""
    pos = np.asarray(pos_scores, dtype=np.float64)
    neg = np.asarray(neg_scores, dtype=np.float64)
    cand_grid = np.unique(np.round(np.quantile(pos, np.linspace(0.05, 0.98, 120)), 3))
    tiers_out: dict[str, dict | None] = {}
    for tier_name, pts, target_plr in TAVTIGIAN_TIERS:
        best = None
        for thr in cand_grid:
            if int((pos >= thr).sum()) < min_pos_hits:
                continue
            st = empirical_plr_ci(pos, neg, float(thr), n_boot=n_boot, seed=2026)
            metric = st["plr_lo95_onesided"] if strict_clingen_lo95 else st["plr"]
            if metric >= target_plr:
                best = {"tier": tier_name, "points": pts, "target_plr": target_plr, **st}
                break
        tiers_out[tier_name] = best
    prev_thr = -1e9
    for tier_name in ("PP4_Supporting", "PP4_Moderate", "PP4_Strong", "PP4_VeryStrong"):
        entry = tiers_out.get(tier_name)
        if entry is not None:
            if entry["threshold"] < prev_thr:
                tiers_out[tier_name] = None
            else:
                prev_thr = entry["threshold"]
    return {
        "method": "legacy_cumulative_iid_bootstrap",
        "strict_clingen_lo95": strict_clingen_lo95,
        "min_pos_hits": min_pos_hits,
        "n_pos_cal": len(pos_scores),
        "n_neg_cal": len(neg_scores),
        "tiers": tiers_out,
    }


# Keep legacy alias for backwards compatibility in research comparison scripts
calibrate_pp4_thresholds = calibrate_pp4_thresholds_legacy_cumulative


def cluster_bootstrap_interval_lr(
    fetus_records: list[dict[str, Any]],
    lo_thr: float,
    hi_thr: float | None = None,
    *,
    cluster_key: str = "case_id",
    n_boot: int = 2000,
    seed: int = 2026,
) -> dict[str, Any]:
    """Compute exclusive-interval LR for [lo_thr, hi_thr) with cluster-level bootstrap uncertainty.

    Each item in `fetus_records` has:
      {"case_id": str, "study": str, "gene_cluster": str, "pos_score": float, "neg_scores": list[float]}
    Resamples whole clusters (`case_id` = fetus, `gene_cluster` = gene, or `study`) with replacement,
    preserving within-fetus pairing between the positive causal gene and all linked negative candidates.
    """
    groups: dict[str, list[dict[str, Any]]] = {}
    for rec in fetus_records:
        ck = str(rec.get(cluster_key) or rec["case_id"])
        groups.setdefault(ck, []).append(rec)

    cl_list = list(groups.values())
    n_cl = len(cl_list)
    if n_cl == 0:
        return {
            "lo_thr": lo_thr, "hi_thr": hi_thr, "n_clusters": 0,
            "n_pos": 0, "pos_hits": 0, "n_neg": 0, "neg_hits": 0,
            "interval_lr": 0.0, "ci95": [0.0, 0.0], "lo95_onesided": 0.0,
        }

    cl_pos_tot = np.zeros(n_cl, dtype=np.int64)
    cl_pos_hit = np.zeros(n_cl, dtype=np.int64)
    cl_neg_tot = np.zeros(n_cl, dtype=np.int64)
    cl_neg_hit = np.zeros(n_cl, dtype=np.int64)

    for i, recs in enumerate(cl_list):
        for r in recs:
            cl_pos_tot[i] += 1
            ps = float(r["pos_score"])
            if ps >= lo_thr and (hi_thr is None or ps < hi_thr):
                cl_pos_hit[i] += 1
            ns = r["neg_scores"]
            cl_neg_tot[i] += len(ns)
            cl_neg_hit[i] += sum(1 for v in ns if v >= lo_thr and (hi_thr is None or v < hi_thr))

    n_pos = int(cl_pos_tot.sum())
    kp = int(cl_pos_hit.sum())
    n_neg = int(cl_neg_tot.sum())
    kn = int(cl_neg_hit.sum())

    # Conservative Jeffreys (+0.5/+1.0) smoothing ONLY when kn == 0
    tpr = kp / n_pos if n_pos else 0.0
    fpr = kn / n_neg if n_neg else 0.0
    eff_tpr = (kp + 0.5) / (n_pos + 1.0) if kn == 0 else tpr
    eff_fpr = (kn + 0.5) / (n_neg + 1.0) if kn == 0 else fpr
    lr = eff_tpr / eff_fpr if eff_fpr > 0 else 0.0

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_cl, size=(n_boot, n_cl))
    b_ptot = cl_pos_tot[idx].sum(axis=1)
    b_phit = cl_pos_hit[idx].sum(axis=1)
    b_ntot = cl_neg_tot[idx].sum(axis=1)
    b_nhit = cl_neg_hit[idx].sum(axis=1)
    b_tpr = np.where(b_nhit == 0, (b_phit + 0.5) / (b_ptot + 1.0), b_phit / np.maximum(b_ptot, 1))
    b_fpr = np.where(b_nhit == 0, (b_nhit + 0.5) / (b_ntot + 1.0), b_nhit / np.maximum(b_ntot, 1))
    b_lr = b_tpr / np.maximum(b_fpr, 1e-12)
    lo95, hi95 = np.quantile(b_lr, [0.025, 0.975])
    lo95_one = float(np.quantile(b_lr, 0.05))

    return {
        "lo_thr": round(float(lo_thr), 4),
        "hi_thr": round(float(hi_thr), 4) if hi_thr is not None else None,
        "cluster_key": cluster_key,
        "n_clusters": n_cl,
        "n_pos": n_pos,
        "pos_hits": kp,
        "pos_frac": round(tpr, 4),
        "n_neg": n_neg,
        "neg_hits": kn,
        "neg_frac": round(fpr, 5),
        "interval_lr": round(float(lr), 3),
        "ci95": [round(float(lo95), 3), round(float(hi95), 3)],
        "lo95_onesided": round(lo95_one, 3),
    }


def calibrate_pp4_exclusive_intervals(
    fetus_records: list[dict[str, Any]],
    *,
    min_pos_hits: int = 15,
    min_neg_hits: int = 3,
    n_boot: int = 2000,
    seed: int = 2026,
    strict_cluster_lo95: bool = True,
) -> dict[str, Any]:
    """Recalibrate mutually exclusive PP4 tiers top-down with fetus-clustered 95% lower bounds (Reqs 06 & 07).

    Algorithm (prespecified, zero tuning to hit a desired tier count):
      1. `PP4_VeryStrong` is permanently disabled per Biesecker et al. (AJHG 2024) +5 locus cap.
      2. Starting from the highest active tier (`PP4_Strong` -> `PP4_Moderate` -> `PP4_Supporting`),
         search candidate cutoffs `t` strictly below the already-assigned upper bound `upper_thr`
         (so each tier's interval `[t, upper_thr)` is mutually exclusive of all higher tiers).
      3. Require:
           - `pos_hits >= min_pos_hits` independent positive fetuses in `[t, upper_thr)`
           - `neg_hits >= min_neg_hits` (or if `neg_hits < min_neg_hits`, still require Jeffreys-smoothed
             `lo95_onesided >= target_plr` and record low-negative-support warning)
           - Fetus-clustered one-sided 95% lower bound `lo95_onesided >= target_plr` (when `strict_cluster_lo95=True`).
      4. Select the lowest threshold (highest sensitivity) meeting all criteria. If NO threshold meets
         the criteria for a tier, WITHHOLD that tier (`None`) rather than relaxing the rule.
      5. Also compute the `below_lowest_tier` interval and gene-clustered sensitivity for every awarded tier.
    """
    pos_vals = np.array([float(r["pos_score"]) for r in fetus_records], dtype=np.float64)
    if len(pos_vals) == 0:
        return {"method": "exclusive_interval_cluster_bootstrap", "tiers": {t[0]: None for t in TAVTIGIAN_TIERS}}

    grid = np.unique(np.round(np.quantile(pos_vals, np.linspace(0.05, 0.96, 90)), 3))
    tiers_out: dict[str, dict[str, Any] | None] = {"PP4_VeryStrong": None}
    upper_thr: float | None = None
    withheld_reasons: dict[str, str] = {
        "PP4_VeryStrong": "Permanently disabled per Biesecker et al. (AJHG 2024) +5 PP1+PP4 locus cap."
    }

    for tier_name, pts, target_plr in ACTIVE_PP4_TIERS:
        best: dict[str, Any] | None = None
        cand_ts = [float(t) for t in grid if (upper_thr is None or float(t) < upper_thr - 1e-6)]
        for thr in cand_ts:
            st = cluster_bootstrap_interval_lr(
                fetus_records, thr, upper_thr, cluster_key="case_id", n_boot=n_boot, seed=seed
            )
            if st["pos_hits"] < min_pos_hits:
                continue
            metric = st["lo95_onesided"] if strict_cluster_lo95 else st["interval_lr"]
            if metric >= target_plr:
                # Also compute gene-clustered sensitivity & cumulative stats for complete reporting
                st_gene = cluster_bootstrap_interval_lr(
                    fetus_records, thr, upper_thr, cluster_key="gene_cluster", n_boot=n_boot, seed=seed
                )
                st_cum = cluster_bootstrap_interval_lr(
                    fetus_records, thr, None, cluster_key="case_id", n_boot=n_boot, seed=seed
                )
                best = {
                    "tier": tier_name,
                    "points": pts,
                    "target_plr": target_plr,
                    "threshold": st["lo_thr"],
                    "upper_threshold": st["hi_thr"],
                    "interval_lr": st["interval_lr"],
                    "interval_ci95": st["ci95"],
                    "interval_lo95_onesided": st["lo95_onesided"],
                    "gene_cluster_lo95_onesided": st_gene["lo95_onesided"],
                    "gene_cluster_ci95": st_gene["ci95"],
                    "pos_hits": st["pos_hits"],
                    "n_pos": st["n_pos"],
                    "neg_hits": st["neg_hits"],
                    "n_neg": st["n_neg"],
                    "low_neg_support_warning": st["neg_hits"] < min_neg_hits,
                    "cumulative_plr": st_cum["interval_lr"],
                    "cumulative_lo95_onesided": st_cum["lo95_onesided"],
                    "cumulative_pos_hits": st_cum["pos_hits"],
                    "cumulative_neg_hits": st_cum["neg_hits"],
                }
                break
        if best is not None:
            tiers_out[tier_name] = best
            upper_thr = best["threshold"]
        else:
            tiers_out[tier_name] = None
            withheld_reasons[tier_name] = (
                f"No exclusive interval achieved fetus-clustered lo95 >= {target_plr} "
                f"with >= {min_pos_hits} positive fetuses."
            )

    below_stat = (
        cluster_bootstrap_interval_lr(fetus_records, -1e9, upper_thr, cluster_key="case_id", n_boot=n_boot, seed=seed)
        if upper_thr is not None
        else cluster_bootstrap_interval_lr(fetus_records, -1e9, None, cluster_key="case_id", n_boot=n_boot, seed=seed)
    )

    return {
        "method": "exclusive_interval_cluster_bootstrap",
        "strict_cluster_lo95": strict_cluster_lo95,
        "min_pos_hits": min_pos_hits,
        "min_neg_hits": min_neg_hits,
        "n_boot": n_boot,
        "seed": seed,
        "n_fetuses": len(fetus_records),
        "n_neg_pairs": sum(len(r["neg_scores"]) for r in fetus_records),
        "tiers": tiers_out,
        "withheld_reasons": withheld_reasons,
        "below_lowest_awarded_tier": below_stat,
    }


def _pav_isotonic_increasing(y: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Pool Adjacent Violators (PAV) algorithm for non-decreasing weighted isotonic regression."""
    n = len(y)
    # Blocks stored as [sum_wy, sum_w, start_idx, end_idx]
    blocks: list[list[float]] = []
    for i in range(n):
        blocks.append([float(y[i] * w[i]), float(w[i]), i, i])
        while len(blocks) >= 2 and (blocks[-2][0] / blocks[-2][1]) > (blocks[-1][0] / blocks[-1][1]):
            b2 = blocks.pop()
            b1 = blocks[-1]
            b1[0] += b2[0]
            b1[1] += b2[1]
            b1[3] = b2[3]
    out = np.empty(n, dtype=np.float64)
    for swy, sw, s, e in blocks:
        out[int(s) : int(e) + 1] = swy / sw
    return out


def fit_monotone_local_lr(
    fetus_records: list[dict[str, Any]],
    *,
    eval_grid: np.ndarray | None = None,
    n_boot: int = 500,
    seed: int = 2026,
    laplace_eps: float = 1e-4,
) -> dict[str, Any]:
    """Monotone continuous local LR estimator via PAV isotonic regression + fetus-clustered bootstrap (Req 06).

    For sorted observations (score_i, y_i in {0,1}), fits monotone P(Y=1 | score) via PAV, then
    converts to local likelihood ratio via Bayes' rule:
        LR_local(s) = [p_hat(s) / (1 - p_hat(s))] * (N_neg / N_pos)
    Evaluates pointwise fetus-clustered one-sided 95% lower bounds on a grid to determine the
    lowest score where local LR_lo95 >= each Tavtigian target.
    """
    def _fit_one(recs: list[dict[str, Any]], grid: np.ndarray) -> np.ndarray:
        xs, ys = [], []
        n_pos = 0
        n_neg = 0
        for r in recs:
            xs.append(float(r["pos_score"]))
            ys.append(1.0)
            n_pos += 1
            for v in r["neg_scores"]:
                xs.append(float(v))
                ys.append(0.0)
                n_neg += 1
        x_arr = np.asarray(xs, dtype=np.float64)
        y_arr = np.asarray(ys, dtype=np.float64)
        order = np.argsort(x_arr, kind="mergesort")
        x_s, y_s = x_arr[order], y_arr[order]
        # Collapse exact ties
        ux, idx_start, counts = np.unique(x_s, return_index=True, return_counts=True)
        y_mean = np.add.reduceat(y_s, idx_start) / counts
        p_iso = _pav_isotonic_increasing(y_mean, counts.astype(np.float64))
        p_clip = np.clip(p_iso, laplace_eps, 1.0 - laplace_eps)
        lr_u = (p_clip / (1.0 - p_clip)) * (max(n_neg, 1) / max(n_pos, 1))
        # Step-function interpolation onto eval grid (left-continuous conservative lookup)
        pos_idx = np.clip(np.searchsorted(ux, grid, side="right") - 1, 0, len(ux) - 1)
        return lr_u[pos_idx]

    all_pos = np.array([float(r["pos_score"]) for r in fetus_records], dtype=np.float64)
    if eval_grid is None:
        eval_grid = np.unique(np.round(np.quantile(all_pos, np.linspace(0.05, 0.96, 60)), 3))

    point_lr = _fit_one(fetus_records, eval_grid)
    rng = np.random.default_rng(seed)
    n_f = len(fetus_records)
    boot_mat = np.empty((n_boot, len(eval_grid)), dtype=np.float64)
    for b in range(n_boot):
        idxs = rng.integers(0, n_f, size=n_f)
        boot_mat[b] = _fit_one([fetus_records[int(i)] for i in idxs], eval_grid)

    lo95_one = np.quantile(boot_mat, 0.05, axis=0)
    ci_lo = np.quantile(boot_mat, 0.025, axis=0)
    ci_hi = np.quantile(boot_mat, 0.975, axis=0)

    tier_cutoffs: dict[str, dict[str, Any] | None] = {"PP4_VeryStrong": None}
    for tier_name, pts, target_plr in ACTIVE_PP4_TIERS:
        hits = np.where(lo95_one >= target_plr)[0]
        if len(hits) > 0:
            i0 = int(hits[0])
            thr = float(eval_grid[i0])
            tier_cutoffs[tier_name] = {
                "tier": tier_name,
                "points": pts,
                "target_plr": target_plr,
                "threshold": round(thr, 4),
                "local_lr_at_threshold": round(float(point_lr[i0]), 3),
                "local_lr_lo95_onesided": round(float(lo95_one[i0]), 3),
                "local_lr_ci95": [round(float(ci_lo[i0]), 3), round(float(ci_hi[i0]), 3)],
                "pos_ge_threshold": int((all_pos >= thr).sum()),
            }
        else:
            tier_cutoffs[tier_name] = None

    return {
        "method": "pav_monotone_local_lr_cluster_bootstrap",
        "n_boot": n_boot,
        "seed": seed,
        "n_fetuses": n_f,
        "tier_cutoffs": tier_cutoffs,
        "curve_sample": [
            {
                "score": round(float(s), 4),
                "local_lr": round(float(lr), 3),
                "lo95_onesided": round(float(l1), 3),
            }
            for s, lr, l1 in zip(eval_grid[::3], point_lr[::3], lo95_one[::3])
        ],
    }


def log_sum_exp(values: Iterable[float]) -> float:
    z = np.fromiter(values, dtype=np.float64)
    top = float(z.max())
    return top + math.log(float(np.exp(z - top).sum()))


def relative_fit(gene_score: float, panel_scores: dict[str, float], gene: str) -> float:
    """How well the findings fit this gene compared with every gene on the fetal panel.

    The natural log of the gene's share of the summed exp(score). A gene that is not on the panel is added to it.
    """
    others = [v for g, v in panel_scores.items() if g != gene]
    return gene_score - log_sum_exp([*others, gene_score])


def _assign_relative_level(score: float, calibration: dict) -> dict[str, Any]:
    out: dict[str, Any] = {"score": round(float(score), 4), "calibration_method": calibration["method"]}
    for level in RELATIVE_PP4_LEVELS:
        entry = calibration["tiers"].get(level["level"])
        if entry is None or score < float(entry["threshold"]):
            continue
        points = f"{entry['points']} point" + ("s" if entry["points"] != 1 else "")
        return {
            **out, "pp4_tier": level["level"], "pp4_points": int(entry["points"]), "evidence_status": "research_calibrated_tier",
            "status_reason": (
                f"Relative fit {score:.2f}, cutoff {entry['threshold']:.2f}. Against other fetal disease genes in the fitting "
                f"studies the likelihood ratio was {entry['interval_lr']:.1f} (lower bound {entry['interval_lo95_onesided']:.1f}). "
                f"It gives {points}, fewer than that ratio alone would allow, because ratios fell on later fetuses."),
            "cutoff_used": entry["threshold"], "upper_cutoff": entry.get("upper_threshold"),
            "calibration_interval_lr": entry["interval_lr"], "calibration_interval_lo95": entry["interval_lo95_onesided"],
            "calibration_plr": entry["interval_lr"], "calibration_plr_lo95": entry["interval_lo95_onesided"],
            "target_plr": level["points_lr"],
        }
    return {
        **out, "pp4_tier": "PP4_NotMet", "pp4_points": 0, "evidence_status": "evidence_not_met",
        "status_reason": "The findings do not fit this gene clearly better than other fetal disease genes.",
        "cutoff_used": None, "calibration_interval_lr": None, "calibration_interval_lo95": None,
        "calibration_plr": None, "calibration_plr_lo95": None, "target_plr": RELATIVE_PP4_LEVELS[-1]["points_lr"],
    }


def assign_pp4_tier(score: float, calibration: dict | None) -> dict[str, Any]:
    """Assign calibrated Bayesian PP4 tier from an exclusive-interval calibration object.

    Distinguishes:
      - `withheld_uncalibrated` (no valid exclusive-interval calibration loaded)
      - `research_calibrated_tier` (score falls in an interval with verified exclusive LR lower bound)
      - `evidence_not_met` (score below all calibrated tiers)
    `PP4_VeryStrong` is NEVER assigned.
    """
    if not calibration or not calibration.get("tiers"):
        return {
            "pp4_tier": "PP4_Withheld_Uncalibrated",
            "pp4_points": 0,
            "evidence_status": "withheld_uncalibrated",
            "status_reason": "No validated exclusive-interval PP4 calibration is loaded for this engine configuration.",
            "score": round(float(score), 4),
            "cutoff_used": None,
            "calibration_interval_lr": None,
            "calibration_interval_lo95": None,
            "calibration_method": None,
        }

    method = calibration.get("method", "unknown")
    # Refuse to award clinical/research points from the deprecated cumulative-PLR calibration!
    if method == "legacy_cumulative_iid_bootstrap" or "exclusive_interval" not in method:
        return {
            "pp4_tier": "PP4_Withheld_Uncalibrated",
            "pp4_points": 0,
            "evidence_status": "withheld_uncalibrated",
            "status_reason": (
                "Loaded calibration uses the deprecated cumulative-PLR method (invalid for exclusive tiers). "
                "Recalibration with exclusive-interval cluster-bootstrapped LRs is required."
            ),
            "score": round(float(score), 4),
            "cutoff_used": None,
            "calibration_interval_lr": None,
            "calibration_interval_lo95": None,
            "calibration_method": method,
        }

    if method == RELATIVE_METHOD:
        return _assign_relative_level(score, calibration)

    tiers = calibration["tiers"]
    for tier_name, pts, target_plr in ACTIVE_PP4_TIERS:
        entry = tiers.get(tier_name)
        if entry is not None and score >= float(entry["threshold"]):
            return {
                "pp4_tier": tier_name,
                "pp4_points": pts,
                "evidence_status": "research_calibrated_tier",
                "status_reason": (
                    f"Score {score:.3f} falls in exclusive calibrated interval "
                    f"[{entry['threshold']:.3f}, {entry.get('upper_threshold') or 'inf'}) "
                    f"(development interval LR={entry['interval_lr']}, cluster lo95={entry['interval_lo95_onesided']} >= {target_plr})."
                ),
                "score": round(float(score), 4),
                "cutoff_used": entry["threshold"],
                "upper_cutoff": entry.get("upper_threshold"),
                "calibration_interval_lr": entry["interval_lr"],
                "calibration_interval_lo95": entry["interval_lo95_onesided"],
                "calibration_plr": entry["interval_lr"],
                "calibration_plr_lo95": entry["interval_lo95_onesided"],
                "target_plr": target_plr,
                "calibration_method": method,
            }

    return {
        "pp4_tier": "PP4_NotMet",
        "pp4_points": 0,
        "evidence_status": "evidence_not_met",
        "status_reason": "Pure phenotype score did not reach any calibrated exclusive PP4 tier.",
        "score": round(float(score), 4),
        "cutoff_used": None,
        "calibration_interval_lr": None,
        "calibration_interval_lo95": None,
        "calibration_plr": None,
        "calibration_plr_lo95": None,
        "target_plr": 2.08,
        "calibration_method": method,
    }


def assess_variant_pp4(engine: FetalIntelEngine, calibration: dict | None,
                       present: list[str], gene: str,
                       absent: list[str] = (), uncertain: list[str] = (),
                       ga_weeks: float | None = None,
                       cardiac_protocol: str | None = None,
                       existing_non_pp4_points: int | None = None,
                       pp1_points: int | None = None,
                       other_non_pp1_pp4_points: int | None = None,
                       acmg_codes_raw: str | None = None) -> dict:
    """Legacy v1 single-gene PP4 evaluation helper (request-scoped, no shared state mutation)."""
    res = engine.rank_candidates(
        present, absent, uncertain,
        candidate_genes=[gene.strip().upper()],
        ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
        top_k=1, include_details=True,
        use_fetal_prior=False,
    )
    card = res["candidates"][0]
    pure_lr = float(card["log10_lr_catalog"]) + float(card["log10_lr_fetal"])
    pp4 = assign_pp4_tier(pure_lr, calibration)
    locus = compute_locus_accounting(
        pp4_points=pp4["pp4_points"],
        pp4_tier=pp4["pp4_tier"],
        pp4_evidence_status=pp4["evidence_status"],
        other_non_pp1_pp4_points=other_non_pp1_pp4_points,
        pp1_points=pp1_points,
        existing_non_pp4_points=existing_non_pp4_points,
        acmg_codes_raw=acmg_codes_raw,
        research_use_only=True,
    )
    return {
        "research_use_only": True,
        "clinical_use_allowed": False,
        "gene": card["gene"],
        "mode": res["mode"],
        "omim_free": res["omim_free"],
        "pure_phenotype_log10_lr": round(pure_lr, 4),
        "log10_lr_catalog": card["log10_lr_catalog"],
        "log10_lr_fetal": card["log10_lr_fetal"],
        "pp4": pp4,
        "locus_accounting": locus,
        "fetal_cohort_cases": card["fetal_cohort_cases"],
        "fetal_cohort_studies": card["fetal_cohort_studies"],
        "matched_findings": card["matched_findings"],
        "unseen_expected_features": card["unseen_expected_features"],
        "targeted_scan_cues": card["targeted_scan_cues"],
        "validity": card["validity"],
        "advisory_note": (
            "Research use only. Not clinically validated for patient care or VUS reclassification."
        ),
    }
