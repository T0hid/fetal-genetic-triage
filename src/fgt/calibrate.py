"""Part C: coarse calibration to published yields (Mellis et al. 2022, Table 3,
doi:10.1002/pd.6115).

1. Each Mellis phenotype group gets a reference raw score: the mean raw score of
   typical profiles for that group (resources/mellis_typical_profiles.json).
2. A weighted logistic line is fitted across groups: logit(yield) ~ a + b * raw.
   Only the slope b is used.
3. For a case in group g:  logit(p) = logit(yield_g) + b * (raw - raw_ref_g).
   So the published group yield anchors the estimate and the phenotype score
   moves it up or down within the group.
4. Uncertainty: 2,000 draws of every group yield from its published 95% CI
   (normal on the logit scale), refitting b each time; we report the 2.5th and
   97.5th percentiles.

This is coarse: Mellis yields are incremental exome yields after normal CMA,
pooled over heterogeneous cohorts, and the slope is fitted on 13 points.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .kb import load_resource
from .score import SOFT_GROUPS, Scorer

PROFILES = Path(__file__).resolve().parent / "resources" / "mellis_typical_profiles.json"
UNCLASSIFIED = "Unclassified"
LO, HI = 0.005, 0.95  # clamp yields before logit (some published yields are 0%)


def _logit(p: float) -> float:
    p = min(max(p, LO), HI)
    return math.log(p / (1 - p))


def _expit(x: float) -> float:
    return 1 / (1 + math.exp(-x))


def _wls_slope(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
    xm, ym = np.average(x, weights=w), np.average(y, weights=w)
    den = np.sum(w * (x - xm) ** 2)
    return float(np.sum(w * (x - xm) * (y - ym)) / den) if den > 0 else 0.0


@dataclass
class Calibrated:
    probability: float
    low: float
    high: float
    group: str
    group_yield: float
    group_ci: tuple[float, float]
    note: str
    # Mellis 2022 Table 3 gives a p-value per group. Four groups are not significant, and their
    # point estimate must not be shown on its own. False means "not distinguishable from zero".
    group_yield_significant: bool = True
    group_p: str = ""
    shift_se: float = 0.0              # standard error of the phenotype shift (logit), from the fitted slope
    evidence_cap: dict | None = None   # set when a measured yield ceiling applies to this pattern
    fixed: bool = False                # a published rate used as it is, not moved by the phenotype score


class Calibrator:
    def __init__(self, scorer: Scorer, profiles_path: Path = PROFILES, n_draws: int = 2000, seed: int = 7,
                 phenotype_shift: bool = True):
        """phenotype_shift=False returns the published group yield alone (the simple lookup table that
        validation/cohort_eval.py compares the score with)."""
        self.phenotype_shift = phenotype_shift
        kb = scorer.kb
        self.groups = kb.mellis["groups"]
        unsel = kb.mellis["selected_vs_unselected"]["unselected"]
        self.groups = dict(self.groups)
        self.groups[UNCLASSIFIED] = {"n": 0, "yield": unsel[0], "ci": [unsel[1], unsel[2]]}
        profiles = json.loads(Path(profiles_path).read_text(encoding="utf-8"))["profiles"]
        self.ref: dict[str, float] = {}
        for g, plist in profiles.items():
            vals = [scorer.score([kb.ont.id_for_label(l) for l in p]).raw for p in plist]
            self.ref[g] = float(np.mean(vals))
        self.ref[UNCLASSIFIED] = float(np.mean(list(self.ref.values())))
        names = [g for g in profiles if g in kb.mellis["groups"]]
        x = np.array([self.ref[g] for g in names])
        w = np.array([max(kb.mellis["groups"][g]["n"], 1) for g in names], dtype=float)
        y = np.array([_logit(kb.mellis["groups"][g]["yield"]) for g in names])
        self.slope = max(_wls_slope(x, y, w), 0.0)
        # parametric bootstrap over published CIs
        rng = np.random.default_rng(seed)
        self.draw_yields: dict[str, np.ndarray] = {}
        for g, v in self.groups.items():
            lo, hi = max(v["ci"][0], LO), min(max(v["ci"][1], LO * 2), HI)
            mu, sd = _logit(v["yield"]), (_logit(hi) - _logit(lo)) / 3.92
            self.draw_yields[g] = rng.normal(mu, max(sd, 0.05), n_draws)
        ymat = np.array([self.draw_yields[g] for g in names])  # groups x draws
        self.draw_slopes = np.array([max(_wls_slope(x, ymat[:, i], w), 0.0) for i in range(n_draws)])
        self.names = names

    @staticmethod
    def _soft(group: str) -> Calibrated:
        """Soft markers alone: the published rate as it is. The score was fitted on structural anomalies, and
        Mellis 2022 has no soft-marker group to anchor it on."""
        from .pathway import _estimate
        ev = load_resource("test_pathway_evidence.json")
        e = _estimate(ev["groups"][group]["monogenic"][0], ev["sources"])
        x = round(e.value * e.n)
        note = (f"Published trio exome result for this group: a single-gene cause in {x} of {e.n} fetuses ({e.note}; "
                f"{e.cite.split(',')[0]} et al., doi:{e.doi}). The phenotype score is not used, because it was "
                "fitted on structural anomalies.")
        return Calibrated(round(e.value, 3), round(e.low, 3), round(e.high, 3), group, round(e.value, 3),
                          (round(e.low, 3), round(e.high, 3)), note, fixed=True)

    def calibrate(self, raw: float, group: str, evidence_cap: dict | None = None) -> Calibrated:
        if group in SOFT_GROUPS:
            return self._soft(group)
        g = group if group in self.groups else UNCLASSIFIED
        v = self.groups[g]
        delta = raw - self.ref[g] if self.phenotype_shift else 0.0
        p = _expit(_logit(v["yield"]) + self.slope * delta)
        draws = 1 / (1 + np.exp(-(self.draw_yields[g] + self.draw_slopes * delta)))
        lo, hi = np.percentile(draws, [2.5, 97.5])
        note = ("Coarse calibration to pooled incremental exome yields after normal CMA "
                "(Mellis 2022, Table 3). Not validated on patient data.")
        if g == UNCLASSIFIED:
            note += " No organ system recognised; anchored on the unselected-cohort yield (15%)."
        sig = bool(v.get("significant", True))
        gp = str(v.get("p", ""))
        if not sig:
            note += (f" The published incremental yield for {g} is not statistically distinguishable "
                     f"from zero (Mellis 2022 Table 3, p = {gp}, {v['n']} cases), so treat it as no "
                     "measurable added yield rather than as a point estimate.")
        if evidence_cap and p > evidence_cap["value"]:
            p, lo = evidence_cap["value"], min(lo, evidence_cap["ci"][0])
            hi = max(p, min(hi, evidence_cap["ci"][1]))
            note += " " + evidence_cap["note"]
        return Calibrated(round(p, 3), round(float(lo), 3), round(float(hi), 3), g,
                          v["yield"], tuple(v["ci"]), note, sig, gp,
                          round(float(np.std(self.draw_slopes)) * abs(delta), 4), evidence_cap)
