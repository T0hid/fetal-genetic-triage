"""Test suggestion. Prototype rules with configurable thresholds; every output
carries its reasons. Thresholds are placeholders for clinical review, not
validated cut-offs. The clinician makes the decision.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .calibrate import Calibrated
from .score import ScoreResult


@dataclass
class Thresholds:
    exome: float = 0.10       # calibrated P(monogenic) at or above which trio sequencing is suggested
    consider: float = 0.05    # between consider and exome: MDT review
    panel_share: float = 0.6  # top-10 driver share needed to call a focused differential
    panel_groups: tuple[str, ...] = ("Skeletal",)


@dataclass
class Recommendation:
    test: str                 # microarray only | trio exome | trio genome | targeted panel
    reasons: list[str] = field(default_factory=list)
    caveats: list[str] = field(default_factory=list)
    panel_genes: list[str] = field(default_factory=list)


def recommend(score: ScoreResult, cal: Calibrated, cma_done: bool = False,
              th: Thresholds = Thresholds()) -> Recommendation:
    p, lo, hi = cal.probability, cal.low, cal.high
    pr = f"{p:.0%} (95% range {lo:.0%} to {hi:.0%})"
    caveats = ["Decision support only. The treating clinician and genetics team decide.",
               "Chromosomal microarray remains first line where not already done."]
    if score.nongenetic_pattern:
        return Recommendation("microarray only", [
            f"Profile matches a low-yield pattern: {score.nongenetic_pattern}.",
            f"Calibrated monogenic likelihood {pr}."], caveats)
    if p < th.consider:
        return Recommendation("microarray only", [
            f"Calibrated monogenic likelihood {pr} is below {th.consider:.0%}."], caveats)
    gy = (f"published exome yield {cal.group_yield:.0%}" if cal.group_yield_significant else
          f"published exome yield not distinguishable from zero, p = {cal.group_p}")
    reasons = [f"Calibrated monogenic likelihood {pr}.",
               f"Phenotype group: {cal.group} ({gy})."]
    if score.n_systems > 1:
        reasons.append(f"{score.n_systems} organ systems involved: {', '.join(score.systems)}.")
    if p < th.exome:
        return Recommendation("microarray only", reasons + [
            f"Below {th.exome:.0%}: consider trio exome after multidisciplinary review "
            "if CMA is normal or new findings appear."], caveats)
    share = sum(d.share for d in score.drivers[:10])
    if cal.group in th.panel_groups and score.n_systems <= 1 and share >= th.panel_share:
        genes = sorted({g for d in score.drivers[:10] for g in d.genes})
        return Recommendation("targeted panel", reasons + [
            f"Focused differential: top conditions explain {share:.0%} of the phenotype fit.",
            "A phenotype-specific panel (or a virtual panel on exome data) fits this group."],
            caveats + ["Panel genes listed are the main drivers only, not a complete panel."], genes)
    if not cma_done:
        return Recommendation("trio genome", reasons + [
            "CMA not yet reported: trio genome detects copy number and sequence variants in one test.",
            "If genome is unavailable, run CMA then trio exome."], caveats)
    return Recommendation("trio exome", reasons + [
        "CMA normal and the differential is broad, so a trio exome fits better than a panel."], caveats)
