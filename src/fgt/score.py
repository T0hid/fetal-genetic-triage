"""Part B: monogenic likelihood score.

For a fetal HPO profile we compute, for every catalogued monogenic disease D, a
likelihood ratio LR_D = P(profile | D) / P(profile | catalogue background), in the
spirit of LIRICAL (Robinson et al. 2020, doi:10.1016/j.ajhg.2020.06.021):
- present term q: P(q|D) = sensitivity * frequency of q (or a descendant) in D; if D
  only has an informative ancestor of q, a share of that ancestor's frequency;
  small floor otherwise.
- absent term q: P(not seen | D) = 1 - sensitivity * frequency.
- background: prior-weighted mean of the same probabilities over the catalogue, so
  one isolated finding gives fit = 0 and fit grows when findings co-occur in
  the same diseases (a syndromic pattern).

The raw score combines
  fit         = log10( sum_D prior_D * LR_D )   how well catalogued Mendelian
                                                 disease explains the pattern
  specificity = mean 'hallmark' of present terms: how consistently Mendelian
                diseases that feature q show it (mean frequency, shrunk)
  systems     = number of organ systems involved (multisystem bonus)
  non-genetic = penalty when the whole profile matches a known low-yield pattern.
Weights are fixed constants below (set by hand, see README "Limitations").
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from .annotations import prior_weight
from .kb import KB, load_resource

EPS = 0.005            # floor for P(q | D) when D does not feature q

# Section 13. Prenatal detection sensitivity is no longer one constant. It is looked up per finding
# from resources/prenatal_detection_sensitivity.json: specific anomaly, then organ system, then the
# strategy default, keyed on the gestational age of the scan.
#
# Where this matters, and where it does not. In _log_lr_present the sensitivity multiplies P(q|D)
# for every disease equally, and the background is the prior-weighted mean of the same quantity, so
# it cancels exactly and cannot change a present-term likelihood ratio. It does not cancel in
# _log_lr_absent, where the probability of not seeing a feature is 1 - sensitivity * frequency. So
# the lookup is applied there, and _p_present keeps a constant, which is numerically identical.
PRESENT_SENSITIVITY = 0.7   # cancels in the LR; kept so _p_present stays on its original scale
FALLBACK_SENSITIVITY = 0.7  # used only if the resource has no entry at all for a finding
LOG_CLIP = 2.5         # per-term clip on log10 LR
UNCERTAIN_WEIGHT = 0.5

HALLMARK_PSEUDO = 5
HALLMARK_SCALE = 0.1  # 0.1 frequency units -> 1 score unit

# No single condition may supply more than this share of the fit that moves the likelihood. One
# rare condition that happens to list every finding could otherwise carry the estimate alone (audited
# case: 98% of the fit from one condition, estimate 25% to 43%). Placeholder for clinical review; see
# docs/scientific_update_2026-12.md for what other values do. It does not change any ranking.
DOMINANCE_CAP = 0.5

W_FIT = 0.5
W_SPEC = 1.0
W_SYSTEMS = 0.6
W_NONGENETIC = -2.0


# Groups for findings that are all soft markers (yields in resources/test_pathway_evidence.json)
ONE_SOFT_MARKER, SOFT_MARKERS = "Isolated soft marker", "Several soft markers"
SHORT_BONE_ONLY = "Short femur or humerus only"
SOFT_GROUPS = (ONE_SOFT_MARKER, SOFT_MARKERS, SHORT_BONE_ONLY)


@dataclass
class Driver:
    disease_id: str
    name: str
    genes: list[str]
    share: float           # share of the Mendelian fit explained by this disease
    log10_lr: float
    matched: list[str]     # present query terms this disease features


@dataclass
class GeneHit:
    gene: str
    share: float           # posterior share of the gene: sum over its diseases of
                           # disease share / number of genes linked to that disease
    disease_id: str
    disease_name: str      # disease contributing most to the gene's share
    log10_lr: float


@dataclass
class PanelGene:
    gene: str
    tier: int              # 1 = best phenotype fit (top PANEL_TIER1), 2 = other phenotype-matched genes
    share: float           # gene posterior share, as in GeneHit
    disease_id: str        # best-fitting matched disease for this gene
    disease_name: str
    n_matched: int         # present findings featured by that disease
    inheritance: list[str] # modes over the gene's matched diseases (HPO 'I' annotations)


PANEL_TIER1 = 25
PANEL_MAX = 500


@dataclass
class ScoreResult:
    raw: float
    fit: float
    specificity: float
    n_systems: int
    systems: list[str]
    isolated: bool
    nongenetic_pattern: str | None
    group: str
    drivers: list[Driver] = field(default_factory=list)
    components: dict = field(default_factory=dict)
    gene_ranking: list[GeneHit] = field(default_factory=list, repr=False)
    virtual_panel: list[PanelGene] = field(default_factory=list, repr=False)
    panel_rule: str = ""
    inheritance_share: dict = field(default_factory=dict)
    gene_rank_reliability: dict = field(default_factory=dict)
    dominance: dict = field(default_factory=dict)      # was the fit limited because one condition dominates
    evidence_cap: dict | None = None                   # measured yield ceiling for an isolated marker


# Prior multipliers, chosen on the training half of the phenopacket-store cases
# (validation/tune_prior.py); see README.
ONSET_FACTOR = {("ORPHA",): 1.0, ("ORPHA", "OMIM"): 2.0}  # per onset level (2 antenatal, 1 congenital/neonatal)
GENE_FACTOR = 1.0    # disease has an Orphanet-assessed causal gene


# How well the gene ranking does, by how many present findings the case carries. Measured on the
# 107 prenatal-onset cases of phenopacket-store 0.1.19 with sources ORPHA+OMIM, a pool of 4,559
# genes, by validation/run_validation.py (test 2, by_n_present); rerun it to refresh these.
# The ranking is only as good as the number of independent findings the report gives it, so the
# tool states which of these rows the case falls in instead of returning a list of equal-looking
# confidence whatever it was given.
# Measured without fetal_phenotype_frequencies.json. With it the figures rise a little, but only through
# Noonan syndrome cases, so the lower figures are kept (docs/scientific_update_2026-12.md).
GENE_RANK_RELIABILITY = {
    1:  {"tier": "low", "n_cases": 81, "top5": 0.074, "top10": 0.086, "median_rank": 78},
    2:  {"tier": "moderate", "n_cases": 18, "top5": 0.333, "top10": 0.333, "median_rank": 20},
    3:  {"tier": "usable", "n_cases": 8, "top5": 0.875, "top10": 0.875, "median_rank": 3},
}
GENE_RANK_NOTE = {
    "low": ("One present finding. On cases with one finding the causal gene reached the top 5 in "
            "7.4% of 81 cases and the median rank was 78 of 4,559. Treat the ranking as a reading "
            "aid only and do not narrow the analysis to it. More findings, or findings recorded at "
            "a more specific level, are what would change this."),
    "moderate": ("Two present findings. The causal gene reached the top 5 in 33.3% of 18 cases and "
                 "the median rank was 20 of 4,559. Use the ranking to prioritise, not to exclude."),
    "usable": ("Three or more present findings. The causal gene reached the top 5 in 7 of 8 such "
               "cases and the median rank was 3 of 4,559. The interval on 8 cases is wide (about "
               "47% to 99%), so the figure is indicative."),
}


def gene_rank_reliability(n_present: int) -> dict:
    """What the gene ranking is worth for a case with this many present findings."""
    row = GENE_RANK_RELIABILITY[1 if n_present <= 1 else (2 if n_present == 2 else 3)]
    return {"n_present": n_present, **row, "note": GENE_RANK_NOTE[row["tier"]],
            "gene_pool": 4559,
            "source": "validation/run_validation.py, phenopacket-store 0.1.19, ORPHA+OMIM"}


import re as _re

# Section 14. Which cardiac views the report says were obtained. Read from the report text, which the
# extractor already reads; the extraction pipeline itself is not changed. Silence is not evidence:
# a report that never mentions the heart views returns None, which applies no modifier. It is not
# read as Karim's "no formal protocol" tier, because that tier is a measured study property and not
# something a silent report can establish.
_CARDIAC_VIEWS = {
    "four_chamber": (r"four[\s-]?chamber",),
    "outflow": (r"outflow[\s-]?tract", r"\bLVOT\b", r"\bRVOT\b", r"three[\s-]?vessel"),
    "doppler": (r"colou?r[\s-]?flow", r"colou?r[\s-]?doppler", r"\bCFM\b"),
}


def detect_cardiac_protocol(text: str) -> str | None:
    """Karim 2022 Table 2 tier implied by the report text, or None when it does not say."""
    if not text:
        return None
    seen = {k: any(_re.search(p, text, _re.I) for p in pats) for k, pats in _CARDIAC_VIEWS.items()}
    if not seen["four_chamber"]:
        return None
    if seen["outflow"] and seen["doppler"]:
        return "four_chamber_outflow_doppler"
    if seen["outflow"]:
        return "four_chamber_outflow"
    if seen["doppler"]:
        return "four_chamber_doppler"
    return "four_chamber"


class Scorer:
    def __init__(self, kb: KB, onset_factor: float | None = None, gene_factor: float | None = None,
                 gene_agg: str = "split", prior_exponent: float | None = None,
                 dominance_cap: float | None = None):
        """prior_exponent is the compression applied to prevalence in the disease prior. It is a
        hyperparameter, fitted by validation/tune_prior.py, and it lives here rather than in the
        knowledge base so that changing it costs nothing: the KB and its cache are untouched."""
        self.kb = kb
        self.dominance_cap = DOMINANCE_CAP if dominance_cap is None else dominance_cap
        self.gene_agg = gene_agg  # "split": disease share divided over its genes; "max": best disease
        self.ids = list(kb.diseases)
        of = ONSET_FACTOR.get(tuple(kb.sources), 1.0) if onset_factor is None else onset_factor
        gf = GENE_FACTOR if gene_factor is None else gene_factor
        self.prior_exponent = prior_exponent
        # Unnormalised prevalence prior, formerly built once inside build_kb. Used both for the
        # mixture weights below and for the background term in _background.
        self.prior = {d: prior_weight(kb.diseases[d], exponent=prior_exponent) for d in self.ids}
        self._prior_min = min(self.prior.values())
        self._prior_sum = sum(self.prior.values())
        self._bg_cache: dict[str, float] = {}
        w = {d: self.prior[d] * of ** kb.diseases[d].onset_level
             * (gf if kb.diseases[d].genes & kb.assessed_genes else 1.0) for d in self.ids}
        tot = sum(w.values())
        self.pi = {d: w[d] / tot for d in self.ids}
        allf = [f for d in kb.diseases.values() for f in d.annotations.values()]
        self.global_mean_freq = sum(allf) / len(allf)
        self._hallmark: dict[str, float] = {}
        self._lr_cache: dict[str, dict[str, float]] = {}
        ns = load_resource("nonspecific_findings.json")["labels"]
        self.nonspecific = frozenset(kb.ont.id_for_label(x) for x in ns)
        # Section 13 lookup tables. Anomaly labels are resolved to HPO ids and expanded over their
        # descendants, so a more specific finding inherits its anomaly's measured sensitivity. Where
        # two anomalies both cover a term, the more specific one (fewer descendants) wins. A label
        # the ontology does not carry is skipped rather than guessed at.
        self._sens = load_resource("prenatal_detection_sensitivity.json")
        self._sens_cache: dict[tuple, float] = {}
        self._absent_cache: dict[tuple, dict[str, float]] = {}
        self._sens_term: dict[str, str] = {}
        self.sensitivity_unresolved: list[str] = []
        spans: list[tuple[int, str, set[str]]] = []
        for _label in self._sens.get("anomalies", {}):
            try:
                _hid = kb.ont.id_for_label(_label)
            except KeyError:
                self.sensitivity_unresolved.append(_label)
                continue
            _desc = kb.ont.descendants(_hid)
            spans.append((len(_desc), _label, _desc))
        for _n, _label, _desc in sorted(spans, key=lambda x: -x[0]):  # specific entries overwrite broad
            for _t in _desc:
                self._sens_term[_t] = _label

    def hallmark(self, q: str) -> float:
        """How consistently catalogued Mendelian diseases show q when they feature it:
        mean frequency over featuring diseases, shrunk toward the catalogue mean
        (HALLMARK_PSEUDO pseudo-diseases). Max over bridged forms of q."""
        if q not in self._hallmark and any(self.kb.ont.is_a(q, r) for r in self.nonspecific):
            self._hallmark[q] = self.global_mean_freq
        if q not in self._hallmark:
            best = 0.0
            for t in self._expand(q):
                fs = list(self.kb.prop_freq(t).values())
                v = (sum(fs) + HALLMARK_PSEUDO * self.global_mean_freq) / (len(fs) + HALLMARK_PSEUDO)
                best = max(best, v)
            self._hallmark[q] = best
        return self._hallmark[q]

    # ---- per-term likelihoods -------------------------------------------
    def _expand(self, q: str) -> list[str]:
        return [q, *self.kb.bridges.get(q, [])]

    def _background(self, hpo: str) -> float:
        """Prior-weighted mean frequency of `hpo` across catalogued diseases (smoothed).

        Was KB.background. It moved here with the prior, because it is weighted by the prior and
        the prior is now a Scorer parameter. The arithmetic is unchanged.
        """
        if hpo not in self._bg_cache:
            pf = self.kb.prop_freq(hpo)
            num = sum(self.prior[d] * f for d, f in pf.items())
            self._bg_cache[hpo] = (num + 0.5 * self._prior_min) / (self._prior_sum + 1.0)
        return self._bg_cache[hpo]

    def _p_present(self, t: str) -> dict[str, float]:
        """P(t observed | D) for every disease: direct frequency, else a share of an
        informative ancestor's frequency, else the EPS floor (times sensitivity)."""
        kb = self.kb
        pf = kb.prop_freq(t)
        bg_t = self._background(t)
        partial: dict[str, float] = {}
        for a in kb.ont.ancestors(t, include_self=False):
            if a in kb.visible_roots or not kb.ont.is_phenotype(a):
                continue
            bga = self._background(a)
            if bga > 0.2:
                continue
            share = bg_t / bga
            for d, f in kb.prop_freq(a).items():
                v = f * share
                if v > partial.get(d, 0.0):
                    partial[d] = v
        return {d: PRESENT_SENSITIVITY * max(pf.get(d, 0.0), partial.get(d, 0.0), EPS) for d in self.ids}

    def _log_lr_present(self, q: str) -> dict[str, float]:
        """log10 LR for every disease for a present term (max over bridged forms).
        The background is the prior-weighted mean of the same probabilities, so a
        single finding has a mixture LR of exactly 1: 'fit' measures coherence."""
        if q in self._lr_cache:
            return self._lr_cache[q]
        p = {d: 0.0 for d in self.ids}
        for t in self._expand(q):
            for d, v in self._p_present(t).items():
                if v > p[d]:
                    p[d] = v
        bg = sum(self.pi[d] * p[d] for d in self.ids)
        out = {d: max(-LOG_CLIP, min(LOG_CLIP, math.log10(p[d] / bg))) for d in self.ids}
        self._lr_cache[q] = out
        return out

    # ---- sections 13 and 14: how well the scan actually sees a finding ----
    def strategy_for(self, ga_weeks: float | None, first_trimester_scan: bool = False) -> str:
        """Which Cochrane screening strategy the scan corresponds to."""
        if first_trimester_scan and ga_weeks is not None and ga_weeks >= 14:
            return "first_plus_second"
        if ga_weeks is not None and ga_weeks < 14:
            return "first_trimester"
        return "second_trimester"   # also the documented choice when gestation is unknown

    def _entry_value(self, entry: dict | None) -> float | None:
        """A sensitivity from a resource entry. A range is never averaged: the lower bound is used,
        because a lower sensitivity means a normal scan excludes less, which is conservative."""
        if not entry:
            return None
        if entry.get("sens") is not None:
            return float(entry["sens"])
        rng = entry.get("range")
        return float(rng[0]) if rng else None

    def cardiac_modifier(self, tier: str | None) -> float | None:
        """Section 14. Scale Cochrane's population cardiac figure by the imaging protocol actually
        used, from Karim 2022 Table 2. Karim is a modifier and not a replacement, because its own
        authors report that the studies were performed in centres of excellence by small groups of
        highly experienced experts, so its absolute rates run higher than routine practice."""
        cp = self._sens.get("cardiac_protocol") or {}
        t = (cp.get("tiers") or {}).get(tier or "")
        if not t:
            return None
        base = cp["cochrane_base"]["sens"]
        ref = cp["karim_reference"]["sens"]
        return min(1.0, base * (t["sens"] / ref))

    def sensitivity_for(self, q: str, strategy: str, cardiac_tier: str | None = None) -> float:
        """Lookup order: specific anomaly, then organ system, then the strategy default."""
        key = (q, strategy, cardiac_tier)
        if key in self._sens_cache:
            return self._sens_cache[key]
        group = self.kb.group_of(q)
        val = None
        if group == "Cardiac" and strategy == "first_trimester":
            val = self.cardiac_modifier(cardiac_tier)
        if val is None:
            label = self._sens_term.get(q)
            if label is not None:
                val = self._entry_value(self._sens["anomalies"][label].get(strategy))
        if val is None and group is not None:
            g = self._sens["organ_systems"].get(group)
            if g is not None:
                val = self._entry_value(g.get(strategy))
        if val is None:
            st = self._sens["strategies"].get(strategy) or {}
            val = self._entry_value(st.get("overall"))
        if val is None:
            val = FALLBACK_SENSITIVITY
        self._sens_cache[key] = val
        return val

    def _log_lr_absent(self, q: str, strategy: str = "second_trimester",
                       cardiac_tier: str | None = None) -> dict[str, float]:
        key = (q, strategy, cardiac_tier)
        if key in self._absent_cache:
            return self._absent_cache[key]
        sens = self.sensitivity_for(q, strategy, cardiac_tier)
        pf = self.kb.prop_freq(q)
        p = {d: 1 - sens * (0.0 if q in self.kb.diseases[d].excluded else pf.get(d, 0.0))
             for d in self.ids}
        bg = sum(self.pi[d] * p[d] for d in self.ids)
        out = {d: max(-LOG_CLIP, math.log10(max(p[d], 1e-3) / bg)) for d in self.ids}
        self._absent_cache[key] = out
        return out

    # ---- systems and patterns -------------------------------------------
    def systems(self, present: list[str], very_short_bone: bool = False) -> tuple[list[str], str]:
        """Body systems and phenotype group. Soft markers never count as a system: alone or together they get a
        group of their own, with its own published yields. Two exceptions: isolated mild ventriculomegaly has
        its own evidence among the brain findings, and a femur or humerus under the 1st centile
        (very_short_bone) counts as a skeletal finding."""
        kb = self.kb
        soft = [q for q in present if q in kb.minor_markers and not (very_short_bone and q in kb.short_long_bone)]
        rest = [q for q in present if q not in soft]
        if soft and not rest:
            mild = kb.ont.id_for_label("Mild fetal ventriculomegaly")
            if all(kb.ont.is_a(q, mild) for q in soft):
                return ["CNS"], "CNS"
            if any(q in kb.short_long_bone for q in soft):
                return [], SHORT_BONE_ONLY
            return [], ONE_SOFT_MARKER if len(set(soft)) == 1 else SOFT_MARKERS
        groups = {kb.group_of(q) for q in rest} - {None}
        # increased NT only defines the group when it is the only finding
        if "Neuromuscular/FADS" in groups and "Skeletal" in groups:
            skel = [q for q in present if self.kb.group_of(q) == "Skeletal"]
            if all(self.kb.ont.ancestors(q) & self.kb.fads_absorbs for q in skel):
                groups = groups - {"Skeletal"}  # contractures/talipes are part of FADS
        if "Isolated increased NT" in groups and len(groups) > 1:
            groups = groups - {"Isolated increased NT"}
        if not groups:
            return [], "Unclassified"
        if len(groups) == 1:
            return sorted(groups), next(iter(groups))
        return sorted(groups), "Multisystem"

    def nongenetic(self, present: list[str]) -> str | None:
        if not present:
            return None
        for p in self.kb.patterns:
            if all(any(self.kb.ont.is_a(q, t) for t in p["terms"]) for q in present):
                return p["name"]
        return None

    # ---- main ------------------------------------------------------------
    def _panel(self, present, total, matched, gshare) -> tuple[list[PanelGene], str]:
        """Phenotype-derived virtual gene panel. A disease qualifies when it features at
        least half of the present findings (at least one); its genes enter the panel.
        Genes are ordered by posterior share; the first PANEL_TIER1 form tier 1."""
        if not present:
            return [], "No present findings, so no panel."
        need = max(1, math.ceil(len(present) / 2))
        best: dict[str, tuple[float, str]] = {}
        modes: dict[str, set[str]] = {}
        for d, m in matched.items():
            dis = self.kb.diseases[d]
            if len(m) < need or not dis.genes or total[d] <= 0:
                continue
            for g in dis.genes:
                key = (len(m), total[d])
                if g not in best or key > best[g][0]:
                    best[g] = (key, d)
                modes.setdefault(g, set()).update(dis.inheritance)
        order = sorted(best, key=lambda g: (-gshare.get(g, 0.0), -best[g][0][1], g))
        n_all = len(order)
        order = order[:PANEL_MAX]
        out = [PanelGene(g, 1 if i < PANEL_TIER1 else 2, round(gshare.get(g, 0.0), 8), best[g][1],
                         self.kb.diseases[best[g][1]].name, best[g][0][0], sorted(modes[g]))
               for i, g in enumerate(order)]
        rule = (f"Genes of catalogued diseases that feature at least {need} of the {len(present)} present findings "
                f"({n_all} genes{'; first ' + str(PANEL_MAX) + ' kept' if n_all > PANEL_MAX else ''}), "
                f"ordered by phenotype fit; tier 1 is the top {PANEL_TIER1}.")
        return out, rule

    def score(self, present: list[str], absent: list[str] = (), uncertain: list[str] = (),
              n_drivers: int = 5, n_genes: int | None = 20,
              candidate_genes: list[str] | None = None, ga_weeks: float | None = None,
              cardiac_protocol: str | None = None, first_trimester_scan: bool = False,
              very_short_bone: bool = False) -> ScoreResult:
        """candidate_genes: optional gene symbols with candidate variants (e.g. from exome
        filtering). The gene ranking is then restricted to them, as phenotype-driven
        prioritisers do when a variant list is available. The likelihood is unchanged."""
        total = {d: 0.0 for d in self.ids}
        matched: dict[str, list[str]] = {d: [] for d in self.ids}
        for q in present:
            for d, v in self._log_lr_present(q).items():
                total[d] += v
                if v > 0:
                    matched[d].append(q)
        for q in uncertain:
            for d, v in self._log_lr_present(q).items():
                total[d] += UNCERTAIN_WEIGHT * v
        strategy = self.strategy_for(ga_weeks, first_trimester_scan)
        for q in absent:
            for d, v in self._log_lr_absent(q, strategy, cardiac_protocol).items():
                total[d] += v
        # prior-weighted mixture (log-sum-exp in base 10)
        mx = max(total.values()) if total else 0.0
        mix = sum(self.pi[d] * 10 ** (total[d] - mx) for d in self.ids)
        fit = mx + math.log10(mix) if mix > 0 else -10.0
        shares = {d: self.pi[d] * 10 ** (total[d] - mx) / mix for d in self.ids} if mix > 0 else {}
        top = sorted(shares, key=lambda d: -shares[d])[:n_drivers]
        # Limit one condition's part of the mixture to the cap: the others must supply the rest.
        # Never below the fit of an incoherent profile (0), and never above the uncapped fit.
        fit_full, cap = fit, self.dominance_cap
        top_share = max(shares.values(), default=0.0)
        if cap < 1 and top_share > cap:
            limited = fit + math.log10(max(1 - top_share, 1e-12) / (1 - cap))
            fit = max(min(fit, 0.0), limited)
        dominance = {"top_share": round(top_share, 4), "cap": cap, "limited": fit < fit_full - 1e-9,
                     "fit_before": round(fit_full, 3)}
        drivers = [Driver(d, self.kb.diseases[d].name, sorted(self.kb.diseases[d].genes),
                          round(shares[d], 6), round(total[d], 2),
                          [self.kb.ont.label(q) for q in matched[d]]) for d in top]

        # Gene posterior: a disease's share is split evenly over its linked genes (no
        # genotype data, so each listed gene is equally likely to be the cause). This
        # keeps a 50-gene group such as primary ciliary dyskinesia from producing 50
        # tied genes above a single-gene disease that fits equally well.
        gshare: dict[str, float] = {}
        gbest: dict[str, tuple[float, str]] = {}
        for d, v in shares.items():
            genes = self.kb.diseases[d].genes
            if not genes:
                continue
            part = v / len(genes) if self.gene_agg == "split" else v
            for g in genes:
                gshare[g] = gshare.get(g, 0.0) + part if self.gene_agg == "split" else max(gshare.get(g, 0.0), part)
                if g not in gbest or part > gbest[g][0]:
                    gbest[g] = (part, d)
        order = sorted(gshare, key=lambda g: (-gshare[g], g))
        if candidate_genes is not None:
            cand = {g.strip().upper() for g in candidate_genes if g.strip()}
            order = [g for g in order if g.upper() in cand]
        if n_genes is not None:
            order = order[:n_genes]
        gene_ranking = [GeneHit(g, round(gshare[g], 8), gbest[g][1], self.kb.diseases[gbest[g][1]].name,
                                round(total[gbest[g][1]], 3)) for g in order]

        panel, panel_rule = self._panel(present, total, matched, gshare)
        inh: dict[str, float] = {}
        for d, v in shares.items():
            modes = self.kb.diseases[d].inheritance or {"Not annotated"}
            for m in modes:
                inh[m] = inh.get(m, 0.0) + v / len(modes)
        inheritance_share = {m: round(v, 4) for m, v in sorted(inh.items(), key=lambda kv: -kv[1]) if v >= 0.005}

        # An uncertain term contributes partial LR evidence only. It cannot
        # define a group, trigger a pattern or count as an additional system.
        pos = list(present)
        spec = 0.0
        if pos:
            spec = sum(self.hallmark(q) - self.global_mean_freq for q in pos) / len(pos) / HALLMARK_SCALE
        systems, group = self.systems(pos, very_short_bone)
        ng = self.nongenetic(pos)
        n_sys = len(systems)
        raw = (W_FIT * fit + W_SPEC * spec + W_SYSTEMS * max(n_sys - 1, 0)
               + (W_NONGENETIC if ng else 0.0))
        pat = next((p for p in self.kb.patterns if p["name"] == ng), None)
        res = ScoreResult(
            dominance=dominance, evidence_cap=(pat or {}).get("evidence_cap"),
            raw=round(raw, 3), fit=round(fit, 3), specificity=round(spec, 3), n_systems=n_sys,
            systems=systems, isolated=n_sys <= 1, nongenetic_pattern=ng, group=group, drivers=drivers, gene_ranking=gene_ranking,
            virtual_panel=panel, panel_rule=panel_rule, inheritance_share=inheritance_share,
            gene_rank_reliability=gene_rank_reliability(len(list(present))),
            components={"fit": round(W_FIT * fit, 3), "specificity": round(W_SPEC * spec, 3),
                        "systems": round(W_SYSTEMS * max(n_sys - 1, 0), 3),
                        "non_genetic": W_NONGENETIC if ng else 0.0})
        res.posterior = shares  # plain attribute, so asdict() and the API leave it out
        return res
