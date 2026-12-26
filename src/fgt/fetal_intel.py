"""Option 1: Prenatal Phenotype Intelligence & VUS Prioritisation Engine.

Drop-in lab/platform API layer that translates fetal ultrasound/MRI findings (with gestational
age, uncertainty, and scan-visibility limits) into:
  1. Gestational-age-aware candidate-gene / VUS phenotype-fit scores (Bayesian LR).
  2. Direct curated fetal cohort evidence & citations (advisory PP4 context).
  3. Gestational-age detectability audit of unseen expected features (Cochrane 2024 + Karim 2022).
  4. Gene-driven targeted reverse-phenotyping scan cues for candidate VUSs.
  5. Enriched GA4GH Phenopacket v2 (original prenatal HPO + bridged postnatal HPO terms).

Supports two clean commercial deployment modes:
  - Standalone OMIM-free mode: ORPHA + GenCC + PanelApp + Curated Fetal Cohort KB.
  - Platform plug-in mode: layers on top of a customer's existing ORPHA+OMIM engine.
"""
from __future__ import annotations

import math
import threading
from dataclasses import asdict, dataclass, field

import numpy as np

from .export import to_phenopacket
from .extract import Extraction, Finding
from .extract.rules import RuleExtractor
from .fetal_kb import FetalKB, GeneValidity, expand_prenatal_text
from .kb import KB, load_resource
from .score import LOG_CLIP, UNCERTAIN_WEIGHT, Scorer, detect_cardiac_protocol

# Empirical-Bayes shrinkage hyperparameters (conservative, fixed prior to holdout evaluation).
FETAL_ALPHA = 2.0        # pseudo-count shrinking gene fetal term rate toward fetal background
FETAL_BG_PSEUDO = 1.0    # Laplace smoothing on fetal cohort background rate
FETAL_LR_CLIP = 2.0      # per-term clip on log10 fetal cohort LR
CATALOG_WEIGHT = 1.0     # weight on catalogued disease log10 LR
FETAL_WEIGHT = 1.0       # weight on direct fetal cohort log10 LR

# Conservative log10 gene prior offsets (used ONLY when use_fetal_prior=True; ablated in benchmarks).
PRIOR_PANEL_GREEN = 0.25
PRIOR_PANEL_AMBER = 0.10
PRIOR_GENCC_DEF_STRONG = 0.12
PRIOR_COHORT_SCALE = 0.35  # scales log10(1 + n_cases), capped at ~0.5 for common fetal genes


@dataclass
class UnseenFeatureAudit:
    hpo_id: str
    label: str
    expected_freq: float
    source: str                 # fetal_cohort | catalog
    detection_sensitivity: float
    ga_min: int | None
    visibility_status: str      # not_yet_assessable | low_ultrasound_sensitivity | assessable_at_current_ga
    guidance: str


@dataclass
class ScanCue:
    structure: str
    hpo_id: str
    label: str
    expected_freq_in_gene: float
    detection_sensitivity: float
    ga_min: int | None
    assessable_now: bool
    reason: str


@dataclass
class CandidateCard:
    rank: int
    gene: str
    combined_log10_score: float
    log10_lr_catalog: float
    log10_lr_fetal: float
    log10_prior_fetal: float
    phenotype_fit_tier: str     # strong_fetal_fit | moderate_fetal_fit | weak_or_nonspecific | no_fetal_evidence
    best_catalog_disease: str | None
    best_catalog_disease_id: str | None
    fetal_cohort_cases: int
    fetal_cohort_studies: list[dict]
    matched_findings: list[dict]
    absent_findings_impact: list[dict]
    unseen_expected_features: list[dict]
    targeted_scan_cues: list[dict]
    validity: dict
    inheritance: list[str]


class FetalIntelEngine:
    """Prenatal phenotype-to-gene/VUS prioritisation and reverse-phenotyping engine."""

    def __init__(self, kb: KB, fetal_kb: FetalKB, scorer: Scorer | None = None,
                 use_fetal_kb: bool = True, use_fetal_prior: bool = True,
                 use_ga_sensitivity: bool = True):
        self.kb = kb
        self.fkb = fetal_kb
        self.sc = scorer or Scorer(kb)
        self.rules = RuleExtractor(kb)
        self.use_fetal_kb = use_fetal_kb
        self.use_fetal_prior = use_fetal_prior
        self.use_ga_sensitivity = use_ga_sensitivity

        # Map each gene symbol -> list of catalogued disease indices in `sc.ids`
        self._did_idx: dict[str, int] = {d: i for i, d in enumerate(self.sc.ids)}
        self._pi_list: list[float] = [float(self.sc.pi[d]) for d in self.sc.ids]
        self._gene_diseases: dict[str, list[str]] = {}
        self._gene_didx: dict[str, tuple[int, ...]] = {}
        for did, d in kb.diseases.items():
            for g in d.genes:
                self._gene_diseases.setdefault(g.upper(), []).append(did)
        for g, dids in self._gene_diseases.items():
            self._gene_didx[g] = tuple(self._did_idx[d] for d in dids)
        self._lr_vec_cache: dict[str, np.ndarray] = {}
        self._abs_vec_cache: dict[tuple, np.ndarray] = {}
        self._cache_lock = threading.Lock()

        # Complete OMIM-free + catalog gene universe
        self.all_genes: list[str] = sorted(
            set(self._gene_diseases) | set(fetal_kb.cohort_genes) | set(fetal_kb.panel_green_genes)
        )

        # Scan targets with gestational-age visibility floor (ga_min)
        raw_targets = load_resource("scan_targets.json")["targets"]
        self._scan_targets: list[tuple[str, list[str], int]] = []
        self._term_ga_min: dict[str, int] = {}
        for t in raw_targets:
            hids = [kb.ont.id_for_label(x) for x in t["findings"]]
            ga_min = int(t.get("ga_min", 0))
            self._scan_targets.append((t["structure"], hids, ga_min))
            for h in hids:
                for d_id in kb.ont.descendants(h):
                    if d_id not in self._term_ga_min or ga_min > self._term_ga_min[d_id]:
                        self._term_ga_min[d_id] = ga_min

        # Top-level organ roots are too generic for ancestor partial credit
        self._generic_roots = set(kb.visible_roots) | {"HP:0000118", "HP:0000001"} | {
            r for _, roots in kb.group_roots for r in roots
        }
        self._fetal_lr_cache: dict[tuple[str, str], tuple[float, str, int]] = {}

    # ---- fetal cohort Bayesian LR ---------------------------------------
    def _fetal_bg(self, hpo_id: str) -> float:
        tot = max(self.fkb.total_cohort_cases, 1)
        c = self.fkb.term_bg_counts.get(hpo_id, 0)
        return (c + FETAL_BG_PSEUDO) / (tot + 2.0 * FETAL_BG_PSEUDO)

    def _fetal_term_lr_present(self, gene: str, q: str) -> tuple[float, str, int]:
        """Return (log10_lr, match_kind, matched_case_count) for query term `q` in fetal cohort.

        Uses exact Empirical-Bayes Beta-Binomial shrinkage on pre-propagated fetal cohort counts:
            P_fetal(t | g) = (c_{g,t} + alpha * p0(t)) / (N_g + alpha)
            LR = P_fetal(t | g) / p0(t)
        When direct/bridged count is 0, allows conservative partial credit ONLY from specific
        informative ancestors (p0(a) <= 0.15, not an organ-level root, and strictly present in
        both gene cohort and background) via LIRICAL-style P_partial = P(a|g) * (p0(t) / p0(a)),
        discounted by 0.5 in probability space so exact matches always dominate.
        """
        ev = self.fkb.cohort_genes.get(gene)
        if not ev or ev.n_cases == 0:
            return 0.0, "none", 0
        ck = (gene, q)
        with self._cache_lock:
            cached = self._fetal_lr_cache.get(ck)
        if cached is not None:
            return cached
        ont = self.kb.ont
        best_lr = -99.0
        best_kind = "none"
        best_cnt = 0

        # 1. Direct or bridged term (pre-propagated counts already include descendants)
        for form in self.sc._expand(q):
            cnt = self.fkb.gene_prop_count(gene, form)
            p0 = self._fetal_bg(form)
            p_g = (cnt + FETAL_ALPHA * p0) / (ev.n_cases + FETAL_ALPHA)
            lr = max(-FETAL_LR_CLIP, min(FETAL_LR_CLIP, math.log10(p_g / p0)))
            if lr > best_lr:
                best_lr = lr
                best_cnt = cnt
                best_kind = "fetal_cohort_exact" if (cnt > 0 and form == q) else (
                    "fetal_cohort_bridged" if cnt > 0 else "fetal_cohort_absent"
                )

        # 2. Conservative informative-ancestor fallback ONLY when direct/bridged count is 0
        if best_cnt == 0:
            for form in self.sc._expand(q):
                p0_q = self._fetal_bg(form)
                for anc in ont.ancestors(form, include_self=False):
                    if anc in self._generic_roots or not ont.is_phenotype(anc):
                        continue
                    bg_cnt = self.fkb.term_bg_counts.get(anc, 0)
                    if bg_cnt <= 0:
                        continue
                    p0_a = self._fetal_bg(anc)
                    if p0_a > 0.15:
                        continue
                    cnt_a = self.fkb.gene_prop_count(gene, anc)
                    if cnt_a <= 0:
                        continue
                    # Shrunk ancestor rate -> partial probability for query term q
                    p_g_a = (cnt_a + FETAL_ALPHA * p0_a) / (ev.n_cases + FETAL_ALPHA)
                    # Discounted relative to exact match: interpolate halfway toward p0_q
                    ratio = p_g_a / p0_a
                    if ratio <= 1.0:
                        continue
                    p_eff_ratio = 1.0 + 0.5 * (ratio - 1.0)
                    lr_a = max(-FETAL_LR_CLIP, min(FETAL_LR_CLIP, math.log10(p_eff_ratio)))
                    if lr_a > best_lr:
                        best_lr = lr_a
                        best_cnt = cnt_a
                        best_kind = "fetal_cohort_ancestor"

        res = (best_lr, best_kind, best_cnt)
        with self._cache_lock:
            self._fetal_lr_cache[ck] = res
        return res

    def _fetal_term_lr_absent(self, gene: str, q: str, sens: float) -> float:
        ev = self.fkb.cohort_genes.get(gene)
        if not ev or ev.n_cases == 0:
            return 0.0
        ont = self.kb.ont
        # Use max expected rate across exact/bridged forms
        best_p_g, best_p0 = 0.0, 0.0
        for form in self.sc._expand(q):
            cnt = self.fkb.gene_prop_count(gene, form, ont)
            p0 = self._fetal_bg(form)
            p_g = (cnt + FETAL_ALPHA * p0) / (ev.n_cases + FETAL_ALPHA)
            if p_g > best_p_g:
                best_p_g, best_p0 = p_g, p0
        p_abs_g = max(1e-3, 1.0 - sens * best_p_g)
        p_abs_0 = max(1e-3, 1.0 - sens * best_p0)
        return max(-FETAL_LR_CLIP, min(FETAL_LR_CLIP, math.log10(p_abs_g / p_abs_0)))

    def _fetal_prior(self, gene: str, use_fetal_prior: bool | None = None) -> float:
        use_prior = self.use_fetal_prior if use_fetal_prior is None else bool(use_fetal_prior)
        if not use_prior:
            return 0.0
        prior = 0.0
        gv = self.fkb.validity.get(gene)
        if gv:
            if gv.fetal_panel_green:
                prior += PRIOR_PANEL_GREEN
            elif gv.fetal_panel_amber:
                prior += PRIOR_PANEL_AMBER
            if gv.gencc_rank >= 3:  # Definitive or Strong
                prior += PRIOR_GENCC_DEF_STRONG
        ev = self.fkb.cohort_genes.get(gene)
        if self.use_fetal_kb and ev and ev.n_cases > 0:
            prior += min(0.50, PRIOR_COHORT_SCALE * math.log10(1.0 + ev.n_cases))
        return prior

    # ---- gestational-age visibility audit & targeted scan cues ----------
    def _unseen_and_cues(self, gene: str, best_did: str | None,
                         mentioned: set[str], absent: set[str],
                         ga_weeks: float | None, strategy: str,
                         cardiac_protocol: str | None) -> tuple[list[dict], list[dict]]:
        ont = self.kb.ont
        is_a = ont.is_a
        known = mentioned | absent

        def already_known(hpo: str) -> bool:
            forms = self.sc._expand(hpo)
            for m in known:
                if any(is_a(x, f) or is_a(f, x) for x in self.sc._expand(m) for f in forms):
                    return True
            return False

        # Expected prenatal features from fetal cohort + best catalog disease
        expected: dict[str, tuple[float, str]] = {}
        ev = self.fkb.cohort_genes.get(gene)
        if self.use_fetal_kb and ev and ev.n_cases >= 2:
            # Keep most specific fetal cohort terms (skip overly generic roots)
            for hid, cnt in ev.hpo_counts.items():
                freq = cnt / ev.n_cases
                if freq < 0.25 or hid in self.kb.visible_roots or self._fetal_bg(hid) > 0.30:
                    continue
                if hid not in expected or freq > expected[hid][0]:
                    expected[hid] = (freq, "fetal_cohort")
        if best_did and best_did in self.kb.diseases:
            for hid, freq in self.kb.diseases[best_did].annotations.items():
                if freq < 0.30 or hid in self.kb.visible_roots:
                    continue
                if hid not in expected or freq > expected[hid][0]:
                    expected[hid] = (freq, "catalog")

        # Keep leaf-most (remove ancestors whose child is also in expected with similar freq)
        pruned = {}
        for hid, val in expected.items():
            if any(other != hid and is_a(other, hid) for other in expected):
                continue
            if not already_known(hid):
                pruned[hid] = val

        audits: list[UnseenFeatureAudit] = []
        for hid, (freq, src) in sorted(pruned.items(), key=lambda kv: (-kv[1][0], kv[0]))[:8]:
            sens = self.sc.sensitivity_for(hid, strategy, cardiac_protocol) if self.use_ga_sensitivity else 0.7
            ga_min = self._term_ga_min.get(hid)
            if (ga_weeks is not None and ga_min is not None and ga_weeks < ga_min) or sens < 0.25:
                status = "not_yet_assessable"
                guidance = (f"Low/absent ultrasound detectability at current gestation "
                            f"(sensitivity {sens:.0%}" + (f", typically assessed >= {ga_min}w" if ga_min else "") +
                            "). Do not use absence to downgrade this candidate.")
            elif sens < 0.60:
                status = "low_ultrasound_sensitivity"
                guidance = (f"Moderate ultrasound sensitivity ({sens:.0%}); absence is weak evidence against {gene}.")
            else:
                status = "assessable_at_current_ga"
                guidance = (f"Assessable at current gestation (sensitivity {sens:.0%}); "
                            f"targeted review of this structure is informative for {gene}.")
            audits.append(UnseenFeatureAudit(
                hpo_id=hid, label=ont.label(hid), expected_freq=round(freq, 3), source=src,
                detection_sensitivity=round(sens, 3), ga_min=ga_min,
                visibility_status=status, guidance=guidance,
            ))

        # Gene-driven targeted scan cues across curated fetal scan structures
        cues: list[ScanCue] = []
        for structure, findings, ga_min in self._scan_targets:
            best_cue = None
            for q in findings:
                if already_known(q):
                    continue
                freq = 0.0
                if self.use_fetal_kb and ev and ev.n_cases > 0:
                    c = max(self.fkb.gene_prop_count(gene, f, ont) for f in self.sc._expand(q))
                    freq = max(freq, c / ev.n_cases)
                if best_did and best_did in self.kb.diseases:
                    for f in self.sc._expand(q):
                        freq = max(freq, self.kb.prop_freq(f).get(best_did, 0.0))
                if freq < 0.15:
                    continue
                sens = self.sc.sensitivity_for(q, strategy, cardiac_protocol) if self.use_ga_sensitivity else 0.7
                assessable = (ga_weeks is None or ga_weeks >= ga_min) and sens >= 0.25
                utility = freq * sens
                if best_cue is None or utility > best_cue[0]:
                    reason = (f"Seen in ~{freq:.0%} of {gene}-associated cases; "
                              + (f"assessable now (sensitivity {sens:.0%})." if assessable
                                 else f"defer targeted review until >= {ga_min}w (current sensitivity {sens:.0%})."))
                    best_cue = (utility, ScanCue(
                        structure=structure, hpo_id=q, label=ont.label(q),
                        expected_freq_in_gene=round(freq, 3), detection_sensitivity=round(sens, 3),
                        ga_min=ga_min or None, assessable_now=assessable, reason=reason,
                    ))
            if best_cue:
                cues.append(best_cue[1])
        cues.sort(key=lambda c: (not c.assessable_now, -(c.expected_freq_in_gene * c.detection_sensitivity)))
        return [asdict(a) for a in audits[:5]], [asdict(c) for c in cues[:3]]

    @staticmethod
    def _fit_tier(lr_total: float, n_matched: int, fetal_cases: int) -> str:
        if n_matched == 0 and lr_total <= 0.1:
            return "no_fetal_evidence"
        if lr_total >= 1.5 or (lr_total >= 1.0 and fetal_cases >= 2):
            return "strong_fetal_fit"
        if lr_total >= 0.4:
            return "moderate_fetal_fit"
        return "weak_or_nonspecific"

    # ---- main scoring API -----------------------------------------------
    def rank_candidates(self, present: list[str], absent: list[str] = (), uncertain: list[str] = (),
                        candidate_genes: list[str] | None = None,
                        ga_weeks: float | None = None,
                        cardiac_protocol: str | None = None,
                        first_trimester_scan: bool = False,
                        top_k: int | None = 25,
                        include_details: bool = True,
                        use_fetal_prior: bool | None = None) -> dict:
        """Rank candidate genes (or full gene universe) with prenatal-calibrated evidence cards.

        `use_fetal_prior` is request-scoped so concurrent callers never mutate shared singleton state.
        """
        eff_use_prior = self.use_fetal_prior if use_fetal_prior is None else bool(use_fetal_prior)
        present = list(dict.fromkeys(present))
        absent = list(dict.fromkeys(absent))
        uncertain = list(dict.fromkeys(uncertain))
        strategy = self.sc.strategy_for(ga_weeks, first_trimester_scan)

        # Precompute catalog per-disease log10 LRs once using vectorized NumPy arrays (thread-safe cache)
        n_dis = len(self.sc.ids)
        dis_lr_arr = np.zeros(n_dis, dtype=np.float64)
        for q in present:
            with self._cache_lock:
                vec = self._lr_vec_cache.get(q)
            if vec is None:
                m = self.sc._log_lr_present(q)
                vec = np.array([m[d] for d in self.sc.ids], dtype=np.float64)
                with self._cache_lock:
                    self._lr_vec_cache[q] = vec
            dis_lr_arr += vec
        for q in uncertain:
            with self._cache_lock:
                vec = self._lr_vec_cache.get(q)
            if vec is None:
                m = self.sc._log_lr_present(q)
                vec = np.array([m[d] for d in self.sc.ids], dtype=np.float64)
                with self._cache_lock:
                    self._lr_vec_cache[q] = vec
            dis_lr_arr += UNCERTAIN_WEIGHT * vec
        abs_sens_map: dict[str, float] = {}
        for q in absent:
            eff_strat = strategy if self.use_ga_sensitivity else "second_trimester"
            eff_proto = cardiac_protocol if self.use_ga_sensitivity else None
            abs_sens_map[q] = self.sc.sensitivity_for(q, eff_strat, eff_proto) if self.use_ga_sensitivity else 0.7
            ak = (q, eff_strat, eff_proto)
            with self._cache_lock:
                vec = self._abs_vec_cache.get(ak)
            if vec is None:
                m = self.sc._log_lr_absent(q, eff_strat, eff_proto)
                vec = np.array([m[d] for d in self.sc.ids], dtype=np.float64)
                with self._cache_lock:
                    self._abs_vec_cache[ak] = vec
            dis_lr_arr += vec

        # Target gene set
        if candidate_genes is not None:
            genes = list(dict.fromkeys(g.strip().upper() for g in candidate_genes if g.strip()))
        else:
            genes = self.all_genes

        scored: list[tuple[float, str, float, float, float, str | None]] = []
        ids_list = self.sc.ids
        dis_lr = dis_lr_arr.tolist()
        pi_list = self._pi_list
        gene_didx = self._gene_didx
        cohort_genes = self.fkb.cohort_genes
        use_fkb = self.use_fetal_kb
        for g in genes:
            # 1. Catalogued disease LR for gene g (prior-weighted log-sum-exp across diseases of g)
            didx = gene_didx.get(g)
            best_did: str | None = None
            lr_cat = 0.0
            if didx is not None:
                if len(didx) == 1:
                    i0 = didx[0]
                    best_did = ids_list[i0]
                    lr_cat = dis_lr[i0]
                else:
                    best_i = didx[0]
                    mx = dis_lr[best_i]
                    for i in didx[1:]:
                        v = dis_lr[i]
                        if v > mx:
                            mx = v
                            best_i = i
                    best_did = ids_list[best_i]
                    wsum = 0.0
                    acc = 0.0
                    for i in didx:
                        pi = pi_list[i]
                        wsum += pi
                        acc += pi * (10.0 ** (dis_lr[i] - mx))
                    lr_cat = mx + math.log10(max(acc / wsum, 1e-12)) if wsum > 0 else mx

            # 2. Direct curated fetal cohort Bayesian LR
            lr_fet = 0.0
            if use_fkb and g in cohort_genes:
                for q in present:
                    v, _, _ = self._fetal_term_lr_present(g, q)
                    lr_fet += v
                for q in uncertain:
                    v, _, _ = self._fetal_term_lr_present(g, q)
                    lr_fet += UNCERTAIN_WEIGHT * v
                for q in absent:
                    lr_fet += self._fetal_term_lr_absent(g, q, abs_sens_map[q])

            prior_f = self._fetal_prior(g, use_fetal_prior=eff_use_prior)
            combined = CATALOG_WEIGHT * lr_cat + FETAL_WEIGHT * lr_fet + prior_f
            scored.append((combined, g, lr_cat, lr_fet, prior_f, best_did))

        scored.sort(key=lambda x: (-x[0], x[1]))
        shown = scored if top_k is None else scored[:top_k]

        ont = self.kb.ont
        mentioned_set = set(present) | set(uncertain)
        absent_set = set(absent)
        cards: list[dict] = []

        for rank_i, (comb, g, lr_cat, lr_fet, prior_f, best_did) in enumerate(shown, start=1):
            ev = self.fkb.cohort_genes.get(g) if self.use_fetal_kb else None
            gv = self.fkb.validity.get(g)
            matched_rows: list[dict] = []
            absent_rows: list[dict] = []
            unseen_rows: list[dict] = []
            cue_rows: list[dict] = []

            if include_details:
                for q in present + uncertain:
                    f_lr, f_kind, f_cnt = self._fetal_term_lr_present(g, q) if (self.use_fetal_kb and ev) else (0.0, "none", 0)
                    c_lr = 0.0
                    if best_did is not None:
                        c_raw = float(self._lr_vec_cache[q][self._did_idx[best_did]])
                        c_lr = c_raw if q in present else UNCERTAIN_WEIGHT * c_raw
                    if c_lr > 0 or f_cnt > 0:
                        matched_rows.append({
                            "hpo_id": q, "label": ont.label(q),
                            "status": "present" if q in present else "uncertain",
                            "catalog_log10_lr": round(max(0.0, c_lr), 3),
                            "fetal_cohort_log10_lr": round(f_lr, 3),
                            "fetal_cohort_match": f_kind,
                            "fetal_cohort_cases_with_term": f_cnt,
                        })
                for q in absent:
                    sens = abs_sens_map[q]
                    f_lr_a = self._fetal_term_lr_absent(g, q, sens) if (self.use_fetal_kb and ev) else 0.0
                    absent_rows.append({
                        "hpo_id": q, "label": ont.label(q),
                        "detection_sensitivity": round(sens, 3),
                        "fetal_cohort_log10_lr": round(f_lr_a, 3),
                    })
                unseen_rows, cue_rows = self._unseen_and_cues(
                    g, best_did, mentioned_set, absent_set, ga_weeks, strategy, cardiac_protocol
                )

            if not include_details:
                cards.append({
                    "rank": rank_i,
                    "gene": g,
                    "combined_log10_score": round(comb, 4),
                    "log10_lr_catalog": round(lr_cat, 4),
                    "log10_lr_fetal": round(lr_fet, 4),
                    "log10_prior_fetal": round(prior_f, 4),
                })
                continue

            inh = sorted(
                set((gv.inheritance if gv else []))
                | set((ev.inheritance if ev else []))
                | set((self.kb.diseases[best_did].inheritance if best_did else set()))
            )
            cards.append({
                "rank": rank_i,
                "gene": g,
                "combined_log10_score": round(comb, 4),
                "log10_lr_catalog": round(lr_cat, 4),
                "log10_lr_fetal": round(lr_fet, 4),
                "log10_prior_fetal": round(prior_f, 4),
                "phenotype_fit_tier": self._fit_tier(lr_cat + lr_fet, len(matched_rows), ev.n_cases if ev else 0),
                "best_catalog_disease": self.kb.diseases[best_did].name if best_did else None,
                "best_catalog_disease_id": best_did,
                "fetal_cohort_cases": ev.n_cases if ev else 0,
                "fetal_cohort_studies": ev.studies if ev else [],
                "matched_findings": matched_rows,
                "absent_findings_impact": absent_rows,
                "unseen_expected_features": unseen_rows,
                "targeted_scan_cues": cue_rows,
                "validity": {
                    "gencc_tier": gv.gencc_tier if gv else "None",
                    "panelapp_au_fetal": gv.panelapp_au if gv else "None",
                    "panelapp_uk_r21": gv.panelapp_uk if gv else "None",
                },
                "inheritance": inh,
            })

        return {
            "mode": "omim_free_standalone" if "OMIM" not in self.kb.sources else "platform_plugin_with_omim",
            "omim_free": "OMIM" not in self.kb.sources,
            "scan_context": {
                "ga_weeks": ga_weeks,
                "strategy": strategy,
                "cardiac_protocol": cardiac_protocol,
                "n_present": len(present),
                "n_absent": len(absent),
                "n_uncertain": len(uncertain),
            },
            "n_candidates_evaluated": len(genes),
            "candidates": cards,
            "advisory_note": (
                "Research & laboratory evidence-enrichment output only. Phenotype-fit scores and "
                "gestational-age visibility guidance support scientist review (e.g. ACMG PP4 context) "
                "and never replace accredited clinical variant classification."
            ),
        }

    def enrich_phenopacket(self, present: list[str], absent: list[str] = (), uncertain: list[str] = (),
                           ga_weeks: float | None = None, case_id: str = "case-1",
                           evidence_map: dict[str, str] | None = None) -> dict:
        """Build a GA4GH Phenopacket v2 enriched with bridged postnatal HPO terms."""
        ont = self.kb.ont
        ev_map = evidence_map or {}
        findings: list[Finding] = []
        seen: set[str] = set()
        for status, lst in (("present", present), ("absent", absent), ("uncertain", uncertain)):
            for hid in lst:
                r = ont.resolve(hid)
                if not r or r in seen:
                    continue
                seen.add(r)
                findings.append(Finding(r, ont.label(r), status, ev_map.get(r, "input"), ga_weeks, "input"))
        # Add bridged postnatal counterparts for present fetal-specific terms (tagged clearly)
        bridged_added: list[dict] = []
        for hid in present:
            for b in self.kb.bridges.get(hid, []):
                if b not in seen:
                    seen.add(b)
                    findings.append(Finding(
                        b, ont.label(b), "present",
                        f"Bridged from prenatal term {ont.label(hid)} ({hid})", ga_weeks, "fetal_bridge",
                    ))
                    bridged_added.append({"from": hid, "to": b, "label": ont.label(b)})
        ex = Extraction(findings=findings, ga_weeks=ga_weeks, extractor="fetal_intel")
        pkt = to_phenopacket(ex, case_id, self.kb.meta.get("hpo_version", ""))
        pkt["metaData"]["createdBy"] = "fetal-genetic-triage Option 1 Prenatal Phenotype Intelligence API"
        return {"phenopacket": pkt, "bridged_terms_added": bridged_added}

    def analyze_report(self, report: str, candidate_genes: list[str] | None = None,
                       ga_weeks: float | None = None, case_id: str = "case-1",
                       top_k: int = 25, use_fetal_prior: bool | None = None) -> dict:
        """End-to-end text -> HPO extraction -> ranked VUS/gene cards -> enriched Phenopacket."""
        ex = self.rules.extract(expand_prenatal_text(report))
        ga = ga_weeks if ga_weeks is not None else ex.ga_weeks
        proto = detect_cardiac_protocol(report)
        ev_map = {f.hpo_id: f.evidence for f in ex.findings}
        ranked = self.rank_candidates(
            ex.present(), ex.absent(), ex.uncertain(),
            candidate_genes=candidate_genes, ga_weeks=ga,
            cardiac_protocol=proto, top_k=top_k,
            use_fetal_prior=use_fetal_prior,
        )
        enriched = self.enrich_phenopacket(
            ex.present(), ex.absent(), ex.uncertain(), ga_weeks=ga, case_id=case_id, evidence_map=ev_map
        )
        return {
            "case_id": case_id,
            "extracted_findings": [f.to_dict() for f in ex.findings],
            **ranked,
            **enriched,
            "knowledge_base": {
                "catalog_sources": list(self.kb.sources),
                "fetal_kb": self.fkb.meta,
            },
        }
