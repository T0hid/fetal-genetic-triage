"""Four-step test pathway: which genetic test first, and in what order.

The four steps of the prenatal pathway:
  1. rapid aneuploidy test (QF-PCR or FISH): whole extra or missing chromosomes;
  2. chromosomal microarray (CMA): also finds small missing or extra pieces (CNVs);
  3. targeted gene panel: genes for one body system;
  4. exome or genome sequencing: single-gene (monogenic) causes across all genes.

For each phenotype group we combine several published estimates of the chance that
each step finds the cause (resources/test_pathway_evidence.json; every number carries
its source). Papers report the steps one after another (microarray yield after a
normal karyotype, exome yield after a normal microarray), so the model is a chain:

    P(chromosome count change)       = a
    P(CNV)                           = (1 - a) * c
    P(single-gene cause)             = (1 - a) * (1 - c) * m
    P(no cause found by these tests) = the rest

a and c come from the literature. m is the phenotype-specific monogenic estimate:
the existing calibrated score (anchored on Mellis 2022) is moved onto the combined
multi-source group estimate, so the phenotype still shifts it up or down.

Combining sources: random-effects meta-analysis (DerSimonian-Laird) of logit
proportions, weights from each source's 95% interval or count. Sources without an
interval or count are shown but not combined. This is an advisory sketch: the
thresholds below are placeholders for clinical review, and the whole chain needs
calibration on real referral cases (planned with a partner centre).
"""
from __future__ import annotations

import copy
import math
from dataclasses import asdict, dataclass, field

from .kb import load_resource
from . import decision
from .msac import PICO_URL, Context, MsacCheck
from .score import ONE_SOFT_MARKER, SHORT_BONE_ONLY, SOFT_MARKERS

LO, HI = 0.002, 0.98
Z = 1.96

# Action thresholds (placeholders for clinical review, not validated cut-offs)
RAPID_FIRST = 0.05     # aneuploidy chance at or above which the rapid test is done first
PARALLEL = 0.25        # monogenic chance at or above which exome is started with the microarray
SEQUENCE = 0.10        # at or above: exome if microarray normal
CONSIDER = 0.05        # at or above: consider exome after expert review
WIDE = 0.20           # combined interval wider than this: fall back to the all-anomaly estimate
PANEL_FOCUS = 0.5      # share of the phenotype fit explained by the top 10 conditions

PLAIN = {
    "rapid": "Rapid chromosome count test (QF-PCR or FISH)",
    "cma": "Chromosomal microarray",
    "panel": "Targeted gene panel",
    "exome": "Trio exome (or genome) sequencing",
}


RULE = {  # groups whose answer follows the guidelines and not the figure
    ONE_SOFT_MARKER: "Only a soft marker was found. The answer follows the guidelines, because there is too little "
                     "published evidence for a figure.",
    SOFT_MARKERS: "Only soft markers were found. The answer follows the guidelines, because there is too little "
                  "published evidence for a figure.",
    SHORT_BONE_ONLY: "A short femur or humerus is the only sign of a skeletal problem. The answer depends on how short "
                     "it is.",
}


def _logit(p: float) -> float:
    p = min(max(p, LO), HI)
    return math.log(p / (1 - p))


def _expit(x: float) -> float:
    return 1 / (1 + math.exp(-x))


@dataclass
class Estimate:
    source: str
    cite: str
    doi: str
    value: float
    low: float | None
    high: float | None
    n: int | None
    note: str
    pooled: bool


@dataclass
class Combined:
    cause: str
    value: float | None          # combined estimate (None: no source for this group)
    low: float | None            # 95% interval of the combined estimate
    high: float | None
    spread: tuple[float, float] | None  # lowest and highest single-source estimate
    agreement: str               # plain words
    basis: str                   # "group", "fallback", "finding" or "none"
    estimates: list[Estimate] = field(default_factory=list)


def _wilson(x: int, n: int) -> tuple[float, float]:
    p = x / n
    d = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / d
    h = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / d
    return max(c - h, 0.0), min(c + h, 1.0)


def _estimate(e: dict, sources: dict) -> Estimate:
    s = sources[e["src"]]
    lo = hi = None
    n = e.get("n")
    if "x" in e:
        v = e["x"] / e["n"]
        lo, hi = _wilson(e["x"], e["n"])
    else:
        v = e["value"]
        if "ci" in e:
            lo, hi = e["ci"]
    if v == 0 and n:  # nobody diagnosed: the exact binomial limit, which stays wide for small groups
        lo, hi = 0.0, max(hi or 0.0, 1 - 0.025 ** (1 / n))
    pooled = e.get("pooled", True) and (lo is not None or n)
    lo = round(lo, 4) if lo is not None else None
    hi = round(hi, 4) if hi is not None else None
    return Estimate(e["src"], s["cite"], s["doi"], round(v, 4), lo, hi, n, e.get("note", ""), bool(pooled))


def _var_logit(e: Estimate) -> float:
    if e.low is not None and e.high is not None and e.high > e.low:
        return ((_logit(e.high) - _logit(e.low)) / (2 * Z)) ** 2
    p = min(max(e.value, LO), HI)
    return 1 / (e.n * p * (1 - p))


def combine(cause: str, ests: list[Estimate], basis: str, shared: bool = False) -> Combined:
    """shared: the sources count some of the same fetuses (meta-analyses of one field). Their sampling
    errors are then treated as fully correlated, so adding another review never narrows the range."""
    use = [e for e in ests if e.pooled]
    if not use:
        if ests:  # only context numbers: show them, combine nothing
            return Combined(cause, None, None, None, None, "Only context numbers; no combined estimate.", basis, ests)
        return Combined(cause, None, None, None, None, "No published estimate found for this group yet.", "none", ests)
    y = [_logit(e.value) for e in use]
    v = [_var_logit(e) for e in use]
    w = [1 / x for x in v]
    yf = sum(wi * yi for wi, yi in zip(w, y)) / sum(w)
    k = len(use)
    if k == 1 and use[0].low is not None:  # one source: its own interval, not a logit approximation
        e = use[0]
        return Combined(cause, round(e.value, 3), round(e.low, 3), round(e.high, 3), (round(e.value, 3),) * 2,
                        "One source only.", basis, ests)
    tau2 = 0.0
    if k > 1:
        q = sum(wi * (yi - yf) ** 2 for wi, yi in zip(w, y))
        c = sum(w) - sum(wi * wi for wi in w) / sum(w)
        tau2 = max(0.0, (q - (k - 1)) / c) if c > 0 else 0.0
    wr = [1 / (vi + tau2) for vi in v]
    yr = sum(wi * yi for wi, yi in zip(wr, y)) / sum(wr)
    se = math.sqrt(1 / sum(wr))
    if shared:
        rel = [wi / sum(wr) for wi in wr]
        se = math.sqrt(sum(r * math.sqrt(vi) for r, vi in zip(rel, v)) ** 2 + tau2 * sum(r * r for r in rel))
    vals = [e.value for e in use]
    lo_s, hi_s = min(vals), max(vals)
    if k == 1:
        agree = "One source only."
    elif hi_s - lo_s <= 0.10 and tau2 < 0.15:
        agree = f"{k} sources broadly agree."
    else:
        agree = f"{k} sources differ (estimates {lo_s:.0%} to {hi_s:.0%}); treat with care."
    return Combined(cause, round(_expit(yr), 3), round(_expit(yr - Z * se), 3), round(_expit(yr + Z * se), 3),
                    (round(lo_s, 3), round(hi_s, 3)), agree, basis, ests)


@dataclass
class Step:
    tier: int
    test: str
    action: str           # first | next | parallel | if_normal | consider | optional | not_needed | done
    order: int            # position in the suggested sequence (0 = not in the sequence)
    finds_cause: float | None   # chance this step finds the cause if the earlier steps were normal
    reasons: list[str] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)  # DOIs


@dataclass
class Pathway:
    group: str
    summary: str
    causes: dict                # aneuploidy / cnv / monogenic: Combined (as dict)
    shares: dict                # overall share by cause type (None where unknown)
    monogenic: dict             # the phenotype-specific monogenic estimate and how it was made
    steps: list[Step]
    panel: dict
    guidelines: list[dict]
    limits: list[str]
    mode: str = "stepwise"          # stepwise | funded_genome
    msac: dict | None = None        # draft MSAC 1793 eligibility and yield line
    stepwise_summary: str = ""      # the default stepwise summary, kept when another mode is shown


class PathwayModel:
    def __init__(self, kb):
        self.kb = kb
        self.ev = load_resource("test_pathway_evidence.json")
        self.src = self.ev["sources"]
        self.hallmarks = []
        for h in self.ev["hallmark_findings"]:
            hid = kb.ont.id_for_label(h["label"])
            if hid:
                self.hallmarks.append((hid, h))
        self.cnv_hallmarks = [(hid, h) for hid, h in ((kb.ont.id_for_label(h["label"]), h)
                                                      for h in self.ev.get("cnv_hallmark_findings", [])) if hid]
        self.mellis = kb.mellis["groups"]
        self.soft_markers = kb.minor_markers
        self.msac = MsacCheck(kb, self.soft_markers)

    def _ests(self, items) -> list[Estimate]:
        return [_estimate(e, self.src) for e in items]

    def _hallmark(self, present: list[str], ga_weeks: float | None = None):
        """Finding with its own chromosome-abnormality rate. An entry may be limited to a gestation
        window (ga_min inclusive, ga_max exclusive). When the gestation is not stated, entries with a
        window still apply only through their ga_max form (the lower, first-trimester figure), and the
        step says so. An entry may also be limited to the finding on its own ("alone": true) or together
        with others ("alone": false). Soft markers count as others here, position and placenta terms do not."""
        best = None
        for q in present:
            anc = self.kb.ont.ancestors(q)
            for hid, h in self.hallmarks:
                if "alone" in h and h["alone"] != all(
                        p in self.kb.not_an_anomaly or hid in self.kb.ont.ancestors(p) or p in anc for p in present):
                    continue
                if ga_weeks is None:
                    in_window = "ga_min" not in h
                else:
                    in_window = h.get("ga_min", 0) <= ga_weeks < h.get("ga_max", 99)
                if hid in anc and in_window:
                    e = _estimate(h, self.src)
                    if best is None or e.value > best[1].value:
                        best = (self.kb.ont.label(hid), e)
        return best

    def run(self, score: dict, likelihood: dict, present: list[str], cma_done: bool = False,
            cfdna_low_risk: bool = False, context: dict | None = None,
            definite: list[str] | None = None, ga_weeks: float | None = None, set_aside: list[str] = ()) -> dict:
        # Only definite findings can trigger a finding-specific rate or a test.
        if definite is not None:
            present = definite
        if not present:
            reason = ("No abnormal finding is marked present. Check the report and the HPO terms. "
                      "No yield, test order or funding assessment can be given.")
            if set_aside:
                names = ", ".join(decision.in_sentence(self.kb.ont.label(q)) for q in set_aside)
                reason = (f"The only finding marked present ({names}) is about position, cord, placenta or birth, not a "
                          "fetal anomaly. No yield, test order or funding assessment can be given.")
            return {"withheld": True, "answer": {"word": "Review required", "reason": reason, "tone": "maybe"},
                    "summary": reason, "steps": [], "decision": None, "msac": None, "funded": None,
                    "monogenic": None, "yield": None, "shares": None, "limits": [reason]}
        ctx = Context.of(context)
        g = likelihood["group"]
        grp = self.ev["groups"].get(g, self.ev["groups"]["Unclassified"])
        # 1. aneuploidy
        an = combine("aneuploidy", self._ests(grp["aneuploidy"]), "group")
        hall = self._hallmark(present, ga_weeks)
        a_reason = []
        if hall and ga_weeks is None and any("ga_max" in h and self.kb.ont.label(hid) == hall[0]
                                             for hid, h in self.hallmarks):
            a_reason.append("Gestational age is not stated, so the first-trimester rate is used. "
                            "The published rate at 14 to 22 weeks is higher (76%, Brumfield 1996).")
        if hall and (an.value is None or hall[1].value > an.value):
            label, e = hall
            an = Combined("aneuploidy", e.value, e.low, e.high, (e.value, e.value),
                          f"Based on the finding '{label}'.", "finding", [e] + an.estimates)
        a = an.value
        if cfdna_low_risk and a is not None:
            # a low-risk cell-free DNA result leaves mainly what it does not screen for
            d = self.ev["cfdna_detection"]
            a_reason.append(f"Cell-free DNA screening (NIPT) detects about {d['t21']:.1%} of trisomy 21, "
                            f"{d['t18']:.1%} of trisomy 18 and {d['t13']:.1%} of trisomy 13 (Gil 2017), "
                            "so after a low-chance result these are unlikely; the estimate is not adjusted further because "
                            "the papers do not split results by screening. RANZCOG C-Obs 35 quotes 98.8%, 98.8% "
                            "and 92.9% for general-risk singleton pregnancies (Rose 2022, p.12).")
        # 2. CNV
        cnv = combine("cnv", self._ests(grp["cnv"]), "group")
        too_wide = cnv.value is not None and (cnv.high - cnv.low) > WIDE
        if cnv.value is None or too_wide:
            fb = combine("cnv", self._ests(self.ev["fallback"]["cnv"]), "fallback")
            why = ("Group-specific data too sparse (interval wider than 20 points)" if too_wide
                   else "No group-specific estimate")
            fb.agreement = f"{why}; using all structural anomalies. " + fb.agreement
            for e in cnv.estimates:  # group numbers stay visible but are not used
                e.pooled = False
            fb.estimates = cnv.estimates + fb.estimates
            cnv = fb
        # a finding with its own microarray yield (e.g. tetralogy of Fallot) is used when it is higher
        best = None
        for q in present:
            anc = self.kb.ont.ancestors(q)
            for hid, h in self.cnv_hallmarks:
                if hid in anc:
                    e = _estimate(h, self.src)
                    if best is None or e.value > best[1].value:
                        best = (self.kb.ont.label(hid), e)
        if best and best[1].value > (cnv.value or 0):
            label, e = best
            cnv = Combined("cnv", e.value, e.low, e.high, (e.value, e.value),
                           f"Based on the finding '{label}' (isolated cases in the source).", "finding",
                           [e] + cnv.estimates)
        c = cnv.value
        # 3. monogenic: group estimate from several sources, shifted by this phenotype's score
        mono = combine("monogenic", self._ests(grp["monogenic"]), "group", shared=True)
        anchor = self.mellis.get(g, {}).get("yield", likelihood["group_yield"])
        shift = _logit(likelihood["probability"]) - _logit(anchor)
        base = mono.value if mono.value is not None else likelihood["probability"]
        m = round(_expit(_logit(base) + shift), 3)
        m_lo = round(_expit(_logit(mono.low) + shift), 3) if mono.low is not None else likelihood["low"]
        m_hi = round(_expit(_logit(mono.high) + shift), 3) if mono.high is not None else likelihood["high"]
        # the shift itself is uncertain too: add its error to each side of the range
        extra = Z * likelihood.get("shift_se", 0.0)
        if extra:
            mid = _logit(m)
            m_lo = round(_expit(mid - math.hypot(max(mid - _logit(m_lo), 0), extra)), 3)
            m_hi = round(_expit(mid + math.hypot(max(_logit(m_hi) - mid, 0), extra)), 3)
        cap = likelihood.get("evidence_cap")
        if cap and m > cap["value"]:   # an isolated marker with its own measured yield
            m, m_lo, m_hi = cap["value"], min(m_lo, cap["ci"][0]), cap["ci"][1]
        if score.get("nongenetic_pattern"):
            m_note = "Profile matches a known low-yield pattern; the score is lowered accordingly."
            if cap:
                m_note += " " + cap["note"]
        else:
            m_note = ""
        group_n = self.mellis.get(g, {}).get("n") or 0
        insufficient = (0 < group_n < decision.MIN_GROUP and not score.get("nongenetic_pattern")
                        and bool(decision.crossed(m_lo, m_hi, CONSIDER, SEQUENCE)))
        monogenic = {
            "probability": m, "low": m_lo, "high": m_hi, "group_combined": mono.value,
            "phenotype_shift_logit": round(shift, 3), "group_n": group_n,
            "how": (likelihood["note"] if likelihood.get("fixed") else
                    "Combined published exome yield for this group, moved up or down by how well the "
                    "findings fit known single-gene conditions (the calibrated score)."),
            "note": m_note,
        }
        # overall shares
        a0 = a if a is not None else 0.0
        shares = {
            "aneuploidy": a,
            "cnv": round((1 - a0) * c, 3),
            "monogenic": round((1 - a0) * (1 - c) * m, 3),
        }
        shares["not_found"] = round(1 - (a0 + shares["cnv"] + shares["monogenic"]), 3)
        shares["aneuploidy_known"] = a is not None

        # panel: one organ system and a concentrated differential
        top_share = sum(d["share"] for d in (score.get("drivers") or [])[:10])
        one_system = score.get("n_systems", 0) <= 1
        panel_ok = g in self.ev["panel_groups"]
        focus = one_system and panel_ok and top_share >= PANEL_FOCUS
        if focus:
            pg = self.ev["panel_groups"][g]
            panel_reason = (f"Findings are in one body system ({g}) and the top conditions explain "
                            f"{top_share:.0%} of the phenotype fit. {pg['why']}")
            panel_src = [self.src[pg["src"]]["doi"]]
        elif g in self.ev["not_panel"]:
            np_ = self.ev["not_panel"][g]
            panel_reason = np_["why"]
            panel_src = [self.src[np_["src"]]["doi"]]
        elif not one_system:
            panel_reason = f"Findings involve {score.get('n_systems')} body systems, so a whole exome covers more."
            panel_src = []
        elif not panel_ok:
            panel_reason = f"No evidence collected yet that a single panel suits the {g} group."
            panel_src = []
        else:
            panel_reason = (f"The top conditions explain only {top_share:.0%} of the phenotype fit, "
                            "so the differential is too broad for a panel.")
            panel_src = []
        tier1 = [p["gene"] for p in (score.get("virtual_panel") or []) if p["tier"] == 1]
        panel = {"suggested": focus, "reason": panel_reason, "top_share": round(top_share, 3),
                 "genes_tier1": tier1 if focus else [], "sources": panel_src}

        soft_only = bool(present) and all(q in self.soft_markers for q in present) and g != "Skeletal"
        steps = self._steps(a, an, c, cnv, m, focus, panel, cma_done, cfdna_low_risk, hall, a_reason, g,
                            soft_only, (m_lo, m_hi, group_n) if insufficient else None)
        seq = [s for s in sorted(steps, key=lambda s: s.order) if s.order > 0]
        summary = self._summary(seq)
        if soft_only and cfdna_low_risk and not cma_done:
            summary = ("Soft marker only, after a low-chance NIPT: microarray is optional, after discussion "
                       "with a specialist (RANZCOG C-Obs 35, p.28). " + (summary if seq else ""))
            summary = summary.strip()
        ispd = self.src["ispd2022"]
        guidelines = [
            {"body": "ISPD 2022 position statement", "doi": ispd["doi"],
             "text": ("Sequencing is supported for a fetus with a major single anomaly or anomalies in several "
                      "systems when microarray finds no cause and a genetics expert thinks a genetic cause is "
                      "possible, or when the pattern strongly suggests a single-gene disorder; then microarray "
                      "should run before or alongside exome. Trio testing (fetus and both parents) is preferred. "
                      "Table 1 (p.3) rates panel types separately. A plain capture gene panel is 'not "
                      "preferred, but acceptable option if exome not available'. A digital prenatal phenotype "
                      "panel (about 4,000 genes sequenced, about 1,300 analysed) and a digital phenotype-driven "
                      "gene panel are each rated an 'acceptable clinical option with MDT expert involvement', "
                      "the same rating as capture whole exome. The gene list this tool gives "
                      "is a fetal panel put in order by the findings.")},
            {"body": "RANZCOG C-Obs 35 (2024), Screening and diagnosis of fetal structural anomalies and "
                     "chromosome conditions", "url": self.src["ranzcog2024"]["url"],
             "text": ("Checked against this guideline, which replaced the earlier C-Obs 35 as well as C-Obs 59 "
                      "and C-Obs 60 (p.2). "
                      "For any fetal anomaly on ultrasound it recommends referral to a clinician with prenatal "
                      "diagnosis expertise and an offer of diagnostic testing with microarray (Recommendation 9, "
                      "strong, p.26). An anomaly or nuchal translucency over 3.5 mm at 11 to 14 weeks should lead "
                      "to an offer of microarray even after a low-chance screening result (p.27), and when an anomaly "
                      "is suspected at the first-trimester scan, microarray may be more appropriate than NIPT "
                      "(p.17 to 18). Soft markers are handled separately "
                      "(p.28). The guideline does not discuss a separate rapid test (QF-PCR or FISH). Its stated "
                      "scope rules out two things: genomic sequencing (advanced genetic testing for fetal "
                      "anomalies), and prenatal diagnosis for single gene conditions (p.4). A monogenic "
                      "assessment therefore cannot rest on C-Obs 35 at all, and steps 3 and 4 follow ISPD "
                      "2022.")},
        ]
        limits = [
            "Advisory only. The treating clinician and genetics team decide which tests to offer.",
            "Numbers come from published cohorts, mostly from specialist centres; local yields may differ.",
            "Aneuploidy estimates are the weakest part: for several groups no group-specific source was found, "
            "and published rates depend on whether cell-free DNA screening was done first.",
            "Not yet calibrated on real referral cases. Calibration with a partner centre is planned.",
        ]
        yld = self._yield(shares, c, m, cma_done, g, cfdna_low_risk)
        answer = self._answer(steps, yld, m, cma_done, g)
        if insufficient:
            lo, hi = ((m_lo, m_hi) if cma_done else (c + (1 - c) * m_lo, c + (1 - c) * m_hi))
            yld["label"] = f"{lo:.0%} to {hi:.0%}"
            yld["per100"] = (f"Only {group_n} fetuses in this group have been published, too few for one figure. "
                             f"The chance could be anywhere from {yld['label']}.")
            answer = {"word": decision.INSUFFICIENT, "tone": "maybe",
                      "reason": (f"Published studies include only {group_n} fetuses in this group ({g}), too few to say "
                                 "whether sequencing is worthwhile. A genetics expert should decide.")}
        # Draft MSAC 1793: kept apart from the main pathway. The funded genome plan is built on a copy of the
        # steps and shown only in its own tab (web) or appendix (PDF).
        el = self.msac.run(definite if definite is not None else present, shares, ctx, c, m, cma_done)
        el["guideline"] = (
            {"body": "MSAC Application 1793 (deferred, research comparison only)", "url": PICO_URL,
             "text": ("The ratified PICO (April 2025) proposes Medicare funding for trio or singleton exome or genome "
                      "sequencing for a fetal anomaly with a likely single-gene cause. It changed the test to either "
                      "genome sequencing alone, or exome plus microarray done at the same time, without microarray "
                      "as a first triage test (p.10). Genome replaces microarray and should not be claimed with it "
                      "(p.10, p.26). Qualifying findings are listed on p.27 to 28; PreGen exclusions are quoted on "
                      "p.8. The tool shows this as an option, not as the default.")})
        if el["verdict"] in ("meets", "grey"):
            fsteps, fsum, _ = self._funded(copy.deepcopy(steps), summary, el, ctx, cma_done)
            fsum = fsum.replace("Funded genome pathway (draft MSAC 1793): ", "")
            funded = {"applied": True, "summary": fsum[:1].upper() + fsum[1:], "note": "",
                      "steps": [asdict(x) for x in fsteps]}
        else:
            funded = {"applied": False, "summary": "", "steps": [],
                      "note": ("The funded genome route needs the draft funding rules to be met"
                               + (" without an exclusion" if el["verdict"] == "meets_excluded" else "")
                               + ", so it does not apply here. The main pathway still applies.")}
        mode = "funded_genome" if ctx.funded_genome else "stepwise"
        shares["after_low_chance_nipt"] = bool(cfdna_low_risk and a is not None)
        return {**asdict(Pathway(g, summary,
                                 {"aneuploidy": asdict(an), "cnv": asdict(cnv), "monogenic": asdict(mono)},
                                 shares, monogenic, steps, panel, guidelines, limits, mode, el, "")),
                "yield": yld, "answer": answer, "funded": funded, "rule": RULE.get(g)}

    @staticmethod
    def _yield(shares: dict, c: float, m: float, cma_done: bool, g: str = "", after_nipt: bool = False) -> dict:
        """The one expected yield, used by every output, with a plain 'out of 100' reading."""
        if cma_done:
            y = m
            meaning = "Chance that exome or genome finds a single-gene cause, now that microarray is normal."
            per100 = (f"Microarray is already normal, so only a single-gene cause is left to find: about {y:.0%} "
                      "(the single-gene estimate below).")
        else:
            y = round(c + (1 - c) * m, 3)
            meaning = ("Chance that microarray plus exome, or genome alone, finds a genetic cause, if the chromosome "
                       "count is normal.")
            per100 = (f"If the chromosome count is normal: microarray finds a small missing or extra piece in about "
                      f"{c:.0%}; when it does not, exome finds a single-gene cause in about {m:.0%}. Together that is "
                      f"about {y:.0%}.")
            a = shares.get("aneuploidy")
            if a:
                n_a, n_c, n_m = round(a * 100), round(shares["cnv"] * 100), round(shares["monogenic"] * 100)
                per100 += (f" Out of 100 pregnancies like this, before any test: about {n_a} have a whole "
                           f"chromosome change, {n_c} a small missing or extra piece, {n_m} a single-gene cause and "
                           f"{max(0, 100 - n_a - n_c - n_m)} no cause found by these tests. The bar below shows these.")
                if after_nipt:
                    per100 += (" The low-chance NIPT result is not in these figures: it makes trisomy 21, 18 and 13 "
                               "much less likely.")
            if g in (ONE_SOFT_MARKER, SOFT_MARKERS):
                per100 = (f"If the chromosome count is normal, microarray finds a small missing or extra piece in about {c:.0%}. "
                          "For exome there is almost no evidence: no single-gene cause in the only 14 fetuses found "
                          "(Zeng 2025).")
        return {"value": y, "label": f"{y:.0%}", "meaning": meaning, "per100": per100}

    @staticmethod
    def _answer(steps, yld: dict, m: float, cma_done: bool, g: str = "") -> dict:
        """Main pathway answer to 'Should this case be sequenced?' (no funding rules involved)."""
        s4 = next(x for x in steps if x.tier == 4)
        if g in (ONE_SOFT_MARKER, SOFT_MARKERS):
            word, tone = "No", "no"
            why = (f"Only {'a soft marker was' if g == ONE_SOFT_MARKER else 'soft markers were'} found. Sequencing is for "
                   "structural anomalies (ISPD 2022). Review if later scans show one.")
        elif g == SHORT_BONE_ONLY:
            word, tone = "Maybe", "maybe"
            why = ("A short femur or humerus alone is a soft marker unless it is very short. Enter the long-bone centile: "
                   "under the 1st centile it counts as a skeletal finding. A genetics expert decides.")
        elif s4.action in ("first", "parallel", "next"):
            word, tone = "Yes", "yes"
            why = (f"A single-gene cause is likely enough (about {m:.0%} if earlier tests are normal) to start "
                   + ("exome now." if cma_done else "exome together with microarray."))
        elif s4.action == "if_normal":
            word, tone = "Yes", "yes"
            why = (f"Microarray is normal, and the chance of a single-gene cause is about {m:.0%}." if cma_done else
                   f"Sequence if microarray finds no cause: a single-gene cause is then about {m:.0%}.")
        elif s4.action == "consider":
            word, tone = "Maybe", "maybe"
            why = (f"A single-gene cause is possible but not high (about {m:.0%} if microarray is normal). "
                   "A genetics expert decides.")
        else:
            word, tone = "No", "no"
            why = f"A single-gene cause is unlikely for these findings (about {m:.0%})."
        return {"word": word, "tone": tone, "reason": why}

    def _funded(self, steps, summary, el, ctx, cma_done):
        """Genome-first option that follows the draft MSAC 1793 item (PICO p.10, p.26 to 28)."""
        who = "Trio" if ctx.trio_available else "Singleton"
        item = "the draft trio item, PICO p.27" if ctx.trio_available else "the draft singleton item, PICO p.28"
        s1, s2, s3, s4 = (next(s for s in steps if s.tier == t) for t in (1, 2, 3, 4))
        deans = "10.1002/pd.70248"
        if s1.action != "done":
            s1.action = "first" if s1.action == "first" else "optional"
        s1.reasons = [r for r in s1.reasons if "RANZCOG" not in r] + [
            "The MSAC 1793 PICO does not mention a rapid test. The ESHG and ISPD 2026 recommendations advise rapid "
            "aneuploidy testing before sequencing (Deans 2026)."]
        s1.sources = list(dict.fromkeys(s1.sources + [deans]))
        if s2.action != "done":
            s2.action = "with_exome"
        s2.reasons = [
            "Option B only: microarray runs at the same time as exome, not as a triage test first (MSAC 1793 PICO, p.10).",
            "Not needed with option A: genome sequencing also finds chromosome count changes and copy number "
            "changes, so it replaces microarray and should not be claimed with it (p.10, p.26).",
        ] + s2.reasons[1:]
        s3.action, s3.finds_cause, s3.sources = "not_needed", None, []
        s3.reasons = ["Not a separate step here: under the draft item the lab restricts analysis to a large fetal "
                      "anomaly gene panel (PanelApp Australia, 1454 genes) (p.11). The first genes in the tool's list can "
                      "guide the lab's review."]
        grey = el["verdict"] == "grey"
        s4.test = (f"{who} genome sequencing alone (option A), or {who.lower()} exome with microarray at the same "
                   "time (option B)")
        s4.action = "consider" if grey else "first"
        s4.finds_cause = el["expected_yield"]
        s4.reasons = [
            f"Finds a cause in about {el['yield_label']} if the chromosome count is normal: a copy number change "
            "or a single-gene cause.",
            f"{who} testing ({item}). Both parents' samples are needed for trio testing.",
            ("Grey zone: the findings may qualify, but 'significant' is not defined, so a clinical geneticist decides "
             "(PICO p.27 to 28, p.31)." if grey else f"Qualifies as: {', '.join(el['met'])} (p.27 to 28)."),
            "In PreGen, results took 2 to 3 weeks for genome and 3 to 4 weeks for exome; most clinical labs take "
            "6 to 12 weeks for exome (p.26).",
        ]
        s4.sources = [deans, "10.1002/uog.27491"]
        n = 0
        if s1.action == "first":
            n = 1
            s1.order = 1
        else:
            s1.order = 0
        s4.order = n + 1
        s2.order = n + 1 if s2.action == "with_exome" else 0
        s3.order = 0
        rapid = "rapid chromosome count test first, then " if s1.action == "first" else ""
        lead = "if a clinical geneticist agrees the findings qualify, " if grey else ""
        new = (f"Funded genome pathway (draft MSAC 1793): {lead}{rapid}{who.lower()} genome sequencing alone, "
               f"or {who.lower()} exome plus microarray at the same time.")
        if cma_done:
            new = (f"Funded genome pathway (draft MSAC 1793): microarray already normal, so {lead}{who.lower()} "
                   "exome or genome sequencing next.")
            s4.test = f"{who} exome or genome sequencing"
        return steps, new, summary

    def _steps(self, a, an, c, cnv, m, focus, panel, cma_done, cfdna_low_risk, hall, a_reason, g,
               soft_only=False, weak=None):
        d = lambda key: self.src[key]["doi"]
        steps = []
        # Tier 1
        r1 = list(a_reason)
        if hall:
            r1.insert(0, f"'{hall[0]}' is strongly linked to chromosome count changes ({hall[1].value:.0%} in the cited cohort).")
        if cma_done:
            act1 = "done"
            r1 = ["Covered: the normal microarray also rules out chromosome count changes "
                  "(except triploidy, which needs SNP probes) (Wapner 2012)."]
        elif a is None:
            act1 = "optional"
            r1.append(f"No group-specific aneuploidy rate found for {g}. Microarray also detects these "
                      "changes (Wapner 2012), so the rapid test is mainly for a fast first answer.")
        elif a >= RAPID_FIRST and not cfdna_low_risk:
            act1 = "first"
            r1.append(f"About {a:.0%} chance of a chromosome count change. The rapid test gives an answer "
                      "within days; if it is positive, further tests may not be needed.")
        else:
            act1 = "optional"
            r1.append(f"About {a:.0%} chance of a chromosome count change. Microarray detects the same "
                      "changes (Wapner 2012), so a separate rapid test is optional.")
        if not cma_done:
            r1.append("Microarray does not detect triploidy unless the array has SNP probes (Wapner 2012).")
            r1.append("RANZCOG C-Obs 35 does not discuss a separate rapid test; it recommends microarray "
                      "(Recommendation 9, p.26).")
        steps.append(Step(1, PLAIN["rapid"], act1, 0, a, r1, [d("wapner2012")] + ([hall[1].doi] if hall else [])))
        # Tier 2
        r2 = [f"If the chromosome count is normal, microarray finds a small missing or extra piece in about {c:.0%}."]
        r2.append(cnv.agreement)
        if cma_done:
            act2 = "done"
            r2.insert(0, "Already reported normal.")
        elif soft_only and cfdna_low_risk:
            act2 = "optional"
            r2.insert(0, "Only soft markers were found and NIPT gave a low-chance result. RANZCOG C-Obs 35 says "
                         "the chance of a common chromosome condition is usually still low, but only diagnostic "
                         "testing can rule out the remaining chance, so it can be offered after discussion with "
                         "a clinician with the right expertise (p.28). Many soft markers also need follow-up for "
                         "other causes, such as infection or growth restriction (p.28).")
        else:
            act2 = "next" if act1 == "first" else "first"
            if soft_only:
                r2.insert(0, "Only soft markers were found. If there was no earlier chromosome screening, "
                             "RANZCOG C-Obs 35 says to discuss NIPT or diagnostic testing with amniocentesis "
                             "(p.28); microarray is used if diagnostic testing is chosen.")
            else:
                r2.insert(0, "RANZCOG C-Obs 35 recommends offering diagnostic testing with microarray for any "
                             "fetal anomaly seen on ultrasound (Recommendation 9, strong, p.26).")
            if cfdna_low_risk and not soft_only:
                r2.append("A low-chance NIPT result does not change this: an anomaly should still lead to an "
                          "offer of microarray, and NIPT does not exclude all genetic conditions (RANZCOG "
                          "C-Obs 35, p.21 and p.27). For nuchal translucency over 3.5 mm, microarray finds a major "
                          "chromosome condition in about 4.1% after a low-chance NIPT (p.27).")
        if not cma_done:
            r2.append("Microarray misses balanced rearrangements and low-level mosaicism. If it shows trisomy 13, "
                      "14, 15, 21 or 22 or some segmental changes, a karyotype checks for a familial "
                      "translocation (RANZCOG C-Obs 35, p.25).")
        steps.append(Step(2, PLAIN["cma"], act2, 0, c, r2, [e.doi for e in cnv.estimates if e.pooled][:4]))
        # Tier 4 (decided before tier 3, which depends on it)
        src4 = [d("ispd2022"), d("shreeve2024")]
        if g in (ONE_SOFT_MARKER, SOFT_MARKERS, SHORT_BONE_ONLY):
            src4.append(d("zeng2025"))
        r4 = [f"If microarray is normal, exome finds a single-gene cause in about {m:.0%} for this phenotype."]
        if weak:
            act4 = "consider"
            r4 = [f"Not enough evidence for a figure: only {weak[2]} published fetuses in this group, so the chance could be "
                  f"{weak[0]:.0%} to {weak[1]:.0%}. A genetics expert should decide."]
        elif g in (ONE_SOFT_MARKER, SOFT_MARKERS):
            act4 = "not_needed"
            src4.append(d("smfm57"))
            r4 = ["Only soft markers were found, and ISPD 2022 supports sequencing for structural anomalies.",
                  "There is almost no evidence on exome for soft markers: no single-gene cause in 14 fetuses at one centre "
                  "(Zeng 2025). After a negative screening result, SMFM Consult 57 does not advise diagnostic testing "
                  "for aneuploidy for an isolated soft marker either.",
                  "Review if a later scan shows a structural anomaly or growth restriction."]
        elif g == SHORT_BONE_ONLY:
            act4 = "consider"
            r4 = [f"Trio exome found a single-gene cause in 8 of 40 fetuses ({m:.0%}) with only a short femur, after normal "
                  "routine tests (Zeng 2025). They had been referred for exome, so the chance is lower for an ordinary "
                  "short femur, which is often just a small baby.",
                  "It depends on how short the bone is. Enter the long-bone centile: under the 1st centile it counts "
                  "as a skeletal finding. Repeat the measurement and look at bone shape, chest size and growth."]
        elif m >= PARALLEL:
            act4 = "if_normal" if cma_done else "parallel"
            if not cma_done:
                r4.append("High chance of a single-gene cause: starting exome alongside the microarray saves "
                          "time (ISPD 2022 supports this when the pattern suggests a single-gene disorder).")
        elif m >= SEQUENCE:
            act4 = "if_normal"
            r4.append("Offer if microarray is normal.")
        elif m >= CONSIDER:
            act4 = "consider"
            r4.append("Moderate chance: consider after review by a genetics expert if microarray is normal, "
                      "or if new findings appear on later scans.")
        else:
            act4 = "not_needed"
            r4.append("Low chance for this phenotype: exome is unlikely to help now. Review if new findings appear.")
        r4.append("Trio testing (fetus and both parents) is preferred (ISPD 2022). Genome sequencing can replace "
                  "microarray plus exome in one test; pooled data show about 1% extra yield over exome "
                  "(Shreeve 2024).")
        # Tier 3
        r3 = [panel["reason"]]
        if focus and act4 == "parallel":
            act3 = "not_needed"
            r3.append("Exome is already suggested alongside the microarray: ask the lab to look at the "
                      "first genes in the gene list first.")
        elif focus and act4 != "not_needed":
            act3 = "if_normal"
            r3.append("Choose either a targeted panel or exome analysed in the order of the gene list; a panel "
                      "is acceptable when exome is not available (ISPD 2022). If the panel is negative, go on to exome.")
        else:
            act3 = "not_needed"
        steps.append(Step(3, PLAIN["panel"], act3, 0, m if act3 != "not_needed" else None, r3, panel["sources"] + [d("ispd2022")]))
        steps.append(Step(4, PLAIN["exome"], act4, 0, m, r4, src4))
        # order
        rank = {"first": 1, "next": 2, "parallel": 2, "if_normal": 3, "consider": 4}
        n = 0
        for s in sorted(steps, key=lambda s: (rank.get(s.action, 9), s.tier)):
            if s.action in rank:
                n += 1
                s.order = n
        steps.sort(key=lambda s: s.tier)
        return steps

    @staticmethod
    def _summary(seq: list[Step]) -> str:
        if not seq:
            return "Microarray already done and no further test is suggested now."
        name = {1: "rapid chromosome count test", 2: "microarray", 3: "targeted gene panel", 4: "trio exome"}
        parts = []
        for i, s in enumerate(seq):
            t = name[s.tier]
            if i == 0 and s.action == "consider":
                parts.append(f"consider {t}")
            elif i == 0 and s.action != "first":
                parts.append(t)
            elif s.action == "first":
                parts.append(f"{t} first")
            elif s.action == "next":
                parts.append(f"then {t}")
            elif s.action == "parallel":
                parts.append(f"{t} at the same time")
            elif s.action == "if_normal":
                parts.append(f"then {t} if normal")
            elif s.action == "consider":
                parts.append(f"consider {t} if still unexplained")
        txt = ", ".join(parts)
        if seq[0].action != "first":
            txt = "Next: " + txt
        return txt[:1].upper() + txt[1:] + "."
