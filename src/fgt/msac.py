"""Eligibility check against the proposed MSAC Application 1793 item for prenatal exome or genome sequencing.

Sources: Ratified PICO Confirmation, April 2025 PASC meeting, Application 1793 "Diagnostic genomic
testing for fetal anomalies" (33 pages), and the Public Summary Document for the July 2026 MSAC
meeting. Bare page numbers below refer to the PICO; PSD pages are marked "PSD p.".

Status: MSAC considered the application on 30 July 2026 and deferred its advice on public funding
(PSD p.1). There is no Medicare item. MSAC asked for five things before it reconsiders (PSD p.6):
finalised published results from the PreGen study; further evidence on the impact of testing on
reproductive decision-making, including the timing of decisions regarding termination of pregnancy
and subsequent clinical management; separate items for WES and WGS with appropriate co-claiming
restrictions and requestors, including a clearer definition of "major structural anomaly" on fetal
imaging; the fees, particularly for singleton and trio testing, and the impact of turnaround time on
test cost; and the ethical implications for genetic testing that may lead to reproductive decisions.
Revised economic and financial estimates go via ESC before MSAC reconsiders (PSD p.6). MSAC accepted
safety: it considered the testing unlikely to be inferior to current practice, with no additional
invasive procedures beyond those undertaken as part of current microarray testing (PSD p.1).

The item (p.27 to 28) lists qualifying single anomalies "may include (but not limited to)" and
multi-system anomalies, with no exclusions in the item text. PASC asked for exclusions in an
explanatory note (p.26); the PICO quotes PreGen's exclusions (p.8). We show those as flags, not blocks.
"""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field

PICO_URL = "https://www.msac.gov.au/sites/default/files/2025-06/1793_final_pico_confirmation.pdf"
PSD_URL = "https://www.msac.gov.au/sites/default/files/2026-10/1793_final_psd_-_july_2026.pdf"
STATUS = ("Deferred, so no Medicare item exists. MSAC considered Application 1793 on 30 July 2026 and "
          "deferred its advice on public funding (PSD p.1). Before reconsidering, MSAC asked for five "
          "things (PSD p.6): finalised published PreGen results; further evidence on the impact of testing "
          "on reproductive decision-making, including the timing of decisions regarding termination of "
          "pregnancy and subsequent clinical management; separate items for WES and WGS with appropriate "
          "co-claiming restrictions and requestors, including a clearer definition of 'major structural "
          "anomaly' on fetal imaging; the fees, particularly for singleton and trio testing, and the impact "
          "of turnaround time on test cost; and the ethical implications for genetic testing that may lead "
          "to reproductive decisions. Revised estimates go via ESC first. Check msac.gov.au for the current "
          "status.")

# Section 4. ESC advised reducing the PICO's 5 mm nuchal translucency threshold to 3.5 mm to align with
# eligibility for current MBS item 73388, and MSAC agreed with ESC and the department, because a higher
# threshold than 73388 would leave patients eligible for microarray but not for prenatal WES or WGS
# (PSD p.4). The April 2025 PICO text still reads "5mm or greater" (p.27). pathway.py already uses 3.5 mm
# from C-Obs 35 p.27, so the two modules now agree.
NT_THRESHOLD_MM = 3.5

# label -> (category key, plain name); order matters (first match wins for a finding)
CATEGORY = {
    "hydrops": "hydrops fetalis (item c.v)",
    "genitalia": "ambiguous genitalia (item c.vi)",
    "nt": "first-trimester nuchal translucency 3.5 mm or more (item c.iv, threshold as amended by MSAC)",
    "fgr": "growth restriction under the 1st centile without placental insufficiency (item c.vii)",
    "skeletal": "skeletal dysplasia, including unexplained long bones under the 1st centile (item c.iii)",
    "brain": "significant brain anomaly (item c.i)",
    "cardiac": "significant heart anomaly (item c.ii)",
    "renal": "significant kidney anomaly (item c.ii)",
    "gi": "significant gut anomaly (item c.ii)",
    "other": "other significant single anomaly (item c.viii)",
    "multi": "anomalies in more than one organ system (item d)",
}
ROOTS = {  # HPO labels resolved at start-up
    "hydrops": "Hydrops fetalis", "genitalia": "Ambiguous genitalia", "nt": "Increased nuchal translucency",
    "hygroma": "Cystic hygroma", "fgr": "Intrauterine growth retardation", "dysplasia": "Skeletal dysplasia",
    "short_long": "Short long bone", "skeletal": "Abnormality of the skeletal system",
    "brain": "Abnormal brain morphology", "cardiac": "Abnormal heart morphology",
    "great_vessels": "Abnormal morphology of the great vessels",
    "renal": "Abnormality of the kidney", "gi": "Abnormality of the gastrointestinal tract",
    "asd": "Atrial septal defect", "vsd": "Ventricular septal defect", "pda": "Patent ductus arteriosus",
    "mild_vm": "Mild fetal ventriculomegaly", "cloaca": "Cloacal abnormality",
}
YIELD_MEANING = ("Chance that microarray plus exome, or genome alone, finds a genetic cause, "
                 "if the chromosome count is normal.")
YIELD_MEANING_CMA = "Chance that exome or genome finds a single-gene cause, now that microarray is normal."
VERDICT = {
    "meets": "Meets the draft MSAC item",
    "meets_excluded": "Meets the draft item, but a PreGen exclusion applies",
    "grey": "Grey zone: depends on the clinical geneticist",
    "not_eligible": "Not eligible under the draft item",
}


def plain(s: str) -> str:
    """A rule sentence without page or item references, for the one-line reason."""
    s = re.sub(r"\s*\((?:item [^)]*|[^)]*\bp\.\s?\d[^)]*|our reading[^)]*)\)", "", s or "")
    return re.sub(r"\bthe item\b", "the rule", s).replace(" .", ".").strip().rstrip(".")


def _first(s: str) -> str:
    return re.split(r"(?<=\.)\s", s)[0].rstrip(".")


def answer(verdict: str, met: list, grey: list, not_met: list, excl: list) -> dict:
    """Plain answer to 'Should this case be sequenced?', shared by the web page, PDF and CLI."""
    gen = "A clinical geneticist decides."
    if verdict == "meets":
        return {"word": "Yes", "tone": "yes", "reason": f"The findings meet the draft funding rules: {plain(met[0])}."}
    if verdict == "meets_excluded":
        x = plain(excl[0])
        return {"word": "Maybe", "tone": "maybe",
                "reason": f"The findings meet the draft funding rules, but this may not apply: {x[:1].lower() + x[1:]}. {gen}"}
    if verdict == "grey":
        return {"word": "Maybe", "tone": "maybe", "reason": f"{_first(plain(grey[0]))}. {gen}"}
    why = (not_met or excl or [""])[0]
    return {"word": "No", "tone": "no",
            "reason": (f"{_first(plain(why))}, so the draft funding rules are unlikely to apply." if why
                       else "No finding meets the draft funding rules.")}


@dataclass
class Context:
    funded_genome: bool = False
    trio_available: bool = True
    nt_mm: float | None = None
    long_bone_centile: float | None = None
    growth_centile: float | None = None
    placental_insufficiency: bool | None = None
    nongenetic_cause: bool = False
    malformation_complex: bool = False

    @classmethod
    def of(cls, d: dict | None) -> "Context":
        d = d or {}
        return cls(**{k: d[k] for k in cls.__dataclass_fields__ if k in d})


@dataclass
class Eligibility:
    verdict: str
    label: str
    line: str
    met: list[str] = field(default_factory=list)
    grey: list[str] = field(default_factory=list)
    not_met: list[str] = field(default_factory=list)
    exclusions: list[str] = field(default_factory=list)
    expected_yield: float | None = None
    yield_text: str = ""
    test: str = ""
    status: str = STATUS
    source: dict = field(default_factory=lambda: {
        "cite": ("MSAC Application 1793, Diagnostic genomic testing for fetal anomalies. Ratified PICO "
                 "Confirmation, April 2025 PASC meeting; Public Summary Document, July 2026 MSAC meeting."),
        "url": PICO_URL, "psd_url": PSD_URL})
    notes: list[str] = field(default_factory=list)


class MsacCheck:
    def __init__(self, kb, soft_markers: set[str]):
        self.kb = kb
        self.soft = soft_markers
        self.id = {}
        for k, lab in ROOTS.items():
            try:
                self.id[k] = kb.ont.id_for_label(lab)
            except KeyError:
                self.id[k] = None

    def _is(self, q: str, key: str) -> bool:
        if key == "short_long" and q in self.kb.short_long_bone:
            return True  # HPO files "Short fetal femur length" outside "Short long bone"
        r = self.id.get(key)
        return bool(r) and r in self.kb.ont.ancestors(q)

    def _soft(self, q: str) -> bool:
        return q in self.soft or self.kb.is_soft_marker(q)

    def run(self, present: list[str], shares: dict, ctx: Context, cnv: float | None = None,
            mono: float | None = None, cma_done: bool = False) -> dict:
        met, grey, not_met, excl, notes = [], [], [], [], []
        structural = [q for q in present if not self._soft(q)]
        lab = self.kb.ont.label

        def add(lst, txt):
            if txt not in lst:
                lst.append(txt)

        n_skel = sum(1 for q in structural if self._is(q, "skeletal"))
        for q in structural:
            if self._is(q, "hydrops"):
                add(met, CATEGORY["hydrops"])
            elif self._is(q, "genitalia"):
                add(met, CATEGORY["genitalia"])
            elif self._is(q, "nt"):
                if ctx.nt_mm is None:
                    add(grey, "Increased nuchal translucency: enter the measurement; the rule needs 3.5 mm or "
                              "more (PSD p.4; the April 2025 PICO text still says 5 mm, p.27).")
                elif ctx.nt_mm >= NT_THRESHOLD_MM:
                    add(met, CATEGORY["nt"])
                else:
                    add(not_met, f"Nuchal translucency {ctx.nt_mm:g} mm is below the {NT_THRESHOLD_MM:g} mm "
                                 "threshold MSAC accepted in July 2026 (PSD p.4).")
            elif self._is(q, "hygroma"):
                add(grey, "Cystic hygroma is not named in the item. It may qualify as nuchal translucency "
                          "3.5 mm or more, or as hydrops, if the scan shows that (our reading, not stated in "
                          "the PICO).")
            elif self._is(q, "fgr"):
                if ctx.growth_centile is None or ctx.placental_insufficiency is None:
                    add(grey, "Growth restriction: the item needs size under the 1st centile and no sign of placental "
                              "insufficiency (p.27). Enter both to decide.")
                elif ctx.growth_centile < 1 and ctx.placental_insufficiency is False:
                    add(met, CATEGORY["fgr"])
                else:
                    add(not_met, "Growth restriction does not meet the item: it needs under the 1st centile and no "
                                 "placental insufficiency (p.27).")
            elif self._is(q, "dysplasia"):
                add(met, CATEGORY["skeletal"])
            elif self._is(q, "short_long"):
                if ctx.long_bone_centile is not None and ctx.long_bone_centile < 1:
                    add(met, CATEGORY["skeletal"])
                elif n_skel >= 2:
                    add(met, CATEGORY["skeletal"])
                    add(notes, "Skeletal: short long bones with other skeletal findings were taken as evidence of "
                               "skeletal dysplasia (our reading of item c.iii).")
                elif ctx.long_bone_centile is not None:
                    add(not_met, f"Long bones at the {ctx.long_bone_centile:g}th centile: the item names under the "
                                 "1st centile (p.27).")
                else:
                    add(grey, "Short long bones: the item names under the 1st centile (p.27). Enter the centile.")
            elif self._is(q, "skeletal"):
                add(grey if n_skel < 2 else met,
                    CATEGORY["skeletal"] if n_skel >= 2 else
                    f"{lab(q)}: a single skeletal finding; counts if it is evidence of skeletal dysplasia (p.27).")
            elif self._is(q, "brain"):
                add(met, CATEGORY["brain"])
            elif self._is(q, "cardiac") or self._is(q, "great_vessels"):
                add(met, CATEGORY["cardiac"])  # great vessel anomalies (e.g. arch) read as heart anomaly
            elif self._is(q, "renal"):
                add(met, CATEGORY["renal"])
            elif self._is(q, "gi"):
                add(met, CATEGORY["gi"])
            elif self.kb.group_of(q):
                add(met, f"{lab(q)}: {CATEGORY['other']}")
                add(notes, "Item c.viii, 'other significant single anomalies', is a catch-all: a significant "
                           "single anomaly can qualify even when it matches none of c.i to c.vii (p.27). This "
                           "makes the real item broader than the categories above. 'Significant' is not defined "
                           "in the PICO, and MSAC asked for a clearer definition of 'major structural anomaly' "
                           "on fetal imaging before it reconsiders (PSD p.6).")
        if (ctx.long_bone_centile is not None and ctx.long_bone_centile < 1
                and any(self._is(q, "short_long") for q in present if q not in structural)):
            add(met, CATEGORY["skeletal"])  # named in the item even though short femur alone is a soft marker
            structural = structural + [q for q in present if self._is(q, "short_long") and q not in structural]
        # Increased NT and cystic hygroma are markers, not an organ system: they do not count towards item d
        # (more than one organ system) unless NT 3.5 mm or more qualified on its own (item c.iv).
        markers = {q for q in structural if self._is(q, "hygroma") or (self._is(q, "nt") and CATEGORY["nt"] not in met)}
        systems = {self.kb.group_of(q) for q in structural if q not in markers} - {None}
        if len(systems) >= 2:
            met.insert(0, CATEGORY["multi"])
        if present and not structural and ctx.long_bone_centile is None and any(
                self._is(q, "short_long") for q in present):
            add(grey, "Short long bones: the item names unexplained long bones under the 1st centile (p.27). "
                      "Enter the centile.")
        elif present and not structural:
            add(not_met, "Only soft markers were found. These are usually not structural anomalies "
                         "(RANZCOG C-Obs 35, p.28), so the item is unlikely to apply.")

        # PreGen exclusions quoted in the PICO (p.8), shown as flags
        if ctx.nongenetic_cause:
            excl.append("Likely non-genetic cause (infection, teratogen or poorly controlled diabetes).")
        if ctx.malformation_complex or any(self._is(q, "cloaca") for q in present):
            excl.append("Recognised malformation complex with no known gene (for example limb body wall complex, "
                        "pentalogy of Cantrell, cloacal anomaly).")
        heart = [q for q in structural if self._is(q, "cardiac")]
        if structural and len(heart) == len(structural) and all(
                any(self._is(q, k) for k in ("asd", "vsd", "pda")) for q in heart):
            excl.append("Apparently isolated ASD, VSD or PDA (low yield).")
        if present and all(self._is(q, "mild_vm") for q in present):
            excl.append("Isolated mild ventriculomegaly without other brain malformation.")

        if met and excl:
            verdict = "meets_excluded"
        elif met:
            verdict = "meets"
        elif grey and not excl:
            verdict = "grey"
        else:
            verdict = "not_eligible"

        # The one yield shown everywhere (web, PDF, CLI, packet). Microarray already normal: exome or genome
        # can only add a single-gene cause. Otherwise: a copy number change, else a single-gene cause.
        c = 0.0 if cma_done else (cnv or 0.0)
        m = mono or 0.0
        y = round(c + (1 - c) * m, 3)
        a = shares.get("aneuploidy")
        if cma_done:
            ytxt = (f"Microarray is already normal, so this is the chance that exome or genome sequencing finds a "
                    f"single-gene cause: about {y:.0%}.")
        else:
            ytxt = (f"About {y:.0%}: copy number change {c:.0%}, plus single-gene cause {m:.0%} if there is no copy "
                    "number change.")
        ytxt += (" For comparison, the PICO expects about 35 to 40% for exome plus microarray and about 40% for "
                 "genome across all eligible pregnancies (p.11).")
        if a and not cma_done:
            ytxt += f" Not included: a whole chromosome change, about {a:.0%}, which the first test looks for."
        if verdict == "not_eligible":
            test = ""
        elif ctx.trio_available:
            test = "Trio testing (fetus and both parents), proposed item AAAA (PICO p.27)"
        else:
            test = "Singleton testing (fetus only), proposed item BBBB (PICO p.28)"
        head = VERDICT[verdict]
        why = (met[0] if met else (excl[0] if excl and verdict == "not_eligible" else
                                   (grey[0] if grey else (not_met[0] if not_met else "no qualifying finding"))))
        if verdict == "meets_excluded":
            why = f"{met[0]}; but: {excl[0]}"
        line = f"{head}: {why.rstrip('.')}. Expected yield about {y:.0%}."
        if excl:
            notes.append("Exclusions are PreGen study rules quoted in the PICO (p.8). The draft item itself lists "
                         "none, and PASC asked for them in an explanatory note (p.26), so they are flags, not rules.")
        notes.append("Parental availability decides which item applies, and is a condition of the item rather "
                     "than a preference: both biological parents available for testing means item AAAA (trio, "
                     "p.27), one or both unavailable means item BBBB (singleton, p.28). Neither may be claimed "
                     "in conjunction with the other, and each is applicable once per fetus.")
        notes.append("Requestor: under the PICO the item is requested by a consultant clinical geneticist, or a "
                     "consultant obstetrician in consultation with a clinical geneticist (p.27 to 28). MSAC took "
                     "a different position in July 2026. Noting that the proposed MBS descriptors asked for a "
                     "specialist or consultant physician, and to avoid unnecessary testing, MSAC considered it "
                     "would be more appropriate for the requestors to be clinical geneticists or specialist "
                     "obstetricians with Certification in Maternal Fetal Medicine or Certification in Obstetrical "
                     "and Gynaecological Ultrasound (PSD p.4).")
        out = asdict(Eligibility(verdict, head, line, met, grey, not_met, excl, y, ytxt, test, notes=notes))
        out["item"] = "" if verdict == "not_eligible" else ("AAAA" if ctx.trio_available else "BBBB")
        out["item_rule"] = ("Item AAAA (trio) requires that both biological parents are available for testing. "
                            "Item BBBB (singleton) requires that one or both are unavailable. The two cannot be "
                            "claimed in conjunction, and each is applicable once per fetus (p.27 to 28).")
        out["answer"] = answer(verdict, met, grey, not_met, excl)
        out["yield_label"] = f"{y:.0%}"
        out["yield_meaning"] = YIELD_MEANING_CMA if cma_done else YIELD_MEANING
        return out
