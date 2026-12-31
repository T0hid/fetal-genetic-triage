"""Deterministic extractor: dictionary matching, gestational age, measurements.

Whether a finding is present, absent or uncertain, and whether it is about this fetus at all, is decided in context.py.
"""
from __future__ import annotations

import re

from ..kb import KB
from ..search import tokens as _tokens
from . import Extraction, Finding, context, fetal_map


def tokens(text: str) -> list[str]:
    # keep 'abnormal' so 'abnormal X' never matches a plain mention of X
    return _tokens(text, keep_abnormal=True)


GA_PATTERNS = [
    re.compile(r"(\d{1,2})\s*\+\s*(\d)\s*(?:weeks?|wks?|w)?", re.I),
    re.compile(r"(\d{1,2})\s*(?:weeks?|wks?|w)\s*(?:and\s*)?(\d)\s*(?:days?|d)\b", re.I),
    re.compile(r"(\d{1,2}(?:\.\d)?)\s*(?:weeks?|wks?)(?:'|\s)*(?:gestation|GA)?", re.I),
    re.compile(r"\bGA[:\s]*(\d{1,2})\s*(?:w|weeks?)?\s*(\d)?\s*d?", re.I),
]

MIN_SURFACE_CHARS = 5
# Normal scans name these, but HPO has them as labels or synonyms of a finding ("bone tibia" is a synonym of
# "Fractured tibia"). Only wording that says something is wrong may code them.
NORMAL_ANATOMY = re.compile(r"^(?:cavum sept(?:um|i) pellucid(?:um|i)|ductus arteriosus)$", re.I)
CSP = r"(?:cavum sept(?:um|i)(?: pellucid(?:um|i))?|\bcsp\b)"
ABNORMAL_WORD = re.compile(r"abnormal|anomal|defect|malform|dysplas|hypoplas|aplas|absent|agenesis|deform", re.I)


def parse_ga(text: str) -> float | None:
    """The first gestational age in a short text. For a whole report, extract() picks the age at the scan."""
    for pat in GA_PATTERNS:
        m = pat.search(text)
        if m:
            w = float(m.group(1))
            d = m.group(2) if m.lastindex and m.lastindex >= 2 else None
            ga = w + (int(d) / 7 if d else 0)
            if 6 <= ga <= 43:
                return round(ga, 2)
    return None


class RuleExtractor:
    name = "rules"

    def __init__(self, kb: KB, max_ngram: int = 8):
        self.kb = kb
        self.max_ngram = max_ngram
        self.dict: dict[tuple[str, ...], str] = {}
        ont = kb.ont
        visible = set()
        for r in kb.visible_roots:
            visible |= ont.descendants(r)
        # 1) HPO labels and synonyms for prenatally visible terms
        skip = set(kb.visible_roots) | {ont.id_for_label(x) for x in (
            "Fetal anomaly", "Abnormal fetal morphology", "Abnormal fetal physiology",
            "Fetal ultrasound soft marker")}
        for hid in visible - skip:
            t = ont.terms[hid]
            generic = t.name.lower().startswith(("abnormal", "abnormality", "aplasia/hypoplasia"))
            for s in [t.name, *t.synonyms]:
                if len(s) < MIN_SURFACE_CHARS or NORMAL_ANATOMY.match(s):
                    continue
                if t.name.startswith("Fractured ") and s.lower().startswith("bone "):
                    continue
                key = tuple(tokens(s))
                # single words and generic organ-level terms are too ambiguous in free text
                if generic and (len(key) <= 2 or not ABNORMAL_WORD.search(s)):
                    continue
                if len(key) == 1 and s.lower() != t.name.lower():
                    continue
                if key and len(key) <= max_ngram:
                    self.dict.setdefault(key, hid)
        wide = ont.id_for_label("Cavum septum pellucidum")
        for word in ("large", "enlarged", "wide", "widened", "dilated", "prominent", "persistent"):
            for name in ("cavum septum pellucidum", "cavum septi pellucidi", "csp"):
                self.dict.setdefault(tuple(tokens(f"{word} {name}")), wide)
        # 2) report-style phrases override (curated, by label)
        for phrase, hid in kb.lexicon.items():
            key = tuple(tokens(phrase))
            if key:
                self.dict[key] = hid
        self.normal = {tuple(tokens(k)): v for k, v in kb.normal_statements.items()}

    # ---- helpers -------------------------------------------------------
    @staticmethod
    def _tok_spans(text: str) -> list[tuple[str, int, int]]:
        out = []
        for m in re.finditer(r"[A-Za-z0-9+]+", text):
            toks = tokens(m.group(0))
            if toks:
                out.append((toks[0], m.start(), m.end()))
        return out

    # ---- measurements --------------------------------------------------
    # Words allowed between a structure and its number. Any other word means the number belongs to something else.
    _GAP = (r"(?:[\s,:=()~-]|\b(?:measur\w+|is|are|was|were|at|of|the|a|an|both|each|left|right|bilaterally|to|up|with|width|"
            r"diameter|depth|thickness|approximately|about|around|dilated|enlarged|mildly|mild|moderately|moderate|severely|"
            r"severe|borderline|prominent|increased|raised|normal|atri\w+|posterior|horns?|level|transverse|axial|maximum|"
            r"maximal|max|value|measurement|today|now|and|weeks?|wks?|gestation)\b){0,16}?")
    _VENTRICLE = (r"\b(?:lateral (?:cerebral )?ventricles?|cerebral ventricles?|ventricular atri(?:um|a)|ventriculomegaly|"
                  r"(?P<side>(?:left|right) )?(?:ventricles?|atri(?:um|a|al)))\b")
    _CARDIAC = re.compile(r"\b(?:heart|cardiac|aort\w+|pulmonary|tricuspid|mitral|valves?|chambers?|ivc|svc|vena|outflow|"
                          r"end[- ]diastolic|end[- ]systolic|septal|myocard\w+|dimension)\b", re.I)
    _CEREBRAL = re.compile(r"\b(?:lateral|cerebral|brain|intracranial|cranial|head|horns?|ventriculomegaly|cerebell\w+|cisterna|"
                           r"hemispheres?|csp|cavum)\b", re.I)
    _SIZES = {"femur": r"(?:femur(?: length)?s?|femora|\bfl\b)", "long": r"(?:long bones|limbs|humerus|humeri|tibiae?|radius|ulna)",
              "weight": r"(?:efw|estimated fetal weight|abdominal circumference|\bac\b)", "head": r"(?:head circumference|\bhc\b)"}
    _SIZE_WORD = re.compile(r"\b(?:fl|femur|femora|hc|ac|efw|bpd|ofd|crl|tcd|circumference|humerus|humeri|tibiae?|radius|ulna|"
                            r"fibula|weight|biparietal|long bones|cerebell\w+)\b")
    _JOINED = re.compile(r"^(?:[\s,&()]|\b(?:and|both|all|the|are|is|were|was|measurements?|length|head|abdominal|estimated|fetal|"
                         r"diameter|fl|femur|femora|hc|ac|efw|bpd|ofd|circumference|humerus|humeri|tibiae?|radius|ulna|fibula|"
                         r"weight|biparietal|long bones)\b)*$")

    def _millimetres(self, clause: str, sentence: str) -> list[tuple[float, str, bool]]:
        """(largest width, words, sure) for each cerebral ventricle measurement in the clause."""
        out = []
        for m in re.finditer(self._VENTRICLE + self._GAP + r"(\d{1,2}(?:\.\d)?)\s*mm\b", clause):
            before = clause[max(0, m.start() - 12):m.start()]
            if re.search(r"\b(?:third|fourth|3rd|4th|cardiac|double outlet)\s+$", before):
                continue
            brain, heart = self._CEREBRAL.search(m.group(0)) or self._CEREBRAL.search(sentence), self._CARDIAC.search(sentence)
            if heart and not self._CEREBRAL.search(m.group(0)):
                continue
            if m.group("side") and "atri" in m.group(0) and not brain:
                continue  # the right or left atrium is a heart chamber unless the sentence is about the brain
            sure = bool(brain or not m.group("side"))
            v, end = float(m.group(2)), m.end()
            while True:  # "9 mm on the left and 13 mm on the right"
                n = re.match(r"[\s(]*(?:on |at )?(?:the )?(?:left|right)?[\s),/]*(?:and |& |, ?)?(?:on )?(?:the )?(?:left|right)?"
                             r"[\s(:]*(\d{1,2}(?:\.\d)?)\s*mm\b", clause[end:])
                if not n or not re.search(r"left|right|and|&|/", n.group(0)):
                    break
                v, end = max(v, float(n.group(1))), end + n.end()
            out.append((v, clause[m.start():end], sure))
        return out

    def _below_centile(self, clause: str, size: str, limit: int, distance: int = 40) -> str | None:
        """The words that put a measurement below `limit`, when nothing between them is about another one."""
        for m in re.finditer(self._SIZES[size], clause):
            n = re.match(r"([^.;]{0,%d}?)(?:<|\bbelow|\bless than|\bunder)\s*(?:the\s*)?(\d{1,2})(?:st|nd|rd|th)?\s*(?:percentile|centile)"
                         % distance, clause[m.end():])
            if not n or int(n.group(2)) > limit:
                continue
            gap = n.group(1)
            if re.search(r"\b(?:normal|not|above|within|average|appropriate|over)\b|n[’']t\b|>", gap):
                continue
            if self._SIZE_WORD.search(gap) and not self._JOINED.match(gap):
                continue
            return clause[m.start():m.end() + n.end()]
        return None

    def _measurements(self, clause: str, ga: float | None, sentence: str = "") -> list[Finding]:
        L = self.kb.ont.id_for_label
        out: list[Finding] = []
        c = context.lower(clause)
        sizes = context.GA_ANY.sub(lambda m: " " * len(m.group(0)), c)  # "NT at 12+4 weeks was 6.1 mm"

        def worded(label: str, m: re.Match) -> None:  # stated in words, so a "no" can apply
            st = "absent" if re.search(r"\bnot\b|n[’']t\b", m.group(0)) else context.status(clause, m.start(), m.end())[0]
            out.append(Finding(L(label), "", st, clause[m.start():m.end()], ga, "rules"))

        for v, words, sure in self._millimetres(sizes, context.lower(sentence or clause)):
            if v >= 10:
                out.append(Finding(L("Mild fetal ventriculomegaly" if v < 15 else "Ventriculomegaly"), "",
                                   "present" if sure else "uncertain", words, ga, "measurement"))
        m = re.search(r"\bmild\s+(?:(?:isolated|unilateral|bilateral|left|right|sided|borderline|fetal|symmetrical|asymmetrical)[\s-]+)+ventriculomegaly", c)
        if m:  # words between "mild" and the finding, which the dictionary cannot bridge
            worded("Mild fetal ventriculomegaly", m)
        for m in re.finditer(r"(?:nuchal translucency|\bnt\b)" + self._GAP + r"(\d{1,2}(?:\.\d+)?)\s*mm\b", sizes):
            if float(m.group(1)) >= 3.5:
                out.append(Finding(L("Increased nuchal translucency"), "", "present", clause[m.start():m.end()], ga, "measurement"))
        for size, limit, label in (("femur", 5, "Short femur"), ("long", 5, "Short long bone"),
                                   ("weight", 10, "Intrauterine growth retardation"), ("head", 3, "Microcephaly")):
            words = self._below_centile(c, size, limit)
            if words:
                out.append(Finding(L(label), "", "present", words, ga, "measurement"))
        bone = r"\b(femur|femora|femurs|humerus|humeri|long bones?|tibiae|limbs?)(?:\s+lengths?)?"
        be = r"\s+(?:(?:is|are|was|were|appears?|appeared|looks?)(?:n[’']t)?\s+)?(?:not\s+)?(?:(?:both|very|markedly|mildly|slightly|clearly|all)\s+)*"
        m = re.search(bone + be + r"(?:short(?:er|ened|ening)?)\b", c)
        if m:
            worded("Short femur" if m.group(1).startswith("fem") else "Short long bone", m)
        m = re.search(bone + be + r"(?:\w+\s+and\s+)?(?:bowed|bowing|angulated|bent)\b", c)
        if m:
            worded("Femoral bowing" if m.group(1).startswith("fem") else "Bowing of the long bones", m)
        for m in re.finditer(CSP, c):
            words = c[max(0, m.start() - 40):m.start()]
            if re.search(r"\b(?:absent|absence of|agenesis of|missing|large|wide|widened|enlarged|dilated|persistent|abnormal)\s+(?:the\s+)?$", words):
                if re.search(r"\b(?:absent|absence of|agenesis of|missing)\s+(?:the\s+)?$", words):
                    out.append(Finding(L("Absent septum pellucidum"), "", "present", clause[m.start():m.end()], ga, "rules"))
                continue  # the dictionary has the other wordings
            seen, _ = context.status(clause, m.start(), m.end())
            after = c[m.end():]
            if re.match(r"[^,]{0,40}?\babsent\b", after) and not re.search(r"\bnot absent\b", after):
                out.append(Finding(L("Absent septum pellucidum"), "", "present", clause[m.start():m.end()] + after, ga, "rules"))
            elif seen != "present":  # not seen may only mean a poor view
                out.append(Finding(L("Absent septum pellucidum"), "", "uncertain", clause.strip(), ga, "rules"))
            elif re.search(r"\b(?:normal|unremarkable|seen|present|visuali[sz]ed|identified|intact)\b", c):
                out.append(Finding(L("Abnormal septum pellucidum morphology"), "", "absent", clause.strip(), ga, "normal-statement"))
        return out

    def _normals(self, clause: str, ga: float | None) -> list[Finding]:
        out = []
        n = " " + " ".join(tokens(clause)) + " "
        if not re.search(r"\b(normal|unremarkable|appear normal|normally)\b", clause, re.I):
            return out
        if re.search(r"\b(ab)?normal(ity|ities)?\b", clause, re.I) and re.search(r"\babnormal", clause, re.I):
            return out
        for key, hid in self.normal.items():
            if (" " + " ".join(key) + " ") in n:
                out.append(Finding(hid, "", "absent", clause.strip(), ga, "normal-statement"))
        return out

    # ---- main ------------------------------------------------------------
    def _not_this_fetus(self, hid: str) -> bool:
        """Terms that a sentence about the mother still states for this fetus ("mother has reduced fetal movements")."""
        ont = self.kb.ont
        return not any(ont.is_a(hid, ont.id_for_label(x)) for x in ("Abnormality of the amniotic fluid", "Decreased fetal movement"))

    def extract(self, text: str) -> Extraction:
        ex = Extraction(extractor=self.name)
        text = context.unwrap(text)
        found: dict[tuple[str, str], Finding] = {}
        ages: list[tuple[float, str]] = []
        unclear: list[str] = []
        ended_on_other = twins = False
        rows: list[tuple[str, int, str, list[tuple[int, int]], float | None]] = []
        for sentence, history, _ in context.sentences(text):
            others, ended_on_other = context.other_person(sentence, history, ended_on_other)
            here = [a for a in context.ages(sentence) if not any(s <= a[2] < e for s, e in others)]
            ages += [(w, kind) for w, kind, _ in here]
            own = context.scan_ga([(w, kind) for w, kind, _ in here if kind != "size"])[0]
            twins = twins or (not others and bool(context.TWINS.search(sentence)))
            p = 0
            for br in [*context.CLAUSE_BREAK.finditer(sentence), None]:
                e = br.start() if br else len(sentence)
                if sentence[p:e].strip():
                    rows.append((sentence[p:e], p, sentence, others, own))
                p = br.end() if br else e
        ex.ga_weeks, note = context.scan_ga(ages)

        def keep(f: Finding, at: int, others: list[tuple[int, int]], maternal: bool = False) -> None:
            if (maternal or any(s <= at < e for s, e in others)) and self._not_this_fetus(f.hpo_id):
                if f.status != "absent" and f.source != "normal-statement":
                    ex.elsewhere.append(f.hpo_id)
                return
            found.setdefault((f.hpo_id, f.status), f)

        for clause, offset, sentence, others, own in rows:
            ga = own or ex.ga_weeks
            spans = self._tok_spans(clause)
            toks = [s[0] for s in spans]
            i = 0
            while i < len(toks):
                hit = None
                for n in range(min(self.max_ngram, len(toks) - i), 0, -1):
                    key = tuple(toks[i:i + n])
                    if key in self.dict:
                        hit = (n, self.dict[key])
                        break
                if hit:
                    n, hid = hit
                    s, e = spans[i][1], spans[i + n - 1][2]
                    status, not_clear = context.status(clause, s, e)
                    if not_clear:
                        unclear.append(clause[s:e])
                    keep(Finding(hid, "", status, clause[s:e], ga, "rules"), offset + s, others,
                         bool(context.OF_A_PARENT.search(clause[:s])))
                    i += n
                else:
                    i += 1
            for f in [*self._measurements(clause, ga, sentence), *self._normals(clause, ga)]:
                at = context.lower(clause).find(context.lower(f.evidence))  # conflicts are settled in _reconcile
                keep(f, offset + max(at, 0), others)
        ex.findings = _reconcile(self.kb, list(found.values()))
        shown = {f.hpo_id for f in ex.findings if f.status != "absent"}
        fmap = fetal_map(self.kb.ont)
        ex.elsewhere = [x for x in dict.fromkeys(fmap.get(h, h) for h in ex.elsewhere) if x not in shown]
        if ex.elsewhere:
            ex.warnings.append(not_counted(self.kb.ont, ex.elsewhere))
        if unclear:
            ex.warnings.append(f"Not clear whether an earlier \"no\" covers: {', '.join(dict.fromkeys(unclear))}. "
                               "Check its status in the list of findings.")
        if twins:
            ex.warnings.append("The text mentions more than one fetus. Findings are not separated by fetus, so enter one fetus at a time.")
        if note:
            ex.warnings.append(note)
        return ex


def not_counted(ont, terms: list[str]) -> str:
    return (f"Not counted, because the text puts it in a relative or an earlier pregnancy: {', '.join(ont.label(h) for h in terms)}. "
            "Add it if it was seen in this fetus.")


def _reconcile(kb: KB, findings: list[Finding]) -> list[Finding]:
    """Label findings, drop an absent/normal term if a more specific present
    finding sits below it, and keep the most specific of redundant present terms."""
    ont = kb.ont
    fmap = fetal_map(ont)
    findings = [f for f in findings if not _only_names_anatomy(ont, f)]
    for f in findings:
        f.hpo_id = fmap.get(f.hpo_id, f.hpo_id)
        f.label = ont.label(f.hpo_id)
    # one finding per (term, status)
    seen, uniq = set(), []
    for f in findings:
        if (f.hpo_id, f.status) not in seen:
            seen.add((f.hpo_id, f.status))
            uniq.append(f)
    findings = uniq
    present = [f for f in findings if f.status in ("present", "uncertain")]
    out = []
    for f in findings:
        if f.status == "absent" and any(ont.is_a(p.hpo_id, f.hpo_id) for p in present):
            continue  # e.g. "normal heart" but a VSD was reported
        if f.status == "uncertain" and any(p.status == "present" and ont.is_a(p.hpo_id, f.hpo_id) for p in present):
            continue  # stated plainly elsewhere in the text
        if f.status != "absent" and any(
            o is not f and o.status == f.status and o.hpo_id != f.hpo_id and ont.is_a(o.hpo_id, f.hpo_id)
            for o in findings
        ):
            continue  # keep the more specific term
        out.append(f)
    return out


def _only_names_anatomy(ont, f: Finding) -> bool:
    """An AI reader can turn "cavum septum pellucidum seen" into the HPO term of that name, which means a persistent one."""
    if f.source != "llm" or ont.label(f.hpo_id) not in ("Cavum septum pellucidum", "Patent ductus arteriosus"):
        return False
    return not re.search(r"\b(?:large|wide|widened|persist\w*|dilat\w*|enlarged|prominent|cyst\w*|abnormal|increased|patent)\b", f.evidence, re.I)
