"""Deterministic extractor: dictionary matching, negation, gestational age, measurements.

Negation follows the NegEx idea (Chapman et al. 2001, doi:10.1006/jbin.2001.1029):
trigger phrases before or after a finding, limited to the same clause.
"""
from __future__ import annotations

import re

from ..kb import KB
from ..search import normalise
from ..search import tokens as _tokens


def tokens(text: str) -> list[str]:
    # keep 'abnormal' so 'abnormal X' never matches a plain mention of X
    return _tokens(text, keep_abnormal=True)
from . import Extraction, Finding, fetal_map

PRE_NEG = ["no evidence of", "no sonographic evidence of", "no signs of", "no", "not", "without",
           "negative for", "free of", "rules out", "ruled out", "excludes", "no features of"]
POST_NEG = ["not seen", "not identified", "not detected", "not demonstrated", "not visualised",
            "not visualized", "was excluded", "were excluded", "is excluded", "are excluded",
            "ruled out", "not present", "not evident", "is not seen", "are not seen"]
UNCERTAIN = ["possible", "possibly", "suspected", "suspicion of", "suspicious for", "query",
             "cannot be excluded", "cannot exclude", "can not be excluded", "probable",
             "likely", "questionable", "equivocal", "?"]
CLAUSE_BREAK = re.compile(r"(?<!\d)\.|\.(?!\d)|[;:\n]| but | however |, although | although | whereas ")

GA_PATTERNS = [
    re.compile(r"(\d{1,2})\s*\+\s*(\d)\s*(?:weeks?|wks?|w)?", re.I),
    re.compile(r"(\d{1,2})\s*(?:weeks?|wks?|w)\s*(?:and\s*)?(\d)\s*(?:days?|d)\b", re.I),
    re.compile(r"(\d{1,2}(?:\.\d)?)\s*(?:weeks?|wks?)(?:'|\s)*(?:gestation|GA)?", re.I),
    re.compile(r"\bGA[:\s]*(\d{1,2})\s*(?:w|weeks?)?\s*(\d)?\s*d?", re.I),
]

MIN_SURFACE_CHARS = 5
ABNORMAL_WORD = re.compile(r"abnormal|anomal|defect|malform|dysplas|hypoplas|aplas|absent|agenesis|deform", re.I)


def parse_ga(text: str) -> float | None:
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
                if len(s) < MIN_SURFACE_CHARS:
                    continue
                key = tuple(tokens(s))
                # single words and generic organ-level terms are too ambiguous in free text
                if generic and (len(key) <= 2 or not ABNORMAL_WORD.search(s)):
                    continue
                if len(key) == 1 and s.lower() != t.name.lower():
                    continue
                if key and len(key) <= max_ngram:
                    self.dict.setdefault(key, hid)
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

    @staticmethod
    def _has(phrases: list[str], text: str) -> bool:
        t = " " + normalise(text) + " "
        return any((" " + p + " ") in t or (p == "?" and "?" in text) for p in phrases)

    def _status(self, clause: str, start: int, end: int) -> str:
        before, after = clause[:start], clause[end:]
        after_seg = after.split(",", 1)[0]
        b_words = normalise(before).split()[-6:]
        if self._has(PRE_NEG, " ".join(b_words)):
            return "absent"
        if self._has(POST_NEG, " ".join(normalise(after_seg).split()[:5])):
            return "absent"
        if self._has(UNCERTAIN, " ".join(b_words)) or self._has(UNCERTAIN, after_seg[:40]):
            return "uncertain"
        return "present"

    # ---- measurements --------------------------------------------------
    def _measurements(self, clause: str, ga: float | None) -> list[Finding]:
        L = self.kb.ont.id_for_label
        out: list[Finding] = []
        c = clause.lower()
        m = re.search(r"(?:lateral ventricles?|ventricles?|atri(?:um|al)|ventricular atrium)[^0-9]{0,40}(\d{1,2}(?:\.\d)?)\s*mm", c)
        if m:
            v = float(m.group(1))
            if 10 <= v < 15:
                out.append(Finding(L("Mild fetal ventriculomegaly"), "", "present", m.group(0), ga, "measurement"))
            elif v >= 15:
                out.append(Finding(L("Ventriculomegaly"), "", "present", m.group(0), ga, "measurement"))
        m = re.search(r"\bmild\s+(?:(?:isolated|unilateral|bilateral|left|right|sided|borderline|fetal|symmetrical|asymmetrical)[\s-]+)+ventriculomegaly", c)
        if m:  # words between "mild" and the finding, which the dictionary cannot bridge
            out.append(Finding(L("Mild fetal ventriculomegaly"), "", self._status(clause, m.start(), m.end()), m.group(0), ga, "rules"))
        m = re.search(r"(?:nuchal translucency|\bnt\b)[^0-9]{0,25}(\d(?:\.\d)?)\s*mm", c)
        if m and float(m.group(1)) >= 3.5:
            out.append(Finding(L("Increased nuchal translucency"), "", "present", m.group(0), ga, "measurement"))
        m = re.search(r"(?:femur length|\bfl\b)[^.;]{0,40}?(?:<|below|less than)\s*(?:the\s*)?(\d{1,2})(?:st|nd|rd|th)?\s*(?:percentile|centile)", c)
        if m and int(m.group(1)) <= 5:
            out.append(Finding(L("Short femur"), "", "present", m.group(0), ga, "measurement"))
        m = re.search(r"(?:long bones|limbs|humerus|humeri|tibia|radius|ulna)[^;]{0,40}?(?:<|below|less than)\s*(?:the\s*)?(\d{1,2})(?:st|nd|rd|th)?\s*(?:percentile|centile)", c)
        if m and int(m.group(1)) <= 5:
            out.append(Finding(L("Short long bone"), "", "present", m.group(0), ga, "measurement"))
        bone = r"(femur|femora|femurs|humerus|humeri|long bones|tibiae|limbs)"
        m = re.search(bone + r"\s+(?:is|are|appear|appears|look|looks)?\s*(?:very\s+|markedly\s+)?(short|shortened)", c)
        if m:
            lab = "Short femur" if m.group(1).startswith("fem") else "Short long bone"
            out.append(Finding(L(lab), "", "present", m.group(0), ga, "rules"))
        m = re.search(bone + r"\s+(?:is|are|appear|appears)?\s*(?:\w+\s+and\s+)?(bowed|angulated|bent)", c)
        if m:
            lab = "Femoral bowing" if m.group(1).startswith("fem") else "Bowing of the long bones"
            out.append(Finding(L(lab), "", "present", m.group(0), ga, "rules"))
        m = re.search(r"(?:efw|estimated fetal weight|abdominal circumference|\bac\b)[^.;]{0,40}?(?:<|below|less than)\s*(?:the\s*)?(\d{1,2})(?:st|nd|rd|th)?\s*(?:percentile|centile)", c)
        if m and int(m.group(1)) <= 10:
            out.append(Finding(L("Intrauterine growth retardation"), "", "present", m.group(0), ga, "measurement"))
        m = re.search(r"(?:head circumference|\bhc\b)[^.;]{0,40}?(?:<|below|less than)\s*(?:the\s*)?(\d{1,2})(?:st|nd|rd|th)?\s*(?:percentile|centile)", c)
        if m and int(m.group(1)) <= 3:
            out.append(Finding(L("Microcephaly"), "", "present", m.group(0), ga, "measurement"))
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
    def extract(self, text: str) -> Extraction:
        ex = Extraction(extractor=self.name)
        ex.ga_weeks = parse_ga(text)
        found: dict[tuple[str, str], Finding] = {}
        for clause in CLAUSE_BREAK.split(text):
            if not clause.strip():
                continue
            ga = parse_ga(clause) or ex.ga_weeks
            spans = self._tok_spans(clause)
            toks = [s[0] for s in spans]
            i = 0
            matched_any = False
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
                    status = self._status(clause, s, e)
                    f = Finding(hid, "", status, clause[s:e], ga, "rules")
                    found.setdefault((hid, status), f)
                    matched_any = True
                    i += n
                else:
                    i += 1
            for f in self._measurements(clause, ga):
                found.setdefault((f.hpo_id, f.status), f)
            if True:  # conflicts with present findings are removed in _reconcile
                for f in self._normals(clause, ga):
                    found.setdefault((f.hpo_id, f.status), f)
        ex.findings = _reconcile(self.kb, list(found.values()))
        return ex


def _reconcile(kb: KB, findings: list[Finding]) -> list[Finding]:
    """Label findings, drop an absent/normal term if a more specific present
    finding sits below it, and keep the most specific of redundant present terms."""
    ont = kb.ont
    fmap = fetal_map(ont)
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
        if f.status != "absent" and any(
            o is not f and o.status == f.status and o.hpo_id != f.hpo_id and ont.is_a(o.hpo_id, f.hpo_id)
            for o in findings
        ):
            continue  # keep the more specific term
        out.append(f)
    return out
