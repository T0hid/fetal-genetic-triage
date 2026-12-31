"""What a report sentence says about a finding: whether it was seen, whose finding it is, and when.

Three questions the finding dictionary cannot answer on its own:

- status(): present, absent or uncertain. NegEx idea (Chapman et al. 2001, doi:10.1006/jbin.2001.1029),
  with the reach of a "no" set by the wording. "No A, B or C" covers all three. "No A, B" is not clear, so B
  is marked uncertain and named in a warning.
- other_person(): spans about a relative or an earlier pregnancy, which are not findings in this fetus.
- scan_ga(): the age at the scan being reported, when the text gives more than one.
"""
from __future__ import annotations

import re

SENTENCE_BREAK = re.compile(r"(?<!\d)\.|\.(?!\d)|[;\n]|(?<=\w\?)(?=\s+[A-Z])")
# "Cleft lip: none", "Heart: normal" and "NT: 4.2 mm" stay in one piece; any other colon starts a new clause
_VALUE = r"(?:(?:(?:right|left|both|approximately)\s*)?\d|none|nil|absent|negative|excluded|normal|not\b|no\s*(?:[.;,\n]|$))"
CLAUSE_BREAK = re.compile(rf":(?!\s*{_VALUE})| but (?!(?:cannot|can ?not|could not|not)\b[^,;]*\b(?:excluded|ruled out)\b)| however |, although | although | whereas ", re.I)
_WRAPPED = re.compile(r"((?:\b(?:no|not|of|the|a|an|and|or|nor|with|without|for|is|are|was|were|in|at|to|evidence|signs|"
                      r"possible|suspected|mild|bilateral|left|right|previous|prior)|,))[ \t]*\n[ \t]*(?=\S)", re.I)


def unwrap(text: str) -> str:
    """Join a line that was cut in mid-sentence, so that "no evidence of / hydrops" stays one statement."""
    return _WRAPPED.sub(lambda m: m.group(1) + " ", text)


def lower(text: str) -> str:
    """Lower case with every character position kept."""
    return "".join(c.lower() if len(c.lower()) == 1 else c for c in text)


# ---- present, absent or uncertain ---------------------------------------------------------------------------

_SEEN = (r"(?:seen|identified|detected|demonstrated|visuali[sz]ed|present|evident|shown|noted|found|observed|"
         r"apparent|confirmed|recogni[sz]ed)")
_ADV = r"(?:(?:clearly|definitely|convincingly|well|obviously|currently|now|also|today|adequately|fully)\s+)*"
_NOT = r"(?:\bnot|\b\w+n[’']t)"
# "not" is about the word before it, or is no denial at all
_NOT_A_CUE = (r"(?:only|isolated|" + _SEEN[3:-1] + r"|assessed|examined|evaluated|measured|obtained|possible|able|open\w*|"
              r"mov\w+|clear\w*|well|fully|adequate\w*|optimal\w*|normal\w*|excluded?|ruled?|been|be|yet|done|performed|"
              r"unusual|uncommon|known|related|changed|progressed|resolved|improved|reassuring|formed|fused|closed|"
              r"complete\w*|tested|recorded|reported|certain|sure|necessarily|just|merely)\b")
DENIAL = re.compile(
    r"\bno\b(?!\s*[.:])|\bwithout\b|\bnegative for\b|\bfree (?:of|from)\b|\brules out\b|\bruled out\b|\bruling out\b|"
    r"\bexcludes\b|\bexcluded\b|\bexcluding\b|\babsence of\b|\black of\b|\bneither\b|\bnor\b|"
    + _NOT + r"\s+(?!" + _NOT_A_CUE + r")", re.I)
# "no change in the ventriculomegaly" says it is still there
_STILL_THERE = re.compile(r"no\s+(?:\w+\s+){0,3}?(?:change|increase|progress\w*|improvement|resolution|reduction|decrease|"
                          r"worsening|cause|reason|explanation|doubt|difference|need)\b", re.I)
_NO_OBJECT = re.compile(r"\s*(?:$|[,)]|(?:and|on|at|by|in|today|previously)\b)", re.I)
# the denial stops here
_SCOPE_END = re.compile(
    r"\b(?:apart from|aside from|except(?:ing)?|exception of|other than|besides|despite|though|because|which|while|"
    r"showing|shows|showed|revealing|revealed)\b|\band\s+(?:the|there|a|an|it|this|also)\b|"
    r"(?<!previously )(?<!earlier )\b" + _SEEN + r"\b(?!\s+(?:of|to suggest|suggesting|suggestive|consistent)\b)", re.I)
_EITHER = re.compile(r"\b(?:or|nor)\b", re.I)
_STATED = re.compile(r"\b(?:normal|unremarkable|is|are|was|were|has|have|appears?|looks?|measur\w+|persists?|" + _SEEN[3:-1] + r")\b|\d", re.I)
_DESCRIBED = re.compile(r"\b(?:mild|moderate|severe|marked|gross|large|small|bilateral|unilateral|left|right|isolated|"
                        r"multiple|several|subtle)\b", re.I)
_OPEN_BEFORE = re.compile(
    r"(?:\b(?:cannot|can ?not|could not|unable to|not possible to|impossible to|difficult to)|\b\w+n[’']t)\s+(?:\w+ly\s+)?"
    r"(?:exclude|rule out)\b|\b(?:to|please|should|must)\s+(?:exclude|rule out)\b|^\W*(?:exclude|rule out)\b|"
    r"\b(?:look(?:ing)?|assess|screen|monitor|surveillance|watch|check(?:ed)?)\s+for\b|\brisks? (?:of|for)\b", re.I)
_DOUBT = re.compile(r"\b(?:possible|possibly|suspected|suspicion of|suspicious for|query|probable|probably|likely|unlikely|"
                    r"questionable|equivocal)\b(?!\s+(?:due|secondary|related|caused|because)\b)|(?:^|(?<=[\s(]))\?(?=\s*(?:\w|$))", re.I)
_DOUBT_AFTER = re.compile(r"^(?:(?!\b(?:and|with|plus)\b)[^,]){0,40}?" + _DOUBT.pattern.split("|(?:^|")[0] + r"|^\s*\?\s*(?:$|[,.)])|^\?", re.I)
_OPEN_AFTER = re.compile(
    r"^\W*(?:\w+\W+){0,4}?(?:(?:cannot|can ?not|could not|\w+n[’']t|not)\s+(?:been\s+|be\s+)?(?:\w+ly\s+)?(?:been\s+|be\s+)?"
    r"(?:excluded|ruled out)\b)", re.I)
_DENIED_AFTER = re.compile(
    r"^(?P<gap>\W*(?:\w+[^\w,]+){0,5}?)(?:(?:is|are|was|were|has|have|had|been|be|could|can|did)\s+)*"
    r"(?:(?:" + _NOT + r")\s+(?:been\s+|be\s+)?" + _ADV + _SEEN + r"\b|" + _NOT + r"\s+(?:appear|seem)\b|"
    r"(?:is|are|was|were|has been|have been)\s+(?:\w+ly\s+)?(?:excluded|ruled out|absent)\b|(?:excluded|ruled out)\b)", re.I)
_DENIED_VALUE = re.compile(r"^\s*[:=(-]?\s*(?:none|nil|absent|negative|excluded|no|not present)\s*(?:$|[.,;)])", re.I)
# another structure stands between the finding and the "not seen", so the "not seen" is about that structure
_STRUCTURE = re.compile(r"\b(?:stomach|bladder|corpus|callosum|cavum|csp|kidneys?|nasal|cerebell\w+|vermis|femurs?|hands?|"
                        r"feet|foot|fingers?|gall ?bladder|thymus|spine|heart|chamber|outflow|brain|diaphragm|genitalia|"
                        r"movements?|cisterna|profile|face)\b", re.I)


def _words(s: str) -> int:
    return len(re.findall(r"[A-Za-z0-9]+", s))


def _last(pattern: re.Pattern, text: str) -> re.Match | None:
    return max(pattern.finditer(text), key=re.Match.start, default=None)


def _last_denial(text: str) -> re.Match | None:
    """The last denial in `text` that has something to deny."""
    hit = None
    for m in DENIAL.finditer(text):
        if m.group(0).lower().startswith("no") and _STILL_THERE.match(text, m.start()):
            continue
        if _NO_OBJECT.match(text, m.end()) and m.end() < len(text.rstrip()):
            continue
        hit = m
    return hit


def _denied_by_list(clause: str, seg_start: int, start: int, end: int) -> tuple[str | None, bool]:
    """A denial in an earlier part of a comma list. Returns (status, not clear)."""
    parts, p = [], 0
    for s in clause.split(","):
        parts.append((p, p + len(s)))
        p += len(s) + 1
    k = next(i for i, (a, _) in enumerate(parts) if a == seg_start)
    for j in range(k - 1, -1, -1):
        a, b = parts[j]
        seg = clause[a:b]
        d = _last_denial(seg + " ")
        if d is None:
            if _STATED.search(seg):
                return None, False  # a full statement stands in between
            continue
        if not seg[d.end():].strip() or _SCOPE_END.search(seg, d.end()):
            return None, False
        if _SCOPE_END.search(clause[parts[k][0]:start]):
            return None, False
        last = None  # the part that closes a list with "or"
        for m in range(j + 1, len(parts)):
            part = clause[parts[m][0]:parts[m][1]]
            if _EITHER.search(part) and not _DOUBT.search(part):
                last = m
                break
            if _STATED.search(part):
                break
        if last is not None:
            return ("absent", False) if k <= last else (None, False)
        own = clause[parts[k][0]:parts[k][1]]
        rest = own[:start - parts[k][0]] + " " + own[end - parts[k][0]:]
        repeated = j > 0 and _last_denial(clause[parts[j - 1][0]:parts[j - 1][1]] + " ") is not None
        if repeated or _STATED.search(rest) or _DESCRIBED.search(own):
            return None, False
        return "uncertain", True
    return None, False


def status(clause: str, start: int, end: int) -> tuple[str, bool]:
    """(present | absent | uncertain, True when the reach of an earlier "no" is not clear)."""
    seg_start = clause.rfind(",", 0, start) + 1
    seg_end = clause.find(",", end)
    before, after = clause[seg_start:start], clause[end:seg_end if seg_end >= 0 else len(clause)]
    o = _last(_OPEN_BEFORE, before)
    if o is not None and _words(before[o.end():]) <= 6 and not _SCOPE_END.search(before, o.end()):
        return "uncertain", False
    d = _last_denial(before)
    if d is not None and not _SCOPE_END.search(before, d.end()) and (
            _words(before[d.end():]) <= 8 or _EITHER.search(before, d.end())):
        return "absent", False
    if _OPEN_AFTER.match(after):
        return "uncertain", False
    n = _DENIED_AFTER.match(after)
    if (n and not _STRUCTURE.search(n.group("gap")) and not _STATED.search(n.group("gap"))) or _DENIED_VALUE.match(after):
        return "absent", False
    if seg_end >= 0 and not _STATED.search(after):  # "A, B and C were not seen"
        for part in clause[seg_end + 1:].split(","):
            m = re.match(r"(?P<item>[^,]*?\b(?:and|or)\b\s+(?:\w+\s+){1,4}?)(?=(?:is|are|was|were|has|have|not|could|can|excluded)\b)", part, re.I)
            if m:
                if not _STRUCTURE.search(m.group("item")) and not _STATED.search(m.group("item")) and _DENIED_AFTER.match(" " + part[m.end():]) \
                        and not _OPEN_AFTER.match(part[m.end():]):
                    return "absent", False
                break
            if _STATED.search(part):
                break
    listed, unclear = _denied_by_list(clause, seg_start, start, end)
    if listed:
        return listed, unclear
    near = " ".join(before.split()[-6:])
    m = _last(_DOUBT, near)
    if (m is not None and not _SCOPE_END.search(near, m.end())) or _DOUBT_AFTER.search(after):
        return "uncertain", False
    return "present", False


# ---- whose finding ------------------------------------------------------------------------------------------

_KIN = (r"(?:pregnanc(?:y|ies)|child(?:ren)?|bab(?:y|ies)|infants?|f(?:o)?etus(?:es)?|neonates?|newborns?|stillbirths?|"
        r"terminations?|miscarriages?|deliver(?:y|ies))")
OTHER = re.compile(
    r"\b(?:family|obstetric|maternal|paternal|parental|reproductive)\s+(?:\w+\s+)?history\b|\bfhx?\b(?=\s*(?:of|:))|"
    r"\b(?:previous|prior|last|past|earlier|preceding|former|elder|older|another|other)\s+(?:\w+\s+){0,2}?" + _KIN
    + r"\b(?!\s+(?:scans?|ultrasounds?|sonograms?|imaging|mri)\b)|"
    r"\b(?:first|second|third|eldest|youngest|living)\s+child\b|"
    r"\b(?:siblings?|brothers?|sisters?|sons?|daughters?|cousins?|uncles?|aunts?|nephews?|nieces?|relatives|"
    r"degree relative|grand(?:mother|father|parents?))\b", re.I)
_PARENT = re.compile(r"\b(?:mother|father|mum|dad|parents?|husband|wife|partner)\s+(?:(?:her|him)self\s+)?(?:also\s+)?"
                     r"(?:has|had|have|with|is affected|was affected|was born with|is known)\b", re.I)
_PARENT_SCAN = re.compile(r"\bf(?:o)?et(?:al|us|uses)\b|\bscans?\b|\bultraso|\breferred\b|\bpregnan|\bpresent(?:ed|s|ing)\b", re.I)
THIS_FETUS = re.compile(r"\b(?:this|current|present|index)\s+(?:\w+\s+){0,2}?(?:f(?:o)?etus|pregnancy|scan|baby|gestation|"
                        r"examination|ultrasound|study)\b|\btoday\b|\btoday[’']s\b", re.I)
_WELL = re.compile(r"\b(?:healthy|unaffected|normal|well|uncomplicated|uneventful|unremarkable)\b", re.I)
_CARRIES_ON = re.compile(r"^\s*(?:he|that (?:child|baby|infant|pregnancy|f(?:o)?etus)|the (?:child|infant|neonate|newborn|sibling))\b", re.I)
_HISTORY_HEADING = re.compile(r"^\s*(?:past\s+)?(?:family|obstetric|maternal|reproductive)(?:\s+\w+)?\s+history\s*:?\s*$", re.I)
_HEADING = re.compile(r"^\s*[A-Z][A-Za-z /&()-]{2,40}:|^\s*[A-Z][A-Z /&()-]{3,40}\s*$")


def sentences(text: str) -> list[tuple[str, bool, int]]:
    """(sentence, under a family-history heading, start). A heading covers its lines up to the next one."""
    out, pos, history = [], 0, False
    for line in text.split("\n"):
        if _HISTORY_HEADING.match(line):
            history = True
        elif not line.strip() or _HEADING.match(line):
            history = False
        p = 0
        for part in [*SENTENCE_BREAK.finditer(line), None]:
            e = part.start() if part else len(line)
            if line[p:e].strip():
                out.append((line[p:e], history, pos + p))
            p = part.end() if part else e
        pos += len(line) + 1
    return out


def other_person(sentence: str, history: bool = False, before: bool = False) -> tuple[list[tuple[int, int]], bool]:
    """Spans of the sentence about a relative or an earlier pregnancy, and whether it ends on one.
    `before`: the sentence before ended on one."""
    spans, p = [], 0
    other = history or (before and bool(_CARRIES_ON.match(sentence)))
    for seg in sentence.split(","):
        kin = OTHER.search(seg) or (_PARENT.search(seg) and not _PARENT_SCAN.search(seg))
        carry = other
        if THIS_FETUS.search(seg):
            other = carry = False
            if kin:  # "Previous child had spina bifida and today the femurs are short"
                k, t = (OTHER.search(seg) or _PARENT.search(seg)).start(), THIS_FETUS.search(seg).start()
                if k < t and _words(seg[k:t]) > 3:
                    spans.append((p, p + t))
        elif kin:
            other = True
            carry = not _WELL.search(seg)
        if other:
            spans.append((p, p + len(seg)))
        other = carry
        p += len(seg) + 1
    return spans, other


OF_A_PARENT = re.compile(r"\b(?:maternal|paternal)\s+(?:congenital\s+|known\s+)?$", re.I)

TWINS = re.compile(r"\btwins?\b|\btriplets?\b|\bf(?:o)?etus\s+(?:a|b|1|2|one|two)\b|\b(?:di|mono)chorionic\b|\bmultiple pregnancy\b", re.I)


# ---- gestational age at the scan ----------------------------------------------------------------------------

_WK = r"(?:weeks?|wks?|w)"
GA_ANY = re.compile(
    rf"\b(\d{{1,2}})\s*\+\s*(\d)\b(?!\s*[mc]m)(?:\s*/\s*40)?|\b(\d{{1,2}})\s*,?\s+(\d)\s*/\s*7\b|"
    rf"\b(\d{{1,2}})\s*{_WK}\s*(?:and\s*)?(\d)\s*(?:days?|d)\b|\b(\d{{1,2}})\s*/\s*40\b|"
    rf"\b(\d{{1,2}}(?:\.\d)?)(?:st|nd|rd|th)?[\s-]*(?:weeks?|wks?)\b|\bGA[:\s]*(\d{{1,2}})(?:\s*w?\s*(\d)\s*d?\b)?", re.I)
_PLAN = re.compile(r"\b(?:repeat|re-?scan|re-?check|next|return|recommend\w*|advis\w+|plan(?:ned)?|arrang\w+|book\w*|"
                   r"schedul\w+|offer\w*|due|see again)\b[^.;\n]*$", re.I)
_LATER = re.compile(r"\b(?:follow[- ]?up|review)\b[^.;\n]*$", re.I)
_BIRTH = re.compile(r"\b(?:born|birth|deliver(?:y|ed)|terminat\w+|induc\w+|died|demise|post-?mortem)\b[^.;\n]*$", re.I)
_RESULT = re.compile(r"\b(?:showed|shown|demonstrated|revealed|confirmed|was|were|noted|seen|identified|found|persist\w*)\b", re.I)
_SPAN_BEFORE = re.compile(r"\b(?:in|after|for|within|every|another|further|until|before|by|beyond|under|below|over)\s+(?:about\s+)?$", re.I)
_SPAN_AFTER = re.compile(r"^\s*(?:later|ago|behind|ahead|apart|time|interval|earlier|smaller|larger|less|more)\b", re.I)
_BY_SIZE = re.compile(r"(?:\b(?:equivalent|correspond\w*|equal\w*|consistent|compatible|equates?|size)\s+(?:to|with|of|for)?\s*(?:a\s+)?|"
                      r"\b(?:fl|hc|ac|bpd|efw|ofd|crl|tcd|femur\w*|humer\w*|tibia\w*|circumference|diameter|length)\b[^.;\n,]{0,30})$", re.I)
_NOW = re.compile(r"\btoday\b|\bnow\b|\bcurrently\b|\bcurrent (?:scan|gestation\w*|age|ultrasound)\b|\bthis scan\b|"
                  r"\bpresent (?:scan|gestation\w*)\b", re.I)


def ages(sentence: str) -> list[tuple[float, str, int]]:
    """(weeks, kind, position) for each gestational age in a sentence. Kind: now, scan, size (what the measurements
    fit) or later (reads like a planned visit). Durations, planned scans and the age at birth are left out."""
    out = []
    for m in GA_ANY.finditer(sentence):
        g = [x for x in m.groups() if x is not None]
        w = float(g[0]) + (int(g[1]) / 7 if len(g) > 1 else 0)
        before, after = sentence[:m.start()], sentence[m.end():]
        if not 6 <= w <= 43 or (len(g) > 1 and int(g[1]) > 6):
            continue
        if _SPAN_AFTER.match(after) or (_SPAN_BEFORE.search(before) and "+" not in m.group(0)):
            continue
        if _BIRTH.search(before) or (_PLAN.search(before) and not _RESULT.search(sentence)):
            continue
        kind = "size" if _BY_SIZE.search(before) else "later" if _LATER.search(before) and not _RESULT.search(sentence) else "scan"
        if kind == "scan":
            now = [n.start() for n in _NOW.finditer(sentence)]
            if now and abs(m.start() - min(now, key=lambda n: abs(n - m.start()))) <= 40:
                kind = "now"
        out.append((round(w, 2), kind, m.start()))
    if sum(k == "now" for _, k, _ in out) > 1:  # "NT normal at 12+2, today 21+4": only the closest one is today
        now = [n.start() for n in _NOW.finditer(sentence)]
        best = min((a for a in out if a[1] == "now"), key=lambda a: min(abs(a[2] - n) for n in now))
        out = [(w, "scan" if k == "now" and (w, k, p) != best else k, p) for w, k, p in out]
    return out


def as_weeks(ga: float) -> str:
    w, d = int(ga), round((ga - int(ga)) * 7)
    return f"{w + 1}+0" if d == 7 else f"{w}+{d}"


def scan_ga(found: list[tuple[float, str]]) -> tuple[float | None, str | None]:
    """The age at the reported scan: the one called today's, else the latest. Also a warning when they differ."""
    for kind in ("now", "scan", "later", "size"):
        pool = [w for w, k in found if k == kind]
        if pool:
            best = max(pool)
            seen = sorted({w for w, k in found if k in ("now", "scan")})
            note = None
            if len(seen) > 1 and seen[-1] - seen[0] >= 1:
                note = (f"The text gives more than one gestational age ({', '.join(as_weeks(w) for w in seen)} weeks). "
                        f"{as_weeks(best)} was used. Change it if the scan was at another age.")
            return best, note
    return None, None
