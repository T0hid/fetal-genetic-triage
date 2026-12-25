"""Candidate HPO term search over labels and synonyms (BM25, no dependencies).

The LLM never writes HPO IDs: it only chooses among candidates returned here.
"""
from __future__ import annotations

import math
import re
from collections import Counter, defaultdict

from .ontology import Ontology, PHENOTYPIC_ABNORMALITY

_SPELL = [
    (r"oedema", "edema"), (r"foetal", "fetal"), (r"foetus", "fetus"),
    (r"aemia", "emia"), (r"haem", "hem"), (r"oesoph", "esoph"), (r"paed", "ped"),
    (r"orthopaed", "orthoped"), (r"tumour", "tumor"), (r"\bhaemo", "hemo"),
    (r"ischaem", "ischem"), (r"anaemi", "anemi"), (r"dyspla", "dyspla"),
    (r"centile", "percentile"),
]
_STOP = {"of", "the", "a", "an", "and", "or", "in", "on", "with", "to", "is", "are",
         "was", "were", "be", "by", "for", "at", "as", "abnormality", "abnormal"}


def normalise(text: str) -> str:
    t = text.lower()
    for a, b in _SPELL:
        t = re.sub(a, b, t)
    t = re.sub(r"[^a-z0-9+/.\- ]", " ", t)
    return re.sub(r"\s+", " ", t).strip()


def _stem(tok: str) -> str:
    for suf in ("ies", "es", "s"):
        if tok.endswith(suf) and len(tok) > len(suf) + 3:
            return tok[: -len(suf)] + ("y" if suf == "ies" else "")
    return tok


def tokens(text: str, keep_abnormal: bool = False) -> list[str]:
    stop = _STOP - {"abnormal", "abnormality"} if keep_abnormal else _STOP
    return [_stem(t) for t in re.split(r"[\s/\-.]+", normalise(text)) if t and t not in stop]


class TermIndex:
    def __init__(self, ont: Ontology, root: str = PHENOTYPIC_ABNORMALITY, k1: float = 1.2, b: float = 0.6):
        self.ont = ont
        self.k1, self.b = k1, b
        self.docs: list[tuple[str, str, list[str]]] = []  # (hpo_id, surface, tokens)
        self.postings: dict[str, list[int]] = defaultdict(list)
        for hid in sorted(ont.descendants(root)):
            t = ont.terms[hid]
            for surface in [t.name, *t.synonyms]:
                toks = tokens(surface)
                if not toks:
                    continue
                i = len(self.docs)
                self.docs.append((hid, surface, toks))
                for tok in set(toks):
                    self.postings[tok].append(i)
        n = len(self.docs)
        self.avgdl = sum(len(d[2]) for d in self.docs) / max(n, 1)
        self.idf = {tok: math.log(1 + (n - len(p) + 0.5) / (len(p) + 0.5)) for tok, p in self.postings.items()}

    def search(self, query: str, k: int = 15) -> list[tuple[str, str, float]]:
        """Return up to k (hpo_id, best matching label/synonym, score), best term first."""
        q = tokens(query)
        if not q:
            return []
        scores: dict[int, float] = defaultdict(float)
        for tok in sorted(set(q)):  # fixed order: same scores and ties in every process
            for i in self.postings.get(tok, ()):
                dl = len(self.docs[i][2])
                tf = self.docs[i][2].count(tok)
                scores[i] += self.idf[tok] * tf * (self.k1 + 1) / (tf + self.k1 * (1 - self.b + self.b * dl / self.avgdl))
        qset = Counter(q)
        best: dict[str, tuple[float, str]] = {}
        for i, s in scores.items():
            hid, surface, toks = self.docs[i]
            if Counter(toks) == qset:
                s *= 1.5  # exact token-set match
            elif set(toks) <= set(q):
                s *= 1.15
            if hid not in best or s > best[hid][0]:
                best[hid] = (s, surface)
        ranked = sorted(best.items(), key=lambda kv: (-kv[1][0], kv[0]))[:k]
        return [(hid, surf, round(sc, 3)) for hid, (sc, surf) in ranked]
