"""Minimal HPO loader (OBO format). No third-party dependencies.

Source: Human Phenotype Ontology, https://hpo.jax.org (licence: see SOURCES.md).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

PHENOTYPIC_ABNORMALITY = "HP:0000118"
_SYN_RE = re.compile(r'^synonym: "(.*?)" (EXACT|RELATED|BROAD|NARROW)')


@dataclass
class Term:
    id: str
    name: str = ""
    synonyms: list[str] = field(default_factory=list)
    parents: list[str] = field(default_factory=list)
    obsolete: bool = False
    replaced_by: str | None = None


class Ontology:
    def __init__(self, terms: dict[str, Term], alt_ids: dict[str, str], version: str):
        self.terms = terms
        self.alt_ids = alt_ids
        self.version = version
        self.children: dict[str, list[str]] = {}
        for t in terms.values():
            if t.obsolete:
                continue
            for p in t.parents:
                self.children.setdefault(p, []).append(t.id)
        self._label_index = {}
        for t in terms.values():
            if not t.obsolete:
                self._label_index.setdefault(t.name.lower(), t.id)
        self._anc_cache: dict[str, frozenset[str]] = {}

    # ---- loading -------------------------------------------------------
    @classmethod
    def from_obo(cls, path: str | Path) -> "Ontology":
        terms: dict[str, Term] = {}
        alt: dict[str, str] = {}
        version = ""
        cur: Term | None = None
        with open(path, encoding="utf-8") as fh:
            for raw in fh:
                line = raw.rstrip("\n")
                if line.startswith("data-version:"):
                    version = line.split(":", 1)[1].strip()
                if line == "[Term]":
                    cur = Term(id="")
                    continue
                if line.startswith("["):
                    cur = None
                    continue
                if cur is None or not line:
                    continue
                if line.startswith("id: "):
                    cur.id = line[4:].strip()
                    terms[cur.id] = cur
                elif line.startswith("name: "):
                    cur.name = line[6:].strip()
                elif line.startswith("is_a: "):
                    cur.parents.append(line[6:].split("!")[0].strip())
                elif line.startswith("alt_id: "):
                    alt[line[8:].strip()] = cur.id
                elif line.startswith("is_obsolete: true"):
                    cur.obsolete = True
                elif line.startswith("replaced_by: "):
                    cur.replaced_by = line[13:].strip()
                else:
                    m = _SYN_RE.match(line)
                    if m and m.group(2) in ("EXACT", "RELATED", "NARROW"):
                        cur.synonyms.append(m.group(1))
        return cls(terms, alt, version)

    # ---- lookups -------------------------------------------------------
    def resolve(self, hpo_id: str) -> str | None:
        """Map alt or obsolete IDs to the current primary ID. None if unknown."""
        hpo_id = self.alt_ids.get(hpo_id, hpo_id)
        t = self.terms.get(hpo_id)
        if t is None:
            return None
        if t.obsolete:
            return self.resolve(t.replaced_by) if t.replaced_by else None
        return hpo_id

    def label(self, hpo_id: str) -> str:
        t = self.terms.get(hpo_id)
        return t.name if t else hpo_id

    def id_for_label(self, label: str) -> str:
        """Exact (case-insensitive) label lookup. Raises KeyError if missing.

        Curated resource files refer to HPO terms by label, never by typed ID,
        so a wrong or renamed term fails loudly here instead of silently.
        """
        hid = self._label_index.get(label.lower())
        if hid is None:
            raise KeyError(f"HPO label not found: {label!r}")
        return hid

    def ancestors(self, hpo_id: str, include_self: bool = True) -> frozenset[str]:
        if hpo_id not in self._anc_cache:
            seen: set[str] = set()
            stack = [hpo_id]
            while stack:
                x = stack.pop()
                for p in self.terms[x].parents if x in self.terms else []:
                    if p not in seen:
                        seen.add(p)
                        stack.append(p)
            self._anc_cache[hpo_id] = frozenset(seen)
        a = self._anc_cache[hpo_id]
        return a | {hpo_id} if include_self else a

    def is_a(self, hpo_id: str, ancestor: str) -> bool:
        return ancestor in self.ancestors(hpo_id)

    @lru_cache(maxsize=None)
    def descendants(self, hpo_id: str) -> frozenset[str]:
        out: set[str] = set()
        stack = [hpo_id]
        while stack:
            x = stack.pop()
            for c in self.children.get(x, []):
                if c not in out:
                    out.add(c)
                    stack.append(c)
        return frozenset(out | {hpo_id})

    def is_phenotype(self, hpo_id: str) -> bool:
        return self.is_a(hpo_id, PHENOTYPIC_ABNORMALITY)

    def phenotype_terms(self) -> list[str]:
        return sorted(self.descendants(PHENOTYPIC_ABNORMALITY))
