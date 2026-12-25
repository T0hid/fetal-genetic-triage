"""Disease models built from public HPO annotation files and Orphanet data.

Inputs (see SOURCES.md for URLs and licences):
- phenotype.hpoa       HPO disease annotations (ORPHA rows come from Orphadata, CC BY 4.0)
- genes_to_disease.txt HPO release file; ORPHA gene links come from Orphadata product6
- en_product9_prev.xml Orphanet prevalence (optional; uniform prior if absent)
"""
from __future__ import annotations

import csv
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

from .ontology import Ontology

# HPO frequency terms -> midpoint of the stated range (HPO term definitions).
FREQ_TERMS = {
    "HP:0040280": 1.0,    # Obligate (100%)
    "HP:0040281": 0.895,  # Very frequent (80-99%)
    "HP:0040282": 0.545,  # Frequent (30-79%)
    "HP:0040283": 0.17,   # Occasional (5-29%)
    "HP:0040284": 0.025,  # Very rare (1-4%)
    "HP:0040285": 0.0,    # Excluded (0%)
}
DEFAULT_FREQ = 0.5  # used when an annotation has no frequency

ANTENATAL_ONSET = {"HP:0030674", "HP:0011460", "HP:0011461", "HP:0034199",
                   "HP:0034197", "HP:0034198", "HP:0003577"}  # antenatal/embryonal/fetal/congenital


def parse_frequency(raw: str) -> float:
    raw = (raw or "").strip()
    if not raw:
        return DEFAULT_FREQ
    if raw in FREQ_TERMS:
        return FREQ_TERMS[raw]
    m = re.fullmatch(r"(\d+)/(\d+)", raw)
    if m and int(m.group(2)) > 0:
        return int(m.group(1)) / int(m.group(2))
    m = re.fullmatch(r"([\d.]+)%", raw)
    if m:
        return float(m.group(1)) / 100
    return DEFAULT_FREQ


@dataclass
class Disease:
    id: str
    name: str
    annotations: dict[str, float] = field(default_factory=dict)  # hpo -> frequency
    excluded: set[str] = field(default_factory=set)
    genes: set[str] = field(default_factory=set)
    congenital_onset: bool = False
    onset_level: int = 0  # 2 antenatal/fetal, 1 congenital/neonatal, 0 later or unknown
    prevalence: float | None = None  # per person; None if unknown
    inheritance: set[str] = field(default_factory=set)  # coarse modes from HPO aspect I rows


# Coarse inheritance modes from HPO 'I' (mode of inheritance) annotations; first match wins.
INHERITANCE_ROOTS = [
    ("X-linked", "HP:0001417"), ("Autosomal dominant", "HP:0000006"), ("Autosomal recessive", "HP:0000007"),
    ("Mitochondrial", "HP:0001427"), ("Somatic mosaic", "HP:0001442"), ("Y-linked", "HP:0001450"),
]


def inheritance_mode(ont: Ontology, hid: str) -> str | None:
    anc = ont.ancestors(hid)
    for name, root in INHERITANCE_ROOTS:
        if hid == root or root in anc:
            return name
    return None


def load_hpoa(path: str | Path, ont: Ontology, sources: tuple[str, ...]) -> dict[str, Disease]:
    diseases: dict[str, Disease] = {}
    with open(path, encoding="utf-8") as fh:
        rows = (l for l in fh if not l.startswith("#"))
        reader = csv.DictReader(rows, delimiter="\t")
        for r in reader:
            did = r["database_id"]
            if did.split(":")[0] not in sources:
                continue
            d = diseases.setdefault(did, Disease(did, r["disease_name"]))
            hid = ont.resolve(r["hpo_id"])
            if hid is None:
                continue
            aspect = r["aspect"]
            if aspect == "I":
                mode = inheritance_mode(ont, hid)
                if mode:
                    d.inheritance.add(mode)
                continue
            if aspect == "C" and hid in ANTENATAL_ONSET:
                d.congenital_onset = True
                d.onset_level = max(d.onset_level, 1 if hid == "HP:0003577" else 2)
            if aspect != "P" or not ont.is_phenotype(hid):
                continue
            if r.get("onset") in ANTENATAL_ONSET:
                d.congenital_onset = True
            if r["qualifier"] == "NOT":
                d.excluded.add(hid)
                continue
            f = parse_frequency(r["frequency"])
            d.annotations[hid] = max(f, d.annotations.get(hid, 0.0))
    return diseases


def load_genes(path: str | Path, diseases: dict[str, Disease]) -> None:
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = diseases.get(r["disease_id"])
            if d is None:
                continue
            if r["association_type"] in ("MENDELIAN", "UNKNOWN"):
                d.genes.add(r["gene_symbol"])


# Orphanet prevalence classes -> midpoint per person.
_PREV_CLASS = {
    ">1 / 1000": 2e-3, "1-5 / 10 000": 3e-4, "6-9 / 10 000": 7.5e-4,
    "1-9 / 100 000": 5e-5, "1-9 / 1 000 000": 5e-6, "<1 / 1 000 000": 5e-7,
}


def load_orphanet_prevalence(path: str | Path) -> dict[str, float]:
    """Parse Orphadata en_product9_prev.xml. Prefer birth prevalence, then point
    prevalence, then annual incidence; skip case counts; use the largest value. Returns ORPHA:id -> prevalence."""
    out: dict[str, float] = {}
    tree = ET.parse(path)
    for dis in tree.iter("Disorder"):
        code = dis.findtext("OrphaCode")
        if not code:
            continue
        best: tuple[int, float] | None = None
        for p in dis.iter("Prevalence"):
            ptype = (p.findtext("PrevalenceType/Name") or "").lower()
            if "cases" in ptype:  # Cases/families: ValMoy is a case count, not a rate
                continue
            pclass = (p.findtext("PrevalenceClass/Name") or "").strip()
            val = _PREV_CLASS.get(pclass)
            if val is None:
                vm = p.findtext("ValMoy")
                try:
                    v = float(vm) if vm else 0.0
                except ValueError:
                    v = 0.0
                if v > 0:
                    val = v / 100_000  # ValMoy is per 100 000
            if not val:
                continue
            rank = 2 if "birth" in ptype else 1 if "point" in ptype else 0
            if best is None or (rank, val) > best:
                best = (rank, val)
        if best:
            out[f"ORPHA:{code}"] = best[1]
    return out


def apply_prevalence(diseases: dict[str, Disease], prev: dict[str, float]) -> int:
    n = 0
    for d in diseases.values():
        if d.id in prev:
            d.prevalence = prev[d.id]
            n += 1
    return n


# Prevalence assumed for a disease with no prevalence record. It must sit strictly below
# Orphanet's lowest class, "<1 / 1 000 000" = 5e-7 in _PREV_CLASS: a disease nobody has measured
# should not outrank one measured as genuinely ultra-rare, which is what the old 1e-6 default did.
# The bottom of the Orphanet ladder steps by a decade (5e-7, 5e-6, 5e-5), so this value continues
# that ladder one step below the lowest class rather than inventing a figure. Conditions that are
# in fact common but carry no Orphanet record are handled by the curated resource in
# resources/curated_prevalence.json, not by this default.
UNKNOWN_PREVALENCE = 5e-8

# Compression applied to prevalence in the prior. 1.0 uses prevalence as it stands; smaller values
# flatten it. Fitted by validation/tune_prior.py on the phenopacket-store training half, not chosen
# by hand: 0.2 gave the best train top-10 (0.211 against 0.193 at 0.1, 0.175 at 0.3, 0.140 at 1.0)
# and held up on the frozen test half (top-10 0.26 against 0.10 for an uncompressed prior).
# See validation/results/tune_prior_ORPHA_OMIM.json. The grid is flat between 0.1 and 0.5 on 57
# training cases, so treat 0.2 as a region rather than a precise optimum.
PRIOR_EXPONENT = 0.2


def prior_weight(d: Disease, default: float = UNKNOWN_PREVALENCE,
                 exponent: float | None = None) -> float:
    """Unnormalised prior: prevalence, compressed by `exponent`.

    The previous version returned log10(prevalence * 1e8). Measured over this repository's own
    knowledge base, that mapped a roughly 4,000-fold true prevalence range onto a 3.1-fold range
    of weights (min 1.70, median 2.00, max 5.30), so prevalence barely moved the ranking at all.
    The docstring then claimed the compression stopped common conditions swamping phenotype fit;
    the measured effect was the reverse, because the flattening mostly erased the rarity of rare
    conditions. Prevalence now acts as a real prior.
    """
    p = d.prevalence if d.prevalence else default
    return p ** (PRIOR_EXPONENT if exponent is None else exponent)


CAUSAL_TYPES = ("Disease-causing germline mutation(s) in",
                "Disease-causing germline mutation(s) (loss of function) in",
                "Disease-causing germline mutation(s) (gain of function) in")


def load_orphanet_genes(path: str | Path) -> tuple[dict[str, set[str]], set[str]]:
    """Parse Orphadata en_product6.xml (genes associated with rare diseases, CC BY 4.0).
    Returns (ORPHA:id -> causal gene symbols with status 'Assessed', all such symbols)."""
    by_dis: dict[str, set[str]] = {}
    for dis in ET.parse(path).iter("Disorder"):
        code = dis.findtext("OrphaCode")
        if not code:
            continue
        for a in dis.iter("DisorderGeneAssociation"):
            typ = (a.findtext("DisorderGeneAssociationType/Name") or "").strip()
            st = (a.findtext("DisorderGeneAssociationStatus/Name") or "").strip()
            sym = a.findtext("Gene/Symbol")
            if sym and st == "Assessed" and typ in CAUSAL_TYPES:
                by_dis.setdefault(f"ORPHA:{code}", set()).add(sym)
    return by_dis, set().union(*by_dis.values()) if by_dis else set()


_ORPHA_INHERITANCE = {
    "Autosomal recessive": "Autosomal recessive", "Autosomal dominant": "Autosomal dominant",
    "Semi-dominant": "Autosomal dominant", "X-linked recessive": "X-linked", "X-linked dominant": "X-linked",
    "Mitochondrial inheritance": "Mitochondrial", "Y-linked": "Y-linked",
}


def load_orphanet_inheritance(path: str | Path) -> dict[str, set[str]]:
    """Parse Orphadata en_product9_ages.xml (CC BY 4.0): ORPHA:id -> coarse inheritance modes.
    'Unknown', 'Not applicable' and 'Multigenic/multifactorial' are left out."""
    out: dict[str, set[str]] = {}
    for dis in ET.parse(path).iter("Disorder"):
        code = dis.findtext("OrphaCode")
        if not code:
            continue
        modes = {_ORPHA_INHERITANCE[n] for t in dis.iter("TypeOfInheritance")
                 if (n := (t.findtext("Name") or "").strip()) in _ORPHA_INHERITANCE}
        if modes:
            out[f"ORPHA:{code}"] = modes
    return out


def load_orphanet_onset(path: str | Path) -> dict[str, int]:
    """Parse Orphadata en_product9_ages.xml (CC BY 4.0): ORPHA:id -> onset level
    (2 if 'Antenatal' is listed, 1 if 'Neonatal', else 0)."""
    out: dict[str, int] = {}
    for dis in ET.parse(path).iter("Disorder"):
        code = dis.findtext("OrphaCode")
        if not code:
            continue
        names = {(a.findtext("Name") or "").strip() for a in dis.iter("AverageAgeOfOnset")}
        out[f"ORPHA:{code}"] = 2 if "Antenatal" in names else 1 if "Neonatal" in names else 0
    return out
