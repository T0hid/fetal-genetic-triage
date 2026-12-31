"""Knowledge base: ontology, term index, disease models and curated resources.

Everything is built from files in data/raw (downloaded by scripts/fetch_data.py)
and the JSON files in fgt/resources. Built once, then cached as a pickle.
"""
from __future__ import annotations

import hashlib
import json
import os
import pickle
from dataclasses import dataclass, field
from functools import cached_property
from importlib import resources
from pathlib import Path

from .annotations import (Disease, apply_prevalence, load_genes, load_hpoa, load_orphanet_genes,
                          load_orphanet_inheritance, load_orphanet_onset, load_orphanet_prevalence)
from .ontology import Ontology
from .search import TermIndex

DEFAULT_DATA = Path(os.environ.get("FGT_DATA", Path(__file__).resolve().parents[2] / "data"))
CACHE_VERSION = 10


def load_resource(name: str) -> dict:
    return json.loads(resources.files("fgt.resources").joinpath(name).read_text(encoding="utf-8"))


@dataclass
class KB:
    ont: Ontology
    index: TermIndex
    diseases: dict[str, Disease]
    sources: tuple[str, ...]
    visible_roots: frozenset[str]
    group_roots: list[tuple[str, list[str]]]
    non_system: frozenset[str]
    soft_marker: str
    bridges: dict[str, list[str]]
    patterns: list[dict]
    lexicon: dict[str, str]
    normal_statements: dict[str, str]
    mellis: dict
    fads_absorbs: frozenset[str] = frozenset()
    prevalence_loaded: int = 0
    assessed_genes: frozenset[str] = frozenset()  # Orphanet product 6, causal + 'Assessed'
    # precomputed per term: propagated frequency by disease, and catalogue background
    _prop: dict[str, dict[str, float]] = field(default_factory=dict, repr=False)
    meta: dict = field(default_factory=dict)

    # ---- disease-term frequencies ---------------------------------------
    def precompute_prop(self) -> None:
        """Invert disease annotations once so prop_freq(hpo) is O(1) for every HPO term."""
        if getattr(self, "_prop_complete", False):
            return
        prop: dict[str, dict[str, float]] = {}
        ont = self.ont
        for did, d in self.diseases.items():
            for a, f in d.annotations.items():
                for anc in ont.ancestors(a, include_self=True):
                    pm = prop.get(anc)
                    if pm is None:
                        prop[anc] = {did: f}
                    elif f > pm.get(did, 0.0):
                        pm[did] = f
        self._prop = prop
        self._prop_complete = True

    def prop_freq(self, hpo: str) -> dict[str, float]:
        """disease_id -> max frequency of any annotation equal to or below `hpo`."""
        if getattr(self, "_prop_complete", False):
            return self._prop.get(hpo, {})
        if hpo not in self._prop:
            desc = self.ont.descendants(hpo)
            out: dict[str, float] = {}
            for did, d in self.diseases.items():
                best = 0.0
                for a, f in d.annotations.items():
                    if a in desc and f > best:
                        best = f
                if best > 0:
                    out[did] = best
            self._prop[hpo] = out
        return self._prop[hpo]

    def group_of(self, hpo: str) -> str | None:
        anc = self.ont.ancestors(hpo)
        for name, roots in self.group_roots:
            if anc & set(roots):
                return name
        return None

    def is_soft_marker(self, hpo: str) -> bool:
        """HPO's own list. The PP4 safeguard uses this one, because its calibration did."""
        return self.soft_marker in self.ont.ancestors(hpo, include_self=False)

    @cached_property
    def minor_markers(self) -> frozenset[str]:
        """Soft markers for the test plan and the guideline checks: HPO's list plus the published lists
        (resources/test_pathway_evidence.json, "soft_markers"), which name findings that HPO files elsewhere."""
        sm = load_resource("test_pathway_evidence.json")["soft_markers"]
        out = {h for h in self.ont.descendants(self.soft_marker) if h != self.soft_marker}
        out |= {self.ont.id_for_label(x) for x in [*sm["labels"], *sm["also"]["labels"]]}
        return frozenset(out - {self.ont.id_for_label(x) for x in sm["left_out"]["labels"]})

    @cached_property
    def short_long_bone(self) -> frozenset[str]:
        """The soft markers that count as a skeletal finding when the bone is very short."""
        labels = load_resource("test_pathway_evidence.json")["soft_markers"]["short_long_bone"]
        return frozenset(self.ont.id_for_label(x) for x in labels)

    @cached_property
    def not_an_anomaly(self) -> frozenset[str]:
        """Position, cord and placenta terms: true of many normal pregnancies, so no reason to sequence."""
        labels = load_resource("nonspecific_findings.json")["not_a_fetal_anomaly"]["labels"]
        return frozenset(self.ont.id_for_label(x) for x in labels)


def _bridges(ont: Ontology, curated: dict[str, list[str]]) -> dict[str, list[str]]:
    """Fetal-specific terms (label contains 'fetal') are also matched as their
    non-fetal parents, because disease annotations mostly use postnatal terms."""
    fetal_root = ont.id_for_label("Fetal anomaly")
    soft = ont.id_for_label("Fetal ultrasound soft marker")
    out = {k: list(v) for k, v in curated.items()}
    for hid in ont.phenotype_terms():
        if "fetal" not in ont.label(hid).lower():
            continue
        general = [p for p in ont.terms[hid].parents
                   if "fetal" not in ont.label(p).lower() and p not in (soft, fetal_root)
                   and not ont.is_a(p, fetal_root)]
        if general:
            out.setdefault(hid, [])
            out[hid] += [g for g in general if g not in out[hid]]
    return out


def _fingerprint(paths: list[Path], sources: tuple[str, ...], extra: str = "") -> str:
    h = hashlib.sha256(f"{CACHE_VERSION}{sources}{extra}".encode())
    for p in paths:
        if p.exists():
            st = p.stat()
            h.update(f"{p}{st.st_size}{st.st_mtime_ns}".encode())
    for name in ("organ_groups.json", "fetal_bridges.json", "nongenetic_patterns.json",
                 "report_lexicon.json", "mellis2022_table3.json", "fetal_visible.json",
                 "curated_prevalence.json", "prenatal_detection_sensitivity.json",
                 "fetal_phenotype_frequencies.json"):
        h.update(resources.files("fgt.resources").joinpath(name).read_bytes())
    return h.hexdigest()[:16]


def build_kb(data_dir: str | Path = DEFAULT_DATA, sources: tuple[str, ...] = ("ORPHA",),
             use_cache: bool = True, use_prevalence: bool = True, orpha_causal_genes: bool = True,
             use_fetal_records: bool = True) -> KB:
    data_dir = Path(data_dir)
    raw = data_dir / "raw"
    files = [raw / "hp.obo", raw / "phenotype.hpoa", raw / "genes_to_disease.txt",
             raw / "en_product9_prev.xml", raw / "en_product9_ages.xml", raw / "en_product6.xml"]
    for f in files[:3]:
        if not f.exists():
            raise FileNotFoundError(f"{f} missing. Run: python scripts/fetch_data.py")
    if not use_prevalence:
        files = files[:3] + files[4:]
    cache = data_dir / "cache" / f"kb_{_fingerprint(files, sources, f'causal={orpha_causal_genes}fetal={use_fetal_records}')}.pkl"
    if use_cache and cache.exists():
        with open(cache, "rb") as fh:
            return pickle.load(fh)

    ont = Ontology.from_obo(raw / "hp.obo")
    L = ont.id_for_label

    vis = load_resource("fetal_visible.json")
    visible_roots = frozenset(L(x) for x in vis["roots"])
    visible_desc: set[str] = set()
    for r in visible_roots:
        visible_desc |= ont.descendants(r)

    diseases = load_hpoa(raw / "phenotype.hpoa", ont, sources)
    load_genes(raw / "genes_to_disease.txt", diseases)
    n_prev = n_curated = 0
    if use_prevalence and files[3].exists():
        n_prev = apply_prevalence(diseases, load_orphanet_prevalence(files[3]))
    if use_prevalence:
        # Curated birth prevalence for fetal-relevant conditions Orphanet does not record. Fills
        # gaps only: a disease that already has an Orphanet record keeps it. Each entry in the
        # resource carries its published source; see section 2 of the change specification.
        for _did, _entry in load_resource("curated_prevalence.json")["prevalence"].items():
            _d = diseases.get(_did)
            if _d is not None and not _d.prevalence:
                _d.prevalence = float(_entry["value"])
                n_curated += 1
    # Findings counted in published fetal cohorts. Fills gaps only: see the resource comment.
    n_fetal = 0
    for rec in load_resource("fetal_phenotype_frequencies.json")["records"] if use_fetal_records else []:
        for did in rec["disease_ids"]:
            d = diseases.get(did)
            if d is None:
                continue
            for x in rec["findings"]:
                hid = L(x["label"])
                below = ont.descendants(hid)
                if any(a in below for a in d.annotations):
                    continue
                d.annotations[hid] = x["n"] / x["of"]
                n_fetal += 1
    ages, genes6 = raw / "en_product9_ages.xml", raw / "en_product6.xml"
    if ages.exists():
        for did, lvl in load_orphanet_onset(ages).items():
            if did in diseases:
                diseases[did].onset_level = max(diseases[did].onset_level, lvl)
        for did, modes in load_orphanet_inheritance(ages).items():
            if did in diseases:
                diseases[did].inheritance |= modes
    assessed: frozenset[str] = frozenset()
    if genes6.exists():
        causal_by_dis, causal_all = load_orphanet_genes(genes6)
        assessed = frozenset(causal_all)
        # genes_to_disease.txt marks every ORPHA link 'UNKNOWN', including genes that only
        # lie inside a deletion ('Role in the phenotype of', e.g. 1p36 deletion) or are
        # candidates. Keep only Orphanet germline disease-causing links for ORPHA diseases.
        for did, d in diseases.items():
            if orpha_causal_genes and did.startswith("ORPHA:"):
                d.genes = set(causal_by_dis.get(did, set()))
    # Keep monogenic diseases with at least one prenatally visible feature,
    # and restrict each model to its prenatally visible annotations.
    kept: dict[str, Disease] = {}
    for did, d in diseases.items():
        if not d.genes:
            continue
        d.annotations = {h: f for h, f in d.annotations.items() if h in visible_desc}
        if d.annotations:
            kept[did] = d

    og = load_resource("organ_groups.json")
    group_roots = [(name, [L(x) for x in labels]) for name, labels in og["groups"]]
    lex = load_resource("report_lexicon.json")
    kb = KB(
        ont=ont, index=TermIndex(ont), diseases=kept, sources=sources,
        visible_roots=visible_roots, group_roots=group_roots,
        non_system=frozenset(L(x) for x in og["not_counted_as_system"]),
        soft_marker=L("Fetal ultrasound soft marker"),
        bridges=_bridges(ont, {L(k): [L(x) for x in v] for k, v in load_resource("fetal_bridges.json")["bridges"].items()}),
        fads_absorbs=frozenset(L(x) for x in og.get("fads_absorbs", [])),
        patterns=[{"name": p["name"], "terms": [L(x) for x in p["terms"]], "evidence_cap": p.get("evidence_cap")}
                  for p in load_resource("nongenetic_patterns.json")["patterns"]],
        lexicon={k: L(v) for k, v in lex["phrases"].items()},
        normal_statements={k: L(v) for k, v in lex["normal_statements"].items() if k != "comment"},
        mellis=load_resource("mellis2022_table3.json"),
        prevalence_loaded=n_prev + n_curated,
        assessed_genes=assessed,
        meta={"hpo_version": ont.version, "n_diseases": len(kept), "sources": list(sources),
              "prevalence_records": n_prev, "curated_prevalence_records": n_curated,
              "fetal_cohort_annotations": n_fetal,
              "onset_known": sum(1 for d in kept.values() if d.onset_level > 0),
              "orphanet_assessed_genes": len(assessed)},
    )
    try:
        cache.parent.mkdir(parents=True, exist_ok=True)
        with open(cache, "wb") as fh:
            pickle.dump(kb, fh)
    except OSError:  # read-only data folder (e.g. a locked-down container): run without caching
        pass
    return kb
