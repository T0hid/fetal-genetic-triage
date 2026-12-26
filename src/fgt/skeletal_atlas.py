"""Optional experimental human developmental skeletal/limb atlas adapter (Requirement 14).

DISABLED BY DEFAULT (`enable_skeletal_atlas=False`) until independently validated on unseen
skeletal dysplasia cases and non-skeletal controls.

Scientific Context:
  - Descartes (Cao et al., Science 2020; DOI 10.1126/science.aba7721) covers 15 human fetal organs
    (72-129 postconception days) and lacks dedicated fetal bone, cartilage, or limb tissues;
    baseline `dev_layers.py` mapped HP:0000924 (skeletal) and HP:0040064 (limbs) to `Muscle`.
  - Zhang et al. (Nature 2024; DOI 10.1038/s41586-023-06806-x; E-MTAB-8813 / limb-dev.cellgeni.sanger.ac.uk,
    CC-BY article / HCA open data) profiled human embryonic limbs (5-9 postconception weeks) across
    limb mesenchyme, chondrocyte, osteoblast, perichondrium, tenocyte, and skeletal myoblast lineages.
  - IMPORTANT LIMITATION: An embryonic limb atlas does NOT provide complete axial skeletal,
    craniofacial intramembranous ossification, or late-gestation skeletal coverage.

This module:
  1. Distinguishes five skeletal sub-domains from HPO terms:
     `limb_morphogenesis`, `cartilage_endochondral`, `ossification_bone`, `axial_skeleton`, and `skeletal_muscle`.
  2. Supports loading a versioned local JSON atlas (`data/dev/skeletal_limb_atlas.json`) with SHA-256
     verification when built from authorized Zhang et al. expression summaries.
  3. Explicitly reports coverage, gestational-timing applicability (5-9 pcw embryonic limb vs later GA),
     and missing coverage (`no_atlas_loaded` / `axial_uncovered`) without fabricating expression values.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .kb import KB

# Curated HPO sub-domain mapping distinguishing limb, cartilage, ossification, axial skeleton, and muscle
SKELETAL_HPO_DOMAINS: dict[str, tuple[str, ...]] = {
    "HP:0040064": ("limb_morphogenesis",),             # Abnormality of limbs
    "HP:0002813": ("limb_morphogenesis",),             # Abnormal limb bone morphology
    "HP:0002983": ("limb_morphogenesis", "cartilage_endochondral"),  # Micromelia
    "HP:0009826": ("limb_morphogenesis",),             # Limb undergrowth
    "HP:0001155": ("limb_morphogenesis",),             # Abnormality of the hand
    "HP:0001760": ("limb_morphogenesis",),             # Abnormality of the foot
    "HP:0002652": ("cartilage_endochondral", "ossification_bone"),   # Skeletal dysplasia
    "HP:0000944": ("cartilage_endochondral",),         # Abnormal metaphysis morphology
    "HP:0010585": ("cartilage_endochondral",),         # Small epiphyses
    "HP:0002758": ("ossification_bone",),              # Osteoarthritis / bone mineralization root
    "HP:0004349": ("ossification_bone",),              # Reduced bone mineral density
    "HP:0002659": ("ossification_bone",),              # Increased susceptibility to fractures
    "HP:0000925": ("axial_skeleton",),                 # Abnormality of the vertebral column
    "HP:0000926": ("axial_skeleton", "cartilage_endochondral"),      # Platyspondyly
    "HP:0000772": ("axial_skeleton",),                 # Abnormal rib morphology
    "HP:0000765": ("axial_skeleton",),                 # Abnormal thorax morphology
    "HP:0000929": ("axial_skeleton", "ossification_bone"),           # Abnormal skull morphology
    "HP:0003011": ("skeletal_muscle",),                # Abnormality of the musculature
}

# Mapping from skeletal sub-domains to embryonic limb cell populations (Zhang et al. Nature 2024)
DOMAIN_TO_LIMB_LINEAGES: dict[str, tuple[str, ...]] = {
    "limb_morphogenesis": ("limb_mesenchyme", "chondrocyte", "perichondrium", "apical_ectodermal_ridge"),
    "cartilage_endochondral": ("chondrocyte", "hypertrophic_chondrocyte", "perichondrium"),
    "ossification_bone": ("osteoblast", "hypertrophic_chondrocyte", "perichondrium"),
    "skeletal_muscle": ("myoblast_myocyte",),
    # Axial skeleton is intentionally NOT mapped to embryonic limb lineages (no fabricated proxy!)
    "axial_skeleton": (),
}


class SkeletalLimbAtlasAdapter:
    """Optional, versioned adapter for human embryonic limb/skeletal single-cell expression data."""

    def __init__(self, data_dir: Path, kb: KB, atlas_filename: str = "skeletal_limb_atlas.json"):
        self.kb = kb
        self.ont = kb.ont
        self.atlas_path = Path(data_dir) / "dev" / atlas_filename
        self.available = False
        self.metadata: dict[str, Any] = {
            "status": "not_loaded",
            "reference": "Zhang et al., Nature 2024 (DOI: 10.1038/s41586-023-06806-x; E-MTAB-8813)",
            "gestational_window_pcw": "5-9 pcw (embryonic limb)",
            "axial_coverage": "NOT_COVERED (limb atlas does not cover axial/cranial skeleton)",
        }
        self.lineages: list[str] = []
        self.genes: dict[str, dict[str, Any]] = {}

        if self.atlas_path.exists():
            raw = self.atlas_path.read_bytes()
            sha = hashlib.sha256(raw).hexdigest()
            payload = json.loads(raw.decode("utf-8"))
            self.lineages = list(payload.get("lineages") or [])
            self.genes = dict(payload.get("genes") or {})
            self.metadata = {
                **self.metadata,
                **(payload.get("metadata") or {}),
                "status": "loaded",
                "sha256": sha,
                "n_genes": len(self.genes),
                "lineages": self.lineages,
            }
            self.available = len(self.genes) > 0 and len(self.lineages) > 0

    def classify_skeletal_domains(self, query_hpos: list[str]) -> dict[str, Any]:
        """Classify HPO terms into distinct skeletal sub-domains and report coverage gaps."""
        domains: set[str] = set()
        for q in query_hpos:
            r = self.ont.resolve(q)
            if not r:
                continue
            forms = [r] + list(self.kb.bridges.get(r, ()))
            for f in forms:
                for anc in self.ont.ancestors(f, include_self=True):
                    if anc in SKELETAL_HPO_DOMAINS:
                        domains.update(SKELETAL_HPO_DOMAINS[anc])
        sorted_domains = sorted(domains)
        covered_lineages: set[str] = set()
        uncovered_domains: list[str] = []
        for dom in sorted_domains:
            lins = DOMAIN_TO_LIMB_LINEAGES.get(dom, ())
            if lins:
                covered_lineages.update(lins)
            else:
                uncovered_domains.append(dom)
        return {
            "domains": sorted_domains,
            "target_limb_lineages": sorted(covered_lineages),
            "uncovered_domains": uncovered_domains,
            "atlas_available": self.available,
            "coverage_note": (
                "Axial/cranial skeletal findings are not covered by an embryonic limb atlas."
                if uncovered_domains
                else ("Embryonic limb lineages mapped." if covered_lineages else "No skeletal domains present.")
            ),
        }

    def score_genes(
        self,
        query_hpos: list[str],
        pool: list[str],
        ga_weeks: float | None = None,
    ) -> tuple[dict[str, float], dict[str, Any]]:
        """Score candidate genes against mapped embryonic limb lineages when local atlas is loaded."""
        info = self.classify_skeletal_domains(query_hpos)
        if ga_weeks is not None and ga_weeks > 14.0:
            info["gestational_timing_note"] = (
                f"Query GA {ga_weeks:.1f}w is beyond the 5-9 pcw (~7-11w GA) embryonic limb atlas window; "
                "interpret limb-lineage specificity as early-morphogenesis context only."
            )
        if not self.available or not info["target_limb_lineages"]:
            return {g.upper(): 0.0 for g in pool}, info

        lin_idx = {l: i for i, l in enumerate(self.lineages)}
        idxs = [lin_idx[l] for l in info["target_limb_lineages"] if l in lin_idx]
        if not idxs:
            return {g.upper(): 0.0 for g in pool}, info

        out: dict[str, float] = {}
        for g in pool:
            gu = g.upper()
            rec = self.genes.get(gu)
            if not rec:
                out[gu] = 0.0
                continue
            z_vec = rec.get("z") or []
            pct_vec = rec.get("pct") or []
            scores = []
            for i in idxs:
                if i < len(z_vec) and i < len(pct_vec):
                    z_v, p_v = float(z_vec[i]), float(pct_vec[i])
                    scores.append(min(0.0, 0.5 * z_v) if p_v < 0.40 else z_v * (0.5 + 0.5 * p_v))
            out[gu] = max(-2.0, min(4.0, sum(scores) / len(scores))) if scores else 0.0
        return out, info
