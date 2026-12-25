"""Open, OMIM-free developmental multi-omics & full-HPO semantic layers for prenatal triage.

Layers provided (all loaded from open local JSON indices built by `validation/fetch_developmental_layers.py`):
  1. Full-HPO Fetal-Bridged Marginal-IC (Fetal-Phrank):
     - Uses ALL phenotype HPO annotations (no 25-root `visible_desc` truncation),
     - Applies fetal-to-postnatal HPO bridges (`kb.bridges`),
     - Optionally augments gene->HPO sets with curated fetal cohort HPO annotations (zero-leakage).
  2. Descartes Human Fetal Single-Cell Organ Alignment (Cao et al., Science 2020; GSE156793):
     - 4M human fetal single cells across 15 organs & 172 organ-cell types (10-18 wks GA).
     - Maps observed ultrasound HPO terms -> affected human fetal organ(s) and scores
       phenotype-conditioned fetal organ & single-cell-type expression specificity.
  3. MGI/IMPC Mouse Developmental Organ Morphology & Embryonic Lethality (100% OMIM-free):
     - Phenotype-conditioned organ-system developmental morphology log-odds (9 fetal organ domains,
       strictly structural/developmental MP terms — excluding adult behavior/aging noise).
     - Gene-level embryonic/prenatal lethality prior (`IMPC` lethal/subviable + `MGI` prenatal lethal).
  4. gnomAD v4.1 Developmental Constraint (`LOEUF`, `pLI`, `mis_z`):
     - Gene-level evolutionary intolerance prior (kept strictly separate from pure phenotype PP4).
"""
from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from .fetal_kb import FetalKB
from .kb import KB


# Map top-level HPO organ-system roots (by HPO ID) to Descartes 15 human fetal organs
# and MGI 9 developmental morphology domains.
HPO_TO_DESCARTES_ORGANS: dict[str, tuple[str, ...]] = {
    "HP:0000707": ("Cerebrum", "Cerebellum"),        # Abnormality of the nervous system
    "HP:0001317": ("Cerebellum",),                   # Abnormality of the cerebellum
    "HP:0001626": ("Heart",),                        # Abnormality of the cardiovascular system
    "HP:0000119": ("Kidney",),                       # Abnormality of the genitourinary system
    "HP:0000077": ("Kidney",),                       # Abnormality of the kidney
    "HP:0002086": ("Lung",),                         # Abnormality of the respiratory system
    "HP:0000478": ("Eye",),                          # Abnormality of the eye
    "HP:0025031": ("Intestine", "Stomach", "Liver", "Pancreas"),  # Digestive system
    "HP:0001392": ("Liver",),                        # Abnormality of the liver
    "HP:0001732": ("Pancreas",),                     # Abnormality of the pancreas
    "HP:0003011": ("Muscle",),                       # Abnormality of the musculature
    "HP:0000924": ("Muscle",),                       # Skeletal system (mesenchymal/myogenic proxy in Descartes)
    "HP:0040064": ("Muscle",),                       # Abnormality of limbs
    "HP:0001871": ("Liver", "Spleen", "Thymus"),     # Blood & blood-forming tissues (fetal hematopoiesis)
    "HP:0002715": ("Thymus", "Spleen"),              # Immune system
    "HP:0000818": ("Adrenal", "Pancreas"),           # Endocrine system
    "HP:0001197": ("Placenta",),                     # Abnormality of prenatal development or birth
    "HP:0001507": ("Placenta",),                     # Growth abnormality (IUGR / fetal growth)
}

HPO_TO_MGI_ORGANS: dict[str, tuple[str, ...]] = {
    "HP:0000707": ("brain",),
    "HP:0001626": ("heart",),
    "HP:0000119": ("kidney",),
    "HP:0000924": ("skeleton",),
    "HP:0040064": ("skeleton",),
    "HP:0000152": ("craniofacial",),                 # Abnormality of head or neck
    "HP:0000478": ("eye",),
    "HP:0002086": ("lung",),
    "HP:0025031": ("digestive",),
    "HP:0001197": ("hydrops_growth",),
    "HP:0001507": ("hydrops_growth",),
    "HP:0001789": ("hydrops_growth",),               # Hydrops fetalis
}


class FullHpoPhrank:
    """Unfiltered full-HPO Marginal-IC (Phrank) with fetal-to-postnatal bridging and optional fetal KB augmentation."""

    def __init__(
        self,
        kb: KB,
        hpoa_path: Path,
        g2d_path: Path,
        sources: tuple[str, ...] = ("ORPHA",),
        fetal_kb: FetalKB | None = None,
        orpha_xml_path: Path | None = None,
    ):
        self.kb = kb
        self.ont = kb.ont
        self.sources = set(sources)

        dis_hpos: dict[str, set[str]] = defaultdict(set)
        with open(hpoa_path, encoding="utf-8") as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
                if r["aspect"] != "P" or r["qualifier"] == "NOT":
                    continue
                did = r["database_id"].strip()
                prefix = did.split(":", 1)[0]
                if prefix not in self.sources:
                    continue
                hid = self.ont.resolve(r["hpo_id"])
                if hid and self.ont.is_phenotype(hid):
                    dis_hpos[did].add(hid)

        gene_hpos: dict[str, set[str]] = defaultdict(set)
        with open(g2d_path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                did = r["disease_id"].strip()
                if did in dis_hpos and r["association_type"] in ("MENDELIAN", "UNKNOWN"):
                    g = r["gene_symbol"].strip().upper()
                    if g:
                        gene_hpos[g].update(dis_hpos[did])

        # Also pull Orphanet en_product6.xml causal links if ORPHA is included
        if "ORPHA" in self.sources and orpha_xml_path and orpha_xml_path.exists():
            from .annotations import load_orphanet_genes
            causal_by_dis, _ = load_orphanet_genes(orpha_xml_path)
            for did, gs in causal_by_dis.items():
                if did in dis_hpos:
                    for g in gs:
                        gene_hpos[g.upper()].update(dis_hpos[did])

        # Augment with curated fetal cohort HPO annotations (strictly training-fold fetal_kb!)
        if fetal_kb is not None:
            for g, ev in fetal_kb.cohort_genes.items():
                gu = g.upper()
                for hid, cnt in ev.hpo_counts.items():
                    if cnt > 0:
                        r_id = self.ont.resolve(hid)
                        if r_id and self.ont.is_phenotype(r_id):
                            gene_hpos[gu].add(r_id)
                            for br in kb.bridges.get(r_id, ()):
                                if self.ont.is_phenotype(br):
                                    gene_hpos[gu].add(br)

        self.genes = sorted(gene_hpos)
        n_genes = max(len(self.genes), 1)
        self.gene_anc: dict[str, frozenset[str]] = {}
        term_genes: dict[str, set[str]] = defaultdict(set)

        for g, terms in gene_hpos.items():
            ancs: set[str] = set()
            for t in terms:
                for a in self.ont.ancestors(t, include_self=True):
                    if self.ont.is_phenotype(a):
                        ancs.add(a)
            self.gene_anc[g] = frozenset(ancs)
            for a in ancs:
                term_genes[a].add(g)

        # Phrank exact marginal Information Content: I(t) = -log2( |genes(t)| / |intersection(genes(parents(t)))| )
        self.phrank_ic: dict[str, float] = {}
        self.resnik_ic: dict[str, float] = {}
        for t, gset in term_genes.items():
            self.resnik_ic[t] = -math.log2(len(gset) / n_genes)
            parents = [p for p in self.ont.terms[t].parents if p in term_genes]
            if not parents:
                self.phrank_ic[t] = self.resnik_ic[t]
            else:
                p_inter = set.intersection(*(term_genes[p] for p in parents))
                denom = max(len(p_inter), len(gset))
                self.phrank_ic[t] = -math.log2(len(gset) / denom) if denom > 0 else 0.0

        # Also track direct gene terms for symmetric Resnik (Phenix-style) if desired
        self.gene_direct: dict[str, tuple[str, ...]] = {g: tuple(terms) for g, terms in gene_hpos.items()}

    def _expand_query(self, query_hpos: list[str], use_bridges: bool = True) -> set[str]:
        ancs: set[str] = set()
        for q in query_hpos:
            r = self.ont.resolve(q)
            if not r:
                continue
            forms = [r] + (list(self.kb.bridges.get(r, ())) if use_bridges else [])
            for f in forms:
                for a in self.ont.ancestors(f, include_self=True):
                    if self.ont.is_phenotype(a):
                        ancs.add(a)
        return ancs

    def score_genes(
        self,
        query_hpos: list[str],
        pool: list[str],
        use_bridges: bool = True,
        normalize: bool = False,
    ) -> dict[str, float]:
        q_anc = self._expand_query(query_hpos, use_bridges=use_bridges)
        q_ic = {t: self.phrank_ic[t] for t in q_anc if t in self.phrank_ic}
        q_total = sum(q_ic.values()) if q_ic else 1.0
        out: dict[str, float] = {}
        for g in pool:
            gu = g.upper()
            g_anc = self.gene_anc.get(gu)
            if not g_anc:
                out[gu] = 0.0
                continue
            s = 0.0
            for t, w in q_ic.items():
                if t in g_anc:
                    s += w
            out[gu] = (s / q_total) if normalize else s
        return out


class DevelopmentalLayers:
    """Loads Descartes human fetal single-cell atlas, IMPC/MGI embryo phenotypes, and gnomAD v4.1 constraint."""

    def __init__(self, data_dir: Path, kb: KB):
        dev_dir = Path(data_dir) / "dev"
        self.kb = kb
        self.ont = kb.ont

        # 1. Descartes human fetal single-cell organ & cell-type atlas
        d_raw = json.loads((dev_dir / "descartes_fetal_organs.json").read_text(encoding="utf-8"))
        self.descartes_organs: list[str] = d_raw["organs"]
        self._org_idx: dict[str, int] = {o: i for i, o in enumerate(self.descartes_organs)}
        self.descartes_genes: dict[str, dict] = d_raw["genes"]

        # 2. IMPC / MGI embryonic lethality + structural organ morphology
        im_raw = json.loads((dev_dir / "impc_mgi_embryo.json").read_text(encoding="utf-8"))
        self.impc_genes: dict[str, dict] = im_raw["genes"]

        # Precompute MGI background rate per organ domain across all KO genes (for log-odds!)
        n_ko = max(sum(1 for v in self.impc_genes.values() if v.get("mgi_has_ko")), 1)
        org_bg_cnt: dict[str, int] = defaultdict(int)
        for v in self.impc_genes.values():
            for o, cnt in v.get("mgi_organs", {}).items():
                if cnt > 0:
                    org_bg_cnt[o] += 1
        self._mgi_org_bg: dict[str, float] = {o: (c + 1.0) / (n_ko + 2.0) for o, c in org_bg_cnt.items()}

        # 3. gnomAD v4.1 constraint
        gn_raw = json.loads((dev_dir / "gnomad_v4_constraint.json").read_text(encoding="utf-8"))
        self.gnomad_genes: dict[str, dict] = gn_raw["genes"]

    def map_hpos_to_descartes_organs(self, query_hpos: list[str]) -> list[str]:
        organs: set[str] = set()
        for q in query_hpos:
            r = self.ont.resolve(q)
            if not r:
                continue
            forms = [r] + list(self.kb.bridges.get(r, ()))
            for f in forms:
                for anc in self.ont.ancestors(f, include_self=True):
                    if anc in HPO_TO_DESCARTES_ORGANS:
                        organs.update(HPO_TO_DESCARTES_ORGANS[anc])
        return sorted(organs)

    def map_hpos_to_mgi_organs(self, query_hpos: list[str]) -> list[str]:
        organs: set[str] = set()
        for q in query_hpos:
            r = self.ont.resolve(q)
            if not r:
                continue
            forms = [r] + list(self.kb.bridges.get(r, ()))
            for f in forms:
                for anc in self.ont.ancestors(f, include_self=True):
                    if anc in HPO_TO_MGI_ORGANS:
                        organs.update(HPO_TO_MGI_ORGANS[anc])
        return sorted(organs)

    def score_descartes_alignment(self, query_hpos: list[str], pool: list[str]) -> dict[str, float]:
        """Phenotype-conditioned human fetal single-cell organ + cell-type specificity alignment.

        For each affected fetal organ o in O(Q):
          - Combines within-gene organ specificity z_o (from 15 human fetal organs, 10-18 wks GA)
            and single-cell-type peak specificity ct_z_o (across 172 fetal cell lineages),
            gated by actual expression level (across-gene expression percentile in organ o).
        Zero-centered / phenotype-specific: genes specifically expressed in *other* organs score <= 0.
        """
        organs = self.map_hpos_to_descartes_organs(query_hpos)
        if not organs:
            return {g.upper(): 0.0 for g in pool}
        oidxs = [self._org_idx[o] for o in organs if o in self._org_idx]
        if not oidxs:
            return {g.upper(): 0.0 for g in pool}

        out: dict[str, float] = {}
        for g in pool:
            gu = g.upper()
            rec = self.descartes_genes.get(gu)
            if not rec or rec.get("max_log1p", 0.0) < 0.05:
                out[gu] = 0.0
                continue
            z_vec = rec["z"]
            pct_vec = rec["pct"]
            ct_map = rec.get("ct_z") or {}
            # Mean specificity across affected fetal organs (plus max single-cell-type specificity)
            org_scores = []
            for o, oi in zip(organs, oidxs):
                z_o = float(z_vec[oi])
                p_o = float(pct_vec[oi])
                ct_o = float(ct_map.get(o, z_o))
                # Only award positive organ specificity if gene is genuinely expressed (>40th pct in that organ)
                if p_o < 0.40:
                    s_o = min(0.0, 0.5 * z_o)
                else:
                    # Blend organ specificity + single-cell lineage peak, scaled by expression strength
                    s_o = (0.55 * z_o + 0.45 * max(0.0, min(ct_o, 5.0))) * (0.5 + 0.5 * p_o)
                org_scores.append(s_o)
            # Average across affected organs (clipped to [-2, +4])
            val = sum(org_scores) / len(org_scores)
            out[gu] = max(-2.0, min(4.0, val))
        return out

    def score_mgi_organ_alignment(self, query_hpos: list[str], pool: list[str]) -> dict[str, float]:
        """Phenotype-conditioned MGI mouse developmental organ structural alignment (OMIM-free).

        For each observed fetal organ domain o in O_MGI(Q), computes smoothed specificity credit if
        knocking out gene g in mouse produces structural anomalies in organ o (weighted by -log2(bg_o)),
        minus mild specificity penalty if KO causes anomalies ONLY in completely unrelated organs.
        """
        organs = self.map_hpos_to_mgi_organs(query_hpos)
        if not organs:
            return {g.upper(): 0.0 for g in pool}
        qset = set(organs)

        out: dict[str, float] = {}
        for g in pool:
            gu = g.upper()
            rec = self.impc_genes.get(gu)
            if not rec or not rec.get("mgi_has_ko"):
                out[gu] = 0.0
                continue
            mo = rec.get("mgi_organs") or {}
            hit_score = 0.0
            n_hits = 0
            for o in organs:
                cnt = mo.get(o, 0)
                if cnt > 0:
                    bg = self._mgi_org_bg.get(o, 0.25)
                    # Information-content weighted match + diminishing returns for multiple MP terms in same organ
                    ic_o = -math.log2(max(bg, 0.02))
                    hit_score += ic_o * (1.0 + 0.25 * math.log1p(cnt))
                    n_hits += 1
            # Specificity penalty if mouse KO hits many UNRELATED organs relative to matched ones
            unrelated = sum(1 for o, c in mo.items() if c > 0 and o not in qset)
            if n_hits > 0:
                # Normalize by number of queried organs and mildly discount pleiotropic noise
                val = (hit_score / math.sqrt(len(organs))) - 0.15 * unrelated
            else:
                val = -0.25 if unrelated > 0 else 0.0
            out[gu] = max(-1.0, min(6.0, val))
        return out

    def gene_developmental_prior(self, gene: str) -> dict[str, float]:
        """Gene-level prenatal essentiality & developmental constraint features (for ranking, NOT PP4!)."""
        gu = gene.upper()
        im = self.impc_genes.get(gu) or {}
        gn = self.gnomad_genes.get(gu) or {}

        # Embryonic/prenatal lethality indicator in [0, 1.5]
        lethal = 0.0
        if im.get("impc_lethal") or im.get("mgi_prenatal_lethal"):
            lethal = 1.0
        elif im.get("impc_subviable") or im.get("mgi_perinatal_lethal"):
            lethal = 0.6
        if im.get("impc_embryo_morph"):
            lethal += 0.3

        # gnomAD v4.1 developmental constraint score in [0, 1.5]
        # Low LOEUF (< 0.35) = severe haploinsufficiency; high mis_z (> 3.0) = severe missense intolerance
        loeuf = gn.get("loeuf")
        mis_z = gn.get("mis_z")
        c_lof = max(0.0, min(1.0, (1.0 - loeuf) / 0.85)) if loeuf is not None else 0.0
        c_mis = max(0.0, min(1.0, (mis_z - 1.0) / 3.5)) if mis_z is not None else 0.0
        constraint = max(c_lof, 0.85 * c_mis)

        # Fetal expression breadth/level in Descartes (is the gene expressed in human fetus at all?)
        dr = self.descartes_genes.get(gu)
        fetal_expr = min(1.0, (dr.get("max_log1p", 0.0) / 3.0)) if dr else 0.0

        return {
            "embryo_lethal": round(lethal, 4),
            "gnomad_constraint": round(constraint, 4),
            "fetal_expressed": round(fetal_expr, 4),
        }
