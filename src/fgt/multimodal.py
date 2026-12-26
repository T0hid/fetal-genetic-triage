"""FetalPP4 v2: Research-Use Multi-Modal Prenatal Phenotype Ranking & Safeguarded PP4 Assessor.

RESEARCH USE ONLY — NOT CLINICALLY VALIDATED FOR PATIENT CARE OR AUTOMATIC VUS UPGRADES.

Architecture & Safeguards:
  1. Exploratory Gene Ranking (`rank_candidates`):
     - Combines Full-HPO Fetal-Bridged Phrank, Empirical-Bayes curated prenatal cohorts,
       gestational-age-aware catalog LR, Descartes human fetal scRNA organ alignment,
       MGI/IMPC structural organ morphology, and optional gene-level developmental priors
       (`embryo_lethal`, `gnomad_constraint`, `panel_green`, `gencc_strong`).
     - Global developmental priors NEVER enter PP4 scoring.
  2. Research PP4 Assessment (`assess_pp4`):
     - Defaults to `pp4_feature_scope="human_clinical_only"` (unvalidated biological layers
       Descartes/MGI remain in ranking only unless explicitly requested in research comparison mode).
     - Scores how well the findings fit this gene compared with every gene on the fetal panel
       (`relative_fit`), not how well they fit it on their own.
     - Loads `pp4_calibration_v4.json`, set against other fetal disease genes, and rejects older
       calibration files or mismatched OMIM/ORPHA sources. The top level gives 3 points, not 4.
     - Enforces gene-disease-inheritance eligibility informed by Biesecker et al. (AJHG 2024,
       DOI 10.1016/j.ajhg.2023.11.009) with NO clinical bypass.
     - Enforces project nonspecific/soft-marker/non-genetic withholding safeguards.
     - Tracks PP1, PP4, other criteria, allele, phase, and inheritance separately via
       `compute_locus_accounting()` with the combined PP1+PP4 <= +5 locus cap.
     - Suppresses automatic clinical VUS upgrades (`clinical_use_allowed=False`).
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

from .dev_layers import DevelopmentalLayers, FullHpoPhrank
from .extract import Extraction
from .fetal_intel import FetalIntelEngine
from .fetal_kb import FetalKB, load_fetal_kb
from .kb import DEFAULT_DATA, KB, build_kb, load_resource
from .nextlook import NextLook
from .pp4 import RELATIVE_METHOD, assign_pp4_tier, compute_locus_accounting, relative_fit
from .score import Scorer
from .skeletal_atlas import SkeletalLimbAtlasAdapter

_MOI_NORMALIZE = {
    "AD": "Autosomal dominant",
    "AUTOSOMAL DOMINANT": "Autosomal dominant",
    "MONOALLELIC": "Autosomal dominant",
    "AR": "Autosomal recessive",
    "AUTOSOMAL RECESSIVE": "Autosomal recessive",
    "BIALLELIC": "Autosomal recessive",
    "XL": "X-linked",
    "XLD": "X-linked",
    "XLR": "X-linked",
    "X-LINKED": "X-linked",
    "MT": "Mitochondrial",
    "MITOCHONDRIAL": "Mitochondrial",
}


CALIBRATION_SCHEMA = "pp4_calibration_v4_relative"


def _file_sha256(p: Path) -> str | None:
    if not p.exists():
        return None
    return hashlib.sha256(p.read_bytes()).hexdigest()


class MultiModalFetalEngine:
    """Research-use FetalPP4 v2 multi-modal ranking and safeguarded PP4 assessment engine."""

    def __init__(
        self,
        kb: KB,
        fetal_kb: FetalKB,
        data_dir: str | Path = DEFAULT_DATA,
        scorer: Scorer | None = None,
        enable_skeletal_atlas: bool = False,
        default_pp4_feature_scope: str = "human_clinical_only",
    ):
        self.data_dir = Path(data_dir)
        self.kb = kb
        self.fkb = fetal_kb
        self.omim_free = "OMIM" not in {s.upper() for s in kb.sources}
        self.mode = "omim_free_standalone" if self.omim_free else "platform_plugin_with_omim"
        self.prefix = "omim_free" if self.omim_free else "plugin"
        self.default_pp4_feature_scope = default_pp4_feature_scope
        self.enable_skeletal_atlas = bool(enable_skeletal_atlas)

        kb.precompute_prop()
        self.base = FetalIntelEngine(kb, fetal_kb, scorer=scorer or Scorer(kb), use_fetal_kb=True, use_fetal_prior=False)
        self.nextlook = NextLook(self.base.sc)
        self.dev = DevelopmentalLayers(self.data_dir, kb)
        self.skeletal_atlas = SkeletalLimbAtlasAdapter(self.data_dir, kb) if self.enable_skeletal_atlas else None

        raw = self.data_dir / "raw"
        self.phrank = FullHpoPhrank(
            kb,
            raw / "phenotype.hpoa",
            raw / "genes_to_disease.txt",
            sources=tuple(kb.sources),
            fetal_kb=fetal_kb,
            orpha_xml_path=raw / "en_product6.xml",
        )

        locked_path = self.data_dir / "dev" / "v2_locked_weights.json"
        if not locked_path.exists():
            raise FileNotFoundError(f"Missing locked weights file: {locked_path}")
        locked_raw = json.loads(locked_path.read_text(encoding="utf-8"))
        locked = locked_raw["models"]
        pure_key = f"{self.prefix}_pure_pheno"
        rank_key = f"{self.prefix}_rank_unseen_safe"
        if pure_key not in locked or rank_key not in locked:
            raise ValueError(f"Incompatible locked weights for mode '{self.mode}' (missing {pure_key}/{rank_key})")
        self.pure_weights: dict[str, float] = locked[pure_key]["weights"]
        self.rank_weights: dict[str, float] = locked[rank_key]["weights"]

        # Load the relative calibration (v4). Older files score a gene on its own, so they are not accepted.
        self.cal_path = self.data_dir / "dev" / "pp4_calibration_v4.json"
        self.pp4_calibrations: dict[str, dict[str, Any]] = {}
        self.calibration_provenance: dict[str, Any] = {
            "path": str(self.cal_path),
            "loaded": False,
            "sha256": _file_sha256(self.cal_path),
            "weights_sha256": _file_sha256(locked_path),
            "mode": self.mode,
            "sources": list(kb.sources),
        }
        if self.cal_path.exists():
            cal_all = json.loads(self.cal_path.read_text(encoding="utf-8"))
            if cal_all.get("schema_version") == CALIBRATION_SCHEMA:
                expected_pk = "orpha" if self.omim_free else "omim"
                for scope in ("human_clinical_only", "multimodal_pure"):
                    entry = (cal_all.get("models") or {}).get(f"{self.prefix}_{scope}")
                    if entry and entry.get("method") == RELATIVE_METHOD and any(f"_{expected_pk}" in k for k in entry["weights"]):
                        self.pp4_calibrations[scope] = entry
                self.calibration_provenance["loaded"] = len(self.pp4_calibrations) > 0
                self.calibration_provenance["available_scopes"] = sorted(self.pp4_calibrations)
                self.calibration_provenance["generated_date"] = cal_all.get("generated_date")

        self.all_genes: list[str] = sorted(
            set(self.base.all_genes) | set(self.phrank.genes) | set(fetal_kb.panel_green_genes)
        )

        # Project safeguards: nonspecific / soft-marker safety sets
        ns_labels = load_resource("nonspecific_findings.json").get("labels", [])
        ns_ids: set[str] = set()
        for lbl in ns_labels:
            hid = kb.ont.id_for_label(lbl)
            if hid:
                ns_ids |= kb.ont.descendants(hid)
        self._nonspecific_ids: frozenset[str] = frozenset(ns_ids)

    def check_pp4_safety_cautions(self, present: list[str]) -> tuple[bool, list[str]]:
        """Project safeguard: withhold PP4 on non-genetic patterns or exclusively soft-markers/nonspecific terms."""
        cautions: list[str] = []
        block = False
        ont = self.kb.ont
        resolved = [ont.resolve(h) for h in present if ont.resolve(h)]
        if not resolved:
            return True, ["No resolved phenotype terms provided (missing data)."]

        for pat in self.kb.patterns:
            pterms = pat.get("terms") or []
            if pterms and all(any(ont.is_a(q, t) for t in pterms) for q in resolved):
                block = True
                cautions.append(
                    f"Project safeguard: matches low-yield/non-genetic isolated pattern '{pat['name']}' — PP4 withheld."
                )

        specific_terms = [
            h for h in resolved
            if (not self.kb.is_soft_marker(h)) and (h not in self._nonspecific_ids)
        ]
        if not specific_terms:
            block = True
            cautions.append(
                "Project safeguard: all reported findings are ultrasound soft markers or nonspecific findings "
                "(e.g. isolated FGR) — PP4 withheld."
            )
        elif len(specific_terms) < len(resolved):
            n_ns = len(resolved) - len(specific_terms)
            cautions.append(
                f"{n_ns} finding(s) flagged as soft marker or nonspecific; interpret alongside structural anomalies."
            )
        return block, cautions

    def check_clinical_eligibility(
        self,
        gene: str,
        *,
        inheritance: str | None = None,
        disease_id: str | None = None,
    ) -> dict[str, Any]:
        """Evaluate gene-disease-inheritance eligibility informed by Biesecker et al. (AJHG 2024, DOI 10.1016/j.ajhg.2023.11.009).

        Unlike gene-only checks, verifies:
          1. Established gene-disease validity (`GenCC Definitive/Strong` or `PanelApp AU/UK Fetal Green`).
          2. If `inheritance` (MOI) is supplied, checks compatibility against established MOIs for that gene.
          3. Flags disputed/refuted GenCC assertions or missing MOI mappings conservatively.
        """
        gu = gene.strip().upper()
        gv = self.fkb.validity.get(gu)
        if not gv:
            return {
                "eligible": False,
                "status": "ineligible_gene_disease",
                "reason": "No GenCC or PanelApp fetal gene-disease validity record (unestablished/novel gene).",
                "established_mois": [],
                "warnings": [],
            }

        has_est = gv.fetal_panel_green or (gv.gencc_tier in ("Definitive", "Strong"))
        if not has_est:
            return {
                "eligible": False,
                "status": "ineligible_gene_disease",
                "reason": (
                    f"Gene-disease validity not established for PP4 "
                    f"(GenCC={gv.gencc_tier}, PanelApp AU={gv.panelapp_au}/UK={gv.panelapp_uk})."
                ),
                "established_mois": gv.established_mois,
                "warnings": ["Retained for exploratory gene ranking only."],
            }

        warnings: list[str] = []
        if gv.has_disputed_or_refuted:
            warnings.append(
                "GenCC contains at least one Disputed/Refuted assertion for this gene; verify exact disease-mechanism match."
            )

        est_mois = gv.established_mois
        # Also consult KB catalog diseases for this gene if established MOI is missing from open validity tables
        if not est_mois:
            cat_mois: set[str] = set()
            for d in self.kb.diseases.values():
                if gu in {x.upper() for x in d.genes}:
                    cat_mois.update(d.inheritance)
            est_mois = sorted(cat_mois)

        if inheritance and inheritance.strip().lower() not in ("", "unknown"):
            norm_req = _MOI_NORMALIZE.get(inheritance.strip().upper())
            if not norm_req:
                return {
                    "eligible": False,
                    "status": "ineligible_inheritance_mismatch",
                    "reason": f"Unrecognized or unsupported inheritance mode '{inheritance}'; conservatively withheld.",
                    "established_mois": est_mois,
                    "warnings": warnings,
                }
            if not est_mois:
                return {
                    "eligible": False,
                    "status": "ineligible_inheritance_mismatch",
                    "reason": (
                        f"Requested MOI '{norm_req}', but no established MOI record is mapped for {gu}; "
                        "conservatively withheld pending manual gene-disease-MOI curation."
                    ),
                    "established_mois": [],
                    "warnings": warnings,
                }
            if norm_req not in est_mois:
                return {
                    "eligible": False,
                    "status": "ineligible_inheritance_mismatch",
                    "reason": (
                        f"Inheritance mismatch: candidate supplied as '{norm_req}', whereas established "
                        f"validity for {gu} covers {est_mois}. A strong association under another MOI does not establish PP4 eligibility."
                    ),
                    "established_mois": est_mois,
                    "warnings": warnings,
                }
        else:
            warnings.append(
                "Candidate inheritance/MOI and specific disease-mechanism were not supplied; "
                "gene-level validity alone cannot confirm gene-disease-MOI match."
            )

        if disease_id:
            d_up = disease_id.strip().upper()
            known_ids = {r.get("disease_id", "").upper() for r in gv.disease_moi_records if r.get("rank", 0) >= 3}
            if known_ids and d_up not in known_ids and d_up not in self.kb.diseases:
                warnings.append(
                    f"Supplied disease_id '{disease_id}' not matched to established GenCC Definitive/Strong records for {gu}."
                )

        if gv.fetal_panel_green:
            reason = f"PanelApp Fetal Green (AU={gv.panelapp_au}, UK={gv.panelapp_uk}; GenCC={gv.gencc_tier}; MOI={est_mois})"
        else:
            reason = f"GenCC {gv.gencc_tier} (PanelApp AU={gv.panelapp_au}, UK={gv.panelapp_uk}; MOI={est_mois})"

        return {
            "eligible": True,
            "status": "eligible",
            "reason": reason,
            "established_mois": est_mois,
            "warnings": warnings,
        }

    def is_established_gene(self, gene: str) -> tuple[bool, str]:
        """Backward-compatible wrapper around `check_clinical_eligibility`."""
        chk = self.check_clinical_eligibility(gene)
        return chk["eligible"], chk["reason"]

    def _feature_bundle(
        self,
        present: list[str],
        absent: list[str],
        uncertain: list[str],
        pool: list[str],
        ga_weeks: float | None,
        cardiac_protocol: str | None,
    ) -> tuple[dict[str, dict[str, float]], dict]:
        ph_norm = self.phrank.score_genes(present, pool, use_bridges=True, normalize=True)
        ph_log = {g: math.log1p(max(0.0, v)) for g, v in self.phrank.score_genes(present, pool, use_bridges=True, normalize=False).items()}

        base_res = self.base.rank_candidates(
            present, absent, uncertain,
            candidate_genes=pool, ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
            top_k=None, include_details=False, use_fetal_prior=False,
        )
        cat_lr = {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_catalog"]))) for r in base_res["candidates"]}
        fet_lr = {r["gene"].upper(): max(-2.5, min(8.0, float(r["log10_lr_fetal"]))) for r in base_res["candidates"]}
        desc = self.dev.score_descartes_alignment(present, pool)
        mgi = self.dev.score_mgi_organ_alignment(present, pool)

        p_key = "orpha" if self.omim_free else "omim"
        feats = {
            f"phrank_{p_key}_norm": ph_norm,
            f"phrank_{p_key}_log": ph_log,
            f"cat_lr_{p_key}": cat_lr,
            "fetal_eb_lr": fet_lr,
            "descartes": desc,
            "mgi_organ": mgi,
        }
        return feats, base_res

    def _score_gene_linear(self, gene: str, feats: dict[str, dict[str, float]], weights: dict[str, float]) -> tuple[float, dict[str, float]]:
        gu = gene.upper()
        dp = self.dev.gene_developmental_prior(gu)
        gv = self.fkb.validity.get(gu)
        priors = {
            "embryo_lethal": dp["embryo_lethal"],
            "gnomad_constraint": dp["gnomad_constraint"],
            "panel_green": 1.0 if (gv and gv.fetal_panel_green) else 0.0,
            "gencc_strong": 1.0 if (gv and gv.gencc_tier in ("Definitive", "Strong")) else 0.0,
        }
        total = 0.0
        parts: dict[str, float] = {}
        for k, w in weights.items():
            val = feats[k].get(gu, 0.0) if k in feats else priors.get(k, 0.0)
            parts[k] = round(float(val), 4)
            total += w * val
        return total, parts

    def rank_candidates(
        self,
        present: list[str],
        absent: list[str] = (),
        uncertain: list[str] = (),
        candidate_genes: list[str] | None = None,
        ga_weeks: float | None = None,
        cardiac_protocol: str | None = None,
        use_dev_priors: bool = True,
        top_k: int | None = 20,
        include_details: bool = True,
    ) -> dict:
        pool = self.all_genes if candidate_genes is None else [g.strip().upper() for g in candidate_genes if g.strip()]
        pool = list(dict.fromkeys(pool))

        feats, base_res = self._feature_bundle(list(present), list(absent), list(uncertain), pool, ga_weeks, cardiac_protocol)
        active_w = self.rank_weights if use_dev_priors else self.pure_weights

        scored = []
        for g in pool:
            rank_s, rank_parts = self._score_gene_linear(g, feats, active_w)
            pure_s, pure_parts = self._score_gene_linear(g, feats, self.pure_weights)
            scored.append((rank_s, pure_s, g, rank_parts, pure_parts))

        scored.sort(key=lambda x: (-x[0], x[2]))
        shown = scored if top_k is None else scored[:top_k]

        detail_map: dict[str, dict] = {}
        if include_details and shown:
            top_genes = [x[2] for x in shown]
            det = self.base.rank_candidates(
                list(present), list(absent), list(uncertain),
                candidate_genes=top_genes, ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
                top_k=None, include_details=True, use_fetal_prior=False,
            )
            detail_map = {c["gene"].upper(): c for c in det["candidates"]}

        desc_organs = self.dev.map_hpos_to_descartes_organs(list(present))
        mgi_organs = self.dev.map_hpos_to_mgi_organs(list(present))
        safety_block, safety_cautions = self.check_pp4_safety_cautions(list(present))

        skeletal_info = None
        if self.skeletal_atlas is not None:
            _, skeletal_info = self.skeletal_atlas.score_genes(list(present), pool, ga_weeks=ga_weeks)

        next_look_v2 = {"items": [], "note": ""}
        if include_details and shown:
            top_weights: dict[str, float] = {}
            max_s = shown[0][0]
            for rank_s, _, g, _, _ in shown[:10]:
                d = detail_map.get(g)
                did = d.get("best_catalog_disease_id") if d else None
                if did and did in self.kb.diseases:
                    w = math.exp(max(-10.0, min(0.0, rank_s - max_s)))
                    top_weights[did] = max(top_weights.get(did, 0.0), w)
            if top_weights:
                tot_w = sum(top_weights.values())
                post = {did: w / tot_w for did, w in top_weights.items()}
                next_look_v2 = self.nextlook.suggest(
                    post, list(present), list(absent), list(uncertain),
                    ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol, k=5,
                )

        cards = []
        for idx, (rank_s, pure_s, g, r_parts, p_parts) in enumerate(shown, start=1):
            elig = self.check_clinical_eligibility(g)
            card = {
                "rank": idx,
                "gene": g,
                "v2_ranking_score": round(rank_s, 4),
                "v2_pure_phenotype_score": round(pure_s, 4),
                "layer_scores": r_parts if use_dev_priors else p_parts,
                "clingen_pp4_eligible": elig["eligible"],
                "clingen_pp4_eligibility_note": elig["reason"],
                "established_mois": elig["established_mois"],
            }
            if include_details and g in detail_map:
                d = detail_map[g]
                card.update({
                    "log10_lr_catalog": d["log10_lr_catalog"],
                    "log10_lr_fetal": d["log10_lr_fetal"],
                    "best_catalog_disease": d["best_catalog_disease"],
                    "best_catalog_disease_id": d["best_catalog_disease_id"],
                    "fetal_cohort_cases": d["fetal_cohort_cases"],
                    "fetal_cohort_studies": d["fetal_cohort_studies"],
                    "matched_findings": d["matched_findings"],
                    "absent_findings_impact": d["absent_findings_impact"],
                    "unseen_expected_features": d["unseen_expected_features"],
                    "targeted_scan_cues": d["targeted_scan_cues"],
                    "validity": d["validity"],
                    "inheritance": d["inheritance"],
                })
            cards.append(card)

        return {
            "engine": "FetalPP4_v2_multimodal",
            "research_use_only": True,
            "clinical_use_allowed": False,
            "mode": self.mode,
            "omim_free": self.omim_free,
            "sources": list(self.kb.sources),
            "use_dev_priors": use_dev_priors,
            "pp4_safety_blocked": safety_block,
            "pp4_safety_cautions": safety_cautions,
            "calibration_provenance": self.calibration_provenance,
            "scan_context": {
                **base_res["scan_context"],
                "mapped_descartes_fetal_organs": desc_organs,
                "mapped_mgi_dev_organs": mgi_organs,
                "skeletal_atlas_info": skeletal_info,
            },
            "next_look_v2": next_look_v2,
            "n_candidates_evaluated": len(pool),
            "candidates": cards,
        }

    def compare_with_panel(
        self, present: list[str], absent: list[str], uncertain: list[str], ga_weeks: float | None,
        cardiac_protocol: str | None, gene: str, gene_score: float, weights: dict[str, float],
    ) -> dict[str, Any]:
        """How well the findings fit one gene compared with every gene on the fetal panel."""
        panel = sorted(self.fkb.panel_green_genes)
        feats, _ = self._feature_bundle(present, absent, uncertain, panel, ga_weeks, cardiac_protocol)
        scores = {g: sum(w * feats[k].get(g, 0.0) for k, w in weights.items()) for g in panel}
        fit = relative_fit(gene_score, scores, gene)
        return {
            "relative_fit": round(fit, 4), "share_of_fit": round(math.exp(fit), 5), "n_panel_genes": len(panel),
            "place": 1 + sum(v > gene_score for g, v in scores.items() if g != gene), "gene_on_panel": gene in scores,
        }

    def assess_pp4(
        self,
        present: list[str],
        gene: str,
        absent: list[str] = (),
        uncertain: list[str] = (),
        ga_weeks: float | None = None,
        cardiac_protocol: str | None = None,
        existing_non_pp4_points: int | None = None,
        pp1_points: int | None = None,
        other_non_pp1_pp4_points: int | None = None,
        acmg_codes_raw: str | None = None,
        inheritance: str | None = None,
        phase: str | None = None,
        disease_id: str | None = None,
        pp4_feature_scope: str | None = None,
        enforce_clingen_validity: bool = True,
    ) -> dict[str, Any]:
        """Research-use safeguarded PP4 assessment (Req 02, 06, 08, 09, 10, 12).

        - Disabling `enforce_clingen_validity` is NOT permitted (raises ValueError).
        - Defaults to `human_clinical_only` scope (excludes Descartes/MGI from PP4 score).
        - Suppresses automatic clinical VUS upgrades (`clinical_use_allowed=False`).
        """
        if not enforce_clingen_validity:
            raise ValueError(
                "Disabling gene-disease validity eligibility (enforce_clingen_validity=False) is not permitted. "
                "Use rank_candidates() for exploratory evaluation of novel/unestablished genes."
            )

        scope = pp4_feature_scope or self.default_pp4_feature_scope
        if scope not in ("human_clinical_only", "multimodal_pure"):
            raise ValueError(f"Unsupported pp4_feature_scope '{scope}'. Expected 'human_clinical_only' or 'multimodal_pure'.")

        gu = gene.strip().upper()
        feats, base_res = self._feature_bundle(
            list(present), list(absent), list(uncertain), [gu], ga_weeks, cardiac_protocol
        )
        det = self.base.rank_candidates(
            list(present), list(absent), list(uncertain),
            candidate_genes=[gu], ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
            top_k=1, include_details=True, use_fetal_prior=False,
        )
        card = det["candidates"][0]

        cal = self.pp4_calibrations.get(scope)
        if cal is not None and cal.get("weights"):
            active_w = cal["weights"]
        else:
            # Fallback to pure weights only for score inspection while marking calibration withheld!
            active_w = {k: v for k, v in self.pure_weights.items() if scope == "multimodal_pure" or k not in ("descartes", "mgi_organ")}

        pure_score, layer_parts = self._score_gene_linear(gu, feats, active_w)
        compared = None
        if cal is not None:
            compared = self.compare_with_panel(
                list(present), list(absent), list(uncertain), ga_weeks, cardiac_protocol, gu, pure_score, active_w)
        # Verify global gene priors NEVER entered active_w!
        assert not (set(active_w) & {"embryo_lethal", "gnomad_constraint", "panel_green", "gencc_strong"})

        elig = self.check_clinical_eligibility(gu, inheritance=inheritance, disease_id=disease_id)
        safety_block, safety_cautions = self.check_pp4_safety_cautions(list(present))

        resolved_present = [self.kb.ont.resolve(h) for h in present if self.kb.ont.resolve(h)]
        if not resolved_present:
            pp4 = {
                "pp4_tier": "PP4_Withheld_MissingData",
                "pp4_points": 0,
                "evidence_status": "missing_data",
                "status_reason": "No valid present HPO terms supplied.",
                "score": round(pure_score, 4),
                "cutoff_used": None,
                "calibration_interval_lr": None,
                "calibration_interval_lo95": None,
                "guardrail_note": "No valid present HPO terms supplied.",
            }
        elif not elig["eligible"]:
            tier_lbl = "PP4_NotEligible_InheritanceMismatch" if elig["status"] == "ineligible_inheritance_mismatch" else "PP4_NotEligible_NovelGene"
            pp4 = {
                "pp4_tier": tier_lbl,
                "pp4_points": 0,
                "evidence_status": elig["status"],
                "status_reason": elig["reason"],
                "score": round(pure_score, 4),
                "cutoff_used": None,
                "calibration_interval_lr": None,
                "calibration_interval_lo95": None,
                "guardrail_note": (
                    f"Blocked per gene-disease-inheritance eligibility safeguard (Biesecker et al., AJHG 2024): "
                    f"{elig['reason']}"
                ),
            }
        elif safety_block:
            pp4 = {
                "pp4_tier": "PP4_Caution_NonspecificOrNongenetic",
                "pp4_points": 0,
                "evidence_status": "withheld_safety_guardrail",
                "status_reason": " ".join(safety_cautions),
                "score": round(pure_score, 4),
                "cutoff_used": None,
                "calibration_interval_lr": None,
                "calibration_interval_lo95": None,
                "guardrail_note": " ".join(safety_cautions),
            }
        else:
            pp4 = assign_pp4_tier(compared["relative_fit"] if compared else pure_score, cal)

        locus = compute_locus_accounting(
            pp4_points=int(pp4["pp4_points"]),
            pp4_tier=pp4["pp4_tier"],
            pp4_evidence_status=pp4["evidence_status"],
            other_non_pp1_pp4_points=other_non_pp1_pp4_points,
            pp1_points=pp1_points,
            existing_non_pp4_points=existing_non_pp4_points,
            acmg_codes_raw=acmg_codes_raw,
            inheritance=inheritance,
            phase=phase,
            research_use_only=True,
        )

        desc_organs = self.dev.map_hpos_to_descartes_organs(list(present))
        mgi_organs = self.dev.map_hpos_to_mgi_organs(list(present))

        return {
            "engine": "FetalPP4_v2_multimodal",
            "research_use_only": True,
            "clinical_use_allowed": False,
            "automatic_vus_upgrade_suppressed": True,
            "gene": gu,
            "mode": self.mode,
            "omim_free": self.omim_free,
            "sources": list(self.kb.sources),
            "pp4_feature_scope": scope,
            "calibration_provenance": self.calibration_provenance,
            "clingen_pp4_eligible": elig["eligible"],
            "clingen_pp4_eligibility_note": elig["reason"],
            "eligibility_details": elig,
            "pp4_safety_blocked": safety_block,
            "pp4_safety_cautions": safety_cautions,
            "v2_pure_phenotype_score": round(pure_score, 4),
            "compared_with_panel": compared,
            "layer_scores": layer_parts,
            "scan_context": {
                **base_res["scan_context"],
                "mapped_descartes_fetal_organs": desc_organs,
                "mapped_mgi_dev_organs": mgi_organs,
            },
            "pp4": pp4,
            "locus_accounting": locus,
            # Keep backward-compatible field explicitly withheld/non-clinical so no consumer upgrades a VUS automatically!
            "acmg_reclassification": {
                "status": locus["status"],
                "clinical_upgrade_suppressed": True,
                "upgraded_to_lp_or_p": False,
                "note": locus["reason"],
                "alleles": locus.get("alleles", []),
            },
            "fetal_cohort_cases": card.get("fetal_cohort_cases", 0),
            "fetal_cohort_studies": card.get("fetal_cohort_studies", []),
            "matched_findings": card.get("matched_findings", []),
            "unseen_expected_features": card.get("unseen_expected_features", []),
            "targeted_scan_cues": card.get("targeted_scan_cues", []),
            "validity": card.get("validity", {}),
            "advisory_note": (
                "RESEARCH USE ONLY — NOT CLINICALLY VALIDATED. Do not use for patient care or automatic VUS "
                "reclassification. Research calibration informed by Tavtigian et al. (2018/2020) "
                "and Biesecker et al. (AJHG 2024; PP1+PP4 <= +5 cap); requires accredited clinical scientist curation "
                "and prospective variant-level validation."
            ),
        }

    def analyze_report(
        self,
        report_text: str,
        candidate_genes: list[str] | None = None,
        ga_weeks: float | None = None,
        case_id: str = "case-1",
        use_dev_priors: bool = True,
        top_k: int = 20,
        extraction: Extraction | None = None,
    ) -> dict:
        ex = extraction if extraction is not None else self.base.rules.extract(report_text)
        ga = ga_weeks if ga_weeks is not None else ex.ga_weeks
        present = [f.hpo_id for f in ex.findings if f.status == "present"]
        absent = [f.hpo_id for f in ex.findings if f.status == "absent"]
        uncertain = [f.hpo_id for f in ex.findings if f.status == "uncertain"]
        ranked = self.rank_candidates(
            present, absent, uncertain,
            candidate_genes=candidate_genes, ga_weeks=ga,
            use_dev_priors=use_dev_priors, top_k=top_k, include_details=True,
        )
        enriched = self.base.enrich_phenopacket(
            present, absent, uncertain, ga_weeks=ga, case_id=case_id,
            evidence_map={f.hpo_id: f.evidence for f in ex.findings},
        )
        return {
            "case_id": case_id,
            "extractor": ex.extractor,
            "warnings": list(ex.warnings),
            "extracted_findings": [
                {"hpo_id": f.hpo_id, "label": f.label, "status": f.status, "evidence": f.evidence}
                for f in ex.findings
            ],
            **ranked,
            **enriched,
        }


def load_multimodal_engine(
    data_dir: str | Path = DEFAULT_DATA,
    sources: tuple[str, ...] = ("ORPHA",),
    allow_omim: bool = False,
    enable_skeletal_atlas: bool = False,
) -> MultiModalFetalEngine:
    norm_sources = tuple(s.strip().upper() for s in sources if s.strip())
    if "OMIM" in norm_sources and not allow_omim:
        raise ValueError("OMIM source requires explicit allow_omim=True authorization; default is OMIM-free ('ORPHA').")
    kb = build_kb(data_dir, sources=norm_sources)
    fkb = load_fetal_kb(data_dir)
    return MultiModalFetalEngine(kb, fkb, data_dir=data_dir, enable_skeletal_atlas=enable_skeletal_atlas)
