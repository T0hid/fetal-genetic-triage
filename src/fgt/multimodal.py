"""FetalPP4 v2: Multi-Modal Developmental Prenatal Phenotype Engine & ClinGen-Guarded PP4 Assessor.

Integrates four open biological & clinical layers with weights locked strictly via 6-study LOSO-CV
(`data/dev/v2_locked_weights.json`, zero external holdout tuning):
  1. Full-HPO Fetal-Bridged Marginal-IC (Phrank without 25-root truncation + fetal HPO bridges).
  2. Empirical-Bayes Curated Fetal Cohort LR + Gestational-Age-Aware Catalog LR.
  3. Descartes Human Fetal Single-Cell Organ Alignment (Cao et al., Science 2020; 15 fetal organs,
     172 organ-specific cell-type annotations collapsing to 77 main cell types, 72-129 pcd).
  4. MGI/IMPC Developmental Structural Organ Morphology (adult behavior/metabolic noise excluded)
     plus gene-level developmental essentiality (`IMPC/MGI` embryonic lethality + `gnomAD v4.1`
     constraint + `PanelApp`/`GenCC` validity) used STRICTLY for gene ranking, NEVER for PP4.

Clinical Safety Guardrails (Biesecker et al., AJHG 2024):
  - Pure phenotype-specific score ONLY enters PP4 calibration (zero global gene priors).
  - PP4 is capped at `PP4_Strong` (+4 pts; `PP4_VeryStrong` disabled per Biesecker +5 locus cap).
  - PP4 is only assigned to genes with established gene-disease validity (`GenCC Definitive/Strong`
    or `PanelApp AU/UK Fetal Green`); unestablished genes receive `PP4_NotEligible_NovelGene`.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from .dev_layers import DevelopmentalLayers, FullHpoPhrank
from .extract import Extraction
from .fetal_intel import FetalIntelEngine
from .fetal_kb import FetalKB, load_fetal_kb
from .kb import DEFAULT_DATA, KB, build_kb, load_resource
from .nextlook import NextLook
from .pp4 import acmg_class_from_points, assign_pp4_tier
from .score import Scorer


class MultiModalFetalEngine:
    """Production FetalPP4 v2 multi-modal ranking and ClinGen-guarded PP4 assessment engine."""

    def __init__(
        self,
        kb: KB,
        fetal_kb: FetalKB,
        data_dir: str | Path = DEFAULT_DATA,
        scorer: Scorer | None = None,
    ):
        self.data_dir = Path(data_dir)
        self.kb = kb
        self.fkb = fetal_kb
        self.omim_free = "OMIM" not in kb.sources
        self.mode = "omim_free_standalone" if self.omim_free else "platform_plugin_with_omim"

        kb.precompute_prop()
        self.base = FetalIntelEngine(kb, fetal_kb, scorer=scorer or Scorer(kb), use_fetal_kb=True, use_fetal_prior=False)
        self.nextlook = NextLook(self.base.sc)
        self.dev = DevelopmentalLayers(self.data_dir, kb)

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
        locked = json.loads(locked_path.read_text(encoding="utf-8"))["models"]
        prefix = "omim_free" if self.omim_free else "plugin"
        self.pure_weights: dict[str, float] = locked[f"{prefix}_pure_pheno"]["weights"]
        self.rank_weights: dict[str, float] = locked[f"{prefix}_rank_unseen_safe"]["weights"]

        cal_path = self.data_dir / "dev" / "pp4_v2_calibration.json"
        self.pp4_calibration: dict | None = None
        if cal_path.exists():
            cal_all = json.loads(cal_path.read_text(encoding="utf-8"))
            self.pp4_calibration = cal_all.get(prefix)

        self.all_genes: list[str] = sorted(
            set(self.base.all_genes) | set(self.phrank.genes) | set(fetal_kb.panel_green_genes)
        )

        # Nonspecific / soft-marker safety sets (protects negative/non-Mendelian fetuses from false PP4!)
        ns_labels = load_resource("nonspecific_findings.json").get("labels", [])
        ns_ids: set[str] = set()
        for lbl in ns_labels:
            hid = kb.ont.id_for_label(lbl)
            if hid:
                ns_ids |= kb.ont.descendants(hid)
        self._nonspecific_ids: frozenset[str] = frozenset(ns_ids)

    def check_pp4_safety_cautions(self, present: list[str]) -> tuple[bool, list[str]]:
        """Check whether findings are non-genetic patterns or exclusively soft-markers/nonspecific.

        Returns (block_pp4, cautions_list). Directly supports our negative-sample safety focus by
        preventing false PP4 upgrades on isolated nonspecific findings or non-genetic complexes.
        """
        cautions: list[str] = []
        block = False
        ont = self.kb.ont
        resolved = [ont.resolve(h) for h in present if ont.resolve(h)]
        if not resolved:
            return True, ["No resolved phenotype terms provided."]

        # 1. Check known non-genetic patterns (e.g., limb body wall complex, TRAP, amniotic band)
        pres_anc = set()
        for h in resolved:
            pres_anc |= ont.ancestors(h, include_self=True)
        for pat in self.kb.patterns:
            pterms = pat.get("terms") or []
            if pterms and all(t in pres_anc for t in pterms):
                block = True
                cautions.append(
                    f"Matches known non-genetic/low-yield pattern '{pat['name']}' — PP4 withheld to prevent false upgrade."
                )

        # 2. Check if ALL findings are ultrasound soft markers or nonspecific findings (e.g. isolated FGR)
        specific_terms = [
            h for h in resolved
            if (not self.kb.is_soft_marker(h)) and (h not in self._nonspecific_ids)
        ]
        if not specific_terms:
            block = True
            cautions.append(
                "All reported findings are ultrasound soft markers or nonspecific findings (e.g. isolated FGR) — "
                "PP4 withheld per negative-sample safety guardrail."
            )
        elif len(specific_terms) < len(resolved):
            n_ns = len(resolved) - len(specific_terms)
            cautions.append(
                f"{n_ns} finding(s) flagged as soft marker or nonspecific; interpret PP4 cautiously alongside structural anomalies."
            )
        return block, cautions

    def is_established_gene(self, gene: str) -> tuple[bool, str]:
        """ClinGen Biesecker 2024 guardrail: PP4 requires established gene-disease validity."""
        gv = self.fkb.validity.get(gene.upper())
        if not gv:
            return False, "No GenCC or PanelApp fetal validity record"
        if gv.fetal_panel_green:
            return True, f"PanelApp Fetal Green (AU={gv.panelapp_au}, UK={gv.panelapp_uk}; GenCC={gv.gencc_tier})"
        if gv.gencc_tier in ("Definitive", "Strong"):
            return True, f"GenCC {gv.gencc_tier} (PanelApp AU={gv.panelapp_au}, UK={gv.panelapp_uk})"
        return False, f"Unestablished for PP4 (GenCC={gv.gencc_tier}, PanelApp AU={gv.panelapp_au}/UK={gv.panelapp_uk})"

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
            top_k=None, include_details=False,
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
        pool = [g.strip().upper() for g in candidate_genes if g.strip()] if candidate_genes else self.all_genes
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
                top_k=None, include_details=True,
            )
            detail_map = {c["gene"].upper(): c for c in det["candidates"]}

        desc_organs = self.dev.map_hpos_to_descartes_organs(list(present))
        mgi_organs = self.dev.map_hpos_to_mgi_organs(list(present))
        safety_block, safety_cautions = self.check_pp4_safety_cautions(list(present))

        # Upgrade NextLook reverse-phenotyping scan cues to v2's top candidate VUS genes!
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
            est, est_reason = self.is_established_gene(g)
            card = {
                "rank": idx,
                "gene": g,
                "v2_ranking_score": round(rank_s, 4),
                "v2_pure_phenotype_score": round(pure_s, 4),
                "layer_scores": r_parts if use_dev_priors else p_parts,
                "clingen_pp4_eligible": est,
                "clingen_pp4_eligibility_note": est_reason,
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
            "mode": self.mode,
            "omim_free": self.omim_free,
            "use_dev_priors": use_dev_priors,
            "pp4_safety_blocked": safety_block,
            "pp4_safety_cautions": safety_cautions,
            "scan_context": {
                **base_res["scan_context"],
                "mapped_descartes_fetal_organs": desc_organs,
                "mapped_mgi_dev_organs": mgi_organs,
            },
            "next_look_v2": next_look_v2,
            "n_candidates_evaluated": len(pool),
            "candidates": cards,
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
        enforce_clingen_validity: bool = True,
    ) -> dict:
        """Compute ClinGen-guarded Bayesian prenatal PP4 / ACMG v4 phenotype evidence for one gene/VUS."""
        gu = gene.strip().upper()
        res = self.rank_candidates(
            present, absent, uncertain,
            candidate_genes=[gu], ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
            use_dev_priors=False, top_k=1, include_details=True,
        )
        card = res["candidates"][0]
        pure_score = float(card["v2_pure_phenotype_score"])
        est, est_reason = self.is_established_gene(gu)
        safety_block, safety_cautions = self.check_pp4_safety_cautions(list(present))

        if enforce_clingen_validity and not est:
            pp4 = {
                "pp4_tier": "PP4_NotEligible_NovelGene",
                "pp4_points": 0,
                "score": round(pure_score, 4),
                "cutoff_used": None,
                "calibration_plr": None,
                "calibration_plr_lo95": None,
                "guardrail_note": (
                    f"Blocked per ClinGen SVI (Biesecker et al., AJHG 2024): PP4 applies only to "
                    f"established gene-disease relationships ({est_reason}). Use v2 ranking score for gene discovery."
                ),
            }
        elif safety_block:
            pp4 = {
                "pp4_tier": "PP4_Caution_NonspecificOrNongenetic",
                "pp4_points": 0,
                "score": round(pure_score, 4),
                "cutoff_used": None,
                "calibration_plr": None,
                "calibration_plr_lo95": None,
                "guardrail_note": " ".join(safety_cautions),
            }
        elif self.pp4_calibration is not None:
            pp4 = assign_pp4_tier(pure_score, self.pp4_calibration)
            # Hard cap at PP4_Strong (+4 pts) per Biesecker AJHG 2024 (+5 PP4+PP1 locus cap)
            if pp4["pp4_tier"] == "PP4_VeryStrong":
                pp4["pp4_tier"] = "PP4_Strong"
                pp4["pp4_points"] = 4
                pp4["capped_from"] = "PP4_VeryStrong"
        else:
            pp4 = {"pp4_tier": "Uncalibrated", "pp4_points": 0, "score": round(pure_score, 4)}

        reclass = None
        if existing_non_pp4_points is not None:
            before_cls = acmg_class_from_points(existing_non_pp4_points)
            after_pts = existing_non_pp4_points + int(pp4["pp4_points"])
            after_cls = acmg_class_from_points(after_pts)
            reclass = {
                "non_pp4_points": existing_non_pp4_points,
                "class_without_pp4": before_cls,
                "total_points_with_pp4": after_pts,
                "class_with_pp4": after_cls,
                "upgraded_to_lp_or_p": (before_cls == "VUS" and after_cls in ("Likely Pathogenic", "Pathogenic")),
            }

        return {
            "engine": "FetalPP4_v2_multimodal",
            "gene": gu,
            "mode": self.mode,
            "omim_free": self.omim_free,
            "clingen_pp4_eligible": est,
            "clingen_pp4_eligibility_note": est_reason,
            "pp4_safety_blocked": safety_block,
            "pp4_safety_cautions": safety_cautions,
            "v2_pure_phenotype_score": round(pure_score, 4),
            "layer_scores": card["layer_scores"],
            "scan_context": res["scan_context"],
            "pp4": pp4,
            "acmg_reclassification": reclass,
            "fetal_cohort_cases": card.get("fetal_cohort_cases", 0),
            "fetal_cohort_studies": card.get("fetal_cohort_studies", []),
            "matched_findings": card.get("matched_findings", []),
            "unseen_expected_features": card.get("unseen_expected_features", []),
            "targeted_scan_cues": card.get("targeted_scan_cues", []),
            "validity": card.get("validity", {}),
            "advisory_note": (
                "Calibrated Bayesian prenatal phenotype evidence (ACMG v3 PP4 / v4 point framework; "
                "pure phenotype-specific layers only, capped at Strong/+4 pts, restricted to ClinGen/PanelApp "
                "established genes). Requires accredited clinical scientist review."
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
) -> MultiModalFetalEngine:
    kb = build_kb(data_dir, sources=sources)
    fkb = load_fetal_kb(data_dir)
    return MultiModalFetalEngine(kb, fkb, data_dir=data_dir)
