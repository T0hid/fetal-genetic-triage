"""End-to-end: report text -> HPO findings -> score -> calibration -> lab referral packet."""
from __future__ import annotations

from dataclasses import asdict

from .calibrate import Calibrator
from .export import to_phenopacket
from .extract.hybrid import HybridExtractor
from .extract.llm import LLMClient, LLMExtractor
from .extract.rules import RuleExtractor
from .kb import DEFAULT_DATA, build_kb
from .nextlook import NextLook
from . import decision
from .jurisdictions import evaluate_jurisdiction
from .packet import build_packet
from .pretest import build_gene_list
from .pathway import CONSIDER, SEQUENCE, PathwayModel
from .recommend import Thresholds
from .score import Scorer, detect_cardiac_protocol

DISCLAIMER = ("Research prototype. Supports, and never replaces, clinical judgement. "
              "For research only. Not clinically validated. Do not use for patient care.")


def attribution(hpo_version: str) -> str:
    return (f"This service/product is using the Human Phenotype Ontology ({hpo_version}). "
            "http://www.human-phenotype-ontology.org. "
            "Disease annotations include Orphanet data: Orphadata Science, free access data from Orphanet, "
            "(c) INSERM 1999, https://sciences.orphadata.com/ (CC BY 4.0), filtered and reweighted by this tool. "
            "Orphanet is not responsible for this tool's outputs.")


class Triage:
    def __init__(self, data_dir=DEFAULT_DATA, sources=("ORPHA",), llm: LLMClient | list[LLMClient] | None = None,
                 thresholds: Thresholds = Thresholds(), mode: str = "hybrid",
                 phenotype_shift: bool = True, allow_omim: bool = False, jurisdiction: str = "neutral"):
        norm_sources = tuple(s.strip().upper() for s in sources if s.strip())
        if "OMIM" in norm_sources and not allow_omim:
            raise ValueError(
                "OMIM source requires explicit allow_omim=True authorization; default is OMIM-free ('ORPHA')."
            )
        self.sources = norm_sources
        self.jurisdiction = jurisdiction
        self.kb = build_kb(data_dir, norm_sources)
        self.scorer = Scorer(self.kb)  # gene ranking: disease share split over its genes
        self.calibrator = Calibrator(self.scorer, phenotype_shift=phenotype_shift)
        self.nextlook = NextLook(self.scorer)
        self.rules = RuleExtractor(self.kb)
        self.pathway = PathwayModel(self.kb)
        self._data_dir, self._engine = data_dir, None
        clients = [llm] if isinstance(llm, LLMClient) else list(llm or [])
        if not clients:
            self.extractor = RuleExtractor(self.kb)
        elif mode == "llm":
            self.extractor = LLMExtractor(self.kb, clients[0])
        else:  # default: rules + LLM(s); with two or more models, LLM findings need two votes
            self.extractor = HybridExtractor(self.kb, clients, min_votes=2 if len(clients) > 1 else 1)
        if thresholds != Thresholds():
            raise ValueError("Legacy threshold overrides are incompatible with the current test pathway.")

    @property
    def engine(self):
        """The gene ranking engine, also used after sequencing. Built once, on first use."""
        if self._engine is None:
            from .fetal_kb import load_fetal_kb
            from .multimodal import MultiModalFetalEngine

            self._engine = MultiModalFetalEngine(self.kb, load_fetal_kb(self._data_dir), data_dir=self._data_dir,
                                                 scorer=self.scorer)
        return self._engine

    @engine.setter
    def engine(self, engine) -> None:
        self._engine = engine

    def run_terms(self, present, absent=(), uncertain=(), cma_done=False, candidate_genes=None,
                  cfdna_low_risk=False, context: dict | None = None, ga_weeks: float | None = None,
                  cardiac_protocol: str | None = None, first_trimester_scan: bool = False,
                  jurisdiction: str | None = None) -> dict:
        seen = list(present)
        # position, cord and placenta terms stay in the findings but are no reason to test
        present = [q for q in seen if q not in self.kb.not_an_anomaly]
        absent, uncertain = list(absent), [q for q in uncertain if q not in self.kb.not_an_anomaly]
        very_short = (context or {}).get("long_bone_centile")
        very_short = very_short is not None and very_short < self.pathway.ev["soft_markers"]["severe_centile"]
        if not present:
            path = self.pathway.run({}, {}, [], definite=[], set_aside=seen)
            return {"score": {"systems": [], "drivers": [], "gene_ranking": [], "virtual_panel": [],
                              "inheritance_share": {}, "nongenetic_pattern": None},
                    "likelihood": None, "recommendation": None, "test_pathway": path,
                    "candidate_genes": None, "next_look": {"items": []},
                    "gene_list": build_gene_list(self.engine, [], pathway=path),
                    "scan_context": {"ga_weeks": ga_weeks, "cardiac_protocol": cardiac_protocol,
                                     "strategy": self.scorer.strategy_for(ga_weeks, first_trimester_scan)}}
        s = self.scorer.score(present, absent, uncertain,
                              candidate_genes=candidate_genes, ga_weeks=ga_weeks,
                              cardiac_protocol=cardiac_protocol,
                              first_trimester_scan=first_trimester_scan, very_short_bone=very_short)
        c = self.calibrator.calibrate(s.raw, s.group, s.evidence_cap)
        cand = None
        if candidate_genes:
            known = {g.upper() for d in self.kb.diseases.values() for g in d.genes}
            cand = {"genes": list(candidate_genes),
                    "not_in_knowledge_base": [g for g in candidate_genes if g.upper() not in known]}
        sd, cd = asdict(s), asdict(c)
        path = self.pathway.run(sd, cd, list(present) + list(uncertain), cma_done, cfdna_low_risk,
                                context, definite=list(present), ga_weeks=ga_weeks)
        # Keep the API field, but derive it from the same decision shown on screen.
        r = {"test": path["summary"], "reasons": [path["answer"]["reason"]],
             "caveats": [], "panel_genes": [x["gene"] for x in sd["virtual_panel"] if x["tier"] == 1]}
        strategy = self.scorer.strategy_for(ga_weeks, first_trimester_scan)
        look = self.nextlook.suggest(s.posterior, list(present), list(absent), list(uncertain), ga_weeks,
                                     cardiac_protocol, strategy)

        def answer_for(p, a, u):
            s2 = self.scorer.score(p, a, u, ga_weeks=ga_weeks, cardiac_protocol=cardiac_protocol,
                                   first_trimester_scan=first_trimester_scan, very_short_bone=very_short)
            c2 = self.calibrator.calibrate(s2.raw, s2.group, s2.evidence_cap)
            t2 = self.pathway.run(asdict(s2), asdict(c2), p + u, cma_done, cfdna_low_risk, context, definite=p,
                                  ga_weeks=ga_weeks)
            return t2["answer"]["word"], t2["monogenic"]["probability"]
        word = path["answer"]["word"]
        P, A, U = list(present), list(absent), list(uncertain)
        changes = decision.what_changes(answer_for, word, P, A, U, look["items"], self.kb.ont.label) if P or U else []
        path["decision"] = decision.assess(path["monogenic"], word, changes, len(P) + len(U), s.nongenetic_pattern,
                                           CONSIDER, SEQUENCE, path.get("rule")) if P or U else None
        jur_code = jurisdiction or self.jurisdiction
        jur_out = evaluate_jurisdiction(
            jur_code, self.kb, list(present), cma_done=cma_done, context=context, ga_weeks=ga_weeks,
            mono_prob=(path.get("monogenic") or {}).get("probability"),
            cnv_prob=(path.get("shares") or {}).get("cnv"),
            shares=path.get("shares") or {},
        )
        return {"score": sd, "likelihood": cd, "recommendation": r, "test_pathway": path,
                "jurisdiction_assessment": jur_out,
                "candidate_genes": cand, "next_look": look,
                "gene_list": build_gene_list(self.engine, seen, absent, uncertain, ga_weeks, cardiac_protocol, path),
                "scan_context": {"ga_weeks": ga_weeks, "cardiac_protocol": cardiac_protocol,
                                 "strategy": strategy}}

    def packet(self, res: dict) -> dict:
        """Lab referral packet for a result dict that has findings, score, likelihood and recommendation."""
        return build_packet(res["case_id"], res["gestational_age_weeks"], res["findings"], res["score"],
                            res["likelihood"], res["recommendation"], self.kb.group_of,
                            res.get("test_pathway"), res["gene_list"])

    def run(self, report: str, case_id: str = "case-1", cma_done: bool = False, candidate_genes=None,
            cfdna_low_risk: bool = False, context: dict | None = None, extraction=None,
            jurisdiction: str | None = None) -> dict:
        """extraction: findings already read from the report, so a slow model call can run outside a lock."""
        ex = extraction if extraction is not None else self.extractor.extract(report)
        out = self.run_terms(ex.present(), ex.absent(), ex.uncertain(), cma_done, candidate_genes,
                             cfdna_low_risk, context, ga_weeks=ex.ga_weeks,
                             cardiac_protocol=detect_cardiac_protocol(report),
                             jurisdiction=jurisdiction)
        res = {
            "case_id": case_id,
            "disclaimer": DISCLAIMER,
            "gestational_age_weeks": ex.ga_weeks,
            "extractor": ex.extractor,
            "warnings": ex.warnings,
            "findings": [f.to_dict() for f in ex.findings],
            **out,
            "phenopacket": to_phenopacket(ex, case_id, self.kb.meta["hpo_version"]),
            "knowledge_base": self.kb.meta,
            "attribution": attribution(self.kb.meta["hpo_version"]),
        }
        res["referral_packet"] = self.packet(res)
        return res
