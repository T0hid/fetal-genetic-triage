"""One prenatal case from VCF and scan findings to a shortlist or a deferral. Research use only.

Order: verified linkage, call reading, annotation, quality, frequency and impact filters, inheritance,
candidate genes, ranking with the same fetus's findings, variant pattern, uncertainty. The command line, API,
web page and PDF all use `run_case`. The findings come from the case file locked before testing when there is one.

Three things are kept apart. The phenotype score uses findings only. The variant pattern is added to it to give
the final order (variant_evidence.py). PP4 is worked out from the findings alone and shown beside each gene; it
does not change the order, and no variant is classified here. The gene list from before testing only labels the
final genes: no gene is added or dropped because of it.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
from collections import defaultdict
from importlib import metadata
from pathlib import Path
from typing import Any

from ..fetal_kb import CURATION_STUDIES
from ..kb import load_resource
from ..multimodal import MultiModalFetalEngine
from .annotate import AnnotationResources, Annotator
from .candidates import AlleleAudit, CandidateGene, GeneNames, derive_candidates
from .casefile import compare, prediction
from .manifest import CaseInputError, CaseManifest, load_manifest
from .shortlist import decide, engine_fingerprint, load_calibration
from .variant_evidence import gene_evidence, load_evidence, table_sha256
from .variants import CaseCalls, Reference, read_case

RESULT_SCHEMA = "fetal_case_result_v2"
PP4_SHOWN = 20
PP4_NOTE = ("PP4 is a separate research check of how much better the scan findings fit this gene than the other fetal "
            "disease genes. It is not part of the order, a high rank is not PP4 evidence, and the levels have not been "
            "tested on real sequencing cases.")
PP4_LEVELS = {"PP4_Moderate_Plus": "moderate plus, 3 points", "PP4_Supporting": "supporting, 1 point"}
_INHERITANCE = {"dominant": "AD", "x_linked": "XL", "recessive_homozygous": "AR", "compound_heterozygous": "AR"}
DISCLAIMER = ("Research use only. Not clinically validated. The software suggests genes for review; "
              "classification and reporting decisions belong to the clinical scientist.")


def _sha256(path: Path) -> str:
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def collect_phenotype(manifest: CaseManifest, engine: MultiModalFetalEngine) -> dict[str, Any]:
    """Merge the examinations that were available before the molecular result."""
    ont = engine.kb.ont
    used: list[dict] = []
    left_out: list[dict] = []
    cautions: list[str] = []
    seen: dict[str, dict[str, list[dict]]] = defaultdict(lambda: defaultdict(list))
    for exam in manifest.examinations:
        summary = {"id": exam.exam_id, "type": exam.exam_type, "source": exam.source, "ga_weeks": exam.ga_weeks}
        if exam.before_molecular_result is False:
            left_out.append({**summary, "reason": "recorded after the molecular result"})
            continue
        if exam.before_molecular_result is None:
            if manifest.purpose == "benchmark":
                left_out.append({**summary, "reason": "timing against the molecular result is unknown"})
                continue
            cautions.append(f"Examination {exam.exam_id}: timing against the molecular result is unknown, so the "
                            "findings may have been shaped by the diagnosis")
        rows = [(f.hpo_id, f.status, f.evidence, "coded") for f in exam.findings]
        if exam.report_file is not None:
            extraction = engine.base.rules.extract(exam.report_file.read_text(encoding="utf-8"))
            rows += [(f.hpo_id, f.status, f.evidence, "report text") for f in extraction.findings]
            cautions += [f"Examination {exam.exam_id}: {w}" for w in extraction.warnings]
            summary["report_sha256"] = _sha256(exam.report_file)
            if extraction.ga_weeks is not None:
                if exam.ga_weeks is None:
                    summary["ga_weeks"] = extraction.ga_weeks
                elif abs(extraction.ga_weeks - exam.ga_weeks) >= 1:
                    cautions.append(f"Examination {exam.exam_id}: gestational age is {exam.ga_weeks:g} weeks in the "
                                    f"manifest and {extraction.ga_weeks:.1f} weeks in the report text")
        for raw_id, status, evidence, origin in rows:
            hpo_id = ont.resolve(raw_id)
            if hpo_id is None or not ont.is_phenotype(hpo_id):
                raise CaseInputError(f"Examination {exam.exam_id}: {raw_id} is not a current HPO phenotype term")
            seen[hpo_id][status].append({"examination": exam.exam_id, "evidence": evidence, "from": origin,
                                         **({"supplied_id": raw_id} if raw_id != hpo_id else {})})
        used.append(summary)

    findings = []
    for hpo_id, by_status in seen.items():
        conflict = "present" in by_status and "absent" in by_status
        status = "uncertain" if conflict else next(
            s for s in ("present", "uncertain", "absent", "unassessed") if s in by_status)
        if conflict:
            cautions.append(f"{ont.label(hpo_id)} is present in one examination and absent in another; ranked as uncertain")
        findings.append({"hpo_id": hpo_id, "label": ont.label(hpo_id), "status": status, "conflict": conflict,
                         "records": {s: r for s, r in by_status.items()}})
    if any(e["type"] == "fetal_mri" for e in used):
        cautions.append("Fetal MRI findings are included; the shortlist was calibrated on mixed prenatal imaging reports")
    ages = [e["ga_weeks"] for e in used if e["ga_weeks"] is not None]
    return {
        "examinations_used": used, "examinations_left_out": left_out, "findings": findings,
        "ga_weeks": max(ages) if ages else None, "cautions": cautions,
        **{s: [f["hpo_id"] for f in findings if f["status"] == s] for s in ("present", "absent", "uncertain")},
    }


def _gene_names(engine: MultiModalFetalEngine) -> GeneNames:
    """Map VEP genes to engine symbols by HGNC identifier, because GRCh37 symbols can be outdated."""
    symbols: dict[str, list[str]] = defaultdict(list)
    for gene, validity in engine.fkb.validity.items():
        if validity.hgnc_id:
            symbols[validity.hgnc_id].append(gene)
    known = set(engine.all_genes)

    def name(hgnc_id: str | None, symbol: str | None) -> str | None:
        options = list(symbols.get(hgnc_id or "", []))
        if symbol and symbol.upper() not in options:
            options.append(symbol.upper())
        if not options:
            return None

        def preference(gene: str) -> tuple:
            validity = engine.fkb.validity.get(gene)
            return gene not in engine.phrank.gene_anc, gene not in known, -(validity.gencc_rank if validity else 0), gene

        return min(options, key=preference)

    return name


def _provenance(manifest: CaseManifest, engine: MultiModalFetalEngine, annotator: Annotator, config: dict,
                clinvar_note: str) -> dict[str, Any]:
    kb = engine.kb.meta
    return {
        "software_version": metadata.version("fetal-genetic-triage"),
        "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "manifest_sha256": manifest.sha256,
        "case_file_sha256": manifest.case_file["sha256"] if manifest.case_file else None,
        "input_sha256": {role: _sha256(m.vcf) for role, m in manifest.members.items()},
        "filter_config": {"version": config["version"], "status": config["status"], "sources": config["sources"],
                          "settings": {k: config[k] for k in ("quality", "frequency", "impact", "clinvar_review")}},
        "annotation": {**annotator.provenance(), "clinvar_use": clinvar_note},
        "ranking": {"engine_mode": engine.mode, "hpo_version": kb.get("hpo_version"),
                    "sources": list(engine.kb.sources), "weights_sha256": engine.calibration_provenance["weights_sha256"],
                    "variant_evidence_sha256": table_sha256(engine.data_dir),
                    "gene_validity": engine.fkb.meta.get("open_validity"),
                    "cohort_studies": engine.fkb.studies_included},
    }


def _clinvar_policy(manifest: CaseManifest, annotator: Annotator) -> tuple[bool, str]:
    released = annotator.clinvar_date()
    if released is None:
        return False, "No ClinVar file is configured, so known pathogenic alleles were not looked up"
    if manifest.purpose == "benchmark" and manifest.information_cutoff and released > manifest.information_cutoff:
        return False, (f"Withheld: the ClinVar release {released} is later than the case cutoff "
                       f"{manifest.information_cutoff} and could contain this case's diagnosis")
    return True, f"ClinVar release {released}"


def order_genes(engine: MultiModalFetalEngine, genes: list[CandidateGene], audits: dict[str, AlleleAudit],
                phenotype: dict[str, Any], evidence: dict | None, cardiac_protocol: str | None = None,
                details: bool = True) -> list[dict[str, Any]]:
    """Candidate genes in final order: phenotype score plus what the variant pattern adds."""
    cards = engine.rank_candidates(
        phenotype["present"], phenotype["absent"], phenotype["uncertain"], candidate_genes=[g.gene for g in genes],
        ga_weeks=phenotype["ga_weeks"], cardiac_protocol=cardiac_protocol, top_k=None,
        include_details=details)["candidates"]
    by_gene = {g.gene: g for g in genes}
    for card in cards:
        card["phenotype_rank"] = card["rank"]
        card["variant_evidence"] = gene_evidence(by_gene[card["gene"]], audits, evidence)
        card["final_score"] = round(card["v2_ranking_score"] + card["variant_evidence"]["added_to_score"], 4)
    cards.sort(key=lambda c: (-c["final_score"], c["phenotype_rank"]))
    for rank, card in enumerate(cards, start=1):
        card["rank"] = rank
    return cards


def _pp4(engine: MultiModalFetalEngine, phenotype: dict[str, Any], candidate: CandidateGene,
         cardiac_protocol: str | None) -> dict[str, Any]:
    """The research PP4 check for one gene, from the scan findings only."""
    if not phenotype["present"]:
        return {"level": None, "text": "Not assessed: no present finding."}
    modes = [_INHERITANCE[m["model"]] for m in sorted(candidate.models, key=lambda m: m["support"] != "supported")
             if m["model"] in _INHERITANCE]
    found = engine.assess_pp4(
        phenotype["present"], candidate.gene, absent=phenotype["absent"], uncertain=phenotype["uncertain"],
        ga_weeks=phenotype["ga_weeks"], cardiac_protocol=cardiac_protocol, inheritance=modes[0] if modes else None)["pp4"]
    if found["pp4_points"] > 0:
        return {"level": found["pp4_tier"].removeprefix("PP4_"), "tier": found["pp4_tier"], "status": found["evidence_status"], "inheritance": modes[0] if modes else None,
                "text": f"The findings fit this gene better than other fetal genes: research level {PP4_LEVELS[found['pp4_tier']]}, not validated."}
    return {"level": None, "tier": found["pp4_tier"], "status": found["evidence_status"], "inheritance": modes[0] if modes else None,
            "text": f"Not met or withheld. {found['status_reason']}"}


def _gene_card(card: dict, candidate: CandidateGene, audits: dict[str, AlleleAudit], engine: MultiModalFetalEngine,
               before: dict[str, Any], pp4: dict[str, Any] | None) -> dict:
    contributions = {k: round(engine.rank_weights[k] * v, 4) for k, v in card["layer_scores"].items()}
    phenotype_layers = set(engine.pure_weights)
    return {
        "rank": card["rank"], "gene": card["gene"], "ranking_score": card["final_score"],
        "phenotype_rank": card["phenotype_rank"], "phenotype_score": card["v2_ranking_score"],
        "variant_evidence": card["variant_evidence"], "before_testing": compare(card["gene"], before), "pp4": pp4,
        "score_parts": {
            "phenotype_match": {k: v for k, v in contributions.items() if k in phenotype_layers},
            "general_gene_priors": {k: v for k, v in contributions.items() if k not in phenotype_layers},
            "variant_pattern": card["variant_evidence"]["added_to_score"],
        },
        "in_gene_catalogue": card["gene"] in engine.phrank.gene_anc,
        "inheritance_support": candidate.inheritance_support,
        "established_modes": candidate.established_modes, "models": candidate.models,
        "variants": [audits[k].to_dict() for k in candidate.alleles],
        "phenotype": {k: card.get(k) for k in (
            "best_catalog_disease", "best_catalog_disease_id", "matched_findings", "absent_findings_impact",
            "fetal_cohort_cases", "fetal_cohort_studies", "unseen_expected_features", "validity")},
    }


def run_case(manifest_path: str | Path, engine: MultiModalFetalEngine,
             resources: AnnotationResources | None = None) -> tuple[dict[str, Any], list[AlleleAudit]]:
    """Analyse one case. Returns the review record and the audit row of every supported fetal allele."""
    manifest = load_manifest(manifest_path)
    if not manifest.same_fetus_verified:
        raise CaseInputError("The manifest does not verify that the VCF and the scan findings belong to the same fetus. "
                             "They are not combined until a record confirms it")
    resources = resources or AnnotationResources.from_env()
    if resources.genome_build != manifest.genome_build:
        raise CaseInputError(f"The case is {manifest.genome_build} and the configured annotation is "
                             f"{resources.genome_build}. Coordinates are not converted")
    phenotype = collect_phenotype(manifest, engine)
    config = load_resource("case_filter.json")
    reference = Reference(resources.fasta, resources.genome_build)
    annotator = Annotator(resources, reference)
    use_clinvar, clinvar_note = _clinvar_policy(manifest, annotator)

    calls: CaseCalls = read_case(manifest, reference)
    genes, audits, stages = derive_candidates(
        manifest, calls.alleles, config, lambda keys: annotator.annotate(keys, use_clinvar), _gene_names(engine),
        lambda gene: engine.fkb.validity[gene].established_mois if gene in engine.fkb.validity else [])

    present = phenotype["present"]
    cardiac_protocol = manifest.case_file["examination"]["cardiac_protocol"] if manifest.case_file else None
    before = prediction(manifest.case_file)
    evidence, evidence_problem = load_evidence(engine.data_dir)
    by_key = {a.allele.key: a for a in audits}
    by_gene = {g.gene: g for g in genes}
    blocked, phenotype_cautions = engine.check_pp4_safety_cautions(present)
    ranked = order_genes(engine, genes, by_key, phenotype, evidence, cardiac_protocol)
    calibration, problem = load_calibration(engine)
    decision = decide(ranked, calibration, problem, present,
                      " ".join(phenotype_cautions) if blocked and present else None,
                      both_parents=manifest.family_structure == "trio")
    checked = {*decision["genes"], *(c["gene"] for c in ranked[:PP4_SHOWN])}

    cautions = calls.cautions + phenotype["cautions"] + ([] if blocked else phenotype_cautions)
    if evidence_problem:
        cautions.append(evidence_problem)
    if before["available"] and manifest.case_file["gene_list"].get("engine") != engine_fingerprint(engine):
        cautions.append("The gene list from before testing was made with other data or settings than this analysis")
    if manifest.case_file is None and any(e.report_file for e in manifest.examinations):
        cautions.append("The report text was read here by rules only, which miss findings, and nobody confirmed them. "
                        "Use the case file from the scan report page instead")
    if not manifest.relationships_verified and len(manifest.members) > 1:
        cautions.append("Family relationships are not verified, so inheritance statements are provisional")
    if calls.unsupported:
        cautions.append(f"{len(calls.unsupported)} fetal allele(s) of unsupported type were not assessed; they are listed")
    if manifest.cohort in CURATION_STUDIES:
        cautions.append(f"{manifest.cohort} was used to fit the ranker, so this result is not an independent evaluation")
    if manifest.purpose == "benchmark":
        cautions.append("Gene and phenotype databases may be newer than the case and may contain it")
    result = {
        "schema_version": RESULT_SCHEMA, "disclaimer": DISCLAIMER, "research_use_only": True,
        "clinical_use_allowed": False,
        "review": {"status": "awaiting clinical scientist review", "decision": None},
        "case": {
            "case_id": manifest.case_id, "purpose": manifest.purpose, "cohort": manifest.cohort,
            "family_structure": manifest.family_structure, "genome_build": manifest.genome_build,
            "fetal_sex": manifest.fetal_sex, "same_fetus_basis": manifest.same_fetus_basis,
            "relationships_verified": manifest.relationships_verified,
            "relationships_basis": manifest.relationships_basis,
            "parents_affected": {r: m.affected for r, m in manifest.members.items() if r != "fetus"},
            "information_cutoff": manifest.information_cutoff.isoformat() if manifest.information_cutoff else None,
        },
        "phenotype": phenotype,
        "filtering": {"input_counts": calls.counts, "stage_counts": stages, "candidate_genes": len(genes),
                      "unsupported_alleles": calls.unsupported},
        "outcome": decision,
        "before_testing": {k: v for k, v in before.items() if k != "positions"},
        "ranked_genes": [_gene_card(c, by_gene[c["gene"]], by_key, engine, before,
                                    _pp4(engine, phenotype, by_gene[c["gene"]], cardiac_protocol) if c["gene"] in checked else None)
                         for c in ranked],
        "pp4": PP4_NOTE,
        "cautions": cautions,
        "provenance": _provenance(manifest, engine, annotator, config, clinvar_note),
    }
    return result, audits


def write_outputs(result: dict, audits: list[AlleleAudit], directory: str | Path) -> list[Path]:
    """Write the review record, one audit row per fetal allele, and the PDF."""
    from ..web.report_pdf import build_case_pdf

    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True, mode=0o700)
    stem = result["case"]["case_id"]
    paths = [out / f"{stem}.result.json", out / f"{stem}.alleles.tsv", out / f"{stem}.report.pdf"]
    paths[0].write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    with open(paths[1], "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["allele", "stage", "reasons", "flags", "genes", "genotype", "filter_frequency", "source_records"])
        for a in audits:
            writer.writerow([
                a.allele.key, a.stage, "; ".join(a.reasons), "; ".join(a.flags), ",".join(sorted(a.effects)),
                a.allele.fetus.genotype, "" if a.frequency is None else a.frequency,
                ";".join(f"{s.record_number}:{s.chrom}:{s.pos}:{s.ref}>{s.alt}:{s.record_id or '.'}" for s in a.allele.sources)])
        for u in result["filtering"]["unsupported_alleles"]:
            writer.writerow([f"{u['chrom']}-{u['pos']}-{u['ref']}-{u['alt']}", "unsupported", u["reason"], "", "",
                             u["genotype"], "", f"{u['record_number']}:{u['record_id'] or '.'}"])
    paths[2].write_bytes(build_case_pdf(result))
    return paths


def summary_text(result: dict) -> str:
    case, outcome, filtering = result["case"], result["outcome"], result["filtering"]
    lines = [f"PRENATAL CASE {case['case_id']}",
             f"Input: {case['family_structure'].replace('_', ' ')}, {case['genome_build']}",
             "Present findings: " + (", ".join(f["label"] for f in result["phenotype"]["findings"]
                                               if f["status"] == "present") or "none"),
             "Fetal alleles by stage: " + ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in filtering["stage_counts"].items()),
             f"Unsupported alleles: {len(filtering['unsupported_alleles'])}   Candidate genes: {filtering['candidate_genes']}"]
    if outcome["decision"] == "shortlist":
        lines.append("Shortlist: " + ", ".join(outcome["genes"]))
    else:
        lines.append("Deferred to scientist review:")
        lines += [f"  - {r}" for r in outcome["deferral_reasons"]]
    if result["ranked_genes"]:
        lines.append("Ranked candidates" + ("" if outcome["decision"] == "shortlist" else " (not a shortlist)") + ":")
        for g in result["ranked_genes"]:
            models = ", ".join(sorted({m["model"].replace("_", " ") for m in g["models"]}))
            lines.append(f"  {g['rank']:3d}. {g['gene']:12s} score {g['ranking_score']:+.3f}  {models} "
                         f"[inheritance {g['inheritance_support']}]")
            lines.append(f"       {g['before_testing']['text']} Variant: {g['variant_evidence']['text']}"
                         + (f" PP4: {g['pp4']['text']}" if g["pp4"] else ""))
    lines += [f"Caution: {c}" for c in result["cautions"]]
    lines += [outcome["filter_loss_note"], f"Review status: {result['review']['status']}"]
    return "\n".join(lines)
