"""Command line for the prenatal triage, ranking, PP4 and VCF case workflows."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .extract.llm import LLMClient
from .fetal_intel import FetalIntelEngine
from .fetal_kb import load_fetal_kb
from .kb import build_kb
from .multimodal import MultiModalFetalEngine, load_multimodal_engine
from .pipeline import Triage
from .pretest import gene_list_tsv


def _fmt(res: dict) -> str:
    L = []
    L.append("FETAL GENETIC TRIAGE")
    ga = res["gestational_age_weeks"]
    L.append(f"Gestational age: {ga if ga is not None else 'not stated'} weeks   Extractor: {res['extractor']}")
    for w in res["warnings"]:
        L.append(f"  warning: {w}")
    pk = res["referral_packet"]
    ph, ey, ps, gl = pk["phenotype"], pk["expected_yield"], pk["phenotype_score"], pk["gene_list"]
    L.append("\nLAB REFERRAL PACKET (pre-sequencing)")
    L.append("\n1. Phenotype (HPO)")
    L.append(f"  Organ systems: {', '.join(ph['organ_systems']) or 'none recognised'}")
    for grp, items in ph["present_by_system"].items():
        L.append(f"  {grp}: " + "; ".join(f"{x['label']} ({x['hpo_id']})" for x in items))
    if ph["looked_for_not_seen"]:
        L.append("  Looked for, not seen: " + "; ".join(f"{x['label']} ({x['hpo_id']})" for x in ph["looked_for_not_seen"]))
    if ph["uncertain"]:
        L.append("  Uncertain: " + "; ".join(f"{x['label']} ({x['hpo_id']})" for x in ph["uncertain"]))
    L.append("  Evidence:")
    for f in res["findings"]:
        L.append(f"    [{f['status']:9s}] {f['hpo_id']}  {f['label']}   <- \"{f['evidence']}\"")
    if pk["stage"] == "review_required":
        L.extend(["Review required", pk["reason"], res["attribution"]])
        return "\n".join(L)
    s = res["score"]
    L.append("\n2. Expected diagnostic yield")
    if ey:
        L.append(f"  About {res['test_pathway']['yield']['label']}. {ey['meaning']}")
    _gy = (f"average {ps['group_yield']:.0%}" if ps.get("group_yield_significant", True) else
           f"average not distinguishable from zero (p = {ps.get('group_p', '')})")
    if ps.get("fixed"):
        L.append(f"  Single-gene cause, group {ps['phenotype_group']}: {ps['probability']:.0%}"
                 f" (95% range {ps['low']:.0%} to {ps['high']:.0%}). {ps['note']}")
    else:
        L.append(f"  Phenotype score (feeds the single-gene estimate, not a separate yield): {ps['probability']:.0%}"
                 f" (95% range {ps['low']:.0%} to {ps['high']:.0%}), group {ps['phenotype_group']}"
                 f" {_gy} ({ps['source']})")
    if s["nongenetic_pattern"]:
        L.append(f"  low-yield pattern: {s['nongenetic_pattern']}")
    if pk["inheritance_share"]:
        L.append("  Phenotype fit by inheritance: " + ", ".join(f"{m} {v:.0%}" for m, v in pk["inheritance_share"].items()))
    L.append("  Conditions that fit best:")
    for d in s["drivers"]:
        L.append(f"    {d['share']:.1%}  {d['name']} ({d['disease_id']})  matches: {', '.join(d['matched']) or '-'}")
    dom = s.get("dominance") or {}
    if dom.get("limited") and s["drivers"]:
        L.append(f"  Estimate limited: {s['drivers'][0]['name']} makes up {dom['top_share']:.0%} of the fit, so its effect was capped.")
    look = (res.get("next_look") or {}).get("items") or []
    if look:
        L.append("  What to look for next on the scan:")
        L += [f"    {i}. {x['structure']} (look for: {x['label'].lower()})" for i, x in enumerate(look, 1)]
        L.append("    " + res["next_look"]["note"])
    L.append("\n3. Gene list before testing")
    L.append(f"  {gl['reason']}")
    if gl["warning"]:
        L.append(f"  Warning: {gl['warning']}")
        if gl["check_on_scan"]:
            L.append("  Not mentioned in the report: " + ", ".join(gl["check_on_scan"]))
    if gl["given"]:
        L.append(f"  {gl['n_genes']} genes in order. First {gl['top_group']}: "
                 + ", ".join(g["gene"] for g in gl["genes"][:gl["top_group"]]))
        L.append(f"  {gl['reliability']['text']}")
        L.append(f"  Note: {gl['note']}")
    tp = res.get("test_pathway")
    if tp:
        L.append(f"\n4. Should this case be sequenced? {tp['answer']['word']}. {tp['answer']['reason']}")
        d = tp.get("decision")
        if d:
            L.append(f"   {d['title']}. {d['text']}")
            kinds = {"not_confirmed": "not confirmed", "confirmed": "confirmed", "ruled_out": "ruled out", "also_seen": "also seen"}
            L += [f"   Would change it: {c['label']} {kinds[c['kind']]} -> {c['answer']} ({c['probability']:.0%})" for c in d["changes"]]
        L.append(f"   Test order: {tp['summary']}")
        for st in tp["steps"]:
            p = "-" if st["finds_cause"] is None else f"{st['finds_cause']:.0%}"
            L.append(f"   [{st['order'] or '-'}] {st['test']}: {st['action']} (finds cause if earlier steps normal: {p})")
        if tp.get("msac"):
            f = tp["funded"]
            L.append(f"\n5. Research comparison (MSAC 1793 deferred, no funding decision): {tp['msac']['line']}")
            L.append(f"   {f['summary'] if f['applied'] else f['note']}")
    if res.get("candidate_genes"):
        L.append("\nCandidate genes, ranked by fit: " + (", ".join(g["gene"] for g in s["gene_ranking"]) or "none in the database"))
    if not tp:
        L.append(f"\n4. Test: {pk['test']['suggestion']}. {pk['test'].get('reason', '')}")
    L.append(f"\n{res['attribution']}")
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="fgt", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("triage", help="triage one report")
    t.add_argument("report", help="text file with the report, or - for stdin")
    t.add_argument("--case-id", default="case-1")
    t.add_argument("--cma-done", action="store_true", help="chromosomal microarray already reported normal")
    t.add_argument("--cfdna-low-risk", action="store_true", help="cell-free DNA (NIPT) screening gave a low-chance result")
    t.add_argument("--funded-genome", action="store_true",
                   help="show the funded genome pathway (draft MSAC 1793: genome alone, or exome plus microarray)")
    t.add_argument("--singleton", action="store_true", help="parents not available: singleton instead of trio")
    t.add_argument("--nt-mm", type=float, help="first-trimester nuchal translucency in mm")
    t.add_argument("--long-bone-centile", type=float, help="long-bone length centile")
    t.add_argument("--growth-centile", type=float, help="estimated fetal weight centile")
    t.add_argument("--placental-insufficiency", choices=["yes", "no"], help="signs of placental insufficiency")
    t.add_argument("--nongenetic-cause", action="store_true", help="infection, teratogen or poorly controlled diabetes")
    t.add_argument("--malformation-complex", action="store_true",
                   help="known complex with no gene, e.g. limb body wall complex")
    t.add_argument("--sources", default="ORPHA", help="disease annotation sources: ORPHA (OMIM-free default) or ORPHA,OMIM (requires --allow-omim)")
    t.add_argument("--allow-omim", action="store_true", help="explicitly authorize loading OMIM rows (requires appropriate licence)")
    t.add_argument("--jurisdiction", default="neutral", choices=["neutral", "au_msac1793", "uk_nhs_r21", "us_smfm_acmg"],
                   help="jurisdiction pathway module (default: neutral)")
    t.add_argument("--llm-url", help="OpenAI-compatible base URL of a local model, e.g. http://localhost:11434/v1")
    t.add_argument("--llm-model", default="medgemma-27b-text",
                   help="model name; give two comma-separated models for the validated hybrid (findings need both)")
    t.add_argument("--extractor", choices=["hybrid", "llm"], default="hybrid",
                   help="hybrid = rules + LLM(s) (default when --llm-url is set); llm = LLM only")
    t.add_argument("--llm-api-key-env", default="FGT_LLM_API_KEY",
                   help="name of the environment variable holding the API key (never pass the key itself)")
    t.add_argument("--genes", help="research use after sequencing only: restrict the gene ranking to these genes")
    t.add_argument("--json", action="store_true", help="print full JSON")
    t.add_argument("--phenopacket", help="write a GA4GH phenopacket to this path")
    t.add_argument("--gene-list", help="write the gene list made before testing (TSV) to this path")
    t.add_argument("--case-file", help="lock the findings, test plan and gene list in a case file at this path, for `fgt case`. "
                                       "Read the printed findings first; needs --confirmed-by")
    t.add_argument("--confirmed-by", help="role or initials of the clinician who checked the coded findings against the report")
    t.add_argument("--no-result-known", action="store_true",
                   help="state that no genetic result is known yet; without it the gene list is not treated as a prediction")
    t.add_argument("--packet", help="write the lab referral packet (JSON, includes the phenopacket) to this path")

    cs = sub.add_parser("case", help="VCF case workflow: calls and scan findings to a gene shortlist or a deferral")
    cs.add_argument("manifest", help="case manifest (schemas/fetal_case_manifest.schema.json)")
    cs.add_argument("--output-dir", help="write the result (JSON), allele audit (TSV) and report (PDF) to this folder")
    cs.add_argument("--json", action="store_true", help="print full JSON output")

    fr = sub.add_parser("fetal-rank", help="Option 1: gestational-age-aware candidate gene/VUS prioritisation")
    fr.add_argument("report", nargs="?", help="text file with fetal imaging report, or - for stdin (omit if using --hpo)")
    fr.add_argument("--hpo", help="comma-separated present HPO IDs (e.g. HP:0001274,HP:0001789)")
    fr.add_argument("--absent-hpo", help="comma-separated explicitly absent HPO IDs")
    fr.add_argument("--genes", help="comma-separated candidate genes; for a VCF use fgt case")
    fr.add_argument("--ga", type=float, help="gestational age in weeks")
    fr.add_argument("--sources", default="ORPHA", help="ORPHA (OMIM-free default) or ORPHA,OMIM (requires --allow-omim)")
    fr.add_argument("--allow-omim", action="store_true", help="explicitly authorize loading OMIM rows")
    fr.add_argument("--top-k", type=int, default=20)
    fr.add_argument("--no-fetal-prior", action="store_true", help="ablation: disable PanelApp/GenCC/cohort gene prior")
    fr.add_argument("--v2", action="store_true", help="use FetalPP4 v2 multi-modal engine (Descartes + MGI/IMPC + gnomAD)")
    fr.add_argument("--case-id", default="case-1")
    fr.add_argument("--json", action="store_true", help="print full JSON output")
    fr.add_argument("--phenopacket", help="write enriched GA4GH Phenopacket v2 JSON to this path")

    pp = sub.add_parser("pp4", help="Research-only safeguarded Bayesian prenatal PP4 assessment (NOT for clinical VUS upgrades)")
    pp.add_argument("--gene", required=True, help="candidate HGNC gene symbol (e.g. FGFR3)")
    pp.add_argument("--hpo", required=True, help="comma-separated present HPO IDs")
    pp.add_argument("--absent-hpo", help="comma-separated explicitly absent HPO IDs")
    pp.add_argument("--ga", type=float, help="gestational age in weeks")
    pp.add_argument("--sources", default="ORPHA", help="ORPHA (OMIM-free default) or ORPHA,OMIM (requires --allow-omim)")
    pp.add_argument("--allow-omim", action="store_true", help="explicitly authorize loading OMIM rows")
    pp.add_argument("--non-pp4-points", type=int, help="legacy undifferentiated points (withheld unless PP1 is tracked separately)")
    pp.add_argument("--pp1-points", type=int, help="explicit PP1 co-segregation points (enforces Biesecker 2024 PP1+PP4 <= +5 cap)")
    pp.add_argument("--other-points", type=int, help="explicit non-PP1/non-PP4 ACMG points")
    pp.add_argument("--acmg-codes", help="strict ACMG code string (e.g. 'PM2_Supporting, PP3_Moderate' or multi-allele with '||')")
    pp.add_argument("--inheritance", help="candidate inheritance mode (AD, AR, XL, MT)")
    pp.add_argument("--phase", help="variant phase (cis, trans, de_novo, unphased, unknown)")
    pp.add_argument("--pp4-scope", default="human_clinical_only", choices=["human_clinical_only", "multimodal_pure"],
                    help="PP4 feature scope (default: human_clinical_only; biological layers kept in ranking only)")
    pp.add_argument("--json", action="store_true", help="print full JSON output")
    a = ap.parse_args(argv)

    def _check_sources(raw_src: str, allow_omim: bool) -> tuple[str, ...]:
        srcs = tuple(s.strip().upper() for s in raw_src.split(",") if s.strip())
        if "OMIM" in srcs and not allow_omim:
            ap.error("OMIM source requires explicit --allow-omim authorization; default is OMIM-free (--sources ORPHA).")
        return srcs

    if a.cmd == "pp4":
        srcs = _check_sources(a.sources, a.allow_omim)
        kb = build_kb(sources=srcs)
        fkb = load_fetal_kb()
        mm = MultiModalFetalEngine(kb, fkb)
        p_ids = [kb.ont.resolve(x.strip()) for x in a.hpo.split(",") if x.strip()]
        p_ids = [x for x in p_ids if x]
        a_ids = [kb.ont.resolve(x.strip()) for x in (a.absent_hpo or "").split(",") if x.strip()]
        a_ids = [x for x in a_ids if x]
        res = mm.assess_pp4(
            p_ids, a.gene, absent=a_ids, ga_weeks=a.ga,
            existing_non_pp4_points=a.non_pp4_points,
            pp1_points=a.pp1_points,
            other_non_pp1_pp4_points=a.other_points,
            acmg_codes_raw=a.acmg_codes,
            inheritance=a.inheritance,
            phase=a.phase,
            pp4_feature_scope=a.pp4_scope,
        )
        if a.json:
            print(json.dumps(res, indent=2))
        else:
            p = res["pp4"]
            print(f"FETALPP4 v2 ({res['mode']}, scope={res['pp4_feature_scope']}): "
                  f"gene={res['gene']} | tier={p['pp4_tier']} (+{p['pp4_points']} pts) | status={p['evidence_status']} "
                  f"| score={res['v2_pure_phenotype_score']:.3f} | eligible={res['clingen_pp4_eligible']}")
            print(f"  Reason: {p.get('status_reason', '')}")
            la = res["locus_accounting"]
            print(f"  Locus accounting ({la['status']}): {la['reason']}")
            for al in la.get("alleles", []):
                print(f"    Allele {al['allele_index']}: other={al['other_non_pp1_pp4_points']}, PP1={al['pp1_points']}, "
                      f"PP4_applied={al['pp4_points_applied_after_cap']} (cap={al['locus_cap_limit']}, capped={al['locus_cap_applied']}) -> "
                      f"research_pts={al['research_points_with_capped_pp4']} (clinical upgrade suppressed)")
        return 0

    if a.cmd == "case":
        from .case.manifest import CaseInputError
        from .case.workflow import run_case, summary_text, write_outputs

        try:
            res, audits = run_case(a.manifest, load_multimodal_engine())
        except (CaseInputError, OSError) as exc:
            print(f"Case not analysed: {exc}", file=sys.stderr)
            return 2
        if a.output_dir:
            write_outputs(res, audits, a.output_dir)
        print(json.dumps(res, indent=2) if a.json else summary_text(res))
        return 0

    if a.cmd == "fetal-rank":
        srcs = _check_sources(a.sources, a.allow_omim)
        kb = build_kb(sources=srcs)
        fkb = load_fetal_kb()
        cands = [g.strip().upper() for g in a.genes.split(",") if g.strip()] if a.genes else None
        if a.v2:
            mm = MultiModalFetalEngine(kb, fkb)
            if a.hpo:
                p_ids = [kb.ont.resolve(x.strip()) for x in a.hpo.split(",") if x.strip()]
                p_ids = [x for x in p_ids if x]
                a_ids = [kb.ont.resolve(x.strip()) for x in (a.absent_hpo or "").split(",") if x.strip()]
                a_ids = [x for x in a_ids if x]
                ranked = mm.rank_candidates(p_ids, a_ids, candidate_genes=cands, ga_weeks=a.ga,
                                            use_dev_priors=not a.no_fetal_prior, top_k=a.top_k)
                enriched = mm.base.enrich_phenopacket(p_ids, a_ids, ga_weeks=a.ga, case_id=a.case_id)
                res = {"case_id": a.case_id, **ranked, **enriched}
            else:
                if not a.report:
                    ap.error("fetal-rank requires either a report file or --hpo")
                text = sys.stdin.read() if a.report == "-" else Path(a.report).read_text(encoding="utf-8")
                res = mm.analyze_report(text, candidate_genes=cands, ga_weeks=a.ga, case_id=a.case_id,
                                        use_dev_priors=not a.no_fetal_prior, top_k=a.top_k)
            if a.phenopacket:
                Path(a.phenopacket).write_text(json.dumps(res["phenopacket"], indent=2), encoding="utf-8")
            if a.json:
                print(json.dumps(res, indent=2))
            else:
                print(f"FETALPP4 v2 MULTI-MODAL ({res['mode']}, GA={res['scan_context']['ga_weeks']}w, "
                      f"organs={res['scan_context']['mapped_descartes_fetal_organs']})")
                for c in res["candidates"]:
                    print(f"  {c['rank']:2d}. {c['gene']:12s} rank_score={c['v2_ranking_score']:+6.3f} "
                          f"pure_pheno={c['v2_pure_phenotype_score']:+6.3f} "
                          f"PP4_eligible={c['clingen_pp4_eligible']} cohorts={c.get('fetal_cohort_cases', 0)}")
            return 0
        eng = FetalIntelEngine(kb, fkb, use_fetal_prior=not a.no_fetal_prior)
        if a.hpo:
            p_ids = [kb.ont.resolve(x.strip()) for x in a.hpo.split(",") if x.strip()]
            p_ids = [x for x in p_ids if x]
            a_ids = [kb.ont.resolve(x.strip()) for x in (a.absent_hpo or "").split(",") if x.strip()]
            a_ids = [x for x in a_ids if x]
            ranked = eng.rank_candidates(p_ids, a_ids, candidate_genes=cands, ga_weeks=a.ga, top_k=a.top_k)
            enriched = eng.enrich_phenopacket(p_ids, a_ids, ga_weeks=a.ga, case_id=a.case_id)
            res = {"case_id": a.case_id, **ranked, **enriched}
        else:
            if not a.report:
                ap.error("fetal-rank requires either a report file or --hpo")
            text = sys.stdin.read() if a.report == "-" else Path(a.report).read_text(encoding="utf-8")
            res = eng.analyze_report(text, candidate_genes=cands, ga_weeks=a.ga, case_id=a.case_id, top_k=a.top_k)
        if a.phenopacket:
            Path(a.phenopacket).write_text(json.dumps(res["phenopacket"], indent=2), encoding="utf-8")
        if a.json:
            print(json.dumps(res, indent=2))
        else:
            print(f"FETAL PHENOTYPE INTELLIGENCE ({res['mode']}, GA={res['scan_context']['ga_weeks']}w)")
            for c in res["candidates"]:
                print(f"  {c['rank']:2d}. {c['gene']:12s} score={c['combined_log10_score']:+6.2f} "
                      f"(cat={c['log10_lr_catalog']:+.2f}, fetal={c['log10_lr_fetal']:+.2f}, prior={c['log10_prior_fetal']:+.2f}) "
                      f"[{c['phenotype_fit_tier']}] cohorts={c['fetal_cohort_cases']} "
                      f"PanelApp={c['validity']['panelapp_au_fetal']}/{c['validity']['panelapp_uk_r21']}")
        return 0

    srcs = _check_sources(a.sources, a.allow_omim)
    text = sys.stdin.read() if a.report == "-" else Path(a.report).read_text(encoding="utf-8")
    llm = [LLMClient(a.llm_url, m.strip(), api_key_env=a.llm_api_key_env) for m in a.llm_model.split(",")] if a.llm_url else None
    res = Triage(sources=srcs, llm=llm, mode=a.extractor, allow_omim=a.allow_omim, jurisdiction=a.jurisdiction).run(
        text, a.case_id, a.cma_done, a.genes.split(",") if a.genes else None, a.cfdna_low_risk,
        {"funded_genome": a.funded_genome, "trio_available": not a.singleton, "nt_mm": a.nt_mm,
         "long_bone_centile": a.long_bone_centile, "growth_centile": a.growth_centile,
         "placental_insufficiency": None if a.placental_insufficiency is None else a.placental_insufficiency == "yes",
         "nongenetic_cause": a.nongenetic_cause, "malformation_complex": a.malformation_complex})
    if a.phenopacket:
        Path(a.phenopacket).write_text(json.dumps(res["phenopacket"], indent=2), encoding="utf-8")
    if a.gene_list:
        Path(a.gene_list).write_text(gene_list_tsv(res["gene_list"]), encoding="utf-8")
    if a.case_file:
        from .case.casefile import make_case_file
        from .case.manifest import CaseInputError

        if not a.confirmed_by:
            ap.error("--case-file needs --confirmed-by: a clinician must check the coded findings first")
        try:
            made = make_case_file(res, confirmed_by=a.confirmed_by, no_result_known=a.no_result_known)
        except CaseInputError as exc:
            print(f"No case file written: {exc}", file=sys.stderr)
            return 2
        Path(a.case_file).write_text(json.dumps(made, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if a.packet:
        Path(a.packet).write_text(json.dumps({**res["referral_packet"], "phenopacket": res["phenopacket"]}, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2) if a.json else _fmt(res))
    return 0


if __name__ == "__main__":
    sys.exit(main())
