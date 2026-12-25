"""Command line: fgt triage REPORT.txt [options]"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .extract.llm import LLMClient
from .fetal_intel import FetalIntelEngine
from .fetal_kb import load_fetal_kb
from .kb import build_kb
from .multimodal import MultiModalFetalEngine
from .packet import panel_tsv
from .pipeline import Triage


def _fmt(res: dict) -> str:
    L = []
    L.append(f"FETAL GENETIC TRIAGE  ({res['disclaimer']})")
    ga = res["gestational_age_weeks"]
    L.append(f"Gestational age: {ga if ga is not None else 'not stated'} weeks   Extractor: {res['extractor']}")
    for w in res["warnings"]:
        L.append(f"  warning: {w}")
    pk = res["referral_packet"]
    ph, ey, ps, vp = pk["phenotype"], pk["expected_yield"], pk["phenotype_score"], pk["virtual_panel"]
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
    gr = s.get("gene_rank_reliability") or {}
    if gr:
        L.append(f"\n  Gene ranking reliability: {gr['tier'].upper()} "
                 f"({gr['n_present']} present finding{'s' if gr['n_present'] != 1 else ''})")
        L.append("  " + gr["note"])
    L.append(f"\n3. Virtual gene panel: {vp['n_genes']} genes ({vp['n_tier1']} in tier 1)")
    L.append(f"  {vp['rule']}")
    L.append("  Tier 1: " + ", ".join(g["gene"] for g in vp["genes"] if g["tier"] == 1))
    L.append(f"  Note: {vp['note']}")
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
    t.add_argument("--sources", default="ORPHA,OMIM", help="disease annotation sources, e.g. ORPHA or ORPHA,OMIM")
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
    t.add_argument("--panel", help="write the virtual gene panel (TSV) to this path")
    t.add_argument("--packet", help="write the lab referral packet (JSON, includes the phenopacket) to this path")

    fr = sub.add_parser("fetal-rank", help="Option 1: gestational-age-aware candidate gene/VUS prioritisation")
    fr.add_argument("report", nargs="?", help="text file with fetal imaging report, or - for stdin (omit if using --hpo)")
    fr.add_argument("--hpo", help="comma-separated present HPO IDs (e.g. HP:0001274,HP:0001789)")
    fr.add_argument("--absent-hpo", help="comma-separated explicitly absent HPO IDs")
    fr.add_argument("--genes", help="comma-separated candidate genes from VCF filtering")
    fr.add_argument("--ga", type=float, help="gestational age in weeks")
    fr.add_argument("--sources", default="ORPHA", help="ORPHA (OMIM-free default) or ORPHA,OMIM (platform plug-in)")
    fr.add_argument("--top-k", type=int, default=20)
    fr.add_argument("--no-fetal-prior", action="store_true", help="ablation: disable PanelApp/GenCC/cohort gene prior")
    fr.add_argument("--v2", action="store_true", help="use FetalPP4 v2 multi-modal engine (Descartes + MGI/IMPC + gnomAD)")
    fr.add_argument("--case-id", default="case-1")
    fr.add_argument("--json", action="store_true", help="print full JSON output")
    fr.add_argument("--phenopacket", help="write enriched GA4GH Phenopacket v2 JSON to this path")

    pp = sub.add_parser("pp4", help="ClinGen-guarded quantitative Bayesian prenatal PP4 / ACMG v4 assessment")
    pp.add_argument("--gene", required=True, help="candidate HGNC gene symbol (e.g. FGFR3)")
    pp.add_argument("--hpo", required=True, help="comma-separated present HPO IDs")
    pp.add_argument("--absent-hpo", help="comma-separated explicitly absent HPO IDs")
    pp.add_argument("--ga", type=float, help="gestational age in weeks")
    pp.add_argument("--sources", default="ORPHA", help="ORPHA (OMIM-free default) or ORPHA,OMIM (platform plug-in)")
    pp.add_argument("--non-pp4-points", type=int, help="existing non-PP4 Bayesian ACMG points to preview reclassification")
    pp.add_argument("--json", action="store_true", help="print full JSON output")
    a = ap.parse_args(argv)

    if a.cmd == "pp4":
        kb = build_kb(sources=tuple(a.sources.split(",")))
        fkb = load_fetal_kb()
        mm = MultiModalFetalEngine(kb, fkb)
        p_ids = [kb.ont.resolve(x.strip()) for x in a.hpo.split(",") if x.strip()]
        p_ids = [x for x in p_ids if x]
        a_ids = [kb.ont.resolve(x.strip()) for x in (a.absent_hpo or "").split(",") if x.strip()]
        a_ids = [x for x in a_ids if x]
        res = mm.assess_pp4(p_ids, a.gene, absent=a_ids, ga_weeks=a.ga, existing_non_pp4_points=a.non_pp4_points)
        if a.json:
            print(json.dumps(res, indent=2))
        else:
            p = res["pp4"]
            print(f"FETALPP4 v2 ({res['mode']}): gene={res['gene']} | tier={p['pp4_tier']} (+{p['pp4_points']} pts) "
                  f"| pure_score={res['v2_pure_phenotype_score']:.3f} | ClinGen_valid={res['clingen_pp4_eligible']}")
            if res["acmg_reclassification"]:
                rc = res["acmg_reclassification"]
                print(f"  ACMG points: {rc['non_pp4_points']} ({rc['class_without_pp4']}) -> "
                      f"{rc['total_points_with_pp4']} ({rc['class_with_pp4']})")
        return 0

    if a.cmd == "fetal-rank":
        kb = build_kb(sources=tuple(a.sources.split(",")))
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

    text = sys.stdin.read() if a.report == "-" else Path(a.report).read_text(encoding="utf-8")
    llm = [LLMClient(a.llm_url, m.strip(), api_key_env=a.llm_api_key_env) for m in a.llm_model.split(",")] if a.llm_url else None
    res = Triage(sources=tuple(a.sources.split(",")), llm=llm, mode=a.extractor).run(
        text, a.case_id, a.cma_done, a.genes.split(",") if a.genes else None, a.cfdna_low_risk,
        {"funded_genome": a.funded_genome, "trio_available": not a.singleton, "nt_mm": a.nt_mm,
         "long_bone_centile": a.long_bone_centile, "growth_centile": a.growth_centile,
         "placental_insufficiency": None if a.placental_insufficiency is None else a.placental_insufficiency == "yes",
         "nongenetic_cause": a.nongenetic_cause, "malformation_complex": a.malformation_complex})
    if a.phenopacket:
        Path(a.phenopacket).write_text(json.dumps(res["phenopacket"], indent=2))
    if a.panel:
        Path(a.panel).write_text(panel_tsv(res["referral_packet"]))
    if a.packet:
        Path(a.packet).write_text(json.dumps({**res["referral_packet"], "phenopacket": res["phenopacket"]}, indent=2))
    print(json.dumps(res, indent=2) if a.json else _fmt(res))
    return 0


if __name__ == "__main__":
    sys.exit(main())
