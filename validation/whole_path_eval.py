"""Run the whole path on simulated cases: published fetus + known pathogenic variant + healthy family exome.

No public prenatal exome comes with its scan findings, so each test case is put together from three real parts:
  1. the scan findings and causal gene of a published solved fetus;
  2. a variant (two for recessive disease) that ClinVar lists as pathogenic or likely pathogenic in that gene;
  3. the exome of a healthy child and both parents, into which the variant is placed with a matching genotype.
ClinVar is not used in the analysis, because every added variant is listed there.

What this can show: whether the causal gene survives reading, filtering and inheritance, and where it is ranked
among the real rare variants of a family. What it cannot show: how the tool does on the fetus's own variants,
on copy number changes, on sequencing errors at the causal site, or in fetuses without a diagnosis. Where a paper
does not say how the variant reached the fetus, that is drawn at the rate seen in the fitting studies. The variant
table was counted on the same studies, so part of the gain from it is built into the simulation.

Every figure for a family is worked out with the variant table and the cutoff made from the other families.

    export FGT_GENOME_BUILD=GRCh37 FGT_REFERENCE_FASTA=... FGT_VEP_CACHE=... FGT_VEP_CACHE_VERSION=115 FGT_VEP_COMMAND=...
    python validation/whole_path_eval.py prepare WORK NAME VCF --child S --mother S --father S --sex male   once a family
    python validation/whole_path_eval.py variants WORK CLINVAR.vcf.gz EXTERNAL.csv
    python validation/whole_path_eval.py simulate WORK EXTERNAL.csv --families A B C D
    python validation/whole_path_eval.py choose WORK OUT.json          share of the log ratio to use, holdout studies only
    python validation/whole_path_eval.py test WORK OUT.json            later cohorts, with the share fixed
    python validation/calibrate_variant_evidence.py WORK/A.pkl WORK/B.pkl ...
    python validation/whole_path_eval.py install WORK TEST.json        shortlist cutoffs from all families
    python validation/whole_path_eval.py pp4 WORK OUT.json             PP4 among the genes that carry a candidate, holdout studies only
    python validation/whole_path_eval.py check WORK NAME VCF EXTERNAL.csv --cases 4   real files through run_case

Pickle files hold only data made by this script on the same machine. Do not load one from anywhere else.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import pickle
import random
import re
import statistics
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pysam
from calibrate_shortlist import CASES, MAX_GENES, external_cases, solved_cases
from calibrate_variant_evidence import SHARE, background_patterns, causal_patterns, ratios

from fgt.case.annotate import CLINVAR_STARS, AnnotationResources, Annotator
from fgt.case.candidates import derive_candidates
from fgt.case.manifest import load_manifest
from fgt.case.shortlist import CALIBRATION_FILE, SCHEMA_VERSION, engine_fingerprint
from fgt.case.variant_evidence import load_evidence, model_pattern, table_sha256
from fgt.case.variants import Allele, Call, Reference, SourceRecord, canonical_contig, read_case
from fgt.case.workflow import _gene_names, order_genes, run_case
from fgt.fetal_kb import HOLDOUT_STUDIES
from fgt.kb import DEFAULT_DATA, load_resource
from fgt.multimodal import MultiModalFetalEngine, load_multimodal_engine
from fgt.pp4 import RELATIVE_PP4_LEVELS, assign_pp4_tier, relative_fit

DRAWS = 5           # different variants drawn for each fetus
MIN_STARS = 2
TARGET = 0.95       # causal gene on the shortlist, or case deferred. Was 0.90 until 26 Dec 2026, see docs/MODEL_CARD.md
SHARES = (0, 0.25, 0.5, 0.75, 1)
GROUPS = {"trio": "both_parents", "fetus_only": "not_both_parents"}
AD, AR, XL = "Autosomal dominant", "Autosomal recessive", "X-linked"
FLAGGED = (0.001, 0.005, 0.01)      # share of the wrong genes that a cutoff may flag, in the pp4 step


# ------------------------------------------------------------------ the healthy family
def manifest_for(folder: Path, vcf: Path, samples: dict[str, str], sex: str, members: str, case_id: str,
                 findings: list[dict] | None = None, case_file: Path | None = None):
    who = {r: {"vcf": str(vcf), "sample": s, "affected": False if r != "fetus" else None}
           for r, s in samples.items() if members == "trio" or r == "fetus"}
    body = {"schema_version": "fetal_case_manifest_v1", "case_id": case_id, "purpose": "review",
            "genome_build": AnnotationResources.from_env().genome_build,
            "same_fetus": {"verified": True, "basis": "simulated case"},
            "relationships": {"verified": members == "trio", "basis": "family published by the Genome in a Bottle Consortium"},
            "fetal_sex": sex, "fetal_sex_basis": "published sample description", "members": who}
    if case_file:
        body["case_file"] = str(case_file)
    else:
        body["examinations"] = [{"id": "scan-1", "type": "ultrasound", "source": "simulated", "before_molecular_result": True,
                                 "findings": findings or [{"hpo_id": "HP:0001197", "status": "uncertain"}]}]
    path = folder / f"{case_id}.manifest.json"
    path.write_text(json.dumps(body), encoding="utf-8")
    return load_manifest(path), path


def modes_of(engine: MultiModalFetalEngine):
    return lambda gene: engine.fkb.validity[gene].established_mois if gene in engine.fkb.validity else []


def prepare(a) -> None:
    """Read and annotate one family once. Every simulated case in this family reuses it."""
    engine = load_multimodal_engine()
    resources = AnnotationResources.from_env()
    reference = Reference(resources.fasta, resources.genome_build)
    annotator = Annotator(resources, reference)
    config = load_resource("case_filter.json")
    samples = {"fetus": a.child, "mother": a.mother, "father": a.father}
    family = {"name": a.name, "sex": a.sex, "samples": samples, "candidates": {}, "stages": {}, "alleles": {}, "annotations": {}}
    known: dict = {}

    def annotate(keys):
        todo = [k for k in keys if k not in known]
        if todo:
            found = annotator.annotate(todo, False)
            known.update({k: found.get(k) for k in todo})
        return {k: known[k] for k in keys if known.get(k) is not None}

    for members in GROUPS:
        with tempfile.TemporaryDirectory() as tmp:
            manifest, _ = manifest_for(Path(tmp), a.vcf.resolve(), samples, a.sex, members, "family")
        calls = read_case(manifest, reference)
        genes, audits, stages = derive_candidates(manifest, calls.alleles, config, annotate, _gene_names(engine), modes_of(engine))
        family["candidates"][members] = (genes, audits)
        family["stages"][members] = stages
        # Alleles that failed on quality, frequency or impact fail in every case, so they are not carried along.
        family["alleles"][members] = [x.allele for x in audits if x.stage in ("retained", "inheritance_excluded")]
        print(members, calls.counts, stages, "candidate genes:", len(genes), flush=True)
    keep = {x.key for alleles in family["alleles"].values() for x in alleles}
    family["annotations"] = {k: v for k, v in known.items() if k in keep}
    a.work.mkdir(parents=True, exist_ok=True)
    (a.work / f"{a.name}.pkl").write_bytes(pickle.dumps(family))


# ------------------------------------------------------------------ known pathogenic variants
def variants(a) -> None:
    """ClinVar variants for every causal gene, normalised and annotated."""
    engine = load_multimodal_engine()
    resources = AnnotationResources.from_env()
    reference = Reference(resources.fasta, resources.genome_build)
    wanted = {g.upper() for c in [*solved_cases(HOLDOUT_STUDIES), *external_cases(a.external, engine)] for g in c["genes"]}
    by_gene: dict[str, list[str]] = defaultdict(list)
    with pysam.VariantFile(str(a.clinvar)) as vf:
        released = next(r.value for r in vf.header.records if r.key == "fileDate")
        for rec in vf:
            chrom = canonical_contig(rec.chrom)
            if len(rec.alts or ()) != 1 or chrom not in reference.lengths:
                continue
            ref, alt = rec.ref, rec.alts[0]
            if max(len(ref), len(alt)) > 50 or not set(ref + alt) <= set("ACGT") or ref == alt:
                continue
            significance = ",".join(rec.info.get("CLNSIG") or ()).split("|")[0]
            status = ",".join(rec.info.get("CLNREVSTAT") or ())
            if significance not in ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"):
                continue
            if CLINVAR_STARS.get(status, 0) < MIN_STARS:
                continue
            genes = {x.split(":")[0].upper() for x in str(rec.info.get("GENEINFO") or "").split("|")} & wanted
            if len(genes) != 1:
                continue
            pos, nref, nalt = reference.normalise(chrom, rec.pos, ref, alt)
            by_gene[genes.pop()].append(f"{chrom}-{pos}-{nref}-{nalt}")
    rng = random.Random(20261226)
    chosen = {g: rng.sample(sorted(set(v)), min(40, len(set(v)))) for g, v in sorted(by_gene.items())}
    keys = sorted({k for v in chosen.values() for k in v})
    notes = Annotator(resources, reference).annotate(keys, False)
    (a.work / "clinvar.pkl").write_bytes(pickle.dumps({"release": released, "genes": chosen, "annotations": notes}))
    print(f"ClinVar {released}: {len(chosen)} of {len(wanted)} causal genes have a usable variant, {len(keys)} variants")


# ------------------------------------------------------------------ one simulated case
def published_rates() -> dict[str, float]:
    """Share of single-allele causal variants that were new in the fetus, from the fitting studies."""
    counts, _ = causal_patterns()
    n = Counter()
    for (origin, _), k in counts.items():
        n[origin] += k
    return {"new": n["new"] / (n["new"] + n["one_inherited"])}


def pattern_for(case: dict, gene: str, engine, rates: dict, rng: random.Random) -> str:
    """How the causal variant reaches the fetus: as published where stated, otherwise as the gene usually acts."""
    told = case.get("inheritance") or ""
    told = " ".join(told) if isinstance(told, list) else told
    low = told.lower()
    modes = modes_of(engine)(gene)
    if AR.lower() in low or re.search(r"\bar\b", low):
        return "two"
    linked = "x-linked" in low or re.search(r"\bxl", low) or (not told and set(modes) == {XL})
    if "de novo" in low:
        return "new"
    if re.search(r"maternal|paternal|inherited", low):
        return "mother" if linked or "maternal" in low else "father"
    if not told and AR in modes and AD not in modes and XL not in modes:
        return "two"
    if linked:
        return rng.choice(("new", "mother"))
    return "new" if rng.random() < rates["new"] else rng.choice(("mother", "father"))


def _call(copies: int, ploidy: int = 2) -> Call:
    state = "carrier" if copies else "reference"
    text = {0: "0/0", 1: "0/1", 2: "1/1"}[copies]
    return Call(state, text, copies, ploidy, gq=99.0, dp=60, alt_reads=30 * copies, total_reads=60)


def place(keys: list[str], how: str, sex: str, members: str) -> list[Allele]:
    out = []
    for i, key in enumerate(keys):
        chrom, pos, ref, alt = key.split("-")
        male_x = chrom == "X" and sex == "male"
        source = SourceRecord(0, "simulated", chrom, int(pos), ref, alt, ["PASS"])
        if how == "two":
            fetus = _call(2 if len(keys) == 1 or male_x else 1)
            carriers = {"mother", "father"} if len(keys) == 1 else {("mother", "father")[i]}
        else:
            fetus = _call(2 if male_x else 1)
            carriers = set() if how == "new" else {how}
        parents = {r: _call(1 if r in carriers else 0) for r in ("mother", "father")} if members == "trio" else {}
        out.append(Allele(chrom, int(pos), ref, alt, [source], fetus, parents))
    return out


def simulate(case: dict, draw: int, engine, known: dict, rates: dict) -> tuple[str, list[str], str] | None:
    """Causal gene, variant keys and origin for one draw, or None when ClinVar has no usable variant."""
    seed = hashlib.sha256(f"{case['study']}|{case.get('case_id') or ''}|{sorted(case['genes'])}|{case['present']}|{draw}".encode()).digest()
    rng = random.Random(seed)
    genes = [g.upper() for g in case["genes"] if known["genes"].get(g.upper())]
    if not genes:
        return None
    gene = genes[0]
    how = pattern_for(case, gene, engine, rates, rng)
    options = known["genes"][gene]
    keys = rng.sample(options, 2) if how == "two" and len(options) > 1 else [rng.choice(options)]
    return gene, keys, how


def run_one(sim: tuple, family: dict, members: str, manifest, engine, notes: dict) -> tuple[list, dict]:
    """Candidate genes of one simulated case, through the workflow's own filters."""
    _, keys, how = sim
    alleles = [x for x in family["alleles"][members] if x.key not in keys] + place(keys, how, family["sex"], members)
    genes, audits, _ = derive_candidates(manifest, alleles, load_resource("case_filter.json"),
                                         lambda ks: {k: notes[k] for k in ks if notes.get(k) is not None},
                                         _gene_names(engine), modes_of(engine))
    return genes, {x.allele.key: x for x in audits}


def simulate_all(a) -> None:
    """Every fetus in every family. Keeps the findings score and the variant patterns, so any table can be applied later."""
    engine = load_multimodal_engine()
    known = pickle.loads((a.work / "clinvar.pkl").read_bytes())
    rates = published_rates()
    sets = {"holdout": solved_cases(HOLDOUT_STUDIES), "later": external_cases(a.external, engine)}
    families = {n: pickle.loads((a.work / f"{n}.pkl").read_bytes()) for n in a.families}
    name_of = _gene_names(engine)
    background = {g.gene for f in families.values() for m in GROUPS for g in f["candidates"][m][0]}
    background |= {x for note in known["annotations"].values() if note for t in note.transcripts if (x := name_of(t.hgnc_id, t.symbol))}
    order: dict[tuple[str, int], dict[str, tuple[int, float]]] = {}
    out: dict = {"families": a.families, "clinvar_release": known["release"], "runs": {}, "skipped": {},
                 "fetuses": {n: dict(Counter(c["study"] for c in cases)) for n, cases in sets.items()},
                 "engine": engine_fingerprint(engine)}
    for name, family in families.items():
        notes = {**family["annotations"], **known["annotations"]}
        for members in GROUPS:
            with tempfile.TemporaryDirectory() as tmp:
                manifest, _ = manifest_for(Path(tmp), Path(__file__), family["samples"], family["sex"], members, "simulated")
            for which, cases in sets.items():
                fetuses, skipped = [], 0
                for i, case in enumerate(cases):
                    rows = []
                    for sim in (simulate(case, d, engine, known, rates) for d in range(DRAWS)):
                        # A son has the mother's X-linked disease; a daughter usually does not.
                        if sim is None or (sim[1][0].startswith("X-") and sim[2] in ("mother", "father") and family["sex"] == "female"):
                            continue
                        gene, keys, how = sim
                        if (which, i) not in order:
                            pool = sorted(background | {gene})
                            ranked = engine.rank_candidates(case["present"], case["absent"], case["uncertain"], candidate_genes=pool,
                                                            ga_weeks=case["ga_weeks"], top_k=None, include_details=False)["candidates"]
                            order[(which, i)] = {c["gene"]: (c["rank"], c["v2_ranking_score"]) for c in ranked}
                        place_of = order[(which, i)]
                        genes, by_key = run_one(sim, family, members, manifest, engine, notes)
                        found = sorted(((*place_of[g.gene], g.gene, sorted({"/".join(p) for m in g.models if (p := model_pattern(m, by_key, g.gene))}))
                                        for g in genes))
                        lost = [by_key[k].stage for k in keys if by_key[k].stage != "retained"]
                        rows.append({"study": case["study"], "gene": gene, "origin": how, "genes": [x[1:] for x in found],
                                     "lost_at": lost[0] if gene not in {g.gene for g in genes} and lost else None})
                    skipped += not rows
                    if rows:
                        fetuses.append({"case": i, "rows": rows})
                out["runs"][(name, members, which)], out["skipped"][(name, members, which)] = fetuses, skipped
                print(name, members, which, len(fetuses), "fetuses,", skipped, "left out", flush=True)
    (a.work / "runs.pkl").write_bytes(pickle.dumps(out))


def ranked_with(row: dict, weights: dict | None) -> list[dict]:
    """Final order of one simulated case, by the same sum as workflow.order_genes."""
    cards = []
    for i, (score, gene, patterns) in enumerate(row["genes"]):
        moves = [weights[o][e] for o, e in (p.split("/") for p in patterns)] if weights else []
        cards.append({"gene": gene, "phenotype_rank": i + 1, "final_score": round(score + (max(moves) if moves else 0.0), 4)})
    return sorted(cards, key=lambda c: (-c["final_score"], c["phenotype_rank"]))


def weights_from(table: dict, share: float) -> dict:
    """What each pattern adds to the score, as in variant_evidence.gene_evidence."""
    return {o: {e: round(share * math.log(r), 4) for e, r in v.items()} for o, v in table.items()}


def cutoff_over_draws(fetuses: list[list[dict]], coverage: float) -> tuple[float, int]:
    """Split conformal cutoff where all runs of a fetus share its weight. Fetuses, not runs, set the correction."""
    n = len(fetuses)
    points = sorted((margin, 1 / len(rows)) for rows in fetuses for margin in rows)
    need, seen = math.ceil((n + 1) * coverage), 0.0
    for margin, weight in points:
        seen += weight
        if seen >= need - 1e-9:
            return margin, n
    raise SystemExit("Too few fetuses for the coverage target")


def margins(runs: dict, families: list[str], members: str, which: str, weights: dict) -> list[list[float]]:
    """For each fetus, how far its causal gene is behind the leader in each run of the given families."""
    out: dict[int, list[float]] = defaultdict(list)
    for name in families:
        for f in runs[(name, members, which)]:
            for row in f["rows"]:
                ranked = ranked_with(row, weights)
                mine = next((c for c in ranked if c["gene"] == row["gene"]), None)
                if mine:
                    out[f["case"]].append(round(ranked[0]["final_score"] - mine["final_score"], 4))
    return list(out.values())


def report(fetuses: list[dict], weights: dict | None, cutoff: float | None = None) -> dict:
    """Every figure is a mean over fetuses; the runs of a fetus are averaged first."""
    seen: dict[str, list[float]] = defaultdict(list)
    sizes: list[int] = []
    for f in fetuses:
        rows: dict[str, list[float]] = defaultdict(list)
        for row in f["rows"]:
            ranked = ranked_with(row, weights)
            place = next((i for i, c in enumerate(ranked, 1) if c["gene"] == row["gene"]), None)
            rows["kept_by_filters"].append(place is not None)
            for k in (1, 3, 5, 10):
                rows[f"top{k}"].append(place is not None and place <= k)
            if cutoff is not None:
                chosen = [c["gene"] for c in ranked if round(ranked[0]["final_score"] - c["final_score"], 4) <= cutoff]
                given = len(chosen) <= MAX_GENES
                rows["shortlist_given"].append(given)
                rows["listed_or_deferred"].append(not given or row["gene"] in chosen)
                if given:
                    rows["causal_gene_on_shortlist"].append(row["gene"] in chosen)
                    sizes.append(len(chosen))
        for k, v in rows.items():
            seen[k].append(statistics.mean(v))
    out = {k: round(statistics.mean(v), 4) for k, v in seen.items()}
    return {"fetuses": len(fetuses), **out, **({"median_shortlist_size": statistics.median(sizes)} if sizes else {})}


def average(reports: list[dict]) -> dict:
    return {k: round(statistics.mean(r[k] for r in reports if k in r), 4) for k in reports[0] if k != "fetuses"}


def load_runs(work: Path) -> tuple[dict, Counter, dict]:
    saved = pickle.loads((work / "runs.pkl").read_bytes())
    patterns = {n: {m: background_patterns(work / f"{n}.pkl", m) for m in GROUPS} for n in saved["families"]}
    return saved, causal_patterns()[0], patterns


def choose(a) -> None:
    """How much of the log ratio to use. Holdout studies only; the later cohorts are not looked at."""
    saved, causal, patterns = load_runs(a.work)
    out: dict = {"families": saved["families"], "fetuses": saved["fetuses"]["holdout"], "shares": {}}
    for share in SHARES:
        out["shares"][str(share)] = {group: average([
            report(saved["runs"][(name, members, "holdout")],
                   weights_from(ratios(causal, [p for n, p in patterns.items() if n != name]), share))
            for name in saved["families"]]) for members, group in GROUPS.items()}
    # The choice: best mean of top 1, 3, 5 and 10 over cases with and without parents.
    out["mean_of_top1_3_5_10"] = {s: round(statistics.mean(g[k] for g in v.values() for k in ("top1", "top3", "top5", "top10")), 4)
                                  for s, v in out["shares"].items()}
    out["best"] = float(max(out["mean_of_top1_3_5_10"], key=out["mean_of_top1_3_5_10"].get))
    a.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


def test(a) -> None:
    """Later cohorts. For each family the table and the cutoffs come from the other families and the holdout studies."""
    saved, causal, patterns = load_runs(a.work)
    runs, names = saved["runs"], saved["families"]
    out: dict = {"generated_date": dt.date.today().isoformat(), "families": names, "draws_per_fetus": DRAWS,
                 "clinvar_release": saved["clinvar_release"], "later_cohorts": saved["fetuses"]["later"],
                 "cutoffs_from": saved["fetuses"]["holdout"], "share_of_log_ratio": SHARE, "target_coverage": TARGET}
    for members, group in GROUPS.items():
        each: dict = {}
        for name in names:
            others = [n for n in names if n != name]
            weights = weights_from(ratios(causal, [patterns[n] for n in others]), SHARE)
            cutoff, _ = cutoff_over_draws(margins(runs, others, members, "holdout", weights), TARGET)
            mine = runs[(name, members, "later")]
            each[name] = {"left_out_no_usable_variant_or_sex": saved["skipped"][(name, members, "later")], "cutoff": cutoff,
                          "median_candidate_genes": statistics.median(len(r["genes"]) for f in mine for r in f["rows"]),
                          "scan_findings_only": report(mine, None), "with_variant_pattern": report(mine, weights, cutoff)}
        out[group] = {"mean_over_families": {k: average([v[k] for v in each.values()]) for k in ("scan_findings_only", "with_variant_pattern")},
                      "by_family": each}
        rows = [r for n in names for f in runs[(n, members, "later")] for r in f["rows"]]
        out[group]["lost_at"] = dict(Counter(r["lost_at"] for r in rows if r["lost_at"]))
    a.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


def install(a) -> None:
    """Cutoffs for use, from the holdout fetuses in all families with the installed variant table."""
    saved, _, _ = load_runs(a.work)
    tested = json.loads(a.tested.read_text(encoding="utf-8"))
    if tested["families"] != saved["families"] or tested["target_coverage"] != TARGET or tested["share_of_log_ratio"] != SHARE:
        raise SystemExit("The test file was made with other settings")
    measured = {g: tested[g]["mean_over_families"]["with_variant_pattern"]["listed_or_deferred"] for g in GROUPS.values()}
    evidence, problem = load_evidence(DEFAULT_DATA)
    if evidence is None:
        raise SystemExit(problem)
    if sorted(evidence["other_candidates"]) != sorted(saved["families"]):
        raise SystemExit("The variant table was not made from the same families")
    cutoffs, sizes = {}, {}
    weights = weights_from(evidence["ratios"], evidence["share_of_log_ratio"])
    for members, group in GROUPS.items():
        cutoffs[group], sizes[group] = cutoff_over_draws(margins(saved["runs"], saved["families"], members, "holdout", weights), TARGET)
    result = {
        "schema_version": SCHEMA_VERSION, "generated_date": dt.date.today().isoformat(),
        "method": "split conformal, margin of the final score between the leading gene and the causal gene, simulated cases",
        "unit": f"one solved fetus; its {DRAWS} variant draws in {len(saved['families'])} families share its weight",
        "target_coverage": TARGET, "max_genes": MAX_GENES, "margin_cutoff": cutoffs, "n_fetuses": sizes,
        "studies": list(HOLDOUT_STUDIES), "families": saved["families"], "clinvar_release": saved["clinvar_release"],
        "engine": saved["engine"], "variant_evidence_sha256": table_sha256(DEFAULT_DATA), "measured_on_later_cohorts": measured,
        "limitations": [
            f"Calibrated on simulated cases: published solved fetuses, ClinVar variants in the same gene, {len(saved['families'])} healthy family exomes.",
            "Fetuses that differ from them, including unsolved and novel-gene cases, are not covered by the stated average.",
            "Coverage is an average over fetuses and families, not a probability for one fetus.",
            f"On later published fetuses, with each family tested on settings from the others, it was {measured['both_parents']:.0%} "
            f"with both parents and {measured['not_both_parents']:.0%} without.",
        ],
    }
    (DEFAULT_DATA / CALIBRATION_FILE).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


# ------------------------------------------------------------------ PP4 among the genes that carry a candidate
def scored_run(z: dict[str, float], panel: set[str], genes: list[str], causal: str | None, also_causal: set[str],
               can_get_pp4) -> dict:
    """PP4 scores of one case, worked out two ways, as (whole_panel, among_candidates).

    whole_panel       the gene's share of the fit across the whole fetal panel: the score the tool uses now
    among_candidates  its share across the fetal panel genes that carry a candidate variant in this fetus
    `causal` is None for a fetus without a diagnosis, and its score is None when the filters lost the causal gene.
    """
    whole = {g: z[g] for g in panel}
    carried = {g: z[g] for g in genes if g in panel}

    def both(gene: str) -> tuple[float, float]:
        return relative_fit(z[gene], whole, gene), relative_fit(z[gene], carried, gene)

    return {"causal": both(causal) if causal in genes else None,
            "wrong": [both(g) for g in genes if g != causal and g not in also_causal and can_get_pp4(g)]}


def found_when_flagged(causal: list[tuple[float, float]], wrong: list[tuple[float, float]], share: float) -> float:
    """Weighted share of the causal genes at or above the lowest cutoff that flags at most this share of the wrong genes.

    The same figure as causal_found in calibrate_pp4_relative.py, with a weight for each (score, weight) item,
    because the runs of one fetus share its weight. A causal gene lost by the filters has score -inf and is never found.
    """
    if not causal or not wrong:
        return 0.0
    p, pw = (np.array(x, dtype=float) for x in zip(*causal, strict=True))
    n, nw = (np.array(x, dtype=float) for x in zip(*wrong, strict=True))
    order = np.argsort(n)
    n, from_here_up = n[order], np.cumsum(nw[order][::-1])[::-1]
    allowed = share * nw.sum() + 1e-12
    for t in np.unique(np.concatenate([p, n])):
        if not np.isfinite(t):
            continue
        i = int(np.searchsorted(n, t, side="left"))
        if (from_here_up[i] if i < len(n) else 0.0) <= allowed:
            return float(pw[p >= t].sum() / pw.sum())
    return 0.0


def pp4_figures(solved: list[dict], unsolved: list[dict], cal: dict) -> dict:
    """Figures for one family. A run is {"weight", "causal", "wrong"} from scored_run; the runs of a fetus share its weight."""
    def level(score: float) -> str:
        return assign_pp4_tier(score, cal)["pp4_tier"]

    def share(part: float, whole: float) -> float:
        return round(part / whole, 4) if whole else 0.0

    weight = sum(r["weight"] for r in solved)
    now: dict = {}
    for name in (x["level"] for x in RELATIVE_PP4_LEVELS):
        in_solved = [(r["weight"], sum(level(w) == name for w, _ in r["wrong"]), len(r["wrong"])) for r in solved]
        in_unsolved = [(sum(level(w) == name for w, _ in r["wrong"]), len(r["wrong"])) for r in unsolved]
        now[name] = {
            "causal_gene": share(sum(r["weight"] for r in solved if r["causal"] and level(r["causal"][0]) == name), weight),
            "wrong_genes_in_solved_fetuses": share(sum(w * k for w, k, _ in in_solved), sum(w * n for w, _, n in in_solved)),
            "wrong_genes_in_unsolved_fetuses": share(sum(k for k, _ in in_unsolved), sum(n for _, n in in_unsolved)),
            "unsolved_fetuses_with_such_a_gene": share(sum(k > 0 for k, _ in in_unsolved), len(unsolved)),
        }
    found: dict = {}
    for i, score in enumerate(("whole_panel", "among_candidates")):
        causal = [(r["causal"][i] if r["causal"] else -math.inf, r["weight"]) for r in solved]
        sets = {"wrong_genes_in_solved_fetuses": [(pair[i], r["weight"]) for r in solved for pair in r["wrong"]],
                "wrong_genes_in_unsolved_fetuses": [(pair[i], r["weight"]) for r in unsolved for pair in r["wrong"]]}
        for which, wrong in sets.items():
            for flagged in FLAGGED:
                found.setdefault(which, {}).setdefault(str(flagged), {})[score] = round(found_when_flagged(causal, wrong, flagged), 4)
    return {"pp4_now_at_its_cutoffs": now, "causal_genes_found_when_this_share_of_wrong_genes_is_flagged": found}


def mean_over(reports: list[dict]) -> dict:
    """Mean over families of every figure, key by key."""
    return {k: mean_over([r[k] for r in reports]) if isinstance(v, dict) else round(statistics.mean(r[k] for r in reports), 4)
            for k, v in reports[0].items()}


def pp4_among_candidates(a) -> None:
    """The PP4 score used now beside the same score worked out among the genes that carry a candidate variant.

    Holdout studies only. The later cohorts are not looked at, so they stay unseen for whichever rule is chosen.
    A fetus without a diagnosis is given the healthy family's own candidate genes: nothing is added to the exome.
    No cutoff is set here and nothing is installed.
    """
    engine = load_multimodal_engine()
    cal = engine.pp4_calibrations.get(engine.default_pp4_feature_scope)
    if cal is None:
        raise SystemExit("No PP4 calibration is installed")
    saved = pickle.loads((a.work / "runs.pkl").read_bytes())
    names = saved["families"]
    own = {n: {m: [g.gene for g in found[0]] for m, found in pickle.loads((a.work / f"{n}.pkl").read_bytes())["candidates"].items()}
           for n in names}
    panel = set(engine.fkb.panel_green_genes)
    eligible: dict[str, bool] = {}

    def can_get_pp4(gene: str) -> bool:
        if gene not in eligible:
            eligible[gene] = engine.is_established_gene(gene)[0]
        return eligible[gene]

    runs = {(n, m): saved["runs"][(n, m, "holdout")] for n in names for m in GROUPS}
    seen = {g for fetuses in runs.values() for f in fetuses for r in f["rows"] for _, g, _ in r["genes"]}
    seen |= {g for n in names for m in GROUPS for g in own[n][m]}
    pool = sorted(panel | {g for g in seen if can_get_pp4(g)})

    def scores(case: dict) -> dict[str, float] | None:
        """Findings score of every gene in the pool, or None where the tool gives PP4 to no gene."""
        if engine.check_pp4_safety_cautions(case["present"])[0]:
            return None
        feats, _ = engine._feature_bundle(case["present"], case["absent"], case["uncertain"], pool, case["ga_weeks"], None)
        return {g: sum(w * feats[k].get(g, 0.0) for k, w in cal["weights"].items()) for g in pool}

    cases = solved_cases(HOLDOUT_STUDIES)
    everything = json.loads(CASES.read_text(encoding="utf-8"))["cases"]
    negative = [c for c in everything if c["study"] in HOLDOUT_STUDIES and c["category"] == "Negative" and c["present"]]
    z_solved = {i: scores(cases[i]) for i in sorted({f["case"] for fetuses in runs.values() for f in fetuses})}
    z_unsolved = [z for c in negative if (z := scores(c)) is not None]
    out: dict = {
        "generated_date": dt.date.today().isoformat(), "families": names, "draws_per_fetus": DRAWS,
        "studies": saved["fetuses"]["holdout"], "pp4_calibration": cal["method"], "pp4_weights": cal["weights"],
        "engine_same_as_in_simulate": engine_fingerprint(engine) == saved["engine"],
        "scores": {"whole_panel": "the gene's share of the fit across the whole fetal panel, the PP4 score used now",
                   "among_candidates": "its share across the fetal panel genes that carry a candidate variant in the same fetus"},
        "wrong_genes": "every other candidate gene of the same fetus that the tool could give PP4 to",
        "unsolved_fetuses": {"used": len(z_unsolved), "no_pp4_for_any_gene": len(negative) - len(z_unsolved),
                             "exome": "the healthy family's own candidate genes, nothing added"},
        "limitations": [
            "Simulated cases: published findings, a ClinVar variant in the causal gene, and one of a few healthy family exomes.",
            "The same few families give the wrong genes of every fetus, so the figures of a family are not independent.",
            "No interval is given. The holdout studies also set the shortlist cutoffs.",
            "The tool also checks the inheritance of a candidate before it gives PP4; here only the gene is checked.",
            "The tool works out PP4 for the shortlist and the 20 top-ranked genes; here every candidate gene is scored.",
        ],
    }
    for members, group in GROUPS.items():
        each: dict = {}
        for name in names:
            solved, not_assessed = [], 0
            for f in runs[(name, members)]:
                z, case = z_solved[f["case"]], cases[f["case"]]
                rows = [r for r in f["rows"] if z is not None and can_get_pp4(r["gene"])]
                not_assessed += not rows
                also = {g.upper() for g in case["genes"]}
                solved += [{"weight": 1 / len(rows), **scored_run(z, panel, [g for _, g, _ in r["genes"]], r["gene"], also, can_get_pp4)}
                           for r in rows]
            unsolved = [{"weight": 1.0, **scored_run(z, panel, own[name][members], None, set(), can_get_pp4)} for z in z_unsolved]
            mine = own[name][members]
            each[name] = {
                "candidate_genes_of_the_family": {"all": len(mine), "on_fetal_panel": sum(g in panel for g in mine),
                                                  "can_get_pp4": sum(can_get_pp4(g) for g in mine)},
                "solved_fetuses": round(sum(r["weight"] for r in solved)), "solved_fetuses_not_assessed": not_assessed,
                "left_out_no_usable_variant_or_sex": saved["skipped"][(name, members, "holdout")],
                **pp4_figures(solved, unsolved, cal)}
        keys = ("candidate_genes_of_the_family", "pp4_now_at_its_cutoffs", "causal_genes_found_when_this_share_of_wrong_genes_is_flagged")
        out[group] = {"mean_over_families": mean_over([{k: v[k] for k in keys} for v in each.values()]), "by_family": each}
    a.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


def check(a) -> None:
    """Write real VCF files for a few cases, run them through run_case, and compare with the fast route."""
    from fgt.case.casefile import make_case_file
    from fgt.pipeline import Triage

    engine = load_multimodal_engine()
    evidence, problem = load_evidence(engine.data_dir)
    if evidence is None:
        raise SystemExit(problem)
    family = pickle.loads((a.work / f"{a.name}.pkl").read_bytes())
    known = pickle.loads((a.work / "clinvar.pkl").read_bytes())
    triage = Triage()
    triage.engine = engine
    done = 0
    for case in external_cases(a.external, engine):
        sim = simulate(case, 0, engine, known, published_rates())
        if sim is None:
            continue
        gene, keys, how = sim
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            case_id = f"sim-{done + 1}"
            findings = [{"hpo_id": h, "label": engine.kb.ont.label(h), "status": "present", "evidence": "", "source": "clinician"}
                        for h in case["present"]]
            terms = triage.run_terms(case["present"])
            made = make_case_file({"case_id": case_id, "gestational_age_weeks": None, "extractor": "coded", "findings": findings,
                                   "knowledge_base": engine.kb.meta, **terms}, confirmed_by="simulation", no_result_known=True)
            (folder / "case.json").write_text(json.dumps(made), encoding="utf-8")
            merged = folder / "case.vcf"
            write_case(a.vcf, merged, place(keys, how, family["sex"], "trio"), family["samples"])
            manifest, path = manifest_for(folder, merged, family["samples"], family["sex"], "trio", case_id, case_file=folder / "case.json")
            result, _ = run_case(path, engine)
            genes, by_key = run_one(sim, family, "trio", manifest, engine, {**family["annotations"], **known["annotations"]})
            phenotype = {"present": case["present"], "absent": [], "uncertain": [], "ga_weeks": None}
            fast = order_genes(engine, genes, by_key, phenotype, evidence, details=False)
        a_list = [(g["gene"], g["ranking_score"]) for g in result["ranked_genes"]]
        b_list = [(c["gene"], c["final_score"]) for c in fast]
        row = next((g for g in result["ranked_genes"] if g["gene"] == gene), None)
        print(json.dumps({"case": case_id, "gene": gene, "origin": how, "same_as_fast_route": a_list == b_list,
                          "decision": result["outcome"]["decision"], "shortlist": result["outcome"]["genes"],
                          "advice": made["test_plan"]["answer"], "rank": row and row["rank"],
                          "before_testing": row and row["before_testing"]["text"], "variant": row and row["variant_evidence"]["text"],
                          "pp4": row and row["pp4"] and row["pp4"]["text"]}), flush=True)
        if a_list != b_list:
            raise SystemExit("The two routes disagree")
        done += 1
        if done == a.cases:
            return


def write_case(source: Path, target: Path, added: list[Allele], samples: dict[str, str]) -> None:
    """Copy a family VCF and insert the simulated records in position order."""
    with open(source, encoding="utf-8") as fh, open(target, "w", encoding="utf-8") as out:
        todo: list[Allele] = []
        for line in fh:
            if line.startswith("#"):
                out.write(line)
                if line.startswith("#CHROM"):
                    columns = line.rstrip("\n").split("\t")
                    todo = list(added)
                continue
            chrom, pos = line.split("\t", 2)[:2]
            for x in [x for x in todo if x.chrom == chrom and x.pos <= int(pos)]:
                out.write(_record(x, columns, samples))
                todo.remove(x)
            out.write(line)
        for x in todo:
            out.write(_record(x, columns, samples))


def _record(x: Allele, columns: list[str], samples: dict[str, str]) -> str:
    role = {s: r for r, s in samples.items()}
    cells = []
    for name in columns[9:]:
        call = x.fetus if role.get(name) == "fetus" else x.parents[role[name]]
        cells.append(f"{call.genotype}:{call.total_reads - call.alt_reads},{call.alt_reads}:{call.dp}:{int(call.gq)}")
    return "\t".join([x.chrom, str(x.pos), "simulated", x.ref, x.alt, ".", "PASS", ".", "GT:AD:DP:GQ", *cells]) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("work", type=Path)
    p.add_argument("name")
    p.add_argument("vcf", type=Path)
    for who in ("child", "mother", "father"):
        p.add_argument(f"--{who}", required=True)
    p.add_argument("--sex", choices=("male", "female"), required=True)
    p.set_defaults(run=prepare)
    v = sub.add_parser("variants")
    v.add_argument("work", type=Path)
    v.add_argument("clinvar", type=Path)
    v.add_argument("external", type=Path)
    v.set_defaults(run=variants)
    r = sub.add_parser("simulate")
    r.add_argument("work", type=Path)
    r.add_argument("external", type=Path)
    r.add_argument("--families", nargs="+", required=True)
    r.set_defaults(run=simulate_all)
    for name, run in (("choose", choose), ("test", test), ("install", install), ("pp4", pp4_among_candidates)):
        q = sub.add_parser(name)
        q.add_argument("work", type=Path)
        q.add_argument("tested" if name == "install" else "out", type=Path)
        q.set_defaults(run=run)
    c = sub.add_parser("check")
    c.add_argument("work", type=Path)
    c.add_argument("name")
    c.add_argument("vcf", type=Path)
    c.add_argument("external", type=Path)
    c.add_argument("--cases", type=int, default=4)
    c.set_defaults(run=check)
    a = ap.parse_args()
    a.run(a)


if __name__ == "__main__":
    main()
