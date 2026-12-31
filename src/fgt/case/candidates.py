"""Filter annotated alleles, assess inheritance and derive candidate genes.

Every supported fetal allele ends in exactly one stage with a written reason. Inheritance statements
are limited to what the parental genotypes and read phase support, and no statement here is a
variant classification.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable
from dataclasses import dataclass, field
from itertools import combinations
from typing import Any

from .annotate import Annotation, Transcript
from .manifest import CaseManifest
from .variants import Allele, Call, in_pseudoautosomal

STAGES = ("quality_excluded", "annotation_unavailable", "frequency_excluded", "impact_excluded",
          "inheritance_excluded", "retained")
AR = "Autosomal recessive"

GeneNames = Callable[[str | None, str | None], str | None]
GeneModes = Callable[[str], list[str]]


@dataclass
class AlleleAudit:
    allele: Allele
    annotation: Annotation | None = None
    stage: str = ""
    reasons: list[str] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)
    frequency: float | None = None
    clinvar_review: bool = False
    effects: dict[str, Transcript] = field(default_factory=dict)

    def end(self, stage: str, reason: str) -> None:
        self.stage = stage
        self.reasons.append(reason)

    def to_dict(self) -> dict:
        a = self.allele
        return {
            "allele": a.key, "stage": self.stage, "reasons": self.reasons, "flags": self.flags,
            "source_records": [s.to_dict() for s in a.sources],
            "fetus": a.fetus.to_dict(), "parents": {r: c.to_dict() for r, c in a.parents.items()},
            "filter_frequency": self.frequency,
            "frequencies": self.annotation.frequencies if self.annotation else {},
            "most_severe_consequence": self.annotation.most_severe if self.annotation else None,
            "effects": {g: t.to_dict() for g, t in self.effects.items()},
            "clinvar": self.annotation.clinvar.to_dict() if self.annotation and self.annotation.clinvar else None,
        }


@dataclass
class CandidateGene:
    gene: str
    models: list[dict]
    alleles: list[str]
    established_modes: list[str]

    @property
    def inheritance_support(self) -> str:
        return "supported" if any(m["support"] == "supported" for m in self.models) else "uncertain"


def _quality(audit: AlleleAudit, cfg: dict[str, Any], sex_chromosome_single_copy: bool) -> None:
    allele, q = audit.allele, cfg["quality"]
    filters = [s.filters for s in allele.sources]
    if not any(not f or set(f) <= set(q["accepted_filters"]) for f in filters):
        audit.end("quality_excluded", "FILTER: " + ";".join(sorted({x for f in filters for x in f})))
        return
    if any(not f for f in filters):
        audit.flags.append("The caller did not apply site filters to this record")
    if allele.conflicting_records:
        audit.flags.append("The file lists this allele twice with different genotypes")
    call = allele.fetus
    if call.gq is None:
        audit.flags.append("No genotype quality in the file")
    elif call.gq < q["confirm_below_gq"]:
        audit.flags.append(f"Genotype quality {call.gq:g} is below {q['confirm_below_gq']}: confirm the call")
    if call.genotype and "." in call.genotype:
        audit.flags.append("One fetal allele is missing, so zygosity is unknown")
    low, high = q["heterozygous_alt_fraction"]
    if call.copies == 1 and call.ploidy == 2:
        if call.alt_fraction is None:
            audit.flags.append("Allele balance unavailable")
        elif not low <= call.alt_fraction <= high:
            audit.flags.append(f"Alternate read fraction {call.alt_fraction:.2f} is outside {low} to {high}")
        if sex_chromosome_single_copy:
            audit.flags.append("Heterozygous call on a chromosome with one copy in a male fetus")


def _parent_status(call: Call | None, min_gq: float) -> str:
    """carrier, absent (confident reference) or unresolved."""
    if call is None:
        return "unresolved"
    if call.state == "carrier":
        return "carrier"
    if call.state == "reference" and call.gq is not None and call.gq >= min_gq:
        return "absent"
    return "unresolved"


def _parent_text(role: str, call: Call | None) -> str:
    if call is None:
        return f"{role} not provided"
    text = {"carrier": "carries the allele", "missing": "has no genotype", "no_record": "has no record at the site",
            "other_allele": "has a different allele at the site"}.get(call.state)
    if text is None:
        text = "is called reference" + (f" (GQ {call.gq:g})" if call.gq is not None else " (no GQ)")
    return f"{role} {text}"


class _Inheritance:
    def __init__(self, manifest: CaseManifest, cfg: dict[str, Any]):
        self.m = manifest
        self.build = manifest.genome_build
        self.min_gq = cfg["quality"]["parent_reference_min_gq"]
        both = {"mother", "father"} <= set(manifest.members)
        self.one_allele_limit = cfg["frequency"]["max_one_allele_both_parents" if both else "max_one_allele_parent_missing"]

    def region(self, a: Allele) -> str:
        if a.chrom in ("X", "Y") and not in_pseudoautosomal(self.build, a.chrom, a.pos):
            return a.chrom
        return "autosomal"

    def origin(self, a: Allele) -> tuple[str, str]:
        """(origin, wording). Origin is maternal, paternal, both, de_novo or unresolved."""
        roles = ["mother", "father"]
        if self.region(a) == "X" and self.m.fetal_sex == "male":
            roles = ["mother"]
        elif self.region(a) == "Y":
            roles = ["father"]
        status = {r: _parent_status(a.parents.get(r), self.min_gq) for r in roles}
        text = "; ".join(_parent_text(r, a.parents.get(r)) for r in roles)
        carriers = [r for r in roles if status[r] == "carrier"]
        if len(carriers) == 2:
            return "both", text
        if carriers:
            other = [r for r in roles if r not in carriers]
            if all(status[r] == "absent" for r in other):
                return {"mother": "maternal", "father": "paternal"}[carriers[0]], text
            return "unresolved", text
        if all(status[r] == "absent" for r in roles):
            return "de_novo", text
        return "unresolved", text

    def one_allele(self, audit: AlleleAudit) -> tuple[dict | None, str]:
        """Model in which one altered copy is enough (dominant, or X-linked)."""
        a = audit.allele
        if audit.frequency is not None and audit.frequency > self.one_allele_limit:
            return None, (f"frequency {audit.frequency:.2g} is above {self.one_allele_limit:g}, "
                          "the limit for a one-allele model")
        origin, text = self.origin(a)
        region = self.region(a)
        model = {"autosomal": "dominant", "X": "x_linked", "Y": "y_chromosome"}[region]
        support = "uncertain"
        if origin == "de_novo":
            alt_in_parent = [r for r, c in a.parents.items() if c.alt_reads]
            if not self.m.relationships_verified:
                detail = f"Apparent de novo, family relationships not verified: {text}"
            elif alt_in_parent:
                detail = f"Possible de novo, but the {' and '.join(alt_in_parent)} has reads with the allele: {text}"
            else:
                support, detail = "supported", f"De novo by genotype, not laboratory-confirmed: {text}"
        else:
            carriers = [r for r, c in a.parents.items() if c.state == "carrier"]
            affected = [r for r in carriers if self.m.members[r].affected]
            if affected:
                support, detail = "supported", f"Shared with an affected parent ({', '.join(affected)}): {text}"
            elif carriers:
                stated = all(self.m.members[r].affected is False for r in carriers)
                status = "unaffected" if stated else "of unrecorded clinical status"
                detail = f"Inherited from a parent {status}; reduced penetrance is possible: {text}"
            else:
                detail = f"Origin unresolved: {text}"
        if region == "X":
            if self.m.fetal_sex is None:
                support, detail = "uncertain", detail + "; fetal sex not supplied, so copy number on X is unknown"
            elif self.m.fetal_sex == "male" and origin == "maternal":
                support, detail = "supported", f"One X in a male fetus, allele from the mother: {text}"
            if self.m.fetal_sex == "male" and a.fetus.copies == 1 and a.fetus.ploidy == 2:
                support, detail = "uncertain", detail + "; called heterozygous on the only X of a male fetus, so a mapping error is likely"
        if region == "Y":
            support, detail = "uncertain", detail + "; no Y-chromosome disease model is implemented"
        return {"model": model, "support": support, "origin": origin, "detail": detail, "alleles": [a.key]}, ""

    def homozygous(self, audit: AlleleAudit) -> dict:
        a = audit.allele
        origin, text = self.origin(a)
        if origin == "both":
            support, detail = "supported", f"Homozygous, both parents carry the allele: {text}"
        elif origin in ("maternal", "paternal", "de_novo"):
            support, detail = "uncertain", ("Homozygous, but at least one parent is called reference. Consider a deletion, "
                                            f"uniparental disomy or a sample or calling error: {text}")
        else:
            support, detail = "uncertain", f"Homozygous, parental carriage unresolved: {text}"
        if self.region(a) == "X" and self.m.fetal_sex is None:
            support, detail = "uncertain", detail + "; fetal sex not supplied, so this may be a single copy"
        return {"model": "recessive_homozygous", "support": support, "origin": origin, "detail": detail,
                "alleles": [a.key]}

    def pair(self, a: Allele, b: Allele) -> tuple[str, str]:
        """trans, cis or unknown for two heterozygous alleles, with the evidence."""
        votes: dict[str, str] = {}
        x, y = a.fetus, b.fetus
        if x.phased and y.phased and x.phase_set == y.phase_set and a.chrom == b.chrom:
            votes["read phase"] = "cis" if x.haplotype == y.haplotype else "trans"
        origins = {self.origin(a)[0], self.origin(b)[0]}
        if origins == {"maternal", "paternal"}:
            votes["parental genotypes"] = "trans"
        elif origins in ({"maternal"}, {"paternal"}):
            votes["parental genotypes"] = "cis"
        calls = set(votes.values())
        if len(calls) == 1:
            return calls.pop(), " and ".join(votes)
        if calls:
            return "unknown", "read phase and parental genotypes disagree"
        return "unknown", "no phase evidence"


def _gene_models(audits: list[AlleleAudit], modes: list[str], rules: _Inheritance) -> tuple[list[dict], dict[str, list[str]]]:
    models: list[dict] = []
    refused: dict[str, list[str]] = defaultdict(list)
    recessive_possible = not modes or AR in modes
    one_allele_possible = not modes or set(modes) != {AR}
    pairable: list[Allele] = []
    for audit in audits:
        a, call = audit.allele, audit.allele.fetus
        region = rules.region(a)
        single_copy_x = region == "X" and rules.m.fetal_sex == "male"
        if region == "autosomal" or (region == "X" and not single_copy_x):
            if call.copies == 2:
                if recessive_possible or region == "X":
                    models.append(rules.homozygous(audit))
                else:
                    refused[a.key].append("homozygous, but recessive inheritance is not established for this gene")
            elif call.ploidy == 2:
                pairable.append(a)
        if region == "autosomal" and not one_allele_possible:
            if call.copies != 2:
                refused[a.key].append("one altered allele in a gene with only recessive inheritance established")
            continue
        model, reason = rules.one_allele(audit)
        if model:
            models.append(model)
        else:
            refused[a.key].append(reason)
    for a, b in combinations(pairable, 2):
        if not recessive_possible and rules.region(a) == "autosomal":
            continue
        phase, evidence = rules.pair(a, b)
        if phase == "cis":
            for x in (a, b):
                refused[x.key].append(f"in cis with {(b if x is a else a).key} ({evidence})")
            continue
        models.append({
            "model": "compound_heterozygous", "support": "supported" if phase == "trans" else "uncertain",
            "phase": phase, "phase_evidence": evidence, "alleles": [a.key, b.key],
            "detail": f"Two heterozygous alleles, phase {phase} ({evidence})",
        })
    if not rules.m.relationships_verified:
        for m in models:
            if m["support"] == "supported" and m.get("phase_evidence") != "read phase":
                m["support"] = "uncertain"
                m["detail"] += "; family relationships not verified"
    return models, refused


def _gene_effects(note: Annotation, reviewed: bool, icfg: dict[str, Any], gene_name: GeneNames) -> list[tuple[str, Transcript]]:
    """(gene, transcript effect) pairs that make a gene a candidate for this allele.

    A protein-altering effect counts, and so does a change inside the RNA of a listed RNA gene. For an allele kept
    because of its ClinVar record, a milder effect counts too, in the gene that ClinVar names. An intron of an
    overlapping gene counts only when nothing else explains the allele: RNU4ATAC lies in an intron of CLASP1."""
    usable: list[tuple[str, Transcript, bool]] = []
    for t in note.transcripts:
        gene = gene_name(t.hgnc_id, t.symbol)
        if gene is None:
            continue
        if t.biotype in icfg["biotypes"]:
            usable.append((gene, t, t.impact in icfg["vep_impacts"]))
        elif gene in icfg["rna_genes"] and set(t.consequences) & set(icfg["rna_consequences"]):
            usable.append((gene, t, True))
    strong = [(g, t) for g, t, counts in usable if counts]
    if not reviewed:
        return strong
    named = {gene_name(None, g) for g in note.clinvar.genes} if note.clinvar else set()
    mild = [(g, t) for g, t, counts in usable if not counts and t.impact == "LOW" and (g in named or not named)]
    if strong or mild:
        return strong + mild
    rest = [(g, t) for g, t, _ in usable]
    return [(g, t) for g, t in rest if g in named] or rest


def derive_candidates(
    manifest: CaseManifest, alleles: list[Allele], cfg: dict[str, Any],
    annotate: Callable[[list[str]], dict[str, Annotation]], gene_name: GeneNames, gene_modes: GeneModes,
) -> tuple[list[CandidateGene], list[AlleleAudit], dict[str, int]]:
    rules = _Inheritance(manifest, cfg)
    audits = [AlleleAudit(a) for a in alleles]
    for audit in audits:
        _quality(audit, cfg, manifest.fetal_sex == "male" and rules.region(audit.allele) in ("X", "Y"))
    annotations = annotate([x.allele.key for x in audits if not x.stage])

    fcfg, icfg, ccfg = cfg["frequency"], cfg["impact"], cfg["clinvar_review"]
    severity = {impact: i for i, impact in enumerate(("HIGH", "MODERATE", "LOW", "MODIFIER"))}
    by_gene: dict[str, list[AlleleAudit]] = defaultdict(list)
    for audit in audits:
        if audit.stage:
            continue
        note = annotations.get(audit.allele.key)
        if note is None:
            audit.end("annotation_unavailable", "VEP returned no annotation for this allele")
            continue
        audit.annotation = note
        listed = [note.frequencies[f] for f in fcfg["fields"] if f in note.frequencies]
        audit.frequency = max(listed) if listed else None
        if audit.frequency is None:
            audit.flags.append("Population frequency unavailable: the allele is not listed in the frequency sources")
        assertion = note.clinvar
        audit.clinvar_review = bool(assertion and assertion.stars >= ccfg["min_stars"]
                                    and assertion.significance.split("|")[0] in ccfg["significance"])
        if audit.frequency is not None and audit.frequency > fcfg["max_any_model"] and not audit.clinvar_review:
            audit.end("frequency_excluded", f"frequency {audit.frequency:.2g} is above {fcfg['max_any_model']:g}")
            continue
        for gene, t in _gene_effects(note, audit.clinvar_review, icfg, gene_name):
            seen = audit.effects.get(gene)
            if seen is None or (severity.get(t.impact, 9), not t.canonical) < (severity.get(seen.impact, 9), not seen.canonical):
                audit.effects[gene] = t
        if not audit.effects:
            audit.end("impact_excluded", f"most severe consequence is {note.most_severe or 'not given'}; "
                                         "no protein-altering effect on a named protein-coding gene and no change in a listed RNA gene")
            continue
        for gene in audit.effects:
            by_gene[gene].append(audit)

    genes: list[CandidateGene] = []
    refusals: dict[str, list[str]] = defaultdict(list)
    kept: set[str] = set()
    for gene, members in sorted(by_gene.items()):
        modes = gene_modes(gene)
        models, refused = _gene_models(members, modes, rules)
        covered = {k for m in models for k in m["alleles"]}
        for audit in members:
            key = audit.allele.key
            if audit.clinvar_review and key not in covered:
                models.append({"model": "known_pathogenic_allele", "support": "uncertain",
                               "origin": rules.origin(audit.allele)[0], "alleles": [key],
                               "detail": "Kept for review whatever the inheritance: ClinVar pathogenic or likely "
                                         "pathogenic with two or more stars"})
                covered.add(key)
            if key not in covered:
                refusals[key] += [f"{gene}: {r}" for r in refused.get(key, ["no inheritance model fits"])]
        if models:
            kept |= covered
            genes.append(CandidateGene(gene, models, sorted(covered), modes))
    for audit in audits:
        if audit.stage:
            continue
        key = audit.allele.key
        if key in kept:
            audit.end("retained", "supports " + ", ".join(g.gene for g in genes if key in g.alleles))
        else:
            audit.end("inheritance_excluded", "; ".join(dict.fromkeys(refusals[key])))

    tally = Counter(x.stage for x in audits)
    stages = {s: tally.get(s, 0) for s in STAGES}
    if sum(stages.values()) != len(alleles):
        raise RuntimeError("Allele counts do not reconcile across filtering stages")
    return genes, audits, stages
