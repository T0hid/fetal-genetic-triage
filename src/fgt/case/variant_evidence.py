"""How much a candidate gene's variants count in the final order. Research use only.

Before this step a variant only decided whether a gene stayed on the list. Here its pattern also moves the gene:

    final score = phenotype score + share x ln( P(pattern | causal gene) / P(pattern | other candidate gene) )

The phenotype score is the linear part of a logistic model, so it is on the natural log-odds scale and a log ratio
can be added to it. Only a share of the ratio is used: families differ in how many new or doubtful variants they
carry, and the full ratio pushed such variants above the causal gene in a family it was not counted on. The share
was picked on the holdout studies (validation/whole_path_eval.py choose). The upper probability comes from published solved fetuses in the
studies used to fit the ranker, read from the ACMG codes their authors gave. The lower one comes from the exomes of
healthy children passed through the same filters. validation/calibrate_variant_evidence.py counts both.

A pattern is what the genotypes show (new in the fetus, two altered copies, one inherited copy ...) and whether
the variant is predicted to stop the gene from working. It is not an ACMG classification, it gives no points, and
it never enters PP4.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:  # candidates.py needs pysam, which the scan report page does not
    from .candidates import AlleleAudit, CandidateGene

SCHEMA_VERSION = "variant_evidence_v1"
EVIDENCE_FILE = Path("dev") / "variant_evidence.json"
ORIGINS = {
    "new": "new in the fetus: neither parent carries it",
    "two_copies": "two altered copies, one from each parent",
    "x_from_mother": "on the only X of a male fetus, from the mother",
    "one_inherited": "one altered copy, also carried by a parent",
    "two_unproven": "two alterations, but not shown to be on different copies",
    "one_unresolved": "one altered copy, origin not known",
}
EFFECTS = {"stops": "predicted to stop the gene from working", "changes": "changes the protein"}
RNA_EFFECT = "changes the RNA that the gene makes (counted as for a protein change)"


def model_pattern(model: dict[str, Any], audits: dict[str, AlleleAudit], gene: str) -> tuple[str, str] | None:
    """(origin, effect) of one inheritance model, or None for a carrier allele kept only because ClinVar lists it.

    "New" needs a supported de novo call: relationships verified, no reads with the allele in a parent, and no
    heterozygous call on the only X of a male fetus. Anything less counts as unresolved.
    """
    kind = model["model"]
    if kind == "known_pathogenic_allele":
        return None
    origin = model.get("origin")
    if kind == "compound_heterozygous":
        name = "two_copies" if model["phase"] == "trans" else "two_unproven"
    elif kind == "recessive_homozygous":
        name = "two_copies" if origin == "both" else "two_unproven"
    elif origin == "de_novo" and model["support"] == "supported":
        name = "new"
    elif kind == "x_linked" and origin == "maternal" and model["support"] == "supported":
        name = "x_from_mother"
    elif origin in ("maternal", "paternal", "both"):
        name = "one_inherited"
    else:
        name = "one_unresolved"
    impacts = [audits[k].effects[gene].impact for k in model["alleles"] if gene in audits[k].effects]
    return name, "stops" if "HIGH" in impacts else "changes"


def _is_rna(model: dict[str, Any], audits: dict[str, AlleleAudit], gene: str) -> bool:
    return all(audits[k].effects[gene].biotype != "protein_coding" for k in model["alleles"] if gene in audits[k].effects)


def load_evidence(data_dir: Path) -> tuple[dict | None, str]:
    path = data_dir / EVIDENCE_FILE
    if not path.is_file():
        return None, "No variant evidence table is installed, so variants did not change the order"
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != SCHEMA_VERSION:
        return None, "The variant evidence table has an unsupported format, so variants did not change the order"
    return data, ""


def table_sha256(data_dir: Path) -> str | None:
    path = data_dir / EVIDENCE_FILE
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None


def gene_evidence(candidate: CandidateGene, audits: dict[str, AlleleAudit], evidence: dict | None) -> dict[str, Any]:
    """The most telling pattern among the gene's inheritance models, with what it adds to the score."""
    neutral = {"pattern": None, "added_to_score": 0.0, "ratio": 1.0, "text": "No usable pattern; the variants did not change the order."}
    if evidence is None:
        return neutral
    best: dict[str, Any] | None = None
    for model in candidate.models:
        pattern = model_pattern(model, audits, candidate.gene)
        if pattern is None:
            continue
        origin, effect = pattern
        ratio = evidence["ratios"][origin][effect]
        if best is None or ratio > best["ratio"]:
            words = RNA_EFFECT if effect == "changes" and _is_rna(model, audits, candidate.gene) else EFFECTS[effect]
            best = {"pattern": f"{origin}/{effect}", "added_to_score": round(evidence["share_of_log_ratio"] * math.log(ratio), 4), "ratio": ratio,
                    "text": f"{ORIGINS[origin][0].upper()}{ORIGINS[origin][1:]}; {words}."}
    return best or neutral
