"""Shortlist size, uncertainty and deferral for one ranked case.

Uncertainty is the score margin: how far a gene's final score lies below the leading gene. The
shortlist holds every candidate whose margin is within a cutoff taken from solved fetuses that were
not used to fit the ranker (split conformal calibration). Coverage is an average over fetuses that
resemble the calibration fetuses. It is not a probability for one fetus, it says nothing about a
causal gene lost during filtering, and a list cut short after calibration would lose it.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

from ..multimodal import MultiModalFetalEngine
from .variant_evidence import table_sha256

CALIBRATION_FILE = Path("dev") / "shortlist_calibration.json"
SCHEMA_VERSION = "shortlist_calibration_v2"  # v2: margins of the final score, which includes the variant pattern
FILTER_LOSS_NOTE = (
    "The coverage figure applies only if the causal gene is among the candidates. A causal gene lost through "
    "missing calls, unsupported variant types or filtering cannot be recovered here, and that risk is not quantified."
)


def engine_fingerprint(engine: MultiModalFetalEngine) -> dict[str, Any]:
    """Everything that changes a ranking score. Calibration is valid only for the same fingerprint."""
    data = engine.data_dir
    files = ("dev/v2_locked_weights.json", "fetal_cohort_kb.json", "dev/descartes_fetal_organs.json",
             "dev/impc_mgi_embryo.json", "dev/gnomad_v4_constraint.json", "raw/hp.obo", "raw/phenotype.hpoa",
             "raw/genes_to_disease.txt", "raw/en_product6.xml", "raw/gencc_submissions.tsv",
             "raw/panelapp_au_fetal.json", "raw/panelapp_uk_r21_478.json")
    digest = hashlib.sha256()
    for name in files:
        digest.update(name.encode())
        digest.update(hashlib.sha256((data / name).read_bytes()).digest())
    return {"mode": engine.mode, "sources": sorted(engine.kb.sources), "weights": engine.rank_weights,
            "data_sha256": digest.hexdigest()}


def conformal_cutoff(margins: list[float], coverage: float) -> float | None:
    """The ceil((n + 1) * coverage)-th smallest margin, or None when n is too small for that coverage."""
    k = math.ceil((len(margins) + 1) * coverage)
    return sorted(margins)[k - 1] if 1 <= k <= len(margins) else None


def load_calibration(engine: MultiModalFetalEngine) -> tuple[dict | None, str]:
    path = engine.data_dir / CALIBRATION_FILE
    if not path.is_file():
        return None, "No shortlist calibration file is installed"
    calibration = json.loads(path.read_text(encoding="utf-8"))
    if calibration.get("schema_version") != SCHEMA_VERSION:
        return None, "The shortlist calibration file has an unsupported format"
    if calibration["engine"] != engine_fingerprint(engine) or calibration["variant_evidence_sha256"] != table_sha256(engine.data_dir):
        return None, "The shortlist calibration was made with different weights or data than the running engine"
    return calibration, ""


def decide(ranked: list[dict], calibration: dict | None, calibration_problem: str,
           present: list[str], phenotype_problem: str | None, both_parents: bool) -> dict[str, Any]:
    """Return a shortlist, or defer with every reason that applies.

    With both parents a new variant can be recognised, so the final scores are spread wider. The cutoff is
    therefore calibrated separately for cases with and without both parents.
    """
    reasons: list[str] = []
    out: dict[str, Any] = {
        "decision": "defer", "genes": [], "calibrated_set_size": None, "leader_margin": None,
        "calibration": None, "deferral_reasons": reasons, "filter_loss_note": FILTER_LOSS_NOTE,
        "meaning": "Deferral asks for scientist review. It is not a negative result.",
    }
    if not ranked:
        reasons.append("No candidate gene remained after filtering and inheritance assessment")
        return out
    scores = [c["final_score"] for c in ranked]
    if len(scores) > 1:
        out["leader_margin"] = round(scores[0] - scores[1], 4)
    if not present:
        reasons.append("No usable present prenatal finding")
    if phenotype_problem:
        reasons.append(phenotype_problem)
    if calibration is None:
        reasons.append(calibration_problem)
        return out
    group = "both_parents" if both_parents else "not_both_parents"
    cutoff = calibration["margin_cutoff"][group]
    out["calibration"] = {**{k: calibration[k] for k in ("target_coverage", "studies", "max_genes", "limitations")},
                          "group": group, "margin_cutoff": cutoff, "n_fetuses": calibration["n_fetuses"][group]}
    selected = [c["gene"] for c in ranked if round(scores[0] - c["final_score"], 4) <= cutoff]
    out["calibrated_set_size"] = len(selected)
    if len(selected) > calibration["max_genes"]:
        reasons.append(f"The calibrated set holds {len(selected)} genes, above the review limit of "
                       f"{calibration['max_genes']}. It is not cut short, because that would void its coverage")
    if not reasons:
        out["decision"], out["genes"] = "shortlist", selected
    return out
