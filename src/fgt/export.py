"""Exports for downstream tools (e.g. variant prioritisation software that accepts
HPO terms): a GA4GH Phenopacket v2 JSON and a plain HPO list."""
from __future__ import annotations

import datetime as dt
import math

from .extract import Extraction


def _ga(weeks: float | None) -> dict | None:
    if weeks is None:
        return None
    w = int(math.floor(weeks))
    d = int(round((weeks - w) * 7))
    return {"gestationalAge": {"weeks": w, "days": d}}


def to_phenopacket(ex: Extraction, case_id: str, hpo_version: str) -> dict:
    feats = []
    for f in ex.findings:
        if f.status == "uncertain":
            continue  # phenopackets have no 'uncertain'; kept in the full JSON output
        item = {"type": {"id": f.hpo_id, "label": f.label}}
        if f.status == "absent":
            item["excluded"] = True
        onset = _ga(f.ga_weeks)
        if onset:
            item["onset"] = onset
        item["description"] = f"Report text: {f.evidence}"
        feats.append(item)
    ver = hpo_version.split("/")[-1] if hpo_version else ""
    return {
        "id": case_id,
        "subject": {"id": f"{case_id}-fetus", "timeAtLastEncounter": _ga(ex.ga_weeks) or {}},
        "phenotypicFeatures": feats,
        "metaData": {
            "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "createdBy": "fetal-genetic-triage prototype",
            "resources": [{"id": "hp", "name": "human phenotype ontology", "url": "http://purl.obolibrary.org/obo/hp.owl",
                           "version": ver, "namespacePrefix": "HP", "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}],
            "phenopacketSchemaVersion": "2.0",
        },
    }


def to_hpo_tsv(ex: Extraction) -> str:
    lines = ["hpo_id\tlabel\tstatus\tga_weeks\tevidence"]
    for f in ex.findings:
        lines.append(f"{f.hpo_id}\t{f.label}\t{f.status}\t{'' if f.ga_weeks is None else f.ga_weeks}\t{f.evidence}")
    return "\n".join(lines) + "\n"
