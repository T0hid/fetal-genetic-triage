"""One case file, from the scan report to the final gene. Research use only.

A clinician confirms the coded findings once. The file then holds those findings, the test plan and the gene
list made from them, and the time it was locked. The analysis after sequencing reads the same file, so the
findings are not typed or read a second time and the earlier gene list can be checked against the result.

The digest shows that the content has not changed since the file was made. It does not prove who made the file
or when: the time comes from the clock of the server that made it, and anyone able to run this code can make a
new file. A trial that needs proof of timing should deposit the digest with a third party before sequencing.

No name, date of birth or report text is stored. The words quoted from the report for each finding are kept,
because the scientist needs them, so check them for identifying details before the file leaves the hospital.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import re
from pathlib import Path
from typing import Any

from .manifest import FINDING_STATUSES, PRENATAL_EXAMINATIONS, CaseInputError, CodedFinding, Examination

SCHEMA_VERSION = "fetal_case_file_v1"
MAX_BYTES = 5 * 1024 * 1024
_FIELDS = ("schema_version", "case_id", "locked_at", "confirmation", "examination", "test_plan", "gene_list",
           "software", "sha256")


def digest(case_file: dict[str, Any]) -> str:
    """SHA-256 of the content without the digest itself, with keys in a fixed order."""
    content = {k: v for k, v in case_file.items() if k != "sha256"}
    text = json.dumps(content, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def make_case_file(result: dict[str, Any], *, confirmed_by: str, no_result_known: bool, exam_type: str = "ultrasound",
                   now: dt.datetime | None = None) -> dict[str, Any]:
    """Lock a triage result whose findings a clinician has confirmed.

    `no_result_known` is the clinician's statement that no genetic result exists yet for this pregnancy. Without it
    the gene list is kept but is never treated as a prediction.
    """
    who = " ".join(confirmed_by.split())
    if not who or len(who) > 60:
        raise CaseInputError("Give the role or initials of the clinician who confirmed the findings (at most 60 characters)")
    if exam_type not in PRENATAL_EXAMINATIONS:
        raise CaseInputError(f"The scan type must be one of: {', '.join(PRENATAL_EXAMINATIONS)}")
    if not any(f["status"] == "present" for f in result["findings"]):
        raise CaseInputError("A case file needs at least one present finding")
    pathway = result["test_pathway"]
    case_file: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "case_id": result["case_id"],
        "locked_at": (now or dt.datetime.now(dt.timezone.utc)).isoformat(timespec="seconds"),
        "confirmation": {"confirmed_by": who, "no_result_known": bool(no_result_known)},
        "examination": {
            "type": exam_type, "ga_weeks": result["gestational_age_weeks"], "read_by": result["extractor"],
            "cardiac_protocol": (result.get("scan_context") or {}).get("cardiac_protocol"),
            "findings": [{"hpo_id": f["hpo_id"], "label": f["label"], "status": f["status"],
                          "evidence": f.get("evidence") or "", "source": f.get("source") or ""} for f in result["findings"]],
        },
        "test_plan": {"answer": pathway["answer"]["word"], "reason": pathway["answer"]["reason"],
                      "summary": pathway["summary"], "expected_yield": (pathway.get("yield") or {}).get("value")},
        "gene_list": result["gene_list"],
        "software": {"hpo_version": result["knowledge_base"].get("hpo_version")},
    }
    case_file["sha256"] = digest(case_file)
    return case_file


def load_case_file(source: str | bytes | Path) -> dict[str, Any]:
    """Read a case file and refuse one that is damaged, changed or of another kind."""
    data = source.read_bytes() if isinstance(source, Path) else source
    if len(data) > MAX_BYTES:
        raise CaseInputError("The case file is too large")
    try:
        obj = json.loads(data)
    except ValueError as exc:
        raise CaseInputError("The case file is not valid JSON") from exc
    if not isinstance(obj, dict) or obj.get("schema_version") != SCHEMA_VERSION:
        raise CaseInputError(f"This is not a case file ({SCHEMA_VERSION}). Download it from the scan report page")
    if set(obj) != set(_FIELDS):
        raise CaseInputError("The case file has missing or unknown fields")
    if digest(obj) != obj["sha256"]:
        raise CaseInputError("The case file was changed after it was locked. Make a new one from the scan report page")
    try:
        if not re.fullmatch(r"[A-Za-z0-9._-]{1,64}", obj["case_id"]):
            raise CaseInputError("The case file has an invalid case_id")
        exam = obj["examination"]
        if exam["type"] not in PRENATAL_EXAMINATIONS or not exam["findings"]:
            raise CaseInputError("The case file has no usable examination")
        for f in exam["findings"]:
            if not re.fullmatch(r"HP:\d{7}", f["hpo_id"]) or f["status"] not in FINDING_STATUSES:
                raise CaseInputError("The case file has an invalid finding")
        dt.datetime.fromisoformat(obj["locked_at"])
        _ = obj["confirmation"]["confirmed_by"], obj["confirmation"]["no_result_known"], obj["gene_list"]["genes"]
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        if isinstance(exc, CaseInputError):
            raise
        raise CaseInputError("The case file is incomplete") from exc
    return obj


def examination(case_file: dict[str, Any]) -> Examination:
    """The confirmed examination in the form the case workflow uses."""
    exam, who = case_file["examination"], case_file["confirmation"]
    return Examination(
        exam_id="scan-1", exam_type=exam["type"],
        source=f"Case file {case_file['sha256'][:12]}, findings confirmed by {who['confirmed_by']}",
        ga_weeks=exam["ga_weeks"], before_molecular_result=True if who["no_result_known"] else None, report_file=None,
        findings=tuple(CodedFinding(f["hpo_id"], f["status"], f["evidence"]) for f in exam["findings"]))


def prediction(case_file: dict[str, Any] | None) -> dict[str, Any]:
    """What the gene list made before testing can be used for, and why."""
    out: dict[str, Any] = {"available": False, "reason": "", "locked_at": None, "case_file_sha256": None, "n_genes": 0,
                           "top_group": None, "positions": {}}
    if case_file is None:
        out["reason"] = "No case file was given, so there is no gene list from before testing."
        return out
    genes = case_file["gene_list"]
    out |= {"locked_at": case_file["locked_at"], "case_file_sha256": case_file["sha256"], "n_genes": len(genes["genes"]),
            "top_group": genes.get("top_group")}
    if not genes["genes"]:
        out["reason"] = "No gene list was made before testing. " + genes.get("reason", "")
    elif not case_file["confirmation"]["no_result_known"]:
        out["reason"] = "A genetic result may already have been known when the list was made, so it is not a prediction."
    else:
        out |= {"available": True, "reason": "The list was locked before a genetic result was known, as stated by the clinician.",
                "positions": {g["gene"]: g["position"] for g in genes["genes"]}}
    return out


def compare(gene: str, before: dict[str, Any]) -> dict[str, Any]:
    """Where a final gene stood before testing. This only labels the gene; no gene is added or dropped by it."""
    if not before["available"]:
        return {"status": "no_prediction", "position": None, "text": "No gene list from before testing."}
    position = before["positions"].get(gene)
    if position is None:
        return {"status": "new", "position": None, "text": "New: not on the list made before testing."}
    if position <= before["top_group"]:
        return {"status": "predicted", "position": position, "text": f"Predicted: number {position} before testing."}
    return {"status": "listed", "position": position,
            "text": f"On the list before testing, but low (number {position} of {before['n_genes']})."}
