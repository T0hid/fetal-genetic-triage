"""Case manifest: which files, samples and scan findings belong to one pregnancy.

The manifest states linkage and pedigree facts taken from authorised records. Nothing here is
inferred: a missing sex, gestational age or parental status stays missing and is reported as such.
Unknown keys are rejected, so a confirmed diagnosis cannot reach the ranking step.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "fetal_case_manifest_v1"
ROLES = ("fetus", "mother", "father")
PRENATAL_EXAMINATIONS = ("ultrasound", "fetal_echocardiography", "fetal_mri")
FINDING_STATUSES = ("present", "absent", "uncertain", "unassessed")
BUILDS = ("GRCh37", "GRCh38")


class CaseInputError(ValueError):
    """The case cannot be analysed as supplied. The message says what to correct."""


@dataclass(frozen=True)
class Member:
    role: str
    vcf: Path
    sample: str
    affected: bool | None


@dataclass(frozen=True)
class CodedFinding:
    hpo_id: str
    status: str
    evidence: str


@dataclass(frozen=True)
class Examination:
    exam_id: str
    exam_type: str
    source: str
    ga_weeks: float | None
    before_molecular_result: bool | None
    report_file: Path | None
    findings: tuple[CodedFinding, ...]


@dataclass(frozen=True)
class CaseManifest:
    case_id: str
    purpose: str
    cohort: str | None
    genome_build: str
    information_cutoff: dt.date | None
    same_fetus_verified: bool
    same_fetus_basis: str
    relationships_verified: bool
    relationships_basis: str
    fetal_sex: str | None
    fetal_sex_basis: str
    members: dict[str, Member]
    examinations: tuple[Examination, ...]
    sha256: str
    case_file: dict[str, Any] | None = None  # the file locked before testing, when the findings come from one

    @property
    def family_structure(self) -> str:
        parents = [r for r in ("mother", "father") if r in self.members]
        return {0: "fetus_only", 1: "duo", 2: "trio"}[len(parents)]


def _object(raw: Any, where: str, required: tuple[str, ...], optional: tuple[str, ...] = ()) -> dict:
    if not isinstance(raw, dict):
        raise CaseInputError(f"{where} must be a JSON object")
    unknown = sorted(set(raw) - set(required) - set(optional))
    if unknown:
        raise CaseInputError(f"{where} has unsupported field(s): {', '.join(unknown)}")
    missing = [k for k in required if k not in raw]
    if missing:
        raise CaseInputError(f"{where} is missing: {', '.join(missing)}")
    return raw


def _text(value: Any, where: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise CaseInputError(f"{where} must be non-empty text")
    return value.strip()


def _flag(value: Any, where: str, allow_none: bool = False) -> bool | None:
    if isinstance(value, bool) or (allow_none and value is None):
        return value
    raise CaseInputError(f"{where} must be true or false" + (" or null" if allow_none else ""))


def _verification(raw: Any, where: str) -> tuple[bool, str]:
    obj = _object(raw, where, ("verified", "basis"))
    verified = bool(_flag(obj["verified"], f"{where}.verified"))
    basis = str(obj["basis"] or "").strip()
    if verified and not basis:
        raise CaseInputError(f"{where}.basis must name the record that verifies it")
    return verified, basis


def _path(value: Any, base: Path, where: str) -> Path:
    p = Path(_text(value, where))
    p = (p if p.is_absolute() else base / p).resolve()
    if not p.is_file():
        raise CaseInputError(f"{where}: file not found")
    return p


def _examination(raw: Any, base: Path, where: str) -> Examination:
    obj = _object(raw, where, ("id", "type", "source", "before_molecular_result"),
                  ("ga_weeks", "report_file", "findings"))
    exam_type = _text(obj["type"], f"{where}.type")
    if exam_type not in PRENATAL_EXAMINATIONS:
        raise CaseInputError(f"{where}.type must be one of: {', '.join(PRENATAL_EXAMINATIONS)}")
    ga = obj.get("ga_weeks")
    if ga is not None and (isinstance(ga, bool) or not isinstance(ga, (int, float)) or not 4 <= ga <= 44):
        raise CaseInputError(f"{where}.ga_weeks must be a number from 4 to 44, or null")
    findings = []
    for i, f in enumerate(obj.get("findings") or []):
        fw = f"{where}.findings[{i}]"
        fo = _object(f, fw, ("hpo_id", "status"), ("evidence",))
        hpo_id = _text(fo["hpo_id"], f"{fw}.hpo_id").upper()
        if not re.fullmatch(r"HP:\d{7}", hpo_id):
            raise CaseInputError(f"{fw}.hpo_id is not an HPO identifier")
        if fo["status"] not in FINDING_STATUSES:
            raise CaseInputError(f"{fw}.status must be one of: {', '.join(FINDING_STATUSES)}")
        findings.append(CodedFinding(hpo_id, fo["status"], str(fo.get("evidence") or "")))
    report = _path(obj["report_file"], base, f"{where}.report_file") if obj.get("report_file") else None
    if report is None and not findings:
        raise CaseInputError(f"{where} needs report_file or findings")
    return Examination(
        exam_id=_text(obj["id"], f"{where}.id"), exam_type=exam_type,
        source=_text(obj["source"], f"{where}.source"), ga_weeks=float(ga) if ga is not None else None,
        before_molecular_result=_flag(obj["before_molecular_result"], f"{where}.before_molecular_result", True),
        report_file=report, findings=tuple(findings),
    )


def load_manifest(path: str | Path) -> CaseManifest:
    path = Path(path).resolve()
    data = path.read_bytes()
    try:
        raw = json.loads(data)
    except ValueError as exc:
        raise CaseInputError(f"The case manifest is not valid JSON: {exc}") from exc
    obj = _object(raw, "manifest",
                  ("schema_version", "case_id", "purpose", "genome_build", "same_fetus", "relationships", "members"),
                  ("examinations", "case_file", "cohort", "information_cutoff", "fetal_sex", "fetal_sex_basis"))
    if ("examinations" in obj) == ("case_file" in obj):
        raise CaseInputError("The manifest needs either case_file (made before testing) or examinations, not both")
    if obj["schema_version"] != SCHEMA_VERSION:
        raise CaseInputError(f"schema_version must be {SCHEMA_VERSION}")
    case_id = _text(obj["case_id"], "case_id")
    if not re.fullmatch(r"[A-Za-z0-9._-]{1,64}", case_id):
        raise CaseInputError("case_id may contain letters, digits, dot, underscore and hyphen (at most 64)")
    if obj["purpose"] not in ("review", "benchmark"):
        raise CaseInputError("purpose must be review or benchmark")
    if obj["genome_build"] not in BUILDS:
        raise CaseInputError(f"genome_build must be one of: {', '.join(BUILDS)}")
    cutoff = None
    if obj.get("information_cutoff") is not None:
        try:
            cutoff = dt.date.fromisoformat(str(obj["information_cutoff"]))
        except ValueError as exc:
            raise CaseInputError("information_cutoff must be a date, YYYY-MM-DD") from exc
    if obj["purpose"] == "benchmark" and cutoff is None:
        raise CaseInputError("A benchmark case needs information_cutoff, the date of the original analysis")
    same_fetus, same_fetus_basis = _verification(obj["same_fetus"], "same_fetus")
    related, related_basis = _verification(obj["relationships"], "relationships")
    sex = obj.get("fetal_sex")
    if sex not in (None, "male", "female"):
        raise CaseInputError("fetal_sex must be male, female or null")
    sex_basis = str(obj.get("fetal_sex_basis") or "").strip()
    if sex and not sex_basis:
        raise CaseInputError("fetal_sex_basis must name the record that gives the fetal sex")

    raw_members = _object(obj["members"], "members", ("fetus",), ("mother", "father"))
    members: dict[str, Member] = {}
    for role in ROLES:
        if role not in raw_members:
            continue
        where = f"members.{role}"
        mo = _object(raw_members[role], where, ("vcf", "sample"), ("affected",))
        members[role] = Member(role, _path(mo["vcf"], path.parent, f"{where}.vcf"),
                               _text(mo["sample"], f"{where}.sample"),
                               _flag(mo.get("affected"), f"{where}.affected", True))
    calls = [(m.vcf, m.sample) for m in members.values()]
    if len(set(calls)) != len(calls):
        raise CaseInputError("Two family members point to the same sample in the same file")

    case_file = None
    if "case_file" in obj:
        from .casefile import examination, load_case_file

        case_file = load_case_file(_path(obj["case_file"], path.parent, "case_file"))
        if case_file["case_id"] != case_id:
            raise CaseInputError(f"The case file is for case {case_file['case_id']}, not {case_id}")
        exams: tuple[Examination, ...] = (examination(case_file),)
    else:
        if not isinstance(obj["examinations"], list):
            raise CaseInputError("examinations must be a list")
        exams = tuple(_examination(e, path.parent, f"examinations[{i}]") for i, e in enumerate(obj["examinations"]))
    if len({e.exam_id for e in exams}) != len(exams):
        raise CaseInputError("Examination ids must be unique")
    return CaseManifest(
        case_id=case_id, purpose=obj["purpose"], cohort=(str(obj["cohort"]).strip() or None) if obj.get("cohort") else None,
        genome_build=obj["genome_build"], information_cutoff=cutoff,
        same_fetus_verified=same_fetus, same_fetus_basis=same_fetus_basis,
        relationships_verified=related, relationships_basis=related_basis,
        fetal_sex=sex, fetal_sex_basis=sex_basis, members=members, examinations=exams,
        sha256=hashlib.sha256(data).hexdigest(), case_file=case_file,
    )
