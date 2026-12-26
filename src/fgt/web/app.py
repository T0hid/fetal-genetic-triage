"""HTTP API and static UI for the fetal genetic triage research prototype.

RESEARCH USE ONLY — NOT CLINICALLY VALIDATED FOR PATIENT CARE OR AUTOMATIC VUS UPGRADES.

Privacy: report text is processed in memory and never written to disk or logs, except on the VCF page,
where the files and report sit in a private folder until the run ends (see vcf_jobs.py).
The only outbound call is to the configured LLM endpoint, if any (see config.py). When that
endpoint is on another company's server, a report is sent only if the request says allow_remote.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import logging
import os
import re
import secrets
import threading
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any, Literal

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from .config import Settings
from .textin import ExtractError, extract_text
from .vcf_jobs import KEEP_SECONDS, JobStore
from ..case.casefile import load_case_file, make_case_file
from ..case.manifest import SCHEMA_VERSION as MANIFEST_SCHEMA, CaseInputError
from ..export import to_hpo_tsv, to_phenopacket
from ..extract import Extraction, Finding
from ..extract.llm import LLMClient
from ..fetal_intel import FetalIntelEngine
from ..fetal_kb import load_fetal_kb
from ..interop import (
    export_generic_tsv,
    parse_candidate_batch_rows,
    parse_candidate_tsv,
)
from ..jurisdictions import SUPPORTED_JURISDICTIONS
from ..multimodal import MultiModalFetalEngine
from ..pipeline import DISCLAIMER, Triage, attribution
from ..review import EXAMPLES as REVIEW_PAIRS, compare_documents

log = logging.getLogger(__name__)

STATIC = Path(__file__).resolve().parent / "static"
EXAMPLES = Path(os.environ.get("FGT_EXAMPLES", Path(__file__).resolve().parents[3] / "examples"))
VERSION = "0.6.0-rc1"
STATUSES = ("present", "uncertain", "absent")


GENES_FIELD = Field(default="", max_length=20000,
                    description="optional candidate genes (e.g. from exome filtering), comma, space or newline separated")


def parse_genes(text: str) -> list[str] | None:
    """Candidate genes, or None when the field is empty. Text without a usable symbol is an error, not "all genes"."""
    if not (text or "").strip():
        return None
    genes = [g for g in re.split(r"[\s,;]+", text) if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,29}", g)]
    if not genes:
        raise HTTPException(422, "No gene symbol could be read from the candidate gene list.")
    return genes


def _candidate_genes(value: list[str] | str) -> list[str] | None:
    return parse_genes(value if isinstance(value, str) else ",".join(value))


class ContextIn(BaseModel):
    """Optional inputs for jurisdiction pathway modules (e.g. AU MSAC 1793, UK NHS R21, US SMFM/ACMG)."""
    funded_genome: bool = False
    trio_available: bool = True
    nt_mm: float | None = Field(default=None, ge=0, le=30)
    long_bone_centile: float | None = Field(default=None, ge=0, le=100)
    growth_centile: float | None = Field(default=None, ge=0, le=100)
    placental_insufficiency: bool | None = None
    nongenetic_cause: bool = False
    malformation_complex: bool = False


class TriageIn(BaseModel):
    report: str = Field(min_length=1)
    cma_done: bool = False
    cfdna_low_risk: bool = False
    context: ContextIn = ContextIn()
    jurisdiction: str | None = Field(default=None, max_length=32)
    candidate_genes: str = GENES_FIELD
    case_id: str = Field(default="case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")
    allow_remote: bool = Field(default=False, description="when the language model is on another company's server: "
                               "send this report's text to it. False reads the report with rules on this server")


class FindingIn(BaseModel):
    hpo_id: str = Field(pattern=r"^HP:\d{7}$")
    status: str = Field(pattern=r"^(present|uncertain|absent)$")
    evidence: str = Field(default="", max_length=2000)
    ga_weeks: float | None = Field(default=None, ge=4, le=44)
    source: str = Field(default="clinician", max_length=32)


class RescoreIn(BaseModel):
    findings: list[FindingIn] = Field(max_length=200)
    ga_weeks: float | None = Field(default=None, ge=4, le=44)
    cma_done: bool = False
    cfdna_low_risk: bool = False
    context: ContextIn = ContextIn()
    jurisdiction: str | None = Field(default=None, max_length=32)
    candidate_genes: str = GENES_FIELD
    case_id: str = Field(default="case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")
    extractor: str = Field(default="edited", max_length=64)
    cardiac_protocol: str | None = Field(default=None, max_length=40, pattern=r"^[a-z_]+$",
                                         description="scan_context.cardiac_protocol from the first analysis")


class PatientIn(BaseModel):
    name: str = Field(default="", max_length=120)
    dob: str = Field(default="", pattern=r"^(\d{4}-\d{2}-\d{2})?$")
    scan_date: str = Field(default="", pattern=r"^(\d{4}-\d{2}-\d{2})?$")
    clinician: str = Field(default="", max_length=120)


class PdfIn(RescoreIn):
    patient: PatientIn = PatientIn()
    report_text: str = Field(default="", max_length=20000)


class CaseFileIn(RescoreIn):
    """Findings a clinician has confirmed, to be locked in a case file."""
    findings_confirmed: bool = Field(description="the clinician has checked every finding in the list against the report")
    confirmed_by: str = Field(min_length=1, max_length=60, description="role or initials")
    no_result_known: bool = Field(description="no genetic result is known for this pregnancy yet")
    exam_type: Literal["ultrasound", "fetal_echocardiography", "fetal_mri"] = "ultrasound"


class FetalRankIn(BaseModel):
    """Research API input: free-text imaging report OR structured HPO terms + candidate genes."""
    report: str = Field(default="", max_length=20000)
    referral_text: str = Field(default="", max_length=20000)
    allow_remote: bool = False
    present: list[str] = Field(default_factory=list, max_length=200)
    absent: list[str] = Field(default_factory=list, max_length=200)
    uncertain: list[str] = Field(default_factory=list, max_length=200)
    candidate_genes: list[str] | str = Field(default_factory=list)
    ga_weeks: float | None = Field(default=None, ge=4, le=44)
    cardiac_protocol: str | None = Field(default=None, max_length=40, pattern=r"^[a-z_]+$")
    top_k: int = Field(default=25, ge=1, le=500)
    use_fetal_prior: bool = True
    case_id: str = Field(default="case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")


class PP4In(BaseModel):
    """Research-only safeguarded Bayesian prenatal PP4 assessment input."""
    gene: str = Field(min_length=1, max_length=40)
    present: list[str] = Field(min_length=1, max_length=200)
    absent: list[str] = Field(default_factory=list, max_length=200)
    uncertain: list[str] = Field(default_factory=list, max_length=200)
    ga_weeks: float | None = Field(default=None, ge=4, le=44)
    cardiac_protocol: str | None = Field(default=None, max_length=40, pattern=r"^[a-z_]+$")
    existing_non_pp4_points: int | None = Field(default=None, ge=-16, le=20)
    pp1_points: int | None = Field(default=None, ge=-8, le=8)
    other_non_pp1_pp4_points: int | None = Field(default=None, ge=-16, le=20)
    acmg_codes: str | None = Field(default=None, max_length=500)
    inheritance: str | None = Field(default=None, max_length=40)
    phase: str | None = Field(default=None, max_length=32)
    disease_id: str | None = Field(default=None, max_length=40)
    pp4_feature_scope: str = Field(default="human_clinical_only", pattern=r"^(human_clinical_only|multimodal_pure)$")
    enforce_clingen_validity: bool = True


class PP4PdfIn(PP4In):
    case_id: str = Field(default="case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")
    patient: PatientIn = PatientIn()


class InteropImportIn(BaseModel):
    """Validated research batch candidate import input (Req 21)."""
    format: str = Field(default="json", pattern=r"^(json|tsv)$")
    rows: list[dict[str, Any]] = Field(default_factory=list, max_length=5000)
    text: str = Field(default="", max_length=200000)
    case_id: str = Field(default="batch-case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")
    include_tsv_export: bool = False


class VcfMemberIn(BaseModel):
    file: Literal["fetus", "mother", "father"]
    sample: str = Field(min_length=1, max_length=200)
    affected: bool | None = None


class VcfRunIn(BaseModel):
    """Answers from the VCF page. Unknown facts stay null."""
    case_id: str = Field(default="case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")
    fetus: VcfMemberIn
    mother: VcfMemberIn | None = None
    father: VcfMemberIn | None = None
    fetal_sex: Literal["male", "female"] | None = None
    report: str = Field(default="", max_length=20000)
    present: list[str] = Field(default_factory=list, max_length=200)
    exam_type: Literal["ultrasound", "fetal_echocardiography", "fetal_mri"] = "ultrasound"
    ga_weeks: float | None = Field(default=None, ge=4, le=44)
    findings_before_result: bool | None = None
    case_file: str = Field(default="", max_length=5_000_000,
                           description="text of the case file from the scan report page. Replaces every field about the findings")
    same_fetus_confirmed: bool = False
    relationships_confirmed: bool = False


class State:
    settings: Settings
    triage: Triage
    fetal_intel: FetalIntelEngine | None = None
    multimodal: MultiModalFetalEngine | None = None
    ready: bool = False
    startup_error: str | None = None
    init_lock = threading.Lock()
    remote_lock = threading.Lock()
    vcf_jobs: JobStore | None = None
    remote_day: dt.date | None = None
    remote_used = 0


S = State()


def _get_fetal_intel() -> FetalIntelEngine:
    if S.fetal_intel is None:
        with S.init_lock:
            if S.fetal_intel is None:
                fkb = load_fetal_kb()
                S.fetal_intel = FetalIntelEngine(S.triage.kb, fkb, S.triage.scorer)
    return S.fetal_intel


def _get_multimodal() -> MultiModalFetalEngine:
    if S.multimodal is None:
        with S.init_lock:
            if S.multimodal is None:
                fkb = load_fetal_kb()
                S.multimodal = S.triage.engine = MultiModalFetalEngine(S.triage.kb, fkb, scorer=S.triage.scorer)
    return S.multimodal


def _build(settings: Settings) -> Triage:
    settings.check()
    llm = [LLMClient(settings.llm_url, m) for m in settings.llm_models] if settings.llm_enabled else None
    return Triage(
        sources=settings.sources,
        llm=llm,
        phenotype_shift=settings.phenotype_shift,
        allow_omim=settings.allow_omim,
        jurisdiction=settings.jurisdiction,
    )


@asynccontextmanager
async def lifespan(app: FastAPI):
    S.ready = False
    S.startup_error = None
    S.fetal_intel = None
    S.multimodal = None
    S.vcf_jobs = None
    try:
        S.settings = Settings.from_env()
        S.triage = _build(S.settings)
        if S.settings.vcf_upload:
            S.vcf_jobs = JobStore(S.settings.vcf_work_dir)
        if S.settings.prewarm_multimodal:
            fkb = load_fetal_kb()
            S.fetal_intel = FetalIntelEngine(S.triage.kb, fkb, S.triage.scorer)
            S.multimodal = S.triage.engine = MultiModalFetalEngine(S.triage.kb, fkb, scorer=S.triage.scorer)
        S.ready = True
    except Exception as exc:
        S.startup_error = str(exc)
        raise
    yield
    S.ready = False


app = FastAPI(title="Fetal genetic triage (Research Prototype)", version=VERSION, lifespan=lifespan,
              docs_url="/api/docs", redoc_url=None, openapi_url="/api/openapi.json")


@app.middleware("http")
async def security_headers(request: Request, call_next):
    resp = await call_next(request)
    resp.headers["X-Content-Type-Options"] = "nosniff"
    resp.headers["Referrer-Policy"] = "no-referrer"
    resp.headers["X-Frame-Options"] = "DENY"
    if not request.url.path.startswith("/api/docs"):
        resp.headers["Content-Security-Policy"] = (
            "default-src 'self'; img-src 'self' data:; style-src 'self'; script-src 'self'; "
            "connect-src 'self'; font-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'")
    path = request.url.path
    if path.startswith("/api/"):
        resp.headers["Cache-Control"] = "no-store"
    elif path.startswith("/static/") and path.endswith((".js", ".css")):
        resp.headers["Cache-Control"] = "no-cache"
    return resp


# ---------------------------------------------------------------- helpers
def _take_remote_slot() -> bool:
    """Count one report against today's per-process limit for remote reading; False when limit reached."""
    today = dt.date.today()
    with S.remote_lock:
        if S.remote_day != today:
            S.remote_day, S.remote_used = today, 0
        if S.remote_used >= S.settings.remote_daily_limit:
            return False
        S.remote_used += 1
        return True


def _decorate(res: dict) -> dict:
    kb = S.triage.kb
    for f in res["findings"]:
        f["group"] = kb.group_of(f["hpo_id"])
    return res


def _extraction_from(body: RescoreIn) -> Extraction:
    ont = S.triage.kb.ont
    seen, findings = set(), []
    for f in body.findings:
        hid = ont.resolve(f.hpo_id)
        if not hid or not ont.is_phenotype(hid):
            raise HTTPException(422, f"{f.hpo_id} is not a current HPO phenotype term")
        if hid in seen:
            continue
        seen.add(hid)
        findings.append(Finding(hid, ont.label(hid), f.status, f.evidence, f.ga_weeks or body.ga_weeks, f.source))
    return Extraction(findings=findings, ga_weeks=body.ga_weeks, extractor=body.extractor)


def _resolve_hpo_list(ont, ids: list[str]) -> list[str]:
    out = []
    for raw_id in ids:
        r = ont.resolve(raw_id.strip().upper())
        if not r or not ont.is_phenotype(r):
            raise HTTPException(422, f"{raw_id} is not a current HPO phenotype term")
        out.append(r)
    return out


# ---------------------------------------------------------------- API
@app.get("/healthz")
def healthz():
    return {"ok": True}


@app.get("/readyz")
def readyz():
    if not S.ready:
        raise HTTPException(503, detail={"ready": False, "error": S.startup_error or "Initializing"})
    return {
        "ready": True,
        "research_use_only": True,
        "clinical_use_allowed": False,
        "sources": list(S.settings.sources),
        "multimodal_prewarmed": S.multimodal is not None,
    }


@app.get("/api/config")
def config():
    st, kb = S.settings, S.triage.kb
    mm = S.multimodal
    return {
        "version": VERSION,
        "research_use_only": True,
        "clinical_use_allowed": False,
        "disclaimer": DISCLAIMER,
        "extractor": st.extractor_label,
        "llm": {"enabled": st.llm_enabled, "models": list(st.llm_models), "host": st.llm_host,
                "remote": st.llm_remote, "remote_limit_scope": "per_worker_process",
                "remote_daily_limit": st.remote_daily_limit},
        "sources": list(st.sources),
        "allow_omim": st.allow_omim,
        "jurisdiction": st.jurisdiction,
        "supported_jurisdictions": list(SUPPORTED_JURISDICTIONS),
        "knowledge_base": kb.meta,
        "calibration_provenance": mm.calibration_provenance if mm else None,
        "attribution": attribution(kb.meta.get("hpo_version", "")),
        "max_report_chars": st.max_report_chars,
        "phenotype_shift": st.phenotype_shift,
    }


def _title(stem: str) -> str:
    words = {"vm": "ventriculomegaly"}
    t = " ".join(words.get(w, w) for w in stem.split("_"))
    return t[:1].upper() + t[1:]


class ReviewPair(BaseModel):
    scan: str = Field(min_length=1, max_length=20000)
    referral: str = Field(min_length=1, max_length=20000)


@app.get("/api/review/examples")
def review_examples():
    return REVIEW_PAIRS


@app.post("/api/review")
def review(body: ReviewPair):
    if not body.scan.strip() or not body.referral.strip():
        raise HTTPException(422, "Both documents are required.")
    if max(len(body.scan), len(body.referral)) > S.settings.max_report_chars:
        raise HTTPException(413, "Document exceeds the configured length limit.")
    return compare_documents(S.triage.rules, body.scan, body.referral)


@app.get("/api/v1/fetal-kb/status")
def fetal_kb_status():
    """Metadata and OMIM-free provenance of the Prenatal Phenotype Intelligence KB."""
    eng = _get_fetal_intel()
    mm = _get_multimodal()
    return {
        "version": VERSION,
        "research_use_only": True,
        "clinical_use_allowed": False,
        "mode": "omim_free_standalone" if "OMIM" not in eng.kb.sources else "platform_plugin_with_omim",
        "omim_free": "OMIM" not in eng.kb.sources,
        "catalog_sources": list(eng.kb.sources),
        "hpo_version": eng.kb.meta.get("hpo_version"),
        "fetal_kb": eng.fkb.meta,
        "calibration_provenance": mm.calibration_provenance,
    }


@app.post("/api/v1/fetal-rank")
def fetal_rank(body: FetalRankIn):
    """Research API: prenatal phenotype -> gestational-age-aware candidate gene ranking & Phenopacket."""
    cands = _candidate_genes(body.candidate_genes)
    eng = _get_fetal_intel()
    if body.report.strip():
        if len(body.report) > S.settings.max_report_chars:
            raise HTTPException(413, f"Report is longer than {S.settings.max_report_chars} characters")
        return eng.analyze_report(
            body.report, candidate_genes=cands, ga_weeks=body.ga_weeks,
            case_id=body.case_id, top_k=body.top_k,
            use_fetal_prior=body.use_fetal_prior,
        )
    ont = eng.kb.ont
    p_ids = _resolve_hpo_list(ont, body.present)
    a_ids = _resolve_hpo_list(ont, body.absent)
    u_ids = _resolve_hpo_list(ont, body.uncertain)
    if not p_ids and not u_ids:
        raise HTTPException(422, "Provide either report text or at least one present/uncertain HPO term.")
    ranked = eng.rank_candidates(
        p_ids, a_ids, u_ids, candidate_genes=cands, ga_weeks=body.ga_weeks,
        cardiac_protocol=body.cardiac_protocol, top_k=body.top_k,
        use_fetal_prior=body.use_fetal_prior,
    )
    enriched = eng.enrich_phenopacket(p_ids, a_ids, u_ids, ga_weeks=body.ga_weeks, case_id=body.case_id)
    return {"case_id": body.case_id, "research_use_only": True, **ranked, **enriched,
            "knowledge_base": {"catalog_sources": list(eng.kb.sources), "fetal_kb": eng.fkb.meta}}


@app.post("/api/v1/fetal-rank-v2")
def fetal_rank_v2(body: FetalRankIn):
    """Research API: hybrid report NLP + optional scan-vs-referral check + multi-modal VUS ranking + NextLook."""
    cands = _candidate_genes(body.candidate_genes)
    ex = None
    if body.report.strip():
        if len(body.report) > S.settings.max_report_chars:
            raise HTTPException(413, f"Report is longer than {S.settings.max_report_chars} characters")
        reader, limited = S.triage.extractor, False
        if S.settings.llm_remote:
            limited = body.allow_remote and not _take_remote_slot()
            if limited or not body.allow_remote:
                reader = S.triage.rules
        ex = reader.extract(body.report)
        if limited:
            ex.warnings.append("Today's limit for AI reading is reached. Extracted with rules on this server only.")
    mm = _get_multimodal()
    if ex is not None:
        out = mm.analyze_report(
            body.report, candidate_genes=cands, ga_weeks=body.ga_weeks,
            case_id=body.case_id, use_dev_priors=body.use_fetal_prior, top_k=body.top_k,
            extraction=ex,
        )
        if body.referral_text.strip():
            if len(body.referral_text) > S.settings.max_report_chars:
                raise HTTPException(413, "Referral text exceeds configured length limit.")
            out["referral_review"] = compare_documents(S.triage.rules, body.report, body.referral_text)
        return out
    ont = mm.kb.ont
    p_ids = _resolve_hpo_list(ont, body.present)
    a_ids = _resolve_hpo_list(ont, body.absent)
    u_ids = _resolve_hpo_list(ont, body.uncertain)
    if not p_ids and not u_ids:
        raise HTTPException(422, "Provide either report text or at least one present/uncertain HPO term.")
    ranked = mm.rank_candidates(
        p_ids, a_ids, u_ids, candidate_genes=cands, ga_weeks=body.ga_weeks,
        cardiac_protocol=body.cardiac_protocol, use_dev_priors=body.use_fetal_prior, top_k=body.top_k,
    )
    enriched = mm.base.enrich_phenopacket(p_ids, a_ids, u_ids, ga_weeks=body.ga_weeks, case_id=body.case_id)
    return {"case_id": body.case_id, **ranked, **enriched}


@app.post("/api/v1/pp4")
def assess_pp4_endpoint(body: PP4In):
    """Research-only safeguarded Bayesian prenatal PP4 evidence assessment (no clinical bypass permitted)."""
    if not body.enforce_clingen_validity:
        raise HTTPException(
            422,
            "Disabling gene-disease validity eligibility (enforce_clingen_validity=False) is prohibited. "
            "Use /api/v1/fetal-rank-v2 for exploratory evaluation of novel genes.",
        )
    mm = _get_multimodal()
    ont = mm.kb.ont
    p_ids = _resolve_hpo_list(ont, body.present)
    a_ids = _resolve_hpo_list(ont, body.absent)
    u_ids = _resolve_hpo_list(ont, body.uncertain)
    try:
        return mm.assess_pp4(
            p_ids, body.gene, absent=a_ids, uncertain=u_ids,
            ga_weeks=body.ga_weeks, cardiac_protocol=body.cardiac_protocol,
            existing_non_pp4_points=body.existing_non_pp4_points,
            pp1_points=body.pp1_points,
            other_non_pp1_pp4_points=body.other_non_pp1_pp4_points,
            acmg_codes_raw=body.acmg_codes,
            inheritance=body.inheritance,
            phase=body.phase,
            disease_id=body.disease_id,
            pp4_feature_scope=body.pp4_feature_scope,
            enforce_clingen_validity=True,
        )
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@app.post("/api/v1/pp4/pdf")
def assess_pp4_pdf(body: PP4PdfIn):
    """Return a research-only FetalPP4 v2 Evidence PDF sheet for one candidate gene (never clinical)."""
    from .report_pdf import build_pp4_pdf

    res = assess_pp4_endpoint(body)
    pdf = build_pp4_pdf(res, body.patient.model_dump(), case_id=body.case_id)
    gene_clean = re.sub(r"[^A-Za-z0-9._-]", "", res.get("gene", "gene"))
    fname = f"fetalpp4-v2-research-{gene_clean}-{body.case_id}.pdf"
    return Response(pdf, media_type="application/pdf",
                    headers={"Content-Disposition": f'attachment; filename="{fname}"'})


@app.post("/api/v1/interop/import")
def interop_import(body: InteropImportIn):
    """Validated research batch candidate import with row-level errors & provenance (Req 21)."""
    mm = _get_multimodal()
    known = set(mm.all_genes)
    if body.format == "json":
        res = parse_candidate_batch_rows(body.rows, known_genes=known, default_case_id=body.case_id, fmt="json")
    else:
        res = parse_candidate_tsv(body.text, known_genes=known, default_case_id=body.case_id)
    out = res.to_dict()
    if body.include_tsv_export:
        out["generic_tsv_export"] = export_generic_tsv(res.records)
    return out


def _vcf_problem() -> str:
    """Why VCF analysis cannot run here, or an empty string. Details go to the server log only."""
    if not S.settings.vcf_upload:
        return "VCF analysis is switched off on this server."
    try:
        from ..case.annotate import AnnotationResources
        AnnotationResources.from_env()
    except (ImportError, ValueError) as exc:
        log.warning("VCF analysis is not ready: %s", exc)
        return "VCF analysis is not set up yet on this server."
    return ""


def _vcf_job(job_id: str) -> Path:
    folder = S.vcf_jobs.folder(job_id) if S.vcf_jobs else None
    if folder is None:
        raise HTTPException(404, "This analysis does not exist or has expired.")
    return folder


@app.get("/api/v1/vcf")
def vcf_status():
    """Whether VCF analysis is available, and what it accepts."""
    problem = _vcf_problem()
    return {"available": not problem, "message": problem, "genome_build": os.environ.get("FGT_GENOME_BUILD", ""),
            "access_code_required": bool(S.settings.vcf_access_code), "max_mb": S.settings.vcf_max_mb,
            "result_kept_hours": KEEP_SECONDS // 3600}


@app.post("/api/v1/vcf/jobs", status_code=201)
def create_vcf_job(request: Request):
    """Open an analysis. The returned id is needed for every later step."""
    problem = _vcf_problem()
    if problem or S.vcf_jobs is None:
        raise HTTPException(503, problem or "VCF analysis is switched off on this server.")
    given = request.headers.get("x-access-code", "")
    if S.settings.vcf_access_code and not secrets.compare_digest(given.encode(), S.settings.vcf_access_code.encode()):
        raise HTTPException(403, "The access code is not correct.")
    try:
        return {"job_id": S.vcf_jobs.create()}
    except CaseInputError as exc:
        raise HTTPException(429, str(exc)) from exc


@app.put("/api/v1/vcf/jobs/{job_id}/files/{role}")
async def upload_vcf(job_id: str, role: Literal["fetus", "mother", "father"], request: Request):
    """Raw VCF bytes in the request body. Returns the sample names found in the header."""
    from ..case.variants import inspect_file

    folder = _vcf_job(job_id)
    if S.vcf_jobs.read(job_id)["state"] != "open":
        raise HTTPException(409, "This analysis has already started.")
    target = folder / "files" / f"{role}.vcf"
    limit, size = S.settings.vcf_max_mb * 1024 * 1024, 0
    try:
        with open(target, "wb") as fh:
            async for chunk in request.stream():
                size += len(chunk)
                if size > limit:
                    raise HTTPException(413, f"The file is larger than {S.settings.vcf_max_mb} MB. Compress it with bgzip.")
                fh.write(chunk)
        samples, build = inspect_file(target)
        expected = os.environ.get("FGT_GENOME_BUILD", "")
        if build and build != expected:
            raise CaseInputError(f"This file is {build}. This server accepts {expected} files only")
    except CaseInputError as exc:
        target.unlink(missing_ok=True)
        raise HTTPException(422, f"{exc}.") from exc
    except BaseException:
        target.unlink(missing_ok=True)
        raise
    return {"samples": samples, "genome_build": build}


def _vcf_manifest(body: VcfRunIn, folder: Path) -> Path:
    """Write the case manifest from the answers given on the page. Nothing is filled in on the user's behalf."""
    basis = "Confirmed on the web page by the person who uploaded the case"
    members = {}
    for role, member in (("fetus", body.fetus), ("mother", body.mother), ("father", body.father)):
        if member is None:
            continue
        if not (folder / "files" / f"{member.file}.vcf").is_file():
            raise HTTPException(422, f"The {role} VCF has not been uploaded.")
        members[role] = {"vcf": f"files/{member.file}.vcf", "sample": member.sample, "affected": member.affected}
    if body.case_file:
        found = {"case_file": "files/case.json"}
        (folder / "files" / "case.json").write_text(body.case_file, encoding="utf-8")
        case_id = load_case_file(body.case_file)["case_id"]
    else:
        found, case_id = {"examinations": [_typed_examination(body, folder)]}, body.case_id
    manifest = {
        "schema_version": MANIFEST_SCHEMA, "case_id": case_id, "purpose": "review",
        "genome_build": os.environ.get("FGT_GENOME_BUILD", ""),
        "same_fetus": {"verified": body.same_fetus_confirmed, "basis": basis},
        "relationships": {"verified": body.relationships_confirmed,
                          "basis": basis if body.relationships_confirmed else ""},
        "fetal_sex": body.fetal_sex, "fetal_sex_basis": basis if body.fetal_sex else "",
        "members": members, **found,
    }
    path = folder / "manifest.json"
    path.write_text(json.dumps(manifest), encoding="utf-8")
    return path


def _typed_examination(body: VcfRunIn, folder: Path) -> dict[str, Any]:
    """Findings entered on the VCF page, for a case without a case file."""
    exam: dict[str, Any] = {
        "id": "scan-1", "type": body.exam_type, "source": "Entered on the web page", "ga_weeks": body.ga_weeks,
        "before_molecular_result": body.findings_before_result,
        "findings": [{"hpo_id": h, "status": "present"} for h in _resolve_hpo_list(S.triage.kb.ont, body.present)],
    }
    if body.report.strip():
        (folder / "files" / "report.txt").write_text(body.report, encoding="utf-8")
        exam["report_file"] = "files/report.txt"
    return exam


@app.post("/api/v1/vcf/jobs/{job_id}/run", status_code=202)
def run_vcf_job(job_id: str, body: VcfRunIn):
    """Start the analysis in the background. Poll the job for its state and result."""
    from ..case.workflow import run_case, write_outputs

    folder = _vcf_job(job_id)
    if S.vcf_jobs.read(job_id)["state"] != "open":
        raise HTTPException(409, "This analysis has already started.")
    if not body.same_fetus_confirmed:
        raise HTTPException(422, "Confirm that the VCF and the scan findings are from the same fetus.")
    if body.case_file:
        try:
            load_case_file(body.case_file)
        except CaseInputError as exc:
            raise HTTPException(422, f"{exc}.") from exc
    elif not body.report.strip() and not body.present:
        raise HTTPException(422, "Add the case file, the scan report or at least one finding.")
    if len(body.report) > S.settings.max_report_chars:
        raise HTTPException(413, f"Report is longer than {S.settings.max_report_chars} characters")
    manifest = _vcf_manifest(body, folder)
    engine = _get_multimodal()

    def work(job_folder: Path) -> None:
        try:
            result, audits = run_case(manifest, engine)
            write_outputs(result, audits, job_folder / "output")
        finally:
            manifest.unlink(missing_ok=True)

    try:
        S.vcf_jobs.start(job_id, work)
    except CaseInputError as exc:
        raise HTTPException(409, f"{exc}.") from exc
    return {"state": "queued"}


@app.get("/api/v1/vcf/jobs/{job_id}")
def read_vcf_job(job_id: str):
    folder = _vcf_job(job_id)
    status = S.vcf_jobs.read(job_id)
    if status["state"] == "done":
        status["result"] = json.loads(next((folder / "output").glob("*.result.json")).read_text(encoding="utf-8"))
    return status


@app.get("/api/v1/vcf/jobs/{job_id}/{kind}")
def download_vcf_output(job_id: str, kind: Literal["report.pdf", "alleles.tsv"]):
    path = next((_vcf_job(job_id) / "output").glob(f"*.{kind}"), None)
    if path is None:
        raise HTTPException(404, "The analysis has no finished result.")
    media = "application/pdf" if kind == "report.pdf" else "text/tab-separated-values"
    return Response(path.read_bytes(), media_type=media,
                    headers={"Content-Disposition": f'attachment; filename="{path.name}"'})


@app.delete("/api/v1/vcf/jobs/{job_id}", status_code=204)
def delete_vcf_job(job_id: str):
    _vcf_job(job_id)
    try:
        S.vcf_jobs.delete(job_id)
    except CaseInputError as exc:
        raise HTTPException(409, f"{exc}.") from exc
    return Response(status_code=204)


@app.get("/api/examples")
def examples():
    out = []
    for p in sorted(EXAMPLES.glob("*.txt")):
        out.append({"id": p.stem, "title": _title(p.stem), "text": p.read_text(encoding="utf-8")})
    return out


@app.post("/api/triage")
def triage(body: TriageIn):
    if len(body.report) > S.settings.max_report_chars:
        raise HTTPException(413, f"Report is longer than {S.settings.max_report_chars} characters")
    if body.jurisdiction and body.jurisdiction.strip().lower() not in SUPPORTED_JURISDICTIONS:
        raise HTTPException(422, f"Unsupported jurisdiction '{body.jurisdiction}'. Supported: {', '.join(SUPPORTED_JURISDICTIONS)}")
    reader, limited = S.triage.extractor, False
    if S.settings.llm_remote:
        limited = body.allow_remote and not _take_remote_slot()
        if limited or not body.allow_remote:
            reader = S.triage.rules
    ex = reader.extract(body.report)
    if limited:
        ex.warnings.append("Today's limit for AI reading is reached. This report was read with rules on this server only.")
    res = S.triage.run(body.report, body.case_id, body.cma_done, parse_genes(body.candidate_genes),
                       body.cfdna_low_risk, body.context.model_dump(), extraction=ex,
                       jurisdiction=body.jurisdiction)
    return _decorate(res)


def _rescore(body: RescoreIn) -> dict:
    if body.jurisdiction and body.jurisdiction.strip().lower() not in SUPPORTED_JURISDICTIONS:
        raise HTTPException(422, f"Unsupported jurisdiction '{body.jurisdiction}'. Supported: {', '.join(SUPPORTED_JURISDICTIONS)}")
    ex = _extraction_from(body)
    out = S.triage.run_terms(ex.present(), ex.absent(), ex.uncertain(), body.cma_done,
                             parse_genes(body.candidate_genes), body.cfdna_low_risk,
                             body.context.model_dump(), ga_weeks=ex.ga_weeks,
                             cardiac_protocol=body.cardiac_protocol,
                             jurisdiction=body.jurisdiction)
    kb = S.triage.kb
    res = {
        "case_id": body.case_id, "disclaimer": DISCLAIMER, "gestational_age_weeks": ex.ga_weeks,
        "extractor": ex.extractor, "warnings": [], "findings": [f.to_dict() for f in ex.findings], **out,
        "phenopacket": to_phenopacket(ex, body.case_id, kb.meta["hpo_version"]),
        "knowledge_base": kb.meta, "attribution": attribution(kb.meta["hpo_version"]),
    }
    res["referral_packet"] = S.triage.packet(res)
    return _decorate(res)


@app.post("/api/rescore")
def rescore(body: RescoreIn):
    """Score a clinician-edited list of findings. No extraction step runs."""
    return _rescore(body)


@app.post("/api/case-file")
def case_file(body: CaseFileIn):
    """Lock the confirmed findings, the test plan and the gene list in one file. Nothing is kept on the server."""
    if not body.findings_confirmed:
        raise HTTPException(422, "Confirm the findings first.")
    try:
        return make_case_file(_rescore(body), confirmed_by=body.confirmed_by, no_result_known=body.no_result_known,
                              exam_type=body.exam_type)
    except CaseInputError as exc:
        raise HTTPException(422, f"{exc}.") from exc


@app.post("/api/extract-text")
async def extract_text_api(request: Request, filename: str = Query(default="", max_length=255)):
    """Raw file bytes in the request body; returns the plain text. Nothing is kept."""
    data = await request.body()
    try:
        text = extract_text(filename, data)
    except ExtractError as e:
        raise HTTPException(422, str(e)) from e
    if len(text) > S.settings.max_report_chars:
        text = text[: S.settings.max_report_chars]
    return {"text": text, "chars": len(text)}


@app.post("/api/report.pdf")
def report_pdf(body: PdfIn):
    """PDF of the current (possibly edited) findings, rescored here so numbers match."""
    from .report_pdf import build_pdf

    res = _rescore(body)
    pdf = build_pdf(res, {**body.patient.model_dump(), "cma_done": body.cma_done}, body.report_text)
    fname = f"triage-report-{body.case_id}.pdf"
    return Response(pdf, media_type="application/pdf",
                    headers={"Content-Disposition": f'attachment; filename="{fname}"'})


@app.post("/api/export/tsv")
def export_tsv(body: RescoreIn):
    ex = _extraction_from(body)
    return JSONResponse({"tsv": to_hpo_tsv(ex)})


@app.get("/api/hpo/search")
def hpo_search(q: str = Query(min_length=2, max_length=100), k: int = Query(10, ge=1, le=25)):
    kb = S.triage.kb
    q = q.strip()
    hits = []
    if q.upper().startswith("HP:"):
        hid = kb.ont.resolve(q.upper())
        if hid and kb.ont.is_phenotype(hid):
            hits.append((hid, kb.ont.label(hid)))
    for hid, surface, _ in kb.index.search(q, k=k):
        label = kb.ont.label(hid)
        hits.append((hid, label if surface == label else f"{label} ({surface})"))
    seen, out = set(), []
    for hid, text in hits:
        if hid not in seen:
            seen.add(hid)
            out.append({"hpo_id": hid, "label": kb.ont.label(hid), "match": text, "group": kb.group_of(hid)})
    return out[:k]


# ---------------------------------------------------------------- UI
def _asset_version() -> str:
    h = hashlib.sha256()
    for name in ("app.js", "workbench.js", "cases.js", "styles.css", "theme.js", "index.html", "cases.html"):
        p = STATIC / name
        if p.exists():
            h.update(p.read_bytes())
    return h.hexdigest()[:12]


ASSET_V = _asset_version()


def _page(name: str) -> str:
    """A page whose script and style links carry the content hash, so a new deploy shows at once."""
    return re.sub(r'(/static/[a-z]+\.(?:js|css))"', rf'\1?v={ASSET_V}"', (STATIC / name).read_text(encoding="utf-8"))


INDEX_HTML, VCF_HTML = _page("index.html"), _page("cases.html")


@app.get("/", include_in_schema=False)
def index():
    return Response(INDEX_HTML, media_type="text/html; charset=utf-8", headers={"Cache-Control": "no-cache"})


@app.get("/static/cases.html", include_in_schema=False)
def vcf_page():
    return Response(VCF_HTML, media_type="text/html; charset=utf-8", headers={"Cache-Control": "no-cache"})


app.mount("/static", StaticFiles(directory=STATIC), name="static")


def _open_review(port: int) -> None:
    import time
    import urllib.request
    import webbrowser

    base = f"http://127.0.0.1:{port}"
    client = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    deadline = time.monotonic() + 150
    while time.monotonic() < deadline:
        try:
            with client.open(base + "/api/config", timeout=1) as response:
                config = json.load(response)
        except (OSError, ValueError):
            time.sleep(0.5)
            continue
        if isinstance(config, dict) and config.get("version") == VERSION:
            webbrowser.open(base + "/static/review.html")
        return


def main() -> None:
    import argparse

    import uvicorn

    ap = argparse.ArgumentParser(prog="fgt-web", description="Run the fetal genetic triage web app (research use only).")
    ap.add_argument("--host", default=os.environ.get("FGT_HOST", "127.0.0.1"),
                    help="default 127.0.0.1 (this machine only). Use 0.0.0.0 inside a container.")
    ap.add_argument("--port", type=int, default=int(os.environ.get("FGT_PORT", "8000")))
    ap.add_argument("--open-review", action="store_true", help="Open the local referral comparison when ready.")
    a = ap.parse_args()
    if a.open_review and a.host == "127.0.0.1":
        from threading import Thread
        Thread(target=_open_review, args=(a.port,), daemon=True).start()
    uvicorn.run("fgt.web.app:app", host=a.host, port=a.port, access_log=False, proxy_headers=False)


if __name__ == "__main__":
    main()
