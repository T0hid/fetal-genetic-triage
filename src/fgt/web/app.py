"""HTTP API and static UI for the fetal genetic triage research prototype.

RESEARCH USE ONLY — NOT CLINICALLY VALIDATED FOR PATIENT CARE OR AUTOMATIC VUS UPGRADES.

Privacy: report text is processed in memory and never written to disk or logs.
The only outbound call is to the configured LLM endpoint, if any (see config.py). When that
endpoint is on another company's server, a report is sent only if the request says allow_remote.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import os
import re
import threading
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from .config import Settings
from .textin import ExtractError, extract_text
from ..case.manifest import CaseInputError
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


class State:
    settings: Settings
    triage: Triage
    fetal_intel: FetalIntelEngine | None = None
    multimodal: MultiModalFetalEngine | None = None
    ready: bool = False
    startup_error: str | None = None
    init_lock = threading.Lock()
    remote_lock = threading.Lock()
    case_lock = threading.Lock()
    case_results: dict[str, dict] = {}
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
                S.multimodal = MultiModalFetalEngine(S.triage.kb, fkb, scorer=S.triage.scorer)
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
    S.case_results = {}
    try:
        S.settings = Settings.from_env()
        S.triage = _build(S.settings)
        if S.settings.prewarm_multimodal:
            fkb = load_fetal_kb()
            S.fetal_intel = FetalIntelEngine(S.triage.kb, fkb, S.triage.scorer)
            S.multimodal = MultiModalFetalEngine(S.triage.kb, fkb, scorer=S.triage.scorer)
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


def _case_manifests() -> dict[str, Path]:
    if not S.settings.case_dir:
        return {}
    return {p.stem: p for p in sorted(Path(S.settings.case_dir).glob("*.json"))}


@app.get("/api/v1/cases")
def list_cases():
    """VCF cases available on this server. Off unless FGT_CASE_DIR is set."""
    return {"enabled": bool(S.settings.case_dir), "cases": list(_case_manifests())}


@app.post("/api/v1/cases/{name}/run")
def run_vcf_case(name: str):
    """Run one case from VCF and scan findings to a shortlist or a deferral."""
    from ..case.workflow import run_case

    manifest = _case_manifests().get(name)
    if manifest is None:
        raise HTTPException(404, "No such case")
    engine = _get_multimodal()
    with S.case_lock:
        S.case_results.pop(name, None)
        try:
            result, _ = run_case(manifest, engine)
        except CaseInputError as exc:
            raise HTTPException(422, str(exc)) from exc
        S.case_results[name] = result
    return result


@app.get("/api/v1/cases/{name}/report.pdf")
def vcf_case_pdf(name: str):
    """PDF of the last result produced by this server process for the case."""
    from .report_pdf import build_case_pdf

    result = S.case_results.get(name)
    if result is None:
        raise HTTPException(404, "Run the case first")
    fname = f"prenatal-case-{result['case']['case_id']}.pdf"
    return Response(build_case_pdf(result), media_type="application/pdf",
                    headers={"Content-Disposition": f'attachment; filename="{fname}"'})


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
    for name in ("app.js", "workbench.js", "pp4.js", "styles.css", "theme.js", "index.html"):
        p = STATIC / name
        if p.exists():
            h.update(p.read_bytes())
    return h.hexdigest()[:12]


ASSET_V = _asset_version()
INDEX_HTML = re.sub(r'(/static/(?:app\.js|workbench\.js|styles\.css|theme\.js))"', rf'\1?v={ASSET_V}"',
                    (STATIC / "index.html").read_text(encoding="utf-8"))


@app.get("/", include_in_schema=False)
def index():
    return Response(INDEX_HTML, media_type="text/html; charset=utf-8", headers={"Cache-Control": "no-cache"})


app.mount("/static", StaticFiles(directory=STATIC), name="static")


def _open_review(port: int) -> None:
    import json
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
