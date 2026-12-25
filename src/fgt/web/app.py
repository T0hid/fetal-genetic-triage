"""HTTP API and static UI for the fetal genetic triage prototype.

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

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from ..export import to_hpo_tsv, to_phenopacket
from ..extract import Extraction, Finding
from ..extract.llm import LLMClient
from ..fetal_intel import FetalIntelEngine
from ..fetal_kb import load_fetal_kb
from ..multimodal import MultiModalFetalEngine
from ..review import EXAMPLES as REVIEW_PAIRS, compare_documents
from ..pipeline import DISCLAIMER, Triage, attribution
from .config import Settings
from .textin import ExtractError, extract_text

STATIC = Path(__file__).resolve().parent / "static"
EXAMPLES = Path(os.environ.get("FGT_EXAMPLES", Path(__file__).resolve().parents[3] / "examples"))
VERSION = "0.5.1"
STATUSES = ("present", "uncertain", "absent")


GENES_FIELD = Field(default="", max_length=20000,
                    description="optional candidate genes (e.g. from exome filtering), comma, space or newline separated")


def parse_genes(text: str) -> list[str] | None:
    genes = [g for g in re.split(r"[\s,;]+", text or "") if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,29}", g)]
    return genes or None


class ContextIn(BaseModel):
    """Optional inputs for the draft MSAC 1793 check and the funded genome pathway."""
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
    """Option 1 / FetalPP4 v2 API input: free-text imaging report OR structured HPO terms + candidate genes."""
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
    """ClinGen-guarded Bayesian prenatal PP4 / ACMG v4 phenotype evidence assessment input."""
    gene: str = Field(min_length=1, max_length=40)
    present: list[str] = Field(min_length=1, max_length=200)
    absent: list[str] = Field(default_factory=list, max_length=200)
    uncertain: list[str] = Field(default_factory=list, max_length=200)
    ga_weeks: float | None = Field(default=None, ge=4, le=44)
    cardiac_protocol: str | None = Field(default=None, max_length=40, pattern=r"^[a-z_]+$")
    existing_non_pp4_points: int | None = Field(default=None, ge=-16, le=20)
    enforce_clingen_validity: bool = True


class PP4PdfIn(PP4In):
    case_id: str = Field(default="case-1", max_length=64, pattern=r"^[A-Za-z0-9._-]+$")
    patient: PatientIn = PatientIn()


class State:
    settings: Settings
    triage: Triage
    fetal_intel: FetalIntelEngine | None = None
    multimodal: MultiModalFetalEngine | None = None
    lock = threading.Lock()
    remote_day: dt.date | None = None
    remote_used = 0


S = State()


def _get_fetal_intel() -> FetalIntelEngine:
    if S.fetal_intel is None:
        fkb = load_fetal_kb()
        S.fetal_intel = FetalIntelEngine(S.triage.kb, fkb, S.triage.scorer)
    return S.fetal_intel


def _get_multimodal() -> MultiModalFetalEngine:
    if S.multimodal is None:
        fkb = load_fetal_kb()
        S.multimodal = MultiModalFetalEngine(S.triage.kb, fkb, scorer=S.triage.scorer)
    return S.multimodal


def _build(settings: Settings) -> Triage:
    settings.check()
    llm = [LLMClient(settings.llm_url, m) for m in settings.llm_models] if settings.llm_enabled else None
    return Triage(sources=settings.sources, llm=llm, phenotype_shift=settings.phenotype_shift)


@asynccontextmanager
async def lifespan(app: FastAPI):
    S.settings = Settings.from_env()
    S.triage = _build(S.settings)
    yield


app = FastAPI(title="Fetal genetic triage", version=VERSION, lifespan=lifespan,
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
        # URLs carry ?v=<content hash>; revalidate anyway in case an old page asks without it
        resp.headers["Cache-Control"] = "no-cache"
    return resp


# ---------------------------------------------------------------- helpers
def _take_remote_slot() -> bool:
    """Count one report against today's limit for remote reading; False when the limit is reached."""
    today = dt.date.today()
    with S.lock:
        if S.remote_day != today:
            S.remote_day, S.remote_used = today, 0
        if S.remote_used >= S.settings.remote_daily_limit:
            return False
        S.remote_used += 1
        return True


def _decorate(res: dict) -> dict:
    """Add an organ-system group to each finding, for display."""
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


# ---------------------------------------------------------------- API
@app.get("/healthz")
def healthz():
    return {"ok": True}


@app.get("/api/config")
def config():
    st, kb = S.settings, S.triage.kb
    return {
        "version": VERSION,
        "disclaimer": DISCLAIMER,
        "extractor": st.extractor_label,
        "llm": {"enabled": st.llm_enabled, "models": list(st.llm_models), "host": st.llm_host,
                "remote": st.llm_remote},
        "sources": list(st.sources),
        "knowledge_base": kb.meta,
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
    with S.lock:
        return compare_documents(S.triage.rules, body.scan, body.referral)


@app.get("/api/v1/fetal-kb/status")
def fetal_kb_status():
    """Metadata and OMIM-free provenance of the Option 1 Prenatal Phenotype Intelligence KB."""
    with S.lock:
        eng = _get_fetal_intel()
        return {
            "version": VERSION,
            "mode": "omim_free_standalone" if "OMIM" not in eng.kb.sources else "platform_plugin_with_omim",
            "omim_free": "OMIM" not in eng.kb.sources,
            "catalog_sources": list(eng.kb.sources),
            "hpo_version": eng.kb.meta.get("hpo_version"),
            "fetal_kb": eng.fkb.meta,
        }


@app.post("/api/v1/fetal-rank")
def fetal_rank(body: FetalRankIn):
    """Option 1 API: prenatal phenotype -> gestational-age-aware candidate gene/VUS ranking & Phenopacket."""
    cands = parse_genes(body.candidate_genes) if isinstance(body.candidate_genes, str) else [
        g.strip().upper() for g in body.candidate_genes if g.strip()
    ] or None
    with S.lock:
        eng = _get_fetal_intel()
        prev_prior = eng.use_fetal_prior
        eng.use_fetal_prior = body.use_fetal_prior
        try:
            if body.report.strip():
                if len(body.report) > S.settings.max_report_chars:
                    raise HTTPException(413, f"Report is longer than {S.settings.max_report_chars} characters")
                return eng.analyze_report(
                    body.report, candidate_genes=cands, ga_weeks=body.ga_weeks,
                    case_id=body.case_id, top_k=body.top_k,
                )
            ont = eng.kb.ont
            def _resolve_list(ids: list[str]) -> list[str]:
                out = []
                for raw_id in ids:
                    r = ont.resolve(raw_id.strip().upper())
                    if not r or not ont.is_phenotype(r):
                        raise HTTPException(422, f"{raw_id} is not a current HPO phenotype term")
                    out.append(r)
                return out
            p_ids, a_ids, u_ids = _resolve_list(body.present), _resolve_list(body.absent), _resolve_list(body.uncertain)
            if not p_ids and not u_ids:
                raise HTTPException(422, "Provide either report text or at least one present/uncertain HPO term.")
            ranked = eng.rank_candidates(
                p_ids, a_ids, u_ids, candidate_genes=cands, ga_weeks=body.ga_weeks,
                cardiac_protocol=body.cardiac_protocol, top_k=body.top_k,
            )
            enriched = eng.enrich_phenopacket(p_ids, a_ids, u_ids, ga_weeks=body.ga_weeks, case_id=body.case_id)
            return {"case_id": body.case_id, **ranked, **enriched,
                    "knowledge_base": {"catalog_sources": list(eng.kb.sources), "fetal_kb": eng.fkb.meta}}
        finally:
            eng.use_fetal_prior = prev_prior


@app.post("/api/v1/fetal-rank-v2")
def fetal_rank_v2(body: FetalRankIn):
    """FetalPP4 v2 API: hybrid report NLP + optional scan-vs-referral check + multi-modal VUS ranking + NextLook."""
    cands = parse_genes(body.candidate_genes) if isinstance(body.candidate_genes, str) else [
        g.strip().upper() for g in body.candidate_genes if g.strip()
    ] or None
    ex = None
    if body.report.strip():
        if len(body.report) > S.settings.max_report_chars:
            raise HTTPException(413, f"Report is longer than {S.settings.max_report_chars} characters")
        # Use validated hybrid Rules + local/configured LLM extractor outside the lock (same as /api/triage)
        reader, limited = S.triage.extractor, False
        if S.settings.llm_remote:
            limited = body.allow_remote and not _take_remote_slot()
            if limited or not body.allow_remote:
                reader = S.triage.rules
        ex = reader.extract(body.report)
        if limited:
            ex.warnings.append("Today's limit for AI reading is reached. Extracted with rules on this server only.")
    with S.lock:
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
        def _resolve_list(ids: list[str]) -> list[str]:
            out = []
            for raw_id in ids:
                r = ont.resolve(raw_id.strip().upper())
                if not r or not ont.is_phenotype(r):
                    raise HTTPException(422, f"{raw_id} is not a current HPO phenotype term")
                out.append(r)
            return out
        p_ids, a_ids, u_ids = _resolve_list(body.present), _resolve_list(body.absent), _resolve_list(body.uncertain)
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
    """ClinGen-guarded quantitative Bayesian prenatal PP4 / ACMG v4 phenotype evidence assessment."""
    with S.lock:
        mm = _get_multimodal()
        ont = mm.kb.ont
        def _resolve_list(ids: list[str]) -> list[str]:
            out = []
            for raw_id in ids:
                r = ont.resolve(raw_id.strip().upper())
                if not r or not ont.is_phenotype(r):
                    raise HTTPException(422, f"{raw_id} is not a current HPO phenotype term")
                out.append(r)
            return out
        p_ids = _resolve_list(body.present)
        a_ids = _resolve_list(body.absent)
        u_ids = _resolve_list(body.uncertain)
        return mm.assess_pp4(
            p_ids, body.gene, absent=a_ids, uncertain=u_ids,
            ga_weeks=body.ga_weeks, cardiac_protocol=body.cardiac_protocol,
            existing_non_pp4_points=body.existing_non_pp4_points,
            enforce_clingen_validity=body.enforce_clingen_validity,
        )


@app.post("/api/v1/pp4/pdf")
def assess_pp4_pdf(body: PP4PdfIn):
    """Return an auditable FetalPP4 v2 Clinical Evidence PDF sheet for one candidate gene/VUS."""
    from .report_pdf import build_pp4_pdf

    res = assess_pp4_endpoint(body)
    pdf = build_pp4_pdf(res, body.patient.model_dump(), case_id=body.case_id)
    gene_clean = re.sub(r"[^A-Za-z0-9._-]", "", res.get("gene", "gene"))
    fname = f"fetalpp4-v2-{gene_clean}-{body.case_id}.pdf"
    return Response(pdf, media_type="application/pdf",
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
    # reading may call a slow model, so it runs outside the lock
    reader, limited = S.triage.extractor, False
    if S.settings.llm_remote:
        limited = body.allow_remote and not _take_remote_slot()
        if limited or not body.allow_remote:
            reader = S.triage.rules
    ex = reader.extract(body.report)
    if limited:
        ex.warnings.append("Today's limit for AI reading is reached. This report was read with rules on this server only.")
    with S.lock:
        res = S.triage.run(body.report, body.case_id, body.cma_done, parse_genes(body.candidate_genes),
                           body.cfdna_low_risk, body.context.model_dump(), extraction=ex)
    return _decorate(res)


def _rescore(body: RescoreIn) -> dict:
    ex = _extraction_from(body)
    with S.lock:
        out = S.triage.run_terms(ex.present(), ex.absent(), ex.uncertain(), body.cma_done,
                                 parse_genes(body.candidate_genes), body.cfdna_low_risk,
                                 body.context.model_dump(), ga_weeks=ex.ga_weeks,
                                 cardiac_protocol=body.cardiac_protocol)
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
    """Content hash of the UI files, so each deploy gets new asset URLs (no stale browser or CDN copy)."""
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
    """Open only the local review page, once this build has loaded its data."""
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

    ap = argparse.ArgumentParser(prog="fgt-web", description="Run the fetal genetic triage web app.")
    ap.add_argument("--host", default=os.environ.get("FGT_HOST", "127.0.0.1"),
                    help="default 127.0.0.1 (this machine only). Use 0.0.0.0 inside a container.")
    ap.add_argument("--port", type=int, default=int(os.environ.get("FGT_PORT", "8000")))
    ap.add_argument("--open-review", action="store_true", help="Open the local referral comparison when ready.")
    a = ap.parse_args()
    if a.open_review and a.host == "127.0.0.1":
        from threading import Thread
        Thread(target=_open_review, args=(a.port,), daemon=True).start()
    # access_log off: request paths carry no report text, but keep logs minimal by default
    uvicorn.run("fgt.web.app:app", host=a.host, port=a.port, access_log=False, proxy_headers=False)


if __name__ == "__main__":
    main()
