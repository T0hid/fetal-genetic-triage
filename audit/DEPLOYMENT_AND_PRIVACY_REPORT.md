# Deployment, Concurrency, and Privacy Audit Report (Requirements 18–20)

- **Audit Date:** 2026-12-26
- **Benchmark Artifact:** `audit/concurrency_benchmark.json` (`validation/bench_concurrency.py`)
- **Active Default Mode:** `FGT_SOURCES=ORPHA` (OMIM-free standalone); `FGT_ALLOW_OMIM=0`; `FGT_LLM_PROVIDER=none` (remote extraction OFF by default); `FGT_PREWARM_MULTIMODAL=1`.
- **Deployment Scope:** Research prototype only (`clinical_use_allowed = false`). Not cleared for clinical deployment.

---

## 1. Configuration & Data-Rights Alignment (Requirement 18)

| Surface | Default `sources` | OMIM Gate Behavior | Verified |
|---|---|---|---|
| `src/fgt/web/config.py` (`Settings`) | `("ORPHA",)` | `Settings.check()` raises `RuntimeError` if `OMIM` is requested without `FGT_ALLOW_OMIM=1` | Yes (`test_req18`) |
| `src/fgt/pipeline.py` (`Triage`) | `("ORPHA",)` | Raises `ValueError` if `OMIM` is in `sources` with `allow_omim=False` | Yes (`test_req18`) |
| `src/fgt/cli.py` | `--sources ORPHA` | Requires `--allow-omim` flag whenever `OMIM` is included | Yes (`cli` smoke) |
| `Dockerfile` & `compose.yaml` | `FGT_SOURCES=ORPHA` | `FGT_ALLOW_OMIM=0` by default; non-root `fgt` user; `read_only: true` | Static verified (Docker CLI unavailable on Windows host — runtime smoke `BLOCKED`) |
| `src/fgt/multimodal.py` (`MultiModalFetalEngine`) | Matches active `kb.sources` | Validates calibration bundle `omim_free` mode compatibility and refuses legacy cumulative files (`withheld_uncalibrated`) | Yes (`test_req02`, `test_req12`) |

Active sources, KB SHA-256 hash, calibration version (`v3_exclusive_interval`), and feature scope (`human_clinical_only`) are surfaced in API responses (`/api/v1/fetal-rank-v2`, `/api/v1/pp4`, `/readyz`) and research PDF exports.

---

## 2. Concurrency, Startup Pre-Warm & Measured Latency/Memory (Requirement 19)

### Architectural Changes Applied
1. **Eliminated shared mutable state:** Replaced mutable `eng.use_fetal_prior` with a request-scoped parameter (`use_fetal_prior: bool | None`) passed through `FetalIntelligenceEngine.rank_candidates()` and `score_gene()`.
2. **Thread-safe lazy caches:** Added re-entrant locks around ontology/KB lazy caches and removed the coarse global `_LOCK` around stateless read-only scoring calls, keeping synchronization strictly on mutable rate-limiter/quota counters.
3. **Lifespan pre-warming & `/readyz`:** FastAPI `lifespan` pre-warms Stage 1 `Triage` and Stage 2 `MultiModalFetalEngine` at startup (`FGT_PREWARM_MULTIMODAL=1`), exposing `/readyz` (`200 OK` when ready, `503` if startup failed or uninitialized) alongside `/healthz`.

### Measured Windows Host Benchmark (`audit/concurrency_benchmark.json`, Python 3.11.9, 1 Worker, Synthetic Fixtures)

| Metric | Measured Value |
|---|---:|
| Cold-start + full Stage 1 & Stage 2 pre-warm | **34.102 s** |
| Worker RSS before pre-warm | **60.1 MB** |
| Worker RSS after full pre-warm (HPO + Orphanet + GenCC + PanelApp + Descartes + MGI/IMPC + gnomAD) | **493.8 MB** |
| Warm `/api/v1/pp4` latency (`n = 15`) | **p50 = 23.02 ms**, **p95 = 38.53 ms**, max = 57.90 ms |
| Warm `/api/v1/fetal-rank-v2` latency (`n = 15`, 5 genes) | **p50 = 44.27 ms**, **p95 = 52.06 ms**, max = 53.14 ms |
| Concurrent mixed-mode stress (`24` requests, `4` threads, alternating `use_fetal_prior=True/False`) | **Parity: 100% PASS**, wall = **0.622 s**, throughput = **38.56 req/s**, p50 = 103.00 ms, p95 = 108.98 ms |

### Remote LLM Quota Scope
- Remote extraction is **disabled by default** (`FGT_LLM_PROVIDER=none`, `FGT_ALLOW_REMOTE_LLM=0`).
- When explicitly opted in, daily request quotas are enforced **per worker process** in memory (`remote_quota_scope: per_worker_process`). Multi-worker deployments (`--workers N`) multiply the per-process limit by `N` unless fronted by a shared reverse-proxy or Redis rate limiter (documented in `docs/DEPLOY.md`).

---

## 3. Clinical Workflow, Privacy & Security Verification (Requirement 20)

| Control | Verification Method | Result |
|---|---|---|
| In-memory PDF/DOCX/TXT extraction (no disk persistence) | `tests/test_workflow_and_privacy.py::test_req20_privacy_no_temp_files_and_no_phi_in_logs` + `tests/test_web.py::test_extract_text_formats` | **PASS** — zero temp files created |
| No clinical report payloads in application logs | Sentinel string asserted absent across `caplog` at `DEBUG` level | **PASS** |
| Upload validation (oversize >10 MB, unsupported `.exe`/`.doc`/`.rtf`, corrupt PDF/DOCX -> HTTP 422) | `test_req20_upload_validation_oversized_unsupported_malformed` + `test_extract_text_rejects_bad_files` | **PASS** |
| Security headers (CSP, `X-Content-Type-Options`, `Referrer-Policy`, no inline scripts) | `tests/test_web.py::test_ui_and_security_headers` | **PASS** |
| Remote LLM opt-in + OpenRouter zero-data-retention header | `test_remote_llm_needs_opt_in`, `test_report_is_sent_only_when_agreed`, `test_openrouter_calls_ask_for_no_retention` | **PASS** |
| Early GA absence gating (e.g., corpus callosum at 12w not penalized) | `test_req20_ga_visibility_and_missing_or_unknown_hpo_handling` + `test_omim_free_engine_ranking_and_ga_visibility` | **PASS** |
| Non-root, read-only container (`Dockerfile`, `compose.yaml`) | Static inspection verified (`USER fgt`, `read_only: true`, `tmpfs: /tmp`) | **Runtime Docker build/smoke test `BLOCKED`** (Docker CLI not installed on this Windows host) |
| Zero-PHI disclaimer | Explicitly **never advertised as "zero-PHI" by assumption** — rare HPO + GA + candidate-gene combinations are treated as potentially re-identifying (`docs/SHADOW_STUDY_PROTOCOL.md`). | **VERIFIED** |
