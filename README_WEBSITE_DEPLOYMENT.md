# Fetal Genetic Triage + FetalPP4 v2 — Research Deployment Guide

> **RESEARCH USE ONLY — NOT CLINICALLY VALIDATED.** Automatic clinical VUS upgrades are suppressed across all endpoints and exports. See `README.md` and `docs/DEPLOY.md`.

- Default data source: `FGT_SOURCES=ORPHA` (OMIM-free standalone). Enabling `OMIM` requires explicit `FGT_ALLOW_OMIM=1`.
- Default jurisdiction module: `FGT_JURISDICTION=neutral` (`au_msac1793`, `uk_nhs_r21`, `us_smfm_acmg` available via explicit selection).
- Quick start:
  ```bash
  pip install -e ".[web]"
  python scripts/verify_data_bundle.py
  uvicorn fgt.web.app:app --host 127.0.0.1 --port 8000
  ```
- Health & Readiness: `GET /healthz`, `GET /readyz`, `GET /api/config`.
