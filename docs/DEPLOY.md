# Deploying the web app

Not validated on patient data and not registered as a medical device. These notes cover running it for demos and pilot evaluation, not clinical service.

## 1. What runs

One container (or one Python process) serves both the API and the UI on port 8000:

| Path | What it does |
|---|---|
| `/` | Clinician UI (static HTML, CSS, JS, self-hosted fonts; no third-party scripts) |
| `POST /api/triage` | Report text in, HPO findings + likelihood + suggested test + phenopacket out |
| `POST /api/rescore` | Clinician-edited HPO list in, new score out (no extraction step) |
| `GET /api/hpo/search?q=` | HPO term search for adding terms |
| `POST /api/extract-text?filename=` | Raw .pdf, .docx or .txt bytes in, plain text out (no OCR; 10 MB limit) |
| `POST /api/report.pdf` | Findings + patient details in, PDF report out (rescored on the server so numbers match) |
| `GET /api/config` | Mode, data versions, attribution |
| `GET /healthz` | Liveness |
| `/api/docs` | OpenAPI docs |

The knowledge base (HPO release 2026-09-01 by default, ORPHA and OMIM rows, plus Orphanet prevalence) is downloaded at image build time. The running container needs no internet access in rules-only mode.

## 2. Run locally (recommended for any real report)

```bash
docker compose up --build        # http://localhost:8000
```

`compose.yaml` binds to `127.0.0.1` only, runs read-only as a non-root user, and drops privilege escalation. Pin a different HPO release with `docker build --build-arg HPO_RELEASE=v2026-09-01 .`

Without Docker: `pip install -e ".[web]" && python scripts/fetch_data.py && fgt-web`.

Python 3.11 or newer is required (`requires-python` in pyproject.toml). The test suite includes a check that every file compiles on 3.11, and CI runs the tests on 3.11 and 3.12.

### Updating a server from a release zip

Release zips have no top folder: the files sit at the root of the zip. Unzip straight into the app folder and restart:

```bash
cd "/path/to/fetal genetic triage"
unzip -o /path/to/fetal-genetic-triage-<commit>.zip
pip install -e ".[web]"          # only needed when dependencies changed
sudo systemctl restart fetal_triage
```

## 3. Configuration (environment variables only)

| Variable | Default | Meaning |
|---|---|---|
| `FGT_SOURCES` | `ORPHA` | Disease annotation sources. `ORPHA` (OMIM-free) is the default everywhere. Enabling `OMIM` requires both `FGT_SOURCES=ORPHA,OMIM` and `FGT_ALLOW_OMIM=1`. |
| `FGT_ALLOW_OMIM` | unset | Must be `1` to authorize loading OMIM-keyed rows (requires appropriate OMIM licence). |
| `FGT_JURISDICTION` | `neutral` | Pathway module: `neutral`, `au_msac1793`, `uk_nhs_r21`, or `us_smfm_acmg`. |
| `FGT_PREWARM_MULTIMODAL` | `1` | Pre-warms Stage 2 multimodal engine during FastAPI lifespan (`GET /readyz`). |
| `FGT_LLM_URL` | unset | OpenAI-compatible endpoint, e.g. `http://ollama:11434/v1`. Unset means rules only. |
| `FGT_LLM_MODELS` | unset | Comma-separated. Two models give the validated hybrid (an LLM finding is kept only when both agree; rule findings are added). |
| `FGT_LLM_API_KEY` | unset | Only if the endpoint needs a key. Read from the environment, never logged, never returned by the API. |
| `FGT_ALLOW_REMOTE_LLM` | unset | Must be `1` to use an LLM endpoint outside this machine or private network. Without it the app refuses to start, because report text would leave the machine. |
| `FGT_REMOTE_DAILY_LIMIT` | `100` | Most reports a day sent to a remote LLM, per server process (two workers = twice this). After that, reports are read with rules. |
| `FGT_PHENOTYPE_SHIFT` | `on` | `off` shows the published group yield alone, without the phenotype score. |
| `FGT_MAX_REPORT_CHARS` | `20000` | Request size limit. |
| `FGT_CASE_DIR` | unset | Folder with VCF case manifests (`*.json`). Unset, the VCF case workflow is off in the web app. There is no login, so anyone who can reach the server can run and read these cases. |
| `FGT_GENOME_BUILD`, `FGT_REFERENCE_FASTA` | unset | `GRCh37` or `GRCh38`, and the matching FASTA with its `.fai` index. Needed for VCF cases. |
| `FGT_VEP_COMMAND`, `FGT_VEP_CACHE`, `FGT_VEP_CACHE_VERSION`, `FGT_VEP_FORKS` | `vep`, unset, unset, `1` | Local Ensembl VEP and its offline cache. The Docker image does not include VEP. |
| `FGT_CLINVAR_VCF` | unset | Optional indexed ClinVar VCF for the same build. |
| `FGT_HOST`, `FGT_PORT` | `127.0.0.1`, `8000` | `0.0.0.0` inside the container. |

The header of the UI always shows the mode: "Rules only", "local model", or "Rules on this server · AI reading optional" when a remote endpoint is allowed. In that last mode a report is sent only when the user ticks AI reading for it. The API behaves the same way: without `"allow_remote": true` the text stays on the server.

## 4. Adding a local LLM

Rules alone found 36% of findings in published case reports; rules plus two LLMs found 60% (test split, `docs/accuracy_improvements.md`). For real reports the models must run locally:

1. Uncomment the `ollama` service and the two `FGT_LLM_*` lines in `compose.yaml`.
2. `docker compose up -d`, then pull the models you have checked the licence for (see the Models table in `SOURCES.md`).
3. Set `FGT_LLM_MODELS` to the names Ollama reports.

The validated pair was Gemma 4 31B + Gemma 3 27B through OpenRouter. Local quantised builds have not been tested and may score differently; rerun extraction evaluation on the tune split before relying on them.

## 5. Optional AI reading through a hosted API (OpenRouter)

Report text then leaves the server for each report the user agrees to. Check that your ethics approval and hospital rules allow this before real reports are used. Requests ask OpenRouter for providers that neither store nor train on the text (`zdr`, `data_collection: deny`).

Keep the key in a file only root can read, never in the project folder:

```bash
sudo install -m 600 /dev/null /etc/fetal_triage.env
sudo nano /etc/fetal_triage.env
```

```
FGT_LLM_URL=https://openrouter.ai/api/v1
FGT_LLM_MODELS=google/gemma-4-31b-it,google/gemma-3-27b-it
FGT_ALLOW_REMOTE_LLM=1
FGT_REMOTE_DAILY_LIMIT=50
FGT_LLM_API_KEY=paste-the-key-here
```

```bash
sudo mkdir -p /etc/systemd/system/fetal_triage.service.d
printf '[Service]\nEnvironmentFile=/etc/fetal_triage.env\n' | sudo tee /etc/systemd/system/fetal_triage.service.d/ai.conf
sudo systemctl daemon-reload && sudo systemctl restart fetal_triage
```

To turn it off, delete `ai.conf`, then run the last line again. Set a spending limit on the key as well: the page has no sign-in, so anyone who can open it can use it.

## 6. Shared demo server (for example the PoC Fund panel)

Only with synthetic or published reports. Before putting it on a network:

- Put it behind a reverse proxy with HTTPS and sign-in (for example a university SSO proxy). The app has no user accounts of its own.
- Leave the "Not for clinical use" banner in place; it is part of the page, not a setting.
- Any public deployment is a decision for the project lead and USyd, not a default.

## 7. Privacy and security model

- Report text, uploaded files and patient details (name, date of birth, scan date, clinician) are held in memory for the length of one request. It is not written to disk, not logged (uvicorn access log is off), and API responses are sent with `Cache-Control: no-store`.
- The page and its scripts and styles are sent with `Cache-Control: no-cache`, and `index.html` links them with `?v=<content hash>`, so a new deploy shows at once without a hard reload (also through Cloudflare, which keys its cache on the query string).
- Exports (phenopacket, TSV, JSON) are generated in the browser and saved by the user.
- The page sets a strict Content Security Policy (`default-src 'self'`), so it cannot load or send anything to other sites. The only outbound call the server makes is to the configured LLM endpoint.
- Patient details go only into the on-screen report and the PDF. They are not in the JSON, TSV or Phenopacket exports (the Phenopacket uses the case reference as its id).
- Uploaded files are parsed in memory (pypdf for PDF, the standard library for .docx) and discarded.
- Not done yet: authentication, audit logging, penetration test, TGA/IEC 62304 processes. All are needed before any clinical pilot.

## 8. Attribution

Every result and the page footer show the HPO acknowledgement and the Orphanet credit required by their licences. Do not remove them in derived deployments.
