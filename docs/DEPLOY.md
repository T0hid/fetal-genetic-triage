# Deploying the web app

Not validated on patient data and not registered as a medical device. These notes cover running it for demos and pilot evaluation, not clinical service.

## Update the live site

1. Get the new version: `cd` to the project folder, then `git pull origin main`.
2. Restart: `sudo systemctl restart fetal_triage`.
3. Reload the page in the browser.

## Turn on VCF analysis

Do this once. It needs a 64-bit Linux server, the web app running as a systemd service, and 40 GB of free disk.

1. Update the project folder (step 1 above).
2. Run `bash scripts/setup_vcf.sh` as your normal user. It installs VEP, downloads the GRCh37 reference data and ClinVar, tests them, and restarts the service. If the connection drops, run it again. If VCF analysis is already set up, run it once more: earlier versions of the script did not turn ClinVar on.
3. Open the site and choose VCF analysis.

To require a code before uploads, put it in front of the command: `FGT_VCF_ACCESS_CODE=your-code bash scripts/setup_vcf.sh`. Without one, anyone who can open the site can upload.

To turn it off, delete `/etc/systemd/system/fetal_triage.service.d/vcf.conf`, then run `sudo systemctl daemon-reload` and `sudo systemctl restart fetal_triage`.

## 1. What runs

One container (or one Python process) serves both the API and the UI on port 8000:

| Path | What it does |
|---|---|
| `/` | Clinician UI (static HTML, CSS, JS, self-hosted fonts; no third-party scripts) |
| `POST /api/triage` | Report text in, HPO findings + likelihood + suggested test + phenopacket out |
| `POST /api/case-file` | Confirmed findings in, locked case file out for the VCF analysis |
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
| `FGT_VCF_UPLOAD` | unset | `1` turns on VCF analysis on the website. It also needs the reference and VEP settings below. |
| `FGT_VCF_ACCESS_CODE` | unset | Code a visitor must enter before uploading. Empty lets anyone who can open the site upload. |
| `FGT_VCF_MAX_MB` | `95` | Largest VCF upload. Cloudflare may refuse larger requests on some plans, so check yours before raising it. |
| `FGT_VCF_WORK_DIR` | system temp folder | Private folder for uploads and results while they exist. |
| `FGT_GENOME_BUILD`, `FGT_REFERENCE_FASTA` | unset | `GRCh37` or `GRCh38`, and the matching FASTA with its `.fai` index. Needed for VCF analysis. |
| `FGT_VEP_COMMAND`, `FGT_VEP_CACHE`, `FGT_VEP_CACHE_VERSION`, `FGT_VEP_FORKS` | `vep`, unset, unset, `1` | Local Ensembl VEP and its offline cache. The Docker image does not include VEP. |
| `FGT_CLINVAR_VCF` | unset | Indexed ClinVar VCF for the same build. `scripts/setup_vcf.sh` sets it. Without it, a known disease-causing variant gets no special treatment. To take a newer release, delete `fgt-vcf-data/clinvar` and run the script again. |
| `FGT_HOST`, `FGT_PORT` | `127.0.0.1`, `8000` | `0.0.0.0` inside the container. |

The page footer always shows the reading mode: "Reports are read on this server only", the local model name, or "Rules on this server, AI reading optional" when a remote endpoint is allowed. In that last mode a report is sent only when the user ticks AI reading for it. The API behaves the same way: without `"allow_remote": true` the text stays on the server.

## 4. Adding a local LLM

Rules alone found 36% of findings in published case reports (38% after the changes of December 2026); rules plus two LLMs found 60% (test split, `docs/accuracy_improvements.md`). For real reports the models must run locally:

1. Uncomment the `ollama` service and the two `FGT_LLM_*` lines in `compose.yaml`.
2. `docker compose up -d`, then pull the models you have checked the licence for (see the Models table in `SOURCES.md`).
3. Set `FGT_LLM_MODELS` to the names Ollama reports.

The pair tested in November 2026 was Gemma 4 31B + Gemma 3 27B through OpenRouter. Local quantised builds have not been tested and may score differently. MedGemma 2 26B (December 2026) is a newer medical model with open weights and has not been tested here either. Score a model with `validation/compare_readers.py` before relying on it.

## 5. Optional AI reading through a hosted API (OpenRouter)

Report text then leaves the server for each report the user agrees to. Check that your ethics approval and hospital rules allow this before real reports are used. Requests ask OpenRouter for providers that neither store nor train on the text (`zdr`, `data_collection: deny`). In your OpenRouter privacy settings also choose "ZDR only": without it, a request may still go to a provider that keeps text for abuse checks (https://openrouter.ai/docs/guides/features/zdr).

Keep the key in a file only root can read, never in the project folder:

```bash
sudo install -m 600 /dev/null /etc/fetal_triage.env
sudo nano /etc/fetal_triage.env
```

```
FGT_LLM_URL=https://openrouter.ai/api/v1
FGT_LLM_MODELS=anthropic/claude-sonnet-5.6,moonshotai/kimi-k3.1-pro
FGT_ALLOW_REMOTE_LLM=1
FGT_REMOTE_DAILY_LIMIT=50
FGT_LLM_API_KEY=paste-the-key-here
```

```bash
sudo mkdir -p /etc/systemd/system/fetal_triage.service.d
printf '[Service]\nEnvironmentFile=/etc/fetal_triage.env\n' | sudo tee /etc/systemd/system/fetal_triage.service.d/ai.conf
sudo systemctl daemon-reload && sudo systemctl restart fetal_triage
```

### Which models

The pair above was chosen on 26 December 2026 from what others have published, and has not been scored on our reports. Both have providers that store nothing. In a preprint that mapped clinical text to HPO terms with retrieval, as this tool does, an earlier Claude Sonnet scored 0.78 and the best model, GPT-5.1, 0.81 (doi:10.64898/2026.05.23.26353963). Newer GPT and Gemini models were left out because their providers may keep text for abuse checks. Two different makers are used so that both models are less likely to make the same mistake. The choice was made by Claude, which is made by the same company as the first model, so check it:

```bash
export FGT_LLM_API_KEY=...        # your own key, only in this window
python validation/compare_readers.py tune readers.json
python validation/compare_readers.py test readers.json readers_test.json
```

The first command scores every pair on 15 published reports and names the best. The second scores that one, once, on 31 others. The reference labels were written by Claude and need a clinician's correction first (`validation/label_review.py`), or a Claude model may look better than it is.

To turn it off, delete `ai.conf`, then run the last line again. Set a spending limit on the key as well: the page has no sign-in, so anyone who can open it can use it.

## 6. Shared demo server (for example the PoC Fund panel)

Only with synthetic or published reports. Before putting it on a network:

- Put it behind a reverse proxy with HTTPS and sign-in (for example a university SSO proxy). The app has no user accounts of its own.
- Any public deployment is a decision for the project lead and USyd, not a default.

## 7. Privacy and security model

- Report text, uploaded files and patient details (name, date of birth, scan date, clinician) are held in memory for the length of one request. It is not written to disk, not logged (uvicorn access log is off), and API responses are sent with `Cache-Control: no-store`.
- The page and its scripts and styles are sent with `Cache-Control: no-cache`, and `index.html` links them with `?v=<content hash>`, so a new deploy shows at once without a hard reload (also through Cloudflare, which keys its cache on the query string).
- VCF analysis is the exception, because annotation needs files. Uploads and the pasted report go into a folder only the service user can read, and are deleted when the run ends. The result is deleted after 2 hours or when the user deletes it. Each analysis is reachable only through its random id. Uploads that are never run are deleted after 2 hours.
- The case file is made on the server, returned at once and not kept. It holds no name or date of birth, but it holds the words quoted from the report for each finding, so check them for names before sharing it.
- Exports (phenopacket, TSV, JSON) are generated in the browser and saved by the user.
- The page sets a strict Content Security Policy (`default-src 'self'`), so it cannot load or send anything to other sites. The only outbound call the server makes is to the configured LLM endpoint.
- Patient details go only into the on-screen report and the PDF. They are not in the JSON, TSV or Phenopacket exports (the Phenopacket uses the case reference as its id).
- Uploaded files are parsed in memory (pypdf for PDF, the standard library for .docx) and discarded.
- Not done yet: authentication, audit logging, penetration test, TGA/IEC 62304 processes. All are needed before any clinical pilot.

## 8. Attribution

Every result and the page footer show the HPO acknowledgement and the Orphanet credit required by their licences. Do not remove them in derived deployments.
