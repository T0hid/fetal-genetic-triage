# Software, Dataset, and Model Licensing Inventory (Requirement 24)

- **Audit Date:** 2026-12-26
- **Disclaimer:** Technical inventory only — **NOT legal advice.** Institutional IP/legal review (e.g., University of Sydney / UNSW IP offices) is required before public data redistribution or commercial licensing.

## 1. Repository Code License Status — **BLOCKED PENDING OWNER DECISION**
- The repository currently has **no `LICENSE` file** (`license: null` on GitHub at commit `039f986`).
- Public GitHub visibility does **not** grant reuse rights. Per Requirement 24, a `LICENSE` file was **NOT** unilaterally added without owner authorization.
- **Prepared Owner Options (choose one and commit `LICENSE`):**
  1. **MIT or Apache-2.0** — permissive open-source academic & commercial reuse (Apache-2.0 adds explicit patent grant).
  2. **GPL-3.0 / AGPL-3.0** — copyleft open-source (requires derivative/networked services to share source).
  3. **Custom Non-Commercial Academic Research License** — restricts commercial deployment pending institutional licensing (if university IP commercialization is planned).

## 2. Software Dependency Licenses (from `pyproject.toml` & `requirements-lock.txt`)

| Package | Version (Lock) | License | Runtime Scope |
|---|---|---|---|
| Python | 3.11.9 | PSF License | Core runtime |
| `numpy` | 2.4.6 | BSD-3-Clause | Core numerical engine |
| `fastapi` | 0.165.0 | MIT | Web API (`[web]`) |
| `uvicorn` | 0.54.0 | BSD-3-Clause | ASGI server (`[web]`) |
| `starlette` | 1.10.0 | BSD-3-Clause | Web framework (`[web]`) |
| `pydantic` / `pydantic_core` | 2.14.4 / 2.50.5 | MIT | Schema validation (`[web]`) |
| `reportlab` | 5.1.0 | BSD | PDF generation (`[web]`) |
| `pypdf` | 7.1.1 | BSD-3-Clause | In-memory PDF text extraction (`[web]`) |
| `pytest` / `httpx` | 9.2.0 / 0.28.1 | MIT / BSD-3-Clause | Test suite (`[dev]`) |
| Newsreader font | 5.3.0 | SIL OFL 1.1 | Web & PDF typography |
| IBM Plex Sans, IBM Plex Mono fonts | 6.0.1 | SIL OFL 1.1 | Web typography |
| Schibsted Grotesk, Martian Mono fonts | 5.3.0 | SIL OFL 1.1 | PDF typography |

## 3. Dataset & External Atlas Licenses (Separately Tracked)

| Dataset / File | Size | License / Terms | OMIM-Free Standalone? | Redistribution / Commercial Caveat |
|---|---:|---|---|---|
| HPO (`hp.obo`, `phenotype.hpoa`, `genes_to_disease.txt`, v2026-09-01) | 48.2 MB | HPO Custom License (no file alteration; mandatory attribution & version) | Yes (ORPHA rows only) | Commercial use not explicitly stated; confirm with HPO. **OMIM-keyed rows in `phenotype.hpoa` are OFF by default** (`FGT_ALLOW_OMIM=1` required) — OMIM redistribution requires OMIM license! |
| Orphanet (`en_product6.xml`, `en_product9_ages.xml`, `en_product9_prev.xml`) | 45.7 MB | CC BY 4.0 (INSERM) | Yes | Allowed with mandatory attribution & modification notice |
| GenCC (`gencc_submissions.tsv`) | 27.5 MB | CC0 1.0 / Open Access | Yes | Verify attribution per GenCC terms |
| PanelApp AU (3763) & UK R21 (478) | 4.5 MB | Open Government Licence v3.0 / CC BY 4.0 | Yes | Allowed with attribution |
| Descartes Fetal scRNA (`descartes_fetal_organs.json`, derived from GSE156793, Cao et al. *Science* 2020) | 43.2 MB | Public GEO dataset (NIH/GEO) | Yes | Cite Cao et al. (`10.1126/science.aba7721`); confirm derived redistribution terms |
| MGI / IMPC (`impc_mgi_embryo.json`) | 3.0 MB | MGI/IMPC open public data (CC BY 4.0 for IMPC) | Yes | Cite MGI & IMPC |
| gnomAD v4.1 Constraint (`gnomad_v4_constraint.json`) | 1.4 MB | ODbL / CC0 (Broad Institute gnomAD v4.1) | Yes | Allowed with gnomAD citation |
| Optional Zhang et al. Embryonic Limb Atlas (NOT bundled) | — | CC-BY article (`10.1038/s41586-023-06806-x`) / HCA open data (E-MTAB-8813) | Optional (off by default) | Must verify Cellgeni/E-MTAB-8813 terms prior to bundling |
| Curated Fetal Cohort KB (`fetal_cohort_kb.json`) | 0.17 MB | Derived aggregate counts from 6 published studies with DOIs | Yes | Aggregate factual counts with DOI citations; verify institutional IP ownership |
| **Total tracked in `data/`** | **~174 MB** | — | — | Use `scripts/package_data_bundle.py` for release packaging |
