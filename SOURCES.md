# Sources and licences

Log of every external input. Checked 20 Nov 2026. Not legal advice: USyd's IP team should confirm before commercial use.

## Data used at runtime

| Source | What we use | Where from | Licence | Commercial use | Attribution |
|---|---|---|---|---|---|
| Human Phenotype Ontology, release 2026-09-01 | `hp.obo` (ontology), `phenotype.hpoa` (disease annotations), `genes_to_disease.txt` | GitHub releases of obophenotype/human-phenotype-ontology | HPO licence, https://human-phenotype-ontology.github.io/license.html (custom; files must not be altered; products must state use of HPO with version) | Not explicitly addressed; confirm with HPO | Printed with every result; cite Köhler et al., doi:10.1093/nar/gkt1026 |
| Orphanet annotations (ORPHA rows of `phenotype.hpoa`; ORPHA gene links in `genes_to_disease.txt`, from Orphadata product 6) | Disease phenotypes with frequencies, disease genes | Distributed inside the HPO release | CC BY 4.0 (Orphadata Science; https://sciences.orphadata.com/faq/ and the Orphanet/Orphadata_aggregated GitHub README) | Yes, with credit | "Orphadata Science: Free access data from Orphanet. © INSERM 1999. Available on https://sciences.orphadata.com/. Data version [date]"; say it was modified; AI tools should state Orphanet is not responsible for outputs. Printed with every result. |
| OMIM-keyed rows of `phenotype.hpoa` (optional, `--sources ORPHA,OMIM`) | HPO-curated phenotype annotations that use OMIM disease IDs | HPO release | HPO licence; whether OMIM terms also apply to rows keyed by OMIM IDs is unclear | Unclear | Off by default. Ask HPO and USyd before enabling in a product. No OMIM files are downloaded. |
| Orphanet prevalence, `en_product9_prev.xml` (optional) | Disease prevalence for the prior | https://www.orphadata.com/data/xml/en_product9_prev.xml | CC BY 4.0 | Yes, with credit | As above. Downloaded 2026-11-20; sha256 in data/manifest.json. Used in the reported runs. |
| Orphanet ages of onset, `en_product9_ages.xml` | Antenatal or neonatal onset, for the optional onset weighting of the prior; type of inheritance for the referral packet | https://www.orphadata.com/data/xml/en_product9_ages.xml | CC BY 4.0 | Yes, with credit | As above. Downloaded 2026-11-20. |
| Orphanet gene associations, `en_product6.xml` | Which diseases have an Orphanet-assessed causal gene (tested as a prior factor; no gain, so factor 1) | https://www.orphadata.com/data/xml/en_product6.xml | CC BY 4.0 | Yes, with credit | As above. Downloaded 2026-11-20. |
| Mellis et al. 2022, Prenat Diagn 42(6):662-685, Table 3 | 13 group yields with 95% CIs, overall and selected/unselected yields | doi:10.1002/pd.6115, PMC9325531 | Article © the authors; we use published numbers with citation | Facts with citation | Cited in code and outputs |

## Data used only for validation

| Source | Use | Licence |
|---|---|---|
| phenopacket-store (monarch-initiative), shallow clone | Test 2: 249 published cases with prenatal-onset findings and a causal gene | BSD-3-Clause (repository LICENSE) |
| Synthetic reports in `validation/` | Extraction test | Written for this project |
| `validation/published_cases.json`: short verbatim imaging excerpts from 5 open-access case reports (doi:10.3389/fgene.2022.924573, 10.1002/ccr3.8691, 10.1002/mgg3.1054, 10.3389/fgene.2020.608196, 10.3389/fgene.2022.821226) | Extraction test; gold HPO labels by this project | CC BY per Frontiers and Wiley open-access policy; not confirmed in each article's licence statement. Cited per case. |
| `validation/published_tune.json` (15 cases) and `validation/published_test.json` (31 cases, includes the 5 above): short verbatim imaging excerpts from open-access case reports found through PubMed Central, each with DOI, PMCID and licence in the file | Extraction tuning (tune) and one final held-out report (test, frozen by sha256 in `published_test.sha256`); gold HPO labels written for this project by Claude, not by a clinician | Open access via PMC. For 41 of 46 the exact licence (CC BY or other) was not confirmed in each article; this is recorded per entry. Short excerpts for research evaluation only; check each licence before redistribution |
| Genome in a Bottle family exomes and genomes, HG002 to HG007, GRCh37 (Zook et al. 2016, doi:10.1038/sdata.2016.25) | Healthy families for the variant pattern counts and the simulated cases. Only counts are kept here | Public data from NIST; confirm the terms before commercial use |
| 1000 Genomes high-coverage trios, NA12878 and NA19240 with parents, GRCh37 (`technical/working/20140625_high_coverage_trios_broad`, https://1000genomes.s3.amazonaws.com) | As above | Public data from the 1000 Genomes Project; confirm the terms before commercial use |
| ClinVar VCF, GRCh37, release 2026-12-21 (NCBI) | Known pathogenic variants for the simulated cases. Not kept here | Public domain; NCBI asks for credit |
| `inputs_manual/external_cases.csv`, https://github.com/huulocmedvnu/prenatal-hpo-ranking (Tran and Tran, doi:10.1002/pd.70335) | Later cohorts for testing. Not kept here | CC BY 4.0 for the data |
| Published diagnostic-yield studies used to justify curated rules: Mone et al. 2023 doi:10.1016/j.ajog.2022.09.045; Pauta et al. 2023 doi:10.1002/pd.6339; Reilly et al. 2024 doi:10.1002/pd.6581; Blayney et al. 2024 doi:10.1002/pd.6466 | Numbers cited in `resources/nonspecific_findings.json`, README and docs | Facts with citation |

Added on 31 December 2026: Zeng 2025 doi:10.1186/s40246-025-00745-6 (exome in soft markers and short femur); SMFM Consult 57, 2021 doi:10.1016/j.ajog.2021.06.079 (soft marker list; abstract only); Karaman 2021 doi:10.26650/IUITFD.2020.0071 (holoprosencephaly); Nitzsche 2021 doi:10.1038/s41598-021-88245-0 (omphalocele); Meng 2022 doi:10.1186/s12884-022-04401-y and Wu 2022 doi:10.3389/fped.2022.918130 (duodenal atresia). Published counts only. `scripts/setup_vcf.sh` also downloads the current ClinVar VCF for GRCh37 (NCBI, public domain) to the server.

Added in December 2026: Fu 2026 doi:10.1186/s40246-026-01022-w (yield of isolated mild brain findings); Brumfield 1996 doi:10.1016/s0029-7844(96)00358-4 (second-trimester cystic hygroma); fetal finding counts from So 2021 doi:10.1002/pd.5998, Lamouroux 2022 doi:10.1002/pd.6133 and Yu 2022 doi:10.1002/pd.6213. Only counts were taken, from the abstracts.

## Curated by this project

All files in `src/fgt/resources/` were written for this project and refer to HPO terms by label: report lexicon, organ-group mapping, fetal-visible subtrees, low-yield patterns, fetal-to-postnatal term bridges, typical Mellis-group profiles, test-pathway evidence (`test_pathway_evidence.json`: every number carries the DOI of the paper it was read from, listed in `docs/test_pathway.md`). None come from UNSW work. They need clinical review.

## Methods referenced (ideas only, no code reused)

- LIRICAL-style phenotype likelihood ratios: Robinson et al., Am J Hum Genet 2020, doi:10.1016/j.ajhg.2020.06.021
- NegEx negation triggers: Chapman et al., J Biomed Inform 2001, doi:10.1006/jbin.2001.1029
- Dictionary matching combined with a learned model raises recall: PhenoTagger, Luo et al., Bioinformatics 2021, doi:10.1093/bioinformatics/btab019; dictionary NLP plus LLM refinement, doi:10.1186/s12911-024-02698-7
- LLM chooses among retrieved HPO terms instead of writing IDs: RAG-HPO, Garcia et al., Genome Med 2025, doi:10.1186/s13073-025-01521-w
- GA4GH Phenopacket schema v2 for export: Jacobsen et al., Nat Biotechnol 2022, doi:10.1038/s41587-022-01357-4

## Software

| Package | Licence | Use |
|---|---|---|
| Python standard library | PSF | everything |
| numpy | BSD-3-Clause | calibration, statistics |
| pytest (dev) | MIT | tests |
| fastapi 0.165 (optional, `[web]`) | MIT (package metadata) | web API |
| uvicorn 0.54 (optional, `[web]`) | BSD-3-Clause (package metadata) | web server |
| starlette 1.10, pydantic 2.14 (installed with fastapi) | BSD-3-Clause, MIT (package metadata) | web framework, request validation |
| reportlab 5.1 (optional, `[web]`) | BSD (ReportLab open-source licence, package metadata) | PDF report |
| pysam 0.22 or later (optional, `[case]`) | MIT (package metadata) | reading VCF, BCF and FASTA |
| Ensembl VEP 115 (optional, installed separately, not bundled) | Apache 2.0 (Ensembl) | offline variant annotation; its cache supplies gnomAD v4.1, 1000 Genomes, SIFT and PolyPhen values under their own terms |
| pypdf 7.1 (optional, `[web]`) | BSD-3-Clause (package metadata) | reading text from uploaded PDF reports |
| httpx (dev) | BSD-3-Clause | API tests |
| fontTools (used once by the developer, not shipped or installed) | MIT | converting the static WOFF2 font files below to TTF for the PDF; no glyph changes |
| python:3.12-slim Docker base image | Python: PSF; Debian packages under their own licences | container runtime |

Streamlit was removed on 2026-11-21 when the web app replaced the demo page.

## Web assets

| Asset | Licence | Where from | Use |
|---|---|---|---|
| Newsreader (Production Type), variable, Latin subset, roman and italic (`newsreader-latin-opsz-*.woff2`) | SIL Open Font License 1.1 (`fonts/OFL-newsreader.txt`) | npm @fontsource-variable/newsreader 5.3.0, downloaded 2026-11-21 | Headings and key numbers |
| IBM Plex Sans (IBM), variable, Latin subset (`ibm-plex-sans-latin-wght-normal.woff2`) | SIL Open Font License 1.1 (`fonts/OFL-ibm-plex.txt`) | npm @fontsource-variable/ibm-plex-sans 6.0.1, downloaded 2026-12-30 | Interface and body text |
| IBM Plex Mono (IBM), 400 and 600, Latin subset (`ibm-plex-mono-latin-*.woff2`) | SIL Open Font License 1.1 (`fonts/OFL-ibm-plex.txt`) | npm @fontsource/ibm-plex-mono 6.0.1, downloaded 2026-12-30 | Codes only (HPO, ORPHA, genes) |
| Newsreader 400, 500, 400 italic; Schibsted Grotesk 400, 500, 600; Martian Mono 400 as static TTF (`src/fgt/web/pdf_fonts/`) | SIL Open Font License 1.1 (`pdf_fonts/OFL-*.txt`); no Reserved Font Name declared | Static WOFF2 files from npm @fontsource/newsreader, @fontsource/schibsted-grotesk, @fontsource/martian-mono 5.3.0, converted to TTF on 2026-11-21 | Fonts embedded in the PDF report |
| UI code (HTML, CSS, JS), logo mark (ultrasound sector with one finding), icons, colour palette | Written for this project; no template used | | No third-party JS or CSS. Since 2026-12-30 the layout follows GSP Severity Studio and the colours follow algorome.com. |

## Models (optional, not bundled)

| Model | Terms | Notes |
|---|---|---|
| MedGemma 27B text-only | Health AI Developer Foundations Terms of Use, https://developers.google.com/health-ai-developer-foundations/terms | Commercial use allowed per HAI-DEF FAQ; pass-through of use restrictions; no use that makes Google a device manufacturer |
| Gemma 3 27B IT (tested via OpenRouter as MedGemma stand-in) | Gemma Terms of Use, https://ai.google.dev/gemma/terms | Confirm terms before any product use |
| Qwen3 32B, Qwen3 30B-A3B Instruct 2507 (tested via OpenRouter) | Apache 2.0 per Qwen model cards (confirm at download) | |
| Gemma 4 31B IT (tested via OpenRouter; part of the default hybrid) | Confirm the licence on the model card at download; I have not checked it | |
| Qwen3 235B A22B Instruct 2507 (tested via OpenRouter) | Apache 2.0 per Qwen model card (confirm at download) | |
| Claude Sonnet 5.6 (hosted, through OpenRouter) | Anthropic commercial terms and OpenRouter terms; confirm before product use | Suggested first reader since 26 Dec 2026. Not yet scored on our reports. No weights to run locally |
| Kimi K3.1 Pro (hosted, through OpenRouter; open weights) | Confirm the licence on the model card at download; I have not checked it | Suggested second reader since 26 Dec 2026. Not yet scored on our reports |
| Qwen (e.g. Qwen3.8-27B) | Reported Apache 2.0 (eWeek, 17 Aug 2026); confirm on the model card at download | Avoid Qwen3.8-Max (custom licence) |

## Guideline checked for the test order

- RANZCOG. Screening and diagnosis of fetal structural anomalies and chromosome conditions (C-Obs 35). Clinical Guideline v3.0, approved October 2024. https://ranzcog.edu.au (PDF supplied by the project lead; not redistributed here). Page-by-page alignment in `docs/test_pathway.md`.
- MSAC Application 1793, Diagnostic genomic testing for fetal anomalies. Ratified PICO Confirmation, April 2025 PASC meeting (draft, not decided). https://www.msac.gov.au/sites/default/files/2025-06/1793_final_pico_confirmation.pdf (PDF supplied by the project lead). Used for the funding check and the funded genome pathway; see `docs/test_pathway.md`.
