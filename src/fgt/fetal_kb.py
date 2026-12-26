"""OMIM-free prenatal knowledge base: GenCC, PanelApp Fetal Anomalies, and curated fetal cohorts.

All runtime sources in this module are open-access / commercial-friendly (no OMIM redistribution):
- GenCC (https://thegencc.org) — open-access gene-disease validity & inheritance assertions.
- PanelApp Australia (panel 3763) & PanelApp UK R21 (panel 478) — diagnostic fetal anomaly gene panels.
- Curated Fetal Cohort KB — structured prenatal diagnostic counts with explicit study & DOI provenance.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from .extract.rules import RuleExtractor, parse_ga
from .kb import DEFAULT_DATA, KB

# Study-level curation & holdout policy (strictly disjoint studies -> zero leakage).
EXCLUDED_STUDIES = {
    "Byrne 2023": "Combines prenatal and postmortem findings in one column without separating them.",
    "Albert 2026": "Postnatal diagnoses of nondiagnostic prenatal exome (n=3).",
    "Normand 2018": "Per-case phenotypes published for only 2 diagnostic cases.",
}

# Frozen external holdout studies (NEVER used when building the default curated fetal_cohort_kb.json).
HOLDOUT_STUDIES = (
    "de Koning 2026",       # 34 diagnostic, author-assigned HPO IDs (zero NLP extraction bias)
    "Tran Mau-Them 2023",   # 44 diagnostic monogenic, 100% gestational age at first ultrasound
    "Drexler 2023",         # 20 diagnostic, author HPO IDs + verbatim multisystem anomalies (CNS)
    "Quinlan-Jones 2019",   # 10 diagnostic, prenatal findings separated from postmortem
)

CURATION_STUDIES = (
    "Fu 2022",
    "Jiang 2026",
    "Sparks 2020",
    "Qin 2023",
    "Lord 2019 (PAGE)",
    "Vora 2017",
)

STUDY_DOIS = {
    "Drexler 2023": "10.1016/j.gim.2023.100915",
    "Quinlan-Jones 2019": "10.1038/s41436-018-0298-8",
    "Vora 2017": "10.1038/gim.2017.33",
    "Byrne 2023": "10.1038/s41591-022-02142-1",
    "de Koning 2026": "10.21203/rs.3.rs-9634215/v1",
    "Fu 2022": "10.1186/s13073-022-01130-x",
    "Tran Mau-Them 2023": "10.3389/fgene.2023.1099995",
    "Lord 2019 (PAGE)": "10.1016/S0140-6736(18)31940-8",
    "Sparks 2020": "10.1056/NEJMoa2023643",
    "Jiang 2026": "10.1002/pd.70006",
    "Normand 2018": "10.1186/s13073-018-0582-x",
    "Qin 2023": "10.1186/s12920-023-01697-3",
    "Albert 2026": "10.1002/pd.70244",
}

# Common prenatal ultrasound shorthand not always expanded in older clinical tables.
_PRENATAL_ABBREV = [
    (re.compile(r"\bCCA\b"), "agenesis of corpus callosum"),
    (re.compile(r"\bCC hypoplasia\b", re.I), "hypoplasia of the corpus callosum"),
    (re.compile(r"\bAVSD\b"), "atrioventricular canal defect"),
    (re.compile(r"\bVSD\b"), "ventricular septal defect"),
    (re.compile(r"\bASD\b"), "atrial septal defect"),
    (re.compile(r"\bTOF\b"), "tetralogy of Fallot"),
    (re.compile(r"\bDORV\b"), "double outlet right ventricle"),
    (re.compile(r"\bTGA\b"), "transposition of the great arteries"),
    (re.compile(r"\bHLHS\b"), "hypoplastic left heart"),
    (re.compile(r"\bCHD\b"), "abnormal heart morphology"),
    (re.compile(r"\bCDH\b"), "congenital diaphragmatic hernia"),
    (re.compile(r"\bIUGR\b|\bFGR\b"), "intrauterine growth retardation"),
    (re.compile(r"\bNT\b"), "nuchal translucency"),
    (re.compile(r"\bINT\b"), "increased nuchal translucency"),
    (re.compile(r"\bPH\b"), "polyhydramnios"),
    (re.compile(r"\bSUA\b"), "single umbilical artery"),
    (re.compile(r"\bCPC\b"), "choroid plexus cyst"),
    (re.compile(r"\bVM\b"), "ventriculomegaly"),
    (re.compile(r"\bMCDK\b"), "multicystic kidney dysplasia"),
    (re.compile(r"\bDWM\b"), "Dandy-Walker malformation"),
    (re.compile(r"\bNIHF\b"), "non-immune hydrops fetalis"),
]

_GENCC_RANK = {
    "Definitive": 4,
    "Strong": 3,
    "Moderate": 2,
    "Supportive": 2,
    "Limited": 1,
    "Disputed Evidence": 0,
    "Refuted Evidence": 0,
    "No Known Disease Relationship": 0,
}

_PANELAPP_LEVEL = {"3": "Green", "2": "Amber", "1": "Red"}


@dataclass
class GeneValidity:
    gene: str
    gencc_tier: str = "None"          # Definitive | Strong | Moderate | Limited | None
    gencc_rank: int = 0
    gencc_diseases: list[str] = field(default_factory=list)
    panelapp_au: str = "None"         # Green | Amber | Red | None
    panelapp_uk: str = "None"         # Green | Amber | Red | None
    inheritance: list[str] = field(default_factory=list)
    hgnc_id: str | None = None
    # Gene-disease-MOI records for Req 08 clinical eligibility verification
    disease_moi_records: list[dict] = field(default_factory=list)
    panelapp_moi: list[str] = field(default_factory=list)
    has_disputed_or_refuted: bool = False

    @property
    def fetal_panel_green(self) -> bool:
        return self.panelapp_au == "Green" or self.panelapp_uk == "Green"

    @property
    def fetal_panel_amber(self) -> bool:
        return (not self.fetal_panel_green) and (self.panelapp_au == "Amber" or self.panelapp_uk == "Amber")

    @property
    def established_mois(self) -> list[str]:
        """Inheritance modes backed by GenCC Definitive/Strong or PanelApp Fetal Green."""
        out: set[str] = set()
        for r in self.disease_moi_records:
            if r.get("rank", 0) >= 3 and r.get("moi"):
                out.add(r["moi"])
        if self.fetal_panel_green:
            out.update(self.panelapp_moi)
        return sorted(out)


@dataclass
class FetalGeneEvidence:
    gene: str
    n_cases: int
    hpo_counts: dict[str, int]        # direct/bridged HPO ID -> number of diagnostic cases
    studies: list[dict]               # [{"study": str, "doi": str, "n_cases": int}]
    ga_weeks: list[float] = field(default_factory=list)
    inheritance: list[str] = field(default_factory=list)


@dataclass
class FetalKB:
    """OMIM-free prenatal knowledge layer combining GenCC, PanelApp, and curated fetal cohorts."""
    validity: dict[str, GeneValidity]
    cohort_genes: dict[str, FetalGeneEvidence]
    total_cohort_cases: int
    term_bg_counts: dict[str, int]    # propagated HPO ID -> number of cohort cases with term or descendant
    studies_included: list[str]
    panel_green_genes: frozenset[str]
    meta: dict = field(default_factory=dict)
    _gene_prop_counts: dict[str, dict[str, int]] = field(default_factory=dict, repr=False)

    def gene_prop_count(self, gene: str, hpo_id: str, ont=None) -> int:
        """Exact curated prenatal case count for `gene` featuring `hpo_id` (or a descendant).

        `hpo_counts` in FetalKB stores pre-propagated, per-case deduplicated ancestor counts
        (excluding HP:0000118). Looking up directly avoids re-propagation bugs and guarantees
        consistency with `term_bg_counts`.
        """
        ev = self.cohort_genes.get(gene)
        if not ev:
            return 0
        return int(ev.hpo_counts.get(hpo_id, 0))


def _norm_moi(raw: str) -> str | None:
    s = (raw or "").lower()
    if not s:
        return None
    if "x-linked" in s or "x linked" in s or s == "xl":
        return "X-linked"
    if "biallelic" in s or "recessive" in s or s == "ar":
        return "Autosomal recessive"
    if "monoallelic" in s or "dominant" in s or s == "ad":
        return "Autosomal dominant"
    if "mitochondrial" in s:
        return "Mitochondrial"
    return None


def _panelapp_mois(raw: str) -> set[str]:
    """PanelApp lists some genes as BOTH monoallelic and biallelic; keep both modes."""
    if raw.upper().startswith("BOTH "):
        return {"Autosomal dominant", "Autosomal recessive"}
    m = _norm_moi(raw)
    return {m} if m else set()


def load_open_validity(data_dir: str | Path = DEFAULT_DATA) -> tuple[dict[str, GeneValidity], dict]:
    """Load GenCC + PanelApp Australia + PanelApp UK R21 (all open, OMIM-free)."""
    raw = Path(data_dir) / "raw"
    out: dict[str, GeneValidity] = {}
    meta: dict = {"sources": []}

    def get(sym: str) -> GeneValidity:
        g = sym.strip().upper()
        if g not in out:
            out[g] = GeneValidity(gene=g)
        return out[g]

    # 1. GenCC (gene-disease validity + MONDO titles + MOI)
    gencc_path = raw / "gencc_submissions.tsv"
    if gencc_path.exists():
        dis_map: dict[str, set[str]] = defaultdict(set)
        moi_map: dict[str, set[str]] = defaultdict(set)
        rec_map: dict[str, dict[tuple[str, str], dict]] = defaultdict(dict)
        n_rows = 0
        with open(gencc_path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sym = (r.get("gene_symbol") or "").strip().upper()
                if not sym:
                    continue
                n_rows += 1
                tier = (r.get("classification_title") or "").strip()
                rk = _GENCC_RANK.get(tier, 0)
                gv = get(sym)
                gv.hgnc_id = gv.hgnc_id or (r.get("gene_curie") or "").strip() or None
                if tier in ("Disputed Evidence", "Refuted Evidence", "No Known Disease Relationship"):
                    gv.has_disputed_or_refuted = True
                if rk > gv.gencc_rank:
                    gv.gencc_rank = rk
                    gv.gencc_tier = tier
                d_title = (r.get("disease_title") or "").strip()
                d_curie = (r.get("disease_curie") or "").strip()
                m = _norm_moi(r.get("moi_title") or "")
                if rk >= 2 and d_title:
                    dis_map[sym].add(d_title)
                if m and rk >= 2:
                    moi_map[sym].add(m)
                if d_title or d_curie:
                    rk_key = (d_curie or d_title, m or "Unspecified")
                    prev = rec_map[sym].get(rk_key)
                    if prev is None or rk > prev["rank"]:
                        rec_map[sym][rk_key] = {
                            "disease_id": d_curie,
                            "disease_title": d_title,
                            "moi": m,
                            "tier": tier,
                            "rank": rk,
                        }
        for sym, ds in dis_map.items():
            out[sym].gencc_diseases = sorted(ds)[:6]
        for sym, ms in moi_map.items():
            out[sym].inheritance = sorted(set(out[sym].inheritance) | ms)
        for sym, rdict in rec_map.items():
            out[sym].disease_moi_records = sorted(rdict.values(), key=lambda x: (-x["rank"], x["disease_title"]))[:20]
        meta["sources"].append({"name": "GenCC", "file": gencc_path.name, "rows": n_rows})

    # 2. PanelApp Australia (Fetal anomalies, panel 3763) & PanelApp UK R21 (panel 478)
    for attr, fname, label in (
        ("panelapp_au", "panelapp_au_fetal.json", "PanelApp Australia Fetal anomalies"),
        ("panelapp_uk", "panelapp_uk_r21_478.json", "PanelApp UK R21 Fetal anomalies"),
    ):
        p = raw / fname
        if not p.exists():
            continue
        d = json.loads(p.read_text(encoding="utf-8"))
        n_green = 0
        for g in d.get("genes", []):
            sym = ((g.get("gene_data") or {}).get("gene_symbol") or g.get("entity_name") or "").strip().upper()
            if not sym:
                continue
            lvl = _PANELAPP_LEVEL.get(str(g.get("confidence_level") or ""), "None")
            if lvl == "Green":
                n_green += 1
            gv = get(sym)
            gv.hgnc_id = gv.hgnc_id or (g.get("gene_data") or {}).get("hgnc_id")
            # Keep strongest confidence if gene listed twice
            rank = {"Green": 3, "Amber": 2, "Red": 1, "None": 0}
            if rank[lvl] > rank[getattr(gv, attr)]:
                setattr(gv, attr, lvl)
            mois = _panelapp_mois(g.get("mode_of_inheritance") or "")
            if lvl == "Green":
                gv.panelapp_moi = sorted(set(gv.panelapp_moi) | mois)
            if lvl in ("Green", "Amber"):
                gv.inheritance = sorted(set(gv.inheritance) | mois)
        meta["sources"].append({
            "name": label, "file": fname, "version": d.get("version"),
            "total_genes": len(d.get("genes", [])), "green_genes": n_green,
        })

    meta["total_validity_genes"] = len(out)
    meta["fetal_panel_green_genes"] = sum(1 for g in out.values() if g.fetal_panel_green)
    return out, meta


# ---------------------------------------------------------------------------
# Cohort workbook parsing (stdlib zipfile + XML, zero external dependencies)
# ---------------------------------------------------------------------------
_XLSX_NS = {
    "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}


def _col_idx(cell_ref: str) -> int:
    m = re.match(r"([A-Z]+)", cell_ref)
    n = 0
    for ch in m.group(1):
        n = n * 26 + (ord(ch) - ord("A") + 1)
    return n - 1


def read_xlsx_sheets(path: str | Path) -> dict[str, list[list[str]]]:
    with zipfile.ZipFile(path) as zf:
        ss: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", _XLSX_NS):
                ss.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        sheets: dict[str, list[list[str]]] = {}
        for sh in wb.findall("m:sheets/m:sheet", _XLSX_NS):
            name = sh.attrib["name"]
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            raw_t = rmap[rid].lstrip("/")
            target = raw_t if raw_t.startswith("xl/") else "xl/" + raw_t
            sroot = ET.fromstring(zf.read(target))
            rows: list[list[str]] = []
            for row in sroot.findall("m:sheetData/m:row", _XLSX_NS):
                vals: dict[int, str] = {}
                for c in row.findall("m:c", _XLSX_NS):
                    idx = _col_idx(c.attrib["r"])
                    t = c.attrib.get("t", "")
                    v = c.find("m:v", _XLSX_NS)
                    isel = c.find("m:is", _XLSX_NS)
                    if t == "s" and v is not None:
                        val = ss[int(v.text)]
                    elif t == "inlineStr" and isel is not None:
                        val = "".join(x.text or "" for x in isel.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
                    elif v is not None:
                        val = v.text or ""
                    else:
                        val = ""
                    vals[idx] = val.strip()
                if vals:
                    mx = max(vals)
                    rows.append([vals.get(i, "") for i in range(mx + 1)])
            sheets[name] = rows
    return sheets


def parse_monogenic_genes(raw: str) -> list[str]:
    """Parse HGNC-like monogenic gene symbol(s); return [] for CNVs, aneuploidies, or unclear entries."""
    if not raw or raw.strip().lower() in ("unclear", "none", "na", "n/a", "-", "negative"):
        return []
    s = re.sub(r"[*#†‡§]+", "", raw)
    # Strip trailing OMIM/transcript parentheticals like ARX(300382) or HBA1 (NM_000558)
    s = re.sub(r"\s*\([^)]*\)", " ", s)
    if re.search(r"\b(trisomy|monosomy|tetrasomy|triploidy|upd|uniparental|arr\[|seq\[|del\d|dup\d|45,x|47,xx|47,xy|\d+[pq]\d)", s, re.I):
        return []
    parts = re.split(r"[|,;/+&]+|\band\b|\s+", s)
    bad = {"CNV", "VUS", "ND", "NA", "UPD", "CMA", "WES", "WGS", "DEL", "DUP", "HET", "HOM", "MT"}
    out = []
    for p in parts:
        p = p.strip()
        if re.fullmatch(r"[A-Z][A-Z0-9-]{1,14}", p) and p not in bad:
            out.append(p)
        elif re.fullmatch(r"C\d+orf\d+", p):  # legacy ORF symbols like C5orf42
            out.append(p)
    return list(dict.fromkeys(out))


def expand_prenatal_text(text: str) -> str:
    s = text or ""
    for pat, repl in _PRENATAL_ABBREV:
        s = pat.sub(repl, s)
    return s


def extract_case_hpo(kb: KB, rules: RuleExtractor, verbatim: str, hpo_col: str) -> tuple[list[str], list[str], list[str], str]:
    """Extract prenatal-only HPO terms (present, absent, uncertain) and provenance source tag.

    Strict priority:
    1. Explicit HPO IDs (`HP:xxxxxxx`) reported by the paper authors in col F or col E.
    2. Exact HPO labels in col F (if no IDs in col F).
    3. RuleExtractor over expanded verbatim prenatal imaging text (col E), adding terms not already covered.
    NEVER reads col G (postnatal/autopsy findings).
    """
    ont = kb.ont
    present: list[str] = []
    absent: list[str] = []
    uncertain: list[str] = []
    seen: set[str] = set()
    sources_used: list[str] = []

    def add(hid: str | None, status: str) -> None:
        if not hid:
            return
        r = ont.resolve(hid)
        if not r or not ont.is_phenotype(r) or r in seen:
            return
        seen.add(r)
        if status == "present":
            present.append(r)
        elif status == "absent":
            absent.append(r)
        elif status == "uncertain":
            uncertain.append(r)

    # 1. Explicit author HPO IDs in hpo_col or verbatim
    id_hits = re.findall(r"HP:\d{7}", f"{hpo_col} {verbatim}")
    if id_hits:
        sources_used.append("author_hpo_id")
        for hid in id_hits:
            add(hid, "present")

    # 2. Exact HPO labels in hpo_col (when paper lists comma/semicolon-separated HPO labels)
    if hpo_col and not re.search(r"HP:\d{7}", hpo_col):
        matched_lbl = False
        for chunk in re.split(r"[,;|]+", hpo_col):
            lbl = chunk.strip()
            if not lbl:
                continue
            try:
                add(ont.id_for_label(lbl), "present")
                matched_lbl = True
            except KeyError:
                pass
        if matched_lbl:
            sources_used.append("author_hpo_label")

    # 3. RuleExtractor on verbatim prenatal text (with abbreviation expansion)
    if verbatim:
        ex = rules.extract(expand_prenatal_text(verbatim))
        if ex.findings:
            sources_used.append("rules_verbatim")
        for f in ex.findings:
            add(f.hpo_id, f.status)

    return present, absent, uncertain, "+".join(sources_used) or "none"


def parse_ga_value(ga_col: str, verbatim: str) -> float | None:
    if ga_col:
        m = re.match(r"^\s*(\d{1,2}(?:\.\d+)?)\s*$", ga_col)
        if m:
            v = float(m.group(1))
            if 6 <= v <= 43:
                return round(v, 2)
        g = parse_ga(ga_col)
        if g is not None:
            return g
    return parse_ga(verbatim) if verbatim else None


def parse_cohort_workbook(xlsx_path: str | Path, kb: KB,
                          include_studies: tuple[str, ...] | None = None) -> list[dict]:
    """Parse prenatal-only cases from prenatal_case_level_extraction_v2.xlsx.

    Never reads column G (postnatal/autopsy). Excludes EXCLUDED_STUDIES by default.
    """
    sheets = read_xlsx_sheets(xlsx_path)
    rules = RuleExtractor(kb)
    cases: list[dict] = []
    allowed = set(include_studies) if include_studies is not None else None

    for study, rows in sheets.items():
        if study in ("Summary", "Log") or len(rows) < 2:
            continue
        if allowed is not None:
            if study not in allowed:
                continue
        elif study in EXCLUDED_STUDIES:
            continue
        doi = STUDY_DOIS.get(study, "")
        for idx, r in enumerate(rows[1:], start=1):
            if not any(r):
                continue
            def g(i: int) -> str:
                return r[i] if i < len(r) else ""

            case_id = g(1) or f"{study}-{idx}"
            ga_col, verbatim, hpo_col = g(3), g(4), g(5)
            gene_raw, inh_col, acmg_col, cat_col = g(7), g(10), g(11), g(13)
            cat = cat_col.strip()
            cat_l = cat.lower()
            if cat_l not in ("diagnostic", "vus", "negative"):
                continue
            genes = parse_monogenic_genes(gene_raw) if cat_l in ("diagnostic", "vus") else []
            if cat_l in ("diagnostic", "vus") and not genes:
                continue  # skip CNVs / aneuploidies / unparseable
            if not verbatim and not hpo_col:
                continue
            present, absent, uncertain, pheno_src = extract_case_hpo(kb, rules, verbatim, hpo_col)
            if not present and not uncertain:
                continue
            ga = parse_ga_value(ga_col, verbatim)
            inh = sorted({m for part in re.split(r"[|,;/]+", inh_col) if (m := _norm_moi(part))})
            cases.append({
                "study": study,
                "doi": doi,
                "case_id": f"{study}:{case_id}",
                "category": cat,           # Diagnostic | VUS | Negative
                "genes": genes,
                "ga_weeks": ga,
                "present": present,
                "absent": absent,
                "uncertain": uncertain,
                "pheno_source": pheno_src,
                "inheritance": inh,
                "acmg": acmg_col,
                "verbatim": verbatim[:500],
            })
    return cases


def build_fetal_kb(cases: list[dict], kb: KB, data_dir: str | Path = DEFAULT_DATA,
                   allowed_studies: set[str] | None = None,
                   exclude_studies: set[str] | None = None,
                   preloaded_validity: tuple[dict[str, GeneValidity], dict] | None = None) -> FetalKB:
    """Build an OMIM-free FetalKB from open GenCC/PanelApp + Diagnostic prenatal cohort cases.

    Strictly uses Diagnostic cases ONLY (never VUS or Negative) and respects study exclusions
    so leave-one-study-out CV and external holdout tests have guaranteed zero leakage.
    """
    validity, val_meta = preloaded_validity if preloaded_validity is not None else load_open_validity(data_dir)
    ont = kb.ont
    root_pheno = "HP:0000118"

    diag = []
    for c in cases:
        if c["category"].lower() != "diagnostic" or not c["genes"]:
            continue
        if allowed_studies is not None and c["study"] not in allowed_studies:
            continue
        if exclude_studies is not None and c["study"] in exclude_studies:
            continue
        diag.append(c)

    # Propagated case-level counts per gene and across all diagnostic cohort cases.
    gene_cases: dict[str, int] = Counter()
    gene_studies: dict[str, Counter] = defaultdict(Counter)
    gene_study_doi: dict[str, str] = {}
    gene_ga: dict[str, list[float]] = defaultdict(list)
    gene_inh: dict[str, set[str]] = defaultdict(set)
    # Direct + bridged + ancestor propagated case counts (exact per-case deduplication!).
    gene_term_cases: dict[str, Counter] = defaultdict(Counter)
    bg_term_cases: Counter = Counter()

    studies_seen: set[str] = set()
    for c in diag:
        studies_seen.add(c["study"])
        gene_study_doi[c["study"]] = c.get("doi", "")
        # Expand each present term with fetal-to-postnatal bridges and collect all unique ancestors.
        expanded_anc: set[str] = set()
        direct_bridged: set[str] = set()
        for q in c["present"]:
            forms = [q, *kb.bridges.get(q, [])]
            for f in forms:
                direct_bridged.add(f)
                for a in ont.ancestors(f, include_self=True):
                    if a != root_pheno and ont.is_phenotype(a):
                        expanded_anc.add(a)
        for a in expanded_anc:
            bg_term_cases[a] += 1
        for g in c["genes"]:
            gs = g.strip().upper()
            gene_cases[gs] += 1
            gene_studies[gs][c["study"]] += 1
            if c.get("ga_weeks") is not None:
                gene_ga[gs].append(float(c["ga_weeks"]))
            gene_inh[gs].update(c.get("inheritance") or [])
            for a in expanded_anc:
                gene_term_cases[gs][a] += 1

    cohort_genes: dict[str, FetalGeneEvidence] = {}
    for g, n in gene_cases.items():
        st_list = [{"study": st, "doi": gene_study_doi.get(st, ""), "n_cases": cnt}
                   for st, cnt in gene_studies[g].most_common()]
        cohort_genes[g] = FetalGeneEvidence(
            gene=g,
            n_cases=n,
            hpo_counts=dict(gene_term_cases[g]),
            studies=st_list,
            ga_weeks=sorted(gene_ga[g]),
            inheritance=sorted(gene_inh[g]),
        )

    panel_green = frozenset(g for g, v in validity.items() if v.fetal_panel_green)
    fkb = FetalKB(
        validity=validity,
        cohort_genes=cohort_genes,
        total_cohort_cases=len(diag),
        term_bg_counts=dict(bg_term_cases),
        studies_included=sorted(studies_seen),
        panel_green_genes=panel_green,
        meta={
            "omim_free": True,
            "open_validity": val_meta,
            "cohort_studies": sorted(studies_seen),
            "cohort_diagnostic_cases": len(diag),
            "cohort_unique_genes": len(cohort_genes),
        },
    )
    # Since hpo_counts are already exact case-level propagated counts, preload _gene_prop_counts directly!
    fkb._gene_prop_counts = {g: dict(ev.hpo_counts) for g, ev in cohort_genes.items()}
    return fkb


def save_fetal_cohort_kb(fkb: FetalKB, path: str | Path) -> str:
    """Persist curated cohort layer (OMIM-free) to JSON with SHA-256 fingerprint."""
    payload = {
        "schema_version": "1.0",
        "omim_free": True,
        "studies_included": fkb.studies_included,
        "total_cohort_cases": fkb.total_cohort_cases,
        "term_bg_counts": fkb.term_bg_counts,
        "genes": {
            g: {
                "n_cases": ev.n_cases,
                "hpo_counts": ev.hpo_counts,
                "studies": ev.studies,
                "ga_weeks": ev.ga_weeks,
                "inheritance": ev.inheritance,
            }
            for g, ev in sorted(fkb.cohort_genes.items())
        },
    }
    raw = json.dumps(payload, indent=1, sort_keys=True).encode("utf-8")
    Path(path).write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def load_fetal_kb(data_dir: str | Path = DEFAULT_DATA,
                  cohort_json: str | Path | None = None) -> FetalKB:
    """Load persisted OMIM-free FetalKB (GenCC + PanelApp + fetal_cohort_kb.json)."""
    data_dir = Path(data_dir)
    validity, val_meta = load_open_validity(data_dir)
    cpath = Path(cohort_json) if cohort_json else (data_dir / "fetal_cohort_kb.json")
    cohort_genes: dict[str, FetalGeneEvidence] = {}
    term_bg: dict[str, int] = {}
    total_cases = 0
    studies: list[str] = []
    if cpath.exists():
        d = json.loads(cpath.read_text(encoding="utf-8"))
        total_cases = int(d.get("total_cohort_cases", 0))
        studies = list(d.get("studies_included", []))
        term_bg = {k: int(v) for k, v in (d.get("term_bg_counts") or {}).items()}
        for g, row in (d.get("genes") or {}).items():
            cohort_genes[g] = FetalGeneEvidence(
                gene=g,
                n_cases=int(row["n_cases"]),
                hpo_counts={k: int(v) for k, v in (row.get("hpo_counts") or {}).items()},
                studies=list(row.get("studies") or []),
                ga_weeks=list(row.get("ga_weeks") or []),
                inheritance=list(row.get("inheritance") or []),
            )
    panel_green = frozenset(g for g, v in validity.items() if v.fetal_panel_green)
    fkb = FetalKB(
        validity=validity,
        cohort_genes=cohort_genes,
        total_cohort_cases=total_cases,
        term_bg_counts=term_bg,
        studies_included=studies,
        panel_green_genes=panel_green,
        meta={
            "omim_free": True,
            "open_validity": val_meta,
            "cohort_file": str(cpath.name) if cpath.exists() else None,
            "cohort_studies": studies,
            "cohort_diagnostic_cases": total_cases,
            "cohort_unique_genes": len(cohort_genes),
        },
    )
    fkb._gene_prop_counts = {g: dict(ev.hpo_counts) for g, ev in cohort_genes.items()}
    return fkb
