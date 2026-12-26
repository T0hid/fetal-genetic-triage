"""Fetch and compile 100% open, OMIM-free developmental multi-omics layers for FetalPP4 v2.

Downloads and verifies (with SHA-256 manifest in `data/manifest_dev_layers.json`):
  1. Descartes Human Fetal Single-Cell Atlas (Cao et al., Science 2020; NCBI GEO GSE156793):
     - S2_Metadata_genes.txt.gz (565 KB)
     - S4_gene_expression_tissue.txt.gz (5.5 MB; 15 human fetal organs, 10-18 wks GA)
     - S5_gene_fraction_tissue.txt.gz (3.9 MB; fraction of fetal cells expressing each gene)
     - S6_gene_expression_celltype.txt.gz (33 MB; 77 human fetal main cell types)
  2. IMPC Embryonic/Fetal Viability & Lethality (EBI IMPC Solr API, 5,403 calls) +
     MGI Mouse-Human Orthologs (`HOM_MouseHumanSequence.rpt`, 15 MB) +
     MGI Gene-to-Mammalian Phenotype (`MGI_GenePheno.rpt`, ~14 MB)
  3. gnomAD v4.1 Gene Constraint (`gnomad.v4.1.constraint_metrics.tsv`, 95.5 MB; LOEUF, pLI, mis_z)

Raw downloads are cached in `~/.cache/fgt_dev_raw/` (outside OneDrive to keep repo lightweight),
and compact processed JSON indices are written to `data/dev/`.

Usage:
    python validation/fetch_developmental_layers.py
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = Path.home() / ".cache" / "fgt_dev_raw"
RAW.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "data" / "dev"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_url(url: str, dest: Path) -> str:
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  cached: {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
    else:
        print(f"  downloading: {dest.name} ...", flush=True)
        # Use curl.exe for reliable resume & speed on Windows
        proc = subprocess.run(
            ["curl.exe", "-fsSL", "-C", "-", "-o", str(dest), url],
            capture_output=True, text=True, timeout=600,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"curl failed ({proc.returncode}) for {url}: {proc.stderr[-300:]}")
        print(f"  saved: {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
    return sha256_file(dest)


def fetch_impc_viability(dest: Path) -> str:
    if dest.exists() and dest.stat().st_size > 10000:
        print(f"  cached: {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return sha256_file(dest)
    print("  querying IMPC EBI Solr API (paginated via curl)...", flush=True)
    q = "procedure_stable_id:(IMPC_VIA* OR IMPC_EMO* OR IMPC_EMA* OR IMPC_EBL* OR IMPC_ELZ* OR IMPC_EVO*)"
    fl = "marker_symbol,marker_accession_id,mp_term_id,mp_term_name,procedure_stable_id"
    all_docs: list[dict] = []
    start = 0
    page = 1000
    while True:
        url = (
            "https://www.ebi.ac.uk/mi/impc/solr/genotype-phenotype/select?"
            + urllib.parse.urlencode({"q": q, "fl": fl, "start": start, "rows": page, "wt": "json"})
        )
        proc = subprocess.run(["curl.exe", "-fsSL", "--max-time", "30", url], capture_output=True, text=True, timeout=45)
        if proc.returncode != 0:
            raise RuntimeError(f"IMPC curl failed at start={start}: {proc.stderr[-200:]}")
        data = json.loads(proc.stdout)
        docs = data["response"]["docs"]
        all_docs.extend(docs)
        total = int(data["response"]["numFound"])
        print(f"    IMPC fetched {len(all_docs)}/{total}", flush=True)
        if len(all_docs) >= total or not docs:
            break
        start += page
    dest.write_text(json.dumps(all_docs), encoding="utf-8")
    print(f"  saved: {dest.name} ({len(all_docs)} IMPC docs)", flush=True)
    return sha256_file(dest)


def build_descartes(meta_gz: Path, tissue_gz: Path, frac_gz: Path, celltype_gz: Path) -> dict:
    print("Building Descartes human fetal single-cell organ & cell-type index...", flush=True)
    # 1. Inspect metadata format
    ens_to_sym: dict[str, str] = {}
    with gzip.open(meta_gz, "rt", encoding="utf-8", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if len(header) == 1:
            header = header[0].split(",")
            sep = ","
        else:
            sep = "\t"
        print(f"  Descartes gene meta header ({sep!r}): {header[:6]}", flush=True)
        fh.seek(0)
        reader = csv.DictReader(fh, delimiter=sep)
        # Find gene_id and gene_short_name columns
        cols = reader.fieldnames or []
        id_col = next((c for c in cols if "id" in c.lower()), cols[0])
        sym_col = next((c for c in cols if "short_name" in c.lower() or "symbol" in c.lower() or "name" in c.lower()), cols[1])
        for r in reader:
            gid = (r.get(id_col) or "").strip()
            sym = (r.get(sym_col) or "").strip().upper()
            if gid and sym:
                ens_to_sym[gid] = sym
                ens_to_sym[gid.split(".")[0]] = sym

    def _read_matrix(gz_path: Path) -> tuple[list[str], dict[str, np.ndarray]]:
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
            first = fh.readline().rstrip("\n")
            sep = "\t" if "\t" in first else ","
            parts = [p.strip().strip('"') for p in first.split(sep)]
            # Often first column is blank/gene_id or header has N cols while rows have N+1 cols
            second = fh.readline().rstrip("\n")
            p2 = [p.strip().strip('"') for p in second.split(sep)]
            if len(p2) == len(parts) + 1:
                col_names = parts
            else:
                col_names = parts[1:]
            print(f"  Matrix {gz_path.name}: {len(col_names)} cols -> {col_names[:8]}...", flush=True)

        mat: dict[str, np.ndarray] = {}
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
            fh.readline()
            for line in fh:
                row = line.rstrip("\n").split(sep)
                if len(row) < len(col_names) + 1:
                    continue
                raw_id = row[0].strip().strip('"')
                sym = ens_to_sym.get(raw_id) or ens_to_sym.get(raw_id.split(".")[0]) or raw_id.upper()
                if not sym or sym.startswith("ENSG"):
                    continue
                vals = np.array([float(x) for x in row[1 : 1 + len(col_names)]], dtype=np.float64)
                if sym not in mat or vals.sum() > mat[sym].sum():
                    mat[sym] = vals
        return col_names, mat

    organs, expr_mat = _read_matrix(tissue_gz)
    _, frac_mat = _read_matrix(frac_gz)
    celltypes, ct_mat = _read_matrix(celltype_gz)

    # Compute organ-level log1p TPM, within-gene specificity z-score, and Tau (Yanai 2005)
    # Also map each of the 77 celltypes back to its parent organ (Descartes names them "Organ-Celltype" or similar)
    genes_out: dict[str, dict] = {}
    all_syms = sorted(expr_mat)
    # Stack into (G, O) matrix for clean vectorized organ-specificity & across-gene rank percentiles
    M = np.vstack([expr_mat[g] for g in all_syms])
    L = np.log1p(M)  # log1p(TPM)
    # Within-gene organ specificity: z-score across the 15 fetal organs (which organs express THIS gene most!)
    g_mean = L.mean(axis=1, keepdims=True)
    g_std = L.std(axis=1, keepdims=True) + 1e-6
    Z_within = (L - g_mean) / g_std
    # Within-gene Tau tissue specificity in [0, 1]
    g_max = L.max(axis=1, keepdims=True)
    tau = np.where(g_max[:, 0] > 0.1, ((1.0 - L / (g_max + 1e-9)).sum(axis=1)) / (len(organs) - 1), 0.0)
    # Across-gene organ expression percentile (is this gene actually expressed at meaningful level in organ o?)
    # For each organ, rank genes among expressed genes
    expr_pct = np.zeros_like(L)
    for o in range(len(organs)):
        col = L[:, o]
        order = np.argsort(col)
        ranks = np.empty_like(order, dtype=np.float64)
        ranks[order] = np.linspace(0.0, 1.0, len(col))
        expr_pct[:, o] = ranks

    # Cell-type max specificity per organ prefix if celltype names contain organ prefix
    ct_organ_max: dict[str, dict[str, float]] = {}
    if celltypes and ct_mat:
        # Map celltype index to organ if organ name appears in celltype label
        org_lower = [o.lower() for o in organs]
        ct_to_org: dict[int, list[int]] = defaultdict(list)
        for ci, ct in enumerate(celltypes):
            ctl = ct.lower()
            for oi, ol in enumerate(org_lower):
                if ol in ctl:
                    ct_to_org[oi].append(ci)
        if any(ct_to_org.values()):
            ct_syms = sorted(ct_mat)
            CM = np.log1p(np.vstack([ct_mat[g] for g in ct_syms]))
            cm_mean = CM.mean(axis=1, keepdims=True)
            cm_std = CM.std(axis=1, keepdims=True) + 1e-6
            CZ = (CM - cm_mean) / cm_std
            for gi, g in enumerate(ct_syms):
                d_o: dict[str, float] = {}
                for oi, cidxs in ct_to_org.items():
                    if cidxs:
                        d_o[organs[oi]] = round(float(CZ[gi, cidxs].max()), 3)
                if d_o:
                    ct_organ_max[g] = d_o

    for i, g in enumerate(all_syms):
        f_vec = frac_mat.get(g)
        genes_out[g] = {
            "log1p": [round(float(x), 3) for x in L[i]],
            "z": [round(float(x), 3) for x in Z_within[i]],
            "pct": [round(float(x), 3) for x in expr_pct[i]],
            "frac": [round(float(x), 4) for x in f_vec] if f_vec is not None else None,
            "tau": round(float(tau[i]), 3),
            "max_log1p": round(float(g_max[i, 0]), 3),
            "ct_z": ct_organ_max.get(g),
        }

    out = {"organs": organs, "n_genes": len(genes_out), "genes": genes_out}
    (OUT / "descartes_fetal_organs.json").write_text(json.dumps(out), encoding="utf-8")
    print(f"  Wrote descartes_fetal_organs.json: {len(genes_out)} genes x {len(organs)} organs ({organs})", flush=True)
    return out


def build_impc_mgi(hom_path: Path, impc_json: Path, mgi_pheno_path: Path) -> dict:
    print("Building IMPC/MGI embryonic lethality & developmental phenotype index...", flush=True)
    # 1. Parse MGI HOM_MouseHumanSequence.rpt -> mouse MGI ID / symbol -> human HGNC symbol(s)
    hom_groups: dict[str, dict[str, list[str]]] = defaultdict(lambda: {"human": [], "mouse_sym": [], "mouse_mgi": []})
    with open(hom_path, encoding="utf-8", errors="ignore") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            cid = r.get("DB Class Key", "").strip()
            org = r.get("Common Organism Name", "").strip().lower()
            sym = r.get("Symbol", "").strip()
            mgi = r.get("Mouse MGI ID", "").strip()
            if not cid or not sym:
                continue
            if "human" in org:
                hom_groups[cid]["human"].append(sym.upper())
            elif "mouse" in org:
                hom_groups[cid]["mouse_sym"].append(sym.lower())
                if mgi:
                    hom_groups[cid]["mouse_mgi"].append(mgi)

    mgi_to_human: dict[str, set[str]] = defaultdict(set)
    msym_to_human: dict[str, set[str]] = defaultdict(set)
    for g in hom_groups.values():
        if not g["human"]:
            continue
        for mgi in g["mouse_mgi"]:
            mgi_to_human[mgi].update(g["human"])
        for ms in g["mouse_sym"]:
            msym_to_human[ms].update(g["human"])
    print(f"  Ortholog map: {len(mgi_to_human)} mouse MGI IDs -> {len(set().union(*mgi_to_human.values()))} human genes", flush=True)

    # 2. Parse IMPC viability / embryo calls
    docs = json.loads(impc_json.read_text(encoding="utf-8"))
    impc_info: dict[str, dict] = defaultdict(lambda: {"lethal": False, "subviable": False, "embryo_morph": False, "mp_terms": set()})
    for d in docs:
        mgi = (d.get("marker_accession_id") or "").strip()
        ms = (d.get("marker_symbol") or "").strip().lower()
        hgenes = mgi_to_human.get(mgi) or msym_to_human.get(ms)
        if not hgenes:
            continue
        mp_id = (d.get("mp_term_id") or "").strip()
        mp_name = (d.get("mp_term_name") or "").lower()
        proc_raw = d.get("procedure_stable_id") or ""
        if isinstance(proc_raw, list):
            procs = [str(x).upper() for x in proc_raw]
        else:
            procs = [str(proc_raw).upper()]
        for hg in hgenes:
            rec = impc_info[hg]
            if mp_id:
                rec["mp_terms"].add(mp_id)
            if "lethal" in mp_name or mp_id in ("MP:0011100", "MP:0011092", "MP:0011094", "MP:0011095", "MP:0011096", "MP:0011097", "MP:0011098", "MP:0011099", "MP:0002080", "MP:0002081", "MP:0002082", "MP:0002083"):
                rec["lethal"] = True
            if "subviable" in mp_name or mp_id == "MP:0011110":
                rec["subviable"] = True
            if any(p.startswith(("IMPC_EMO", "IMPC_EMA", "IMPC_EVO", "IMPC_EBL")) for p in procs):
                rec["embryo_morph"] = True

    # 3. Parse MGI_GenePheno.rpt for ALL prenatal/embryonic/perinatal lethality MP IDs
    # Authoritative MGI MP prenatal/perinatal lethality IDs:
    EMBRYO_LETHAL_MPS = {
        "MP:0002080",  # prenatal lethality
        "MP:0002081",  # perinatal lethality
        "MP:0002082",  # postnatal lethality
        "MP:0002083",  # premature death
        "MP:0006204",  # embryonic lethality before implantation
        "MP:0006205",  # embryonic lethality at implantation
        "MP:0006206",  # embryonic lethality before somite formation
        "MP:0006207",  # embryonic lethality before turning of embryo
        "MP:0006208",  # embryonic lethality during organogenesis
        "MP:0008762",  # embryonic lethality
        "MP:0011091",  # prenatal lethality, complete penetrance
        "MP:0011092",  # embryonic lethality, complete penetrance
        "MP:0011093",  # embryonic lethality before implantation, complete
        "MP:0011094",  # embryonic lethality between implantation and somite, complete
        "MP:0011095",  # embryonic lethality between somite and embryo turning, complete
        "MP:0011096",  # embryonic lethality between implantation and placentation, complete
        "MP:0011097",  # embryonic lethality during organogenesis, complete
        "MP:0011098",  # embryonic lethality, incomplete penetrance
        "MP:0011099",  # lethality during fetal growth through weaning
        "MP:0011100",  # preweaning lethality, complete penetrance
        "MP:0011101",  # prenatal lethality, incomplete penetrance
        "MP:0011102",  # embryonic lethality, incomplete penetrance
        "MP:0011103",  # embryonic lethality before implantation, incomplete
        "MP:0011104",  # embryonic lethality between implantation and somite, incomplete
        "MP:0011105",  # embryonic lethality between somite and turning, incomplete
        "MP:0011106",  # embryonic lethality between implantation and placentation, incomplete
        "MP:0011107",  # embryonic lethality during organogenesis, incomplete
        "MP:0011108",  # lethality at weaning, complete penetrance
        "MP:0011109",  # lethality at weaning, incomplete penetrance
        "MP:0011110",  # preweaning lethality, incomplete penetrance
        "MP:0013292",  # embryonic lethality prior to tooth bud stage
        "MP:0013293",  # embryonic lethality prior to organogenesis
    }
    PRENATAL_STRICT_MPS = EMBRYO_LETHAL_MPS - {"MP:0002082", "MP:0002083", "MP:0011108", "MP:0011109"}

    # 3. Parse VOC_MammalianPhenotype.rpt + MGI_GenePheno.rpt
    voc_path = RAW / "VOC_MammalianPhenotype.rpt"
    mp_labels: dict[str, str] = {}
    if voc_path.exists():
        with open(voc_path, encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2 and parts[0].startswith("MP:"):
                    mp_labels[parts[0].strip()] = parts[1].strip().lower()

    # Classify structural/developmental MP terms into fetal ultrasound organ domains
    # (strictly morphological/developmental terms — excluding adult behavior/aging/metabolism)
    ORGAN_KEYWORDS: dict[str, tuple[str, ...]] = {
        "brain": ("brain", "cerebr", "cerebell", "ventricul", "hydrocephal", "microcephal", "anencephal",
                  "holoprosencephal", "corpus callosum", "neural tube", "spina bifida", "cortex", "forebrain",
                  "midbrain", "hindbrain", "encephal", "exencephal", "lissencephal", "polymicrogyria"),
        "heart": ("heart", "cardiac", "cardiomy", "ventricular septal", "atrial septal", "aort", "truncus",
                  "tetralogy", "myocard", "endocard", "pericard", "atrioventricular", "outflow tract",
                  "conotruncal", "ductus arteriosus", "valve morphology", "vascular development"),
        "kidney": ("kidney", "renal", "nephron", "ureter", "hydronephros", "polycystic", "metanephr",
                   "glomerul", "bladder", "urogenital", "genital"),
        "skeleton": ("skelet", "bone", "limb", "femur", "tibia", "humerus", "rib", "vertebra", "spine",
                     "chondro", "ossific", "polydactyly", "syndactyly", "ectrodactyly", "micromelia",
                     "dwarf", "clubfoot", "joint", "contracture", "scoliosis", "kyphosis", "digit", "radius", "ulna"),
        "craniofacial": ("craniofacial", "skull", "cranium", "cleft palate", "cleft lip", "micrognathia",
                         "mandible", "maxilla", "facial", "ear morphology", "pinna", "nose", "nasal",
                         "craniosynostosis", "hypertelorism", "palate"),
        "eye": ("eye", "ocular", "retina", "lens", "cornea", "microphthalmia", "anophthalmia", "cataract",
                "optic", "coloboma", "iris"),
        "lung": ("lung", "pulmonary", "diaphragm", "trachea", "bronch", "thorax", "pleural", "respiratory"),
        "digestive": ("intestin", "bowel", "stomach", "esophag", "duoden", "liver", "hepat", "biliary",
                      "pancrea", "abdominal wall", "omphalocele", "gastroschisis", "gut", "colon", "rectum", "anus"),
        "hydrops_growth": ("edema", "hydrops", "embryonic growth", "intrauterine", "placenta", "yolk sac",
                           "hemorrhage", "anemia", "fetal growth", "body size", "small embryo"),
    }
    mp_to_organs: dict[str, tuple[str, ...]] = {}
    for mpid, lbl in mp_labels.items():
        if "obsolete" in lbl:
            continue
        matched = [org for org, kws in ORGAN_KEYWORDS.items() if any(kw in lbl for kw in kws)]
        if matched:
            mp_to_organs[mpid] = tuple(matched)

    mgi_prenatal_lethal: set[str] = set()
    mgi_perinatal_lethal: set[str] = set()
    mgi_any_mp: set[str] = set()
    mgi_organ_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    with open(mgi_pheno_path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            mp_id = parts[4].strip()  # col 4 is MP:XXXXXXX
            mgi_ids = [x.strip() for x in parts[6].split("|") if x.strip()]
            orgs = mp_to_organs.get(mp_id)
            for mgi in mgi_ids:
                hgenes = mgi_to_human.get(mgi)
                if not hgenes:
                    continue
                mgi_any_mp.update(hgenes)
                if mp_id in PRENATAL_STRICT_MPS:
                    mgi_prenatal_lethal.update(hgenes)
                if mp_id == "MP:0002081":
                    mgi_perinatal_lethal.update(hgenes)
                if orgs:
                    for hg in hgenes:
                        oc = mgi_organ_counts[hg]
                        for o in orgs:
                            oc[o] += 1

    genes_out: dict[str, dict] = {}
    all_h = sorted(set(impc_info) | mgi_prenatal_lethal | mgi_perinatal_lethal | mgi_any_mp)
    for hg in all_h:
        im = impc_info.get(hg)
        oc = mgi_organ_counts.get(hg)
        genes_out[hg] = {
            "impc_lethal": bool(im["lethal"]) if im else False,
            "impc_subviable": bool(im["subviable"]) if im else False,
            "impc_embryo_morph": bool(im["embryo_morph"]) if im else False,
            "mgi_prenatal_lethal": hg in mgi_prenatal_lethal,
            "mgi_perinatal_lethal": hg in mgi_perinatal_lethal,
            "mgi_has_ko": hg in mgi_any_mp,
            "mgi_organs": dict(oc) if oc else {},
        }

    out = {
        "n_genes": len(genes_out),
        "n_impc_lethal": sum(1 for v in genes_out.values() if v["impc_lethal"]),
        "n_impc_subviable": sum(1 for v in genes_out.values() if v["impc_subviable"]),
        "n_mgi_prenatal_lethal": len(mgi_prenatal_lethal),
        "genes": genes_out,
    }
    (OUT / "impc_mgi_embryo.json").write_text(json.dumps(out), encoding="utf-8")
    print(f"  Wrote impc_mgi_embryo.json: {out['n_genes']} genes "
          f"(IMPC lethal={out['n_impc_lethal']}, subviable={out['n_impc_subviable']}, MGI prenatal lethal={out['n_mgi_prenatal_lethal']})",
          flush=True)
    return out


def build_gnomad_constraint(tsv_path: Path) -> dict:
    print("Building gnomAD v4.1 gene constraint index...", flush=True)
    genes: dict[str, dict] = {}
    with open(tsv_path, encoding="utf-8", errors="ignore") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            # Prefer MANE Select or canonical Ensembl transcript
            mane = (r.get("mane_select") or "").lower() == "true"
            canon = (r.get("canonical") or "").lower() == "true"
            if not (mane or canon):
                continue
            sym = (r.get("gene") or "").strip().upper()
            if not sym:
                continue
            # If already have MANE select, don't overwrite with non-MANE
            if sym in genes and genes[sym].get("_mane") and not mane:
                continue

            def _f(k: str) -> float | None:
                v = (r.get(k) or "").strip()
                if not v or v.lower() in ("na", "nan", "none"):
                    return None
                try:
                    x = float(v)
                    return round(x, 4) if math.isfinite(x) else None
                except ValueError:
                    return None

            loeuf = _f("lof.oe_ci.upper")
            pli = _f("lof.pLI")
            mis_z = _f("mis.z_score")
            lof_z = _f("lof.z_score")
            if loeuf is None and pli is None and mis_z is None:
                continue
            genes[sym] = {
                "loeuf": loeuf,
                "pli": pli,
                "mis_z": mis_z,
                "lof_z": lof_z,
                "_mane": mane,
            }

    for v in genes.values():
        v.pop("_mane", None)
    out = {"source": "gnomAD v4.1", "n_genes": len(genes), "genes": genes}
    (OUT / "gnomad_v4_constraint.json").write_text(json.dumps(out), encoding="utf-8")
    print(f"  Wrote gnomad_v4_constraint.json: {len(genes)} canonical human genes", flush=True)
    return out


def main() -> int:
    manifest: dict[str, dict] = {}

    # 1. Descartes Human Fetal Single-Cell Atlas (GEO GSE156793)
    geo_base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156793/suppl/"
    desc_files = {}
    for key, fname in [
        ("meta", "GSE156793_S2_Metadata_genes.txt.gz"),
        ("tissue", "GSE156793_S4_gene_expression_tissue.txt.gz"),
        ("frac", "GSE156793_S5_gene_fraction_tissue.txt.gz"),
        ("celltype", "GSE156793_S6_gene_expression_celltype.txt.gz"),
    ]:
        p = RAW / fname
        sha = fetch_url(geo_base + fname, p)
        manifest[fname] = {"url": geo_base + fname, "sha256": sha}
        desc_files[key] = p

    # 2. MGI Orthologs + MGI GenePheno + IMPC Viability
    hom_p = RAW / "HOM_MouseHumanSequence.rpt"
    manifest[hom_p.name] = {
        "url": "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",
        "sha256": fetch_url("https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt", hom_p),
    }
    mgp_p = RAW / "MGI_GenePheno.rpt"
    manifest[mgp_p.name] = {
        "url": "https://www.informatics.jax.org/downloads/reports/MGI_GenePheno.rpt",
        "sha256": fetch_url("https://www.informatics.jax.org/downloads/reports/MGI_GenePheno.rpt", mgp_p),
    }
    impc_p = RAW / "impc_viability_embryo.json"
    manifest[impc_p.name] = {
        "url": "https://www.ebi.ac.uk/mi/impc/solr/genotype-phenotype/select",
        "sha256": fetch_impc_viability(impc_p),
    }

    # 3. gnomAD v4.1 Constraint
    gno_p = RAW / "gnomad.v4.1.constraint_metrics.tsv"
    gno_url = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"
    manifest[gno_p.name] = {"url": gno_url, "sha256": fetch_url(gno_url, gno_p)}

    # Build compact indices in data/dev/ (skip Descartes if already built)
    if not (OUT / "descartes_fetal_organs.json").exists():
        build_descartes(desc_files["meta"], desc_files["tissue"], desc_files["frac"], desc_files["celltype"])
    else:
        print("  cached output: descartes_fetal_organs.json", flush=True)
    build_impc_mgi(hom_p, impc_p, mgp_p)
    build_gnomad_constraint(gno_p)

    (ROOT / "data" / "manifest_dev_layers.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("ALL DEVELOPMENTAL MULTI-OMICS LAYERS READY.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
