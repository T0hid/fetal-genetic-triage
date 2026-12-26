"""Download public inputs into data/raw, data/open, and data/dev, and record SHA-256 checksums.

Licences and attribution are listed in SOURCES.md and audit/LICENSING_INVENTORY.md.

Usage:
    python scripts/fetch_data.py                  # HPO files + Orphanet prevalence
    python scripts/fetch_data.py --open-validity  # also fetch GenCC + PanelApp AU/UK + Orphanet genes
    python scripts/fetch_data.py --dev-layers     # also fetch/build Descartes, MGI, IMPC, gnomAD dev layers
    python scripts/fetch_data.py --all            # fetch everything + verify bundle integrity
    python scripts/fetch_data.py --verify         # verify existing local bundle without downloading
    python scripts/fetch_data.py --hpo-release v2026-09-01   # pin an HPO release
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OPEN_DIR = ROOT / "data" / "open"
HPO_REPO = "https://github.com/obophenotype/human-phenotype-ontology/releases/"
HPO_FILES = ["hp.obo", "phenotype.hpoa", "genes_to_disease.txt"]
ORPHA_PREV = "https://www.orphadata.com/data/xml/en_product9_prev.xml"
ORPHA_GENES = "https://www.orphadata.com/data/xml/en_product6.xml"
OPEN_VALIDITY_URLS = {
    "gencc_submissions.tsv": "https://search.thegencc.org/download/action/submissions-export-tsv",
    "panelapp_au_3961.json": "https://panelapp-aus.org/api/v1/panels/3961/?format=json",
    "panelapp_uk_478.json": "https://panelapp.genomicsengland.co.uk/api/v1/panels/478/?format=json",
    "orphanet_en_product6.xml": ORPHA_GENES,
}
PHENOPACKET_STORE = "https://github.com/monarch-initiative/phenopacket-store"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get(url: str, dest: Path, required: bool = True) -> dict | None:
    print(f"  {url}")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "fetal-genetic-triage/0.6"})
        with urllib.request.urlopen(req, timeout=300) as r, open(dest, "wb") as fh:
            shutil.copyfileobj(r, fh)
    except Exception as e:
        if required:
            sys.exit(f"Download failed: {url}: {e}")
        print(f"    skipped ({e}); the tool will run without it")
        return None
    return {
        "url": url,
        "file": str(dest.relative_to(ROOT / "data")).replace("\\", "/"),
        "bytes": dest.stat().st_size,
        "sha256": sha256(dest),
        "downloaded": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hpo-release", default="latest", help="e.g. v2026-09-01 (default: latest)")
    ap.add_argument("--open-validity", action="store_true", help="fetch open GenCC, PanelApp AU/UK, and Orphanet gene links")
    ap.add_argument("--dev-layers", action="store_true", help="fetch/rebuild developmental layers (Descartes, MGI, IMPC, gnomAD)")
    ap.add_argument("--validation", action="store_true", help="also clone phenopacket-store (about 170 MB)")
    ap.add_argument("--all", action="store_true", help="fetch raw + open-validity + dev-layers and run verification")
    ap.add_argument("--verify", action="store_true", help="only verify existing local data bundle checksums/schemas")
    ap.add_argument("--skip-orphanet", action="store_true")
    a = ap.parse_args()

    if a.verify and not (a.all or a.open_validity or a.dev_layers or a.validation):
        raise SystemExit(subprocess.run([sys.executable, str(ROOT / "scripts" / "verify_data_bundle.py")]).returncode)

    RAW.mkdir(parents=True, exist_ok=True)
    base = HPO_REPO + ("latest/download/" if a.hpo_release == "latest" else f"download/{a.hpo_release}/")
    manifest = {"created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "files": []}
    print("HPO release files")
    for f in HPO_FILES:
        manifest["files"].append(get(base + f, RAW / f))
    if not a.skip_orphanet:
        print("Orphanet prevalence (CC BY 4.0)")
        m = get(ORPHA_PREV, RAW / "en_product9_prev.xml", required=False)
        if m:
            manifest["files"].append(m)
    if a.open_validity or a.all:
        OPEN_DIR.mkdir(parents=True, exist_ok=True)
        print("Open clinical validity & gene-disease layers (GenCC / PanelApp / Orphanet)")
        for fname, url in OPEN_VALIDITY_URLS.items():
            m = get(url, OPEN_DIR / fname, required=False)
            if m:
                manifest["files"].append(m)
    if a.dev_layers or a.all:
        print("Developmental biology layers (Descartes, MGI, IMPC, gnomAD)")
        dev_script = ROOT / "validation" / "fetch_developmental_layers.py"
        if dev_script.exists():
            subprocess.run([sys.executable, str(dev_script)], check=True)
        else:
            print("  validation/fetch_developmental_layers.py not found; use packaged release data bundle instead.")
    if a.validation:
        dest = RAW / "phenopacket-store"
        if not dest.exists():
            print("phenopacket-store (BSD-3-Clause)")
            subprocess.run(["git", "clone", "--depth", "1", PHENOPACKET_STORE, str(dest)], check=True)
        rev = subprocess.run(["git", "-C", str(dest), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        manifest["files"].append({"url": PHENOPACKET_STORE, "file": "raw/phenopacket-store/", "git_commit": rev})
    (ROOT / "data" / "manifest.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    print(f"Done. Manifest: {ROOT / 'data' / 'manifest.json'}")
    if a.all or a.verify:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "verify_data_bundle.py")], check=True)


if __name__ == "__main__":
    raise SystemExit(main())
