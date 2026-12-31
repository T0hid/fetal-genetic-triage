"""Local variant annotation: offline Ensembl VEP, plus an optional pinned ClinVar VCF.

Nothing is sent over the network. VEP reads the alleles in its default input format, so no
intermediate VCF is written, and the temporary files are removed when the call returns.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import shlex
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import pysam

from .manifest import BUILDS, CaseInputError
from .variants import Reference, canonical_contig

# Star ratings: https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/
CLINVAR_STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
}


@dataclass(frozen=True)
class AnnotationResources:
    genome_build: str
    fasta: Path
    vep_command: tuple[str, ...]
    vep_cache: Path
    vep_cache_version: str
    clinvar_vcf: Path | None = None
    vep_forks: int = 1

    @classmethod
    def from_env(cls) -> AnnotationResources:
        names = {"genome_build": "FGT_GENOME_BUILD", "fasta": "FGT_REFERENCE_FASTA",
                 "vep_cache": "FGT_VEP_CACHE", "vep_cache_version": "FGT_VEP_CACHE_VERSION"}
        values = {k: os.environ.get(env, "").strip() for k, env in names.items()}
        missing = [names[k] for k, v in values.items() if not v]
        if missing:
            raise CaseInputError("Annotation resources are not configured. Set " + ", ".join(missing))
        if values["genome_build"] not in BUILDS:
            raise CaseInputError(f"FGT_GENOME_BUILD must be one of: {', '.join(BUILDS)}")
        clinvar = os.environ.get("FGT_CLINVAR_VCF", "").strip()
        resources = cls(
            genome_build=values["genome_build"], fasta=Path(values["fasta"]),
            vep_command=tuple(shlex.split(os.environ.get("FGT_VEP_COMMAND", "vep"))),
            vep_cache=Path(values["vep_cache"]), vep_cache_version=values["vep_cache_version"],
            clinvar_vcf=Path(clinvar) if clinvar else None,
            vep_forks=max(1, int(os.environ.get("FGT_VEP_FORKS", "1"))),
        )
        for path in (resources.fasta, resources.cache_info, resources.clinvar_vcf):
            if path is not None and not path.is_file():
                raise CaseInputError(f"Annotation resource not found: {path.name}")
        return resources

    @property
    def cache_info(self) -> Path:
        return self.vep_cache / "homo_sapiens" / f"{self.vep_cache_version}_{self.genome_build}" / "info.txt"


@dataclass
class Transcript:
    transcript_id: str
    gene_id: str | None
    symbol: str | None
    hgnc_id: str | None
    biotype: str | None
    canonical: bool
    impact: str
    consequences: list[str]
    hgvsc: str | None
    hgvsp: str | None
    sift: str | None
    polyphen: str | None

    def to_dict(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if v is not None}


@dataclass
class ClinVarAssertion:
    variation_id: str | None
    significance: str
    review_status: str
    stars: int
    conditions: str | None
    genes: tuple[str, ...] = ()  # symbols ClinVar gives for the allele

    def to_dict(self) -> dict:
        return {k: list(v) if isinstance(v, tuple) else v for k, v in self.__dict__.items() if v not in (None, ())}


@dataclass
class Annotation:
    most_severe: str | None
    transcripts: list[Transcript] = field(default_factory=list)
    frequencies: dict[str, float] = field(default_factory=dict)
    clinvar: ClinVarAssertion | None = None

    @property
    def max_frequency(self) -> float | None:
        """Highest catalogue frequency, or None when no catalogue lists the allele."""
        return max(self.frequencies.values()) if self.frequencies else None


def _vep_line(key: str) -> str:
    """One allele in VEP default format: chromosome, start, end, REF/ALT, strand, identifier."""
    chrom, pos_text, ref, alt = key.split("-")
    pos = int(pos_text)
    if len(ref) != len(alt) and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return "\t".join((chrom, str(pos), str(pos + len(ref) - 1), f"{ref or '-'}/{alt or '-'}", "+", key))


def _frequencies(entry: dict, key: str) -> dict[str, float]:
    allele = _vep_line(key).split("\t")[3].split("/")[1]
    out: dict[str, float] = {}
    for known in entry.get("colocated_variants") or []:
        for name, value in ((known.get("frequencies") or {}).get(allele) or {}).items():
            out[name] = max(out.get(name, 0.0), float(value))
    return out


def _info_text(rec: pysam.VariantRecord, name: str) -> str | None:
    if name not in rec.header.info:
        return None
    value = rec.info.get(name)
    if isinstance(value, tuple):
        return ",".join(map(str, value))
    return str(value) if value else None


def _hgnc(raw: str | int | None) -> str | None:
    m = re.search(r"(\d+)$", str(raw or ""))
    return f"HGNC:{m[1]}" if m else None


def _parse_entry(entry: dict, key: str) -> Annotation:
    transcripts = [
        Transcript(
            transcript_id=t["transcript_id"], gene_id=t.get("gene_id"), symbol=t.get("gene_symbol"),
            hgnc_id=_hgnc(t.get("hgnc_id")), biotype=t.get("biotype"), canonical=bool(t.get("canonical")),
            impact=t.get("impact", ""), consequences=list(t.get("consequence_terms") or []),
            hgvsc=t.get("hgvsc"), hgvsp=t.get("hgvsp"),
            sift=t.get("sift_prediction"), polyphen=t.get("polyphen_prediction"),
        )
        for t in entry.get("transcript_consequences") or []
    ]
    return Annotation(entry.get("most_severe_consequence"), transcripts, _frequencies(entry, key))


class Annotator:
    def __init__(self, resources: AnnotationResources, reference: Reference):
        self.res = resources
        self.reference = reference
        self._clinvar = pysam.VariantFile(str(resources.clinvar_vcf)) if resources.clinvar_vcf else None
        self._clinvar_contigs: dict[str, str] = {}
        if self._clinvar is not None:
            self._clinvar_contigs = {canonical_contig(c.name): c.name for c in self._clinvar.header.contigs.values()}
            declared = [r.value or "" for r in self._clinvar.header.records if r.key == "reference"]
            if declared and resources.genome_build not in declared[0]:
                raise CaseInputError(f"The configured ClinVar file is for {declared[0]}, not {resources.genome_build}")

    def clinvar_date(self) -> dt.date | None:
        if self._clinvar is None:
            return None
        for record in self._clinvar.header.records:
            if record.key == "fileDate" and record.value:
                return dt.date.fromisoformat(record.value)
        raise CaseInputError("The configured ClinVar file has no fileDate header")

    def provenance(self) -> dict:
        shown = subprocess.run([*self.res.vep_command, "--help"], capture_output=True, text=True, check=False).stdout
        version = re.search(r"ensembl-vep\s*:\s*(\S+)", shown)
        info = self.res.cache_info.read_text(encoding="utf-8")
        sources = dict(re.findall(r"^source_(\S+)\t(.+)$", info, re.MULTILINE))
        released = self.clinvar_date()
        return {
            "genome_build": self.res.genome_build,
            "reference_index_sha256": hashlib.sha256(Path(f"{self.res.fasta}.fai").read_bytes()).hexdigest(),
            "vep_version": version[1] if version else None,
            "vep_cache": self.res.cache_info.parent.name,
            "vep_cache_sources": sources,
            "clinvar_release": released.isoformat() if released else None,
        }

    def annotate(self, keys: list[str], use_clinvar: bool) -> dict[str, Annotation]:
        """Annotations by allele key. An allele VEP could not process has no entry."""
        if not keys:
            return {}
        with tempfile.TemporaryDirectory(prefix="fgt-vep-") as tmp:
            source, target = Path(tmp) / "alleles.txt", Path(tmp) / "annotations.json"
            source.write_text("\n".join(map(_vep_line, keys)) + "\n", encoding="utf-8")
            command = [
                *self.res.vep_command, "--offline", "--cache", "--dir_cache", str(self.res.vep_cache),
                "--cache_version", self.res.vep_cache_version, "--species", "homo_sapiens",
                "--assembly", self.res.genome_build, "--fasta", str(self.res.fasta),
                "--format", "ensembl", "--input_file", str(source), "--output_file", str(target), "--json",
                "--no_stats", "--quiet", "--distance", "0", "--symbol", "--biotype", "--canonical", "--hgvs",
                "--transcript_version", "--sift", "p", "--polyphen", "p", "--check_existing",
                "--af", "--af_1kg", "--af_gnomade", "--af_gnomadg",
            ]
            if self.res.vep_forks > 1:
                command += ["--fork", str(self.res.vep_forks)]
            try:
                done = subprocess.run(command, capture_output=True, text=True, check=False)
            except FileNotFoundError as exc:
                raise CaseInputError("The configured VEP command was not found") from exc
            if done.returncode != 0 or not target.is_file():
                raise RuntimeError(f"VEP stopped with exit code {done.returncode}: {done.stderr.strip()[-800:]}")
            wanted = set(keys)
            out: dict[str, Annotation] = {}
            with open(target, encoding="utf-8") as fh:
                for line in fh:
                    entry = json.loads(line)
                    if entry.get("id") in wanted:
                        out[entry["id"]] = _parse_entry(entry, entry["id"])
        if use_clinvar and self._clinvar is not None:
            for key, annotation in out.items():
                annotation.clinvar = self._clinvar_assertion(key)
        return out

    def _clinvar_assertion(self, key: str) -> ClinVarAssertion | None:
        assert self._clinvar is not None
        chrom, pos_text, ref, alt = key.split("-")
        pos = int(pos_text)
        contig = self._clinvar_contigs.get(chrom)
        if contig is None:
            return None
        for rec in self._clinvar.fetch(contig, pos - 1, pos):
            if rec.pos != pos or rec.ref != ref or alt not in (rec.alts or ()):
                continue
            significance = _info_text(rec, "CLNSIG")
            if significance is None:
                continue
            status = _info_text(rec, "CLNREVSTAT") or ""
            genes = tuple(g.split(":")[0].upper() for g in (_info_text(rec, "GENEINFO") or "").split("|") if g)
            return ClinVarAssertion(rec.id, significance, status, CLINVAR_STARS.get(status, 0),
                                    _info_text(rec, "CLNDN"), genes)
        return None
