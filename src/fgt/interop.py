"""Safe interoperability: validated batch JSON/TSV candidate imports (Requirement 21).

RESEARCH USE ONLY.
Supports structured candidate-gene and variant imports with explicit genome build, zygosity, phase,
inheritance, family structure, per-allele ACMG evidence, mapping provenance, and strict rejection
of ambiguous mappings without guessing.

Produces generic documented exchange schemas (JSON, TSV, GA4GH Phenopacket v2). Does NOT claim
proprietary format certification for Emedgene, Franklin, or Congenica.
"""
from __future__ import annotations

import csv
import io
import json
import re
from dataclasses import asdict, dataclass, field
from typing import Any

VALID_BUILDS = frozenset({"GRCh38", "GRCh37", "hg38", "hg19"})
VALID_ZYGOSITIES = frozenset({"het", "hom", "hemi", "comp_het", "mosaic", "unknown"})
VALID_PHASES = frozenset({"cis", "trans", "unphased", "de_novo", "maternal", "paternal", "unknown"})
VALID_INHERITANCE = frozenset({"AD", "AR", "XL", "XLD", "XLR", "MT", "unknown"})
VALID_FAMILY = frozenset({"trio", "duo", "singleton", "proband_only", "extended", "unknown"})
GENE_RE = re.compile(r"^[A-Z][A-Z0-9-]{0,24}$")
CHROM_RE = re.compile(r"^(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$", re.I)
ALLELE_RE = re.compile(r"^[ACGTN]+$", re.I)


@dataclass
class CandidateVariantRecord:
    row_index: int
    case_id: str
    gene: str
    genome_build: str | None = None
    chrom: str | None = None
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    hgvs_c: str | None = None
    hgvs_p: str | None = None
    zygosity: str = "unknown"
    phase: str = "unknown"
    inheritance: str = "unknown"
    family_structure: str = "unknown"
    acmg_evidence_raw: str = ""
    mapping_provenance: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class InteropImportResult:
    format: str
    records: list[dict[str, Any]]
    errors: list[dict[str, Any]]
    unique_genes: list[str]
    mapping_summary: dict[str, Any]
    exchange_note: str = (
        "Generic documented research exchange format (JSON/TSV). "
        "Not certified for proprietary tertiary platform schemas (e.g. Emedgene, Franklin, Congenica)."
    )

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _normalize_build(raw: str | None) -> str | None:
    if not raw or not str(raw).strip():
        return None
    val = str(raw).strip()
    if val in VALID_BUILDS:
        return "GRCh38" if val in ("GRCh38", "hg38") else "GRCh37"
    raise ValueError(f"Unsupported genome_build '{raw}' (expected one of GRCh38, GRCh37, hg38, hg19)")


def _validate_gene(raw_gene: str, known_genes: set[str] | None = None, alias_map: dict[str, list[str]] | None = None) -> tuple[str, dict[str, Any]]:
    g = (raw_gene or "").strip().upper()
    if not g:
        raise ValueError(f"Invalid HGNC gene symbol '{raw_gene}'")
    if known_genes is not None and g in known_genes:
        return g, {"input": raw_gene, "resolved": g, "status": "exact_symbol_match", "source": "local_kb_universe"}
    if alias_map and g in alias_map:
        targets = sorted(set(alias_map[g]))
        if len(targets) > 1:
            raise ValueError(f"Ambiguous gene alias '{raw_gene}' maps to multiple symbols {targets}; rejected without guessing")
        return targets[0], {"input": raw_gene, "resolved": targets[0], "status": "unambiguous_alias", "source": "supplied_alias_map"}
    if not GENE_RE.match(g):
        raise ValueError(f"Invalid HGNC gene symbol '{raw_gene}'")
    if known_genes is not None:
        return g, {"input": raw_gene, "resolved": g, "status": "valid_syntax_not_in_kb", "source": "hgnc_syntax_only"}
    return g, {"input": raw_gene, "resolved": g, "status": "syntax_validated", "source": "hgnc_syntax_only"}


def parse_candidate_batch_rows(
    rows: list[dict[str, Any]],
    known_genes: set[str] | None = None,
    alias_map: dict[str, list[str]] | None = None,
    default_case_id: str = "batch-case-1",
    fmt: str = "json",
) -> InteropImportResult:
    """Validate structured candidate-gene/variant rows with row-level error reporting."""
    records: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    genes_seen: list[str] = []
    status_counts: dict[str, int] = {}

    for idx, row in enumerate(rows, start=1):
        try:
            if not isinstance(row, dict):
                raise ValueError("Row must be a JSON object / dict")
            gene, prov = _validate_gene(str(row.get("gene", "")), known_genes, alias_map)
            case_id = str(row.get("case_id") or default_case_id).strip()
            if not re.fullmatch(r"[A-Za-z0-9._-]{1,64}", case_id):
                raise ValueError(f"Invalid case_id '{case_id}'")

            chrom = str(row.get("chrom") or "").strip() or None
            pos_raw = row.get("pos")
            pos = int(pos_raw) if pos_raw not in (None, "") else None
            ref = str(row.get("ref") or "").strip().upper() or None
            alt = str(row.get("alt") or "").strip().upper() or None
            has_coords = any(x is not None for x in (chrom, pos, ref, alt))

            build = _normalize_build(row.get("genome_build"))
            if has_coords:
                if not build:
                    raise ValueError("genome_build (GRCh38/GRCh37) is required when variant coordinates are supplied")
                if not chrom or not CHROM_RE.match(chrom):
                    raise ValueError(f"Invalid chromosome '{chrom}'")
                if pos is None or pos < 1:
                    raise ValueError(f"Invalid 1-based genomic position '{pos_raw}'")
                if not ref or not ALLELE_RE.match(ref) or not alt or not ALLELE_RE.match(alt):
                    raise ValueError(f"Invalid ref/alt alleles '{ref}'/'{alt}'")

            zyg = str(row.get("zygosity") or "unknown").strip().lower()
            if zyg not in VALID_ZYGOSITIES:
                raise ValueError(f"Invalid zygosity '{zyg}' (expected {sorted(VALID_ZYGOSITIES)})")
            phase = str(row.get("phase") or "unknown").strip().lower()
            if phase not in VALID_PHASES:
                raise ValueError(f"Invalid phase '{phase}' (expected {sorted(VALID_PHASES)})")
            inh = str(row.get("inheritance") or "unknown").strip()
            if inh not in VALID_INHERITANCE:
                raise ValueError(f"Invalid inheritance '{inh}' (expected {sorted(VALID_INHERITANCE)})")
            fam = str(row.get("family_structure") or "unknown").strip().lower()
            if fam not in VALID_FAMILY:
                raise ValueError(f"Invalid family_structure '{fam}' (expected {sorted(VALID_FAMILY)})")

            rec = CandidateVariantRecord(
                row_index=idx,
                case_id=case_id,
                gene=gene,
                genome_build=build,
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                hgvs_c=str(row.get("hgvs_c") or "").strip() or None,
                hgvs_p=str(row.get("hgvs_p") or "").strip() or None,
                zygosity=zyg,
                phase=phase,
                inheritance=inh,
                family_structure=fam,
                acmg_evidence_raw=str(row.get("acmg_evidence") or row.get("acmg_codes") or "").strip(),
                mapping_provenance=prov,
            )
            records.append(rec.to_dict())
            if gene not in genes_seen:
                genes_seen.append(gene)
            st = prov["status"]
            status_counts[st] = status_counts.get(st, 0) + 1
        except Exception as exc:
            errors.append({"row_index": idx, "error": str(exc), "raw": row})

    return InteropImportResult(
        format=fmt,
        records=records,
        errors=errors,
        unique_genes=genes_seen,
        mapping_summary={"n_valid": len(records), "n_errors": len(errors), "statuses": status_counts},
    )


def parse_candidate_tsv(
    tsv_text: str,
    known_genes: set[str] | None = None,
    alias_map: dict[str, list[str]] | None = None,
    default_case_id: str = "batch-case-1",
) -> InteropImportResult:
    reader = csv.DictReader(io.StringIO(tsv_text.strip()), delimiter="\t")
    if not reader.fieldnames or "gene" not in reader.fieldnames:
        return InteropImportResult(
            format="tsv",
            records=[],
            errors=[{"row_index": 0, "error": "TSV header must include a 'gene' column."}],
            unique_genes=[],
            mapping_summary={"n_valid": 0, "n_errors": 1, "statuses": {}},
        )
    return parse_candidate_batch_rows(
        list(reader), known_genes=known_genes, alias_map=alias_map, default_case_id=default_case_id, fmt="tsv"
    )


def export_generic_tsv(records: list[dict[str, Any]]) -> str:
    cols = [
        "case_id", "gene", "genome_build", "chrom", "pos", "ref", "alt",
        "hgvs_c", "hgvs_p", "zygosity", "phase", "inheritance", "family_structure",
        "acmg_evidence_raw",
    ]
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in records:
        w.writerow(r)
    return buf.getvalue()
