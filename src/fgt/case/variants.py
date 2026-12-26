"""Read fetal and parental calls from VCF or BCF, one record per alternate allele carried by the fetus.

Missing genotypes stay missing. A parent with no record for an allele is not treated as reference:
only a homozygous-reference genotype at the same allele, or a reference-confidence block that covers
it, counts as evidence that the parent does not carry it.
"""
from __future__ import annotations

import bisect
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import pysam

from .manifest import CaseInputError, CaseManifest, Member

CHROMOSOMES = tuple(str(i) for i in range(1, 23)) + ("X", "Y")
CHR1_LENGTH = {"GRCh37": 249250621, "GRCh38": 248956422}
PSEUDOAUTOSOMAL_X = {  # 1-based inclusive, Genome Reference Consortium
    "GRCh37": ((60001, 2699520), (154931044, 155260560)),
    "GRCh38": ((10001, 2781479), (155701383, 156030895)),
}
PSEUDOAUTOSOMAL_Y = {
    "GRCh37": ((10001, 2649520), (59034050, 59363566)),
    "GRCh38": ((10001, 2781479), (56887903, 57217415)),
}
IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGTN"}
REFERENCE_BLOCK_ALTS = frozenset({"<NON_REF>", "<*>"})


@dataclass
class Call:
    """One sample's genotype for one allele. `state` is what the file supports, nothing more."""
    state: str                       # carrier | reference | missing | other_allele | no_record
    genotype: str | None = None
    copies: int | None = None
    ploidy: int | None = None
    phased: bool = False
    phase_set: str | None = None
    haplotype: int | None = None
    gq: float | None = None
    dp: int | None = None
    alt_reads: int | None = None
    total_reads: int | None = None

    @property
    def alt_fraction(self) -> float | None:
        if self.alt_reads is None or not self.total_reads:
            return None
        return self.alt_reads / self.total_reads

    def to_dict(self) -> dict:
        out = {k: v for k, v in self.__dict__.items() if v is not None}
        if self.alt_fraction is not None:
            out["alt_fraction"] = round(self.alt_fraction, 3)
        return out


@dataclass
class SourceRecord:
    record_number: int
    record_id: str | None
    chrom: str
    pos: int
    ref: str
    alt: str
    filters: list[str]

    def to_dict(self) -> dict:
        return dict(self.__dict__)


@dataclass
class Allele:
    chrom: str
    pos: int
    ref: str
    alt: str
    sources: list[SourceRecord]
    fetus: Call
    parents: dict[str, Call] = field(default_factory=dict)
    conflicting_records: bool = False

    @property
    def key(self) -> str:
        return f"{self.chrom}-{self.pos}-{self.ref}-{self.alt}"


@dataclass
class CaseCalls:
    alleles: list[Allele]
    unsupported: list[dict]
    counts: dict[str, int]
    cautions: list[str]


class Reference:
    """Indexed reference FASTA with chr-prefix-insensitive contig names."""

    def __init__(self, fasta: str | Path, build: str):
        index = Path(f"{fasta}.fai")
        if not index.is_file():
            raise CaseInputError("The reference FASTA has no .fai index (samtools faidx)")
        self._fa = pysam.FastaFile(str(fasta))
        self.build = build
        self.lengths: dict[str, int] = {}
        self._names: dict[str, str] = {}
        for name, length in zip(self._fa.references, self._fa.lengths, strict=True):
            c = canonical_contig(name)
            if c in CHROMOSOMES:
                self._names[c] = name
                self.lengths[c] = length
        if self.lengths.get("1") != CHR1_LENGTH[build]:
            raise CaseInputError(f"The configured reference FASTA is not {build}")

    def bases(self, chrom: str, start: int, end: int) -> str:
        """Reference bases for a 0-based half-open interval."""
        return self._fa.fetch(self._names[chrom], start, end).upper()

    def matches(self, chrom: str, pos: int, ref: str) -> bool:
        seen = self.bases(chrom, pos - 1, pos - 1 + len(ref))
        return len(seen) == len(ref) and all(r == s or r in IUPAC.get(s, "") for r, s in zip(ref, seen, strict=True))

    def normalise(self, chrom: str, pos: int, ref: str, alt: str) -> tuple[int, str, str]:
        """Left-align and trim one allele (Tan et al. 2015, doi:10.1093/bioinformatics/btv112)."""
        if len(ref) == 1 and len(alt) == 1:
            return pos, ref, alt
        while ref[-1] == alt[-1] and not (pos == 1 and min(len(ref), len(alt)) == 1):
            ref, alt = ref[:-1], alt[:-1]
            if not ref or not alt:
                pos -= 1
                base = self.bases(chrom, pos - 1, pos)
                ref, alt = base + ref, base + alt
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
        return pos, ref, alt


def canonical_contig(name: str) -> str:
    c = name[3:] if name.lower().startswith("chr") else name
    return "MT" if c.upper() == "M" else c


def in_pseudoautosomal(build: str, chrom: str, pos: int) -> bool:
    regions = {"X": PSEUDOAUTOSOMAL_X, "Y": PSEUDOAUTOSOMAL_Y}.get(chrom)
    return regions is not None and any(a <= pos <= b for a, b in regions[build])


def inspect_file(path: str | Path) -> tuple[list[str], str | None]:
    """Sample names in a VCF or BCF, and the genome build when the header gives the length of chromosome 1."""
    try:
        with pysam.VariantFile(str(path)) as vf:
            samples = list(vf.header.samples)
            lengths = {canonical_contig(c.name): c.length for c in vf.header.contigs.values()}
    except (OSError, ValueError) as exc:
        raise CaseInputError("This file cannot be read as VCF or BCF, or it is incomplete") from exc
    if not samples:
        raise CaseInputError("This VCF has no sample genotypes")
    return samples, next((b for b, n in CHR1_LENGTH.items() if lengths.get("1") == n), None)


def _open(member: Member, reference: Reference) -> tuple[pysam.VariantFile, bool]:
    try:
        vf = pysam.VariantFile(str(member.vcf))
    except (OSError, ValueError) as exc:
        raise CaseInputError(f"The {member.role} file cannot be read as VCF or BCF") from exc
    if member.sample not in vf.header.samples:
        raise CaseInputError(f"The sample named for the {member.role} is not in the file header")
    if "GT" not in vf.header.formats:
        raise CaseInputError(f"The {member.role} file declares no GT field")
    lengths_seen = False
    for contig in vf.header.contigs.values():
        c = canonical_contig(contig.name)
        if contig.length and c in reference.lengths:
            lengths_seen = True
            if contig.length != reference.lengths[c]:
                raise CaseInputError(
                    f"The {member.role} file header gives a length for contig {contig.name} that does not match "
                    f"{reference.build}")
    return vf, lengths_seen


def _scalar(sample, name: str):
    value = sample.get(name)
    if isinstance(value, tuple):
        value = value[0] if len(value) == 1 else None
    return value


def _call(sample, allele_index: int, n_alleles: int) -> Call:
    gt = sample.get("GT")
    if not gt or all(a is None for a in gt):
        return Call("missing", ploidy=len(gt) if gt else None)
    phased = len(gt) > 1 and bool(sample.phased)
    copies = sum(1 for a in gt if a == allele_index)
    if copies:
        state = "carrier"
    elif any(a is None for a in gt):
        state = "missing"
    else:
        state = "reference"
    depths = sample.get("AD")
    alt_reads = total = None
    if isinstance(depths, tuple) and allele_index < len(depths) == n_alleles and all(d is not None for d in depths):
        alt_reads, total = depths[allele_index], sum(depths)
    gq = _scalar(sample, "GQ")
    if gq is None:
        gq = _scalar(sample, "RGQ")
    phase_set = _scalar(sample, "PS")
    return Call(
        state=state, genotype=("|" if phased else "/").join("." if a is None else str(a) for a in gt),
        copies=copies, ploidy=len(gt), phased=phased,
        phase_set=str(phase_set) if phased and phase_set is not None else None,
        haplotype=gt.index(allele_index) if phased and copies == 1 else None,
        gq=float(gq) if gq is not None else None, dp=_scalar(sample, "DP"),
        alt_reads=alt_reads, total_reads=total,
    )


def _unsupported_reason(chrom: str, alt: str, ploidy: int) -> str | None:
    if chrom not in CHROMOSOMES:
        return "mitochondrial variant" if chrom == "MT" else "contig outside chromosomes 1-22, X and Y"
    if alt == "*":
        return "spanning-deletion allele"
    if alt.startswith("<") or "[" in alt or "]" in alt:
        return "symbolic or breakend allele"
    if not set(alt) <= set("ACGT"):
        return "allele is not an A/C/G/T sequence"
    if ploidy > 2:
        return "genotype ploidy above two"
    return None


def _read_fetus(member: Member, reference: Reference) -> tuple[dict[str, Allele], list[dict], Counter, bool]:
    alleles: dict[str, Allele] = {}
    unsupported: list[dict] = []
    counts: Counter = Counter()
    vf, lengths_seen = _open(member, reference)
    with vf:
        for number, rec in enumerate(vf, start=1):
            counts["records_read"] += 1
            sample = rec.samples[member.sample]
            gt = sample.get("GT")
            if not gt or all(a is None for a in gt):
                counts["records_with_missing_fetal_genotype"] += 1
                continue
            if any(a is None for a in gt):
                counts["records_with_partly_missing_fetal_genotype"] += 1
            carried = sorted({a for a in gt if a})
            if not carried:
                counts["records_without_fetal_alternate_allele"] += 1
                continue
            counts["records_with_fetal_alternate_allele"] += 1
            chrom = canonical_contig(rec.chrom)
            alleles_here = rec.alleles or ()
            raw_ref = rec.ref or ""
            ref = raw_ref.upper()
            filters = [str(f) for f in rec.filter.keys()]
            for index in carried:
                counts["fetal_alternate_alleles"] += 1
                original = alleles_here[index]
                alt = original if original.startswith("<") else original.upper()
                source = SourceRecord(number, rec.id, rec.chrom, rec.pos, raw_ref, original, filters)
                reason = _unsupported_reason(chrom, alt, len(gt))
                if reason is None and not set(ref) <= set("ACGTN"):
                    reason = "reference allele is not a nucleotide sequence"
                if reason is None and ref == alt:
                    reason = "alternate allele equals the reference allele"
                if reason:
                    counts["unsupported_alleles"] += 1
                    unsupported.append({**source.to_dict(), "reason": reason,
                                        "genotype": _call(sample, index, len(alleles_here)).genotype})
                    continue
                if not reference.matches(chrom, rec.pos, ref):
                    raise CaseInputError(
                        f"Fetal record {number} has a REF allele that does not match the {reference.build} reference. "
                        "Check the genome build and the reference used for calling")
                pos, nref, nalt = reference.normalise(chrom, rec.pos, ref, alt)
                call = _call(sample, index, len(alleles_here))
                allele = Allele(chrom, pos, nref, nalt, [source], call)
                previous = alleles.get(allele.key)
                if previous is None:
                    alleles[allele.key] = allele
                    continue
                counts["duplicate_allele_records"] += 1
                previous.sources.append(source)
                if (previous.fetus.copies, previous.fetus.ploidy) != (call.copies, call.ploidy):
                    previous.conflicting_records = True
    return alleles, unsupported, counts, lengths_seen


class _FetalSites:
    """Finds fetal alleles by normalised key or by overlap with a parental record."""

    def __init__(self, alleles: dict[str, Allele]):
        by_chrom: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
        for key, a in alleles.items():
            by_chrom[a.chrom].append((a.pos - 1, a.pos - 1 + len(a.ref), key))
        self._rows = {c: sorted(rows) for c, rows in by_chrom.items()}
        self._starts = {c: [r[0] for r in rows] for c, rows in self._rows.items()}
        self._longest = {c: max(r[1] - r[0] for r in rows) for c, rows in self._rows.items()}

    def overlapping(self, chrom: str, start: int, stop: int) -> list[tuple[int, int, str]]:
        rows = self._rows.get(chrom)
        if not rows:
            return []
        i = bisect.bisect_left(self._starts[chrom], start - self._longest[chrom])
        out = []
        while i < len(rows) and rows[i][0] < stop:
            if rows[i][1] > start:
                out.append(rows[i])
            i += 1
        return out


def _covered(span: tuple[int, int], blocks: list[tuple[int, int, Call]]) -> Call | None:
    """Weakest reference block when the blocks cover the whole span without a gap."""
    position = span[0]
    used: list[Call] = []
    for start, stop, call in sorted(blocks, key=lambda b: (b[0], b[1])):
        if start > position:
            return None
        if stop > position:
            used.append(call)
            position = stop
        if position >= span[1]:
            return min(used, key=lambda c: c.gq if c.gq is not None else -1.0)
    return None


def _read_parent(member: Member, alleles: dict[str, Allele], reference: Reference) -> bool:
    sites = _FetalSites(alleles)
    exact: dict[str, Call] = {}
    blocks: dict[str, list[tuple[int, int, Call]]] = defaultdict(list)
    other: set[str] = set()
    rank = {"carrier": 2, "missing": 1, "reference": 0}
    vf, lengths_seen = _open(member, reference)
    with vf:
        for rec in vf:
            chrom = canonical_contig(rec.chrom)
            if chrom not in CHROMOSOMES:
                continue
            sample = rec.samples[member.sample]
            alts = rec.alts or ()
            if all(a in REFERENCE_BLOCK_ALTS for a in alts):
                hits = sites.overlapping(chrom, rec.start, rec.stop)
                if hits:
                    gt = sample.get("GT")
                    if gt and all(a == 0 for a in gt):
                        call = _call(sample, len(alts) or 1, len(alts) + 1)
                        for _, _, key in hits:
                            blocks[key].append((rec.start, rec.stop, call))
                continue
            ref = (rec.ref or "").upper()
            listed: set[str] = set()
            for index, alt in enumerate(alts, start=1):
                alt = alt.upper()
                if alt == ref or not set(alt) <= set("ACGT") or not set(ref) <= set("ACGTN"):
                    continue
                if not reference.matches(chrom, rec.pos, ref):
                    raise CaseInputError(f"A {member.role} record has a REF allele that does not match the "
                                         f"{reference.build} reference")
                pos, nref, nalt = reference.normalise(chrom, rec.pos, ref, alt)
                key = f"{chrom}-{pos}-{nref}-{nalt}"
                if key not in alleles:
                    continue
                listed.add(key)
                call = _call(sample, index, len(alts) + 1)
                if key not in exact or rank[call.state] > rank[exact[key].state]:
                    exact[key] = call
            gt = sample.get("GT")
            if gt and any(a for a in gt):
                other.update(k for _, _, k in sites.overlapping(chrom, rec.start, rec.stop) if k not in listed)
    for key, allele in alleles.items():
        if key in exact:
            call = exact[key]
        elif key in other:
            call = Call("other_allele")
        else:
            span = (allele.pos - 1, allele.pos - 1 + len(allele.ref))
            call = _covered(span, blocks.get(key, [])) or Call("no_record")
        allele.parents[member.role] = call
    return lengths_seen


def read_case(manifest: CaseManifest, reference: Reference) -> CaseCalls:
    alleles, unsupported, counts, lengths_seen = _read_fetus(manifest.members["fetus"], reference)
    checked = {"fetus": lengths_seen}
    for role in ("mother", "father"):
        if role in manifest.members:
            checked[role] = _read_parent(manifest.members[role], alleles, reference)
    if counts["records_read"] == 0:
        raise CaseInputError("The fetal file has no variant records")
    cautions = [f"The {role} file header has no contig lengths; the genome build was checked by reference alleles only."
                for role, seen in checked.items() if not seen]
    counts["distinct_supported_alleles"] = len(alleles)
    order = {c: i for i, c in enumerate(CHROMOSOMES)}
    ordered = sorted(alleles.values(), key=lambda a: (order[a.chrom], a.pos, a.ref, a.alt))
    return CaseCalls(ordered, unsupported, dict(counts), cautions)
