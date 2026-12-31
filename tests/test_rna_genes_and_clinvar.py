"""Genes that make an RNA and no protein, and what a ClinVar record may add to the list of effects."""
import json
import re
from pathlib import Path

import pytest

pytest.importorskip("pysam")
from fgt.case.annotate import Annotation, ClinVarAssertion, Transcript  # noqa: E402
from fgt.case.candidates import _gene_effects  # noqa: E402
from fgt.case.variant_evidence import gene_evidence  # noqa: E402
from fgt.kb import DEFAULT_DATA, load_resource  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
IMPACT = load_resource("case_filter.json")["impact"]


def tr(gene, biotype, impact, *consequences):
    return Transcript("T", None, gene, None, biotype, True, impact, list(consequences), None, None, None, None)


RNU4ATAC = tr("RNU4ATAC", "snRNA", "MODIFIER", "non_coding_transcript_exon_variant")
CLASP1 = tr("CLASP1", "protein_coding", "MODIFIER", "intron_variant")


def clinvar(*genes):
    return ClinVarAssertion("1", "Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts", 2, None, genes)


def genes_for(transcripts, record=None):
    note = Annotation(None, transcripts, {}, record)
    return [g for g, _ in _gene_effects(note, record is not None, IMPACT, lambda hgnc, symbol: symbol)]


def test_the_list_holds_every_green_small_rna_gene_of_both_panels():
    green = set()
    for name in ("panelapp_au_fetal", "panelapp_uk_r21_478"):
        for g in json.loads((DEFAULT_DATA / "raw" / f"{name}.json").read_text(encoding="utf-8"))["genes"]:
            if g["confidence_level"] == "3" and g["gene_data"].get("biotype") in ("snRNA", "snoRNA", "ribozyme"):
                green.add(g["gene_data"]["gene_symbol"])
    assert green == set(IMPACT["rna_genes"])


def test_a_change_in_an_rna_gene_counts_with_and_without_clinvar():
    assert genes_for([RNU4ATAC, CLASP1]) == ["RNU4ATAC"]
    assert genes_for([RNU4ATAC, CLASP1], clinvar("RNU4ATAC", "CLASP1")) == ["RNU4ATAC"]  # not the gene it lies in
    # the type of RMRP differs between Ensembl releases, so the gene decides and not the type
    assert genes_for([tr("RMRP", "lincRNA", "MODIFIER", "non_coding_transcript_exon_variant")]) == ["RMRP"]


def test_other_non_coding_changes_stay_out():
    assert genes_for([tr("RNU4ATAC", "snRNA", "MODIFIER", "upstream_gene_variant")]) == []
    assert genes_for([tr("H19", "lincRNA", "MODIFIER", "non_coding_transcript_exon_variant")]) == []
    assert genes_for([CLASP1]) == []


def test_a_known_allele_goes_to_the_gene_clinvar_names():
    splice = tr("COL2A1", "protein_coding", "LOW", "splice_region_variant")
    other = tr("OTHER", "protein_coding", "LOW", "synonymous_variant")
    assert genes_for([splice, other], clinvar("COL2A1")) == ["COL2A1"]
    assert genes_for([splice, other]) == []
    deep = tr("CEP290", "protein_coding", "MODIFIER", "intron_variant")
    assert genes_for([deep, CLASP1], clinvar("CEP290")) == ["CEP290"]  # nothing stronger, so the intron counts
    missense = tr("GENE", "protein_coding", "MODERATE", "missense_variant")
    assert genes_for([missense, CLASP1], clinvar("GENE", "CLASP1")) == ["GENE"]


def test_the_text_does_not_speak_of_a_protein_for_an_rna_gene():
    class Audit:
        effects = {"RNU4ATAC": RNU4ATAC}

    class Gene:
        gene = "RNU4ATAC"
        models = [{"model": "recessive_homozygous", "origin": "both", "support": "supported", "alleles": ["k"]}]
    table = {"share_of_log_ratio": 0.5, "ratios": {"two_copies": {"changes": 4.0, "stops": 8.0}}}
    found = gene_evidence(Gene(), {"k": Audit()}, table)
    assert "RNA" in found["text"] and found["pattern"] == "two_copies/changes"


def test_the_clinvar_gene_names_are_read(tmp_path):
    import pysam

    from fgt.case.annotate import Annotator
    vcf = tmp_path / "clinvar.vcf"
    vcf.write_text('##fileformat=VCFv4.1\n##fileDate=2026-12-01\n##reference=GRCh37\n##contig=<ID=2>\n'
                   '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="s">\n##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="r">\n'
                   '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="g">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   '2\t122288506\t7\tG\tA\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;'
                   'GENEINFO=CLASP1:23332|RNU4ATAC:100151683\n', encoding="utf-8")

    class Resources:
        clinvar_vcf = Path(pysam.tabix_index(str(vcf), preset="vcf", force=True))
        genome_build = "GRCh37"
    found = Annotator(Resources(), None)._clinvar_assertion("2-122288506-G-A")
    assert found.stars == 2 and found.genes == ("CLASP1", "RNU4ATAC")
    assert found.to_dict()["genes"] == ["CLASP1", "RNU4ATAC"]


def test_the_server_script_turns_clinvar_on():
    text = (ROOT / "scripts" / "setup_vcf.sh").read_text(encoding="utf-8")
    settings = re.search(r"settings=\((.*?)\n\)", text, re.S)[1].split()
    names = [re.sub(r'^"?(\w+)=.*', r"\1", x) for x in settings if "=" in x]
    assert "FGT_CLINVAR_VCF" in names
    first, count = map(int, re.search(r'settings\[@\]:(\d+):(\d+)', text).groups())
    assert names[first:first + count] == ["FGT_GENOME_BUILD", "FGT_REFERENCE_FASTA", "FGT_VEP_CACHE", "FGT_VEP_CACHE_VERSION",
                                          "FGT_VEP_FORKS", "FGT_CLINVAR_VCF"]
