"""How a variant's pattern moves a gene, and that it stays out of PP4 and out of the filters."""
import math
from types import SimpleNamespace as NS

import pytest

from fgt.case.shortlist import decide
from fgt.case.variant_evidence import gene_evidence, load_evidence, model_pattern
from fgt.kb import DEFAULT_DATA

GENE = "G"


def audits(*impacts):
    return {f"v{i}": NS(effects={GENE: NS(impact=x)}) for i, x in enumerate(impacts)}


def model(kind, **k):
    return {"model": kind, "support": "supported", "alleles": ["v0"], **k}


@pytest.mark.parametrize("m,impacts,expected", [
    (model("dominant", origin="de_novo"), ["HIGH"], ("new", "stops")),
    (model("dominant", origin="de_novo", support="uncertain"), ["HIGH"], ("one_unresolved", "stops")),
    (model("dominant", origin="maternal"), ["MODERATE"], ("one_inherited", "changes")),
    (model("dominant", origin="unresolved"), ["MODERATE"], ("one_unresolved", "changes")),
    (model("x_linked", origin="maternal"), ["HIGH"], ("x_from_mother", "stops")),
    (model("x_linked", origin="maternal", support="uncertain"), ["HIGH"], ("one_inherited", "stops")),
    (model("recessive_homozygous", origin="both"), ["MODERATE"], ("two_copies", "changes")),
    (model("recessive_homozygous", origin="unresolved"), ["MODERATE"], ("two_unproven", "changes")),
    (model("compound_heterozygous", phase="trans", alleles=["v0", "v1"]), ["MODERATE", "HIGH"], ("two_copies", "stops")),
    (model("compound_heterozygous", phase="unknown", alleles=["v0", "v1"]), ["MODERATE", "MODERATE"], ("two_unproven", "changes")),
])
def test_patterns(m, impacts, expected):
    assert model_pattern(m, audits(*impacts), GENE) == expected


@pytest.mark.parametrize("copies,support", [(1, "uncertain"), (2, "supported")])
def test_heterozygous_call_on_the_only_x_of_a_male_is_not_called_new(copies, support):
    pytest.importorskip("pysam")
    from fgt.case.candidates import _Inheritance
    from fgt.case.variants import Allele, Call

    m = NS(genome_build="GRCh37", members={"fetus": NS(affected=None), "mother": NS(affected=False), "father": NS(affected=False)},
           fetal_sex="male", relationships_verified=True)
    rules = _Inheritance(m, {"quality": {"parent_reference_min_gq": 20},
                             "frequency": {"max_one_allele_both_parents": 0.0005, "max_one_allele_parent_missing": 0.0001}})
    reference = Call("reference", "0/0", 0, 2, gq=99.0, dp=40, alt_reads=0, total_reads=40)
    fetus = Call("carrier", "0/1" if copies == 1 else "1/1", copies, 2, gq=99.0, dp=40, alt_reads=20 * copies, total_reads=40)
    found, _ = rules.one_allele(NS(allele=Allele("X", 50_000_000, "A", "G", [], fetus, {"mother": reference, "father": reference}), frequency=None))
    assert found["origin"] == "de_novo" and found["support"] == support


def test_a_carrier_allele_kept_for_clinvar_gets_no_lift():
    candidate = NS(gene=GENE, models=[model("known_pathogenic_allele", origin="maternal")])
    assert gene_evidence(candidate, audits("HIGH"), load_evidence(DEFAULT_DATA)[0])["added_to_score"] == 0


def test_best_model_counts_once_and_without_a_table_nothing_moves():
    table, problem = load_evidence(DEFAULT_DATA)
    assert table is not None and not problem
    candidate = NS(gene=GENE, models=[model("dominant", origin="de_novo"), model("recessive_homozygous", origin="unresolved")])
    got = gene_evidence(candidate, audits("HIGH"), table)
    assert got["pattern"] == "new/stops" and got["added_to_score"] == round(table["share_of_log_ratio"] * math.log(table["ratios"]["new"]["stops"]), 4)
    assert gene_evidence(candidate, audits("HIGH"), None)["added_to_score"] == 0


def test_table_makes_sense():
    r = load_evidence(DEFAULT_DATA)[0]["ratios"]
    assert r["new"]["stops"] > r["new"]["changes"] > 1 > r["one_inherited"]["changes"]
    assert all(v["stops"] > v["changes"] > 0 for v in r.values())


def test_shortlist_uses_the_final_score_and_the_right_cutoff():
    ranked = [{"gene": g, "v2_ranking_score": 0.0, "final_score": s} for g, s in (("A", 5.0), ("B", 3.0), ("C", 0.5))]
    calibration = {"target_coverage": 0.9, "studies": [], "max_genes": 10, "limitations": [],
                   "margin_cutoff": {"both_parents": 2.5, "not_both_parents": 5.0}, "n_fetuses": {"both_parents": 1, "not_both_parents": 1}}
    assert decide(ranked, calibration, "", ["x"], None, True)["genes"] == ["A", "B"]
    assert decide(ranked, calibration, "", ["x"], None, False)["genes"] == ["A", "B", "C"]
