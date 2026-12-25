from fgt.recommend import recommend


def ids(kb, *labels):
    return [kb.ont.id_for_label(l) for l in labels]


def test_single_finding_fit_is_zero(kb, scorer):
    r = scorer.score(ids(kb, "Short femur"))
    assert abs(r.fit) < 1e-6


def test_syndromic_pattern_beats_isolated(kb, scorer):
    a = scorer.score(ids(kb, "Encephalocele", "Polycystic kidney dysplasia", "Postaxial polydactyly"))
    b = scorer.score(ids(kb, "Ventricular septal defect"))
    assert a.raw > b.raw
    assert a.group == "Multisystem" and b.group == "Cardiac"


def test_nongenetic_pattern_gives_microarray(kb, scorer, calibrator):
    s = scorer.score(ids(kb, "Mild fetal ventriculomegaly"))
    assert s.nongenetic_pattern == "Isolated mild ventriculomegaly"
    c = calibrator.calibrate(s.raw, s.group)
    assert recommend(s, c, cma_done=True).test == "microarray only"


def test_calibration_is_monotonic_and_bounded(calibrator):
    ps = [calibrator.calibrate(x, "CNS").probability for x in (-3, -1, 0, 1, 3)]
    assert ps == sorted(ps)
    c = calibrator.calibrate(0.0, "CNS")
    assert 0 <= c.low <= c.probability <= c.high <= 1


def test_drivers_name_genes(kb, scorer):
    r = scorer.score(ids(kb, "Short femur", "Femoral bowing", "Narrow chest", "Short ribs"))
    assert r.drivers and all(d.genes for d in r.drivers)
    assert abs(sum(d.share for d in scorer.score(ids(kb, "Short femur"), n_drivers=10**6).drivers) - 1) < 1e-2


def test_gene_ranking_and_candidates(kb, scorer):
    L = kb.ont.id_for_label
    terms = [L("Arthrogryposis multiplex congenita"), L("Cerebellar hypoplasia"), L("Intrauterine growth retardation")]
    r = scorer.score(terms, n_genes=None)
    genes = [h.gene for h in r.gene_ranking]
    assert len(genes) == len(set(genes)) and "ERCC2" in genes[:10]
    shares = [h.share for h in r.gene_ranking]
    assert shares == sorted(shares, reverse=True)
    c = scorer.score(terms, candidate_genes=["ERCC2", "FGFR3", "TTN"])
    assert [h.gene for h in c.gene_ranking][0] == "ERCC2" and len(c.gene_ranking) <= 3


def test_orpha_deletion_syndrome_genes_dropped(kb):
    # 1p36 deletion syndrome (ORPHA:1606): genes only 'Role in the phenotype of', not causal
    d = kb.diseases.get("ORPHA:1606")
    assert d is None or not d.genes
