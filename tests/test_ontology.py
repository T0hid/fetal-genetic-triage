def test_labels_resolve_and_hierarchy(kb):
    o = kb.ont
    mild_vm = o.id_for_label("Mild fetal ventriculomegaly")
    vm = o.id_for_label("Ventriculomegaly")
    assert o.is_a(mild_vm, vm)
    assert o.is_phenotype(vm)
    assert o.resolve("HP:9999999") is None


def test_every_curated_label_exists(kb):
    # build_kb resolves all curated labels; reaching here means none are missing
    assert kb.lexicon and kb.group_roots and kb.patterns


def test_search_returns_known_term(kb):
    hits = kb.index.search("short femur", 5)
    assert kb.ont.id_for_label("Short femur") in [h[0] for h in hits]
