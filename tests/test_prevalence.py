from fgt.annotations import load_orphanet_prevalence, parse_frequency

SAMPLE = """<?xml version="1.0"?>
<JDBOR><DisorderList count="1"><Disorder id="1"><OrphaCode>1860</OrphaCode>
<PrevalenceList count="2">
 <Prevalence id="1"><PrevalenceType><Name lang="en">Point prevalence</Name></PrevalenceType>
  <PrevalenceClass><Name lang="en">1-9 / 1 000 000</Name></PrevalenceClass><ValMoy>0.0</ValMoy></Prevalence>
 <Prevalence id="2"><PrevalenceType><Name lang="en">Prevalence at birth</Name></PrevalenceType>
  <PrevalenceClass><Name lang="en">1-9 / 100 000</Name></PrevalenceClass><ValMoy>3.3</ValMoy></Prevalence>
</PrevalenceList></Disorder></DisorderList></JDBOR>"""


def test_prevalence_prefers_birth_prevalence(tmp_path):
    # Hand-made sample in the Orphadata product9 layout; not checked against a live file.
    p = tmp_path / "prev.xml"
    p.write_text(SAMPLE)
    assert load_orphanet_prevalence(p) == {"ORPHA:1860": 5e-5}


def test_frequency_parsing():
    assert parse_frequency("HP:0040281") == 0.895
    assert parse_frequency("3/4") == 0.75
    assert parse_frequency("25%") == 0.25
    assert parse_frequency("") == 0.5
