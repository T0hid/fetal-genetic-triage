"""What the rule reader makes of the wording of a report. Each sentence is one that a reader could get wrong.

Expected findings are given as label: status. Any other finding that comes out as present or uncertain fails the test.
"""
import pytest

from fgt.extract import Finding
from fgt.extract.hybrid import HybridExtractor
from fgt.extract.llm import LLMClient
from fgt.extract.rules import RuleExtractor, _reconcile
from fgt.pipeline import Triage

P, A, U = "present", "absent", "uncertain"
VM, MVM, SF = "Ventriculomegaly", "Mild fetal ventriculomegaly", "Short fetal femur length"
FA, PE, HY = "Fetal ascites", "Fetal pleural effusion", "Hydrops fetalis"
CSP = "Absent septum pellucidum"

NORMAL_SCAN = (
    "Detailed anomaly scan at 20+3 weeks. Head: normal shape, cavum septum pellucidum seen, cerebellum and cisterna magna "
    "normal, lateral ventricles 6.2 mm, TCD 20.7 mm. Face: lips and nasal bone seen, normal profile. Heart: four chamber "
    "view, outflow tracts and three vessel view normal. Ductus arteriosus and aortic arch seen. Abdomen: stomach, both "
    "kidneys and bladder seen, three vessel cord. Spine: intact. Limbs: all long bones, hands and feet seen. FL 33 mm. "
    "Placenta anterior. Liquor normal. No structural abnormality seen.")

CASES = [
    # normal anatomy
    ("Cavum septum pellucidum seen.",{}),
    ("Cavum septum pellucidum normal.",{}),
    ("The cavum septum pellucidum was visualised and appears normal.",{}),
    ("CSP present.",{}),
    ("Cavum septi pellucidi present.",{}),
    ("Cavum septum pellucidum not seen.",{CSP:U}),
    ("CSP could not be seen.",{CSP:U}),
    ("Absent cavum septum pellucidum.",{CSP:P}),
    ("Absent CSP.",{CSP:P}),
    ("The cavum septum pellucidum was absent.",{CSP:P}),
    ("Large cavum septum pellucidum.",{"Cavum septum pellucidum":P}),
    ("Persistent cavum septum pellucidum.",{"Cavum septum pellucidum":P}),
    ("The ductus arteriosus is normal.",{}),
    ("Long bone tibia normal.",{}),
    ("No hydrops, short femur noted.",{HY:A,SF:P}),
    ("No hydrops, short femur.",{HY:A,SF:U}),
    ("No ventriculomegaly, bilateral talipes noted.",{VM:A,"Bilateral talipes equinovarus":P}),
    ("No ventriculomegaly, bilateral talipes.",{VM:A,"Bilateral talipes equinovarus":P}),
    ("Bladder not visualised, anhydramnios.",{"Anhydramnios":P}),
    ("Stomach not seen, polyhydramnios.",{"Polyhydramnios":P}),
    ("Hands not opening, clenched hands bilaterally.",{"Hand clenching":P}),
    ("No hydrops, ascites or pleural effusion.",{HY:A,FA:A,PE:A}),
    ("No hydrops, ascites, pleural effusion, skin oedema or pericardial effusion.",{HY:A,FA:A,PE:A,"Fetal skin edema":A,"Fetal pericardial effusion":A}),
    ("No evidence of cleft lip, micrognathia or hypertelorism.",{"Cleft lip":A,"Micrognathia":A,"Hypertelorism":A}),
    ("No hydrops, no ascites, no pleural effusion.",{HY:A,FA:A,PE:A}),
    ("No hydrops, no ascites, short femur.",{HY:A,FA:A,SF:P}),
    ("There is no polyhydramnios and the femurs are bowed.",{"Polyhydramnios":A,"Femoral bowing":P}),
    ("No ascites and pleural effusion.",{FA:A,PE:A}),
    ("No cleft lip. Micrognathia present.",{"Cleft lip":A,"Micrognathia":P}),
    ("Previous child had spina bifida.",{}),
    ("Sibling with polydactyly.",{}),
    ("Maternal history of clubfoot.",{}),
    ("Family history: previous pregnancy with hydrops fetalis.",{}),
    ("Family history of cleft palate in the mother.",{}),
    ("Mother has a ventricular septal defect.",{}),
    ("Mother reports reduced fetal movements.",{"Decreased fetal movement":P}),
    ("Previous pregnancy with hydrops fetalis. Current scan: short femur.",{SF:P}),
    ("Previous child had spina bifida, this fetus has short femurs.",{SF:P}),
    ("Previous scan showed short femur.",{SF:P}),
    ("The mother had a scan showing short femur.",{SF:P}),
    ("In her previous pregnancy, multiple anomalies were detected in the fetus at 22 weeks, the main being micrognathia, short limbs, and arthrogryposis.",{}),
    ("Family history:\nPrevious child with spina bifida.\nCousin with cleft lip.\n\nFindings:\nShort femur.",{SF:P}),
    ("OBSTETRIC HISTORY\nHydrops fetalis at 24 weeks, stillborn.\nFINDINGS\nPolyhydramnios.",{"Polyhydramnios":P}),
    ("Spina bifida excluded.",{"Spina bifida":A}),
    ("Spina bifida has been excluded.",{"Spina bifida":A}),
    ("Hydrops ruled out.",{HY:A}),
    ("Spina bifida cannot be excluded.",{"Spina bifida":U}),
    ("Cannot exclude a small VSD.",{"Ventricular septal defect":U}),
    ("Spina bifida has not been excluded.",{"Spina bifida":U}),
    ("MRI to exclude agenesis of the corpus callosum.",{"Agenesis of corpus callosum":U}),
    ("Ventricles normal, cerebellum 22 mm.",{}),
    ("Lateral ventricles are normal and the cerebellum measures 21 mm.",{}),
    ("Lateral ventricles normal, cerebellum 22 mm, cisterna magna 6 mm.",{}),
    ("Lateral ventricles and cavum septum pellucidum normal, TCD 21 mm.",{}),
    ("Right atrium normal, IVC 12 mm.",{}),
    ("Right atrium enlarged, 14 mm.",{}),
    ("Left atrium normal. Aortic root 12 mm.",{}),
    ("Lateral ventricle atrium 11 mm.",{MVM:P}),
    ("Lateral ventricles 9 mm on the left and 13 mm on the right.",{MVM:P}),
    ("Bilateral ventriculomegaly, atria 12 mm.",{MVM:P}),
    ("Lateral ventricles measuring 17 mm on the left and 14 mm on the right.",{VM:P}),
    ("Ventricular width 12 mm.",{}),
    ("NT 4.2 mm.",{"Increased nuchal translucency":P}),
    ("NT normal, CRL 5 mm.",{}),
    ("NT 1.8 mm.",{}),
    ("Increased nuchal translucency of 5.1mm at 12+3 weeks.",{"Increased nuchal translucency":P}),
    ("FL normal, HC below 3rd centile.",{"Decreased fetal head circumference":P}),
    ("FL and HC below the 3rd centile.",{"Decreased fetal head circumference":P,SF:P}),
    ("FL below the 3rd centile.",{SF:P}),
    ("Femur length 25 mm (<3rd centile).",{SF:P}),
    ("FL not below the 3rd centile.",{}),
    ("Limbs are not short.",{"Short long bone":A}),
    ("No limb shortening.",{"Short long bone":A}),
    ("Femurs appear short and bowed.",{SF:P,"Femoral bowing":P}),
    ("No abnormality detected apart from echogenic bowel.",{"Echogenic fetal bowel":P}),
    ("No other abnormality. Omphalocele containing liver.",{"Omphalocele":P}),
    ("Not only ventriculomegaly but also agenesis of the corpus callosum.",{VM:P,"Agenesis of corpus callosum":P}),
    ("Left congenital diaphragmatic hernia, not isolated.",{"Congenital diaphragmatic hernia":P}),
    ("No change in the ventriculomegaly.",{VM:P}),
    ("Cleft lip: none. Hydrops: no. Ventriculomegaly: absent.",{"Cleft lip":A,HY:A,VM:A}),
    ("Cleft lip: not seen.",{"Cleft lip":A}),
    ("Ventriculomegaly, hydrops and ascites were not seen.",{VM:A,HY:A,FA:A}),
    ("Short femur, stomach not seen.",{SF:P}),
    ("Polyhydramnios and stomach not seen.",{"Polyhydramnios":P}),
    ("VSD was seen and polydactyly was not seen.",{"Ventricular septal defect":P,"Polydactyly":A}),
    ("No evidence of\nhydrops. Short femur.",{HY:A,SF:P}),
    ("no hydrops\nshort femur\ntalipes",{HY:A,SF:P,"Talipes equinovarus":P}),
    ("Possible cleft lip. Suspected omphalocele. ?talipes. Micrognathia?",{"Cleft lip":U,"Omphalocele":U,"Talipes equinovarus":U,"Micrognathia":U}),
    ("Cleft lip and palate not seen.",{"Cleft lip":A}),
    ("No VSD seen, omphalocele present.",{"Ventricular septal defect":A,"Omphalocele":P}),
    ("No hydrops seen, short femur.",{HY:A,SF:P}),
    ("No fetal movements seen.",{"Decreased fetal movement":P}),
    ("Relative macrocephaly.",{"Relative macrocephaly":P}),
    ("During her third pregnancy, a routine ultrasound at 25 weeks suggested hydrops abdominis.",{FA:P}),
    ("Short femur. Wasn't able to see the hands. Ascites isn't seen.",{SF:P,FA:A}),
    ("Heart: normal. Kidneys: echogenic kidneys.",{"Abnormal heart morphology":A,"Hyperechogenic kidneys":P}),
    ("Hydrocephalus? Encephalocele not visualised but cannot be excluded.", {"Hydrocephalus": U, "Encephalocele": U}),
    ("NT at 12+4 weeks was 6.1 mm.", {"Increased nuchal translucency": P}),
    ("Ventricles: right 12 mm, left 10 mm.", {MVM: P}),
    ("Lateral ventricle: 7 mm. Cisterna magna: 5 mm.", {}),
    ("Her previous son was born with bilateral talipes; no talipes seen on this scan.", {"Talipes equinovarus": A}),
    ("Hydrops not present previously, now marked ascites.", {HY: A, FA: P}),
    ("Unremarkable apart from bilateral pyelectasis.", {"Fetal pyelectasis": P}),
]


@pytest.fixture(scope="module")
def triage():
    return Triage()


def read(kb, text):
    got: dict[str, list[str]] = {}
    ex = RuleExtractor(kb).extract(text)
    for f in ex.findings:
        got.setdefault(f.label, []).append(f.status)
    return got, ex


@pytest.mark.parametrize("text, expected", CASES, ids=[t[:60].replace("\n", " / ") for t, _ in CASES])
def test_wording(kb, text, expected):
    got, _ = read(kb, text)
    assert {k: got.get(k) for k in expected} == {k: [v] for k, v in expected.items()}
    assert [k for k, v in got.items() if k not in expected and v != [A]] == []


def test_a_normal_scan_has_no_finding(kb, triage):
    got, ex = read(kb, NORMAL_SCAN)
    assert ex.present() == [] and ex.uncertain() == [] and got
    assert triage.run(NORMAL_SCAN)["test_pathway"]["answer"]["word"] == "Review required"


@pytest.mark.parametrize("text, weeks", [
    ("NT scan at 12+2 weeks was normal. Anomaly scan today at 21+4 weeks shows short femur.", 21.57),
    ("Short femur seen at 20+1 weeks. Repeat scan at 28 weeks recommended.", 20.14),
    ("Gestational age 24+3. FL 38 mm (22 weeks). HC corresponds to 23+1 weeks.", 24.43),
    ("Seen at 20/40. Previous baby delivered at 36 weeks.", 20.0),
    ("Scan at 19 weeks 5 days. We will review in 4 weeks.", 19.71),
    ("Ultrasound at 30, 2/7 wk. MRI at 31, 1/7 wk showed syndactyly.", 31.14),
    ("The ultrasound in the 24th week of gestation showed ascites.", 24.0),
    ("Omphalocele. No dating given.", None),
])
def test_the_age_is_the_one_at_the_scan(kb, text, weeks):
    assert read(kb, text)[1].ga_weeks == (None if weeks is None else pytest.approx(weeks, abs=0.01))


def test_warnings_name_what_was_left_out_or_not_clear(kb):
    w = " ".join(read(kb, "Previous child had spina bifida. No hydrops, short femur. NT at 12+0 weeks. Scan at 21+0 weeks.")[1].warnings)
    assert "earlier pregnancy: Spina bifida" in w and 'covers: short femur' in w and "12+0, 21+0" in w
    assert "more than one fetus" in " ".join(read(kb, "Twin 1 normal. Twin 2 has cystic hygroma.")[1].warnings)
    assert read(kb, "Short femur at 20 weeks.")[1].warnings == []


def test_an_ai_reader_cannot_turn_normal_anatomy_into_a_finding(kb):
    csp = kb.ont.id_for_label("Cavum septum pellucidum")

    def left(words):
        return _reconcile(kb, [Finding(csp, "", P, words, 20.0, "llm")])
    assert left("Cavum septum pellucidum seen") == []
    assert len(left("Persistent cavum septum pellucidum")) == 1


def test_the_hybrid_reader_passes_the_warnings_on(kb, monkeypatch):
    monkeypatch.setattr(LLMClient, "chat_json", lambda *a, **k: {"gestational_age_weeks": 21.0, "findings": []})
    ex = HybridExtractor(kb, [LLMClient("http://localhost/v1", "m")]).extract("Previous child had spina bifida. Scan at 21 weeks.")
    assert ex.present() == [] and any("Spina bifida" in w for w in ex.warnings)
