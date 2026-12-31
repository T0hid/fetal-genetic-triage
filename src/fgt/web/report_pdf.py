"""Clinical-style PDF of one triage result, built locally with ReportLab.

Fonts (SIL OFL 1.1, in pdf_fonts/): Newsreader, Schibsted Grotesk, Martian Mono.
The logo is drawn here as vector shapes (original mark, see draw_logo).
"""
from __future__ import annotations

import datetime as dt
import io
import re
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle)

FONTS = Path(__file__).resolve().parent / "pdf_fonts"
INK = colors.HexColor("#17191c")
INK2 = colors.HexColor("#474c55")
INK3 = colors.HexColor("#62676f")
LINE = colors.HexColor("#e0dcd3")
PAPER = colors.HexColor("#f4f2ed")
ACC = colors.HexColor("#22406b")
ACC_SOFT = colors.HexColor("#e6ecf5")
SIG = colors.HexColor("#a4472a")
WARN = colors.HexColor("#7f5200")
WARN_SOFT = colors.HexColor("#f8eed9")

_REGISTERED = False


def _fonts() -> None:
    global _REGISTERED
    if _REGISTERED:
        return
    for name, file in [("Serif", "Newsreader-Regular"), ("Serif-Medium", "Newsreader-Medium"),
                       ("Serif-Italic", "Newsreader-Italic"), ("Sans", "SchibstedGrotesk-Regular"),
                       ("Sans-Medium", "SchibstedGrotesk-Medium"), ("Sans-Bold", "SchibstedGrotesk-SemiBold"),
                       ("Mono", "MartianMono-Regular")]:
        pdfmetrics.registerFont(TTFont(name, str(FONTS / f"{file}.ttf")))
    pdfmetrics.registerFontFamily("Sans", normal="Sans", bold="Sans-Bold", italic="Sans", boldItalic="Sans-Bold")
    pdfmetrics.registerFontFamily("Serif", normal="Serif", bold="Serif-Medium", italic="Serif-Italic",
                                  boldItalic="Serif-Italic")
    _REGISTERED = True


def draw_logo(c, x: float, y: float, size: float) -> None:
    """Original mark: an ink-blue tile with an ultrasound sector and one copper finding."""
    s = size / 32.0
    c.saveState()
    c.setFillColor(ACC)
    c.roundRect(x, y, size, size, 7 * s, stroke=0, fill=1)
    c.setStrokeColor(colors.white)
    c.setLineWidth(2.2 * s)
    c.setLineCap(1)
    c.setLineJoin(1)
    # sector: apex at top centre (PDF y grows upwards), arc centred on the apex
    r = 17.68
    p = c.beginPath()
    p.moveTo(x + 16 * s, y + 25 * s)
    p.arcTo(x + (16 - r) * s, y + (25 - r) * s, x + (16 + r) * s, y + (25 + r) * s, startAng=241.3, extent=57.4)
    p.close()
    c.drawPath(p, stroke=1, fill=0)
    c.setFillColor(colors.HexColor("#e7966f"))
    c.circle(x + 16 * s, y + 15 * s, 2.6 * s, stroke=0, fill=1)
    c.restoreState()


def _styles():
    base = dict(fontName="Sans", fontSize=9, leading=13, textColor=INK2)
    S = {
        "body": ParagraphStyle("body", **base),
        "small": ParagraphStyle("small", **{**base, "fontSize": 7.5, "leading": 10.5, "textColor": INK3}),
        "label": ParagraphStyle("label", **{**base, "fontName": "Sans-Bold", "fontSize": 6.5, "leading": 9,
                                           "textColor": INK3}),
        "value": ParagraphStyle("value", **{**base, "fontName": "Sans-Medium", "fontSize": 9.5, "leading": 12,
                                           "textColor": INK}),
        "h1": ParagraphStyle("h1", fontName="Serif", fontSize=20, leading=23, textColor=INK),
        "h2": ParagraphStyle("h2", fontName="Serif-Medium", fontSize=13, leading=16, textColor=INK,
                             spaceBefore=4, spaceAfter=6),
        "num": ParagraphStyle("num", fontName="Mono", fontSize=7, leading=9, textColor=SIG),
        "big": ParagraphStyle("big", fontName="Serif", fontSize=40, leading=40, textColor=INK),
        "test": ParagraphStyle("test", fontName="Serif", fontSize=15, leading=19, textColor=INK),
        "yield": ParagraphStyle("yield", **{**base, "fontSize": 10, "leading": 20}),
        "verdict": ParagraphStyle("verdict", fontName="Serif-Medium", fontSize=30, leading=32, textColor=INK),
        "verdict_long": ParagraphStyle("verdict_long", fontName="Serif-Medium", fontSize=19, leading=22, textColor=INK),
        "cell": ParagraphStyle("cell", **{**base, "fontSize": 8.5, "leading": 11}),
        "cellb": ParagraphStyle("cellb", **{**base, "fontName": "Sans-Medium", "fontSize": 8.5, "leading": 11,
                                           "textColor": INK}),
        "quote": ParagraphStyle("quote", fontName="Serif-Italic", fontSize=9, leading=11.5, textColor=INK2),
        "mono": ParagraphStyle("mono", fontName="Mono", fontSize=6.5, leading=9, textColor=INK3),
        "src": ParagraphStyle("src", fontName="Sans", fontSize=8.5, leading=12.5, textColor=INK2),
        "right": ParagraphStyle("right", **{**base, "fontSize": 7.5, "leading": 10, "textColor": INK3,
                                           "alignment": TA_RIGHT}),
    }
    return S


def _p(text, style) -> Paragraph:
    return Paragraph(escape(str(text)) if text is not None else "", style)


def _section(n: str, title: str, S) -> Table:
    t = Table([[_p(n, S["num"]), _p(title, S["h2"])]], colWidths=[9 * mm, None])
    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "BASELINE"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 0), ("TOPPADDING", (0, 0), (-1, -1), 6)]))
    return t


def _ga(w):
    if w is None:
        return "Not stated"
    wk = int(w)
    d = round((w - wk) * 7)
    return f"{wk + 1}+0 weeks" if d == 7 else f"{wk}+{d} weeks"


def _date(s: str | None) -> str:
    if not s:
        return "Not given"
    try:
        return dt.date.fromisoformat(s).strftime("%d %b %Y")
    except ValueError:
        return s


def build_pdf(res: dict, patient: dict, report_text: str | None = None) -> bytes:
    _fonts()
    S = _styles()
    buf = io.BytesIO()
    now = dt.datetime.now()
    margin = 16 * mm
    W, H = A4
    CW = W - 2 * margin
    name = (patient.get("name") or "").strip()

    def on_page(c, doc):
        c.saveState()
        # header
        draw_logo(c, margin, H - margin - 8 * mm, 8 * mm)
        c.setFont("Serif", 13)
        c.setFillColor(INK)
        c.drawString(margin + 11 * mm, H - margin - 5.6 * mm, "Fetal Genetic Triage")
        c.setFont("Sans", 7.5)
        c.setFillColor(INK3)
        right = f"{name}  ·  " if name and doc.page > 1 else ""
        c.drawRightString(W - margin, H - margin - 5.6 * mm, f"{right}Generated {now.strftime('%d %b %Y, %H:%M')}")
        c.setStrokeColor(LINE)
        c.setLineWidth(0.6)
        c.line(margin, H - margin - 11 * mm, W - margin, H - margin - 11 * mm)
        # footer
        c.line(margin, margin + 6 * mm, W - margin, margin + 6 * mm)
        c.setFont("Sans", 7)
        c.drawRightString(W - margin, margin + 2 * mm, f"Page {doc.page}")
        c.restoreState()

    doc = SimpleDocTemplate(buf, pagesize=A4, leftMargin=margin, rightMargin=margin,
                            topMargin=margin + 16 * mm, bottomMargin=margin + 12 * mm,
                            title=f"Genetic triage report {res.get('case_id', '')}".strip(),
                            author="Fetal Genetic Triage", subject="Fetal genetic triage report",
                            creator="Fetal Genetic Triage")
    lk, rc, sc = res["likelihood"], res["recommendation"], res["score"]
    tp = res.get("test_pathway") or {}
    msac = tp.get("msac")
    pk = res["referral_packet"]
    ph, gl = pk["phenotype"], pk["gene_list"]
    pct = lambda v: "not estimated" if v is None else f"{v * 100:.0f}%"  # noqa: E731
    story = []

    if tp.get("withheld"):
        story = [_p("Review required", S["h1"]), _p(tp["summary"], S["body"]),
                 _p(res["case_id"], S["label"])]
        for finding in res["findings"]:
            story.append(_p(f"{finding['status']} | {finding['label']} | {finding['hpo_id']}", S["body"]))
        doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
        return buf.getvalue()
    story.append(_p("Draft genetic referral packet", S["h1"]))
    story.append(Spacer(1, 1.5 * mm))
    story.append(_p("Before sequencing: no genes or variants are known yet. Page 1 gives the three answers; "
                    "the details follow.", S["body"]))
    story.append(Spacer(1, 5 * mm))

    # patient block
    cma = "Reported normal" if patient.get("cma_done") else "Not done or not normal"
    cells = [("Patient", name or "Not given"), ("Date of birth", _date(patient.get("dob"))),
             ("Scan date", _date(patient.get("scan_date"))), ("Gestational age", _ga(res.get("gestational_age_weeks"))),
             ("Case reference", res.get("case_id", "")), ("Requesting clinician", patient.get("clinician") or "Not given"),
             ("Chromosomal microarray", cma), ("Report date", now.strftime("%d %b %Y"))]
    rows, row = [], []
    for k, v in cells:
        row.append([_p(k.upper(), S["label"]), _p(v, S["value"])])
        if len(row) == 4:
            rows.append(row)
            row = []
    pt = Table(rows, colWidths=[CW / 4] * 4)
    pt.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), PAPER), ("BOX", (0, 0), (-1, -1), 0.6, LINE),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, LINE), ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 8), ("RIGHTPADDING", (0, 0), (-1, -1), 6),
        ("TOPPADDING", (0, 0), (-1, -1), 7), ("BOTTOMPADDING", (0, 0), (-1, -1), 8)]))
    story += [pt, Spacer(1, 6 * mm)]

    # ------------------------------------------------ the three answers (same as the web page, main pathway)
    q = lambda n, t: Paragraph(f"<font name='Sans-Bold' color='#22406b'>{n}</font>&nbsp;&nbsp;{escape(t.upper())}", S["label"])  # noqa: E731

    def verdict_block(a, y):
        tone = {"yes": "#2f6b4f", "maybe": "#7f5200", "no": "#474c55"}[a["tone"]]
        short = len(a["word"]) <= 5
        top = Table([[Paragraph(f"<font color='{tone}'>{escape(a['word'])}</font>", S["verdict"] if short else S["verdict_long"]),
                      [Paragraph(f"Expected yield{'' if ' to ' in y['label'] else ' about'} <font name='Serif-Medium' size='16' color='#17191c'>"
                                 f"{escape(y['label'])}</font>", S["yield"]), _p(y["meaning"], S["small"])]]],
                    colWidths=[(30 if short else 52) * mm, None])
        top.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                                 ("RIGHTPADDING", (0, 0), (-1, -1), 0), ("TOPPADDING", (0, 0), (-1, -1), 0),
                                 ("BOTTOMPADDING", (0, 0), (-1, -1), 0)]))
        return [top, Spacer(1, 2.5 * mm), _p(a["reason"], S["value"])]

    def decision_rows(d):
        if not d:
            return []
        say = {"not_confirmed": "If {} is not confirmed", "confirmed": "If {} is confirmed",
               "ruled_out": "If {} is ruled out", "also_seen": "If a scan also shows {}"}
        out = [Spacer(1, 2 * mm), Paragraph(f"<b>{escape(d['title'])}.</b> {escape(d['text'])} Cut-offs: "
                                            f"{d['consider']:.0%} and {d['sequence']:.0%}.", S["small"])]
        ch = sorted(d["changes"], key=lambda c: c["kind"] == "also_seen")[:3]
        if ch:
            out.append(_p("What would change the answer: " + "; ".join(
                f"{say[c['kind']].format(c['label'])}: {c['answer']} ({c['probability']:.0%})" for c in ch) + ".",
                S["small"]))
        return out

    def box(rows):
        ab = Table([[x] for x in rows], colWidths=[CW])
        ab.setStyle(TableStyle([("BOX", (0, 0), (-1, -1), 0.6, LINE), ("LINEBELOW", (0, 0), (-1, -2), 0.6, LINE),
                                ("LEFTPADDING", (0, 0), (-1, -1), 12), ("RIGHTPADDING", (0, 0), (-1, -1), 12),
                                ("TOPPADDING", (0, 0), (-1, -1), 10), ("BOTTOMPADDING", (0, 0), (-1, -1), 11)]))
        return ab

    trio = lambda t: " Trio means the baby and both parents are tested together." if re.search(r"trio", t, re.I) else ""  # noqa: E731
    answers = []
    if tp:
        answers.append([q("1", "Sequencing triage for review"), Spacer(1, 2.5 * mm)]
                       + verdict_block(tp["answer"], tp["yield"]) + decision_rows(tp.get("decision")))
        answers.append([q("2", "Proposed tests for review"), Spacer(1, 2.5 * mm), _p(tp["summary"], S["test"]), Spacer(1, 2 * mm),
                        _p("Step-by-step plan in section 1." + trio(tp["summary"]), S["small"])])
    funded_page = bool(tp and msac and tp.get("mode") == "funded_genome")
    answers.append([q(str(len(answers) + 1), "What the lab gets"), Spacer(1, 2.5 * mm),
                    _p("This packet: the test plan (section 1), how the numbers were worked out (2), matching "
                       "conditions (3), " + ("the gene list (4)" if gl["given"] else "why no gene list is given (4)")
                       + " and the findings coded in HPO (5)."
                       + (" The last page has the separate funded genome check (MSAC 1793 deferred)." if funded_page else ""),
                       S["body"])])
    story += [box(answers)]
    if sc.get("nongenetic_pattern"):
        story += [Spacer(1, 3 * mm), Paragraph(f"<b>Known low-yield pattern:</b> {escape(sc['nongenetic_pattern'])}.", S["body"])]
    story += [PageBreak()]

    def table(data, widths, extra=()):
        t = Table(data, colWidths=widths, repeatRows=1)
        st = [("LINEBELOW", (0, 0), (-1, 0), 0.8, INK3), ("VALIGN", (0, 0), (-1, -1), "TOP"),
              ("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 6),
              ("TOPPADDING", (0, 0), (-1, -1), 4), ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]
        st += [("LINEBELOW", (0, i), (-1, i), 0.4, LINE) for i in range(1, len(data))]
        t.setStyle(TableStyle(st + list(extra)))
        return t

    act = {"first": "Do first", "next": "Then", "parallel": "Same time as microarray",
           "if_normal": "If previous test normal", "consider": "Consider", "optional": "Optional",
           "not_needed": "Not suggested now", "done": "Done or covered", "with_exome": "Only with exome (option B)"}

    def plan(steps, n, title):
        data = [[_p(h, S["label"]) for h in ("ORDER", "TEST", "ADVICE", "FINDS CAUSE*", "WHY")]]
        for st in steps:
            data.append([_p(str(st["order"]) if st["order"] else "-", S["cellb"]), _p(st["test"], S["cellb"]),
                         _p(act.get(st["action"], st["action"]), S["cell"]),
                         _p("-" if st["finds_cause"] is None else pct(st["finds_cause"]), S["cell"]),
                         [_p(r, S["small"]) for r in st["reasons"][:2]]])
        srcs = sorted({d for st in steps for d in st["sources"]})
        return [_section(n, title, S), _p(f"Phenotype group: {tp['group']}.", S["small"]), Spacer(1, 2 * mm),
                table(data, [13 * mm, 38 * mm, 30 * mm, 20 * mm, None]),
                _p("* Chance this step finds the cause if the earlier steps were normal. Sources: "
                   + ", ".join("doi:" + d for d in srcs) + ".", S["small"]), Spacer(1, 5 * mm)]

    story += [_p("DETAILS", S["label"]), Spacer(1, 1 * mm)]
    if tp:
        story += plan(tp["steps"], "1", "Step-by-step test plan")

    # 2 numbers
    if tp:
        sh, mono = tp["shares"], tp["monogenic"]
        lead = "before any test" if sh["aneuploidy_known"] else "if the chromosome count is normal"
        if sh.get("after_low_chance_nipt"):
            lead += "; the low-chance NIPT is not included"
        story += [_section("2", "How the numbers were worked out", S)]
        story += [_p(f"Expected yield{'' if ' to ' in tp['yield']['label'] else ' about'} {tp['yield']['label']}. {tp['yield']['per100']}", S["small"])]
        story += [_p(f"Likely type of cause ({lead}): whole chromosome {pct(sh['aneuploidy'])}, small missing or extra "
                     f"piece {pct(sh['cnv'])}, single gene {pct(sh['monogenic'])}, not found by these tests "
                     f"{pct(sh['not_found'])}.", S["small"]),
                  _p(f"Single-gene estimate {pct(mono['probability'])} (range {pct(mono['low'])} to "
                     f"{pct(mono['high'])}). {mono['how']} {mono['note']}".strip(), S["small"])]
        if not lk.get("fixed"):  # soft markers alone use a published rate, not the phenotype score
            story += [_p(f"Phenotype score {pct(lk['probability'])} (95% range {pct(lk['low'])} to {pct(lk['high'])}) "
                     + (f"against a {lk['group']} group average of {pct(lk['group_yield'])}. "
                        if lk.get("group_yield_significant", True) else
                        f"against the {lk['group']} group, whose published added yield is not "
                        f"distinguishable from zero (p = {lk.get('group_p', '')}). ")
                     + f"It moves the single-gene estimate up or down; it is not a separate yield. "
                     f"{lk['note']}", S["small"])]
        story += [Spacer(1, 5 * mm)]

    # 3 conditions
    drv = sc.get("drivers") or []
    data = [[_p(h, S["label"]) for h in ("SHARE", "CONDITION", "GENES", "MATCHED FINDINGS")]]
    for d in drv:
        share = d["share"] * 100
        genes = ", ".join(d["genes"][:8]) + (f" +{len(d['genes']) - 8}" if len(d["genes"]) > 8 else "")
        data.append([_p(f"{share:.1f}%" if share < 10 else f"{share:.0f}%", S["cellb"]),
                     [_p(d["name"], S["cellb"]), _p(d["disease_id"], S["mono"])],
                     Paragraph(f"<font name='Mono' size='6.5'>{escape(genes)}</font>", S["cell"]),
                     _p(", ".join(d["matched"]) or "None", S["cell"])])
    if len(data) == 1:
        data.append(["", _p("No conditions match the current findings.", S["cell"]), "", ""])
    story += [_section("3", "Conditions that best match", S),
              _p("Share of the fit among single-gene conditions in public databases (Orphanet and OMIM). "
                 "A ranking aid, not a diagnosis.", S["small"]), Spacer(1, 2 * mm),
              table(data, [16 * mm, 64 * mm, 38 * mm, None]), Spacer(1, 5 * mm)]

    # 4 gene list before testing
    inh = ", ".join(f"{m} {v * 100:.0f}%" for m, v in pk["inheritance_share"].items())
    story += [_section("4", "Gene list before testing", S), _p(gl["reason"], S["small"])]
    if gl["warning"]:
        checks = f" Not mentioned in the report: {', '.join(gl['check_on_scan'])}." if gl["check_on_scan"] else ""
        story += [Spacer(1, 1 * mm), Paragraph(f"<b>Few findings.</b> {escape(gl['warning'] + checks)}", S["small"])]
    if gl["given"]:
        top = gl["genes"][:gl["top_group"]]
        data = [[_p(h, S["label"]) for h in ("ORDER", "GENE", "INHERITANCE", "BEST-MATCHING CONDITION", "FITS")]]
        for g in top:
            data.append([_p(str(g["position"]), S["cell"]), Paragraph(f"<font name='Mono' size='8'>{escape(g['gene'])}</font>", S["cell"]),
                         _p(", ".join(g.get("inheritance") or []) or "Not annotated", S["cell"]),
                         _p(g.get("condition") or "None catalogued", S["cell"]),
                         _p(", ".join((g.get("matched_findings") or [])[:4]) or "-", S["small"])])
        story += [_p(f"{gl['n_genes']} genes in order for this fetus: the PanelApp fetal anomaly genes"
                     + (f" and {gl['n_outside_panel']} other strong match{'' if gl['n_outside_panel'] == 1 else 'es'}" if gl["n_outside_panel"] else "")
                     + f". The first {len(top)} are below; the full list is in the case file. {gl['reliability']['text']} {gl['note']}", S["small"])]
        if inh:
            story += [_p(f"How the findings fit each inheritance pattern: {inh}.", S["small"])]
        story += [Spacer(1, 2 * mm), table(data, [14 * mm, 24 * mm, 34 * mm, 58 * mm, None])]
    story += [Spacer(1, 5 * mm)]

    # 5 findings
    order = {"present": 0, "uncertain": 1, "absent": 2}
    finds = sorted(res["findings"], key=lambda f: order.get(f["status"], 3))
    data = [[_p(h, S["label"]) for h in ("STATUS", "FINDING AND HPO CODE", "BODY SYSTEM", "WORDS IN THE REPORT")]]
    for f in finds:
        col = {"present": ACC, "uncertain": WARN, "absent": INK3}.get(f["status"], INK3)
        data.append([_p(f["status"].capitalize(), ParagraphStyle("st", parent=S["cellb"], textColor=col)),
                     [_p(f["label"], S["cellb"]), _p(f["hpo_id"], S["mono"])],
                     _p(f.get("group") or "Other", S["cell"]),
                     _p(f"“{f['evidence']}”" if f.get("evidence") else "Added by clinician", S["quote"])])
    if len(data) == 1:
        data.append([_p("No findings.", S["cell"]), "", "", ""])
    n = lambda s: sum(1 for f in finds if f["status"] == s)  # noqa: E731
    story += [_section("5", "Findings from the report", S),
              _p(f"{n('present')} present, {n('absent')} looked for and not seen, {n('uncertain')} uncertain. "
                 "Coded with the Human Phenotype Ontology (HPO).", S["small"]), Spacer(1, 2 * mm),
              table(data, [20 * mm, 58 * mm, 31 * mm, None]), Spacer(1, 5 * mm)]

    # 6 guidelines and limits
    if tp:
        story += [_section("6", "Guidelines and limits", S)]
        for g in tp.get("guidelines", []):
            ref = f"doi:{g['doi']}" if g.get("doi") else g.get("url", "")
            story += [_p(f"{g['body']}. {ref}", S["small"])]
        lim = list(dict.fromkeys(list(rc.get("caveats") or []) + list(tp["limits"])))
        story += [Spacer(1, 1.5 * mm)] + [_p("• " + x, S["small"]) for x in lim] + [Spacer(1, 5 * mm)]

    # 7 source text
    if report_text and report_text.strip():
        txt = escape(report_text.strip()).replace("\n", "<br/>")
        rbox = Table([[Paragraph(txt, S["src"])]], colWidths=[CW])
        rbox.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), PAPER), ("BOX", (0, 0), (-1, -1), 0.6, LINE),
                                 ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                                 ("TOPPADDING", (0, 0), (-1, -1), 8), ("BOTTOMPADDING", (0, 0), (-1, -1), 8)]))
        story += [_section("7", "Imaging report as analysed", S), rbox, Spacer(1, 5 * mm)]

    story += [_section("", "Methods and credits", S),
              _p("Calibration anchor: Mellis et al. 2022, Prenatal Diagnosis, doi:10.1002/pd.6115. "
                 "Likelihood ratios in the spirit of LIRICAL, Robinson et al. 2020, doi:10.1016/j.ajhg.2020.06.021. "
                 "Negation: NegEx, Chapman et al. 2001, doi:10.1006/jbin.2001.1029. "
                 "Export format: GA4GH Phenopacket v2, Jacobsen et al. 2022, doi:10.1038/s41587-022-01357-4.", S["small"]),
              Spacer(1, 2 * mm), _p(res.get("attribution", ""), S["small"])]

    # last page: funded genome check (MSAC 1793 deferred), only when downloaded from that tab
    if funded_page:
        f = tp["funded"]
        story += [PageBreak(), _p("SEPARATE FROM THE MAIN PATHWAY", S["label"]), Spacer(1, 1 * mm),
                  _p("Funded genome check (MSAC draft)", S["h1"]), Spacer(1, 1.5 * mm),
                  _p("Checked against the draft Medicare item for prenatal exome or genome sequencing (MSAC Application "
                     "1793). " + msac["status"], S["small"]), Spacer(1, 4 * mm),
                  box([[q("1", "Does the draft funding rule apply?"), Spacer(1, 2.5 * mm)]
                       + verdict_block(msac["answer"], tp["yield"]),
                       [q("2", "Which test under the funded route?"), Spacer(1, 2.5 * mm),
                        _p(f["summary"] if f["applied"] else "Does not apply.", S["test"]), Spacer(1, 2 * mm),
                        _p((trio(f["summary"]).strip() if f["applied"] else f["note"]), S["small"])]]),
                  Spacer(1, 5 * mm)]
        if f["applied"]:
            story += plan(f["steps"], "A", "Funded test plan, step by step")
        body = [Paragraph(f"<b>{escape(msac['label'])}.</b> " + (escape(msac["test"]) + "." if msac["test"] else ""), S["body"])]
        for title, xs in (("Findings that qualify (PICO p.27 to 28)", msac["met"]),
                          ("Depends on the clinical geneticist", msac["grey"]),
                          ("Does not meet", msac["not_met"]),
                          ("Possible exclusions (PreGen study rules, PICO p.8)", msac["exclusions"])):
            if xs:
                body += [Spacer(1, 1.5 * mm), _p(title.upper(), S["label"])] + [_p("• " + x, S["cell"]) for x in xs]
        body += [Spacer(1, 1.5 * mm)] + [_p(x, S["small"]) for x in msac["notes"]]
        body += [_p(f"Source: {msac['source']['cite']} {msac['source']['url']}", S["small"])]
        story += [_section("B", "Funding rules check", S)] + body

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    return buf.getvalue()


def build_pp4_pdf(pp4_res: dict, patient: dict | None = None, case_id: str = "case-1") -> bytes:
    """Auditable 1-2 page FetalPP4 v2 Clinical Evidence Sheet (ReportLab, local fonts)."""
    _fonts()
    S = _styles()
    buf = io.BytesIO()
    now = dt.datetime.now()
    margin = 16 * mm
    W, H = A4
    CW = W - 2 * margin
    patient = patient or {}
    name = (patient.get("name") or "").strip()

    def on_page(c, doc):
        c.saveState()
        draw_logo(c, margin, H - margin - 8 * mm, 8 * mm)
        c.setFont("Serif", 13)
        c.setFillColor(INK)
        c.drawString(margin + 11 * mm, H - margin - 5.6 * mm, "FetalPP4 v2 — Prenatal Evidence Sheet")
        c.setFont("Sans", 7.5)
        c.setFillColor(INK3)
        right = f"{name}  ·  " if name and doc.page > 1 else ""
        c.drawRightString(W - margin, H - margin - 5.6 * mm, f"{right}Generated {now.strftime('%d %b %Y, %H:%M')}")
        c.setStrokeColor(LINE)
        c.setLineWidth(0.6)
        c.line(margin, H - margin - 11 * mm, W - margin, H - margin - 11 * mm)
        c.line(margin, margin + 6 * mm, W - margin, margin + 6 * mm)
        c.setFont("Sans", 7)
        c.drawRightString(W - margin, margin + 2 * mm, f"Page {doc.page}")
        c.restoreState()

    doc = SimpleDocTemplate(
        buf, pagesize=A4, leftMargin=margin, rightMargin=margin,
        topMargin=margin + 16 * mm, bottomMargin=margin + 12 * mm,
        title=f"FetalPP4 v2 Evidence {pp4_res.get('gene', '')} {case_id}".strip(),
        author="Fetal Genetic Triage / FetalPP4 v2",
    )
    pp4 = pp4_res.get("pp4") or {}
    sc = pp4_res.get("scan_context") or {}
    rc = pp4_res.get("acmg_reclassification")
    val = pp4_res.get("validity") or {}
    layers = pp4_res.get("layer_scores") or {}

    story = []
    story.append(_p(f"Prenatal PP4 Evidence Sheet: {pp4_res.get('gene', '')}", S["h1"]))
    story.append(Spacer(1, 1.5 * mm))
    story.append(_p(
        "The score compares this gene with every gene on the fetal panel. Levels are informed by Tavtigian et al. (2018/2020) and Biesecker et al. "
        "(AJHG 2024; PP1+PP4 <= +5 locus cap; VeryStrong disabled). Requires accredited clinical scientist review.",
        S["body"],
    ))
    story.append(Spacer(1, 4 * mm))

    # Summary verdict box
    tier_txt = f"{pp4.get('pp4_tier', 'N/A')} (+{pp4.get('pp4_points', 0)} pts; {pp4.get('evidence_status', 'unknown')})"
    meta_rows = [
        [_p("CANDIDATE GENE", S["label"]), _p(pp4_res.get("gene", ""), S["value"]),
         _p("RESEARCH PP4 STATUS", S["label"]), _p(tier_txt, S["value"])],
        [_p("PHENOTYPE SCORE", S["label"]), _p(f"{pp4_res.get('v2_pure_phenotype_score', 0.0):.3f} ({pp4_res.get('pp4_feature_scope', 'human_clinical_only')})", S["value"]),
         _p("GESTATIONAL AGE", S["label"]), _p(_ga(sc.get("ga_weeks")), S["value"])],
        [_p("GENE-DISEASE ELIGIBILITY", S["label"]),
         _p("Eligible" if pp4_res.get("clingen_pp4_eligible") else "NOT ELIGIBLE / WITHHELD", S["value"]),
         _p("ENGINE MODE", S["label"]), _p("OMIM-free (ORPHA)" if pp4_res.get("omim_free") else "Plug-in (ORPHA+OMIM)", S["value"])],
        [_p("CASE REFERENCE", S["label"]), _p(case_id, S["value"]),
         _p("FETAL COHORT CASES", S["label"]), _p(str(pp4_res.get("fetal_cohort_cases", 0)), S["value"])],
    ]
    tbl = Table(meta_rows, colWidths=[CW * 0.22, CW * 0.28, CW * 0.22, CW * 0.28])
    tbl.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), PAPER),
        ("BOX", (0, 0), (-1, -1), 0.6, LINE),
        ("INNERGRID", (0, 0), (-1, -1), 0.4, LINE),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("LEFTPADDING", (0, 0), (-1, -1), 6),
        ("RIGHTPADDING", (0, 0), (-1, -1), 6),
    ]))
    story.append(tbl)
    story.append(Spacer(1, 3 * mm))

    guard_txt = pp4.get("guardrail_note") or pp4.get("status_reason")
    if guard_txt:
        warn_tbl = Table([[_p("STATUS / SAFEGUARD: " + guard_txt, S["cellb"])]], colWidths=[CW])
        warn_tbl.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, -1), WARN_SOFT),
            ("BOX", (0, 0), (-1, -1), 0.8, WARN),
            ("TOPPADDING", (0, 0), (-1, -1), 6),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ("LEFTPADDING", (0, 0), (-1, -1), 8),
        ]))
        story.append(warn_tbl)
        story.append(Spacer(1, 3 * mm))

    la = pp4_res.get("locus_accounting") or {}
    if la and la.get("status") != "not_requested":
        story.append(_section("01", "Locus-Level PP1/PP4 Accounting (Research Preview — Clinical Upgrades Suppressed)", S))
        story.append(_p(f"Status: {la.get('status')} — {la.get('reason', '')}", S["small"]))
        for al in la.get("alleles") or []:
            story.append(_p(
                f"Allele {al['allele_index']} ({al.get('inheritance', 'unknown')}, phase={al.get('phase', 'unknown')}): "
                f"other={al['other_non_pp1_pp4_points']}, PP1={al['pp1_points']}, "
                f"PP4 applied={al['pp4_points_applied_after_cap']} (cap={al['locus_cap_limit']}, capped={al['locus_cap_applied']}) -> "
                f"research total={al['research_points_with_capped_pp4']} (clinical upgrade suppressed).",
                S["cell"],
            ))
        story.append(Spacer(1, 3 * mm))

    story.append(_section("02", "Multi-Modal Phenotype-Specific Layer Breakdown", S))
    organs_d = ", ".join(sc.get("mapped_descartes_fetal_organs") or []) or "None mapped"
    organs_m = ", ".join(sc.get("mapped_mgi_dev_organs") or []) or "None mapped"
    story.append(_p(f"Mapped Descartes human fetal organs (72-129 pcd): {organs_d}", S["small"]))
    story.append(_p(f"Mapped MGI developmental structural domains: {organs_m}", S["small"]))
    story.append(Spacer(1, 2 * mm))
    l_rows = [[_p("Layer", S["label"]), _p("Feature Score", S["label"])]]
    for k, v in layers.items():
        l_rows.append([_p(k, S["cellb"]), _p(f"{v:+.4f}", S["cell"])])
    lt = Table(l_rows, colWidths=[CW * 0.65, CW * 0.35])
    lt.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), ACC_SOFT),
        ("GRID", (0, 0), (-1, -1), 0.4, LINE),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ("LEFTPADDING", (0, 0), (-1, -1), 6),
    ]))
    story.append(lt)
    story.append(Spacer(1, 3 * mm))

    matched = pp4_res.get("matched_findings") or []
    if matched:
        story.append(_section("02B", "Matched Prenatal Findings", S))
        m_rows = [[_p("HPO / Finding", S["label"]), _p("Status", S["label"]), _p("Catalog LR", S["label"]), _p("Fetal Cohort LR", S["label"])]]
        for mf in matched[:8]:
            m_rows.append([
                _p(f"{mf.get('label', '')} ({mf.get('hpo_id', '')})", S["cellb"]),
                _p(mf.get("status", "present"), S["cell"]),
                _p(f"{mf.get('catalog_log10_lr', 0.0):+.2f}", S["cell"]),
                _p(f"{mf.get('fetal_cohort_log10_lr', 0.0):+.2f} (n={mf.get('fetal_cohort_cases_with_term', 0)})", S["cell"]),
            ])
        mt = Table(m_rows, colWidths=[CW * 0.44, CW * 0.14, CW * 0.18, CW * 0.24])
        mt.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), ACC_SOFT),
            ("GRID", (0, 0), (-1, -1), 0.4, LINE),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ]))
        story.append(mt)
        story.append(Spacer(1, 3 * mm))

    unseen = pp4_res.get("unseen_expected_features") or []
    if unseen:
        story.append(_section("03", "Gestational-Age Visibility Audit (Unseen Expected Features)", S))
        u_rows = [[_p("Expected Feature", S["label"]), _p("Status at Current GA", S["label"]), _p("Detectability / Guidance", S["label"])]]
        for uf in unseen[:6]:
            u_rows.append([
                _p(f"{uf.get('label', '')} ({uf.get('hpo_id', '')})", S["cellb"]),
                _p(str(uf.get("visibility_status", "")).replace("_", " "), S["cell"]),
                _p(f"sens={uf.get('detection_sensitivity', 0.0):.2f} · {uf.get('guidance', '')}", S["cell"]),
            ])
        ut = Table(u_rows, colWidths=[CW * 0.34, CW * 0.24, CW * 0.42])
        ut.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), ACC_SOFT),
            ("GRID", (0, 0), (-1, -1), 0.4, LINE),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ]))
        story.append(ut)
        story.append(Spacer(1, 3 * mm))

    cues = pp4_res.get("targeted_scan_cues") or []
    if cues:
        story.append(_section("04", "Targeted Reverse-Phenotyping Scan Cues", S))
        c_rows = [[_p("Structure / Finding", S["label"]), _p("Min GA", S["label"]), _p("Guidance", S["label"])]]
        for cue in cues[:6]:
            c_rows.append([
                _p(f"{cue.get('structure', '')}: {cue.get('label', '')}", S["cellb"]),
                _p(f"{cue.get('ga_min', '—')}w" if cue.get("ga_min") else "Any", S["cell"]),
                _p(cue.get("reason", ""), S["cell"]),
            ])
        ct = Table(c_rows, colWidths=[CW * 0.34, CW * 0.12, CW * 0.54])
        ct.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), ACC_SOFT),
            ("GRID", (0, 0), (-1, -1), 0.4, LINE),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ]))
        story.append(ct)
        story.append(Spacer(1, 3 * mm))

    story.append(_section("05", "Validity & Provenance", S))
    story.append(_p(
        f"GenCC: {val.get('gencc_tier', 'None')} | PanelApp AU Fetal: {val.get('panelapp_au_fetal', 'None')} | "
        f"PanelApp UK R21: {val.get('panelapp_uk_r21', 'None')}",
        S["small"],
    ))
    studies = pp4_res.get("fetal_cohort_studies") or []
    if studies:
        st_str = "; ".join(f"{s['study']} (n={s['n_cases']}, {s.get('doi', '')})" for s in studies[:6])
        story.append(_p(f"Curated prenatal cohorts: {st_str}", S["small"]))

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    return buf.getvalue()


def _grid(rows: list[list], widths: list[float]) -> Table:
    table = Table(rows, colWidths=widths, repeatRows=1, splitInRow=1)
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), ACC_SOFT),
        ("GRID", (0, 0), (-1, -1), 0.4, LINE),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ("LEFTPADDING", (0, 0), (-1, -1), 5),
    ]))
    return table


def _rest(n: int) -> str:
    return f"; and {n} more in the full result" if n > 0 else ""


def _before_text(before: dict) -> str:
    if before["available"]:
        return f"{before['n_genes']} genes, locked {before['locked_at']}, case file {before['case_file_sha256'][:12]}"
    return before["reason"]


def build_case_pdf(result: dict) -> bytes:
    """Review sheet for one VCF case. Shows the first 20 ranked genes, which always include the whole shortlist."""
    _fonts()
    S = _styles()
    buf = io.BytesIO()
    margin = 16 * mm
    W, H = A4
    CW = W - 2 * margin
    case, outcome, filtering = result["case"], result["outcome"], result["filtering"]
    phenotype, provenance = result["phenotype"], result["provenance"]

    def on_page(c, doc):
        c.saveState()
        draw_logo(c, margin, H - margin - 8 * mm, 8 * mm)
        c.setFont("Serif", 13)
        c.setFillColor(INK)
        c.drawString(margin + 11 * mm, H - margin - 5.6 * mm, "Prenatal VCF case review")
        c.setFont("Sans", 7)
        c.setFillColor(INK3)
        c.drawRightString(W - margin, H - margin - 5.6 * mm, f"{case['case_id']}  {provenance['created']}")
        c.drawRightString(W - margin, margin + 2 * mm, f"Page {doc.page}")
        c.restoreState()

    doc = SimpleDocTemplate(buf, pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin + 14 * mm,
                            bottomMargin=margin + 10 * mm, title=f"Prenatal VCF case review {case['case_id']}")
    listed = outcome["decision"] == "shortlist"
    story = [_p("Shortlist for review" if listed else "Deferred to scientist review", S["h1"]), Spacer(1, 2 * mm)]
    story += [_p(", ".join(outcome["genes"]), S["value"])] if listed else [
        _p(r, S["body"]) for r in outcome["deferral_reasons"]]
    story += [_p(outcome["filter_loss_note"], S["small"]), Spacer(1, 3 * mm)]

    story.append(_section("01", "Case and inputs", S))
    verified = "verified" if case["relationships_verified"] else "not verified"
    story.append(_grid([[_p("Item", S["label"]), _p("Value", S["label"])]] + [
        [_p(k, S["cellb"]), _p(v, S["cell"])] for k, v in (
            ("Samples", case["family_structure"].replace("_", " ")),
            ("Genome build", case["genome_build"]),
            ("Fetal sex", case["fetal_sex"] or "not supplied"),
            ("Same fetus", case["same_fetus_basis"]),
            ("Gene list before testing", _before_text(result["before_testing"])),
            ("Family relationships", f"{verified}. {case['relationships_basis']}"),
            ("Gestational age", _ga(phenotype["ga_weeks"])),
            ("Review status", result["review"]["status"]))], [CW * 0.28, CW * 0.72]))
    story.append(Spacer(1, 3 * mm))

    story.append(_section("02", "Prenatal findings", S))
    story.append(_grid([[_p(h, S["label"]) for h in ("Finding", "Status", "Examinations")]] + [
        [_p(f"{f['label']} ({f['hpo_id']})", S["cellb"]), _p(f["status"], S["cell"]),
         _p(", ".join(dict.fromkeys(r["examination"] for rows in f["records"].values() for r in rows)), S["cell"])]
        for f in phenotype["findings"]], [CW * 0.55, CW * 0.15, CW * 0.30]))
    for e in phenotype["examinations_left_out"]:
        story.append(_p(f"Left out: examination {e['id']}, {e['reason']}", S["small"]))
    story.append(Spacer(1, 3 * mm))

    story.append(_section("03", "Filtering counts", S))
    counts = {**filtering["input_counts"], **filtering["stage_counts"], "candidate_genes": filtering["candidate_genes"]}
    story.append(_grid([[_p("Step", S["label"]), _p("Count", S["label"])]] + [
        [_p(k.replace("_", " "), S["cell"]), _p(v, S["cell"])] for k, v in counts.items()], [CW * 0.75, CW * 0.25]))
    story.append(Spacer(1, 3 * mm))

    shown = result["ranked_genes"][:20]
    story.append(_section("04", "Ranked candidates" if listed else "Ranked candidates (not a shortlist)", S))
    rows = [[_p(h, S["label"]) for h in ("Gene", "Variants", "Inheritance", "Why it is here")]]
    for g in shown:
        variants = "; ".join(
            f"{v['allele']} {v['fetus'].get('genotype', '')} "
            f"{(v['effects'].get(g['gene']) or {}).get('hgvsc', '')}"
            + (f" [{'; '.join(v['flags'])}]" if v["flags"] else "") for v in g["variants"][:4]) + _rest(len(g["variants"]) - 4)
        best = sorted(g["models"], key=lambda m: m["support"] != "supported")
        models = ("; ".join(f"{m['model'].replace('_', ' ')} ({m['support']}): {m['detail']}" for m in best[:4])
                  + _rest(len(best) - 4))
        matched = ", ".join(m["label"] for m in g["phenotype"]["matched_findings"] or []) or "no matched finding"
        why = [_p(f"Score {g['ranking_score']:+.2f} (findings {g['phenotype_score']:+.2f}, variant {g['variant_evidence']['added_to_score']:+.2f}). "
                  f"Fits: {matched}.", S["small"]),
               _p(g["before_testing"]["text"], S["small"])]
        if g["pp4"]:
            why.append(_p(f"PP4 check: {g['pp4']['text']}", S["small"]))
        rows.append([_p(f"{g['rank']}. {g['gene']}", S["cellb"]), _p(variants, S["small"]), _p(models, S["small"]), why])
    story.append(_grid(rows, [CW * 0.13, CW * 0.27, CW * 0.29, CW * 0.31]))
    if len(shown) < len(result["ranked_genes"]):
        story.append(_p(f"{len(result['ranked_genes']) - len(shown)} more candidates are in the full result.", S["small"]))
    story.append(Spacer(1, 3 * mm))

    story.append(_section("05", "Uncertainty, cautions and versions", S))
    calibration = outcome["calibration"]
    if calibration:
        story.append(_p(f"Calibrated set size {outcome['calibrated_set_size']}; target average coverage "
                        f"{calibration['target_coverage']:.0%}; margin cutoff {calibration['margin_cutoff']}; "
                        f"{calibration['n_fetuses']} calibration fetuses.", S["small"]))
        story += [_p(x, S["small"]) for x in calibration["limitations"]]
    story += [_p(c, S["small"]) for c in result["cautions"]]
    annotation, ranking = provenance["annotation"], provenance["ranking"]
    story.append(_p(f"Software {provenance['software_version']}; filter settings {provenance['filter_config']['version']}; "
                    f"VEP {annotation['vep_version']} cache {annotation['vep_cache']}; {annotation['clinvar_use']}; "
                    f"HPO {ranking['hpo_version']}; weights {ranking['weights_sha256'][:12]}.", S["small"]))
    story.append(_p(result["pp4"], S["small"]))
    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    return buf.getvalue()
