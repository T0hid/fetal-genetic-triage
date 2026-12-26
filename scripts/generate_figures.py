"""Generate reproducible publication-ready SVG figures from machine-readable audit/results JSONs (Req 25).

Uses only Python stdlib (no matplotlib/seaborn required) so figures reproduce identically in any environment.
Outputs to `docs/figures/`.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "docs" / "figures"


def _esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def make_fig1_calibration() -> Path:
    hist = json.loads((ROOT / "audit" / "pp4_tier_reproduction.json").read_text(encoding="utf-8"))
    rec = json.loads((ROOT / "audit" / "pp4_recalibration_report.json").read_text(encoding="utf-8"))

    # Bars: (label, value, color, note)
    h_om = hist["historical_aggregate_subtraction"]["omim_free"]["exclusive_by_subtraction"]
    v3_om = rec["models"]["omim_free_human_clinical_only"]["exclusive_interval_calibration"]["tiers"]

    groups = [
        ("Supporting\n(req >= 2.08)", 2.08, [
            ("Hist. Cumul.", 2.218, "#94a3b8"),
            ("Hist. Excl.", h_om["PP4_Supporting_only"]["interval_lr"], "#dc2626"),
            ("v3 Excl.", v3_om["PP4_Supporting"]["interval_lr"], "#2563eb"),
        ]),
        ("Moderate\n(req >= 4.33)", 4.33, [
            ("Hist. Cumul.", 4.834, "#94a3b8"),
            ("Hist. Excl.", h_om["PP4_Moderate_only"]["interval_lr"], "#dc2626"),
            ("v3 Excl.", v3_om["PP4_Moderate"]["interval_lr"], "#2563eb"),
        ]),
        ("Strong\n(req >= 18.70)", 18.70, [
            ("Hist. Cumul.", 23.008, "#94a3b8"),
            ("Hist. Excl.", h_om["PP4_Strong"]["interval_lr"], "#ea580c"),
            ("v3 Excl.", v3_om["PP4_Strong"]["interval_lr"], "#2563eb"),
        ]),
    ]

    W, H = 820, 420
    pad_l, pad_r, pad_t, pad_b = 75, 30, 58, 78
    plot_w, plot_h = W - pad_l - pad_r, H - pad_t - pad_b

    # Log10 y-axis from 0.3 to 40
    y_min, y_max = math.log10(0.3), math.log10(40.0)
    def y_px(v: float) -> float:
        lv = math.log10(max(0.3, min(40.0, v)))
        return pad_t + plot_h * (1.0 - (lv - y_min) / (y_max - y_min))

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="system-ui,Segoe UI,Arial,sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{W/2}" y="26" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">Figure 1. OMIM-Free PP4 Calibration: Historical Cumulative vs Exclusive Interval LRs vs v3 Recalibrated</text>',
        f'<text x="{W/2}" y="44" text-anchor="middle" font-size="11" fill="#475569">Log-scale LR on curation LOSO (v3 uses post-guardrail exclusive-interval cluster bootstrap; Tavtigian targets shown as dashed lines)</text>',
    ]

    # Grid & target lines
    for tick in (0.5, 1.0, 2.08, 4.33, 10.0, 18.7, 30.0):
        yp = y_px(tick)
        is_target = tick in (2.08, 4.33, 18.7)
        stroke = "#0f766e" if is_target else "#e2e8f0"
        dash = ' stroke-dasharray="4,3"' if is_target else ""
        lines.append(f'<line x1="{pad_l}" y1="{yp:.1f}" x2="{W-pad_r}" y2="{yp:.1f}" stroke="{stroke}" stroke-width="{1.2 if is_target else 1}"{dash}/>')
        lbl = f"{tick:g}"
        lines.append(f'<text x="{pad_l-8}" y="{yp+4:.1f}" text-anchor="end" font-size="10.5" fill="{"#0f766e" if is_target else "#475569"}" font-weight="{"700" if is_target else "400"}">{lbl}</text>')

    lines.append(f'<text x="20" y="{pad_t + plot_h/2:.1f}" transform="rotate(-90 20 {pad_t + plot_h/2:.1f})" text-anchor="middle" font-size="12" font-weight="600" fill="#0f172a">Likelihood Ratio (log scale)</text>')

    # Bars
    grp_w = plot_w / len(groups)
    bar_w = 46
    for gi, (glabel, _tgt, bars) in enumerate(groups):
        gx = pad_l + gi * grp_w + grp_w / 2
        start_x = gx - (len(bars) * bar_w + (len(bars) - 1) * 10) / 2
        for bi, (blbl, val, col) in enumerate(bars):
            bx = start_x + bi * (bar_w + 10)
            by = y_px(val)
            bh = (pad_t + plot_h) - by
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" rx="3" fill="{col}"/>')
            lines.append(f'<text x="{bx + bar_w/2:.1f}" y="{by - 5:.1f}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#0f172a">{val:.2f}</text>')
        for li, part in enumerate(glabel.split("\n")):
            lines.append(f'<text x="{gx:.1f}" y="{pad_t + plot_h + 18 + li*14:.1f}" text-anchor="middle" font-size="11.5" font-weight="{"700" if li==0 else "400"}" fill="#0f172a">{_esc(part)}</text>')

    # Legend
    leg = [("#94a3b8", "Historical Cumulative LR (039f986)"), ("#dc2626", "Historical Exclusive Tier LR (fails Supporting/Moderate)"), ("#2563eb", "Recalibrated v3 Exclusive Tier LR (cluster lo95 >= target)")]
    lx = pad_l
    ly = H - 16
    for col, text in leg:
        lines.append(f'<rect x="{lx}" y="{ly-10}" width="11" height="11" rx="2" fill="{col}"/>')
        lines.append(f'<text x="{lx+15}" y="{ly}" font-size="10.5" fill="#334155">{_esc(text)}</text>')
        lx += len(text) * 5.7 + 28

    lines.append("</svg>")
    out = OUT_DIR / "fig1_pp4_calibration_exclusive_vs_cumulative.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig2_ablations() -> Path:
    ab = json.loads((ROOT / "results" / "paired_ablations.json").read_text(encoding="utf-8"))
    ladder = [
        ("A1_hpo_catalog_phrank_only", "A1 HPO"),
        ("A2_catalog_phrank_plus_lr", "A2 +CatLR"),
        ("A3_add_fetal_eb_lr_only", "A3 +FetalLR"),
        ("A4_human_clinical_full", "A4 +PhrankAug"),
        ("A5_add_descartes", "A5 +Descartes"),
        ("A6_add_mgi_struct", "A6 +MGI"),
        ("A7_add_lethal_constraint", "A7 +Leth/Cons"),
        ("A8_full_dev_priors", "A8 +Panel/GenCC"),
    ]
    W, H = 860, 420
    pad_l, pad_r, pad_t, pad_b = 70, 30, 56, 76
    plot_w, plot_h = W - pad_l - pad_r, H - pad_t - pad_b

    def x_px(i: int) -> float:
        return pad_l + plot_w * (i / (len(ladder) - 1))

    def y_px(pct: float) -> float:
        # 40% to 82%
        return pad_t + plot_h * (1.0 - (pct - 40.0) / 42.0)

    series = [
        ("ORPHA All-Gene P100 Top-10", "omim_free", "p100", "#1d4ed8", "none"),
        ("ORPHA Unseen-Gene P100 Top-10", "omim_free", "p100_unseen", "#60a5fa", "5,3"),
        ("Plug-in All-Gene P100 Top-10", "plugin", "p100", "#047857", "none"),
        ("Plug-in Unseen-Gene P100 Top-10", "plugin", "p100_unseen", "#34d399", "5,3"),
    ]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="system-ui,Segoe UI,Arial,sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{W/2}" y="25" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">Figure 2. Leak-Free Nested-LOSO Paired Ablation Ladder (n = 383, Unseen = 162)</text>',
        f'<text x="{W/2}" y="43" text-anchor="middle" font-size="11" fill="#475569">MGI structural morphology (A6) and IMPC/gnomAD (A7) drive unseen-gene ranking gain; PanelApp/GenCC (A8) slightly dilutes ORPHA P100 unseen</text>',
    ]

    for pct in (45, 50, 55, 60, 65, 70, 75, 80):
        yp = y_px(pct)
        lines.append(f'<line x1="{pad_l}" y1="{yp:.1f}" x2="{W-pad_r}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'<text x="{pad_l-8}" y="{yp+4:.1f}" text-anchor="end" font-size="10.5" fill="#475569">{pct}%</text>')

    for i, (_key, lbl) in enumerate(ladder):
        xp = x_px(i)
        lines.append(f'<line x1="{xp:.1f}" y1="{pad_t}" x2="{xp:.1f}" y2="{pad_t+plot_h}" stroke="#f1f5f9" stroke-width="1"/>')
        lines.append(f'<text x="{xp:.1f}" y="{pad_t+plot_h+18:.1f}" text-anchor="middle" font-size="10.5" fill="#0f172a">{_esc(lbl)}</text>')

    for name, mode, metric, col, dash in series:
        pts = []
        for i, (key, _lbl) in enumerate(ladder):
            v = ab["modes"][mode]["configs"][key]["metrics"][metric]["top10"] * 100.0
            pts.append((x_px(i), y_px(v), v))
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)
        d_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.4"{d_attr} points="{poly}"/>')
        for x, y, v in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{col}"/>')

    lx, ly = pad_l, H - 16
    for name, _m, _met, col, dash in series:
        d_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<line x1="{lx}" y1="{ly-4}" x2="{lx+18}" y2="{ly-4}" stroke="{col}" stroke-width="2.6"{d_attr}/>')
        lines.append(f'<text x="{lx+22}" y="{ly}" font-size="10.5" fill="#334155">{_esc(name)}</text>')
        lx += len(name) * 5.8 + 34

    lines.append("</svg>")
    out = OUT_DIR / "fig2_ablation_ladder.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig3_comparators() -> Path:
    cb = json.loads((ROOT / "results" / "comparator_benchmark_v3.json").read_text(encoding="utf-8"))
    rules = cb["operating_rules_audit"]
    points = [
        ("Exomiser >=0.51", "Exomiser_hiPHIVE_native_0.51_PP4_Supporting", "#dc2626"),
        ("Exomiser >=0.60", "Exomiser_hiPHIVE_legacy_doc_0.60", "#ef4444"),
        ("Exomiser >=0.70", "Exomiser_hiPHIVE_native_0.70_PP4_Moderate", "#f97316"),
        ("Phenix >=0.70", "Exomiser_Phenix_native_0.70_PP4_Moderate", "#d97706"),
        ("LIRICAL Mod", "LIRICAL_inv_0.636_Moderate", "#7c3aed"),
        ("LIRICAL Strong", "LIRICAL_inv_1.272_Strong", "#9333ea"),
        ("Hist 039f986 Supp", "HISTORICAL_039f986_OMIM_free_Supporting_0.969", "#64748b"),
        ("v3 ORPHA Mod", "FetalPP4_v3_OMIM_free_human_only_PP4_Moderate_thr2.932", "#0284c7"),
        ("v3 ORPHA Strong", "FetalPP4_v3_OMIM_free_human_only_PP4_Strong_thr3.599", "#1d4ed8"),
        ("v3 Plug-in Strong", "FetalPP4_v3_Plugin_human_only_PP4_Strong_thr4.2", "#047857"),
    ]
    W, H = 820, 440
    pad_l, pad_r, pad_t, pad_b = 75, 40, 56, 62
    plot_w, plot_h = W - pad_l - pad_r, H - pad_t - pad_b

    def x_px(alert_pct: float) -> float:
        return pad_l + plot_w * (alert_pct / 90.0)

    def y_px(sens_pct: float) -> float:
        return pad_t + plot_h * (1.0 - sens_pct / 90.0)

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="system-ui,Segoe UI,Arial,sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{W/2}" y="25" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">Figure 3. Frozen Holdout Trade-Off: Diagnostic Sensitivity vs Unsolved-Fetus Alert Rate</text>',
        f'<text x="{W/2}" y="43" text-anchor="middle" font-size="11" fill="#475569">n = 105 diagnostic fetuses vs n = 332 unsolved fetuses (k = 5 sampled panel genes/fetus; upper-left is better)</text>',
    ]

    for pct in (0, 10, 20, 30, 40, 50, 60, 70, 80, 90):
        xp = x_px(pct)
        yp = y_px(pct)
        lines.append(f'<line x1="{xp:.1f}" y1="{pad_t}" x2="{xp:.1f}" y2="{pad_t+plot_h}" stroke="#f1f5f9" stroke-width="1"/>')
        lines.append(f'<line x1="{pad_l}" y1="{yp:.1f}" x2="{W-pad_r}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'<text x="{xp:.1f}" y="{pad_t+plot_h+17:.1f}" text-anchor="middle" font-size="10.5" fill="#475569">{pct}%</text>')
        lines.append(f'<text x="{pad_l-8}" y="{yp+4:.1f}" text-anchor="end" font-size="10.5" fill="#475569">{pct}%</text>')

    lines.append(f'<text x="{pad_l + plot_w/2:.1f}" y="{H-14}" text-anchor="middle" font-size="12" font-weight="600" fill="#0f172a">Unsolved Fetuses With >=1 Flagged Incidental Gene (%, n = 332, k = 5)</text>')
    lines.append(f'<text x="20" y="{pad_t + plot_h/2:.1f}" transform="rotate(-90 20 {pad_t + plot_h/2:.1f})" text-anchor="middle" font-size="12" font-weight="600" fill="#0f172a">Holdout Diagnostic Sensitivity (%, n = 105)</text>')

    for idx, (lbl, key, col) in enumerate(points):
        r = rules.get(key)
        if not r:
            continue
        ax = r["unsolved_fetus_any_flag_rate_332"] * 100.0
        sy = r["diag_sensitivity_105"] * 100.0
        xp, yp = x_px(ax), y_px(sy)
        lines.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="6" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')
        dy = -10 if idx % 2 == 0 else 14
        anchor = "end" if ax > 65 else "start"
        dx = -8 if ax > 65 else 8
        lines.append(f'<text x="{xp+dx:.1f}" y="{yp+dy:.1f}" text-anchor="{anchor}" font-size="10.5" font-weight="600" fill="#0f172a">{_esc(lbl)} ({sy:.1f}%, {ax:.1f}%)</text>')

    lines.append("</svg>")
    out = OUT_DIR / "fig3_comparator_matched_tradeoff.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for fn in (make_fig1_calibration, make_fig2_ablations, make_fig3_comparators):
        p = fn()
        print(f"Generated {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
