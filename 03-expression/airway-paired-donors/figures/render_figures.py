#!/usr/bin/env python3
"""Render publication dark-plate figures for airway-paired-donors (GSE52778).

Reads strictly from ../results/*.csv and writes:
  - airway-decisions.{png,svg,json} (1600x900 hero 2-panel plate)
  - airway-fragility-square.{png,svg,json} (1600x1600 micro-visual plate)

Requires lixfig.py on PYTHONPATH or via LIXFIG_DIR environment variable.
"""
from __future__ import annotations

import csv
import math
import os
import sys
from pathlib import Path

from matplotlib import patheffects as pe

_style_dir = os.environ.get("LIXFIG_DIR")
if _style_dir:
    sys.path.insert(0, _style_dir)
import lixfig as lx  # noqa: E402

COMP = Path(__file__).resolve().parents[1]
RES = COMP / "results"
FIG_DIR = COMP / "figures"


def load_csv(name: str) -> list[dict[str, str]]:
    with (RES / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def render_hero_decisions() -> Path:
    lx.use("plate", strict_fonts=True)
    spot = {r["symbol"]: r for r in load_csv("spotlight_genes.csv")}
    head = {r["bh_cutoff"]: r for r in load_csv("headline_summary.csv")}
    grem = spot["GREM1"]
    h01 = head["0.01"]

    fig, (ax1, ax2) = lx.figure(
        headline="GREM1 passes DESeq2 and PyDESeq2, fails across models",
        deck="Himes et al. (2014) paired airway RNA-seq · 4 donors · 16,139 genes · 1% BH FDR",
        source="Himes et al. (2014) · GSE52778 · CC BY 4.0 / Bioconductor airway (LGPL)",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=[1.05, 0.95],
        gap=112,
    )

    # ---- Panel A: GREM1 across 7 paired tests on unified BH-adjusted P scale ----
    ax1.set_title("A · GREM1 across 7 paired tests")
    lx.axis(ax1, grid="x", baseline=True)

    tests = [
        ("donor.inference (p=0.25)", float(grem["donor_signflip_bh_padj"]), lx.T.up, "0.401", "right"),
        ("edgeR 5.0.0 (QL-F)", float(grem["edger_ql_padj"]), lx.T.up, "0.04767", "right"),
        ("limma-voom 4.0.0", float(grem["voom_padj"]), lx.T.up, "0.02842", "right"),
        ("DESeq2 1.54.1 (LRT)", float(grem["deseq2_lrt_padj"]), lx.T.up, "0.01091", "right"),
        ("DESeq2 1.54.1 (Wald)", float(grem["deseq2_wald_padj_matched"]), lx.T.ink, "0.00965", "left"),
        ("complete.bulk (v3)", float(grem["complete_bulk_padj"]), lx.T.series[0], "0.00261", "left"),
        ("PyDESeq2 0.7.0", float(grem["pydeseq2_padj_matched"]), lx.T.series[0], "0.00249", "left"),
    ]
    y_pos = list(range(len(tests)))
    x_log = [math.log10(val) for _, val, _, _, _ in tests]
    cutoff_log = math.log10(0.01)

    lx.refline(ax1, cutoff_log, "1% BH", orient="v", side="right")

    stroke = [pe.withStroke(linewidth=lx.px(6), foreground=lx.T.ground)]
    for y, x, (_, _, color, lbl, side) in zip(y_pos, x_log, tests):
        ax1.plot([cutoff_log, x], [y, y], color=lx.T.faint, linewidth=lx.px(3), zorder=2)
        ax1.scatter([x], [y], s=lx.area(20), color=color, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=4)
        if side == "left":
            lx.label(ax1, x, y, lbl, dx=-16, dy=0, ha="right",
                     color=lx.T.text, weight=600 if color == lx.T.ink else 400, path_effects=stroke)
        else:
            lx.label(ax1, x, y, lbl, dx=16, dy=0, ha="left",
                     color=lx.T.text, weight=400, path_effects=stroke)

    margin = abs(float(grem["audit_bulk_log2fc"])) - 1.96 * float(grem["audit_bulk_se"])
    ax1.text(
        0.98, 0.88,
        f"audit.bulk at 1%:\n2/4 models · scale\nmargin {margin:.3f} ≤ 0.20",
        transform=ax1.transAxes, ha="right", va="top",
        size=lx.px(lx.TYPE.note), color=lx.T.muted, linespacing=1.35,
    )

    ax1.set_xlim(math.log10(0.00018), math.log10(2.4))
    ax1.set_ylim(-0.75, len(tests) - 0.15)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([t[0] for t in tests])
    ticks_p = [0.001, 0.01, 0.1, 1.0]
    ax1.set_xticks([math.log10(v) for v in ticks_p])
    ax1.set_xticklabels(["0.001", "0.01", "0.1", "1"])
    ax1.set_xlabel("BH-adjusted P (log scale)")

    # ---- Panel B: Cohort-wide 1% BH triage across all 16,139 genes ----
    ax2.set_title("B · 1% BH calls (16,139 genes)")
    lx.axis(ax2, grid="x", baseline=True)

    n_deseq2 = int(h01["deseq2_wald_matched"])
    n_4of4 = int(h01["audit_bulk_all_4_models"])
    n_locked = int(h01["audit_bulk_locked_in"])
    n_lodo_survive = n_deseq2 - int(h01["deseq2_lodo_fail"])
    pct_lodo_fail = 100.0 * int(h01["deseq2_lodo_fail"]) / n_deseq2
    n_donor_bh = int(h01["donor_signflip_bh"])

    bars = [
        ("donor.inference\n(5% & 1% BH)", n_donor_bh, lx.T.up, f"{n_donor_bh} (floor p = 0.125)"),
        ("DESeq2 open-source\n(all 4 LODO refits)", n_lodo_survive, lx.T.up, f"{n_lodo_survive:,} ({pct_lodo_fail:.1f}% lost)"),
        ("audit.bulk\n(locked in)", n_locked, lx.T.ink, f"{n_locked:,}"),
        ("audit.bulk\n(4/4 models)", n_4of4, lx.T.series[2], f"{n_4of4:,}"),
        ("DESeq2 Wald\n(1% BH)", n_deseq2, lx.T.context, f"{n_deseq2:,}"),
    ]
    by = list(range(len(bars)))
    for y, (_, val, color, lbl) in zip(by, bars):
        if val > 0:
            ax2.barh([y], [val], height=0.56, color=color, zorder=3)
            lx.label(ax2, val, y, lbl, dx=14, dy=0, ha="left",
                     color=lx.T.text, weight=600 if color == lx.T.ink else 400, path_effects=stroke)
        else:
            ax2.scatter([0], [y], s=lx.area(18), color=color, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=4)
            lx.label(ax2, 0, y, lbl, dx=16, dy=0, ha="left", color=lx.T.text, weight=500, path_effects=stroke)

    ax2.set_xlim(-60, 4250)
    ax2.set_ylim(-0.65, len(bars) - 0.35)
    ax2.set_yticks(by)
    ax2.set_yticklabels([b[0] for b in bars])
    ax2.set_xticks([0, 1000, 2000, 3000])
    ax2.set_xticklabels(["0", "1,000", "2,000", "3,000"])
    ax2.set_xlabel("Genes passing cutoff (of 16,139 tested)")

    alt = (
        "Two-panel dark-plate chart auditing paired differential expression in Himes et al. (2014) human "
        "airway smooth muscle RNA-seq (GSE52778, 4 paired donors, 16,139 expressed genes, 1% BH FDR). "
        "Left panel (A): BH-adjusted P values for GREM1 (ENSG00000166923) on a log scale from 0.001 to 1 "
        "against a dashed vertical 1% BH line. Three paired negative-binomial Wald fits pass 1%: PyDESeq2 0.7.0 "
        "(0.00249, teal), Lixiviant expression.complete.bulk v3 (0.00261, teal), and DESeq2 1.54.1 Wald "
        "(0.00965, cream). Four tests fail 1% (coral): DESeq2 1.54.1 LRT (0.01091), limma-voom 4.0.0 (0.02842), "
        "edgeR 5.0.0 QL-F (0.04767), and Lixiviant expression.donor.inference (BH 0.401, exact 2^4 = 16 sign-flip "
        "p = 4/16 = 0.25); an upper-right note reports that Lixiviant expression.audit.bulk flags GREM1 at 2 of 4 "
        "models and scale-sensitive (margin 0.187 <= 0.20). "
        "Right panel (B): horizontal bars showing 1% BH gene counts across 16,139 tested genes: DESeq2 Wald calls "
        "2,934 (grey), expression.audit.bulk clears 2,693 across 4 of 4 models (blue) and locks in 2,480 (cream), "
        "1,472 of 2,934 DESeq2 calls survive all four paired open-source leave-one-donor-out refits (49.8% lost, "
        "coral), and expression.donor.inference proves 0 of 16,139 genes reach distribution-free 5% or 1% BH "
        "(finite-sample floor p = 0.125)."
    )
    caption = (
        "GREM1 crosses the 1% Benjamini–Hochberg cutoff across paired model families and fails the exposure-scale "
        "horizon in expression.audit.bulk (Panel A), while cohort-wide auditing across 16,139 genes separates 2,480 "
        "locked-in calls from open-source leave-one-donor-out losses (49.8%) and the 0-call finite-sample floor of "
        "4-donor sign-flip randomization (Panel B)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "airway-decisions",
        title="Paired airway RNA-seq 1% BH audit across models, scale, and donor randomization",
        alt=alt,
        caption=caption,
        inputs=[RES / "spotlight_genes.csv", RES / "headline_summary.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    print("Rendered airway-decisions ->", out["png"])
    return out["png"]


def render_square_fragility() -> Path:
    lx.use("plate", strict_fonts=True)
    spot = {r["symbol"]: r for r in load_csv("spotlight_genes.csv")}
    head = {r["bh_cutoff"]: r for r in load_csv("headline_summary.csv")}
    grem = spot["GREM1"]
    h01 = head["0.01"]

    fig, (ax1, ax2) = lx.figure(
        headline="Four paired donors lose half their 1% calls\nwhen any single donor is dropped",
        deck="Paired open-source leave-one-donor-out (LODO) refits · 16,139 genes · GSE52778 (n = 4 pairs)",
        source="Himes et al. (2014) · GSE52778 · CC BY 4.0 / Bioconductor airway (LGPL)",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.05, 0.95],
        gap=124,
    )

    stroke = [pe.withStroke(linewidth=lx.px(7), foreground=lx.T.ground)]

    # ---- Top Panel (A): Cohort-wide LODO failure rate at 1% BH ----
    ax1.set_title("A · Share of 1% BH calls failing open-source paired LODO")
    lx.axis(ax1, grid="x", baseline=True)

    n_deseq2 = int(h01["deseq2_wald_matched"])
    n_py = int(h01["pydeseq2_matched"])
    n_eq = int(h01["edger_ql_default"])
    n_vo = int(h01["limma_voom_default"])
    n_nl = int(h01["deseq2_not_locked_in"])
    n_nl_fail = int(h01["deseq2_not_locked_in_lodo_fail"])
    n_lk = int(h01["deseq2_in_audit_locked_in"])
    n_lk_fail = int(h01["deseq2_lodo_fail"]) - n_nl_fail

    rows_a = [
        ("audit.bulk locked-in\n(DESeq2 subset)", 100.0 * n_lk_fail / n_lk, lx.T.series[0], f"{100.0 * n_lk_fail / n_lk:.1f}% ({n_lk_fail:,} / {n_lk:,})"),
        ("PyDESeq2 0.7.0", 100.0 * int(h01["pydeseq2_lodo_fail"]) / n_py, lx.T.context, f"{100.0 * int(h01['pydeseq2_lodo_fail']) / n_py:.1f}% ({int(h01['pydeseq2_lodo_fail']):,} / {n_py:,})"),
        ("DESeq2 1.54.1 (Wald)", 100.0 * int(h01["deseq2_lodo_fail"]) / n_deseq2, lx.T.ink, f"{100.0 * int(h01['deseq2_lodo_fail']) / n_deseq2:.1f}% ({int(h01['deseq2_lodo_fail']):,} / {n_deseq2:,})"),
        ("limma-voom 4.0.0", 100.0 * int(h01["voom_lodo_fail"]) / n_vo, lx.T.context, f"{100.0 * int(h01['voom_lodo_fail']) / n_vo:.1f}% ({int(h01['voom_lodo_fail']):,} / {n_vo:,})"),
        ("edgeR 5.0.0 (QL-F)", 100.0 * int(h01["edger_ql_lodo_fail"]) / n_eq, lx.T.context, f"{100.0 * int(h01['edger_ql_lodo_fail']) / n_eq:.1f}% ({int(h01['edger_ql_lodo_fail']):,} / {n_eq:,})"),
        ("Non-locked DESeq2\n(audit.bulk flagged)", 100.0 * n_nl_fail / n_nl, lx.T.up, f"{100.0 * n_nl_fail / n_nl:.1f}% ({n_nl_fail:,} / {n_nl:,})"),
    ]
    ya = list(range(len(rows_a)))
    lx.refline(ax1, 50.0, "50%", orient="v", side="right")
    for y, (_, pct, color, lbl) in zip(ya, rows_a):
        ax1.barh([y], [pct], height=0.58, color=color, zorder=3)
        lx.label(ax1, pct, y, lbl, dx=14, dy=0, ha="left",
                 color=lx.T.text, weight=600 if color in (lx.T.ink, lx.T.up) else 400, path_effects=stroke)

    ax1.set_xlim(0, 134)
    ax1.set_ylim(-0.6, len(rows_a) - 0.3)
    ax1.set_yticks(ya)
    ax1.set_yticklabels([r[0] for r in rows_a])
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax1.set_xlabel("Percentage of 1% BH calls losing 1% significance in at least one 3-donor refit")

    # ---- Bottom Panel (B): GREM1 paired DESeq2 LODO refits ----
    ax2.set_title("B · GREM1 in paired DESeq2 LODO refits (BH-adjusted P)")
    lx.axis(ax2, grid="x", baseline=True)

    grem_runs = [
        ("Drop N080611 (+0.194)", float(grem["lodo_deseq2_drop_N080611"]), lx.T.series[0], "1.30 × 10⁻¹²", "above"),
        ("Full cohort (n = 4)", float(grem["deseq2_wald_padj_matched"]), lx.T.ink, "0.00965 (passes 1%)", "left"),
        ("Drop N052611 (−0.587)", float(grem["lodo_deseq2_drop_N052611"]), lx.T.up, "0.0737", "right"),
        ("Drop N61311 (−0.775)", float(grem["lodo_deseq2_drop_N61311"]), lx.T.up, "0.0966", "right"),
        ("Drop N061011 (−0.845)", float(grem["lodo_deseq2_drop_N061011"]), lx.T.up, "0.129", "right"),
    ]
    yb = list(range(len(grem_runs)))
    cut01 = math.log10(0.01)
    lx.refline(ax2, cut01, "1% BH", orient="v", side="left")

    for y, (_, pval, color, lbl, side) in zip(yb, grem_runs):
        xl = math.log10(pval)
        ax2.plot([cut01, xl], [y, y], color=lx.T.faint, linewidth=lx.px(3), zorder=2)
        ax2.scatter([xl], [y], s=lx.area(22), color=color, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=4)
        if side == "right":
            lx.label(ax2, xl, y, lbl, dx=16, dy=0, ha="left", color=lx.T.text, weight=500, path_effects=stroke)
        elif side == "left":
            lx.label(ax2, xl, y, lbl, dx=-18, dy=0, ha="right", color=lx.T.text, weight=500, path_effects=stroke)
        else:
            lx.label(ax2, xl, y, lbl, dx=0, dy=20, ha="left", va="bottom", color=lx.T.text, weight=500, path_effects=stroke)

    ax2.text(
        0.02, 0.78,
        "Positive control CRISPLD2 stays ≤ 2.52 × 10⁻¹⁰ in DESeq2 LODO\n(≤ 0.00123 across all 16 refits: 4 donors × 4 engines).",
        transform=ax2.transAxes, ha="left", va="top",
        size=lx.px(lx.TYPE.note), color=lx.T.muted, linespacing=1.35,
    )

    ax2.set_xlim(-13.2, 0.95)
    ax2.set_ylim(-0.7, len(grem_runs) - 0.15)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([r[0] for r in grem_runs])
    ticks_b = [-12, -9, -6, -3, -2, -1, 0]
    ax2.set_xticks(ticks_b)
    ax2.set_xticklabels(["10⁻¹²", "10⁻⁹", "10⁻⁶", "10⁻³", "0.01", "0.1", "1"])
    ax2.set_xlabel("Paired DESeq2 BH-adjusted P (log scale) · 0 / 16,139 reach 5% BH under exact 2⁴ = 16 sign-flip")

    alt = (
        "Two-panel square dark-plate chart of paired open-source leave-one-donor-out (LODO) fragility across "
        "16,139 expressed genes in Himes et al. (2014) human airway smooth muscle RNA-seq (GSE52778, 4 paired "
        "donors, 1% BH FDR). Top panel (A): percentage of 1% BH calls failing at least one 3-donor LODO refit: "
        "98.7% (547 of 554, coral) of DESeq2 calls flagged non-locked by Lixiviant expression.audit.bulk fail LODO, "
        "compared with 58.6% (1,573 of 2,686) in edgeR 5.0.0 QL-F, 52.9% (1,493 of 2,822) in limma-voom 4.0.0, "
        "49.8% (1,462 of 2,934, cream) in DESeq2 1.54.1 Wald, 45.7% (1,281 of 2,802) in PyDESeq2 0.7.0, and 38.4% "
        "(915 of 2,380, teal) among DESeq2 calls locked in by expression.audit.bulk. Bottom panel (B): GREM1 "
        "paired DESeq2 BH-adjusted P on a log scale from 10^-12 to 1 against a dashed 1% BH line: full 4-donor "
        "cohort gives 0.00965 (cream, passes 1%); dropping discordant donor N080611 (+0.194) plunges padj to "
        "1.30e-12 (teal); dropping any of the three downward donors pushes GREM1 above 5% BH (coral: drop N052611 "
        "0.0737, drop N61311 0.0966, drop N061011 0.129). A note confirms pre-declared positive control CRISPLD2 "
        "stays <= 2.52e-10 in DESeq2 LODO and <= 0.00123 across all 16 LODO refits (4 donors x 4 engines), while "
        "0 of 16,139 genes reach 5% BH under exact 2^4 = 16 paired donor sign-flip randomization."
    )
    caption = (
        "Open-source paired leave-one-donor-out (LODO) refits across all four airway donors (GSE52778) remove "
        "45.7%–58.6% of 1% BH shortlists across four engines and 98.7% of DESeq2 calls flagged non-locked by "
        "expression.audit.bulk (Panel A), while GREM1 collapses to 0.074–0.129 whenever any agreeing donor is "
        "removed (Panel B)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "airway-fragility-square",
        title="Paired open-source leave-one-donor-out fragility in 4-donor airway RNA-seq",
        alt=alt,
        caption=caption,
        inputs=[RES / "spotlight_genes.csv", RES / "headline_summary.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    print("Rendered airway-fragility-square ->", out["png"])
    return out["png"]


if __name__ == "__main__":
    render_hero_decisions()
    render_square_fragility()
