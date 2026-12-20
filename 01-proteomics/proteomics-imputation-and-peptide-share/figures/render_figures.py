#!/usr/bin/env python3
"""
Render both publication dark-plate figures for proteomics-imputation-and-peptide-share
using lixfig.py directly from ../results_sanitized/.

Outputs (in figures/):
  - proteomics-imputation-and-peptide-share-hero.{png,svg,json} (1600x900)
  - proteomics-seed-flip-waterfall.{png,svg,json}               (1600x1600)

Enforces lx.save(..., strict=True) so lx.audit(fig) == [] on both figures.
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

HERE = Path(__file__).resolve().parent
RES_DIR = HERE.parent / "results_sanitized"

sys.path.insert(0, str(HERE))
import lixfig as lx  # noqa: E402


HERO_ALT = (
    "Two-panel dark chart on the HYE124 DDA benchmark (PRIDE PXD028735, 3,094 unchanged 1:1 human proteins, "
    "35.2% missing LFQ cells). Panel A compares 1:1 human false positives at 5% BH FDR across five methods: "
    "MinDet plus limma yields 32, 100-seed Perseus plus limma averages 28.5 (range 21 to 37; 424 seed-unstable "
    "proteins; 10.25% imputed-row FDP), native NA-tolerant limma yields 21 while dropping 39.4% of filtered "
    "E. coli proteins, complete-case na.omit yields 6 while dropping 59.6% of filtered E. coli proteins, and "
    "Lixiviant full-proteome MNAR testing yields 0 of 3,094 with 0 imputed cells. Panel B compares feasible "
    "protein-share intervals against MaxQuant razor shares in Sample A1: six targets breach the bounds "
    "(STAT5A 89.50% vs. 30.85% to 72.11% and STAT5B 10.50% vs. 27.89% to 69.15% at 25x spread; PRPS1 26.89% "
    "vs. 29.09% to 80.73% at 25x; CSK21 yeast 3.80% vs. 16.29% to 27.62% at 9x; GSP1 yeast 1.15% vs. 2.26% "
    "to 68.85% and RAN human 98.52% vs. 30.50% to 97.09% at 100x), while the STAT5A 100x compatible control "
    "sits inside its wider 7.71% to 91.18% interval."
)

HERO_CAPTION = (
    "On the HYE124 benchmark (3,094 unchanged 1:1 human proteins, 35.2% missing LFQ cells), left-tail "
    "imputation inflates null human calls (MinDet 32, Perseus mean 28.5 with 10.25% imputed-row FDP), "
    "NA-dropping limma discards 39.4% to 59.6% of four-fold E. coli proteins, and imputation-free MNAR "
    "testing makes zero false calls across all 4,552 tested proteins. In Sample A1 shared-peptide audits, "
    "six MaxQuant razor shares lie outside feasible bounded-response intervals, while STAT5A under a wider "
    "100x response spread illustrates a compatible control."
)

FIG2_ALT = (
    "Three-panel square dark chart of the Föll et al. (2018) 19-donor human cSCC cohort (13 metastatic vs. "
    "6 RDEB donors, 2,257 filtered proteins, Reactome Release 99 with 1,638 active pathways). Panel A shows "
    "a 100-seed Perseus barcode across all 7 Reactome pathways reaching 5% BH FDR: 0 of 7 survive all 100 "
    "seeds (pass rates 35%, 21%, 10%, 4%, 3%, 1%, and 1%), 60 of 100 seeds return zero pathways, Seed 3 "
    "flags 3 mitochondrial pathways (all 3 mapping-invariant across 129 multi-gene protein groups), and the "
    "167-gene seed-invariant core leaves all 7 non-significant (BH q = 0.28 to 0.85; 0.73 for fatty acid "
    "pathways). Panel B compares protein-level calls: 505 seed-unstable vs. 167 always-significant proteins "
    "under Perseus, alongside 96 calls from native NA-tolerant limma, which drops 222 one-arm-zero proteins "
    "including SAA1. Panel C shows the pre-declared 5-marker imputation-free MNAR test (0 imputed cells, "
    "minimum upper-boundary detection probability 0.5): SAA1 (detected in 0 of 13 metastatic vs. 6 of 6 RDEB "
    "donors) reaches evidence ratio 141.71 above the family-wise cutoff of 100 (p <= 0.036), while CRP "
    "(3.00), PI3 (2.73), TIMP3 (2.27, 12 of 13 vs. 0 of 6), and COL7A1 (0.001) remain below cutoff."
)

FIG2_CAPTION = (
    "Across 100 Perseus imputation seeds on the 19-donor Föll et al. (2018) cSCC cohort (Reactome Release "
    "99, 1,638 active pathways), all 7 enriched pathways flip with the random seed (0 of 7 invariant; 60 of "
    "100 seeds return zero pathways; the 167-gene seed-invariant core leaves every pathway at BH q = 0.28 to "
    "0.85), while 505 proteins flip between calls and native NA-tolerant limma drops 222 one-arm-zero "
    "proteins including SAA1. Imputation-free MNAR testing on the pre-declared 5-marker panel confirms SAA1 "
    "up in RDEB-cSCC (evidence ratio 141.71 vs. cutoff 100, family-wise p <= 0.036, zero imputed cells) and "
    "abstains on CRP, PI3, TIMP3, and COL7A1."
)


def _canvas(width: int, height: int, headline: str, deck: str, source: str, head_px: int = 50, deck_px: int = 25) -> tuple[plt.Figure, float]:
    fig = plt.figure(figsize=(width / lx.DPI, height / lx.DPI), dpi=lx.DPI, facecolor=lx.T.ground)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / width
    head = fig.text(
        left,
        (height - lx.TOP) / height,
        headline,
        ha="left",
        va="top",
        family=lx.SERIF,
        weight=400,
        size=lx.px(head_px),
        linespacing=1.14,
        color=lx.T.text,
    )
    y = head.get_window_extent(renderer).y0
    sub = fig.text(
        left,
        (y - 20) / height,
        deck,
        ha="left",
        va="top",
        size=lx.px(deck_px),
        linespacing=1.35,
        color=lx.T.muted,
    )
    y_sub = sub.get_window_extent(renderer).y0
    fig.add_artist(
        plt.Line2D([left, 1.0 - left], [lx.FOOT_RULE / height] * 2, color=lx.T.faint, linewidth=lx.px(2))
    )
    fig.text(left, lx.FOOT_TEXT / height, source, ha="left", va="center", size=lx.px(22), color=lx.T.muted)
    fig.text(
        1.0 - left,
        lx.FOOT_TEXT / height,
        "lixiviant.ai",
        ha="right",
        va="center",
        size=lx.px(22),
        weight=500,
        color=lx.T.text,
    )
    return fig, y_sub


def render_hero() -> dict:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    imp_csv = RES_DIR / "imputation_100seeds_summary.csv"
    mnar_json = RES_DIR / "mnar_full_proteome_verified.json"
    share_csv = RES_DIR / "peptide_group_share_summary.csv"

    imp_rows = list(csv.DictReader(imp_csv.open(encoding="utf-8")))
    hye = {
        (r["method"], r["test"]): r
        for r in imp_rows
        if r["cohort"].startswith("HYE124")
    }
    mnar = json.loads(mnar_json.read_text(encoding="utf-8"))
    share_rows = list(csv.DictReader(share_csv.open(encoding="utf-8")))
    share_map = {
        (r["target_label"], r["sample"], r["gain_bounds"]): r
        for r in share_rows
    }

    mindet_fp = float(hye[("MinDet (1st percentile)", "limma (Smyth eBayes)")]["mean_human_1to1_fp"])
    pers_row = hye[("Perseus (100 seeds, w=0.3, d=1.8)", "limma (Smyth eBayes)")]
    pers_mean = float(pers_row["mean_human_1to1_fp"])
    pers_lo = float(pers_row["min_human_1to1_fp"])
    pers_hi = float(pers_row["max_human_1to1_fp"])
    nat_row = hye[("Native NA-tolerant (no imputation, va>=1 & vb>=1)", "limma (Smyth eBayes)")]
    nat_fp = float(nat_row["mean_human_1to1_fp"])
    nat_drop = float(nat_row["ecoli_discarded_pct_filtered"])
    cc_row = hye[("Complete-case (na.omit)", "limma (Smyth eBayes)")]
    cc_fp = float(cc_row["mean_human_1to1_fp"])
    cc_drop = float(cc_row["ecoli_discarded_pct_filtered"])
    mnar_fp = float(mnar["hye124_full4552_two_sided_fdr"]["human_1to1_false_discoveries"])

    fig, _ = _canvas(
        1600,
        900,
        headline="Imputation inflates null hits; razor shares breach response bounds.",
        deck="HYE124 DDA benchmark (PXD028735, 3,094 1:1 human nulls, 35.2% missing LFQ)  \u00b7  Sample A1 shared peptides",
        source="Van Puyvelde et al. (2022) \u00b7 PRIDE PXD028735 / Zenodo 24418695 \u00b7 CC0 / Apache-2.0",
        head_px=44,
        deck_px=24,
    )

    teal = T.series[0]     # #2fb5a3
    coral = T.series[1]    # #e8704f
    ctx = T.context        # #71717a
    ink = T.ink            # #fefdd0

    ax1 = fig.add_axes([0.185, 0.205, 0.275, 0.475])
    ax2 = fig.add_axes([0.605, 0.205, 0.350, 0.475])

    # --- Panel A: 1:1 human false positives across 5 methods ---
    ax1.set_title("A. 1:1 human false positives (HYE124)", loc="left", pad=lx.px(40), size=lx.px(26))

    methods = [
        "MinDet + limma",
        "Perseus (100 seeds)",
        "NA-tolerant limma",
        "na.omit + limma",
        "Lixiviant MNAR",
    ]
    y_pos = np.arange(len(methods))[::-1]

    # Single-run counts as bars from zero (skip row 1 Perseus, drawn cleanly as mean + min-max range without bar overlap)
    bar_idx = [0, 2, 3]
    bar_vals = [mindet_fp, nat_fp, cc_fp]
    bar_cols = [coral, ctx, ctx]
    bars = ax1.barh([y_pos[i] for i in bar_idx], bar_vals, height=0.52, color=bar_cols, edgecolor="none", zorder=3)
    # Hatching as secondary visual cue for NA-dropping methods (distinct from imputed coral in grayscale/CVD)
    bars[1].set_hatch("///")
    bars[1].set_edgecolor(T.ground)
    bars[2].set_hatch("///")
    bars[2].set_edgecolor(T.ground)

    # Row 1: 100-seed Perseus mean + symmetric min-max range (zero dynamite-bar overlap, symmetric vertical end-ticks)
    y_pers = y_pos[1]
    ax1.plot([pers_lo, pers_hi], [y_pers, y_pers], color=coral, linewidth=lx.px(7.5), solid_capstyle="butt", zorder=4)
    ax1.plot([pers_lo, pers_lo], [y_pers - 0.18, y_pers + 0.18], color=coral, linewidth=lx.px(3.0), zorder=5)
    ax1.plot([pers_hi, pers_hi], [y_pers - 0.18, y_pers + 0.18], color=coral, linewidth=lx.px(3.0), zorder=5)
    ax1.scatter([pers_mean], [y_pers], marker="o", color=ink, edgecolor=T.ground, linewidth=lx.px(2.5), s=lx.area(17), zorder=6)

    # Zero-hit marker centered cleanly at exact x=0 for Lixiviant MNAR
    ax1.scatter([0.0], [y_pos[4]], marker="s", color=teal, edgecolor=ink, linewidth=lx.px(2.0), s=lx.area(15), zorder=6, clip_on=False)

    # Direct labels strictly in T.text ink (never colored text)
    ax1.text(mindet_fp + 2.4, y_pos[0], "32 FPs", va="center", ha="left", size=lx.px(22), weight=500, color=T.text)
    ax1.text(pers_hi + 2.4, y_pers, "28.5 (min\u2013max 21\u201337)", va="center", ha="left", size=lx.px(22), weight=500, color=T.text)
    ax1.text(nat_fp + 2.4, y_pos[2], f"21 (\u2212{nat_drop:.1f}% E. coli)", va="center", ha="left", size=lx.px(22), color=T.text)
    ax1.text(cc_fp + 2.4, y_pos[3], f"6 (\u2212{cc_drop:.1f}% E. coli)", va="center", ha="left", size=lx.px(22), color=T.text)
    ax1.text(3.2, y_pos[4], "0 / 3,094 \u00b7 0 imp.", va="center", ha="left", size=lx.px(22), weight=500, color=T.text)

    # Compact legend above Panel A clarifying bar & point-range encodings
    h_imp = Patch(facecolor=coral, edgecolor="none", label="Imputed")
    h_drop = Patch(facecolor=ctx, edgecolor=T.ground, hatch="///", label="Drops NAs")
    h_mean = plt.Line2D(
        [0], [0], marker="o", color=coral, linewidth=lx.px(4), markerfacecolor=ink, markeredgecolor=T.ground, markersize=lx.px(10), label="Mean [min\u2013max]"
    )
    ax1.legend(
        handles=[h_imp, h_drop, h_mean],
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.01),
        ncol=3,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=1.0,
        handletextpad=0.35,
        columnspacing=0.85,
    )

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(methods, size=lx.px(22), color=T.text)
    ax1.set_xlim(0, 76)
    ax1.set_xticks([0, 20, 40, 60])
    ax1.set_xticklabels(["0", "20", "40", "60"], size=lx.px(22))
    ax1.set_xlabel("False-positive 1:1 human proteins (BH \u2264 0.05)", size=lx.px(22))
    ax1.set_ylim(-0.65, 4.65)
    lx.axis(ax1, grid="x")

    # --- Panel B: Shared-peptide attribution audit (Sample A1, 6 outside + 1 compatible control) ---
    ax2.set_title("B. MaxQuant razor vs. feasible bounds (A1)", loc="left", pad=lx.px(40), size=lx.px(26))

    spec = [
        ("STAT5A (25\u00d7)", "STAT5A", "A1", "[1/5, 5]", False),
        ("STAT5B (25\u00d7)", "STAT5B", "A1", "[1/5, 5]", False),
        ("PRPS1 (25\u00d7)", "PRPS1", "A1", "[1/5, 5]", False),
        ("CSK21 Yst (9\u00d7)", "CSK21_YEAST", "A1", "[1/3, 3]", False),
        ("GSP1 Yst (100\u00d7)", "Ran_GSP1", "A1", "[1/10, 10]", False),
        ("RAN Hum (100\u00d7)", "Ran_HUMAN", "A1", "[1/10, 10]", False),
        ("STAT5A (100\u00d7)", "STAT5A", "A1", "[1/10, 10]", True),
    ]
    yb = np.arange(len(spec))[::-1]

    # Subtle separator above compatible control row
    ax2.axhline(0.5, color=T.faint, linewidth=lx.px(1.5), linestyle=":", zorder=1)

    for idx, (lbl, tkey, samp, gstr, is_ctrl) in enumerate(spec):
        row = share_map[(tkey, samp, gstr)]
        lo = float(row["lixiviant_lower_pct"])
        hi = float(row["lixiviant_upper_pct"])
        mq = float(row["maxquant_razor_share_pct"])
        yi = yb[idx]

        # Feasible interval bar with crisp end-caps
        ax2.plot([lo, hi], [yi, yi], color=teal, linewidth=lx.px(8.5), solid_capstyle="butt", zorder=3)
        ax2.plot([lo, lo], [yi - 0.17, yi + 0.17], color=teal, linewidth=lx.px(3), zorder=4)
        ax2.plot([hi, hi], [yi - 0.17, yi + 0.17], color=teal, linewidth=lx.px(3), zorder=4)

        if not is_ctrl:
            nearest = hi if mq > hi else lo
            margin = mq - hi if mq > hi else mq - lo
            ax2.plot([nearest, mq], [yi, yi], color=coral, linestyle="--", linewidth=lx.px(2.5), zorder=2)
            ax2.scatter(
                [mq], [yi], marker="D", color=coral, edgecolor=T.ground, linewidth=lx.px(2.5), s=lx.area(17), zorder=6
            )
            sign = "+" if margin > 0 else "\u2212"
            note = f"{mq + 1e-9:.1f}% ({sign}{abs(margin) + 1e-9:.1f})"
        else:
            ax2.scatter(
                [mq], [yi], marker="o", color=ink, edgecolor=T.ground, linewidth=lx.px(2.5), s=lx.area(16), zorder=6
            )
            note = f"{mq + 1e-9:.1f}% (in)"

        ax2.text(105.0, yi, note, va="center", ha="left", size=lx.px(22), weight=500 if not is_ctrl else 400, color=T.text)

    ax2.text(105.0, 6.56, "MaxQuant (pp)", va="bottom", ha="left", size=lx.px(22), color=T.muted)

    h_int = plt.Line2D([0], [0], color=teal, linewidth=lx.px(8), label="Feasible")
    h_out = plt.Line2D(
        [0], [0], marker="D", color="none", markerfacecolor=coral, markeredgecolor=T.ground, markersize=lx.px(12), label="Outside"
    )
    h_in = plt.Line2D(
        [0], [0], marker="o", color="none", markerfacecolor=ink, markeredgecolor=T.ground, markersize=lx.px(12), label="Inside"
    )
    ax2.legend(
        handles=[h_int, h_out, h_in],
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.01),
        ncol=3,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=1.0,
        handletextpad=0.35,
        columnspacing=0.95,
    )

    ax2.set_yticks(yb)
    ax2.set_yticklabels([s[0] for s in spec], size=lx.px(22), color=T.text)
    ax2.set_xlim(-4, 162)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], size=lx.px(22))
    ax2.set_xlabel("Share of connected peptide component", size=lx.px(22))
    ax2.set_ylim(-0.65, 6.85)
    lx.axis(ax2, grid="x")

    out = lx.save(
        fig,
        HERE / "proteomics-imputation-and-peptide-share-hero",
        title="Imputation inflates null hits; razor shares breach response bounds",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[imp_csv, mnar_json, share_csv],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)
    return out


def render_figure_2() -> dict:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    barcode_csv = RES_DIR / "pathway_seed_barcode_r99.csv"
    imp_csv = RES_DIR / "imputation_100seeds_summary.csv"
    mnar_json = RES_DIR / "mnar_full_proteome_verified.json"

    bc_rows = list(csv.DictReader(barcode_csv.open(encoding="utf-8")))
    imp_rows = list(csv.DictReader(imp_csv.open(encoding="utf-8")))
    foll_imp = {
        r["method"]: r
        for r in imp_rows
        if r["cohort"].startswith("Foll")
    }
    mnar = json.loads(mnar_json.read_text(encoding="utf-8"))

    fig, _ = _canvas(
        1600,
        1600,
        headline="Every Perseus Reactome pathway flips with seed;\nimputation-free testing confirms SAA1.",
        deck="F\u00f6ll et al. (2018) cSCC donors (13 metastatic vs. 6 RDEB, 2,257 proteins)  \u00b7  Reactome Release 99 (1,638 pathways)",
        source="F\u00f6ll et al. (2018) \u00b7 Zenodo 17177151 \u00b7 CC BY 4.0 \u00b7 Reactome R99 \u00b7 CC0",
        head_px=52,
        deck_px=25,
    )

    teal = T.series[0]     # #2fb5a3
    coral = T.series[1]    # #e8704f
    ctx = T.context        # #71717a
    ink = T.ink            # #fefdd0

    # Top row: Panel A (100-seed Reactome R99 barcode + Invariant core q column)
    axA = fig.add_axes([0.285, 0.515, 0.545, 0.275])
    axA_core = fig.add_axes([0.855, 0.515, 0.100, 0.275])

    # Bottom row: Panel B (Protein calls) and Panel C (5-marker MNAR)
    axB = fig.add_axes([0.175, 0.125, 0.280, 0.260])
    axC = fig.add_axes([0.665, 0.125, 0.290, 0.260])

    # --- Panel A: Reactome R99 100-seed barcode ---
    short_names = {
        "R-HSA-611105": "Resp. electron transport",
        "R-HSA-1428517": "Aerobic resp. & ETC",
        "R-HSA-6799198": "Complex I biogenesis",
        "R-HSA-77289": "Mito. FA \u03b2-oxidation",
        "R-HSA-8978868": "Fatty acid metabolism",
        "R-HSA-1834941": "STING host immunity",
        "R-HSA-77286": "Sat. FA \u03b2-oxidation",
    }
    n_pw = len(bc_rows)
    mat = np.array([[int(ch) for ch in r["seed_bitmap"]] for r in bc_rows], dtype=float)

    cmap_bar = ListedColormap(["#1b1b21", coral])
    axA.imshow(mat, aspect="auto", cmap=cmap_bar, vmin=0, vmax=1, interpolation="nearest")
    for r_idx in range(n_pw + 1):
        axA.axhline(r_idx - 0.5, color=T.ground, linewidth=lx.px(4))

    # Highlight Seed 3 cleanly on the same strip baseline as the right legend
    axA.axvline(3, color=ink, linewidth=lx.px(3), linestyle="--", zorder=5)
    axA.annotate(
        "Seed 3: 3 hits (mapping-invariant)",
        xy=(3, 1.045),
        xycoords=("data", "axes fraction"),
        ha="left",
        va="bottom",
        size=lx.px(22),
        weight=500,
        color=ink,
        annotation_clip=False,
    )

    h_sig = Patch(facecolor=coral, edgecolor="none", label="BH q \u2264 0.05")
    h_ns = Patch(facecolor="#1b1b21", edgecolor=T.faint, linewidth=lx.px(1.5), label="BH q > 0.05")
    axA.legend(
        handles=[h_sig, h_ns],
        loc="lower right",
        bbox_to_anchor=(1.0, 1.03),
        ncol=2,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=1.1,
        columnspacing=1.2,
    )

    axA.set_yticks(np.arange(n_pw))
    axA.set_yticklabels(
        [f"{short_names[r['reactome_id']]} ({int(r['pass_count'])}%)" for r in bc_rows],
        size=lx.px(23),
        color=T.text,
    )
    axA.set_xticks([0, 25, 50, 75, 99])
    axA.set_xticklabels(["0", "25", "50", "75", "99"], size=lx.px(23))
    axA.set_xlabel("Perseus imputation seed (60 of 100 seeds return 0 pathways)", size=lx.px(23))
    axA.set_title(
        "A. Reactome R99 hits across 100 seeds (0 of 7 invariant)",
        loc="left",
        pad=lx.px(56),
        size=lx.px(28),
    )
    for sp in axA.spines.values():
        sp.set_visible(False)

    # Separated right column: Invariant 167-gene core BH q
    core_mat = np.zeros((n_pw, 1), dtype=float)
    axA_core.imshow(core_mat, aspect="auto", cmap=ListedColormap(["#162221"]), vmin=0, vmax=1)
    for r_idx in range(n_pw + 1):
        axA_core.axhline(r_idx - 0.5, color=T.ground, linewidth=lx.px(4))
    for r_idx, row in enumerate(bc_rows):
        qval = float(row["core_167_bh_q"])
        axA_core.text(0, r_idx, f"{qval:.2f}", ha="center", va="center", size=lx.px(23), weight=500, color=T.text)
    axA_core.set_yticks([])
    axA_core.set_xticks([0])
    axA_core.set_xticklabels(["0/7 sig"], size=lx.px(22), color=T.muted)
    axA_core.set_title("Core q", loc="center", pad=lx.px(18), size=lx.px(24), color=T.text)
    for sp in axA_core.spines.values():
        sp.set_visible(False)

    # --- Panel B: Protein-level instability vs NA-tolerant limma ---
    axB.set_title("B. Protein calls (2,257 tested)", loc="left", pad=lx.px(24), size=lx.px(27))

    always_p = int(foll_imp["Perseus (100 seeds, w=0.3, d=1.8)"]["always_pass_100"])
    unstable_p = int(foll_imp["Perseus (100 seeds, w=0.3, d=1.8)"]["seed_unstable_proteins"])
    nat_p = int(foll_imp["Native NA-tolerant (no imputation, va>=1 & vb>=1)"]["mean_sig_proteins"])

    b_labels = ["Seed-unstable", "Always pass", "NA-tolerant"]
    b_vals = [unstable_p, always_p, nat_p]
    b_cols = [coral, teal, ctx]
    yb = np.arange(len(b_labels))[::-1]

    b_bars = axB.barh(yb, b_vals, height=0.52, color=b_cols, edgecolor="none", zorder=3)
    b_bars[2].set_hatch("///")
    b_bars[2].set_edgecolor(T.ground)

    axB.text(unstable_p + 18, yb[0], f"{unstable_p} (3.0\u00d7 core)", va="center", ha="left", size=lx.px(22), weight=500, color=T.text)
    axB.text(always_p + 18, yb[1], f"{always_p} (100/100)", va="center", ha="left", size=lx.px(22), weight=500, color=T.text)
    axB.text(nat_p + 18, yb[2], f"{nat_p} (drops SAA1)", va="center", ha="left", size=lx.px(22), color=T.text)

    axB.set_yticks(yb)
    axB.set_yticklabels(b_labels, size=lx.px(23), color=T.text)
    axB.set_xlim(0, 790)
    axB.set_xticks([0, 250, 500, 750])
    axB.set_xticklabels(["0", "250", "500", "750"], size=lx.px(23))
    axB.set_xlabel("Significant proteins (BH \u2264 0.05)", size=lx.px(23))
    axB.set_ylim(-0.6, 2.65)
    lx.axis(axB, grid="x")

    # --- Panel C: Pre-declared 5-marker MNAR test (0 imputed cells) ---
    axC.set_title("C. MNAR 5-marker test (0 imputed)", loc="left", pad=lx.px(24), size=lx.px(27))

    markers = mnar["foll_5marker_positive_control"]["markers"]
    c_labels = [
        f"{m['gene']} ({m['detected_metast_of_13']}/13 vs {m['detected_rdeb_of_6']}/6)"
        for m in markers
    ]
    c_vals = [float(m["evidence_ratio_eps_0_5"]) for m in markers]
    c_cols = [teal if m["outcome"].startswith("confirmed") else ctx for m in markers]
    yc = np.arange(len(markers))[::-1]

    axC.barh(yc, c_vals, height=0.56, color=c_cols, edgecolor="none", zorder=3)
    axC.axvline(100.0, color=ink, linestyle="--", linewidth=lx.px(3), zorder=4)
    axC.text(106.0, 1.45, "Cutoff 100\n(FWER \u2264 0.05)", ha="left", va="center", size=lx.px(22), color=ink)

    for idx, val in enumerate(c_vals):
        yi = yc[idx]
        if idx == 0:
            lbl = f"{val:.1f} (p \u2264 0.036)"
            axC.text(val + 6.0, yi, lbl, va="center", ha="left", size=lx.px(22), weight=500, color=T.text)
        else:
            lbl = f"{val:.2f}" if val >= 0.01 else f"{val:.3f}"
            axC.text(val + 6.0, yi, lbl, va="center", ha="left", size=lx.px(22), color=T.text)

    axC.set_yticks(yc)
    axC.set_yticklabels(c_labels, size=lx.px(22), color=T.text)
    axC.set_xlim(0, 280)
    axC.set_xticks([0, 100, 200])
    axC.set_xticklabels(["0", "100", "200"], size=lx.px(23))
    axC.set_xlabel("Evidence ratio (\u03b5 = 0.5)", size=lx.px(23))
    axC.set_ylim(-0.65, 4.65)
    lx.axis(axC, grid="x")

    out = lx.save(
        fig,
        HERE / "proteomics-seed-flip-waterfall",
        title="Every Perseus Reactome pathway flips with seed; imputation-free testing confirms SAA1",
        alt=FIG2_ALT,
        caption=FIG2_CAPTION,
        inputs=[barcode_csv, imp_csv, mnar_json],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> None:
    o1 = render_hero()
    o2 = render_figure_2()
    print("Hero rendered cleanly (audit == []):", o1["png"])
    print("Figure 2 rendered cleanly (audit == []):", o2["png"])


if __name__ == "__main__":
    main()
