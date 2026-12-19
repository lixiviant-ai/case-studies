"""Render publication dark-plate figures for the scRNA-seq pseudobulk & double-dipping audit."""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

STYLE_DIR = Path(os.environ.get("LIXFIG_DIR", str(Path(__file__).resolve().parent)))
sys.path.insert(0, str(STYLE_DIR))
import lixfig as lx  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG_DIR = ROOT / "figures"
WORK_DIR = Path(os.environ.get("LIX_WORK_DIR", str(ROOT.parent / "work")))
ASSETS_DIR = Path(os.environ.get("LIX_ASSETS_DIR", str(ROOT.parent / "analyses" / "assets")))
ASSETS_DIR.mkdir(parents=True, exist_ok=True)


def render_hero() -> Path:
    lx.use("plate", strict_fonts=True)
    df_a = pd.read_csv(RES / "summary_label_uncertainty.csv").set_index("perturbation")

    fig, axes_grid = lx.figure(
        headline="Boundary labels flip DEGs; double-dipping invents hits",
        deck="GSE96583 human PBMCs: 8 paired donors, 6,984 monocytes, zero raw UMIs changed",
        source="Kang et al. (2018) GSE96583 · PyDESeq2 0.7.0 · DESeq2 1.54.1 · Scanpy 1.13.1 · Seurat 6.0.1",
        size="wide",
        nrows=2,
        ncols=2,
        width_ratios=[1.12, 1.08],
        height_ratios=[5.1, 3.2],
        gap=46,
    )
    gs = axes_grid[0, 0].get_gridspec()
    axes_grid[0, 0].remove()
    axes_grid[1, 0].remove()
    ax_l = fig.add_subplot(gs[:, 0])
    ax_b1 = axes_grid[0, 1]
    ax_b2 = axes_grid[1, 1]
    fig.get_layout_engine().set(wspace=0.04, hspace=0.085)

    teal = lx.T.series[0]
    coral = lx.T.series[1]
    blue = lx.T.series[2]
    cream = lx.T.ink

    # ------------------------------------------------------------------
    # Panel A: Exact full 10,029-gene PyDESeq2 BH<0.05 DEGs flipped by boundary labels
    # ------------------------------------------------------------------
    keys_a = [
        ("Drop top 1% uncertain boundary monocytes", "Drop top ≤1% (60 cells)", blue),
        ("Reassign top 1% uncertain boundary monocytes", "Reassign top ≤1% (60)", coral),
        ("Reassign top 2% uncertain boundary monocytes", "Reassign top ≤2% (131)", coral),
        ("Drop top 5% uncertain boundary monocytes", "Drop top ≤5% (341)", blue),
        ("Reassign top 5% uncertain boundary monocytes", "Reassign top ≤5% (341)", coral),
        ("5-fold CV linear boundary relabel", "5-fold CV relabel (490)", coral),
        ("Leiden re-clustering (res = 0.8)", "Leiden res=0.8 (625)", coral),
        ("Leiden re-clustering (res = 1.2)", "Leiden res=1.2 (639)", coral),
    ]
    vals_a = [int(df_a.loc[k, "pydeseq2_total_flipped"]) for k, _, _ in keys_a]
    labels_a = [lbl for _, lbl, _ in keys_a]
    colors_a = [col for _, _, col in keys_a]
    y_a = np.arange(len(keys_a))[::-1]

    lx.axis(ax_l, grid="x", baseline=True)
    ax_l.set_title("A. Pseudobulk DEGs flipped (of 3,324)", pad=lx.px(52))
    ax_l.barh(y_a, vals_a, height=0.60, color=colors_a, alpha=0.90, edgecolor="none", zorder=3)

    for y, v, (k, _, _) in zip(y_a, vals_a, keys_a):
        r_fl = df_a.loc[k, "r_deseq2_total_flipped"]
        txt = f"{v}" if pd.isna(r_fl) else f"{v} (R: {int(r_fl)})"
        ax_l.text(
            v + 10,
            y,
            txt,
            ha="left",
            va="center",
            color=cream,
            weight=600,
            size=lx.px(lx.TYPE.note),
        )

    ax_l.set_yticks(y_a)
    ax_l.set_yticklabels(labels_a, color=lx.T.text)
    ax_l.set_xlim(0, 520)
    ax_l.set_xticks([0, 150, 300, 450])
    ax_l.set_ylim(-0.65, len(keys_a) - 0.35)
    ax_l.set_xlabel("DEGs crossing 5% BH FDR (PyDESeq2; 10,029 genes)")

    h_re = Patch(facecolor=coral, alpha=0.90, label="Relabel cells")
    h_dr = Patch(facecolor=blue, alpha=0.90, label="Drop cells")
    ax_l.legend(
        handles=[h_re, h_dr],
        loc="lower left",
        bbox_to_anchor=(0.0, 1.03),
        ncol=2,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.35,
        columnspacing=1.0,
    )

    # ------------------------------------------------------------------
    # Right Column: TWO visually distinct stacked axes (B1 and B2)
    # with independent, explicit x-axis ticks and a clean horizontal gap.
    # ------------------------------------------------------------------
    # B1: Single-donor unstimulated null splits (Donor 1015, 779 cells, 500 HVGs), explicit scale 0..60
    items_b1 = [
        ("Seurat (FTH1 split)", 48, "48 (12 Bonf.)", coral),
        ("Seurat (S100A8 split)", 14, "14 (9 Bonf.)", coral),
        ("Scanpy (S100A8 split)", 10, "10 (q=4.8e-101)", coral),
        ("Scanpy (FTH1 split)", 9, "9 (q=9.7e-21)", coral),
        ("Lixiviant (selection-aware)", 0, "0 / 500 (both)", teal),
    ]
    y_b1 = np.arange(len(items_b1))[::-1]
    lx.axis(ax_b1, grid="x", baseline=True)
    ax_b1.set_title("B1. Null splits (500 HVGs)", pad=lx.px(16))

    for y, (lbl, val, note, col) in zip(y_b1, items_b1):
        if val > 0:
            ax_b1.barh(y, val, height=0.60, color=col, alpha=0.90, edgecolor="none", zorder=3)
            ax_b1.text(val + 1.8, y, note, ha="left", va="center", color=cream, weight=600, size=lx.px(lx.TYPE.note))
        else:
            ax_b1.scatter([0.0], [y], s=lx.area(11.5), color=teal, marker="D", clip_on=False, zorder=5)
            ax_b1.text(3.2, y, note, ha="left", va="center", color=teal, weight=700, size=lx.px(lx.TYPE.note))

    ax_b1.set_yticks(y_b1)
    ax_b1.set_yticklabels([x[0] for x in items_b1], color=lx.T.text)
    ax_b1.set_xlim(0, 78)
    ax_b1.set_xticks([0, 20, 40, 60])
    ax_b1.set_ylim(-0.65, len(items_b1) - 0.35)

    # B2: 4 vs. 4 unstimulated control donor splits (8,969 genes, median across 5 balanced splits), explicit scale 0..300
    items_b2 = [
        ("Seurat cell-level", 263, "263 (212–425)", coral),
        ("Scanpy cell-level", 118, "118 (102–175)", coral),
        ("PyDESeq2 / DESeq2 pb", 0, "0 (range 0–1)", teal),
    ]
    y_b2 = np.arange(len(items_b2))[::-1]
    lx.axis(ax_b2, grid="x", baseline=True)
    ax_b2.set_title("B2. 4v4 ctrl donors (8,969)", pad=lx.px(14))

    for y, (lbl, val, note, col) in zip(y_b2, items_b2):
        if val > 0:
            ax_b2.barh(y, val, height=0.58, color=col, alpha=0.90, edgecolor="none", zorder=3)
            ax_b2.text(val + 10, y, note, ha="left", va="center", color=cream, weight=600, size=lx.px(lx.TYPE.note))
        else:
            ax_b2.scatter([0.0], [y], s=lx.area(11.5), color=teal, marker="D", clip_on=False, zorder=5)
            ax_b2.text(18, y, note, ha="left", va="center", color=teal, weight=700, size=lx.px(lx.TYPE.note))

    ax_b2.set_yticks(y_b2)
    ax_b2.set_yticklabels([x[0] for x in items_b2], color=lx.T.text)
    ax_b2.set_xlim(0, 440)
    ax_b2.set_xticks([0, 100, 200, 300])
    ax_b2.set_ylim(-0.65, len(items_b2) - 0.35)
    ax_b2.set_xlabel("False positives (BH < 0.05, zero IFN-β)")

    alt = (
        "Multi-panel dark-plate chart auditing pseudobulk boundary-cell label uncertainty and post-clustering "
        "false positives on Kang et al. (2018) GSE96583 human PBMC single-cell RNA-seq (8 paired donors, 6,984 monocytes, "
        "zero raw UMI counts changed). Left panel (A): paired pseudobulk DEGs crossing 5% BH FDR out of 3,324 baseline "
        "PyDESeq2 0.7.0 calls (10,029 genes) under boundary-cell perturbations: dropping top 1% per stratum (60 cells) "
        "flips 68 DEGs; reassigning top 1% (60 cells) flips 99 (81 in R DESeq2 1.54.1); reassigning top 2% (131 cells) "
        "flips 155 (146 in R DESeq2); dropping top 5% (341 cells) flips 175; reassigning top 5% (341 cells) flips 254 "
        "(215 in R DESeq2); 5-fold CV relabeling (490 cells) flips 288; Leiden re-clustering at resolution 0.8 (625 cells) "
        "flips 368 and at resolution 1.2 (639 cells) flips 388. Top-right panel (B1, x-axis 0 to 60): false-positive "
        "gene calls (BH < 0.05) on unstimulated single-donor CD14+ monocytes (Donor 1015, 779 cells, 500 HVGs) under "
        "median splits of top Leiden markers FTH1 and S100A8: Seurat calls 48 (12 Bonferroni) on FTH1 and 14 (9 Bonferroni) "
        "on S100A8; Scanpy calls 10 on S100A8 (q = 4.8e-101) and 9 on FTH1 (q = 9.7e-21); Lixiviant selection-aware "
        "post-clustering testing calls 0 of 500 on both splits. Bottom-right panel (B2, separate x-axis 0 to 300): "
        "median false-positive calls across five balanced 4-vs-4 unstimulated donor splits (2,785 ctrl cells, 8,969 genes): "
        "Seurat cell-level calls 263 (range 212 to 425), Scanpy cell-level calls 118 (range 102 to 175), and donor-level "
        "PyDESeq2 and R DESeq2 pseudobulk both call a median of 0 (range 0 to 1)."
    )

    stem = FIG_DIR / "fig1_scrna_audit_2panel"
    written = lx.save(
        fig,
        stem,
        title="Pseudobulk boundary-cell label flips and unstimulated control false discoveries in GSE96583",
        alt=alt,
        caption="Paired pseudobulk DEGs flipped by monocyte boundary relabeling (Panel A) and false discoveries on unstimulated CD14+ monocytes under post-clustering splits (B1) and 4-vs-4 donor splits (B2).",
        inputs=[RES / "summary_label_uncertainty.csv", RES / "summary_double_dipping.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)

    shutil.copy2(written["png"], ASSETS_DIR / "scrna-pseudobulk-audit-2panel.png")
    prev = lx.preview(written["png"], width=560)
    shutil.move(str(prev), str(WORK_DIR / "scrna_pseudobulk_audit_2panel.feed.png"))
    print(f"[OK] Rendered hero: {written['png']}")
    return written["png"]


def render_thursday_square() -> Path:
    lx.use("plate", strict_fonts=True)
    traj = pd.read_csv(WORK_DIR / "spotlight_donor_trajectories.csv")
    panel_df = pd.read_csv(RES / "spotlight_panel_audit.csv").set_index("gene")

    fig, (ax_top, ax_bot) = lx.figure(
        headline="Reassigning 74 coin-flip boundary monocytes\nflips CXCL16 across 5% BH FDR",
        deck="GSE96583 CD14+ monocytes (8 paired donors, 10,029 genes): canonical IFN-β controls stay invariant",
        source="Kang et al. (2018) GSE96583 · PyDESeq2 0.7.0 & DESeq2 1.54.1 (~ donor + condition) · Lixiviant expression.sc.audit",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.12, 1.0],
        gap=125,
    )

    teal = lx.T.series[0]
    coral = lx.T.series[1]
    cream = lx.T.ink

    # ------------------------------------------------------------------
    # Top Panel A: CXCL16 per-donor DESeq2-normalized log2(stim/ctrl)
    # ------------------------------------------------------------------
    donors = traj["donor"].tolist()
    lfc_base = np.log2(traj["CXCL16_base_stim"] / traj["CXCL16_base_ctrl"]).to_numpy()
    lfc_d2 = np.log2(traj["CXCL16_d2_stim"] / traj["CXCL16_d2_ctrl"]).to_numpy()
    lfc_d5 = np.log2(traj["CXCL16_d5_stim"] / traj["CXCL16_d5_ctrl"]).to_numpy()

    order = np.argsort(lfc_base)
    donors_s = [donors[i] for i in order]
    lb = lfc_base[order]
    l2 = lfc_d2[order]
    l5 = lfc_d5[order]
    x = np.arange(len(donors_s))

    lx.axis(ax_top, grid="y", baseline=True)
    ax_top.set_title("A. CXCL16 per-donor shifts across boundary relabelings", pad=lx.px(58))
    ax_top.axhline(0.0, color=lx.T.muted, linewidth=lx.px(2), linestyle=(0, (5, 4)), zorder=2)

    for xi, y0, y2, y5 in zip(x, lb, l2, l5):
        ax_top.plot([xi, xi], [y0, y5], color=lx.T.faint, linewidth=lx.px(3), zorder=2)

    ax_top.scatter(x, lb, s=lx.area(13.5), color=coral, zorder=4, label="Baseline (q = 0.0212)")
    ax_top.scatter(x, l2, s=lx.area(13.0), marker="D", color=cream, edgecolor=lx.T.ground, linewidth=lx.px(1.5),
                   zorder=5, label="74 cells · ≤2% pool (q = 0.0672)")
    ax_top.scatter(x, l5, s=lx.area(13.0), marker="s", color=teal, zorder=4, label="177 cells · ≤5% pool (q = 0.220)")

    idx_1015 = donors_s.index("D1015")
    ax_top.annotate(
        "D1015 crosses 0",
        xy=(idx_1015, l5[idx_1015]),
        xytext=(idx_1015 - 1.15, 0.25),
        ha="center",
        va="bottom",
        color=teal,
        weight=600,
        size=lx.px(lx.TYPE.note),
        arrowprops={"arrowstyle": "->", "color": teal, "lw": lx.px(1.8), "shrinkA": 2, "shrinkB": 6},
    )

    ax_top.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.02),
        ncol=3,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.25,
        columnspacing=0.60,
    )

    ax_top.set_xticks(x)
    ax_top.set_xticklabels(donors_s, color=lx.T.text)
    ax_top.set_ylim(-0.78, 0.36)
    ax_top.set_yticks([-0.6, -0.4, -0.2, 0.0, 0.2])
    ax_top.set_ylabel("DESeq2-norm. log2(stim / ctrl)")

    # ------------------------------------------------------------------
    # Bottom Panel B: 5 audited immune DEGs crossing 5% BH FDR vs invariant ISGs
    # ------------------------------------------------------------------
    flip_genes = [
        ("C1QB", "C1QB (75 / 179 cells)"),
        ("CXCL16", "CXCL16 (74 / 177 cells)"),
        ("JUN", "JUN (61 / 181 cells)"),
        ("TMEM176B", "TMEM176B (168 cells)"),
        ("BACH1", "BACH1 (171 cells)"),
    ]
    ys = np.arange(len(flip_genes))[::-1]

    lx.axis(ax_bot, grid="x", baseline=True)
    ax_bot.set_title("B. Audited monocyte DEGs: Baseline → ≤2% pool → ≤5% pool", pad=lx.px(56))
    ax_bot.set_xscale("log")
    ax_bot.plot([0.05, 0.05], [-0.72, 4.55], color=lx.T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_bot.annotate(
        "5% BH FDR",
        (0.05, -0.58),
        xytext=(lx.px(10), 0),
        textcoords="offset points",
        ha="left",
        va="center",
        color=lx.T.muted,
        size=lx.px(lx.TYPE.note),
    )

    for idx, (g, lbl) in enumerate(flip_genes):
        y = float(ys[idx])
        q0 = float(panel_df.loc[g, "baseline_padj_pydeseq2"])
        q5 = float(panel_df.loc[g, "reassigned_5pct_padj_pydeseq2"])
        q2 = float(panel_df.loc[g, "reassigned_2pct_padj_pydeseq2"])
        ax_bot.plot([q0, q5], [y, y], color=lx.T.faint, linewidth=lx.px(3.5), zorder=2)
        ax_bot.scatter([q0], [y], s=lx.area(13.5), color=coral, zorder=4, label="Baseline" if idx == 0 else None)
        if g in ("CXCL16", "JUN", "C1QB"):
            ax_bot.scatter([q2], [y], s=lx.area(12.5), marker="D", color=cream, edgecolor=lx.T.ground, linewidth=lx.px(1.5),
                           zorder=5, label="≤2% pool (≤1.1% moved)" if g == "C1QB" else None)
        ax_bot.scatter([q5], [y], s=lx.area(13.5), marker="s", color=teal, zorder=4, label="≤5% pool (≤2.6% moved)" if idx == 0 else None)

        ax_bot.text(
            1.15,
            y,
            f"{q0:.4f} → {q5:.3f}",
            ha="left",
            va="center",
            color=teal,
            weight=600,
            size=lx.px(lx.TYPE.note),
        )

    ax_bot.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.02),
        ncol=3,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.25,
        columnspacing=0.65,
    )

    ax_bot.set_yticks(ys)
    ax_bot.set_yticklabels([lbl for _, lbl in flip_genes], color=lx.T.text)
    ax_bot.set_xlim(0.0012, 8.5)
    ax_bot.set_xticks([0.002, 0.01, 0.05, 0.2, 1.0])
    ax_bot.set_xticklabels(["0.002", "0.01", "0.05", "0.2", "1.0"])
    ax_bot.set_ylim(-1.45, len(flip_genes) - 0.35)
    ax_bot.set_xlabel("PyDESeq2 paired BH-adjusted p-value (q)")

    ax_bot.text(
        0.0015,
        -1.15,
        "Invariant controls (5% pool): ISG15, IFIT1, MX1, STAT1 (all q < 3e-30)",
        ha="left",
        va="center",
        color=lx.T.muted,
        size=lx.px(lx.TYPE.note),
        bbox={"facecolor": lx.T.ground, "edgecolor": "none", "pad": 3.0},
        zorder=5,
    )

    alt = (
        "Two-panel square dark-plate chart showing boundary-cell label flips in GSE96583 CD14+ monocyte "
        "pseudobulk differential expression (8 paired donors, 10,029 genes). Top panel (A): DESeq2-normalized "
        "paired donor log2(stim/ctrl) shifts for CXCL16 across all 8 donors (D107, D1488, D1244, D101, D1016, "
        "D1256, D1015, D1039). Under baseline hard labels, 7 of 8 donors decrease (PyDESeq2 q = 0.0212, R DESeq2 "
        "q = 0.0257); reassigning 74 coin-flip boundary monocytes (1.06% of monocytes, within the top 2% pool) "
        "pushes donor D1015 across zero and lifts CXCL16 above 5% FDR (PyDESeq2 q = 0.0672, R DESeq2 q = 0.0759); "
        "reassigning 177 cells within the top 5% pool (2.53%) lifts CXCL16 to q = 0.220 (R DESeq2 q = 0.243). "
        "Bottom panel (B): BH-adjusted q-value shifts on a log scale from baseline (coral circle) through the "
        "top 2% boundary pool (cream diamond) to the top 5% boundary pool (teal square) for five audited immune "
        "DEGs crossing 5% BH FDR: C1QB (0.0021 to 0.812; flips at 75 cells), CXCL16 (0.0212 to 0.220; flips at "
        "74 cells), JUN (0.0284 to 0.151; flips at 61 cells), TMEM176B (0.0324 to 0.095; 168 cells), and BACH1 "
        "(0.0168 to 0.094; 171 cells). Positive controls ISG15, IFIT1, MX1, and STAT1 remain invariant below q = 3e-30."
    )

    stem = FIG_DIR / "fig2_spotlight_gene_flip"
    written = lx.save(
        fig,
        stem,
        title="CXCL16 paired donor shifts and five audited monocyte DEGs crossing 5% BH FDR under boundary relabeling",
        alt=alt,
        caption="Paired 8-donor DESeq2-normalized shifts for CXCL16 (Panel A) and BH q-value shifts across five boundary-sensitive monocyte DEGs versus invariant canonical ISGs (Panel B).",
        inputs=[WORK_DIR / "spotlight_donor_trajectories.csv", RES / "spotlight_panel_audit.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)

    shutil.copy2(written["png"], ASSETS_DIR / "scrna-spotlight-gene-flip.png")
    prev = lx.preview(written["png"], width=560)
    shutil.move(str(prev), str(WORK_DIR / "scrna_spotlight_gene_flip.feed.png"))
    print(f"[OK] Rendered square detail: {written['png']}")
    return written["png"]


if __name__ == "__main__":
    render_hero()
    render_thursday_square()
