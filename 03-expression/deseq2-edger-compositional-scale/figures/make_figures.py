"""Render publication dark-plate figures for the DESeq2/edgeR compositional scale audit (GSE155000)."""
from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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
WORK_DIR.mkdir(parents=True, exist_ok=True)


def render_hero() -> Path:
    lx.use("plate", strict_fonts=True)
    ma = pd.read_csv(RES / "ngp_ma_summary.csv.gz")
    sm = json.loads((RES / "summary_metrics.json").read_text(encoding="utf-8"))
    ngp = sm["primary_dataset"]["cell_lines"]["NGP"]
    be2c = sm["primary_dataset"]["cell_lines"]["BE2C"]
    nbls = sm["primary_dataset"]["cell_lines"]["NBLS"]

    fig, (ax_l, ax_r) = lx.figure(
        headline="Default DESeq2 & edgeR invert 3,662–4,043 calls",
        deck="GSE155000 NGP neuroblastoma (ATRA vs. DMSO, 13,694 genes): 2.78× per-cell mRNA drop via pre-lysis ERCCs",
        source="Zimmerman et al. (2021) GSE155000 · DESeq2 1.54.1 · edgeR 5.0.0 · 21 pre-lysis cell-number ERCCs",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=[1.05, 1.15],
        gap=46,
    )
    fig.get_layout_engine().set(wspace=0.05)

    teal = lx.T.series[0]
    coral = lx.T.series[1]
    blue = lx.T.series[2]
    amber = lx.T.series[3]
    cream = lx.T.ink
    muted = lx.T.muted

    # ------------------------------------------------------------------
    # Panel A: Default DESeq2 MA plot on NGP highlighting the 3,662 sign-inverted hits
    # ------------------------------------------------------------------
    lx.axis(ax_l, grid="y", baseline=False)
    ax_l.set_title("A. Default DESeq2 MA plot (NGP)", pad=lx.px(82))

    x_log = np.log10(np.clip(ma["base_mean"].to_numpy(), 1.0, None))
    y_val = np.clip(ma["deseq2_default_lfc"].to_numpy(), -6.0, 6.0)
    cat = ma["category"].to_numpy()

    # Shaded coral inversion band between y = 0 and y = +1.477 (true per-cell zero)
    ax_l.axhspan(0.0, 1.4773, color=coral, alpha=0.10, zorder=1)
    ax_l.axhline(0.0, color=muted, linestyle="--", linewidth=1.1, alpha=0.85, zorder=2)
    ax_l.axhline(1.4773, color=teal, linestyle="-", linewidth=1.5, alpha=0.95, zorder=4)

    mask_ns = cat == "not_sig"
    mask_same = cat == "same_sign_sig"
    mask_inv_def = cat == "inverted_default_sig"
    mask_inv_both = cat == "inverted_both_sig"

    ax_l.scatter(x_log[mask_ns], y_val[mask_ns], s=4.5, color=muted, alpha=0.20, edgecolors="none", rasterized=True, zorder=2)
    ax_l.scatter(x_log[mask_same], y_val[mask_same], s=5.5, color=blue, alpha=0.26, edgecolors="none", rasterized=True, zorder=3)
    ax_l.scatter(x_log[mask_inv_def], y_val[mask_inv_def], s=7.0, color=amber, alpha=0.58, edgecolors="none", rasterized=True, zorder=4)
    ax_l.scatter(x_log[mask_inv_both], y_val[mask_inv_both], s=8.0, color=coral, alpha=0.74, edgecolors="none", rasterized=True, zorder=5)

    # Clean label on true per-cell zero line on the far left (ends around x ~ 2.2), well clear of TP53 (x >= 2.85)
    ax_l.text(
        0.82,
        1.78,
        "True zero (+1.48)",
        ha="left",
        va="bottom",
        color=teal,
        weight=700,
        size=lx.px(lx.TYPE.note),
        bbox={"facecolor": lx.T.ground, "edgecolor": "none", "pad": 1.6, "alpha": 0.90},
        zorder=7,
    )

    # Highlight 4 iconic genes with wide non-overlapping coordinates (TP53, RPL3, EEF1A1, MYCN)
    ma_idx = ma.set_index("gene")
    callouts = [
        ("TP53", (3.00, 3.95), coral, "left"),
        ("RPL3", (4.50, 5.15), coral, "center"),
        ("EEF1A1", (5.60, 3.15), coral, "right"),
        ("MYCN", (4.75, -4.85), blue, "center"),
    ]
    for g, (tx, ty), col, ha in callouts:
        gx = float(np.log10(ma_idx.loc[g, "base_mean"]))
        gy = float(np.clip(ma_idx.loc[g, "deseq2_default_lfc"], -6.0, 6.0))
        ax_l.scatter([gx], [gy], s=lx.area(8.0), color=cream, edgecolor=col, linewidth=1.6, zorder=8)
        ax_l.annotate(
            g,
            xy=(gx, gy),
            xytext=(tx, ty),
            ha=ha,
            va="center",
            color=cream,
            weight=700,
            size=lx.px(lx.TYPE.note),
            arrowprops={"arrowstyle": "-", "color": cream, "lw": 0.9, "alpha": 0.85},
            bbox={"facecolor": lx.T.ground, "edgecolor": "none", "pad": 1.8, "alpha": 0.92},
            zorder=9,
        )

    ax_l.set_xlim(0.75, 5.75)
    ax_l.set_xticks([1, 2, 3, 4, 5])
    ax_l.set_xticklabels(["10", "10²", "10³", "10⁴", "10⁵"])
    ax_l.set_ylim(-6.25, 6.35)
    ax_l.set_yticks([-6, -4, -2, 0, 2, 4, 6])
    ax_l.set_xlabel("Mean normalized count (baseMean)")
    ax_l.set_ylabel("Default DESeq2 log₂FC (clipped ±6)")

    leg_l = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=6.5, color=coral, label="Inverted, both sig (2,917)"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=6.5, color=amber, label="Inverted, def. only (745)"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=6.5, color=blue, label="Same sign (6,883)"),
    ]
    ax_l.legend(
        handles=leg_l,
        loc="lower left",
        bbox_to_anchor=(-0.03, 1.01),
        ncol=2,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.25,
        columnspacing=0.65,
    )

    # ------------------------------------------------------------------
    # Panel B: Diverging directional calls on ONE unified gene scale
    # ------------------------------------------------------------------
    lx.axis(ax_r, grid="x", baseline=False)
    ax_r.set_title("B. Directional calls vs. zero-shift controls", pad=lx.px(82))

    rows = [
        (5.1, "NGP · Default DESeq2", ngp["deseq2_def_down"], ngp["deseq2_def_up"] - ngp["deseq2_flip_any"], ngp["deseq2_flip_any"], "3,662 flipped"),
        (4.0, "NGP · Default edgeR", ngp["edger_tmm_down"], ngp["edger_tmm_up"] - ngp["edger_flip_any"], ngp["edger_flip_any"], "4,043 flipped"),
        (2.9, "NGP · Pre-lysis ERCC", ngp["deseq2_ercc_down"], ngp["deseq2_ercc_up"], 0, "91.1% down"),
        (0.9, "BE2C · Default DESeq2", be2c["deseq2_def_down"], be2c["deseq2_def_up"], 0, "0 flips (0.96×)"),
        (-0.2, "NBL-S · Default DESeq2", nbls["deseq2_def_down"], nbls["deseq2_def_up"], 0, "0 flips (0.95×)"),
    ]

    ax_r.axvline(0.0, color=cream, linewidth=1.0, alpha=0.65, zorder=2)
    ax_r.axhline(1.90, color=muted, linestyle=":", linewidth=1.1, alpha=0.65, zorder=1)
    ax_r.text(
        -1500,
        1.90,
        "Zero-shift controls (same GSE155000 run)",
        ha="center",
        va="center",
        color=muted,
        size=lx.px(lx.TYPE.note),
        bbox={"facecolor": lx.T.ground, "edgecolor": "none", "pad": 3.0},
        zorder=5,
    )

    bar_h = 0.60
    for y, lbl, dn, up_ret, up_inv, rtag in rows:
        ax_r.barh(y, -dn, height=bar_h, color=blue, alpha=0.90, edgecolor="none", zorder=3)
        if up_ret > 0:
            ax_r.barh(y, up_ret, height=bar_h, color=teal, alpha=0.90, edgecolor="none", zorder=3)
        if up_inv > 0:
            ax_r.barh(y, up_inv, left=up_ret, height=bar_h, color=coral, alpha=0.95, edgecolor="none", zorder=3)

        ax_r.text(
            -dn - 450,
            y,
            f"{dn:,}",
            ha="right",
            va="center",
            color=cream,
            weight=600,
            size=lx.px(lx.TYPE.note),
            zorder=5,
        )
        tot_up = up_ret + up_inv
        tag_col = coral if up_inv > 0 else teal
        ax_r.text(
            tot_up + 450,
            y,
            rtag,
            ha="left",
            va="center",
            color=tag_col,
            weight=700,
            size=lx.px(lx.TYPE.note),
            zorder=5,
        )

    ax_r.set_yticks([r[0] for r in rows])
    ax_r.set_yticklabels([r[1] for r in rows], color=lx.T.text)
    ax_r.set_xlim(-17600, 14600)
    ax_r.set_xticks([-12000, -6000, 0, 6000])
    ax_r.set_xticklabels(["−12k", "−6k", "0", "+6k"])
    ax_r.set_ylim(-1.40, 5.75)
    ax_r.set_xlabel("Significant genes (← Down | Up →, BH < 0.05)")

    ax_r.text(
        -1500,
        -1.08,
        "±2× flags 7,608 (99.5% of both-sig); 2,937 locked",
        ha="center",
        va="center",
        color=muted,
        size=lx.px(lx.TYPE.note),
        bbox={"facecolor": lx.T.ground, "edgecolor": "none", "pad": 2.0},
        zorder=6,
    )

    leg_r = [
        Patch(facecolor=blue, alpha=0.90, label="Down"),
        Patch(facecolor=teal, alpha=0.90, label="Same-sign up"),
        Patch(facecolor=coral, alpha=0.95, label="Inverted up"),
    ]
    ax_r.legend(
        handles=leg_r,
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.03),
        ncol=3,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.30,
        columnspacing=0.80,
    )

    alt = (
        "Two-panel dark-plate chart auditing compositional normalization on Zimmerman et al. (2021) GSE155000 "
        "neuroblastoma bulk RNA-seq (ATRA vs. DMSO, 6 days, n = 3 per arm, BH < 0.05). Left panel (A): default "
        "DESeq2 1.54.1 MA plot across 13,694 expressed NGP genes showing mean normalized count versus default log2 "
        "fold change (display-clipped at +-6), with a horizontal dashed line at zero and a solid teal line at +1.48 "
        "log2 marking per-cell zero under 21 pre-lysis cell-number ERCC spike-ins (0.359x global mRNA shift, a "
        "2.78x collapse). Inside the shaded coral inversion band between 0 and +1.48, 3,662 default DESeq2 "
        "significant upregulated calls flip to downregulated per cell (2,917 coral dots significant in both opposite "
        "directions; 745 amber dots significant under default DESeq2 only), while 6,883 blue dots keep the same "
        "sign; direct callouts mark TP53, RPL3, and EEF1A1 inside the inversion band and MYCN below. Right panel "
        "(B): diverging directional gene counts on one unified gene scale (downward left in blue, same-sign upward "
        "right in teal, inverted upward right in coral). On NGP, default DESeq2 calls 5,234 down and 5,311 up "
        "(1,649 same-sign up, 3,662 flipped), default edgeR 5.0.0 TMM calls 5,435 down and 5,694 up (1,651 same-sign "
        "up, 4,043 flipped), and pre-lysis ERCC DESeq2 calls 11,132 down (91.1%) and 1,088 up. On built-in "
        "zero-shift controls from the same GSE155000 run, default DESeq2 calls 4,980 down / 5,053 up in BE2C (0.96x "
        "shift, 0 sign flips) and 3,175 down / 3,406 up in NBL-S (0.95x shift, 0 sign flips). A bottom note reports "
        "that an unanchored +-2x audit flags 7,608 of 10,545 calls (99.5% of both-significant flips) while leaving "
        "2,937 sign-locked."
    )

    stem = FIG_DIR / "fig1_compositional_scale_2panel"
    written = lx.save(
        fig,
        stem,
        title="Default DESeq2 and edgeR invert 3,662–4,043 calls under a 2.78x global mRNA collapse in GSE155000 NGP",
        alt=alt,
        caption="Default DESeq2 MA plot highlighting the 0 to +1.48 log2 compositional inversion band in NGP (Panel A) and directional gene counts across NGP versus built-in zero-shift controls BE2C and NBL-S (Panel B).",
        inputs=[RES / "ngp_ma_summary.csv.gz", RES / "summary_metrics.json"],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)

    shutil.copy2(written["png"], ASSETS_DIR / "deseq2-edger-compositional-scale-2panel.png")
    prev = lx.preview(written["png"], width=560)
    shutil.move(str(prev), str(WORK_DIR / "fig1_compositional_scale_2panel.feed.png"))
    print(f"[OK] Rendered hero: {written['png']}")
    return written["png"]


def render_square_detail() -> Path:
    lx.use("plate", strict_fonts=True)
    spot = pd.read_csv(RES / "spotlight_genes.csv").set_index("gene")
    ercc = pd.read_csv(RES / "ercc_all_lines_shifts.csv")

    fig, (ax_top, ax_bot) = lx.figure(
        headline="Spotlight inversions, ERCC scatter & controls",
        deck="GSE155000: default DESeq2 ± 2× bounds, pre-lysis ERCC 95% CIs, and 76 ERCCs across 3 cell lines",
        source="Zimmerman et al. (2021) GSE155000 · DESeq2 1.54.1 · 21 NGP, 24 BE2C, 31 NBL-S pre-lysis ERCCs",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.52, 0.90],
        gap=84,
    )
    fig.get_layout_engine().set(hspace=0.18)

    teal = lx.T.series[0]
    coral = lx.T.series[1]
    blue = lx.T.series[2]
    amber = lx.T.series[3]
    cream = lx.T.ink
    muted = lx.T.muted

    # ------------------------------------------------------------------
    # Top Panel (A): 9 spotlight genes forest plot (Default + +-2x window vs. Pre-lysis ERCC + 95% CI)
    # ------------------------------------------------------------------
    lx.axis(ax_top, grid="x", baseline=False)
    ax_top.set_title("A. NGP spotlight genes: default vs. ±2× vs. pre-lysis ERCC", pad=lx.px(92))

    genes_a = [
        ("RARA", "RARA (loses BH)"),
        ("EEF1A1", "EEF1A1 (translation)"),
        ("TP53", "TP53 (tumor suppressor)"),
        ("BRD4", "BRD4 (chromatin)"),
        ("EP300", "EP300 (acetyltransf.)"),
        ("RPL3", "RPL3 (ribosomal)"),
        ("B2M", "B2M (MHC-I / ref)"),
        ("ACTB", "ACTB (housekeeping)"),
        ("MYCN", "MYCN (sign-locked)"),
    ]
    ys = np.arange(len(genes_a))[::-1]
    ax_top.axvline(0.0, color=cream, linestyle="--", linewidth=1.2, alpha=0.80, zorder=2)

    for y, (g, _) in zip(ys, genes_a):
        r = spot.loc[g]
        d_lfc = float(r["deseq2_default_log2fc"])
        w_lo = float(r["unanchored_2x_low"])
        w_hi = float(r["unanchored_2x_high"])
        e_lfc = float(r["ercc_deseq2_log2fc"])
        c_lo = float(r["ercc_ci95_low"])
        c_hi = float(r["ercc_ci95_high"])

        ax_top.plot([w_lo, w_hi], [y + 0.17, y + 0.17], color=muted, linewidth=2.6, alpha=0.78, zorder=3)
        ax_top.scatter([d_lfc], [y + 0.17], s=lx.area(8.8), color=coral, marker="o", zorder=5)

        ercc_col = amber if g == "RARA" else teal
        ax_top.plot([c_lo, c_hi], [y - 0.17, y - 0.17], color=ercc_col, linewidth=3.3, alpha=0.95, zorder=4)
        ax_top.scatter([e_lfc], [y - 0.17], s=lx.area(9.0), color=ercc_col, marker="D", zorder=6)

        if g == "RARA":
            note = "+1.95 → +0.49 (loses BH, padj=0.38)"
            ncol = amber
        elif g == "ACTB":
            note = "−0.08 (NS) → −1.54"
            ncol = teal
        elif g == "MYCN":
            note = "−3.26 → −4.73 (locked)"
            ncol = blue
        else:
            note = f"{d_lfc:+.2f} → {e_lfc:+.2f}"
            ncol = cream
        ax_top.text(3.30, y, note, ha="left", va="center", color=ncol, weight=600, size=lx.px(lx.TYPE.note), zorder=7)

    ax_top.set_yticks(ys)
    ax_top.set_yticklabels([lbl for _, lbl in genes_a], color=lx.T.text)
    ax_top.set_xlim(-5.45, 8.70)
    ax_top.set_xticks([-5, -3, -1, 0, 1, 3])
    ax_top.set_ylim(-1.35, len(genes_a) - 0.25)
    ax_top.set_xlabel("log₂ fold change (ATRA / DMSO)")

    ax_top.text(
        -5.30,
        -1.02,
        "Off-scale sign-locked up: CRABP2 (+10.75 → +9.28) · FN1 (+7.81 → +6.35)",
        ha="left",
        va="center",
        color=muted,
        size=lx.px(lx.TYPE.note),
        bbox={"facecolor": lx.T.ground, "edgecolor": "none", "pad": 2.0},
        zorder=6,
    )

    leg_top = [
        Line2D([0], [0], color=muted, lw=2.6, marker="o", markersize=7.2, markerfacecolor=coral, markeredgecolor=coral, label="Default ± 2× window"),
        Line2D([0], [0], color=teal, lw=3.2, marker="D", markersize=7.2, markerfacecolor=teal, markeredgecolor=teal, label="ERCC ± 95% CI (settled)"),
        Line2D([0], [0], color=amber, lw=3.2, marker="D", markersize=7.2, markerfacecolor=amber, markeredgecolor=amber, label="Loses BH across ERCC CI (RARA)"),
    ]
    ax_top.legend(
        handles=leg_top,
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.01),
        ncol=2,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.35,
        columnspacing=0.90,
    )

    # ------------------------------------------------------------------
    # Bottom Panel (B): Pre-lysis ERCC transcript shift distributions across NGP, BE2C, NBL-S
    # ------------------------------------------------------------------
    lx.axis(ax_bot, grid="x", baseline=False)
    ax_bot.set_title("B. Per-transcript pre-lysis ERCC shift across 3 cell lines", pad=lx.px(82))
    ax_bot.axvline(0.0, color=cream, linestyle="--", linewidth=1.2, alpha=0.80, zorder=2)

    sm_b = json.loads((RES / "summary_metrics.json").read_text(encoding="utf-8"))["primary_dataset"]["cell_lines"]

    def rep_ci95(line_code: str) -> tuple[float, float, float]:
        sf_d = sm_b[line_code]["deseq2_default_size_factors"]
        sf_e = sm_b[line_code]["ercc_prelysis_size_factors"]
        dmso_lr = [np.log2(sf_d[k] / sf_e[k]) for k in sorted(sf_d) if "_DMSO_" in k]
        atra_lr = [np.log2(sf_d[k] / sf_e[k]) for k in sorted(sf_d) if "_ATRA_" in k]
        diff = float(np.mean(atra_lr) - np.mean(dmso_lr))
        se = float(np.sqrt((np.var(dmso_lr, ddof=1) + np.var(atra_lr, ddof=1)) / 3.0))
        hw = 2.7764451051977987 * se  # t_{0.975, df=4}
        return diff, diff - hw, diff + hw

    ngp_gm, ngp_lo, ngp_hi = rep_ci95("NGP")
    be2c_gm, be2c_lo, be2c_hi = rep_ci95("BE2C")
    nbls_gm, nbls_lo, nbls_hi = rep_ci95("NBLS")

    lines_b = [
        ("NGP", "NGP (21 ERCCs, 21/21 < 0)", coral, ngp_gm, (ngp_lo, ngp_hi), "−1.48 ± 0.36 (0.36×)"),
        ("BE2C", "BE2C (24 ERCCs, control)", blue, be2c_gm, (be2c_lo, be2c_hi), "−0.06 (0.96× · 0 flips)"),
        ("NBLS", "NBL-S (31 ERCCs, control)", blue, nbls_gm, (nbls_lo, nbls_hi), "−0.07 (0.95× · 0 flips)"),
    ]
    rng = np.random.default_rng(42)
    yb = np.arange(len(lines_b))[::-1]

    for y, (code, _, col, gm, ci_pair, note) in zip(yb, lines_b):
        vals = ercc.loc[ercc["cell_line"] == code, "implied_global_mrna_log2_shift"].to_numpy()
        jitter = rng.uniform(-0.14, 0.14, size=len(vals))
        ax_bot.scatter(vals, y + jitter, s=lx.area(5.8), color=col, alpha=0.68, edgecolors="none", zorder=3)
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        ax_bot.plot([q25, q75], [y + 0.04, y + 0.04], color=cream, linewidth=3.0, alpha=0.92, zorder=4)
        ax_bot.plot([ci_pair[0], ci_pair[1]], [y - 0.28, y - 0.28], color=teal, linewidth=3.0, alpha=0.95, zorder=5)
        ax_bot.scatter([gm], [y - 0.28], s=lx.area(8.6), color=teal, marker="D", zorder=6)

        ax_bot.text(
            0.72,
            y,
            note,
            ha="left",
            va="center",
            color=teal if code == "NGP" else cream,
            weight=700 if code == "NGP" else 600,
            size=lx.px(lx.TYPE.note),
            zorder=7,
        )

    ax_bot.set_yticks(yb)
    ax_bot.set_yticklabels([x[1] for x in lines_b], color=lx.T.text)
    ax_bot.set_xlim(-2.65, 2.75)
    ax_bot.set_xticks([-2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5])
    ax_bot.set_ylim(-0.65, len(lines_b) - 0.35)
    ax_bot.set_xlabel("Implied global mRNA shift (log₂ ATRA / DMSO)")

    leg_bot = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=6.5, color=coral, label="NGP ERCCs"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=6.5, color=blue, label="Control ERCCs"),
        Line2D([0], [0], color=cream, lw=3.0, label="Per-ERCC IQR"),
        Line2D([0], [0], color=teal, lw=3.0, marker="D", markersize=7.0, markerfacecolor=teal, markeredgecolor=teal, label="Geom. mean (± 95% CI)"),
    ]
    ax_bot.legend(
        handles=leg_bot,
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.01),
        ncol=2,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.35,
        columnspacing=0.90,
    )

    alt = (
        "Two-panel square dark-plate chart auditing spotlight gene fold-change intervals and pre-lysis ERCC "
        "scatter on Zimmerman et al. (2021) GSE155000. Top panel (A): horizontal log2 fold-change interval plot "
        "across 9 NGP genes showing default DESeq2 1.54.1 point estimates (coral circle) with unanchored +-2x "
        "sensitivity spans (grey bar) above pre-lysis ERCC point estimates and biological-replicate 95% confidence "
        "intervals (+-0.362 log2; teal diamond and teal bar when settled, amber diamond and amber bar when BH "
        "significance is lost across the ERCC interval). Six spotlight genes called upregulated under default "
        "DESeq2 cross zero within +-2x and settle strictly negative under pre-lysis ERCC calibration: EEF1A1 "
        "(+0.62 to -0.84), TP53 (+0.60 to -0.86), BRD4 (+0.56 to -0.91), EP300 (+0.51 to -0.96), RPL3 (+0.50 to "
        "-0.96), and B2M (+0.24 to -1.23). Housekeeping control ACTB moves from -0.08 (non-significant) to -1.54, "
        "sign-locked MYCN shifts from -3.26 to -4.73, and RARA drops from +1.95 to +0.49 with its ERCC 95% CI "
        "reaching +0.12 (loses BH significance across the ERCC CI, max padj = 0.379, marked in amber); a footnote "
        "notes off-scale sign-locked up controls CRABP2 (+10.75 to +9.28) and FN1 (+7.81 to +6.35). Bottom panel "
        "(B): per-transcript pre-lysis ERCC implied global mRNA log2 shifts across 3 neuroblastoma cell lines, "
        "keyed by NGP ERCCs (coral dots), control ERCCs (blue dots), per-ERCC IQR (cream bars), and geometric mean "
        "with biological-replicate 95% CI (teal diamonds and bars): all 21 detected ERCCs in NGP shift negative "
        "(-1.48 +- 0.36 log2, 0.36x), whereas 24 ERCCs in BE2C (-0.06 log2, 0.96x, 0 flips) and 31 ERCCs in NBL-S "
        "(-0.07 log2, 0.95x, 0 flips) cluster tightly around zero."
    )

    stem = FIG_DIR / "fig2_spotlight_scale_intervals"
    written = lx.save(
        fig,
        stem,
        title="Spotlight gene sign inversions and pre-lysis ERCC transcript shift distributions across GSE155000",
        alt=alt,
        caption="Default DESeq2 ±2× sensitivity spans versus pre-lysis ERCC 95% CIs for nine NGP genes (Panel A) and per-transcript pre-lysis ERCC shift distributions across NGP, BE2C, and NBL-S (Panel B).",
        inputs=[RES / "spotlight_genes.csv", RES / "ercc_all_lines_shifts.csv", RES / "summary_metrics.json"],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)

    shutil.copy2(written["png"], ASSETS_DIR / "deseq2-edger-spotlight-intervals.png")
    prev = lx.preview(written["png"], width=560)
    shutil.move(str(prev), str(WORK_DIR / "fig2_spotlight_scale_intervals.feed.png"))
    print(f"[OK] Rendered square detail: {written['png']}")
    return written["png"]


if __name__ == "__main__":
    render_hero()
    render_square_detail()
