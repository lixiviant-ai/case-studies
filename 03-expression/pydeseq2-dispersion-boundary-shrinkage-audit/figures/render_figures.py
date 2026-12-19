#!/usr/bin/env python3
"""Render publication-grade dark-plate figures for the PyDESeq2 0.7.0 case study."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Optional path to local lixfig style module via LIXFIG_DIR environment variable
_style_dir = os.environ.get("LIXFIG_DIR")
if _style_dir:
    sys.path.insert(0, _style_dir)
import lixfig as lx  # noqa: E402

COMP = Path(__file__).resolve().parents[1]
RES = COMP / "results"
FIG_DIR = COMP / "figures"
ASSETS_DIR = COMP.parent / "analyses" / "assets"
ASSETS_DIR.mkdir(parents=True, exist_ok=True)


def render_hero_2panel() -> Path:
    lx.use("plate", strict_fonts=True)
    arh = pd.read_csv(RES / "curve_data_arhgef40.csv")
    lyp = pd.read_csv(RES / "curve_data_lypd2.csv")

    fig, (ax1, ax2) = lx.figure(
        headline="Local stopping in PyDESeq2 0.7 flips RNA-seq calls",
        deck="Exact declared negative-binomial objectives: default PyDESeq2 0.7.0 return points vs. global optima",
        source="Himes et al. (2014) GSE52778 & Bottomly et al. (2011) SRP004777 · CC BY 4.0 · PyDESeq2 0.7.0",
        size="wide",
        nrows=1,
        ncols=2,
        gap=108,
    )

    # ---- Panel A: ARHGEF40 Genewise 1e-8 Boundary Lock-In (airway) ----
    ax1.set_title("Genewise 10⁻⁸ lock-in (ARHGEF40, airway)")
    lx.axis(ax1, grid="y", baseline=True)

    mask_a = arh["log10_alpha"] <= -0.5
    x_a = arh.loc[mask_a, "log10_alpha"].values
    y_a = arh.loc[mask_a, "delta_log_lik_vs_opt"].values
    ax1.plot(x_a, y_a, color=lx.T.ink, linewidth=lx.px(4), zorder=3)

    # Prior exclusion cutoff at 100 * min_disp = 1e-6 (log10 = -6.0)
    lx.refline(ax1, -6.0, "Prior floor (10⁻⁶)", orient="v", side="right")

    # Point A: PyDESeq2 0.7.0 at alpha = 1e-8 (log10 = -8.0)
    y_py_a = float(arh.loc[arh["log10_alpha"].sub(-8.0).abs().idxmin(), "delta_log_lik_vs_opt"])
    ax1.scatter([-8.0], [y_py_a], s=lx.area(20), color=lx.T.up, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=5)
    lx.callout(
        ax1,
        (-8.0, y_py_a),
        "PyDESeq2 0.7.0 (10⁻⁸)\nconv=True · < 10⁻⁶ prior",
        dx=6,
        dy=72,
        ha="left",
        va="bottom",
    )

    # Point B: Global Cox-Reid optimum (exact alpha = 1.5639e-02)
    x_opt_a = float(np.log10(0.01563894))
    gap_a = abs(y_py_a)
    ax1.scatter([x_opt_a], [0.0], s=lx.area(20), color=lx.T.ink, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=5)
    lx.callout(
        ax1,
        (x_opt_a, 0.0),
        f"Global optimum (1.56e-02)\nΔ = +{gap_a:.1f} · 1.56M× higher",
        dx=-102,
        dy=-36,
        ha="right",
        va="top",
    )

    ax1.set_xlim(-8.4, -0.3)
    ax1.set_ylim(-27.5, 3.2)
    ax1.set_xticks([-8, -6, -4, -2])
    ax1.set_xticklabels(["10⁻⁸", "10⁻⁶", "10⁻⁴", "10⁻²"])
    ax1.set_yticks([0, -5, -10, -15, -20, -25])
    ax1.set_xlabel("Genewise dispersion α (log scale)")
    ax1.set_ylabel("Δ Cox–Reid log-lik vs. optimum")

    # ---- Panel B: Lypd2 Bimodal Adaptive Cauchy Profile (Bottomly) ----
    ax2.set_title("Cauchy shrinkage trap (Lypd2, Bottomly)")
    lx.axis(ax2, grid="y", baseline=True)

    mask_b = (lyp["log2_fc"] >= -0.6) & (lyp["log2_fc"] <= 4.3)
    x_b = lyp.loc[mask_b, "log2_fc"].values
    y_b = lyp.loc[mask_b, "delta_log_posterior_vs_opt"].values
    ax2.plot(x_b, y_b, color=lx.T.ink, linewidth=lx.px(4), zorder=3)

    # Filter threshold at log2FC = +1.0
    lx.refline(ax2, 1.0, "|log₂FC| = 1 cutoff", orient="v", side="right")

    # Point A: PyDESeq2 0.7.0 trapped near zero (Lypd2, padj = 0.0094, ||grad|| = 1.9e-9)
    x_py_b, y_py_b = 0.2086, -1.1102
    ax2.scatter([x_py_b], [y_py_b], s=lx.area(20), color=lx.T.up, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=5)
    lx.callout(
        ax2,
        (x_py_b, y_py_b),
        "PyDESeq2 0.7.0 (+0.21, conv=True)\nRank 2,460 · dropped",
        dx=125,
        dy=-140,
        ha="left",
        va="center",
    )

    # Point B: Global MAP at +2.8449
    x_opt_b, y_opt_b = 2.8449, 0.0
    ax2.scatter([x_opt_b], [y_opt_b], s=lx.area(20), color=lx.T.ink, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=5)
    lx.callout(
        ax2,
        (x_opt_b, y_opt_b),
        "Global MAP (+2.84)\nRank 82 · Δ = +1.11",
        dx=14,
        dy=-66,
        ha="center",
        va="top",
    )

    ax2.set_xlim(-0.7, 4.4)
    ax2.set_ylim(-3.15, 0.42)
    ax2.set_xticks([0, 1, 2, 3, 4])
    ax2.set_xticklabels(["0", "+1", "+2", "+3", "+4"])
    ax2.set_yticks([0.0, -1.0, -2.0, -3.0])
    ax2.set_xlabel("Shrunken log₂ fold change (padj = 0.0094)")
    ax2.set_ylabel("Δ log-posterior vs. optimum")

    alt = (
        "Two-panel dark-plate chart comparing default PyDESeq2 0.7.0 return points against global optima "
        "under PyDESeq2's exact declared negative-binomial objectives. Left panel (ARHGEF40 in airway GSE52778): "
        "Cox-Reid genewise log-likelihood peaks globally at dispersion alpha = 1.56e-2, whereas PyDESeq2 0.7.0 "
        "stops with converged=True at 1e-8 (Delta log-likelihood = -23.3), placing it below the 1e-6 threshold "
        "used by fit_dispersion_prior. Right panel (Lypd2 in Bottomly SRP004777, padj = 0.0094): bimodal adaptive "
        "Cauchy shrinkage log-posterior peaks globally at log2FC = +2.84 (rank 82, passing |log2FC| >= 1), whereas "
        "PyDESeq2 0.7.0 stops with converged=True at the lower near-zero mode +0.21 (Delta = -1.11, rank 2,460, dropped)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "pydeseq2_audit_2panel",
        title="PyDESeq2 0.7.0 dispersion-boundary and bimodal Cauchy shrinkage analysis",
        alt=alt,
        inputs=[RES / "curve_data_arhgef40.csv", RES / "curve_data_lypd2.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    (ASSETS_DIR / "pydeseq2_audit_2panel.png").write_bytes(out["png"].read_bytes())
    prev = lx.preview(out["png"], width=560)
    prev_dst = COMP.parent / "work" / "pydeseq2_audit_2panel.feed.png"
    prev_dst.write_bytes(prev.read_bytes())
    prev.unlink()
    print("Rendered hero 2-panel cleanly ->", out["png"])
    return out["png"]


def render_square_lypd2() -> Path:
    lx.use("plate", strict_fonts=True)
    lyp = pd.read_csv(RES / "curve_data_lypd2.csv")
    smp = pd.read_csv(RES / "lypd2_sample_counts.csv")

    fig, (ax1, ax2) = lx.figure(
        headline="Bimodal Cauchy shrinkage hides a 1% FDR\nmouse gene below |log₂FC| = 1",
        deck="Lypd2 (ENSMUSG00000022595, padj = 0.0094) across 21 mouse striatal libraries (Bottomly et al., 2011)",
        source="Bottomly et al. (2011), PLOS ONE (SRP004777) · CC BY 4.0 · PyDESeq2 0.7.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.45, 0.85],
        gap=112,
    )

    ax1.set_title("Profile adaptive Cauchy log-posterior across log₂ fold change")
    lx.axis(ax1, grid="y", baseline=True)

    mask = (lyp["log2_fc"] >= -0.8) & (lyp["log2_fc"] <= 4.5)
    x = lyp.loc[mask, "log2_fc"].values
    y = lyp.loc[mask, "delta_log_posterior_vs_opt"].values
    ax1.plot(x, y, color=lx.T.ink, linewidth=lx.px(4.5), zorder=3)

    lx.refline(ax1, 1.0, "|log₂FC| = 1 filter", orient="v", side="right")

    ax1.scatter([0.2086], [-1.1102], s=lx.area(22), color=lx.T.up, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=5)
    lx.callout(
        ax1,
        (0.2086, -1.1102),
        "PyDESeq2 0.7.0 (+0.21, conv=True)\nLocal mode · rank 2,460 · fails |LFC| ≥ 1",
        dx=195,
        dy=-185,
        ha="left",
        va="center",
    )

    ax1.scatter([2.8449], [0.0], s=lx.area(22), color=lx.T.ink, edgecolors=lx.T.ground, linewidths=lx.px(3), zorder=5)
    lx.callout(
        ax1,
        (2.8449, 0.0),
        "Global MAP (+2.84, resolved > +1)\nΔ = +1.11 · rank 82 · unshrunken MLE +3.02",
        dx=8,
        dy=-84,
        ha="center",
        va="top",
    )

    ax1.set_xlim(-0.85, 4.55)
    ax1.set_ylim(-3.15, 0.45)
    ax1.set_xticks([0, 1, 2, 3, 4])
    ax1.set_xticklabels(["0", "+1", "+2", "+3", "+4"])
    ax1.set_yticks([0.0, -1.0, -2.0, -3.0])
    ax1.set_xlabel("Candidate shrunken log₂ fold change (DBA/2J vs. C57BL/6J)")
    ax1.set_ylabel("Δ log-posterior vs. global MAP")

    ax2.set_title("Observed normalized counts across all 21 mice (Lypd2)")
    lx.axis(ax2, grid="x", baseline=True)

    c57 = smp[smp["strain"] == "C57BL/6J"]["normalized_count"].values
    dba = smp[smp["strain"] == "DBA/2J"]["normalized_count"].values
    rng = np.random.default_rng(42)
    y_c57 = 1.0 + rng.uniform(-0.14, 0.14, size=len(c57))
    y_dba = 0.0 + rng.uniform(-0.14, 0.14, size=len(dba))

    ax2.scatter(c57, y_c57, s=lx.area(18), color=lx.T.context, edgecolors=lx.T.ground, linewidths=lx.px(2.5), zorder=4)
    ax2.scatter(dba, y_dba, s=lx.area(18), color=lx.T.ink, edgecolors=lx.T.ground, linewidths=lx.px(2.5), zorder=4)

    ax2.plot([np.mean(c57), np.mean(c57)], [0.74, 1.26], color=lx.T.muted, linewidth=lx.px(4), zorder=5)
    ax2.plot([np.mean(dba), np.mean(dba)], [-0.26, 0.26], color=lx.T.series[0], linewidth=lx.px(4), zorder=5)

    lx.label(ax2, np.mean(c57) + 0.14, 1.32, f"Mean {np.mean(c57):.2f} (2 raw reads across 10 mice)", dx=6, dy=0, va="bottom", color=lx.T.muted)
    lx.label(ax2, np.mean(dba) + 0.16, 0.34, f"Mean {np.mean(dba):.2f} (31 raw reads across 8 of 11 mice)", dx=6, dy=0, va="bottom", color=lx.T.text, weight=500)

    ax2.set_xlim(-0.4, 7.6)
    ax2.set_ylim(-0.55, 1.72)
    ax2.set_yticks([0.0, 1.0])
    ax2.set_yticklabels(["DBA/2J (n = 11)", "C57BL/6J (n = 10)"])
    ax2.set_xticks([0, 2, 4, 6])
    ax2.set_xlabel("Size-factor normalized counts per mouse")

    alt = (
        "Two-panel square dark-plate chart detailing the bimodal adaptive Cauchy shrinkage trap on mouse "
        "gene Lypd2 (ENSMUSG00000022595, padj = 0.0094) in Bottomly et al. (2011, SRP004777). Top panel: "
        "profile log-posterior shows a local mode near +0.21 separated from the global peak; PyDESeq2 0.7.0 "
        "stops with converged=True at the lower local mode (+0.21, rank 2,460, failing |log2FC| >= 1), "
        "while the global MAP optimum sits at +2.84 (Delta log-posterior = +1.11, rank 82, resolved > +1, "
        "unshrunken MLE +3.02). Bottom panel: observed size-factor normalized counts across all 21 mice "
        f"(C57BL/6J mean {np.mean(c57):.2f}, 2 raw reads total; DBA/2J mean {np.mean(dba):.2f}, 31 raw reads across 8 of 11 mice)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "pydeseq2_cauchy_bimodal_square",
        title="Bimodal adaptive Cauchy shrinkage trap on mouse Lypd2 (Bottomly, PyDESeq2 0.7.0)",
        alt=alt,
        inputs=[RES / "curve_data_lypd2.csv", RES / "lypd2_sample_counts.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    (ASSETS_DIR / "pydeseq2_cauchy_bimodal_square.png").write_bytes(out["png"].read_bytes())
    prev = lx.preview(out["png"], width=560)
    prev_dst = COMP.parent / "work" / "pydeseq2_cauchy_bimodal_square.feed.png"
    prev_dst.write_bytes(prev.read_bytes())
    prev.unlink()
    print("Rendered square Lypd2 plate cleanly ->", out["png"])
    return out["png"]


if __name__ == "__main__":
    render_hero_2panel()
    render_square_lypd2()
