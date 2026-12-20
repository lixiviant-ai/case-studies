"""Render the Replogle RPE1 Perturb-seq dark-plate figures from public tables.

Run from the companion repository root or figures/ folder:
    python figures/render.py

Set LIXIVIANT_FONT_DIR to a folder containing Inter and Source Serif 4 TTF/OTF
files before rendering release outputs. Writes deterministic PNG, SVG, and JSON
manifests for both figures (audit == [], strict=True).
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

HERE = Path(__file__).resolve().parent
COMPANION = HERE.parent
sys.path.insert(0, str(HERE))
import lixfig as lx  # noqa: E402

ALT_HERO = (
    "Two-panel dark-plate chart of guide and batch eligibility across 167,119 cells, "
    "985 targets, 120 genes, and 56 GEM groups in Replogle RPE1 Perturb-seq (Zenodo 12517650). "
    "Panel A uses horizontal bars of eligible targets out of 985 across four policies: "
    "single-guide filtering retains 0 of 985 targets (0 cells, 0 BH hits); "
    "paired-guide retention at n_min = 24 keeps 15 of 985 targets (970 dropped, 98.48%, "
    "30 BH hits across 118,200 pairs); naive gene-prefix matching at n_min = 4 keeps 965 of 985 "
    "targets (dropping 20 HGNC-alias targets and 3,629 cells); and declared single-target pairs "
    "at n_min = 4 retain all 985 of 985 targets (167,119 cells, 1,762 BH and 414 FWER hits "
    "across 413 targets, a 58.7x discovery gain). Panel B plots SLC1A5 cells per GEM group "
    "(range 17 to 51; controls 119 to 260) against dashed cutoffs at 24 and 4 cells per arm: "
    "50 qualifying batches appear as grey circles and 6 batches below 24 (GEM groups 4, 18, 23, "
    "30, 45, and 48) appear as cream diamonds, with a callout to GEM 18 at 23 cells (one short "
    "of 24; all 56 qualify at n_min = 4)."
)

CAPTION_HERO = (
    "Left: Eligible targets out of 985 across four guide and batch policies on the 167,119-cell, "
    "120-gene, 56-GEM-group Replogle RPE1 screen (118,200 gene-target pairs, covariate_crt with "
    "median_ratio normalization on X spliced counts). Single-guide filtering drops every cell "
    "(0/985 targets); requiring n_min = 24 cells per arm drops 970/985 targets (98.48%, 30 BH hits); "
    "naive guide-prefix matching drops 20 HGNC-renamed targets (3,629 cells); declared single-target "
    "pairs at n_min = 4 retain all 985 targets (1,762 BH and 414 FWER hits across 413 targets, "
    "58.7x more BH discoveries than n_min = 24). Right: SLC1A5 cell counts in each of 56 GEM groups "
    "(controls range 119 to 260, clearing both cutoffs). Fifty groups meet n_min = 24 (grey circles), "
    "while 6 fall below 24 (cream diamonds: GEM 4, 18, 23, 30, 45, and 48; GEM 18 has 23 SLC1A5 "
    "cells, one short of 24). All 56 groups qualify at n_min = 4."
)

ALT_SQUARE = (
    "Two-panel square dark-plate chart of leave-one-out non-targeting control calibration across "
    "32 constructs and 120 genes (3,840 null contrasts) in Replogle RPE1 Perturb-seq (Zenodo 12517650). "
    "Panel A compares empirical false-positive rates at p < 0.01 against the 1.00% nominal dashed "
    "line using horizontal bars (solid for X spliced counts, hatched for layers/matrix total counts): "
    "Lixiviant covariate_crt holds 1.07% on X (5.49% at p < 0.05) and 1.43% on matrix (5.47% at "
    "p < 0.05); PyDESeq2 0.7.0 GEM-group pseudobulk holds 0.81% on X (4.06% at p < 0.05, 0 BH "
    "false positives, requiring at least 2 batches); default pooled Scanpy 1.13.1 Wilcoxon inflates "
    "tail false positives to 2.21% on X (6.95% at p < 0.05, 7 BH false positives) and 2.55% on "
    "matrix (7.63% at p < 0.05, 9 BH false positives). Panel B shows genomic inflation factor "
    "(lambda_GC) relative to the 1.00 ideal dashed line using method-shaped lollipops: Lixiviant "
    "covariate_crt sits near unity at 0.985 on X (cream circle) and 1.041 on matrix (grey square); "
    "PyDESeq2 0.7.0 is conservative at 0.900 (blue triangle); Scanpy 1.13.1 Wilcoxon is inflated "
    "at 1.054 on X (filled coral diamond) and 1.149 on matrix (open coral diamond)."
)

CAPTION_SQUARE = (
    "Empirical null calibration across 32 non-targeting dual-sgRNA constructs tested leave-one-out "
    "against the remaining controls across all 120 panel genes (3,840 null contrasts) in Replogle "
    "RPE1 Perturb-seq. Top: empirical tail false-positive rate at p < 0.01 versus the 1.00% nominal "
    "rate (solid bars for X spliced counts, hatched bars for layers/matrix total counts). Default "
    "unstratified Scanpy 1.13.1 Wilcoxon doubles tail false positives (2.21% on X with 7 BH false "
    "positives; 2.55% on matrix with 9 BH false positives). PyDESeq2 0.7.0 GEM-group pseudobulk "
    "is conservative (0.81%, 0 BH false positives) but requires at least 2 matched batches per target. "
    "Lixiviant perturb.analyze-screen.v1 (covariate_crt with median_ratio normalization) holds "
    "1.07% on X (5.49% at p < 0.05) and 1.43% on matrix (5.47% at p < 0.05). Bottom: median "
    "chi-squared genomic inflation factor (lambda_GC, ideal = 1.00) with distinct marker shapes "
    "by method."
)


def read_csv(name: str) -> list[dict[str, str]]:
    with (COMPANION / name).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def render_hero() -> dict[str, Path]:
    """Render 1600x900 two-panel hero figure."""
    lx.use("plate", strict_fonts=True)
    T = lx.T

    pol = {r["pass_id"]: r for r in read_csv("screen_policy_summary.csv")}
    t985 = read_csv("screen_target_eligibility_985.csv")
    aliases = read_csv("hgnc_alias_20_targets.csv")
    batch = read_csv("batch_coverage_56.csv")

    total_targets = len(t985)
    alias_targets = len(aliases)
    alias_cells = sum(int(r["total_cells"]) for r in aliases)
    n24_targets = int(pol["full985_totalX_include_nmin24"]["targets_ge1_batch"])
    n24_dropped = int(pol["full985_totalX_include_nmin24"]["targets_zero_batches"])
    n24_bh = int(pol["full985_totalX_include_nmin24"]["bh_fdr05_rejects"])
    n4_targets = int(pol["full985_totalX_include_nmin4"]["targets_ge1_batch"])
    n4_bh = int(pol["full985_totalX_include_nmin4"]["bh_fdr05_rejects"])
    n4_gain = n4_bh / n24_bh

    groups = [int(r["gem_group"]) for r in batch]
    slc_counts = [int(r["SLC1A5"]) for r in batch]
    below24 = [c < 24 for c in slc_counts]
    ok_pts = [(g, c) for g, c, low in zip(groups, slc_counts, below24) if not low]
    low_pts = [(g, c) for g, c, low in zip(groups, slc_counts, below24) if low]
    gem18_val = slc_counts[groups.index(18)]

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            "Single-guide filtering drops all 167,119 cells.\n"
            "A 24-cell batch floor drops 970 of 985 targets."
        ),
        deck="Replogle RPE1 Perturb-seq  ·  167,119 cells  ·  985 targets × 120 genes  ·  56 GEM groups",
        source="Replogle et al. (2022)  ·  Lederer & La Manno (2024)  ·  Zenodo 12517650  ·  CC BY 4.0",
        size="wide",
        ncols=2,
        width_ratios=(1.08, 1.22),
        gap=96,
    )

    # Panel A: Horizontal tracks of eligible targets out of 985 across 4 policies
    ax_a.set_title("A  Eligible targets across 985 perturbations")
    ax_a.set(xlim=(0, total_targets), ylim=(-0.15, 12.55))
    ax_a.axis("off")

    rows = [
        (
            9.60,
            0,
            "0 / 985   Single-guide filter",
            "0 cells retained  ·  0 BH hits",
            None,
            T.text,
            400,
        ),
        (
            6.40,
            n24_targets,
            f"{n24_targets} / {total_targets}   Paired, n_min = 24",
            f"{n24_dropped} targets dropped (98.48%)  ·  {n24_bh} BH hits",
            T.context,
            T.text,
            400,
        ),
        (
            3.20,
            total_targets - alias_targets,
            f"{total_targets - alias_targets} / {total_targets}   Naive prefix, n_min = 4",
            f"{alias_targets} HGNC aliases ({alias_cells:,} cells) dropped",
            T.context,
            T.text,
            400,
        ),
        (
            0.00,
            n4_targets,
            f"{n4_targets} / {total_targets}   Declared pairs, n_min = 4",
            f"167,119 cells  ·  {n4_bh:,} BH hits ({n4_gain:.1f}×)",
            T.ink,
            T.text,
            500,
        ),
    ]
    bar_h = 0.54
    for y_bot, val, head_txt, desc_txt, fill, txt_color, wgt in rows:
        ax_a.text(0, y_bot + 1.84, head_txt, color=txt_color, size=lx.px(25), weight=500, va="bottom")
        ax_a.text(
            0,
            y_bot + 0.72,
            desc_txt,
            color=T.text if fill == T.ink else T.muted,
            size=lx.px(22),
            weight=wgt,
            va="bottom",
        )
        # Full-width reference track (985 targets)
        ax_a.add_patch(
            Rectangle(
                (0, y_bot),
                total_targets,
                bar_h,
                facecolor="none",
                edgecolor=T.faint,
                linewidth=lx.px(2),
                zorder=1,
            )
        )
        if val > 0 and fill is not None:
            ax_a.add_patch(
                Rectangle(
                    (0, y_bot),
                    val,
                    bar_h,
                    facecolor=fill,
                    edgecolor="none",
                    zorder=2,
                )
            )

    # Panel B: SLC1A5 cells in each of 56 GEM groups with shape + luminance encoding
    ax_b.set_title("B  SLC1A5 cells across 56 GEM groups")
    lx.axis(ax_b, grid="y", baseline=False)
    ax_b.scatter(
        *zip(*ok_pts),
        s=lx.area(17),
        marker="o",
        color=T.context,
        edgecolors=T.ground,
        linewidths=lx.px(2.5),
        zorder=3,
    )
    ax_b.scatter(
        *zip(*low_pts),
        s=lx.area(24),
        marker="D",
        color=T.ink,
        edgecolors=T.ground,
        linewidths=lx.px(3.5),
        zorder=4,
    )
    lx.refline(ax_b, 24)
    lx.refline(ax_b, 4, "n_min = 4 (all 56 pass)", side="right", above=True)
    ax_b.text(
        37.5,
        21.8,
        "n_min = 24",
        color=T.muted,
        size=lx.px(lx.TYPE.note),
        ha="center",
        va="top",
    )
    ax_b.set(
        xlim=(-1, 58),
        ylim=(0, 68),
        xticks=[1, 10, 20, 30, 40, 50, 56],
        yticks=[0, 12, 24, 36, 48, 60],
    )
    ax_b.set_xlabel("GEM group")
    lx.callout(
        ax_b,
        (18, gem18_val),
        f"GEM 18: {gem18_val} cells (1 short)",
        dx=-26,
        dy=-56,
        ha="center",
        va="top",
    )
    handles = [
        Line2D([], [], marker="o", linestyle="", markersize=lx.px(16), color=T.context, markeredgewidth=0),
        Line2D([], [], marker="D", linestyle="", markersize=lx.px(16), color=T.ink, markeredgewidth=0),
    ]
    lx.legend(
        ax_b,
        handles,
        [f"{len(ok_pts)} pass n_min = 24", f"{len(low_pts)} below 24"],
        loc="upper left",
        bbox_to_anchor=(0, 1.01),
        ncols=2,
        columnspacing=1.2,
        handlelength=1.1,
    )

    out = lx.save(
        fig,
        HERE / "rpe1-guide-eligibility",
        title="Guide and batch eligibility across 985 targets in Replogle RPE1 Perturb-seq",
        alt=ALT_HERO,
        caption=CAPTION_HERO,
        inputs=[
            COMPANION / "screen_policy_summary.csv",
            COMPANION / "screen_target_eligibility_985.csv",
            COMPANION / "hgnc_alias_20_targets.csv",
            COMPANION / "batch_coverage_56.csv",
        ],
        strict=True,
    )
    return out


def render_square() -> dict[str, Path]:
    """Render 1600x1600 two-panel square figure for 3,840-contrast NTC calibration."""
    lx.use("plate", strict_fonts=True)
    T = lx.T

    rows = read_csv("ntc_calibration_comparison.csv")
    by_key = {}
    for r in rows:
        m = r["method"]
        lay = "X" if "X (spliced)" in r["layer"] else "matrix"
        if "covariate_crt" in m:
            by_key[("crt", lay)] = r
        elif "PyDESeq2" in m:
            by_key[("pydeseq2", lay)] = r
        elif "Scanpy" in m:
            by_key[("scanpy", lay)] = r

    ordered = [
        ("crt", "X", "Lixiviant covariate_crt (X)", T.ink, "o", True, None),
        ("crt", "matrix", "Lixiviant covariate_crt (matrix)", T.context, "s", True, "///"),
        ("pydeseq2", "X", "PyDESeq2 0.7.0 pseudobulk (X)", T.down, "^", True, None),
        ("scanpy", "X", "Scanpy 1.13.1 Wilcoxon (X)", T.up, "D", True, None),
        ("scanpy", "matrix", "Scanpy 1.13.1 Wilcoxon (matrix)", T.up, "D", False, "///"),
    ]

    fig, (ax_top, ax_bot) = lx.figure(
        headline=(
            "Pooled Wilcoxon inflates tail FPR to 2.21%–2.55%.\n"
            "Batch-adjusted testing holds 1.07% at p < 0.01."
        ),
        deck="32 non-targeting constructs × 120 genes = 3,840 leave-one-out null contrasts  ·  Replogle RPE1",
        source="Replogle et al. (2022)  ·  Lederer & La Manno (2024)  ·  Zenodo 12517650  ·  CC BY 4.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.08, 1.0),
        gap=112,
    )

    y_pos = list(range(len(ordered)))[::-1]
    y_labels = [item[2] for item in ordered]

    # Top panel: Tail FPR at p < 0.01 (% of 3,840 null contrasts)
    ax_top.set_title("A  Empirical false-positive rate at p < 0.01 (nominal 1.00%)")
    lx.axis(ax_top, grid="x", baseline=False)
    ax_top.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=1)
    lx.refline(ax_top, 1.0, "Nominal 1.00%", orient="v", side="right")

    for y, (mkey, lay, _, col, _, _, hatch) in zip(y_pos, ordered):
        rec = by_key[(mkey, lay)]
        fpr01 = 100.0 * float(rec["fpr_at_0_01"])
        fpr05 = 100.0 * float(rec["fpr_at_0_05"])
        bh_raw = rec["bh_fdr05_false_positives"].strip()
        if bh_raw:
            bh_n = int(float(bh_raw))
            suffix = f" ({bh_n} BH FP)"
        else:
            suffix = f" ({fpr05:.2f}% at p < 0.05)"
        ax_top.barh(
            y,
            fpr01,
            height=0.56,
            color=col,
            hatch=hatch,
            edgecolor=T.ground if hatch else "none",
            linewidth=lx.px(1.5) if hatch else 0,
            zorder=3,
        )
        lx.label(
            ax_top,
            fpr01,
            y,
            f"{fpr01:.2f}%{suffix}",
            dx=14,
            weight=500 if (mkey == "crt" and lay == "X") else 400,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5) if mkey == "pydeseq2" else None,
        )

    ax_top.set(
        xlim=(0, 3.85),
        ylim=(-0.65, len(ordered) - 0.05),
        yticks=y_pos,
        yticklabels=y_labels,
        xticks=[0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0],
        xticklabels=["0%", "0.5%", "1.0%", "1.5%", "2.0%", "2.5%", "3.0%"],
    )
    ax_top.tick_params(axis="y", labelcolor=T.text, pad=lx.px(14))
    ax_top.set_xlabel("False-positive rate across 3,840 leave-one-out null contrasts")

    bar_handles = [
        Patch(facecolor=T.context, edgecolor="none"),
        Patch(facecolor=T.context, edgecolor=T.ground, hatch="///"),
    ]
    lx.legend(
        ax_top,
        bar_handles,
        ["X (spliced counts)", "layers/matrix (total counts)"],
        loc="upper right",
        bbox_to_anchor=(0.99, 0.98),
        ncols=1,
        handlelength=1.4,
    )

    # Bottom panel: Genomic inflation factor lambda_GC relative to 1.00 ideal
    ax_bot.set_title("B  Genomic inflation factor (lambda_GC; ideal = 1.00)")
    lx.axis(ax_bot, grid="x", baseline=False)
    lx.refline(ax_bot, 1.0, "Ideal 1.00", orient="v", side="right")

    for y, (mkey, lay, _, col, marker, filled, _) in zip(y_pos, ordered):
        rec = by_key[(mkey, lay)]
        lam = float(rec["lambda_gc"])
        ax_bot.plot([1.0, lam], [y, y], color=T.ink_dim if col == T.ink else col, linewidth=lx.px(4), zorder=2)
        if filled:
            ax_bot.scatter(
                [lam],
                [y],
                s=lx.area(28 if (mkey == "crt" and lay == "X") else 24),
                marker=marker,
                color=col,
                edgecolors=T.ground,
                linewidths=lx.px(3.5),
                zorder=4,
            )
        else:
            ax_bot.scatter(
                [lam],
                [y],
                s=lx.area(24),
                marker=marker,
                facecolors=T.ground,
                edgecolors=col,
                linewidths=lx.px(4.5),
                zorder=4,
            )
        if lam < 1.0:
            lx.label(
                ax_bot,
                lam,
                y,
                f"{lam:.3f}",
                dx=-20,
                ha="right",
                weight=500 if (mkey == "crt" and lay == "X") else 400,
            )
            if mkey == "pydeseq2":
                lx.label(
                    ax_bot,
                    1.0,
                    y,
                    "conservative; >=2 batches",
                    dx=16,
                    ha="left",
                    color=T.muted,
                    size=lx.TYPE.note,
                )
        else:
            lx.label(ax_bot, lam, y, f"{lam:.3f}", dx=20, ha="left", weight=400)

    ax_bot.set(
        xlim=(0.82, 1.24),
        ylim=(-0.65, len(ordered) - 0.05),
        yticks=y_pos,
        yticklabels=y_labels,
        xticks=[0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20],
        xticklabels=["0.85", "0.90", "0.95", "1.00", "1.05", "1.10", "1.15", "1.20"],
    )
    ax_bot.tick_params(axis="y", labelcolor=T.text, pad=lx.px(14))
    ax_bot.set_xlabel("Median chi-squared statistic divided by 0.4549 (3,840 null contrasts)")

    out = lx.save(
        fig,
        HERE / "rpe1-guide-eligibility-square",
        title="Leave-one-out non-targeting control calibration across 3,840 contrasts in Replogle RPE1",
        alt=ALT_SQUARE,
        caption=CAPTION_SQUARE,
        inputs=[COMPANION / "ntc_calibration_comparison.csv"],
        strict=True,
    )
    return out


if __name__ == "__main__":
    hero = render_hero()
    sq = render_square()
    print("RENDERED:", hero["png"], sq["png"])
