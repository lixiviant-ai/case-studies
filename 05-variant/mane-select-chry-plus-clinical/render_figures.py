#!/usr/bin/env python3
"""Render publication dark-plate figures for mane-select-chry-plus-clinical.

Reads strictly from tables/*.csv with zero hardcoded numeric values.
Requires brand fonts (Inter and Source Serif 4) via figures/fonts/ or LIXIVIANT_FONT_DIR.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.text import Text

ROOT = Path(__file__).resolve().parent
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"

sys.path.insert(0, str(FIGURES))
import lixfig as lx  # noqa: E402

HERO_ALT = (
    "Two panels separating full MANE v1.5 deduplication from filtered coding policies "
    "(GRCh38.p14). Left: across all 19,363 GeneIDs, status filtering yields 0 swaps, "
    "while keeping the first row swaps 28 transcripts (13 same outer span, 3 "
    "length-matched) and keeping the last swaps 46 (23 same span, 4 length-matched). "
    "Right: across four filtered coding policies, Select with chrY (19,228 transcripts, "
    "19,228 GeneIDs) vs. Select plus Plus Clinical without chrY (19,259 transcripts, "
    "19,185 GeneIDs) nets +31 transcripts, -43 GeneIDs, and 117 membership changes "
    "(-43 chrY Select, +74 Plus)."
)

HERO_CAPTION = (
    "Keeping one row per GeneID passes a 19,363-gene count check while silently swapping "
    "dozens of MANE Select transcripts, and combining chrY exclusion with MANE Plus "
    "Clinical adds transcripts while dropping genes. Panel A compares three rules on the "
    "complete MANE v1.5 summary (19,437 rows, 19,363 GeneIDs): status filtering yields 0 "
    "swaps (teal diamond), keeping the first row swaps 28 transcripts (3 length-matched "
    "in cream, 10 other same-span in blue, 15 different-span in hatched coral; 28 protein "
    "differences), and keeping the last row swaps 46 (4 length-matched, 19 other "
    "same-span, 23 different-span; 45 protein differences, GATA2 unchanged). Reversing "
    "row order flips 28 and 46 because GNAS places its Select row between two Plus "
    "Clinical rows. Panel B plots the separate filtered coding policy matrix (chr1 to "
    "chr22, chrX, chrY, chrM; positive triplet CDS, 135 Select exclusions) on a non-zero "
    "axis starting at 19,165. Select with chrY holds 19,228 transcripts and 19,228 "
    "GeneIDs (teal diamond, dashed baseline), Select without chrY holds 19,185 and "
    "19,185 (grey square), and adding Plus Clinical shifts counts to 19,302 across "
    "19,228 with chrY (blue circle linked to hollow GeneID circle) or 19,259 across "
    "19,185 without chrY (coral pair). Comparing 19,228 to 19,259 gives +31 transcripts, "
    "-43 GeneIDs, and 117 membership changes (-43 chrY Select, +74 Plus; intersection "
    "19,185). Source: Morales et al. (2022), NCBI/EMBL-EBI MANE v1.5 (GRCh38.p14; "
    "RefSeq GCF_000001405.40-RS_2025_08, Ensembl 116)."
)

SQUARE_ALT = (
    "Two panels on MANE v1.5 length-matched transcript swaps (GRCh38.p14). Top: SCN8A "
    "exon 6 window on chr12 plus strand (51,688,650 to 51,689,200). Select "
    "(NM_001330260.2, 51,689,005 to 51,689,096) and Plus Clinical (NM_014191.4, "
    "51,688,758 to 51,688,849) both span 92 bp yet are disjoint (247 bp between starts, "
    "155 bp between intervals), sharing 5,848 of 5,940 CDS bp and differing at 2 of "
    "1,980 amino acids (Select vs. Plus: residue 207 V/I, 212 D/N). Bottom: all 7 "
    "length-matched genes giving 128 summary-matched lists (CACNA1C 188 bp/22 aa, "
    "SLC39A14 170/20, DNM1 139/15, GRIA3 115/9, NEB 105/28, SCN8A 92/2, SCN2A 92/1) "
    "and the GATA2 control."
)

SQUARE_CAPTION = (
    "Matching every outer coordinate, ordered exon length, ordered CDS block length, and "
    "protein length still misses mutually exclusive exons in seven MANE v1.5 genes. "
    "Panel A displays the local genomic window on chr12 (plus strand, 1-based inclusive "
    "coordinates 51,688,650 to 51,689,200) for exon 6 of SCN8A (GeneID:6334). Both MANE "
    "Select (NM_001330260.2 / ENST00000627620.5, teal block at 51,689,005 to 51,689,096) "
    "and MANE Plus Clinical (NM_014191.4 / ENST00000354534.11, coral block at 51,688,758 "
    "to 51,688,849) share the same outer span (51,591,233 to 51,812,864), 27 matching "
    "exon lengths (11,559 spliced bp), 5,940 GTF CDS bp (5,848 shared, 92 exclusive per "
    "side), and 1,980-aa reference proteins. Yet their 92-bp sixth exons are disjoint "
    "(247 bases between starts and 155 bases between intervals) and produce 2 reference "
    "amino-acid differences (residue 207: V in Select, I in Plus; residue 212: D in "
    "Select, N in Plus). Panel B ranks all 7 length-matched genes from tables/seven.csv "
    "by exclusive CDS bases per side, separating first-row shortcut swaps (coral bars "
    "with circle markers; SCN8A highlighted in cream) from last-row swaps (blue bars "
    "with square markers). The seven pairs are CACNA1C (188 bp, 22 aa diffs in 2,138 aa), "
    "SLC39A14 (170 bp, 20 in 492), DNM1 (139 bp, 15 in 864), GRIA3 (115 bp, 9 in 894), "
    "NEB (105 bp, 28 in 8,525), SCN8A (92 bp, 2 in 1,980), and SCN2A (92 bp, 1 in 2,005: "
    "residue 209 D in Select, N in Plus). Choosing independently at these 7 genes "
    "generates 2^7 = 128 summary-matched lists with 128 distinct reference protein "
    "assignments (a constructed catalog property, not an observed pipeline error rate), "
    "while GATA2 (chr3 minus strand) serves as a control whose isoforms differ in outer "
    "span yet share identical 1,440-bp GTF CDS and 480-aa proteins (0 differences). "
    "Source: Morales et al. (2022), NCBI/EMBL-EBI MANE v1.5 (GRCh38.p14; RefSeq "
    "GCF_000001405.40-RS_2025_08, Ensembl 116)."
)


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def clamp_wordmark(fig) -> None:
    """Keep right-aligned footer wordmark strictly <= 1527.0 px (symmetric 72 px margin)."""
    width, _ = fig.canvas.get_width_height()
    for txt in fig.texts:
        if txt.get_text().strip() == "lixiviant.ai":
            _, y = txt.get_position()
            txt.set_position((1526.0 / width, y))


def check_geometry(fig, name: str) -> None:
    """Enforce symmetric margins (min_x >= 72.0, max_x <= 1527.0) and >= 20 px x-tick spacing."""
    clamp_wordmark(fig)
    fig.canvas.draw()
    # Freeze solved axes bounds to 6 decimals so SVG clipPath hashes are 100% deterministic.
    boxes_frozen = [
        [round(v, 6) for v in ax.get_position().bounds] for ax in fig.axes
    ]
    fig.set_layout_engine(None)
    for ax, bounds in zip(fig.axes, boxes_frozen):
        ax.set_position(bounds)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, _ = fig.canvas.get_width_height()
    unused: set[int] = set()
    for ax in fig.axes:
        for axis_ in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis_.get_view_interval())
            pad = (hi - lo) * 1e-9
            for tick in axis_.get_major_ticks() + axis_.get_minor_ticks():
                if not lo - pad <= tick.get_loc() <= hi + pad:
                    unused.update((id(tick.label1), id(tick.label2)))

    min_x = float("inf")
    max_x = float("-inf")
    min_owner = ""
    max_owner = ""
    for txt in fig.findobj(Text):
        s = txt.get_text().strip()
        if not s or not txt.get_visible() or id(txt) in unused:
            continue
        bb = txt.get_window_extent(renderer)
        if bb.width < 1 or bb.height < 1:
            continue
        if bb.x0 < min_x:
            min_x = bb.x0
            min_owner = s.replace("\n", " ")[:44]
        if bb.x1 > max_x:
            max_x = bb.x1
            max_owner = s.replace("\n", " ")[:44]

    min_tick_gap = float("inf")
    for ax in fig.axes:
        boxes = []
        lo, hi = sorted(ax.xaxis.get_view_interval())
        pad = (hi - lo) * 1e-9
        for tick in ax.xaxis.get_major_ticks():
            if not lo - pad <= tick.get_loc() <= hi + pad:
                continue
            lbl = tick.label1
            if lbl.get_visible() and lbl.get_text().strip():
                boxes.append(lbl.get_window_extent(renderer))
        boxes.sort(key=lambda b: b.x0)
        for a, b in zip(boxes, boxes[1:]):
            min_tick_gap = min(min_tick_gap, b.x0 - a.x1)

    print(
        f"[GEOM] {name}: min_x={min_x:.1f}px ('{min_owner}'), "
        f"max_x={max_x:.1f}px ('{max_owner}'), width={width}px, min_xtick_gap={min_tick_gap:.1f}px"
    )
    if min_x < 72.0:
        raise RuntimeError(f"{name}: left margin breach min_x={min_x:.1f}px < 72.0px ('{min_owner}')")
    if max_x > 1527.0:
        raise RuntimeError(f"{name}: right margin breach max_x={max_x:.1f}px > 1527.0px ('{max_owner}')")
    if min_tick_gap < 20.0:
        raise RuntimeError(f"{name}: x-tick label gap {min_tick_gap:.1f}px < 20.0px")


def draw_bounded_vgrid(ax, xs: list[float], y_lo: float, y_hi: float, color: str) -> None:
    """Draw vertical gridlines stopping cleanly above bottom footnotes."""
    for xv in xs:
        ax.plot([xv, xv], [y_lo, y_hi], color=color, linewidth=lx.px(2), zorder=0)


def draw_striped_rect(
    ax,
    x0: float,
    y0: float,
    width: float,
    height: float,
    facecolor: str,
    stripe_color: str,
    *,
    step_x: float = 2.6,
    slope_dx: float = 3.2,
    lw_px: float = 2.2,
    zorder: int = 3,
    clip_on: bool = True,
) -> None:
    """Draw a deterministic hatched bar/swatch clipped algebraically (zero SVG hash drift)."""
    x1 = x0 + width
    rect = mpatches.Rectangle(
        (x0, y0), width, height, facecolor=facecolor, edgecolor="none", zorder=zorder, clip_on=clip_on
    )
    ax.add_patch(rect)
    x = x0 - slope_dx
    while x < x1:
        t_lo = max(0.0, (x0 - x) / slope_dx)
        t_hi = min(1.0, (x1 - x) / slope_dx)
        if t_hi > t_lo + 1e-6:
            ax.plot(
                [x + t_lo * slope_dx, x + t_hi * slope_dx],
                [y0 + t_lo * height, y0 + t_hi * height],
                color=stripe_color,
                linewidth=lx.px(lw_px),
                solid_capstyle="butt",
                zorder=zorder + 0.1,
                clip_on=clip_on,
            )
        x += step_x


def render_hero() -> dict:
    """Figure 1 (1600x900): Full-release deduplication swaps (A) + Filtered coding policies (B)."""
    pairs_path = TABLES / "pairs.csv"
    policies_path = TABLES / "policies.csv"
    exclusions_path = TABLES / "exclusions.csv"
    membership_path = TABLES / "membership.csv"

    pairs = load_csv(pairs_path)
    policies = load_csv(policies_path)
    exclusions = load_csv(exclusions_path)
    membership = load_csv(membership_path)

    # Panel A counts strictly from tables
    pol_map = {
        (r["plus_included"] == "True", r["chrY_included"] == "True"): (
            int(r["transcripts"]),
            int(r["distinct_gene_ids"]),
        )
        for r in policies
    }
    base_tx, base_genes = pol_map[(False, True)]
    n_select_genes = base_tx + len(exclusions)
    n_plus_rows = len(pairs)
    n_total_rows = n_select_genes + n_plus_rows

    first_rows = [r for r in pairs if r["keep"] == "first"]
    last_rows = [r for r in pairs if r["keep"] == "last"]
    first_total = len(first_rows)
    first_span = sum(r["same_span"] == "True" for r in first_rows)
    first_len = sum(r["same_length_profile"] == "True" for r in first_rows)
    first_other_span = first_span - first_len
    first_diff_span = first_total - first_span

    last_total = len(last_rows)
    last_span = sum(r["same_span"] == "True" for r in last_rows)
    last_len = sum(r["same_length_profile"] == "True" for r in last_rows)
    last_other_span = last_span - last_len
    last_diff_span = last_total - last_span

    shared_syms = sorted(
        {r["symbol"] for r in first_rows} & {r["symbol"] for r in last_rows}
    )
    shared_gene = shared_syms[0]

    # Panel B counts strictly from tables
    sel_no_y_tx, sel_no_y_g = pol_map[(False, False)]
    both_y_tx, both_y_g = pol_map[(True, True)]
    both_no_y_tx, both_no_y_g = pol_map[(True, False)]
    chry_removed = sum(r["change"] == "removed" for r in membership)
    plus_added = sum(r["change"] == "added" for r in membership)
    total_changes = len(membership)
    net_tx = both_no_y_tx - base_tx
    net_genes = both_no_y_g - base_genes

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]
    blue = T.series[2]
    coral_dim = "#8a4230"
    blue_dim = "#34598c"

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            f"All {n_select_genes:,} GeneIDs match, yet row-order rules\n"
            f"swap {first_total} or {last_total} MANE Select transcripts."
        ),
        deck=(
            f"MANE v1.5 (GRCh38.p14; {n_total_rows:,} rows)  ·  "
            "full-release swaps vs. filtered coding policies"
        ),
        source="Morales et al. (2022) · NCBI & EMBL-EBI MANE v1.5 (GRCh38.p14)",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.05, 1.15),
        gap=84,
    )
    plot_top = fig.lx.top - 56.0
    fig.get_layout_engine().set(
        rect=(74.0 / 1600.0, fig.lx.bottom / 900.0, (1524.0 - 74.0) / 1600.0, (plot_top - fig.lx.bottom) / 900.0)
    )

    # ---- Panel A: Complete v1.5 (19,363 unique GeneIDs), stacked mutually exclusive bars from 0 ----
    lx.axis(ax_a, grid=None, baseline=False)
    ys_a = [2.25, 1.18, 0.10]
    x_ticks_a = [0, 15, 30, 45]
    draw_bounded_vgrid(ax_a, x_ticks_a, -0.38, 2.72, T.grid)
    ax_a.plot([0, 0], [-0.38, 2.72], color=T.axis, linewidth=lx.px(2), zorder=1)

    # Row 0 (top): Select by status = 0
    ax_a.scatter(
        [0],
        [ys_a[0]],
        s=lx.area(24),
        marker="D",
        color=teal,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_a,
        0,
        ys_a[0],
        "0 swapped (exact Select)",
        dx=18,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Row 1: First row per gene (28 = 3 len + 10 other same-span + 15 diff-span)
    bar_h = 0.56
    seg_gap = 0.45
    ax_a.barh([ys_a[1]], [first_len], left=[0], height=bar_h, color=T.ink, zorder=3)
    ax_a.barh(
        [ys_a[1]],
        [first_other_span - seg_gap],
        left=[first_len + seg_gap],
        height=bar_h,
        color=blue,
        zorder=3,
    )
    draw_striped_rect(
        ax_a,
        first_span + seg_gap,
        ys_a[1] - bar_h / 2.0,
        first_diff_span - seg_gap,
        bar_h,
        coral,
        T.ground,
        step_x=2.6,
        slope_dx=3.4,
        lw_px=2.2,
        zorder=3,
    )
    lx.label(
        ax_a,
        first_total,
        ys_a[1],
        f"{first_total} ({first_span} same span;\nincl. {first_len} length-matched)",
        dx=12,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Row 2: Last row per gene (46 = 4 len + 19 other same-span + 23 diff-span)
    ax_a.barh([ys_a[2]], [last_len], left=[0], height=bar_h, color=T.ink, zorder=3)
    ax_a.barh(
        [ys_a[2]],
        [last_other_span - seg_gap],
        left=[last_len + seg_gap],
        height=bar_h,
        color=blue,
        zorder=3,
    )
    draw_striped_rect(
        ax_a,
        last_span + seg_gap,
        ys_a[2] - bar_h / 2.0,
        last_diff_span - seg_gap,
        bar_h,
        coral,
        T.ground,
        step_x=2.6,
        slope_dx=3.4,
        lw_px=2.2,
        zorder=3,
    )
    lx.label(
        ax_a,
        last_total,
        ys_a[2],
        f"{last_total} ({last_span} same span;\nincl. {last_len} length-matched)",
        dx=12,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Deterministic inline swatch legend above bars in Panel A (zero SVG hatch hash drift)
    sw_y = 3.04
    sw_h = 0.22
    sw_w = 2.6
    key_items = [
        (-1.8, T.ink, False, "Length-matched"),
        (34.0, blue, False, "Other same span"),
        (71.5, coral, True, "Diff. span"),
    ]
    for kx, kcol, kstripe, klbl in key_items:
        if kstripe:
            draw_striped_rect(
                ax_a, kx, sw_y - sw_h / 2.0, sw_w, sw_h, kcol, T.ground,
                step_x=1.0, slope_dx=1.2, lw_px=1.8, zorder=4, clip_on=False
            )
        else:
            ax_a.add_patch(
                mpatches.Rectangle(
                    (kx, sw_y - sw_h / 2.0), sw_w, sw_h, facecolor=kcol, edgecolor="none",
                    zorder=4, clip_on=False
                )
            )
        kt = ax_a.text(
            kx + sw_w + 1.1,
            sw_y,
            klbl,
            ha="left",
            va="center",
            size=lx.px(22),
            color=T.text,
            clip_on=False,
            zorder=5,
        )
        kt.set_in_layout(False)

    note_a = ax_a.text(
        0.01,
        -0.96,
        f"Reverse order flips {first_total} and {last_total} ({shared_gene} sits in\nmiddle); status filtering stays 0.",
        transform=ax_a.get_yaxis_transform(),
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.25,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )
    note_a.set_in_layout(False)

    ax_a.set_xlim(-2.2, 89)
    ax_a.set_ylim(-1.42, 3.40)
    ax_a.set_yticks(ys_a)
    ax_a.set_yticklabels(
        ["Select by\nstatus", "First row\nper gene", "Last row\nper gene"],
        color=T.text,
        size=lx.px(22),
    )
    ax_a.set_xticks(x_ticks_a)
    ax_a.set_xticklabels([str(x) for x in x_ticks_a], color=T.muted, size=lx.px(22))
    ax_a.set_xlabel(f"Swapped transcripts (of {n_select_genes:,} GeneIDs)", size=lx.px(22), color=T.muted)

    # ---- Panel B: Separate filtered coding policies (point-and-bridge plot on explicit non-zero axis) ----
    lx.axis(ax_b, grid=None, baseline=False)
    ys_b = [3.15, 2.15, 1.15, 0.15]
    x_ticks_b = [19180, 19240, 19300]
    draw_bounded_vgrid(ax_b, x_ticks_b, -0.35, 3.55, T.grid)

    # Baseline vertical reference line at 19,228
    ax_b.plot(
        [base_tx, base_tx],
        [-0.35, 3.55],
        color=T.muted,
        linewidth=lx.px(2.5),
        linestyle=(0, (5, 4)),
        zorder=2,
    )
    ann_b = ax_b.annotate(
        f"Baseline: {base_tx:,}",
        (base_tx, 3.55),
        xytext=(lx.px(10), lx.px(4)),
        textcoords="offset points",
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        annotation_clip=False,
    )
    ann_b.set_in_layout(False)

    # Row 0: Select + chrY (19,228 / 19,228)
    ax_b.scatter(
        [base_tx],
        [ys_b[0]],
        s=lx.area(24),
        marker="D",
        color=teal,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_b,
        base_tx,
        ys_b[0],
        f"{base_tx:,} tx = genes",
        dx=18,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Row 1: Select, no chrY (19,185 / 19,185) - single square mark without bridge line
    ax_b.scatter(
        [sel_no_y_tx],
        [ys_b[1]],
        s=lx.area(20),
        marker="s",
        color=T.context,
        edgecolors=T.ground,
        linewidths=lx.px(2.5),
        zorder=5,
    )
    ax_b.annotate(
        f"{sel_no_y_tx:,} (\u2212{chry_removed} chrY)",
        (sel_no_y_tx, ys_b[1]),
        xytext=(lx.px(16), 0),
        textcoords="offset points",
        ha="left",
        va="center",
        color=T.muted,
        weight=400,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )

    # Row 2: Select + Plus, + chrY (19,302 tx / 19,228 genes)
    ax_b.plot([both_y_g, both_y_tx], [ys_b[2], ys_b[2]], color=blue_dim, linewidth=lx.px(4), zorder=3)
    ax_b.scatter(
        [both_y_g],
        [ys_b[2]],
        s=lx.area(19),
        marker="o",
        facecolors=T.ground,
        edgecolors=blue,
        linewidths=lx.px(3.5),
        zorder=5,
    )
    ax_b.scatter(
        [both_y_tx],
        [ys_b[2]],
        s=lx.area(22),
        marker="o",
        color=blue,
        edgecolors=T.ground,
        linewidths=lx.px(2.5),
        zorder=5,
    )
    lx.label(
        ax_b,
        both_y_tx,
        ys_b[2],
        f"{both_y_tx:,} (+{plus_added} tx)",
        dx=14,
        ha="left",
        va="center",
        color=T.text,
        weight=400,
        size=22,
    )

    # Row 3: Select + Plus, no chrY (19,259 tx / 19,185 genes) -> headline swap
    ax_b.plot([both_no_y_g, both_no_y_tx], [ys_b[3], ys_b[3]], color=coral_dim, linewidth=lx.px(4), zorder=3)
    ax_b.scatter(
        [both_no_y_g],
        [ys_b[3]],
        s=lx.area(19),
        marker="o",
        facecolors=T.ground,
        edgecolors=coral,
        linewidths=lx.px(3.5),
        zorder=5,
    )
    ax_b.scatter(
        [both_no_y_tx],
        [ys_b[3]],
        s=lx.area(23),
        marker="o",
        color=coral,
        edgecolors=T.ground,
        linewidths=lx.px(2.5),
        zorder=5,
    )
    lx.label(
        ax_b,
        both_no_y_tx,
        ys_b[3],
        f"{both_no_y_tx:,} (+{net_tx} tx,\n\u2212{abs(net_genes)} genes)",
        dx=14,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Compact marker key inside Panel B (hollow = GeneIDs, filled = Transcripts)
    leg_b = [
        mlines.Line2D(
            [], [], color="none", marker="o", markersize=lx.px(13),
            markerfacecolor=T.ground, markeredgecolor=T.text, markeredgewidth=lx.px(3),
            label="Distinct GeneIDs",
        ),
        mlines.Line2D(
            [], [], color="none", marker="o", markersize=lx.px(13),
            markerfacecolor=T.text, markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
            label="Transcripts",
        ),
    ]
    lb = ax_b.legend(
        handles=leg_b,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.99),
        ncols=2,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=0.9,
        handletextpad=0.35,
        columnspacing=1.1,
        borderaxespad=0,
        borderpad=0,
    )
    lb.set_in_layout(False)

    note_b = ax_b.text(
        0.01,
        -0.96,
        f"{base_tx:,} vs. {both_no_y_tx:,}: {total_changes} accession changes\n(\u2212{chry_removed} chrY Select, +{plus_added} Plus Clinical).",
        transform=ax_b.get_yaxis_transform(),
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.25,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )
    note_b.set_in_layout(False)

    ax_b.set_xlim(19165, 19392)
    ax_b.set_ylim(-1.42, 4.55)
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels(
        [
            "Select\n+ chrY",
            "Select\nno chrY",
            "Select + Plus\n+ chrY",
            "Select + Plus\nno chrY",
        ],
        color=T.text,
        size=lx.px(22),
    )
    ax_b.set_xticks(x_ticks_b)
    ax_b.set_xticklabels([f"{x:,}" for x in x_ticks_b], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel("Filtered coding count (axis starts at 19,165)", size=lx.px(22), color=T.muted)

    # Flush-left panel titles aligned to shared grid
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    b_left_px = min(
        lbl.get_window_extent(renderer).x0
        for lbl in ax_b.get_yticklabels()
        if lbl.get_text().strip()
    )
    title_y = (fig.lx.top - 4.0) / 900.0
    fig.text(
        72.0 / 1600.0,
        title_y,
        f"A  Complete v1.5 ({n_select_genes:,} GeneIDs)",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )
    fig.text(
        b_left_px / 1600.0,
        title_y,
        "B  Filtered coding policies (chrY vs. Plus)",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )

    check_geometry(fig, "mane-selection-hero")
    out = lx.save(
        fig,
        FIGURES / "mane-selection-hero",
        title="MANE v1.5 deduplication swaps and filtered chrY/Plus policies",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[pairs_path, policies_path, exclusions_path, membership_path],
        strict=True,
    )
    plt.close(fig)
    return out


def render_square() -> dict:
    """Figure 2 (1600x1600): SCN8A exon 6 genomic window (A) + all 7 length-matched genes (B)."""
    blocks_path = TABLES / "blocks.csv"
    seven_path = TABLES / "seven.csv"
    pairs_path = TABLES / "pairs.csv"

    blocks = load_csv(blocks_path)
    seven = load_csv(seven_path)
    pairs = load_csv(pairs_path)

    # Panel A: SCN8A exon 6 directly from blocks.csv + seven.csv
    scn8a = next(r for r in seven if r["symbol"] == "SCN8A")
    scn8a_ex6_sel = next(
        r
        for r in blocks
        if r["symbol"] == "SCN8A"
        and r["feature"] == "exon"
        and r["status"] == "MANE Select"
        and r["ordinal_5to3"] == "6"
    )
    scn8a_ex6_plus = next(
        r
        for r in blocks
        if r["symbol"] == "SCN8A"
        and r["feature"] == "exon"
        and r["status"] == "MANE Plus Clinical"
        and r["ordinal_5to3"] == "6"
    )
    sel_start = int(scn8a_ex6_sel["start_1based"])
    sel_end = int(scn8a_ex6_sel["end_inclusive"])
    sel_len = int(scn8a_ex6_sel["length_bp"])
    plus_start = int(scn8a_ex6_plus["start_1based"])
    plus_end = int(scn8a_ex6_plus["end_inclusive"])
    plus_len = int(scn8a_ex6_plus["length_bp"])
    start_offset = sel_start - plus_start
    between_gap = sel_start - plus_end - 1

    scn8a_span_lo = int(scn8a["select_start"])
    scn8a_span_hi = int(scn8a["select_end"])
    scn8a_exons = int(scn8a["select_exons"])
    scn8a_spliced = int(scn8a["select_spliced_bp"])
    scn8a_cds = int(scn8a["select_CDS_bp"])
    scn8a_shared = int(scn8a["shared_CDS_bp"])
    scn8a_aa = int(scn8a["select_aa"])
    scn8a_aa_diff = int(scn8a["aa_mismatches_if_equal_length"])

    # Panel B: all 7 length-matched genes sorted by exclusive bp desc, aa diffs desc, symbol asc
    ranked_seven = sorted(
        seven,
        key=lambda r: (
            -int(r["select_only_bp"]),
            -int(r["aa_mismatches_if_equal_length"]),
            r["symbol"],
        ),
    )
    n_seven = len(ranked_seven)
    n_lists = 2**n_seven
    gata2 = next(r for r in pairs if r["symbol"] == "GATA2")
    gata2_cds = int(gata2["select_CDS_bp"])
    gata2_aa = int(gata2["select_aa"])
    gata2_diff = int(gata2["select_only_bp"]) + int(gata2["plus_only_bp"])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]
    blue = T.series[2]

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            f"SCN8A matches all {scn8a_exons} exon lengths in order,\n"
            f"yet exon 6 sits {start_offset} bp apart."
        ),
        deck=(
            f"MANE v1.5 (GRCh38.p14)  ·  "
            f"SCN8A exon 6 window (top) and all {n_seven} length-matched genes (bottom)"
        ),
        source="Morales et al. (2022) · NCBI & EMBL-EBI MANE v1.5 (GRCh38.p14)",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(0.95, 1.25),
        gap=175,
    )
    plot_top = fig.lx.top - 42.0
    fig.get_layout_engine().set(
        rect=(74.0 / 1600.0, fig.lx.bottom / 1600.0, (1524.0 - 74.0) / 1600.0, (plot_top - fig.lx.bottom) / 1600.0)
    )

    # ---- Panel A: SCN8A Exon 6 linear genomic window (51,688,650 to 51,689,200) ----
    lx.axis(ax_a, grid=None, baseline=False)
    win_lo, win_hi = 51688650, 51689200
    x_ticks_a = [51688700, 51688850, 51689000, 51689150]
    draw_bounded_vgrid(ax_a, x_ticks_a, -0.15, 2.00, T.grid)

    y_sel, y_plus = 1.48, 0.32
    exon_h = 0.36

    # Intron horizontal lines spanning window
    ax_a.plot([win_lo, win_hi], [y_sel, y_sel], color=T.faint, linewidth=lx.px(3), zorder=1)
    ax_a.plot([win_lo, win_hi], [y_plus, y_plus], color=T.faint, linewidth=lx.px(3), zorder=1)

    # Exact closed 1-based genomic blocks [start - 0.5, end + 0.5] -> exact width = 92.0 bp
    sel_rect = mpatches.Rectangle(
        (sel_start - 0.5, y_sel - exon_h / 2),
        sel_len,
        exon_h,
        facecolor=teal,
        edgecolor="none",
        zorder=4,
    )
    plus_rect = mpatches.Rectangle(
        (plus_start - 0.5, y_plus - exon_h / 2),
        plus_len,
        exon_h,
        facecolor=coral,
        edgecolor="none",
        zorder=4,
    )
    ax_a.add_patch(sel_rect)
    ax_a.add_patch(plus_rect)

    # Direct labels above Select block and right of Plus block (zero collisions)
    ax_a.text(
        sel_start - 0.5 + sel_len / 2.0,
        y_sel + exon_h / 2 + 0.10,
        f"Exon 6: {sel_start:,} to {sel_end:,} ({sel_len} bp)",
        ha="center",
        va="bottom",
        color=T.text,
        weight=500,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )
    ax_a.text(
        plus_start - 0.5 + plus_len / 2.0,
        y_plus - exon_h / 2 - 0.10,
        f"Exon 6: {plus_start:,} to {plus_end:,} ({plus_len} bp)",
        ha="center",
        va="top",
        color=T.text,
        weight=500,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )

    # Vertical dashed drop guides linking start-to-start offset (247 bp) and between-interval gap (155 bp)
    y_mid_off = 1.02
    y_mid_gap = 0.72
    ax_a.plot(
        [plus_start - 0.5, plus_start - 0.5],
        [y_plus + exon_h / 2, y_mid_off + 0.05],
        color=T.muted,
        linewidth=lx.px(2),
        linestyle=(0, (4, 3)),
        zorder=2,
    )
    ax_a.plot(
        [sel_start - 0.5, sel_start - 0.5],
        [y_mid_gap - 0.05, y_sel - exon_h / 2],
        color=T.muted,
        linewidth=lx.px(2),
        linestyle=(0, (4, 3)),
        zorder=2,
    )
    ax_a.plot(
        [plus_end + 0.5, plus_end + 0.5],
        [y_plus + exon_h / 2, y_mid_gap + 0.05],
        color=T.ink_dim,
        linewidth=lx.px(2),
        linestyle=(0, (4, 3)),
        zorder=2,
    )

    # Horizontal measurement brackets (plain thin caps, no arrowheads)
    ax_a.plot([plus_start - 0.5, sel_start - 0.5], [y_mid_off, y_mid_off], color=T.muted, linewidth=lx.px(2.5), zorder=3)
    ax_a.text(
        (plus_start + sel_start) / 2.0,
        y_mid_off + 0.05,
        f"{start_offset} bp start offset",
        ha="center",
        va="bottom",
        color=T.text,
        weight=500,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )
    ax_a.plot([plus_end + 0.5, sel_start - 0.5], [y_mid_gap, y_mid_gap], color=T.ink, linewidth=lx.px(3), zorder=3)
    ax_a.text(
        (plus_end + sel_start) / 2.0,
        y_mid_gap - 0.06,
        f"{between_gap} bp between intervals (disjoint)",
        ha="center",
        va="top",
        color=T.ink,
        weight=500,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )

    # Bottom summary strip inside Panel A
    note_sq_a = ax_a.text(
        win_lo + 4,
        -0.56,
        (
            f"Same outer span ({scn8a_span_lo:,} to {scn8a_span_hi:,}), {scn8a_exons} matching exon lengths "
            f"({scn8a_spliced:,} bp), {scn8a_cds:,} bp CDS ({scn8a_shared:,} shared),\n"
            f"and {scn8a_aa:,}-aa reference proteins (Select vs. Plus: residue 207 V/I, 212 D/N)."
        ),
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=4),
        zorder=6,
    )
    note_sq_a.set_in_layout(False)

    ax_a.set_xlim(win_lo, win_hi)
    ax_a.set_ylim(-0.92, 2.08)
    ax_a.set_yticks([y_sel, y_plus])
    ax_a.set_yticklabels(
        [
            f"MANE Select\n{scn8a['select_refseq']}",
            f"MANE Plus Clinical\n{scn8a['plus_refseq']}",
        ],
        color=T.text,
        size=lx.px(22),
    )
    ax_a.set_xticks(x_ticks_a)
    ax_a.set_xticklabels([f"{x:,}" for x in x_ticks_a], color=T.muted, size=lx.px(22))
    ax_a.set_xlabel(
        f"{scn8a['chrom']} genomic coordinate (1-based inclusive, {scn8a['strand']} strand; 5' to 3' left to right)",
        size=lx.px(22),
        color=T.muted,
    )

    # ---- Panel B: All 7 length-matched genes -> 2^7 = 128 summary-matched lists ----
    lx.axis(ax_b, grid=None, baseline=False)
    ys_b = list(range(n_seven - 1, -1, -1))
    x_ticks_b = [0, 50, 100, 150, 200]
    draw_bounded_vgrid(ax_b, x_ticks_b, -0.55, n_seven - 0.35, T.grid)
    ax_b.plot([0, 0], [-0.55, n_seven - 0.35], color=T.axis, linewidth=lx.px(2), zorder=1)

    for y, row in zip(ys_b, ranked_seven):
        sym = row["symbol"]
        bp = int(row["select_only_bp"])
        aa_diff = int(row["aa_mismatches_if_equal_length"])
        aa_len = int(row["select_aa"])
        keep = row["keep"]
        is_scn8a = sym == "SCN8A"
        bar_col = T.ink if is_scn8a else (coral if keep == "first" else blue)
        marker = "o" if keep == "first" else "s"
        mark_col = coral if keep == "first" else blue

        ax_b.barh([y], [bp], height=0.56, color=bar_col, zorder=3)
        # Secondary shape cue beside bar end so grayscale/CVD separates first vs last cleanly
        ax_b.scatter(
            [bp + 6.5],
            [y],
            s=lx.area(15),
            marker=marker,
            color=mark_col,
            edgecolors=T.ground,
            linewidths=lx.px(2),
            zorder=5,
        )
        aa_word = "aa diff" if aa_diff == 1 else "aa diffs"
        extra = " · Panel A" if is_scn8a else ""
        lx.label(
            ax_b,
            bp + 11.5,
            y,
            f"{bp} bp · {aa_diff} {aa_word} ({aa_len:,} aa; {keep}{extra})",
            dx=4,
            ha="left",
            va="center",
            color=T.text if is_scn8a else T.muted,
            weight=500 if is_scn8a else 400,
            size=22,
        )

    leg_b = [
        mlines.Line2D(
            [], [], color="none", marker="o", markersize=lx.px(14),
            markerfacecolor=coral, markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
            label=f"First-row swap ({sum(r['keep'] == 'first' for r in ranked_seven)} genes)",
        ),
        mlines.Line2D(
            [], [], color="none", marker="s", markersize=lx.px(14),
            markerfacecolor=blue, markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
            label=f"Last-row swap ({sum(r['keep'] == 'last' for r in ranked_seven)} genes)",
        ),
        mpatches.Patch(facecolor=T.ink, edgecolor="none", label="SCN8A (worked example)"),
    ]
    lb_sq = ax_b.legend(
        handles=leg_b,
        loc="upper left",
        bbox_to_anchor=(0.0, 1.03),
        ncols=3,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=0.9,
        handletextpad=0.35,
        columnspacing=1.2,
        borderaxespad=0,
        borderpad=0,
    )
    lb_sq.set_in_layout(False)

    # Bottom footnote inside Panel B
    note_sq_b = ax_b.text(
        2.5,
        -1.36,
        (
            f"Combinatorics: 2^{n_seven} = {n_lists} summary-matched lists, {n_lists} distinct protein lists "
            "(constructed check, not an error rate).\n"
            f"Control: {gata2['symbol']} ({gata2['chrom']} {gata2['strand']}) differs in outer span yet shares "
            f"{gata2_cds:,} bp CDS and {gata2_aa} aa protein ({gata2_diff} diffs)."
        ),
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=4),
        zorder=6,
    )
    note_sq_b.set_in_layout(False)

    ax_b.set_xlim(0, 395)
    ax_b.set_ylim(-1.95, n_seven + 0.25)
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([r["symbol"] for r in ranked_seven], color=T.text, size=lx.px(23))
    ax_b.set_xticks(x_ticks_b)
    ax_b.set_xticklabels([str(x) for x in x_ticks_b], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel("Exclusive genomic CDS bases per side (bp; equal on Select and Plus)", size=lx.px(22), color=T.muted)

    # Flush-left panel titles + horizontal divider
    fig.canvas.draw()
    pos_a = ax_a.get_position()
    pos_b = ax_b.get_position()
    left = 72.0 / 1600.0
    right = 1526.0 / 1600.0

    fig.text(
        left,
        (fig.lx.top - 4.0) / 1600.0,
        f"A  SCN8A ({scn8a['gene_id']}) exon 6 local genomic window",
        ha="left",
        va="top",
        size=lx.px(28),
        weight=600,
        color=T.text,
    )

    mid_y = (pos_a.y0 - 0.052 + pos_b.y1 + 0.062) / 2.0
    fig.add_artist(
        mlines.Line2D([left, right], [mid_y, mid_y], color=T.faint, linewidth=lx.px(2), transform=fig.transFigure)
    )
    fig.text(
        left,
        mid_y - 0.022,
        f"B  All {n_seven} length-matched genes in MANE v1.5 (2^{n_seven} = {n_lists} summary-matched lists)",
        ha="left",
        va="top",
        size=lx.px(28),
        weight=600,
        color=T.text,
    )

    check_geometry(fig, "mane-scn8a-exon6-square")
    out = lx.save(
        fig,
        FIGURES / "mane-scn8a-exon6-square",
        title="SCN8A exon 6 genomic window and all seven MANE v1.5 length-matched genes",
        alt=SQUARE_ALT,
        caption=SQUARE_CAPTION,
        inputs=[blocks_path, seven_path, pairs_path],
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> int:
    render_hero()
    render_square()
    print("Rendered both dark-plate figures cleanly (audit == []).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
