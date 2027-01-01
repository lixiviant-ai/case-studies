#!/usr/bin/env python3
"""Render publication dark-plate figures for paired-sign-flip-symmetry.

Reads strictly from tables/*.csv with zero hardcoded numeric annotation literals.
Requires brand fonts (Inter and Source Serif 4) via figures/fonts/ or LIXIVIANT_FONT_DIR.
"""
from __future__ import annotations

import csv
import math
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.text import Text

ROOT = Path(__file__).resolve().parent
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"

sys.path.insert(0, str(FIGURES))
import lixfig as lx  # noqa: E402

HERO_ALT = (
    "Six observed +1 differences give p = 0.03125 under six independent fair choices, "
    "p = 0.10 with mandatory three-left balance, and p = 1 for six readings of a "
    "single randomized pair. For these fixed outcomes, applying all 64 patterns "
    "rejects at 5% on 3.125%, 10%, and 100% of the respective assignments, while "
    "design-specific rates are 3.125%, 0%, and 0%. A separate constructed mean-zero "
    "population (+1 with probability 0.9, -9 with 0.1) rejects 53.1442% as a test "
    "of the mean alone."
)

HERO_CAPTION = (
    "Holding six synthetic +1 differences fixed while changing the randomization rule "
    "shifts the exact two-sided p-value from 0.03125 to 0.10 to 1, and applying "
    "unrestricted flips to a constructed skewed mean-zero population rejects 53.1442% "
    "at 5% when treated as a test of the mean alone. Panel A displays all 64 "
    "coordinatewise swap assignments as 8x8 grids from tables/assignments.csv: coral "
    "diamonds mark the 2 extreme assignments reaching absolute sum 6 (no swaps at "
    "top-left, full reversal at bottom-right), teal circles mark other allowed "
    "assignments, and hollow circles mark disallowed assignments. Under six "
    "independent fair choices (64 assignments), 2/64 gives p = 0.03125; under "
    "mandatory 3-left/3-right balance across 6 pairs (20 placements, counts C(3,j)^2), "
    "2/20 gives p = 0.10 even though every pair remains marginally 50% left or right; "
    "under 1 randomized pair measured across 6 technical readings (2 assignments), "
    "2/2 gives p = 1. Panel B plots 5% rejection probabilities for these fixed sharp-null "
    "outcomes from tables/designs.csv under each design-specific rule (teal bars or "
    "diamond at 0%: 3.125%, 0%, 0%) against applying all 64 patterns (valid for the "
    "first design at 3.125%; striped coral bars show 10% for balanced and 100% solely "
    "for the deliberately duplicated shared-pair control). Below the dashed divider, "
    "a separate constructed mean-zero population (6 independent draws of +1 with "
    "probability 0.9 and -9 with probability 0.1, tables/skew_null.csv) yields a "
    "53.1442% rejection probability (531,442/1,000,000, cream bar) when unrestricted "
    "sign flips are treated as a test of the mean alone. Source: Lixiviant synthetic "
    "companion tables (tables/assignments.csv, designs.csv, skew_null.csv)."
)

SQUARE_ALT = (
    "In a synthetic six-protein by six-donor panel, BH selects P01-P04 (adj 0.046875) "
    "and BY selects none (adj 0.11484375). After one synthetic P04 D1 log2 intensity "
    "changes, neither method selects a protein: BH-adjusted p rises to 0.0625 for "
    "P01-P03 and 0.1125 for P04. With six independent donor pairs, the two-sided "
    "minimum of 1/32 exceeds every 5% BY cutoff for families of three or more "
    "proteins (arithmetic best-case floor across 1 to 10,000 proteins, not a power "
    "calculation)."
)

SQUARE_CAPTION = (
    "With six independent donor pairs, 5% Benjamini-Yekutieli (BY) cannot reject any "
    "protein once a prespecified family reaches three or more proteins, and editing "
    "one synthetic log2 intensity collapses all four Benjamini-Hochberg (BH) calls "
    "to zero. Panel A plots ranks 1 to 6 for the synthetic 6-protein by 6-donor panel "
    "(tables/panel.csv, complete rows, log2 differences in exact eighths) against the "
    "6-pair two-sided floor of 2/64 = 0.03125 (dashed cream line). In the base panel, "
    "P01 through P04 sit at 0.03125 (cream circles; P05 at 4/64 = 0.0625 and P06 at "
    "64/64 = 1 lie above the plotted y-axis ceiling of 0.058). At rank 4, the teal BH "
    "cutoff is 0.03333 (selecting P01 through P04 at BH-adjusted p = 0.046875) and "
    "the coral dashed BY cutoff is 0.01361 (0 calls, BY-adjusted p = 0.11484375; the "
    "largest BY cutoff at rank 6 is 0.02041, still below 0.03125). Under a deliberate "
    "one-value sensitivity edit changing one synthetic log2 intensity for P04 donor "
    "D1 (B changed from 16.875 to 17.125 with A fixed at 17), P04 moves off-scale to "
    "6/64 = 0.09375 (fifth in order, BH-adjusted p = 0.1125), leaving only three "
    "proteins at 0.03125 where rank-3 BH is 0.02500 and all four BH calls drop to 0 "
    "(P01 through P03 BH-adjusted p rises to 0.0625). Panel B plots the largest 5% BY "
    "cutoff (0.05/H_m) across all nine family sizes in tables/resolution.csv (m = 1 to "
    "10,000 proteins on a log10 axis) against the 0.03125 floor. Teal diamonds at "
    "m = 1 (0.05000) and m = 2 (0.03333) clear the floor with 6 donor pairs, whereas "
    "coral circles from m = 3 (0.02727) through m = 10,000 (0.00511) fall strictly "
    "below it and require 7 to 9 donor pairs to remove this arithmetic obstruction. "
    "For 6 pairs at 5%, BH requires at least ceil(5m/8) proteins at 1/32 (625 of "
    "1,000). This screen is an arithmetic best-case resolution floor assuming "
    "complete rows and inclusive ties, not a power calculation; independence or "
    "positive regression dependence on the subset of true nulls (PRDS) are standard "
    "sufficient conditions for BH control. Source: Lixiviant synthetic companion "
    "tables (tables/panel.csv, tables/resolution.csv)."
)


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def fmt_p(frac: Fraction) -> str:
    if frac == Fraction(1, 10):
        return "0.10"
    if frac == Fraction(1, 1):
        return "1"
    return f"{float(frac):g}"


def fmt_pct(frac: Fraction) -> str:
    val = float(frac * 100)
    if val == int(val):
        return f"{int(val)}%"
    return f"{val:.4f}".rstrip("0").rstrip(".") + "%"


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
    step_x: float = 4.2,
    slope_dx: float = 5.5,
    lw_px: float = 2.2,
    zorder: int = 3,
    clip_on: bool = True,
) -> None:
    """Draw a deterministic hatched bar clipped algebraically (zero SVG hash drift)."""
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
    """Figure 1 (1600x900): Three 8x8 swap-pattern grids (A) + 5% rejection rates (B)."""
    assign_path = TABLES / "assignments.csv"
    designs_path = TABLES / "designs.csv"
    skew_path = TABLES / "skew_null.csv"

    assign_rows = load_csv(assign_path)
    design_rows = load_csv(designs_path)
    skew_rows = load_csv(skew_path)

    designs = {r["design"]: r for r in design_rows}
    ind = designs["independent"]
    bal = designs["balanced"]
    shr = designs["shared"]

    p_ind = Fraction(ind["observed_p"])
    p_bal = Fraction(bal["observed_p"])
    p_shr = Fraction(shr["observed_p"])

    n_ind = int(ind["assignments"])
    n_bal = int(bal["assignments"])
    n_shr = int(shr["assignments"])
    t_ind = int(ind["tails"])
    t_bal = int(bal["tails"])
    t_shr = int(shr["tails"])

    sz_ind_true = Fraction(ind["size_design"])
    sz_bal_true = Fraction(bal["size_design"])
    sz_bal_bad = Fraction(bal["size_if_full_flips"])
    sz_shr_true = Fraction(shr["size_design"])
    sz_shr_bad = Fraction(shr["size_if_full_flips"])

    skew_rej = sum(
        Fraction(r["sample_probability_total"])
        for r in skew_rows
        if r["reject_at_5pct"] == "True"
    )
    skew_pct = float(skew_rej * 100)

    # Map each design's allowed and extreme swap patterns relative to its observed positions
    all_codes = list(product((0, 1), repeat=6))
    grid_states: dict[str, dict[tuple[int, ...], int]] = {}
    for key in ("independent", "balanced", "shared"):
        rows_k = [r for r in assign_rows if r["design"] == key]
        obs_pos = next(r["treatment_positions"] for r in rows_k if r["observed"] == "1")
        state_map: dict[tuple[int, ...], int] = {}
        for r in rows_k:
            code = tuple(int(a != b) for a, b in zip(obs_pos, r["treatment_positions"], strict=True))
            state_map[code] = int(r["extreme_for_observed"])
        grid_states[key] = state_map

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            f"Same six +1 differences give p = {fmt_p(p_ind)}, {fmt_p(p_bal)}, or {fmt_p(p_shr)}\n"
            "when the randomization rule changes."
        ),
        deck=(
            f"Synthetic 6-pair rules ({n_ind}, {n_bal}, {n_shr} assignments)  \u00b7  "
            "exact p-values, 5% rejection prob. (fixed) & skew"
        ),
        source="Lixiviant synthetic companion (2026)  \u00b7  tables/assignments.csv, designs.csv, skew_null.csv  \u00b7  research use only",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.12, 1.0),
        gap=88,
    )
    plot_top = fig.lx.top - 52.0
    fig.get_layout_engine().set(
        rect=(72.0 / 1600.0, fig.lx.bottom / 900.0, (1526.0 - 72.0) / 1600.0, (plot_top - fig.lx.bottom) / 900.0)
    )

    # ---- Panel A: Three 8x8 swap-pattern grids side by side ----
    lx.axis(ax_a, grid=None, baseline=False)
    ax_a.set_xticks([])
    ax_a.set_yticks([])

    grid_specs = [
        ("independent", 0.0, f"Independent ({n_ind})", f"{t_ind}/{n_ind}, p = {fmt_p(p_ind)}", "6 fair coins"),
        ("balanced", 9.8, f"Balanced ({n_bal})", f"{t_bal}/{n_bal}, p = {fmt_p(p_bal)}", "3L / 3R fixed"),
        ("shared", 19.6, f"Shared pair ({n_shr})", f"{t_shr}/{n_shr}, p = {fmt_p(p_shr)}", "1 choice, 6 readings"),
    ]
    cell_step = 0.96
    grid_y0 = 1.65  # bottom of 8x8 grid

    for key, x_off, head1, head2, sub3 in grid_specs:
        st_map = grid_states[key]
        x_center = x_off + 3.5 * cell_step
        top_grid_y = grid_y0 + 7.0 * cell_step

        # Sub-headers directly above each 8x8 grid
        ax_a.text(
            x_center, top_grid_y + 1.90, head1,
            ha="center", va="bottom", size=lx.px(22), weight=500, color=T.text, zorder=5
        )
        ax_a.text(
            x_center, top_grid_y + 0.95, head2,
            ha="center", va="bottom", size=lx.px(22), weight=500, color=T.ink, zorder=5
        )

        off_x, off_y = [], []
        in_x, in_y = [], []
        hit_x, hit_y = [], []
        for idx, code in enumerate(all_codes):
            row, col = divmod(idx, 8)
            gx = x_off + col * cell_step
            gy = grid_y0 + (7 - row) * cell_step
            status = st_map.get(code)
            if status is None:
                off_x.append(gx)
                off_y.append(gy)
            elif status == 0:
                in_x.append(gx)
                in_y.append(gy)
            else:
                hit_x.append(gx)
                hit_y.append(gy)

        if off_x:
            ax_a.scatter(
                off_x, off_y, s=lx.area(10), marker="o",
                facecolors=T.ground, edgecolors=T.axis, linewidths=lx.px(1.8), zorder=2
            )
        if in_x:
            ax_a.scatter(
                in_x, in_y, s=lx.area(12), marker="o",
                facecolors=teal, edgecolors=T.ground, linewidths=lx.px(1.2), zorder=3
            )
        if hit_x:
            ax_a.scatter(
                hit_x, hit_y, s=lx.area(18), marker="D",
                facecolors=coral, edgecolors=T.ink, linewidths=lx.px(2.0), zorder=5
            )

        # Short protocol cue below each grid
        ax_a.text(
            x_center, grid_y0 - 0.85, sub3,
            ha="center", va="top", size=lx.px(22), color=T.muted, zorder=5
        )

    # Inline symbol key below grids (zero collisions, crisp at 560 px)
    key_y = -0.62
    ax_a.scatter([0.4], [key_y], s=lx.area(17), marker="D", facecolors=coral, edgecolors=T.ink, linewidths=lx.px(2.0), zorder=5)
    ax_a.text(1.3, key_y, "Extreme (|sum| = 6)", ha="left", va="center", size=lx.px(22), color=T.text)

    ax_a.scatter([11.8], [key_y], s=lx.area(13), marker="o", facecolors=teal, edgecolors=T.ground, linewidths=lx.px(1.2), zorder=5)
    ax_a.text(12.6, key_y, "Other allowed", ha="left", va="center", size=lx.px(22), color=T.text)

    ax_a.scatter([20.6], [key_y], s=lx.area(12), marker="o", facecolors=T.ground, edgecolors=T.axis, linewidths=lx.px(1.8), zorder=5)
    ax_a.text(21.4, key_y, "Disallowed", ha="left", va="center", size=lx.px(22), color=T.muted)

    note_a = ax_a.text(
        0.0, -2.25,
        "Same 64 swap cells per grid; every pair\nstays marginally 50% left or right.",
        ha="left", va="center", size=lx.px(22), color=T.muted, linespacing=1.24,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2), zorder=6
    )
    note_a.set_in_layout(False)

    ax_a.set_xlim(-0.7, 27.1)
    ax_a.set_ylim(-3.05, 11.4)

    # ---- Panel B: Conditional 5% sharp-null rejection & separate skewed mean-zero control ----
    lx.axis(ax_b, grid=None, baseline=False)
    x_ticks_b = [0, 25, 50, 75, 100]
    y_grid_lo = -0.35
    y_grid_hi = 4.65
    draw_bounded_vgrid(ax_b, x_ticks_b, y_grid_lo, y_grid_hi, T.grid)
    ax_b.plot([0, 0], [y_grid_lo, y_grid_hi], color=T.axis, linewidth=lx.px(2), zorder=1)

    # Nominal 5% reference line (broken cleanly across divider text band)
    ax_b.plot([5.0, 5.0], [1.14, y_grid_hi], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_b.plot([5.0, 5.0], [y_grid_lo, 0.52], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ref_lbl = ax_b.annotate(
        "5% level",
        (5.0, y_grid_hi),
        xytext=(lx.px(8), lx.px(4)),
        textcoords="offset points",
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        annotation_clip=False,
    )
    ref_lbl.set_in_layout(False)

    bar_h = 0.36
    # Row positions (top to bottom)
    y_ind = 4.05
    y_bal = 2.95
    y_shr = 1.85
    y_div = 1.08
    y_skw = 0.25

    lbl_box = dict(facecolor=T.ground, edgecolor="none", pad=1.5)

    # Row 1: Independent (64): correct = 64 flips -> 3.125%
    ind_pct = float(sz_ind_true * 100)
    ax_b.barh([y_ind], [ind_pct], height=bar_h, color=teal, zorder=3)
    lx.label(ax_b, ind_pct, y_ind, fmt_pct(sz_ind_true), dx=14, ha="left", va="center", color=T.text, weight=500, size=22, bbox=lbl_box, zorder=6)

    # Row 2: Balanced (20): correct 20 (0%) vs invalid 64 flips (10%)
    bal_bad_pct = float(sz_bal_bad * 100)
    ax_b.scatter([0.0], [y_bal + 0.19], s=lx.area(17), marker="D", color=teal, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
    lx.label(ax_b, 0.0, y_bal + 0.19, f"{fmt_pct(sz_bal_true)} (true 20)", dx=16, ha="left", va="center", color=T.muted, size=22, bbox=lbl_box, zorder=6)
    draw_striped_rect(ax_b, 0.0, y_bal - 0.37, bal_bad_pct, bar_h, coral, T.ground, step_x=3.5, slope_dx=4.5, lw_px=2.0, zorder=3)
    lx.label(ax_b, bal_bad_pct, y_bal - 0.19, f"{fmt_pct(sz_bal_bad)} (64 flips)", dx=14, ha="left", va="center", color=T.text, weight=500, size=22, bbox=lbl_box, zorder=6)

    # Row 3: Shared pair (2, extreme control): correct 2 (0%) vs invalid 64 flips (100%)
    shr_bad_pct = float(sz_shr_bad * 100)
    ax_b.scatter([0.0], [y_shr + 0.19], s=lx.area(17), marker="D", color=teal, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
    lx.label(ax_b, 0.0, y_shr + 0.19, f"{fmt_pct(sz_shr_true)} (true 2)", dx=16, ha="left", va="center", color=T.muted, size=22, bbox=lbl_box, zorder=6)
    draw_striped_rect(ax_b, 0.0, y_shr - 0.37, shr_bad_pct, bar_h, coral, T.ground, step_x=4.5, slope_dx=5.5, lw_px=2.2, zorder=3)
    lx.label(ax_b, shr_bad_pct, y_shr - 0.19, fmt_pct(sz_shr_bad), dx=10, ha="left", va="center", color=T.text, weight=500, size=22, bbox=lbl_box, zorder=6)

    # Dashed divider separating sharp-null fixed-outcome designs from separate constructed population
    ax_b.plot([-2.0, 124.0], [y_div, y_div], color=T.axis, linewidth=lx.px(2), linestyle=(0, (4, 4)), zorder=2)
    div_lbl = ax_b.text(
        2.0, y_div - 0.14,
        "Constructed population (test of mean alone)",
        ha="left", va="top", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3), zorder=6
    )
    div_lbl.set_in_layout(False)

    # Row 4: Constructed skewed mean-zero population (53.1442%)
    ax_b.barh([y_skw], [skew_pct], height=bar_h + 0.04, color=T.ink, zorder=3)
    lx.label(ax_b, skew_pct, y_skw, f"{skew_pct:.4f}%", dx=12, ha="left", va="center", color=T.text, weight=500, size=22, bbox=lbl_box, zorder=6)

    # Compact legend inside Panel B top row (cleanly above 5% reference label)
    sw_y = 5.42
    sw_h = 0.24
    sw_w = 5.0
    ax_b.add_patch(mpatches.Rectangle((0.0, sw_y - sw_h / 2.0), sw_w, sw_h, facecolor=teal, edgecolor="none", zorder=4, clip_on=False))
    t1 = ax_b.text(7.0, sw_y, "True rule", ha="left", va="center", size=lx.px(22), color=T.text, clip_on=False)
    t1.set_in_layout(False)

    draw_striped_rect(ax_b, 43.0, sw_y - sw_h / 2.0, sw_w, sw_h, coral, T.ground, step_x=2.2, slope_dx=2.6, lw_px=1.6, zorder=4, clip_on=False)
    t2 = ax_b.text(50.0, sw_y, "Invalid 64 flips", ha="left", va="center", size=lx.px(22), color=T.text, clip_on=False)
    t2.set_in_layout(False)

    ax_b.set_xlim(-3.0, 126.0)
    ax_b.set_ylim(-0.48, 5.85)
    ax_b.set_yticks([y_ind, y_bal, y_shr, y_skw])
    ax_b.set_yticklabels(
        [
            "Independent\n(64)",
            "Balanced\n(20)",
            "Shared pair\n(extreme ctrl)",
            "Mean-zero\n(+1: .9, \u22129: .1)",
        ],
        color=T.text,
        size=lx.px(22),
    )
    ax_b.set_xticks(x_ticks_b)
    ax_b.set_xticklabels([f"{x}%" for x in x_ticks_b], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel("5% rejection probability (fixed outcomes / skew)", size=lx.px(22), color=T.muted)

    # Flush-left panel titles aligned to shared vertical baseline
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    b_left_px = min(
        lbl.get_window_extent(renderer).x0
        for lbl in ax_b.get_yticklabels()
        if lbl.get_text().strip()
    )
    title_y = (fig.lx.top - 4.0) / 900.0
    fig.text(
        72.0 / 1600.0, title_y,
        "A  Three synthetic protocols, same six +1 differences",
        ha="left", va="top", size=lx.px(26), weight=600, color=T.text
    )
    fig.text(
        b_left_px / 1600.0, title_y,
        "B  5% rejection prob. (fixed outcomes) & skew",
        ha="left", va="top", size=lx.px(26), weight=600, color=T.text
    )

    check_geometry(fig, "paired-sign-flip-designs-hero")
    out = lx.save(
        fig,
        FIGURES / "paired-sign-flip-designs-hero",
        title="Three synthetic paired sign-flip protocols and 5% rejection rates",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[assign_path, designs_path, skew_path],
        strict=True,
    )
    plt.close(fig)
    return out


def render_square() -> dict:
    """Figure 2 (1600x1600): Synthetic 6-protein panel cutoffs (A) + BY resolution screen (B)."""
    panel_path = TABLES / "panel.csv"
    res_path = TABLES / "resolution.csv"

    panel_rows = load_csv(panel_path)
    res_rows = load_csv(res_path)

    base_rows = [r for r in panel_rows if r["panel"] == "base"]
    edit_rows = [r for r in panel_rows if r["panel"] == "one_sign_changed"]

    m_panel = len(base_rows)
    alpha = Fraction(1, 20)
    h_panel = sum((Fraction(1, j) for j in range(1, m_panel + 1)), Fraction(0))
    n_assign = int(base_rows[0]["assignments"])
    raw_floor = Fraction(2, n_assign)
    floor_f = float(raw_floor)

    base_sorted = sorted(base_rows, key=lambda r: (Fraction(r["p"]), r["protein"]))
    edit_sorted = sorted(edit_rows, key=lambda r: (Fraction(r["p"]), r["protein"]))

    base_bh_calls = sum(int(r["BH_call"]) for r in base_rows)
    base_by_calls = sum(int(r["BY_call"]) for r in base_rows)
    edit_bh_calls = sum(int(r["BH_call"]) for r in edit_rows)

    base_bh_adj_top = float(Fraction(base_sorted[0]["BH"]))
    base_by_adj_top = float(Fraction(base_sorted[0]["BY"]))
    edit_bh_adj_top = float(Fraction(edit_sorted[0]["BH"]))

    p04_edit = next(r for r in edit_rows if r["protein"] == "P04")
    p04_edit_tail = int(p04_edit["tail_count"])
    p04_edit_p = float(Fraction(p04_edit["p"]))
    p05_base = next(r for r in base_rows if r["protein"] == "P05")
    p05_p = float(Fraction(p05_base["p"]))
    p06_base = next(r for r in base_rows if r["protein"] == "P06")
    p06_p = float(Fraction(p06_base["p"]))

    ranks = np.arange(1, m_panel + 1)
    bh_cuts = [float(alpha * k / m_panel) for k in range(1, m_panel + 1)]
    by_cuts = [float(alpha * k / (m_panel * h_panel)) for k in range(1, m_panel + 1)]

    # Resolution screen rows
    ms = [int(r["proteins"]) for r in res_rows]
    by_max_cuts = [float(r["BY_largest_cutoff"]) for r in res_rows]
    by_min_pairs = [int(r["BY_minimum_pairs_for_any_possible_call"]) for r in res_rows]
    bh_1000 = next(int(r["BH_first_possible_rank"]) for r in res_rows if int(r["proteins"]) == 1000)
    m_first_impos = next(int(r["proteins"]) for r in res_rows if r["BY_first_possible_rank"] == "none")

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            f"Six pairs cannot pass 5% BY for {m_first_impos}+ proteins,\n"
            f"and one edit drops all {base_bh_calls} BH calls to {edit_bh_calls}."
        ),
        deck=(
            f"Synthetic {m_panel}-protein panel (top)  \u00b7  "
            f"arithmetic resolution screen for m = 1 to {ms[-1]:,} (bottom)"
        ),
        source="Lixiviant synthetic companion (2026)  \u00b7  tables/panel.csv, tables/resolution.csv  \u00b7  research use only",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.06, 1.0),
        gap=176,
    )
    plot_top = fig.lx.top - 56.0
    fig.get_layout_engine().set(
        rect=(74.0 / 1600.0, fig.lx.bottom / 1600.0, (1524.0 - 74.0) / 1600.0, (plot_top - fig.lx.bottom) / 1600.0)
    )

    # ---- Panel A: 6-protein step-up cutoffs & P04 D1 one-value edit ----
    lx.axis(ax_a, grid="y", baseline=True)
    y_ceil_a = 0.058

    # 6-pair floor reference line
    ax_a.axhline(floor_f, color=T.ink, linewidth=lx.px(2.5), linestyle=(0, (6, 4)), zorder=2)
    ax_a.annotate(
        f"6-pair two-sided floor: 2/{n_assign} = {floor_f:.5f}",
        (0.65, 0.0425),
        ha="left",
        va="center",
        color=T.ink,
        weight=500,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )

    # BH cutoff line (solid teal + square markers)
    ax_a.plot(
        ranks, bh_cuts, color=teal, linewidth=lx.px(4), marker="s",
        markersize=lx.px(12), markerfacecolor=teal, markeredgecolor=T.ground, markeredgewidth=lx.px(2),
        zorder=4, label="BH cutoff"
    )

    # BY cutoff line (dashed coral + triangle markers)
    ax_a.plot(
        ranks, by_cuts, color=coral, linewidth=lx.px(4), linestyle=(0, (6, 3)), marker="^",
        markersize=lx.px(13), markerfacecolor=coral, markeredgecolor=T.ground, markeredgewidth=lx.px(2),
        zorder=4, label="BY cutoff"
    )

    # Base panel raw p-values at ranks 1..4 (P01-P04 all at exact 0.03125)
    ax_a.scatter(
        [1, 2, 3], [floor_f] * 3, s=lx.area(16), marker="o",
        facecolors=T.ink, edgecolors=T.ground, linewidths=lx.px(2.2), zorder=6
    )
    # P04 at rank 4 in base panel (cream circle with coral ring; sized cleanly below BH rank 4)
    ax_a.scatter(
        [4], [floor_f], s=lx.area(16), marker="o",
        facecolors=T.ink, edgecolors=coral, linewidths=lx.px(2.6), zorder=7
    )

    # Direct labels for P01-P03 above dots (opens empty left triangle below floor!) and P04 below dot
    for rk, pid in enumerate(["P01", "P02", "P03"], 1):
        lx.label(ax_a, rk, floor_f, pid, dy=18, ha="center", va="bottom", color=T.text, weight=500, size=22)
    lx.label(ax_a, 4, floor_f, "P04 (base)", dy=-20, ha="center", va="top", color=T.text, weight=500, size=22)

    # Highlight BH rank-4 crossing cleanly in open triangle between BH line (0.040..0.050) and floor (0.03125)
    ax_a.scatter([4], [bh_cuts[3]], s=lx.area(15), marker="D", color=teal, edgecolors=T.ground, linewidths=lx.px(2.0), zorder=7)
    lx.callout(
        ax_a, (4.0, bh_cuts[3]),
        f"Base: BH rank 4 = {bh_cuts[3]:.5f}\n{base_bh_calls}/{m_panel} pass (BH adj = {base_bh_adj_top:.6f})",
        dx=195, dy=18, ha="left", va="center", weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2)
    )

    # Show deliberate one-value P04 D1 sensitivity edit moving P04 above range
    ax_a.annotate(
        "",
        xy=(4.0, 0.0555),
        xytext=(4.0, floor_f + 0.0050),
        arrowprops=dict(arrowstyle="-|>", color=coral, linewidth=lx.px(3), linestyle=(0, (4, 3))),
        zorder=5,
    )
    ax_a.text(
        3.84, 0.0498,
        f"Deliberate P04 D1 edit:\nP04 moves to {p04_edit_tail}/{n_assign} = {p04_edit_p:.5f} (off scale)",
        ha="right", va="center", size=lx.px(22), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3), zorder=6
    )

    # Rank 3 miss annotation placed in wide-open left triangle strictly ABOVE BH line and BELOW 0.03125 floor
    lx.callout(
        ax_a, (3.0, bh_cuts[2]),
        f"After edit, 3 stay at floor:\nBH rank 3 = {bh_cuts[2]:.5f} < {floor_f:.5f}\n{edit_bh_calls}/{m_panel} pass (P01\u2013P03 adj = {edit_bh_adj_top:.4f})",
        dx=-135, dy=4, ha="right", va="center", weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2)
    )

    # BY peak annotation placed strictly BELOW coral BY line in wide-open bottom-right area
    lx.callout(
        ax_a, (6.0, by_cuts[5]),
        f"BY max = {by_cuts[5]:.5f} < {floor_f:.5f}\n{base_by_calls}/{m_panel} pass (adj = {base_by_adj_top:.8f})",
        dx=-28, dy=-92, ha="right", va="center", weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2)
    )

    # Note off-range P05 and P06 cleanly in top-right corner
    off_note = ax_a.text(
        6.25, 0.0568,
        f"Above y-range: P05 = {p05_p:.4f}, P06 = {p06_p:g}",
        ha="right", va="top", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3), zorder=6
    )
    off_note.set_in_layout(False)

    # Compact legend above Panel A
    leg_a = [
        mlines.Line2D([], [], color=teal, linewidth=lx.px(4), marker="s", markersize=lx.px(11), markeredgecolor=T.ground, label=r"BH cutoff ($q \cdot k / 6$)"),
        mlines.Line2D([], [], color=coral, linewidth=lx.px(4), linestyle=(0, (6, 3)), marker="^", markersize=lx.px(12), markeredgecolor=T.ground, label=r"BY cutoff ($q \cdot k / (6 H_6)$)"),
        mlines.Line2D([], [], color="none", marker="o", markersize=lx.px(13), markerfacecolor=T.ink, markeredgecolor=T.ground, label="Base P01\u2013P04 raw p"),
    ]
    lx.legend(ax_a, handles=leg_a, where="above", ncols=3, bbox_to_anchor=(0.0, 1.015), fontsize=lx.px(22))

    ax_a.set_xlim(0.55, 6.35)
    ax_a.set_ylim(0.0, y_ceil_a)
    ax_a.set_xticks(ranks)
    ax_a.set_xticklabels([f"Rank {k}" for k in ranks], color=T.text, size=lx.px(22))
    ax_a.set_yticks([0.0, 0.01, 0.02, 0.03, 0.04, 0.05])
    ax_a.set_yticklabels(["0", "0.01", "0.02", "0.03", "0.04", "0.05"], color=T.muted, size=lx.px(22))
    ax_a.set_ylabel("p-value or step-up cutoff", size=lx.px(22), color=T.muted)

    # ---- Panel B: Pre-run arithmetic resolution screen across m = 1 to 10,000 ----
    lx.axis(ax_b, grid="y", baseline=True)
    ax_b.set_xscale("log")

    # Shade impossible BY zone cleanly below floor for m >= 3 using muted line markers + subtle band
    ax_b.axhspan(0.0, floor_f, xmin=0.0, xmax=1.0, facecolor="#141418", edgecolor="none", zorder=0)
    ax_b.axhline(floor_f, color=T.ink, linewidth=lx.px(2.5), linestyle=(0, (6, 4)), zorder=3)
    ax_b.annotate(
        f"6-pair two-sided floor: 2/{n_assign} = {floor_f:.5f}",
        (10000.0, floor_f),
        xytext=(0, lx.px(10)),
        textcoords="offset points",
        ha="right",
        va="bottom",
        color=T.ink,
        weight=500,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )

    # Connect all 9 measured family sizes from tables/resolution.csv
    ax_b.plot(ms, by_max_cuts, color=T.muted, linewidth=lx.px(3.5), zorder=3)

    # Split points: clears floor at 6 pairs (teal diamonds) vs below floor at 6 pairs (coral circles)
    ok_idx = [i for i, v in enumerate(by_max_cuts) if v >= floor_f]
    no_idx = [i for i, v in enumerate(by_max_cuts) if v < floor_f]

    ax_b.scatter(
        [ms[i] for i in ok_idx], [by_max_cuts[i] for i in ok_idx],
        s=lx.area(22), marker="D", facecolors=teal, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5
    )
    ax_b.scatter(
        [ms[i] for i in no_idx], [by_max_cuts[i] for i in no_idx],
        s=lx.area(20), marker="o", facecolors=coral, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5
    )

    # Direct annotations with exact minimum pair counts clearing BY floor (strictly from tables/resolution.csv)
    lx.label(
        ax_b, ms[0], by_max_cuts[0],
        f"m = 1: {by_max_cuts[0]:.3f} ({by_min_pairs[0]} pairs)",
        dx=16, dy=0, ha="left", va="center", color=T.text, weight=500, size=22
    )
    lx.callout(
        ax_b, (ms[1], by_max_cuts[1]),
        f"m = 2: {by_max_cuts[1]:.5f} ({by_min_pairs[1]} pairs clear)",
        dx=44, dy=52, ha="left", va="center", weight=500
    )
    idx_3 = ms.index(3)
    idx_12 = ms.index(12)
    lx.callout(
        ax_b, (ms[idx_3], by_max_cuts[idx_3]),
        f"m = {ms[idx_3]}: {by_max_cuts[idx_3]:.5f} < floor\nm = {ms[idx_3]}\u2013{ms[idx_12]} need \u2265{by_min_pairs[idx_3]} pairs",
        dx=-150, dy=-126, ha="left", va="center", weight=500
    )
    idx_16 = ms.index(16)
    idx_100 = ms.index(100)
    lx.callout(
        ax_b, (ms[idx_100], by_max_cuts[idx_100]),
        f"m = {ms[idx_16]}\u2013{ms[idx_100]}: \u2265{by_min_pairs[idx_100]} pairs\n({by_max_cuts[idx_100]:.5f} at m = {ms[idx_100]})",
        dx=-16, dy=98, ha="right", va="center", weight=500
    )
    idx_1000 = ms.index(1000)
    idx_10000 = ms.index(10000)
    lx.callout(
        ax_b, (ms[idx_1000], by_max_cuts[idx_1000]),
        f"m = {ms[idx_1000]:,}: {by_max_cuts[idx_1000]:.5f} (\u2265{by_min_pairs[idx_1000]} pairs)\n6-pair BH needs {bh_1000} proteins",
        dx=-88, dy=130, ha="center", va="center", weight=500
    )
    lx.callout(
        ax_b, (ms[idx_10000], by_max_cuts[idx_10000]),
        f"m = {ms[idx_10000]:,}: {by_max_cuts[idx_10000]:.5f}\n(\u2265{by_min_pairs[idx_10000]} pairs)",
        dx=14, dy=48, ha="right", va="center", weight=500
    )

    # Clear scope note anchored in wide-open upper-right area above floor line (zero overlap with marks!)
    note_b = ax_b.text(
        0.99, 0.94,
        "Arithmetic best-case floor only (complete rows,\ninclusive ties); not a power calculation.",
        transform=ax_b.transAxes,
        ha="right", va="top", size=lx.px(22), color=T.muted, linespacing=1.25,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=4), zorder=6
    )
    note_b.set_in_layout(False)

    leg_b = [
        mlines.Line2D([], [], color="none", marker="D", markersize=lx.px(13), markerfacecolor=teal, markeredgecolor=T.ground, label="Clears 6-pair floor (m = 1, 2)"),
        mlines.Line2D([], [], color="none", marker="o", markersize=lx.px(13), markerfacecolor=coral, markeredgecolor=T.ground, label="Below 6-pair floor (BY impossible at n = 6)"),
    ]
    lx.legend(ax_b, handles=leg_b, where="above", ncols=2, bbox_to_anchor=(0.0, 1.015), fontsize=lx.px(22))

    ax_b.set_xlim(0.75, 16000.0)
    ax_b.set_ylim(0.0, 0.056)
    ax_b.set_xticks([1, 10, 100, 1000, 10000])
    ax_b.set_xticklabels(["1", "10", "100", "1,000", "10,000"], color=T.muted, size=lx.px(22))
    ax_b.xaxis.set_minor_locator(plt.NullLocator())
    ax_b.set_yticks([0.0, 0.01, 0.02, 0.03, 0.04, 0.05])
    ax_b.set_yticklabels(["0", "0.01", "0.02", "0.03", "0.04", "0.05"], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel("Prespecified family size m (proteins, log10 scale)", size=lx.px(22), color=T.muted)
    ax_b.set_ylabel(r"Largest 5% BY cutoff ($0.05 / H_m$)", size=lx.px(22), color=T.muted)

    # Flush-left panel titles aligned cleanly above each panel's legend
    fig.canvas.draw()
    top_a_y = ax_a.get_position().y1 + 0.036
    top_b_y = ax_b.get_position().y1 + 0.036
    fig.text(
        72.0 / 1600.0, top_a_y,
        "A  Synthetic 6-protein by 6-donor panel (q = 0.05) & P04 D1 edit",
        ha="left", va="bottom", size=lx.px(26), weight=600, color=T.text
    )
    fig.text(
        72.0 / 1600.0, top_b_y,
        "B  Largest 5% BY cutoff across m = 1 to 10,000 proteins (6-pair floor vs. min donor pairs)",
        ha="left", va="bottom", size=lx.px(26), weight=600, color=T.text
    )

    check_geometry(fig, "paired-sign-flip-panel-square")
    out = lx.save(
        fig,
        FIGURES / "paired-sign-flip-panel-square",
        title="Synthetic 6-protein BH/BY cutoffs and arithmetic BY resolution screen",
        alt=SQUARE_ALT,
        caption=SQUARE_CAPTION,
        inputs=[panel_path, res_path],
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> None:
    render_hero()
    render_square()


if __name__ == "__main__":
    main()
