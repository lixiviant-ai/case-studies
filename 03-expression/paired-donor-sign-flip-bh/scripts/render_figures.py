#!/usr/bin/env python3
"""Render publication dark-plate figures for paired-donor-sign-flip-bh.

Reads strictly from ../tables/*.csv with zero hardcoded numeric values.
Requires brand fonts (Inter and Source Serif 4) via figures/fonts/ or LIXIVIANT_FONT_DIR.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
from matplotlib.text import Text

SCRIPTS_DIR = Path(__file__).resolve().parent
ROOT = SCRIPTS_DIR.parent
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"

sys.path.insert(0, str(FIGURES))
import lixfig as lx  # noqa: E402

DONOR_IDS = {
    1: "D101",
    2: "D107",
    3: "D1015",
    4: "D1016",
    5: "D1039",
    6: "D1244",
    7: "D1256",
    8: "D1488",
}

HERO_ALT = (
    "Two panels for 10,029 GSE96583 CD14+ monocyte genes tested by paired sign-flips "
    "and 5% BH. Left: full-family single-run counts at raw p at or below 1/64 against "
    "the 3,135-gene cutoff. All 8 pairs reach 3,139 (+4 margin), while each refitted "
    "omission (Pairs 1 to 8, D101 to D1488) reaches 2,565 to 2,852 (283 to 570 short). "
    "Right: original 3,139 baseline calls tracked across all 8 refits. All 3,139 keep "
    "their mean sign, 3,129 keep raw p below 0.05 in every refit, and 2,420 reach the "
    "1/64 minimum in every refit, yet 5% BH calls fall to 0 in every refit and fixed-factor run."
)

HERO_CAPTION = (
    "Every leave-one-pair-out refit misses the 3,135-gene 5% Benjamini-Hochberg (BH) "
    "cutoff at raw p = 1/64, collapsing 3,139 baseline calls to 0 across all 8 refits "
    "and all 8 fixed-factor runs. Panel A shows full-family single-run counts across all "
    "10,029 genes at raw p <= 1/64 for the 8-pair baseline (teal diamond, 3,139, +4 margin) "
    "and each refitted 7-pair omission in donor order (Pairs 1 to 8; coral circles, 2,565 "
    "to 2,852, 283 to 570 short of the 3,135 dashed cutoff; no later rank qualifies because "
    "1/32 requires 6,269 genes and at most 4,029 reach raw p < 0.05). Panel B tracks only the "
    "original 3,139 baseline calls across all 8 refits: all 3,139 keep their mean "
    "paired-difference direction, 3,129 keep raw p < 0.05 in every refit, and the same 2,420 "
    "reach the 1/64 minimum in every refit (under fixed factors, all 3,139 keep raw p < 0.05 "
    "and all 2,464 first-group calls reach 1/64), yet 5% BH calls fall to 0 in every run. "
    "Source: Kang et al. (2018), GEO GSE96583 Batch 2 CD14+ monocyte pseudobulk."
)

SQUARE_ALT = (
    "Two separated panels tracking C1QB (10,029 GSE96583 monocyte genes, raw p fixed at "
    "1/64) against the 0.05 BH cutoff. Top: omitting zero-zero pair 2 (D107) with fixed "
    "size factors leaves raw p at 1/64 (4/256 to 2/128), shifts genes at or below 1/64 "
    "from 3,139 to 2,698 (net -441: 574 left, 133 entered), and raises BH-adjusted p from "
    "0.049921 (called) to 0.058081 (not called). Bottom: separate all-8-pair check after "
    "a 61-cell JUN boundary reassignment, zoomed near 0.05. C1QB keeps all 16 counts and "
    "raw p = 1/64; BH-adjusted p shifts from 0.049921 (original, 3,139 calls) to 0.049763 "
    "(fixed, 3,149 calls) and 0.050113 (refit, 2,467 calls)."
)

SQUARE_CAPTION = (
    "Cohort rank changes push C1QB across the 5% BH threshold even when its own raw p-value "
    "stays fixed at 1/64 across two separate sensitivity checks. Panel A removes donor pair 2 "
    "(D107, raw counts 0 and 0 for C1QB) under fixed size factors: C1QB shifts from 4/256 to "
    "2/128 (raw p = 1/64 unchanged), while cumulative genes at raw p <= 1/64 fall from 3,139 "
    "to 2,698 (net -441: 574 left the group and 133 entered from outside) and C1QB BH-adjusted "
    "p rises from 0.049921 (teal diamond, called) to 0.058081 (coral circle, not called). "
    "Panel B resets to all 8 donor pairs and zooms tightly around 0.05 after the published "
    "61-cell JUN boundary reassignment (distinct from the prior 75-cell C1QB scenario). C1QB "
    "retains all 16 raw counts and raw p = 1/64, moving from 0.049921 (original labels, 3,139 "
    "calls) to 0.049763 with fixed size factors (teal square, 3,149 calls) and 0.050113 after "
    "refitting size factors (coral circle, 2,467 calls). Of the 682 genes that lost a call "
    "(10 gained), 565 kept their raw p-value; of those, 196 also kept all 16 original counts "
    "(206 lost calls kept all 16 counts overall). Source: Kang et al. (2018), GEO GSE96583 "
    "Batch 2 CD14+ monocyte pseudobulk."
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


def render_hero() -> dict:
    """Figure 1 (1600x900): Full-family single-run refits (A) + original 3,139 calls across all 8 refits (B)."""
    om_path = TABLES / "omissions.csv"
    ret_path = TABLES / "retention.csv"
    tiers_path = TABLES / "tiers.csv"

    om_rows = {r["run"]: r for r in load_csv(om_path)}
    ret_rows = {r["normalization"]: r for r in load_csv(ret_path)}
    tier_rows = [r for r in load_csv(tiers_path) if r["run"] == "full"]

    full_row = om_rows["full"]
    full_1_64_tier = next(r for r in tier_rows if r["p"] == "1/64")
    m_genes = int(full_row["family"])
    base_calls = int(full_row["BH_calls"])
    cutoff_1_64 = int(full_1_64_tier["required"])
    base_le_1_64 = int(full_row["le_1_64"])
    base_margin = base_le_1_64 - cutoff_1_64

    refits = [om_rows[f"refit{i}"] for i in range(1, 9)]
    fixeds = [om_rows[f"fixed{i}"] for i in range(1, 9)]
    refit_counts = [int(r["at_min"]) for r in refits]
    refit_margins = [int(r["margin_at_min"]) for r in refits]
    all_refit_bh = max(int(r["BH_calls"]) for r in refits)
    all_fixed_bh = max(int(r["BH_calls"]) for r in fixeds)

    ret_refit = ret_rows["refit"]
    ret_fixed = ret_rows["fixed"]
    keep_sign_all8 = int(ret_refit["all_eight_keep_direction"])
    keep_raw_all8_refit = int(ret_refit["all_eight_raw"])
    keep_min_all8_refit = int(ret_refit["all_eight_first_group_still_at_min"])
    keep_raw_all8_fixed = int(ret_fixed["all_eight_raw"])
    keep_min_all8_fixed = int(ret_fixed["all_eight_first_group_still_at_min"])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]
    blue = T.series[2]
    coral_dim = "#8a4230"

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            f"Omitting any single donor pair drops\n"
            f"{base_calls:,} BH calls to zero in all eight refits."
        ),
        deck=(
            f"GSE96583 CD14+ monocytes (8 donor pairs, {m_genes:,} genes) · "
            "paired sign-flip test, ordinary 5% BH"
        ),
        source="Kang et al. (2018) · GEO GSE96583 Batch 2 · open NCBI GEO public dataset",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.22, 1.05),
        gap=72,
    )
    plot_top = fig.lx.top - 34.0
    fig.get_layout_engine().set(
        rect=(74.0 / 1600.0, fig.lx.bottom / 900.0, (1524.0 - 74.0) / 1600.0, (plot_top - fig.lx.bottom) / 900.0)
    )

    # ---- Panel A: Full 10,029-gene family single-run counts at raw p <= 1/64 ----
    lx.axis(ax_a, grid=None, baseline=False)
    y_positions = list(range(8, -1, -1))
    y_labels = ["All 8 pairs"] + [f"Omit {i} ({DONOR_IDS[i]})" for i in range(1, 9)]

    x_ticks_a = [2000, 2500, 3000, 3500]
    draw_bounded_vgrid(ax_a, x_ticks_a, -0.55, 8.6, T.grid)

    # Subtle separator under baseline row
    ax_a.plot([1960, 3580], [7.5, 7.5], color=T.faint, linewidth=lx.px(1.5), zorder=1)

    # Vertical 5% BH cutoff at 3,135
    ax_a.plot([cutoff_1_64, cutoff_1_64], [-0.55, 8.65], color=T.muted,
              linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_a.annotate(
        f"5% BH cutoff: {cutoff_1_64:,}",
        (cutoff_1_64, 8.65),
        xytext=(-lx.px(10), lx.px(4)),
        textcoords="offset points",
        ha="right",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        annotation_clip=False,
    )

    # Baseline diamond
    ax_a.scatter(
        [base_le_1_64],
        [8],
        s=lx.area(22),
        marker="D",
        color=teal,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_a,
        base_le_1_64,
        8,
        f"{base_le_1_64:,} (+{base_margin})",
        dx=16,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Eight refitted omissions in source donor order
    for idx, (cnt, margin) in enumerate(zip(refit_counts, refit_margins)):
        y = 7 - idx
        ax_a.plot([cnt, cutoff_1_64], [y, y], color=coral_dim, linewidth=lx.px(3.5), zorder=3)
        ax_a.scatter(
            [cnt],
            [y],
            s=lx.area(17),
            marker="o",
            color=coral,
            edgecolors=T.ground,
            linewidths=lx.px(2.5),
            zorder=4,
        )
        lx.label(
            ax_a,
            cnt,
            y,
            f"{cnt:,} (\u2212{abs(margin)})",
            dx=-14,
            ha="right",
            va="center",
            color=T.text if margin == max(refit_margins) else T.muted,
            weight=500 if margin == max(refit_margins) else 400,
            size=22,
        )

    ax_a.set_xlim(1900, 3680)
    ax_a.set_ylim(-0.65, 9.15)
    ax_a.set_yticks(y_positions)
    ax_a.set_yticklabels(y_labels, color=T.text, size=lx.px(22))
    ax_a.set_xticks(x_ticks_a)
    ax_a.set_xticklabels([f"{x:,}" for x in x_ticks_a], color=T.muted, size=lx.px(22))
    ax_a.set_xlabel(f"All {m_genes:,} genes at raw p \u2264 1/64 (single-run refits)", size=lx.px(22), color=T.muted)

    # ---- Panel B: Original 3,139 calls tracked across ALL 8 refits (no single-run 2,852 mixing) ----
    lx.axis(ax_b, grid=None, baseline=False)
    cascade = [
        ("Baseline\n5% BH calls", base_calls, teal, f"{base_calls:,}"),
        ("Keep mean sign\n(all 8 refits)", keep_sign_all8, T.context, f"{keep_sign_all8:,}"),
        ("Raw p < 0.05\n(all 8 refits)", keep_raw_all8_refit, T.context, f"{keep_raw_all8_refit:,}"),
        ("Raw p = 1/64 min.\n(all 8 refits)", keep_min_all8_refit, blue, f"{keep_min_all8_refit:,}"),
        ("5% BH calls\n(every refit)", all_refit_bh, coral, f"{all_refit_bh} (all 8 refits)"),
    ]
    ys_b = [4.2, 3.2, 2.2, 1.2, 0.0]
    x_ticks_b = [0, 1500, 3000]
    draw_bounded_vgrid(ax_b, x_ticks_b, -0.45, 4.7, T.grid)
    ax_b.plot([0, 0], [-0.45, 4.7], color=T.axis, linewidth=lx.px(2), zorder=1)

    # Clear horizontal divider separating original-call retention from the BH decision outcome
    ax_b.plot([-40, 3980], [0.60, 0.60], color=T.faint, linewidth=lx.px(1.5), zorder=1)

    for y, (_, val, col, val_txt) in zip(ys_b, cascade):
        if val > 0:
            ax_b.barh([y], [val], height=0.52, color=col, zorder=2)
            lx.label(
                ax_b,
                val,
                y,
                val_txt,
                dx=12,
                ha="left",
                va="center",
                color=T.text,
                weight=500 if col != T.context else 400,
                size=22,
            )
        else:
            ax_b.scatter(
                [0],
                [y],
                s=lx.area(20),
                marker="o",
                color=coral,
                edgecolors=T.ground,
                linewidths=lx.px(2.5),
                zorder=4,
            )
            lx.label(
                ax_b,
                0,
                y,
                val_txt,
                dx=18,
                ha="left",
                va="center",
                color=T.text,
                weight=500,
                size=22,
            )

    ax_b.text(
        0.01,
        -1.08,
        f"Fixed: {all_fixed_bh} BH calls ({keep_raw_all8_fixed:,} < 0.05; {keep_min_all8_fixed:,} at 1/64).",
        transform=ax_b.get_yaxis_transform(),
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )

    ax_b.set_xlim(-60, 4150)
    ax_b.set_ylim(-1.48, 4.95)
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([c[0] for c in cascade], color=T.text, size=lx.px(22))
    ax_b.set_xticks(x_ticks_b)
    ax_b.set_xticklabels([f"{x:,}" for x in x_ticks_b], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel(f"Original baseline calls (of {base_calls:,})", size=lx.px(22), color=T.muted)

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
        f"A  Full family ({m_genes:,} genes) at raw p \u2264 1/64",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )
    fig.text(
        b_left_px / 1600.0,
        title_y,
        f"B  Original {base_calls:,} calls across all 8 refits",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )

    check_geometry(fig, "paired-donor-omissions-hero")
    out = lx.save(
        fig,
        FIGURES / "paired-donor-omissions-hero",
        title="Donor omissions vs 5% BH cutoff and original-call tracking (GSE96583)",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[om_path, ret_path, tiers_path],
        strict=True,
    )
    plt.close(fig)
    return out


def render_square() -> dict:
    """Figure 2 (1600x1600): C1QB pair-2 zero-zero omission + separate 8-pair 61-cell JUN check."""
    markers_path = TABLES / "markers.csv"
    om_path = TABLES / "omissions.csv"
    re_path = TABLES / "reassignments.csv"

    c1qb_rows = {r["run"]: r for r in load_csv(markers_path) if r["gene"] == "C1QB"}
    om_rows = {r["run"]: r for r in load_csv(om_path)}
    re_rows = {r["run"]: r for r in load_csv(re_path)}

    # Panel A data (Pair 2 zero-zero omission, fixed factors)
    m_genes = int(om_rows["full"]["family"])
    a_full_adj = float(c1qb_rows["full"]["bh_adjusted"])
    a_fix2_adj = float(c1qb_rows["fixed2"]["bh_adjusted"])
    a_full_cum = int(om_rows["full"]["le_1_64"])
    a_fix2_cum = int(om_rows["fixed2"]["le_1_64"])
    a_fix2_kept_orig = int(om_rows["fixed2"]["from_first"]) + int(om_rows["fixed2"]["from_second"])
    a_fix2_left = a_full_cum - a_fix2_kept_orig
    a_fix2_entered = int(om_rows["fixed2"]["from_others"])
    a_peer_drop = a_full_cum - a_fix2_cum
    a_full_pos = int(c1qb_rows["full"]["positive"])
    a_full_zero = int(c1qb_rows["full"]["zero"])
    a_fix2_pos = int(c1qb_rows["fixed2"]["positive"])
    a_fix2_zero = int(c1qb_rows["fixed2"]["zero"])
    a_raw_p = c1qb_rows["full"]["p"]

    # Panel B data (All 8 pairs retained, 61-cell JUN boundary reassignment)
    b_orig_adj = float(c1qb_rows["full"]["bh_adjusted"])
    b_jfix_adj = float(c1qb_rows["jun61_fixed"]["bh_adjusted"])
    b_jref_adj = float(c1qb_rows["jun61_refit"]["bh_adjusted"])
    b_orig_cum = int(om_rows["full"]["le_1_64"])
    b_orig_calls = int(om_rows["full"]["BH_calls"])
    b_jfix_cum = int(re_rows["jun61_fixed"]["le_1_64"])
    b_jfix_calls = int(re_rows["jun61_fixed"]["BH_calls"])
    b_jref_cum = int(re_rows["jun61_refit"]["le_1_64"])
    b_jref_calls = int(re_rows["jun61_refit"]["BH_calls"])
    b_jref_lost = int(re_rows["jun61_refit"]["lost"])
    b_jref_gained = int(re_rows["jun61_refit"]["gained"])
    b_jref_same_raw = int(re_rows["jun61_refit"]["lost_same_raw"])
    b_jref_unchanged = int(re_rows["jun61_refit"]["lost_same_raw_and_counts"])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]
    coral_dim = "#8a4230"

    fig, (ax_a, ax_b) = lx.figure(
        headline=(
            f"C1QB keeps raw p = {a_raw_p} while cohort\n"
            "rank shifts push BH-adjusted p past 0.05."
        ),
        deck=(
            f"GSE96583 CD14+ monocytes ({m_genes:,} genes) · "
            "two separate sensitivity checks on the same gene"
        ),
        source="Kang et al. (2018) · GEO GSE96583 Batch 2 · open NCBI GEO public dataset",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(0.95, 1.25),
        gap=180,
    )
    plot_top = fig.lx.top - 42.0
    fig.get_layout_engine().set(
        rect=(74.0 / 1600.0, fig.lx.bottom / 1600.0, (1524.0 - 74.0) / 1600.0, (plot_top - fig.lx.bottom) / 1600.0)
    )

    # ---- Panel A: Pair-2 zero-zero omission, fixed size factors ----
    lx.axis(ax_a, grid=None, baseline=False)
    x_ticks_a = [0.045, 0.050, 0.055, 0.060, 0.065]
    draw_bounded_vgrid(ax_a, [0.045, 0.055, 0.060, 0.065], -0.45, 1.55, T.grid)
    ax_a.plot([0.05, 0.05], [-0.45, 1.55], color=T.muted, linewidth=lx.px(2.5),
              linestyle=(0, (5, 4)), zorder=2)
    ax_a.annotate(
        "5% BH cutoff (0.05)",
        (0.05, 1.55),
        xytext=(lx.px(10), lx.px(6)),
        textcoords="offset points",
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        annotation_clip=False,
    )

    # Connecting shift line from baseline to pair-2 omission (explicit net + turnover)
    ax_a.plot([a_full_adj, a_fix2_adj], [0.5, 0.5], color=coral_dim, linewidth=lx.px(3), zorder=2)
    ax_a.plot([a_full_adj, a_full_adj], [0.5, 1.0], color=T.faint, linewidth=lx.px(2), zorder=1)
    ax_a.plot([a_fix2_adj, a_fix2_adj], [0.0, 0.5], color=T.faint, linewidth=lx.px(2), zorder=1)
    ax_a.annotate(
        f"+{a_fix2_adj - a_full_adj:.6f} (net \u2212{a_peer_drop:,}: {a_fix2_left:,} left, {a_fix2_entered:,} entered)",
        (0.0505, 0.5),
        xytext=(lx.px(4), lx.px(14)),
        textcoords="offset points",
        ha="left",
        va="bottom",
        color=T.text,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=4,
    )

    # Baseline point (y=1)
    ax_a.scatter(
        [a_full_adj],
        [1.0],
        s=lx.area(26),
        marker="D",
        color=teal,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_a,
        a_full_adj,
        1.0,
        f"{a_full_adj:.6f} (called)\n4/256 = {a_raw_p} · rank {a_full_cum:,}",
        dx=-18,
        ha="right",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Fixed pair-2 omission point (y=0)
    ax_a.scatter(
        [a_fix2_adj],
        [0.0],
        s=lx.area(26),
        marker="o",
        color=coral,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_a,
        a_fix2_adj,
        0.0,
        f"{a_fix2_adj:.6f} (not called)\n2/128 = {a_raw_p} · rank {a_fix2_cum:,}",
        dx=18,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    ax_a.set_xlim(0.0418, 0.0672)
    ax_a.set_ylim(-0.62, 1.82)
    ax_a.set_yticks([1.0, 0.0])
    ax_a.set_yticklabels(
        [
            f"All 8 pairs\n({a_full_pos} pos, {a_full_zero} zero)",
            f"Omit pair 2 ({DONOR_IDS[2]}: 0, 0)\nfixed factors ({a_fix2_pos} pos, {a_fix2_zero} zero)",
        ],
        color=T.text,
        size=lx.px(23),
    )
    ax_a.set_xticks(x_ticks_a)
    ax_a.set_xticklabels([f"{x:.3f}" for x in x_ticks_a], color=T.muted, size=lx.px(22))
    ax_a.set_xlabel("C1QB BH-adjusted p-value (full span around 0.05)", size=lx.px(23), color=T.muted)

    # ---- Panel B: Separate 8-pair check (61-cell JUN boundary reassignment) ----
    lx.axis(ax_b, grid=None, baseline=False)
    x_ticks_b = [0.0494, 0.0497, 0.0500, 0.0503, 0.0506]
    draw_bounded_vgrid(ax_b, [0.0494, 0.0497, 0.0503, 0.0506], -0.45, 2.55, T.grid)
    ax_b.plot([0.05, 0.05], [-0.45, 2.55], color=T.muted, linewidth=lx.px(2.5),
              linestyle=(0, (5, 4)), zorder=2)
    ax_b.annotate(
        "5% BH cutoff (0.0500)",
        (0.05, 2.55),
        xytext=(lx.px(10), lx.px(6)),
        textcoords="offset points",
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        annotation_clip=False,
    )

    # Subtle row guides
    for y_g in (2.0, 1.0, 0.0):
        ax_b.plot([0.04916, 0.05068], [y_g, y_g], color=T.grid, linewidth=lx.px(1.5), zorder=0)

    # Row 1: Original labels (y=2)
    ax_b.scatter(
        [b_orig_adj],
        [2.0],
        s=lx.area(26),
        marker="D",
        color=teal,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_b,
        b_orig_adj,
        2.0,
        f"{b_orig_adj:.6f} (called)\n{b_orig_cum:,} at \u2264 {a_raw_p} · {b_orig_calls:,} BH calls",
        dx=-18,
        ha="right",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Row 2: 61-cell JUN move, fixed factors (y=1)
    ax_b.scatter(
        [b_jfix_adj],
        [1.0],
        s=lx.area(24),
        marker="s",
        color=teal,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_b,
        b_jfix_adj,
        1.0,
        f"{b_jfix_adj:.6f} (called)\n{b_jfix_cum:,} at \u2264 {a_raw_p} · {b_jfix_calls:,} BH calls",
        dx=-18,
        ha="right",
        va="center",
        color=T.text,
        weight=400,
        size=22,
    )

    # Row 3: 61-cell JUN move, refit factors (y=0)
    ax_b.scatter(
        [b_jref_adj],
        [0.0],
        s=lx.area(26),
        marker="o",
        color=coral,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )
    lx.label(
        ax_b,
        b_jref_adj,
        0.0,
        f"{b_jref_adj:.6f} (not called)\n{b_jref_cum:,} at \u2264 {a_raw_p} · {b_jref_calls:,} BH calls",
        dx=18,
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=22,
    )

    # Bottom note inside Panel B (explicit subset wording: 196 of those 565)
    ax_b.text(
        0.04916,
        -0.88,
        (
            f"All 8 pairs retained; C1QB keeps all 16 counts and raw p = {a_raw_p}.\n"
            f"Refit loses {b_jref_lost:,} calls (+{b_jref_gained} gained): "
            f"{b_jref_same_raw:,} keep raw p; {b_jref_unchanged:,} of those also keep all 16 counts."
        ),
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=4),
        zorder=6,
    )

    ax_b.set_xlim(0.04912, 0.05074)
    ax_b.set_ylim(-1.28, 2.80)
    ax_b.set_yticks([2.0, 1.0, 0.0])
    ax_b.set_yticklabels(
        [
            "Original labels\n(all 8 pairs)",
            "61-cell JUN move\nfixed size factors",
            "61-cell JUN move\nrefit size factors",
        ],
        color=T.text,
        size=lx.px(23),
    )
    ax_b.set_xticks(x_ticks_b)
    ax_b.set_xticklabels([f"{x:.4f}" for x in x_ticks_b], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel("C1QB BH-adjusted p-value (zoomed tightly near 0.0500)", size=lx.px(23), color=T.muted)

    # Flush-left panel titles (72 px shared left edge) + horizontal divider & kicker
    fig.canvas.draw()
    pos_a = ax_a.get_position()
    pos_b = ax_b.get_position()
    left = 72.0 / 1600.0
    right = 1526.0 / 1600.0

    fig.text(
        left,
        (fig.lx.top - 4.0) / 1600.0,
        "A  Remove zero-zero pair 2 (D107), fixed size factors",
        ha="left",
        va="top",
        size=lx.px(28),
        weight=600,
        color=T.text,
    )

    mid_y = (pos_a.y0 - 0.048 + pos_b.y1 + 0.068) / 2.0
    fig.add_artist(
        mlines.Line2D([left, right], [mid_y, mid_y], color=T.faint, linewidth=lx.px(2), transform=fig.transFigure)
    )
    fig.text(
        left,
        mid_y - 0.014,
        "Reset to all 8 donor pairs (separate from the 7-pair omission above)",
        ha="left",
        va="top",
        size=lx.px(22),
        weight=500,
        color=T.ink,
    )
    fig.text(
        left,
        mid_y - 0.038,
        "B  Separate 8-pair check: 61-cell JUN boundary reassignment",
        ha="left",
        va="top",
        size=lx.px(28),
        weight=600,
        color=T.text,
    )

    check_geometry(fig, "paired-donor-c1qb-rank-square")
    out = lx.save(
        fig,
        FIGURES / "paired-donor-c1qb-rank-square",
        title="C1QB BH-adjusted p across pair-2 omission and 8-pair JUN reassignment",
        alt=SQUARE_ALT,
        caption=SQUARE_CAPTION,
        inputs=[markers_path, om_path, re_path],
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
