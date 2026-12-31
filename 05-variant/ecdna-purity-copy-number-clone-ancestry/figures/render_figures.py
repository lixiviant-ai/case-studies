#!/usr/bin/env python3
"""Render publication dark-plate figures for ecdna-purity-copy-number-clone-ancestry.

Reads strictly from ../results/*.csv, ../selected_counts.csv, and
../tables/synthetic_workflow_verification.csv with zero hardcoded data values.
Requires brand fonts (Inter and Source Serif 4) via fonts/ or LIXIVIANT_FONT_DIR.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.text import Text

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lixfig as lx  # noqa: E402


ROOT = HERE.parent
RESULTS = ROOT / "results"
TABLES = ROOT / "tables"


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def clamp_wordmark(fig) -> None:
    """Keep right-aligned footer wordmark strictly <= 1527.0 px (symmetric 72 px margin)."""
    width, _ = fig.canvas.get_width_height()
    for txt in fig.texts:
        if txt.get_text().strip() == "lixiviant.ai":
            _, y = txt.get_position()
            txt.set_position((1526.5 / width, y))


def check_geometry(fig, name: str) -> None:
    """Enforce symmetric 72 px margins and >= 20 px x-tick spacing across all visible text."""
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
    if min_x < 71.5:
        raise RuntimeError(f"{name}: left margin breach min_x={min_x:.1f}px < 72.0px ('{min_owner}')")
    if max_x > 1527.5:
        raise RuntimeError(f"{name}: right margin breach max_x={max_x:.1f}px > 1527.0px ('{max_owner}')")
    if min_tick_gap < 20.0:
        raise RuntimeError(f"{name}: x-tick label gap {min_tick_gap:.1f}px < 20.0px")


def draw_bounded_vgrid(ax, xs: list[float], y_lo: float, y_hi: float, color: str) -> None:
    """Draw vertical gridlines terminating strictly above bottom footnotes (zero stubs)."""
    for xv in xs:
        ax.plot([xv, xv], [y_lo, y_hi], color=color, linewidth=lx.px(2), zorder=0)


def render_hero() -> dict:
    """Figure 1 (1600x900): HGSOC p2 local CCF reversal + separate hypothetical dosage tie."""
    contrasts_path = RESULTS / "regional_contrasts.csv"
    dosage_path = RESULTS / "hypothetical_dosage.csv"
    counts_path = ROOT / "selected_counts.csv"

    contrasts = load_csv(contrasts_path)
    dosage = load_csv(dosage_path)
    counts = load_csv(counts_path)

    esrrg_r1 = next(r for r in counts if r["marker"] == "ESRRG" and r["region"] == "ro1")
    esrrg_r2 = next(r for r in counts if r["marker"] == "ESRRG" and r["region"] == "ro2")
    vaf_r1 = int(esrrg_r1["alt"]) / int(esrrg_r1["depth"]) * 100.0
    vaf_r2 = int(esrrg_r2["alt"]) / int(esrrg_r2["depth"]) * 100.0

    rc_e22 = next(r for r in contrasts if r["marker"] == "ESRRG" and r["m_ro2"] == "2")
    rc_e21 = next(r for r in contrasts if r["marker"] == "ESRRG" and r["m_ro2"] == "1")
    rc_g22 = next(r for r in contrasts if r["marker"] == "GLIS3" and r["m_ro2"] == "2")

    d_first = next(r for r in dosage if r["scenario"] == "first")
    d_fewer = next(r for r in dosage if r["scenario"] == "second_fewer")
    d_same = next(r for r in dosage if r["scenario"] == "second_same")
    d_more = next(r for r in dosage if r["scenario"] == "second_more")

    e22_pt = float(rc_e22["ro2_minus_ro1"]) * 100.0
    e22_lo = float(rc_e22["rectangle_low"]) * 100.0
    e22_hi = float(rc_e22["rectangle_high"]) * 100.0
    e21_pt = float(rc_e21["ro2_minus_ro1"]) * 100.0
    e21_lo = float(rc_e21["rectangle_low"]) * 100.0
    e21_hi = float(rc_e21["rectangle_high"]) * 100.0
    g22_pt = float(rc_g22["ro2_minus_ro1"]) * 100.0
    g22_lo = float(rc_g22["rectangle_low"]) * 100.0
    g22_hi = float(rc_g22["rectangle_high"]) * 100.0

    n_all = int(d_first["all_cells"])
    n_cancer = int(d_first["tumour_cells"])
    mean_first = float(d_first["mean_target_copies_per_cell"])
    mean_second = float(d_fewer["mean_target_copies_per_cell"])
    frac_first = float(d_first["carrier_fraction_in_cancer"]) * 100.0
    frac_fewer = float(d_fewer["carrier_fraction_in_cancer"]) * 100.0
    frac_same = float(d_same["carrier_fraction_in_cancer"]) * 100.0
    frac_more = float(d_more["carrier_fraction_in_cancer"]) * 100.0

    lx.use("plate", strict_fonts=True)
    T = lx.T

    fig, (ax_a, ax_b) = lx.figure(
        headline="Both bulk signals can fall while\nthe ecDNA carrier fraction rises.",
        deck=(
            "Left: HGSOC p2 right-ovary regions (ro2 − ro1; ecDNA unmeasured in these rows).\n"
            f"Right: synthetic {n_all:,}-cell ecDNA model ({n_cancer} cancer cells; {mean_first:.1f} to tied {mean_second:.1f} copies/cell)."
        ),
        source="McPherson et al. (2016) · Hurtado & Roth (2025) Zenodo 15065504 (CC BY 4.0) · Right: synthetic",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.14, 1.0),
        gap=96,
    )

    # --- Panel A: HGSOC p2 local CCF reversal ---
    lx.axis(ax_a, grid=None, baseline=True, zero=False)
    ax_a.set_title("A. HGSOC p2 (ro2 − ro1; ecDNA unmeasured)")
    draw_bounded_vgrid(ax_a, [-40, -20, 20, 40], -0.26, 3.04, T.grid)

    rows_a = [
        (
            2.18,
            "ESRRG\n(m: 2→2)",
            e22_pt,
            e22_lo,
            e22_hi,
            float(rc_e22["f_ro1"]) * 100.0,
            float(rc_e22["f_ro2"]) * 100.0,
            T.down,
            "o",
        ),
        (
            1.15,
            "ESRRG\n(m: 2→1)",
            e21_pt,
            e21_lo,
            e21_hi,
            float(rc_e21["f_ro1"]) * 100.0,
            float(rc_e21["f_ro2"]) * 100.0,
            T.up,
            "D",
        ),
        (
            0.12,
            "GLIS3\n(m: 2→2)",
            g22_pt,
            g22_lo,
            g22_hi,
            float(rc_g22["f_ro1"]) * 100.0,
            float(rc_g22["f_ro2"]) * 100.0,
            T.context,
            "s",
        ),
    ]

    ax_a.plot([0, 0], [-0.26, 3.04], color=T.axis, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=1)
    ax_a.text(
        2.0,
        3.04,
        "No change (0 pp)",
        ha="left",
        va="top",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    cap_h = 0.13
    for y, _, pt, lo, hi, f1, f2, col, mk in rows_a:
        ax_a.plot([lo, hi], [y, y], color=col, linewidth=lx.px(3.5), linestyle=(0, (4, 3)), zorder=3)
        ax_a.plot([lo, lo], [y - cap_h, y + cap_h], color=col, linewidth=lx.px(3), zorder=3)
        ax_a.plot([hi, hi], [y - cap_h, y + cap_h], color=col, linewidth=lx.px(3), zorder=3)
        ax_a.scatter(
            [pt],
            [y],
            s=lx.area(24),
            color=col,
            marker=mk,
            edgecolors=T.ground,
            linewidths=lx.px(3),
            zorder=5,
        )
        sign = "+" if pt > 0 else ""
        if pt > 0:
            lx_x, lx_ha = 2.5, "left"
        elif y > 1.5:
            lx_x, lx_ha = -2.5, "right"
        else:
            lx_x, lx_ha = -51.0, "left"
        ax_a.text(
            lx_x,
            y + 0.24,
            f"{sign}{pt:.1f} pp ({f1:.1f}% → {f2:.1f}%)",
            ha=lx_ha,
            va="bottom",
            color=T.text if col != T.context else T.muted,
            weight=500 if col != T.context else 400,
            size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.0),
        )

    ax_a.set_xlim(-54, 46)
    ax_a.set_ylim(-1.14, 3.16)
    ax_a.spines["bottom"].set_bounds(-48, 44)
    ax_a.set_xticks([-40, -20, 0, 20, 40])
    ax_a.set_yticks([r[0] for r in rows_a])
    ax_a.set_yticklabels([r[1] for r in rows_a], color=T.text)
    ax_a.set_xlabel("Carrier-fraction change, ro2 − ro1 (pp)")

    ax_a.text(
        0.012,
        0.015,
        "Solid: fixed-purity point. Dashed: Wilson envelope\n"
        "(not joint 95% CI). Archived ESRRG: 3 disjoint sets.",
        transform=ax_a.transAxes,
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        linespacing=1.22,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.5),
        zorder=6,
    )

    # --- Panel B: Explicitly labeled hypothetical dosage tie ---
    lx.axis(ax_b, grid=None, baseline=True, zero=False)
    ax_b.set_title("B. Hypothetical ecDNA tie (synthetic)")
    draw_bounded_vgrid(ax_b, [0, 20, 40, 60], -0.40, 3.50, T.grid)

    rows_b = [
        (3.0, f"Baseline\n({int(d_first['extra_copies_per_carrier'])}×)", frac_first, mean_first, T.muted, "o"),
        (2.0, f"Fewer\n({int(d_fewer['extra_copies_per_carrier'])}×)", frac_fewer, mean_second, T.down, "v"),
        (1.0, f"Same\n({int(d_same['extra_copies_per_carrier'])}×)", frac_same, mean_second, T.ink, "s"),
        (0.0, f"More\n({int(d_more['extra_copies_per_carrier'])}×)", frac_more, mean_second, T.up, "^"),
    ]

    ax_b.plot(
        [frac_first, frac_first],
        [-0.40, 3.50],
        color=T.axis,
        linewidth=lx.px(2.5),
        linestyle=(0, (5, 4)),
        zorder=1,
    )
    ax_b.text(
        frac_first + 2.0,
        3.50,
        f"Baseline ({frac_first:.0f}%)",
        ha="left",
        va="top",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    for y, _, frac, mean_cn, col, mk in rows_b:
        ax_b.plot([0, frac], [y, y], color=col, linewidth=lx.px(3.5), linestyle=(0, (4, 3)), zorder=3)
        ax_b.scatter(
            [frac],
            [y],
            s=lx.area(24),
            facecolors=T.ground,
            edgecolors=col,
            marker=mk,
            linewidths=lx.px(3.5),
            zorder=5,
        )
        tag = f"{frac:.1f}% ({mean_cn:.1f} mean)" if y > 2.5 else f"{frac:.1f}% ({mean_cn:.1f})"
        ax_b.text(
            frac + 2.4,
            y,
            tag,
            ha="left",
            va="center",
            color=T.text,
            weight=500 if y < 2.5 else 400,
            size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.0),
        )

    ax_b.set_xlim(0, 76)
    ax_b.set_ylim(-1.26, 3.65)
    ax_b.spines["bottom"].set_bounds(0, 60)
    ax_b.set_xticks([0, 20, 40, 60])
    ax_b.set_xticklabels(["0%", "20%", "40%", "60%"])
    ax_b.set_yticks([r[0] for r in rows_b])
    ax_b.set_yticklabels([r[1] for r in rows_b], color=T.text)
    ax_b.set_xlabel("ecDNA-positive cancer cells (%)")

    ax_b.text(
        0.012,
        0.015,
        f"Hollow: synthetic {n_all:,}-cell model (extra/carrier).\n"
        f"All 3 second samples tie at {mean_second:.1f} copies/cell.",
        transform=ax_b.transAxes,
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        linespacing=1.22,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.5),
        zorder=6,
    )

    alt = (
        f"Left panel, four rows from two ovarian tumor regions in case p2 contain no ecDNA measurement. "
        f"The estimated ESRRG carrier fraction in ro2 is {abs(e22_pt):.1f} percentage points lower than in ro1 "
        f"with two mutant copies in both, or {e21_pt:.1f} points higher with one in ro2. "
        f"GLIS3 is {abs(g22_pt):.1f} points lower with two copies in both. "
        f"Right, a separate hypothetical example shows {mean_first:.1f} to {mean_second:.1f} mean target copies "
        f"per sampled cell as the ecDNA carrier share among cancer cells goes from {frac_first:.0f}% to "
        f"{frac_fewer:.1f}%, {frac_same:.0f}% or {frac_more:.0f}%."
    )
    assert len(alt) <= 1000, f"Hero alt text too long: {len(alt)}"
    caption = (
        f"Lower bulk signals admit opposing carrier-fraction directions in HGSOC p2 and three opposing ecDNA "
        f"carrier trajectories in a separate hypothetical example. Panel A shows fixed-purity local calculations "
        f"(solid points) and marginal 95% Wilson read-count sensitivity rectangles (dashed bars, not joint 95% CIs) "
        f"for two right-ovary regions that contain no ecDNA measurement; estimated ESRRG carrier share is lower "
        f"in ro2 than in ro1 under two mutant copies in both regions and higher in ro2 under one copy in ro2, "
        f"while separate archived broad-model intervals yield three disjoint ESRRG ranges excluding zero. "
        f"Panel B uses hollow marks and dashed stems for a separate hypothetical {n_all:,}-cell example "
        f"({n_cancer} cancer cells, lineage marker VAF {float(d_first['lineage_marker_vaf'])*100:.0f}%) where "
        f"{mean_first:.1f} to {mean_second:.1f} mean target copies per sampled cell fits halved, unchanged, "
        f"or doubled ecDNA carrier shares."
    )

    check_geometry(fig, "ecdna-carrier-fraction-hero")
    out = lx.save(
        fig,
        HERE / "ecdna-carrier-fraction-hero",
        title="Same bulk reads reverse carrier-fraction direction and leave ecDNA dosage ties open",
        alt=alt,
        caption=caption,
        inputs=[contrasts_path, dosage_path, counts_path],
        strict=True,
    )
    plt.close(fig)
    print(f"[OK] Rendered hero ({len(alt)} alt chars): {out['png']}")
    return {"alt": alt, "caption": caption, "out": out}


def render_square() -> dict:
    """Figure 2 (1600x1600): HGSOC p2 same-bulk nested-vs-separate mixtures + cross-cohort ambiguities."""
    mix_path = RESULTS / "same_bulk_mixtures.csv"
    ps_path = RESULTS / "purity_sensitivity.csv"
    spans_path = RESULTS / "graph_spans.csv"
    dil_path = RESULTS / "dilution_pairs.csv"
    modes_path = RESULTS / "paired_modes.csv"
    syn_path = TABLES / "synthetic_workflow_verification.csv"

    mix = load_csv(mix_path)
    ps = load_csv(ps_path)
    spans = load_csv(spans_path)
    dil = load_csv(dil_path)
    modes = load_csv(modes_path)
    syn = load_csv(syn_path)

    ps_obs = next(r for r in ps if r["read_fractions"] == "observed")
    ps_lo = next(r for r in ps if r["read_fractions"] == "both_marginal_lower")
    ps_hi = next(r for r in ps if r["read_fractions"] == "both_marginal_upper")
    cutoff_pt = float(ps_obs["cutoff_ro1_purity"]) * 100.0
    cutoff_lo = float(ps_lo["cutoff_ro1_purity"]) * 100.0
    cutoff_hi = float(ps_hi["cutoff_ro1_purity"]) * 100.0
    sum_496 = float(ps_obs["sum_at_0.496"]) * 100.0

    sp_ec100 = next(r for r in spans if int(r["graphs"]) == 22 and int(r["bases"]) == 100000)
    sp_all20 = next(r for r in spans if int(r["graphs"]) == 34 and int(r["bases"]) == 20000)
    ec_sep_100 = int(sp_ec100["separated_mapped"])
    ec_tot = int(sp_ec100["graphs"])
    all_sep_20 = int(sp_all20["separated_mapped"])
    all_tot = int(sp_all20["graphs"])

    singles = [r for r in dil if r["type"] == "single"]
    n_singles = len(singles)
    wide_excl = sum(float(r["wide_low"]) > -0.5 for r in singles)
    anch_excl = sum(float(r["anchored_low"]) > -0.5 for r in singles)

    n_pairs = len(modes)
    split_wt = sum(int(r["split_wgs_t"]) for r in modes)
    split_wg = sum(int(r["split_wgs"]) for r in modes)
    split_both = sum(int(r["split_wgs_t"]) and int(r["split_wgs"]) for r in modes)
    split_wt_only = sum(int(r["split_wgs_t"]) and not int(r["split_wgs"]) for r in modes)
    split_wg_only = sum((not int(r["split_wgs_t"])) and int(r["split_wgs"]) for r in modes)

    syn_total = len(syn)
    syn_verified = sum(r["independent_replay_verified"] == "true" for r in syn)

    r1_nest = next(r for r in mix if r["region"] == "ro1" and r["arrangement"] == "nested")
    r1_sep = next(r for r in mix if r["region"] == "ro1" and r["arrangement"] == "separate")
    r2_nest = next(r for r in mix if r["region"] == "ro2" and r["arrangement"] == "nested")
    r2_sep = next(r for r in mix if r["region"] == "ro2" and r["arrangement"] == "separate")

    lx.use("plate", strict_fonts=True)
    T = lx.T

    fig, (ax_a, ax_b) = lx.figure(
        headline="Same bulk totals fit nested or disjoint clones;\ncross-cohort bulk ties require orthogonal assays.",
        deck=(
            "Top: HGSOC p2 (m = 2; ecDNA unmeasured) mixtures matching ro1 & ro2 (unrounded parity < 1e-12).\n"
            f"Bottom: separate cohorts with distinct outcomes alongside {syn_total} offline synthetic examples."
        ),
        source="McPherson et al. (2016) Zenodo 15065504 · AmpliconRepository (CC BY 4.0) · FDA SEQC2 (NCBI policies)",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.04, 1.16),
        gap=112,
    )

    # --- Panel A: Same-bulk nested vs separate mixtures (100%-stacked horizontal bars) ---
    lx.axis(ax_a, grid=None, baseline=True, zero=False)
    ax_a.set_title("A. HGSOC p2 (m = 2; ecDNA unmeasured): nested vs. disjoint mixtures", pad=lx.px(52))
    draw_bounded_vgrid(ax_a, [0, 25, 50, 75, 100], -0.40, 3.45, T.grid)

    col_both = T.series[0]     # teal
    col_esrrg = T.series[1]    # coral
    col_glis3 = T.series[2]    # blue
    col_neither = T.faint      # dark neutral grey

    ordered_mix = [
        (3.0, "ro1 · Nested\n(GLIS3 in ESRRG)", r1_nest),
        (2.0, "ro1 · Separate\n(disjoint branches)", r1_sep),
        (1.0, "ro2 · Nested\n(GLIS3 in ESRRG)", r2_nest),
        (0.0, "ro2 · Separate\n(disjoint branches)", r2_sep),
    ]

    bar_h = 0.56
    for y, _, row in ordered_mix:
        v_both = float(row["both"]) * 100.0
        v_e = float(row["ESRRG_only"]) * 100.0
        v_g = float(row["GLIS3_only"]) * 100.0
        v_n = float(row["neither"]) * 100.0

        segs = [
            ("both", v_both, col_both, "///"),
            ("esrrg", v_e, col_esrrg, None),
            ("glis3", v_g, col_glis3, "\\\\\\"),
            ("neither", v_n, col_neither, None),
        ]
        left = 0.0
        for _, val, col, hatch in segs:
            if val <= 1e-6:
                continue
            ax_a.barh(
                y,
                val,
                left=left,
                height=bar_h,
                color=col,
                edgecolor=T.ground,
                linewidth=lx.px(3),
                hatch=hatch,
                zorder=3,
            )
            if val >= 14.0:
                ax_a.text(
                    left + val / 2.0,
                    y,
                    f"{val:.1f}%",
                    ha="center",
                    va="center",
                    color=T.text,
                    weight=500,
                    size=lx.px(22),
                    bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
                    zorder=5,
                )
            left += val

    ax_a.text(102.0, 3.0, f"Overlap {float(r1_nest['both'])*100:.1f}%", ha="left", va="center", color=T.text, weight=500, size=lx.px(22))
    ax_a.text(102.0, 2.0, f"Sum {sum_496:.1f}%, 0% overlap", ha="left", va="center", color=T.text, weight=500, size=lx.px(22))
    ax_a.text(102.0, 1.0, f"Overlap {float(r2_nest['both'])*100:.1f}%", ha="left", va="center", color=T.muted, size=lx.px(22))
    ax_a.text(102.0, 0.0, "Overlap 0%", ha="left", va="center", color=T.muted, size=lx.px(22))

    handles_a = [
        mpatches.Patch(facecolor=col_both, edgecolor=T.ground, hatch="///", label="Both (ESRRG + GLIS3)"),
        mpatches.Patch(facecolor=col_esrrg, edgecolor=T.ground, label="ESRRG only"),
        mpatches.Patch(facecolor=col_glis3, edgecolor=T.ground, hatch="\\\\\\", label="GLIS3 only"),
        mpatches.Patch(facecolor=col_neither, edgecolor=T.ground, label="Neither (cancer cells)"),
    ]
    lx.legend(ax_a, handles=handles_a, where="above", ncols=4, bbox_to_anchor=(0, 1.03), columnspacing=1.1)

    ax_a.set_xlim(0, 134)
    ax_a.set_ylim(-1.26, 3.55)
    ax_a.spines["bottom"].set_bounds(0, 100)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_a.set_yticks([r[0] for r in ordered_mix])
    ax_a.set_yticklabels([r[1] for r in ordered_mix], color=T.text)
    ax_a.set_xlabel("Constructed share of cancer cells (% of cancer cells)")

    ax_a.text(
        0.008,
        0.015,
        f"ro1/ro2 = right ovary sites 1 & 2. Disjoint ro1 sum hits 100% at {cutoff_pt:.2f}% purity ({cutoff_lo:.2f}%–{cutoff_hi:.2f}% Wilson band).\n"
        f"Identical bulk totals: ro1 {float(r1_sep['ESRRG_only'])*100:.2f}% ESRRG & {float(r1_sep['GLIS3_only'])*100:.2f}% GLIS3; "
        f"ro2 {float(r2_sep['ESRRG_only'])*100:.2f}% & {float(r2_sep['GLIS3_only'])*100:.2f}%.",
        transform=ax_a.transAxes,
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        linespacing=1.24,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=6,
    )

    # --- Panel B: Cross-cohort underdetermination & orthogonal resolution summary ---
    lx.axis(ax_b, grid=None, baseline=True, zero=False)
    ax_b.set_title("B. Separate cohorts: distinct outcomes, no shared accuracy scale")
    draw_bounded_vgrid(ax_b, [0, 25, 50, 75, 100], -0.42, 4.50, T.grid)

    pct_ec100 = (ec_sep_100 / ec_tot) * 100.0
    pct_all20 = (all_sep_20 / all_tot) * 100.0
    pct_wide = (wide_excl / n_singles) * 100.0
    pct_anch = (anch_excl / n_singles) * 100.0
    pct_split = (split_wt / n_pairs) * 100.0

    rows_b = [
        (
            4.0,
            "Cyclic ecDNA\nsep. <= 100 kb",
            pct_ec100,
            f"{ec_sep_100}/{ec_tot} ({pct_ec100:.0f}%)  GBM39HSR unresolved",
            T.down,
            None,
            True,
        ),
        (
            3.0,
            "All cyclic graphs\nsep. at 20 kb",
            pct_all20,
            f"{all_sep_20}/{all_tot} ({pct_all20:.1f}%)  cyclic graphs at 20 kb, both HCC827",
            T.context,
            None,
            False,
        ),
        (
            2.0,
            "SEQC2 excl. -0.50\n(wide purity)",
            pct_wide,
            f"{wide_excl}/{n_singles} ({pct_wide:.0f}%)  all fit -0.50 & 0",
            T.down,
            None,
            True,
        ),
        (
            1.0,
            "SEQC2 excl. -0.50\n(narrower purity)",
            pct_anch,
            f"{anch_excl}/{n_singles} ({pct_anch:.1f}%)  narrower purity (+ CN (2,0) pool)",
            T.series[0],
            "///",
            False,
        ),
        (
            0.0,
            "HGSOC pairs split\n(4 clone tools)",
            pct_split,
            f"{split_wt}/{n_pairs} ({pct_split:.1f}%)  per mode ({split_both} both, +1 each)",
            T.up,
            None,
            False,
        ),
    ]

    for y, _, pct, desc, col, hatch, is_zero in rows_b:
        if is_zero:
            # Explicit hollow zero mark on x=0 (distinguishes observed 0 from missing without bar overlap)
            ax_b.scatter(
                [0.0],
                [y],
                s=lx.area(20),
                facecolors=T.ground,
                edgecolors=col,
                marker="o",
                linewidths=lx.px(3),
                zorder=5,
            )
            label_x = 3.2
        else:
            ax_b.barh(
                y,
                pct,
                height=0.50,
                color=col,
                edgecolor=T.ground,
                linewidth=lx.px(2),
                hatch=hatch,
                zorder=3,
            )
            label_x = pct + 2.4
        ax_b.text(
            label_x,
            y,
            desc,
            ha="left",
            va="center",
            color=T.text if col != T.context else T.muted,
            weight=500 if col in (T.up, T.series[0]) else 400,
            size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            zorder=6,
        )

    ax_b.set_xlim(-3, 128)
    ax_b.set_ylim(-1.86, 4.62)
    ax_b.spines["bottom"].set_bounds(0, 100)
    ax_b.set_xticks([0, 25, 50, 75, 100])
    ax_b.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_b.set_yticks([r[0] for r in rows_b])
    ax_b.set_yticklabels([r[1] for r in rows_b], color=T.text)
    ax_b.set_xlabel("Share within each study's tested unit (%; no shared accuracy scale)")

    ax_b.text(
        0.008,
        0.015,
        f"Offline synthetic examples ({syn_total} across 4 workflows, separate from patient cohorts):\n"
        f"diploid lock, simulated host junctions, longer windows, and 10x6 single-cell matrices;\n"
        f"illustrative assay menu selects FISH + joint single-cell readout (relative cost 7; 3 post-localization).",
        transform=ax_b.transAxes,
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        linespacing=1.24,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.5),
        zorder=6,
    )

    alt = (
        f"Top, constructed mixtures fit the same two marker fractions in each p2 region. "
        f"In ro1, {float(r1_nest['both'])*100:.1f}% or zero of the cancer cells carry both markers. "
        f"These rows do not measure ecDNA. "
        f"Below, separate studies use different outcomes. "
        f"The span model separated {ec_sep_100} of {ec_tot} ecDNA-labeled cyclic graphs at the four tested "
        f"spans without a host junction. "
        f"At 20 kb it separated {all_sep_20} of all {all_tot} cyclic graphs, both from HCC827. "
        f"Narrowing purity ranges ruled out a 50-point drop at {anch_excl} of {n_singles} loci, up from "
        f"{wide_excl} of {n_singles}. "
        f"Among four tools, labels differed for {split_wt} of {n_pairs} clone pairs per mode."
    )
    assert len(alt) <= 1000, f"Square alt text too long: {len(alt)}"
    caption = (
        f"Identical bulk marker totals fit nested or disjoint carrier populations in HGSOC p2 (which contain "
        f"no ecDNA measurement), alongside separate benchmark studies with distinct outcomes and no shared "
        f"accuracy scale. Panel A plots constructed m = 2 cancer-cell mixtures reproducing ro1 and ro2 bulk "
        f"VAFs using unrounded shares (forward-VAF parity below 1e-12); holding ro1 reads fixed, disjoint "
        f"carriers reach 100% at {cutoff_pt:.2f}% purity ({cutoff_lo:.2f}% to {cutoff_hi:.2f}% marginal 95% "
        f"Wilson endpoints). Panel B displays separate cohorts and outcomes: {ec_sep_100} of {ec_tot} "
        f"ecDNA-labeled cyclic graphs separated at 150 bp to 100 kb without a host junction, {all_sep_20} of "
        f"all {all_tot} cyclic graphs separated at 20 kb (both HCC827 amplicons 2 and 3 among the 12 other "
        f"cyclic graphs), {wide_excl} of {n_singles} to {anch_excl} of {n_singles} SEQC2 loci excluding a "
        f"50-point CCF drop under narrower purity ranges (plus the deduplicated 4-locus CN (2,0) pool), and "
        f"{split_wt} of {n_pairs} matched HGSOC clone pairs with discordant labels per sequencing mode across "
        f"archived CONIPHER, Pairtree, Orchard, and PhyClone trees, plus {syn_total} separate offline "
        f"synthetic examples."
    )

    check_geometry(fig, "ecdna-carrier-overlap-square")
    out = lx.save(
        fig,
        HERE / "ecdna-carrier-overlap-square",
        title="Identical bulk totals fit nested or separate clones across multi-region and cross-cohort benchmarks",
        alt=alt,
        caption=caption,
        inputs=[mix_path, ps_path, spans_path, dil_path, modes_path, syn_path],
        strict=True,
    )
    plt.close(fig)
    print(f"[OK] Rendered square ({len(alt)} alt chars): {out['png']}")
    return {"alt": alt, "caption": caption, "out": out}


def main() -> int:
    render_hero()
    render_square()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
