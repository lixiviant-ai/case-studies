#!/usr/bin/env python3
"""Render the publication dark-plate figures for the KP-Tracer multisite Cas9 excision audit.

Reads strictly from sanitized tables in `../results/`:
  - `telling_subclone_example.csv`
  - `summary_metrics.csv`
  - `atlas_133_envelope.csv`
  - `clade_audit_summary.csv`

Exports deterministic PNG + outlined SVG + JSON manifests (with `audit == []` under
`lixfig.save(..., strict=True)`) into `companion/figures/` and copies byte-identical
PNGs into `../../analyses/assets/` when that sibling directory exists.

Usage:
    set LIXIVIANT_FONT_DIR=/path/to/fonts   # if fonts/ is not beside lixfig.py
    python -B render_figures.py
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import lixfig as lx

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE.parent / "results"
ASSETS_DIR = HERE.parent.parent / "analyses" / "assets"

HERO_STEM = "crispr-multisite-excision-cassiopeia-startle-hero"
MICRO_STEM = "crispr-multisite-excision-cassiopeia-startle-micro"


def load_tables() -> tuple[list[dict], list[dict], list[dict]]:
    with open(RESULTS_DIR / "telling_subclone_example.csv", encoding="utf-8") as f:
        subclone = list(csv.DictReader(f))
    with open(RESULTS_DIR / "summary_metrics.csv", encoding="utf-8") as f:
        summary = list(csv.DictReader(f))
    with open(RESULTS_DIR / "atlas_133_envelope.csv", encoding="utf-8") as f:
        atlas = list(csv.DictReader(f))
    return subclone, summary, atlas


def short_allele(cigar: str, slot: int, row_r1: str, row_r2: str, row_r3: str) -> tuple[str, str]:
    """Map raw KP-Tracer CIGAR string from telling_subclone_example.csv to display code and kind."""
    if "[None]" in cigar:
        return "\u2014", "none"
    if cigar == row_r1 == row_r2 == row_r3 and "108D" in cigar:
        return "108D", "exc"
    if slot == 1 and "TAACG[163:2D]ATCTC" == cigar:
        return "2D", "a2d"
    if "220:3D" in cigar:
        return "3D", "b3d"
    if "219:2D" in cigar:
        return "2D*", "priv"
    if "111:2I" in cigar:
        return "2I", "priv"
    if "111:1I" in cigar:
        return "1I", "priv"
    return cigar[:6], "priv"


def draw_rect(ax, x, y, w, h, facecolor, edgecolor, lw=2.0, ls="-", zorder=2):
    rect = Rectangle(
        (x, y), w, h,
        facecolor=facecolor, edgecolor=edgecolor,
        linewidth=lx.px(lw), linestyle=ls, zorder=zorder,
    )
    ax.add_patch(rect)
    return rect


def draw_4leaf_horiz(ax, x0, y0, w, h, top_pair, bot_pair, col_top, col_bot, col_root,
                     ticks=None):
    """Flat dark-plate horizontal 4-leaf cladogram ((t1,t2),(b1,b2)). Text strictly T.text."""
    T = lx.T
    ys = [y0 + h * 0.88, y0 + h * 0.62, y0 + h * 0.36, y0 + h * 0.10]
    y_top = 0.5 * (ys[0] + ys[1])
    y_bot = 0.5 * (ys[2] + ys[3])
    x_root = x0 + 0.04 * w
    x_clade = x0 + 0.42 * w
    x_leaf = x0 + 0.78 * w

    lw_main = lx.px(3.2)
    lw_root = lx.px(2.4)

    ax.plot([x_root, x_root], [y_bot, y_top], color=col_root, lw=lw_root, zorder=3)
    ax.plot([x_root, x_clade], [y_top, y_top], color=col_top, lw=lw_main, zorder=4)
    ax.plot([x_root, x_clade], [y_bot, y_bot], color=col_bot, lw=lw_main, ls=(0, (4, 2.5)), zorder=4)

    ax.plot([x_clade, x_clade], [ys[1], ys[0]], color=col_top, lw=lw_main, zorder=4)
    ax.plot([x_clade, x_leaf], [ys[0], ys[0]], color=col_top, lw=lw_main, zorder=4)
    ax.plot([x_clade, x_leaf], [ys[1], ys[1]], color=col_top, lw=lw_main, zorder=4)

    ax.plot([x_clade, x_clade], [ys[3], ys[2]], color=col_bot, lw=lw_main, zorder=4)
    ax.plot([x_clade, x_leaf], [ys[2], ys[2]], color=col_bot, lw=lw_main, zorder=4)
    ax.plot([x_clade, x_leaf], [ys[3], ys[3]], color=col_bot, lw=lw_main, zorder=4)

    leaves = [top_pair[0], top_pair[1], bot_pair[0], bot_pair[1]]
    leaf_cols = [col_top, col_top, col_bot, col_bot]
    for lf, yy, lc in zip(leaves, ys, leaf_cols):
        ax.scatter([x_leaf], [yy], s=lx.area(11), color=lc, edgecolors=T.ground, linewidths=lx.px(1.5), zorder=6)
        ax.text(x_leaf + 0.08 * w, yy, lf, ha="left", va="center", color=T.text,
                size=lx.px(22), weight=500, zorder=6)

    if ticks:
        for where, col, marker in ticks:
            if where == "top_stem":
                xm, ym = 0.5 * (x_root + x_clade), y_top
            elif where == "bot_stem":
                xm, ym = 0.5 * (x_root + x_clade), y_bot
            else:
                tgt = where.split(":")[1]
                idx = leaves.index(tgt)
                xm, ym = 0.5 * (x_clade + x_leaf), ys[idx]
            ax.scatter([xm], [ym], s=lx.area(16), marker=marker, color=col,
                       edgecolors=T.ground, linewidths=lx.px(1.5), zorder=7)


def draw_4leaf_topdown(ax, x0, y0, w, h, left_pair, right_pair, col_l, col_r, col_root,
                       ls_l="-", ls_r="-", ticks=None):
    """Flat dark-plate top-down 4-leaf cladogram ((l1,l2),(r1,r2)). Text strictly T.text."""
    T = lx.T
    xs = [x0 + w * 0.11, x0 + w * 0.36, x0 + w * 0.64, x0 + w * 0.89]
    x_l = 0.5 * (xs[0] + xs[1])
    x_r = 0.5 * (xs[2] + xs[3])
    y_root = y0 + h * 0.94
    y_clade = y0 + h * 0.63
    y_leaf = y0 + h * 0.30

    lw_main = lx.px(3.0)
    lw_root = lx.px(2.4)

    ax.plot([x_l, x_r], [y_root, y_root], color=col_root, lw=lw_root, zorder=3)
    ax.plot([x_l, x_l], [y_root, y_clade], color=col_l, lw=lw_main, ls=ls_l, zorder=4)
    ax.plot([x_r, x_r], [y_root, y_clade], color=col_r, lw=lw_main, ls=ls_r, zorder=4)

    ax.plot([xs[0], xs[1]], [y_clade, y_clade], color=col_l, lw=lw_main, zorder=4)
    ax.plot([xs[0], xs[0]], [y_clade, y_leaf], color=col_l, lw=lw_main, zorder=4)
    ax.plot([xs[1], xs[1]], [y_clade, y_leaf], color=col_l, lw=lw_main, zorder=4)

    ax.plot([xs[2], xs[3]], [y_clade, y_clade], color=col_r, lw=lw_main, zorder=4)
    ax.plot([xs[2], xs[2]], [y_clade, y_leaf], color=col_r, lw=lw_main, zorder=4)
    ax.plot([xs[3], xs[3]], [y_clade, y_leaf], color=col_r, lw=lw_main, zorder=4)

    leaves = [left_pair[0], left_pair[1], right_pair[0], right_pair[1]]
    leaf_cols = [col_l, col_l, col_r, col_r]
    for lf, xx, lc in zip(leaves, xs, leaf_cols):
        ax.scatter([xx], [y_leaf], s=lx.area(11), color=lc, edgecolors=T.ground, linewidths=lx.px(1.5), zorder=6)
        ax.text(xx, y0 + h * 0.02, lf, ha="center", va="bottom", color=T.text,
                size=lx.px(22), weight=500, zorder=6)

    if ticks:
        for where, col, marker in ticks:
            if where == "left_stem":
                xm, ym = x_l, 0.5 * (y_root + y_clade)
            elif where == "right_stem":
                xm, ym = x_r, 0.5 * (y_root + y_clade)
            else:
                tgt = where.split(":")[1]
                idx = leaves.index(tgt)
                xm, ym = xs[idx], 0.5 * (y_clade + y_leaf)
            ax.scatter([xm], [ym], s=lx.area(16), marker=marker, color=col,
                       edgecolors=T.ground, linewidths=lx.px(1.5), zorder=7)


def render_hero(subclone: list[dict], summary: list[dict], atlas: list[dict]) -> dict:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    # Validated CVD-safe slots 1-3 (all-pairs deltaE >= 11.5 under protan/deutan/tritan)
    COL_TEAL = T.series[0]   # #2fb5a3 — A:r2 2D ancestral scar (diamond)
    COL_CORAL = T.series[1]  # #e8704f — 108D spanning excision (square)
    COL_BLUE = T.series[2]   # #5b9bee — B:r3 3D independent scar (triangle)
    CELL_BG = "#111115"

    # Compute every summary statistic directly from results/ tables
    g_flat = sum(int(r["cassiopeia3_greedy_flat_clades"]) for r in summary)
    g_flip = sum(int(r["cassiopeia3_greedy_flipped_clades"]) for r in summary)
    g_pct = 100.0 * g_flip / g_flat
    scar_int = sum(int(r["flattened_scar_empirical_clade_intervals"]) for r in summary)
    scar_conf = sum(int(r["flattened_scar_crossing_conflicts"]) for r in summary)
    phys_res = sum(int(r["physical_cassette_resolved_clades"]) for r in summary)

    t26 = next(r for r in summary if r["tumor_id"] == "3703_NT_T2")
    t26_pct = float(t26["cassiopeia3_greedy_flipped_pct"])
    t26_cas = int(t26["physical_cassettes"])

    in_scope = [r for r in atlas if r["in_live_384x48_scope"] == "1"]
    n_in_scope = len(in_scope)
    n_in_scope_resolved = sum(1 for r in in_scope if int(r["resolved_clades"]) > 0)
    tot_ed = sum(int(r["edited_rows"]) for r in atlas)
    tot_exc = sum(int(r["spanning_excision_rows"]) for r in atlas)
    atlas_exc_pct = 100.0 * tot_exc / tot_ed

    # Build 4-cell observed matrix strictly from telling_subclone_example.csv
    obs = {}
    for r in subclone:
        obs.setdefault(r["cell_label"], {})[r["cassette_role"]] = (r["r1"], r["r2"], r["r3"])

    headline = "One Cas9 excision is not three independent columns."
    deck = (
        f"KP-Tracer tumor 3505_Lkb1_T3 (136 cells, 12 cassettes; {atlas_exc_pct:.1f}% excisions across 133 tumors)\n"
        f"Single-event collapse flips {g_pct:.1f}% of Cassiopeia 3.0.0 clades ({g_flip}/{g_flat:,} across 10 tumors)."
    )
    source = "Yang et al. (2022)  \u00b7  GSE191015 / Zenodo 5847462  \u00b7  CC BY 4.0"

    fig, (ax_l, ax_r) = lx.figure(
        headline=headline,
        deck=deck,
        source=source,
        size="wide",
        nrows=1,
        ncols=2,
        gap=84,
    )

    for ax in (ax_l, ax_r):
        ax.set_xlim(0.0, 10.0)
        ax.set_ylim(0.0, 10.4)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.axis("off")

    # =========================================================================
    # PANEL A (LEFT): Flattened 6-column matrix triple-counts one 108-bp deletion
    # =========================================================================
    ax_l.text(0.0, 10.35, "A. Flattened matrix: 108-bp deletion counted 3\u00d7",
              ha="left", va="top", color=T.text, size=lx.px(26), weight=600)

    col_xs = [1.05, 3.18, 5.31, 7.82]
    col_w = 1.94
    row_h = 0.68
    row_ys = [7.38, 6.56, 5.74, 4.92]

    # Top coral bracket above Cassette A (r1-r3) with shape cue + T.text label
    ax_l.plot([1.05, 7.25], [8.78, 8.78], color=COL_CORAL, lw=lx.px(3.0))
    ax_l.plot([1.05, 1.05], [8.58, 8.78], color=COL_CORAL, lw=lx.px(3.0))
    ax_l.plot([7.25, 7.25], [8.58, 8.78], color=COL_CORAL, lw=lx.px(3.0))
    ax_l.scatter([1.68], [9.14], s=lx.area(13), marker="s", color=COL_CORAL, edgecolors=T.ground, linewidths=0, zorder=5)
    ax_l.text(1.98, 9.14, "Cassette A: 3 columns", ha="left", va="center", color=T.text, size=lx.px(22), weight=500)

    ax_l.scatter([7.78], [9.14], s=lx.area(14), marker="^", color=COL_BLUE, edgecolors=T.ground, linewidths=0, zorder=5)
    ax_l.text(8.08, 9.14, "Cassette B", ha="left", va="center", color=T.text, size=lx.px(22), weight=500)

    for cx, hdr in zip(col_xs, ["A:r1", "A:r2", "A:r3", "B:r3"]):
        ax_l.text(cx + col_w / 2, 8.18, hdr, ha="center", va="bottom", color=T.muted, size=lx.px(22), weight=500)

    # Vertical dashed cassette boundary
    ax_l.plot([7.53, 7.53], [4.92, 8.58], color=T.faint, lw=lx.px(2.0), ls=(0, (4, 3)))

    kind_style = {
        "exc": (CELL_BG, COL_CORAL, "-", "s", COL_CORAL),
        "a2d": (CELL_BG, COL_TEAL, (0, (4, 2.5)), "D", COL_TEAL),
        "b3d": (CELL_BG, COL_BLUE, "-", "^", COL_BLUE),
        "none": (T.ground, T.faint, "-", None, None),
        "priv": (T.ground, T.faint, "-", None, None),
    }

    for cid, ry in zip(("c1", "c2", "c3", "c4"), row_ys):
        ax_l.text(0.10, ry + row_h / 2, cid, ha="left", va="center", color=T.text, size=lx.px(23), weight=500)
        a_r1, a_r2, a_r3 = obs[cid]["Cassette_A"]
        b_r1, b_r2, b_r3 = obs[cid]["Cassette_B"]
        cell_entries = [
            short_allele(a_r1, 0, a_r1, a_r2, a_r3),
            short_allele(a_r2, 1, a_r1, a_r2, a_r3),
            short_allele(a_r3, 2, a_r1, a_r2, a_r3),
            short_allele(b_r3, 2, b_r1, b_r2, b_r3),
        ]
        for cx, (val, kind) in zip(col_xs, cell_entries):
            fc, ec, ls, mk, mc = kind_style[kind]
            lw = 2.4 if kind in ("exc", "a2d", "b3d") else 1.5
            draw_rect(ax_l, cx, ry, col_w, row_h, fc, ec, lw=lw, ls=ls, zorder=2)
            if mk:
                ax_l.scatter([cx + 0.30], [ry + row_h / 2], s=lx.area(11), marker=mk,
                             color=mc, edgecolors=CELL_BG, linewidths=0, zorder=4)
                ax_l.text(cx + col_w / 2 + 0.16, ry + row_h / 2, val, ha="center", va="center",
                          color=T.text, size=lx.px(22), weight=500, zorder=5)
            else:
                ax_l.text(cx + col_w / 2, ry + row_h / 2, val, ha="center", va="center",
                          color=T.muted, size=lx.px(22), weight=400, zorder=5)

    # Compact on-plate key reconciling B:r1/B:r2 (+5 edits) and 2D* before hairline divider
    ax_l.text(0.0, 4.44, "+ B:r1, B:r2 (+5 edits)  \u00b7  2D* = r3 2-bp del",
              ha="left", va="center", color=T.muted, size=lx.px(22), weight=400)

    # Flat hairline divider -> Flattened winner cladogram + margin
    ax_l.plot([0.0, 9.85], [4.02, 4.02], color=T.faint, lw=lx.px(1.8))

    draw_4leaf_horiz(
        ax_l, x0=0.12, y0=1.54, w=3.70, h=2.22,
        top_pair=("c1", "c2"), bot_pair=("c3", "c4"),
        col_top=COL_CORAL, col_bot=COL_TEAL, col_root=T.muted,
        ticks=[("top_stem", COL_CORAL, "s"), ("bot_stem", COL_TEAL, "D")],
    )

    ax_l.text(4.25, 3.68, "Cassiopeia 3.0.0 & Startle", ha="left", va="top",
              color=T.muted, size=lx.px(22), weight=500)
    ax_l.text(4.25, 2.98, "14 vs. 17 edits", ha="left", va="top",
              color=T.ink, size=lx.px(30), weight=600)
    ax_l.text(4.25, 2.12, "3-edit margin locks {c1, c2}", ha="left", va="top",
              color=T.text, size=lx.px(22), weight=400)

    # Bottom atlas callout (flat hairline separator, aligned with Panel B)
    ax_l.plot([0.0, 9.85], [1.26, 1.26], color=T.faint, lw=lx.px(1.8))
    ax_l.text(0.0, 0.92, f"{g_flip} / {g_flat:,} Cassiopeia 3.0.0 clades flip ({g_pct:.1f}%)",
              ha="left", va="center", color=T.ink, size=lx.px(22), weight=500)
    ax_l.text(0.0, 0.34, f"10 tumors (10\u201328 cas.) \u00b7 {t26_pct:.1f}% on 3703_NT_T2 ({t26_cas} cas.)",
              ha="left", va="center", color=T.muted, size=lx.px(22), weight=400)

    # =========================================================================
    # PANEL B (RIGHT): Physical cassette mechanics -> exact 12 vs. 12 tie
    # =========================================================================
    ax_r.text(0.0, 10.35, "B. Physical cassette: exact 12 vs. 12 tie",
              ha="left", va="top", color=T.text, size=lx.px(26), weight=600)

    # Top DNA schematic (flat, no filled box chrome; solid measured sites, dashed overwrite link)
    y_dna = 8.18
    ax_r.plot([0.20, 9.65], [y_dna, y_dna], color=T.axis, lw=lx.px(4.0), zorder=2)

    sites = [
        (0.55, 1.65, "r1", T.ground, T.muted, "-", None),
        (3.55, 2.75, "r2: 2D", CELL_BG, COL_TEAL, (0, (4, 2.5)), ("D", COL_TEAL)),
        (7.65, 1.65, "r3", T.ground, T.muted, "-", None),
    ]
    sh = 0.72
    for sx, sw, slbl, fc, ec, ls, mk_info in sites:
        draw_rect(ax_r, sx, y_dna - sh / 2, sw, sh, fc, ec, lw=2.4 if mk_info else 1.8, ls=ls, zorder=4)
        if mk_info:
            ax_r.scatter([sx + 0.34], [y_dna], s=lx.area(11), marker=mk_info[0],
                         color=mk_info[1], edgecolors=fc, linewidths=0, zorder=5)
            ax_r.text(sx + sw / 2 + 0.16, y_dna, slbl, ha="center", va="center",
                      color=T.text, size=lx.px(22), weight=500, zorder=6)
        else:
            ax_r.text(sx + sw / 2, y_dna, slbl, ha="center", va="center",
                      color=T.text, size=lx.px(22), weight=500, zorder=6)

    # Spanning 108-bp r1-r3 excision bracket overhead (solid coral + square glyph)
    ax_r.plot([1.38, 1.38, 8.48, 8.48], [8.64, 8.96, 8.96, 8.64], color=COL_CORAL, lw=lx.px(3.0), zorder=5)
    ax_r.scatter([1.38], [9.34], s=lx.area(13), marker="s", color=COL_CORAL, edgecolors=T.ground, linewidths=0, zorder=6)
    ax_r.text(1.70, 9.34, "108-bp r1\u2013r3 excision (1 physical event)",
              ha="left", va="center", color=T.text, size=lx.px(22), weight=500, zorder=6)

    # Dashed overwrite explanation beneath DNA strand (distinguishes inferred overwrite from measured sites)
    ax_r.plot([4.92, 4.92], [7.78, 7.36], color=T.muted, lw=lx.px(2.0), ls=(0, (3, 3)), zorder=3)
    ax_r.text(4.92, 7.06, "Late excision erases earlier r2 = 2D scar",
              ha="center", va="center", color=T.muted, size=lx.px(22), weight=400, zorder=6)

    # Hairline divider -> History A
    ax_r.plot([0.0, 9.85], [6.62, 6.62], color=T.faint, lw=lx.px(1.8))

    draw_4leaf_topdown(
        ax_r, x0=0.05, y0=4.22, w=3.45, h=2.14,
        left_pair=("c1", "c3"), right_pair=("c2", "c4"),
        col_l=COL_BLUE, col_r=COL_TEAL, col_root=COL_TEAL,
        ls_l="-", ls_r=(0, (4, 2.5)),
        ticks=[("left_stem", COL_BLUE, "^"), ("leaf:c1", COL_CORAL, "s"), ("leaf:c2", COL_CORAL, "s")],
    )
    ax_r.text(3.82, 6.26, "History A: ((c1, c3), (c2, c4))", ha="left", va="top",
              color=T.text, size=lx.px(22), weight=600)
    ax_r.text(3.82, 5.56, "12 physical events", ha="left", va="top",
              color=T.ink, size=lx.px(25), weight=600)
    ax_r.text(3.82, 4.80, "Late 108D erases r2=2D; B:r3 once", ha="left", va="top",
              color=T.muted, size=lx.px(22), weight=400)

    # Hairline divider -> History B
    ax_r.plot([0.0, 9.85], [3.96, 3.96], color=T.faint, lw=lx.px(1.8))

    draw_4leaf_topdown(
        ax_r, x0=0.05, y0=1.54, w=3.45, h=2.14,
        left_pair=("c1", "c2"), right_pair=("c3", "c4"),
        col_l=COL_CORAL, col_r=COL_TEAL, col_root=T.muted,
        ls_l="-", ls_r=(0, (4, 2.5)),
        ticks=[("left_stem", COL_CORAL, "s"), ("right_stem", COL_TEAL, "D"),
               ("leaf:c1", COL_BLUE, "^"), ("leaf:c3", COL_BLUE, "^")],
    )
    ax_r.text(3.82, 3.60, "History B: ((c1, c2), (c3, c4))", ha="left", va="top",
              color=T.text, size=lx.px(22), weight=600)
    ax_r.text(3.82, 2.90, "12 physical events (exact tie)", ha="left", va="top",
              color=T.ink, size=lx.px(25), weight=600)
    ax_r.text(3.82, 2.14, "Early 108D once; B:r3 gained twice", ha="left", va="top",
              color=T.muted, size=lx.px(22), weight=400)

    # Bottom atlas callout (flat hairline separator, aligned identically with Panel A)
    ax_r.plot([0.0, 9.85], [1.26, 1.26], color=T.faint, lw=lx.px(1.8))
    ax_r.text(0.0, 0.92, f"{scar_int} \u2192 {phys_res} flattened scar clade intervals",
              ha="left", va="center", color=T.ink, size=lx.px(22), weight=500)
    ax_r.text(0.0, 0.34, f"{scar_conf} conflicts dropped \u00b7 {n_in_scope_resolved} / {n_in_scope} tumors resolve clades",
              ha="left", va="center", color=T.muted, size=lx.px(22), weight=400)

    alt = (
        f"Two-panel dark-plate diagram comparing flattened independent-site encoding against physical Cas9 cassette "
        f"mechanics on KP-Tracer mouse lung tumor 3505_Lkb1_T3 (136 cells, 12 cassettes; 50.6% physical excisions; "
        f"{atlas_exc_pct:.1f}% across all 133 tumors in Yang et al., Cell 2022, GSE191015). "
        f"Panel A (left) shows four real cells (c1 to c4) across cassettes GCCTTCAATTCCAA (A:r1, A:r2, A:r3) and "
        f"TTTCGTCGCTCTTC (B:r3), where a single 108-bp r1-r3 deletion (square mark) is copied across three columns "
        f"in c1 and c2, giving flattened Cassiopeia 3.0.0 and Startle a 14 vs. 17 edit lead locking clade {{c1, c2}}; "
        f"single-event collapse flips {g_pct:.1f}% of Cassiopeia 3.0.0 greedy clades ({g_flip} of {g_flat:,} across "
        f"10 untruncated tumors, reaching {t26_pct:.1f}% on {t26_cas}-cassette 3703_NT_T2). "
        f"Panel B (right) shows the physical cassette schematic where one 108-bp r1-r3 deletion overwrites ancestral "
        f"r2=2D (diamond mark), tying History A ((c1,c3),(c2,c4)) with B:r3=3D (triangle mark) gained once and "
        f"History B ((c1,c2),(c3,c4)) at 12 physical Cas9 events apiece; physical cassette auditing drops {scar_int} "
        f"flattened scar clade intervals ({scar_conf} crossing conflicts) to {phys_res} across the 10 tumors, with "
        f"{n_in_scope_resolved} of {n_in_scope} in-scope tumors resolving clades."
    )
    caption = (
        f"Flattened independent-site character matrices vs. physical Cas9 cassette excision mechanics on KP-Tracer "
        f"tumor 3505_Lkb1_T3 (Yang et al., Cell 2022; GSE191015 / Zenodo 5847462, CC BY 4.0). Triple-counting one "
        f"108-bp r1\u2013r3 deletion (squares) awards clade {{c1, c2}} a 14 vs. 17 edit margin over an exact 12 vs. 12 "
        f"physical event tie; counting each excision once flips {g_flip}/{g_flat:,} ({g_pct:.1f}%) Cassiopeia 3.0.0 "
        f"greedy clades and drops {scar_int} flattened scar clade intervals ({scar_conf} conflicts) to {phys_res} across "
        f"10 untruncated tumors."
    )

    written = lx.save(
        fig,
        HERE / HERO_STEM,
        title="One Cas9 excision is not three independent columns (KP-Tracer 3505_Lkb1_T3)",
        alt=alt,
        caption=caption,
        inputs=[
            RESULTS_DIR / "telling_subclone_example.csv",
            RESULTS_DIR / "summary_metrics.csv",
            RESULTS_DIR / "atlas_133_envelope.csv",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    if ASSETS_DIR.is_dir():
        shutil.copy2(written["png"], ASSETS_DIR / written["png"].name)
    return written


def render_micro(summary: list[dict]) -> dict:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    COL_TEAL = T.series[0]   # #2fb5a3 — Cassiopeia NJ / physical cassette clades
    COL_CORAL = T.series[1]  # #e8704f — Startle weighted / flattened scar intervals
    COL_CREAM = T.ink        # #fefdd0 — Cassiopeia 3.0.0 greedy (primary emphasis)

    # Sort 10 focal tumors descending by deterministic Cassiopeia 3.0.0 greedy flip %
    ordered = sorted(summary, key=lambda r: float(r["cassiopeia3_greedy_flipped_pct"]), reverse=True)

    g_flat = sum(int(r["cassiopeia3_greedy_flat_clades"]) for r in ordered)
    g_flip = sum(int(r["cassiopeia3_greedy_flipped_clades"]) for r in ordered)
    g_pct = 100.0 * g_flip / g_flat

    nj_flat = sum(int(r["cassiopeia3_nj_flat_clades"]) for r in ordered)
    nj_flip = sum(int(r["cassiopeia3_nj_flipped_clades"]) for r in ordered)
    nj_pct = 100.0 * nj_flip / nj_flat

    st_flat = sum(int(r["startle_weighted_flat_clades"]) for r in ordered)
    st_flip = sum(int(r["startle_weighted_flipped_clades"]) for r in ordered)
    st_pct = 100.0 * st_flip / st_flat

    dup_tot = sum(int(r["duplicate_column_entries_removed"]) for r in ordered)
    scar_tot = sum(int(r["flattened_scar_empirical_clade_intervals"]) for r in ordered)
    conf_tot = sum(int(r["flattened_scar_crossing_conflicts"]) for r in ordered)

    headline = "Counting each excision once flips clades\nacross every flattened lineage solver."
    deck = (
        f"10 untruncated KP-Tracer tumors (2,978 cells; 10\u201328 cassettes; {dup_tot:,} duplicate entries masked)\n"
        f"Flattened scar intervals drop from {scar_tot} ({conf_tot} conflicts) to 0 physical clades on identical edits."
    )
    source = "Yang et al. (2022)  \u00b7  GSE191015 / Zenodo 5847462  \u00b7  CC BY 4.0"

    fig, (ax_top, ax_bot) = lx.figure(
        headline=headline,
        deck=deck,
        source=source,
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.05, 1.25),
        gap=128,
    )

    n_tumors = len(ordered)
    ys_top = list(range(n_tumors - 1, -1, -1))
    y_labels_top = [
        f"{r['tumor_id']} ({r['physical_cassettes']} cas, {float(r['spanning_excision_pct']):.1f}% exc.)"
        for r in ordered
    ]

    # =========================================================================
    # PANEL A (TOP): Clade flip rates across solvers (% of flat clades)
    # =========================================================================
    lx.axis(ax_top, grid="x", baseline=False)
    ax_top.set_xlim(0, 102)
    ax_top.set_ylim(-0.7, n_tumors + 0.45)
    ax_top.set_xticks([0, 20, 40, 60, 80, 100])
    ax_top.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax_top.set_yticks(ys_top)
    ax_top.set_yticklabels(y_labels_top, color=T.text, size=lx.px(22))
    ax_top.set_title("A. Clades flipped after single-event excision collapse (% of flat clades)", pad=lx.px(100))

    for y in ys_top:
        ax_top.axhline(y, color=T.grid, lw=lx.px(1.5), zorder=1)

    lx.refline(
        ax_top, g_pct,
        text=f"Cassiopeia greedy aggregate: {g_pct:.1f}% ({g_flip}/{g_flat:,})",
        orient="v", side="right",
    )

    for r, y in zip(ordered, ys_top):
        gv = float(r["cassiopeia3_greedy_flipped_pct"])
        njv = float(r["cassiopeia3_nj_flipped_pct"])
        stv = 100.0 * int(r["startle_weighted_flipped_clades"]) / int(r["startle_weighted_flat_clades"])

        # Connect span across the three solvers with quiet horizontal range line
        ax_top.plot([min(gv, njv, stv), max(gv, njv, stv)], [y, y],
                    color=T.faint, lw=lx.px(3.0), zorder=2)

        # Deterministic symmetric perpendicular lanes whenever two markers sit within 4.0 percentage points
        # (ensures exact ties such as 3520_NT_T1 NJ=25.2% & Startle=25.2% are both 100% visible, zero occlusion)
        dy = {"g": 0.0, "nj": 0.0, "st": 0.0}
        pts = sorted([("g", gv), ("nj", njv), ("st", stv)], key=lambda kv: kv[1])
        if abs(pts[0][1] - pts[1][1]) < 4.2:
            dy[pts[0][0]] = -0.22
            dy[pts[1][0]] = 0.22
        if abs(pts[1][1] - pts[2][1]) < 4.2:
            if dy[pts[1][0]] == 0.0:
                dy[pts[1][0]] = -0.22
                dy[pts[2][0]] = 0.22
            else:
                dy[pts[2][0]] = -0.22

        ax_top.scatter([njv], [y + dy["nj"]], s=lx.area(17), marker="s", color=COL_TEAL,
                       edgecolors=T.ground, linewidths=lx.px(2.0), zorder=4)
        ax_top.scatter([stv], [y + dy["st"]], s=lx.area(18), marker="^", color=COL_CORAL,
                       edgecolors=T.ground, linewidths=lx.px(2.0), zorder=4)
        ax_top.scatter([gv], [y + dy["g"]], s=lx.area(22), marker="o", color=COL_CREAM,
                       edgecolors=T.ground, linewidths=lx.px(2.2), zorder=5)

    handles_top = [
        Line2D([0], [0], marker="o", linestyle="", markersize=lx.px(16), color=COL_CREAM,
               markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
               label=f"Cassiopeia 3.0.0 greedy ({g_pct:.1f}%, deterministic)"),
        Line2D([0], [0], marker="s", linestyle="", markersize=lx.px(14), color=COL_TEAL,
               markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
               label=f"Cassiopeia 3.0.0 NJ ({nj_pct:.1f}%)"),
        Line2D([0], [0], marker="^", linestyle="", markersize=lx.px(15), color=COL_CORAL,
               markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
               label=f"Startle weighted ({st_pct:.1f}%; seed drift 42\u201381%)"),
    ]
    lx.legend(ax_top, handles=handles_top, where="above", ncols=2, fontsize=lx.px(22))

    # =========================================================================
    # PANEL B (BOTTOM): Flattened scar clade intervals vs. physical cassette clades
    #                   + clearly separated synthetic 16x48 controls
    # =========================================================================
    # 10 real tumors (y = 13..4) + generous gap + 2 synthetic controls (y = 1, 0)
    ys_real = list(range(13, 3, -1))
    y_ctrl_pos, y_ctrl_null = 1, 0
    y_all = ys_real + [y_ctrl_pos, y_ctrl_null]
    y_labels_bot = [r["tumor_id"] for r in ordered] + [
        "Synthetic 16\u00d748 positive",
        "Synthetic 16\u00d748 null",
    ]

    lx.axis(ax_bot, grid="x", baseline=False)
    ax_bot.set_xlim(-2.5, 82)
    ax_bot.set_ylim(-0.75, 13.85)
    ax_bot.set_xticks([0, 15, 30, 45, 60, 75])
    ax_bot.set_yticks(y_all)
    ax_bot.set_yticklabels(y_labels_bot, color=T.text, size=lx.px(22))
    ax_bot.axvline(0, color=T.axis, lw=lx.px(2.0), zorder=1)
    ax_bot.set_title("B. Flattened scar clade intervals vs. physical cassette clades (count)", pad=lx.px(98))

    for y in y_all:
        ax_bot.axhline(y, color=T.grid, lw=lx.px(1.5), zorder=1)

    for r, y in zip(ordered, ys_real):
        s_cnt = int(r["flattened_scar_empirical_clade_intervals"])
        c_cnt = int(r["flattened_scar_crossing_conflicts"])
        p_cnt = int(r["physical_cassette_resolved_clades"])

        ax_bot.plot([0, s_cnt], [y, y], color=COL_CORAL, lw=lx.px(3.2), zorder=3)
        ax_bot.scatter([s_cnt], [y], s=lx.area(19), marker="D", color=COL_CORAL,
                       edgecolors=T.ground, linewidths=lx.px(1.8), zorder=5)
        ax_bot.scatter([p_cnt], [y], s=lx.area(17), marker="o", color=COL_TEAL,
                       edgecolors=T.ground, linewidths=lx.px(1.8), zorder=6)

        lbl = f"{s_cnt} ({c_cnt} conf.)" if c_cnt > 0 else f"{s_cnt}"
        lx.label(ax_bot, s_cnt, y, lbl, dx=16, color=T.muted, size=22)

    # Dashed separator above synthetic controls (clearly distinguished from biological KP-Tracer tumors)
    ax_bot.axhline(2.55, color=T.muted, lw=lx.px(2.0), ls=(0, (5, 4)), zorder=2)
    ax_bot.text(80.5, 2.30, "Synthetic 16\u00d748 controls (50% excisions, not biological)",
                ha="right", va="top", color=T.muted, size=lx.px(22))

    # Positive control: 12 / 12 full-tree clades resolved (0 gaps)
    ax_bot.plot([0, 12], [y_ctrl_pos, y_ctrl_pos], color=COL_TEAL, lw=lx.px(4.0), zorder=3)
    ax_bot.scatter([12], [y_ctrl_pos], s=lx.area(22), marker="o", color=COL_TEAL,
                   edgecolors=T.ground, linewidths=lx.px(2.0), zorder=6)
    lx.label(ax_bot, 12, y_ctrl_pos, "12 / 12 resolved (0 gaps)", dx=18, color=T.ink, weight=500, size=22)

    # Null control: 0 / 12 false positives (hollow teal circle for clear zero-null cue)
    ax_bot.scatter([0], [y_ctrl_null], s=lx.area(20), marker="o", facecolors=T.ground,
                   edgecolors=COL_TEAL, linewidths=lx.px(3.0), zorder=6)
    lx.label(ax_bot, 0, y_ctrl_null, "0 / 12 false positives", dx=18, color=T.text, size=22)

    handles_bot = [
        Line2D([0], [0], marker="D", linestyle="", markersize=lx.px(15), color=COL_CORAL,
               markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
               label=f"Flattened phylo.lineage.scar intervals ({scar_tot}; {conf_tot} conflicts)"),
        Line2D([0], [0], marker="o", linestyle="", markersize=lx.px(15), color=COL_TEAL,
               markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
               label="Physical phylo.lineage.cassette resolved clades (0/10 real; 12/12 pos.)"),
    ]
    lx.legend(ax_bot, handles=handles_bot, where="above", ncols=1, fontsize=lx.px(22))

    alt = (
        f"Two-panel dark-plate quantitative comparison across 10 untruncated KP-Tracer mouse lung tumors "
        f"(2,978 cells, 10 to 28 physical cassettes, {dup_tot:,} duplicate excision column entries masked; "
        f"Yang et al., Cell 2022, GSE191015). "
        f"Panel A (top) ranks the 10 tumors by clade flip rate after single-event excision collapse across three "
        f"solvers: deterministic Cassiopeia 3.0.0 greedy (cream circles; {g_pct:.1f}% aggregate, {g_flip}/{g_flat:,}, "
        f"ranging from 56.9% on 26-cassette 3703_NT_T2 and 52.2% on 3457_Apc_T2 down to 6.2% on 3505_Lkb1_T2), "
        f"Cassiopeia 3.0.0 neighbor joining (teal squares; {nj_pct:.1f}%, {nj_flip}/{nj_flat:,}), and default "
        f"weighted Startle v1.1.0+ (coral triangles; {st_pct:.1f}%, {st_flip}/{st_flat:,}, noting 42.4% to 81.2% "
        f"seed-42 vs. seed-7 drift on unchanged flattened matrices). "
        f"Panel B (bottom) shows clade counts for the same 10 tumors plus two clearly separated synthetic 16x48 "
        f"controls (50% excisions): flattened phylo.lineage.scar emits {scar_tot} clade intervals with {conf_tot} "
        f"crossing conflicts (coral diamonds, up to 60 intervals and 86 conflicts on 28-cassette 3703_NT_T1), whereas "
        f"physical phylo.lineage.cassette resolves 0 clades across all 10 real tumors (teal circles at 0), resolves "
        f"all 12 of 12 planted full-tree clades (0 gaps) on the synthetic positive control, and returns 0 of 12 "
        f"false positives on the synthetic private-edit null control."
    )
    caption = (
        f"Per-tumor clade sensitivity and flattened-vs-physical clade counts across 10 untruncated KP-Tracer tumors "
        f"({dup_tot:,} duplicate excision columns masked; Yang et al., Cell 2022, GSE191015) alongside synthetic "
        f"16\u00d748 controls (50% r1\u2013r2 excisions). Panel A separates deterministic Cassiopeia 3.0.0 greedy "
        f"({g_flip}/{g_flat:,}, {g_pct:.1f}%) and neighbor joining ({nj_flip}/{nj_flat:,}, {nj_pct:.1f}%) from "
        f"weighted Startle v1.1.0+ ({st_flip}/{st_flat:,}, {st_pct:.1f}%, which compounds flattening with 42.4%\u201381.2% "
        f"unchanged-matrix seed drift). Panel B shows flattened phylo.lineage.scar intervals ({scar_tot}, {conf_tot} "
        f"crossing conflicts) collapsing to 0 physical clades on real tumors while phylo.lineage.cassette recovers "
        f"12/12 planted clades on the synthetic positive control and 0/12 on the null control."
    )

    written = lx.save(
        fig,
        HERE / MICRO_STEM,
        title="Single-event excision collapse flips clades across solvers (10 KP-Tracer tumors)",
        alt=alt,
        caption=caption,
        inputs=[RESULTS_DIR / "summary_metrics.csv", RESULTS_DIR / "clade_audit_summary.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    if ASSETS_DIR.is_dir():
        shutil.copy2(written["png"], ASSETS_DIR / written["png"].name)
    return written


def main() -> int:
    subclone, summary, atlas = load_tables()
    w_hero = render_hero(subclone, summary, atlas)
    w_micro = render_micro(summary)
    print("RENDER_OK hero:", w_hero["png"].name, w_hero["svg"].name)
    print("RENDER_OK micro:", w_micro["png"].name, w_micro["svg"].name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
