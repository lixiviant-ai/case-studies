#!/usr/bin/env python3
"""Render Lixiviant dark-plate figures for the SEQC2 HCC1395 purity-ploidy study.

Reads all plotted values, intervals, ratios, percentages, read counts, purity
bands, and alt-text figures directly from ../results/*.csv and
../data/hcc1395_showcase_summary.json. Enforces lixfig strict auditing
(audit == []), symmetric 72 px left/right text margins (72.0 <= min_x and
max_x <= 1527.0 px on 1600 px canvases), secondary non-color encodings, and
deterministic PNG, path-outlined SVG, JSON manifest, and figures/README.md outputs.
"""
from __future__ import annotations

import csv
import json
import shutil
from fractions import Fraction
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.text import Text

import lixfig as lx

HERE = Path(__file__).resolve().parent
COMP_DIR = HERE.parent
RES_DIR = COMP_DIR / "results"
DATA_DIR = COMP_DIR / "data"


def load_csv(name: str) -> list[dict[str, str]]:
    with (RES_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def parse_range(raw: str) -> tuple[float, float]:
    lo_s, hi_s = raw.split("-")
    return float(lo_s), float(hi_s)


def check_margins(fig, min_allowed_x0: float = 72.0, max_allowed_x1: float = 1527.0) -> tuple[float, float]:
    """Measure every visible text artist on the rendered canvas and enforce 72 px margins."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    unused = set()
    for ax in fig.axes:
        for axis_ in (ax.xaxis, ax.yaxis):
            low, high = sorted(axis_.get_view_interval())
            pad = (high - low) * 1e-9
            for tick in axis_.get_major_ticks() + axis_.get_minor_ticks():
                if not low - pad <= tick.get_loc() <= high + pad:
                    unused.update((id(tick.label1), id(tick.label2)))
    min_x0 = float("inf")
    max_x1 = 0.0
    left_offenders: list[tuple[float, str]] = []
    right_offenders: list[tuple[float, str]] = []
    for text in fig.findobj(Text):
        s = text.get_text().strip()
        if not s or not text.get_visible() or id(text) in unused:
            continue
        box = text.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        if box.x0 < min_x0:
            min_x0 = box.x0
        if box.x1 > max_x1:
            max_x1 = box.x1
        if box.x0 < min_allowed_x0:
            left_offenders.append((box.x0, s.replace("\n", " ")[:48]))
        if box.x1 > max_allowed_x1:
            right_offenders.append((box.x1, s.replace("\n", " ")[:48]))
    if left_offenders:
        detail = "; ".join(f"{x:.1f}px '{txt}'" for x, txt in left_offenders)
        raise RuntimeError(f"Left-margin breach (< {min_allowed_x0:.1f}px): {detail}")
    if right_offenders:
        detail = "; ".join(f"{x:.1f}px '{txt}'" for x, txt in right_offenders)
        raise RuntimeError(f"Right-margin overflow (> {max_allowed_x1:.1f}px): {detail}")
    return min_x0, max_x1


def make_plate_canvas(size_key: str, headline: str, deck: str, source: str):
    """Create a canonical Lixiviant dark-plate canvas with exact 72 px left/right margins."""
    width, height = lx.SIZES[size_key]
    fig = plt.figure(figsize=(width / lx.DPI, height / lx.DPI), dpi=lx.DPI)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / width
    right_edge = (width - lx.MARGIN - 1) / width
    y_top = height - lx.TOP
    head = fig.text(
        left,
        y_top / height,
        headline,
        ha="left",
        va="top",
        family=lx.SERIF,
        weight=400,
        size=lx.px(lx.TYPE.headline),
        linespacing=1.12,
        color=lx.T.text,
    )
    y_top = head.get_window_extent(renderer).y0
    sub = fig.text(
        left,
        (y_top - 18) / height,
        deck,
        ha="left",
        va="top",
        size=lx.px(lx.TYPE.deck),
        linespacing=1.32,
        color=lx.T.muted,
    )
    y_top = sub.get_window_extent(renderer).y0
    fig.add_artist(
        plt.Line2D([left, right_edge], [lx.FOOT_RULE / height] * 2, color=lx.T.faint, linewidth=lx.px(2))
    )
    fig.text(left, lx.FOOT_TEXT / height, source, ha="left", va="center", size=lx.px(lx.TYPE.note), color=lx.T.muted)
    fig.text(
        right_edge,
        lx.FOOT_TEXT / height,
        "lixiviant.ai",
        ha="right",
        va="center",
        size=lx.px(lx.TYPE.note),
        weight=500,
        color=lx.T.text,
    )
    top_px = y_top - 32
    bot_px = lx.FOOT_RULE + 34
    fig.lx = type("LxMeta", (), {"width": width, "height": height, "theme": lx.T.name})()
    return fig, width, height, left, right_edge, top_px, bot_px


def render_hero(dil_rows: list[dict[str, str]], cna_rows: list[dict[str, str]], pc_rows: list[dict[str, str]], showcase: dict) -> tuple[str, str, tuple[float, float]]:
    T = lx.T
    psi = float(showcase["karyotype_reference"]["consensus_autosomal_ploidy"])
    karyo_rng = showcase["karyotype_reference"]["diploid_relative_ploidy_range"]
    span_mb = float(showcase["sampling_grid"]["total_span_mb"])

    dil_order = ["100pct", "75pct", "50pct", "20pct", "10pct", "5pct"]
    by_dc = {(r["dilution_label"], r["caller"]): r for r in dil_rows}
    cna_map = {r["audit_id"]: r for r in cna_rows}
    pc_map = {(r["dilution_label"], r["density_model"], r["caller_a"], r["caller_b"]): r for r in pc_rows}
    tp53_rec = next(r for r in showcase["focal_driver_pyclone_ccf"] if r["gene"] == "TP53")

    r20_pc = pc_map[("20pct", "beta-binomial", "PURPLE", "ASCAT")]
    r10_pc = pc_map[("10pct", "beta-binomial", "PURPLE", "ASCAT")]
    r50_pc = pc_map[("50pct", "beta-binomial", "PURPLE", "ASCAT")]

    flip20_n = int(r20_pc["clonal_090_flip_count"])
    flip20_tot = int(r20_pc["matched_snv_count"])
    flip20_pct = float(r20_pc["clonal_090_flip_pct"])
    flip10_n = int(r10_pc["clonal_090_flip_count"])
    flip10_tot = int(r10_pc["matched_snv_count"])
    flip10_pct = float(r10_pc["clonal_090_flip_pct"])
    flip50_n = int(r50_pc["clonal_090_flip_count"])
    flip50_tot = int(r50_pc["matched_snv_count"])
    flip50_pct = float(r50_pc["clonal_090_flip_pct"])

    ascat20 = by_dc[("20pct", "ASCAT")]
    purple20 = by_dc[("20pct", "PURPLE")]
    facets20 = by_dc[("20pct", "FACETS")]
    purple10 = by_dc[("10pct", "PURPLE")]
    ascat10 = by_dc[("10pct", "ASCAT")]
    facets10 = by_dc[("10pct", "FACETS")]
    ascat5 = by_dc[("5pct", "ASCAT")]
    purple5 = by_dc[("5pct", "PURPLE")]

    cell100_pct = float(by_dc[("100pct", "PURPLE")]["expected_cellular_purity_psi305"]) * 100.0
    cell75_pct = float(by_dc[("75pct", "PURPLE")]["expected_cellular_purity_psi305"]) * 100.0
    cell50_pct = float(by_dc[("50pct", "PURPLE")]["expected_cellular_purity_psi305"]) * 100.0
    cell20_pct = float(ascat20["expected_cellular_purity_psi305"]) * 100.0
    cell10_pct = float(purple10["expected_cellular_purity_psi305"]) * 100.0
    cell5_pct = float(purple5["expected_cellular_purity_psi305"]) * 100.0

    headline = (
        f"At 20% tumor DNA, purity-ploidy callers split on WGD\n"
        f"and flip {flip20_n} of {flip20_tot} PyClone-VI clonal calls."
    )
    deck = (
        f"SEQC2 HCC1395/HCC1395BL 30X WGS physical titration ({span_mb:.2f} Mb grid)  ·  "
        f"{len(dil_order)} dilutions  ·  ploidy {psi:.2f}"
    )
    source = "Fang et al. (2021)  ·  Masood et al. (2024)  ·  NCBI SEQC2 HCC1395 30X WGS  ·  Public Domain"

    fig, width, height, left, right_edge, top_px, bot_px = make_plate_canvas("wide", headline, deck, source)

    # Exact pixel bounds inside 72..1527 px
    gs_a = GridSpec(
        1, 1, figure=fig,
        left=136 / width, right=850 / width,
        bottom=(bot_px + 68) / height, top=(top_px - 108) / height,
    )
    gs_b = GridSpec(
        1, 1, figure=fig,
        left=1112 / width, right=1520 / width,
        bottom=(bot_px + 68) / height, top=(top_px - 108) / height,
    )
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_b = fig.add_subplot(gs_b[0, 0])

    # ---------- PANEL A: Purity & WGD across 6 physical dilutions ----------
    lx.axis(ax_a, grid="y", baseline=False)
    xs = list(range(len(dil_order)))
    exp_y = [float(by_dc[(d, "PURPLE")]["expected_cellular_purity_psi305"]) for d in dil_order]
    karyo_lo = [parse_range(by_dc[(d, "PURPLE")]["expected_cellular_purity_karyo_range"])[0] for d in dil_order]
    karyo_hi = [parse_range(by_dc[(d, "PURPLE")]["expected_cellular_purity_karyo_range"])[1] for d in dil_order]

    # Solid y=0.0 baseline separating numeric purity [0.0, 1.0] from dedicated NA missingness lane below
    na_lane_y = -0.095
    ax_a.axhline(0.0, color=T.axis, linewidth=lx.px(2.0), zorder=2)

    ax_a.fill_between(xs, karyo_lo, karyo_hi, color=T.faint, alpha=0.45, zorder=1)
    ax_a.plot(xs, exp_y, color=T.muted, linestyle=(0, (5, 4)), linewidth=lx.px(2.5), zorder=2)

    offsets = {"ASCAT": -0.17, "PURPLE": 0.0, "FACETS": 0.17}
    styles = {
        "PURPLE": dict(color=T.series[0], marker="o", ls="-"),
        "FACETS": dict(color=T.series[1], marker="s", ls="-."),
        "ASCAT": dict(color=T.series[2], marker="^", ls=(0, (2, 2))),
    }

    # Plot PURPLE candidate purity range bars (dashed vertical intervals with horizontal end-ticks, NO midpoint mark)
    cap_half = 0.065
    for i, d in enumerate(dil_order):
        r = by_dc[(d, "PURPLE")]
        cand = r["candidate_purity_range"]
        if "-" in cand:
            lo, hi = parse_range(cand)
            x_c = i + offsets["PURPLE"]
            ax_a.plot([x_c, x_c], [lo, hi], color=T.series[0], linestyle=(0, (4, 3)), linewidth=lx.px(2.5), zorder=3)
            ax_a.plot([x_c - cap_half, x_c + cap_half], [lo, lo], color=T.series[0], linewidth=lx.px(2.5), zorder=3)
            ax_a.plot([x_c - cap_half, x_c + cap_half], [hi, hi], color=T.series[0], linewidth=lx.px(2.5), zorder=3)

    # Plot caller trajectories (breaking line across missing NA values; NA sits in dedicated lane below y=0.0)
    for caller in ("ASCAT", "FACETS", "PURPLE"):
        st = styles[caller]
        dx = offsets[caller]
        seg_x, seg_y = [], []
        for i, d in enumerate(dil_order):
            r = by_dc[(d, caller)]
            val = r["estimated_purity"]
            if val == "NA":
                if len(seg_x) >= 2:
                    ax_a.plot(seg_x, seg_y, color=st["color"], linestyle=st["ls"], linewidth=lx.px(3.5), zorder=4)
                seg_x, seg_y = [], []
                ax_a.plot(
                    [i + dx], [na_lane_y], marker="x", markersize=lx.px(15),
                    markeredgewidth=lx.px(3.2), markeredgecolor=st["color"], linestyle="", zorder=6,
                )
            else:
                yv = float(val)
                seg_x.append(i + dx)
                seg_y.append(yv)
                wgd = r["wgd_called"] == "yes"
                fc = st["color"] if wgd else T.ground
                ec = T.ground if wgd else st["color"]
                lw = lx.px(2.5) if wgd else lx.px(3.5)
                ax_a.scatter(
                    [i + dx], [yv], s=lx.area(20), marker=st["marker"],
                    facecolors=fc, edgecolors=ec, linewidths=lw, zorder=6,
                )
        if len(seg_x) >= 2:
            ax_a.plot(seg_x, seg_y, color=st["color"], linestyle=st["ls"], linewidth=lx.px(3.5), zorder=4)

    # Direct high-signal callouts (all dynamically derived from CSV)
    ascat20_pur = float(ascat20["estimated_purity"])
    ascat20_pl = float(ascat20["estimated_ploidy"])
    ascat10_pur = float(ascat10["estimated_purity"])
    ascat10_pl = float(ascat10["estimated_ploidy"])
    ascat5_pl = float(ascat5["estimated_ploidy"])
    purple10_pur = float(purple10["estimated_purity"])
    purple10_pl = float(purple10["estimated_ploidy"])
    facets20_pur = float(facets20["estimated_purity"])
    facets10_pl = float(facets10["estimated_ploidy"])

    ax_a.plot([2.60, 2.75], [0.96, 0.995], color=T.muted, linewidth=lx.px(2), zorder=5)
    ax_a.text(
        2.56, 0.94,
        f"ASCAT 20%: {ascat20_pur:.2f} purity,\nploidy {ascat20_pl:.2f} (WGD lost)",
        ha="right", va="center",
        color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15),
        zorder=7,
    )
    # Clarify ASCAT 10% and 5% filled triangles represent grid ploidy jumps (4.79 / 4.73), NOT true WGD recovery
    ax_a.text(
        4.86, 0.88,
        f"10-5%: ploidy {ascat10_pl:.2f}/{ascat5_pl:.2f}",
        ha="right", va="center",
        color=T.muted, weight=400, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
        zorder=7,
    )
    # Angled elbow leader to PURPLE 10% hollow circle left rim, cleanly clearing FACETS 0.28, 0.27 cap, and x=4.0 shaft
    ax_a.plot([3.80, 3.80, 3.90], [0.51, 0.16, 0.155], color=T.muted, linewidth=lx.px(2), zorder=5)
    ax_a.text(
        4.84, 0.63,
        f"PURPLE 10%: ploidy {purple10_pl:.2f}\n(WGD lost); FACETS NA",
        ha="right", va="center",
        color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15),
        zorder=7,
    )
    ax_a.plot([3 + offsets["FACETS"], 3 + offsets["FACETS"]], [facets20_pur + 0.045, 0.365], color=T.muted, linewidth=lx.px(1.8), zorder=5)
    ax_a.text(
        3.56, 0.415,
        f"FACETS {facets20_pur:.2f}",
        ha="right", va="center",
        color=T.muted, weight=400, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
        zorder=7,
    )

    x_labels = [
        f"{int(round(float(by_dc[(d, 'PURPLE')]['dna_mass_fraction']) * 100))}%\n"
        f"({float(by_dc[(d, 'PURPLE')]['expected_cellular_purity_psi305']) * 100:.1f}%)"
        for d in dil_order
    ]
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(x_labels, color=T.muted, size=lx.px(22))
    ax_a.set_xlim(-0.48, 5.48)
    ax_a.set_ylim(-0.17, 1.11)
    ax_a.set_yticks([na_lane_y, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.set_yticklabels(["NA", "0.0", "0.2", "0.4", "0.6", "0.8", "1.0"], color=T.muted, size=lx.px(22))
    # Suppress horizontal gridline on NA lane so NA reads as an out-of-range missingness band below 0.0
    ax_a.yaxis.get_gridlines()[0].set_visible(False)
    ax_a.set_xlabel(f"Tumor DNA mass % (expected cellular purity, ploidy {psi:.2f})", color=T.muted, size=lx.px(22), labelpad=lx.px(10))

    fig.text(
        72.0 / width, (top_px + 6) / height,
        "A  Estimated cellular purity and WGD call across dilutions",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )
    leg_handles_a = [
        Line2D([0], [0], color=T.series[0], marker="o", markersize=lx.px(11), linewidth=lx.px(3), markeredgecolor=T.ground, label="PURPLE 4.4 (dashed=range)"),
        Line2D([0], [0], color=T.series[1], marker="s", markersize=lx.px(10), linewidth=lx.px(3), linestyle="-.", markeredgecolor=T.ground, label="FACETS 0.6.2"),
        Line2D([0], [0], color=T.series[2], marker="^", markersize=lx.px(11), linewidth=lx.px(3), linestyle=(0, (2, 2)), markeredgecolor=T.ground, label="ASCAT 3.2.0"),
        Line2D([0], [0], color=T.muted, linestyle=(0, (5, 4)), linewidth=lx.px(2.5), label="Expected"),
        Line2D([0], [0], color="none", marker="o", markersize=lx.px(10), markerfacecolor=T.ground, markeredgecolor=T.text, markeredgewidth=lx.px(3), label="Hollow = WGD-"),
        Line2D([0], [0], color="none", marker="x", markersize=lx.px(11), markeredgecolor=T.series[1], markeredgewidth=lx.px(3), label="x = FACETS NA"),
    ]
    fig.legend(
        handles=leg_handles_a, loc="upper left", bbox_to_anchor=(72.0 / width, (top_px - 30) / height),
        ncols=3, frameon=False, fontsize=lx.px(22), labelcolor=T.muted,
        handlelength=1.25, handletextpad=0.35, columnspacing=0.9,
    )

    # ---------- PANEL B: Downstream multiplicity aliasing & PyClone-VI flips ----------
    lx.axis(ax_b, grid="x", baseline=False)
    ax_b.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=2)

    b_spec = [
        ("100% pure (PURPLE)", float(cna_map["cna_100pct_purple_band"]["multiplicity_aliased_pct"]),
         int(cna_map["cna_100pct_purple_band"]["multiplicity_aliased_count"]),
         int(cna_map["cna_100pct_purple_band"]["audited_snv_count"]), T.context, None),
        ("50% narrow band", float(cna_map["cna_50pct_purple_point"]["multiplicity_aliased_pct"]),
         int(cna_map["cna_50pct_purple_point"]["multiplicity_aliased_count"]),
         int(cna_map["cna_50pct_purple_point"]["audited_snv_count"]), T.series[0], None),
        ("50% PURPLE range", float(cna_map["cna_50pct_purple_cand_range"]["multiplicity_aliased_pct"]),
         int(cna_map["cna_50pct_purple_cand_range"]["multiplicity_aliased_count"]),
         int(cna_map["cna_50pct_purple_cand_range"]["audited_snv_count"]), T.series[0], None),
        ("20% PURPLE range", float(cna_map["cna_20pct_purple_cand_range"]["multiplicity_aliased_pct"]),
         int(cna_map["cna_20pct_purple_cand_range"]["multiplicity_aliased_count"]),
         int(cna_map["cna_20pct_purple_cand_range"]["audited_snv_count"]), T.series[0], None),
        ("20% cross-caller", float(cna_map["cna_20pct_cross_caller_band"]["multiplicity_aliased_pct"]),
         int(cna_map["cna_20pct_cross_caller_band"]["multiplicity_aliased_count"]),
         int(cna_map["cna_20pct_cross_caller_band"]["audited_snv_count"]), T.ink, None),
        ("50% PyClone-VI", flip50_pct, flip50_n, flip50_tot, T.series[1], "///"),
        ("20% PyClone-VI", flip20_pct, flip20_n, flip20_tot, T.series[1], "///"),
        ("10% PyClone-VI", flip10_pct, flip10_n, flip10_tot, T.series[1], "///"),
    ]

    ys_b = [8.2, 7.1, 6.0, 4.9, 3.8, 2.1, 1.0, -0.1]
    ax_b.axhline(2.95, color=T.faint, linewidth=lx.px(1.5), zorder=1)

    for yv, (lbl, pct, num, den, col, ht) in zip(ys_b, b_spec):
        bar_w = pct if pct > 0 else 0.0
        if bar_w > 0:
            ax_b.barh(
                yv, bar_w, height=0.68, color=col, hatch=ht,
                edgecolor=T.ground if ht else "none", linewidth=lx.px(1.5) if ht else 0, zorder=3,
            )
        txt = f"{pct:.1f}% ({num}/{den})"
        is_emph = (pct >= 99.9)
        ax_b.annotate(
            txt, xy=(bar_w, yv), xytext=(lx.px(10), 0), textcoords="offset points",
            ha="left", va="center", color=T.text if is_emph else T.muted,
            weight=500 if is_emph else 400, size=lx.px(22), zorder=5,
        )

    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([x[0] for x in b_spec], color=T.text, size=lx.px(22))
    ax_b.set_xlim(0, 210)
    ax_b.set_xticks([0, 50, 100])
    ax_b.set_xticklabels(["0", "50", "100"], color=T.muted, size=lx.px(22))
    ax_b.set_ylim(-0.85, 8.95)
    ax_b.set_xlabel("Share of audited SNVs (%)", color=T.muted, size=lx.px(22), labelpad=lx.px(10))

    fig.text(
        925 / width, (top_px + 6) / height,
        "B  CNA aliasing and PyClone-VI clonal flips",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )
    leg_handles_b = [
        mpatches.Patch(facecolor=T.series[0], edgecolor="none", label="CNA multiplicity aliased"),
        mpatches.Patch(facecolor=T.series[1], edgecolor=T.ground, hatch="///", label="PyClone-VI flip (vs ASCAT)"),
    ]
    fig.legend(
        handles=leg_handles_b, loc="upper left", bbox_to_anchor=(925 / width, (top_px - 30) / height),
        ncols=1, frameon=False, fontsize=lx.px(22), labelcolor=T.muted,
        handlelength=1.2, handletextpad=0.5,
    )

    min_x, max_x = check_margins(fig, 72.0, 1527.0)

    cna100_r = cna_map["cna_100pct_purple_band"]
    cna50_pt_r = cna_map["cna_50pct_purple_point"]
    cna50_rng_r = cna_map["cna_50pct_purple_cand_range"]
    cna20_rng_r = cna_map["cna_20pct_purple_cand_range"]
    cna20_cc_r = cna_map["cna_20pct_cross_caller_band"]

    tp53_p = float(tp53_rec["ccf_20pct_PURPLE_bb"])
    tp53_a = float(tp53_rec["ccf_20pct_ASCAT_bb"])
    p20_pl = float(purple20["estimated_ploidy"])
    p20_pur = float(purple20["estimated_purity"])
    f20_pl = float(facets20["estimated_ploidy"])

    alt = (
        f"Two-panel dark figure of purity-ploidy divergence and downstream clonal flips across six real 30X SEQC2 "
        f"HCC1395/HCC1395BL physical dilutions (100%, 75%, 50%, 20%, 10%, and 5% tumor DNA mass, corresponding to "
        f"{cell100_pct:.1f}%, {cell75_pct:.1f}%, {cell50_pct:.1f}%, {cell20_pct:.1f}%, {cell10_pct:.1f}%, and "
        f"{cell5_pct:.1f}% expected cellular purity for consensus ploidy {psi:.2f}). "
        f"Panel A plots estimated cellular purity and whole-genome duplication (WGD) status for PURPLE 4.4 (teal circles "
        f"with dashed candidate-purity intervals), FACETS 0.6.2 (coral squares with NA crosses placed in a separate lane "
        f"below zero), and ASCAT 3.2.0 (blue triangles), where filled symbols denote WGD called and hollow symbols denote "
        f"WGD lost. At 100%, 75%, and 50% DNA mass, all three callers track expected cellular purity with WGD intact. "
        f"At 20% DNA mass ({cell20_pct:.1f}% cellular), ASCAT jumps to {ascat20_pur:.2f} purity and {ascat20_pl:.2f} ploidy "
        f"with WGD lost, FACETS inflates to {facets20_pur:.2f} purity and {f20_pl:.2f} ploidy, and PURPLE estimates "
        f"{p20_pur:.2f} purity and {p20_pl:.2f} ploidy across candidate range {purple20['candidate_purity_range']}. "
        f"At 10% DNA mass ({cell10_pct:.1f}% cellular), PURPLE loses WGD at {purple10_pur:.2f} purity and "
        f"{purple10_pl:.2f} ploidy, FACETS returns NA diploid {facets10_pl:.2f}, and ASCAT jumps to {ascat10_pur:.2f} "
        f"purity and {ascat10_pl:.2f} ploidy ({ascat5_pl:.2f} at 5% DNA) on the {span_mb:.2f} Mb grid. "
        f"Panel B shows horizontal bars for audited SNV multiplicity aliasing from variant.analyze_tumor_cna and downstream "
        f"PyClone-VI 0.2.0 clonal flips (CCF >= 0.90, PURPLE versus ASCAT, hatched coral). Multiplicity aliasing rises from "
        f"{float(cna100_r['multiplicity_aliased_pct']):.1f}% ({cna100_r['multiplicity_aliased_count']} of "
        f"{cna100_r['audited_snv_count']}) at 100% pure and {float(cna50_pt_r['multiplicity_aliased_pct']):.1f}% "
        f"({cna50_pt_r['multiplicity_aliased_count']} of {cna50_pt_r['audited_snv_count']}) on the narrow 50% band to "
        f"{float(cna50_rng_r['multiplicity_aliased_pct']):.1f}% ({cna50_rng_r['multiplicity_aliased_count']} of "
        f"{cna50_rng_r['audited_snv_count']}) on PURPLE's 50% candidate range, "
        f"{float(cna20_rng_r['multiplicity_aliased_pct']):.1f}% ({cna20_rng_r['multiplicity_aliased_count']} of "
        f"{cna20_rng_r['audited_snv_count']}) on PURPLE's 20% candidate range, and "
        f"{float(cna20_cc_r['multiplicity_aliased_pct']):.1f}% ({cna20_cc_r['multiplicity_aliased_count']} of "
        f"{cna20_cc_r['audited_snv_count']}) across the 20% cross-caller band. "
        f"PyClone-VI clonal flips jump from {flip50_pct:.1f}% ({flip50_n} of {flip50_tot}) at 50% DNA to "
        f"{flip20_pct:.1f}% ({flip20_n} of {flip20_tot}) at 20% DNA (flipping TP53 p.R175H from CCF {tp53_p:.3f} to "
        f"{tp53_a:.3f}) and {flip10_pct:.1f}% ({flip10_n} of {flip10_tot}) at 10% DNA."
    )
    caption = (
        f"Purity-ploidy collapse and downstream clonal-fraction flips across the real 30X SEQC2 HCC1395/HCC1395BL titration "
        f"({span_mb:.2f} Mb uniform grid, consensus ploidy {psi:.2f}). Panel A compares PURPLE 4.4 (circles, dashed candidate "
        f"ranges), FACETS 0.6.2 (squares, NA crosses placed in a separate lane below zero at 10% and 5%), and ASCAT 3.2.0 "
        f"(triangles, annotated with grid ploidy {ascat10_pl:.2f}/{ascat5_pl:.2f} at 10% and 5% DNA) against expected cellular "
        f"purity (dashed line with shaded karyotype range {karyo_rng[0]:.2f}-{karyo_rng[1]:.2f}); filled marks indicate WGD "
        f"called and hollow marks indicate WGD lost. Panel B contrasts live variant.analyze_tumor_cna multiplicity-aliased "
        f"SNV shares (solid bars, n = {cna100_r['audited_snv_count']}) with downstream PyClone-VI 0.2.0 clonal flips between "
        f"PURPLE and ASCAT inputs (hatched bars, CCF >= 0.90; {flip50_n}/{flip50_tot} at 50%, {flip20_n}/{flip20_tot} at 20%, "
        f"{flip10_n}/{flip10_tot} at 10% under both beta-binomial and binomial densities)."
    )

    stem = HERE / "hcc1395-purity-ploidy-dilution-hero"
    lx.save(
        fig, stem,
        title="SEQC2 HCC1395 purity-ploidy dilution cliff and clonal flips",
        alt=alt, caption=caption,
        inputs=[
            RES_DIR / "dilution_purity_ploidy_comparison.csv",
            RES_DIR / "tumor_cna_audit_summary.csv",
            RES_DIR / "pyclone_ccf_flips.csv",
            DATA_DIR / "hcc1395_showcase_summary.json",
        ],
        strict=True,
    )
    plt.close(fig)
    return alt, caption, (min_x, max_x)


def render_square(long_rows: list[dict[str, str]], assay_rows: list[dict[str, str]], showcase: dict) -> tuple[str, str, tuple[float, float]]:
    T = lx.T
    long_map = {r["analysis_id"]: r for r in long_rows}
    assay_map = {r["design_id"]: r for r in assay_rows}
    alias = showcase["exact_bulk_alias_showcase"]
    exps = {e["id"]: e for e in alias["explanations"]}

    headline = (
        "Bulk short reads cannot break purity-ploidy ties;\n"
        "orthogonal anchoring excludes false contraction."
    )
    deck = (
        "SEQC2 HCC1395 30X paired dilutions (50% to 20%)  ·  "
        "idealized monoclonal model  ·  assay design"
    )
    source = "Fang et al. (2021)  ·  NCBI SEQC2 HCC1395 30X WGS & idealized karyotype model  ·  Public Domain"

    fig, width, height, left, right_edge, top_px, bot_px = make_plate_canvas("square", headline, deck, source)

    gs_a = GridSpec(
        1, 1, figure=fig,
        left=545 / width, right=1520 / width,
        bottom=770 / height, top=(top_px - 88) / height,
    )
    gs_b = GridSpec(
        1, 1, figure=fig,
        left=155 / width, right=740 / width,
        bottom=(bot_px + 75) / height, top=605 / height,
    )
    gs_c = GridSpec(
        1, 1, figure=fig,
        left=1040 / width, right=1520 / width,
        bottom=(bot_px + 75) / height, top=605 / height,
    )
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_b = fig.add_subplot(gs_b[0, 0])
    ax_c = fig.add_subplot(gs_c[0, 0])

    # ---------- PANEL A: Longitudinal delta CCF interval bounds (all labels dynamically read from CSV) ----------
    lx.axis(ax_a, grid="x", baseline=True)
    null_c = long_map["pccf_null_100pct_tp53_control"]
    pool20_un = long_map["pccf_unanchored_CN20_LOH_4locus_pool"]
    pool20_an = long_map["pccf_anchored_CN20_LOH_4locus_pool"]
    brca_an = long_map["pccf_anchored_BRCA2_COSM"]
    apc_an = long_map["pccf_anchored_APC_trunk"]
    notch_an = long_map["pccf_anchored_NOTCH1_sSNV"]
    tp53_un = long_map["pccf_unanchored_TP53_pR175H"]
    tp53_an = long_map["pccf_anchored_TP53_pR175H"]
    pool30_an = long_map["pccf_anchored_CN30_LOH_2locus_pool"]

    null_obs = null_c["observed_alt_over_dp"].split(" -> ")[0]
    pool20_obs = pool20_an["observed_alt_over_dp"]
    brca_obs = brca_an["observed_alt_over_dp"]
    apc_obs = apc_an["observed_alt_over_dp"]
    notch_obs = notch_an["observed_alt_over_dp"]
    tp53_obs = tp53_an["observed_alt_over_dp"]
    pool30_obs = pool30_an["observed_alt_over_dp"]
    un_bands = pool20_un["purity_bands"]

    pair_specs = [
        (f"TP53 self-control (100%, {null_obs})", None, "pccf_null_100pct_tp53_control"),
        (f"Pooled 4 {pool20_an['copy_number_state']} LOH ({pool20_obs})", "pccf_unanchored_CN20_LOH_4locus_pool", "pccf_anchored_CN20_LOH_4locus_pool"),
        (f"BRCA2 {brca_an['copy_number_state']} ({brca_obs})", "pccf_unanchored_BRCA2_COSM", "pccf_anchored_BRCA2_COSM"),
        (f"APC {apc_an['copy_number_state']} ({apc_obs})", "pccf_unanchored_APC_trunk", "pccf_anchored_APC_trunk"),
        (f"NOTCH1 {notch_an['copy_number_state']} ({notch_obs})", "pccf_unanchored_NOTCH1_sSNV", "pccf_anchored_NOTCH1_sSNV"),
        (f"TP53 p.R175H {tp53_an['copy_number_state']} ({tp53_obs})", "pccf_unanchored_TP53_pR175H", "pccf_anchored_TP53_pR175H"),
        (f"Pooled 2 {pool30_an['copy_number_state']} LOH ({pool30_obs})", "pccf_unanchored_CN30_LOH_2locus_pool", "pccf_anchored_CN30_LOH_2locus_pool"),
    ]

    ys_a = list(range(len(pair_specs) - 1, -1, -1))
    ax_a.set_ylim(-0.68, len(pair_specs) - 0.15)
    ax_a.set_xlim(-1.04, 1.62)

    ax_a.axvline(0.0, color=T.muted, linewidth=lx.px(2.0), linestyle="-", zorder=2)
    ax_a.axvline(-0.50, color=T.series[1], linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_a.annotate(
        "-50% cutoff", xy=(-0.50, len(pair_specs) - 0.15), xytext=(lx.px(-8), lx.px(-6)),
        textcoords="offset points", ha="right", va="top", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
    )
    ax_a.annotate(
        "Zero change", xy=(0.0, len(pair_specs) - 0.15), xytext=(lx.px(8), lx.px(-6)),
        textcoords="offset points", ha="left", va="top", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
    )

    tick_h = 0.085
    for yv, (lbl, un_id, an_id) in zip(ys_a, pair_specs):
        an = long_map[an_id]
        an_lo, an_hi = float(an["min_delta_ccf"]), float(an["max_delta_ccf"])
        excludes = an["allows_50pct_contraction"] == "no"
        if un_id is None:
            ax_a.plot([an_lo, an_hi], [yv, yv], color=T.context, linewidth=lx.px(4.5), zorder=4)
            ax_a.plot([an_lo, an_lo], [yv - tick_h, yv + tick_h], color=T.context, linewidth=lx.px(3.5), zorder=4)
            ax_a.plot([an_hi, an_hi], [yv - tick_h, yv + tick_h], color=T.context, linewidth=lx.px(3.5), zorder=4)
            status_txt = f"Null [{an_lo:+.3f}, {an_hi:+.3f}]"
            status_col = T.muted
        else:
            un = long_map[un_id]
            un_lo, un_hi = float(un["min_delta_ccf"]), float(un["max_delta_ccf"])
            y_un = yv + 0.17
            y_an = yv - 0.17
            ax_a.plot([un_lo, un_hi], [y_un, y_un], color=T.series[2], linestyle=(0, (4, 3)), linewidth=lx.px(3.5), zorder=3)
            ax_a.plot([un_lo, un_lo], [y_un - tick_h, y_un + tick_h], color=T.series[2], linewidth=lx.px(3.0), zorder=3)
            ax_a.plot([un_hi, un_hi], [y_un - tick_h, y_un + tick_h], color=T.series[2], linewidth=lx.px(3.0), zorder=3)
            an_col = T.ink if excludes else T.series[1]
            ax_a.plot([an_lo, an_hi], [y_an, y_an], color=an_col, linestyle="-", linewidth=lx.px(4.5), zorder=5)
            ax_a.plot([an_lo, an_lo], [y_an - tick_h, y_an + tick_h], color=an_col, linewidth=lx.px(3.5), zorder=5)
            ax_a.plot([an_hi, an_hi], [y_an - tick_h, y_an + tick_h], color=an_col, linewidth=lx.px(3.5), zorder=5)
            status_txt = f"Excludes -50% (min {an_lo:+.3f})" if excludes else f"Allows -50% (min {an_lo:+.3f})"
            status_col = T.text if excludes else T.muted

        ax_a.text(
            0.80, yv, status_txt, ha="left", va="center",
            color=status_col, weight=500 if (un_id and excludes) else 400, size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
            zorder=6,
        )

    ax_a.set_yticks(ys_a)
    ax_a.set_yticklabels([x[0] for x in pair_specs], color=T.text, size=lx.px(22))
    ax_a.set_xticks([-1.0, -0.5, 0.0, 0.5])
    ax_a.set_xticklabels(["-1.0", "-0.5", "0.0", "+0.5"], color=T.muted, size=lx.px(22))
    ax_a.set_xlabel("Compatible delta CCF interval (20% minus 50% dilution; no midpoint mark)", color=T.muted, size=lx.px(22), labelpad=lx.px(8))

    fig.text(
        72.0 / width, (top_px + 6) / height,
        "A  Longitudinal delta CCF bounds (real 30X SEQC2 50% to 20% dilutions)",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )
    leg_a = [
        Line2D([0], [0], color=T.series[2], linestyle=(0, (4, 3)), linewidth=lx.px(3.5), label=f"Unanchored cross-caller ({un_bands})"),
        Line2D([0], [0], color=T.ink, linestyle="-", linewidth=lx.px(4.5), label="Anchored, excludes -50%"),
        Line2D([0], [0], color=T.series[1], linestyle="-", linewidth=lx.px(4.5), label="Anchored, still allows -50%"),
    ]
    fig.legend(
        handles=leg_a, loc="upper left", bbox_to_anchor=(72.0 / width, (top_px - 32) / height),
        ncols=3, frameon=False, fontsize=lx.px(22), labelcolor=T.muted,
        handlelength=1.4, handletextpad=0.4, columnspacing=1.1,
    )

    # ---------- PANEL B: Idealized monoclonal bulk-mixture alias geometry ----------
    lx.axis(ax_b, grid="both", baseline=True)
    exp_defs = [
        ("Explanation_A_clonal_wgd_dominant", "A: Clonal WGD", T.series[0], "o", (18, -6), "left"),
        ("Explanation_B_pre_wgd_2x_purity_minority", "B: Pre-WGD", T.series[1], "^", (-8, 34), "right"),
        ("Explanation_C_hybrid_wgd_parent_max_share", "C: WGD-parent", T.ink, "s", (-4, 30), "center"),
        ("Explanation_D_subclonal_wgd_min_share", "D: Subclonal WGD", T.series[2], "D", (-18, 12), "right"),
    ]
    pts = {}
    for eid, short_name, col, mk, (dx_p, dy_p), ha_p in exp_defs:
        rec = exps[eid]
        pur = float(Fraction(rec["purities"][2]))
        shr = float(Fraction(rec["brca2_tumor_share_low"])) * 100.0
        pts[eid] = (pur, shr)
        ax_b.scatter([pur], [shr], s=lx.area(24), marker=mk, facecolors=col, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
        ax_b.annotate(
            f"{short_name}\n({pur:.2f}, {shr:.2f}%)",
            xy=(pur, shr), xytext=(lx.px(dx_p), lx.px(dy_p)), textcoords="offset points",
            ha=ha_p, va="center", color=T.text, weight=500 if col == T.ink else 400, size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
            zorder=6,
        )

    pur_lo = pts["Explanation_A_clonal_wgd_dominant"][0]
    pur_hi = pts["Explanation_B_pre_wgd_2x_purity_minority"][0]
    pur_ratio = pur_hi / pur_lo
    shr_lo = pts["Explanation_D_subclonal_wgd_min_share"][1]
    shr_hi = pts["Explanation_C_hybrid_wgd_parent_max_share"][1]
    shr_ratio = shr_hi / shr_lo

    y_br = 15.0
    ax_b.plot([pur_lo, pur_hi], [y_br, y_br], color=T.muted, linestyle=(0, (4, 3)), linewidth=lx.px(2.5), zorder=3)
    ax_b.plot([pur_lo, pur_lo], [y_br - 2.0, y_br + 2.0], color=T.muted, linewidth=lx.px(2.5), zorder=3)
    ax_b.plot([pur_hi, pur_hi], [y_br - 2.0, y_br + 2.0], color=T.muted, linewidth=lx.px(2.5), zorder=3)
    ax_b.text(
        0.5 * (pur_lo + pur_hi), y_br + 3.2, f"{pur_ratio:.2f}x purity ({pur_lo:.2f} to {pur_hi:.2f})",
        ha="center", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
    )

    x_br = 0.106
    ax_b.plot([x_br, x_br], [shr_lo, shr_hi], color=T.muted, linestyle=(0, (4, 3)), linewidth=lx.px(2.5), zorder=3)
    ax_b.plot([x_br - 0.005, x_br + 0.005], [shr_lo, shr_lo], color=T.muted, linewidth=lx.px(2.5), zorder=3)
    ax_b.plot([x_br - 0.005, x_br + 0.005], [shr_hi, shr_hi], color=T.muted, linewidth=lx.px(2.5), zorder=3)
    ax_b.text(
        x_br + 0.007, 0.5 * (shr_lo + shr_hi) - 10.0, f"{shr_ratio:.2f}x\nshare\nswing",
        ha="left", va="center", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12),
    )

    ax_b.set_xlim(0.085, 0.305)
    ax_b.set_ylim(8, 102)
    ax_b.set_xticks([0.12, 0.16, 0.20, 0.24, 0.28])
    ax_b.set_xticklabels(["0.12", "0.16", "0.20", "0.24", "0.28"], color=T.muted, size=lx.px(22))
    ax_b.set_yticks([20, 40, 60, 80, 100])
    ax_b.set_yticklabels(["20%", "40%", "60%", "80%", "100%"], color=T.muted, size=lx.px(22))
    ax_b.set_xlabel("Low-sample cellular purity (idealized 14% tier)", color=T.muted, size=lx.px(22), labelpad=lx.px(8))

    fig.text(
        72.0 / width, 668 / height,
        "B  Idealized monoclonal aliases (identical BAF & VAF)",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )
    fig.text(
        72.0 / width, 632 / height,
        f"BRCA2 share (%) vs purity  ·  {len(exp_defs)} canonical of {alias['compatible_explanation_count_with_baf_and_phased']} strict models",
        ha="left", va="top", size=lx.px(22), color=T.muted,
    )

    # ---------- PANEL C: Assay minimax error rate & cost ----------
    lx.axis(ax_c, grid="x", baseline=False)
    ax_c.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=2)

    sr3 = assay_map["noisy_short_read_3x_rep"]
    lr3 = assay_map["noisy_longread_3x_rep"]
    f1 = assay_map["noisy_fish_1x_rep"]
    f3 = assay_map["noisy_fish_3x_rep"]
    det_both = assay_map["assay_orthogonal_menu_wgd_and_mult"]
    det_wgd = assay_map["assay_orthogonal_menu_wgd_only"]
    det_post = assay_map["assay_post_fish_brca2_mult_only"]

    c_spec = [
        (f"3x 120X short-read\n(cost {sr3['minimum_cost_units']})", float(sr3["minimax_error_rate"]) * 100.0, T.series[1], "///", f"{float(sr3['minimax_error_rate'])*100:.1f}% (tie)"),
        (f"3x long-read (85%)\n(cost {lr3['minimum_cost_units']})", float(lr3["minimax_error_rate"]) * 100.0, T.series[2], None, f"{float(lr3['minimax_error_rate'])*100:.2f}%"),
        (f"1x FISH ploidy (95%)\n(cost {f1['minimum_cost_units']})", float(f1["minimax_error_rate"]) * 100.0, T.series[0], None, f"{float(f1['minimax_error_rate'])*100:.2f}%"),
        (f"3x FISH ploidy (95%)\n(cost {f3['minimum_cost_units']})", float(f3["minimax_error_rate"]) * 100.0, T.ink, None, f"{float(f3['minimax_error_rate'])*100:.3f}%"),
    ]
    ys_c = [3.0, 2.0, 1.0, 0.0]
    for yv, (lbl, err_pct, col, ht, val_lbl) in zip(ys_c, c_spec):
        ax_c.barh(
            yv, err_pct, height=0.58, color=col, hatch=ht,
            edgecolor=T.ground if ht else "none", linewidth=lx.px(1.5) if ht else 0, zorder=3,
        )
        is_emph = (col in (T.ink, T.series[1]))
        ax_c.annotate(
            val_lbl, xy=(err_pct, yv), xytext=(lx.px(10), 0), textcoords="offset points",
            ha="left", va="center", color=T.text if is_emph else T.muted,
            weight=500 if is_emph else 400, size=lx.px(22), zorder=5,
        )

    det_cost_fish = int(det_wgd["minimum_cost_units"])
    det_cost_lr = int(det_post["minimum_cost_units"])
    det_cost_tot = int(det_both["minimum_cost_units"])
    ax_c.text(
        22.0, 0.92,
        f"Deterministic menu:\nFISH ({det_cost_fish}) + long-read ({det_cost_lr}) = {det_cost_tot}\nvs scDNA (5); short-read\nonly unresolvable",
        ha="left", va="center", color=T.muted, size=lx.px(22), linespacing=1.25,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.22),
        zorder=6,
    )

    ax_c.set_yticks(ys_c)
    ax_c.set_yticklabels([x[0] for x in c_spec], color=T.text, size=lx.px(22))
    ax_c.set_xlim(0, 74)
    ax_c.set_xticks([0, 10, 25, 50])
    ax_c.set_xticklabels(["0", "10", "25", "50%"], color=T.muted, size=lx.px(22))
    ax_c.set_ylim(-0.62, 3.62)
    ax_c.set_xlabel("Minimax error rate (%) on 20% WGD alias", color=T.muted, size=lx.px(22), labelpad=lx.px(8))

    fig.text(
        825 / width, 668 / height,
        "C  Assay minimax risk (illustrative menu)",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )
    fig.text(
        825 / width, 632 / height,
        "variant.design_distinguishing_assay · cost & error",
        ha="left", va="top", size=lx.px(22), color=T.muted,
    )

    min_x, max_x = check_margins(fig, 72.0, 1527.0)

    un_bands_prose = un_bands.replace(" -> ", " to ")
    pool20_obs_prose = pool20_obs.replace(" -> ", " to ")
    tp53_obs_prose = tp53_obs.replace(" -> ", " to ")
    pool30_obs_prose = pool30_obs.replace(" -> ", " to ")

    alt = (
        f"Three-panel dark square figure showing longitudinal delta CCF bounds on real 30X SEQC2 HCC1395 dilutions, "
        f"idealized monoclonal bulk-mixture aliases, and distinguishing assay minimax error rates. "
        f"Panel A plots compatible min-to-max delta CCF intervals (without midpoint markers) across 50% to 20% SEQC2 "
        f"dilutions for unanchored cross-caller purity envelopes (dashed blue, {un_bands_prose}) versus orthogonally "
        f"anchored purity bands (solid cream when excluding a -50% contraction, solid coral when still crossing -50%). "
        f"The 100% pure TP53 self-control ({null_obs} reads) spans {float(null_c['min_delta_ccf']):+.4f} to "
        f"{float(null_c['max_delta_ccf']):+.4f}. On the deduplicated homogeneous {pool20_an['copy_number_state']} "
        f"four-locus clonal LOH pool ({pool20_obs_prose} reads across two APC loci, FGFR1, and FAT1), the unanchored "
        f"bound spans {float(pool20_un['min_delta_ccf']):+.4f} to {float(pool20_un['max_delta_ccf']):+.4f} (allowing "
        f"false -50% contraction), while orthogonal anchoring tightens it to {float(pool20_an['min_delta_ccf']):+.4f} "
        f"to {float(pool20_an['max_delta_ccf']):+.4f} and excludes -50%. Anchoring also excludes -50% on BRCA2 "
        f"(min {float(brca_an['min_delta_ccf']):+.4f}), APC (min {float(apc_an['min_delta_ccf']):+.4f}), and NOTCH1 "
        f"(min {float(notch_an['min_delta_ccf']):+.4f}), whereas single-locus 30X TP53 p.R175H ({tp53_obs_prose} reads, "
        f"unanchored {float(tp53_un['min_delta_ccf']):+.4f} to {float(tp53_un['max_delta_ccf']):+.4f}, anchored "
        f"{float(tp53_an['min_delta_ccf']):+.4f} to {float(tp53_an['max_delta_ccf']):+.4f}) and the two-locus "
        f"{pool30_an['copy_number_state']} LOH pool ({pool30_obs_prose} reads, anchored min "
        f"{float(pool30_an['min_delta_ccf']):+.4f}) still allow -50% at 30X depth. "
        f"Panel B plots {len(exp_defs)} canonical strict monoclonal shared-trunk explanations (out of "
        f"{alias['compatible_explanation_count_with_baf_and_phased']} matching identical depth, BAF, and phasing in an "
        f"idealized three-sample HCC1395-anchored model): low-sample cellular purity shifts {pur_ratio:.2f}x from "
        f"{pur_lo:.2f} (Explanation A clonal WGD, BRCA2 share {pts['Explanation_A_clonal_wgd_dominant'][1]:.2f}%) to "
        f"{pur_hi:.2f} (Explanation B pre-WGD, BRCA2 share {pts['Explanation_B_pre_wgd_2x_purity_minority'][1]:.2f}%), "
        f"and BRCA2 tumor share swings {shr_ratio:.2f}x from {shr_lo:.2f}% (Explanation D subclonal WGD) to "
        f"{shr_hi:.2f}% (Explanation C WGD-parent). "
        f"Panel C compares illustrative noisy-channel minimax error rates from variant.design_distinguishing_assay on the "
        f"20% WGD alias: three 120X bulk short-read replicates stay tied at {float(sr3['minimax_error_rate'])*100:.1f}% "
        f"(cost {sr3['minimum_cost_units']}), three 85% phased long-read replicates drop error to "
        f"{float(lr3['minimax_error_rate'])*100:.2f}% (cost {lr3['minimum_cost_units']}), one 95% FISH ploidy probe drops "
        f"error to {float(f1['minimax_error_rate'])*100:.2f}% (cost {f1['minimum_cost_units']}), and three 95% FISH probes "
        f"reach {float(f3['minimax_error_rate'])*100:.3f}% (cost {f3['minimum_cost_units']}); deterministically, FISH "
        f"(cost {det_cost_fish}) plus phased long-read (cost {det_cost_lr}) resolves both WGD and BRCA2 multiplicity at "
        f"total cost {det_cost_tot} versus 5 for single-cell DNA."
    )
    caption = (
        f"Longitudinal clonal-change bounds, idealized monoclonal bulk aliases, and orthogonal assay resolution. "
        f"Panel A compares min-to-max delta CCF intervals (no midpoint markers) on real 30X SEQC2 50%-to-20% dilutions "
        f"under unanchored cross-caller envelopes (dashed blue, {un_bands_prose}) versus orthogonally anchored purity "
        f"bands (solid cream when excluding a -50% contraction; solid coral when 30X binomial variance still spans -50%), "
        f"alongside the 100% TP53 self-control ({null_obs} reads). Panel B maps {len(exp_defs)} canonical strict "
        f"shared-trunk explanations (of {alias['compatible_explanation_count_with_baf_and_phased']} total) from an "
        f"idealized three-sample HCC1395-anchored integer-CN model that produce identical depth ratios, BAF, and VAFs "
        f"while shifting low-sample purity {pur_ratio:.2f}x ({pur_lo:.2f} to {pur_hi:.2f}) and BRCA2 tumor share "
        f"{shr_ratio:.2f}x ({shr_lo:.2f}% to {shr_hi:.2f}%). Panel C summarizes illustrative minimax error rates and "
        f"deterministic menu costs from variant.design_distinguishing_assay."
    )

    stem = HERE / "hcc1395-alias-longitudinal-assay-matrix"
    lx.save(
        fig, stem,
        title="SEQC2 HCC1395 longitudinal CCF bounds, monoclonal aliases, and assay risk",
        alt=alt, caption=caption,
        inputs=[
            RES_DIR / "longitudinal_purity_vs_cn_ties.csv",
            RES_DIR / "distinguishing_assays.csv",
            DATA_DIR / "hcc1395_showcase_summary.json",
        ],
        strict=True,
    )
    plt.close(fig)
    return alt, caption, (min_x, max_x)


def write_figures_readme(hero_alt: str, square_alt: str) -> None:
    readme = f"""# Figures: SEQC2 HCC1395 Purity-Ploidy and Copy-Number Alias Study

All figures are rendered directly from the sanitized tables in `../results/` and `../data/hcc1395_showcase_summary.json` using `lixfig.py` (`plate` theme, `#060607` ground, zero layout or contrast audit flags (`audit == []`), deterministic PNG + path-outlined SVG + JSON manifest exports, and symmetric margins within 72 px to 1527 px on 1600 px canvases).

## Re-Render Locally

```bash
cd figures
LIXIVIANT_FONT_DIR=/path/to/inter-and-source-serif-4 python3 -B render_figures.py
```

## Panel-to-Table Provenance

| Figure | Canvas | Panel | Source Table(s) |
| :--- | :--- | :--- | :--- |
| `hcc1395-purity-ploidy-dilution-hero.png` | 1600x900 | Panel A (Purity & WGD across dilutions) | `../results/dilution_purity_ploidy_comparison.csv`, `../data/hcc1395_showcase_summary.json` |
| `hcc1395-purity-ploidy-dilution-hero.png` | 1600x900 | Panel B (CNA aliasing & PyClone-VI flips) | `../results/tumor_cna_audit_summary.csv`, `../results/pyclone_ccf_flips.csv`, `../data/hcc1395_showcase_summary.json` |
| `hcc1395-alias-longitudinal-assay-matrix.png` | 1600x1600 | Panel A (Longitudinal delta CCF bounds) | `../results/longitudinal_purity_vs_cn_ties.csv` |
| `hcc1395-alias-longitudinal-assay-matrix.png` | 1600x1600 | Panel B (Idealized monoclonal aliases) | `../data/hcc1395_showcase_summary.json` |
| `hcc1395-alias-longitudinal-assay-matrix.png` | 1600x1600 | Panel C (Assay minimax risk & cost) | `../results/distinguishing_assays.csv` |

## Accessible Alt-Text

### `hcc1395-purity-ploidy-dilution-hero.png`

{hero_alt}

### `hcc1395-alias-longitudinal-assay-matrix.png`

{square_alt}
"""
    (HERE / "README.md").write_text(readme, encoding="utf-8", newline="\n")


def main() -> None:
    lx.use("plate", strict_fonts=True)
    dil_rows = load_csv("dilution_purity_ploidy_comparison.csv")
    cna_rows = load_csv("tumor_cna_audit_summary.csv")
    pc_rows = load_csv("pyclone_ccf_flips.csv")
    long_rows = load_csv("longitudinal_purity_vs_cn_ties.csv")
    assay_rows = load_csv("distinguishing_assays.csv")
    showcase = load_json(DATA_DIR / "hcc1395_showcase_summary.json")

    hero_alt, _, (h_min, h_max) = render_hero(dil_rows, cna_rows, pc_rows, showcase)
    square_alt, _, (s_min, s_max) = render_square(long_rows, assay_rows, showcase)
    write_figures_readme(hero_alt, square_alt)

    handoff_root = COMP_DIR.parent
    for target_dir in (handoff_root / "analyses" / "assets", handoff_root / "website-handoff" / "assets"):
        if target_dir.is_dir():
            for fname in ("hcc1395-purity-ploidy-dilution-hero.png", "hcc1395-alias-longitudinal-assay-matrix.png"):
                shutil.copy2(HERE / fname, target_dir / fname)

    print(f"HERO OK:   min_x={h_min:.1f}px, max_x={h_max:.1f}px (bounds 72.0..1527.0)")
    print(f"SQUARE OK: min_x={s_min:.1f}px, max_x={s_max:.1f}px (bounds 72.0..1527.0)")


if __name__ == "__main__":
    main()
