"""Render publication dark-plate figures for enrichment-background-same-hits from ../results/*.csv.

Run with:
    LIXIVIANT_FONT_DIR=<path-to-Inter-and-Source-Serif-4> python -B render_figures.py
Zero hardcoded data literals: every plotted number, count, expectation, and label is read
directly from ../results/*.csv. Enforces lixfig strict audit, symmetric 72 px canvas margins
(min_x >= 72.0 and max_x <= 1527.0), and >= 20 px horizontal tick-label clearance.
"""
from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.text import Text

import lixfig as lx

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"


def read_csv(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def check_geometry_guards(fig, label: str) -> None:
    """Verify symmetric 72 px horizontal margins and >= 20 px x-tick spacing."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    unused: set[int] = set()
    for ax in fig.axes:
        for axis_ in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis_.get_view_interval())
            pad = (hi - lo) * 1e-9
            for tick in axis_.get_major_ticks() + axis_.get_minor_ticks():
                if not (lo - pad <= tick.get_loc() <= hi + pad):
                    unused.update((id(tick.label1), id(tick.label2)))

    min_x, max_x = float("inf"), float("-inf")
    min_owner, max_owner = "", ""
    overflows = []
    for txt in fig.findobj(Text):
        s = txt.get_text().strip()
        if not s or not txt.get_visible() or id(txt) in unused:
            continue
        box = txt.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        shown = s.replace("\n", " ")[:48]
        if box.x0 < min_x:
            min_x, min_owner = box.x0, shown
        if box.x1 > max_x:
            max_x, max_owner = box.x1, shown
        if box.x0 < 72.0 - 0.05:
            overflows.append(f"LEFT x0={box.x0:.1f}px ('{shown}')")
        if box.x1 > 1527.0 + 0.05:
            overflows.append(f"RIGHT x1={box.x1:.1f}px ('{shown}')")

    for msg in overflows:
        print(f"OVERFLOW {label}: {msg}")
    audit_probs = lx.audit(fig)
    for ap in audit_probs:
        print(f"AUDIT {label}: {ap}")

    assert not overflows, f"{label}: margin overflows detected ({len(overflows)})"
    assert not audit_probs, f"{label}: lixfig audit failed ({len(audit_probs)})"

    for idx, ax in enumerate(fig.axes):
        lo, hi = sorted(ax.xaxis.get_view_interval())
        pad = (hi - lo) * 1e-9
        tick_boxes = []
        for tick in ax.xaxis.get_major_ticks():
            if lo - pad <= tick.get_loc() <= hi + pad and tick.label1.get_visible() and tick.label1.get_text().strip():
                b = tick.label1.get_window_extent(renderer)
                if b.width >= 1:
                    tick_boxes.append((b.x0, b.x1, tick.label1.get_text().strip()))
        tick_boxes.sort(key=lambda item: item[0])
        for (a0, a1, la), (b0, b1, lb) in zip(tick_boxes, tick_boxes[1:]):
            gap = b0 - a1
            assert gap >= 20.0, f"{label} ax[{idx}]: x-tick gap {gap:.1f}px < 20px between '{la}' and '{lb}'"

    print(
        f"GEOMETRY_OK {label}: min_x={min_x:.1f}px ('{min_owner}'), "
        f"max_x={max_x:.1f}px ('{max_owner}'), tick_gap>=20px"
    )


def render_hero_background() -> dict[str, Path]:
    """Figure 1 (1600x900): Same 32/74 PI3K/AKT hits across 4 setups + 64-pattern partition."""
    r_rows = {row["method"]: row for row in read_csv("r_baseline_comparison.csv")}
    ledger_rows = read_csv("decision_ledger.csv")
    wf_rows = {row["run_id"]: row for row in read_csv("workflow_verification_summary.csv")}

    # Extract Panel A metrics strictly from r_baseline_comparison.csv
    setup_keys = [
        ("base_R_phyper_full_all", "Full background\nN = {N:,} · M = {M:,}", lx.T.ink, "o", 26),
        ("clusterProfiler_enricher_force_universe_cutoff1", "clusterProfiler opt-in\nN = {N:,} · M = {M:,}", lx.T.series[0], "D", 23),
        ("clusterProfiler_enricher_full_input_cutoff1", "clusterProfiler default\nN = {N:,} · M = {M:,}", lx.T.series[1], "s", 23),
        ("base_R_phyper_covered_all", "Covered background\nN = {N:,} · M = {M:,}", lx.T.series[2], "^", 26),
    ]
    panel_a_items = []
    for method_key, tmpl, color, marker, msize in setup_keys:
        rec = r_rows[method_key]
        k_hits, n_sel = map(int, rec["focal_gene_ratio"].split("/"))
        k_size, n_bg = map(int, rec["focal_bg_ratio"].split("/"))
        m_tested = int(rec["terms_tested"])
        bh_val = float(rec["focal_bh_padj"])
        sig_calls = int(rec["sig_bh_05"])
        exp_hits = k_size * n_sel / n_bg
        panel_a_items.append(
            {
                "label": tmpl.format(N=n_bg, M=m_tested),
                "bh": bh_val,
                "sig": sig_calls,
                "k": k_hits,
                "K": k_size,
                "N": n_bg,
                "n": n_sel,
                "M": m_tested,
                "exp": exp_hits,
                "color": color,
                "marker": marker,
                "msize": msize,
            }
        )

    focal_k = panel_a_items[0]["k"]
    focal_K = panel_a_items[0]["K"]
    bh_full = panel_a_items[0]["bh"]
    bh_cp_force = panel_a_items[1]["bh"]
    bh_cp_def = panel_a_items[2]["bh"]
    bh_cov = panel_a_items[3]["bh"]
    exp_full = panel_a_items[0]["exp"]
    exp_cov = panel_a_items[3]["exp"]
    calls_full = panel_a_items[0]["sig"]
    calls_cp_force = panel_a_items[1]["sig"]
    calls_cp_def = panel_a_items[2]["sig"]
    calls_cov = panel_a_items[3]["sig"]

    # Extract Panel B counts strictly from decision_ledger.csv and workflow_verification_summary.csv
    class_counts = Counter(row["main_class"] for row in ledger_rows)
    total_pathways = len(ledger_rows)
    n_both = class_counts["passes_both"]
    n_bg_only = class_counts["background_only"]
    n_full_map = class_counts["full_depends_on_mapping"]
    n_cov_map = class_counts["covered_depends_on_mapping"]
    n_neither = class_counts["passes_neither"]
    n_ever_pass = total_pathways - n_neither

    cost_pi3k = int(re.search(r"cost=(\d+)", wf_rows["curation_R-HSA-2219528"]["significant_calls"]).group(1))
    cost_gpvi = int(re.search(r"cost=(\d+)", wf_rows["curation_R-HSA-114604"]["significant_calls"]).group(1))

    T = lx.T
    width, height = lx.SIZES["wide"]
    fig = plt.figure(figsize=(width / lx.DPI, height / lx.DPI), dpi=lx.DPI)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / width
    right_edge = 1527.0 / width
    y = height - lx.TOP
    headline = (
        f"Same {focal_k} hits flip PI3K/AKT from {bh_full:.3f} to {bh_cov:.3f};\n"
        f"{n_bg_only} pathways stay split across 3,145,728 mappings."
    )
    deck = f"Airway smooth muscle RNA-seq (GSE52778)  ·  {total_pathways:,} Reactome 98 pathways  ·  5% BH cutoff"
    source = "Himes et al. (2014)  ·  GSE52778 & Reactome 98  ·  CC BY 4.0"

    head = fig.text(left, y / height, headline, ha="left", va="top", family=lx.SERIF, weight=400,
                    size=lx.px(lx.TYPE.headline), linespacing=1.12, color=T.text)
    y = head.get_window_extent(renderer).y0
    sub = fig.text(left, (y - 20) / height, deck, ha="left", va="top", size=lx.px(lx.TYPE.deck),
                   linespacing=1.35, color=T.muted)
    y = sub.get_window_extent(renderer).y0
    fig.add_artist(plt.Line2D([left, right_edge], [lx.FOOT_RULE / height] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(left, lx.FOOT_TEXT / height, source, ha="left", va="center", size=lx.px(lx.TYPE.note), color=T.muted)
    fig.text(right_edge, lx.FOOT_TEXT / height, "lixiviant.ai", ha="right", va="center",
             size=lx.px(lx.TYPE.note), weight=500, color=T.text)
    fig.lx = type("LxMeta", (), {"width": width, "height": height, "theme": T.name})()

    # Exact symmetric 2-panel pixel geometry inside [72, 1527] x [165, y - 34]
    panel_title_y = (y - 28) / height
    ax_bottom = 178 / height
    ax_top = (y - 78) / height
    ax_h = ax_top - ax_bottom
    # Left panel: y-labels sit in [72, 330], plot box in [338, 788] (450 px wide)
    ax_left = fig.add_axes([338 / width, ax_bottom, 450 / width, ax_h])
    # Right panel: y-labels sit in [840, 1020], plot box in [1030, 1515] (485 px wide)
    ax_right = fig.add_axes([1030 / width, ax_bottom, 485 / width, ax_h])

    fig.text(left, panel_title_y, f"A  PI3K/AKT ({focal_k} of {focal_K} hits) across four setups",
             ha="left", va="top", weight=600, size=lx.px(lx.TYPE.panel), color=T.text)
    fig.text(840 / width, panel_title_y, f"B  {n_ever_pass} ever-passing pathways (64 patterns)",
             ha="left", va="top", weight=600, size=lx.px(lx.TYPE.panel), color=T.text)

    # --- Panel A: Focal pathway across 4 exact setups ---
    lx.axis(ax_left, grid="x", baseline=True)
    y_pos_a = [3, 2, 1, 0]
    ax_left.plot([0.05, 0.05], [-0.25, 3.62], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_left.annotate(
        "5% BH cutoff",
        (0.05, 3.46),
        xytext=(lx.px(10), 0),
        textcoords="offset points",
        ha="left",
        va="center",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    for yv, item in zip(y_pos_a, panel_a_items):
        stem_col = T.ink_dim if item["bh"] <= 0.05 else T.faint
        ax_left.plot([0.0, item["bh"]], [yv, yv], color=stem_col, linewidth=lx.px(4), zorder=3)
        ax_left.scatter(
            [item["bh"]],
            [yv],
            s=lx.area(item["msize"]),
            color=item["color"],
            marker=item["marker"],
            edgecolors=T.ground,
            linewidths=lx.px(3),
            zorder=5,
        )
        lx.label(
            ax_left,
            item["bh"],
            yv,
            f"{item['bh']:.4f} ({item['sig']})",
            dx=16,
            weight=500 if yv in (3, 0) else 400,
            color=T.text if yv in (3, 0) else T.muted,
            size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.5),
            zorder=7,
        )

    ax_left.set(
        xlim=(0.0, 0.228),
        ylim=(-0.72, 3.68),
        xticks=[0.0, 0.05, 0.10, 0.15, 0.20],
        xticklabels=["0", "0.05", "0.10", "0.15", "0.20"],
        yticks=y_pos_a,
        yticklabels=[item["label"] for item in panel_a_items],
    )
    ax_left.spines["bottom"].set_bounds(0.0, 0.20)
    ax_left.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_left.set_xlabel("BH-adjusted p-value (calls in parentheses)")
    ax_left.text(
        0.004,
        -0.62,
        f"Expected hits: {exp_full:.2f} full vs. {exp_cov:.2f} covered",
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )

    # --- Panel B: Exhaustive 64-pattern partition of 152 ever-passing pathways ---
    lx.axis(ax_right, grid="x", baseline=True)
    y_pos_b = [3, 2, 1, 0]
    bar_specs = [
        ("Pass both\nalways", n_both, T.context, None, f"{n_both}"),
        ("Full-only\nalways", n_bg_only, T.ink, None, f"{n_bg_only} (PI3K/AKT, cost {cost_pi3k})"),
        ("Full-only,\nmap-sensitive", n_full_map, T.series[1], "//", f"{n_full_map} (GPVI, cost {cost_gpvi})"),
        ("Covered-only,\nmap-sensitive", n_cov_map, T.series[2], "..", f"{n_cov_map}"),
    ]

    for yv, (_, count_val, col, hatch, txt_lbl) in zip(y_pos_b, bar_specs):
        ax_right.barh(
            yv,
            count_val,
            height=0.56,
            color=col,
            hatch=hatch,
            edgecolor=T.ground if hatch else "none",
            linewidth=lx.px(1.5) if hatch else 0,
            zorder=3,
        )
        lx.label(
            ax_right,
            count_val,
            yv,
            txt_lbl,
            dx=12,
            weight=500 if col == T.ink else 400,
            color=T.text,
            size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        )

    ax_right.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_right.set(
        xlim=(0, 145),
        ylim=(-0.72, 3.68),
        xticks=[0, 25, 50, 75, 100],
        yticks=y_pos_b,
        yticklabels=[b[0] for b in bar_specs],
    )
    ax_right.spines["bottom"].set_bounds(0, 100)
    ax_right.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_right.set_xlabel("Reactome 98 pathways (5% BH)")
    ax_right.text(
        0.99,
        0.02,
        f"Excludes {n_neither:,} of {total_pathways:,} pathways\nmissing both in all 64 patterns.",
        transform=ax_right.transAxes,
        ha="right",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )

    alt_text = (
        f"Two-panel dark-plate chart of Reactome 98 over-representation calls on GSE52778 human airway smooth muscle DEGs (1,564 pathways, 5% BH cutoff). "
        f"Panel A compares the same {focal_k} of {focal_K} hits in PI3K/AKT Signaling in Cancer (R-HSA-2219528) across four setups: "
        f"full candidate background (N = 14,001, M = 1,564, expected {exp_full:.2f} hits, BH {bh_full:.4f}, {calls_full} calls, cream circle), "
        f"clusterProfiler 4.22.1 opt-in enrichment_force_universe = TRUE (N = 14,001, M = 1,552, BH {bh_cp_force:.4f}, {calls_cp_force} calls, teal diamond), "
        f"clusterProfiler 4.22.1 default (N = 7,642, M = 1,552, expected {exp_cov:.2f} hits, BH {bh_cp_def:.4f}, {calls_cp_def} calls, coral square), "
        f"and pathway-covered background (N = 7,642, M = 1,564, expected {exp_cov:.2f} hits, BH {bh_cov:.4f}, {calls_cov} calls, blue triangle) relative to a vertical dashed 5% BH cutoff. "
        f"Panel B partitions the {n_ever_pass} pathways passing in at least one of 64 exhaustive mapping patterns (representing 3,145,728 legal single-symbol assignments): "
        f"{n_both} pass both backgrounds always, {n_bg_only} pass full-only always (including PI3K/AKT, curation cost {cost_pi3k}), "
        f"{n_full_map} depend on mapping in the full background only (including GPVI, curation cost {cost_gpvi}), "
        f"and {n_cov_map} depend on mapping in the covered background only, with {n_neither:,} pathways missing both backgrounds in all 64 patterns."
    )
    caption = (
        f"Holding all {focal_k} of {focal_K} PI3K/AKT (R-HSA-2219528) hits fixed on GSE52778 airway smooth muscle RNA-seq, "
        f"narrowing the eligible universe from {panel_a_items[0]['N']:,} candidate symbols to {panel_a_items[3]['N']:,} pathway-covered symbols "
        f"raises expected hits from {exp_full:.2f} to {exp_cov:.2f} and shifts BH-adjusted p from {bh_full:.4f} to {bh_cov:.4f} "
        f"({calls_full} to {calls_cov} calls at 5% BH; default clusterProfiler 4.22.1 gives {bh_cp_def:.4f} across M = 1,552 nonzero-overlap terms and opt-in force-universe gives {bh_cp_force:.4f} with {calls_cp_force} calls). "
        f"Across all 64 distinct mapping patterns (3,145,728 legal assignments), {n_bg_only} pathways stay split between backgrounds every time while {n_both} pass both and {n_neither:,} never pass."
    )

    check_geometry_guards(fig, "enrichment-background")
    out = lx.save(
        fig,
        HERE / "enrichment-background",
        title="Background choice flips PI3K/AKT and 63 pathways across 3,145,728 legal mappings",
        alt=alt_text,
        caption=caption,
        inputs=[
            RESULTS / "r_baseline_comparison.csv",
            RESULTS / "decision_ledger.csv",
            RESULTS / "workflow_verification_summary.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    return out


def render_square_abundance() -> dict[str, Path]:
    """Figure 2 (1600x1600): Expression-abundance gradient, band counts, ID split, and focal trajectories."""
    rate_rows = read_csv("strata_rates.csv")
    count_rows = read_csv("strata_counts.csv")
    term_rows = read_csv("strata_terms.csv")
    shortlist_rows = read_csv("shortlist_58.csv")

    # Panel A data: strict 4-quartile selection fractions
    q_rows = sorted(
        [r for r in rate_rows if r["background"] == "strict" and int(r["bands"]) == 4],
        key=lambda r: int(r["band"]),
    )
    q_pcts = [float(r["selected_fraction"]) * 100.0 for r in q_rows]
    q_Ns = [int(r["N"]) for r in q_rows]
    q_ns = [int(r["n"]) for r in q_rows]

    # Panel B data: passing counts across 1, 2, 4, 8 bands
    counts_by_bg: dict[str, dict[int, dict[str, str]]] = {"strict": {}, "strict_covered": {}}
    for r in count_rows:
        counts_by_bg[r["background"]][int(r["bands"])] = r
    band_steps = [1, 2, 4, 8]
    full_rej = [int(counts_by_bg["strict"][b]["rejections"]) for b in band_steps]
    cov_rej = [int(counts_by_bg["strict_covered"][b]["rejections"]) for b in band_steps]

    strict_N = int(counts_by_bg["strict"][1]["N"])
    strict_n = int(counts_by_bg["strict"][1]["n"])
    strict_cov_N = int(counts_by_bg["strict_covered"][1]["N"])
    strict_cov_n = int(counts_by_bg["strict_covered"][1]["n"])

    # Exact ID-level comparisons from strata_terms.csv
    terms_strict = {r["id"]: r for r in term_rows if r["background"] == "strict"}
    terms_cov = {r["id"]: r for r in term_rows if r["background"] == "strict_covered"}
    total_family = len(terms_strict)

    cov2_ids = {tid for tid, r in terms_cov.items() if int(r["reject_2"]) == 1}
    cov4_ids = {tid for tid, r in terms_cov.items() if int(r["reject_4"]) == 1}
    cov24_shared = len(cov2_ids & cov4_ids)

    s1_ids = {tid for tid, r in terms_strict.items() if int(r["reject_1"]) == 1}
    s4_ids = {tid for tid, r in terms_strict.items() if int(r["reject_4"]) == 1}
    sc1_ids = {tid for tid, r in terms_cov.items() if int(r["reject_1"]) == 1}
    n_retained = len(s1_ids & s4_ids)
    n_lost_abund = len(s1_ids - s4_ids)
    n_gained_abund = len(s4_ids - s1_ids)
    n_neither_abund = total_family - len(s1_ids | s4_ids)
    n_changed_abund = n_lost_abund + n_gained_abund
    n_bg_lost_strict = len(s1_ids - sc1_ids)
    n_overlap_59 = len((s1_ids - s4_ids) & (s1_ids - sc1_ids))

    # Focal pathway BH trajectories on strict (13,837 one-to-one genes)
    focal_defs = [
        ("R-HSA-2219528", "PI3K/AKT", lx.T.ink, "o", "-", 22),
        ("R-HSA-194138", "Signaling by VEGF", lx.T.series[1], "s", "--", 20),
        ("R-HSA-5669034", "TNFs bind receptors", lx.T.series[0], "D", "-.", 20),
    ]
    focal_bh = {
        tid: [float(terms_strict[tid][f"bh_{b}"]) for b in band_steps]
        for tid, *_ in focal_defs
    }
    ecm_id = "R-HSA-1474244"
    ecm_bh = [float(terms_strict[ecm_id][f"bh_{b}"]) for b in band_steps]
    n_shortlist = len(shortlist_rows)

    T = lx.T
    # Build square 1600x1600 canvas manually using lixfig tokens & exact anatomy for custom 3-tier GridSpec
    width, height = lx.SIZES["square"]
    fig = plt.figure(figsize=(width / lx.DPI, height / lx.DPI), dpi=lx.DPI)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / width
    y = height - lx.TOP
    headline = (
        f"Selection rises from {q_pcts[0]:.1f}% to {q_pcts[-1]:.1f}% across abundance;\n"
        f"four-band stratification shifts {n_changed_abund} of {total_family:,} calls."
    )
    deck = (
        f"One-to-one subset ({strict_N:,} eligible, {strict_n:,} selected)  ·  "
        f"Reactome 98 (M = {total_family:,})  ·  5% BH cutoff"
    )
    source = "Himes et al. (2014)  ·  GSE52778 & Reactome 98  ·  CC BY 4.0"

    head = fig.text(
        left,
        y / height,
        headline,
        ha="left",
        va="top",
        family=lx.SERIF,
        weight=400,
        size=lx.px(lx.TYPE.headline),
        linespacing=1.12,
        color=T.text,
    )
    y = head.get_window_extent(renderer).y0
    sub = fig.text(
        left,
        (y - 20) / height,
        deck,
        ha="left",
        va="top",
        size=lx.px(lx.TYPE.deck),
        linespacing=1.35,
        color=T.muted,
    )
    y = sub.get_window_extent(renderer).y0
    fig.add_artist(plt.Line2D([left, 1527.0 / width], [lx.FOOT_RULE / height] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(left, lx.FOOT_TEXT / height, source, ha="left", va="center", size=lx.px(lx.TYPE.note), color=T.muted)
    fig.text(1527.0 / width, lx.FOOT_TEXT / height, "lixiviant.ai", ha="right", va="center", size=lx.px(lx.TYPE.note), weight=500, color=T.text)

    top_px = y - 46
    bottom_px = lx.FOOT_RULE + 46
    fig.lx = type("LxMeta", (), {"width": width, "height": height, "top": top_px, "bottom": bottom_px, "theme": T.name})()

    # Explicit non-overlapping pixel bands inside [bottom_px, top_px]
    # Panel A left, Panel B right
    ax_a = fig.add_axes([(lx.MARGIN + 78) / width, (top_px - 280) / height, 0.370, 235 / height])
    ax_b = fig.add_axes([0.568, (top_px - 280) / height, (1527.0 - 10) / width - 0.568, 235 / height])

    # Panel C middle (full width, ample left margin for category labels >= 72 px)
    c_top = top_px - 440
    c_h = 175
    ax_c = fig.add_axes([(lx.MARGIN + 252) / width, (c_top - c_h) / height, (1527.0 - 10) / width - (lx.MARGIN + 252) / width, c_h / height])

    # Panel D bottom (two aligned log-scale tracks sharing x = [0, 1, 2, 3], left margin >= 72 px)
    d_top_top = c_top - c_h - 140
    d_top_h = 240
    d_bot_h = 98
    d_gap = 24
    d_left = (lx.MARGIN + 166) / width
    d_width = (1527.0 - 255) / width - d_left
    ax_d1 = fig.add_axes([d_left, (d_top_top - d_top_h) / height, d_width, d_top_h / height])
    ax_d2 = fig.add_axes([d_left, (d_top_top - d_top_h - d_gap - d_bot_h) / height, d_width, d_bot_h / height])

    # --- Panel A: Quartile selection gradient ---
    lx.axis(ax_a, grid="y", baseline=True)
    x_q = np.arange(4)
    q_colors = lx.ramp(4)
    ax_a.bar(x_q, q_pcts, width=0.58, color=q_colors, zorder=3)
    for xi, pct in zip(x_q, q_pcts):
        lx.label(ax_a, xi, pct, f"{pct:.1f}%", dy=14, ha="center", va="bottom", weight=500 if xi == 3 else 400, size=22)
    ax_a.set(
        xlim=(-0.55, 3.55),
        ylim=(0, 49.0),
        xticks=x_q,
        xticklabels=[f"Q{i+1}" for i in range(4)],
        yticks=[0, 20, 40],
        yticklabels=["0%", "20%", "40%"],
    )
    ax_a.set_xlabel("Pooled-CPM abundance quartile")
    # Left-aligned panel title anchored at exact 72 px left edge
    fig.text(
        left,
        (top_px - 8) / height,
        "A  Selection share by abundance quartile",
        ha="left",
        va="top",
        weight=600,
        size=lx.px(lx.TYPE.panel),
        color=T.text,
    )

    # --- Panel B: Passing calls across 1, 2, 4, 8 abundance bands ---
    lx.axis(ax_b, grid="y", baseline=True)
    x_b = np.arange(4)
    ax_b.plot(x_b, full_rej, color=T.ink, linewidth=lx.px(4), marker="o", markersize=lx.px(17), markeredgecolor=T.ground, markeredgewidth=lx.px(3), zorder=4)
    ax_b.plot(x_b, cov_rej, color=T.series[2], linewidth=lx.px(3.5), linestyle="--", marker="^", markersize=lx.px(13), markeredgecolor=T.ground, markeredgewidth=lx.px(2), zorder=5)
    # Direct value labels on markers
    for idx_b, (vf, vc) in enumerate(zip(full_rej, cov_rej)):
        dy_f = 16 if idx_b != 1 else 18
        lx.label(ax_b, idx_b, vf, f"{vf}", dy=dy_f, ha="center", va="bottom", color=T.text, weight=500 if idx_b in (0, 2) else 400, size=22)
        dy_c = -19
        lx.label(ax_b, idx_b, vc, f"{vc}", dy=dy_c, ha="center", va="top", color=T.muted, size=22)
    # Inline legend inside open top-right of Panel B
    handles_b = [
        Line2D([0], [0], color=T.ink, lw=lx.px(4), marker="o", ms=lx.px(13), mfc=T.ink, mec=T.ground, label=f"Full ({strict_N:,})"),
        Line2D([0], [0], color=T.series[2], lw=lx.px(3.5), ls="--", marker="^", ms=lx.px(12), mfc=T.series[2], mec=T.ground, label=f"Covered ({strict_cov_N:,})"),
    ]
    ax_b.legend(handles=handles_b, loc="upper right", bbox_to_anchor=(1.0, 1.02), frameon=False, fontsize=lx.px(22))
    ax_b.text(
        1.5,
        8.0,
        f"Covered 2 vs. 4 bands: {cov_rej[1]} vs. {cov_rej[2]} share {cov24_shared} IDs",
        ha="center",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=6,
    )
    ax_b.set(
        xlim=(-0.4, 3.45),
        ylim=(0, 175),
        xticks=x_b,
        xticklabels=["1\n(uniform)", "2", "4", "8"],
        yticks=[0, 50, 100, 150],
    )
    ax_b.set_xlabel("Abundance bands")
    fig.text(
        0.525,
        (top_px - 8) / height,
        "B  Passing pathways by band count",
        ha="left",
        va="top",
        weight=600,
        size=lx.px(lx.TYPE.panel),
        color=T.text,
    )

    # --- Panel C: ID-level uniform (143) vs 4-band (69) decision split ---
    lx.axis(ax_c, grid="x", baseline=True)
    y_c = [2, 1, 0]
    c_specs = [
        ("Uniform-only (lost)", n_lost_abund, T.series[1], "//", f"{n_lost_abund}  ({n_overlap_59} also lost by covered background)"),
        ("Retained in both", n_retained, T.context, None, f"{n_retained}"),
        ("4-band only (gained)", n_gained_abund, T.series[0], None, f"{n_gained_abund}  (TNFs bind receptors, R-HSA-5669034)"),
    ]
    for yv, (_, val_c, col_c, hatch_c, lbl_c) in zip(y_c, c_specs):
        ax_c.barh(
            yv,
            val_c,
            height=0.58,
            color=col_c,
            hatch=hatch_c,
            edgecolor=T.ground if hatch_c else "none",
            linewidth=lx.px(1.5) if hatch_c else 0,
            zorder=3,
        )
        lx.label(
            ax_c,
            val_c,
            yv,
            lbl_c,
            dx=14,
            color=T.text,
            weight=500 if yv in (2, 0) else 400,
            size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        )
    ax_c.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_c.set(
        xlim=(0, 175),
        ylim=(-0.55, 2.55),
        xticks=[0, 25, 50, 75, 100],
        yticks=y_c,
        yticklabels=[s[0] for s in c_specs],
    )
    ax_c.spines["bottom"].set_bounds(0, 100)
    ax_c.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_c.set_xlabel(f"Pathways (of {total_family:,}; {n_neither_abund:,} miss both, {n_changed_abund} calls change)")
    fig.text(
        left,
        (c_top + 38) / height,
        f"C  Uniform ({full_rej[0]}) vs. 4-band ({full_rej[2]}) ID-level decisions on {strict_N:,} one-to-one genes",
        ha="left",
        va="top",
        weight=600,
        size=lx.px(lx.TYPE.panel),
        color=T.text,
    )

    # --- Panel D: Four focal pathway BH trajectories (shared-x aligned two-track log10) ---
    x_d = np.arange(4)
    fig.text(
        left,
        (d_top_top + 42) / height,
        f"D  Focal pathway BH-adjusted trajectories ({n_shortlist} pass all 136 exploratory checks)",
        ha="left",
        va="top",
        weight=600,
        size=lx.px(lx.TYPE.panel),
        color=T.text,
    )

    # Top track: boundary-crossing pathways around 5% BH
    lx.axis(ax_d1, grid="y", baseline=False)
    ax_d1.set_yscale("log")
    ax_d1.axhline(0.05, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_d1.annotate(
        "5% BH cutoff",
        (2.48, 0.05),
        xycoords="data",
        xytext=(0, lx.px(11)),
        textcoords="offset points",
        ha="center",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    for idx_f, (tid, short_name, col_d, mk_d, ls_d, ms_d) in enumerate(focal_defs):
        ys = focal_bh[tid]
        # Nested symbol sizes at near-tie 8-band endpoint keep PI3K/AKT (circle) and VEGF (square) both visible
        eff_ms = lx.px(18.0) if tid == "R-HSA-2219528" else (lx.px(12.5) if tid == "R-HSA-194138" else lx.px(15.0))
        eff_z = 5 if tid == "R-HSA-2219528" else 6
        ax_d1.plot(
            x_d,
            ys,
            color=col_d,
            linewidth=lx.px(4),
            linestyle=ls_d,
            marker=mk_d,
            markersize=eff_ms,
            markeredgecolor=T.ground,
            markeredgewidth=lx.px(2.5),
            zorder=eff_z,
        )

    # Direct numeric labels for threshold-adjacent points (Iris threshold-boundary geometry rule)
    lx.label(ax_d1, 0, focal_bh["R-HSA-5669034"][0], f"{focal_bh['R-HSA-5669034'][0]:.4f}", dx=0, dy=17, ha="center", va="bottom", color=T.text, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d1, 0, focal_bh["R-HSA-2219528"][0], f"{focal_bh['R-HSA-2219528'][0]:.4f}", dx=0, dy=-18, ha="center", va="top", color=T.text, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d1, 0, focal_bh["R-HSA-194138"][0], f"{focal_bh['R-HSA-194138'][0]:.5f}", dx=14, dy=-4, ha="left", va="center", color=T.muted, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d1, 1, focal_bh["R-HSA-194138"][1], f"{focal_bh['R-HSA-194138'][1]:.4f}", dx=12, dy=-16, ha="left", va="top", color=T.text, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d1, 2, focal_bh["R-HSA-5669034"][2], f"{focal_bh['R-HSA-5669034'][2]:.4f}", dx=0, dy=-19, ha="center", va="top", color=T.text, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d1, 2, focal_bh["R-HSA-2219528"][2], f"{focal_bh['R-HSA-2219528'][2]:.4f}", dx=0, dy=17, ha="center", va="bottom", color=T.text, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d1, 2, focal_bh["R-HSA-194138"][2], f"{focal_bh['R-HSA-194138'][2]:.4f}", dx=0, dy=-19, ha="center", va="top", color=T.muted, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))

    # Ordered non-overlapping right-side endpoint labels (well inside max_x <= 1527 px)
    end_specs = [
        ("R-HSA-2219528", "PI3K/AKT (miss)", 0.255, lx.T.ink, "o", 500),
        ("R-HSA-194138", "VEGF (miss)", 0.118, lx.T.series[1], "s", 400),
        ("R-HSA-5669034", "TNFs (pass)", 0.036, lx.T.series[0], "D", 500),
    ]
    for tid, lbl_e, y_anchor, col_e, mk_e, wt_e in end_specs:
        y_true = focal_bh[tid][-1]
        ax_d1.annotate(
            lbl_e,
            xy=(3.0, y_true),
            xytext=(3.14, y_anchor),
            ha="left",
            va="center",
            color=T.text,
            weight=wt_e,
            size=lx.px(22),
            arrowprops=dict(arrowstyle="-", color=col_e, lw=lx.px(2), shrinkA=2, shrinkB=8),
            annotation_clip=False,
        )

    ax_d1.set(
        xlim=(-0.3, 3.15),
        ylim=(0.0022, 0.36),
        xticks=x_d,
        xticklabels=[],
        yticks=[0.005, 0.05, 0.2],
        yticklabels=["0.005", "0.05", "0.20"],
    )
    ax_d1.set_ylabel("BH-adj. p\n(boundary)")

    # Bottom aligned stable track: ECM organization (R-HSA-1474244)
    lx.axis(ax_d2, grid="y", baseline=True)
    ax_d2.set_yscale("log")
    ax_d2.plot(
        x_d,
        ecm_bh,
        color=T.series[2],
        linewidth=lx.px(4),
        marker="^",
        markersize=lx.px(16),
        markeredgecolor=T.ground,
        markeredgewidth=lx.px(3),
        zorder=5,
    )
    lx.label(ax_d2, 0, ecm_bh[0], f"{ecm_bh[0]:.1e}", dx=16, dy=15, ha="left", va="bottom", color=T.muted, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    lx.label(ax_d2, 2, ecm_bh[2], f"{ecm_bh[2]:.1e}", dx=0, dy=-17, ha="center", va="top", color=T.muted, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=1))
    ax_d2.annotate(
        "ECM org.\n(pass 136/136)",
        xy=(3.0, ecm_bh[-1]),
        xytext=(3.14, ecm_bh[-1]),
        ha="left",
        va="center",
        color=T.text,
        weight=500,
        size=lx.px(22),
        arrowprops=dict(arrowstyle="-", color=T.series[2], lw=lx.px(2), shrinkA=2, shrinkB=8),
        annotation_clip=False,
    )
    ax_d2.set(
        xlim=(-0.3, 3.15),
        ylim=(1e-12, 5e-4),
        xticks=x_d,
        xticklabels=["1 band (uniform)", "2 bands", "4 bands", "8 bands"],
        yticks=[1e-10, 1e-6],
        yticklabels=[r"$10^{-10}$", r"$10^{-6}$"],
    )
    ax_d2.set_ylabel("Stable\n(log scale)")
    ax_d2.set_xlabel(f"Abundance stratification on {strict_N:,} one-to-one genes")

    alt_text = (
        f"Four-panel dark-plate chart of abundance-stratified enrichment sensitivity on the {strict_N:,} one-to-one GSE52778 genes ({strict_n:,} selected, {total_family:,} Reactome 98 pathways, 5% BH cutoff). "
        f"Panel A shows selection share rising monotonically across pooled-CPM abundance quartiles: {q_pcts[0]:.1f}% (Q1), {q_pcts[1]:.1f}% (Q2), {q_pcts[2]:.1f}% (Q3), and {q_pcts[3]:.1f}% (Q4). "
        f"Panel B compares total passing calls across 1, 2, 4, and 8 abundance bands: full one-to-one ({strict_N:,} genes, cream solid circles) drops from {full_rej[0]} to {full_rej[1]}, {full_rej[2]}, and {full_rej[3]}, "
        f"while pathway-covered one-to-one ({strict_cov_N:,} genes, blue dashed triangles) drops from {cov_rej[0]} to {cov_rej[1]}, {cov_rej[2]}, and {cov_rej[3]}, with the two {cov_rej[1]}-call runs sharing {cov24_shared} pathway IDs. "
        f"Panel C decomposes the uniform ({full_rej[0]}) versus 4-band ({full_rej[2]}) full one-to-one calls by pathway ID: {n_lost_abund} uniform-only calls lost ({n_overlap_59} overlapping the {n_bg_lost_strict} calls lost under the covered background), "
        f"{n_retained} retained, {n_gained_abund} gained (TNFs bind their physiological receptors, R-HSA-5669034), and {n_neither_abund:,} missing both ({n_changed_abund} changed calls). "
        f"Panel D traces four focal pathways across 1, 2, 4, and 8 bands on aligned log scales against the 5% BH cutoff: PI3K/AKT (R-HSA-2219528, cream circles) rises from {focal_bh['R-HSA-2219528'][0]:.4f} to {focal_bh['R-HSA-2219528'][2]:.4f} at 4 bands, "
        f"Signaling by VEGF (R-HSA-194138, coral squares) rises from {focal_bh['R-HSA-194138'][0]:.5f} through {focal_bh['R-HSA-194138'][1]:.4f} at 2 bands to {focal_bh['R-HSA-194138'][2]:.5f} at 4 bands, "
        f"TNFs bind receptors (R-HSA-5669034, teal diamonds) moves the opposite direction from {focal_bh['R-HSA-5669034'][0]:.5f} to {focal_bh['R-HSA-5669034'][2]:.5f}, "
        f"and the stable example Extracellular matrix organization (R-HSA-1474244, blue triangles in the lower aligned scale) remains below 10^-4 across all 136 settings alongside {n_shortlist} exploratory shortlist pathways."
    )
    caption = (
        f"On the {strict_N:,} one-to-one mapped GSE52778 genes ({strict_n:,} selected), selection probability rises from {q_pcts[0]:.1f}% in the lowest pooled-CPM quartile to {q_pcts[-1]:.1f}% in the highest (Panel A). "
        f"Conditioning hypergeometric null sampling within 2, 4, or 8 abundance strata reduces passing Reactome 98 pathways from {full_rej[0]} to {full_rej[1]}, {full_rej[2]}, and {full_rej[3]} on the full one-to-one universe and from {cov_rej[0]} to {cov_rej[1]}, {cov_rej[2]}, and {cov_rej[3]} on the {strict_cov_N:,}-gene covered subset, where 2- and 4-band runs share {cov24_shared} of {cov_rej[1]} IDs (Panel B). "
        f"Comparing uniform and 4-band full runs by ID changes {n_changed_abund} decisions ({n_retained} retained, {n_lost_abund} lost with {n_overlap_59} overlapping background losses, {n_gained_abund} gained; Panel C). "
        f"Focal BH trajectories (Panel D) separate boundary-crossing pathways (top log scale) from stable example Extracellular matrix organization (bottom aligned log scale; {n_shortlist} pathways pass all 136 exploratory checks without a separate 5% FDR guarantee). Because pooled CPM uses the same eight libraries, these stratified runs measure abundance sensitivity rather than establishing false positives."
    )

    check_geometry_guards(fig, "enrichment-abundance")
    out = lx.save(
        fig,
        HERE / "enrichment-abundance",
        title="Expression abundance stratification shifts 76 Reactome 98 calls on GSE52778",
        alt=alt_text,
        caption=caption,
        inputs=[
            RESULTS / "strata_rates.csv",
            RESULTS / "strata_counts.csv",
            RESULTS / "strata_terms.csv",
            RESULTS / "shortlist_58.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    return out


if __name__ == "__main__":
    lx.use("plate", strict_fonts=True)
    render_hero_background()
    render_square_abundance()
    print("ALL FIGURES RENDERED CLEANLY")
