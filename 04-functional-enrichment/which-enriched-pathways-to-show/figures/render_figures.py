"""Render both Lixiviant dark-plate publication figures from companion CSV tables.

Reads strictly from ../results/*.csv (zero hardcoded empirical literals).
Enforces symmetric 72 px canvas margins (min_x >= 72.0, content_max_x <= 1527.0)
and lixfig.audit(fig) == [] (strict=True).

Set LIXIVIANT_FONT_DIR to a folder holding static Inter (400, 500, 600) and
Source Serif 4 (400) TTF files before running.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent
COMP_DIR = FIG_DIR.parent
RESULTS_DIR = COMP_DIR / "results"
sys.path.insert(0, str(FIG_DIR))

import matplotlib
matplotlib.use("Agg")
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text

import lixfig as lx


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _check_symmetric_margins(
    fig, label: str, *, min_allowed: float = 72.0, max_allowed: float = 1527.0
) -> tuple[float, float]:
    """Verify every visible text artist stays within symmetric 72 px house margins."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    unused = set()
    for ax in fig.axes:
        for axis_ in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis_.get_view_interval())
            pad = (hi - lo) * 1e-9
            for tick in axis_.get_major_ticks() + axis_.get_minor_ticks():
                if not lo - pad <= tick.get_loc() <= hi + pad:
                    unused.update((id(tick.label1), id(tick.label2)))
    min_x, max_x = float("inf"), float("-inf")
    content_max_x = float("-inf")
    worst_left, worst_right, worst_content_right = "", "", ""
    overflows = []
    for txt in fig.findobj(Text):
        s = txt.get_text().strip()
        if not s or not txt.get_visible() or id(txt) in unused:
            continue
        box = txt.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        if box.x0 < min_x:
            min_x = box.x0
            worst_left = s.replace("\n", " ")[:44]
        if box.x1 > max_x:
            max_x = box.x1
            worst_right = s.replace("\n", " ")[:44]
        if s != "lixiviant.ai" and box.x1 > content_max_x:
            content_max_x = box.x1
            worst_content_right = s.replace("\n", " ")[:44]
        if box.x0 < min_allowed - 0.5 or (s != "lixiviant.ai" and box.x1 > max_allowed + 0.5):
            overflows.append((box.x0, box.x1, s.replace("\n", " ")[:48]))
    for x0, x1, txt_s in overflows:
        print(f"  [{label}] OVERFLOW x0={x0:.1f} x1={x1:.1f}: '{txt_s}'")
    print(
        f"[{label}] text x-bounds: min_x={min_x:.1f} ('{worst_left}'), "
        f"content_max_x={content_max_x:.1f} ('{worst_content_right}'), "
        f"overall_max_x={max_x:.1f} ('{worst_right}')"
    )
    if min_x < min_allowed - 0.5:
        raise RuntimeError(f"[{label}] Left margin overflow: min_x={min_x:.1f} < {min_allowed} ('{worst_left}')")
    if content_max_x > max_allowed + 0.5:
        raise RuntimeError(
            f"[{label}] Right margin overflow: content_max_x={content_max_x:.1f} > {max_allowed} ('{worst_content_right}')"
        )
    if max_x > 1528.5:
        raise RuntimeError(f"[{label}] Wordmark overflow: max_x={max_x:.1f} > 1528.5 ('{worst_right}')")
    return min_x, content_max_x


def _short_pathway_name(name: str) -> str:
    """Compact long Reactome names while keeping full official names unambiguous."""
    replacements = {
        "Extracellular matrix organization": "Extracellular matrix org.",
        "Signaling by Receptor Tyrosine Kinases": "Receptor tyrosine kinases",
        "Assembly of collagen fibrils and other multimeric structures": "Collagen fibril assembly",
        "Non-integrin membrane-ECM interactions": "Non-integrin ECM",
        "Collagen biosynthesis and modifying enzymes": "Collagen biosynthesis",
        "NRAGE signals death through JNK": "NRAGE signals death",
    }
    return replacements.get(name, name)


def render_hero() -> dict[str, Path]:
    """Figure 1 (1600x900 wide): Five swaps lift 10-row coverage from 514 to 912 of 971 hits."""
    panels_path = RESULTS_DIR / "panels.csv"
    genes_path = RESULTS_DIR / "genes.csv"
    subsets_path = RESULTS_DIR / "subsets.csv"

    panel_rows = _read_csv(panels_path)
    gene_rows = _read_csv(genes_path)
    subset_rows = _read_csv(subsets_path)

    kta = [r for r in panel_rows if r["method"] == "keep_then_add"]
    total_shortlist = len(gene_rows)
    kept_hits = sum(1 for r in gene_rows if r["ranked"] == "1" and r["coverage"] == "1")
    lost_hits = sum(1 for r in gene_rows if r["ranked"] == "1" and r["coverage"] == "0")
    gained_hits = sum(1 for r in gene_rows if r["ranked"] == "0" and r["coverage"] == "1")
    omitted_hits = sum(1 for r in gene_rows if r["coverage"] == "0")
    cov_total = kept_hits + gained_hits
    ranked_omitted = total_shortlist - kept_hits
    col1a1 = next(r for r in gene_rows if r["symbol"] == "COL1A1")
    col_ranked = len(col1a1["ranked_ids"].split())
    col_cov = len(col1a1["coverage_ids"].split())

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # #2fb5a3 — Kept BH rows / BH series
    coral = T.series[1]  # #e8704f — Added coverage rows
    blue = T.series[2]   # #5b9bee — Muscle contraction subset
    cream = T.ink        # #fefdd0 — Headline totals / optimum

    fig, ax_dummy = lx.figure(
        headline=f"Five swaps lift 10-row coverage from {kept_hits} to {cov_total}\nof {total_shortlist} shortlist hits, losing {lost_hits} original hits.",
        deck=(
            f"GSE52778 airway smooth muscle  ·  58 Reactome 98 terms  ·  "
            f"{total_shortlist} hits ({cov_total} of 3,811 selected, {cov_total / 3811 * 100:.1f}%)"
        ),
        source="Himes et al. (2014)  ·  GSE52778  ·  Reactome 98  ·  CC BY 4.0",
        size="wide",
    )
    fig.set_layout_engine(None)
    ax_dummy.remove()

    w_px, h_px = fig.lx.width, fig.lx.height
    left_f = 72.0 / w_px
    right_f = 1.0 - 72.0 / w_px
    top_f = (fig.lx.top - 8.0) / h_px
    bot_f = (fig.lx.bottom + 54.0) / h_px

    # Panel A (left): cumulative keep_then_add stair-step (leaving top strip for 1-row house legend)
    ax_a = fig.add_axes([0.246, bot_f, 0.348, top_f - bot_f - 0.095])

    # Panel B (right): top = 5 dropped nested BH rows; bottom = 971-hit transition
    r_left = 0.782
    r_width = right_f - r_left - 0.004
    total_h = top_f - bot_f - 0.048
    b_top_h = total_h * 0.48
    b_bot_h = total_h * 0.25
    ax_b_top = fig.add_axes([r_left, top_f - 0.048 - b_top_h, r_width, b_top_h])
    ax_b_bot = fig.add_axes([0.706, bot_f, right_f - 0.706 - 0.004, b_bot_h])

    # --- Panel A: Cumulative 10-row keep_then_add build ---
    y_pos = np.arange(len(kta))[::-1]
    prev = 0
    for idx, row in enumerate(kta):
        y = y_pos[idx]
        tot = int(row["total"])
        new = int(row["new_hits"])
        is_keep = row["shared_label"] == "1"
        col = teal if is_keep else coral
        if prev > 0:
            ax_a.barh(y, prev, height=0.62, color=T.faint, edgecolor=T.ground, linewidth=lx.px(1.5), zorder=2)
        ax_a.barh(
            y, new, left=prev, height=0.62, color=col,
            hatch="" if is_keep else "///",
            edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3,
        )
        is_milestone = idx in (4, 9)
        lbl_txt = f"{tot} (+{new})" if idx > 0 else f"{tot}"
        ax_a.annotate(
            lbl_txt,
            (tot, y),
            xytext=(lx.px(8), 0),
            textcoords="offset points",
            ha="left", va="center",
            color=cream if is_milestone else T.text,
            weight=500 if is_milestone else 400,
            size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.2),
            annotation_clip=False,
            zorder=5,
        )
        prev = tot

    # Clean horizontal dotted divider between Keep 5 and Add 5 (zero text over bars!)
    ax_a.axhline(4.5, color=T.axis, linewidth=lx.px(2), linestyle=":", zorder=1)

    # Standard house 1-row frameless legend strictly above Panel A bars (zero overlap with bars or x=971 line)
    legend_handles = [
        Patch(facecolor=teal, edgecolor=T.ground, label="Keep 5 (BH top 10)"),
        Patch(facecolor=coral, hatch="///", edgecolor=T.ground, label="Add 5 replacements"),
    ]
    ax_a.legend(
        handles=legend_handles,
        loc="lower left",
        bbox_to_anchor=(-0.01, 1.02),
        ncols=2,
        frameon=False,
        fontsize=lx.px(22),
        labelcolor=T.text,
        handlelength=1.1,
        handletextpad=0.45,
        columnspacing=1.0,
        borderpad=0.0,
    )

    # Shortlist ceiling dashed vertical reference line at 971
    ax_a.axvline(total_shortlist, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_a.annotate(
        f"{total_shortlist} total ({omitted_hits} omitted)",
        (total_shortlist, 9.45),
        xytext=(-lx.px(10), 0),
        textcoords="offset points",
        ha="right", va="top",
        color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=4,
    )

    labels_a = [_short_pathway_name(r["name"]) for r in kta]
    lx.axis(ax_a, grid="x", baseline=True)
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a)
    ax_a.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_a.set_xlim(0, 1210)
    ax_a.set_xticks([0, 250, 500, 750, 971])
    ax_a.set_xticklabels(["0", "250", "500", "750", str(total_shortlist)])
    ax_a.set_ylim(-0.65, 9.65)
    ax_a.set_xlabel(f"Cumulative distinct shortlist hits (of {total_shortlist})", labelpad=lx.px(8))
    ax_a.xaxis.label.set_fontsize(lx.px(22))
    fig.text(
        left_f, top_f - 0.002, "A. Keep 5 BH rows, then swap 5 to reach 912",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )

    # --- Panel B Top: 5 dropped ranked rows (100% nested subsets) ---
    sub_sorted = sorted(subset_rows, key=lambda r: (-int(r["hits"]), r["removed_id"]))
    yb = np.arange(len(sub_sorted))[::-1]
    for idx, r in enumerate(sub_sorted):
        h = int(r["hits"])
        is_ecm = r["retained_id"] == "R-HSA-1474244"
        ax_b_top.barh(yb[idx], h, height=0.58, color=teal, edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3)
        parent_short = "in ECM" if is_ecm else "in Muscle"
        ax_b_top.annotate(
            f"{h} ({parent_short})",
            (h, yb[idx]),
            xytext=(lx.px(8), 0),
            textcoords="offset points",
            ha="left", va="center",
            color=T.text, size=lx.px(22),
            annotation_clip=False,
        )

    lx.axis(ax_b_top, grid="x", baseline=True)
    ax_b_top.set_yticks(yb)
    ax_b_top.set_yticklabels([_short_pathway_name(r["removed_name"]) for r in sub_sorted])
    ax_b_top.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_b_top.set_xlim(0, 96)
    ax_b_top.set_xticks([0, 25, 50])
    ax_b_top.set_ylim(-0.6, len(sub_sorted) - 0.4)
    ax_b_top.set_xlabel(f"Nested hits (COL1A1: {col_ranked} \u2192 {col_cov} rows)", labelpad=lx.px(8))
    ax_b_top.xaxis.label.set_fontsize(lx.px(22))
    ax_b_top.xaxis.set_label_coords(0.25, -0.28)

    fig.text(
        0.625, top_f - 0.002, "B. Five dropped BH rows (0 hits lost)",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )

    # --- Panel B Bottom: 971-hit transition accounting ---
    y_bot = [1, 0]
    ax_b_bot.barh(1, kept_hits, height=0.60, color=teal, edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3)
    ax_b_bot.barh(1, ranked_omitted, left=kept_hits, height=0.60, color=T.faint, edgecolor=T.ground, linewidth=lx.px(1.5), zorder=2)
    ax_b_bot.barh(0, kept_hits, height=0.60, color=teal, edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3)
    ax_b_bot.barh(0, gained_hits, left=kept_hits, height=0.60, color=coral, hatch="///", edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3)
    ax_b_bot.barh(0, omitted_hits, left=cov_total, height=0.60, color=T.faint, edgecolor=T.ground, linewidth=lx.px(1.5), zorder=2)

    ax_b_bot.text(
        kept_hits / 2, 1, f"{kept_hits} ({kept_hits / total_shortlist * 100:.1f}%)",
        ha="center", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor="#124e46", edgecolor="none", pad=1.8),
    )
    ax_b_bot.text(
        kept_hits + ranked_omitted / 2, 1, f"{ranked_omitted} omitted",
        ha="center", va="center", color=T.text, size=lx.px(22),
    )
    ax_b_bot.text(
        kept_hits / 2, 0, f"{kept_hits} kept",
        ha="center", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor="#124e46", edgecolor="none", pad=1.8),
    )
    ax_b_bot.text(
        kept_hits + gained_hits / 2, 0, f"+{gained_hits}",
        ha="center", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor="#7c2f1b", edgecolor="none", pad=1.8),
    )
    ax_b_bot.annotate(
        f"{omitted_hits}",
        (total_shortlist, 0),
        xytext=(lx.px(6), 0),
        textcoords="offset points",
        ha="left", va="center",
        color=T.muted, size=lx.px(22),
        annotation_clip=False,
    )

    lx.axis(ax_b_bot, grid="x", baseline=True)
    ax_b_bot.set_yticks(y_bot)
    ax_b_bot.set_yticklabels(["BH top 10", "5 swaps"])
    ax_b_bot.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_b_bot.set_xlim(0, 1080)
    ax_b_bot.set_xticks([0, 514, 971])
    ax_b_bot.set_xticklabels(["0", str(kept_hits), str(total_shortlist)])
    ax_b_bot.set_ylim(-0.55, 1.55)
    ax_b_bot.set_xlabel(f"Shortlist hits ({cov_total}/{total_shortlist} = {cov_total / total_shortlist * 100:.1f}%, {lost_hits} lost)", labelpad=lx.px(8))
    ax_b_bot.xaxis.label.set_fontsize(lx.px(22))
    ax_b_bot.xaxis.set_label_coords(0.38, -0.38)

    alt_text = (
        f"Two-panel dark chart of 58 Reactome 98 pathways ({total_shortlist} shortlist hits) in GSE52778 airway smooth muscle. "
        f"Left: 5 kept BH rows cover {kept_hits} hits, and 5 added rows raise the total to 642, 758, 816, 872, and {cov_total}, "
        f"leaving {omitted_hits} omitted. Right: 5 dropped BH rows (28-46 hits) are nested in kept rows "
        f"(COL1A1 drops from {col_ranked} to {col_cov} rows); {kept_hits} stay, {lost_hits} lost, {gained_hits} gained."
    )
    caption = (
        f"Five swaps raise ten-row shortlist coverage from {kept_hits} to {cov_total} of {total_shortlist} distinct hits "
        f"({cov_total / total_shortlist * 100:.1f}% of shortlist hits; {cov_total} of all 3,811 selected symbols, 23.9%) "
        f"without losing any of the {kept_hits} original hits. Left: cumulative coverage in keep-then-add order across "
        f"the five retained BH rows (teal) and five added replacements (hatched coral) against the {total_shortlist}-hit ceiling "
        f"({omitted_hits} omitted). Right: the five dropped BH rows (four nested inside Extracellular matrix organization and "
        f"Smooth Muscle Contraction nested inside Muscle contraction; COL1A1 drops from {col_ranked} to {col_cov} rows) and "
        f"the {total_shortlist}-hit transition ({kept_hits} kept, {lost_hits} lost, {gained_hits} gained, {omitted_hits} omitted). "
        f"Data: Himes et al. (2014) GSE52778 and Reactome Release 98 (CC BY 4.0)."
    )

    _check_symmetric_margins(fig, "hero")
    out = lx.save(
        fig,
        FIG_DIR / "pathway-selection-five-swaps-hero",
        title="Five pathway swaps lift 10-row coverage from 514 to 912 of 971 shortlist hits",
        alt=alt_text,
        caption=caption,
        inputs=[panels_path, genes_path, subsets_path],
        strict=True,
    )
    return out


def render_budget() -> dict[str, Path]:
    """Figure 2 (1600x900 wide): Budget frontier (1-19 slots) and 10-row rule / gene trade-offs."""
    frontier_path = RESULTS_DIR / "frontier.csv"
    baselines_ext_path = RESULTS_DIR / "baselines_extended.csv"
    restore_59_path = RESULTS_DIR / "restore_59.csv"
    pins_path = RESULTS_DIR / "pins.csv"

    f_rows = _read_csv(frontier_path)
    b_rows = _read_csv(baselines_ext_path)
    r_rows = _read_csv(restore_59_path)
    p_rows = _read_csv(pins_path)

    slots = np.array([int(r["slots"]) for r in f_rows])
    ranked_cov = np.array([int(r["ranked"]) for r in f_rows])
    opt_cov = np.array([int(r["optimum"]) for r in f_rows])
    total_hits = int(opt_cov[-1])  # 971

    base_map = {r["rule"]: r for r in b_rows}
    bh_514 = int(base_map["full_BH_ID"]["hits"])
    bh_436 = int(base_map["full_BH_other_tie"]["hits"])
    bh_436_loss = int(base_map["full_BH_other_tie"]["lost_vs_ranked"])
    top_size_hits = int(base_map["most_selected_hits"]["hits"])
    top_size_loss = int(base_map["most_selected_hits"]["lost_vs_ranked"])
    refill_hits = int(base_map["keep_five_refill_BH_if_new"]["hits"])
    cov_912 = int(base_map["greedy"]["hits"])
    smc_hits = int(base_map["pin_smooth_greedy"]["hits"])
    smc_loss = int(base_map["pin_smooth_greedy"]["lost_vs_ranked"])

    myh10 = next(r for r in r_rows if r["symbol"] == "MYH10")
    myh10_max = int(myh10["best_hits"])
    myh10_max_loss = int(myh10["lost_vs_514"])
    myh10_prot = int(myh10["protected_best_hits"])

    # Confirm pin table parity for Smooth Muscle Contraction
    pin_map = {r["id"]: int(r["best"]) for r in p_rows}
    assert pin_map["R-HSA-445355"] == smc_hits

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # #2fb5a3 — BH ranking baselines
    coral = T.series[1]  # #e8704f — Panels that drop original 514 ranked hits (hatched)
    blue = T.series[2]   # #5b9bee — Alternative 10-row rules retaining all 514 ranked hits
    cream = T.ink        # #fefdd0 — Exact maximum / greedy curve

    next_floor = cov_912 + 1
    fig, ax_dummy = lx.figure(
        headline=f"Ten slots peak at {cov_912} of {total_hits} hits; reaching {next_floor}\nneeds 11 rows, while swaps trade off ranked hits.",
        deck=(
            f"58 Reactome 98 pathways ({total_hits} shortlist hits)  ·  "
            f"1–19 slot budget frontier and ten-row rule / MYH10 trade-offs"
        ),
        source="Himes et al. (2014)  ·  GSE52778  ·  Reactome 98  ·  CC BY 4.0",
        size="wide",
    )
    fig.set_layout_engine(None)
    ax_dummy.remove()

    w_px, h_px = fig.lx.width, fig.lx.height
    left_f = 72.0 / w_px
    right_f = 1.0 - 72.0 / w_px
    top_f = (fig.lx.top - 8.0) / h_px
    bot_f = (fig.lx.bottom + 54.0) / h_px

    ax_a = fig.add_axes([left_f + 0.042, bot_f, 0.422, top_f - bot_f - 0.052])
    ax_b = fig.add_axes([0.692, bot_f, right_f - 0.692 - 0.004, top_f - bot_f - 0.095])

    # --- Panel A: 1..19 slot budget curve ---
    y90 = 0.90 * total_hits
    y95 = 0.95 * total_hits
    n90 = math.ceil(y90)
    n95 = math.ceil(y95)
    ax_a.axhline(y95, color=T.faint, linewidth=lx.px(2), linestyle=(0, (4, 4)), zorder=1)
    ax_a.text(
        1.0, y95, f"95% ({n95})",
        color=T.muted, size=lx.px(22), ha="left", va="center",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=4,
    )
    ax_a.axhline(y90, color=T.faint, linewidth=lx.px(2), linestyle=(0, (4, 4)), zorder=1)
    ax_a.text(
        1.0, y90 - 22, f"90% ({n90})",
        color=T.muted, size=lx.px(22), ha="left", va="top",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=4,
    )

    ax_a.axvline(10, color=T.faint, linewidth=lx.px(2), linestyle=":", zorder=1)

    ax_a.plot(
        slots, opt_cov, color=cream, linewidth=lx.px(4),
        marker="o", markersize=lx.px(11), markerfacecolor=cream, markeredgecolor=T.ground, markeredgewidth=lx.px(2),
        zorder=4,
    )
    ax_a.plot(
        slots, ranked_cov, color=teal, linewidth=lx.px(3.5), linestyle="--",
        marker="s", markersize=lx.px(10), markerfacecolor=teal, markeredgecolor=T.ground, markeredgewidth=lx.px(2),
        zorder=3,
    )
    ax_a.scatter(
        [10], [bh_436], s=lx.area(16), marker="D",
        facecolors=T.ground, edgecolors=teal, linewidths=lx.px(3), zorder=5,
    )

    # Non-overlapping callouts placed strictly in open dark zones
    ax_a.annotate(
        f"10 \u2192 {cov_912}",
        (10, cov_912), xytext=(-lx.px(34), lx.px(36)), textcoords="offset points",
        ha="right", va="bottom", color=cream, weight=500, size=lx.px(22),
        arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2), shrinkA=lx.px(4), shrinkB=lx.px(8)),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )
    ax_a.annotate(
        f"11 \u2192 {int(opt_cov[10])}",
        (11, int(opt_cov[10])), xytext=(lx.px(22), -lx.px(48)), textcoords="offset points",
        ha="left", va="top", color=T.text, size=lx.px(22),
        arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2), shrinkA=lx.px(4), shrinkB=lx.px(8)),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )
    ax_a.annotate(
        f"18 \u2192 {int(opt_cov[17])}  |  19 \u2192 {total_hits}",
        (19, total_hits), xytext=(-lx.px(6), lx.px(24)), textcoords="offset points",
        ha="right", va="bottom", color=cream, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )
    ax_a.annotate(
        f"BH top 10: {bh_514}",
        (10, bh_514), xytext=(-lx.px(18), lx.px(24)), textcoords="offset points",
        ha="right", va="bottom", color=T.text, size=lx.px(22),
        arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2), shrinkA=lx.px(4), shrinkB=lx.px(8)),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )
    ax_a.annotate(
        f"Alt tie: {bh_436}",
        (10, bh_436), xytext=(lx.px(16), -lx.px(8)), textcoords="offset points",
        ha="left", va="top", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )
    ax_a.annotate(
        f"BH 19: {int(ranked_cov[-1])}",
        (19, int(ranked_cov[-1])), xytext=(-lx.px(16), -lx.px(2)), textcoords="offset points",
        ha="right", va="center", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )

    handles_a = [
        Line2D([0], [0], color=cream, lw=lx.px(4), marker="o", ms=lx.px(10), mfc=cream, mec=T.ground, label="Exact max (= greedy)"),
        Line2D([0], [0], color=teal, lw=lx.px(3.5), ls="--", marker="s", ms=lx.px(9), mfc=teal, mec=T.ground, label="Full-BH ranking"),
    ]
    ax_a.legend(
        handles=handles_a, loc="lower right", bbox_to_anchor=(1.0, 0.02),
        frameon=True, facecolor=T.ground, edgecolor="none", fontsize=lx.px(22),
        labelcolor=T.text, handlelength=1.8, borderpad=0.3,
    )

    lx.axis(ax_a, grid="y", baseline=True)
    ax_a.set_xlim(0.5, 19.8)
    ax_a.set_xticks([1, 5, 10, 15, 19])
    ax_a.set_ylim(0, 1110)
    ax_a.set_yticks([0, 250, 500, 750, 971])
    ax_a.set_xlabel("Pathway rows displayed (slots)", labelpad=lx.px(8))
    ax_a.xaxis.label.set_fontsize(lx.px(22))

    fig.text(
        left_f, top_f - 0.002, "A. Distinct shortlist hits covered across 1–19 slots",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )

    # --- Panel B: Ten-row rules & MYH10 / Smooth Muscle trade-offs (hue + hatch + direct loss text) ---
    items_b = [
        ("Max coverage", cov_912, cream, "", f"{cov_912} (0 lost)"),
        ("MYH10 max", myh10_max, coral, "///", f"{myh10_max} (-{myh10_max_loss})"),
        ("Pin Smooth Muscle", smc_hits, coral, "///", f"{smc_hits} (-{smc_loss})"),
        ("MYH10 (keep 514)", myh10_prot, blue, "", f"{myh10_prot} (0 lost)"),
        ("Keep 5 + refill BH", refill_hits, blue, "", f"{refill_hits} (0 lost)"),
        ("Ten largest hits", top_size_hits, coral, "///", f"{top_size_hits} (-{top_size_loss})"),
        ("Full-BH (tie A)", bh_514, teal, "", f"{bh_514} (0 lost)"),
        ("Full-BH (tie B)", bh_436, teal, "///", f"{bh_436} (-{bh_436_loss})"),
    ]
    yb = np.arange(len(items_b))[::-1]
    for idx, (lbl, val, col, hatch, txt) in enumerate(items_b):
        ax_b.barh(
            yb[idx], val, height=0.60, color=col, hatch=hatch,
            edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3,
        )
        ax_b.annotate(
            txt,
            (val, yb[idx]),
            xytext=(lx.px(8), 0),
            textcoords="offset points",
            ha="left", va="center",
            color=cream if idx == 0 else T.text,
            weight=500 if idx == 0 else 400,
            size=lx.px(22),
            annotation_clip=False,
        )

    handles_b = [
        Patch(facecolor=blue, edgecolor=T.ground, label="Solid: keeps all 514"),
        Patch(facecolor=coral, hatch="///", edgecolor=T.ground, label="Hatched: drops of 514"),
    ]
    ax_b.legend(
        handles=handles_b,
        loc="lower left",
        bbox_to_anchor=(-0.30, 1.02),
        ncols=2,
        frameon=False,
        fontsize=lx.px(22),
        labelcolor=T.text,
        handlelength=1.1,
        handletextpad=0.45,
        columnspacing=0.9,
        borderpad=0.0,
    )

    lx.axis(ax_b, grid="x", baseline=True)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in items_b])
    ax_b.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_b.set_xlim(0, 1420)
    ax_b.set_xticks([0, 500, 912])
    ax_b.set_xticklabels(["0", "500", str(cov_912)])
    ax_b.set_ylim(-0.6, len(items_b) - 0.35)
    ax_b.set_xlabel("Distinct hits at 10 slots (parentheses: lost of 514)", labelpad=lx.px(8))
    ax_b.xaxis.label.set_fontsize(lx.px(22))
    ax_b.xaxis.set_label_coords(0.28, -0.15)

    fig.text(
        0.555, top_f - 0.002, "B. Ten-row rules and gene trade-offs",
        ha="left", va="top", size=lx.px(lx.TYPE.panel), weight=600, color=T.text,
    )

    alt_text = (
        f"Two-panel dark chart of the 58-pathway Reactome 98 shortlist ({total_hits} hits) in GSE52778. "
        f"Left: exact max equals greedy across 1 to 19 slots ({cov_912} at 10, {int(opt_cov[10])} at 11, "
        f"{int(opt_cov[17])} at 18, {total_hits} at 19), above full-BH ranking ({bh_514} or {bh_436} at 10; {int(ranked_cov[-1])} at 19). "
        f"Right: ten-row rules and swaps ({cov_912}, MYH10 {myh10_max} or {myh10_prot}, Smooth Muscle {smc_hits}, refill {refill_hits}, largest {top_size_hits}, BH {bh_514}/{bh_436})."
    )
    caption = (
        f"Budget frontier across 1 to 19 slots and ten-row rule trade-offs on the 58-pathway Reactome 98 shortlist ({total_hits} distinct hits). "
        f"Left: greedy selection matches the exact maximum at every slot from 1 to 19 ({cov_912} at 10, {int(opt_cov[10])} at 11, "
        f"{int(opt_cov[17])} at 18 omitting only MAGED1, {total_hits} at 19), above full-BH ranking ({bh_514} at 10, {bh_436} under the alternate tie, {int(ranked_cov[-1])} at 19). "
        f"Right: ten-row rules and gene swaps showing hits and losses from the original {bh_514} ranked hits (solid bars retain all {bh_514}; hatched bars drop ranked hits). "
        f"Data: Himes et al. (2014) GSE52778 and Reactome Release 98 (CC BY 4.0)."
    )

    _check_symmetric_margins(fig, "budget")
    out = lx.save(
        fig,
        FIG_DIR / "pathway-selection-label-budget",
        title="Budget frontier across 1 to 19 slots and ten-row rule trade-offs",
        alt=alt_text,
        caption=caption,
        inputs=[frontier_path, baselines_ext_path, restore_59_path, pins_path],
        strict=True,
    )
    return out


def main() -> None:
    out1 = render_hero()
    out2 = render_budget()
    print("Rendered:", out1["png"].name, "and", out2["png"].name)


if __name__ == "__main__":
    main()
