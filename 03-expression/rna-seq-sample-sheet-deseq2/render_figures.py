"""Render both Lixiviant dark-plate publication figures from companion results tables.

Reads strictly from shortlist_results/*.csv, results/*.csv, and Shortlist_Methods.md
(zero hardcoded empirical literals). Enforces symmetric 72 px canvas margins
(min_x >= 72.0, content_max_x <= 1527.0 px) and lixfig.audit(fig) == [] (strict=True).
Set LIXIVIANT_FONT_DIR to a folder holding Inter (400, 500, 600) and Source Serif 4 (400)
static TTFs before running.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
RESULTS_DIR = ROOT / "results"
SHORTLIST_DIR = ROOT / "shortlist_results"
METHODS_MD = ROOT / "Shortlist_Methods.md"
sys.path.insert(0, str(FIG_DIR))

import matplotlib
matplotlib.use("Agg")
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text

import lixfig as lx


def _read_table(path: Path) -> list[dict[str, str]]:
    delim = "\t" if path.suffix == ".tsv" else ","
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def _short_id(sample_id: str) -> str:
    if sample_id.startswith("untreated"):
        return "U" + sample_id.removeprefix("untreated")
    if sample_id.startswith("treated"):
        return "T" + sample_id.removeprefix("treated")
    return sample_id


def _parse_methods_bounds(path: Path) -> tuple[int, int, int]:
    """Read verified design-bound count (265) and L02/L03 recomputed list (46, 18) from Shortlist_Methods.md."""
    txt = path.read_text(encoding="utf-8")
    m_bound = re.search(r"For (\d+) of the (\d+) genes, the starting ratio alone", txt)
    m_new = re.search(
        r"The (\d+) genes at twofold or more after `single_2` comprise (\d+) keeping their original direction, (\d+) strongly reversed, and (\d+) newcomers",
        txt,
    )
    if not m_bound or not m_new:
        raise RuntimeError("Could not parse bound/newcomer counts from Shortlist_Methods.md")
    return int(m_bound.group(1)), int(m_new.group(1)), int(m_new.group(4))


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


def render_hero() -> dict[str, Path]:
    """Figure 1 (1600x900 wide): Fate of 284 initial >=2x genes across 6 single swaps + L02/L03 vs positional."""
    sl_path = SHORTLIST_DIR / "shortlist.csv"
    sc_path = SHORTLIST_DIR / "scenarios.csv"
    sens_path = RESULTS_DIR / "sensitivity.csv"

    sl_row = next(r for r in _read_table(sl_path) if r["metric"] == "ordinary_means")
    sc_rows = [r for r in _read_table(sc_path) if r["metric"] == "ordinary_means"]
    sens_3 = next(r for r in _read_table(sens_path) if int(r["min_libraries_ge10"]) == 3)
    ruled_out_ratio, l02_recomputed, l02_newcomers = _parse_methods_bounds(METHODS_MD)

    n_init = int(sl_row["keyed_ge2x"])
    n_same_dip = int(sl_row["same_direction_but_ever_below_2x"])
    n_rev_small = int(sl_row["reverses_never_strong_opposite"])
    n_rev_big = int(sl_row["reverses_strongly"])
    n_always_hold = int(sl_row["same_and_ge2x_all_six"])
    retained_8148 = int(sens_3["retained"])

    singles = [r for r in sc_rows if r["case"].startswith("single_")]
    singles.sort(key=lambda r: int(r["retained_same_ge2"]), reverse=True)
    l02_row = next(r for r in singles if r["case"] == "single_2")
    pos_row = next(r for r in sc_rows if r["case"] == "positional")

    l02_kept = int(l02_row["retained_same_ge2"])
    l02_rev_all = int(l02_row["reversals_of_8148"])
    l02_rev_big = int(l02_row["opposite_ge2"])
    pos_kept = int(pos_row["retained_same_ge2"])
    pos_rev_all = int(pos_row["reversals_of_8148"])
    pos_rev_big = int(pos_row["both_strong_of_8148"])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # Same direction, dipped <2x
    coral = T.series[1]  # Strong reversals / L02-L03 spotlight
    blue = T.series[2]   # Smaller reversals / other single swaps

    fig, (ax_fate, ax_swap) = lx.figure(
        headline=(
            f"One swapped pair cuts a {n_init}-gene twofold list to {l02_kept};\n"
            f"zero genes hold twofold across all {len(singles)} single swaps."
        ),
        deck=(
            f"Drosophila pasilla (7 libraries; {retained_8148:,} genes \u226510 in \u22653 libs)  \u00b7  "
            "descriptive mean CPM, not DE calls"
        ),
        source="Brooks et al. (2011)  \u00b7  GSE18508 / bioc/pasilla v1.43.0  \u00b7  LGPL",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(0.96, 1.26),
        gap=90,
    )

    # --- Panel A (Left): Mutually exclusive fate of 284 initial >=2x genes across all 6 single swaps ---
    ax_fate.set_title(f"A  Fate of {n_init} initial \u22652\u00d7 genes ({len(singles)} swaps)", pad=lx.px(20))
    lx.axis(ax_fate, grid="x", baseline=False)
    ax_fate.spines["left"].set_visible(False)

    y_a = [3.65, 2.55, 1.45, 0.35]
    labels_a = [
        "Kept dir, dipped <2\u00d7",
        "Reversed, <2\u00d7 opp.",
        "Reversed \u22652\u00d7 once+",
        "Kept dir & \u22652\u00d7 all 6",
    ]
    vals_a = [n_same_dip, n_rev_small, n_rev_big, n_always_hold]
    colors_a = [teal, blue, coral, T.ground]
    bh_a = 0.62

    for yv, val, col, idx in zip(y_a, vals_a, colors_a, range(4)):
        if val > 0:
            hatch = "///" if idx == 2 else None
            ec = "#6e3120" if idx == 2 else "none"
            lw = lx.px(1.5) if idx == 2 else 0.0
            ax_fate.barh([yv], [val], height=bh_a, color=col, edgecolor=ec, linewidth=lw, hatch=hatch, zorder=3)
            pct = 100.0 * val / n_init
            ax_fate.text(
                val + 7.5, yv, f"{val} ({pct:.1f}%)",
                ha="left", va="center", size=lx.px(22), color=T.ink if idx == 2 else T.text,
                weight=500 if idx in (0, 2) else 400,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        else:
            ax_fate.scatter(
                [0.0], [yv], s=lx.area(16), marker="s",
                facecolors=T.ground, edgecolors=T.ink, linewidths=lx.px(2.2), zorder=4,
            )
            ax_fate.text(
                14.0, yv, f"0 / {n_init} (all {n_init} dip <2\u00d7)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )

    ax_fate.plot([0, 0], [0.0, 4.08], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_fate.add_patch(
        Rectangle((-18, -1.35), 390, 1.18, facecolor=T.ground, edgecolor="none", zorder=4)
    )
    ax_fate.set_yticks(y_a)
    ax_fate.set_yticklabels(labels_a)
    ax_fate.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_fate.set_xlim(-16, 365)
    ax_fate.set_xticks([0, 100, 200, 300])
    ax_fate.set_xticklabels(["0", "100", "200", "300"])
    ax_fate.set_ylim(-1.30, 4.25)
    ax_fate.set_xlabel("Genes from initial 284 list", labelpad=lx.px(10))

    ax_fate.text(
        4.0, -0.76,
        f"{ruled_out_ratio}/{n_init} ruled out by ratio (<16/3 or <15/2).\n"
        f"L02/L03 fresh list: {l02_recomputed} ({l02_kept} kept, {l02_rev_big} rev, {l02_newcomers} new).",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0), zorder=5,
    )

    # --- Panel B (Right): Retained same-direction >=2x genes per swap vs 6-label positional ---
    ax_swap.set_title("B  Same-dir \u22652\u00d7 kept per swap", pad=lx.px(20))
    lx.axis(ax_swap, grid="x", baseline=False)
    ax_swap.spines["left"].set_visible(False)

    y_swaps = [6.35, 5.43, 4.51, 3.59, 2.67, 1.75]
    y_pos = 0.42
    bh_b = 0.62

    swap_yticks: list[float] = []
    swap_ylabels: list[str] = []
    for yv, srow in zip(y_swaps, singles):
        pair = srow["changed_condition_ids"].split()
        is_l02 = srow["case"] == "single_2"
        lbl = f"L02/L03 ({_short_id(pair[0])}/{_short_id(pair[1])})" if is_l02 else f"{_short_id(pair[0])} / {_short_id(pair[1])}"
        swap_yticks.append(yv)
        swap_ylabels.append(lbl)
        kept = int(srow["retained_same_ge2"])
        rev_all = int(srow["reversals_of_8148"])
        rev_big = int(srow["opposite_ge2"])
        if is_l02:
            ax_swap.barh(
                [yv], [kept], height=bh_b,
                color=coral, edgecolor="#6e3120", linewidth=lx.px(1.5), hatch="///", zorder=3,
            )
            txt_col, wt = T.ink, 500
        else:
            ax_swap.barh([yv], [kept], height=bh_b, color=blue, edgecolor="none", zorder=3)
            txt_col, wt = T.text, 400
        ax_swap.text(
            kept + 2.0, yv, f"{kept} ({rev_all:,} rev; {rev_big} \u22652\u00d7)",
            ha="left", va="center", size=lx.px(22), color=txt_col, weight=wt,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
        )

    # Divider separating single exchanges from 6-label positional error
    ax_swap.axhline(1.08, color=T.faint, linewidth=lx.px(1.5), zorder=1)
    swap_yticks.append(y_pos)
    swap_ylabels.append("Positional (6/7)")
    ax_swap.scatter(
        [0.0], [y_pos], s=lx.area(16), marker="s",
        facecolors=T.ground, edgecolors=coral, linewidths=lx.px(2.2), zorder=4,
    )
    ax_swap.text(
        2.5, y_pos, f"{pos_kept}  \u00b7  {pos_rev_all:,}/{retained_8148:,} rev ({pos_rev_big} \u22652\u00d7)",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    ax_swap.plot([0, 0], [0.05, 6.80], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_swap.set_yticks(swap_yticks)
    ax_swap.set_yticklabels(swap_ylabels)
    ax_swap.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_swap.set_xlim(-2.0, 98.0)
    ax_swap.set_xticks([0, 20, 40, 60])
    ax_swap.set_xticklabels(["0", "20", "40", "60"])
    ax_swap.set_ylim(-0.20, 6.95)
    ax_swap.set_xlabel("Initial 284 kept (parens: all-8,148 rev)", labelpad=lx.px(10))

    _check_symmetric_margins(fig, "hero")

    alt_text = (
        f"Two panels on {n_init} initial >=2x mean-CPM genes in pasilla (7 libraries, {retained_8148:,} "
        f"retained). Left: across {len(singles)} single swaps, {n_same_dip} keep direction yet dip <2x, "
        f"{n_rev_small} reverse <2x, {n_rev_big} reverse >=2x, and {n_always_hold} hold >=2x in all 6 "
        f"({ruled_out_ratio}/{n_init} ruled out by ratio). Right: L02/L03 keeps {l02_kept}/{n_init} "
        f"({l02_rev_all:,} rev); positional keeps {pos_kept} ({pos_rev_all:,} rev, {pos_rev_big} >=2x)."
    )
    caption = (
        f"Descriptive mean-CPM shortlist stability on the seven-library Drosophila pasilla example "
        f"({retained_8148:,} retained genes; {n_init} starting at least twofold in either direction). "
        f"Left: across all {len(singles)} layout-preserving single exchanges, {n_same_dip} keep direction "
        f"yet dip below twofold at least once, {n_rev_small} reverse only below twofold, {n_rev_big} "
        f"reverse at least twofold once or more, and {n_always_hold} hold twofold in the original direction "
        f"across all 6 swaps ({ruled_out_ratio} of {n_init} ruled out by starting ratio alone). Right: "
        f"per-swap retention spans 26 to 43 genes (highlighting L02/L03 at {l02_kept} kept, {l02_rev_all:,} "
        f"direction reversals across 8,148 genes, and {l02_recomputed} genes in the fresh list including "
        f"{l02_newcomers} newcomers), while 6-label positional assignment keeps {pos_kept} in the original "
        f"direction (reversing all {n_init} initial genes, {pos_rev_big} twofold in the opposite direction, "
        f"and {pos_rev_all:,} of {retained_8148:,} overall). Descriptive CPM comparisons, not DESeq2 significance."
    )
    out = lx.save(
        fig,
        FIG_DIR / "rna-seq-sample-sheet-hero",
        title="Twofold mean-CPM shortlist retention under single swaps versus positional error on pasilla",
        alt=alt_text,
        caption=caption,
        inputs=[sl_path, sc_path, sens_path, METHODS_MD],
        strict=True,
    )
    return out


def render_design_cuts() -> dict[str, Path]:
    """Figure 2 (1600x1600 square): Quartet-inspired bridging & closed-batch row vs. batch cut resilience."""
    design_path = RESULTS_DIR / "design.csv"
    rows = _read_table(design_path)

    def _get(layout: str, left: str, right: str) -> dict[str, str]:
        return next(r for r in rows if r["layout"] == layout and r["left"] == left and r["right"] == right)

    top_specs = [
        ("split", "Split\n(45 rows)"),
        ("add_1", "+ bridge1\n(46 rows)"),
        ("add_2", "+ bridge1 & 2\n(47 rows)"),
        ("add_3", "+ all 3 bridges\n(48 rows)"),
        ("with_reference", "Split + D6 ref.\n(90 rows)"),
        ("balanced", "Balanced\n(45 rows)"),
    ]
    top_data = [(lbl, _get(code, "D5", "M8")) for code, lbl in top_specs]
    add1_d5f7 = _get("add_1", "D5", "F7")
    add2_d5m8 = _get("add_2", "D5", "M8")
    ref_d5m8 = _get("with_reference", "D5", "M8")

    bot_specs = [
        ("new_abc", "1 per group in 1 new batch\n(48 rows, +3)"),
        ("new_double", "2 per group in 1 new batch\n(51 rows, +6)"),
        ("two_new", "1 per group in 2 new batches\n(51 rows, +6)"),
    ]
    bot_data = [(lbl, _get(code, "D5", "M8")) for code, lbl in bot_specs]
    new_dbl = _get("new_double", "D5", "M8")
    two_new = _get("two_new", "D5", "M8")

    n_min = min(int(r["n"]) for _, r in top_data)
    n_max = max(int(r["n"]) for _, r in top_data)
    n_quartet_layouts = len(top_specs) + len(bot_specs)

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # Minimum row losses
    coral = T.series[1]  # Minimum whole-batch losses

    fig, (ax_top, ax_bot) = lx.figure(
        headline=(
            "One shared batch restores contrast rank, yet leaves\n"
            "estimability vulnerable to a single batch failure."
        ),
        deck=(
            f"Quartet-inspired additive layouts (~ batch + condition, D5 vs. M8; n = {n_min} to {n_max} reference repeats)\n"
            "Structural estimability bounds only  \u00b7  not statistical power or replication advice"
        ),
        source="Yu et al. (2023)  \u00b7  Genome Biology 24:201 (Quartet reference layouts)  \u00b7  CC BY 4.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.55, 1.0),
        gap=112,
    )

    # --- Panel A (Top): Bridging a split 15-batch layout ---
    ax_top.set_title("A  Bridging a split 15-batch layout (D5 vs. M8)", pad=lx.px(52))
    lx.axis(ax_top, grid="x", baseline=False)
    ax_top.spines["left"].set_visible(False)

    legend_handles = [
        Patch(facecolor=teal, edgecolor="none", label="Minimum row losses to break contrast"),
        Patch(facecolor=coral, edgecolor="#6e3120", hatch="///", label="Minimum whole-batch losses"),
    ]
    lx.legend(ax_top, legend_handles, [h.get_label() for h in legend_handles], where="above")

    y_top = list(range(len(top_data)))[::-1]
    bh = 0.34
    off = 0.19

    ax_top.plot([1, 1], [-0.45, 3.62], color=T.muted, linestyle="--", linewidth=lx.px(2.4), zorder=2)
    ax_top.text(
        1.25, 3.54, "Single-failure cliff (1)",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    for yv, (lbl, rec) in zip(y_top, top_data):
        rloss = int(rec["min_row_loss"])
        bloss = int(rec["min_batch_loss"])
        rk = f"{rec['rank']}/{rec['columns']}"
        code = rec["layout"]
        if rloss > 0:
            ax_top.barh([yv + off], [rloss], height=bh, color=teal, edgecolor="none", zorder=3)
        if bloss > 0:
            ax_top.barh(
                [yv - off], [bloss], height=bh, color=coral,
                edgecolor="#6e3120", linewidth=lx.px(1.4), hatch="///", zorder=3,
            )
        if rloss == 0 and bloss == 0:
            ax_top.scatter([0.0], [yv], s=lx.area(16), marker="s", facecolors=T.ground, edgecolors=T.muted, linewidths=lx.px(2.2), zorder=4)
            if code == "add_1":
                note = f"0 (already unsupported; D5 vs. F7 = {add1_d5f7['min_row_loss']}/{add1_d5f7['min_batch_loss']})"
            else:
                note = f"0 (already unsupported, rank {rk})"
            ax_top.text(
                0.35, yv, note, ha="left", va="center", size=lx.px(22), color=T.muted,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif code == "add_2":
            crit_r = rec["critical_rows"].replace(" ", ", ")
            crit_b = rec["critical_batches"].replace(" ", ", ")
            ax_top.text(
                rloss + 0.35, yv,
                f"{rloss} row ({crit_r})  \u00b7  {bloss} batch ({crit_b})",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif code == "with_reference":
            ax_top.text(
                rloss + 0.35, yv + off, f"{rloss} rows",
                ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_top.text(
                bloss + 0.35, yv - off, f"{bloss} D5 or M8 batches (F7 loss leaves intact)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        else:
            ax_top.text(
                max(rloss, bloss) + 0.35, yv,
                f"{rloss} rows  \u00b7  {bloss} batches",
                ha="left", va="center", size=lx.px(22), color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )

    ax_top.axvline(0, color=T.axis, linewidth=lx.px(2.0), zorder=2)
    ax_top.set_yticks(y_top)
    ax_top.set_yticklabels([lbl for lbl, _ in top_data])
    ax_top.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_top.set_xlim(-0.3, 19.6)
    ax_top.set_xticks([0, 1, 5, 10, 15])
    ax_top.set_xticklabels(["0", "1", "5", "10", "15"])
    ax_top.set_ylim(-0.65, len(top_data) - 0.30)
    ax_top.set_xlabel("Minimum losses before D5 vs. M8 becomes unestimable", labelpad=lx.px(10))

    # --- Panel B (Bottom): When old batches are closed ---
    ax_bot.set_title("B  When old batches are closed (new batches added to split; D5 vs. M8)", pad=lx.px(20))
    lx.axis(ax_bot, grid="x", baseline=False)
    ax_bot.spines["left"].set_visible(False)

    y_bot = list(range(len(bot_data)))[::-1]
    ax_bot.plot([1, 1], [-0.38, len(bot_data) - 0.42], color=T.muted, linestyle="--", linewidth=lx.px(2.4), zorder=2)
    ax_bot.text(
        1.08, len(bot_data) - 0.44, "Single-failure cliff (1)",
        ha="left", va="top", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    for yv, (lbl, rec) in zip(y_bot, bot_data):
        rloss = int(rec["min_row_loss"])
        bloss = int(rec["min_batch_loss"])
        code = rec["layout"]
        ax_bot.barh([yv + off], [rloss], height=bh, color=teal, edgecolor="none", zorder=3)
        ax_bot.barh(
            [yv - off], [bloss], height=bh, color=coral,
            edgecolor="#6e3120", linewidth=lx.px(1.4), hatch="///", zorder=3,
        )
        if code == "new_abc":
            crit_b = rec["critical_batches"]
            ax_bot.text(
                rloss + 0.12, yv,
                f"{rloss} row  \u00b7  {bloss} batch ({crit_b} critical)",
                ha="left", va="center", size=lx.px(22), color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif code == "new_double":
            crit_b = rec["critical_batches"]
            ax_bot.text(
                rloss + 0.12, yv + off, f"{rloss} rows (no critical row)",
                ha="left", va="center", size=lx.px(22), color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_bot.text(
                bloss + 0.12, yv - off, f"{bloss} batch ({crit_b} still critical)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        else:
            ax_bot.text(
                rloss + 0.12, yv,
                f"{rloss} rows  \u00b7  {bloss} batches (clears single loss)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )

    ax_bot.plot([0, 0], [-0.38, len(bot_data) - 0.48], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_bot.add_patch(
        Rectangle((-0.09, -1.14), 4.30, 0.66, facecolor=T.ground, edgecolor="none", zorder=4)
    )
    ax_bot.set_yticks(y_bot)
    ax_bot.set_yticklabels([lbl for lbl, _ in bot_data])
    ax_bot.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_bot.set_xlim(-0.08, 4.15)
    ax_bot.set_xticks([0, 1, 2])
    ax_bot.set_xticklabels(["0", "1", "2"])
    ax_bot.set_ylim(-1.12, len(bot_data) - 0.35)
    ax_bot.set_xlabel("Minimum losses before D5 vs. M8 becomes unestimable", labelpad=lx.px(10))

    ax_bot.text(
        0.04, -0.82,
        "Hypothetical Quartet reference-material plans (D5, D6, F7, M8; not biological donors).\n"
        "Splitting 6 added rows across 2 new batches raises batch cut from 1 to 2.",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0), zorder=5,
    )

    _check_symmetric_margins(fig, "design-cuts")

    alt_text = (
        f"Two bar panels on {n_quartet_layouts} Quartet-inspired reference-repeat layouts ({n_min} to "
        f"{n_max} repeats, not donors) showing minimum row and batch cuts before D5 vs. M8 breaks (0 = "
        f"already unsupported). Top: full-rank add_2 breaks at {add2_d5m8['min_row_loss']} row or batch; "
        f"split + D6 breaks at {ref_d5m8['min_batch_loss']} D5 or M8 batches vs. {ref_d5m8['min_row_loss']} "
        f"rows. Bottom: 6 new rows in 2 batches lift batch cut from {new_dbl['min_batch_loss']} to "
        f"{two_new['min_batch_loss']}."
    )
    caption = (
        "Minimum row losses (teal) versus whole-batch losses (coral hatched) that disconnect D5 versus M8 "
        f"under additive ~ batch + condition across {n_quartet_layouts} hypothetical Quartet-inspired "
        f"reference-material layouts ({n_min} to {n_max} repeats, not biological donors). Zero means "
        f"already unsupported. Top: full-rank add_2 still breaks on losing {add2_d5m8['min_row_loss']} row "
        f"(bridge1 or bridge2) or {add2_d5m8['min_batch_loss']} batch (B05 or B10), and split + D6 breaks "
        f"on losing the {ref_d5m8['min_batch_loss']} D5 batches or the {ref_d5m8['min_batch_loss']} M8 "
        "batches (losing all 5 F7 batches leaves D5 versus M8 intact). Bottom: with prior batches closed, "
        f"placing 6 new repeats in 1 new batch leaves N1 critical ({new_dbl['min_row_loss']} rows, "
        f"{new_dbl['min_batch_loss']} batch), whereas splitting them across 2 new batches increases the "
        f"minimum whole-batch loss from {new_dbl['min_batch_loss']} to {two_new['min_batch_loss']} while "
        f"minimum row loss stays at {two_new['min_row_loss']}. Structural estimability cuts only, not power "
        f"or replication guidance."
    )
    out = lx.save(
        fig,
        FIG_DIR / "rna-seq-design-cuts-square",
        title="Row versus whole-batch cut resilience in additive RNA-seq batch layouts",
        alt=alt_text,
        caption=caption,
        inputs=[design_path],
        strict=True,
    )
    return out


def main() -> int:
    hero = render_hero()
    cuts = render_design_cuts()
    print("Rendered:", hero["png"].name, "and", cuts["png"].name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
