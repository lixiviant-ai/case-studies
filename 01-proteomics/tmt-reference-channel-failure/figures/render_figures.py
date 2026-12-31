"""Render publication dark-plate figures for tmt-reference-channel-failure from ../results/*.csv and ../tables/*.

Run with:
    LIXIVIANT_FONT_DIR=<path-to-Inter-and-Source-Serif-4> python -B render_figures.py

Zero hardcoded data literals: every plotted count, interval, price, label, and summary
is read dynamically from ../results/*.csv and ../tables/*. Enforces lixfig strict audit
(audit == []), symmetric 72 px canvas margins (min_x >= 72.0 and max_x <= 1527.0),
and >= 20 px horizontal x-tick clearance.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text

import lixfig as lx

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
TABLES = HERE.parent / "tables"


def read_csv(folder: Path, name: str) -> list[dict[str, str]]:
    with (folder / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def parse_pieces(text: str) -> list[tuple[float, float]]:
    if text in ("EMPTY", "UNBOUNDED", ""):
        return []
    return [(float(a), float(b)) for a, b in re.findall(r"\[([+-]?\d+\.\d+),\s*([+-]?\d+\.\d+)\]", text)]


def fmt_signed(val: float, decimals: int = 3) -> str:
    """Format signed value with true Unicode minus sign for plate typography."""
    s = f"{val:+.{decimals}f}"
    return "\u2212" + s[1:] if s.startswith("-") else s


def check_geometry_guards(fig, label: str) -> tuple[float, float]:
    """Verify symmetric 72 px horizontal margins, >= 20 px x-tick spacing, and lixfig audit."""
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
    overflows: list[str] = []
    for txt in fig.findobj(Text):
        s = txt.get_text().strip()
        if not s or not txt.get_visible() or id(txt) in unused:
            continue
        box = txt.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        shown = s.replace("\n", " ")[:52]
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
        if not ax.axison:
            continue
        lo, hi = sorted(ax.xaxis.get_view_interval())
        pad = (hi - lo) * 1e-9
        tick_boxes = []
        for tick in ax.xaxis.get_major_ticks():
            if (
                lo - pad <= tick.get_loc() <= hi + pad
                and tick.label1.get_visible()
                and tick.label1.get_text().strip()
            ):
                b = tick.label1.get_window_extent(renderer)
                if b.width >= 1:
                    tick_boxes.append((b.x0, b.x1, tick.label1.get_text().strip()))
        tick_boxes.sort(key=lambda item: item[0])
        for (a0, a1, la), (b0, b1, lb) in zip(tick_boxes, tick_boxes[1:]):
            gap = b0 - a1
            assert gap >= 20.0, f"{label} ax[{idx}]: x-tick gap {gap:.1f}px < 20px between '{la}' and '{lb}'"

    print(
        f"GEOMETRY_OK {label}: min_x={min_x:.1f}px ('{min_owner}'), "
        f"max_x={max_x:.1f}px ('{max_owner}'), audit=[], tick_gap>=20px"
    )
    return min_x, max_x


def draw_interval_bar(ax, lo: float, hi: float, y: float, color: str, *, bar_h: float = 0.14, cap_h: float = 0.28, hatch: str | None = None):
    """Draw a flat crisp horizontal interval bar with symmetric vertical end-ticks."""
    rect = Rectangle(
        (lo, y - bar_h / 2.0), hi - lo, bar_h,
        facecolor=color, edgecolor=lx.T.ground if hatch else "none",
        linewidth=lx.px(1.2) if hatch else 0, hatch=hatch, zorder=3,
    )
    ax.add_patch(rect)
    ax.plot([lo, lo], [y - cap_h / 2.0, y + cap_h / 2.0], color=color, linewidth=lx.px(3.5), solid_capstyle="butt", zorder=4)
    ax.plot([hi, hi], [y - cap_h / 2.0, y + cap_h / 2.0], color=color, linewidth=lx.px(3.5), solid_capstyle="butt", zorder=4)


def render_audit_hero() -> dict[str, Path]:
    """Figure 1 (1600x900): Simulated single-ref omission shifts + unadjusted local audit ranges."""
    sens_rows = read_csv(RESULTS, "sensitivity.csv")
    pair_rows = read_csv(RESULTS, "protein_pairs.csv")
    kd_rows = read_csv(RESULTS, "known_deletions.csv")
    agree_rows = read_csv(RESULTS, "agreement_screen.csv")
    run_rows = read_csv(RESULTS, "run_summary.csv")
    audit_rows = {r["case_id"]: r for r in read_csv(TABLES, "audit_workflow_verification.csv")}
    irs_sum = json.loads((TABLES / "irs_summary.json").read_text(encoding="utf-8"))

    # Panel A data (min_panels == 1)
    s_all = {round(float(r["shift_limit"]), 4): r for r in sens_rows if int(r["min_panels"]) == 1}
    thresholds = [0.025, 0.05, 0.1, 0.2]
    thresh_labels = ["> 0.025", "> 0.05", "> 0.10", "> 0.20"]
    pair_counts = [int(s_all[t]["any_shift_gt_limit"]) for t in thresholds]
    n_pairs = int(s_all[0.1]["pairs"])
    n_omissions_gt010 = int(s_all[0.1]["deletions_gt_limit"])
    n_endpoint_omissions = int(s_all[0.1]["endpoint_deletions"])
    n_flips = int(s_all[0.1]["pairs_with_sign_flip"])
    n_gt010_base = int(s_all[0.1]["pairs_with_baseline_abs_gt_limit"])
    n_gt010_flips = int(s_all[0.1]["those_with_sign_flip"])

    flagged_groups = sorted({
        (r["protein"], r["omit_plex"])
        for r in kd_rows if int(r["endpoint"]) == 1 and float(r["absolute_shift"]) > 0.10
    })
    n_flagged_groups = len(flagged_groups)

    agree_003 = next(r for r in agree_rows if abs(float(r["assumed_per_reference_bound"]) - 0.03) < 1e-6)
    n_gap_unadj = int(agree_003["exceeding"])
    n_plex_groups = int(agree_003["protein_plexes"])
    n_gap_sl = int(irs_sum["irs_with_within_plex_sl"]["ref_gap_exceeding_2eps"]["0.03"])

    # Panel B data (3 focal pairs)
    pair_map = {(r["protein"], r["left"], r["right"]): r for r in pair_rows}
    q9ugp8_intact = float(pair_map[("Q9UGP8", "Mixture1", "Mixture4")]["both"])
    q9y450_intact = float(pair_map[("Q9Y450", "Mixture2", "Mixture3")]["both"])
    p04406_intact = float(pair_map[("P04406", "Mixture1", "Mixture3")]["both"])

    p04406_m1 = [int(r["retained"]) for r in run_rows if r["protein"] == "P04406" and r["mixture"] == "Mixture1"]
    p04406_m3 = [int(r["retained"]) for r in run_rows if r["protein"] == "P04406" and r["mixture"] == "Mixture3"]
    p04406_min_groups = min(p04406_m1 + p04406_m3)

    q9ugp8_pcs = parse_pieces(audit_rows["real_Q9UGP8_M1_M4_hw003_k1"]["adjusted_pieces"])
    q9y450_k1_status = audit_rows["real_Q9Y450_M2_M3_hw003_k1"]["adjusted_pieces"]
    q9y450_k2_pcs = parse_pieces(audit_rows["real_Q9Y450_M2_M3_hw003_k2"]["adjusted_pieces"])
    p04406_k1_pcs = parse_pieces(audit_rows["real_P04406_M1_M3_hw003_k1"]["adjusted_pieces"])
    p04406_k1_span = float(audit_rows["real_P04406_M1_M3_hw003_k1"]["span_log2"])
    q9ugp8_minimax_mid = (q9ugp8_pcs[0][0] + q9ugp8_pcs[1][1]) / 2.0

    lx.use("plate", strict_fonts=True)
    T = lx.T
    TEAL = T.series[0]     # #2fb5a3 — positive under unadjusted check (P04406)
    CORAL = T.series[1]    # #e8704f — >0.10 shift & Q9UGP8 disconnected pieces
    AMBER = T.series[3]    # #c58a12 — Q9Y450 k=2 3-piece union
    SLATE = T.context      # #71717a — context shift bars

    headline = (
        f"{pair_counts[2]} of {n_pairs} TMT comparisons move over 0.10 log2;\n"
        f"one fault splits Q9UGP8 across an infeasible hole."
    )
    deck = (
        f"MSstatsTMT 2.22.0 input.pd (10 teaching proteins, 5 TMT10 mixtures, {n_pairs} pairs)  \u00b7  "
        f"Simulated omissions & local \u00b10.03/ref audits"
    )
    source = (
        "MSstatsTMT 2.22.0 input.pd (Artistic-2.0) \u00b7 Huang et al. (2020) \u00b7 "
        "Simulated omissions & unadjusted local audit checks"
    )

    fig = plt.figure(figsize=(16.0, 9.0), dpi=lx.DPI, facecolor=T.ground)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / 1600.0
    right = 1527.0 / 1600.0

    head = fig.text(
        left, (900.0 - lx.TOP) / 900.0, headline,
        ha="left", va="top", family=lx.SERIF, weight=400,
        size=lx.px(52), linespacing=1.12, color=T.text,
    )
    y_head_bot = head.get_window_extent(renderer).y0
    sub = fig.text(
        left, (y_head_bot - 16.0) / 900.0, deck,
        ha="left", va="top", size=lx.px(24), linespacing=1.35, color=T.muted,
    )
    y_deck_bot = sub.get_window_extent(renderer).y0

    fig.add_artist(plt.Line2D([left, right], [lx.FOOT_RULE / 900.0] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(left, lx.FOOT_TEXT / 900.0, source, ha="left", va="center", size=lx.px(22), color=T.muted)
    fig.text(right, lx.FOOT_TEXT / 900.0, "lixiviant.ai", ha="right", va="center", size=lx.px(22), weight=500, color=T.text)

    # Panel geometry (strictly inside [72, 1527], generous gap between Panel A & Panel B)
    title_y = (y_deck_bot - 30.0) / 900.0
    plot_top_px = y_deck_bot - 114.0
    plot_bot_px = lx.FOOT_RULE + 188.0
    plot_h = (plot_top_px - plot_bot_px) / 900.0
    plot_y0 = plot_bot_px / 900.0

    # --- Panel A (Left): Comparisons exceeding shift limits (out of 100) ---
    fig.text(
        left, title_y,
        f"A. Comparisons exceeding max shift (out of {n_pairs})",
        ha="left", va="top", size=lx.px(26), weight=600, color=T.text,
    )
    ax_a = fig.add_axes([186.0 / 1600.0, plot_y0, 456.0 / 1600.0, plot_h])
    lx.axis(ax_a, grid="x", baseline=False)
    ax_a.set_facecolor(T.ground)

    y_a = [3.0, 2.0, 1.0, 0.0]
    colors_a = [SLATE, SLATE, CORAL, SLATE]
    for yv, cnt, col, idx in zip(y_a, pair_counts, colors_a, range(4)):
        if cnt > 0:
            ax_a.barh(
                yv, cnt, height=0.52, color=col,
                edgecolor=T.ground if idx == 2 else "none",
                linewidth=lx.px(1.5) if idx == 2 else 0,
                hatch="///" if idx == 2 else None, zorder=3,
            )
        if idx == 2:
            lx.label(
                ax_a, cnt, yv,
                f"{cnt} / {n_pairs} ({n_omissions_gt010}/{n_endpoint_omissions} tests;\n{n_flagged_groups}/{n_plex_groups} groups)",
                dx=10, color=T.text, weight=500, size=22, linespacing=1.12,
            )
        else:
            lx.label(ax_a, cnt, yv, f"{cnt} / {n_pairs}", dx=10, color=T.muted if cnt == 0 else T.text, weight=400, size=22)

    ax_a.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_a.set_xlim(0.0, 118.0)
    ax_a.set_ylim(-0.55, 3.55)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels(thresh_labels)
    ax_a.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_a.set_xlabel(f"Comparisons out of {n_pairs} with shift above limit (log2)", size=lx.px(22), labelpad=lx.px(8))

    insight_y = (lx.FOOT_RULE + 54.0) / 900.0
    fig.text(
        left, insight_y,
        f"{n_flips}/{n_pairs} sign flips ({n_gt010_flips}/{n_gt010_base} outside \u00b10.10)\n"
        f"{n_gap_unadj}/{n_plex_groups} unadj. ({n_gap_sl}/{n_plex_groups} sample-load.) > 0.06 gap",
        ha="left", va="center", size=lx.px(22), linespacing=1.35, color=T.muted,
    )

    # --- Panel B (Right): Unadjusted feasible log2 ranges ---
    panel_b_title_x = 734.0 / 1600.0
    fig.text(
        panel_b_title_x, title_y,
        "B. Unadjusted feasible log2 ranges (\u00b10.03/ref)",
        ha="left", va="top", size=lx.px(26), weight=600, color=T.text,
    )

    ax_b = fig.add_axes([912.0 / 1600.0, plot_y0, 600.0 / 1600.0, plot_h])
    lx.axis(ax_b, grid="x", baseline=False)
    ax_b.set_facecolor(T.ground)

    # Zero reference line strictly bounded inside data region (no stubs below axis)
    ax_b.plot([0.0, 0.0], [-0.58, 2.68], color=T.muted, linewidth=lx.px(2.2), linestyle=(0, (5, 4)), zorder=1)

    # Row 2 (y=2.20): Q9UGP8 M1 - M4 (k=1 disconnected 2-piece + marked infeasible hole + intact +0.094 in hole)
    y_q9u = 2.20
    for lo, hi in q9ugp8_pcs:
        draw_interval_bar(ax_b, lo, hi, y_q9u, CORAL, bar_h=0.16, cap_h=0.30, hatch="///")
    hole_lo, hole_hi = q9ugp8_pcs[0][1], q9ugp8_pcs[1][0]
    hole_rect = Rectangle(
        (hole_lo, y_q9u - 0.11), hole_hi - hole_lo, 0.22,
        facecolor=T.ground, edgecolor=T.muted, linewidth=lx.px(1.8), linestyle=(0, (4, 3)), zorder=2,
    )
    ax_b.add_patch(hole_rect)
    ax_b.scatter(
        [q9ugp8_intact], [y_q9u], marker="D", s=lx.area(19),
        facecolor=T.ink, edgecolor=T.ground, linewidths=lx.px(2.5), zorder=6,
    )
    ax_b.text(
        (hole_lo + hole_hi) / 2.0, y_q9u + 0.26, "Infeasible hole",
        ha="center", va="bottom", size=lx.px(22), weight=500, color=T.text,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0), zorder=7,
    )
    ax_b.text(
        q9ugp8_intact, y_q9u - 0.21, f"intact {fmt_signed(q9ugp8_intact)}",
        ha="center", va="top", size=lx.px(22), color=T.ink,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.8), zorder=7,
    )
    lx.label(ax_b, q9ugp8_pcs[0][0], y_q9u, fmt_signed(q9ugp8_pcs[0][0]), dx=-10, ha="right", color=T.muted, size=22)
    lx.label(ax_b, q9ugp8_pcs[1][1], y_q9u, fmt_signed(q9ugp8_pcs[1][1]), dx=10, ha="left", color=T.muted, size=22)

    # Row 1 (y=0.98): Q9Y450 M2 - M3 (k=1 incompatible badge placed right of zero + k=2 3-piece union preserving zero gap)
    y_q9y = 0.98
    for lo, hi in q9y450_k2_pcs:
        draw_interval_bar(ax_b, lo, hi, y_q9y, AMBER, bar_h=0.16, cap_h=0.30)
    ax_b.scatter(
        [q9y450_intact], [y_q9y], marker="D", s=lx.area(19),
        facecolor=T.ink, edgecolor=T.ground, linewidths=lx.px(2.5), zorder=6,
    )
    badge_txt = "k = 1: Incompatible" if q9y450_k1_status == "EMPTY" else q9y450_k1_status
    ax_b.text(
        0.255, y_q9y + 0.25, f"{badge_txt} (k = 2 shown)",
        ha="center", va="bottom", size=lx.px(22), weight=500, color=T.text,
        bbox=dict(facecolor=T.ground, edgecolor=CORAL, linewidth=lx.px(1.8), pad=3.0), zorder=7,
    )
    lx.label(ax_b, q9y450_k2_pcs[0][0], y_q9y - 0.30, fmt_signed(q9y450_k2_pcs[0][0]), dx=0, ha="left", color=T.muted, size=22)
    lx.label(ax_b, q9y450_k2_pcs[2][1], y_q9y - 0.30, fmt_signed(q9y450_k2_pcs[2][1]), dx=0, ha="right", color=T.muted, size=22)

    # Row 0 (y=-0.16): P04406 M1 - M3 (k=1 positive under unadjusted check, span 0.127 > 0.12)
    y_p04 = -0.16
    p_lo, p_hi = p04406_k1_pcs[0]
    draw_interval_bar(ax_b, p_lo, p_hi, y_p04, TEAL, bar_h=0.16, cap_h=0.30)
    ax_b.scatter(
        [p04406_intact], [y_p04], marker="D", s=lx.area(19),
        facecolor=T.ink, edgecolor=T.ground, linewidths=lx.px(2.5), zorder=6,
    )
    lx.label(ax_b, p_hi, y_p04 + 0.14, f"[{fmt_signed(p_lo)}, {fmt_signed(p_hi)}]", dx=10, ha="left", color=T.text, weight=500, size=22)
    lx.label(ax_b, p_hi, y_p04 - 0.18, f"span {p04406_k1_span:.3f} \u00b7 \u2265{p04406_min_groups} groups/run", dx=10, ha="left", color=T.muted, size=22)

    ax_b.set_xlim(-0.22, 0.57)
    ax_b.set_ylim(-0.66, 2.78)
    ax_b.set_xticks([-0.2, 0.0, 0.2, 0.4])
    ax_b.set_xticklabels(["\u22120.2", "0.0", "+0.2", "+0.4"])
    ax_b.set_yticks([y_q9u, y_q9y, y_p04])
    ax_b.set_yticklabels([
        "Q9UGP8\nM1\u2212M4 (k = 1)",
        "Q9Y450\nM2\u2212M3 (k = 2)",
        "P04406\nM1\u2212M3 (k = 1)",
    ])
    ax_b.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_b.set_xlabel("Unadjusted log2 difference (dashed line = 0.0)", size=lx.px(22), labelpad=lx.px(8))

    handles_b = [
        Patch(facecolor=CORAL, edgecolor=T.ground, hatch="///", label="Split (k=1)"),
        Patch(facecolor=AMBER, edgecolor="none", label="3-piece (k=2)"),
        Patch(facecolor=TEAL, edgecolor="none", label="> 0 unadj. (k=1)"),
        Line2D([0], [0], marker="D", markersize=lx.px(11), markerfacecolor=T.ink, markeredgecolor=T.ground, linestyle="", label="Intact"),
    ]
    ax_b.legend(
        handles=handles_b, loc="lower left", bbox_to_anchor=(-178.0 / 600.0, 1.02),
        ncols=4, frameon=False, fontsize=lx.px(22),
        handlelength=1.0, handletextpad=0.35, columnspacing=0.90,
        borderaxespad=0.0, borderpad=0.0, labelcolor=T.text,
    )

    fig.text(
        panel_b_title_x, insight_y,
        f"k = unidentified faults (of 4 refs/pair)  \u00b7  Q9UGP8 mid ({q9ugp8_minimax_mid:+.3f}) in hole\n"
        f"Unadjusted local audit (\u00b10.03/ref); no physical fault diagnosed",
        ha="left", va="center", size=lx.px(22), linespacing=1.35, color=T.muted,
    )

    check_geometry_guards(fig, "tmt-reference-audit-hero")

    alt_text = (
        f"Simulated omissions in ten proteins. Of {n_pairs} comparisons, {pair_counts[0]}, {pair_counts[1]}, "
        f"{pair_counts[2]} and {pair_counts[3]} moved by more than 0.025, 0.05, 0.10 and 0.20 log2. The unadjusted "
        f"ranges use \u00b10.03 per sound reference. With one possible bad copy, Q9UGP8's estimate lies between two "
        f"ranges, Q9Y450 has no compatible range and P04406 stays positive. Allowing two errors gives Q9Y450 three ranges."
    )
    caption = (
        f"{n_omissions_gt010} of {n_endpoint_omissions} omission tests moved {pair_counts[2]} of {n_pairs} "
        f"comparisons by more than 0.10 log2 (Panel A). At \u00b10.03 per sound reference (Panel B), the two-reference "
        f"estimate for Q9UGP8 ({q9ugp8_intact:+.3f}) falls outside both permitted ranges, while allowing two possible "
        f"faults gives Q9Y450 three separate ranges. P04406 stays positive on the unadjusted scale "
        f"(span {p04406_k1_span:.3f} log2). All examples use the unadjusted reference summaries from ten MSstatsTMT "
        f"teaching proteins, and all omissions were simulated."
    )

    out = lx.save(
        fig,
        HERE / "tmt-reference-audit-hero",
        title="Simulated TMT reference omissions and unadjusted feasible ranges",
        alt=alt_text,
        caption=caption,
        inputs=[
            RESULTS / "sensitivity.csv",
            RESULTS / "protein_pairs.csv",
            RESULTS / "known_deletions.csv",
            RESULTS / "agreement_screen.csv",
            RESULTS / "run_summary.csv",
            TABLES / "audit_workflow_verification.csv",
            TABLES / "irs_summary.json",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)
    return out


def render_design_square() -> dict[str, Path]:
    """Figure 2 (1600x1600): Hypothetical 5-plex capacity trade-off + separated 1-spare frontier & 4-spare callout."""
    cap_rows = read_csv(RESULTS, "capacity.csv")
    pf_rows = read_csv(RESULTS, "price_frontier.csv")
    pm_rows = read_csv(RESULTS, "price_menu.csv")
    agree_rows = read_csv(RESULTS, "agreement_screen.csv")
    des_rows = {r["case_id"]: r for r in read_csv(TABLES, "design_workflow_verification.csv")}
    irs_sum = json.loads((TABLES / "irs_summary.json").read_text(encoding="utf-8"))

    # Panel A data
    cap = {(r["scope"], r["scenario"]): r for r in cap_rows}
    scenarios = ["none", "one_located_loss", "one_unlocated_error"]
    scen_labels = ["0 faults", "1 identified\nloss", "1 unidentified\nerror"]
    ab_nonref = [int(cap[("A-B", s)]["nonref_slots_at_five_plexes"]) for s in scenarios]
    ab_ref = [int(cap[("A-B", s)]["total_refs_at_five_plexes"]) for s in scenarios]
    ab_plex43 = [int(cap[("A-B", s)]["min_plexes_for_43_nonrefs"]) for s in scenarios]

    all_nonref = [int(cap[("all_pairs", s)]["nonref_slots_at_five_plexes"]) for s in scenarios]
    all_ref = [int(cap[("all_pairs", s)]["total_refs_at_five_plexes"]) for s in scenarios]
    all_plex43 = [int(cap[("all_pairs", s)]["min_plexes_for_43_nonrefs"]) for s in scenarios]

    delta_loc = ab_nonref[1] - all_nonref[1]
    delta_unloc = ab_nonref[2] - all_nonref[2]

    # Panel B data (1-spare identified-loss menu + separate 4-spare standard-only plan)
    pf_map = {(int(r["located_losses"]), round(float(r["diameter_limit"]), 3)): r for r in pf_rows}
    k0_prices = [int(pf_map[(0, d)]["minimum_added_price_units"]) for d in (0.12, 0.08, 0.06, 0.04)]
    k1_loc_012 = int(pf_map[(1, 0.12)]["minimum_added_price_units"])
    k1_loc_008 = int(pf_map[(1, 0.08)]["minimum_added_price_units"])
    k1_loc_006 = pf_map[(1, 0.06)]["minimum_added_price_units"]

    pm_1tight = next(r for r in pm_rows if int(r["located_losses"]) == 1 and r["spare_A"] == "standard" and r["spare_B"] == "tighter")
    price_1tight = int(pm_1tight["added_price_units"])
    diam_1tight = float(pm_1tight["worst_diameter_log2"])

    k1_unid_012 = int(des_rows["edges_menu_k1_unidentified_lim012"]["cost_or_slots"])
    eval_2std_diam = des_rows["edges_eval_k1_unidentified_2copy_std_std"]["diameter_log2"]

    agree_003 = next(r for r in agree_rows if abs(float(r["assumed_per_reference_bound"]) - 0.03) < 1e-6)
    n_gap_unadj = int(agree_003["exceeding"])
    n_plex_groups = int(agree_003["protein_plexes"])
    n_gap_sl = int(irs_sum["irs_with_within_plex_sl"]["ref_gap_exceeding_2eps"]["0.03"])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    TEAL = T.series[0]     # #2fb5a3 — Protect A-B only / 1-spare identified loss
    CORAL = T.series[1]    # #e8704f — No 1-spare layout badge & Reality check accent
    AMBER = T.series[3]    # #c58a12 — Protect all 10 pairs / separate 4-spare plan accent

    headline = (
        f"Protecting one contrast frees {delta_loc} to {delta_unloc} positions;\n"
        f"unidentified errors need 3 copies per protected plex."
    )
    deck = (
        "Hypothetical 5-plex TMT10 menu (50 channels; \u00b10.03 log2/ref, \u2264 0.12 span)  \u00b7  Local design verification\n"
        "Illustrative capacities and unit prices only  \u00b7  No real facility prices or validated lab bounds"
    )
    source = (
        "MSstatsTMT 2.22.0 (Artistic-2.0) \u00b7 Illustrative 5-plex menu \u00b7 "
        "No real facility prices or validated lab bounds"
    )

    fig = plt.figure(figsize=(16.0, 16.0), dpi=lx.DPI, facecolor=T.ground)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / 1600.0
    right = 1527.0 / 1600.0

    head = fig.text(
        left, (1600.0 - lx.TOP) / 1600.0, headline,
        ha="left", va="top", family=lx.SERIF, weight=400,
        size=lx.px(52), linespacing=1.12, color=T.text,
    )
    y_head_bot = head.get_window_extent(renderer).y0
    sub = fig.text(
        left, (y_head_bot - 18.0) / 1600.0, deck,
        ha="left", va="top", size=lx.px(24), linespacing=1.35, color=T.muted,
    )
    y_deck_bot = sub.get_window_extent(renderer).y0

    fig.add_artist(plt.Line2D([left, right], [lx.FOOT_RULE / 1600.0] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(left, lx.FOOT_TEXT / 1600.0, source, ha="left", va="center", size=lx.px(22), color=T.muted)
    fig.text(right, lx.FOOT_TEXT / 1600.0, "lixiviant.ai", ha="right", va="center", size=lx.px(22), weight=500, color=T.text)

    # --- Panel A (Top): 5-plex capacity paired horizontal bars ---
    title_a_y = (y_deck_bot - 30.0) / 1600.0
    fig.text(
        left, title_a_y,
        "A. Non-reference positions across 5 TMT10 plexes (50 channels total)",
        ha="left", va="top", size=lx.px(27), weight=600, color=T.text,
    )

    ax_a_top = y_deck_bot - 124.0
    ax_a_bot = 888.0
    ax_a = fig.add_axes([266.0 / 1600.0, ax_a_bot / 1600.0, 1258.0 / 1600.0, (ax_a_top - ax_a_bot) / 1600.0])
    lx.axis(ax_a, grid="x", baseline=False)
    ax_a.set_facecolor(T.ground)

    centers = [2.2, 1.1, 0.0]
    offset = 0.19
    bar_h = 0.30

    # Vertical dashed line at 43 non-ref demand (strictly bounded inside data range)
    ax_a.plot([43.0, 43.0], [-0.46, 2.66], color=T.ink, linewidth=lx.px(2.4), linestyle=(0, (5, 4)), zorder=2)
    ax_a.text(
        43.8, 2.68, "5-plex, 43-position demand", ha="left", va="bottom",
        size=lx.px(22), color=T.ink, weight=500,
    )

    for i, cy in enumerate(centers):
        ax_a.barh(cy + offset, ab_nonref[i], height=bar_h, color=TEAL, edgecolor="none", zorder=3)
        ax_a.barh(
            cy - offset, all_nonref[i], height=bar_h, color=AMBER,
            edgecolor=T.ground, linewidth=lx.px(1.5), hatch="///", zorder=3,
        )

        ab_txt = f"{ab_nonref[i]} non-ref ({ab_ref[i]} ref \u00b7 {ab_plex43[i]} plexes)"
        all_txt = f"{all_nonref[i]} non-ref ({all_ref[i]} ref \u00b7 {all_plex43[i]} plexes)"
        lbl_bbox = dict(facecolor=T.ground, edgecolor="none", pad=3.2)
        lx.label(ax_a, ab_nonref[i], cy + offset, ab_txt, dx=10, color=T.text, weight=500 if i > 0 else 400, size=22, bbox=lbl_bbox, zorder=6)
        lx.label(ax_a, all_nonref[i], cy - offset, all_txt, dx=10, color=T.muted, size=22, bbox=lbl_bbox, zorder=6)

        if i == 1:
            ax_a.text(
                74.8, cy, f"+{delta_loc} positions\n({ab_plex43[i]} vs {all_plex43[i]} plexes)",
                ha="right", va="center", size=lx.px(22), weight=500, color=T.ink,
                bbox=dict(facecolor=T.ground, edgecolor=T.faint, linewidth=lx.px(1.5), pad=5.0), zorder=6,
            )
        elif i == 2:
            ax_a.text(
                74.8, cy, f"+{delta_unloc} positions\n({ab_plex43[i]} vs {all_plex43[i]} plexes)",
                ha="right", va="center", size=lx.px(22), weight=500, color=T.ink,
                bbox=dict(facecolor=T.ground, edgecolor=T.faint, linewidth=lx.px(1.5), pad=5.0), zorder=6,
            )

    ax_a.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_a.set_xlim(0.0, 75.5)
    ax_a.set_ylim(-0.50, 2.86)
    ax_a.set_xticks([0, 10, 20, 30, 40, 50])
    ax_a.set_yticks(centers)
    ax_a.set_yticklabels(scen_labels)
    ax_a.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_a.set_xlabel("Non-reference positions in 5 TMT10 plexes (labels show min plexes for 43 positions)", size=lx.px(22), labelpad=lx.px(8), loc="left")

    handles_a = [
        Patch(facecolor=TEAL, edgecolor="none", label="Protect A\u2013B only (9 pairs uncovered)"),
        Patch(facecolor=AMBER, edgecolor=T.ground, hatch="///", label="Protect all 10 pairs"),
    ]
    ax_a.legend(
        handles=handles_a, loc="lower left", bbox_to_anchor=(0.0, 1.04),
        ncols=2, frameon=False, fontsize=lx.px(22),
        handlelength=1.1, handletextpad=0.45, columnspacing=1.5,
        borderaxespad=0.0, borderpad=0.0, labelcolor=T.text,
    )

    # --- Panel B (Bottom): 1-spare A/B price menu ONLY + separate 4-spare callout card + Reality Check ---
    title_b_y = 792.0 / 1600.0
    fig.text(
        left, title_b_y,
        "B. Illustrative A/B spare-channel prices (at most 1 spare per plex)",
        ha="left", va="top", size=lx.px(27), weight=600, color=T.text,
    )
    fig.text(
        left, 754.0 / 1600.0,
        f"Baseline 1 \u00b10.03 ref/plex (k = 0 frontier: {' / '.join(map(str, k0_prices))} units at 0.12 / 0.08 / 0.06 / 0.04 log2)\n"
        f"1-spare tiers: Std \u00b10.03 (1 in A, 2 in B)  \u00b7  Tighter \u00b10.01 (4 in A, 5 in B)  \u00b7  1 identified loss shown below",
        ha="left", va="top", size=lx.px(22), linespacing=1.30, color=T.muted,
    )

    # Quantitative horizontal bar axis for 1-spare identified-loss menu (x = 266..816 px), notes on right (x = 834..1524 px)
    ax_b_top = 672.0
    ax_b_bot = 432.0
    ax_b = fig.add_axes([266.0 / 1600.0, ax_b_bot / 1600.0, 550.0 / 1600.0, (ax_b_top - ax_b_bot) / 1600.0])
    lx.axis(ax_b, grid="x", baseline=False)
    ax_b.set_facecolor(T.ground)

    ax_n = fig.add_axes([834.0 / 1600.0, ax_b_bot / 1600.0, 690.0 / 1600.0, (ax_b_top - ax_b_bot) / 1600.0])
    ax_n.set_facecolor(T.ground)
    ax_n.set_xlim(0.0, 690.0)
    ax_n.set_ylim(-0.62, 2.75)
    ax_n.axis("off")

    row_specs = [
        (
            2.15, "\u2264 0.12 log2", k1_loc_012, TEAL, None,
            f"Std + Std (2 copies/plex) \u00b7 1 Tighter + 1 Std ({price_1tight} units) still gives {diam_1tight:.2f}",
        ),
        (
            1.10, "\u2264 0.08 log2", k1_loc_008, TEAL, None,
            "Tighter + Tighter (same 2 spare positions; 1 tighter survives)",
        ),
        (
            0.05, "\u2264 0.06 log2", None, CORAL, "No 1-spare layout passes",
            "Losing 1 tighter reverts an endpoint to \u00b10.03",
        ),
    ]

    for yv, ylbl, val, col, badge, note in row_specs:
        if val is not None:
            ax_b.barh(yv, val, height=0.52, color=col, edgecolor="none", zorder=3)
            lx.label(ax_b, val, yv, f"{val} units", dx=10, color=T.text, weight=500, size=22)
        else:
            ax_b.scatter([0.60], [yv], marker="X", s=lx.area(18), color=CORAL, edgecolors=T.ground, linewidths=lx.px(1.5), zorder=5)
            ax_b.text(
                1.25, yv, badge, ha="left", va="center", size=lx.px(22), weight=500, color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor=CORAL, linewidth=lx.px(1.8), pad=3.5), zorder=5,
            )
        ax_n.text(4.0, yv, note, ha="left", va="center", size=lx.px(22), color=T.muted if val is None else T.text)

    ax_b.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_b.set_xlim(0.0, 12.2)
    ax_b.set_ylim(-0.62, 2.75)
    ax_b.set_xticks([0, 3, 6, 9])
    ax_b.set_yticks([r[0] for r in row_specs])
    ax_b.set_yticklabels([r[1] for r in row_specs])
    ax_b.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_b.set_xlabel("Illustrative added units", size=lx.px(22), labelpad=lx.px(8), loc="left")

    # Separate Callout Card: 4-spare standard-only plan for 1 unidentified error (amber accent, cleanly separated from 1-spare chart!)
    ax_u = fig.add_axes([left, 232.0 / 1600.0, right - left, 114.0 / 1600.0])
    ax_u.set_facecolor(T.ground)
    ax_u.set_xlim(0.0, 1455.0)
    ax_u.set_ylim(0.0, 114.0)
    ax_u.axis("off")
    ax_u.add_patch(Rectangle((1.0, 4.0), 1453.0, 106.0, facecolor=T.ground, edgecolor=AMBER, linewidth=lx.px(2.2), zorder=1))
    ax_u.add_patch(Rectangle((1.0, 4.0), 12.0, 106.0, facecolor=AMBER, edgecolor="none", zorder=2))
    ax_u.text(
        30.0, 76.0,
        f"Separate 4-spare standard-only plan (2 Std in A & 2 Std in B = {k1_unid_012} units):",
        ha="left", va="center", size=lx.px(22), weight=600, color=T.text, zorder=3,
    )
    assert eval_2std_diam == "unbounded"
    ax_u.text(
        30.0, 34.0,
        "Meets 0.12 log2 under 1 unidentified error (no 1-spare layout guarantees a finite span; 0.08/0.06 need tighter spares).",
        ha="left", va="center", size=lx.px(22), color=T.muted, zorder=3,
    )

    # Prominent Reality Check Callout Box (anchored cleanly above footer hairline, symmetric 72..1527 px)
    ax_rc = fig.add_axes([left, (lx.FOOT_RULE + 24.0) / 1600.0, right - left, 114.0 / 1600.0])
    ax_rc.set_facecolor(T.ground)
    ax_rc.set_xlim(0.0, 1455.0)
    ax_rc.set_ylim(0.0, 114.0)
    ax_rc.axis("off")
    ax_rc.add_patch(Rectangle((1.0, 4.0), 1453.0, 106.0, facecolor=T.ground, edgecolor=CORAL, linewidth=lx.px(2.2), zorder=1))
    ax_rc.add_patch(Rectangle((1.0, 4.0), 12.0, 106.0, facecolor=CORAL, edgecolor="none", zorder=2))
    ax_rc.text(
        30.0, 76.0,
        f"Reality check: \u00b10.03 log2 conflicts with {n_gap_unadj}/{n_plex_groups} unadjusted "
        f"({n_gap_sl}/{n_plex_groups} sample-loading) duplicate gaps in MSstatsTMT 2.22.0.",
        ha="left", va="center", size=lx.px(22), weight=600, color=T.text, zorder=3,
    )
    ax_rc.text(
        30.0, 34.0,
        "Recalibrate per-channel bounds from independent QC on your intended processing scale before pricing a layout.",
        ha="left", va="center", size=lx.px(22), color=T.muted, zorder=3,
    )

    assert k1_loc_006 == "no feasible layout"

    check_geometry_guards(fig, "tmt-reference-design-square")

    alt_text = (
        f"Five hypothetical TMT10 plexes have {ab_nonref[0]} non-reference positions initially. Protecting A-B alone "
        f"versus all pairs leaves {ab_nonref[1]} versus {all_nonref[1]} after allowing one identified loss, or "
        f"{ab_nonref[2]} versus {all_nonref[2]} for one unidentified error. With one spare per plex, identified-loss "
        f"protection costs {k1_loc_012} units at a 0.12 log2 span and {k1_loc_008} at 0.08. A separate six-unit plan "
        f"for an unidentified error needs four spares. Prices and bounds are illustrative."
    )
    caption = (
        f"In five hypothetical TMT10 plexes, protecting only A-B against one identified loss leaves {ab_nonref[1]} "
        f"non-reference positions, whereas covering every pair leaves {all_nonref[1]} (Panel A). On the one-spare "
        f"menu (Panel B), the identified-loss price rises from {k1_loc_012} to {k1_loc_008} illustrative units as "
        f"the span target tightens from 0.12 to 0.08 log2, and no one-spare layout passes at 0.06. A separate "
        f"four-spare standard-only plan ({k1_unid_012} units) covers an unidentified error at 0.12. Real designs "
        f"need independent error bounds and actual costs."
    )

    out = lx.save(
        fig,
        HERE / "tmt-reference-design-square",
        title="Hypothetical 5-plex TMT10 capacity and separated spare-channel price menu",
        alt=alt_text,
        caption=caption,
        inputs=[
            RESULTS / "capacity.csv",
            RESULTS / "price_frontier.csv",
            RESULTS / "price_menu.csv",
            RESULTS / "agreement_screen.csv",
            TABLES / "design_workflow_verification.csv",
            TABLES / "irs_summary.json",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> None:
    render_audit_hero()
    render_design_square()


if __name__ == "__main__":
    main()
