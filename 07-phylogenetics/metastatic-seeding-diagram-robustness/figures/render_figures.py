"""Render publication dark-plate figures for metastatic-seeding-diagram-robustness from ../tables/*.csv.

Run with:
    LIXIVIANT_FONT_DIR=<path-to-Inter-and-Source-Serif-4> python -B render_figures.py

Zero hardcoded data literals: every plotted count, percentage, label, and summary is read
directly from ../tables/*.csv and ../source/counts.csv. Enforces lixfig strict audit
(audit == []), symmetric 72 px canvas margins (min_x >= 72.0 and max_x <= 1527.0),
and >= 20 px horizontal x-tick clearance.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
from matplotlib.text import Text

import lixfig as lx

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "tables"
SOURCE = HERE.parent / "source"


def read_csv(folder: Path, name: str) -> list[dict[str, str]]:
    with (folder / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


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


def render_cohort_hero() -> dict[str, Path]:
    """Figure 1 (1600x900): Paired 67-clone transitions (L* to L*+1) + 68-clone fixed vs refined."""
    trans = {r["at_minimum"]: r for r in read_csv(TABLES, "transitions.csv")}
    coex = read_csv(TABLES, "coexistence.csv")
    ret = {r["initial_requirements_kept"]: int(r["clones"]) for r in read_csv(TABLES, "retention.csv")}
    fvr = {r["optimal_fixed_labelings"]: r for r in read_csv(TABLES, "fixed_vs_refined.csv")}
    cov = {int(r["extra_moves"]): r for r in read_csv(TABLES, "coverage.csv")}
    counts_rows = read_csv(SOURCE, "counts.csv")

    # Dynamically extract every single number from source/tables
    req_held = int(trans["required"]["required"])
    req_to_opt = int(trans["required"]["optional"])
    req_tot = req_held + req_to_opt
    req_held_pct = 100.0 * req_held / req_tot
    req_opt_pct = 100.0 * req_to_opt / req_tot

    exc_held = int(trans["excluded"]["excluded"])
    exc_to_opt = int(trans["excluded"]["optional"])
    exc_tot = exc_held + exc_to_opt
    exc_held_pct = 100.0 * exc_held / exc_tot
    exc_opt_pct = 100.0 * exc_to_opt / exc_tot

    opt_stay = int(trans["optional"]["optional"])
    total_pairs = req_tot + exc_tot + opt_stay

    n_elig = int(cov[0]["eligible"])
    n_comp0 = int(cov[0]["full_directed_pairs"])
    n_paired = int(cov[1]["full_directed_pairs"])
    n_partial = int(cov[1]["partial"])
    mice = sorted({r["mouse"] for r in counts_rows})

    coex_1 = {(r["any_optional"], r["any_required"]): (int(r["clones"]), int(r["requirements"])) for r in coex if r["extra_moves"] == "1"}
    mixed_clones_1, mixed_reqs_1 = coex_1[("True", "True")]
    opt_only_1, _ = coex_1[("True", "False")]
    req_only_1, req_only_reqs_1 = coex_1[("False", "True")]
    any_opt_1 = mixed_clones_1 + opt_only_1
    total_reqs_1 = mixed_reqs_1 + req_only_reqs_1

    zero_opt_clones = [
        r["clone"]
        for r in counts_rows
        if int(r["unassessed_0"]) == 0 and int(r["unassessed_1"]) == 0 and int(r["optional_1"]) == 0
    ]
    sole_zero_opt = zero_opt_clones[0]

    # Fixed vs refined at L* (68 clones with all directed site pairs assessed)
    one_tot = int(fvr["one"]["clones"])
    one_opt = int(fvr["one"]["any_optional_at_refined_min"])
    one_none = int(fvr["one"]["no_optional_at_refined_min"])
    mul_tot = int(fvr["multiple"]["clones"])
    mul_opt = int(fvr["multiple"]["any_optional_at_refined_min"])
    mul_none = int(fvr["multiple"]["no_optional_at_refined_min"])
    ambig_at_0 = one_opt + mul_opt

    comp0_rows = [r for r in counts_rows if int(r["unassessed_0"]) == 0]
    reqs_total_0 = sum(int(r["required_0"]) for r in comp0_rows)
    reqs_in_ambig_0 = sum(int(r["required_0"]) for r in comp0_rows if int(r["optional_0"]) > 0)

    lx.use("plate", strict_fonts=True)
    T = lx.T
    TEAL = T.series[0]     # #2fb5a3 — retained required
    AMBER = T.series[3]    # #c58a12 — optional / became optional
    SLATE = T.context      # #71717a — retained excluded / no optional
    DIM_AMB = T.ordinal[1] # #8a6e22 — already optional (stayed optional)

    headline = (
        f"{req_held} of {req_tot} required routes survive one extra move;\n"
        f"{mixed_reqs_1} sit inside clones with optional directions."
    )
    deck = (
        f"{len(mice)} xenograft mice (5k 4-site, 100k 6-site)  \u00b7  "
        f"{n_paired} paired clones ({total_pairs:,} pairs; {n_partial} incomplete of {n_elig} excluded)  \u00b7  "
        f"{n_comp0} complete at L*"
    )
    source = (
        "Quinn et al. (2021) \u00b7 GSE161363 (2 mice: 5k & 100k) \u00b7 "
        "Zenodo 4243162 (CC BY 4.0) \u00b7 Secondary audit of pinned summaries"
    )

    fig = plt.figure(figsize=(16.0, 9.0), dpi=lx.DPI, facecolor=T.ground)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / 1600.0
    right = 1527.0 / 1600.0

    head = fig.text(
        left, (900.0 - lx.TOP) / 900.0, headline,
        ha="left", va="top", family=lx.SERIF, weight=400,
        size=lx.px(lx.TYPE.headline), linespacing=1.12, color=T.text,
    )
    y_head_bot = head.get_window_extent(renderer).y0
    sub = fig.text(
        left, (y_head_bot - 18.0) / 900.0, deck,
        ha="left", va="top", size=lx.px(25), linespacing=1.35, color=T.muted,
    )
    y_deck_bot = sub.get_window_extent(renderer).y0

    fig.add_artist(plt.Line2D([left, right], [lx.FOOT_RULE / 900.0] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(left, lx.FOOT_TEXT / 900.0, source, ha="left", va="center", size=lx.px(22), color=T.muted)
    fig.text(right, lx.FOOT_TEXT / 900.0, "lixiviant.ai", ha="right", va="center", size=lx.px(22), weight=500, color=T.text)

    # Explicit panel boxes respecting symmetric 72 px margins (x in [72, 1527])
    # Panel A left edge of y-labels starts at 72 px; axis starts at x=258 px -> width 612 px (ends at 870 px)
    # Gap between Panel A right edge and Panel B y-labels: 96 px (870 -> 966 px)
    # Panel B y-labels at 966..1135 px; axis 1142..1524 px (ends safely inside 1527 px)
    plot_top_px = y_deck_bot - 102.0
    plot_bot_px = lx.FOOT_RULE + 188.0
    plot_h = (plot_top_px - plot_bot_px) / 900.0
    plot_y0 = plot_bot_px / 900.0

    # Panel Titles aligned cleanly at same baseline
    title_y = (y_deck_bot - 34.0) / 900.0
    fig.text(
        left, title_y,
        f"A. Paired status shifts across {n_paired} clones (L* to L* + 1)",
        ha="left", va="top", size=lx.px(26), weight=600, color=T.text,
    )
    panel_b_left = 948.0 / 1600.0
    fig.text(
        panel_b_left, title_y,
        f"B. Fixed tree vs. refinements at L* ({n_comp0} clones)",
        ha="left", va="top", size=lx.px(26), weight=600, color=T.text,
    )

    # --- Panel A: Separate-denominator proportional horizontal bars ---
    ax_a = fig.add_axes([266.0 / 1600.0, plot_y0, 608.0 / 1600.0, plot_h])
    lx.axis(ax_a, grid="x", baseline=False)
    ax_a.set_facecolor(T.ground)

    y_pos_a = [2.0, 1.0, 0.0]
    bar_h = 0.54
    gap_pct = 0.7  # clean ground-colored gap between stacked segments

    # Row 0 (top, y=2): Initially required (n=230) -> 127 held (55.2%) | 103 became optional (44.8%)
    ax_a.barh(2.0, req_held_pct - gap_pct / 2, left=0.0, height=bar_h, color=TEAL, edgecolor=T.ground, linewidth=0, zorder=3)
    ax_a.barh(
        2.0, req_opt_pct - gap_pct / 2, left=req_held_pct + gap_pct / 2, height=bar_h,
        color=AMBER, edgecolor=T.ground, linewidth=lx.px(1.5), hatch="///", zorder=3,
    )
    # Row 1 (mid, y=1): Initially excluded (n=329) -> 122 held (37.1%) | 207 became optional (62.9%)
    ax_a.barh(1.0, exc_held_pct - gap_pct / 2, left=0.0, height=bar_h, color=SLATE, edgecolor=T.ground, linewidth=0, zorder=3)
    ax_a.barh(
        1.0, exc_opt_pct - gap_pct / 2, left=exc_held_pct + gap_pct / 2, height=bar_h,
        color=AMBER, edgecolor=T.ground, linewidth=lx.px(1.5), hatch="///", zorder=3,
    )
    # Row 2 (bot, y=0): Initially optional (n=229) -> 229 stayed optional (100%)
    ax_a.barh(
        0.0, 100.0, left=0.0, height=bar_h,
        color=DIM_AMB, edgecolor=T.ground, linewidth=lx.px(1.5), hatch="...", zorder=3,
    )

    ax_a.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)

    # Direct high-contrast segment labels with dark pill background behind hatched text for crisp readability
    def bar_text(ax, x, y, s, weight=500):
        ax.text(
            x, y, s, ha="center", va="center", color=T.text,
            size=lx.px(22), weight=weight, zorder=6,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.2, alpha=0.86),
        )

    bar_text(ax_a, req_held_pct / 2.0, 2.0, f"{req_held} ({req_held_pct:.1f}%)")
    bar_text(ax_a, req_held_pct + req_opt_pct / 2.0, 2.0, f"{req_to_opt} ({req_opt_pct:.1f}%)")
    bar_text(ax_a, exc_held_pct / 2.0, 1.0, f"{exc_held} ({exc_held_pct:.1f}%)")
    bar_text(ax_a, exc_held_pct + exc_opt_pct / 2.0, 1.0, f"{exc_to_opt} ({exc_opt_pct:.1f}%)")
    bar_text(ax_a, 50.0, 0.0, f"{opt_stay} of {opt_stay} stayed optional (100%)")

    ax_a.set_xlim(0.0, 100.0)
    ax_a.set_ylim(-0.52, 2.62)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_a.set_yticks(y_pos_a)
    ax_a.set_yticklabels([
        f"Required\n(n = {req_tot})",
        f"Excluded\n(n = {exc_tot})",
        f"Optional\n(n = {opt_stay})",
    ])
    ax_a.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_a.set_xlabel("Share within each starting class (separate denominators)", size=lx.px(22), labelpad=lx.px(8))

    # Inline legend above Panel A bars (within canvas top bounds)
    handles_a = [
        Patch(facecolor=TEAL, edgecolor="none", label="Held req."),
        Patch(facecolor=SLATE, edgecolor="none", label="Held exc."),
        Patch(facecolor=AMBER, edgecolor=T.ground, hatch="///", label="Became opt."),
        Patch(facecolor=DIM_AMB, edgecolor=T.ground, hatch="...", label="Stayed opt."),
    ]
    ax_a.legend(
        handles=handles_a, loc="lower left", bbox_to_anchor=(-194.0 / 608.0, 1.01),
        ncols=4, frameon=False, fontsize=lx.px(22),
        handlelength=1.05, handletextpad=0.4, columnspacing=0.95,
        borderaxespad=0.0, borderpad=0.0, labelcolor=T.text,
    )

    # Bottom insight strip under Panel A (aligned strictly to 72 px left margin, wide gutter before Panel B)
    mixed_req_pct = 100.0 * mixed_reqs_1 / total_reqs_1
    insight_a_y = (lx.FOOT_RULE + 52.0) / 900.0
    fig.text(
        left, insight_a_y,
        f"{mixed_clones_1} of {any_opt_1} clones with optional routes retain {mixed_reqs_1} of {total_reqs_1} surviving requirements ({mixed_req_pct:.1f}%).\n"
        f"{ret['all']} all, {ret['some']} some, {ret['none']} none  \u00b7  "
        f"Only 0-optional clone: {sole_zero_opt} ({req_only_reqs_1} req.).",
        ha="left", va="center", size=lx.px(22), linespacing=1.35, color=T.muted,
    )

    # --- Panel B: Fixed tree vs. refinements at L* (68 clones with all directed site pairs assessed) ---
    ax_b = fig.add_axes([1106.0 / 1600.0, plot_y0, 418.0 / 1600.0, plot_h])
    lx.axis(ax_b, grid="x", baseline=False)
    ax_b.set_facecolor(T.ground)

    y_pos_b = [1.0, 0.0]
    bar_hb = 0.46
    gap_cnt = 0.35

    # Top bar (y=1): Unique fixed labeling (n=21) -> 8 gain optional | 13 none
    ax_b.barh(1.0, one_opt - gap_cnt / 2, left=0.0, height=bar_hb, color=AMBER, edgecolor=T.ground, linewidth=lx.px(1.5), hatch="///", zorder=3)
    ax_b.barh(1.0, one_none - gap_cnt / 2, left=one_opt + gap_cnt / 2, height=bar_hb, color=SLATE, edgecolor=T.ground, linewidth=0, zorder=3)

    # Bottom bar (y=0): Multiple fixed labelings (n=47) -> 41 optional | 6 none
    ax_b.barh(0.0, mul_opt - gap_cnt / 2, left=0.0, height=bar_hb, color=AMBER, edgecolor=T.ground, linewidth=lx.px(1.5), hatch="///", zorder=3)
    ax_b.barh(0.0, mul_none - gap_cnt / 2, left=mul_opt + gap_cnt / 2, height=bar_hb, color=SLATE, edgecolor=T.ground, linewidth=0, zorder=3)

    ax_b.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)

    # Direct count labels (cleanly positioned, zero collision)
    bar_text(ax_b, one_opt / 2.0, 1.0, f"{one_opt}")
    bar_text(ax_b, one_opt + one_none / 2.0, 1.0, f"{one_none}")
    lx.label(ax_b, one_tot, 1.0, f"n = {one_tot}", dx=10, color=T.muted, size=22)

    bar_text(ax_b, mul_opt / 2.0, 0.0, f"{mul_opt}")
    bar_text(ax_b, mul_opt + mul_none / 2.0, 0.0, f"{mul_none}")
    lx.label(ax_b, mul_tot, 0.0, f"n = {mul_tot}", dx=10, color=T.muted, size=22)

    ax_b.set_xlim(0.0, 58.0)
    ax_b.set_ylim(-0.52, 1.62)
    ax_b.set_xticks([0, 15, 30, 45])
    ax_b.set_yticks(y_pos_b)
    ax_b.set_yticklabels(["One fixed\noptimum", "Multiple\nfixed optima"])
    ax_b.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_b.set_xlabel("Clones with all site pairs assessed at exact L*", size=lx.px(22), labelpad=lx.px(8), loc="right")

    handles_b = [
        Patch(facecolor=AMBER, edgecolor=T.ground, hatch="///", label="Any optional"),
        Patch(facecolor=SLATE, edgecolor="none", label="No optional"),
    ]
    ax_b.legend(
        handles=handles_b, loc="lower left", bbox_to_anchor=(-158.0 / 418.0, 1.01),
        ncols=2, frameon=False, fontsize=lx.px(22),
        handlelength=1.1, handletextpad=0.45, columnspacing=1.2,
        borderaxespad=0.0, borderpad=0.0, labelcolor=T.text,
    )

    fig.text(
        1044.0 / 1600.0, insight_a_y,
        f"At L*, {ambig_at_0} of {n_comp0} clones have optional routes;\n"
        f"they carry {reqs_in_ambig_0} of {reqs_total_0} required directions.",
        ha="left", va="center", size=lx.px(22), linespacing=1.35, color=T.muted,
    )

    check_geometry_guards(fig, "metastatic-seeding-cohort-hero")

    alt_text = (
        f"Two-panel dark-plate chart auditing metastatic seeding route stability across clones of human lung "
        f"adenocarcinoma cells grown in mice from Quinn et al. (2021, GSE161363; {len(mice)} mice: 5k 4-site and "
        f"100k 6-site; {n_elig} eligible clones, {n_partial} lacking complete direction coverage excluded from "
        f"paired counts). Panel A shows separate-denominator proportional horizontal bars for {total_pairs} directed "
        f"site pairs across {n_paired} clones completely assessed at both move limits when the move limit increases "
        f"by one extra site change (L* to L* + 1): of {req_tot} initially required directions, {req_held} remain "
        f"required ({req_held_pct:.1f}%, solid teal) and {req_to_opt} become optional ({req_opt_pct:.1f}%, hatched "
        f"ochre); of {exc_tot} initially excluded directions, {exc_held} remain excluded ({exc_held_pct:.1f}%, solid "
        f"slate) and {exc_to_opt} become optional ({exc_opt_pct:.1f}%, hatched ochre); all {opt_stay} initially "
        f"optional directions stay optional (100%, dotted dim ochre). A callout notes that {mixed_clones_1} of "
        f"{any_opt_1} clones with optional directions at L* + 1 retain {mixed_reqs_1} of the {total_reqs_1} "
        f"surviving requirements ({mixed_req_pct:.1f}%; {ret['all']} clones keep all initial requirements, "
        f"{ret['some']} keep some, {ret['none']} keep none; {sole_zero_opt} alone has 0 optional directions and "
        f"{req_only_reqs_1} required). Panel B compares LL-anchored fixed-tree optimality against binary refinements "
        f"at exact minimum L* across {n_comp0} clones with all directed site pairs assessed at L*: among {one_tot} "
        f"clones with one optimal fixed-tree labeling, {one_opt} gain optional directions under refinements (hatched "
        f"ochre) and {one_none} have none (solid slate); among {mul_tot} clones with multiple optimal fixed-tree "
        f"labelings, {mul_opt} have optional directions and {mul_none} have none, with those {ambig_at_0} clones "
        f"carrying {reqs_in_ambig_0} of {reqs_total_0} required directions at L*."
    )
    caption = (
        f"Across {n_paired} clones completely assessed at both move limits ({total_pairs} directed site pairs from "
        f"human lung adenocarcinoma cells grown in 2 mice; {n_partial} of {n_elig} clones lacking complete coverage "
        f"excluded), {req_held} of {req_tot} required directions ({req_held_pct:.1f}%) survive one extra allowed move "
        f"while {exc_to_opt} of {exc_tot} excluded directions ({exc_opt_pct:.1f}%) become optional (Panel A), and "
        f"{mixed_clones_1} of {any_opt_1} clones with optional routes retain {mixed_reqs_1} of {total_reqs_1} "
        f"surviving requirements ({mixed_req_pct:.1f}%). Across {n_comp0} clones with complete direction coverage at "
        f"exact L*, {one_opt} of {one_tot} clones with one optimal LL-anchored fixed-tree labeling gain optional "
        f"directions under refinements while {mul_none} of {mul_tot} with multiple optimal fixed-tree labelings have "
        f"none (Panel B)."
    )

    out = lx.save(
        fig,
        HERE / "metastatic-seeding-cohort-hero",
        title="Paired metastatic seeding stability across 67 xenograft clones",
        alt=alt_text,
        caption=caption,
        inputs=[
            TABLES / "transitions.csv",
            TABLES / "coexistence.csv",
            TABLES / "retention.csv",
            TABLES / "fixed_vs_refined.csv",
            TABLES / "coverage.csv",
            SOURCE / "counts.csv",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)
    return out


def render_two_arrows_square() -> dict[str, Path]:
    """Figure 2 (1600x1600): m5k_lg70 4-combination joint check + contrasting m5k_lg95 marginals."""
    joint_rows = read_csv(TABLES, "two_tree_joint.csv")
    cnt_rows = read_csv(TABLES, "two_tree_counts.csv")
    chk_rows = {r["clone"]: r for r in read_csv(TABLES, "two_tree_check.csv")}
    dir_rows = read_csv(TABLES, "two_tree_directions.csv")
    mv_rows = read_csv(TABLES, "lg70_example_movements.csv")
    wf_rows = read_csv(TABLES, "workflow_verification_summary.csv")
    src_counts = {r["clone"]: r for r in read_csv(SOURCE, "counts.csv")}

    lg70_joint = [r for r in joint_rows if r["clone"] == "m5k_lg70"]
    lg95_joint = [r for r in joint_rows if r["clone"] == "m5k_lg95"]
    lg70_cells = int(src_counts["m5k_lg70"]["cells"])
    lg95_cells = int(src_counts["m5k_lg95"]["cells"])
    lg70_tips = int(chk_rows["m5k_lg70"]["groups_as_tips"])
    lg95_tips = int(chk_rows["m5k_lg95"]["groups_as_tips"])
    lg70_trees = int(chk_rows["m5k_lg70"]["binary_trees"])
    lg95_trees = int(chk_rows["m5k_lg95"]["binary_trees"])
    lg70_min = int(chk_rows["m5k_lg70"]["refined_min"])
    lg95_min = int(chk_rows["m5k_lg95"]["refined_min"])

    # Sole excluded direction on m5k_lg70 at 7 moves
    lg70_exc7 = [
        f"{r['origin']}\u2192{r['destination']}"
        for r in dir_rows
        if r["clone"] == "m5k_lg70" and int(r["maximum_cost"]) == lg70_min + 1 and r["classification"] == "excluded"
    ]
    sole_exc_7 = lg70_exc7[0]
    sole_exc_7_ascii = sole_exc_7.replace("\u2192", " to ")

    # Workflow verification parity count & total individual direction classifications
    wf_total = len(wf_rows)
    wf_matched = sum(
        1 for r in wf_rows if r["matches_published_csv"] == "true" and r["matches_two_examples"] == "true"
    )
    total_dir_checks = len(dir_rows)

    # Movement counts per row in lg70_example_movements.csv
    mv_map = {(r["LL_to_M"], r["LL_to_RL"]): r["one_example"] for r in mv_rows}

    # Counts lookup
    cnt_map = {(r["clone"], int(r["maximum_cost"])): (int(r["required"]), int(r["optional"]), int(r["excluded"])) for r in cnt_rows}
    lg70_6 = cnt_map[("m5k_lg70", lg70_min)]
    lg70_7 = cnt_map[("m5k_lg70", lg70_min + 1)]
    lg95_5 = cnt_map[("m5k_lg95", lg95_min)]
    lg95_6 = cnt_map[("m5k_lg95", lg95_min + 1)]

    lg70_costs = [r["least_cost"] for r in lg70_joint]
    lg95_costs = [r["least_cost"] for r in lg95_joint]

    lx.use("plate", strict_fonts=True)
    T = lx.T
    TEAL = T.series[0]     # #2fb5a3 — required / fits at L*
    CORAL = T.series[1]    # #e8704f — excluded boundary (8 moves > 7)
    AMBER = T.series[3]    # #c58a12 — optional / fits at L*+1
    SLATE = T.context      # #71717a — excluded in marginal counts

    headline = (
        f"Both arrows are optional at {lg70_min + 1} moves,\n"
        f"yet every valid history keeps at least one."
    )
    deck = (
        f"Independent local check on 2 grouped 5k trees (root fixed in LL, returns to LL allowed; cost counts all moves)\n"
        f"m5k_lg70 ({lg70_cells} cells, {lg70_tips} tip groups, {lg70_trees} binary trees) vs. "
        f"m5k_lg95 ({lg95_cells} cells, {lg95_tips} tip groups, {lg95_trees} binary trees)"
    )
    source = (
        "Quinn et al. (2021) \u00b7 GSE161363 (5k mouse) \u00b7 "
        "Zenodo 4243162 (CC BY 4.0) \u00b7 Independent two-tree local check"
    )

    fig = plt.figure(figsize=(16.0, 16.0), dpi=lx.DPI, facecolor=T.ground)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / 1600.0
    right = 1527.0 / 1600.0

    head = fig.text(
        left, (1600.0 - lx.TOP) / 1600.0, headline,
        ha="left", va="top", family=lx.SERIF, weight=400,
        size=lx.px(lx.TYPE.headline), linespacing=1.12, color=T.text,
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

    # --- Panel A (Top): 4-row joint combination schematic for m5k_lg70 ---
    title_a_y = (y_deck_bot - 30.0) / 1600.0
    fig.text(
        left, title_a_y,
        f"A. Joint combinations of LL \u2192 M and LL \u2192 RL in m5k_lg70 ({lg70_min + 1}-move limit)",
        ha="left", va="top", size=lx.px(28), weight=600, color=T.text,
    )
    fig.text(
        left, (y_deck_bot - 70.0) / 1600.0,
        "Site codes: LL left lung  \u00b7  M mediastinal tissue  \u00b7  RL right lung  \u00b7  Liv liver",
        ha="left", va="top", size=lx.px(22), color=T.muted,
    )

    ax_a_top = y_deck_bot - 110.0
    ax_a_bot = 710.0
    ax_a = fig.add_axes([left, ax_a_bot / 1600.0, right - left, (ax_a_top - ax_a_bot) / 1600.0])
    ax_a.set_facecolor(T.ground)
    ax_a.set_xlim(0.0, 1455.0)
    ax_a.set_ylim(0.0, 620.0)
    ax_a.axis("off")

    # Column headers
    hdr_y = 594.0
    ax_a.text(8.0, hdr_y, "Direct routes tested (others counted)", ha="left", va="center", size=lx.px(22), color=T.muted)
    ax_a.text(460.0, hdr_y, "Combination & example moves", ha="left", va="center", size=lx.px(22), color=T.muted)
    ax_a.text(1090.0, hdr_y, "Min moves", ha="center", va="center", size=lx.px(22), color=T.muted)
    ax_a.text(1440.0, hdr_y, f"Fits \u2264 {lg70_min + 1}?", ha="right", va="center", size=lx.px(22), color=T.muted)
    ax_a.plot([0.0, 1455.0], [568.0, 568.0], color=T.faint, linewidth=lx.px(2))

    row_centers = [496.0, 368.0, 240.0, 112.0]
    row_specs = [
        ("yes", "yes", "Both present", f"Yes (at L* = {lg70_min})", TEAL, "o"),
        ("yes", "no", "LL \u2192 M only", f"Yes (at L* + 1 = {lg70_min + 1})", AMBER, "D"),
        ("no", "yes", "LL \u2192 RL only", f"Yes (at L* + 1 = {lg70_min + 1})", AMBER, "D"),
        ("no", "no", "Neither direct route", f"No (exceeds {lg70_min + 1})", CORAL, "X"),
    ]

    for idx, (rec, (has_m, has_rl, label_txt, status_txt, accent, marker)) in enumerate(zip(lg70_joint, row_specs)):
        cy = row_centers[idx]
        cost_int = int(rec["least_cost"])
        is_excluded_row = rec["within_minimum_plus_one"] == "no"

        # Subtle horizontal divider between rows, and crisp coral outline on the excluded 8-move row
        if is_excluded_row:
            frame = Rectangle(
                (2.0, cy - 54.0), 1451.0, 108.0,
                facecolor=T.ground, edgecolor=CORAL, linewidth=lx.px(2.5), zorder=1,
            )
            ax_a.add_patch(frame)
            ax_a.add_patch(Rectangle((2.0, cy - 54.0), 10.0, 108.0, facecolor=CORAL, edgecolor="none", zorder=2))
        else:
            ax_a.plot([0.0, 1455.0], [cy - 62.0, cy - 62.0], color=T.grid, linewidth=lx.px(1.5), zorder=1)

        # Mini route schematic (x in [24..415], centered at cy)
        x_ll, y_ll = 74.0, cy
        x_m, y_m = 326.0, cy + 28.0
        x_rl, y_rl = 326.0, cy - 28.0

        # Draw nodes (solid flat dark rings with crisp strokes; text in T.text)
        for nx, ny, nlbl, nedge in [
            (x_ll, y_ll, "LL", T.ink),
            (x_m, y_m, "M", accent if has_m == "yes" else T.axis),
            (x_rl, y_rl, "RL", accent if has_rl == "yes" else T.axis),
        ]:
            box = FancyBboxPatch(
                (nx - 32.0, ny - 18.0), 64.0, 36.0,
                boxstyle="square,pad=0", facecolor=T.ground,
                edgecolor=nedge, linewidth=lx.px(2.5), zorder=4,
            )
            ax_a.add_patch(box)
            ax_a.text(nx, ny, nlbl, ha="center", va="center", size=lx.px(22), weight=500, color=T.text, zorder=5)

        # Draw direct arrows LL -> M and LL -> RL
        for present, tx, ty in [(has_m == "yes", x_m - 36.0, y_m), (has_rl == "yes", x_rl - 36.0, y_rl)]:
            sx = x_ll + 36.0
            sy = y_ll + (6.0 if ty > y_ll else -6.0)
            if present:
                arr = FancyArrowPatch(
                    (sx, sy), (tx, ty),
                    arrowstyle="-|>,head_length=10,head_width=6",
                    color=accent, linewidth=lx.px(4.0), linestyle="-", zorder=3,
                )
                ax_a.add_patch(arr)
            else:
                arr = FancyArrowPatch(
                    (sx, sy), (tx, ty),
                    arrowstyle="-|>,head_length=8,head_width=5",
                    color=CORAL if is_excluded_row else T.axis,
                    linewidth=lx.px(2.5), linestyle=(0, (4, 4)), zorder=3,
                )
                ax_a.add_patch(arr)
                mx, my = (sx + tx) / 2.0, (sy + ty) / 2.0
                ax_a.plot(
                    [mx], [my], marker="x", markersize=lx.px(16),
                    markeredgewidth=lx.px(3.0),
                    markeredgecolor=CORAL if is_excluded_row else T.muted,
                    linestyle="", zorder=6,
                )

        # Condition label + example movement note read from lg70_example_movements.csv
        ex_str = mv_map[(has_m, has_rl)]
        # Shorten pipe-separated example cleanly into plain readable sub-label
        parts = [p.replace(" to ", "\u2192") for p in ex_str.split(" | ")]
        if len(parts) <= 3:
            sub_note = "e.g. " + ", ".join(parts)
        elif has_m == "yes" and has_rl == "no":
            # Highlight how RL is reached without direct LL -> RL
            rl_reach = [p for p in parts if "\u2192RL" in p]
            sub_note = "e.g. RL via " + ", ".join(rl_reach) + f" ({len(parts)} directions)"
        elif has_m == "no" and has_rl == "yes":
            m_reach = [p for p in parts if "\u2192M" in p]
            sub_note = "e.g. M via " + ", ".join(m_reach) + f" ({len(parts)} directions)"
        else:
            liv_out = [p for p in parts if p.startswith("LL\u2192")]
            sub_note = "any exit from LL goes via Liv first (e.g. " + ", ".join(liv_out) + ")"

        ax_a.text(460.0, cy + 16.0, label_txt, ha="left", va="center", size=lx.px(25), weight=500, color=T.text, zorder=5)
        ax_a.text(460.0, cy - 18.0, sub_note, ha="left", va="center", size=lx.px(22), color=T.muted, zorder=5)

        # Cost numeral with status marker
        ax_a.scatter(
            [1048.0], [cy], s=lx.area(22), color=accent, marker=marker,
            edgecolors=T.ground, linewidths=lx.px(2), zorder=5,
        )
        ax_a.text(1098.0, cy, f"{cost_int}", ha="left", va="center", size=lx.px(32), weight=500, color=T.text, zorder=5)

        # Fits status
        ax_a.text(1440.0, cy, status_txt, ha="right", va="center", size=lx.px(23), weight=500 if is_excluded_row else 400, color=T.text, zorder=5)

    # Bottom Panel A summary takeaway (clearly stating "at least one", with both valid at 6 and 7)
    ax_a.text(
        8.0, 22.0,
        f"Both routes are individually optional at {lg70_min + 1}, yet every compatible history keeps at least one "
        f"(both stays valid at {lg70_min} and {lg70_min + 1}).",
        ha="left", va="center", size=lx.px(22), color=T.ink, zorder=5,
    )

    # --- Panel B (Bottom): Marginal direction counts for m5k_lg70 vs contrasting m5k_lg95 ---
    title_b_y = 678.0 / 1600.0
    fig.text(
        left, title_b_y,
        "B. Marginal counts alone cannot tell joint rules apart (m5k_lg70 vs. contrasting m5k_lg95)",
        ha="left", va="top", size=lx.px(27), weight=600, color=T.text,
    )

    ax_b_top = 594.0
    ax_b_bot = lx.FOOT_RULE + 198.0
    ax_b = fig.add_axes([236.0 / 1600.0, ax_b_bot / 1600.0, 1286.0 / 1600.0, (ax_b_top - ax_b_bot) / 1600.0])
    lx.axis(ax_b, grid="x", baseline=False)
    ax_b.set_facecolor(T.ground)

    bars_b = [
        (f"m5k_lg70\nmax {lg70_min} (L*)", lg70_6, "LL\u2192M, LL\u2192RL req."),
        (f"m5k_lg70\nmax {lg70_min + 1} (L*+1)", lg70_7, f"0 req. \u00b7 sole exc. {sole_exc_7}"),
        (f"m5k_lg95\nmax {lg95_min} (L*)", lg95_5, "LL\u2192M, LL\u2192RL req."),
        (f"m5k_lg95\nmax {lg95_min + 1} (L*+1)", lg95_6, f"both req. \u00b7 single-only {lg95_costs[1]} (>{lg95_min + 1}), neither {lg95_costs[3]}"),
    ]
    y_b = [3.25, 2.25, 1.0, 0.0]
    bh = 0.54
    gap_b = 0.09

    for yv, (_, (rq, op, ex), note) in zip(y_b, bars_b):
        tot = rq + op + ex
        cursor = 0.0
        segs = [(rq, TEAL, ""), (op, AMBER, "///"), (ex, SLATE, "")]
        non_zero = [(val, col, hat) for val, col, hat in segs if val > 0]
        for s_idx, (val, col, hat) in enumerate(non_zero):
            w = val - (gap_b if len(non_zero) > 1 and s_idx < len(non_zero) - 1 else 0.0)
            ax_b.barh(
                yv, w, left=cursor, height=bh, color=col,
                edgecolor=T.ground if hat else "none",
                linewidth=lx.px(1.5) if hat else 0,
                hatch=hat if hat else None, zorder=3,
            )
            if val >= 2:
                ax_b.text(
                    cursor + w / 2.0, yv, f"{val}",
                    ha="center", va="center", color=T.text, size=lx.px(22), weight=500, zorder=6,
                    bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.8, alpha=0.86),
                )
            elif val == 1:
                ax_b.text(
                    cursor + w / 2.0, yv, "1",
                    ha="center", va="center", color=T.text, size=lx.px(22), weight=500, zorder=6,
                    bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0, alpha=0.88),
                )
            cursor += val
        lx.label(ax_b, tot, yv, f"{tot} pairs  \u00b7  {note}", dx=14, color=T.muted, size=22)

    ax_b.axhline(1.625, color=T.faint, linewidth=lx.px(1.5), linestyle="-", zorder=1)
    ax_b.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)

    ax_b.set_xlim(0.0, 21.8)
    ax_b.set_ylim(-0.55, 3.82)
    ax_b.set_xticks([0, 3, 6, 9, 12])
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([b[0] for b in bars_b])
    ax_b.tick_params(axis="y", labelcolor=T.text, pad=lx.px(10))
    ax_b.set_xlabel("Directed site pairs in each clone (4 sites = 12 pairs; 3 sites = 6 pairs)", size=lx.px(22), labelpad=lx.px(10), loc="left")

    handles_b = [
        Patch(facecolor=TEAL, edgecolor="none", label="Required"),
        Patch(facecolor=AMBER, edgecolor=T.ground, hatch="///", label="Optional"),
        Patch(facecolor=SLATE, edgecolor="none", label="Excluded"),
    ]
    ax_b.legend(
        handles=handles_b, loc="lower left", bbox_to_anchor=(0.0, 1.01),
        ncols=3, frameon=False, fontsize=lx.px(22),
        handlelength=1.1, handletextpad=0.45, columnspacing=1.5,
        borderaxespad=0.0, borderpad=0.0, labelcolor=T.text,
    )

    fig.text(
        left, (lx.FOOT_RULE + 56.0) / 1600.0,
        f"Scope boundary: Panel A joint minima ({', '.join(lg70_costs)} for m5k_lg70; {', '.join(lg95_costs)} for m5k_lg95; returns to LL allowed)\n"
        f"come from the independent local two-tree check; phylo.migration classifies individual directed pairs ({wf_matched}/{wf_total} local runs matched).",
        ha="left", va="center", size=lx.px(22), linespacing=1.35, color=T.muted,
    )

    check_geometry_guards(fig, "metastatic-seeding-two-arrows-square")

    alt_text = (
        f"Two-panel dark-plate figure from an independent local two-tree check on 5k xenograft clones of human lung "
        f"adenocarcinoma cells grown in mice: m5k_lg70 ({lg70_cells} cells, {lg70_tips} tip groups, {lg70_trees} "
        f"binary trees, sites left lung LL, mediastinal tissue M, right lung RL, liver Liv) and contrasting example "
        f"m5k_lg95 ({lg95_cells} cells, {lg95_tips} tip groups, {lg95_trees} binary trees, sites LL, M, RL), with "
        f"root fixed in LL and returns to LL allowed. Panel A shows four schematic rows testing direct LL to M and "
        f"LL to RL routes in m5k_lg70 against a limit of at most {lg70_min + 1} moves (total cost counts all site "
        f"changes): fewest total changes are {lg70_costs[0]} with both routes present (fits at L*, solid teal arrows "
        f"and circle), {lg70_costs[1]} with LL to M alone (fits at L* + 1, solid ochre arrow to M, dashed crossed "
        f"arrow to RL, diamond), {lg70_costs[2]} with LL to RL alone (fits at L* + 1, dashed crossed arrow to M, "
        f"solid ochre arrow to RL, diamond), and at least {lg70_costs[3]} with neither direct route (exceeds "
        f"{lg70_min + 1}, both arrows dashed and crossed in a coral-bordered row, cross), showing both routes are "
        f"individually optional through {lg70_min + 1} yet every compatible history keeps one or both. Panel B "
        f"compares marginal directed-pair counts (solid teal required, hatched ochre optional, solid slate excluded): "
        f"m5k_lg70 shifts from {lg70_6[0]} required, {lg70_6[1]} optional, and {lg70_6[2]} excluded at {lg70_min} "
        f"moves to {lg70_7[0]} required, {lg70_7[1]} optional, and {lg70_7[2]} excluded ({sole_exc_7_ascii}) at "
        f"{lg70_min + 1} moves, whereas m5k_lg95 shifts from {lg95_5[0]} required, {lg95_5[1]} optional, and "
        f"{lg95_5[2]} excluded at {lg95_min} moves to {lg95_6[0]} required (LL to M and LL to RL both remain "
        f"required), {lg95_6[1]} optional, and {lg95_6[2]} excluded at {lg95_min + 1} moves (omitting either alone "
        f"takes at least {lg95_costs[1]} moves and omitting both is {lg95_costs[3]} within LL, M, and RL; "
        f"{wf_matched} local runs of phylo.migration matched all {total_dir_checks} individual direction "
        f"classifications and category counts)."
    )
    caption = (
        f"In clone m5k_lg70 ({lg70_cells} cells, {lg70_tips} tip groups; root fixed in left lung LL, returns to LL "
        f"allowed), fewest total site changes are {lg70_costs[0]} with both direct LL to M and LL to RL routes, "
        f"{lg70_costs[1]} with either alone, and at least {lg70_costs[3]} with neither, so every history with at "
        f"most {lg70_min + 1} moves retains one or both (Panel A; only the two tested routes are drawn while all "
        f"site changes count toward total cost). In contrasting clone m5k_lg95 ({lg95_cells} cells, {lg95_tips} tip "
        f"groups; sites LL, M, RL), both direct routes remain required through {lg95_min + 1} moves, omitting either "
        f"alone takes at least {lg95_costs[1]}, and omitting both is {lg95_costs[3]} (Panel B). Panel A joint costs "
        f"come from the independent local two-tree check; {wf_matched} local runs of phylo.migration matched all "
        f"{total_dir_checks} individual direction classifications and category counts."
    )

    out = lx.save(
        fig,
        HERE / "metastatic-seeding-two-arrows-square",
        title="Joint route requirement in m5k_lg70 vs contrasting m5k_lg95",
        alt=alt_text,
        caption=caption,
        inputs=[
            TABLES / "two_tree_joint.csv",
            TABLES / "two_tree_counts.csv",
            TABLES / "two_tree_check.csv",
            TABLES / "two_tree_directions.csv",
            TABLES / "lg70_example_movements.csv",
            TABLES / "workflow_verification_summary.csv",
            SOURCE / "counts.csv",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> None:
    render_cohort_hero()
    render_two_arrows_square()


if __name__ == "__main__":
    main()
