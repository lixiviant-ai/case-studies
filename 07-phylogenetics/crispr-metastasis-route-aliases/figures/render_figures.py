#!/usr/bin/env python3
"""Render publication dark-plate figures for crispr-metastasis-route-aliases (GSE161363).

Reads strictly from ../results/*.{csv,json} and writes:
  - crispr-metastasis-route-aliases-hero.{png,svg,json} (1600x900 2-panel hero plate)
  - crispr-metastasis-route-aliases-scale-square.{png,svg,json} (1600x1600 square micro-visual)

Requires lixfig.py alongside this script (or on PYTHONPATH / LIXFIG_DIR) and
Inter + Source Serif 4 fonts via LIXIVIANT_FONT_DIR.
"""
from __future__ import annotations

import csv
import json
import os
import sys
from collections import Counter
from pathlib import Path

from matplotlib import patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle

_here = Path(__file__).resolve().parent
sys.path.insert(0, str(_here))
_style_dir = os.environ.get("LIXFIG_DIR")
if _style_dir:
    sys.path.insert(0, _style_dir)
import lixfig as lx  # noqa: E402

COMP = _here.parent
RES = COMP / "results"
FIG_DIR = _here


def load_csv(name: str) -> list[dict[str, str]]:
    with (RES / name).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_json(name: str) -> dict:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def count_history_edges(hist: dict) -> dict[tuple[str, str], int]:
    nodes = {nd["id"]: nd for nd in hist["nodes"]}
    counts: Counter[tuple[str, str]] = Counter()
    for nd in hist["nodes"]:
        for ch in nd.get("children", []):
            if nd["organ"] != nodes[ch]["organ"]:
                counts[(nd["organ"], nodes[ch]["organ"])] += 1
    return dict(counts)


def _draw_organ_box(ax, cx: float, cy: float, w: float, h: float, text: str,
                    edge_color: str, *, emphasis: bool = False) -> None:
    """Flat, sharp-cornered dark-plate schematic node (no fill tint, no rounding)."""
    rect = Rectangle(
        (cx - w / 2, cy - h / 2),
        w,
        h,
        facecolor=lx.T.ground,
        edgecolor=edge_color,
        linewidth=lx.px(3.5 if emphasis else 2.5),
        zorder=4,
    )
    ax.add_patch(rect)
    ax.text(
        cx,
        cy,
        text,
        ha="center",
        va="center",
        color=lx.T.text,
        size=lx.px(24),
        weight=500 if emphasis else 400,
        zorder=5,
    )


def _draw_arrow(ax, p0: tuple[float, float], p1: tuple[float, float], color: str,
                *, lw_px: float = 3.5, dashed: bool = False, rad: float = 0.0) -> None:
    arr = FancyArrowPatch(
        p0,
        p1,
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle="-|>,head_length=10,head_width=6",
        color=color,
        linewidth=lx.px(lw_px),
        linestyle=(0, (6, 4)) if dashed else "-",
        zorder=3,
    )
    ax.add_patch(arr)


def render_hero() -> Path:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    mig_rows = load_csv("gse161363_migration_5k_100k.csv")
    by_id = {r["clone_id"]: r for r in mig_rows}
    histories = load_json("competing_optimal_histories.json")
    lg70 = histories["m5k_lg70"]
    e_par = count_history_edges(lg70["history_without"])
    e_cas = count_history_edges(lg70["history_with"])
    assert sum(e_par.values()) == 6 and sum(e_cas.values()) == 6
    assert e_par == {("LL", "Liv"): 1, ("LL", "M"): 2, ("LL", "RL"): 3}
    assert e_cas == {("LL", "Liv"): 1, ("LL", "M"): 2, ("LL", "RL"): 2, ("Liv", "RL"): 1}

    decided = [r for r in mig_rows if r["audit_coverage_d0"] in ("complete", "all_directed_edges_decided")]
    n_dec = len(decided)
    n_alias = sum(1 for r in decided if int(r["aliased_directed_edges_d0"]) > 0)
    assert (n_alias, n_dec) == (49, 68)

    fig, (ax1, ax2) = lx.figure(
        headline="49 of 68 cancer clones carry tied metastasis routes\nat exact minimum migration cost",
        deck="Quinn et al. (2021) GSE161363  ·  74 eligible 5k + 100k clones (68 decided, 6 partial-edge)  ·  phylo.migration",
        source="Quinn et al. (2021)  ·  GSE161363 / Zenodo 4243162  ·  CC BY 4.0",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=[0.96, 1.04],
        gap=96,
    )

    # ---- Panel A: m5k_lg70 competing optimal histories at L* = 6 ----
    ax1.set_title("A · Clone m5k_lg70 ties two histories at L* = 6", pad=lx.px(56))
    ax1.set_xlim(0.0, 10.0)
    ax1.set_ylim(0.0, 10.75)
    ax1.axis("off")

    bw, bh = 1.65, 0.90
    x_ll, x_mid, x_rl = 1.15, 4.95, 8.65

    # Top half: History A — Pure parallel primary seeding (0 met-to-met)
    yA_ll, yA_m, yA_liv = 7.75, 8.85, 6.65
    ax1.text(0.0, 10.55, "History A: parallel primary (0 met-to-met)", ha="left", va="top",
             color=T.text, size=lx.px(23), weight=500)
    _draw_organ_box(ax1, x_ll, yA_ll, bw, bh, "LL", T.ink, emphasis=True)
    _draw_organ_box(ax1, x_mid, yA_m, bw, bh, "M", T.series[0])
    _draw_organ_box(ax1, x_mid, yA_liv, bw, bh, "Liv", T.series[0])
    _draw_organ_box(ax1, x_rl, yA_ll, bw, bh, "RL", T.series[0])

    _draw_arrow(ax1, (x_ll + bw / 2 + 0.08, yA_ll + 0.24), (x_mid - bw / 2 - 0.08, yA_m - 0.14), T.series[0])
    _draw_arrow(ax1, (x_ll + bw / 2 + 0.08, yA_ll), (x_rl - bw / 2 - 0.08, yA_ll), T.series[0])
    _draw_arrow(ax1, (x_ll + bw / 2 + 0.08, yA_ll - 0.24), (x_mid - bw / 2 - 0.08, yA_liv + 0.14), T.series[0])

    ax1.text(2.75, 8.75, f"{e_par[('LL', 'M')]}×", ha="center", va="center", color=T.text, size=lx.px(22))
    ax1.text(6.95, 8.15, f"{e_par[('LL', 'RL')]}×", ha="center", va="center", color=T.text, size=lx.px(22))
    ax1.text(2.75, 6.62, f"{e_par[('LL', 'Liv')]}×", ha="center", va="center", color=T.text, size=lx.px(22))

    # Subtle separator rule between History A and History B
    ax1.plot([0.0, 9.8], [5.72, 5.72], color=T.faint, linewidth=lx.px(2), zorder=1)

    # Bottom half: History B — Liver-to-right-lung cascade (1 met-to-met)
    yB_ll, yB_m, yB_liv = 2.75, 3.85, 1.65
    ax1.text(0.0, 5.45, "History B: Liv → RL cascade (1 met-to-met)", ha="left", va="top",
             color=T.text, size=lx.px(23), weight=500)
    _draw_organ_box(ax1, x_ll, yB_ll, bw, bh, "LL", T.ink, emphasis=True)
    _draw_organ_box(ax1, x_mid, yB_m, bw, bh, "M", T.context)
    _draw_organ_box(ax1, x_mid, yB_liv, bw, bh, "Liv", T.series[1], emphasis=True)
    _draw_organ_box(ax1, x_rl, yB_ll, bw, bh, "RL", T.series[1], emphasis=True)

    _draw_arrow(ax1, (x_ll + bw / 2 + 0.08, yB_ll + 0.24), (x_mid - bw / 2 - 0.08, yB_m - 0.14), T.context, lw_px=3.0)
    _draw_arrow(ax1, (x_ll + bw / 2 + 0.08, yB_ll), (x_rl - bw / 2 - 0.08, yB_ll), T.context, lw_px=3.0)
    _draw_arrow(ax1, (x_ll + bw / 2 + 0.08, yB_ll - 0.24), (x_mid - bw / 2 - 0.08, yB_liv + 0.14), T.context, lw_px=3.0)
    # Contested Liv -> RL cascade arrow: coral + dashed + thicker stroke (secondary cue beyond hue)
    _draw_arrow(ax1, (x_mid + bw / 2 + 0.08, yB_liv + 0.14), (x_rl - bw / 2 - 0.08, yB_ll - 0.22),
                T.series[1], lw_px=4.5, dashed=True)

    ax1.text(2.75, 3.75, f"{e_cas[('LL', 'M')]}×", ha="center", va="center", color=T.muted, size=lx.px(22))
    ax1.text(6.80, 3.15, f"{e_cas[('LL', 'RL')]}×", ha="center", va="center", color=T.muted, size=lx.px(22))
    ax1.text(2.75, 1.62, f"{e_cas[('LL', 'Liv')]}×", ha="center", va="center", color=T.muted, size=lx.px(22))
    ax1.text(7.75, 1.45, f"Liv → RL ({e_cas[('Liv', 'RL')]}×)", ha="center", va="center",
             color=T.text, size=lx.px(22), weight=500)

    ax1.text(0.0, 0.12, "Fixed-polytomy FitchCount (LL root): L* = 6, n_opt = 1",
             ha="left", va="bottom", color=T.muted, size=lx.px(22))

    # ---- Panel B: Forced vs. aliased directed edges across 7 signature clones ----
    ax2.set_title("B · Forced vs. aliased edges at L*", pad=lx.px(56))
    lx.axis(ax2, grid="x", baseline=True)

    # Bottom-to-top plotting order (so top row is largest 510-cell clone, bottom two are 0-alias controls)
    panel_b_specs = [
        ("m5k_lg97", "m5k_lg97 (27c)", "3F / 0A · binary ctrl"),
        ("m5k_lg23", "m5k_lg23 (241c)", "6F / 0A · large ctrl"),
        ("m100k_lg20", "m100k_lg20 (33c)", "2F / 1A · MS→LL 1.67→0"),
        ("m5k_lg70", "m5k_lg70 (48c)", "2F / 5A · Liv→RL tie"),
        ("m5k_lg83", "m5k_lg83 (39c)", "3F / 5A · M→Liv 1.67→0"),
        ("m5k_lg19", "m5k_lg19 (323c)", "4F / 6A · reseeding"),
        ("m5k_lg12", "m5k_lg12 (510c)", "6F / 5A · LL→Liv alias"),
    ]
    stroke = [pe.withStroke(linewidth=lx.px(6), foreground=T.ground)]
    y_pos = list(range(len(panel_b_specs)))
    gap_units = 0.14  # crisp ground-colour gap between forced and aliased segments

    for y, (cid, ylbl, note) in zip(y_pos, panel_b_specs):
        row = by_id[cid]
        f_cnt = int(row["forced_directed_edges_d0"])
        a_cnt = int(row["aliased_directed_edges_d0"])
        # Verify note counts match source CSV
        assert note.startswith(f"{f_cnt}F / {a_cnt}A"), f"Mismatch on {cid}: {f_cnt}F/{a_cnt}A vs {note}"

        if a_cnt > 0:
            ax2.barh([y], [f_cnt - gap_units / 2], left=0.0, height=0.58,
                     color=T.series[0], edgecolor=T.ground, linewidth=0, zorder=3)
            ax2.barh([y], [a_cnt - gap_units / 2], left=f_cnt + gap_units / 2, height=0.58,
                     color=T.series[1], hatch="///", edgecolor=T.ground, linewidth=0, zorder=3)
        else:
            ax2.barh([y], [f_cnt], left=0.0, height=0.58,
                     color=T.series[0], edgecolor=T.ground, linewidth=0, zorder=3)

        total_w = f_cnt + a_cnt
        is_hero = cid == "m5k_lg70"
        lx.label(
            ax2,
            total_w,
            y,
            note,
            dx=14,
            dy=0,
            ha="left",
            color=T.text,
            weight=500 if is_hero else 400,
            size=22,
            path_effects=stroke,
        )

    handles = [
        Patch(facecolor=T.series[0], edgecolor="none", label="Forced at L* (solid)"),
        Patch(facecolor=T.series[1], edgecolor=T.ground, hatch="///", label="Aliased at L* (hatched)"),
    ]
    lx.legend(ax2, handles=handles, where="above", ncols=2)

    ax2.set_xlim(0.0, 21.8)
    ax2.set_ylim(-0.65, len(panel_b_specs) - 0.25)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([s[1] for s in panel_b_specs])
    ax2.tick_params(axis="y", labelcolor=T.text)
    ax2.set_xticks([0, 2, 4, 6, 8, 10, 12])
    ax2.spines["bottom"].set_bounds(0, 12)
    ax2.set_xlabel("Directed organ-to-organ edges (L* = minimum cost)")

    alt = (
        "Two-panel dark-plate figure auditing cancer metastasis route identifiability across 74 eligible "
        "multi-organ mouse lung adenocarcinoma clones in Quinn et al. (Science 2021, GSE161363; 68 all-edges-decided, "
        "6 partial-edge bounded; 49 of 68, 72.1%, carry aliased routes at exact minimum cost L*). "
        "Left panel (A): migration schematic for clone m5k_lg70 (48 cells, 9 monochrome clades, L* = 6) contrasting "
        "two competing equal-parsimony binary refinements anchored at primary left lung LL: History A routes all six "
        "transitions directly from LL (2x M, 3x RL, 1x Liv; solid teal arrows, 0 metastasis-to-metastasis jumps), "
        "whereas History B routes LL to M (2x), LL to RL (2x), LL to Liv (1x) in muted grey and adds a dashed coral "
        "Liv to RL cascade (1x) at the identical cost L* = 6; a note states fixed-polytomy LL-anchored FitchCount "
        "reports L* = 6 and n_opt = 1 (History A only). "
        "Right panel (B): horizontal stacked bars comparing forced (solid teal) versus aliased (hatched coral) "
        "directed organ-to-organ edges at exact L* across seven signature clones: m5k_lg12 (510 cells, 6 forced, "
        "5 aliased, LL to Liv alias), m5k_lg19 (323 cells, 4 forced, 6 aliased, primary reseeding alias), m5k_lg83 "
        "(39 cells, 3 forced, 5 aliased, M to Liv drops from 1.67 to 0), m5k_lg70 (48 cells, 2 forced, 5 aliased, "
        "Liv to RL tie), m100k_lg20 (33 cells, 2 forced, 1 aliased, MS to LL drops from 1.67 to 0), and two "
        "zero-alias controls: 241-cell m5k_lg23 (6 forced, 0 aliased) and binary m5k_lg97 (27 cells, 3 forced, 0 aliased)."
    )
    caption = (
        "Competing equal-parsimony migration histories on clone m5k_lg70 at L* = 6 (Panel A) and forced-versus-aliased "
        "directed edges across seven signature GSE161363 clones including large clones m5k_lg12 (510 cells), "
        "m5k_lg19 (323 cells), and zero-alias control m5k_lg23 (241 cells) (Panel B). Across 68 all-edges-decided "
        "clones in the 74-clone 5k and 100k cohort, 49 (72.1%) carry route aliases at exact L*; 6 larger clones hit "
        "partial-edge work limits and 24 clones exceed 128 contracted clades."
    )

    out = lx.save(
        fig,
        FIG_DIR / "crispr-metastasis-route-aliases-hero",
        title="CRISPR metastasis route aliases across 74 GSE161363 lung adenocarcinoma clones",
        alt=alt,
        caption=caption,
        inputs=[
            RES / "gse161363_migration_5k_100k.csv",
            RES / "competing_optimal_histories.json",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    print("Rendered hero ->", out["png"])
    return out["png"]


def render_square_scale() -> Path:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    mig_rows = load_csv("gse161363_migration_5k_100k.csv")
    scar_rows = load_csv("gse161363_scar_audit_all.csv")

    dec0 = [r for r in mig_rows if r["audit_coverage_d0"] in ("complete", "all_directed_edges_decided")]
    dec1 = [r for r in mig_rows if r["audit_coverage_d1"] in ("complete", "all_directed_edges_decided")]
    small_sub = [r for r in mig_rows if r["small_clade_subset"] == "true"]
    large_dec = [r for r in dec0 if r["small_clade_subset"] == "false"]

    al_small = sum(1 for r in small_sub if int(r["aliased_directed_edges_d0"]) > 0)
    al_dec0 = sum(1 for r in dec0 if int(r["aliased_directed_edges_d0"]) > 0)
    al_large = sum(1 for r in large_dec if int(r["aliased_directed_edges_d0"]) > 0)
    al_dec1 = sum(1 for r in dec1 if int(r["aliased_directed_edges_d1"]) > 0)
    assert (al_small, len(small_sub)) == (13, 23)
    assert (al_dec0, len(dec0)) == (49, 68)
    assert (al_large, len(large_dec)) == (36, 45)
    assert (al_dec1, len(dec1)) == (66, 67)

    scar_by_id = {r["clone_id"]: r for r in scar_rows}
    n_scar_sup = sum(1 for r in scar_rows if int(r["supported_clade_intervals_alpha_0_05"]) > 0)
    n_scar_cross = sum(1 for r in scar_rows if int(r["cross_organ_supported_intervals"]) > 0)
    assert (n_scar_sup, n_scar_cross) == (68, 54)
    assert int(scar_by_id["m5k_lg70"]["cross_organ_supported_intervals"]) == 0
    assert int(scar_by_id["m5k_lg95"]["cross_organ_supported_intervals"]) == 0

    fig, (ax1, ax2) = lx.figure(
        headline="Larger clones alias more often, and raw Cas9 scars\nleave key cross-organ splits open",
        deck="GSE161363 5k + 100k cohort  ·  74 eligible clones (20–510 cells)  ·  phylo.migration & phylo.lineage.scar",
        source="Quinn et al. (2021)  ·  GSE161363 / Zenodo 4243162  ·  CC BY 4.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[0.88, 1.12],
        gap=124,
    )

    stroke = [pe.withStroke(linewidth=lx.px(7), foreground=T.ground)]

    # ---- Panel A: Route-aliasing share by clone scale & migration budget ----
    ax1.set_title("A · Share of decided clones with ≥1 aliased directed route")
    lx.axis(ax1, grid="x", baseline=True)

    bars_a = [
        ("Small-clade subset\n(≤16 clades, deg ≤4, L*)", 100.0 * al_small / len(small_sub),
         f"56.5%  ({al_small} / {len(small_sub)})", T.context, None),
        ("All decided clones\n(5k + 100k, L*)", 100.0 * al_dec0 / len(dec0),
         f"72.1%  ({al_dec0} / {len(dec0)})", T.ink, None),
        ("Larger clones\n(>16 clades or deg >4, L*)", 100.0 * al_large / len(large_dec),
         f"80.0%  ({al_large} / {len(large_dec)})", T.series[1], "///"),
        ("Allowing +1 step\n(L* + 1 budget)", 100.0 * al_dec1 / len(dec1),
         f"98.5%  ({al_dec1} / {len(dec1)})", T.series[1], None),
    ]
    ya = list(range(len(bars_a)))
    lx.refline(ax1, 50.0, "50%", orient="v", side="right")
    for y, (_, pct, lbl, color, hatch) in zip(ya, bars_a):
        ax1.barh([y], [pct], height=0.58, color=color, hatch=hatch, edgecolor=T.ground, linewidth=0, zorder=3)
        lx.label(ax1, pct, y, lbl, dx=14, dy=0, ha="left",
                 color=T.text, weight=500 if color in (T.ink, T.series[1]) else 400, path_effects=stroke)

    ax1.text(
        0.0, -0.86,
        "Note: 6 of 74 clones hit partial-edge limits (≥51/74 = 68.9% aliased); only m100k_lg16 stays zero-alias at L* + 1.",
        ha="left", va="center",
        color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=4,
    )

    ax1.set_xlim(0.0, 134.0)
    ax1.set_ylim(-1.32, len(bars_a) - 0.25)
    ax1.set_yticks(ya)
    ax1.set_yticklabels([b[0] for b in bars_a])
    ax1.tick_params(axis="y", labelcolor=T.text)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax1.spines["bottom"].set_bounds(0, 100)
    ax1.set_xlabel("Percentage of all-edges-decided clones carrying ≥1 aliased organ transition")

    # ---- Panel B: Individual 68 decided clones (cells vs aliased directed edges at L*) ----
    ax2.set_title("B · All 68 decided clones: aliased edges at L* vs. clone size", pad=lx.px(56))
    lx.axis(ax2, grid="y", baseline=True)

    zero_rows = [r for r in dec0 if int(r["aliased_directed_edges_d0"]) == 0]
    alias_rows = [r for r in dec0 if int(r["aliased_directed_edges_d0"]) > 0]
    coord_counts = Counter((int(r["total_cells"]), int(r["aliased_directed_edges_d0"])) for r in dec0)

    # Distinct shapes + hues (teal circles for 0-alias; coral upward triangles for aliased)
    ax2.scatter(
        [int(r["total_cells"]) for r in zero_rows],
        [int(r["aliased_directed_edges_d0"]) for r in zero_rows],
        s=lx.area(20),
        marker="o",
        color=T.series[0],
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=4,
    )
    ax2.scatter(
        [int(r["total_cells"]) for r in alias_rows],
        [int(r["aliased_directed_edges_d0"]) for r in alias_rows],
        s=lx.area(22),
        marker="^",
        color=T.series[1],
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=4,
    )

    # Mark exact ties without moving measured coordinates (hollow cream rings + disclosure)
    for (cx, cy), mult in sorted(coord_counts.items()):
        if mult > 1:
            ax2.scatter(
                [cx], [cy],
                s=lx.area(34),
                marker="o",
                facecolors="none",
                edgecolors=T.ink,
                linewidths=lx.px(2.5),
                zorder=5,
            )

    # Highlight 5 well-spaced signature clones in completely open plot regions
    by_id = {r["clone_id"]: r for r in dec0}
    lx.callout(ax2, (int(by_id["m100k_lg23"]["total_cells"]), int(by_id["m100k_lg23"]["aliased_directed_edges_d0"])),
               "m100k_lg23 (26c, 17A)", dx=34, dy=0, ha="left")
    lx.callout(ax2, (int(by_id["m5k_lg70"]["total_cells"]), int(by_id["m5k_lg70"]["aliased_directed_edges_d0"])),
               "m5k_lg70 (48c, 5A)\n0 cross-organ scars", dx=12, dy=168, ha="left")
    lx.callout(ax2, (int(by_id["m5k_lg19"]["total_cells"]), int(by_id["m5k_lg19"]["aliased_directed_edges_d0"])),
               "m5k_lg19 (323c, 6A)", dx=-18, dy=98, ha="right")
    lx.callout(ax2, (int(by_id["m5k_lg12"]["total_cells"]), int(by_id["m5k_lg12"]["aliased_directed_edges_d0"])),
               "m5k_lg12\n(510c, 5A)", dx=22, dy=54, ha="right")
    lx.callout(ax2, (int(by_id["m5k_lg23"]["total_cells"]), 0),
               "m5k_lg23 (241c, 0A ctrl)", dx=16, dy=12, ha="left")

    # Quiet-area Cas9 scar cross-check summary (top right)
    ax2.text(
        0.99, 0.96,
        "Raw Cas9 scar audit (α = 0.05):\n"
        f"{n_scar_sup}/74 clones recover supported clades ({n_scar_cross}/74 cross-organ),\n"
        "yet m5k_lg70 (7/44) & m5k_lg95 (8/42) recover 0 cross-organ.",
        transform=ax2.transAxes, ha="right", va="top",
        color=T.muted, size=lx.px(22), linespacing=1.35,
    )

    handles_b = [
        Line2D([0], [0], marker="^", linestyle="none", markersize=lx.px(18),
               markerfacecolor=T.series[1], markeredgecolor=T.ground, label=f"Aliased ({len(alias_rows)})"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=lx.px(17),
               markerfacecolor=T.series[0], markeredgecolor=T.ground, label=f"Zero-alias ({len(zero_rows)})"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=lx.px(18),
               markerfacecolor="none", markeredgecolor=T.ink, markeredgewidth=lx.px(2.5),
               label="Exact tie ring (4 at 27c, 0A; 2 at 63c, 6A)"),
    ]
    lx.legend(ax2, handles=handles_b, where="above", ncols=3)

    ax2.set_xscale("log")
    ax2.set_xlim(17.5, 640.0)
    ax2.set_ylim(-1.1, 18.8)
    ax2.set_xticks([20, 50, 100, 250, 500])
    ax2.set_xticklabels(["20", "50", "100", "250", "500"])
    ax2.set_yticks([0, 4, 8, 12, 16])
    ax2.set_xlabel("Clone size (raw cells, log scale)")
    ax2.set_ylabel("Aliased directed edges at L*")

    alt = (
        "Two-panel square dark-plate chart testing whether larger clone sizes, suboptimal migration budgets, or raw "
        "Cas9 scars eliminate cancer metastasis route aliasing across 74 eligible 5k and 100k clones in Quinn et al. "
        "(Science 2021, GSE161363). Top panel (A): horizontal bars against a dashed 50% line showing the share of "
        "all-edges-decided clones with at least one aliased directed route: 56.5% (13 of 23, grey) in the small-clade "
        "subset (at most 16 clades, degree at most 4) at L*, 72.1% (49 of 68, cream) across all decided clones at L*, "
        "80.0% (36 of 45, hatched coral) among larger clones (above 16 clades or degree above 4) at L*, and 98.5% "
        "(66 of 67, coral) when allowing one suboptimal step (L* + 1), with only negative control m100k_lg16 staying "
        "zero-alias at L* + 1 and 6 of 74 clones hitting partial-edge work limits (at least 51 of 74, 68.9%, aliased). "
        "Bottom panel (B): scatter plot of all 68 decided clones showing aliased directed edges at L* (0 to 17) versus "
        "raw clone size (20 to 510 cells, log scale), encoding 49 aliased clones as coral triangles, 19 zero-alias clones "
        "as teal circles, and two exact coordinate ties with hollow cream rings (4 clones tied at 27 cells and 0 aliases "
        "including binary control m5k_lg97; 2 clones tied at 63 cells and 6 aliases). Direct callouts highlight "
        "m100k_lg23 (26 cells, 17 aliased), m5k_lg70 (48 cells, 5 aliased, 0 cross-organ scar clades), m5k_lg19 "
        "(323 cells, 6 aliased), m5k_lg12 (510 cells, 5 aliased), and zero-alias large control m5k_lg23 (241 cells, "
        "6 forced, 0 aliased). An upper-right note summarizes the phylo.lineage.scar audit (alpha = 0.05): 68 of 74 "
        "clones recover supported clades (54 of 74 cross-organ), yet m5k_lg70 (7 of 44) and m5k_lg95 (8 of 42) recover "
        "0 cross-organ clades."
    )
    caption = (
        "Route aliasing rises from 56.5% (13/23) in small-clade clones to 80.0% (36/45) in larger GSE161363 clones "
        "at exact L* and reaches 98.5% (66/67) at L* + 1 (Panel A), while clone-level counts across all 68 decided "
        "clones separate large aliased clones such as m5k_lg19 (323 cells) and m5k_lg12 (510 cells) from zero-alias "
        "controls such as 241-cell m5k_lg23 (Panel B). Hollow cream rings mark exact coordinate ties without offsetting "
        "measured coordinates (4 clones at 27 cells, 0 aliased; 2 clones at 63 cells, 6 aliased)."
    )

    out = lx.save(
        fig,
        FIG_DIR / "crispr-metastasis-route-aliases-scale-square",
        title="Metastasis route aliasing across clone size, migration budget, and Cas9 scar support",
        alt=alt,
        caption=caption,
        inputs=[
            RES / "gse161363_migration_5k_100k.csv",
            RES / "gse161363_scar_audit_all.csv",
        ],
        formats=("png", "svg"),
        strict=True,
    )
    print("Rendered square ->", out["png"])
    return out["png"]


if __name__ == "__main__":
    render_hero()
    render_square_scale()
