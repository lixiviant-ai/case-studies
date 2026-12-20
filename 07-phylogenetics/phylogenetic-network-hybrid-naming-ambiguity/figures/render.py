#!/usr/bin/env python3
"""Render dark-plate publication figures from frozen sanitized summary tables.

Reads strictly from ../summary_tables/*.csv and outputs deterministic PNG, SVG
(path-outlined text), and JSON manifests with `lixfig.audit == []`.

Usage:
    python render.py
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import numpy as np

import lixfig as lx

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "summary_tables"

HERO_STEM = HERE / "phylogenetic-network-hybrid-naming-ambiguity-hero"
TIE_STEM = HERE / "phylogenetic-network-hybrid-naming-ambiguity-four-cycle-tie"

HERO_ALT = (
    "Two-panel dark-plate comparison of Heliconius autosomal hybrid calls and four-cycle symmetry "
    "breaking from Edelman et al. (2019). Panel A plots a six-species call matrix (Hpar, Hnum, "
    "Hbes, HmelRef, Htim, Hcyd) across seven autosomal runs on 10,350,165 sites and 9,355 50 kb "
    "gene trees: HyDe v1.0.2 flags 17 of 60 triplets across Hpar, Hnum, HmelRef, and Htim; "
    "Squirrel v2.0.1 calls the {Hnum, Hpar} clade at 207k bp, Hbes on 7 taxa at 10.35M bp, Hpar "
    "on 5 taxa with Hcyd at 10.35M bp, HmelRef on 5 taxa with Hnum at 10.35M bp, and Hcyd on 5 "
    "taxa at 207k bp, naming all six ingroup species; Lixiviant phylo.network.trees places zero "
    "hybrid dots, locking two scaffold cuts while holding the reticulated blob open. Panel B "
    "stacks two horizontal bar charts: top bars show the autosomal quartet (HmelRef, Hbes, Hpar, "
    "Etal) concordance factors across 9,355 windows at 53.3% (4,988), 30.8% (2,881), and 15.9% "
    "(1,486), where all four hybrid placements tie identically (Delta logL = 0); bottom bars show "
    "five-port (+Hnum) Z-chromosome chr21 pure-tree deviance across 481 windows, where dropping "
    "Hpar yields 0.05 deviance (83.0% tree) versus 13.2 for Etal, 150.2 for Hnum, 198.0 for Hbes, "
    "and 328.3 for HmelRef."
)

HERO_CAPTION = (
    "HyDe v1.0.2 and Squirrel v2.0.1 collectively name all six Heliconius ingroup species (plus "
    "the {Hnum, Hpar} clade) as hybrid across the same 10.35M autosomal sites, whereas Lixiviant "
    "phylo.network.trees locks two scaffold cuts and leaves the reticulated blob open with zero "
    "guessed hybrids. On (HmelRef, Hbes, Hpar, Etal), all four four-cycle hybrid placements fit "
    "all 9,355 autosomal 50 kb gene trees identically (Delta logL = 0), until adding fifth cycle "
    "port Hnum and contrasting autosomes against Z chromosome chr21 (481 trees) isolates Hpar "
    "(pure-tree deviance 0.05 vs. 13.2 to 328.3)."
)

TIE_ALT = (
    "Square dark-plate diagram pairing two four-cycle networks with a horizontal bar chart "
    "contrasting Heliconius autosomes (9,355 trees) and Z chromosome chr21 (481 trees) from "
    "Edelman et al. (2019). Top schematics compare Candidate 1 (Hpar hybrid with 28.5% HmelRef "
    "and 71.5% Hbes reticulation edges) against Candidate 2 (Hbes hybrid with 71.5% Hpar and "
    "28.5% Etal-stem edges) around the same circular order on (HmelRef, Hbes, Hpar, Etal); both "
    "predict identical quartet concordance factors (53.3%, 30.8%, 15.9%) and log-pseudolikelihood "
    "of -9,263.98 (max |Delta CF| = 0.000000, Delta logL = 0.000000). Bottom paired bars cross a "
    "dashed 50% majority line: inside the four-cycle, split (HmelRef, Hpar | Hbes, Etal) flips "
    "from 30.8% on autosomes to 51.1% on chr21, whereas dropping Hpar from the five-port cycle "
    "leaves (HmelRef, Etal | Hbes, Hnum) at 59.4% autosomal and 83.0% chr21 support (pure-tree "
    "deviance 0.05); all 7 of 7 majority-topology flips across 35 quartets include Hpar (0 of 15 "
    "without Hpar)."
)

TIE_CAPTION = (
    "Placing the hybrid node on Hpar or on Hbes around the same four-cycle circular order predicts "
    "the exact same quartet concordance factors (53.3%, 30.8%, 15.9%) and multinomial "
    "log-pseudolikelihood (-9,263.98) across all 9,355 autosomal 50 kb gene trees. Contrasting "
    "autosomes against Z chromosome chr21 (481 trees) and adding fifth port Hnum breaks the tie: "
    "(HmelRef, Hpar | Hbes, Etal) flips minor to major (30.8% to 51.1%) while dropping Hpar "
    "recovers pure tree (HmelRef, Etal | Hbes, Hnum) at 83.0% support (deviance 0.05)."
)


def read_csv(name: str) -> list[dict[str, str]]:
    with open(TABLES / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def multinomial_ll(counts: tuple[int, int, int], probs: tuple[float, float, float]) -> float:
    return sum(c * math.log(p) for c, p in zip(counts, probs) if c > 0)


def tree_deviance(counts: tuple[int, int, int], maj_idx: int) -> tuple[float, float]:
    tot = sum(counts)
    p_obs = tuple(c / tot for c in counts)
    ll_sat = multinomial_ll(counts, p_obs)
    p_maj = max(1.0 / 3.0, counts[maj_idx] / tot)
    p_min = (1.0 - p_maj) / 2.0
    probs = tuple(p_maj if i == maj_idx else p_min for i in range(3))
    return 2.0 * (ll_sat - multinomial_ll(counts, probs)), counts[maj_idx] / tot


def load_quartet_counts() -> dict[tuple[str, str, str, str], tuple[tuple[int, int, int], tuple[int, int, int]]]:
    out = {}
    for row in read_csv("quartet_counts_exact_35.csv"):
        q = (row["taxon1"], row["taxon2"], row["taxon3"], row["taxon4"])
        ca = (int(row["auto_count_01_23"]), int(row["auto_count_02_13"]), int(row["auto_count_03_12"]))
        cz = (int(row["z_count_01_23"]), int(row["z_count_02_13"]), int(row["z_count_03_12"]))
        out[q] = (ca, cz)
    return out


def render_hero() -> None:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    hyde_rows = read_csv("hyde_significant_triplets.csv")
    sq_rows = read_csv("squirrel_hybrid_flips.csv")
    nt_rows = read_csv("lixiviant_network_trees_audit.csv")
    qcounts = load_quartet_counts()

    hyde_auto = [r for r in hyde_rows if r["partition"] == "Autosomes_chr1_20"]
    hyde_species = sorted({r["called_hybrid"] for r in hyde_auto})
    sq_lookup = {(r["subset_id"], r["partition_sampling"]): r["called_hybrid"] for r in sq_rows}
    nt_auto = next(r for r in nt_rows if r["run_id"] == "A1_trees_auto_7tax_9355")

    # Core 4-cycle counts & 5-port Z-chr21 deviances
    core_auto = qcounts[("HmelRef", "Hbes", "Hpar", "Etal")][0]
    n_auto = sum(core_auto)
    core_cf = [100.0 * c / n_auto for c in core_auto]

    five_port_spec = [
        ("Drop Hpar", ("HmelRef", "Hbes", "Hnum", "Etal"), 2),
        ("Drop Etal", ("HmelRef", "Hbes", "Hnum", "Hpar"), 2),
        ("Drop Hnum", ("HmelRef", "Hbes", "Hpar", "Etal"), 1),
        ("Drop Hbes", ("HmelRef", "Hnum", "Hpar", "Etal"), 2),
        ("Drop HmelRef", ("Hbes", "Hnum", "Hpar", "Etal"), 2),
    ]
    z_dev_rows = []
    for lbl, qrem, midx in five_port_spec:
        dev, maj_cf = tree_deviance(qcounts[qrem][1], midx)
        z_dev_rows.append((lbl, dev, 100.0 * maj_cf))

    # Build wide canvas with custom right-column split (Panel A left; Panel B top+bottom right)
    fig = lx.plt.figure(figsize=(1600 / lx.DPI, 900 / lx.DPI), dpi=lx.DPI)
    renderer = fig.canvas.get_renderer()
    width, height = 1600, 900
    left = lx.MARGIN / width
    y = height - lx.TOP
    head = fig.text(
        left, y / height,
        "Same autosomes, all six species called hybrid.\nFifth port and chr21 isolate H. pardalinus.",
        ha="left", va="top", family=lx.SERIF, weight=400,
        size=lx.px(lx.TYPE.headline), linespacing=1.10, color=T.text,
    )
    y = head.get_window_extent(renderer).y0
    deck = fig.text(
        left, (y - 18) / height,
        f"Edelman et al. (2019)  ·  10.35M autosomal sites  ·  {n_auto:,d} auto & 481 Z-chr21 50 kb trees",
        ha="left", va="top", size=lx.px(lx.TYPE.deck), linespacing=1.35, color=T.muted,
    )
    y = deck.get_window_extent(renderer).y0

    fig.add_artist(lx.plt.Line2D([left, 1 - left], [lx.FOOT_RULE / height] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(
        left, lx.FOOT_TEXT / height,
        "Edelman et al. (2019)  ·  Zenodo 5039535  ·  CC0-1.0",
        ha="left", va="center", size=lx.px(lx.TYPE.note), color=T.muted,
    )
    fig.text(
        1 - left, lx.FOOT_TEXT / height,
        "lixiviant.ai",
        ha="right", va="center", size=lx.px(lx.TYPE.note), weight=500, color=T.text,
    )

    top_px, bot_px = y - 34, lx.FOOT_RULE + 46
    panel_title_y = top_px / height
    # Align Panel A title with 72 px shared left margin; Panel B title aligns with right column
    right_col_x = 0.545
    fig.text(left, panel_title_y, "A. Autosomal hybrid calls across 6 species",
             ha="left", va="top", size=lx.px(26), weight=600, color=T.text)
    fig.text(right_col_x, panel_title_y, "B. Four-cycle tie (all 4 placements: Δ logL = 0)",
             ha="left", va="top", size=lx.px(26), weight=600, color=T.text)

    # Exact pixel-safe axes boxes (leaving room for y-tick labels strictly inside [left, 1-left])
    ax_a = fig.add_axes([0.215, (bot_px + 38) / height, 0.295, (top_px - 76 - (bot_px + 38)) / height])
    ax_b1 = fig.add_axes([0.700, 0.505, (1 - left) - 0.700, (top_px - 44) / height - 0.505])
    fig.text(right_col_x, 0.438, "Five-port (+Hnum) Z-chr21 deviance (481 trees)",
             ha="left", va="top", size=lx.px(24), weight=600, color=T.text)
    ax_b2 = fig.add_axes([0.655, (bot_px + 36) / height, (1 - left) - 0.655, 0.392 - (bot_px + 36) / height])
    fig.lx = lx.SimpleNamespace(width=width, height=height, top=top_px, bottom=bot_px, theme=T.name)

    # --- Panel A: Six-species hybrid call matrix (Hpar & Hnum adjacent so {Hpar,Hnum} clade crosses zero columns) ---
    species_cols = ["Hpar", "Hnum", "Hbes", "HmelRef", "Htim", "Hcyd"]
    species_short = ["Hpar", "Hnum", "Hbes", "Hmel", "Htim", "Hcyd"]
    rows_a = [
        (f"HyDe ({len(hyde_auto)}/60)", set(hyde_species), "single"),
        ("Squirrel 7-tax, 207k", set(sq_lookup[("7tax_all", "Autosomes_stride50")].split("+")), "clade"),
        ("Squirrel 7-tax, 10.35M", {sq_lookup[("7tax_all", "Autosomes_full_all_sites")]}, "single"),
        ("Squirrel 5-tax (+Hcyd)", {sq_lookup[("5tax_mel_cyd_bes_par_Etal", "Autosomes_full_all_sites")]}, "single"),
        ("Squirrel 5-tax (+Hnum)", {sq_lookup[("5tax_mel_num_bes_par_Etal", "Autosomes_full_all_sites")]}, "single"),
        ("Squirrel 5-tax (207k)", {sq_lookup[("5tax_cyd_bes_num_par_Etal", "Autosomes_stride50")]}, "single"),
        ("phylo.network.trees", set(), "lixiviant"),
    ]

    lx.axis(ax_a, grid=None, baseline=False)
    n_rows = len(rows_a)
    for ridx, (rlabel, called, kind) in enumerate(rows_a):
        y_pos = n_rows - 1 - ridx
        # Subtle row guide line
        line_col = T.ink_dim if kind == "lixiviant" else T.grid
        line_ls = "--" if kind == "lixiviant" else "-"
        ax_a.plot([-0.25, len(species_cols) - 0.75], [y_pos, y_pos],
                  color=line_col, linewidth=lx.px(2), linestyle=line_ls, zorder=1)
        if kind == "clade":
            idxs = sorted(species_cols.index(sp) for sp in called)
            ax_a.plot(idxs, [y_pos, y_pos], color=T.series[1], linewidth=lx.px(7), zorder=3)
            for ix in idxs:
                ax_a.scatter(
                    [ix], [y_pos], s=lx.area(24), marker="s",
                    color=T.series[1], edgecolors=T.ground, linewidths=lx.px(3), zorder=4,
                )
        elif kind == "single":
            for sp in called:
                ix = species_cols.index(sp)
                is_hpar = (sp == "Hpar")
                ax_a.scatter(
                    [ix], [y_pos],
                    s=lx.area(26 if is_hpar else 23),
                    marker="o" if is_hpar else "D",
                    color=T.series[0] if is_hpar else T.series[1],
                    edgecolors=T.ground, linewidths=lx.px(3), zorder=4,
                )
        elif kind == "lixiviant":
            cuts = nt_auto["locked_scaffold_cuts"]
            ax_a.text(
                2.5, y_pos,
                f"0 guessed  ·  {cuts} scaffold cuts locked",
                ha="center", va="center", color=T.ink, weight=500,
                size=lx.px(22), zorder=5,
                bbox=dict(boxstyle="square,pad=0.22", facecolor=T.ground, edgecolor="none"),
            )

    # Column highlight track behind Hpar (col 0), ending cleanly above the Lixiviant row
    ax_a.plot([0, 0], [0.62, n_rows - 0.45], color=T.faint, linewidth=lx.px(2), linestyle=":", zorder=0)

    ax_a.set_xlim(-0.55, len(species_cols) - 0.45)
    ax_a.set_ylim(-0.65, n_rows - 0.35)
    ax_a.set_xticks(range(len(species_cols)))
    ax_a.set_xticklabels(species_short, fontsize=lx.px(22), color=T.text)
    ax_a.xaxis.tick_top()
    ax_a.tick_params(axis="x", pad=lx.px(6))
    ax_a.set_yticks([n_rows - 1 - i for i in range(n_rows)])
    ax_a.set_yticklabels([r[0] for r in rows_a], fontsize=lx.px(22), color=T.text)
    ytick_labels = ax_a.get_yticklabels()
    ytick_labels[-1].set_color(T.ink)
    ytick_labels[-1].set_fontweight(500)

    # Compact frameless key aligned with left margin below Panel A
    key_handles = [
        lx.plt.Line2D([], [], marker="o", linestyle="None", markersize=lx.px(15),
                      markerfacecolor=T.series[0], markeredgecolor=T.ground, label="Hpar"),
        lx.plt.Line2D([], [], marker="D", linestyle="None", markersize=lx.px(14),
                      markerfacecolor=T.series[1], markeredgecolor=T.ground, label="Other species"),
        lx.plt.Line2D([], [], marker="s", linestyle="-", linewidth=lx.px(4), markersize=lx.px(13),
                      color=T.series[1], markerfacecolor=T.series[1], markeredgecolor=T.ground, label="Clade"),
    ]
    fig.legend(
        handles=key_handles, loc="lower left", bbox_to_anchor=(left, (lx.FOOT_RULE + 18) / height),
        ncols=3, frameon=False, fontsize=lx.px(22), labelcolor=T.muted,
        handletextpad=0.35, columnspacing=1.2,
    )

    # --- Panel B1 (top right): 4-cycle exact CF tie ---
    lx.axis(ax_b1, grid="x", baseline=False)
    b1_labels = [
        "Hmel,Etal | Hbes,Hpar",
        "Hmel,Hpar | Hbes,Etal",
        "Hmel,Hbes | Hpar,Etal",
    ]
    b1_vals = [core_cf[2], core_cf[1], core_cf[0]]
    b1_cnts = [core_auto[2], core_auto[1], core_auto[0]]
    b1_y = [2, 1, 0]
    b1_colors = [T.series[0], T.series[2], T.context]
    ax_b1.barh(b1_y, b1_vals, height=0.58, color=b1_colors)
    ax_b1.axvline(0, color=T.axis, linewidth=lx.px(2))
    for yp, val, cnt in zip(b1_y, b1_vals, b1_cnts):
        lx.label(ax_b1, val, yp, f"{val:.1f}% ({cnt:,d})", dx=10, size=22, color=T.text)
    ax_b1.set_xlim(0, 92)
    ax_b1.set_xticks([0, 25, 50])
    ax_b1.set_xticklabels(["0%", "25%", "50%"], fontsize=lx.px(22))
    ax_b1.set_yticks(b1_y)
    ax_b1.set_yticklabels(b1_labels, fontsize=lx.px(22), color=T.text)

    # --- Panel B2 (bottom right): 5-port Z-chr21 deviance tie-breaker ---
    lx.axis(ax_b2, grid="x", baseline=False)
    b2_y = list(range(len(z_dev_rows) - 1, -1, -1))
    b2_vals = [r[1] for r in z_dev_rows]
    b2_colors = [T.ink, T.context, T.context, T.context, T.series[1]]
    draw_vals = [max(v, 5.0) for v in b2_vals]
    ax_b2.barh(b2_y, draw_vals, height=0.58, color=b2_colors)
    ax_b2.axvline(0, color=T.axis, linewidth=lx.px(2))
    for yp, (lbl, dev, pct) in zip(b2_y, z_dev_rows):
        if lbl == "Drop Hpar":
            lx.label(ax_b2, 6.0, yp, f"{dev:.2f} ({pct:.1f}% tree)", dx=10, size=22, color=T.ink, weight=500)
        elif lbl == "Drop HmelRef":
            lx.label(ax_b2, dev, yp, f"{dev:.1f} (Squirrel)", dx=10, size=22, color=T.text)
        else:
            lx.label(ax_b2, dev, yp, f"{dev:.1f}", dx=10, size=22, color=T.text)
    ax_b2.set_xlim(0, 560)
    ax_b2.set_xticks([0, 100, 200, 300])
    ax_b2.set_xticklabels(["0", "100", "200", "300"], fontsize=lx.px(22))
    ax_b2.set_yticks(b2_y)
    ax_b2.set_yticklabels([r[0] for r in z_dev_rows], fontsize=lx.px(22), color=T.text)
    ax_b2.get_yticklabels()[0].set_color(T.ink)
    ax_b2.get_yticklabels()[0].set_fontweight(500)
    ax_b2.set_xlabel("Pure-tree deviance (lower = cleaner tree)", fontsize=lx.px(22), labelpad=lx.px(6))

    lx.save(
        fig, HERO_STEM,
        title="Same autosomes, all six Heliconius species called hybrid",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[
            TABLES / "hyde_significant_triplets.csv",
            TABLES / "squirrel_hybrid_flips.csv",
            TABLES / "quartet_counts_exact_35.csv",
            TABLES / "lixiviant_network_trees_audit.csv",
        ],
        strict=True,
    )
    lx.plt.close(fig)


def _draw_four_cycle(ax, T, *, title: str, hybrid: str, edge_color: str, gamma1: float,
                     retic_dashed: bool, hybrid_marker: str, pred_line: str) -> None:
    ax.set_facecolor(T.ground)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlim(-2.25, 2.25)
    ax.set_ylim(-2.15, 2.05)

    # Diamond cycle vertices: top=Etal, left=HmelRef, right=Hbes, bottom=Hpar
    v = {
        "Etal": (0.0, 0.92),
        "HmelRef": (-0.98, 0.0),
        "Hbes": (0.98, 0.0),
        "Hpar": (0.0, -0.92),
    }
    tips = {
        "Etal": (0.0, 1.48),
        "HmelRef": (-1.58, 0.0),
        "Hbes": (1.58, 0.0),
        "Hpar": (0.0, -1.48),
    }
    cycle_edges = [
        ("Etal", "HmelRef"),
        ("Etal", "Hbes"),
        ("HmelRef", "Hpar"),
        ("Hbes", "Hpar"),
    ]

    # Pendant edges (highlight hybrid pendant)
    for taxon, (vx, vy) in v.items():
        tx, ty = tips[taxon]
        col = edge_color if taxon == hybrid else T.context
        lw = lx.px(5 if taxon == hybrid else 4)
        ax.plot([vx, tx], [vy, ty], color=col, linewidth=lw, zorder=2)

    # Cycle edges: undirected muted vs directed reticulation edges entering hybrid
    ls_retic = (0, (6, 3)) if retic_dashed else "-"
    for u, w in cycle_edges:
        if hybrid in (u, w):
            src = w if u == hybrid else u
            sx, sy = v[src]
            dx, dy = v[hybrid]
            # Shorten endpoints so arrowhead lands cleanly outside hybrid marker
            vec = np.array([dx - sx, dy - sy])
            dist = float(np.linalg.norm(vec))
            uvec = vec / dist
            p0 = np.array([sx, sy]) + uvec * 0.14
            p1 = np.array([dx, dy]) - uvec * 0.18
            arrow = mpatches.FancyArrowPatch(
                tuple(p0), tuple(p1),
                arrowstyle="-|>,head_length=12,head_width=7",
                color=edge_color, linewidth=lx.px(5), linestyle=ls_retic, zorder=4,
            )
            ax.add_patch(arrow)
        else:
            ax.plot([v[u][0], v[w][0]], [v[u][1], v[w][1]], color=T.context, linewidth=lx.px(4), zorder=2)

    # Nodes: circular grey non-hybrids vs distinct-shape highlighted hybrid
    for taxon, (vx, vy) in v.items():
        if taxon == hybrid:
            ax.scatter(
                [vx], [vy], s=lx.area(30), marker=hybrid_marker,
                color=edge_color, edgecolors=T.ground, linewidths=lx.px(3), zorder=5,
            )
        else:
            ax.scatter(
                [vx], [vy], s=lx.area(20), marker="o",
                color=T.muted, edgecolors=T.ground, linewidths=lx.px(3), zorder=5,
            )

    # Taxon labels (always text ink, never data color!)
    ax.text(0.0, 1.62, "Etal (outgroup)", ha="center", va="bottom", color=T.text, size=lx.px(23))
    ax.text(-1.66, 0.0, "HmelRef", ha="right", va="center", color=T.text, size=lx.px(23))
    if hybrid == "Hbes":
        ax.text(1.66, 0.0, "Hbes\n(hybrid)", ha="left", va="center", color=T.text, weight=500, size=lx.px(23))
        ax.text(0.0, -1.62, "Hpar", ha="center", va="top", color=T.text, size=lx.px(23))
        # Reticulation edge weights
        ax.text(0.68, 0.56, f"{100 * gamma1:.1f}%", ha="left", va="bottom", color=T.text, weight=500, size=lx.px(22))
        ax.text(0.68, -0.56, f"{100 * (1 - gamma1):.1f}%", ha="left", va="top", color=T.text, weight=500, size=lx.px(22))
    else:
        ax.text(1.66, 0.0, "Hbes", ha="left", va="center", color=T.text, size=lx.px(23))
        ax.text(0.0, -1.62, "Hpar (hybrid)", ha="center", va="top", color=T.text, weight=500, size=lx.px(23))
        ax.text(-0.68, -0.56, f"{100 * gamma1:.1f}%", ha="right", va="top", color=T.text, weight=500, size=lx.px(22))
        ax.text(0.68, -0.56, f"{100 * (1 - gamma1):.1f}%", ha="left", va="top", color=T.text, weight=500, size=lx.px(22))

    ax.text(0.0, -2.06, pred_line, ha="center", va="center", color=T.muted, size=lx.px(22))
    ax.set_title(title, loc="left", pad=lx.px(12), fontsize=lx.px(26), color=T.text)


def render_four_cycle_tie() -> None:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    qcounts = load_quartet_counts()
    core_auto, core_z = qcounts[("HmelRef", "Hbes", "Hpar", "Etal")]
    drop_auto, drop_z = qcounts[("HmelRef", "Hbes", "Hnum", "Etal")]

    n_auto = sum(core_auto)
    n_z = sum(core_z)
    obs_cf = tuple(c / n_auto for c in core_auto)
    obs_ll = multinomial_ll(core_auto, obs_cf)
    z_param = 3.0 * obs_cf[0]
    gamma1 = (obs_cf[1] - obs_cf[0]) / (1.0 - z_param)

    split_flip_auto = 100.0 * core_auto[1] / n_auto   # 30.80%
    split_flip_z = 100.0 * core_z[1] / n_z            # 51.14%
    drop_dev_z, drop_pct_z = tree_deviance(drop_z, 2) # 0.05, 82.95%
    drop_pct_auto = 100.0 * drop_auto[2] / n_auto     # 59.42%
    drop_pct_z *= 100.0

    # Verify exact flip count from table
    flips_all = [q for q, (ca, cz) in qcounts.items()
                 if max(range(3), key=lambda k: ca[k]) != max(range(3), key=lambda k: cz[k])]
    flips_hpar = sum("Hpar" in q for q in flips_all)

    fig = lx.plt.figure(figsize=(1600 / lx.DPI, 1600 / lx.DPI), dpi=lx.DPI)
    renderer = fig.canvas.get_renderer()
    width, height = 1600, 1600
    left = lx.MARGIN / width
    y = height - lx.TOP
    head = fig.text(
        left, y / height,
        "Same 9,355 gene trees, opposite hybrid calls.\nOnly a fifth port and chr21 break the tie.",
        ha="left", va="top", family=lx.SERIF, weight=400,
        size=lx.px(lx.TYPE.headline), linespacing=1.12, color=T.text,
    )
    y = head.get_window_extent(renderer).y0
    deck = fig.text(
        left, (y - 20) / height,
        f"Heliconius four-cycle (HmelRef, Hbes, Hpar, Etal)  ·  {n_auto:,d} autosomal & {n_z:,d} Z-chr21 trees",
        ha="left", va="top", size=lx.px(lx.TYPE.deck), linespacing=1.35, color=T.muted,
    )
    y = deck.get_window_extent(renderer).y0

    fig.add_artist(lx.plt.Line2D([left, 1 - left], [lx.FOOT_RULE / height] * 2, color=T.faint, linewidth=lx.px(2)))
    fig.text(
        left, lx.FOOT_TEXT / height,
        "Edelman et al. (2019)  ·  Zenodo 5039535  ·  CC0-1.0",
        ha="left", va="center", size=lx.px(lx.TYPE.note), color=T.muted,
    )
    fig.text(
        1 - left, lx.FOOT_TEXT / height,
        "lixiviant.ai",
        ha="right", va="center", size=lx.px(lx.TYPE.note), weight=500, color=T.text,
    )

    top_px, bot_px = y - 62, lx.FOOT_RULE + 52
    # Top row: two schematic axes; middle banner text; bottom row: paired horizontal bars
    top_gs = gridspec.GridSpec(
        1, 2, figure=fig,
        left=left, right=1 - left,
        bottom=0.515, top=top_px / height,
        wspace=0.10,
    )
    ax_s1 = fig.add_subplot(top_gs[0, 0])
    ax_s2 = fig.add_subplot(top_gs[0, 1])

    obs_ll_str = f"−{abs(obs_ll):,.2f}"
    pred_str = f"CFs: {100*obs_cf[2]:.1f}% · {100*obs_cf[1]:.1f}% · {100*obs_cf[0]:.1f}%  |  logL = {obs_ll_str}"
    _draw_four_cycle(
        ax_s1, T,
        title="A. Candidate 1: Hpar hybrid (solid arrows)",
        hybrid="Hpar", edge_color=T.ink, gamma1=gamma1,
        retic_dashed=False, hybrid_marker="D", pred_line=pred_str,
    )
    _draw_four_cycle(
        ax_s2, T,
        title="B. Candidate 2: Hbes hybrid (dashed arrows)",
        hybrid="Hbes", edge_color=T.series[1], gamma1=gamma1,
        retic_dashed=True, hybrid_marker="s", pred_line=pred_str,
    )

    # Clean flat tie summary hairline + text (no rounded pill box)
    fig.add_artist(lx.plt.Line2D([left, 1 - left], [0.478, 0.478], color=T.faint, linewidth=lx.px(2)))
    fig.text(
        0.5, 0.450,
        "Exact four-cycle tie across all 4 placements: max |Δ CF| = 0.000000  ·  Δ logL = 0.000000",
        ha="center", va="center", color=T.ink, weight=500, size=lx.px(25),
    )
    fig.add_artist(lx.plt.Line2D([left, 1 - left], [0.422, 0.422], color=T.faint, linewidth=lx.px(2)))

    # Bottom Panel C: Autosomes vs Z-chr21 bar chart
    bot_gs = gridspec.GridSpec(
        1, 1, figure=fig,
        left=0.31, right=1 - left,
        bottom=(bot_px + 34) / height, top=0.345,
    )
    ax_c = fig.add_subplot(bot_gs[0, 0])
    fig.lx = lx.SimpleNamespace(width=width, height=height, top=top_px, bottom=bot_px, theme=T.name)

    lx.axis(ax_c, grid="x", baseline=False)
    groups_y = np.array([1.0, 0.0])
    bar_h = 0.30
    auto_vals = [split_flip_auto, drop_pct_auto]
    z_vals = [split_flip_z, drop_pct_z]

    ax_c.barh(groups_y + bar_h / 2 + 0.02, auto_vals, height=bar_h, color=T.context, label=f"Autosomes chr1–20 (n = {n_auto:,d})")
    ax_c.barh(groups_y - bar_h / 2 - 0.02, z_vals, height=bar_h, color=T.ink, label=f"Z chromosome chr21 (n = {n_z:,d})")
    ax_c.axvline(0, color=T.axis, linewidth=lx.px(2))
    lx.refline(ax_c, 50.0, "50% majority", orient="v", side="right")

    # Direct numeric + outcome labels (30.8% ends cleanly before the 50% majority line)
    lx.label(ax_c, split_flip_auto, 1.0 + bar_h / 2 + 0.02, f"{split_flip_auto:.1f}%", dx=14, size=23, color=T.muted)
    lx.label(ax_c, split_flip_z, 1.0 - bar_h / 2 - 0.02, f"{split_flip_z:.1f}%  ·  flips to major", dx=14, size=23, color=T.ink, weight=500)
    lx.label(ax_c, drop_pct_auto, 0.0 + bar_h / 2 + 0.02, f"{drop_pct_auto:.1f}%", dx=14, size=23, color=T.muted)
    lx.label(ax_c, drop_pct_z, 0.0 - bar_h / 2 - 0.02, f"{drop_pct_z:.1f}%  ·  deviance {drop_dev_z:.2f}", dx=14, size=23, color=T.ink, weight=500)

    ax_c.set_xlim(0, 125)
    ax_c.set_ylim(-0.55, 1.55)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=lx.px(23))
    ax_c.set_yticks(groups_y)
    ax_c.set_yticklabels([
        "Four-cycle split\n(Hmel,Hpar | Hbes,Etal)",
        "Drop Hpar (5-port)\n(Hmel,Etal | Hbes,Hnum)",
    ], fontsize=lx.px(23), color=T.text)
    ax_c.set_xlabel("Share of 50 kb gene trees supporting split (%)", fontsize=lx.px(23), labelpad=lx.px(10))

    # Align Panel C title with shared left margin (72 px)
    fig.text(
        left, 0.395,
        f"C. Fifth port (+Hnum) & Z-chr21 break the tie ({flips_hpar}/{len(flips_all)} quartet flips include Hpar)",
        ha="left", va="top", size=lx.px(27), weight=600, color=T.text,
    )
    lx.legend(ax_c, where="above", ncols=2, fontsize=lx.px(22))

    lx.save(
        fig, TIE_STEM,
        title="Same 9,355 gene trees, opposite hybrid calls",
        alt=TIE_ALT,
        caption=TIE_CAPTION,
        inputs=[
            TABLES / "quartet_counts_exact_35.csv",
            TABLES / "quartet_concordance_factors_35.csv",
        ],
        strict=True,
    )
    lx.plt.close(fig)


if __name__ == "__main__":
    render_hero()
    render_four_cycle_tie()
    print("Rendered hero and four-cycle-tie figures cleanly (audit == []).")
