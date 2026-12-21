#!/usr/bin/env python3
"""Render dark-plate hero (1600x900) and multi-assay square (1600x1600) figures.

Reads strictly from ../results/*.csv and ../results/baseline_summary.json.
Uses lixfig.py in the same directory with strict font and layout audit checks.
Set LIXIVIANT_FONT_DIR to a directory containing Inter and Source Serif 4 fonts
before running if fonts are not installed system-wide.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import lixfig as lx  # noqa: E402

RESULTS = HERE.parent / "results"

HERO_ALT = (
    "Two-panel dark chart of MZ1-BRD4BD2-VHL (alpha 16-19.2, VHL 9-11 nM) versus its "
    "8x static alias (alpha 2.0-2.4, VHL 72-88 nM). Panel A shows superposed steady-state "
    "BRD4 hook curves from 0.01 nM to 100 uM (max difference below 10^-12, Dmax 94.8%, "
    "d* 31.5 nM, static Jacobian rank 1/5). Panel B shows strictly disjoint post-washout "
    "catalytic trajectories per loaded E3 ligase across 512 exact corners and 2,000 Monte "
    "Carlo draws (70.8% width), bounded by 0.0475 to 0.1384 versus 0.0066 to 0.0196 "
    "(gap 0.0279, at least 2.41x worst-case, 2.419x exact, 7.11x midpoint)."
)

HERO_CAPTION = (
    "Left (A): Paired parameter draws from the cooperative MZ1-BRD4BD2-VHL box "
    "(alpha in [16, 19.2], E_total in [9, 11] nM) and its 8x static alias "
    "(alpha in [2.0, 2.4], E_total in [72, 88] nM) produce identical steady-state BRD4 "
    "hook curves across 0.01 nM to 100 uM (max |Delta| < 10^-12, Dmax 94.8%, d* 31.5 nM, "
    "static Jacobian rank 1/5; shaded grey band marks the shared parameter-box envelope). "
    "Right (B): Post-washout cumulative catalytic events per drug-loaded E3 ligase (N_CE) "
    "over 0 to 15 min across all 512 exact kinetic corners (shaded bands and midpoint lines), "
    "compared beside the 2,000-draw Monte Carlo span (70.8% of 512-corner width) and "
    "deterministic interval bounds ([0.0475, 0.1384] vs. [0.0066, 0.0196], strict gap 0.0279, "
    "worst-case ratio >= 2.41x, exact 2.419x, midpoint 7.11x). Mechanistic assay design only."
)

SQUARE_ALT = (
    "Three-panel dark chart of PROTAC washout confounders, BET ternary SAR dominance, "
    "and control calibration. Panel A compares intracellular drug-depot events across three "
    "efflux regimes against the intrinsic MZ1-BRD4BD2 ternary ratchet (0.1229 to 0.3066): "
    "fast clearance (0.0013 to 0.0135) stays ratchet-dominated (gap 0.1094), intermediate "
    "efflux (0.0313 to 0.3779) overlaps, and slow lipophilic depot (0.3134 to 3.2393) exceeds "
    "0.3066 (depot-confounded). Panel B shows Gadd 2017 BET ITC ternary peak intervals "
    "across eight complexes (8/28 strict pairs, 6/15 wild-type), where Brd4BD2_WT "
    "(0.658 to 1.616 nM) overlaps Brd3BD2_WT (0.329 to 1.821 nM) despite a 21.7x Roy 2019 SPR "
    "half-life gap (130 s vs. 6 s). Panel C shows per-loaded-E3 washout intervals across "
    "four controls: primary 8x alias (at least 2.41x) and f=0 zero-retention (at least "
    "2.33x) separate cleanly, while 1.25x weak-alias and identical-regime nulls overlap "
    "with 0/4 false separations each."
)

SQUARE_CAPTION = (
    "Top (A): Intracellular drug-depot catalytic-event bounds across three efflux regimes "
    "compared against the intrinsic MZ1-BRD4BD2 ternary ratchet [0.1229, 0.3066] (cream "
    "vertical band) on a log10 scale; fast clearance stays ratchet-dominated (gap 0.1094), "
    "intermediate efflux overlaps, and slow lipophilic depot ([0.3134, 3.2393]) exceeds "
    "0.3066 (depot-confounded). Middle (B): Equilibrium ternary peak-height bounds for eight "
    "Gadd et al. (2017) Table 1 BET complexes (six wild-type, two interface mutants; 8/28 "
    "strict pairs, 6/15 wild-type) aligned with Roy et al. (2019) SPR dissociation half-lives "
    "(n.m. = not measured); Brd4BD2_WT and Brd3BD2_WT overlap statically despite a 21.7x SPR "
    "half-life gap (130 s vs. 6 s). Bottom (C): Per-loaded-E3 washout interval calibration "
    "across primary 8x alias, f = 0 zero-retention control, 1.25x weak alias, and identical "
    "regime (Model A upper teal lane, comparison lower coral lane; 0/4 false separations on "
    "both nulls)."
)


def load_csv_columns(path: Path) -> dict[str, np.ndarray | list[str]]:
    with path.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out: dict[str, np.ndarray | list[str]] = {}
    for k in rows[0]:
        try:
            out[k] = np.array([float(r[k]) for r in rows], dtype=float)
        except ValueError:
            out[k] = [r[k] for r in rows]
    return out


def load_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def render_hero() -> None:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    hook = load_csv_columns(RESULTS / "static_hook_curve.csv")
    traj = load_csv_columns(RESULTS / "washout_trajectories.csv")
    probes = {(r["case"], r["probe"]): r for r in load_csv_rows(RESULTS / "probe_discrimination.csv")}
    base = json.loads((RESULTS / "baseline_summary.json").read_text(encoding="utf-8"))

    p1 = probes[("primary_8x_alias", "frozen_target_washout")]
    a_lo, a_hi = float(p1["declared_low"]), float(p1["declared_high"])
    b_lo, b_hi = float(p1["comparison_low"]), float(p1["comparison_high"])
    gap = float(p1["strict_separation_margin"])

    mc = base["monte_carlo_2000_vs_512_corners"]
    mc_a_lo, mc_a_hi = mc["mc_2000_model_a_nce"]
    mc_b_lo, mc_b_hi = mc["mc_2000_model_b_nce"]

    col_a = T.series[0]   # teal (#2fb5a3)
    col_b = T.series[1]   # coral (#e8704f)
    col_gap = T.ink       # cream (#fefdd0)
    opaque_bg = dict(facecolor=T.ground, edgecolor="none", pad=3)

    fig, (ax1, ax2) = lx.figure(
        headline="Identical static hook curves, ≥ 2.41× washout gap.",
        deck="MZ1–BRD4BD2 (α 16–19.2, VHL 9–11 nM) vs. 8× alias (α 2.0–2.4, VHL 72–88 nM)  ·  512 corners & 2k MC",
        source="Gadd et al. (2017) · PDB 5T35 · Roy et al. (2019) · PMC6423499 · CC BY 4.0",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(0.92, 1.18),
        gap=96,
    )

    # ------------------------------------------------------------------
    # PANEL A: Superposed Static Hook Curves
    # ------------------------------------------------------------------
    d = hook["dose_nM"]
    ya = 100.0 * hook["model_a_mid_remaining"]
    yb = 100.0 * hook["model_b_mid_remaining"]
    y_min = 100.0 * hook["box_min_remaining"]
    y_max = 100.0 * hook["box_max_remaining"]

    ax1.set_xscale("log")
    ax1.fill_between(d, y_min, y_max, color=T.context, alpha=0.22, zorder=1)
    ax1.plot(d, ya, color=col_a, lw=lx.px(4.2), zorder=3)
    ax1.plot(d, yb, color=col_b, lw=lx.px(3.6), ls=(0, (6, 4)), zorder=4)

    # Pulse dose vertical marker in lower well
    ax1.plot([30.0, 30.0], [0.0, 28.0], color=T.muted, lw=lx.px(2.0), ls=(0, (3, 3)), zorder=2)
    ax1.text(
        48.0, 20.0, "Pulse 30 nM",
        color=T.muted, fontsize=lx.px(22), ha="left", va="center", bbox=opaque_bg, zorder=5,
    )

    # Frameless in-well summary metrics centered cleanly inside wide upper well (zero curve overlap)
    ax1.text(
        31.5, 64.0,
        "max |Δ| < 10⁻¹²  ·  Dmax 94.8%\nd* = 31.5 nM  ·  rank 1 / 5",
        color=T.text, fontsize=lx.px(22), ha="center", va="center",
        linespacing=1.35, bbox=opaque_bg, zorder=5,
    )

    # Clean two-line swatch legend inside upper-center whitespace (text in T.text)
    ax1.plot([0.22, 0.72], [99.0, 99.0], color=col_a, lw=lx.px(4.2), zorder=5)
    ax1.scatter([0.47], [99.0], s=lx.area(12), color=col_a, marker="o", linewidths=0, zorder=6)
    ax1.text(1.05, 99.0, "MZ1–BRD4BD2 (slow-off, t½ ≈ 131 s)",
             color=T.text, fontsize=lx.px(22), va="center", ha="left", bbox=opaque_bg, zorder=5)

    ax1.plot([0.22, 0.72], [85.5, 85.5], color=col_b, lw=lx.px(3.6), ls=(0, (6, 4)), zorder=5)
    ax1.scatter([0.47], [85.5], s=lx.area(12), color=col_b, marker="s", linewidths=0, zorder=6)
    ax1.text(1.05, 85.5, "8× static alias (fast-off, t½ ≈ 16 s)",
             color=T.text, fontsize=lx.px(22), va="center", ha="left", bbox=opaque_bg, zorder=5)

    ax1.set_xlim(1e-2, 1e5)
    ax1.set_ylim(-2, 112)
    ax1.set_xticks([1e-2, 1e0, 1e2, 1e4])
    ax1.set_xticklabels(["0.01", "1", "100", "10⁴"])
    ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Degrader concentration (nM)", fontsize=lx.px(24), color=T.muted, labelpad=10)
    ax1.set_ylabel("Steady-state BRD4 remaining (%)", fontsize=lx.px(24), color=T.muted, labelpad=10)
    ax1.set_title("A  Static hook curves coincide across 7 decades", loc="left",
                  fontsize=lx.px(26), fontweight=600, color=T.text, pad=18)
    lx.axis(ax1, grid="y")

    # ------------------------------------------------------------------
    # PANEL B: Pulsed Washout Trajectories + 2k MC + Deterministic Bounds
    # ------------------------------------------------------------------
    t = traj["time_min"]
    ax2.fill_between(t, traj["nce_a_min"], traj["nce_a_max"], color=col_a, alpha=0.22, zorder=2)
    ax2.plot(t, traj["nce_a_mid"], color=col_a, lw=lx.px(4.0), zorder=4)
    ax2.scatter([t[-1]], [traj["nce_a_mid"][-1]], s=lx.area(14), color=col_a, marker="o", linewidths=0, zorder=5)

    ax2.fill_between(t, traj["nce_b_min"], traj["nce_b_max"], color=col_b, alpha=0.25, zorder=2)
    ax2.plot(t, traj["nce_b_mid"], color=col_b, lw=lx.px(3.6), ls=(0, (6, 4)), zorder=4)
    ax2.scatter([t[-1]], [traj["nce_b_mid"][-1]], s=lx.area(14), color=col_b, marker="s", linewidths=0, zorder=5)

    # Strictly disjoint gap corridor
    ax2.axhspan(b_hi, a_lo, color=col_gap, alpha=0.10, zorder=1)
    ax2.axhline(a_lo, color=col_a, lw=lx.px(1.5), ls="--", alpha=0.70, zorder=2)
    ax2.axhline(b_hi, color=col_b, lw=lx.px(1.5), ls="--", alpha=0.70, zorder=2)

    # Vertical separator before right-hand summary interval columns
    ax2.axvline(15.5, color=T.faint, lw=lx.px(1.5), ls=":", zorder=1)

    # Column 1 (x = 17.3): 2,000-draw MC span (70.8% width) — muted inner interval with caps
    x_mc = 17.3
    ax2.vlines(x_mc, mc_a_lo, mc_a_hi, color=T.muted, lw=lx.px(4.0), capstyle="butt", zorder=4)
    ax2.hlines([mc_a_lo, mc_a_hi], x_mc - 0.35, x_mc + 0.35, color=T.muted, lw=lx.px(2.0), zorder=4)
    ax2.vlines(x_mc, mc_b_lo, mc_b_hi, color=T.muted, lw=lx.px(4.0), capstyle="butt", zorder=4)
    ax2.hlines([mc_b_lo, mc_b_hi], x_mc - 0.35, x_mc + 0.35, color=T.muted, lw=lx.px(2.0), zorder=4)
    ax2.text(x_mc, 0.149, "2k MC", color=T.muted, fontsize=lx.px(22), ha="center", va="bottom")

    # Column 2 (x = 20.1): Exact deterministic bounds with symmetric end-ticks
    x_bd = 20.1
    ax2.vlines(x_bd, a_lo, a_hi, color=col_a, lw=lx.px(5.5), capstyle="butt", zorder=5)
    ax2.hlines([a_lo, a_hi], x_bd - 0.42, x_bd + 0.42, color=col_a, lw=lx.px(2.4), zorder=5)
    ax2.vlines(x_bd, b_lo, b_hi, color=col_b, lw=lx.px(5.5), capstyle="butt", zorder=5)
    ax2.hlines([b_lo, b_hi], x_bd - 0.42, x_bd + 0.42, color=col_b, lw=lx.px(2.4), zorder=5)
    ax2.text(x_bd, 0.149, "Bounds", color=T.text, fontsize=lx.px(22), ha="center", va="bottom", weight=500)

    # Direct series labels in T.text with colored markers (zero colored text)
    ax2.scatter([0.8], [0.146], s=lx.area(14), color=col_a, marker="o", linewidths=0, zorder=6)
    ax2.text(1.5, 0.146, "MZ1–BRD4BD2 [0.0475, 0.1384]",
             color=T.text, fontsize=lx.px(22), ha="left", va="center", weight=500, bbox=opaque_bg, zorder=5)

    ax2.scatter([5.2], [0.0005], s=lx.area(14), color=col_b, marker="s", linewidths=0, zorder=6)
    ax2.text(5.9, 0.0005, "8× alias [0.0066, 0.0196]",
             color=T.text, fontsize=lx.px(22), ha="left", va="center", weight=500, bbox=opaque_bg, zorder=5)

    # Separation gap callout cleanly inside t = 3..15.3 corridor (clear of curve and separator)
    ax2.text(
        2.95, 0.5 * (a_lo + b_hi),
        f"Gap {gap:.4f} · ≥ 2.41× (2.419×; 7.11× mid)",
        color=col_gap, fontsize=lx.px(22), ha="left", va="center", weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )

    ax2.set_xlim(0.0, 21.6)
    ax2.set_ylim(-0.006, 0.162)
    ax2.set_xticks([0, 3, 6, 9, 12, 15])
    ax2.set_yticks([0.00, 0.04, 0.08, 0.12, 0.16])
    ax2.set_xlabel("Time after drug washout (min)", fontsize=lx.px(24), color=T.muted, labelpad=10)
    ax2.set_ylabel("Catalytic events / loaded E3", fontsize=lx.px(24), color=T.muted, labelpad=10)
    ax2.set_title("B  Pulsed washout separates with zero overlap", loc="left",
                  fontsize=lx.px(26), fontweight=600, color=T.text, pad=18)
    lx.axis(ax2, grid="y")

    out = lx.save(
        fig,
        HERE / "protac-static-alias-hero",
        title="Identical static hook curves separate by >= 2.41x after washout",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[
            RESULTS / "static_hook_curve.csv",
            RESULTS / "washout_trajectories.csv",
            RESULTS / "probe_discrimination.csv",
            RESULTS / "baseline_summary.json",
        ],
        strict=True,
    )
    print("HERO_SAVED:", out["png"])


def render_square() -> None:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    efflux = load_csv_rows(RESULTS / "efflux_confounder_audit.csv")
    sar = load_csv_rows(RESULTS / "sar_gadd2017_dominance.csv")
    probes = {(r["case"], r["probe"]): r for r in load_csv_rows(RESULTS / "probe_discrimination.csv")}

    col_a = T.series[0]     # teal (#2fb5a3)
    col_b = T.series[1]     # coral (#e8704f)
    col_blue = T.series[2]  # blue (#5b9bee)
    col_ink = T.ink         # cream (#fefdd0)
    opaque_bg = dict(facecolor=T.ground, edgecolor="none", pad=3)

    fig, (ax1, ax2, ax3) = lx.figure(
        headline="Efflux depots confound washout.\nStatic BET SAR separates 8 of 28 pairs.",
        deck="MZ1–BRD4BD2 efflux regimes (3)  ·  Gadd 2017 BET ITC peaks (8) vs. Roy 2019 SPR t½  ·  controls",
        source="Gadd et al. (2017) · PDB 5T35 · Roy et al. (2019) · PMC6423499 · CC BY 4.0",
        size="square",
        nrows=3,
        ncols=1,
        height_ratios=(1.0, 1.85, 1.15),
        gap=112,
    )

    # ------------------------------------------------------------------
    # PANEL A: 3-Regime Intracellular Efflux Audit vs. Intrinsic Ratchet
    # ------------------------------------------------------------------
    ratchet_lo = float(efflux[0]["intrinsic_ratchet_low"])
    ratchet_hi = float(efflux[0]["intrinsic_ratchet_high"])

    ax1.set_xscale("log")
    ax1.axvspan(ratchet_lo, ratchet_hi, color=col_ink, alpha=0.12, zorder=1)
    ax1.axvline(ratchet_lo, color=col_ink, lw=lx.px(1.8), ls="--", alpha=0.75, zorder=2)
    ax1.axvline(ratchet_hi, color=col_ink, lw=lx.px(1.8), ls="--", alpha=0.75, zorder=2)
    ax1.text(
        np.sqrt(ratchet_lo * ratchet_hi), 2.52,
        "Intrinsic ratchet [0.1229, 0.3066]",
        color=col_ink, fontsize=lx.px(22), ha="center", va="bottom", weight=500, bbox=opaque_bg, zorder=6,
    )

    regime_cfg = [
        ("fast_clearance", "Fast clearance\n(0.4–0.6/min, 5–10%)", col_a, "o", "Ratchet dominated  ·  gap 0.1094", "right"),
        ("intermediate_efflux", "Intermediate efflux\n(0.05–0.10/min, 20–35%)", T.context, "D", "Overlaps ratchet  ·  [0.0313, 0.3779]", "right"),
        ("slow_lipophilic_depot", "Slow lipophilic depot\n(0.01–0.02/min, 40–60%)", col_b, "s", "Depot confounded  ·  [0.3134, 3.2393] (> 0.3066)", "right"),
    ]
    eff_by_reg = {r["regime"]: r for r in efflux}
    y_pos_a = [2.0, 1.0, 0.0]
    y_labels_a = []
    for y, (key, label, col, mk, note, _) in zip(y_pos_a, regime_cfg):
        row = eff_by_reg[key]
        lo, hi = float(row["depot_events_low"]), float(row["depot_events_high"])
        ax1.hlines(y, lo, hi, color=col, lw=lx.px(6.0), capstyle="butt", zorder=4)
        ax1.scatter([lo, hi], [y, y], s=lx.area(16), color=col, marker=mk, linewidths=0, zorder=5)
        y_labels_a.append(label)
        if key == "fast_clearance":
            # Subtle dotted bridge showing the 0.1094 gap to the unbroken ratchet band
            ax1.plot([hi * 1.15, ratchet_lo * 0.90], [y, y], color=T.faint, lw=lx.px(1.8), ls=":", zorder=3)
            ax1.text(0.46, y, note, color=T.text, fontsize=lx.px(22), ha="left", va="center", bbox=opaque_bg, zorder=6)
        elif key == "intermediate_efflux":
            ax1.text(0.46, y, note, color=T.muted, fontsize=lx.px(22), ha="left", va="center", bbox=opaque_bg, zorder=6)
        else:
            ax1.text(hi * 1.32, y, note, color=T.text, fontsize=lx.px(22), ha="left", va="center", weight=500, bbox=opaque_bg, zorder=6)

    ax1.set_xlim(8e-4, 520.0)
    ax1.set_ylim(-0.55, 2.85)
    ax1.set_yticks(y_pos_a)
    ax1.set_yticklabels(y_labels_a, color=T.text, fontsize=lx.px(22))
    ax1.set_xticks([1e-3, 1e-2, 1e-1, 1e0, 1e1])
    ax1.set_xticklabels(["0.001", "0.01", "0.1", "1", "10"])
    ax1.set_xlabel("Depot catalytic events / ternary complex (log₁₀ scale)", fontsize=lx.px(23), color=T.muted, labelpad=8)
    ax1.set_title("A  Intracellular drug efflux vs. intrinsic ternary ratchet (3 regimes)", loc="left",
                  fontsize=lx.px(26), fontweight=600, color=T.text, pad=16)
    lx.axis(ax1, grid="x", baseline=False)

    # ------------------------------------------------------------------
    # PANEL B: Gadd 2017 Table 1 BET ITC Ternary Peak Intervals vs. Roy 2019 SPR t½
    # ------------------------------------------------------------------
    # Order: 6 wild-type complexes descending by upper/mid peak, then 2 interface mutants
    sar_order = [
        "Brd4BD2_WT",
        "Brd3BD2_WT",
        "Brd3BD1_WT",
        "Brd4BD1_WT",
        "Brd2BD1_WT",
        "Brd2BD2_WT",
        "Brd4BD2_QVK",
        "Brd2BD1_KEA",
    ]
    sar_by_id = {r["complex_id"]: r for r in sar}
    y_pos_b = [7.4, 6.4, 5.4, 4.4, 3.4, 2.4, 1.0, 0.0]

    # Highlight the static overlap zone between Brd4BD2_WT and Brd3BD2_WT
    b4_lo = float(sar_by_id["Brd4BD2_WT"]["peak_height_low_nM"])
    b4_hi = float(sar_by_id["Brd4BD2_WT"]["peak_height_high_nM"])
    ax2.fill_betweenx([6.05, 7.75], b4_lo, b4_hi, color=col_ink, alpha=0.09, zorder=1)
    ax2.axhline(1.70, color=T.faint, lw=lx.px(1.5), ls=":", zorder=1)
    # Place group labels in empty right side of the data area (zero mark collision)
    ax2.text(1.86, 1.88, "Wild-type (6/15 strict pairs)", color=T.muted, fontsize=lx.px(22), ha="right", va="bottom", bbox=opaque_bg, zorder=4)
    ax2.text(1.86, 1.50, "Interface mutants", color=T.muted, fontsize=lx.px(22), ha="right", va="top", bbox=opaque_bg, zorder=4)

    # Subtle vertical divider and header for right-aligned Roy 2019 SPR half-lives
    ax2.axvline(1.94, color=T.faint, lw=lx.px(1.5), ls=":", zorder=1)
    x_spr = 2.04
    ax2.text(x_spr, 8.24, "Roy 2019 SPR t½", color=T.muted, fontsize=lx.px(22), ha="left", va="center", weight=500)

    y_labels_b = []
    for y, cid in zip(y_pos_b, sar_order):
        row = sar_by_id[cid]
        lo, hi = float(row["peak_height_low_nM"]), float(row["peak_height_high_nM"])
        spr_raw = row["roy2019_spr_t12_s"]
        is_mut = row["class"] == "interface_mutant"

        if cid == "Brd4BD2_WT":
            col, mk, ls, face = col_ink, "o", "-", col_ink
            spr_txt = "130 s  (anchor)"
        elif cid == "Brd3BD2_WT":
            col, mk, ls, face = col_b, "s", "-", col_b
            spr_txt = "6 s  (21.7× faster; overlaps)"
        elif cid == "Brd2BD2_WT":
            col, mk, ls, face = col_blue, "D", "-", col_blue
            spr_txt = "67.4 s  (ITC vs. SPR gap)"
        elif is_mut:
            col, mk, ls, face = T.context, "o", (0, (5, 3)), T.ground
            spr_txt = "not measured"
        else:
            col, mk, ls, face = T.context, "o", "-", T.context
            spr_txt = f"{spr_raw} s"

        ax2.plot([lo, hi], [y, y], color=col, lw=lx.px(5.0), ls=ls, solid_capstyle="butt", zorder=4)
        ax2.scatter(
            [lo, hi], [y, y],
            s=lx.area(15),
            facecolor=face,
            edgecolor=col,
            linewidths=lx.px(2.4),
            marker=mk,
            zorder=5,
        )
        # Right-side Roy 2019 SPR column (text in T.text / T.muted)
        txt_col = T.text if cid in ("Brd4BD2_WT", "Brd3BD2_WT", "Brd2BD2_WT") else T.muted
        txt_wt = 500 if cid in ("Brd4BD2_WT", "Brd3BD2_WT") else 400
        ax2.text(x_spr, y, spr_txt, color=txt_col, fontsize=lx.px(22), ha="left", va="center", weight=txt_wt)
        y_labels_b.append(cid.replace("_", " "))

    ax2.set_xlim(0.0, 3.10)
    ax2.set_ylim(-0.65, 8.65)
    ax2.set_yticks(y_pos_b)
    ax2.set_yticklabels(y_labels_b, color=T.text, fontsize=lx.px(22))
    ax2.set_xticks([0.0, 0.5, 1.0, 1.5, 1.85])
    ax2.set_xticklabels(["0.0", "0.5", "1.0", "1.5", "1.85"])
    ax2.set_xlabel("Equilibrium ternary complex peak height (nM, Gadd 2017 Table 1 full-SEM ITC)", fontsize=lx.px(23), color=T.muted, labelpad=8)
    ax2.set_title("B  Gadd 2017 BET ITC peaks overlap for Brd4BD2 and Brd3BD2 (8/28 strict, 6/15 WT)", loc="left",
                  fontsize=lx.px(26), fontweight=600, color=T.text, pad=16)
    lx.axis(ax2, grid="x", baseline=False)

    # ------------------------------------------------------------------
    # PANEL C: Washout Control Calibration (Positive + 2 Null Controls)
    # ------------------------------------------------------------------
    ctrl_cfg = [
        ("primary_8x_alias", "Primary 8× alias", "≥ 2.41×  ·  disjoint (gap 0.0279)"),
        ("control_f0_no_retention", "f = 0 control (no recycling)", "≥ 2.33×  ·  disjoint (gap 0.0258)"),
        ("null_weak_alias_1p25x", "1.25× weak alias (null)", "Overlaps  ·  0/4 false splits"),
        ("null_identical_regime", "Identical A vs. A (null)", "Overlaps  ·  0/4 false splits"),
    ]
    y_pos_c = [3.0, 2.0, 1.0, 0.0]
    y_labels_c = []
    lane = 0.17

    for y, (case_key, label, verdict_txt) in zip(y_pos_c, ctrl_cfg):
        row = probes[(case_key, "frozen_target_washout")]
        d_lo, d_hi = float(row["declared_low"]), float(row["declared_high"])
        c_lo, c_hi = float(row["comparison_low"]), float(row["comparison_high"])
        is_disjoint = row["ordering"] == "declared_higher"

        # Upper lane: Model A (teal, solid, circle endpoints)
        ax3.plot([d_lo, d_hi], [y + lane, y + lane], color=col_a, lw=lx.px(4.8), solid_capstyle="butt", zorder=4)
        ax3.scatter([d_lo, d_hi], [y + lane, y + lane], s=lx.area(13), color=col_a, marker="o", linewidths=0, zorder=5)

        # Lower lane: Comparison (coral, dashed, square endpoints — resolves exact tie on Identical A vs. A)
        ax3.plot([c_lo, c_hi], [y - lane, y - lane], color=col_b, lw=lx.px(4.2), ls=(0, (6, 3)), solid_capstyle="butt", zorder=4)
        ax3.scatter([c_lo, c_hi], [y - lane, y - lane], s=lx.area(13), color=col_b, marker="s", linewidths=0, zorder=5)

        ax3.text(
            0.146, y, verdict_txt,
            color=T.text if is_disjoint else T.muted,
            fontsize=lx.px(22), ha="left", va="center",
            weight=500 if is_disjoint else 400,
        )
        y_labels_c.append(label)

    # Compact two-item legend in top header strip (cleanly separated)
    ax3.plot([0.002, 0.015], [3.62, 3.62], color=col_a, lw=lx.px(4.8), solid_capstyle="butt", zorder=5)
    ax3.scatter([0.0085], [3.62], s=lx.area(12), color=col_a, marker="o", linewidths=0, zorder=6)
    ax3.text(0.019, 3.62, "Model A (upper lane)", color=T.text, fontsize=lx.px(22), ha="left", va="center")

    ax3.plot([0.092, 0.105], [3.62, 3.62], color=col_b, lw=lx.px(4.2), ls=(0, (6, 3)), solid_capstyle="butt", zorder=5)
    ax3.scatter([0.0985], [3.62], s=lx.area(12), color=col_b, marker="s", linewidths=0, zorder=6)
    ax3.text(0.109, 3.62, "Comparison box (lower lane)", color=T.text, fontsize=lx.px(22), ha="left", va="center")

    ax3.set_xlim(0.0, 0.242)
    ax3.set_ylim(-0.55, 3.92)
    ax3.set_yticks(y_pos_c)
    ax3.set_yticklabels(y_labels_c, color=T.text, fontsize=lx.px(22))
    ax3.set_xticks([0.00, 0.04, 0.08, 0.12, 0.14])
    ax3.set_xticklabels(["0.00", "0.04", "0.08", "0.12", "0.14"])
    ax3.set_xlabel("Post-washout catalytic events / loaded E3 (N_CE deterministic bounds)", fontsize=lx.px(23), color=T.muted, labelpad=8)
    ax3.set_title("C  Washout control calibration (positive f = 0 control; 0/4 false splits on nulls)", loc="left",
                  fontsize=lx.px(26), fontweight=600, color=T.text, pad=16)
    lx.axis(ax3, grid="x", baseline=False)

    out = lx.save(
        fig,
        HERE / "protac-static-alias-square",
        title="Efflux depots confound washout; static BET SAR separates 8 of 28 pairs",
        alt=SQUARE_ALT,
        caption=SQUARE_CAPTION,
        inputs=[
            RESULTS / "efflux_confounder_audit.csv",
            RESULTS / "sar_gadd2017_dominance.csv",
            RESULTS / "probe_discrimination.csv",
        ],
        strict=True,
    )
    print("SQUARE_SAVED:", out["png"])


def main() -> None:
    render_hero()
    render_square()


if __name__ == "__main__":
    main()
