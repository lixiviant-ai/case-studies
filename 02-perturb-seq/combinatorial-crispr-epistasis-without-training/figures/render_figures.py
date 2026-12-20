#!/usr/bin/env python3
"""Render dark-plate figures for the Norman et al. (2019) combinatorial CRISPRa study.

Reads strictly from ../results/*.csv and outputs deterministic PNG, SVG, and
JSON manifests via lixfig.py (strict=True, audit == []).
"""
from __future__ import annotations

import csv
import os
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
sys.path.insert(0, str(HERE))

import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import numpy as np

import lixfig as lx

HERO_ALT = (
    "Two-panel dark-plate figure benchmarking zero-training combinatorial CRISPRa epistasis "
    "prediction across 119 evaluable K562 double perturbations (N >= 100 per arm) from Norman et al. "
    "(Science 2019; GSE133344, scPerturb Zenodo 13350497, CC BY 4.0). Left panel (A): target-state "
    "occupancy shares across seven representative pairs spanning three regimes, comparing Raw Linear "
    "addition (open coral diamonds), Lixiviant perturb.compose-stationary.v1 nominal Laplace +1 "
    "prediction (filled teal squares), raw-count Wilson-Goodman 95% additive boxes (horizontal teal "
    "bars, with fitness-widened rho = 0.5 lower extensions for suppression), and measured double-guide "
    "shares with observed Wilson-Goodman 95% intervals (cream circles with whiskers) against the 100% "
    "physical ceiling. Under pool saturation, Raw Linear predicts an impossible 127.3% for CEBPE+CEBPA "
    "(Lixiviant 75.9%, measured 66.1%), 96.7% for CEBPB+MAPK1 (59.6% vs. 58.0%), and 47.0% for "
    "CDKN1B+CDKN1A (31.8% vs. 32.1%). On shared-source synergies, CBL+CNN1 (27.0% measured vs. 11.6% "
    "nominal) and DUSP9+SNAI1 (51.4% vs. 17.1%) exceed nominal predictions yet overlap their "
    "finite-sample Wilson-Goodman boxes (2.7% to 46.8% and 3.8% to 78.4%). Under fitness-robust "
    "suppression, measured shares fall strictly below both additive and rho = 0.5 fitness-adjusted "
    "lower bounds on DUSP9+MAPK1 (1.4%, observed upper 6.0% vs. additive lower 29.8% and rho = 0.5 "
    "lower 13.5%) and DUSP9+KLF1 (15.8%, observed upper 23.1% vs. additive lower 58.5% and rho = 0.5 "
    "lower 34.2%). Right panel (B): paired horizontal bar chart of Laplace +1 median Total Variation "
    "error across all 111 matched pairs (solid bars) and 24 low-GI non-interacting pairs (hatched "
    "bars). Lixiviant reaches 0.177 overall and 0.115 on low-GI pairs versus Clipped Linear (0.219 "
    "and 0.226), Softmax / CLR (0.226 and 0.291), and Raw Linear (0.246 and 0.251; two-sided paired "
    "Wilcoxon p <= 1.03e-4 for N = 111 and p <= 5.0e-4 for N = 24), with 0 of 111 out-of-simplex "
    "predictions versus 99 of 111 (107 of 119 overall) for Raw Linear, while on the 22 of 119 raw "
    "unsmoothed valid pairs Lixiviant (0.191) and Clipped Linear (0.193) are statistically tied "
    "(p = 0.85)."
)

HERO_CAPTION = (
    "Zero-training Markov composition separates finite-pool saturation from fitness-robust "
    "epistasis across 119 evaluable Norman et al. (2019) K562 double-CRISPRa pairs (N >= 100 per "
    "arm). Left (A): target-state occupancy across pool saturation, shared-source synergy, and "
    "fitness-robust suppression showing Raw Linear (open coral diamonds), Lixiviant nominal Laplace "
    "+1 predictions (teal squares), raw-count Wilson-Goodman 95% additive boxes (teal bars; dashed "
    "extension to rho = 0.5 lower bound on suppression pairs), and measured shares with observed "
    "Wilson-Goodman 95% intervals (cream circles with whiskers). Right (B): Laplace +1 median Total "
    "Variation error across all 111 matched pairs (solid) and 24 low-GI non-interacting pairs "
    "(hatched; two-sided paired Wilcoxon p <= 1.03e-4 and p <= 5.0e-4), with raw unsmoothed parity "
    "disclosed on the 22 of 119 valid pairs (0.191 vs. 0.193, p = 0.85). Data: Norman et al. "
    "(Science 2019, GSE133344) via scPerturb (Peidli et al., Nature Methods 2024; Zenodo 13350497, "
    "CC BY 4.0)."
)

SQUARE_ALT = (
    "Three-panel square dark-plate figure auditing single-batch raw-count closure, fitness-selection "
    "triage, and four-cut clustering resolution invariance for perturb.compose-stationary.v1 on "
    "Norman et al. (Science 2019; GSE133344, CC BY 4.0). Top panel (A): raw-count "
    "Wilson-Goodman 95% box closure rates across the 119 evaluable pairs (N >= 100) compared with "
    "distinct-source-only uniform bands (which cannot bound shared-source pairs, 0 of 72); "
    "raw-count Wilson-Goodman boxes close all 72 of 72 shared-source pairs (100.0%), close "
    "distinct-source pairs on 46 of 47 (97.9%, leaving only LHX1+ELMSAN1 unresolved), and reach "
    "118 of 119 total closure (99.2%; 130 of 131 = 99.2% across all doubles with 0 of 12 false "
    "calls on pairs below 100 cells). Middle panel (B): fitness-selection triage of the 16 "
    "non-additive pairs at max_log_growth_shift rho = 0 across four growth-shift tolerances, "
    "separating transcriptional epistasis (solid bars) from fitness-explainable deviations "
    "(hatched grey bars): 16 robust and 0 fitness-explainable at rho = 0, 13 and 3 at rho = 0.1, "
    "9 and 7 at rho = 0.2, and 4 robust versus 12 fitness-explainable at rho = 0.5 (with "
    "DUSP9+KLF1 remaining the sole survivor under global FWER or per-combination Bernstein boxes). "
    "Bottom panel (C): four-cut nested clustering resolution audit from 12 states down to 9, 8, "
    "and 7 states (cut_7_prog_stress differs from cut_8_prog_all on 17 of 17 queries) plotting "
    "distinct marker shapes per cut (circle 12, square 9, triangle 8, diamond 7) against measured "
    "double-guide shares and observed Wilson-Goodman 95% intervals (cream circles with whiskers). "
    "All four canonical fitness-robust pairs stay strictly separated from measured occupancy across "
    "every cut: DUSP9+MAPK1 (36.5% to 52.4% predicted vs. 1.4% measured), DUSP9+KLF1 (59.9% to "
    "72.7% vs. 15.8%), IGDCC3+MAPK1 (40.6% to 51.7% vs. 4.6%), and MAPK1+PRTG (38.0% to 50.7% "
    "vs. 3.4%), whereas pool-saturation controls CEBPE+CEBPA (75.9% to 77.7% vs. 66.1%) and "
    "CEBPB+MAPK1 (59.6% to 62.2% vs. 58.0%) remain additive-consistent across all four cuts "
    "(alongside 9 of 9 negative and four-way disjoint hypergeometric control splits)."
)

SQUARE_CAPTION = (
    "Single-batch raw-count Wilson-Goodman count boxes close 118 of 119 pre-declared pairs (99.2%, "
    "covering all 72 of 72 shared-source pairs where distinct-source-only uniform bands cannot "
    "apply; Panel A), filter 12 of 16 non-additive hits as fitness-explainable by "
    "max_log_growth_shift rho = 0.5 (Panel B), and verify that all four canonical fitness-robust "
    "epistatic pairs remain strictly separated from measured occupancy across four nested state "
    "cuts from 12 down to 7 states while pool-saturation controls stay additive-consistent "
    "(Panel C). Data: Norman et al. (Science 2019, GSE133344) via scPerturb (Peidli et al., "
    "Nature Methods 2024; Zenodo 13350497, CC BY 4.0)."
)


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def fmt1(val: float) -> str:
    """Standard half-up 1-decimal percentage formatting (avoids IEEE-754 51.65 -> 51.6 drift)."""
    return str(Decimal(f"{val:.6f}").quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def render_hero() -> dict[str, Path]:
    detail_path = RESULTS / "norman_double_crispr_comparison.csv"
    summary_path = RESULTS / "norman_pair_summary.csv"
    detail_rows = load_csv(detail_path)
    summary_rows = load_csv(summary_path)
    dmap = {(r["pair_id"], r["state"]): r for r in detail_rows}

    c119 = [r for r in summary_rows if r["cohort_n_min_100"] == "Yes"]
    matched = [r for r in c119 if r["lixiviant_exact_laplace_valid"] == "Yes"]
    low_gi = [
        r for r in matched
        if r["norman_emap"] and abs(float(r["norman_emap"])) < 2.0
        and r["norman_abs_log_ts_ratio"] and float(r["norman_abs_log_ts_ratio"]) < 0.7
    ]
    raw_valid = [r for r in c119 if r["lixiviant_raw_nom_valid"] == "Yes"]
    assert len(c119) == 119 and len(matched) == 111 and len(low_gi) == 24 and len(raw_valid) == 22

    lx.use("plate", strict_fonts=True)
    T = lx.T
    fig, (ax_a, ax_b) = lx.figure(
        headline="Zero-training Markov bounds separate\npool saturation from true epistasis.",
        deck="Norman et al. (2019) K562 CRISPRa · 119 evaluable pairs (N ≥ 100) · zero double-guide training",
        source="Norman et al. (2019) · GSE133344 / Zenodo 13350497 · CC BY 4.0",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.32, 1.0),
        gap=92,
    )

    # ---------------- Panel A: Seven showcase pairs across three regimes ----------------
    pairs_a = [
        ("CEBPE_CEBPA", "Granulocytic_MAPK", "CEBPE + CEBPA", "sat"),
        ("CEBPB_MAPK1", "Granulocytic_MAPK", "CEBPB + MAPK1", "sat"),
        ("CDKN1B_CDKN1A", "G1_Arrest_Diff", "CDKN1B + CDKN1A", "sat"),
        ("CBL_CNN1", "G1_Arrest_Diff", "CBL + CNN1", "syn"),
        ("DUSP9_SNAI1", "G1_Arrest_Diff", "DUSP9 + SNAI1", "syn"),
        ("DUSP9_MAPK1", "Granulocytic_MAPK", "DUSP9 + MAPK1", "sup"),
        ("DUSP9_KLF1", "Erythroid_KLF1", "DUSP9 + KLF1", "sup"),
    ]
    # y positions with extra spacing between the 3 biological regimes
    ys = [7.4, 6.3, 5.2, 3.65, 2.55, 1.0, -0.1]

    lx.axis(ax_a, grid="x", baseline=True)
    ax_a.set_title("A. Target-state share across three regimes", pad=lx.px(52))

    # Subtle horizontal regime separators
    for sep_y in (4.42, 1.78):
        ax_a.axhline(sep_y, color=T.grid, linewidth=lx.px(2), zorder=1)

    # 100% physical ceiling line
    ax_a.axvline(100.0, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_a.text(
        97.5, 8.22, "100% cap", ha="right", va="top",
        color=T.muted, size=lx.px(22), weight=400,
    )

    # Regime group labels placed strictly right of the 100% dashed line (zero line crossing!)
    ax_a.text(104.0, 5.75, "Pool saturation", ha="left", va="center", color=T.muted, size=lx.px(22))
    ax_a.text(104.0, 3.10, "Shared synergy\n(overlaps box)", ha="left", va="center", color=T.muted, size=lx.px(22))
    ax_a.text(104.0, 0.45, "Fitness-robust\nsuppression", ha="left", va="center", color=T.muted, size=lx.px(22))

    for (pid, st, label_txt, regime), y in zip(pairs_a, ys):
        row = dmap[(pid, st)]
        lin = float(row["linear_raw_unsmoothed_pred"]) * 100.0
        lix = float(row["lixiviant_nominal_laplace"]) * 100.0
        obs = float(row["measured_AB_share"]) * 100.0
        wg_lo = float(row["wg_pred_lower"]) * 100.0
        wg_hi = float(row["wg_pred_upper"]) * 100.0
        f50_lo = float(row["wg_fit050_lower"]) * 100.0
        obs_lo = float(row["wg_obs_lower"]) * 100.0
        obs_hi = float(row["wg_obs_upper"]) * 100.0

        # Three perpendicular micro-lanes eliminate marker occlusion even when Raw Linear and
        # Lixiviant coincide (DUSP9+MAPK1: 52.9% vs 52.4%; DUSP9+KLF1: 73.0% vs 72.7%):
        #   top (+0.26): Raw Linear open diamond
        #   mid (+0.02): Lixiviant additive WG 95% box + nominal teal square
        #   bot (-0.24): Measured A+B WG 95% interval + cream circle
        y_lin = y + 0.26
        y_pred = y + 0.02
        y_obs = y - 0.24

        # Fitness rho=0.5 lower extension on suppression pairs (dashed teal)
        if regime == "sup":
            ax_a.plot(
                [f50_lo, wg_lo], [y_pred, y_pred],
                color=T.series[0], linewidth=lx.px(3), linestyle=(0, (4, 3)), zorder=3,
            )
            ax_a.plot(
                [f50_lo, f50_lo], [y_pred - 0.09, y_pred + 0.09],
                color=T.series[0], linewidth=lx.px(3), zorder=4,
            )

        # Additive Wilson-Goodman 95% box (solid teal bar)
        ax_a.plot(
            [wg_lo, wg_hi], [y_pred, y_pred],
            color="#1b6b61", linewidth=lx.px(9), solid_capstyle="butt", zorder=3,
        )
        # Lixiviant nominal Laplace +1 square on middle lane
        ax_a.scatter(
            [lix], [y_pred], marker="s", s=lx.area(16),
            color=T.series[0], edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5,
        )

        # Raw Linear open coral diamond on dedicated upper lane
        ax_a.scatter(
            [lin], [y_lin], marker="D", s=lx.area(15),
            facecolors=T.ground, edgecolors=T.series[1], linewidths=lx.px(3), zorder=6,
        )

        # Observed WG 95% interval whisker + measured cream circle on dedicated lower lane
        ax_a.plot(
            [obs_lo, obs_hi], [y_obs, y_obs],
            color=T.ink_dim, linewidth=lx.px(4.5), solid_capstyle="butt", zorder=4,
        )
        ax_a.scatter(
            [obs], [y_obs], marker="o", s=lx.area(18),
            color=T.ink, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=6,
        )

    # Direct concise numeric annotations (all in T.text / T.muted — NEVER colored text!)
    ax_a.text(127.3, 7.4 - 0.05, "127.3%", ha="center", va="top", color=T.text, size=lx.px(22), weight=500)
    ax_a.text(21.5, 1.0 + 0.24, "ρ = 0.5", ha="center", va="bottom", color=T.muted, size=lx.px(22))
    ax_a.text(8.5, 0.62, "1.4%", ha="left", va="center", color=T.text, size=lx.px(22), weight=500)
    ax_a.text(24.8, -0.1 - 0.26, "15.8%", ha="left", va="center", color=T.text, size=lx.px(22), weight=500)

    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([p[2] for p in pairs_a])
    ax_a.tick_params(axis="y", labelcolor=T.text)
    ax_a.set_xlim(-3, 152)
    ax_a.set_ylim(-0.95, 8.35)
    ax_a.set_xticks([0, 30, 60, 90, 120])
    ax_a.set_xticklabels(["0%", "30%", "60%", "90%", "120%"])
    ax_a.set_xlabel("Target-state share (%; top Linear, mid Lixiviant, bot measured)")

    # Compact legend above Panel A (sized to stay within Panel A's width so constrained_layout keeps both panels wide)
    leg_a = [
        mlines.Line2D([], [], marker="D", linestyle="none", markerfacecolor=T.ground,
                      markeredgecolor=T.series[1], markeredgewidth=lx.px(3), markersize=lx.px(13), label="Raw Linear"),
        mlines.Line2D([], [], marker="s", linestyle="none", color=T.series[0],
                      markeredgecolor=T.ground, markeredgewidth=lx.px(2), markersize=lx.px(14), label="Lixiviant + WG"),
        mlines.Line2D([], [], marker="o", linestyle="none", color=T.ink,
                      markeredgecolor=T.ground, markeredgewidth=lx.px(2), markersize=lx.px(15), label="Measured (95% WG)"),
    ]
    lx.legend(ax_a, handles=leg_a, labels=[h.get_label() for h in leg_a],
              where="above", ncols=3, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=0.75)

    # ---------------- Panel B: Median Total Variation error (Laplace +1) ----------------
    methods = [
        ("Raw Linear", "tv_linear_laplace"),
        ("Softmax / CLR", "tv_softmax_laplace"),
        ("Clipped Linear", "tv_linear_clipped_laplace"),
        ("Lixiviant", "tv_lixiviant_laplace"),
    ]
    all_meds = [float(np.median([float(r[col]) for r in matched])) for _, col in methods]
    low_meds = [float(np.median([float(r[col]) for r in low_gi])) for _, col in methods]

    lx.axis(ax_b, grid="x", baseline=True)
    ax_b.set_title("B. Median TV error (Laplace +1)", pad=lx.px(52))

    y_pos = np.array([3.0, 2.0, 1.0, 0.0])
    bar_h = 0.34
    gap_bar = 0.04

    for idx, ((name, _), m_all, m_low) in enumerate(zip(methods, all_meds, low_meds)):
        is_lix = (name == "Lixiviant")
        c_all = T.series[0] if is_lix else T.context
        c_low = T.ink if is_lix else T.axis
        yc = y_pos[idx]
        # Top bar: All 111 matched (solid)
        ax_b.barh(yc + bar_h / 2 + gap_bar / 2, m_all, height=bar_h, color=c_all, zorder=3)
        # Bottom bar: Low-GI N=24 (hatched secondary cue)
        ax_b.barh(
            yc - bar_h / 2 - gap_bar / 2, m_low, height=bar_h,
            color=c_low, hatch="///", edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3,
        )
        # Direct numeric labels in T.text / T.muted
        w_txt = 500 if is_lix else 400
        col_txt = T.text if is_lix else T.muted
        ax_b.text(m_all + 0.008, yc + bar_h / 2 + gap_bar / 2, f"{m_all:.3f}",
                  va="center", ha="left", color=col_txt, weight=w_txt, size=lx.px(22))
        ax_b.text(m_low + 0.008, yc - bar_h / 2 - gap_bar / 2, f"{m_low:.3f}",
                  va="center", ha="left", color=T.text if is_lix else T.muted, weight=w_txt, size=lx.px(22))

    ax_b.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([m[0] for m in methods])
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlim(0.0, 0.38)
    ax_b.set_ylim(-2.45, 3.65)
    ax_b.set_xticks([0.0, 0.1, 0.2, 0.3])
    ax_b.set_xlabel("Median Total Variation error (lower is better)")

    # Opaque ground-backed flat footnote anchored cleanly inside the 0.0 spine so gridlines never cross text
    note_lines = (
        "Out-of-simplex: Lin 99/111 · Lix 0/111\n"
        "2-sided Wilcoxon: p ≤ 1.03e-4 / 5.0e-4\n"
        "Raw 22/119: 0.191 vs. 0.193 (p = 0.85)"
    )
    ax_b.text(
        0.008, -0.62, note_lines, ha="left", va="top",
        color=T.muted, size=lx.px(22), linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=6,
    )

    leg_b = [
        mpatches.Patch(facecolor=T.context, edgecolor="none", label="All 111 (solid)"),
        mpatches.Patch(facecolor=T.axis, edgecolor=T.ground, hatch="///", label="Low-GI 24 (hatched)"),
    ]
    lx.legend(ax_b, handles=leg_b, labels=[h.get_label() for h in leg_b],
              where="above", ncols=2, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=0.7)

    out = lx.save(
        fig,
        HERE / "norman-epistasis-hero",
        title="Zero-training Markov bounds separate pool saturation from true epistasis",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[detail_path, summary_path],
        formats=("png", "svg"),
        strict=True,
    )
    return out


def render_square() -> dict[str, Path]:
    sweep_path = RESULTS / "count_box_methods_and_fitness_sweep.csv"
    audit_path = RESULTS / "resolution_and_controls_audit.csv"
    detail_path = RESULTS / "norman_double_crispr_comparison.csv"
    sweep_rows = load_csv(sweep_path)
    audit_rows = load_csv(audit_path)
    detail_rows = load_csv(detail_path)
    dmap = {(r["pair_id"], r["state"]): r for r in detail_rows}

    # Verify exact sweep rows from CSV
    c119_wg = [
        r for r in sweep_rows
        if r["cohort"] == "119_n_min_100"
        and r["count_box_method"] == "wilson_goodman"
        and r["family_scope"] == "per_combination"
        and r["overdispersion"] == "1"
    ]
    c131_wg0 = next(
        r for r in sweep_rows
        if r["cohort"] == "131_all_doubles"
        and r["count_box_method"] == "wilson_goodman"
        and r["family_scope"] == "per_combination"
        and r["overdispersion"] == "1"
        and r["max_log_growth_shift"] == "0"
    )
    assert len(c119_wg) == 4

    lx.use("plate", strict_fonts=True)
    T = lx.T

    # Clean 3-row full-width stack on 1600x1600: every panel aligns at the 72 px left edge
    # and keeps full horizontal room for ticks, legends, and direct labels at 560 px feed width.
    fig, (ax_a, ax_b, ax_c) = lx.figure(
        headline="Raw-count boxes close 118 of 119 pairs and\nisolate 4 fitness-robust interactions.",
        deck="Norman et al. (2019) K562 CRISPRa · single-batch Wilson-Goodman count boxes (α = 0.05)",
        source="Norman et al. (2019) · GSE133344 / Zenodo 13350497 · CC BY 4.0",
        size="square",
        nrows=3,
        ncols=1,
        height_ratios=(1.24, 0.94, 1.46),
        gap=72,
    )

    # ---------------- Panel A: Raw-count WG box closure vs distinct-only uniform bands ----------------
    r0 = c119_wg[0]
    sh_closed, sh_tot = int(r0["shared_closed"]), int(r0["shared_total"])
    di_closed, di_tot = int(r0["distinct_closed"]), int(r0["distinct_total"])
    all119_closed, all119_tot = int(r0["pairs_closed"]), int(r0["pairs_total"])
    all131_closed, all131_tot = int(c131_wg0["pairs_closed"]), int(c131_wg0["pairs_total"])

    lx.axis(ax_a, grid="x", baseline=True)
    ax_a.set_title("A. Raw-count Wilson-Goodman box closure vs. distinct-only ±2% bands", pad=lx.px(46))

    cats_a = [
        ("Shared-source (N = 72)", 100.0 * sh_closed / sh_tot, f"{sh_closed}/{sh_tot} (100%)", 0.0, "0/72 (0%)"),
        ("Distinct-source (N = 47)", 100.0 * di_closed / di_tot, f"{di_closed}/{di_tot} (97.9%)", 100.0, "47/47 (at ±2%)"),
        ("Evaluated cohort (N = 119)", 100.0 * all119_closed / all119_tot, f"{all119_closed}/{all119_tot} (99.2%)", 100.0 * 47 / 119, "47/119 (39.5%)"),
        ("All doubles (N = 131)", 100.0 * all131_closed / all131_tot, f"{all131_closed}/{all131_tot} (99.2%)", 100.0 * 53 / 131, "53/131 (40.5%)"),
    ]
    ya = np.array([4.5, 3.0, 1.5, 0.0])
    bh = 0.42
    gb = 0.28
    for idx, (lbl, pct_new, txt_new, pct_old, txt_old) in enumerate(cats_a):
        yc = ya[idx]
        c_new = T.ink if idx == 0 else T.series[0]
        ax_a.barh(yc + bh / 2 + gb / 2, pct_new, height=bh, color=c_new, zorder=3)
        ax_a.barh(
            yc - bh / 2 - gb / 2, max(pct_old, 0.6 if pct_old == 0 else pct_old),
            height=bh, color=T.context if pct_old > 0 else T.faint,
            hatch="///", edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3,
        )
        ax_a.text(
            pct_new + 1.8, yc + bh / 2 + gb / 2, txt_new,
            va="center", ha="left", color=T.text, weight=500 if idx in (0, 2) else 400, size=lx.px(22),
        )
        ax_a.text(
            pct_old + 1.8, yc - bh / 2 - gb / 2, txt_old,
            va="center", ha="left", color=T.muted, size=lx.px(22),
        )

    ax_a.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([c[0] for c in cats_a])
    ax_a.tick_params(axis="y", labelcolor=T.text)
    ax_a.set_xlim(0, 134)
    ax_a.set_ylim(-1.62, 5.20)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_a.set_xlabel("Pairs with closed simultaneous uncertainty bounds (%)")
    ax_a.text(
        1.0, -0.84,
        "1 unresolved distinct pair: LHX1+ELMSAN1 · 0 of 12 false calls on pairs with N < 100 cells",
        ha="left", va="top", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=6,
    )

    leg_sq_a = [
        mpatches.Patch(facecolor=T.series[0], label="Raw-count WG boxes (α = 0.05; cream = shared)"),
        mpatches.Patch(facecolor=T.context, edgecolor=T.ground, hatch="///", label="Distinct-only ±2% band"),
    ]
    lx.legend(ax_a, handles=leg_sq_a, labels=[h.get_label() for h in leg_sq_a],
              where="above", ncols=2, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.1)

    # ---------------- Panel B: Fitness-selection triage (16 -> 13 -> 9 -> 4) ----------------
    lx.axis(ax_b, grid="x", baseline=True)
    ax_b.set_title("B. Fitness-selection sensitivity sweep across 16 non-additive pairs (N = 119)", pad=lx.px(46))

    yb = np.array([3.0, 2.0, 1.0, 0.0])
    rho_labels = [
        "ρ = 0.0 (no growth shift)",
        "ρ = 0.1 (±11% growth shift)",
        "ρ = 0.2 (±22% growth shift)",
        "ρ = 0.5 (±65% growth shift)",
    ]
    for idx, row in enumerate(c119_wg):
        n_rob = int(row["non_additive_or_transcriptional_epistasis"])
        n_fit = int(row["fitness_explainable"])
        yc = yb[idx]
        c_rob = T.ink if idx == 3 else T.series[0]
        ax_b.barh(yc, n_rob, height=0.56, color=c_rob, zorder=3)
        if n_fit > 0:
            ax_b.barh(
                yc, n_fit - 0.12, left=n_rob + 0.12, height=0.56,
                color=T.context, hatch="///", edgecolor=T.ground, linewidth=lx.px(1.5), zorder=3,
            )
        lbl_txt = f"{n_rob} transcriptional" if n_fit == 0 else f"{n_rob} robust · {n_fit} fitness-explainable"
        ax_b.text(
            16.35, yc, lbl_txt, va="center", ha="left",
            color=T.text if idx == 3 else T.muted, weight=500 if idx == 3 else 400, size=lx.px(22),
        )

    ax_b.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=4)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(rho_labels)
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlim(0, 25.0)
    ax_b.set_ylim(-1.45, 3.62)
    ax_b.set_xticks([0, 4, 8, 12, 16])
    ax_b.set_xlabel("Non-additive pairs at α = 0.05 (identical 16 → 13 → 9 → 4 on all 131 doubles)")
    ax_b.text(
        0.15, -0.62,
        "Global FWER (112/119) & per-combo Bernstein (99/119): DUSP9+KLF1 is the sole survivor",
        ha="left", va="top", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=6,
    )

    leg_sq_b = [
        mpatches.Patch(facecolor=T.series[0], label="Transcriptional epistasis (cream = 4 at ρ = 0.5)"),
        mpatches.Patch(facecolor=T.context, edgecolor=T.ground, hatch="///", label="Fitness-explainable shift"),
    ]
    lx.legend(ax_b, handles=leg_sq_b, labels=[h.get_label() for h in leg_sq_b],
              where="above", ncols=2, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.1)

    # ---------------- Panel C: 4-cut non-degenerate clustering resolution invariance ----------------
    res_map = {
        (r["pair_id"], r["target_state"]): r
        for r in audit_rows if r["audit_type"] == "resolution_4cuts"
    }
    panel_c_rows = [
        ("DUSP9_MAPK1", "Granulocytic_MAPK", "DUSP9 + MAPK1 (Granulocytic)", True),
        ("DUSP9_KLF1", "Erythroid_KLF1", "DUSP9 + KLF1 (Erythroid KLF1)", True),
        ("IGDCC3_MAPK1", "Granulocytic_MAPK", "IGDCC3 + MAPK1 (Granulocytic)", True),
        ("MAPK1_PRTG", "Granulocytic_MAPK", "MAPK1 + PRTG (Granulocytic)", True),
        ("CEBPE_CEBPA", "Granulocytic_MAPK", "CEBPE + CEBPA (control)", False),
        ("CEBPB_MAPK1", "Granulocytic_MAPK", "CEBPB + MAPK1 (control)", False),
    ]
    yc_vals = [8.1, 6.65, 5.2, 3.75, 1.75, 0.30]

    lx.axis(ax_c, grid="x", baseline=True)
    ax_c.set_title("C. Four-cut clustering resolution audit (12 → 9 → 8 → 7 nested states)", pad=lx.px(46))

    ax_c.axhline(2.72, color=T.grid, linewidth=lx.px(2), zorder=1)
    ax_c.text(109.5, 5.9, "4 canonical\nfitness-robust\n(all 4 cuts\nseparated)", ha="right", va="center",
              color=T.muted, size=lx.px(22), linespacing=1.25)
    ax_c.text(109.5, 1.02, "Saturation\ncontrols\n(consistent)", ha="right", va="center",
              color=T.muted, size=lx.px(22), linespacing=1.25)

    # Distinct vertical micro-lanes for each cut so near-ties (cut_8 vs cut_7 within 0.1-0.6 pp)
    # sit 0.40 data units apart and remain 100% unoccluded on every row (including saturation controls).
    cut_specs = [
        ("cut12", "12 states", "o", T.series[0], +0.34),
        ("cut9", "9 states", "s", T.series[2], +0.06),
        ("cut8", "8 states", "^", T.series[3], +0.34),
        ("cut7", "7 states", "D", T.series[1], -0.14),
    ]

    for (pid, st, label_txt, is_canon), y in zip(panel_c_rows, yc_vals):
        r_res = res_map[(pid, st)]
        parts = dict(kv.split("=") for kv in r_res["detail"].split("|"))
        vals = {k: float(parts[k].rstrip("%")) for k in ("cut12", "cut9", "cut8", "cut7")}
        dr = dmap[(pid, st)]
        # Read exact unrounded measured share from norman_double_crispr_comparison.csv (avoids 15.847% -> 15.85% -> 15.9% double rounding!)
        obs_exact = float(dr["measured_AB_share"]) * 100.0
        obs_lo = float(dr["wg_obs_lower"]) * 100.0
        obs_hi = float(dr["wg_obs_upper"]) * 100.0

        c_min = min(vals["cut12"], vals["cut9"], vals["cut8"], vals["cut7"])
        c_max = max(vals["cut12"], vals["cut9"], vals["cut8"], vals["cut7"])
        ax_c.plot([c_min, c_max], [y + 0.08, y + 0.08], color=T.faint, linewidth=lx.px(5), zorder=2)

        for ck, _, mk, col, dy in cut_specs:
            # On saturation controls where all 4 cuts sit within 1.8-2.6 pp, spread 4 distinct lanes cleanly
            dy_eff = dy
            if not is_canon and ck == "cut8":
                dy_eff = +0.18
            elif not is_canon and ck == "cut9":
                dy_eff = -0.02
            elif not is_canon and ck == "cut7":
                dy_eff = -0.22
            ax_c.scatter(
                [vals[ck]], [y + dy_eff], marker=mk, s=lx.area(13),
                color=col, edgecolors=T.ground, linewidths=lx.px(1.8), zorder=5,
            )

        y_obs = y - 0.46
        ax_c.plot([obs_lo, obs_hi], [y_obs, y_obs], color=T.ink_dim, linewidth=lx.px(4.5), zorder=4)
        ax_c.scatter(
            [obs_exact], [y_obs], marker="o", s=lx.area(18),
            color=T.ink, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=6,
        )

        if is_canon:
            ax_c.text(
                obs_hi + 1.5, y_obs, f"obs {fmt1(obs_exact)}%",
                ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
            )
            ax_c.text(
                c_max + 1.5, y + 0.10, f"{fmt1(c_min)}–{fmt1(c_max)}%",
                ha="left", va="center", color=T.muted, size=lx.px(22),
            )
        else:
            ax_c.text(
                obs_lo - 1.5, y_obs, f"obs {fmt1(obs_exact)}%",
                ha="right", va="center", color=T.muted, size=lx.px(22),
            )

    ax_c.set_yticks(yc_vals)
    ax_c.set_yticklabels([p[2] for p in panel_c_rows])
    ax_c.tick_params(axis="y", labelcolor=T.text)
    ax_c.set_xlim(-2, 111)
    ax_c.set_ylim(-1.65, 8.85)
    ax_c.set_xticks([0, 20, 40, 60, 80, 100])
    ax_c.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax_c.set_xlabel("Target-state share (%; 4-cut predicted markers vs. measured 95% WG interval)")
    ax_c.text(
        0.0, -0.78,
        "cut_7 ≠ cut_8 on 17/17 queries · 9/9 negative & hypergeometric nulls additive-consistent",
        ha="left", va="top", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=6,
    )

    leg_c = [
        mlines.Line2D([], [], marker=mk, linestyle="none", color=col,
                      markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), markersize=lx.px(14), label=lbl)
        for _, lbl, mk, col, _ in cut_specs
    ] + [
        mlines.Line2D([], [], marker="o", linestyle="none", color=T.ink,
                      markeredgecolor=T.ground, markeredgewidth=lx.px(2), markersize=lx.px(15), label="Measured A+B (95% WG)"),
    ]
    lx.legend(ax_c, handles=leg_c, labels=[h.get_label() for h in leg_c],
              where="above", ncols=5, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.0)

    out = lx.save(
        fig,
        HERE / "norman-epistasis-square",
        title="Raw-count boxes close 118 of 119 pairs and isolate 4 fitness-robust interactions",
        alt=SQUARE_ALT,
        caption=SQUARE_CAPTION,
        inputs=[sweep_path, audit_path, detail_path],
        formats=("png", "svg"),
        strict=True,
    )
    return out


if __name__ == "__main__":
    h = render_hero()
    s = render_square()
    print("RENDER_OK hero=", h["png"], "square=", s["png"])
