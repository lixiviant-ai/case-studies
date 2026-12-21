#!/usr/bin/env python3
"""Render Lixiviant dark-plate figures for multiomic-allosteric-regulation.

Reads strictly from ../tables/*.csv and ../tables/showcase_reactions.json.
Uses lixfig.py (plate theme, strict=True, audit == []).
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import lixfig as lx  # noqa: E402

TABLES = HERE.parent / "tables"

HERO_ALT = (
    "Two-panel dark figure summarizing a 38-reaction joint 95% CI allosteric audit of "
    "Hackett et al. (2016) yeast chemostats across 10,512 condition pairs. Panel A plots "
    "strict floor-truncated 95% CI non-passive fold lower bounds on a log2 scale: "
    "SIMMER-called irreversible switches Pdc1 (>= 12.81x), Cdc19 (>= 6.90x), Gdh1/3 "
    "(>= 5.77x), Pfk1/2 (>= 5.01x), and Aro3/4 (>= 3.98x); unflagged irreversible controls "
    "Fks1/Gsc2 (>= 5.84x), Vtc1-4 (>= 4.56x), and Idh1/2 (>= 3.58x); the Cdc19 citrate "
    "inhibitor plus FBP activator joint effector-pair exclusion (>= 1.80x across 64 of 300 "
    "pairs); and passive-compatible or thermodynamically abstained controls Fum1 (0 forced, "
    "6/6 reversible Michaelis-Menten fit) and Prs1/3 (0/300 pairs). Panel B compares passive "
    "exclusions across all four reaction strata on the 6-condition C/N/P corner panel (C6) "
    "versus the full 20-to-25 chemostat panel: 14/14 SIMMER-called irreversible reactions "
    "(10 C6 plus 4 full-panel) and 7/10 unflagged irreversible controls (5 C6 plus 2 "
    "full-panel) exclude passive kinetics (21/24 irreversible total), while 0/6 SIMMER-called "
    "and 0/8 unflagged near-equilibrium reversible reactions (0/14 reversible total) are "
    "forced; 7/22 irreversible (7/29 total) sole effector hypotheses are excluded at 95% CI."
)

HERO_CAPTION = (
    "Joint 95% CI passive-kinetics bounds and effector screens across 38 evaluable yeast "
    "reactions from Hackett et al. (Science 2016). Panel A shows strict floor-truncated 95% "
    "CI non-passive fold lower bounds on a log2 axis, including unflagged switches missed by "
    "point-estimate regression, the native pairwise citrate plus FBP exclusion on Cdc19 "
    "(>= 1.80x across 64 of 300 condition pairs), and passive-compatible or thermodynamically "
    "abstained controls (Fum1, Prs1/3). Panel B compares passive exclusions across all four "
    "biochemical strata between the 6-condition C/N/P corner panel (15 pairs/reaction) and "
    "the full 20-to-25 chemostat panel (10,512 pairs total)."
)

FIG2_ALT = (
    "Two-panel dark figure combining same-culture 3-assay consistency from Hackett et al. "
    "(2016) with calibrated ATP capacity decisions from Shen et al. (2024). Panel A "
    "decomposes 95% CI base-2 log flux jumps into proteomics upper bounds, maximum passive "
    "metabolite gain, and unexplained 3-way shortfall on Pdc1 (+3.68 log2, >= 12.81x), Cdc19 "
    "(+2.79 log2, >= 6.90x), unflagged Fks1/Gsc2 (+2.55 log2, >= 5.84x), Pfk1/2 (+2.33 log2, "
    ">= 5.01x), unflagged Idh1/2 (+1.84 log2, >= 3.58x), and passive-compatible Pro1 (0.00 "
    "shortfall): 15/24 irreversible reactions contradict jointly with a minimal 4-row "
    "inconsistent subsystem while all 15/15 pass every 2-assay pairwise check within "
    "empirical dataset ceilings. Panel B plots Shen et al. FY4 D = 0.28 h^-1 calibrated ATP "
    "capacity under exact 3.0 ATP per ATPS_m stoichiometry alongside 13C-MFA 95% CI turnover "
    "brackets: whole-cell Optimistic at C4 reaches 74.84 mmol ATP/gDW/h (CI 77.09), Adaptive "
    "at N4 drops 21.4% to 58.83 (CI 58.27), and Single-Plan Committed drops 42.7% to 42.85 "
    "(CI 42.31), strictly bracketing all three measured net glycolytic plus oxphos ATP "
    "demands (P4 44.21, C4 44.73, N4 47.09 mmol ATP/gDW/h) between Committed and Adaptive; "
    "the C4 singleton control shows 0% gap at 74.84, and the unpinned N4 CDC19 proteoform "
    "handoff (258.4 nmol/gDW) drops from 39.62 Optimistic to 8.75 Adaptive (-77.9%) to 0.00 "
    "Committed."
)

FIG2_CAPTION = (
    "Same-culture 3-assay passive contradictions in Hackett et al. (2016) and calibrated ATP "
    "capacity thresholds in Shen et al. (2024). Panel A decomposes each reaction's strongest "
    "95% CI flux jump into measured proteomics upper bound, maximum passive metabolite gain, "
    "and unexplained 3-way shortfall (matching the minimal 4-row inconsistent subsystem "
    "relaxation margin). Panel B shows Shen et al. FY4 D = 0.28 h^-1 ATP ceilings under exact "
    "3.0 ATP per ATPS_m stoichiometry (solid bars for peak apparent turnover; vertical cream "
    "ticks for 13C-MFA 95% CI turnover bounds) against the three measured net glycolytic plus "
    "oxphos ATP demands (44.21 to 47.09 mmol ATP/gDW/h), paired on the same axis with the "
    "unpinned N4 CDC19 proteoform handoff."
)


def parse_excl_count(cell: str) -> int:
    if "/" in cell:
        return int(cell.split("/")[0])
    return 0


def render_hero() -> dict:
    allo_csv = TABLES / "allosteric_38reactions_audit.csv"
    show_json = TABLES / "showcase_reactions.json"
    with allo_csv.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    by_rid = {r["reaction_id"]: r for r in rows}
    show = json.loads(show_json.read_text(encoding="utf-8"))

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal, coral, _blue, ochre = T.series[0], T.series[1], T.series[2], T.series[3]

    fig, (ax_a, ax_b) = lx.figure(
        headline="Joint 95% CI bounds exclude passive kinetics on 21 of 24\nirreversible yeast reactions and 0 of 14 reversible.",
        deck="Hackett et al. (2016)  ·  38 evaluable yeast reactions  ·  C6 (15 pairs) & full 20–25 chemostat panel (10,512 pairs)",
        source="Hackett et al. (2016) · doi:10.1126/science.aaf2786 · PMC5414049",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.08, 1.05),
        gap=96,
    )

    # --- Panel A: Strict floor-truncated 95% CI fold lower bounds (log2 axis) ---
    cdc_pair_lb = float(show["cdc19_pairwise_citrate_fbp_exclusion_95ci"]["forced_activity_fold_lb"])
    cdc_pair_edges = int(show["cdc19_pairwise_citrate_fbp_exclusion_95ci"]["full_25cond_forced_pair_edges_95ci"])

    items_a = [
        ("Pdc1 (in vitro ✓)", float(by_rid["r_0959"]["c6_max_forced_fold_95ci"]), "simmer", None),
        ("Cdc19 (in vitro ✓)", float(by_rid["r_0962"]["c6_max_forced_fold_95ci"]), "simmer", None),
        ("Gdh1/3", float(by_rid["r_0471"]["c6_max_forced_fold_95ci"]), "simmer", None),
        ("Pfk1/2 (heteromer)", float(by_rid["r_0886"]["c6_max_forced_fold_95ci"]), "simmer", None),
        ("Aro3/4", float(by_rid["r_0042"]["c6_max_forced_fold_95ci"]), "simmer", None),
        ("Fks1/Gsc2 *", float(by_rid["r_0005"]["c6_max_forced_fold_95ci"]), "unflagged", None),
        ("Vtc1–4 *", float(by_rid["r_4040"]["c6_max_forced_fold_95ci"]), "unflagged", None),
        ("Idh1/2 *", float(by_rid["r_0658"]["c6_max_forced_fold_95ci"]), "unflagged", None),
        ("Cdc19: cit + FBP pair", cdc_pair_lb, "pair", f"≥ {cdc_pair_lb:.2f}× ({cdc_pair_edges} edges)"),
        ("Fum1 (rev., 6/6 MM)", 1.0, "ctrl", "0 forced (abstained)"),
        ("Prs1/3 (irrev. ctrl)", 1.0, "ctrl", "0/300 pairs"),
    ]
    n_a = len(items_a)
    ys_a = list(range(n_a - 1, -1, -1))

    lx.axis(ax_a, grid="x", baseline=True)
    ax_a.set_xscale("log", base=2)
    ax_a.set_xlim(0.85, 36.0)
    ax_a.set_ylim(-0.7, n_a - 0.15)
    ax_a.set_xticks([1, 2, 4, 8, 16])
    ax_a.set_xticklabels(["1×", "2×", "4×", "8×", "16×"])
    ax_a.set_yticks(ys_a)
    ax_a.set_yticklabels([it[0] for it in items_a])
    ax_a.tick_params(axis="y", labelcolor=T.text)
    ax_a.set_xlabel("Strict 95% CI fold lower bound (log2 scale)")

    # Reference line at 1x passive boundary
    ax_a.axvline(1.0, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)

    # Subtle horizontal group separators
    for sep_idx in (4.5, 7.5, 8.5):
        y_sep = (n_a - 1) - sep_idx
        ax_a.axhline(y_sep, color=T.grid, linewidth=lx.px(1.5), linestyle=(0, (3, 4)), zorder=1)

    style_map = {
        "simmer": dict(color=teal, marker="o", face=teal, edge=T.ground, size=20),
        "unflagged": dict(color=coral, marker="D", face=coral, edge=T.ground, size=19),
        "pair": dict(color=T.ink, marker="s", face=T.ink, edge=T.ground, size=19),
        "ctrl": dict(color=T.context, marker="o", face=T.ground, edge=T.context, size=18),
    }

    for y, (_name, val, kind, custom_lbl) in zip(ys_a, items_a):
        st = style_map[kind]
        if val > 1.0:
            ax_a.plot([1.0, val], [y, y], color=st["color"], linewidth=lx.px(4), solid_capstyle="butt", zorder=3)
        ax_a.scatter(
            [val], [y],
            s=lx.area(st["size"]),
            marker=st["marker"],
            facecolors=st["face"],
            edgecolors=st["edge"],
            linewidths=lx.px(3 if kind == "ctrl" else 2.5),
            zorder=4,
        )
        lbl = custom_lbl if custom_lbl else f"≥ {val:.2f}×"
        lx.label(
            ax_a, val, y, lbl,
            dx=15,
            color=T.muted if kind == "ctrl" else T.text,
            weight=500 if kind == "pair" else 400,
            size=22,
        )

    ax_a.set_title("A  Non-passive & pairwise effector bounds", pad=lx.px(44))
    handles_a = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=teal, markeredgecolor=T.ground,
               markersize=lx.px(15), label="SIMMER"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=coral, markeredgecolor=T.ground,
               markersize=lx.px(14), label="Unflagged *"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=T.ink, markeredgecolor=T.ground,
               markersize=lx.px(14), label="Pairwise"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=T.ground, markeredgecolor=T.context,
               markeredgewidth=lx.px(2.5), markersize=lx.px(14), label="0 forced"),
    ]
    lx.legend(ax_a, handles=handles_a, where="above", ncols=4, fontsize=lx.px(22), columnspacing=1.0,
              bbox_to_anchor=(0, 1.01))

    # --- Panel B: All 38 reactions at 95% CI (C6 vs. full 20-25c panel) ---
    strata_defs = [
        ("SIMMER\nIrreversible (14)", lambda r: r["simmer_called_regulated"] == "Yes" and r["biochemical_reversibility"] == "Irreversible"),
        ("SIMMER\nReversible (6)", lambda r: r["simmer_called_regulated"] == "Yes" and r["biochemical_reversibility"] != "Irreversible"),
        ("Unflagged\nIrreversible (10)", lambda r: r["simmer_called_regulated"] == "No" and r["biochemical_reversibility"] == "Irreversible"),
        ("Unflagged\nReversible (8)", lambda r: r["simmer_called_regulated"] == "No" and r["biochemical_reversibility"] != "Irreversible"),
    ]
    strata_stats = []
    for label_s, pred in strata_defs:
        grp = [r for r in rows if pred(r)]
        n_tot = len(grp)
        n_c6 = sum(1 for r in grp if parse_excl_count(r["c6_passive_excluded_pairs_95ci"]) > 0)
        n_full = sum(1 for r in grp if parse_excl_count(r["full_panel_excluded_pairs_95ci"]) > 0)
        n_added = n_full - n_c6
        n_rest = n_tot - n_full
        is_rev = "Reversible" in label_s
        strata_stats.append((label_s, n_tot, n_c6, n_added, n_rest, is_rev))

    ys_b = [3.0, 2.0, 1.0, 0.0]
    lx.axis(ax_b, grid="x", baseline=True)
    ax_b.set_xlim(0.0, 1.52)
    ax_b.set_ylim(-1.28, 3.62)
    ax_b.set_xticks([0.0, 0.5, 1.0])
    ax_b.set_xticklabels(["0%", "50%", "100%"])
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([s[0] for s in strata_stats])
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlabel("Share of stratum at 95% CI")

    bar_h = 0.56
    gap_seg = 0.009
    for y, (_lbl, n_tot, n_c6, n_added, n_rest, is_rev) in zip(ys_b, strata_stats):
        p_c6 = n_c6 / n_tot
        p_add = n_added / n_tot
        p_rest = n_rest / n_tot
        x_cur = 0.0
        if p_c6 > 0:
            w = p_c6 - (gap_seg / 2 if (p_add > 0 or p_rest > 0) else 0.0)
            ax_b.barh(y, w, left=x_cur, height=bar_h, color=teal, linewidth=0, zorder=3)
            x_cur = p_c6
        if p_add > 0:
            left = x_cur + (gap_seg / 2 if p_c6 > 0 else 0.0)
            right = x_cur + p_add - (gap_seg / 2 if p_rest > 0 else 0.0)
            ax_b.barh(
                y, max(right - left, 0.0), left=left, height=bar_h,
                color=ochre, hatch="///", edgecolor=T.ground, linewidth=0, zorder=3,
            )
            x_cur += p_add
        if p_rest > 0:
            left = x_cur + (gap_seg / 2 if (p_c6 > 0 or p_add > 0) else 0.0)
            ax_b.barh(y, max(1.0 - left, 0.0), left=left, height=bar_h, color=T.faint, linewidth=0, zorder=3)

        if is_rev:
            end_txt = f"0/{n_tot} abstained"
        else:
            end_txt = f"{n_c6 + n_added}/{n_tot} ({n_c6}+{n_added})"
        lx.label(
            ax_b, 1.0, y, end_txt,
            dx=14,
            color=T.muted if is_rev else T.text,
            weight=500 if not is_rev else 400,
            size=22,
        )

    # Opaque dark-ground footnote inside lower Panel B space (no border, blocks vertical gridlines cleanly)
    n_eff_irr = sum(int(r["simmer_effector_count"]) for r in rows if r["biochemical_reversibility"] == "Irreversible")
    n_eff_tot = sum(int(r["simmer_effector_count"]) for r in rows)
    n_eff_ex_full = sum(int(r["full_panel_single_effector_excluded_95ci"]) for r in rows)
    note_b = (
        f"Sole effectors: {n_eff_ex_full}/{n_eff_irr} irr. ({n_eff_ex_full}/{n_eff_tot} total) excl.\n"
        f"Pairwise: Cdc19 cit+FBP excl.; 4/5 ok"
    )
    ax_b.text(
        0.02, -0.82, note_b,
        ha="left", va="center",
        color=T.muted, size=lx.px(22), linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=5,
    )

    ax_b.set_title("B  38 reactions (C6 vs. 20–25c)", pad=lx.px(44))
    handles_b = [
        mpatches.Patch(facecolor=teal, edgecolor="none", label="C6 excl."),
        mpatches.Patch(facecolor=ochre, edgecolor=T.ground, hatch="///", label="+20–25c"),
        mpatches.Patch(facecolor=T.faint, edgecolor="none", label="0 forced"),
    ]
    lx.legend(ax_b, handles=handles_b, where="above", ncols=3, fontsize=lx.px(22), columnspacing=0.9,
              bbox_to_anchor=(0, 1.01))

    out = lx.save(
        fig,
        HERE / "multiomic-allosteric-hero",
        title="Joint 95% CI allosteric audit across 38 yeast reactions",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[allo_csv, show_json],
        strict=True,
    )
    return out


def render_figure2() -> dict:
    cm_csv = TABLES / "cross_modal_24irr_hackett_audit.csv"
    ladder_csv = TABLES / "calibrated_atp_capacity_ladder.csv"
    show_json = TABLES / "showcase_reactions.json"

    with cm_csv.open(encoding="utf-8") as fh:
        cm_rows = {r["reaction_id"]: r for r in csv.DictReader(fh)}
    show = json.loads(show_json.read_text(encoding="utf-8"))
    sh = show["shen_calibrated_atp_capacity_d028"]

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal, coral, blue, ochre = T.series[0], T.series[1], T.series[2], T.series[3]

    fig, (ax_a, ax_b) = lx.figure(
        headline="15 of 24 reactions hide 3-way conflicts, and fixed\nATP plans fall below all 3 measured demands.",
        deck="Same-culture 3-assay audit (Hackett 2016)  ·  Calibrated FY4 ATP capacity at D = 0.28 h⁻¹ (Shen 2024)",
        source="Hackett et al. (2016) · PMC5414049 · Shen et al. (2024) · Apache-2.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(0.95, 1.12),
        gap=112,
    )

    # --- Panel A: Same-culture 3-assay conflicts (Hackett 2016) ---
    panel_a_specs = [
        ("r_0959", "Pdc1 (C0.05 → P0.30)"),
        ("r_0962", "Cdc19 (C0.05 → N0.30)"),
        ("r_0005", "Fks1/Gsc2 * (N0.05 → P0.30)"),
        ("r_0886", "Pfk1/2 (C0.05 → N0.30)"),
        ("r_0658", "Idh1/2 * (C0.05 → N0.30)"),
        ("r_0468", "Pro1 (C0.30 → P0.30)"),
    ]
    ys_a = list(range(len(panel_a_specs) - 1, -1, -1))
    lx.axis(ax_a, grid="x", baseline=True)
    ax_a.set_xlim(0.0, 12.6)
    ax_a.set_ylim(-1.55, len(panel_a_specs) - 0.25)
    ax_a.set_xticks([0, 2, 4, 6, 8, 10])
    ax_a.set_yticks(ys_a)
    ax_a.set_yticklabels([lbl for _, lbl in panel_a_specs])
    ax_a.tick_params(axis="y", labelcolor=T.text)
    ax_a.set_xlabel("Base-2 log fold-change at 95% CI (flux jump Δv vs. passive upper bounds)")

    # Proteomics dataset ceiling refline at 8 log2 (labelled in wide-open lower-right space)
    ax_a.axvline(8.0, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_a.annotate(
        "Prot. ceiling (8 log2)",
        (8.0, 0.35),
        xytext=(lx.px(12), 0),
        textcoords="offset points",
        ha="left", va="center", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=5,
    )

    bar_h_a = 0.56
    gap_a = 0.06
    for y, (rid, _lbl) in zip(ys_a, panel_a_specs):
        r = cm_rows[rid]
        de_hi = max(0.0, float(r["proteomics_log2_95ci_hi"]))
        dm_hi = max(0.0, float(r["max_passive_metabolite_gain_log2_95ci_hi"]))
        dv_lo = max(0.0, float(r["fluxomics_log2_95ci_lo"]))
        sf = float(r["unexplained_shortfall_log2"])
        fold_lb = float(r["unexplained_fold_lb"])

        if sf > 0.0:
            x0 = 0.0
            if de_hi > 0:
                w = de_hi - (gap_a / 2 if (dm_hi > 0 or sf > 0) else 0.0)
                ax_a.barh(y, max(w, 0.0), left=x0, height=bar_h_a, color=blue, linewidth=0, zorder=3)
                x0 = de_hi
            if dm_hi > 0:
                left = x0 + gap_a / 2
                right = x0 + dm_hi - gap_a / 2
                ax_a.barh(y, max(right - left, 0.0), left=left, height=bar_h_a, color=teal, linewidth=0, zorder=3)
                x0 += dm_hi
            left_sf = x0 + gap_a / 2
            ax_a.barh(
                y, max(dv_lo - left_sf, 0.0), left=left_sf, height=bar_h_a,
                color=coral, hatch="///", edgecolor=T.ground, linewidth=0, zorder=3,
            )
            lx.label(ax_a, dv_lo, y, f"+{sf:.2f} log2 (≥ {fold_lb:.2f}×)", dx=14, color=T.text, weight=500, size=22)
        else:
            # Passive-compatible control (Pro1): passive sum exceeds measured flux dv_lo
            ax_a.barh(y, de_hi - gap_a / 2, left=0.0, height=bar_h_a, color=blue, linewidth=0, zorder=3)
            ax_a.barh(y, dm_hi - gap_a / 2, left=de_hi + gap_a / 2, height=bar_h_a, color=teal, linewidth=0, zorder=3)
            # Mark measured flux dv_lo with clean vertical cream tick
            ax_a.plot([dv_lo, dv_lo], [y - bar_h_a * 0.62, y + bar_h_a * 0.62],
                      color=T.ink, linewidth=lx.px(3.5), zorder=5)
            lx.label(ax_a, de_hi + dm_hi, y, f"Consistent (Δv = {dv_lo:.2f} ≤ {de_hi + dm_hi:.2f})",
                     dx=14, color=T.muted, size=22)

    ax_a.text(
        0.12, -1.02,
        "15/24 irreversible reactions contradict jointly at 95% CI\n"
        "All 15/15 pass every 2-assay pair & emit a minimal 4-row IIS",
        ha="left", va="center",
        color=T.muted, size=lx.px(22), linespacing=1.32,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=5,
    )

    ax_a.set_title("A  Same-culture 3-assay conflicts vs. 2-assay checks (Hackett et al. 2016)", pad=lx.px(46))
    handles_a = [
        mpatches.Patch(facecolor=blue, edgecolor="none", label="Prot. Δe upper"),
        mpatches.Patch(facecolor=teal, edgecolor="none", label="Met. gain Δm"),
        mpatches.Patch(facecolor=coral, edgecolor=T.ground, hatch="///", label="3-way shortfall (IIS)"),
        Line2D([0], [0], color=T.ink, linewidth=lx.px(3.5), label="Control flux Δv"),
    ]
    lx.legend(ax_a, handles=handles_a, where="above", ncols=4, fontsize=lx.px(22), columnspacing=1.0,
              bbox_to_anchor=(0, 1.01))

    # --- Panel B: Calibrated ATP capacity staircase (Shen 2024, 3.0 ATP / ATPS_m) + N4 CDC19 handoff ---
    ceil = sh["expected_ceilings_mmol_gDW_h"]
    ci_ceil = sh["expected_mfa95ci_ceilings_mmol_gDW_h"]
    dem = sh["measured_net_glyc_oxphos_atp_demand_mmol_gDW_h"]
    ho = sh["n4_cdc19_unpinned_proteoform_handoff_mmol_gDW_h"]
    c4_sing = sh["singleton_c4_control_mmol_gDW_h"]

    rows_b = [
        ("Whole-cell · Optimistic (C4)", ceil["optimistic_possible"], ci_ceil["optimistic_possible"], teal, None, ""),
        ("Whole-cell · Adaptive (N4)", ceil["adaptive_robust"], ci_ceil["adaptive_robust"], ochre, None, "−21.4%"),
        ("Whole-cell · Committed plan", ceil["single_plan_committed"], ci_ceil["single_plan_committed"], coral, "///", "−42.7%"),
        ("N4 CDC19 · Optimistic", ho["optimistic_possible"], None, teal, None, ""),
        ("N4 CDC19 · Adaptive", ho["adaptive_robust"], None, ochre, None, "−77.9%"),
        ("N4 CDC19 · Committed plan", ho["single_plan_committed"], None, coral, "///", "0% safe"),
    ]
    ys_b = [6.15, 5.15, 4.15, 2.05, 1.15, 0.25]

    lx.axis(ax_b, grid="x", baseline=True)
    ax_b.set_xlim(0.0, 108.0)
    ax_b.set_ylim(-1.45, 7.35)
    ax_b.set_xticks([0, 15, 30, 45, 60, 75, 90])
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([r[0] for r in rows_b])
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlabel("ATP synthesis capacity ceiling (mmol ATP/gDW/h)")

    # Shaded demand band across the 3 whole-cell rows (y from 3.75 to 6.58)
    d_lo, d_mid, d_hi = dem["P4"], dem["C4"], dem["N4"]
    band_rect = mpatches.Rectangle(
        (d_lo, 3.75), d_hi - d_lo, 2.83,
        facecolor=T.ink, alpha=0.15, edgecolor="none", zorder=2,
    )
    ax_b.add_patch(band_rect)
    for xv in (d_lo, d_hi):
        ax_b.plot([xv, xv], [3.75, 6.58], color=T.ink, linewidth=lx.px(2.0), linestyle=(0, (4, 3)), zorder=3)
    ax_b.plot([d_mid, d_mid], [3.75, 6.58], color=T.muted, linewidth=lx.px(1.5), linestyle=":", zorder=2)

    ax_b.annotate(
        f"Measured net demand: {d_lo:.2f} (P4), {d_mid:.2f} (C4), {d_hi:.2f} (N4)",
        (d_lo, 6.72),
        ha="left", va="bottom", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=6,
    )

    # Subtle separator between Whole-cell FY4 and N4 CDC19 proteoform handoff
    ax_b.axhline(2.96, color=T.grid, linewidth=lx.px(2), linestyle=(0, (4, 4)), zorder=1)
    ax_b.text(
        1.0, 2.66,
        "Unpinned N4 CDC19 proteoform handoff (258.4 nmol/gDW; active 42.6 vs. basal 9.4 s⁻¹)",
        ha="left", va="center", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=5,
    )

    bar_h_b = 0.56
    for idx_b, (y, (_lbl, val, ci_val, col, hatch, pct_txt)) in enumerate(zip(ys_b, rows_b)):
        if val > 0.0:
            ax_b.barh(
                y, val, height=bar_h_b,
                color=col, hatch=hatch, edgecolor=T.ground if hatch else "none",
                linewidth=0, zorder=3,
            )
        else:
            # Explicit zero-capacity tick on the baseline
            ax_b.plot([0.0, 0.0], [y - bar_h_b * 0.45, y + bar_h_b * 0.45],
                      color=coral, linewidth=lx.px(5), zorder=4)

        # Clean vertical cream tick with dark halo for 13C-MFA 95% CI sensitivity (zero dot straddling bar edge)
        if ci_val is not None:
            ax_b.plot([val, ci_val], [y, y], color=T.ground, linewidth=lx.px(5.5), zorder=5)
            ax_b.plot([val, ci_val], [y, y], color=T.ink, linewidth=lx.px(2.5), zorder=6)
            ax_b.plot([ci_val, ci_val], [y - bar_h_b * 0.36, y + bar_h_b * 0.36],
                      color=T.ground, linewidth=lx.px(6.5), zorder=5)
            ax_b.plot([ci_val, ci_val], [y - bar_h_b * 0.36, y + bar_h_b * 0.36],
                      color=T.ink, linewidth=lx.px(3.5), zorder=6)

        x_lbl = max(val, ci_val if ci_val is not None else val)
        if ci_val is not None:
            if pct_txt:
                txt = f"{val:.2f} ({pct_txt}; CI {ci_val:.2f})"
            else:
                txt = f"{val:.2f} (CI {ci_val:.2f})"
        else:
            if val == 0.0:
                txt = "0.00 (no fixed proteoform split)"
            elif pct_txt:
                txt = f"{val:.2f} ({pct_txt})"
            else:
                txt = f"{val:.2f}"

        if idx_b == 2:
            # Keep [44.21, 47.09] demand band 100% unobstructed: place committed label cleanly below-right via plain leader
            ax_b.annotate(
                txt,
                (val, y - bar_h_b * 0.46),
                xytext=(d_hi + 2.5, 3.40),
                textcoords="data",
                ha="left", va="center",
                color=T.text, weight=500, size=lx.px(22),
                arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2), shrinkA=4, shrinkB=2),
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
                zorder=7,
            )
        else:
            lx.label(ax_b, x_lbl, y, txt, dx=14, color=T.text, weight=500 if (ci_val is not None or val == 0.0) else 400, size=22)

    # High-contrast opaque dark-ground footnote inside lower Panel B space
    ax_b.text(
        1.0, -0.88,
        f"Singleton C4 control: {c4_sing:.2f} mmol/gDW/h across all 3 modes (0% gap)\n"
        "Net demand = 3·ATPS_m + PGK_c + PYK_c − HEX1_c − PFK_c (excl. SUCOAS_m/FTHFL_c)",
        ha="left", va="center",
        color=T.muted, size=lx.px(22), linespacing=1.32,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3.0),
        zorder=5,
    )

    ax_b.set_title("B  Calibrated ATP capacity staircase (3.0 ATP/ATPS_m) & N4 CDC19 handoff", pad=lx.px(46))
    handles_b = [
        mpatches.Patch(facecolor=teal, edgecolor="none", label="Optimistic"),
        mpatches.Patch(facecolor=ochre, edgecolor="none", label="Adaptive"),
        mpatches.Patch(facecolor=coral, edgecolor=T.ground, hatch="///", label="Single-plan committed"),
        Line2D([0], [0], color=T.ink, linewidth=lx.px(3.5), label="13C-MFA 95% CI tick"),
    ]
    lx.legend(ax_b, handles=handles_b, where="above", ncols=4, fontsize=lx.px(22), columnspacing=1.1,
              bbox_to_anchor=(0, 1.01))

    out = lx.save(
        fig,
        HERE / "proteomics-to-metabolomics-handoff",
        title="Same-culture 3-assay conflicts and calibrated 3-ATP capacity staircase",
        alt=FIG2_ALT,
        caption=FIG2_CAPTION,
        inputs=[cm_csv, ladder_csv, show_json],
        strict=True,
    )
    return out


def main() -> None:
    out1 = render_hero()
    out2 = render_figure2()
    print("Rendered Hero:", out1["png"], "and Figure 2:", out2["png"])


if __name__ == "__main__":
    main()
