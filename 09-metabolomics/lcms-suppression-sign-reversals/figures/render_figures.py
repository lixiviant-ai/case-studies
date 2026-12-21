#!/usr/bin/env python3
"""Render dark-plate publication figures for the LC-MS ion-suppression and EMP MDF study.

Reads strictly from the sanitized companion CSV/TSV tables in the parent folder and
exports deterministic PNG, SVG (path-outlined), and JSON manifests via lixfig.py
with strict=True (audit == []).
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMP = HERE.parent
INP = COMP / "inputs"

if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import matplotlib.lines as mlines
import numpy as np
import lixfig as lx

HERO_ALT = (
    "Two-panel dark figure of DG(18:3/18:3) pk2 (protonated m/z 613.484) in MassIVE MSV000083353 "
    "NIST SRM 1950 plasma and tomato binary mixtures (n = 3 replicates per level). Left: as "
    "tomato volume falls 25% from 100% to 75% tomato (true -0.415 log2FC), standard C18 peak "
    "area (RT 14.69 min) increases across all 3 replicates (+0.325 log2FC all 3; +0.147 excluding "
    "low-injection r1, 6 of 6 clean pairs upward), whereas independent C18RTshift (RT 12.84 min) "
    "decreases monotonically (-0.220 log2FC, 3 of 3 downward) tracking volumetric dilution. "
    "Right: comparing all 3 replicates against clean r2,r3 symmetrically on the 0/100 to 25/75 "
    "step, C18 raw AUC (+0.325 / +0.147), TIC (+0.090 / -0.078), PQN (+0.044 / +0.483), "
    "run-order IS drift (+0.534 / +0.109), and 0.5 uM amitriptyline IS (-0.547 / +0.002) fail to "
    "recover the drop, whereas Lixiviant using C18 alone brackets volumetric truth (-0.415) with "
    "strictly negative intervals -0.762 to -0.184 all 3 and -0.626 to -0.049 clean (coupling "
    "breakdown rho* = 1.121 all 3, 1.069 clean; 1.066 / 1.017 under +/-5% both-ion error), "
    "matching orthogonal C18RTshift (-0.220)."
)

HERO_CAPTION = (
    "DG(18:3/18:3) pk2 (m/z 613.484) across NIST SRM 1950 plasma and tomato mixtures in MassIVE "
    "MSV000083353 (n = 3 replicates per level). Left: standard C18 peak area rises from 100% to "
    "75% tomato (+0.325 log2FC all 3; +0.147 clean r2,r3 excluding low-injection r1) while "
    "independent C18RTshift falls monotonically (-0.220 log2FC, 3 of 3 downward). Right: "
    "symmetric all-3 vs. clean-r2,r3 comparison of five conventional C18 baselines against "
    "Lixiviant C18-only concentration bounds ([-0.762, -0.184] all 3; [-0.626, -0.049] clean; "
    "coupling breakdown rho* = 1.121 / 1.069, or 1.066 / 1.017 under +/-5% both-ion error) and "
    "orthogonal C18RTshift (-0.220)."
)

THERMO_ALT = (
    "Two-row square dark figure of Noor et al. (2014) E. coli EMP glycolysis (10 signed reactions, "
    "pH 7.5, I = 0.25 M, thermal energy RT = 2.479 kJ/mol) under three LC-MS ESI suppression "
    "windows (2.0x, 5.0x, 3.0x), 5% ATP-to-ADP hydrolysis, below-LOD BPG censoring, and an "
    "unresolved DHAP plus GAP isomer pool (TP). Top: near-equilibrium reaction driving forces "
    "(-dG'/RT) plotted on separate vertical lanes per reaction so naive MS1 50/50 plug-in and "
    "Lixiviant nominal raw-domain points never overlap; naive plug-in flips TPI (-2.26 RT, "
    "-5.60 kJ/mol) and ALD (-1.13 RT, -2.79 kJ/mol) below zero while inflating GAPDH to +5.64 RT, "
    "whereas the Lixiviant nominal raw-domain point keeps all 10 reactions positive (minimum "
    "+0.80 RT, +1.99 kJ/mol at GAPDH) and both methods sit near +1.90 RT on PGI, PGM, and ENO. "
    "Bottom: pathway Max-min Driving Force (kJ/mol) separates naive 50/50 produce.mdf "
    "(-5.35 kJ/mol, -2.16 RT), nominal raw-domain point (+1.99 kJ/mol, +0.80 RT), Stage-0 "
    "window-robust (+4.58 kJ/mol nominal to +2.58 kJ/mol at +/-2.0 kJ/mol standard-affinity "
    "uncertainty, 8 of 8 vertices positive), Stage-0 optimistic (+4.73 to +2.73 kJ/mol), Stage-1 "
    "pooled and produce.mdf (+4.75 kJ/mol, +1.92 RT, nominal dG0), and unconstrained physiological "
    "box (+9.28 kJ/mol, +3.74 RT), while isolating TP (DHAP+GAP) as the sole targeted 13C "
    "calibration pool (cost 1 vs. 10 full panel)."
)

THERMO_CAPTION = (
    "Downstream thermodynamic distortion on 10-step E. coli EMP glycolysis (Noor et al. 2014; "
    "Bennett et al. 2009; pH 7.5, I = 0.25 M, RT = 2.479 kJ/mol) under three LC-MS ESI suppression "
    "windows (2.0x, 5.0x, 3.0x), 5% ATP-to-ADP hydrolysis, below-LOD BPG censoring, and an "
    "unresolved DHAP+GAP isomer pool (TP). Top: near-equilibrium driving forces (-dG'/RT) on "
    "separate vertical lanes per reaction confirm un-occluded agreement near +1.90 RT on PGI, PGM, "
    "and ENO while naive 50/50 plug-in flips TPI (-2.26 RT) and ALD (-1.13 RT) negative and "
    "inflates GAPDH (+5.64 RT). Bottom: pathway MDF (kJ/mol) distinguishes naive 50/50 "
    "metabocert.produce.mdf (-5.35 kJ/mol), nominal raw-domain point (+1.99 kJ/mol), Stage-0 "
    "window-robust and optimistic bounds across 0 to +/-2.0 kJ/mol standard-affinity intervals "
    "(+4.58 to +2.58 and +4.73 to +2.73 kJ/mol, 8 of 8 vertices positive), Stage-1 pooled and "
    "metabocert.produce.mdf (+4.75 kJ/mol, nominal dG0), and physiological reference (+9.28 kJ/mol)."
)


def read_rows(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def render_hero() -> dict[str, Path]:
    c18_rows = {(r["species"], r["group"]): r for r in read_rows(INP / "msv000083353_nist_tomato_c18.tsv", "\t")}
    orth_rows = {
        (r["column"], r["species"], r["group"]): r
        for r in read_rows(INP / "msv000083353_c18rtshift_check.tsv", "\t")
    }
    aud_rows = {r["comparison_id"]: r for r in read_rows(COMP / "suppression_audit_summary.csv")}
    thr_rows = {r["case_id"]: r for r in read_rows(COMP / "suppression_threshold_summary.csv")}

    lx.use("plate", strict_fonts=True)
    T = lx.T

    fig, (ax0, ax1) = lx.figure(
        headline="Peak area rose while concentration fell 25%.",
        deck="DG(18:3/18:3) pk2 (m/z 613.48) in NIST SRM 1950 + tomato mixtures  ·  n = 3 replicates/level",
        source="Nothias & Dorrestein Lab (2019)  ·  MassIVE MSV000083353  ·  CC0 1.0",
        size="wide",
        ncols=2,
        width_ratios=(0.94, 1.24),
        gap=84,
    )

    # ---------------- Panel A: Replicate MS1 peak areas across tomato dilution ----------------
    groups = ["0_100", "25_75", "50_50", "75_25"]
    x_pos = np.arange(len(groups), dtype=float)
    sp = "DG_18_3_18_3_pk2"

    c18_means = []
    c18_clean_means = []
    rts_means = []
    offsets = (-0.045, 0.0, 0.045)

    for idx, g in enumerate(groups):
        row_c = c18_rows[(sp, g)]
        vals_c = [float(row_c[f"raw_r{k}"]) / 1e6 for k in (1, 2, 3)]
        c18_means.append(float(row_c["raw_mean"]) / 1e6)
        c18_clean_means.append(float(row_c["raw_mean_clean"]) / 1e6)

        row_o = orth_rows[("C18RTshift", sp, g)]
        vals_o = [float(row_o[f"raw_r{k}"]) / 1e6 for k in (1, 2, 3)]
        rts_means.append(float(row_o["raw_mean"]) / 1e6)

        for k, (vc, vo) in enumerate(zip(vals_c, vals_o)):
            xc = idx - 0.11 + offsets[k]
            xo = idx + 0.11 + offsets[k]
            if g == "0_100" and k == 0:
                ax0.scatter(
                    [xc], [vc], s=lx.area(18), facecolors=T.ground, edgecolors=T.up,
                    linewidths=lx.px(3.5), marker="o", zorder=6,
                )
            else:
                ax0.scatter(
                    [xc], [vc], s=lx.area(14), facecolors=T.up, edgecolors=T.ground,
                    linewidths=lx.px(2.0), marker="o", zorder=5,
                )
            ax0.scatter(
                [xo], [vo], s=lx.area(13), facecolors=T.down, edgecolors=T.ground,
                linewidths=lx.px(2.0), marker="s", zorder=5,
            )

    # Volumetric -25% linear reference scaled to C18RTshift 100% mean
    vol_ref = [rts_means[0] * frac for frac in (1.0, 0.75, 0.50, 0.25)]
    ax0.plot(x_pos, vol_ref, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (6, 4)), zorder=2)

    # Mean curves: C18 all-3 solid + clean r2,r3 dashed 100%->75% segment; C18RTshift solid
    ax0.plot(x_pos - 0.11, c18_means, color=T.up, linewidth=lx.px(4), zorder=3)
    ax0.plot(
        [x_pos[0] - 0.11, x_pos[1] - 0.11],
        [c18_clean_means[0], c18_clean_means[1]],
        color=T.up, linewidth=lx.px(3), linestyle=(0, (4, 3)), zorder=3,
    )
    ax0.plot(x_pos + 0.11, rts_means, color=T.down, linewidth=lx.px(4), zorder=3)

    lx.axis(ax0, grid="y", baseline=True)
    ax0.set_xlim(-0.42, 3.42)
    ax0.set_ylim(0.24, 1.74)
    ax0.set_xticks(x_pos)
    ax0.set_xticklabels(["100%", "75%", "50%", "25%"])
    ax0.set_yticks([0.4, 0.8, 1.2, 1.6])
    ax0.set_xlabel("Tomato volume fraction (with NIST plasma)")
    ax0.set_title("A  MS1 peak area (×10⁶) across dilution", pad=lx.px(52))

    # Matching top legend row so Panel A and Panel B titles and plot tops align
    h_c18 = mlines.Line2D([], [], color=T.up, marker="o", linewidth=lx.px(3.5), markersize=lx.px(11), markeredgewidth=0)
    h_rts = mlines.Line2D([], [], color=T.down, marker="s", linewidth=lx.px(3.5), markersize=lx.px(10), markeredgewidth=0)
    lx.legend(
        ax0,
        [h_c18, h_rts],
        ["C18 (14.69 min)", "C18RTshift (12.84 min)"],
        where="above",
        ncols=2,
        bbox_to_anchor=(0.0, 1.03),
        fontsize=lx.px(22),
        columnspacing=1.1,
        handlelength=1.1,
        handletextpad=0.4,
    )

    # Direct labels (always in T.text / T.muted, never data colour; cleanly inside Panel A)
    lx.callout(
        ax0, (x_pos[1] - 0.11, 1.4281), "C18 (+0.325 all 3;\n+0.15 clean)",
        dx=16, dy=20, ha="left", weight=500,
    )
    lx.callout(
        ax0, (x_pos[2] + 0.11, rts_means[2]), "C18RTshift\n(−0.22, 3/3)",
        dx=18, dy=36, ha="left", weight=500,
    )
    lx.callout(
        ax0, (x_pos[0] - 0.155, 0.7829), "Low-inj r1 dip", dx=24, dy=-26, ha="left", weight=400,
    )
    lx.label(
        ax0, 1.86, 0.43, "Volumetric −25% step", ha="left", va="center", color=T.muted, size=22,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    # ---------------- Panel B: Symmetric all-3 vs clean r2,r3 log2FC comparison ----------------
    dg = aud_rows["DG_pk2_0_to_25"]
    truth = float(dg["volumetric_true_log2fc"])  # -0.415

    baselines = [
        ("C18 Raw AUC", float(dg["c18_raw_log2fc_all3"]), float(dg["c18_raw_log2fc_clean_r2r3"])),
        ("C18 TIC", float(dg["c18_tic_log2fc_all3"]), float(dg["c18_tic_log2fc_clean_r2r3"])),
        ("C18 PQN", float(dg["c18_pqn_log2fc_all3"]), float(dg["c18_pqn_log2fc_clean_r2r3"])),
        ("Run-order drift", float(dg["c18_runorder_drift_log2fc_all3"]), float(dg["c18_runorder_drift_log2fc_clean_r2r3"])),
        ("Amitriptyline IS", float(dg["c18_is_log2fc_all3"]), float(dg["c18_is_log2fc_clean_r2r3"])),
    ]
    lix_all3 = (float(dg["lixiviant_log2fc_lo_all3"]), float(dg["lixiviant_log2fc_hi_all3"]))
    lix_cln = (float(dg["lixiviant_log2fc_lo_clean"]), float(dg["lixiviant_log2fc_hi_clean"]))
    rts_val = float(dg["independent_c18rtshift_log2fc"])

    row_labels = [b[0] for b in baselines] + ["Lixiviant (C18)", "C18RTshift"]
    y_rows = list(range(len(row_labels) - 1, -1, -1))  # 6 down to 0

    lx.axis(ax1, grid="x", baseline=True)
    ax1.axvline(0.0, color=T.axis, linewidth=lx.px(2.5), zorder=1)
    ax1.axvline(truth, color=T.ink_dim, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)

    dy_lane = 0.16
    readout_x = 0.60

    for idx, (name, v_all3, v_cln) in enumerate(baselines):
        y = y_rows[idx]
        # Subtle connector from 0 to each dot (no bars!)
        ax1.plot([0.0, v_all3], [y + dy_lane, y + dy_lane], color=T.faint, linewidth=lx.px(2.5), zorder=2)
        ax1.plot([0.0, v_cln], [y - dy_lane, y - dy_lane], color=T.faint, linewidth=lx.px(2.0), linestyle=(0, (3, 3)), zorder=2)

        col_all3 = T.up if v_all3 > 0 else T.down
        col_cln = T.up if v_cln > 0 else T.down
        # Filled circle = all 3; hollow diamond = clean r2,r3
        ax1.scatter(
            [v_all3], [y + dy_lane], s=lx.area(17), facecolors=col_all3, edgecolors=T.ground,
            linewidths=lx.px(2.5), marker="o", zorder=5,
        )
        ax1.scatter(
            [v_cln], [y - dy_lane], s=lx.area(16), facecolors=T.ground, edgecolors=col_cln,
            linewidths=lx.px(3.2), marker="D", zorder=6,
        )
        lbl = f"{v_all3:+.2f} / {v_cln:+.2f}".replace("-", "\u2212")
        ax1.text(
            readout_x, y, lbl, ha="left", va="center", color=T.text, size=lx.px(22),
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        )

    # Row 1 (y=1): Lixiviant (C18 only) intervals: all 3 (teal) and clean r2,r3 (cream)
    y_lix = y_rows[5]
    cap_h = 0.10
    for (lo, hi), y_l, col in ((lix_all3, y_lix + dy_lane, T.series[0]), (lix_cln, y_lix - dy_lane, T.ink)):
        ax1.plot([lo, hi], [y_l, y_l], color=col, linewidth=lx.px(7), solid_capstyle="butt", zorder=5)
        ax1.plot([lo, lo], [y_l - cap_h, y_l + cap_h], color=col, linewidth=lx.px(3.5), zorder=6)
        ax1.plot([hi, hi], [y_l - cap_h, y_l + cap_h], color=col, linewidth=lx.px(3.5), zorder=6)
    ax1.text(
        readout_x, y_lix, "\u22120.76..\u22120.18 /\n\u22120.63..\u22120.05",
        ha="left", va="center", color=T.text, weight=500, size=lx.px(22), linespacing=1.15,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    # Row 0 (y=0): Orthogonal C18RTshift
    y_rts = y_rows[6]
    ax1.plot([0.0, rts_val], [y_rts, y_rts], color=T.faint, linewidth=lx.px(2.5), zorder=2)
    ax1.scatter(
        [rts_val], [y_rts], s=lx.area(17), facecolors=T.down, edgecolors=T.ground,
        linewidths=lx.px(2.5), marker="s", zorder=5,
    )
    ax1.text(
        readout_x, y_rts, "\u22120.22 (3/3)",
        ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    ax1.set_xlim(-0.88, 1.28)
    ax1.set_ylim(-1.65, 7.10)
    ax1.set_xticks([-0.8, -0.4, 0.0, 0.4])
    ax1.set_xticklabels(["\u22120.8", "\u22120.4", "0", "+0.4"])
    ax1.set_yticks(y_rows)
    ax1.set_yticklabels(row_labels)
    ax1.tick_params(axis="y", labelcolor=T.text)
    ax1.set_xlabel(r"$\log_2$ fold change (0/100 to 25/75 tomato)")
    ax1.set_title("B  All-3 vs. clean r2,r3 on 0/100 to 25/75 step", pad=lx.px(52))

    # Top labels inside Panel B (safely below legend row)
    ax1.text(
        truth, 6.42, "Truth \u22120.42", ha="center", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )
    ax1.text(
        readout_x, 6.42, "all 3 / clean", ha="left", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    # Compact frameless legend above Panel B
    h_all3 = mlines.Line2D([], [], color=T.up, marker="o", linestyle="none", markersize=lx.px(12), markeredgewidth=0)
    h_cln = mlines.Line2D(
        [], [], color=T.ground, marker="D", markeredgecolor=T.up, markeredgewidth=lx.px(2.8),
        linestyle="none", markersize=lx.px(11),
    )
    h_lix = mlines.Line2D([], [], color=T.series[0], linewidth=lx.px(6))
    h_lix_c = mlines.Line2D([], [], color=T.ink, linewidth=lx.px(6))
    lx.legend(
        ax1,
        [h_all3, h_cln, h_lix, h_lix_c],
        ["All 3", "Clean r2,r3", "Lix. all 3", "Lix. clean"],
        where="above",
        ncols=4,
        bbox_to_anchor=(0.0, 1.03),
        fontsize=lx.px(22),
        columnspacing=0.95,
        handlelength=0.85,
        handletextpad=0.35,
    )

    # Opaque dark-boxed in-axis footnote reporting exact coupling breakdown rho*
    r_all_ex = float(thr_rows["dg_pk2_all3_exact_anc"]["breakdown_rho_lo"])
    r_cln_ex = float(thr_rows["dg_pk2_clean_exact_anc"]["breakdown_rho_lo"])
    r_all_5 = float(thr_rows["dg_pk2_all3_5pct_anc"]["breakdown_rho_lo"])
    r_cln_5 = float(thr_rows["dg_pk2_clean_5pct_anc"]["breakdown_rho_lo"])
    ax1.text(
        0.012, 0.025,
        f"Coupling \u03c1*: {r_all_ex:.3f} (all 3), {r_cln_ex:.3f} (clean)\n\u00b15% both-ion: {r_all_5:.3f} / {r_cln_5:.3f}",
        transform=ax1.transAxes, ha="left", va="bottom", color=T.muted, size=lx.px(22),
        linespacing=1.18,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=7,
    )

    written = lx.save(
        fig,
        HERE / "lcms-suppression-sign-reversals-hero",
        title="DG(18:3/18:3) peak area rose while concentration fell 25%",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[
            INP / "msv000083353_nist_tomato_c18.tsv",
            INP / "msv000083353_c18rtshift_check.tsv",
            COMP / "suppression_audit_summary.csv",
            COMP / "suppression_threshold_summary.csv",
        ],
        strict=True,
    )
    return written


def render_thermodynamics() -> dict[str, Path]:
    emp_rows = {r["reaction"]: r for r in read_rows(COMP / "thermodynamic_mdf_summary.csv")}
    sens_rows = read_rows(COMP / "thermodynamic_dg0_sensitivity.csv")
    pmdf_rows = {r["run_id"]: r for r in read_rows(COMP / "produce_mdf_summary.csv")}

    lx.use("plate", strict_fonts=True)
    T = lx.T

    fig, (ax0, ax1) = lx.figure(
        headline="Uncorrected LC-MS blocks glycolysis;\nverified bounds stay positive.",
        deck="E. coli EMP glycolysis (pH 7.5, I = 0.25 M, RT = 2.479 kJ/mol)  ·  3 ESI windows (2×/5×/3×) + TP pool",
        source="Noor et al. (2014)  ·  doi:10.1371/journal.pcbi.1003483  ·  CC BY 4.0  ·  Bennett et al. (2009)",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.08, 1.05),
        gap=112,
    )

    # ---------------- Panel A (Top): Near-equilibrium steps with separate vertical lanes ----------------
    rxns = ["TPI", "ALD", "GAPDH", "PGI", "PGM", "ENO"]
    y_rxn = list(range(len(rxns) - 1, -1, -1))
    dy = 0.16

    lx.axis(ax0, grid="x", baseline=True)
    ax0.axvline(0.0, color=T.axis, linewidth=lx.px(2.5), zorder=1)

    for idx, rid in enumerate(rxns):
        y = y_rxn[idx]
        nv = float(emp_rows[rid]["naive_raw_5050_force_rt"])
        lv = float(emp_rows[rid]["lix_raw_point_force_rt_lo"])

        # Connect lanes horizontally when values diverge so the jump reads immediately
        if abs(nv - lv) > 0.2:
            ax0.plot([nv, lv], [y + dy, y + dy], color=T.faint, linewidth=lx.px(2.0), linestyle=(0, (3, 3)), zorder=2)
            ax0.plot([lv, lv], [y - dy, y + dy], color=T.faint, linewidth=lx.px(2.0), zorder=2)

        ax0.scatter(
            [nv], [y + dy], s=lx.area(20), facecolors=T.up, edgecolors=T.ground,
            linewidths=lx.px(2.5), marker="o", zorder=5,
        )
        ax0.scatter(
            [lv], [y - dy], s=lx.area(20), facecolors=T.series[0], edgecolors=T.ground,
            linewidths=lx.px(2.5), marker="D", zorder=6,
        )

        # Un-occluded direct numeric labels
        if rid in ("TPI", "ALD"):
            ax0.text(
                nv - 0.18, y + dy, f"{nv:+.2f}".replace("-", "\u2212"),
                ha="right", va="center", color=T.text, weight=500, size=lx.px(22),
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )
            ax0.text(
                lv + 0.18, y - dy, f"{lv:+.2f}",
                ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )
        elif rid == "GAPDH":
            ax0.text(
                nv + 0.18, y + dy, "+5.64 (LOD/2 BPG)",
                ha="left", va="center", color=T.text, size=lx.px(22),
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )
            ax0.text(
                lv + 0.18, y - dy, "+0.80 (+1.99 kJ/mol, min)",
                ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )
        else:
            lbl = f"{nv:+.2f} / {lv:+.2f}"
            ax0.text(
                max(nv, lv) + 0.20, y, lbl,
                ha="left", va="center", color=T.muted, size=lx.px(22),
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )

    ax0.set_xlim(-3.4, 8.4)
    ax0.set_ylim(-1.18, 6.15)
    ax0.set_xticks([-2, 0, 2, 4, 6])
    ax0.set_xticklabels(["\u22122", "0", "+2", "+4", "+6"])
    ax0.set_yticks(y_rxn)
    ax0.set_yticklabels(rxns)
    ax0.tick_params(axis="y", labelcolor=T.text)
    ax0.set_xlabel(r"Reaction driving force $-\Delta_r G' / RT$ (positive = forward feasible)")
    ax0.set_title("A  Near-equilibrium EMP steps on separate vertical lanes per reaction", pad=lx.px(52))

    ax0.text(
        -0.25, 5.52, "\u2190 Blocked (< 0)", ha="right", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )
    ax0.text(
        0.25, 5.52, "Forward feasible (> 0) \u2192", ha="left", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    h_nv = mlines.Line2D([], [], color=T.up, marker="o", linestyle="none", markersize=lx.px(13), markeredgewidth=0)
    h_lv = mlines.Line2D([], [], color=T.series[0], marker="D", linestyle="none", markersize=lx.px(12), markeredgewidth=0)
    lx.legend(
        ax0,
        [h_nv, h_lv],
        ["Naive MS1 50/50 (upper lane)", "Lixiviant nominal raw point (lower lane)"],
        where="above",
        ncols=2,
        bbox_to_anchor=(0.0, 1.03),
        fontsize=lx.px(22),
        columnspacing=1.6,
    )

    ax0.text(
        0.010, 0.032,
        "Irreversible steps HK, PFK, PGK, and PYK remain +2.26 to +11.14 RT under both methods.",
        transform=ax0.transAxes, ha="left", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=7,
    )

    # ---------------- Panel B (Bottom): Pathway MDF across tiers & Stage-0 dG0 uncertainty ----------------
    naive_mdf = float(pmdf_rows["3A_produce_mdf_fixed_naive_5050"]["mdf_kj_mol"])      # -5.352
    raw_pt_mdf = min(float(r["lix_raw_point_force_rt_lo"]) for r in emp_rows.values()) * 2.479  # +1.990
    wr_vals = [float(r["stage0_window_robust_mdf_kj_mol"]) for r in sens_rows]         # 4.584, 4.084, 3.584, 2.584
    opt_vals = [float(r["stage0_optimistic_mdf_kj_mol"]) for r in sens_rows]           # 4.732, 4.232, 3.732, 2.732
    stage1_mdf = float(pmdf_rows["3C_produce_mdf_fixed_verified_box"]["mdf_kj_mol"])   # 4.750
    phys_mdf = float(pmdf_rows["3B_produce_mdf_fixed_phys_box"]["mdf_kj_mol"])         # 9.277

    tier_labels = [
        "Naive 50/50\n(produce.mdf)",
        "Nominal raw-\ndomain point",
        "Stage-0 window-\nrobust (0..\u00b12 kJ)",
        "Stage-0 optimistic\n(0..\u00b12 kJ)",
        "Stage-1 pooled /\nproduce.mdf",
        "Physiological box\n(produce.mdf)",
    ]
    y_t = list(range(len(tier_labels) - 1, -1, -1))  # 5 down to 0

    lx.axis(ax1, grid="x", baseline=True)
    ax1.axvline(0.0, color=T.axis, linewidth=lx.px(2.5), zorder=1)

    # Row 5: Naive produce.mdf (-5.35)
    ax1.plot([0.0, naive_mdf], [5, 5], color=T.faint, linewidth=lx.px(3), zorder=2)
    ax1.scatter([naive_mdf], [5], s=lx.area(22), facecolors=T.up, edgecolors=T.ground, linewidths=lx.px(2.5), marker="o", zorder=5)
    ax1.text(
        0.25, 5, "\u22125.35 kJ/mol (\u22122.16 RT; blocked)",
        ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    # Row 4: Nominal raw-domain point (+1.99)
    ax1.plot([0.0, raw_pt_mdf], [4, 4], color=T.faint, linewidth=lx.px(3), zorder=2)
    ax1.scatter(
        [raw_pt_mdf], [4], s=lx.area(21), facecolors=T.series[3], edgecolors=T.ground,
        linewidths=lx.px(2.5), marker="D", zorder=5,
    )
    ax1.text(
        raw_pt_mdf + 0.30, 4, "+1.99 kJ/mol (+0.80 RT; nominal \u0394G\u2032\u00b0)",
        ha="left", va="center", color=T.text, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    # Row 3: Stage-0 window-robust span (+2.58 to +4.58 across +-2.0..0.0 kJ/mol)
    ax1.plot([min(wr_vals), max(wr_vals)], [3, 3], color=T.ink, linewidth=lx.px(4), solid_capstyle="butt", zorder=4)
    for xv in wr_vals[1:-1]:
        ax1.plot([xv, xv], [3 - 0.11, 3 + 0.11], color=T.ink, linewidth=lx.px(3), zorder=5)
    ax1.scatter(
        [wr_vals[-1]], [3], s=lx.area(19), facecolors=T.ground, edgecolors=T.ink,
        linewidths=lx.px(3.5), marker="o", zorder=6,
    )
    ax1.scatter(
        [wr_vals[0]], [3], s=lx.area(21), facecolors=T.ink, edgecolors=T.ground,
        linewidths=lx.px(2.5), marker="D", zorder=6,
    )
    ax1.text(
        max(wr_vals) + 0.34, 3, "+4.58 \u2192 +2.58 kJ/mol (\u00b12.0 kJ/mol, 8/8 > 0)",
        ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    # Row 2: Stage-0 optimistic span (+2.73 to +4.73 across +-2.0..0.0 kJ/mol)
    ax1.plot([min(opt_vals), max(opt_vals)], [2, 2], color=T.series[0], linewidth=lx.px(4), solid_capstyle="butt", zorder=4)
    for xv in opt_vals[1:-1]:
        ax1.plot([xv, xv], [2 - 0.11, 2 + 0.11], color=T.series[0], linewidth=lx.px(3), zorder=5)
    ax1.scatter(
        [opt_vals[-1]], [2], s=lx.area(19), facecolors=T.ground, edgecolors=T.series[0],
        linewidths=lx.px(3.5), marker="o", zorder=6,
    )
    ax1.scatter(
        [opt_vals[0]], [2], s=lx.area(21), facecolors=T.series[0], edgecolors=T.ground,
        linewidths=lx.px(2.5), marker="D", zorder=6,
    )
    ax1.text(
        max(opt_vals) + 0.34, 2, "+4.73 \u2192 +2.73 kJ/mol (\u00b12.0 kJ/mol, 8/8 > 0)",
        ha="left", va="center", color=T.text, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    # Row 1: Stage-1 pooled / produce.mdf (+4.75, nominal dG0, gap 0)
    ax1.plot([0.0, stage1_mdf], [1, 1], color=T.faint, linewidth=lx.px(3), zorder=2)
    ax1.scatter(
        [stage1_mdf], [1], s=lx.area(21), facecolors=T.down, edgecolors=T.ground,
        linewidths=lx.px(2.5), marker="s", zorder=5,
    )
    ax1.text(
        stage1_mdf + 0.32, 1, "+4.75 kJ/mol (+1.92 RT; nominal \u0394G\u2032\u00b0, gap 0)",
        ha="left", va="center", color=T.text, weight=500, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    # Row 0: Unconstrained physiological box (+9.28)
    ax1.plot([0.0, phys_mdf], [0, 0], color=T.faint, linewidth=lx.px(3), zorder=2)
    ax1.scatter(
        [phys_mdf], [0], s=lx.area(20), facecolors=T.context, edgecolors=T.ground,
        linewidths=lx.px(2.5), marker="o", zorder=5,
    )
    ax1.text(
        phys_mdf + 0.32, 0, "+9.28 kJ/mol (+3.74 RT)",
        ha="left", va="center", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    ax1.set_xlim(-6.5, 16.5)
    ax1.set_ylim(-1.25, 5.75)
    ax1.set_xticks([-5, 0, 5, 10])
    ax1.set_xticklabels(["\u22125", "0", "+5", "+10"])
    ax1.set_yticks(y_t)
    ax1.set_yticklabels(tier_labels)
    ax1.tick_params(axis="y", labelcolor=T.text)
    ax1.set_xlabel("Pathway Max-min Driving Force (kJ/mol)")
    ax1.set_title("B  Pathway MDF across tiers and Stage-0 standard-affinity uncertainty", pad=lx.px(44))

    h_nom = mlines.Line2D([], [], color=T.ink, marker="D", linestyle="none", markersize=lx.px(12), markeredgewidth=0)
    h_u2 = mlines.Line2D(
        [], [], color=T.ground, marker="o", markeredgecolor=T.ink, markeredgewidth=lx.px(3.0),
        linestyle="none", markersize=lx.px(12),
    )
    h_s1 = mlines.Line2D([], [], color=T.down, marker="s", linestyle="none", markersize=lx.px(12), markeredgewidth=0)
    lx.legend(
        ax1,
        [h_nom, h_u2, h_s1],
        ["Nominal \u0394G\u2032\u00b0 (\u00b10.0)", "Stage-0 \u00b12.0 kJ/mol", "Stage-1 produce.mdf"],
        where="above",
        ncols=3,
        bbox_to_anchor=(0.0, 1.005),
        fontsize=lx.px(22),
        columnspacing=1.4,
    )

    ax1.text(
        0.010, 0.028,
        "Minimal \u00b9\u00b3C calibration: TP (DHAP+GAP) pool only (cost 1 vs. 10 full panel)  \u00b7  Raw point crosses 0 at \u22122.0 kJ/mol",
        transform=ax1.transAxes, ha="left", va="bottom", color=T.muted, size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=7,
    )

    written = lx.save(
        fig,
        HERE / "lcms-suppression-sign-reversals-thermodynamics",
        title="Uncorrected LC-MS blocks E. coli EMP glycolysis; verified bounds stay positive",
        alt=THERMO_ALT,
        caption=THERMO_CAPTION,
        inputs=[
            COMP / "thermodynamic_mdf_summary.csv",
            COMP / "thermodynamic_dg0_sensitivity.csv",
            COMP / "produce_mdf_summary.csv",
        ],
        strict=True,
    )
    return written


def main() -> None:
    hero = render_hero()
    thermo = render_thermodynamics()
    print("RENDER_OK hero:", hero["png"], "thermo:", thermo["png"])


if __name__ == "__main__":
    main()
