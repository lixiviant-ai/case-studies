#!/usr/bin/env python3
"""Render deterministic Lixiviant dark-plate figures directly from ../results/*.csv and *.json.

Run with LIXIVIANT_FONT_DIR set to local Inter + Source Serif 4 static fonts:
    LIXIVIANT_FONT_DIR=/path/to/fonts python -B render_figures.py
"""
from __future__ import annotations

import csv
import json
import statistics
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import lixfig as lx

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"


def load_csv(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def load_json(name: str) -> dict:
    with (RESULTS / name).open("r", encoding="utf-8") as fh:
        return json.load(fh)


def deterministic_replicate_lanes(values: list[float], slots: tuple[float, ...]) -> list[float]:
    """Place each sorted replicate in a fixed non-overlapping horizontal lane around the tier mean."""
    order = sorted(range(len(values)), key=lambda i: (values[i], i))
    offsets = [0.0] * len(values)
    for rank, orig_idx in enumerate(order):
        offsets[orig_idx] = slots[rank]
    return offsets


def max_text_x1(fig) -> tuple[float, str]:
    """Return rightmost rendered Text bounding-box x1 (px) and its label text."""
    from matplotlib.text import Text

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    worst_x1, worst_txt = 0.0, ""
    for text in fig.findobj(Text):
        s = text.get_text().strip()
        if not s or not text.get_visible() or s == "lixiviant.ai":
            continue
        box = text.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        if box.x1 > worst_x1:
            worst_x1 = box.x1
            worst_txt = s.replace("\n", " ")[:48]
    return worst_x1, worst_txt


def render_hero() -> dict:
    ds_rows = load_csv("depth_scaling_summary.csv")
    for_rows = load_csv("arm_a_audit_forensics_summary.csv")
    bleed_rows = load_csv("arm_a_pms2_cfdna_bleed.csv")
    flanks = load_json("arm_b_psv_flanks.json")

    ds = {(r["caller"], r["depth_tier"]): r for r in ds_rows}
    fm = {(r["evaluation_set"], r["baseline_caller"], r["audit_mode"]): r for r in for_rows}

    # Panel A data: Sample Bf (0% tumor) FPs/rep across depth tiers + blind ST20 PoN audit
    tiers = ["500x", "1500x", "native"]
    lf_reps = [[int(ds[("LoFreq_2.1.5", t)][f"bf_kn_fp_rep{i}"]) for i in (1, 2, 3, 4)] for t in tiers]
    lf_means = [float(ds[("LoFreq_2.1.5", t)]["bf_kn_fp_mean"]) for t in tiers]

    lf_bf_aud = fm[("sample_bf_0pct_known_neg_fps", "LoFreq_2.1.5", "bam_forensics_plus_blind_st20_pon")]
    lf_post_mean = float(lf_bf_aud["mean_retained_per_rep"])
    lf_post_ret_calls = int(lf_bf_aud["retained_calls"])
    lf_post_tot_calls = int(lf_bf_aud["total_baseline_pass_calls"])
    lf_post_pct = 100.0 * (lf_post_tot_calls - lf_post_ret_calls) / lf_post_tot_calls

    lf_ef_tp_aud = fm[("sample_ef_pure_somatic_tps_positive_ctrl", "LoFreq_2.1.5", "bam_forensics_plus_blind_st20_pon")]
    lf_ef_fp_aud = fm[("sample_ef_known_neg_fps", "LoFreq_2.1.5", "bam_forensics_plus_blind_st20_pon")]
    lf_ef_tp_raw = float(ds[("LoFreq_2.1.5", "native")]["ef_somatic_tp_all128_mean"])
    lf_ef_fp_raw = float(ds[("LoFreq_2.1.5", "native")]["ef_kn_fp_mean"])
    lf_ppv_raw = 100.0 * lf_ef_tp_raw / (lf_ef_tp_raw + lf_ef_fp_raw)
    lf_ef_tp_post = int(lf_ef_tp_aud["retained_calls"])
    lf_ef_fp_post = int(lf_ef_fp_aud["retained_calls"])
    lf_ppv_post = 100.0 * lf_ef_tp_post / (lf_ef_tp_post + lf_ef_fp_post)
    lf_tp_ret = 100.0 * lf_ef_tp_post / int(lf_ef_tp_aud["total_baseline_pass_calls"])

    m2_reps = [[int(ds[("GATK_Mutect2_TO_F1R2", t)][f"bf_kn_fp_rep{i}"]) for i in (1, 2, 3, 4)] for t in tiers]
    m2_means = [float(ds[("GATK_Mutect2_TO_F1R2", t)]["bf_kn_fp_mean"]) for t in tiers]
    m2_bf_aud = fm[("sample_bf_0pct_known_neg_fps", "GATK_Mutect2_TO_F1R2", "bam_forensics_plus_blind_st20_pon")]
    m2_post_mean = float(m2_bf_aud["mean_retained_per_rep"])
    m2_post_ret = int(m2_bf_aud["retained_calls"])
    m2_post_tot = int(m2_bf_aud["total_baseline_pass_calls"])

    # Pull VarDict Bf audited small-variant mean (319/4 = 79.75) directly from forensics table
    vd_bf_aud = fm[("sample_bf_0pct_known_neg_fps", "VarDictJava_1.8.4_0.002", "bam_forensics_plus_blind_st20_pon")]
    vd_nat_aud = float(vd_bf_aud["mean_baseline_pass_per_rep"])
    vd_post = float(vd_bf_aud["mean_retained_per_rep"])
    vd_tot = int(vd_bf_aud["total_baseline_pass_calls"])
    vd_flagged = vd_tot - int(vd_bf_aud["retained_calls"])
    vd_flag_pct = 100.0 * vd_flagged / vd_tot

    lf_surge = lf_means[2] / lf_means[0]

    # Panel B data: Real SEQC2 cfDNA PMS2 exons 11-15 exact MAPQ=0 % from raw read counts
    exons = [11, 12, 13, 14, 15]
    by_exon_bf: dict[int, list[float]] = {e: [] for e in exons}
    by_exon_ef: dict[int, list[float]] = {e: [] for e in exons}
    by_exon_mq: dict[int, list[float]] = {e: [] for e in exons}
    for r in bleed_rows:
        e = int(r["pms2_exon"])
        val = 100.0 * int(r["mq0_reads"]) / int(r["total_reads"])
        by_exon_mq[e].append(float(r["median_mapq"]))
        if r["sample_group"] == "sample_bf_0pct":
            by_exon_bf[e].append(val)
        else:
            by_exon_ef[e].append(val)

    ex_min = {e: min(by_exon_bf[e] + by_exon_ef[e]) for e in exons}
    ex_max = {e: max(by_exon_bf[e] + by_exon_ef[e]) for e in exons}
    ex11_med_mq = int(round(statistics.median(by_exon_mq[11])))

    span_ex12 = int(flanks["PMS2_ex12_mid"]["identical_span_bp"])
    span_ex13 = int(flanks["PMS2_ex13_mid"]["identical_span_bp"])
    span_ex14 = int(flanks["PMS2_ex14_mid"]["identical_span_bp"])
    span_ex15 = int(flanks["PMS2_ex15_5973418"]["identical_span_bp"])

    lx.use("plate", strict_fonts=True)
    T = lx.T

    fig, (ax_a, ax_b) = lx.figure(
        headline=f"Deeper ctDNA runs multiply LoFreq false positives {lf_surge:.2f}×\nand leave PMS2 exons 12 and 15 blind to short reads.",
        deck="FDA SEQC2 SRP296025 cfDNA (150–157 bp)  ·  4 ST10 reps/arm  ·  47,127 bp KN & PMS2 ex11–15",
        source="Deveson et al. (2021), Gong et al. (2022)  ·  SRP296025 / Figshare 19092086 & 13511829  ·  CC BY 4.0 / Open SRA",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.05, 1.0),
        gap=108,
    )

    # --- Panel A: Depth-scaling FP surge + blind ST20 PoN audit ---
    lx.axis(ax_a, grid="y", baseline=True)
    x_pos = [0, 1, 2, 3]
    coral = T.series[1]   # #e8704f LoFreq
    teal = T.series[0]    # #2fb5a3 Mutect2

    # All 4 individual replicate points placed in clean non-overlapping horizontal lanes around mean x=idx
    lf_slots = (-0.18, -0.10, +0.11, +0.19)
    m2_slots = (-0.18, -0.10, +0.10, +0.18)
    for idx in range(3):
        offs_lf = deterministic_replicate_lanes(lf_reps[idx], lf_slots)
        ax_a.scatter(
            [idx + o for o in offs_lf],
            lf_reps[idx],
            s=lx.area(13),
            facecolors="none",
            edgecolors=coral,
            linewidths=lx.px(2.4),
            marker="o",
            zorder=3,
        )
        offs_m2 = deterministic_replicate_lanes(m2_reps[idx], m2_slots)
        ax_a.scatter(
            [idx + o for o in offs_m2],
            m2_reps[idx],
            s=lx.area(12),
            facecolors="none",
            edgecolors=teal,
            linewidths=lx.px(2.2),
            marker="^",
            zorder=3,
        )

    # LoFreq baseline trajectory (solid coral) + post-audit drop (dashed cream)
    ax_a.plot(x_pos[:3], lf_means, color=coral, linewidth=lx.px(4), linestyle="-", zorder=4)
    ax_a.scatter(x_pos[:3], lf_means, s=lx.area(20), color=coral, edgecolors=T.ground, linewidths=lx.px(2.5), marker="o", zorder=5)
    ax_a.plot([2, 3], [lf_means[2], lf_post_mean], color=T.ink, linewidth=lx.px(4), linestyle=(0, (6, 4)), zorder=4)
    ax_a.scatter([3], [lf_post_mean], s=lx.area(24), color=T.ink, edgecolors=T.ground, linewidths=lx.px(2.5), marker="D", zorder=6)

    # Mutect2 baseline trajectory (dashed teal) + post-audit drop (dotted cream); thin stroke for crisp low-y clarity
    ax_a.plot(x_pos[:3], m2_means, color=teal, linewidth=lx.px(3.5), linestyle=(0, (4, 3)), zorder=4)
    ax_a.scatter(x_pos[:3], m2_means, s=lx.area(17), color=teal, edgecolors=T.ground, linewidths=lx.px(2.0), marker="^", zorder=5)
    ax_a.plot([2, 3], [m2_means[2], m2_post_mean], color=T.ink_dim, linewidth=lx.px(3), linestyle=(0, (3, 3)), zorder=4)
    ax_a.scatter([3], [m2_post_mean], s=lx.area(20), color=T.ink, edgecolors=T.ground, linewidths=lx.px(2.0), marker="D", zorder=6)

    # Direct annotations computed strictly from loaded CSVs
    lx.label(ax_a, 0, max(lf_reps[0]), f"{lf_means[0]:.2f}", dx=-6, dy=16, ha="center", va="bottom", color=T.muted, size=22)
    lx.label(ax_a, 1, max(lf_reps[1]), f"{lf_means[1]:.2f}", dx=-8, dy=14, ha="center", va="bottom", color=T.muted, size=22)
    lx.label(ax_a, 2, max(lf_reps[2]), f"{lf_means[2]:.2f}\n({lf_surge:.2f}×)", dx=16, dy=10, ha="left", va="bottom", color=T.text, weight=500, size=22)
    lx.label(
        ax_a, 3, lf_post_mean, f"{lf_post_mean:.2f}\n(−{lf_post_pct:.1f}%)",
        dx=18, dy=2, ha="left", va="center", color=T.ink, weight=500, size=22,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2), zorder=7,
    )
    lx.label(ax_a, 2, max(m2_reps[2]), f"{m2_means[2]:.2f}", dx=0, dy=16, ha="center", va="bottom", color=T.muted, size=22)
    lx.label(ax_a, 3, m2_post_mean, f"{m2_post_mean:.2f} ({m2_post_ret}/{m2_post_tot})", dx=0, dy=20, ha="center", va="bottom", color=T.muted, size=22)

    # Compact legend above Panel A
    h_lf = plt.Line2D([], [], color=coral, marker="o", markersize=lx.px(13), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linewidth=lx.px(3.5), label="LoFreq 2.1.5")
    h_m2 = plt.Line2D([], [], color=teal, marker="^", markersize=lx.px(13), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linewidth=lx.px(3.0), linestyle=(0, (4, 3)), label="Mutect2+F1R2")
    h_aud = plt.Line2D([], [], color=T.ink, marker="D", markersize=lx.px(13), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linewidth=lx.px(3.5), linestyle=(0, (6, 4)), label="+ Blind ST20 PoN")
    lx.legend(ax_a, handles=[h_lf, h_m2, h_aud], where="above", ncols=3, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.0)

    # Opaque bbox footnote inside spines (strictly audited small-variant denominator 319/4 = 79.75)
    ax_a.text(
        0.015,
        0.96,
        f"VarDict −f 0.002: {vd_nat_aud:.2f} → {vd_post:.2f} (−{vd_flag_pct:.1f}%)\n"
        f"LoFreq Ef PPV: {lf_ppv_raw:.1f}% → {lf_ppv_post:.1f}% ({lf_tp_ret:.1f}% TP)",
        transform=ax_a.transAxes,
        ha="left",
        va="top",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=7,
    )

    ax_a.set_xlim(-0.48, 4.05)
    ax_a.set_ylim(-2.5, 68)
    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels(["500×", "1,500×", "Native\n(~4,000×)", "+ Blind\nST20 PoN"], color=T.text)
    ax_a.set_yticks([0, 20, 40, 60])
    ax_a.set_title("A  0%-tumor Sample Bf false positives per replicate", pad=lx.px(52))

    # --- Panel B: Real cfDNA PMS2 Exons 11-15 MAPQ=0 collapse ---
    lx.axis(ax_b, grid="y", baseline=True)
    blue = T.series[2]    # #5b9bee Sample Bf runs
    teal_b = T.series[0]  # #2fb5a3 Sample Ef runs

    lx.refline(ax_b, 50, text="50% reads at MAPQ = 0", orient="h", side="left", above=True)

    bf_slots_b = (-0.21, -0.15, -0.09, -0.04)
    ef_slots_b = (+0.04, +0.09, +0.15, +0.21)
    for xi, ex in enumerate(exons):
        bf_vals = by_exon_bf[ex]
        ef_vals = by_exon_ef[ex]
        all_vals = bf_vals + ef_vals
        med = statistics.median(all_vals)
        is_dead = ex in (12, 15)

        ax_b.plot([xi, xi], [min(all_vals), max(all_vals)], color=T.ink_dim if is_dead else T.faint, linewidth=lx.px(3.5), zorder=2)

        bf_offs = deterministic_replicate_lanes(bf_vals, bf_slots_b)
        ef_offs = deterministic_replicate_lanes(ef_vals, ef_slots_b)
        ax_b.scatter(
            [xi + o for o in bf_offs],
            bf_vals,
            s=lx.area(14),
            color=blue,
            edgecolors=T.ground,
            linewidths=lx.px(2.0),
            marker="o",
            zorder=4,
        )
        ax_b.scatter(
            [xi + o for o in ef_offs],
            ef_vals,
            s=lx.area(14),
            facecolors="none",
            edgecolors=teal_b,
            linewidths=lx.px(2.4),
            marker="D",
            zorder=4,
        )
        ax_b.plot(
            [xi - 0.26, xi + 0.26],
            [med, med],
            color=T.ink if is_dead else T.context,
            linewidth=lx.px(4.5 if is_dead else 3.5),
            zorder=5,
        )

    # Dynamic range annotations with opaque T.ground bbox so gridlines never cut text
    bbox_bg = dict(facecolor=T.ground, edgecolor="none", pad=2)
    lx.label(ax_b, 0, ex_max[11], f"{ex_min[11]:.1f}–{ex_max[11]:.1f}%\nMQ {ex11_med_mq}", dx=0, dy=15, ha="center", va="bottom", color=T.muted, size=22, bbox=bbox_bg, zorder=7)
    lx.label(ax_b, 1, ex_max[12], f"{ex_min[12]:.0f}–{ex_max[12]:.0f}%\n{span_ex12} bp id", dx=0, dy=15, ha="center", va="bottom", color=T.ink, weight=500, size=22, bbox=bbox_bg, zorder=7)
    lx.label(ax_b, 2, ex_max[13], f"{ex_min[13]:.0f}–{ex_max[13]:.0f}%\n{span_ex13} bp id", dx=0, dy=15, ha="center", va="bottom", color=T.muted, size=22, bbox=bbox_bg, zorder=7)
    lx.label(ax_b, 3, ex_max[14], f"{ex_min[14]:.1f}–{ex_max[14]:.1f}%\n{span_ex14} bp id", dx=0, dy=15, ha="center", va="bottom", color=T.muted, size=22, bbox=bbox_bg, zorder=7)
    lx.label(ax_b, 4, ex_max[15], f"{ex_min[15]:.0f}–{ex_max[15]:.0f}%\n{span_ex15:,} bp id", dx=-8, dy=15, ha="center", va="bottom", color=T.ink, weight=500, size=22, bbox=bbox_bg, zorder=7)

    h_bf = plt.Line2D([], [], color=blue, marker="o", markersize=lx.px(13), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linestyle="", label="Bf (n = 4)")
    h_ef = plt.Line2D([], [], color=teal_b, marker="D", markersize=lx.px(12), markerfacecolor=T.ground, markeredgecolor=teal_b, markeredgewidth=lx.px(2.8), linestyle="", label="Ef (n = 4)")
    h_med = plt.Line2D([], [], color=T.ink, linewidth=lx.px(4.5), label="Ex12/15 median (100% XA)")
    lx.legend(ax_b, handles=[h_bf, h_ef, h_med], where="above", ncols=3, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22))

    ax_b.set_xlim(-0.55, 4.65)
    ax_b.set_ylim(0, 118)
    ax_b.set_xticks(range(5))
    ax_b.set_xticklabels(["Ex 11\n(anchor)", "Ex 12", "Ex 13", "Ex 14", "Ex 15"], color=T.text)
    ax_b.set_yticks([0, 25, 50, 75, 100])
    ax_b.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_b.set_title("B  PMS2 MAPQ = 0 in 150–157 bp cfDNA", pad=lx.px(52))

    x1_max, x1_lbl = max_text_x1(fig)
    assert x1_max <= 1527.0, f"Hero right-margin overflow: x1={x1_max:.1f}px on {x1_lbl!r}"

    alt = (
        "Two-panel dark-plate figure from FDA SEQC2 SRP296025 Roche AVENIO cfDNA libraries (150 to 157 bp, 4 ST10 replicates per arm). "
        "Panel A tracks 0%-tumor Sample Bf false positives per replicate across 47,127 bp of KnownNegatives from 500x to 1,500x to native (~4,000x) depth and after blind independent-lab ST20 Panel of Normals auditing: "
        f"LoFreq 2.1.5 (coral circles, all 4 replicates shown per tier) climbs {lf_surge:.2f}x from {lf_means[0]:.2f} to {lf_means[1]:.2f} to {lf_means[2]:.2f} per replicate before dropping {lf_post_pct:.1f}% to {lf_post_mean:.2f} ({lf_post_ret_calls} of {lf_post_tot_calls} calls; cream diamond) while lifting Sample Ef PPV from {lf_ppv_raw:.1f}% to {lf_ppv_post:.1f}% at {lf_tp_ret:.1f}% somatic TP retention; "
        f"GATK4 Mutect2 with F1R2 (teal triangles) climbs from {m2_means[0]:.2f} to {m2_means[1]:.2f} to {m2_means[2]:.2f} per replicate and drops to {m2_post_mean:.2f} ({m2_post_ret} of {m2_post_tot} indels retained); "
        f"a note records VarDictJava -f 0.002 dropping {vd_flag_pct:.1f}% from {vd_nat_aud:.2f} to {vd_post:.2f} per replicate ({vd_flagged} of {vd_tot} audited small variants flagged or downgraded). "
        "Panel B shows real cfDNA MAPQ=0 percentages across PMS2 exons 11 to 15 for all 8 ST10 libraries (4 Bf blue circles, 4 Ef open teal diamonds): "
        f"exon 11 anchors at {ex_min[11]:.1f}% to {ex_max[11]:.1f}% MAPQ=0 (median MAPQ {ex11_med_mq}), exons 13 and 14 sit at {ex_min[13]:.1f}% to {ex_max[13]:.1f}% ({span_ex13} bp identical span) and {ex_min[14]:.1f}% to {ex_max[14]:.1f}% ({span_ex14} bp identical span), "
        f"while exons 12 and 15 collapse to {ex_min[12]:.1f}% to {ex_max[12]:.1f}% ({span_ex12} bp unbroken identity to PMS2CL) and {ex_min[15]:.1f}% to {ex_max[15]:.1f}% ({span_ex15:,} bp unbroken identity), both with 100% XA paralog tags and median MAPQ 0."
    )
    caption = (
        "Deeper sequencing escalates shared-run false positives on 0%-tumor Sample Bf while short 150–157 bp cfDNA fragments cannot span PMS2 paralog identity blocks. "
        "Panel A shows replicate-level (open marks, deterministic non-overlapping horizontal lanes) and mean (solid marks) false positives per replicate across 4 ST10 Sample Bf libraries on 47,127 bp KnownNegatives, plus post-audit means from variant.audit_low_vaf_and_quality with a blind independent-lab ST20 PoN (cream diamonds). "
        "Panel B shows per-library MAPQ=0 fractions across PMS2 exons 11–15 in 8 native ST10 cfDNA runs (4 Bf, 4 Ef) annotated with base-by-base GRCh38 unbroken identity lengths to PMS2CL. "
        "Data: FDA SEQC2 SRP296025 (Deveson et al. 2021; Gong et al. 2022; CC BY 4.0 / Open SRA)."
    )

    out = lx.save(
        fig,
        HERE / "ctdna-low-vaf-paralog-audit-hero",
        title=f"Deeper ctDNA runs multiply LoFreq false positives {lf_surge:.2f}x and leave PMS2 exons 12 and 15 blind to short reads",
        alt=alt,
        caption=caption,
        inputs=[
            RESULTS / "depth_scaling_summary.csv",
            RESULTS / "arm_a_audit_forensics_summary.csv",
            RESULTS / "arm_a_pms2_cfdna_bleed.csv",
            RESULTS / "arm_b_psv_flanks.json",
        ],
        strict=True,
    )
    plt.close(fig)
    print(f"HERO max_x1={x1_max:.1f}px ({x1_lbl!r})")
    return out


def render_square() -> dict:
    pers_rows = load_csv("depth_persistent_bf_fps.csv")
    parity_rows = load_csv("arm_b_aligner_parity.csv")
    gene_rows = load_csv("arm_b_gene_fp_summary.csv")
    bounds_rows = load_csv("arm_b_molecule_bounds.csv")
    assay_rows = load_csv("arm_b_assay_summary.csv")

    # Panel A: 69 VarDict all-3-tier QUAL trajectories (dynamically computed counts)
    vd_all3 = [r for r in pers_rows if r["caller"] == "VarDictJava_1.8.4_0.002" and r["persistence_class"] == "all_3_tiers"]
    traj = [(float(r["mean_score_500x"]), float(r["mean_score_1500x"]), float(r["mean_score_native"])) for r in vd_all3]
    n_vd = len(traj)
    n_climb = sum(1 for a, _, c in traj if c > a)
    n_mono = sum(1 for a, b, c in traj if c > b > a)
    med_traj = [
        statistics.median(t[0] for t in traj),
        statistics.median(t[1] for t in traj),
        statistics.median(t[2] for t in traj),
    ]
    tyk2_row = next(r for r in vd_all3 if r["chrom"] == "chr19" and r["pos1"] == "10492050")
    tyk2_traj = [float(tyk2_row["mean_score_500x"]), float(tyk2_row["mean_score_1500x"]), float(tyk2_row["mean_score_native"])]

    # Panel B: Two-aligner gene FP counts (CHEK2 vs TP53 & KRAS)
    pmap = {(r["aligner"], r["caller"], r["gene"]): int(r["pass_fps_all_v5bed"]) for r in parity_rows}
    pflags = {r["gene"]: int(r["lixiviant_bwamem_paralog_flags_in_gene"]) for r in gene_rows}
    tp53_vals = [pmap[(a, c, "TP53")] for a in ("NIST_Novoalign", "bwa_0.7.19_mem") for c in ("VarDictJava_1.8.4", "LoFreq_2.1.5")]
    kras_vals = [pmap[(a, c, "KRAS")] for a in ("NIST_Novoalign", "bwa_0.7.19_mem") for c in ("VarDictJava_1.8.4", "LoFreq_2.1.5")]

    # Panel C: Empirical molecule origin intervals
    bmap = {r["case_id"]: r for r in bounds_rows}
    bound_order = [
        ("chek2_ex15_opt_budget0", f"CHEK2 ex15\n(b = {bmap['chek2_ex15_opt_budget0']['mismatch_budget']})", 3),
        ("chek2_ex15_slack_budget10", f"CHEK2 ex15\n(b = {bmap['chek2_ex15_slack_budget10']['mismatch_budget']})", 3),
        ("pms2_ex15_shortread_budget0", f"PMS2 ex15\n(b = {bmap['pms2_ex15_shortread_budget0']['mismatch_budget']})", 3),
        ("pms2_ex15_shortread_slack_budget4", f"PMS2 ex15\n(b = {bmap['pms2_ex15_shortread_slack_budget4']['mismatch_budget']})", 3),
        ("positive_control_chek2_hifi_mapq60", f"CHEK2 in13\nHiFi (b = {bmap['positive_control_chek2_hifi_mapq60']['mismatch_budget']})", 3),
    ]

    # Panel D: Assay feasibility matrix (4 loci x 3 materials)
    amap = {r["locus_id"]: r for r in assay_rows}
    matrix_spec = [
        ("TP53 ex7\n(unique ctrl)", ["tp53_ex7_cfdna_170bp", "tp53_ex7_ffpe_300bp", "tp53_ex7_hmw_5kb"]),
        ("CHEK2 ex15\n(chr16 PSVs)", ["chek2_ex15_cfdna_170bp", "chek2_ex15_ffpe_300bp", "chek2_ex15_hmw_5kb"]),
        ("PMS2 ex12\n(310 bp id)", ["pms2_ex12_cfdna_170bp", "pms2_ex12_ffpe_300bp", "pms2_ex12_hmw_5kb"]),
        ("PMS2 ex15\n(1,093 bp id)", ["pms2_ex15_cfdna_170bp", "pms2_ex15_ffpe_300bp", "pms2_ex15_hmw_5kb"]),
    ]

    lx.use("plate", strict_fonts=True)
    T = lx.T

    fig, axes = lx.figure(
        headline="Higher QUAL cutoffs and aligner swaps fail; origin\nbounds and amplicon ceilings separate paralog bleed.",
        deck=f"SEQC2 Sample Bf 3-tier FPs (n = {n_vd})  ·  NIST GIAB HG002 GRCh38 (Novoalign, BWA-MEM, PacBio HiFi 48×)",
        source="SEQC2 SRP296025 (CC BY 4.0)  ·  NIST GIAB HG002 GRCh38 CMRG v1.00 / T2T v5.0q (Open Consented)",
        size="square",
        nrows=2,
        ncols=2,
        gap=112,
    )
    ax_a, ax_b = axes[0]
    ax_c, ax_d = axes[1]

    teal = T.series[0]   # #2fb5a3
    coral = T.series[1]  # #e8704f
    blue = T.series[2]   # #5b9bee

    # --- Panel A (Top-Left): 69/69 VarDict Bf QUAL trajectories ---
    lx.axis(ax_a, grid="y", baseline=True)
    xs = [0, 1, 2]
    for t in traj:
        ax_a.plot(xs, t, color=T.context, alpha=0.35, linewidth=lx.px(1.8), zorder=2)
    ax_a.plot(xs, med_traj, color=T.ink, linewidth=lx.px(4.5), linestyle="-", zorder=4)
    ax_a.scatter(xs, med_traj, s=lx.area(20), color=T.ink, edgecolors=T.ground, linewidths=lx.px(3), marker="o", zorder=5)
    ax_a.plot(xs, tyk2_traj, color=coral, linewidth=lx.px(4.0), linestyle=(0, (6, 4)), zorder=5)
    ax_a.scatter(xs, tyk2_traj, s=lx.area(20), color=coral, edgecolors=T.ground, linewidths=lx.px(3), marker="^", zorder=6)

    lx.label(ax_a, 2, tyk2_traj[2], f"TYK2 C>A\n{tyk2_traj[2]:.2f}", dx=14, dy=0, ha="left", va="center", color=T.text, weight=500, size=22)
    lx.label(ax_a, 2, med_traj[2], f"Median\n{med_traj[2]:.0f}", dx=14, dy=-4, ha="left", va="center", color=T.ink, weight=500, size=22)
    lx.label(ax_a, 0, med_traj[0], f"{med_traj[0]:.0f}", dx=-14, dy=-4, ha="right", va="center", color=T.muted, size=22)
    lx.label(
        ax_a, 1, med_traj[1], f"{med_traj[1]:.0f}", dx=0, dy=-22, ha="center", va="top",
        color=T.text, size=22, bbox=dict(facecolor=T.ground, edgecolor="none", pad=2), zorder=7,
    )

    h_med_a = plt.Line2D([], [], color=T.ink, marker="o", markersize=lx.px(12), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linewidth=lx.px(3.5), label=f"Median (n = {n_vd})")
    h_tyk_a = plt.Line2D([], [], color=coral, marker="^", markersize=lx.px(12), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linewidth=lx.px(3.5), linestyle=(0, (6, 4)), label="TYK2 C>A")
    h_ind_a = plt.Line2D([], [], color=T.context, linewidth=lx.px(2.5), label="Individual FPs")
    lx.legend(ax_a, handles=[h_med_a, h_tyk_a, h_ind_a], where="above", ncols=2, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.0)

    ax_a.text(
        0.02,
        0.96,
        f"{n_climb}/{n_vd} climb ({n_mono}/{n_vd} monotonic)\n0%-tumor Bf VarDict −f 0.002",
        transform=ax_a.transAxes,
        ha="left",
        va="top",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=7,
    )
    ax_a.set_xlim(-0.35, 2.85)
    ax_a.set_ylim(18, 200)
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(["500×", "1,500×", "Native"], color=T.text)
    ax_a.set_yticks([25, 75, 125, 175])
    ax_a.set_title(f"A  VarDict QUAL climbs with depth (n = {n_vd})", pad=lx.px(74))

    # --- Panel B (Top-Right): Two-aligner paralog FP enrichment (HG002) ---
    lx.axis(ax_b, grid="x", baseline=False)
    ax_b.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)
    genes_b = ["CHEK2\n(paralog)", "TP53\n(unique)", "KRAS\n(unique)"]
    gkeys = ["CHEK2", "TP53", "KRAS"]
    y_base = [2.0, 1.0, 0.0]

    series_b = [
        ("NIST_Novoalign", "VarDictJava_1.8.4", coral, "o", "full", +0.24, "VarDict · Novoalign"),
        ("bwa_0.7.19_mem", "VarDictJava_1.8.4", coral, "o", "open", +0.08, "VarDict · BWA-MEM"),
        ("NIST_Novoalign", "LoFreq_2.1.5", blue, "s", "full", -0.08, "LoFreq · Novoalign"),
        ("bwa_0.7.19_mem", "LoFreq_2.1.5", blue, "s", "open", -0.24, "LoFreq · BWA-MEM"),
    ]
    handles_b = []
    for aln, cal, col, mk, fill, dy, lbl in series_b:
        xs_b = [pmap[(aln, cal, g)] for g in gkeys]
        ys_b = [yb + dy for yb in y_base]
        for xv, yv in zip(xs_b, ys_b):
            ax_b.plot([0, xv], [yv, yv], color=T.faint, linewidth=lx.px(2.5), zorder=2)
        if fill == "full":
            ax_b.scatter(xs_b, ys_b, s=lx.area(17), color=col, edgecolors=T.ground, linewidths=lx.px(2.5), marker=mk, zorder=4)
            handles_b.append(plt.Line2D([], [], color=col, marker=mk, markersize=lx.px(12), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5), linestyle="", label=lbl))
        else:
            ax_b.scatter(xs_b, ys_b, s=lx.area(16), facecolors=T.ground, edgecolors=col, linewidths=lx.px(3.0), marker=mk, zorder=4)
            handles_b.append(plt.Line2D([], [], color=col, marker=mk, markersize=lx.px(11), markerfacecolor=T.ground, markeredgecolor=col, markeredgewidth=lx.px(2.8), linestyle="", label=lbl))

        lx.label(ax_b, xs_b[0], ys_b[0], f"{xs_b[0]}", dx=12, dy=0, ha="left", va="center", color=T.text if fill == "full" else T.muted, size=22)

    lx.label(ax_b, max(tp53_vals), 1.0, f"{min(tp53_vals)}–{max(tp53_vals)} FPs", dx=16, dy=0, ha="left", va="center", color=T.muted, size=22)
    lx.label(ax_b, max(kras_vals), 0.0, f"{min(kras_vals)}–{max(kras_vals)} FPs", dx=16, dy=0, ha="left", va="center", color=T.muted, size=22)

    lx.legend(ax_b, handles=handles_b, where="above", ncols=2, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.1)

    ax_b.text(
        0.34,
        0.16,
        f"BWA-MEM paralog flags:\nCHEK2: {pflags['CHEK2']}  ·  PMS2: {pflags['PMS2']}\nTP53 & KRAS: {pflags['TP53']}",
        transform=ax_b.transAxes,
        ha="left",
        va="bottom",
        size=lx.px(22),
        color=T.muted,
        linespacing=1.35,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=7,
    )

    ax_b.set_xlim(0, 68)
    ax_b.set_ylim(-0.55, 2.55)
    ax_b.set_yticks(y_base)
    ax_b.set_yticklabels(genes_b, color=T.text)
    ax_b.set_xticks([0, 20, 40, 60])
    ax_b.set_xlabel("PASS FPs in T2T v5.0q benchmark BED")
    ax_b.set_title("B  Paralog FPs persist across aligners", pad=lx.px(74))

    # --- Panel C (Bottom-Left): Empirical paralog molecule origin bounds ---
    lx.axis(ax_c, grid="x", baseline=True)
    y_c = list(range(len(bound_order)))[::-1]
    lx.refline(ax_c, 3, text=None, orient="v")
    ax_c.annotate(
        "min 3\ntarget",
        (3, 0.03),
        xycoords=("data", "axes fraction"),
        xytext=(lx.px(10), 0),
        textcoords="offset points",
        ha="left",
        va="bottom",
        color=T.muted,
        size=lx.px(22),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        zorder=7,
    )

    for yi, (cid, lbl, _) in zip(y_c, bound_order):
        r = bmap[cid]
        lo = int(r["min_target_molecules"])
        hi = int(r["max_target_molecules"])
        tot = int(r["molecules_evaluated"])
        outcome = r["outcome"]

        if outcome == "excluded under declared model":
            col, mk, txt_c = coral, "X", f"[{lo}, {hi}] / {tot}"
        elif outcome == "ambiguous origin":
            col, mk, txt_c = T.ink, "D", f"[{lo}, {hi}] / {tot}"
        else:
            col, mk, txt_c = teal, "o", f"[{lo}, {hi}] / {tot}"

        if lo == hi:
            ax_c.scatter([lo], [yi], s=lx.area(22), color=col, edgecolors=T.ground, linewidths=lx.px(2.5), marker=mk, zorder=5)
        else:
            ax_c.plot([lo, hi], [yi, yi], color=col, linewidth=lx.px(5.0), zorder=4)
            ax_c.plot([lo, lo], [yi - 0.16, yi + 0.16], color=col, linewidth=lx.px(3.5), zorder=5)
            ax_c.plot([hi, hi], [yi - 0.16, yi + 0.16], color=col, linewidth=lx.px(3.5), zorder=5)
            ax_c.scatter([lo, hi], [yi, yi], s=lx.area(16), color=col, edgecolors=T.ground, linewidths=lx.px(2.0), marker=mk, zorder=6)

        lx.label(
            ax_c, hi, yi, txt_c, dx=14, dy=0, ha="left", va="center",
            color=T.text if col == T.ink else T.muted, size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=2), zorder=7,
        )

    h_ex = plt.Line2D([], [], color=coral, marker="X", markersize=lx.px(13), markeredgecolor=coral, markeredgewidth=lx.px(1.0), linestyle="", label="Excluded")
    h_am = plt.Line2D([], [], color=T.ink, marker="D", markersize=lx.px(11), markeredgecolor=T.ground, markeredgewidth=lx.px(1.2), linestyle="-", linewidth=lx.px(3.5), label="Ambiguous")
    h_re = plt.Line2D([], [], color=teal, marker="o", markersize=lx.px(13), markeredgecolor=T.ground, markeredgewidth=lx.px(1.2), linestyle="", label="Resolved")
    lx.legend(ax_c, handles=[h_ex, h_am, h_re], where="above", ncols=3, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=1.0)

    ax_c.set_xlim(-1.0, 22.0)
    ax_c.set_ylim(-0.6, len(bound_order) - 0.4)
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([x[1] for x in bound_order], color=T.text)
    ax_c.set_xticks([0, 5, 10, 15])
    ax_c.set_xlabel("Feasible target reads [min, max] (b = edit budget)")
    ax_c.set_title("C  Empirical paralog origin intervals", pad=lx.px(52))

    # --- Panel D (Bottom-Right): Assay material-ceiling feasibility matrix ---
    lx.axis(ax_d, grid=None, baseline=False)
    n_rows = len(matrix_spec)
    n_cols = 3
    for ri, (row_lbl, col_ids) in enumerate(matrix_spec):
        y_row = n_rows - 1 - ri
        for ci, lid in enumerate(col_ids):
            r = amap[lid]
            feas = int(r["feasible_candidates"])
            if feas > 0:
                bp = int(r["best_amplicon_bp"])
                fc = "#0f2d29" if ri == 0 else "#2a2714"
                ec = teal if ri == 0 else T.ink
                txt_col = T.text if ri == 0 else T.ink
                rect = mpatches.Rectangle(
                    (ci + 0.06, y_row + 0.10),
                    0.88,
                    0.80,
                    facecolor=fc,
                    edgecolor=ec,
                    linewidth=lx.px(3.5),
                    zorder=2,
                )
                ax_d.add_patch(rect)
                ax_d.text(
                    ci + 0.50,
                    y_row + 0.50,
                    f"{bp:,} bp\n({feas} OK)",
                    ha="center",
                    va="center",
                    size=lx.px(22),
                    weight=500,
                    color=txt_col,
                    zorder=4,
                )
            else:
                rect = mpatches.Rectangle(
                    (ci + 0.06, y_row + 0.10),
                    0.88,
                    0.80,
                    facecolor="#121216",
                    edgecolor=T.faint,
                    linewidth=lx.px(2.0),
                    hatch="///",
                    zorder=2,
                )
                ax_d.add_patch(rect)
                ax_d.text(
                    ci + 0.50,
                    y_row + 0.50,
                    "0",
                    ha="center",
                    va="center",
                    size=lx.px(24),
                    weight=500,
                    color=T.muted,
                    bbox=dict(facecolor="#121216", edgecolor="none", pad=2),
                    zorder=4,
                )

    h_ok = mpatches.Patch(facecolor="#2a2714", edgecolor=T.ink, linewidth=lx.px(3.0), label="Paralog resolved")
    h_ctrl = mpatches.Patch(facecolor="#0f2d29", edgecolor=teal, linewidth=lx.px(3.0), label="Unique ctrl")
    h_no = mpatches.Patch(facecolor="#121216", edgecolor=T.faint, hatch="///", label="0 feasible")
    lx.legend(ax_d, handles=[h_ok, h_ctrl, h_no], where="above", ncols=3, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22), columnspacing=0.9)

    ax_d.set_xlim(0, n_cols)
    ax_d.set_ylim(0, n_rows)
    ax_d.set_xticks([0.5, 1.5, 2.5])
    ax_d.set_xticklabels(["cfDNA\n≤ 170 bp", "FFPE\n≤ 300 bp", "HMW DNA\n≤ 5,000 bp"], color=T.text)
    ax_d.set_yticks([n_rows - 1 - ri + 0.5 for ri in range(n_rows)])
    ax_d.set_yticklabels([x[0] for x in matrix_spec], color=T.text)
    ax_d.set_xlabel("Decoy-free PSV amplicon (2.375 Mb atlas)")
    ax_d.set_title("D  Material-ceiling assay feasibility", pad=lx.px(52))

    x1_max, x1_lbl = max_text_x1(fig)
    assert x1_max <= 1527.0, f"Square right-margin overflow: x1={x1_max:.1f}px on {x1_lbl!r}"

    c0 = bmap["chek2_ex15_opt_budget0"]
    c10 = bmap["chek2_ex15_slack_budget10"]
    p0 = bmap["pms2_ex15_shortread_budget0"]
    p4 = bmap["pms2_ex15_shortread_slack_budget4"]
    hi_c = bmap["positive_control_chek2_hifi_mapq60"]

    alt = (
        "Four-panel square dark-plate figure across SEQC2 Sample Bf and NIST GIAB HG002 GRCh38. "
        f"Panel A plots all {n_vd} 3-tier persistent VarDictJava -f 0.002 Sample Bf 0%-tumor false positives (grey lines) from 500x to 1,500x to native depth: "
        f"all {n_climb} of {n_vd} climb in QUAL ({n_mono} of {n_vd} strictly monotonic), with median QUAL rising from {med_traj[0]:.0f} to {med_traj[1]:.0f} to {med_traj[2]:.0f} (cream circles) and TYK2 chr19:10,492,050 C>A rising from {tyk2_traj[0]:.1f} to {tyk2_traj[1]:.2f} to {tyk2_traj[2]:.2f} (coral dashed triangles). "
        "Panel B compares HG002 PASS false positives inside the T2T v5.0q benchmark BED across two aligners: "
        f"CHEK2 carries {pmap[('NIST_Novoalign', 'VarDictJava_1.8.4', 'CHEK2')]} Novoalign and {pmap[('bwa_0.7.19_mem', 'VarDictJava_1.8.4', 'CHEK2')]} BWA-MEM VarDictJava (-f 0.005) FPs (coral circles) plus {pmap[('NIST_Novoalign', 'LoFreq_2.1.5', 'CHEK2')]} Novoalign and {pmap[('bwa_0.7.19_mem', 'LoFreq_2.1.5', 'CHEK2')]} BWA-MEM LoFreq FPs (blue squares), versus {min(tp53_vals)} to {max(tp53_vals)} in TP53 and {min(kras_vals)} to {max(kras_vals)} in KRAS; "
        f"BWA-MEM paralog auditing flags {pflags['CHEK2']} sites in CHEK2, {pflags['PMS2']} in PMS2, and {pflags['TP53']} in TP53 and KRAS. "
        "Panel C shows five empirical sequence.paralog-molecule-support.v1 target-read origin intervals against a 3-target-read threshold: "
        f"CHEK2 exon 15 sits at {c0['min_target_molecules']} to {c0['max_target_molecules']} of {c0['molecules_evaluated']} target reads at excess-edit budget {c0['mismatch_budget']} (coral X, excluded) and {c10['min_target_molecules']} to {c10['max_target_molecules']} of {c10['molecules_evaluated']} at excess-edit budget {c10['mismatch_budget']} (cream diamond interval, ambiguous); "
        f"PMS2 exon 15 widens from {p0['min_target_molecules']} to {p0['max_target_molecules']} of {p0['molecules_evaluated']} target reads at excess-edit budget {p0['mismatch_budget']} (teal circles) to {p4['min_target_molecules']} to {p4['max_target_molecules']} at 1-bp homopolymer slack excess-edit budget {p4['mismatch_budget']} (ambiguous); "
        f"and the PacBio Revio HiFi MAPQ=60 CHEK2 intron 13 positive control locks at {hi_c['min_target_molecules']} to {hi_c['max_target_molecules']} of {hi_c['molecules_evaluated']} target reads even at excess-edit budget {hi_c['mismatch_budget']} (teal circle). "
        "Panel D shows a 4-by-3 variant.design_distinguishing_assay feasibility matrix against a 2.375 Mb paralog decoy atlas: "
        f"TP53 exon 7 resolves at {int(amap['tp53_ex7_cfdna_170bp']['best_amplicon_bp'])} bp across cfDNA (<=170 bp), FFPE (<=300 bp), and HMW DNA (<=5,000 bp); "
        f"CHEK2 exon 15 ({int(amap['chek2_ex15_hmw_5kb']['best_amplicon_bp']):,} bp, {amap['chek2_ex15_hmw_5kb']['feasible_candidates']} feasible) and PMS2 exon 12 ({int(amap['pms2_ex12_hmw_5kb']['best_amplicon_bp']):,} bp, {amap['pms2_ex12_hmw_5kb']['feasible_candidates']} feasible) have 0 feasible assays in cfDNA and FFPE (hatched cells) and resolve only in HMW DNA; "
        "and PMS2 exon 15 has 0 feasible assays at <=5,000 bp, requiring >5 kb or long-read HiFi."
    )
    caption = (
        "Why higher quality cutoffs and aligner swaps fail to eliminate recurrent artifacts and paralog bleed, and how empirical origin bounds and assay length ceilings resolve them. "
        f"Panel A shows individual QUAL trajectories for all {n_vd} 3-tier persistent 0%-tumor Sample Bf VarDictJava -f 0.002 false positives (grey), their median (cream), and TYK2 chr19:10,492,050 C>A (coral). "
        "Panel B compares HG002 PASS false positives inside the T2T v5.0q benchmark BED across NIST Novoalign (filled) and BWA-MEM 0.7.19 (open) for VarDictJava -f 0.005 (coral) and LoFreq (blue). "
        "Panel C shows empirical target-read intervals from sequence.paralog-molecule-support.v1 on HG002 BWA-MEM Illumina and MAPQ=60 PacBio HiFi reads (b = excess-edit budget; vertical dashed cutoff at 3 target reads). "
        "Panel D shows zero-off-target amplicon feasibility from variant.design_distinguishing_assay across cfDNA (<=170 bp), FFPE (<=300 bp), and HMW DNA (<=5,000 bp) against a 2.375 Mb GRCh38 paralog decoy atlas. "
        "Data: SEQC2 SRP296025 (CC BY 4.0) and NIST GIAB HG002 GRCh38 (Open Consented)."
    )

    out = lx.save(
        fig,
        HERE / "ctdna-low-vaf-pms2-chek2-track",
        title="Higher QUAL cutoffs and aligner swaps fail; origin bounds and amplicon ceilings separate paralog bleed",
        alt=alt,
        caption=caption,
        inputs=[
            RESULTS / "depth_persistent_bf_fps.csv",
            RESULTS / "arm_b_aligner_parity.csv",
            RESULTS / "arm_b_gene_fp_summary.csv",
            RESULTS / "arm_b_molecule_bounds.csv",
            RESULTS / "arm_b_assay_summary.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    print(f"SQUARE max_x1={x1_max:.1f}px ({x1_lbl!r})")
    return out


if __name__ == "__main__":
    h = render_hero()
    s = render_square()
    print("HERO_OK:", h["png"])
    print("SQUARE_OK:", s["png"])
