#!/usr/bin/env python3
"""Render deterministic Lixiviant dark-plate figures from ../summary_tables/*.csv.

Outputs (all synced to ../analyses/assets/ when staged for publication):
  1. bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-hero.{png,svg,json} (1600x900)
  2. bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-ccf-intervals.{png,svg,json} (1600x1600)

Requires Matplotlib and local Inter / Source Serif 4 fonts (set LIXIVIANT_FONT_DIR
to the font folder if not installed system-wide).
"""
from __future__ import annotations

import csv
from decimal import Decimal, ROUND_HALF_UP
import re
from pathlib import Path

from matplotlib.lines import Line2D

import lixfig as lx

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "summary_tables"

HERO_STEM = "bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-hero"
MICRO_STEM = "bulk-vaf-copy-number-subclone-phylogeny-purity-ambiguity-ccf-intervals"

SOURCE_LINE = (
    "McPherson et al. (2016) \u00b7 Zenodo 15065504 (CC BY 4.0) \u00b7 "
    "Waanders et al. (2020) \u00b7 morrislab/orchard (MIT)"
)

HERO_ALT = (
    "Two-panel dark-plate comparison of bulk tumor phylogeny inference on multi-region HGSOC "
    "(patients p2, p3, and p9; 13 biopsies, 9,956 SNVs; McPherson et al. 2016, Zenodo 15065504, CC BY 4.0) "
    "and longitudinal pediatric B-ALL (SJBALL022611; Waanders et al. 2020, morrislab/orchard, MIT). "
    "Panel A compares four published callers across 24 HGSOC ground-truth clone pairs at ultra-deep targeted "
    "coverage (1,500x to 90,000x, cream circles) and standard WGS (teal open diamonds): PhyClone recovers "
    "24 of 24 on both, CONIPHER 23 of 24 on both, Pairtree 14 of 24 targeted and 12 of 24 WGS, and Orchard "
    "13 of 24 targeted and 11 of 24 WGS, with all four callers unanimous on 10 of 24 pairs and split on 14 of 24 (58.3%). "
    "Panel B plots live phylo.tumor.clones minimum separating cancer cell fraction (CCF) radii for linear "
    "ancestry (teal circles) versus parallel branching (coral triangles) against the zero feasibility line: "
    "p2 ESRRG versus GLIS3 with multiplicity in 1 to 2, SJBALL022611 raw clinical reads for cl5 versus cl6, "
    "and the synthetic symmetric null all tie at 0.000 for both relations; fixing ESRRG multiplicity to 1 raises "
    "the branching radius to 0.128; and spatial positive controls force parallel branching with linear radii of "
    "0.144 for p2 Clone B versus C (4 of 4 sites) and 0.186 for p9 Clone B versus C (5 of 5 sites)."
)

HERO_CAPTION = (
    "Bulk callers split 14 of 24 multi-region HGSOC clone pairs (58.3%) even at 1,500x to 90,000x depth, "
    "while live phylo.tumor.clones audits separate spatially forced branches from exact bulk ties. "
    "Panel A shows ground-truth clone-pair accuracy across patients p2, p3, and p9 (24 informative pairs; "
    "upper cream circles, ultra-deep targeted wgs_t; lower teal open diamonds, standard wgs; dashed line at "
    "10 of 24 unanimous pairs). Panel B shows minimum separating CCF radii from live phylo.tumor.clones runs "
    "(upper teal circles, linear ancestry; lower coral triangles, parallel branching; radius 0 indicates a "
    "feasible fit inside observed read-count 95% Clopper-Pearson intervals, positive radius indicates exclusion). "
    "Data: McPherson et al. (2016) / Hurtado et al. (2025), Zenodo 15065504 (CC BY 4.0), and Waanders et al. (2020) / "
    "Kulman et al. (2024), morrislab/orchard (MIT)."
)

MICRO_ALT = (
    "Two-panel square dark-plate summary of live variant.analyze_tumor_cna interval and somatic VCF plus CNA "
    "audits across HGSOC patient p2 (Zenodo 15065504, CC BY 4.0) and pediatric B-ALL SJBALL022611 (morrislab/orchard, MIT). "
    "Panel A plots 95% Wilson paired CCF-change bounds relative to zero: positive control p2 GLIS3 contracts across "
    "all nine multiplicity pairs in 1 to 3 (minus 0.975 to minus 0.084, blue circles); p2 ESRRG contracts under stationary "
    "multiplicity in 1 or 2 (minus 0.413 to minus 0.084, blue circles) but splits into three disconnected components "
    "(minus 0.706 to minus 0.523, minus 0.413 to minus 0.084, and expansion plus 0.052 to plus 0.269 in coral squares) "
    "when a cross-region multiplicity switch from 2 to 1 is allowed; SJBALL022611 single trunk locus s0 on chr1 spans "
    "minus 0.536 to plus 0.545 under arm-level copy-neutral LOH without BAF (cream open diamonds) and tightens to "
    "minus 0.081 to plus 0.099 with heterozygous BAF (1,1) (teal circles); pooled 62 trunk SNVs tighten from minus 0.507 "
    "to plus 0.518 under genome-wide UPD to minus 0.025 to plus 0.047 with BAF (1,1); and the synthetic steady diploid "
    "control spans minus 0.196 to plus 0.196 symmetrically around zero. Panel B shows multiplicity-aliased SNV rates from "
    "direct VCF plus CNA audits at exact copy-number tolerance 0 (bars) versus default tolerance 0.1 (white open diamonds): "
    "SJBALL022611 relapse R1 drops from 77.7% (80 of 103) without BAF to 0.0% (0 of 103; 57.3% at tolerance 0.1) with "
    "exact diploid (1,1) BAF, whereas HGSOC p2 right-ovary site 1 drops only from 47.3% (121 of 256) without BAF to "
    "41.0% (105 of 256; 46.5% at tolerance 0.1; 40.6%, 104 of 256 on pure top-depth SNVs) with ASCAT BAF."
)

MICRO_CAPTION = (
    "Allele-specific BAF eliminates multiplicity aliasing on diploid B-ALL (77.7% to 0.0% at exact CN tolerance 0), "
    "whereas 41.0% of amplified HGSOC p2 right-ovary SNVs remain aliased and cross-region multiplicity switches keep "
    "paired CCF sign open. Panel A shows exact 95% Wilson paired CCF-change bounds from live variant.analyze_tumor_cna "
    "runs across HGSOC p2 (ro1 to ro2), B-ALL SJBALL022611 (D to R1), and a synthetic steady diploid null; arm-level "
    "copy-neutral LOH applies to single locus s0 (chr1:10720029), while the pooled 62-SNV upper bound reflects a "
    "genome-wide UPD premise. Panel B shows the fraction of multiplicity-aliased SNVs from direct somatic VCF plus CNA "
    "audits at exact copy-number tolerance 0 (bars) alongside default tolerance 0.1 (open diamonds). "
    "Data: McPherson et al. (2016) / Zenodo 15065504 (CC BY 4.0) and Waanders et al. (2020) / morrislab/orchard (MIT)."
)


def read_csv(name: str) -> list[dict[str, str]]:
    with (TABLES / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def fmt_signed_3(val: float) -> str:
    """Format to 3 decimal places with standard half-up rounding and true Unicode minus."""
    d = Decimal(f"{val:.6f}").quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
    if d < 0:
        return f"\u2212{abs(d):.3f}"
    if d > 0:
        return f"+{d:.3f}"
    return "0.000"


def fmt_iv(iv: tuple[float, float]) -> str:
    return f"[{fmt_signed_3(iv[0])}, {fmt_signed_3(iv[1])}]"


def render_hero() -> dict[str, Path]:
    conc_rows = read_csv("hgsoc_tool_concordance.csv")
    clone_rows = {r["case_id"]: r for r in read_csv("phylo_tumor_clones_summary.csv")}

    tools = [
        ("PhyClone", "phyclone_call"),
        ("CONIPHER", "conipher_call"),
        ("Pairtree", "pairtree_call"),
        ("Orchard", "orchard_call"),
    ]
    counts: dict[str, dict[str, int]] = {"wgs_t": {}, "wgs": {}}
    unanimous: dict[str, int] = {"wgs_t": 0, "wgs": 0}
    total_pairs: dict[str, int] = {"wgs_t": 0, "wgs": 0}
    for mode in ("wgs_t", "wgs"):
        mode_rows = [r for r in conc_rows if r["sequencing_mode"] == mode]
        total_pairs[mode] = len(mode_rows)
        unanimous[mode] = sum(1 for r in mode_rows if r["tools_disagree"].strip().lower() == "no")
        for label, col in tools:
            counts[mode][label] = sum(
                1 for r in mode_rows if r[col].split(" (")[0].strip() == r["ground_truth_relation"].strip()
            )

    lx.use("plate", strict_fonts=True)
    T = lx.T
    fig, (ax1, ax2) = lx.figure(
        headline="Bulk callers split 14 of 24 HGSOC clone pairs;\nlive CCF audits separate forced calls from ties.",
        deck="HGSOC multi-region (p2, p3, p9; 13 biopsies, 9,956 SNVs) & pediatric B-ALL (SJBALL022611)",
        source=SOURCE_LINE,
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.0, 1.38),
        gap=88,
    )

    # --- Panel A: HGSOC 4-tool concordance (wgs_t vs wgs on split lanes, zero tie occlusion) ---
    lx.axis(ax1, grid="x", baseline=False)
    ax1.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)
    y_pos = [3, 2, 1, 0]
    lane_t, lane_w = 0.16, -0.16
    teal = T.series[0]

    for y, (name, _) in zip(y_pos, tools):
        vt = counts["wgs_t"][name]
        vw = counts["wgs"][name]
        ax1.plot([0, vt], [y + lane_t, y + lane_t], color=T.ink_dim, linewidth=lx.px(4), zorder=2)
        ax1.scatter(
            [vt], [y + lane_t], s=lx.area(22), color=T.ink,
            edgecolors=T.ground, linewidths=lx.px(3), marker="o", zorder=4,
        )
        ax1.plot([0, vw], [y + lane_w, y + lane_w], color=teal, linewidth=lx.px(2.5), linestyle=(0, (4, 3)), zorder=2)
        ax1.scatter(
            [vw], [y + lane_w], s=lx.area(20), facecolors=T.ground,
            edgecolors=teal, linewidths=lx.px(3.5), marker="D", zorder=4,
        )
        if vt == vw:
            lx.label(ax1, vt, y, f"{vt}/24", dx=20, color=T.text, weight=500, size=22)
        else:
            lx.label(ax1, vt, y + lane_t, f"{vt}", dx=18, color=T.text, weight=500, size=22)
            lx.label(ax1, vw, y + lane_w, f"{vw}", dx=20, color=T.muted, weight=400, size=22)

    u_t = unanimous["wgs_t"]
    ax1.axvline(u_t, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax1.annotate(
        f"{u_t}/24 unanimous \u00b7 {total_pairs['wgs_t'] - u_t} split",
        (u_t, 3.62),
        xytext=(lx.px(12), 0),
        textcoords="offset points",
        ha="left",
        va="center",
        color=T.muted,
        size=lx.px(22),
    )

    ax1.set(
        xlim=(-0.6, 29.8),
        ylim=(-0.55, 3.92),
        xticks=[0, 6, 12, 18, 24],
        yticks=y_pos,
        yticklabels=[t[0] for t in tools],
    )
    ax1.tick_params(axis="y", labelcolor=T.text)
    ax1.set_xlabel("Correct ground-truth clone pairs (of 24)")
    ax1.set_title("A. Four callers on HGSOC biopsies", pad=lx.px(48))

    leg_a = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=lx.px(15), markerfacecolor=T.ink, markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Targeted 1.5k\u201390k\u00d7"),
        Line2D([0], [0], marker="D", linestyle="none", markersize=lx.px(13), markerfacecolor=T.ground, markeredgecolor=teal, markeredgewidth=lx.px(3), label="Standard WGS"),
    ]
    lx.legend(ax1, handles=leg_a, where="above", ncols=2, numpoints=1, bbox_to_anchor=(0, 1.008))

    # --- Panel B: Live phylo.tumor.clones minimum separating CCF radii (linear vs branching) ---
    lx.axis(ax2, grid="x", baseline=False)
    coral = T.series[1]
    panel_b_specs = [
        ("p2_esrrg_glis3_mult12", "p2 ESRRG vs GLIS3\n(M in [1,2])", "tied"),
        ("p2_esrrg_glis3_fixed_m1", "p2 ESRRG vs GLIS3\n(fixed M = 1)", "linear_only"),
        ("ball_sjball022611_rawreads_cl5_vs_cl6", "B-ALL cl5 vs cl6\n(SJBALL022611 raw)", "tied"),
        ("p2_posctrl_B_vs_C", "p2 Clone B vs C\n(4/4 sites, pos. ctrl)", "branch_only"),
        ("p9_all5sites_B_vs_C", "p9 Clone B vs C\n(5/5 sites, pos. ctrl)", "branch_only"),
        ("null_symmetric_pair", "Symmetric null\n(60/400 reads each)", "tied"),
    ]

    yb = list(range(len(panel_b_specs)))[::-1]
    ax2.axvline(0.0, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=1)
    lane_lin, lane_br = 0.17, -0.17

    for y, (cid, _, kind) in zip(yb, panel_b_specs):
        row = clone_rows[cid]
        r_lin = float(row["min_ccf_radius_x_to_y"])
        r_br = float(row["min_ccf_radius_branching"])
        if r_lin > 0:
            ax2.plot([0, r_lin], [y + lane_lin, y + lane_lin], color=teal, linewidth=lx.px(3.5), zorder=2)
        if r_br > 0:
            ax2.plot([0, r_br], [y + lane_br, y + lane_br], color=coral, linewidth=lx.px(3.5), zorder=2)
        ax2.scatter(
            [r_lin], [y + lane_lin], s=lx.area(20), color=teal,
            edgecolors=T.ground, linewidths=lx.px(3), marker="o", zorder=4,
        )
        ax2.scatter(
            [r_br], [y + lane_br], s=lx.area(22), color=coral,
            edgecolors=T.ground, linewidths=lx.px(3), marker="^", zorder=4,
        )
        if kind == "tied":
            lx.label(ax2, 0.0, y, "Tied (both 0.000)", dx=22, color=T.text, weight=500, size=22)
        elif kind == "linear_only":
            lx.label(ax2, r_br, y + lane_br, f"{r_br:.3f} (linear forced)", dx=18, color=T.text, weight=500, size=22)
        elif kind == "branch_only":
            lx.label(ax2, r_lin, y + lane_lin, f"{r_lin:.3f} (B || C forced)", dx=18, color=T.text, weight=500, size=22)

    ax2.annotate(
        "0 = feasible",
        (0.0, 5.56),
        xytext=(lx.px(12), 0),
        textcoords="offset points",
        ha="left",
        va="center",
        color=T.muted,
        size=lx.px(22),
    )

    ax2.set(
        xlim=(-0.022, 0.308),
        ylim=(-0.55, 5.82),
        xticks=[0.0, 0.05, 0.10, 0.15, 0.20],
        xticklabels=["0", "0.05", "0.10", "0.15", "0.20"],
        yticks=yb,
        yticklabels=[s[1] for s in panel_b_specs],
    )
    ax2.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax2.set_xlabel("Min. separating CCF radius (0 = feasible, >0 = excluded)")
    ax2.set_title("B. Live phylo.tumor.clones audit", pad=lx.px(48))

    leg_b = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=lx.px(14), markerfacecolor=teal, markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Linear (X \u2192 Y)"),
        Line2D([0], [0], marker="^", linestyle="none", markersize=lx.px(15), markerfacecolor=coral, markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Branching (X || Y)"),
    ]
    lx.legend(ax2, handles=leg_b, where="above", ncols=2, numpoints=1, bbox_to_anchor=(0, 1.008))

    return lx.save(
        fig,
        HERE / HERO_STEM,
        title="HGSOC caller concordance and live phylo.tumor.clones CCF radii",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[TABLES / "hgsoc_tool_concordance.csv", TABLES / "phylo_tumor_clones_summary.csv"],
        formats=("png", "svg"),
        strict=True,
    )


def _parse_intervals(text: str) -> list[tuple[float, float]]:
    pairs = re.findall(r"\[([+-]?\d+\.\d+),\s*([+-]?\d+\.\d+)\]", text)
    return [(float(a), float(b)) for a, b in pairs]


def _parse_aliased_pct(text: str) -> tuple[int, int, float]:
    m = re.search(r"multiplicity-aliased\s+(\d+)/(\d+)\s+\((\d+\.\d+)%\)", text)
    if not m:
        raise ValueError(f"Could not parse multiplicity-aliased count from: {text}")
    return int(m.group(1)), int(m.group(2)), float(m.group(3))


def render_micro() -> dict[str, Path]:
    cna_rows = {r["case_id"]: r for r in read_csv("variant_tumor_cna_summary.csv")}

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.up
    blue = T.down

    fig, (ax1, ax2) = lx.figure(
        headline="BAF clears diploid aliasing, but 41% of p2\nSNVs and cross-region switches stay open.",
        deck="Live variant.analyze_tumor_cna audits \u00b7 95% Wilson VAF bands & somatic VCF + CNA segments",
        source=SOURCE_LINE,
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.32, 0.92),
        gap=112,
    )

    # --- Panel A: Live paired_ccf 95% Wilson CCF-change bounds ---
    lx.axis(ax1, grid="x", baseline=False)
    ax1.axvline(0.0, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=1)

    iv_glis3 = _parse_intervals(cna_rows["paired_ccf_p2_glis3_m123_all9"]["interval_or_verdict_summary"])[0]
    iv_esrrg_stat = _parse_intervals(cna_rows["paired_ccf_p2_esrrg_stationary"]["interval_or_verdict_summary"])[0]
    esrrg_cs_all = _parse_intervals(cna_rows["paired_ccf_p2_esrrg_changeset"]["interval_or_verdict_summary"])
    iv_esrrg_comps = esrrg_cs_all[1:4]
    iv_s0_nobaf = _parse_intervals(cna_rows["paired_ccf_ball_s0_singlelocus_nobaf"]["interval_or_verdict_summary"])[0]
    iv_s0_baf = _parse_intervals(cna_rows["paired_ccf_ball_s0_singlelocus_baf11"]["interval_or_verdict_summary"])[0]
    iv_cl1_nobaf = _parse_intervals(cna_rows["paired_ccf_ball_cl1_nobaf"]["interval_or_verdict_summary"])[0]
    iv_cl1_baf = _parse_intervals(cna_rows["paired_ccf_ball_cl1_with_baf11"]["interval_or_verdict_summary"])[0]
    iv_null = _parse_intervals(cna_rows["paired_ccf_null_steady"]["interval_or_verdict_summary"])[0]

    rows_a = [
        ("p2 GLIS3\n(all 9 m=1..3, pos. ctrl)", "down", [iv_glis3], fmt_iv(iv_glis3)),
        ("p2 ESRRG\n(stationary m in {1,2})", "down", [iv_esrrg_stat], fmt_iv(iv_esrrg_stat)),
        (
            "p2 ESRRG\n(cross-region m=2\u21921)",
            "split",
            iv_esrrg_comps,
            f"3 parts; {fmt_iv(iv_esrrg_comps[2])}",
        ),
        ("B-ALL s0 chr1\n(no BAF, arm cnLOH)", "nobaf", [iv_s0_nobaf], fmt_iv(iv_s0_nobaf)),
        ("B-ALL s0 chr1\n(+ BAF (1,1) locked)", "baf", [iv_s0_baf], fmt_iv(iv_s0_baf)),
        ("B-ALL cl1 62 SNVs\n(UPD vs +BAF (1,1))", "dual_cl1", [iv_cl1_nobaf, iv_cl1_baf], f"+BAF {fmt_iv(iv_cl1_baf)}"),
        ("Steady diploid null\n(synthetic control)", "null", [iv_null], fmt_iv(iv_null)),
    ]

    ya = list(range(len(rows_a)))[::-1]
    label_x = 0.65

    for y, (_, kind, ivs, rlabel) in zip(ya, rows_a):
        if kind == "down":
            lo, hi = ivs[0]
            ax1.plot([lo, hi], [y, y], color=blue, linewidth=lx.px(5), zorder=3)
            ax1.scatter([lo, hi], [y, y], s=lx.area(18), color=blue, edgecolors=T.ground, linewidths=lx.px(2.5), marker="o", zorder=4)
            lx.label(ax1, label_x, y, rlabel, dx=0, color=T.text, size=22)
        elif kind == "split":
            for lo, hi in ivs:
                is_pos = lo > 0
                col = coral if is_pos else blue
                mk = "s" if is_pos else "o"
                ax1.plot([lo, hi], [y, y], color=col, linewidth=lx.px(5), zorder=3)
                ax1.scatter([lo, hi], [y, y], s=lx.area(18), color=col, edgecolors=T.ground, linewidths=lx.px(2.5), marker=mk, zorder=4)
            lx.label(ax1, label_x, y, rlabel, dx=0, color=T.text, weight=500, size=22)
        elif kind == "nobaf":
            lo, hi = ivs[0]
            ax1.plot([lo, hi], [y, y], color=T.ink, linewidth=lx.px(4.5), zorder=3)
            ax1.scatter([lo, hi], [y, y], s=lx.area(19), facecolors=T.ground, edgecolors=T.ink, linewidths=lx.px(3), marker="D", zorder=4)
            lx.label(ax1, label_x, y, rlabel, dx=0, color=T.text, weight=500, size=22)
        elif kind == "baf":
            lo, hi = ivs[0]
            ax1.plot([lo, hi], [y, y], color=teal, linewidth=lx.px(5.5), zorder=3)
            ax1.scatter([lo, hi], [y, y], s=lx.area(18), color=teal, edgecolors=T.ground, linewidths=lx.px(2.5), marker="o", zorder=4)
            lx.label(ax1, label_x, y, rlabel, dx=0, color=T.text, size=22)
        elif kind == "dual_cl1":
            lo_u, hi_u = ivs[0]
            lo_b, hi_b = ivs[1]
            ax1.plot([lo_u, hi_u], [y + 0.18, y + 0.18], color=T.ink_dim, linewidth=lx.px(3), linestyle=(0, (5, 3)), zorder=2)
            ax1.scatter([lo_u, hi_u], [y + 0.18, y + 0.18], s=lx.area(16), facecolors=T.ground, edgecolors=T.ink, linewidths=lx.px(2.5), marker="D", zorder=4)
            ax1.plot([lo_b, hi_b], [y - 0.18, y - 0.18], color=teal, linewidth=lx.px(5.5), zorder=3)
            ax1.scatter([lo_b, hi_b], [y - 0.18, y - 0.18], s=lx.area(17), color=teal, edgecolors=T.ground, linewidths=lx.px(2.5), marker="o", zorder=4)
            lx.label(ax1, label_x, y + 0.18, f"UPD {fmt_iv((lo_u, hi_u))}", dx=0, color=T.muted, size=22)
            lx.label(ax1, label_x, y - 0.18, rlabel, dx=0, color=T.text, size=22)
        elif kind == "null":
            lo, hi = ivs[0]
            ax1.plot([lo, hi], [y, y], color=T.context, linewidth=lx.px(4), linestyle=(0, (6, 3)), zorder=3)
            ax1.scatter([lo, hi], [y, y], s=lx.area(16), color=T.context, edgecolors=T.ground, linewidths=lx.px(2.5), marker="o", zorder=4)
            lx.label(ax1, label_x, y, rlabel, dx=0, color=T.muted, size=22)

    ax1.annotate("\u2190 Contraction", (-0.06, 6.58), ha="right", va="center", color=T.muted, size=lx.px(22))
    ax1.annotate("Expansion \u2192", (0.06, 6.58), ha="left", va="center", color=T.muted, size=lx.px(22))

    ax1.set(
        xlim=(-1.05, 1.38),
        ylim=(-0.6, 6.82),
        xticks=[-1.0, -0.5, 0.0, 0.5],
        xticklabels=["\u22121.0", "\u22120.5", "0", "+0.5"],
        yticks=ya,
        yticklabels=[r[0] for r in rows_a],
    )
    ax1.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax1.set_xlabel("Paired CCF change across biopsies or clinical draws (95% Wilson VAF intervals)")
    ax1.set_title("A. Paired CCF-change bounds (paired_ccf)", pad=lx.px(50))

    leg_a = [
        Line2D([0], [0], color=blue, marker="o", markersize=lx.px(13), linewidth=lx.px(4), label="Contraction (<0)"),
        Line2D([0], [0], color=coral, marker="s", markersize=lx.px(13), linewidth=lx.px(4), label="Expansion (>0)"),
        Line2D([0], [0], color=T.ink, marker="D", markerfacecolor=T.ground, markeredgecolor=T.ink, markeredgewidth=lx.px(2.5), markersize=lx.px(13), linewidth=lx.px(3.5), label="No-BAF straddle"),
        Line2D([0], [0], color=teal, marker="o", markersize=lx.px(13), linewidth=lx.px(4), label="+BAF (1,1)"),
    ]
    lx.legend(ax1, handles=leg_a, where="above", ncols=4, numpoints=1, bbox_to_anchor=(0, 1.012), columnspacing=1.15)

    # --- Panel B: Direct somatic VCF + CNA multiplicity-aliased SNVs (%) ---
    lx.axis(ax2, grid="x", baseline=False)
    ax2.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)

    ball_nb_k, ball_nb_n, ball_nb_p = _parse_aliased_pct(cna_rows["adapter_ball_sjball022611_R1_no_baf_exactcn"]["interval_or_verdict_summary"])
    ball_baf_k, ball_baf_n, ball_baf_p = _parse_aliased_pct(cna_rows["adapter_ball_sjball022611_R1_with_baf_exactcn"]["interval_or_verdict_summary"])
    ball_baf_def_k, _, ball_baf_def_p = _parse_aliased_pct(cna_rows["adapter_ball_sjball022611_R1_with_baf"]["interval_or_verdict_summary"])

    p2_nb_k, p2_nb_n, p2_nb_p = _parse_aliased_pct(cna_rows["adapter_hgsoc_p2_ro1_no_baf_exactcn"]["interval_or_verdict_summary"])
    p2_baf_k, p2_baf_n, p2_baf_p = _parse_aliased_pct(cna_rows["adapter_hgsoc_p2_ro1_with_baf_exactcn"]["interval_or_verdict_summary"])
    p2_baf_def_k, _, p2_baf_def_p = _parse_aliased_pct(cna_rows["adapter_hgsoc_p2_ro1_with_baf"]["interval_or_verdict_summary"])
    p2_pure_k, p2_pure_n, p2_pure_p = _parse_aliased_pct(cna_rows["adapter_hgsoc_p2_ro1_full5060_puredepth_exactcn"]["interval_or_verdict_summary"])

    bars_b = [
        (f"B-ALL SJBALL022611 R1\nno BAF (n = {ball_nb_n})", ball_nb_p, T.ink, f"{ball_nb_p:.1f}% ({ball_nb_k}/{ball_nb_n})", None, None),
        (f"B-ALL SJBALL022611 R1\n+ BAF (1,1) (n = {ball_baf_n})", ball_baf_p, teal, f"{ball_baf_p:.1f}% ({ball_baf_k}/{ball_baf_n})", ball_baf_def_p, f"tol 0.1: {ball_baf_def_p:.1f}% ({ball_baf_def_k}/{ball_baf_n})"),
        (f"HGSOC p2 ro1\nno BAF (n = {p2_nb_n})", p2_nb_p, T.context, f"{p2_nb_p:.1f}% ({p2_nb_k}/{p2_nb_n})", None, None),
        (f"HGSOC p2 ro1\n+ ASCAT BAF (n = {p2_baf_n})", p2_baf_p, coral, f"{p2_baf_p:.1f}% ({p2_baf_k}/{p2_baf_n})", p2_baf_def_p, f"tol 0.1: {p2_baf_def_p:.1f}% ({p2_baf_def_k}/{p2_baf_n})"),
        (f"HGSOC p2 ro1 pure depth\n+ ASCAT BAF (n = {p2_pure_n}/5,060)", p2_pure_p, coral, f"{p2_pure_p:.1f}% ({p2_pure_k}/{p2_pure_n})", None, None),
    ]

    yb = list(range(len(bars_b)))[::-1]
    for y, (_, pct, col, lbl, def_pct, def_lbl) in zip(yb, bars_b):
        if pct > 0:
            ax2.barh([y], [pct], height=0.52, color=col, zorder=2)
            if def_pct is not None and def_pct > pct:
                ax2.plot([pct, def_pct], [y, y], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (3, 3)), zorder=3)
                ax2.scatter([def_pct], [y], s=lx.area(20), facecolors=T.ground, edgecolors=T.text, linewidths=lx.px(3), marker="D", zorder=4)
                lx.label(ax2, def_pct, y, f"{lbl}  \u00b7  {def_lbl}", dx=24, color=T.text, weight=500, size=22)
            else:
                lx.label(ax2, pct, y, lbl, dx=16, color=T.text, weight=500 if col in (T.ink, coral) else 400, size=22)
        else:
            ax2.scatter([0.0], [y], s=lx.area(22), color=teal, edgecolors=T.ground, linewidths=lx.px(3), marker="o", zorder=4)
            lx.label(ax2, 0.0, y, lbl, dx=20, color=T.text, weight=500, size=22)
            if def_pct is not None:
                ax2.scatter([def_pct], [y], s=lx.area(20), facecolors=T.ground, edgecolors=T.text, linewidths=lx.px(3), marker="D", zorder=4)
                lx.label(ax2, def_pct, y, def_lbl, dx=24, color=T.muted, size=22)

    ax2.set(
        xlim=(-2.5, 118.0),
        ylim=(-0.55, 4.65),
        xticks=[0, 20, 40, 60, 80, 100],
        xticklabels=["0%", "20%", "40%", "60%", "80%", "100%"],
        yticks=yb,
        yticklabels=[b[0] for b in bars_b],
    )
    ax2.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax2.set_xlabel("Multiplicity-aliased SNVs (%)")
    ax2.set_title("B. Direct somatic VCF + CNA segment audit", pad=lx.px(48))

    leg_b = [
        Line2D([0], [0], color=T.ink, linewidth=lx.px(10), solid_capstyle="butt", label="Exact CN (cn_tolerance = 0)"),
        Line2D([0], [0], marker="D", linestyle="none", markersize=lx.px(13), markerfacecolor=T.ground, markeredgecolor=T.text, markeredgewidth=lx.px(3), label="Default cn_tolerance = 0.1"),
    ]
    lx.legend(ax2, handles=leg_b, where="above", ncols=2, numpoints=1, bbox_to_anchor=(0, 1.012))

    return lx.save(
        fig,
        HERE / MICRO_STEM,
        title="Paired CCF-change bounds and VCF plus CNA multiplicity aliasing",
        alt=MICRO_ALT,
        caption=MICRO_CAPTION,
        inputs=[TABLES / "variant_tumor_cna_summary.csv"],
        formats=("png", "svg"),
        strict=True,
    )


def main() -> int:
    hero_out = render_hero()
    micro_out = render_micro()
    print(f"Rendered hero:  {hero_out['png']}")
    print(f"Rendered micro: {micro_out['png']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
