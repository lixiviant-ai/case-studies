"""Render deterministic dark-plate figures for ecdna-hsr-amplicon-ties.

Reads strictly from the sanitized CSV tables in the parent directory (`../*.csv`)
and exports PNG, path-outlined SVG, and JSON provenance manifests using `lixfig.py`
with `strict=True` (`audit == []`).
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

# Ensure local lixfig.py is imported deterministically
import lixfig as lx

HERE = Path(__file__).resolve().parent
COMP = HERE.parent

BENCH_CSV = COMP / "amplicon_audit_benchmark.csv"
CURVES_CSV = COMP / "resolution_curves_summary.csv"
DET_ASSAY_CSV = COMP / "assay_design_summary.csv"
NOISY_ASSAY_CSV = COMP / "noisy_assay_design_summary.csv"

HERO_TITLE = "Same breakpoint data fit circular ecDNA and chromosomal HSRs"
HERO_ALT = (
    "Two-panel dark-plate figure explaining why sequence callers label metaphase-FISH "
    "chromosomal HSRs as circular ecDNA across 103 unique GRCh38 amplicon graphs from "
    "AmpliconRepository.org (CC BY 4.0). Left panel (A): topology equivalence schematic for "
    "GBM39HSR (EGFR, CoRAL GRCh38, 1.26 Mb monomer, 95x) showing Topology A (95 copies of a "
    "detached 1.26 Mb circular ecDNA plus 1x chr7 backbone) and Topology B (0 autonomous "
    "circles; 95 tandem 1.26 Mb copies integrated along a 525 kb shared chr7 anchor), both yielding zero "
    "difference in segment copy numbers, breakpoint junctions, and reads up to 100 kb. Right "
    "panel (B): log-scale minimum molecule span barriers comparing three metaphase-FISH "
    "chromosomal HSR lines called ecDNA against two real-data short-monomer positive "
    "controls; all three HSR lines sit well above the 100 kb ultra-long ONT cutoff "
    "(COLO320HSR 372 kb mapped anchor and 1.16 Mb ectopic monomer; GBM39HSR 525 kb and "
    "1.26 Mb; PC3HSR 570 kb and 3.13 Mb; 0 of 22 cyclic ecDNA calls resolved at 100 kb or "
    "less), whereas HCC827 amplicon 3 (6.1 kb) and amplicon 2 (6.5 kb) sit below the 20 kb "
    "HiFi cutoff and resolve cleanly."
)
HERO_CAPTION = (
    "Detached circular ecDNA (Topology A) and zero-circle chromosomal tandem HSRs (Topology B) "
    "match every segment copy number, breakpoint junction, and subwalk up to 100 kb on GBM39HSR "
    "(Panel A), while all three metaphase-FISH HSR lines called ecDNA sit 3.7x to 31.3x above "
    "the 100 kb ultra-long ONT cutoff and short-monomer controls HCC827 amplicons 2 and 3 "
    "(6.1 to 6.5 kb) sit below the 20 kb HiFi cutoff and resolve cleanly (Panel B). "
    "Source: AmpliconRepository.org GRCh38 cohorts (Wu et al., 2019; Zhu et al., 2024; CC BY 4.0)."
)

TRIAGE_TITLE = "Long reads clear 0 of 22 cyclic ecDNA ties; FISH and PFGE clear every locus"
TRIAGE_ALT = (
    "Three-panel square dark-plate figure auditing 103 unique classified GRCh38 amplicon graphs "
    "(107 features across 24 cell lines from AmpliconRepository.org, CC BY 4.0) and reflex "
    "assay triage via Lixiviant variant.analyze_tumor_cna and variant.design_distinguishing_assay. "
    "Top panel (A): proportional cohort breakdown showing 51 strictly acyclic graphs excluded "
    "(49.5%), 11 foldback-only linear graphs (10.7%), 7 open-path embedded-loop graphs (6.8%, "
    "including PC3HSR amplicon 7), 12 cyclic non-ecDNA graphs (11.7%, including HCC827 amplicons "
    "2 and 3), and 22 cyclic ecDNA-called graphs (21.4%). Middle panel (B): cumulative resolution "
    "across the 22 cyclic ecDNA ties from 150 bp WGS through 100 kb ultra-long ONT resolves 0 of "
    "22 under both ectopic-monomer and mapped-anchor models (while 2 of 34 all cyclic graphs, "
    "HCC827 amplicons 2 and 3 at 6.1 to 6.5 kb, resolve at 20 to 100 kb); 500 kb optical mapping "
    "resolves 3 ectopic and 7 mapped, 1.5 Mb resolves 12 ectopic and 22 mapped, 4.0 Mb resolves "
    "18 ectopic and 22 mapped, and metaphase FISH or CRISPR-CATCH PFGE resolves all 22 of 22. "
    "Bottom panel (C): minimum-cost reflex routing under illustrative 1 to 10 weights comparing "
    "deterministic single-run assays and noisy 95% channels capped at 1% worst-case error; "
    "positive control HCC827 amplicon 2 selects 20 kb HiFi (cost 2 deterministic; 3x cost 6, "
    "0.725% error), viable cells select metaphase FISH (cost 5; 3x cost 15, 0.725% error), "
    "frozen biopsies select CRISPR-CATCH PFGE (cost 8; 3x cost 24, 0.725% error), and a "
    "sequencing-only menu up to 100 kb is unresolvable with an exact 50.0% minimax error floor."
)
TRIAGE_CAPTION = (
    "Full-cohort structural audit of 103 unique GRCh38 amplicon graphs (Panel A), cumulative "
    "resolution curves across all 22 cyclic ecDNA ties versus the 34-graph cyclic set (Panel B), "
    "and minimum-cost reflex routing comparing deterministic assays with noisy 95% channels "
    "capped at 1% worst-case error under illustrative 1 to 10 weights (Panel C). "
    "Source: AmpliconRepository.org GRCh38 cohorts (Wu et al., 2019; Zhu et al., 2024; CC BY 4.0)."
)


def load_tables():
    with open(BENCH_CSV, encoding="utf-8", newline="") as f:
        bench = list(csv.DictReader(f))
    with open(CURVES_CSV, encoding="utf-8", newline="") as f:
        curves = list(csv.DictReader(f))
    with open(DET_ASSAY_CSV, encoding="utf-8", newline="") as f:
        det_assay = list(csv.DictReader(f))
    with open(NOISY_ASSAY_CSV, encoding="utf-8", newline="") as f:
        noisy_assay = list(csv.DictReader(f))
    return bench, curves, det_assay, noisy_assay


def lookup_row(bench, project: str, sample: str, amplicon: str) -> dict:
    hits = [
        r for r in bench
        if r["project"] == project and r["sample"] == sample and r["amplicon"] == amplicon
    ]
    assert len(hits) >= 1, f"Missing row for {(project, sample, amplicon)}"
    return hits[0]


def render_hero(bench: list[dict]) -> dict:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    # Verify exact rows directly from amplicon_audit_benchmark.csv
    r_colo = lookup_row(bench, "colo320_hg38", "COLO320HSR", "amplicon4")
    r_gbm = lookup_row(bench, "coral_cell_lines", "GBM39HSR", "amplicon1")
    r_pc3 = lookup_row(bench, "coral_cell_lines", "PC3HSR_mono", "amplicon4")
    r_hcc2 = lookup_row(bench, "coral_cell_lines", "HCC827", "amplicon2")
    r_hcc3 = lookup_row(bench, "coral_cell_lines", "HCC827", "amplicon3")

    fig, axes = lx.figure(
        headline="Same breakpoint data fit ecDNA and chromosomal HSRs.",
        deck="103 GRCh38 amplicon graphs · 0 of 22 cyclic ecDNA calls resolve ≤100 kb · 2 short controls resolve at 20 kb",
        source="Wu et al. (2019), Zhu et al. (2024) · AmpliconRepository GRCh38 · CC BY 4.0",
        size="wide",
        ncols=2,
        width_ratios=[1.02, 1.18],
    )
    fig.set_layout_engine(None)
    axL, axR = axes
    # Shared left edge at 72px = 0.045; shared panel-title baseline at y=0.772
    axL.set_position([0.045, 0.185, 0.415, 0.545])
    axR.set_position([0.585, 0.185, 0.370, 0.515])

    c_teal = T.series[0]    # #2fb5a3 mapped anchor / HSR
    c_coral = T.series[1]   # #e8704f circular ecDNA
    c_blue = T.series[2]    # #5b9bee ectopic monomer
    c_ink = T.ink           # #fefdd0 cream emphasis

    # Shared baseline for Panel A & Panel B titles
    fig.text(0.045, 0.768, "A  Competing topologies on GBM39HSR (schematic)",
             ha="left", va="bottom", fontsize=lx.px(26), fontweight=600, color=T.text)
    fig.text(0.585, 0.768, "B  Minimum span to separate topologies",
             ha="left", va="bottom", fontsize=lx.px(26), fontweight=600, color=T.text)

    # ------------------------------------------------------------------
    # PANEL A: Evidence-coupled schematic (GBM39HSR EGFR, CoRAL GRCh38)
    # ------------------------------------------------------------------
    axL.set_xlim(0, 10)
    axL.set_ylim(0, 10)
    axL.axis("off")

    # Topology A: Detached circular ecDNA
    axL.scatter([0.22], [9.18], s=lx.area(16), marker="o", color=c_coral, edgecolors=T.ground, linewidths=1.5, zorder=4)
    axL.text(0.55, 9.18, "Topology A: Detached circular ecDNA", color=T.text,
             fontsize=lx.px(23), fontweight=500, va="center", ha="left")
    axL.text(9.90, 9.18, "1 circle · 95×", color=T.muted,
             fontsize=lx.px(22), va="center", ha="right")

    # chr7 linear backbone with highlighted 525 kb shared anchor
    axL.plot([0.25, 5.65], [7.25, 7.25], color=T.axis, linewidth=lx.px(5), solid_capstyle="butt", zorder=2)
    axL.plot([1.85, 4.05], [7.25, 7.25], color=c_teal, linewidth=lx.px(9), solid_capstyle="butt", zorder=3)
    axL.text(2.95, 8.05, "525 kb chr7 anchor", color=T.muted, fontsize=lx.px(22), va="center", ha="center")
    axL.text(2.95, 6.32, "chr7 backbone (1×)", color=T.muted, fontsize=lx.px(22), va="center", ha="center")

    # Detached circular ecDNA ring (aspect-compensated ellipse -> visually round)
    circle = mpatches.Ellipse(
        (7.85, 7.28), width=1.85, height=2.42, facecolor="none",
        edgecolor=c_coral, linewidth=lx.px(5.5), zorder=3,
    )
    axL.add_patch(circle)
    # Head-to-tail junction tick at top of circle
    axL.scatter([7.85], [8.49], s=lx.area(14), marker="D", color=c_ink, edgecolors=T.ground, linewidths=1.5, zorder=5)
    axL.text(7.85, 7.28, "1.26 Mb\nEGFR", color=T.text, fontsize=lx.px(22),
             fontweight=500, va="center", ha="center", linespacing=1.10)

    # Horizontal parity band (thin hairlines, flat — zero boxes)
    axL.plot([0.10, 9.90], [5.42, 5.42], color=T.faint, linewidth=lx.px(2))
    axL.text(5.00, 4.82, "Δ copy number = 0  ·  Δ junctions = 0  ·  Δ ≤100 kb reads = 0",
             color=c_ink, fontsize=lx.px(22), fontweight=500, va="center", ha="center")
    axL.plot([0.10, 9.90], [4.22, 4.22], color=T.faint, linewidth=lx.px(2))

    # Topology B: Chromosomal tandem HSR
    axL.scatter([0.22], [3.48], s=lx.area(16), marker="s", color=c_teal, edgecolors=T.ground, linewidths=1.5, zorder=4)
    axL.text(0.55, 3.48, "Topology B: Chromosomal tandem HSR", color=T.text,
             fontsize=lx.px(23), fontweight=500, va="center", ha="left")
    axL.text(9.90, 3.48, "0 circles · 95×", color=T.muted,
             fontsize=lx.px(22), va="center", ha="right")

    # Flanking chromosome + 4 repeated tandem monomers with identical head-to-tail junctions
    axL.plot([0.25, 1.35], [1.95, 1.95], color=T.axis, linewidth=lx.px(5), solid_capstyle="butt", zorder=2)
    axL.plot([8.65, 9.75], [1.95, 1.95], color=T.axis, linewidth=lx.px(5), solid_capstyle="butt", zorder=2)
    xs = [1.45, 3.25, 5.05, 6.85]
    bw = 1.65
    for idx_b, bx in enumerate(xs):
        rect = mpatches.Rectangle(
            (bx, 1.48), bw, 0.94, facecolor="none", edgecolor=c_teal,
            linewidth=lx.px(3.2), zorder=3,
        )
        axL.add_patch(rect)
        axL.text(bx + bw / 2.0, 1.95, "1.26 Mb", color=T.text, fontsize=lx.px(22),
                 va="center", ha="center", zorder=4)
        # Same head-to-tail junction diamond between adjacent tandem repeats
        if idx_b < len(xs) - 1:
            jx = bx + bw + 0.075
            axL.scatter([jx], [1.95], s=lx.area(12), marker="D", color=c_ink,
                        edgecolors=T.ground, linewidths=1.2, zorder=5)

    # Bottom explanatory key for diamond junction mark
    axL.scatter([0.75], [0.58], s=lx.area(12), marker="D", color=c_ink, edgecolors=T.ground, linewidths=1.2, zorder=5)
    axL.text(1.08, 0.58, "Identical head-to-tail junction (95 tandem copies in chr7)",
             color=T.muted, fontsize=lx.px(22), va="center", ha="left")

    # ------------------------------------------------------------------
    # PANEL B: Log-scale span barriers (3 FISH HSRs + 2 HCC827 controls)
    # ------------------------------------------------------------------
    rows_b = [
        # (label, anc_kb, mon_kb, is_control, right_label)
        (
            "HCC827 amp3\nEGFR · BFB",
            int(r_hcc3["homologous_anchor_bp"]) / 1e3,
            int(r_hcc3["dominant_monomer_bp"]) / 1e3,
            True,
            "6.1 kb",
        ),
        (
            "HCC827 amp2\nHNRNPA1 · FAN",
            int(r_hcc2["homologous_anchor_bp"]) / 1e3,
            int(r_hcc2["dominant_monomer_bp"]) / 1e3,
            True,
            "6.5 kb",
        ),
        (
            "COLO320HSR\nMYC · AA ecDNA",
            int(r_colo["homologous_anchor_bp"]) / 1e3,
            int(r_colo["dominant_monomer_bp"]) / 1e3,
            False,
            "372 kb – 1.16 Mb",
        ),
        (
            "GBM39HSR\nEGFR · CoRAL",
            int(r_gbm["homologous_anchor_bp"]) / 1e3,
            int(r_gbm["dominant_monomer_bp"]) / 1e3,
            False,
            "525 kb – 1.26 Mb",
        ),
        (
            "PC3HSR\nMYC · CoRAL",
            int(r_pc3["homologous_anchor_bp"]) / 1e3,
            int(r_pc3["dominant_monomer_bp"]) / 1e3,
            False,
            "570 kb – 3.13 Mb",
        ),
    ]
    # Vertical coordinates with clear group gap between controls (bottom 2) and FISH HSRs (top 3)
    ys = [0.0, 1.0, 2.55, 3.55, 4.55]

    axR.set_xscale("log")
    axR.set_xlim(3.0, 130000.0)
    axR.set_ylim(-0.68, 5.45)
    lx.axis(axR, grid="x", baseline=True)
    axR.spines["bottom"].set_bounds(3.0, 10000.0)

    # Reference thresholds: 20 kb HiFi and 100 kb UL-ONT
    axR.axvline(20.0, color=T.muted, linewidth=lx.px(2.2), linestyle=(0, (3, 4)), zorder=2)
    axR.axvline(100.0, color=c_coral, linewidth=lx.px(2.8), linestyle=(0, (6, 4)), zorder=2)
    axR.text(17.0, 5.20, "20 kb", color=T.muted, fontsize=lx.px(22), ha="right", va="center")
    axR.text(122.0, 5.20, "100 kb UL-ONT", color=T.text, fontsize=lx.px(22), fontweight=500, ha="left", va="center")

    # Group separator between positive controls and FISH HSR lines (strictly right of 100 kb line)
    axR.axhline(1.78, color=T.faint, linewidth=lx.px(1.8), zorder=1)
    axR.text(135.0, 1.48, "Short controls (resolved ≥20 kb)", color=T.muted,
             fontsize=lx.px(22), ha="left", va="top")
    axR.text(135.0, 2.02, "FISH HSRs called ecDNA (0/3 ≤100 kb)", color=T.muted,
             fontsize=lx.px(22), ha="left", va="bottom")

    for yv, (lbl, anc_kb, mon_kb, is_ctrl, val_txt) in zip(ys, rows_b):
        if is_ctrl:
            axR.scatter([mon_kb], [yv], s=lx.area(22), marker="D", color=c_ink,
                        edgecolors=T.ground, linewidths=lx.px(3), zorder=5)
            lx.label(axR, mon_kb, yv, val_txt, dx=16, dy=0, color=c_ink, weight=500, size=22)
        else:
            # Connecting span line from mapped anchor to ectopic monomer
            axR.plot([anc_kb, mon_kb], [yv, yv], color=T.ink_dim, linewidth=lx.px(4.5), zorder=3)
            axR.scatter([anc_kb], [yv], s=lx.area(22), marker="o", color=c_teal,
                        edgecolors=T.ground, linewidths=lx.px(3), zorder=5)
            axR.scatter([mon_kb], [yv], s=lx.area(22), marker="s", color=c_blue,
                        edgecolors=T.ground, linewidths=lx.px(3), zorder=5)
            lx.label(axR, mon_kb, yv, val_txt, dx=14, dy=0, color=T.text, weight=500, size=22)

    axR.set_yticks(ys)
    axR.set_yticklabels([r[0] for r in rows_b], fontsize=lx.px(22), color=T.text)
    axR.set_xticks([10.0, 100.0, 1000.0, 10000.0])
    axR.set_xticklabels(["10 kb", "100 kb", "1 Mb", "10 Mb"], fontsize=lx.px(22))
    axR.minorticks_off()
    axR.set_xlabel("Molecule span (log10 scale)", fontsize=lx.px(22), color=T.muted, labelpad=lx.px(10))

    # One-row legend above Panel B
    leg_handles = [
        Line2D([0], [0], marker="o", linestyle="None", markersize=lx.px(14),
               markerfacecolor=c_teal, markeredgecolor=T.ground, label="Mapped anchor"),
        Line2D([0], [0], marker="s", linestyle="None", markersize=lx.px(14),
               markerfacecolor=c_blue, markeredgecolor=T.ground, label="Ectopic monomer"),
        Line2D([0], [0], marker="D", linestyle="None", markersize=lx.px(14),
               markerfacecolor=c_ink, markeredgecolor=T.ground, label="Short control"),
    ]
    axR.legend(
        handles=leg_handles,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncols=3,
        fontsize=lx.px(22),
        handletextpad=0.3,
        columnspacing=0.9,
        frameon=False,
    )

    out_stem = HERE / "ecdna-hsr-amplicon-ties-hero"
    written = lx.save(
        fig,
        out_stem,
        title=HERO_TITLE,
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[BENCH_CSV],
        strict=True,
    )
    plt.close(fig)
    return written


def render_triage(bench: list[dict], curves: list[dict], det_assay: list[dict], noisy_assay: list[dict]) -> dict:
    lx.use("plate", strict_fonts=True)
    T = lx.T

    # Recompute exact unique-graph counts from amplicon_audit_benchmark.csv
    uniq = {}
    for r in bench:
        uniq.setdefault((r["project"], r["sample"], r["amplicon"]), []).append(r)
    assert len(uniq) == 103
    n_acyclic = sum(1 for grp in uniq.values() if grp[0]["graph_topology_class"] == "strictly_acyclic_simple_paths")
    n_foldback = sum(1 for grp in uniq.values() if grp[0]["graph_topology_class"] == "foldback_opposite_orient_only")
    n_openloop = sum(1 for grp in uniq.values() if grp[0]["graph_topology_class"] == "embedded_same_orient_loop_in_open_path")
    n_cyc_ec = sum(
        1 for grp in uniq.values()
        if grp[0]["graph_topology_class"] == "explicit_closed_cycle"
        and any(r["amplicon_classifier_call"] == "ecDNA" for r in grp)
    )
    n_cyc_nonec = sum(
        1 for grp in uniq.values()
        if grp[0]["graph_topology_class"] == "explicit_closed_cycle"
        and not any(r["amplicon_classifier_call"] == "ecDNA" for r in grp)
    )
    assert (n_acyclic, n_foldback, n_openloop, n_cyc_nonec, n_cyc_ec) == (51, 11, 7, 12, 22)

    ec_curves = [r for r in curves if r["denominator_cohort"] == "cyclic_ecDNA_called_22"]
    all_curves = [r for r in curves if r["denominator_cohort"] == "all_unique_cyclic_GRCh38_34"]
    assert len(ec_curves) == 8 and len(all_curves) == 8

    det_map = {r["scenario"]: r for r in det_assay}
    noisy_map = {r["scenario"]: r for r in noisy_assay}

    fig, axes = lx.figure(
        headline="Long reads clear 0 of 22 cyclic ecDNA ties;\nFISH and PFGE clear every locus.",
        deck="103 unique GRCh38 amplicon graphs (24 cell lines) · resolution curves and reflex assay triage",
        source="Wu et al. (2019), Zhu et al. (2024) · AmpliconRepository GRCh38 · CC BY 4.0",
        size="square",
        nrows=3,
        ncols=1,
    )
    fig.set_layout_engine(None)
    axA, axB, axC = axes

    # Generous, balanced vertical rhythm inside 1600x1600 canvas (shared 72px left edge = 0.045)
    # Deck ends around y=0.848; footer rule is at 84/1600 = 0.0525
    axA.set_position([0.045, 0.708, 0.910, 0.092])
    axB.set_position([0.195, 0.398, 0.760, 0.245])
    axC.set_position([0.270, 0.112, 0.685, 0.165])

    c_teal = T.series[0]    # #2fb5a3
    c_coral = T.series[1]   # #e8704f
    c_blue = T.series[2]    # #5b9bee
    c_ochre = T.series[3]   # #c58a12
    c_ink = T.ink           # #fefdd0

    # ------------------------------------------------------------------
    # PANEL A: 103 Unique GRCh38 Amplicon Graphs (proportional bar)
    # ------------------------------------------------------------------
    axA.set_xlim(0, 103)
    axA.set_ylim(-1.05, 1.35)
    axA.axis("off")
    axA.set_title(
        "A  Full cohort audit: 103 unique GRCh38 amplicon graphs (107 features)",
        loc="left",
        pad=lx.px(12),
        fontsize=lx.px(26),
        fontweight=600,
        color=T.text,
    )

    segs_a = [
        (n_acyclic, T.context, None, "51 acyclic excluded\n(49.5%)", "above"),
        (n_foldback, T.axis, "///", "11 foldback linear\n(10.7%)", "below"),
        (n_openloop, c_ochre, None, "7 open-path loops\n(6.8%)", "above"),
        (n_cyc_nonec, c_blue, None, "12 cyclic non-ecDNA\n(2 resolve ≥20 kb)", "below"),
        (n_cyc_ec, c_coral, None, "22 cyclic ecDNA\n(0/22 ≤100 kb)", "above"),
    ]
    left_x = 0.0
    for count, col, hatch, txt, pos in segs_a:
        bar = axA.barh(
            [0.10], [count], left=left_x, height=0.52, color=col,
            edgecolor=T.ground, linewidth=lx.px(4), hatch=hatch, zorder=2,
        )
        cx = left_x + count / 2.0
        if pos == "above":
            # Leader for narrow 7-graph open-path loop segment
            if count == 7:
                axA.plot([cx, cx], [0.38, 0.56], color=T.muted, linewidth=lx.px(2))
                axA.text(cx, 0.62, txt, color=T.text, fontsize=lx.px(22), ha="center", va="bottom", linespacing=1.10)
            else:
                axA.text(cx, 0.52, txt, color=T.text if count == 22 else T.muted,
                         fontweight=500 if count == 22 else 400,
                         fontsize=lx.px(22), ha="center", va="bottom", linespacing=1.10)
        else:
            if count == 11:
                tx = cx - 4.0
                axA.plot([cx, tx], [-0.18, -0.40], color=T.muted, linewidth=lx.px(2))
                axA.text(tx, -0.44, txt, color=T.muted, fontsize=lx.px(22), ha="center", va="top", linespacing=1.10)
            else:
                tx = cx + 2.5
                axA.plot([cx, tx], [-0.18, -0.40], color=T.muted, linewidth=lx.px(2))
                axA.text(tx, -0.44, txt, color=T.text, fontsize=lx.px(22), ha="center", va="top", linespacing=1.10)
        left_x += count

    # ------------------------------------------------------------------
    # PANEL B: Cumulative Resolution Curves (n = 22 ecDNA; n = 34 cyclic note)
    # ------------------------------------------------------------------
    short_labels = [
        "150 bp WGS",
        "20 kb HiFi",
        "50 kb ONT",
        "100 kb UL-ONT",
        "500 kb optical",
        "1.5 Mb optical",
        "4.0 Mb optical",
        "FISH / PFGE",
    ]
    bar_cols = [c_coral, c_coral, c_coral, c_coral, c_ochre, c_blue, c_blue, c_teal]
    ect_vals = [int(r["resolved_ectopic_monomer"]) for r in ec_curves]
    hom_vals = [int(r["resolved_homologous_mapped"]) for r in ec_curves]
    all_hom = [int(r["resolved_homologous_mapped"]) for r in all_curves]
    assert ect_vals == [0, 0, 0, 0, 3, 12, 18, 22]
    assert hom_vals == [0, 0, 0, 0, 7, 22, 22, 22]
    assert all_hom[:4] == [0, 2, 2, 2]

    yb = np.arange(len(short_labels))[::-1]
    axB.set_xlim(0, 37.5)
    axB.set_ylim(-0.65, len(short_labels) - 0.35)
    lx.axis(axB, grid="x", baseline=True)
    axB.spines["bottom"].set_bounds(0, 22)

    # Align Panel B title cleanly with the shared 72px left margin
    fig.text(
        0.045, 0.656,
        "B  Cyclic ecDNA ties resolved by assay span (n = 22 ecDNA calls)",
        ha="left", va="bottom", fontsize=lx.px(26), fontweight=600, color=T.text,
    )

    for idx, (lbl, col, ect, hom, tot_all) in enumerate(zip(short_labels, bar_cols, ect_vals, hom_vals, all_hom)):
        yi = yb[idx]
        if ect > 0:
            axB.barh(yi, ect, height=0.56, color=col, zorder=2)
        else:
            # Explicit zero tick stub so 0 is visible without pretending > 0
            axB.plot([0, 0], [yi - 0.28, yi + 0.28], color=c_coral, linewidth=lx.px(5), zorder=3)

        if hom > ect:
            axB.plot([ect, hom], [yi, yi], color=c_ink, linewidth=lx.px(3), linestyle=(0, (3, 3)), zorder=3)
            axB.scatter([hom], [yi], s=lx.area(18), marker="D", color=c_ink,
                        edgecolors=T.ground, linewidths=lx.px(2.5), zorder=4)

        if ect == 0 and hom == 0:
            if idx == 0:
                tag = "0 / 22 ecDNA  ·  0 / 34 all cyclic"
            elif idx == 1:
                tag = "0 / 22 ecDNA  ·  2 / 34 all cyclic (HCC827 amp2, amp3)"
            else:
                tag = "0 / 22 ecDNA  ·  2 / 34 all cyclic (5.9%)"
            axB.text(0.8, yi, tag, color=T.text if idx == 1 else T.muted,
                     fontweight=500 if idx == 1 else 400, fontsize=lx.px(22), va="center", ha="left")
        elif ect < 22:
            tag = f"{ect} ectopic  ·  {hom} mapped"
            axB.text(hom + 0.85, yi, tag, color=T.text, fontsize=lx.px(22), va="center", ha="left")
        else:
            axB.text(22.85, yi, "22 / 22 (100%)  ·  34 / 34 all cyclic",
                     color=c_ink, fontweight=500, fontsize=lx.px(22), va="center", ha="left")

    axB.set_yticks(yb)
    axB.set_yticklabels(short_labels, fontsize=lx.px(22), color=T.text)
    axB.set_xticks([0, 5, 10, 15, 22])
    axB.set_xticklabels(["0", "5", "10", "15", "22"], fontsize=lx.px(22))
    axB.set_xlabel(
        "Resolved cyclic ecDNA calls (bars: ectopic monomer · diamonds: mapped-host anchor)",
        fontsize=lx.px(22), color=T.muted, labelpad=lx.px(10),
    )

    # ------------------------------------------------------------------
    # PANEL C: Reflex Assay Triage (Deterministic vs. Noisy 95% <=1% error)
    # ------------------------------------------------------------------
    c_rows = [
        (
            "Sequencing-only menu\n(≤100 kb · 22 ties)",
            None,
            None,
            c_coral,
            "Unresolvable · 50.0% minimax error floor",
        ),
        (
            "Frozen biopsy / PDX\n(GBM39HSR · 525 kb)",
            int(det_map["frozen_biopsy_menu"]["minimum_relative_cost"]),
            int(noisy_map["frozen_biopsy_gbm39hsr_noisy_1pct"]["optimal_total_cost"]),
            c_blue,
            "CRISPR-CATCH PFGE: 8 (1×) → 24 (3×, 0.725% err)",
        ),
        (
            "Viable cells / lines\n(22 cyclic ecDNA ties)",
            int(det_map["viable_cells_menu"]["minimum_relative_cost"]),
            int(noisy_map["viable_cells_noisy_1pct"]["optimal_total_cost"]),
            c_ink,
            "Metaphase FISH: 5 (1×) → 15 (3×, 0.725% err)",
        ),
        (
            "Positive control\n(HCC827 amp2 · 6.5 kb)",
            int(det_map["short_monomer_hcc827_positive_control"]["minimum_relative_cost"]),
            int(noisy_map["short_monomer_hcc827_noisy_1pct"]["optimal_total_cost"]),
            c_teal,
            "20 kb HiFi: 2 (1×) → 6 (3×, 0.725% err)",
        ),
    ]
    yc = np.arange(len(c_rows))
    axC.set_xlim(-1.0, 54.0)
    axC.set_ylim(-0.65, 3.65)
    lx.axis(axC, grid="x", baseline=True)
    axC.spines["bottom"].set_bounds(0, 25)

    fig.text(
        0.045, 0.312,
        "C  Minimum-cost reflex routing (illustrative weights 1–10; 95% channels at ≤1% error)",
        ha="left", va="bottom", fontsize=lx.px(26), fontweight=600, color=T.text,
    )

    for yi, (lbl, c_det, c_noisy, col, desc) in zip(yc, c_rows):
        if c_det is None:
            axC.plot([0.0], [yi], marker="X", markersize=lx.px(18), markerfacecolor=c_coral,
                     markeredgecolor=T.ground, markeredgewidth=lx.px(2), linestyle="", zorder=5)
            axC.text(2.2, yi, desc, color=T.text, fontweight=500, fontsize=lx.px(22), va="center", ha="left")
        else:
            axC.plot([c_det, c_noisy], [yi, yi], color=T.ink_dim, linewidth=lx.px(4.5), zorder=3)
            axC.scatter([c_det], [yi], s=lx.area(20), marker="o", color=col,
                        edgecolors=T.ground, linewidths=lx.px(3), zorder=5)
            axC.scatter([c_noisy], [yi], s=lx.area(22), marker="D", color=col,
                        edgecolors=T.ground, linewidths=lx.px(3), zorder=5)
            axC.text(c_noisy + 1.5, yi, desc, color=T.text, fontweight=500 if col == c_ink else 400,
                     fontsize=lx.px(22), va="center", ha="left")

    axC.set_yticks(yc)
    axC.set_yticklabels([r[0] for r in c_rows], fontsize=lx.px(22), color=T.text)
    axC.set_xticks([0, 5, 10, 15, 20, 25])
    axC.set_xticklabels(["0", "5", "10", "15", "20", "25"], fontsize=lx.px(22))
    axC.set_xlabel("Total relative cost (illustrative weights; 0 draws on non-separating sequencing)",
                   fontsize=lx.px(22), color=T.muted, labelpad=lx.px(10))

    leg_c = [
        Line2D([0], [0], marker="o", linestyle="None", markersize=lx.px(14),
               markerfacecolor=c_ink, markeredgecolor=T.ground, label="Deterministic (1×)"),
        Line2D([0], [0], marker="D", linestyle="None", markersize=lx.px(14),
               markerfacecolor=c_ink, markeredgecolor=T.ground, label="Noisy 95%, ≤1% risk (3×)"),
        Line2D([0], [0], marker="X", linestyle="None", markersize=lx.px(15),
               markerfacecolor=c_coral, markeredgecolor="none", label="Unresolvable (50% floor)"),
    ]
    axC.legend(
        handles=leg_c,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.03),
        ncols=3,
        fontsize=lx.px(22),
        handletextpad=0.3,
        columnspacing=1.0,
        frameon=False,
    )

    out_stem = HERE / "ecdna-hsr-amplicon-ties-triage"
    written = lx.save(
        fig,
        out_stem,
        title=TRIAGE_TITLE,
        alt=TRIAGE_ALT,
        caption=TRIAGE_CAPTION,
        inputs=[BENCH_CSV, CURVES_CSV, DET_ASSAY_CSV, NOISY_ASSAY_CSV],
        strict=True,
    )
    plt.close(fig)
    return written


def main() -> None:
    bench, curves, det_assay, noisy_assay = load_tables()
    h = render_hero(bench)
    t = render_triage(bench, curves, det_assay, noisy_assay)
    print("HERO WRITTEN:", h["png"].name, h["svg"].name)
    print("TRIAGE WRITTEN:", t["png"].name, t["svg"].name)


if __name__ == "__main__":
    main()
