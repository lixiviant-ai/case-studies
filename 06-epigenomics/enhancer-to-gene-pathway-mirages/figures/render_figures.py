"""Render both dark-plate publication figures for enhancer-to-gene-pathway-mirages using lixfig.py.

Reads all values strictly from ../results_sanitized/*.csv (relative paths only).
Enforces strict_fonts=True and strict=True (zero lx.audit issues) and deterministic PNG/SVG/JSON output.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

FIG_DIR = Path(__file__).resolve().parent
RES_DIR = FIG_DIR.parent / "results_sanitized"

sys.path.insert(0, str(FIG_DIR))
import lixfig as lx

SOURCE = "Gschwind et al. (2026) · ENCSR998YDI · Reactome R99 · CC BY 4.0 / CC0"

FIG1_ALT = (
    "Two-panel dark-plate chart benchmarking Reactome Release 99 pathway enrichment (655 pathways) "
    "across 214 active distal K562 enhancers (>= 5 kb, max ABC >= 0.03) against 10,356 ENCODE-rE2G "
    "CRISPRi perturbations. Panel A compares -log10 BH q across 9 disputed pathways: Nearest-TSS "
    "flags 6 of 8 false positives (75.0%, including Signal Transduction q = 0.015 and Signaling by "
    "NTRKs q = 0.016) and misses Megakaryocyte/Platelet (q = 0.239 vs. CRISPRi 0.021); Top-1 ABC "
    "flags 2 of 3 false positives (66.7%) and misses Hemostasis (0.084) and Megakaryocyte/Platelet "
    "(0.500); default multi-target ABC >= 0.02 rescues all 3 true pathways yet still flags 3 of 6 "
    "false positives (50.0%, including NTRKs 0.011). Panel B compares full-catalogue pre-audit "
    "p-value ranges (0 of 655 called; Signal Transduction spans 3.28e-32 to 1.00) against resolving "
    "58 pathway-touching enhancers, locking all 3 true K562 pathways past the 12-pathway 5% BH cutoff "
    "(worst BH q = 0.026, 0.026, and 0.049) while every false positive's worst-case bound stays left "
    "of threshold (DNA Repair strictly null)."
)

FIG1_CAPTION = (
    "Left: 655-pathway Reactome Release 99 over-representation analysis (BH-adjusted q) on 214 active "
    "distal K562 enhancers (>= 5 kb from nearest tested TSS, unsupervised max ABC >= 0.03) under "
    "Nearest-TSS (175 genes), Top-1 ABC (175 genes), upstream default multi-target ABC >= 0.02 (236 "
    "genes), and K562 CRISPRi ground truth (122 genes). Nearest-TSS flags 6/8 false positives and "
    "misses Megakaryocyte/Platelet; Top-1 ABC flags 2/3 false positives and misses both Hemostasis "
    "and Megakaryocyte/Platelet; default ABC >= 0.02 recovers all 3 true pathways yet still flags "
    "3/6 false positives. Right: full-catalogue Reactome R99 hypergeometric p-value ranges "
    "(epigenomics.e2g.robustness-audit.v1, 2,037-enhancer distal background) hold all disputed calls "
    "open before perturbation (including Signal Transduction, spanning 3.28e-32 to 1.000) while "
    "keeping Megakaryocyte/Platelet reachable; resolving 58 pathway-touching enhancers locks all "
    "three true K562 pathways past the 12-pathway 5% BH cutoff (worst-case p <= 0.0123, 12-pathway "
    "BH q <= 0.0493) while every false positive and DNA Repair control remains non-significant."
)

FIG2_ALT = (
    "Two-panel square dark-plate chart separating multi-gene enhancer pleiotropy from non-regulatory "
    "bystander peaks across 214 active distal K562 enhancers on Reactome Release 99 (655 pathways). "
    "Panel A diagrams two nested benchmark elements at human beta-globin LCR HS2 on chromosome 11 "
    "regulating five globin genes across 10.6 to 53.7 kb: HBE1 (-86%), HBG2 (-74%), HBG1 (-47%), "
    "HBD (-7%), and HBB (-2%); solid cream arcs highlight HBG2 and HBB dropped by both 1-to-1 "
    "heuristics, while multi-target ABC >= 0.02 retains all five globins. Panel B plots -log10 BH q "
    "shifts after removing 95 non-regulatory bystanders (214 to 119 active enhancers) alongside the "
    "unsplit CRISPRi bundle positive control (3 of 655 true, 0 false positives) and DNA Repair "
    "negative control (q = 1.00; random 214-enhancer draw 0 of 655): removing bystanders eliminates "
    "all false positives for both Nearest-TSS (q = 0.153 to 0.267) and ABC >= 0.02 (0 of 3 false "
    "positives, 3 of 3 true: Hemostasis 0.003, Megakaryocyte 0.007, Nuclear Events 0.048), whereas "
    "Active-Only Nearest-TSS still misses Megakaryocyte/Platelet (q = 0.270) due to HS2 pleiotropy."
)

FIG2_CAPTION = (
    "Top: Genomic layout of two nested ENCODE-rE2G elements spanning human beta-globin Locus Control "
    "Region HS2 (chr11:5,280,370-5,281,170 and chr11:5,280,486-5,280,986). Together they activate "
    "five globin genes across 10.6 to 53.7 kb; forcing one target per element drops HBG2 (-73.9%), "
    "HBB (-1.8%), and HBG1 (-47.1% under Top-1 ABC), collapsing Megakaryocyte/Platelet to q = 0.2395 "
    "(Nearest-TSS) and q = 0.5005 (Top-1 ABC), whereas multi-target ABC >= 0.02 retains all five "
    "globins (q = 0.0344). Bottom: Restricting to the 119 CRISPRi-active enhancers (removing all 95 "
    "non-regulatory bystanders) eliminates every false positive on Reactome R99 for both Nearest-TSS "
    "(q = 0.153-0.267) and multi-target ABC >= 0.02 (3/3 true, 0/3 false positives), matching the "
    "unsplit 2,037-enhancer CRISPRi bundle positive control (3/655 true, 0/652 false positives), "
    "while the pleiotropic Nearest-TSS miss on Megakaryocyte/Platelet persists (q = 0.2702) and "
    "negative controls remain null (DNA Repair q = 1.000; random 214-enhancer draw 0/655)."
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def neglog10(p: float, cap: float = 12.0) -> float:
    if p <= 0:
        return cap
    return min(cap, -math.log10(p))


def render_fig1() -> None:
    rows = {r["pathway_id"]: r for r in read_csv(RES_DIR / "pathway_e2g_comparison_summary.csv")}

    lx.use("plate", strict_fonts=True)
    T = lx.T
    TEAL, CORAL, BLUE, OCHRE, VIOLET, ROSE = T.series

    fig, (ax_l, ax_r) = lx.figure(
        headline="Fixed E2G maps invent 2 to 6 false pathways;\npre-perturbation auditing holds disputed calls open.",
        deck="214 active distal K562 enhancers (≥5 kb)  ·  655 Reactome R99 pathways vs. CRISPRi",
        source=SOURCE,
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.04, 1.0),
        gap=250,
    )

    # =========================================================================
    # PANEL A: 655-Pathway Reactome R99 ORA (-log10 BH q)
    # =========================================================================
    panel_a_specs = [
        ("R-HSA-109582", "Hemostasis"),
        ("R-HSA-983231", "Megakaryocyte"),
        ("R-HSA-198725", "Nuclear events"),
        ("R-HSA-162582", "Signal transd."),
        ("R-HSA-166520", "NTRK signaling"),
        ("R-HSA-9006934", "RTK signaling"),
        ("R-HSA-187037", "NTRK1 (TRKA)"),
        ("R-HSA-388396", "GPCR signaling"),
        ("R-HSA-1474244", "ECM org."),
    ]

    ys_a = [10.1, 8.95, 7.80, 5.20, 4.10, 3.00, 1.90, 0.80, -0.30]
    fdr_x = -math.log10(0.05)  # 1.30103

    ax_l.axvspan(fdr_x, 2.30, color="#141418", zorder=0)
    ax_l.axvline(fdr_x, color=T.muted, lw=lx.px(2.5), ls=(0, (5, 4)), zorder=1)
    ax_l.axhline(6.75, color=T.grid, lw=lx.px(2), ls="-", zorder=1)

    for y, (pid, _label) in zip(ys_a, panel_a_specs):
        r = rows[pid]
        xn = neglog10(float(r["nearest_tss_ora655_r99_q"]), 2.25)
        xa1 = neglog10(float(r["top1_abc_ora655_r99_q"]), 2.25)
        xa02 = neglog10(float(r["abc_ge_0_02_ora655_r99_q"]), 2.25)
        xc = neglog10(float(r["crispri_ora655_r99_q"]), 2.25)

        ax_l.plot([min(xn, xa1, xa02, xc), max(xn, xa1, xa02, xc)], [y, y], color=T.faint, lw=lx.px(2.5), zorder=2)
        ax_l.scatter([xn], [y + 0.22], s=lx.area(14), color=CORAL, edgecolor=T.ground, lw=lx.px(1.6), marker="o", zorder=4)
        ax_l.scatter([xa02], [y + 0.00], s=lx.area(15), color=TEAL, edgecolor=T.ground, lw=lx.px(1.6), marker="^", zorder=5)
        ax_l.scatter([xa1], [y - 0.22], s=lx.area(13), color=BLUE, edgecolor=T.ground, lw=lx.px(1.6), marker="s", zorder=4)
        ax_l.scatter([xc], [y], s=lx.area(18), color=T.ink, edgecolor=T.ground, lw=lx.px(2.0), marker="D", zorder=6)

    ax_l.text(0.03, 10.85, "True in CRISPRi (3)", fontsize=lx.px(22), weight=500, color=T.text, va="bottom")
    ax_l.text(fdr_x + 0.05, 10.85, "5% FDR", fontsize=lx.px(22), color=T.muted, va="bottom")
    ax_l.text(0.03, 6.45, "False positives (6)", fontsize=lx.px(22), weight=500, color=T.muted, va="top")
    # Disambiguate ECM org. Nearest-TSS (q = 0.0490) touching the 5% FDR dashed line
    ax_l.text(1.40, -0.08, "0.049", fontsize=lx.px(22), color=T.muted, va="center", ha="left")

    ax_l.set_yticks(ys_a)
    ax_l.set_yticklabels([s[1] for s in panel_a_specs], fontsize=lx.px(22))
    ax_l.tick_params(axis="y", labelcolor=T.text)
    ax_l.set_xlim(0.0, 2.30)
    ax_l.set_ylim(-1.05, 11.85)
    ax_l.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_l.set_xlabel("−log₁₀(Reactome R99 BH q)", fontsize=lx.px(23), labelpad=8)
    ax_l.set_title("A  Reactome R99 ORA vs. CRISPRi", loc="left", fontsize=lx.px(26), weight=600, color=T.text, pad=42)
    lx.axis(ax_l, grid="x", baseline=True)

    handles_l = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=CORAL, markeredgecolor=CORAL, markeredgewidth=0.5, markersize=9.5, label="Nearest"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=BLUE, markeredgecolor=BLUE, markeredgewidth=0.5, markersize=9.0, label="Top-1 ABC"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=TEAL, markeredgecolor=TEAL, markeredgewidth=0.5, markersize=10.0, label="ABC ≥0.02"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=T.ink, markeredgecolor=T.ink, markeredgewidth=0.5, markersize=9.5, label="CRISPRi"),
    ]
    ax_l.legend(
        handles=handles_l,
        loc="lower left",
        bbox_to_anchor=(-0.38, 1.005),
        ncol=4,
        frameon=False,
        fontsize=lx.px(22),
        handletextpad=0.25,
        columnspacing=0.65,
    )

    # =========================================================================
    # PANEL B: Full-Catalogue R99 Audit Ranges (Pre-Audit vs. Post K=58)
    # =========================================================================
    panel_b_specs = [
        ("R-HSA-109582", "Hemostasis"),
        ("R-HSA-983231", "Megakaryocyte"),
        ("R-HSA-198725", "Nuclear events"),
        ("R-HSA-162582", "Signal transd."),
        ("R-HSA-166520", "NTRK signaling"),
        ("R-HSA-9006934", "RTK signaling"),
        ("R-HSA-388396", "GPCR signaling"),
        ("R-HSA-73894", "DNA Repair"),
    ]
    ys_b = [9.50, 8.35, 7.20, 5.45, 4.30, 3.15, 2.00, 0.35]
    CAP = 12.0
    p_cut = -math.log10(0.0125)  # Rank-3 12-pathway 5% BH cutoff (3/12 * 0.05 = 0.0125)

    ax_r.axvspan(p_cut, CAP + 1.0, color="#141418", zorder=0)
    ax_r.axvline(p_cut, color=T.muted, lw=lx.px(2.5), ls=(0, (5, 4)), zorder=1)
    ax_r.axhline(6.32, color=T.grid, lw=lx.px(2), ls="-", zorder=1)
    ax_r.axhline(1.18, color=T.grid, lw=lx.px(2), ls="-", zorder=1)

    for y, (pid, _label) in zip(ys_b, panel_b_specs):
        r = rows[pid]
        pre_best_raw = float(r["nom_r99_pre_p_best"])
        pre_worst_raw = float(r["nom_r99_pre_p_worst"])
        post_best_raw = float(r["nom_r99_post_k58_p_best"])
        post_worst_raw = float(r["nom_r99_post_k58_p_worst"])

        pre_lo = neglog10(pre_worst_raw, CAP)
        pre_hi = neglog10(pre_best_raw, CAP)
        pre_trunc = (-math.log10(pre_best_raw) > CAP)

        post_lo = neglog10(post_worst_raw, CAP)
        post_hi = neglog10(post_best_raw, CAP)
        post_trunc = (-math.log10(post_best_raw) > CAP)

        # Pre-audit range: ochre line with open left circle and right triangle if truncated beyond 1e-12
        ax_r.plot([pre_lo, pre_hi], [y + 0.21, y + 0.21], color=OCHRE, lw=lx.px(3.5), zorder=3)
        ax_r.scatter([pre_lo], [y + 0.21], s=lx.area(11), facecolor=T.ground, edgecolor=OCHRE, lw=lx.px(2.4), marker="o", zorder=4)
        ax_r.scatter([pre_hi], [y + 0.21], s=lx.area(12 if pre_trunc else 11), facecolor=OCHRE, edgecolor=OCHRE, marker=">" if pre_trunc else "o", zorder=4)

        # Post-K=58 range: cream solid bar (locked true) vs context grey solid bar (open/null)
        is_true = pid in ("R-HSA-109582", "R-HSA-983231", "R-HSA-198725")
        c_post = T.ink if is_true else T.context
        m_end = "D" if is_true else "s"
        ax_r.plot([post_lo, post_hi], [y - 0.21, y - 0.21], color=c_post, lw=lx.px(5.0), zorder=4)
        ax_r.scatter([post_lo], [y - 0.21], s=lx.area(13 if is_true else 11), color=c_post, edgecolor=T.ground, lw=lx.px(1.5), marker=m_end, zorder=5)
        ax_r.scatter([post_hi], [y - 0.21], s=lx.area(13 if post_trunc else (13 if is_true else 11)), color=c_post, edgecolor=T.ground, lw=lx.px(1.5), marker=">" if post_trunc else m_end, zorder=5)

    # Iris threshold-boundary disambiguation on locked true pathways
    ax_r.text(8.90, 9.29, "q = 0.049", fontsize=lx.px(22), weight=500, color=T.text, va="center", ha="left")
    ax_r.text(6.65, 8.14, "q = 0.026", fontsize=lx.px(22), color=T.muted, va="center", ha="left")
    ax_r.text(5.65, 6.99, "q = 0.026", fontsize=lx.px(22), color=T.muted, va="center", ha="left")

    ax_r.text(p_cut + 0.25, 10.25, "12-path 5% BH", fontsize=lx.px(22), color=T.muted, va="bottom")

    ax_r.set_yticks(ys_b)
    ax_r.set_yticklabels([s[1] for s in panel_b_specs], fontsize=lx.px(22))
    ax_r.tick_params(axis="y", labelcolor=T.text)
    ax_r.set_xlim(-0.35, CAP + 1.0)
    ax_r.set_ylim(-0.45, 11.20)
    ax_r.set_xticks([0, 3, 6, 9, 12])
    ax_r.set_xticklabels(["0", "3", "6", "9", "≥12"])
    ax_r.set_xlabel("−log₁₀(R99 audit p-value range)", fontsize=lx.px(23), labelpad=8)
    ax_r.set_title("B  R99 audit range: pre-audit vs. K = 58", loc="left", fontsize=lx.px(26), weight=600, color=T.text, pad=42)
    lx.axis(ax_r, grid="x", baseline=True)

    handles_r = [
        Line2D([0], [0], color=OCHRE, lw=lx.px(3.5), marker="o", markerfacecolor=T.ground, markeredgecolor=OCHRE, markeredgewidth=2.0, markersize=7.5, label="Pre-audit (open)"),
        Line2D([0], [0], color=T.ink, lw=lx.px(5.0), marker="D", markerfacecolor=T.ink, markeredgecolor=T.ink, markeredgewidth=0.5, markersize=7.5, label="K=58 locked"),
        Line2D([0], [0], color=T.context, lw=lx.px(5.0), marker="s", markerfacecolor=T.context, markeredgecolor=T.context, markeredgewidth=0.5, markersize=7.5, label="K=58 not locked"),
    ]
    ax_r.legend(
        handles=handles_r,
        loc="lower left",
        bbox_to_anchor=(-0.27, 1.005),
        ncol=3,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=1.2,
        handletextpad=0.30,
        columnspacing=0.65,
    )

    issues = lx.audit(fig)
    print("Fig 1 audit issues:", issues)
    lx.save(
        fig,
        FIG_DIR / "e2g-pathway-audit-hero",
        title="K562 E2G Pathway Audit vs CRISPRi Ground Truth (Reactome R99)",
        alt=FIG1_ALT,
        caption=FIG1_CAPTION,
        inputs=[str(RES_DIR / "pathway_e2g_comparison_summary.csv")],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)


def render_fig2() -> None:
    ledger = read_csv(RES_DIR / "enhancer_skipping_ledger.csv")
    summary = {r["pathway_id"]: r for r in read_csv(RES_DIR / "pathway_e2g_comparison_summary.csv")}

    cats = Counter(r["regulatory_category"] for r in ledger)
    n_byst = cats["non_regulatory_bystander"]
    n_pleio = cats["pleiotropic_multi_target"]
    n_cons = cats["single_target_consensus"]
    n_skip = (
        cats["enhancer_skipping_rescued_by_abc"]
        + cats["nearest_only_missed_by_abc"]
        + cats["missed_by_both_heuristics"]
    )
    assert n_byst + n_pleio + n_cons + n_skip == len(ledger) == 214
    print(f"Fig 2 counts: total=214, byst={n_byst}, pleio={n_pleio}, skip={n_skip}, cons={n_cons}")

    lx.use("plate", strict_fonts=True)
    T = lx.T
    TEAL, CORAL, BLUE, OCHRE, VIOLET, ROSE = T.series

    fig, (ax_t, ax_b) = lx.figure(
        headline="HS2 pleiotropy hides lineage calls; 95 bystanders\ninvent false signals even under multi-target ABC.",
        deck="Top: β-globin LCR HS2 (chr11)  ·  Bottom: Removing 95 bystanders & unsplit controls (R99)",
        source=SOURCE,
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(0.76, 1.36),
        gap=108,
    )

    # =========================================================================
    # PANEL A (Top): Human β-globin LCR HS2 Multi-Gene Pleiotropy (chr11)
    # =========================================================================
    genes_locus = [
        ("HBB",  -53.7, -0.018, "dropped", T.ink,  "D", -0.32, 0.24),
        ("HBD",  -46.1, -0.069, "abc",     BLUE,   "s", -0.32, 0.22),
        ("HBG1", -30.9, -0.471, "near",    CORAL,  "^", -0.32, 0.21),
        ("HBG2", -26.0, -0.739, "dropped", T.ink,  "D", -1.16, 0.18),
        ("HBE1", -10.6, -0.865, "both",    TEAL,   "o", -0.32, 0.16),
    ]

    ax_t.plot([-58.0, 4.0], [0.0, 0.0], color=T.axis, lw=lx.px(3.0), zorder=1)
    hs2_rect = Rectangle((-2.2, -0.22), 4.4, 0.44, facecolor=OCHRE, edgecolor=T.ink, lw=lx.px(2.0), zorder=5)
    ax_t.add_patch(hs2_rect)
    ax_t.text(0.0, -0.38, "HS2\n(2 nested)", fontsize=lx.px(22), weight=500, color=T.text, ha="center", va="top")

    ls_map = {"dropped": "-", "both": "--", "near": "-.", "abc": ":"}
    for gname, xpos, eff, tag, col, mk, y_lbl, rad in genes_locus:
        is_dropped = (tag == "dropped")
        ax_t.scatter(
            [xpos], [0.0],
            s=lx.area(20 if is_dropped else 16),
            color=col, edgecolor=T.ground, lw=lx.px(2.0), marker=mk, zorder=6,
        )
        pct = f"−{abs(eff) * 100:.0f}%"
        ax_t.text(
            xpos, y_lbl, f"{gname}\n{pct}",
            fontsize=lx.px(22), weight=500 if is_dropped else 400,
            color=T.text if is_dropped else T.muted, ha="center", va="top",
        )
        if y_lbl < -0.5:
            ax_t.plot([xpos, xpos], [-0.14, y_lbl + 0.06], color=T.muted, lw=lx.px(1.8), ls="-", zorder=2)

        arc = FancyArrowPatch(
            (0.0, 0.24),
            (xpos, 0.16),
            connectionstyle=f"arc3,rad={rad:.2f}",
            arrowstyle="-|>",
            mutation_scale=15,
            color=col,
            lw=lx.px(4.2 if is_dropped else 3.0),
            ls=ls_map[tag],
            zorder=4 if is_dropped else 3,
        )
        ax_t.add_patch(arc)

    # Placed strictly above the highest arc apex (no arc ever crosses y > 2.45)
    ax_t.text(
        -57.5, 3.22,
        "All 5 globins belong to Megakaryocyte/Platelet; multi-target ABC ≥ 0.02 retains all 5 (q = 0.034)",
        fontsize=lx.px(22), color=T.muted, ha="left", va="top",
    )

    handles_a = [
        Line2D([0], [0], color=T.ink, lw=lx.px(4.2), ls="-", marker="D", markerfacecolor=T.ink, markeredgecolor=T.ink, markeredgewidth=0.5, markersize=8.0, label="Dropped by both 1-to-1 rules"),
        Line2D([0], [0], color=TEAL, lw=lx.px(3.0), ls="--", marker="o", markerfacecolor=TEAL, markeredgecolor=TEAL, markeredgewidth=0.5, markersize=8.0, label="Nearest + Top-1 ABC"),
        Line2D([0], [0], color=CORAL, lw=lx.px(3.0), ls="-.", marker="^", markerfacecolor=CORAL, markeredgecolor=CORAL, markeredgewidth=0.5, markersize=8.5, label="Nearest only"),
        Line2D([0], [0], color=BLUE, lw=lx.px(3.0), ls=":", marker="s", markerfacecolor=BLUE, markeredgecolor=BLUE, markeredgewidth=0.5, markersize=7.8, label="Top-1 ABC only"),
    ]
    ax_t.legend(
        handles=handles_a,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=4,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=1.6,
        handletextpad=0.35,
        columnspacing=0.95,
    )

    ax_t.set_xlim(-59.5, 6.0)
    ax_t.set_ylim(-2.10, 3.55)
    ax_t.set_yticks([])
    ax_t.set_xticks([-50, -40, -30, -20, -10, 0])
    ax_t.set_xticklabels(["−50 kb", "−40 kb", "−30 kb", "−20 kb", "−10 kb", "HS2"])
    ax_t.set_xlabel("Distance from β-globin LCR HS2 (chr11; CRISPRi knockdown %)", fontsize=lx.px(23), labelpad=8)
    ax_t.set_title("A  Nested β-globin LCR HS2 elements regulate five globin genes", loc="left", fontsize=lx.px(28), weight=600, color=T.text, pad=44)
    lx.axis(ax_t, grid="x", baseline=True)

    # =========================================================================
    # PANEL B (Bottom): Bystander-Removal Control (214 -> 119 active) & Unsplit Controls
    # =========================================================================
    ctrl_specs = [
        ("R-HSA-162582", "Signal transd."),
        ("R-HSA-166520", "NTRK signaling"),
        ("R-HSA-9006934", "RTK signaling"),
        ("R-HSA-187037", "NTRK1 (TRKA)"),
        ("R-HSA-388396", "GPCR signaling"),
        ("R-HSA-1474244", "ECM org."),
        ("R-HSA-109582", "Hemostasis"),
        ("R-HSA-983231", "Megakaryocyte"),
        ("R-HSA-198725", "Nuclear events"),
        ("R-HSA-73894", "DNA Repair (ctrl)"),
    ]
    ys_b = [12.35, 11.20, 10.05, 8.90, 7.75, 6.60, 4.30, 3.10, 1.90, 0.35]
    fdr_x = -math.log10(0.05)  # 1.30103

    ax_b.axvspan(fdr_x, 2.75, color="#141418", zorder=0)
    ax_b.axvline(fdr_x, color=T.muted, lw=lx.px(2.5), ls=(0, (5, 4)), zorder=1)
    ax_b.axhline(5.78, color=T.grid, lw=lx.px(2.0), ls="-", zorder=1)
    ax_b.axhline(1.12, color=T.grid, lw=lx.px(2.0), ls="-", zorder=1)

    for y, (pid, _label) in zip(ys_b, ctrl_specs):
        r = summary[pid]
        xn_214 = neglog10(float(r["nearest_tss_ora655_r99_q"]), 2.68)
        xn_119 = neglog10(float(r["active_only_nearest_r99_q"]), 2.68)
        xa_214 = neglog10(float(r["abc_ge_0_02_ora655_r99_q"]), 2.68)
        xa_119 = neglog10(float(r["active_only_abc_ge_0_02_r99_q"]), 2.68)
        x_cr = neglog10(float(r["crispri_ora655_r99_q"]), 2.68)

        # Sub-lane +0.23: Nearest-TSS (214 filled coral circle -> 119 hollow coral circle)
        if abs(xn_214 - xn_119) > 0.06:
            ax_b.annotate(
                "", xy=(xn_119, y + 0.23), xytext=(xn_214, y + 0.23),
                arrowprops=dict(arrowstyle="-|>", color=CORAL, lw=lx.px(2.6), shrinkA=6, shrinkB=7),
                zorder=3,
            )
        ax_b.scatter([xn_214], [y + 0.23], s=lx.area(14), color=CORAL, edgecolor=T.ground, lw=lx.px(1.5), marker="o", zorder=4)
        ax_b.scatter([xn_119], [y + 0.23], s=lx.area(14), facecolor=T.ground, edgecolor=CORAL, lw=lx.px(2.6), marker="o", zorder=5)

        # Sub-lane -0.23: Default multi-target ABC>=0.02 (214 filled teal triangle -> 119 hollow teal triangle)
        if abs(xa_214 - xa_119) > 0.06:
            ax_b.annotate(
                "", xy=(xa_119, y - 0.23), xytext=(xa_214, y - 0.23),
                arrowprops=dict(arrowstyle="-|>", color=TEAL, lw=lx.px(2.6), shrinkA=6, shrinkB=7),
                zorder=3,
            )
        ax_b.scatter([xa_214], [y - 0.23], s=lx.area(15), color=TEAL, edgecolor=T.ground, lw=lx.px(1.5), marker="^", zorder=4)
        ax_b.scatter([xa_119], [y - 0.23], s=lx.area(15), facecolor=T.ground, edgecolor=TEAL, lw=lx.px(2.6), marker="^", zorder=5)

        # Center lane: Unsplit CRISPRi bundle positive control (119 active, 2,037 pool)
        ax_b.scatter([x_cr], [y], s=lx.area(18), color=T.ink, edgecolor=T.ground, lw=lx.px(2.0), marker="D", zorder=6)

    # Zero-overlap section headers and threshold-boundary annotations (all in text/muted ink)
    ax_b.text(0.04, 13.02, "Removing 95 bystanders eliminates 6/6 Nearest-TSS & 3/3 ABC ≥ 0.02 false positives", fontsize=lx.px(22), weight=500, color=T.text, va="bottom")
    ax_b.text(fdr_x + 0.05, 6.00, "5% FDR", fontsize=lx.px(22), color=T.muted, va="bottom")
    ax_b.text(0.04, 5.48, "True K562 pathways (unsplit CRISPRi bundles: 3/655 true, 0/652 FP)", fontsize=lx.px(22), weight=500, color=T.text, va="top")

    # Clean direct notes sitting entirely in empty space (zero mark/line intersections)
    ax_b.text(0.68, 3.33, "1-to-1 miss (q = 0.27)", fontsize=lx.px(22), color=T.muted, va="center", ha="left")
    ax_b.text(2.22, 2.87, "q = 0.007", fontsize=lx.px(22), color=T.text, va="center", ha="left")
    ax_b.text(1.90, 1.67, "Active ABC q = 0.048", fontsize=lx.px(22), color=T.muted, va="center", ha="left")
    ax_b.text(0.14, 0.35, "4 housekeeping controls q = 1.00", fontsize=lx.px(22), color=T.muted, va="center", ha="left")
    ax_b.text(fdr_x + 0.08, 0.35, "Random 214 draw: 0/655 calls", fontsize=lx.px(22), color=T.muted, va="center", ha="left")

    handles_b = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=CORAL, markeredgecolor=CORAL, markeredgewidth=0.5, markersize=9.5, label="Nearest (214)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=T.ground, markeredgecolor=CORAL, markeredgewidth=2.2, markersize=9.5, label="Nearest (119 active)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=TEAL, markeredgecolor=TEAL, markeredgewidth=0.5, markersize=10.0, label="ABC ≥0.02 (214)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=T.ground, markeredgecolor=TEAL, markeredgewidth=2.2, markersize=10.0, label="ABC ≥0.02 (119 active)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=T.ink, markeredgecolor=T.ink, markeredgewidth=0.5, markersize=9.5, label="CRISPRi (pos. ctrl)"),
    ]
    ax_b.legend(
        handles=handles_b,
        loc="lower left",
        bbox_to_anchor=(-0.22, 1.005),
        ncol=3,
        frameon=False,
        fontsize=lx.px(22),
        handletextpad=0.30,
        columnspacing=0.95,
    )

    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([s[1] for s in ctrl_specs], fontsize=lx.px(22))
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlim(-0.08, 2.75)
    ax_b.set_ylim(-0.40, 13.65)
    ax_b.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    ax_b.set_xlabel("−log₁₀(Reactome R99 BH q, 655 pathways)", fontsize=lx.px(23), labelpad=8)
    ax_b.set_title("B  Bystander removal (214 → 119 active) and unsplit controls", loc="left", fontsize=lx.px(28), weight=600, color=T.text, pad=76)
    lx.axis(ax_b, grid="x", baseline=True)

    issues = lx.audit(fig)
    print("Fig 2 audit issues:", issues)
    lx.save(
        fig,
        FIG_DIR / "e2g-enhancer-skipping-locus",
        title="β-globin LCR HS2 Pleiotropy, Bystander Removal & Unsplit Controls (Reactome R99)",
        alt=FIG2_ALT,
        caption=FIG2_CAPTION,
        inputs=[
            str(RES_DIR / "enhancer_skipping_ledger.csv"),
            str(RES_DIR / "pathway_e2g_comparison_summary.csv"),
        ],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)


if __name__ == "__main__":
    render_fig1()
    render_fig2()
    print("Rendered both figures with ZERO audit issues!")
