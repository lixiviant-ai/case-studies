#!/usr/bin/env python3
"""Deterministic dark-plate figure renderer for unaligned-quartet-splits.

Reads strictly from sanitized companion tables in ../results/ and ../verifier_inputs/.
Exports PNG + path-outlined SVG + JSON provenance manifests with lixfig strict audit.
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMP = HERE.parent
RESULTS = COMP / "results"
VINPUTS = COMP / "verifier_inputs"

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import lixfig as lx


HERO_ALT = (
    "Two-panel dark-plate figure summarizing aligner-driven quartet reversals across YGOB v7 "
    "single-copy yeast orthologs evaluated with IQ-TREE 3.1.4 (1,000 ultrafast bootstrap replicates). "
    "Left panel: on the same four unaligned DNA sequences of YKR045C (Smik, Skud, Suva, Lklu), "
    "ClustalW 2.1 backs the true synteny split S0 ({Smik, Skud} | {Suva, Lklu}) at 78% MFP, 90% HKY+G, "
    "93% GTR+G, and 100% JC; MUSCLE v5.3 backs false split S1 ({Smik, Suva} | {Skud, Lklu}) at 64% MFP, "
    "92% GTR+G, 94% HKY+G, and 97% JC; and MAFFT v7.526 backs false split S2 ({Smik, Lklu} | {Skud, Suva}) "
    "at 56% JC, 76% HKY+G, 79% GTR+G, and 82% MFP, while Lixiviant alignment-uniform testing returns "
    "zero false splits across all inputs. Right panel: horizontal bar chart of quartet and locus flip rates "
    "showing modern MUSCLE v5.3 versus MAFFT v7.526 flips 13 of 24 top quartets (54.2%) under HKY+G, "
    "12 of 24 (50.0%) under default MFP, and 10 of 24 (41.7%) under JC, alongside ClustalW 2.1 versus "
    "MUSCLE v5.3 flipping 23 of 24 top quartets (95.8%) under both JC and HKY+G, 81 of 150 loci (54.0%), "
    "and 98 of 600 quartets (16.3%)."
)

HERO_CAPTION = (
    "Three standard aligners drive IQ-TREE 3.1.4 to back all three mutually exclusive quartet trees on "
    "YKR045C, and modern MUSCLE v5.3 versus MAFFT v7.526 still flips half of the top 24 quartets under "
    "default ModelFinder. Left: per-model ultrafast bootstrap support (1,000 replicates) on YKR045C "
    "(Smik, Skud, Suva, Lklu; n = 4 models per aligner across ClustalW 2.1, MUSCLE v5.3 6-species "
    "projection, and MAFFT v7.526 --auto/L-INS-i); markers distinguish models (circle MFP default, square JC, "
    "triangle HKY+G, diamond GTR+G) with vertical lanes preventing occlusion of adjacent points, and the "
    "dashed reference line marks 95% UFBoot. Right: flip rates across the top 24 flipped quartets "
    "(IQ-TREE 3.1.4 MUSCLE v5.3 vs MAFFT v7.526 in cream; IQ-TREE 2.4.0 ClustalW 2.1 vs MUSCLE v5.3 and "
    "full 150-locus / 600-quartet YGOB v7 screen in grey). Source: YGOB v7 (Byrne & Wolfe, 2005)."
)

MASKING_ALT = (
    "Two-panel stacked dark-plate figure quantifying quartet masking breakdown thresholds and gap-overturn "
    "fragility on YGOB v7 yeast orthologs and the Ensembl mammalian coding regime. Top panel: horizontal "
    "bars of exact masking breakdown fraction rho-star from sequence.quartet-masking-bounds.v1 showing "
    "mammalian coding exons tolerate 5.367% K80 masking (20,964/390,625) and 4.800% equal-input masking "
    "(6/125), whereas the yeast short internal branch breaks down at 0.938% equal-input pure refit (3/320), "
    "0.753% K80 pure refit (771/102,400, 7.1 times lower than mammals), and 0.439% equal-input site-mixture "
    "(9/2,048). Bottom panel: bullet tracks from phylo.sequence.audit comparing gapped columns needed to "
    "overturn the leading split (filled cream circles) against the tested 10% gap budget (hollow grey "
    "circles) across five gap-sensitive yeast alignments: YER046W MAFFT v7.526 (2 of 78), YER046W MUSCLE "
    "v5.3 (6 of 77), YGL081W MUSCLE v5.3 (12 of 64), YKR045C ClustalW 2.1 (21 of 59), and YGL081W MAFFT "
    "v7.526 (28 of 75), with 0 of 16 false splits across all gapped yeast audits."
)

MASKING_CAPTION = (
    "Exact masking breakdown thresholds are 7.1 times tighter on yeast short branches than on mammalian "
    "exons, and 2 to 28 adversarial gapped columns suffice to overturn high-bootstrap yeast alignments "
    "within a 10% gap budget. Top: exact fractional masking breakdown thresholds (rho-star, percent of "
    "columns) computed by sequence.quartet-masking-bounds.v1 under K80 and equal-input models. Bottom: "
    "filled cream markers show the minimum gapped columns that overturn the leading split in "
    "phylo.sequence.audit (GTR, alpha = 0.05) relative to the 10% tested gap budget (grey bar and hollow "
    "ring); parenthetical percentages give IQ-TREE 3.1.4 default ModelFinder UFBoot support on the same "
    "alignment. Source: YGOB v7 (Byrne & Wolfe, 2005) and Ensembl CC0 (Yates et al., 2026)."
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def render_hero() -> dict[str, Path]:
    iq_path = RESULTS / "iqtree3_and_modern_aligners_baseline.csv"
    mod24_path = RESULTS / "top24_flipped_quartets_iqtree3_muscle_vs_mafft.csv"
    top24_path = VINPUTS / "top_flipped_quartets_iqtree_audit.csv"
    scr150_path = VINPUTS / "ygob_150_loci_aligner_flip_screen.csv"

    iq_rows = read_csv(iq_path)
    mod24_rows = read_csv(mod24_path)
    top24_rows = read_csv(top24_path)
    scr150_rows = read_csv(scr150_path)

    # Extract YKR045C UFBoot values by aligner & requested model
    aligner_specs = [
        ("ClustalW 2.1 (frozen)", "ClustalW 2.1\nS0 true  {Smik,Skud}|{Suva,Lklu}", lx.T.series[0]),
        ("MUSCLE v5.3 (frozen)", "MUSCLE v5.3\nS1 false {Smik,Suva}|{Skud,Lklu}", lx.T.series[1]),
        ("MAFFT v7.526 (--auto)", "MAFFT v7.526\nS2 false {Smik,Lklu}|{Skud,Suva}", lx.T.series[2]),
    ]
    model_specs = [
        ("MFP", "MFP (default)", "o", 0.19, 22),
        ("GTR+G", "GTR+G", "D", 0.06, 17),
        ("HKY+G", "HKY+G", "^", -0.06, 17),
        ("JC", "JC", "s", -0.19, 18),
    ]
    ykr_lookup: dict[tuple[str, str], float] = {}
    for r in iq_rows:
        if r["locus"] == "YKR045C":
            ykr_lookup[(r["aligner"], r["requested_model"])] = float(r["ufboot"])

    # Compute Panel B flip rates strictly from tables
    n_mod24 = len(mod24_rows)
    flip_hky_mod = sum(1 for r in mod24_rows if r["m5_vs_mafft_flip_hky"] == "True")
    flip_mfp_mod = sum(1 for r in mod24_rows if r["m5_vs_mafft_flip_mfp"] == "True")
    flip_jc_mod = sum(1 for r in mod24_rows if r["m5_vs_mafft_flip_jc"] == "True")

    n_top24 = len(top24_rows)
    flip_both_legacy = sum(1 for r in top24_rows if r["both_jc_hky_flip"] == "True")

    n_q = len(scr150_rows)
    flip_q = sum(1 for r in scr150_rows if r["cw_vs_m5_flip"] == "True")
    loci_all = {r["scer_id"] for r in scr150_rows}
    loci_flip = {r["scer_id"] for r in scr150_rows if r["cw_vs_m5_flip"] == "True"}

    lx.use("plate", strict_fonts=True)
    T = lx.T
    fig, (ax_a, ax_b) = lx.figure(
        headline="Three aligners back all three YKR045C trees.\nMUSCLE vs MAFFT flips 12 of 24 quartets.",
        deck="YGOB v7 single-copy yeast orthologs  ·  IQ-TREE 3.1.4 (1,000 UFBoot)  ·  0 false splits in Lixiviant",
        source="Byrne & Wolfe (2005)  ·  YGOB v7  ·  open academic archive",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.12, 1.0),
        gap=92,
    )

    # --- Panel A: YKR045C three-way split across 4 models ---
    lx.axis(ax_a, grid="x", baseline=True)
    y_positions = [2.0, 1.0, 0.0]
    model_lanes = [
        ("MFP", "MFP (default)", "o", 0.22, 22),
        ("GTR+G", "GTR+G", "D", 0.075, 17),
        ("HKY+G", "HKY+G", "^", -0.075, 17),
        ("JC", "JC", "s", -0.22, 18),
    ]
    for y_base, (aln_key, _ylabel, col) in zip(y_positions, aligner_specs):
        vals = [ykr_lookup[(aln_key, m)] for m, _, _, _, _ in model_lanes]
        vmin, vmax = min(vals), max(vals)
        # Subtle full-width guide connecting row to aligned range column
        ax_a.plot([vmax, 101.0], [y_base, y_base], color=T.grid, linewidth=lx.px(2), linestyle=":", zorder=1)
        # Range bar across models
        ax_a.plot([vmin, vmax], [y_base, y_base], color=col, linewidth=lx.px(5), zorder=2, alpha=0.88)
        for m_key, _m_lbl, marker, dy, diam in model_lanes:
            val = ykr_lookup[(aln_key, m_key)]
            ax_a.scatter(
                [val],
                [y_base + dy],
                s=lx.area(diam),
                marker=marker,
                color=col,
                edgecolors=T.ground,
                linewidths=lx.px(3),
                zorder=4 if m_key == "MFP" else 3,
            )
        # Aligned right-hand range summary strictly clear of the 95% reference line
        summary = f"{vmin:.0f}–{vmax:.0f}%"
        lx.label(ax_a, 102.5, y_base, summary, dx=0, dy=0, weight=500, size=22)

    lx.refline(ax_a, 95, "95% UFBoot", orient="v", side="left")
    ax_a.set_xlim(44, 123)
    ax_a.set_ylim(-0.55, 2.75)
    ax_a.set_xticks([50, 65, 80, 95])
    ax_a.set_xticklabels(["50%", "65%", "80%", "95%"])
    ax_a.set_yticks(y_positions)
    ax_a.set_yticklabels([
        "ClustalW 2.1\nS0 true",
        "MUSCLE v5.3\nS1 false",
        "MAFFT v7.526\nS2 false",
    ])
    ax_a.tick_params(axis="y", labelcolor=T.text)
    ax_a.set_xlabel("IQ-TREE 3.1.4 ultrafast bootstrap support (%)")
    ax_a.set_title("A. YKR045C (Q3): three mutually exclusive trees", pad=lx.px(56))

    handles = [
        mlines.Line2D([], [], color=T.muted, marker=marker, linestyle="None",
                      markersize=lx.px(15), markeredgecolor=T.ground, markeredgewidth=lx.px(1.5),
                      label=m_lbl)
        for _, m_lbl, marker, _, _ in model_lanes
    ]
    lx.legend(ax_a, handles=handles, where="above", ncols=4, columnspacing=0.9, handletextpad=0.35)

    # --- Panel B: Cohort flip rates (%) ---
    lx.axis(ax_b, grid="x", baseline=True)
    bars_b = [
        # (y, label, pct, k, n, color)
        (6.2, "HKY+G", 100.0 * flip_hky_mod / n_mod24, flip_hky_mod, n_mod24, T.ink),
        (5.2, "MFP (default)", 100.0 * flip_mfp_mod / n_mod24, flip_mfp_mod, n_mod24, T.ink),
        (4.2, "JC", 100.0 * flip_jc_mod / n_mod24, flip_jc_mod, n_mod24, T.ink),
        (2.0, "Top 24 (JC & HKY+G)", 100.0 * flip_both_legacy / n_top24, flip_both_legacy, n_top24, T.context),
        (1.0, "Loci with ≥1 flip", 100.0 * len(loci_flip) / len(loci_all), len(loci_flip), len(loci_all), T.context),
        (0.0, "All quartets", 100.0 * flip_q / n_q, flip_q, n_q, T.context),
    ]
    for y, _lbl, pct, k, n, col in bars_b:
        ax_b.barh([y], [pct], height=0.58, color=col, zorder=3)
        lx.label(ax_b, pct, y, f"{pct:.1f}% ({k}/{n})", dx=14, weight=500 if col == T.ink else 400, size=22)

    ax_b.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=2)
    # Section subheaders inside empty space above each bar block
    ax_b.text(0, 6.86, "MUSCLE v5.3 vs MAFFT v7.526 (top 24)", color=T.muted, size=lx.px(22), va="bottom", ha="left")
    ax_b.text(0, 2.66, "ClustalW 2.1 vs MUSCLE v5.3 (YGOB screen)", color=T.muted, size=lx.px(22), va="bottom", ha="left")

    ax_b.set_xlim(0, 142)
    ax_b.set_ylim(-0.58, 7.50)
    ax_b.set_xticks([0, 25, 50, 75, 100])
    ax_b.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_b.set_yticks([b[0] for b in bars_b])
    ax_b.set_yticklabels([b[1] for b in bars_b])
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlabel("Quartets or loci flipping split (%)")
    ax_b.set_title("B. Flip rates across YGOB v7 cohorts", pad=lx.px(56))

    out = lx.save(
        fig,
        HERE / "unaligned-quartet-splits-hero",
        title="YKR045C three-way aligner split and YGOB v7 quartet flip rates",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[iq_path, mod24_path, top24_path, scr150_path],
        strict=True,
    )
    plt.close(fig)
    return out


def render_masking() -> dict[str, Path]:
    qm_path = RESULTS / "quartet_masking_bounds.csv"
    pa_path = RESULTS / "phylo_sequence_audit.csv"
    iq_path = RESULTS / "iqtree3_and_modern_aligners_baseline.csv"

    qm_rows = {r["run_id"]: r for r in read_csv(qm_path)}
    pa_rows = {r["run_id"]: r for r in read_csv(pa_path)}
    iq_rows = read_csv(iq_path)

    # Verify IQ-TREE 3.1.4 MFP UFBoot values for bottom-panel labels directly from CSV
    def get_mfp(locus: str, aligner_prefix: str) -> int:
        for r in iq_rows:
            if r["locus"] == locus and r["aligner"].startswith(aligner_prefix) and r["requested_model"] == "MFP":
                return round(float(r["ufboot"]))
        raise KeyError((locus, aligner_prefix))

    m_yer_mafft = get_mfp("YER046W", "MAFFT v7.526 (--auto)")
    m_yer_m5 = get_mfp("YER046W", "MUSCLE v5.3 (frozen)")
    m_ygl_m5 = get_mfp("YGL081W", "MUSCLE v5.3 (fresh)")
    m_ykr_cw = get_mfp("YKR045C", "ClustalW 2.1 (frozen)")
    m_ygl_mafft = get_mfp("YGL081W", "MAFFT v7.526 (--auto)")

    lx.use("plate", strict_fonts=True)
    T = lx.T
    fig, (ax_a, ax_b) = lx.figure(
        headline="Masking 0.75% of yeast sites breaks identifiability;\n2 to 28 gapped sites overturn hero UFBoot calls.",
        deck="Exact masking breakdown thresholds (quartet-masking-bounds)  ·  10% gap-budget audits (sequence-audit)",
        source="Byrne & Wolfe (2005)  ·  YGOB v7  ·  Ensembl (2026)  ·  CC0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.0, 1.05),
        gap=115,
    )

    # --- Panel A: Exact masking breakdown thresholds rho* (%) ---
    lx.axis(ax_a, grid="x", baseline=True)
    thresh_specs = [
        ("thresh_k80_mammal_regime", "Mammal exon · K80 (pure refit)", T.series[0]),
        ("thresh_eq4_mammal_pure", "Mammal exon · equal-input (pure refit)", T.context),
        ("thresh_eq4_yeast_pure", "Yeast short branch · equal-input (pure)", T.context),
        ("thresh_k80_yeast_short_branch", "Yeast short branch · K80 (pure refit)", T.ink),
        ("thresh_eq4_yeast_mixture", "Yeast short branch · equal-input (mixture)", T.series[1]),
    ]
    ys_a = list(range(len(thresh_specs)))[::-1]
    yeast_k80_pct = float(qm_rows["thresh_k80_yeast_short_branch"]["rho_star_decimal"]) * 100.0
    mammal_k80_pct = float(qm_rows["thresh_k80_mammal_regime"]["rho_star_decimal"]) * 100.0
    ratio_k80 = mammal_k80_pct / yeast_k80_pct

    def fmt_frac(raw_frac: str) -> str:
        num, den = raw_frac.split("/")
        return f"{int(num):,}/{int(den):,}"

    for y, (rid, _lbl, col) in zip(ys_a, thresh_specs):
        row = qm_rows[rid]
        pct = float(row["rho_star_decimal"]) * 100.0
        frac = fmt_frac(row["rho_star"])
        ax_a.barh([y], [pct], height=0.56, color=col, zorder=3)
        if rid == "thresh_k80_yeast_short_branch":
            lbl_txt = f"{pct:.3f}%  ({frac})  ·  {ratio_k80:.1f}× lower than mammal K80"
        else:
            lbl_txt = f"{pct:.3f}%  ({frac})"
        lx.label(ax_a, pct, y, lbl_txt, dx=16, weight=500 if col == T.ink else 400, size=23)

    ax_a.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=2)
    ax_a.set_xlim(0, 8.35)
    ax_a.set_ylim(-0.6, 4.6)
    ax_a.set_xticks([0, 1, 2, 3, 4, 5, 6])
    ax_a.set_xticklabels(["0%", "1%", "2%", "3%", "4%", "5%", "6%"])
    ax_a.set_yticks(ys_a)
    ax_a.set_yticklabels([s[1] for s in thresh_specs])
    ax_a.tick_params(axis="y", labelcolor=T.text)
    ax_a.set_xlabel("Exact masking breakdown threshold ρ* (% of alignment columns)")
    ax_a.set_title("A. Exact quartet masking breakdown thresholds", pad=lx.px(26))

    # --- Panel B: Per-quartet gap-overturn budgets vs tested 10% gap budget ---
    lx.axis(ax_b, grid="x", baseline=True)
    gap_specs = [
        ("yer046w_mafft_gtr", f"YER046W · MAFFT v7.526 ({m_yer_mafft}% MFP)"),
        ("yer046w_m5_gtr", f"YER046W · MUSCLE v5.3 ({m_yer_m5}% MFP)"),
        ("ygl081w_m5_gtr", f"YGL081W · MUSCLE v5.3 ({m_ygl_m5}% MFP)"),
        ("ykr045c_cw_gtr", f"YKR045C · ClustalW 2.1 ({m_ykr_cw}% MFP)"),
        ("ygl081w_mafft_gtr", f"YGL081W · MAFFT v7.526 ({m_ygl_mafft}% MFP)"),
    ]
    ys_b = list(range(len(gap_specs)))[::-1]
    for y, (rid, _lbl) in zip(ys_b, gap_specs):
        row = pa_rows[rid]
        overturn = int(row["gap_overturn_budget"])
        tested = int(row["gap_budget_tested"])
        # Tested 10% gap-budget track
        ax_b.plot([0, tested], [y, y], color=T.faint, linewidth=lx.px(10), solid_capstyle="butt", zorder=2)
        # Overturn distance highlight
        ax_b.plot([0, overturn], [y, y], color=T.ink_dim, linewidth=lx.px(10), solid_capstyle="butt", zorder=3)
        # Hollow grey ring at tested 10% gap budget
        ax_b.scatter([tested], [y], s=lx.area(22), marker="o", facecolor=T.ground,
                     edgecolor=T.muted, linewidths=lx.px(3.5), zorder=4)
        # Filled cream circle at overturn count
        ax_b.scatter([overturn], [y], s=lx.area(24), marker="o", facecolor=T.ink,
                     edgecolor=T.ground, linewidths=lx.px(3), zorder=5)
        lx.label(ax_b, tested, y, f"{overturn} of {tested} cols", dx=24, weight=500, size=23)

    ax_b.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=2)
    ax_b.set_xlim(0, 112)
    ax_b.set_ylim(-0.6, 4.65)
    ax_b.set_xticks([0, 20, 40, 60, 80])
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels([s[1] for s in gap_specs])
    ax_b.tick_params(axis="y", labelcolor=T.text)
    ax_b.set_xlabel("Gapped alignment columns (all 5 alignments flagged gap-sensitive; 0/16 false yeast splits)")
    ax_b.set_title("B. Gapped columns needed to overturn leading split vs. 10% budget", pad=lx.px(56))

    handles_b = [
        mlines.Line2D([], [], color=T.ink, marker="o", linestyle="None", markersize=lx.px(16),
                      markeredgecolor=T.ground, markeredgewidth=lx.px(2),
                      label="Gapped columns that overturn leading split"),
        mlines.Line2D([], [], color=T.ground, marker="o", linestyle="None", markersize=lx.px(16),
                      markeredgecolor=T.muted, markeredgewidth=lx.px(3),
                      label="10% tested gap budget"),
    ]
    lx.legend(ax_b, handles=handles_b, where="above", ncols=2, columnspacing=1.4)

    out = lx.save(
        fig,
        HERE / "unaligned-quartet-splits-masking",
        title="Quartet masking breakdown thresholds and gapped-column overturn budgets",
        alt=MASKING_ALT,
        caption=MASKING_CAPTION,
        inputs=[qm_path, pa_path, iq_path],
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> None:
    h = render_hero()
    m = render_masking()
    print("RENDERED_OK:", h["png"], m["png"])


if __name__ == "__main__":
    main()
