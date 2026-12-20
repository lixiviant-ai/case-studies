#!/usr/bin/env python3
"""Render Lixiviant dark-plate figures for hg002-callset-equivalence-and-phasing.

Reads strictly from the sanitized companion tables in the parent directory:
  - ../inputs/hg002_showcase_loci.json
  - ../callset_window_comparison.csv
  - ../cmrg_phasing_audit_summary.csv

Exports deterministic PNG + path-outlined SVG + JSON manifest for:
  1. hg002-equivalence-phasing-hero  (1600x900 wide 2-panel hero plate)
  2. hg002-cmrg-audit-summary        (1600x1600 square 2-row audit summary)
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import lixfig as lx

HERE = Path(__file__).resolve().parent
COMP = HERE.parent

SHOWCASE_JSON = COMP / "inputs" / "hg002_showcase_loci.json"
CALLSET_CSV = COMP / "callset_window_comparison.csv"
PHASING_CSV = COMP / "cmrg_phasing_audit_summary.csv"

SOURCE_FOOTER = (
    "Behera (2023) · Zenodo 10428664 (CC BY 4.0) · "
    "NIST GIAB HG002 CMRG v1.00 & T2T-Q100 v5.0q (CC0)"
)

HERO_ALT = (
    "Two-panel dark chart of NIST GIAB HG002 across 273 Challenging Medically Relevant Genes. "
    "Left: genomic coordinate tracks across PRKCG (chr19:53,892,727-53,892,817) compare "
    "5 homozygous DeepVariant 1.5.0 SNVs against a GATK 4.2.5.0 4-bp deletion, SNV, and "
    "4-bp insertion with 0 shared rows after bcftools norm, yet both reconstruct the identical "
    "91-bp diploid DNA string (SHA-256 2f469f79) confirmed by T2T-HG002-Q100. "
    "Right: diverging bar chart of PacBio HiFi 48x spanning reads for three 100% row-concordant "
    "0/1 coding pairs that have 0 bridging 30x Illumina reads, resolving GALT (1,024 bp, "
    "p.Leu218= + p.Asn314Asp) to 46 cis reads (25 00, 21 11; Los Angeles D1), ZNF469 (2,232 bp, "
    "p.Leu2698Gln + p.Arg3442Thr) to 23 trans reads (13 10, 10 01), and ECHS1 (2,680 bp, "
    "p.Thr75Ile + p.Val11Ala) to 15 cis reads (10 00, 5 11)."
)

HERO_CAPTION = (
    "Row-by-row VCF matching fails in opposite directions on HG002. Left: inside PRKCG "
    "(chr19:53,892,727-53,892,817), DeepVariant 1.5.0 (circles, 5 homozygous SNVs) and "
    "GATK 4.2.5.0 (square 4-bp deletion, diamond SNV, triangle 4-bp insertion) share 0 rows "
    "after bcftools norm yet reconstruct the exact same 91-bp diploid sequence confirmed by "
    "T2T-HG002-Q100 v5.0q. Right: across three autosomal-recessive coding pairs with 100% "
    "row-concordant 0/1 calls and 0 bridging 30x Illumina fragments (cream diamonds at 0), "
    "single-molecule PacBio HiFi 48x reads resolve GALT (46 cis, Los Angeles D1 haplotype) "
    "and ECHS1 (15 cis) on the same homolog against ZNF469 (23 trans) on opposite homologs."
)

SUMMARY_ALT = (
    "Two-row dark horizontal bar chart summarizing the 273-gene NIST GIAB HG002 CMRG audit. "
    "Top: across 120 mutually discordant DeepVariant 1.5.0 vs. GATK 4.2.5.0 windows after "
    "bcftools norm, 51 (42.5%) are disjoint conflicts, 42 (35.0%, 39/42 matching T2T-HG002-Q100) "
    "are exact diploid DNA equivalents, 20 (16.7%, 19/20 T2T-Q100) are partial overlaps, and "
    "7 (5.8%, 7/7 T2T-Q100) are strict subsets, with 27 of 70 binary rtg vcfeval matches hiding "
    "subsets or overlaps plus 1 partial-record DEAF1 window. Bottom: across all 372 "
    "row-concordant 0/1 coding pairs in 70 CMRG genes (48/48 components audited, 0 capped "
    "including GCSH NM_004483.5), 152 (40.9%) lock above Q30 at 100.0% T2T-Q100 accuracy "
    "(130 cis, 22 trans), 121 (32.5%) are unbridged true cis ties, 90 (24.2%) are unbridged "
    "true trans ties, and 9 (2.4%) are fragile bridges at or below Q30."
)

SUMMARY_CAPTION = (
    "Full 273-gene HG002 CMRG audit without row caps. Top: exact set-theoretic callset "
    "equivalence across all 120 mutually discordant post-normalization windows (394/394 "
    "disjoint windows across the full 463-window set scored against T2T-HG002-Q100 v5.0q with "
    "0 unenumerated). Bottom: 30x Illumina short-read phasing identifiability across all 372 "
    "row-concordant coding heterozygote pairs in 70 CMRG genes (48/48 connected components, "
    "0 capped, resolving all 3 GCSH NM_004483.5 pairs in cis), separating Q30-locked calls "
    "(152/152 T2T-Q100 accurate) from 9 fragile bridges and 211 unbridged cis/trans ties."
)


def render_hero() -> None:
    showcase = json.loads(SHOWCASE_JSON.read_text(encoding="utf-8"))
    prkcg = next(x for x in showcase["part_a_exact_equivalent"] if x["gene"] == "PRKCG")
    ties = showcase["part_b_cis_trans_ties"]

    dv_positions = [r["pos"] for r in prkcg["deepvariant_records"]]
    assert dv_positions == [53892754, 53892778, 53892782, 53892788, 53892792]
    gk_records = prkcg["gatk4_records"]
    assert len(gk_records) == 3

    w_start, w_end = prkcg["start1"], prkcg["end1"]
    assert w_end - w_start + 1 == 91

    lx.use("plate", strict_fonts=True)
    T = lx.T
    fig, axes = lx.figure(
        headline="Same DNA called discordant; cis/trans ties concordant.",
        deck="NIST GIAB HG002 across 273 CMRG genes  ·  DeepVariant 1.5.0 vs. GATK 4.2.5.0 after bcftools norm",
        source=SOURCE_FOOTER,
        size="wide",
        ncols=2,
        width_ratios=[1.12, 1.0],
        gap=104,
    )
    axL, axR = axes

    # --- LEFT PANEL: PRKCG genomic coordinate tracks (91-bp window) ---
    lx.axis(axL, grid="x", baseline=True)
    axL.set_title("PRKCG (chr19): 0 shared VCF rows, identical DNA")

    y_dv, y_gk, y_dna = 2.55, 1.45, 0.28

    # DeepVariant 1.5.0 track: 5 homozygous SNVs (blue circles)
    axL.plot([w_start, w_end], [y_dv, y_dv], color=T.faint, linewidth=lx.px(3), zorder=2)
    axL.scatter(
        dv_positions,
        [y_dv] * len(dv_positions),
        s=lx.area(22),
        marker="o",
        color=T.down,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=4,
    )
    axL.scatter([w_start + 1], [y_dv + 0.36], s=lx.area(16), marker="o", color=T.down, edgecolors=T.ground, linewidths=lx.px(2), zorder=4)
    axL.text(
        w_start + 4.5,
        y_dv + 0.36,
        "DeepVariant 1.5.0: 5 homozygous SNVs (1/1)",
        color=T.text,
        fontsize=lx.px(22),
        weight=500,
        va="center",
        ha="left",
    )

    # GATK 4.2.5.0 track: 4-bp del (square+span), 1 SNV (diamond), 4-bp ins (triangle)
    axL.plot([w_start, w_end], [y_gk, y_gk], color=T.faint, linewidth=lx.px(3), zorder=2)
    del_rec, snv_rec, ins_rec = gk_records
    # 4-bp deletion span (53892753..53892756)
    axL.plot([del_rec["pos"] + 1, del_rec["pos"] + 4], [y_gk, y_gk], color=T.up, linewidth=lx.px(10), zorder=3)
    axL.scatter([del_rec["pos"] + 2.5], [y_gk], s=lx.area(20), marker="s", color=T.up, edgecolors=T.ground, linewidths=lx.px(3), zorder=4)
    axL.scatter([snv_rec["pos"]], [y_gk], s=lx.area(21), marker="D", color=T.up, edgecolors=T.ground, linewidths=lx.px(3), zorder=4)
    axL.scatter([ins_rec["pos"]], [y_gk], s=lx.area(23), marker="^", color=T.up, edgecolors=T.ground, linewidths=lx.px(3), zorder=4)
    axL.scatter([w_start + 1], [y_gk + 0.36], s=lx.area(16), marker="s", color=T.up, edgecolors=T.ground, linewidths=lx.px(2), zorder=4)
    axL.text(
        w_start + 4.5,
        y_gk + 0.36,
        "GATK 4.2.5.0: 4-bp del + 1 SNV + 4-bp ins (1/1)",
        color=T.text,
        fontsize=lx.px(22),
        weight=500,
        va="center",
        ha="left",
    )

    # Subtle status divider between caller tracks and identical reconstructed DNA
    axL.text(
        w_start,
        0.92,
        "bcftools norm + isec: 0 shared rows",
        color=T.muted,
        fontsize=lx.px(22),
        va="center",
        ha="left",
    )

    # Bottom track: Identical 91-bp reconstructed diploid DNA (both callers + T2T-Q100)
    axL.barh(y_dna, w_end - w_start, left=w_start, height=0.22, color=T.ink, zorder=3)
    axL.text(
        w_start,
        y_dna + 0.28,
        "Both callers + T2T-Q100: identical 91-bp DNA",
        color=T.text,
        fontsize=lx.px(22),
        weight=500,
        va="center",
        ha="left",
    )

    axL.set_xlim(w_start - 2, w_end + 3)
    axL.set_ylim(-0.08, 3.22)
    axL.set_yticks([])
    ticks_x = [53892730, 53892755, 53892780, 53892805]
    axL.set_xticks(ticks_x)
    axL.set_xticklabels([f"{t % 1000}" for t in ticks_x])
    axL.set_xlabel("chr19:53,892,xxx (GRCh38 · SHA-256 2f469f79)")

    # --- RIGHT PANEL: Diverging PacBio HiFi phasing of concordant 0/1 short-read ties ---
    lx.axis(axR, grid="x", baseline=True)
    axR.set_title("Concordant 0/1 pairs: 0 short-read bridges")

    row_y = np.arange(len(ties))[::-1]
    signed_vals = []
    for yi, loc in zip(row_y, ties):
        assert loc["short_read_bridging_molecules"] == 0
        n_reads = int(loc["pacbio_hifi_spanning_reads"])
        is_cis = loc["t2t_q100_truth_phase"] == "CIS"
        val = n_reads if is_cis else -n_reads
        signed_vals.append(val)
        if is_cis:
            axR.barh(yi, val, height=0.46, color=T.down, zorder=3)
            tag = f"{n_reads} cis (D1)" if loc["gene"] == "GALT" else f"{n_reads} cis"
            lx.label(axR, val, yi, tag, dx=14, ha="left", weight=500, size=22)
        else:
            axR.barh(yi, val, height=0.46, color=T.up, hatch="///", edgecolor=T.ground, linewidth=0, zorder=3)
            lx.label(axR, val, yi, f"{n_reads} trans", dx=-14, ha="right", weight=500, size=22)

    # Vertical zero axis + cream diamonds for 30x Illumina (0 bridges)
    axR.axvline(0, color=T.axis, linewidth=lx.px(2.5), zorder=4)
    axR.scatter(
        [0] * len(row_y),
        row_y,
        s=lx.area(18),
        marker="D",
        color=T.ink,
        edgecolors=T.ground,
        linewidths=lx.px(3),
        zorder=5,
    )

    axR.text(-3, 2.52, "← trans", color=T.muted, fontsize=lx.px(22), ha="right", va="center")
    axR.text(3, 2.52, "cis →", color=T.muted, fontsize=lx.px(22), ha="left", va="center")

    axR.set_yticks(row_y)
    axR.set_yticklabels([f"{loc['gene']}\n{loc['dist_bp']:,} bp" for loc in ties])
    axR.tick_params(axis="y", labelcolor=T.text)
    axR.set_xlim(-54, 86)
    axR.set_ylim(-0.55, 2.78)
    axR.set_xticks([-40, -20, 0, 20, 40, 60])
    axR.set_xticklabels(["40", "20", "0", "20", "40", "60"])
    axR.set_xlabel("PacBio HiFi 48× spanning reads (diamonds: 0 on 30× WGS)")

    lx.save(
        fig,
        HERE / "hg002-equivalence-phasing-hero",
        title="Same DNA called discordant; cis/trans ties concordant.",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[SHOWCASE_JSON],
        strict=True,
    )
    plt.close(fig)


def render_summary() -> None:
    with CALLSET_CSV.open(encoding="utf-8") as fh:
        w_rows = list(csv.DictReader(fh))
    with PHASING_CSV.open(encoding="utf-8") as fh:
        p_rows = list(csv.DictReader(fh))

    assert len(w_rows) == 463
    mut = [r for r in w_rows if r["both_callers_disc"] == "True"]
    assert len(mut) == 120
    rel = Counter(r["lixiviant_relation"] for r in mut)
    n_disj = rel["DISJOINT"]
    n_eq = rel["EXACT_EQUIVALENT"]
    n_ov = rel["OVERLAPPING_WITH_COUNTEREXAMPLES"]
    n_sub = rel["CALLSET_A_SUBSET_OF_B"] + rel["CALLSET_B_SUBSET_OF_A"]
    assert (n_disj, n_eq, n_ov, n_sub) == (51, 42, 20, 7)

    eq_t2t = sum(1 for r in mut if r["lixiviant_relation"] == "EXACT_EQUIVALENT" and r["t2t_q100_match"] == "DV=T_GATK=T")
    ov_t2t = sum(1 for r in mut if r["lixiviant_relation"] == "OVERLAPPING_WITH_COUNTEREXAMPLES" and r["t2t_q100_match"] == "DV=T_GATK=T")
    sub_t2t = sum(1 for r in mut if "SUBSET" in r["lixiviant_relation"] and r["t2t_q100_match"] == "DV=T_GATK=T")
    assert (eq_t2t, ov_t2t, sub_t2t) == (39, 19, 7)

    assert len(p_rows) == 372
    locked = [r for r in p_rows if r["lixiviant_verdict_q30"] in ("FORCED_CIS", "FORCED_TRANS")]
    fragile = [r for r in p_rows if r["lixiviant_verdict_q30"] == "AMBIGUOUS" and r["whatshap_verdict"] != "UNPHASED"]
    unbridged = [r for r in p_rows if r["short_read_connected"] == "False" and r["whatshap_verdict"] == "UNPHASED"]
    n_locked = len(locked)
    n_locked_cis = sum(1 for r in locked if r["lixiviant_verdict_q30"] == "FORCED_CIS")
    n_locked_trans = sum(1 for r in locked if r["lixiviant_verdict_q30"] == "FORCED_TRANS")
    n_frag = len(fragile)
    n_unb_cis = sum(1 for r in unbridged if r["t2t_q100_truth_phase"] == "CIS")
    n_unb_trans = sum(1 for r in unbridged if r["t2t_q100_truth_phase"] == "TRANS")
    assert (n_locked, n_locked_cis, n_locked_trans, n_frag, n_unb_cis, n_unb_trans) == (152, 130, 22, 9, 121, 90)

    lx.use("plate", strict_fonts=True)
    T = lx.T
    fig, axes = lx.figure(
        headline="42 discordant windows match DNA;\n56.7% of coding pairs remain unbridged.",
        deck="NIST GIAB HG002 across 273 CMRG genes  ·  120 discordant windows & all 372/372 coding pairs (0 capped)",
        source=SOURCE_FOOTER,
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.0, 1.05],
        gap=145,
    )
    axTop, axBot = axes

    # --- TOP PANEL: 120 Mutually Discordant CMRG Windows ---
    lx.axis(axTop, grid="x", baseline=True)
    axTop.set_title("120 mutually discordant CMRG windows (after bcftools norm)")
    top_rows = [
        ("Disjoint\n(true conflict)", n_disj, T.up, "///", f"{n_disj} ({100 * n_disj / 120:.1f}%)", 400),
        ("Exact equivalent\n(identical DNA)", n_eq, T.ink, None, f"{n_eq} ({100 * n_eq / 120:.1f}%) · {eq_t2t}/42 T2T-Q100", 500),
        ("Partial overlap*\n(vcfeval match)", n_ov, T.context, "\\\\\\", f"{n_ov} ({100 * n_ov / 120:.1f}%) · {ov_t2t}/20 T2T-Q100", 400),
        ("Strict subset*\n(vcfeval match)", n_sub, T.down, None, f"{n_sub} ({100 * n_sub / 120:.1f}%) · {sub_t2t}/7 T2T-Q100", 400),
    ]
    yT = np.arange(len(top_rows))[::-1]
    for yi, (_, val, col, hatch, tag, wt) in zip(yT, top_rows):
        kw = dict(hatch=hatch, edgecolor=T.ground, linewidth=0) if hatch else {}
        axTop.barh(yi, val, height=0.56, color=col, zorder=3, **kw)
        lx.label(axTop, val, yi, tag, dx=16, ha="left", weight=wt, size=24)

    axTop.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=4)
    axTop.set_yticks(yT)
    axTop.set_yticklabels([r[0] for r in top_rows])
    axTop.tick_params(axis="y", labelcolor=T.text)
    axTop.set_xlim(0, 86)
    axTop.set_ylim(-0.6, len(top_rows) - 0.4)
    axTop.set_xticks([0, 20, 40, 60])
    axTop.set_xlabel("Windows (*27/70 rtg vcfeval matches hide subsets or overlaps; +1 partial-record DEAF1)")

    # --- BOTTOM PANEL: All 372 Row-Concordant Coding Pairs (0 Capped) ---
    lx.axis(axBot, grid="x", baseline=True)
    axBot.set_title("All 372 row-concordant coding pairs across 70 CMRG genes (0 capped)")
    bot_rows = [
        (
            "Phase-locked\n(margin >Q30)",
            n_locked,
            T.ink,
            None,
            f"{n_locked} ({100 * n_locked / 372:.1f}%) · 100% T2T ({n_locked_cis} cis, {n_locked_trans} trans)",
            500,
        ),
        (
            "Unbridged tie\n(true cis)",
            n_unb_cis,
            T.down,
            None,
            f"{n_unb_cis} ({100 * n_unb_cis / 372:.1f}%) · same homolog",
            400,
        ),
        (
            "Unbridged tie\n(true trans)",
            n_unb_trans,
            T.up,
            "///",
            f"{n_unb_trans} ({100 * n_unb_trans / 372:.1f}%) · opposite homologs",
            400,
        ),
        (
            "Fragile bridge\n(margin ≤Q30)",
            n_frag,
            T.context,
            "\\\\\\",
            f"{n_frag} ({100 * n_frag / 372:.1f}%) · 7 weak + 2 SNV-unbridged",
            400,
        ),
    ]
    yB = np.arange(len(bot_rows))[::-1]
    for yi, (_, val, col, hatch, tag, wt) in zip(yB, bot_rows):
        kw = dict(hatch=hatch, edgecolor=T.ground, linewidth=0) if hatch else {}
        axBot.barh(yi, val, height=0.56, color=col, zorder=3, **kw)
        lx.label(axBot, val, yi, tag, dx=16, ha="left", weight=wt, size=24)

    axBot.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=4)
    axBot.set_yticks(yB)
    axBot.set_yticklabels([r[0] for r in bot_rows])
    axBot.tick_params(axis="y", labelcolor=T.text)
    axBot.set_xlim(0, 315)
    axBot.set_ylim(-0.6, len(bot_rows) - 0.4)
    axBot.set_xticks([0, 50, 100, 150])
    axBot.set_xlabel("Coding pairs (48/48 components audited, 0 capped; GCSH NM_004483.5 resolved 3/3 cis)")

    lx.save(
        fig,
        HERE / "hg002-cmrg-audit-summary",
        title="42 discordant windows match DNA; 56.7% of coding pairs remain unbridged.",
        alt=SUMMARY_ALT,
        caption=SUMMARY_CAPTION,
        inputs=[CALLSET_CSV, PHASING_CSV],
        strict=True,
    )
    plt.close(fig)


if __name__ == "__main__":
    render_hero()
    render_summary()
    print("OK: Rendered hg002-equivalence-phasing-hero (1600x900) and hg002-cmrg-audit-summary (1600x1600) with audit == [].")
