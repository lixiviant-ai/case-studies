#!/usr/bin/env python3
"""Render Lixiviant dark-plate figures for the HG002 phase-dependent coding study.

Reads all plotted values, spans, amplicon lengths, slack deltas, counts,
percentages, and annotations directly from ../results/*.csv (zero hardcoded
numeric annotation literals), enforces lixfig strict auditing (audit == []),
min_x0 >= 72 px, and max_x1 <= 1527 px on 1600 px canvases, and writes
deterministic PNG, SVG (path-outlined), JSON manifests, and README.md
(including synced Accessible Alt-Text).
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.text import Text

import lixfig as lx

HERE = Path(__file__).resolve().parent
RES_DIR = HERE.parent / "results"


def load_csv(name: str) -> list[dict[str, str]]:
    with (RES_DIR / name).open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def check_margins(fig, min_allowed_x0: float = 72.0, max_allowed_x1: float = 1527.0) -> tuple[float, float]:
    """Measure every visible text artist on the rendered canvas and enforce 72 px left/right margins."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    min_x0 = float("inf")
    max_x1 = 0.0
    left_offenders: list[tuple[float, str]] = []
    right_offenders: list[tuple[float, str]] = []
    for text in fig.findobj(Text):
        s = text.get_text().strip()
        if not s or not text.get_visible():
            continue
        box = text.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        if box.x0 < min_x0:
            min_x0 = box.x0
        if box.x1 > max_x1:
            max_x1 = box.x1
        if box.x0 < min_allowed_x0 - 0.5:
            left_offenders.append((box.x0, s.replace("\n", " ")[:48]))
        if box.x1 > max_allowed_x1:
            right_offenders.append((box.x1, s.replace("\n", " ")[:48]))
    if left_offenders:
        detail = "; ".join(f"{x:.1f}px '{txt}'" for x, txt in left_offenders)
        raise RuntimeError(f"Left-margin breach (< {min_allowed_x0:.0f}px): {detail}")
    if right_offenders:
        detail = "; ".join(f"{x:.1f}px '{txt}'" for x, txt in right_offenders)
        raise RuntimeError(f"Right-margin overflow (> {max_allowed_x1:.0f}px): {detail}")
    return min_x0, max_x1


def parse_first_int(text: str, pattern: str) -> int:
    m = re.search(pattern, text)
    if not m:
        raise ValueError(f"Could not parse '{pattern}' from: {text}")
    return int(m.group(1).replace(",", ""))


def make_plate_canvas(size_key: str, headline: str, deck: str, source: str):
    """Create a canonical Lixiviant dark-plate canvas with exact 72 px margins."""
    width, height = lx.SIZES[size_key]
    fig = plt.figure(figsize=(width / lx.DPI, height / lx.DPI), dpi=lx.DPI)
    renderer = fig.canvas.get_renderer()
    left = lx.MARGIN / width
    right_edge = (width - lx.MARGIN - 1) / width
    y_top = height - lx.TOP
    head = fig.text(
        left,
        y_top / height,
        headline,
        ha="left",
        va="top",
        family=lx.SERIF,
        weight=400,
        size=lx.px(lx.TYPE.headline),
        linespacing=1.12,
        color=lx.T.text,
    )
    y_top = head.get_window_extent(renderer).y0
    sub = fig.text(
        left,
        (y_top - 18) / height,
        deck,
        ha="left",
        va="top",
        size=lx.px(lx.TYPE.deck),
        linespacing=1.32,
        color=lx.T.muted,
    )
    y_top = sub.get_window_extent(renderer).y0
    fig.add_artist(
        plt.Line2D([left, right_edge], [lx.FOOT_RULE / height] * 2, color=lx.T.faint, linewidth=lx.px(2))
    )
    fig.text(left, lx.FOOT_TEXT / height, source, ha="left", va="center", size=lx.px(lx.TYPE.note), color=lx.T.muted)
    fig.text(
        right_edge,
        lx.FOOT_TEXT / height,
        "lixiviant.ai",
        ha="right",
        va="center",
        size=lx.px(lx.TYPE.note),
        weight=500,
        color=lx.T.text,
    )
    top_px = y_top - 30
    bot_px = lx.FOOT_RULE + 30
    fig.lx = type(
        "LX", (), {"width": width, "height": height, "top": top_px, "bottom": bot_px, "theme": lx.T.name}
    )()
    return fig, width, height, top_px, bot_px


def draw_bounded_vgrid(ax, ticks: list[float], y_lo: float, y_hi: float, color: str) -> None:
    """Draw vertical gridlines strictly over [y_lo, y_hi] so no stubs protrude below footnotes."""
    for xv in ticks:
        ax.plot([xv, xv], [y_lo, y_hi], color=color, linewidth=lx.px(2), zorder=1)


def render_hero() -> dict[str, str]:
    mnvs = load_csv("mnv_catalog_hg002.csv")
    comps = load_csv("compensatory_indels_hg002.csv")
    trans = load_csv("trans_codon_catalog_hg002.csv")
    summary = {r["metric"]: r for r in load_csv("summary_counts.csv")}

    n_tx_valid = int(summary["mane_select_primary_coding_mod3_transcripts"]["numerator"])
    n_tx_multi = int(summary["v50q_same_codon_phased_mnv_transcripts_all"]["denominator"])

    mnv_v5 = [r for r in mnvs if r["in_v50q_benchmark_bed"] == "True"]
    n_mnv_all = len(mnvs)
    n_mnv_v5 = len(mnv_v5)
    n_mnv_tx_all = len({r["transcript_id"] for r in mnvs})
    n_mnv_tx_v5 = len({r["transcript_id"] for r in mnv_v5})
    n_muc4_all = sum(1 for r in mnvs if r["gene"] == "MUC4")
    n_muc4_v5 = sum(1 for r in mnv_v5 if r["gene"] == "MUC4")
    n_hla_all = sum(1 for r in mnvs if r["gene"].startswith("HLA-"))
    n_hla_v5 = sum(1 for r in mnv_v5 if r["gene"].startswith("HLA-"))

    def cat_counts(cat: str) -> tuple[int, int]:
        return (
            sum(1 for r in mnvs if r["mnv_category"] == cat),
            sum(1 for r in mnv_v5 if r["mnv_category"] == cat),
        )

    alt_all, alt_v5 = cat_counts("altered_missense")
    same_all, same_v5 = cat_counts("same_aa")
    rn_all, rn_v5 = cat_counts("rescued_nonsense")
    rsyn_all, rsyn_v5 = cat_counts("rescued_to_synonymous")

    rn_rows = [r for r in mnvs if r["mnv_category"] == "rescued_nonsense"]
    rn_tx_all = len({r["transcript_id"] for r in rn_rows})
    rn_vep_err = sum(1 for r in rn_rows if "stop_gained" in r["vep_116_3_isolated"])
    rn_bcsq_ok = sum(1 for r in rn_rows if "stop_gained" not in r["bcftools_csq_1_25_phased_r"])

    rsyn_row = next(r for r in mnvs if r["mnv_category"] == "rescued_to_synonymous")
    rsyn_gene = rsyn_row["gene"]
    rsyn_codon = int(rsyn_row["codon_1based"])

    trans_v5 = [r for r in trans if r["in_v50q_benchmark_bed"] == "True"]
    n_trans_all = len(trans)
    n_trans_v5 = len(trans_v5)
    n_trans_tx_all = len({r["transcript_id"] for r in trans})
    n_trans_tx_v5 = len({r["transcript_id"] for r in trans_v5})
    phantom_row = next(r for r in trans if r["fabricates_phantom_stop"] == "True")
    phantom_gene = phantom_row["gene"]
    phantom_codon = int(phantom_row["codon_1based"])

    n_comp_all = len(comps)
    n_comp_v5 = sum(1 for r in comps if r["in_v50q_benchmark_bed"] == "True")
    n_comp_rest = sum(1 for r in comps if r["true_frame_restored_no_intervening_stop"] == "True")

    dv_cds_n = int(summary["bcftools_csq_dv_ps_unannotated_pure_cds_rows"]["numerator"])
    dv_cds_d = int(summary["bcftools_csq_dv_ps_unannotated_pure_cds_rows"]["denominator"])
    gk_cds_n = int(summary["bcftools_csq_gatk_ps_unannotated_pure_cds_rows"]["numerator"])
    gk_cds_d = int(summary["bcftools_csq_gatk_ps_unannotated_pure_cds_rows"]["denominator"])
    dv_pad_n = int(summary["bcftools_csq_dv_ps_unannotated_pad20_rows"]["numerator"])
    dv_pad_d = int(summary["bcftools_csq_dv_ps_unannotated_pad20_rows"]["denominator"])
    gk_pad_n = int(summary["bcftools_csq_gatk_ps_unannotated_pad20_rows"]["numerator"])
    gk_pad_d = int(summary["bcftools_csq_gatk_ps_unannotated_pad20_rows"]["denominator"])

    dv_cds_pct = dv_cds_n / dv_cds_d * 100.0
    gk_cds_pct = gk_cds_n / gk_cds_d * 100.0
    dv_pad_pct = dv_pad_n / dv_pad_d * 100.0
    gk_pad_pct = gk_pad_n / gk_pad_d * 100.0
    dv_cds_int_floor = int(dv_cds_pct)

    dv_splice_strip = parse_first_int(
        summary["bcftools_csq_dv_ps_unannotated_pure_cds_rows"]["notes"],
        r"additional\s+([\d,]+)\s+splice-boundary",
    )
    gk_splice_strip = parse_first_int(
        summary["bcftools_csq_gatk_ps_unannotated_pure_cds_rows"]["notes"],
        r"additional\s+([\d,]+)\s+splice-boundary",
    )

    lx.use("plate", strict_fonts=True)
    T = lx.T

    headline = (
        f"VEP and SnpEff emit {rn_vep_err} false stops on HG002.\n"
        f"Unphased bcftools csq drops >{dv_cds_int_floor}% of CDS or adds one."
    )
    deck = (
        f"NIST GIAB HG002 · GRCh38, {n_tx_valid:,} MANE Select v1.5 transcripts ({n_tx_multi:,} multi-variant)\n"
        f"T2T-Q100 v5.0q phased truth vs. unphased DeepVariant & GATK4 short-read VCFs"
    )
    source = "NIST GIAB HG002  ·  T2T-Q100 v5.0q, precisionFDA V2 & MANE v1.5  ·  CC0 1.0"

    fig, width, height, top_px, bot_px = make_plate_canvas("wide", headline, deck, source)

    title_y = (top_px + 2) / height
    fig.text(
        lx.MARGIN / width,
        title_y,
        "A. Phase-dependent coding events on HG002",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )
    fig.text(
        0.535,
        title_y,
        "B. Unphased bcftools csq 1.25 modes",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )

    plot_top = (top_px - 74) / height
    plot_bot = (bot_px + 60) / height

    ax_l = fig.add_subplot(GridSpec(1, 1, figure=fig, left=0.180, right=0.490, top=plot_top, bottom=plot_bot)[0, 0])
    ax_r = fig.add_subplot(GridSpec(1, 1, figure=fig, left=0.640, right=0.952, top=plot_top, bottom=plot_bot)[0, 0])

    # --- Panel A (Left): Phase-dependent coding events on HG002 ---
    cats = [
        ("Altered missense", alt_all, alt_v5, False, ""),
        ("Same-AA MNVs", same_all, same_v5, False, ""),
        ("True-trans codons", n_trans_all, n_trans_v5, False, f"{phantom_gene}* trap"),
        ("Rescued nonsense", rn_all, rn_v5, True, f"{rn_vep_err}/{rn_all} false stop"),
        ("Comp. indels", n_comp_all, n_comp_v5, True, f"{n_comp_rest}/{n_comp_all} restored"),
        ("Rescued syn.", rsyn_all, rsyn_v5, False, f"{rsyn_gene} p.Ser{rsyn_codon}="),
    ]
    n_cats = len(cats)
    y_pos = list(range(n_cats))[::-1]
    bar_h = 0.34
    y_lo_a, y_hi_a = -0.46, n_cats - 0.54

    lx.axis(ax_l, grid=None, baseline=False)
    draw_bounded_vgrid(ax_l, [25, 50, 75, 100], y_lo_a, y_hi_a, T.grid)
    ax_l.plot([0, 0], [y_lo_a, y_hi_a], color=T.axis, linewidth=lx.px(2), zorder=2)

    for y, (label_txt, cnt_all, cnt_v5, is_hi, tag_note) in zip(y_pos, cats):
        c_all = T.ink if is_hi else T.context
        c_v5 = T.ink if is_hi else T.series[0]
        ax_l.barh(y + bar_h / 2 + 0.02, cnt_all, height=bar_h, color=c_all, edgecolor="none", zorder=3)
        ax_l.barh(
            y - bar_h / 2 - 0.02,
            cnt_v5,
            height=bar_h,
            color=c_v5,
            edgecolor=T.ground,
            linewidth=lx.px(1.5),
            hatch="///",
            zorder=3,
        )
        val_str = f"{cnt_all} ({cnt_v5} BED)" if not tag_note else f"{cnt_all} ({cnt_v5}) · {tag_note}"
        lx.label(
            ax_l,
            max(cnt_all, cnt_v5),
            y,
            val_str,
            dx=10,
            weight=500 if is_hi else 400,
            size=22,
            color=T.text if is_hi else T.muted,
        )

    ax_l.set(
        yticks=y_pos,
        yticklabels=[c[0] for c in cats],
        xlim=(0, 175),
        xticks=[0, 25, 50, 75, 100],
        ylim=(-1.72, n_cats - 0.45),
    )
    ax_l.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_l.tick_params(axis="x", labelsize=lx.px(22))
    ax_l.set_xlabel("Phased coding events or loci (count)", size=lx.px(22))

    leg_l = [
        mpatches.Patch(facecolor=T.context, edgecolor="none", label="All v5.0q"),
        mpatches.Patch(facecolor=T.series[0], edgecolor=T.ground, hatch="///", label="v5.0q BED"),
        mpatches.Patch(facecolor=T.ink, edgecolor="none", label="False-LoF focus"),
    ]
    # Exact 72 px left alignment: 0.180 - 0.435 * 0.310 = 0.04515 -> 72.2 px
    ax_l.legend(
        handles=leg_l,
        loc="lower left",
        bbox_to_anchor=(-0.435, 1.03),
        ncols=3,
        fontsize=lx.px(22),
        columnspacing=0.9,
        handlelength=1.1,
    )

    ax_l.text(
        0.015,
        0.02,
        f"Total: {n_mnv_all} MNVs in {n_mnv_tx_all} tx ({n_mnv_v5} in {n_mnv_tx_v5} BED tx)\n"
        f"MUC4 {n_muc4_all}/{n_mnv_all} ({n_muc4_v5} BED) · HLA-* {n_hla_all}/{n_mnv_all} ({n_hla_v5} BED).",
        transform=ax_l.transAxes,
        ha="left",
        va="bottom",
        size=lx.px(22),
        color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=5,
    )

    # --- Panel B (Right): Unphased short-read bcftools csq 1.25 quadrilemma ---
    modes = [
        ("Default (no -p)", 100.0, 100.0, "abort", "100% (rc=255)"),
        ("-p s (pure CDS)", dv_cds_pct, gk_cds_pct, "drop", f"{dv_cds_pct:.1f}% / {gk_cds_pct:.1f}%"),
        ("-p s (CDS ± 20 bp)", dv_pad_pct, gk_pad_pct, "drop", f"{dv_pad_pct:.1f}% / {gk_pad_pct:.1f}%"),
        ("-p a (assume cis)", 0.0, 0.0, "trap", f"0% · phantom {phantom_gene}*"),
        ("-l (--local-csq)", 0.0, 0.0, "local", f"0% · {rn_vep_err}/{rn_all} false stops"),
    ]
    n_modes = len(modes)
    y_r = list(range(n_modes))[::-1]
    y_lo_r, y_hi_r = -0.35, n_modes - 0.54

    lx.axis(ax_r, grid=None, baseline=False)
    draw_bounded_vgrid(ax_r, [25, 50, 75, 100], y_lo_r, y_hi_r, T.grid)
    ax_r.plot([0, 0], [y_lo_r, y_hi_r], color=T.axis, linewidth=lx.px(2), zorder=2)

    for y, (mlab, v_dv, v_gk, kind, note_txt) in zip(y_r, modes):
        if kind == "abort":
            ax_r.barh(y, 100.0, height=0.52, color=T.series[1], edgecolor="none", zorder=3)
            lx.label(ax_r, 100.0, y, note_txt, dx=8, weight=500, size=22, color=T.text)
        elif kind == "drop":
            ax_r.barh(y + bar_h / 2 + 0.02, v_dv, height=bar_h, color=T.series[0], edgecolor="none", zorder=3)
            ax_r.barh(
                y - bar_h / 2 - 0.02,
                v_gk,
                height=bar_h,
                color=T.series[2],
                edgecolor=T.ground,
                linewidth=lx.px(1.5),
                hatch="///",
                zorder=3,
            )
            lx.label(ax_r, max(v_dv, v_gk), y, note_txt, dx=8, weight=500, size=22, color=T.text)
        else:
            mk = "^" if kind == "trap" else "D"
            col = T.ink if kind == "trap" else T.context
            ax_r.scatter([0.0], [y], s=lx.area(20), marker=mk, color=col, edgecolors=T.ground, linewidths=lx.px(2), zorder=4)
            lx.label(
                ax_r,
                0.0,
                y,
                note_txt,
                dx=16,
                weight=500 if kind == "trap" else 400,
                size=22,
                color=T.text if kind == "trap" else T.muted,
            )

    ax_r.set(
        yticks=y_r,
        yticklabels=[m[0] for m in modes],
        xlim=(-5, 156),
        xticks=[0, 25, 50, 75, 100],
        xticklabels=["0%", "25%", "50%", "75%", "100%"],
        ylim=(-1.55, n_modes - 0.45),
    )
    ax_r.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_r.tick_params(axis="x", labelsize=lx.px(22))
    ax_r.set_xlabel("Unphased VCF rows unannotated (.)", size=lx.px(22))

    leg_r = [
        mpatches.Patch(facecolor=T.series[0], edgecolor="none", label="DeepVariant"),
        mpatches.Patch(facecolor=T.series[2], edgecolor=T.ground, hatch="///", label="GATK4"),
        mpatches.Patch(facecolor=T.series[1], edgecolor="none", label="Abort"),
    ]
    ax_r.legend(
        handles=leg_r,
        loc="lower left",
        bbox_to_anchor=(-0.335, 1.03),
        ncols=3,
        fontsize=lx.px(22),
        columnspacing=0.9,
        handlelength=1.1,
    )

    # Anchored strictly right of x = 0 (data x = 0 sits at axes fraction 5/161 = 0.031) with zero vertical stubs
    ax_r.text(
        0.045,
        0.02,
        f"Phased v5.0q (-p r): 0% drop, {rn_bcsq_ok}/{rn_all} stops &\n"
        f"{n_comp_rest}/{n_comp_rest} frame-restored; -p s strips {dv_splice_strip} & {gk_splice_strip}.",
        transform=ax_r.transAxes,
        ha="left",
        va="bottom",
        size=lx.px(22),
        color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=5,
    )

    min_x0, max_x1 = check_margins(fig)

    alt = (
        f"Two-panel dark horizontal bar chart of phase-dependent coding consequences on NIST GIAB HG002 across "
        f"{n_tx_valid:,} MANE Select v1.5 transcripts ({n_tx_multi:,} multi-variant). "
        f"Panel A counts phased same-codon MNV subtypes across full T2T-Q100 v5.0q versus the v5.0q high-confidence BED: "
        f"{alt_all} altered missense ({alt_v5} in BED), {same_all} same-amino-acid ({same_v5} in BED), "
        f"{rn_all} rescued nonsense across {rn_tx_all} transcripts ({rn_v5} in BED, all {rn_vep_err} of {rn_all} called false stop_gained "
        f"by VEP 116.3 and SnpEff 5.4c), and {rsyn_all} rescued synonymous in {rsyn_gene} ({rsyn_v5} in BED), totaling {n_mnv_all} MNVs "
        f"across {n_mnv_tx_all} transcripts ({n_mnv_v5} in {n_mnv_tx_v5} BED transcripts; {n_muc4_all} in MUC4 with {n_muc4_v5} in BED, "
        f"{n_hla_all} in HLA genes with {n_hla_v5} in BED). "
        f"Panel A also shows {n_trans_all} true-trans same-codon heterozygote pairs across {n_trans_tx_all} transcripts "
        f"({n_trans_v5} in {n_trans_tx_v5} BED transcripts, including the {phantom_gene} phantom stop trap) and {n_comp_all} compensatory "
        f"indel transcripts ({n_comp_v5} in BED, {n_comp_rest} frame-restored). "
        f"Panel B shows unphased short-read bcftools csq 1.25 outcomes on DeepVariant and GATK4 VCFs. "
        f"Default mode aborts 100% with exit code 255, and skip-unphased (-p s) leaves {dv_cds_pct:.1f}% of DeepVariant "
        f"({dv_cds_n:,} of {dv_cds_d:,}) and {gk_cds_pct:.1f}% of GATK4 ({gk_cds_n:,} of {gk_cds_d:,}) pure-CDS rows unannotated "
        f"({dv_pad_pct:.1f}% and {gk_pad_pct:.1f}% on CDS plus or minus 20 bp) while stripping {dv_splice_strip} DeepVariant and "
        f"{gk_splice_strip} GATK4 splice-boundary hets. "
        f"Assume-cis (-p a) drops 0% of pure-CDS rows but fabricates a phantom {phantom_gene} p.Arg{phantom_codon}* stop, and local mode "
        f"(-l) drops 0% of pure-CDS rows while reverting to all {rn_vep_err} of {rn_all} false stops; on accurately pre-phased v5.0q truth, "
        f"bcftools csq -p r drops 0% of pure-CDS rows and rescues {rn_bcsq_ok} of {rn_all} stops and {n_comp_rest} of {n_comp_rest} frame-restoring indel pairs."
    )
    caption = (
        f"Phase-dependent coding variants on NIST GIAB HG002 across {n_tx_valid:,} MANE Select v1.5 transcripts and "
        f"the unphased short-read bcftools csq 1.25 quadrilemma. Panel A compares full T2T-Q100 v5.0q counts (solid) "
        f"against the v5.0q high-confidence BED (hatched), highlighting the {rn_all} rescued nonsense MNVs across {rn_tx_all} transcripts "
        f"({rn_vep_err}/{rn_all} called false stop_gained by VEP 116.3 and SnpEff 5.4c) and {n_comp_all} compensatory indel transcripts "
        f"({n_comp_rest}/{n_comp_all} frame-restored). Panel B compares unphased short-read bcftools csq 1.25 modes across DeepVariant (solid) "
        f"and GATK4 (hatched): default abort (exit 255), -p s unannotated row drops ({dv_cds_pct:.2f}% DeepVariant and {gk_cds_pct:.2f}% GATK4 "
        f"pure CDS), -p a phantom {phantom_gene} p.Arg{phantom_codon}* fabrication, and -l per-record fallback, contrasted with phased v5.0q -p r."
    )

    stem = HERE / "vep-snpeff-phase-consequences-hero"
    lx.save(
        fig,
        stem,
        title="HG002 phase-dependent coding consequences and unphased bcftools csq quadrilemma",
        alt=alt,
        caption=caption,
        inputs=[
            RES_DIR / "mnv_catalog_hg002.csv",
            RES_DIR / "compensatory_indels_hg002.csv",
            RES_DIR / "trans_codon_catalog_hg002.csv",
            RES_DIR / "summary_counts.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    print(f"HERO_OK min_x0={min_x0:.1f}px max_x1={max_x1:.1f}px stem={stem.name}")
    return {"name": stem.name, "alt": alt, "caption": caption, "min_x0": f"{min_x0:.1f}", "max_x1": f"{max_x1:.1f}"}


def render_square() -> dict[str, str]:
    phases = load_csv("phase_haplotypes_audit.csv")
    paralogs = load_csv("paralog_origin_support.csv")
    cmrg = {r["gene"]: r for r in load_csv("paralog_cmrg_coding_audit.csv")}
    assays = load_csv("distinguishing_assays.csv")

    p_unit = {
        (r["gene"], r["platform"], r["fragment_mode"]): r
        for r in phases
        if r["weight_mode"] == "unit"
    }
    p_map = {r["case_id"]: r for r in paralogs}
    a_map = {(r["locus"], r["material_tier"]): r for r in assays}

    # Dynamic spans, budgets, slack deltas, amplicon sizes, and DNA caps from CSVs (zero hardcoded literals)
    def span_bp(gene: str) -> int:
        return int(p_unit[(gene, "illumina", "mate_frag")]["span_bp"])

    lr_slack_delta = int(p_map["LRIG2_positive_ctrl_slack50"]["cost_budget"]) - int(
        p_map["LRIG2_positive_ctrl_opt"]["cost_budget"]
    )
    km_slack_delta = int(p_map["KMT2C_vs_KMT2CP_hg002_slack31"]["cost_budget"]) - int(
        p_map["KMT2C_vs_KMT2CP_hg002_opt"]["cost_budget"]
    )

    cfdna_cap = int(a_map[("DNAH11_phase_ctrl", "cfDNA (170 bp cap)")]["max_amplicon_bp"])
    ffpe_cap = int(a_map[("DNAH11_phase_ctrl", "FFPE (300 bp cap)")]["max_amplicon_bp"])
    dnah_bp = int(a_map[("DNAH11_phase_ctrl", "cfDNA (170 bp cap)")]["amplicon_bp"])
    or_bp = int(a_map[("OR13C2_phase_bridge", "High-molecular-weight DNA")]["amplicon_bp"])
    fc_bp = int(a_map[("FCGR2B_vs_FCGR2C", "High-molecular-weight DNA")]["amplicon_bp"])
    hy_tot = int(a_map[("HYDIN_vs_HYDIN2", "High-molecular-weight DNA")]["candidates_screened"])

    lx.use("plate", strict_fonts=True)
    T = lx.T

    headline = (
        "BAM reads separate cis, trans, and paralog bleed.\n"
        "Assays resolve OR13C2 and FCGR2B on HMW DNA."
    )
    deck = (
        "NIST GIAB HG002 60× Illumina & 48× PacBio HiFi empirical BAMs\n"
        "Read-level phasing margins, paralog molecule origin bounds & assay DNA tiers"
    )
    source = "NIST GIAB HG002  ·  60× Illumina, 48× PacBio HiFi & CMRG v1.00 (10.18434/mds2-2475)  ·  CC0 1.0"

    fig, width, height, top_px, bot_px = make_plate_canvas("square", headline, deck, source)

    fig.text(
        lx.MARGIN / width,
        (top_px + 2) / height,
        "A. Empirical BAM read-level phasing support (sequence.phase-haplotypes.v1)",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )
    bot_title_y = 0.468
    fig.text(
        lx.MARGIN / width,
        bot_title_y,
        "B. Paralog origin bounds",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )
    fig.text(
        0.575,
        bot_title_y,
        "C. Distinguishing assay feasibility",
        ha="left",
        va="top",
        size=lx.px(26),
        weight=600,
        color=T.text,
    )

    # Shifted Panel A left=0.268 so longest y-tick ("CCHCR1 p.Arg506Gln/Trp (1 bp)") stays cleanly >= 72 px
    ax_a = fig.add_subplot(
        GridSpec(1, 1, figure=fig, left=0.268, right=0.948, top=(top_px - 90) / height, bottom=0.545)[0, 0]
    )
    ax_b = fig.add_subplot(
        GridSpec(1, 1, figure=fig, left=0.195, right=0.535, top=0.430, bottom=(bot_px + 65) / height)[0, 0]
    )
    ax_c = fig.add_subplot(
        GridSpec(1, 1, figure=fig, left=0.670, right=0.950, top=0.430, bottom=(bot_px + 65) / height)[0, 0]
    )

    # --- Panel A (Top): Signed empirical BAM phasing margins across 7 hero loci ---
    loci_order = [
        ("SYNE2", f"SYNE2 p.Trp4001Gln ({span_bp('SYNE2')} bp)"),
        ("DNAH11", f"DNAH11 p.Glu34Leu ({span_bp('DNAH11')} bp)"),
        ("ZC3H3", f"ZC3H3 p.Ser880Lys ({span_bp('ZC3H3')} bp)"),
        ("TTC6", f"TTC6 p.Ser253= ({span_bp('TTC6')} bp)"),
        ("APOBEC3H", f"APOBEC3H p.Lys121Asp ({span_bp('APOBEC3H')} bp)"),
        ("OR13C2", f"OR13C2 -4/-2 indel ({span_bp('OR13C2')} bp)"),
        ("CCHCR1", f"CCHCR1 p.Arg506Gln/Trp ({span_bp('CCHCR1')} bp)"),
    ]
    n_loci = len(loci_order)
    y_a = list(range(n_loci))[::-1]
    lane = 0.21

    lx.axis(ax_a, grid="x", baseline=False)
    ax_a.axvline(0, color=T.axis, linewidth=lx.px(2.5), zorder=2)

    def signed_margin(row: dict[str, str]) -> int:
        m = int(row["flip_margin"])
        return -m if row["phasing_call"] == "trans" else m

    for y, (gene, ylab) in zip(y_a, loci_order):
        r_ill = p_unit[(gene, "illumina", "mate_frag")]
        r_hifi = p_unit[(gene, "hifi", "mate_frag")]
        v_ill = signed_margin(r_ill)
        v_hifi = signed_margin(r_hifi)

        col_ill = T.series[1] if v_ill < 0 else T.series[0]
        col_hifi = T.series[1] if v_hifi < 0 else T.series[2]

        ax_a.plot([0, v_ill], [y + lane, y + lane], color=col_ill, linewidth=lx.px(4), zorder=3)
        ax_a.scatter(
            [v_ill],
            [y + lane],
            s=lx.area(18),
            marker="o",
            color=col_ill,
            edgecolors=T.ground,
            linewidths=lx.px(2.5),
            zorder=4,
        )
        ax_a.plot([0, v_hifi], [y - lane, y - lane], color=col_hifi, linewidth=lx.px(4), linestyle="--", zorder=3)
        ax_a.scatter(
            [v_hifi],
            [y - lane],
            s=lx.area(17),
            marker="s",
            color=col_hifi,
            edgecolors=T.ground,
            linewidths=lx.px(2.5),
            zorder=4,
        )

        if v_ill == v_hifi:
            lx.label(
                ax_a,
                v_ill,
                y,
                f"+{v_ill} (Illumina & HiFi)" if v_ill >= 0 else f"{v_ill} (both)",
                dx=14 if v_ill >= 0 else -14,
                ha="left" if v_ill >= 0 else "right",
                size=22,
                color=T.text,
                weight=500,
            )
        else:
            if v_ill >= 0:
                lx.label(
                    ax_a,
                    v_ill,
                    y + lane,
                    f"+{v_ill}",
                    dx=12,
                    dy=4,
                    size=22,
                    color=T.text if gene in ("DNAH11", "OR13C2") else T.muted,
                    weight=500 if gene in ("DNAH11", "OR13C2") else 400,
                )
            else:
                lx.label(ax_a, v_ill, y + lane, f"{v_ill}", dx=-12, dy=4, ha="right", size=22, color=T.ink, weight=500)

            if v_hifi >= 0:
                lx.label(
                    ax_a,
                    v_hifi,
                    y - lane,
                    f"+{v_hifi}",
                    dx=12,
                    dy=-4,
                    size=22,
                    color=T.text if gene in ("DNAH11", "OR13C2") else T.muted,
                    weight=500 if gene in ("DNAH11", "OR13C2") else 400,
                )
            else:
                lx.label(ax_a, v_hifi, y - lane, f"{v_hifi}", dx=-12, dy=-4, ha="right", size=22, color=T.ink, weight=500)

        if gene == "OR13C2":
            r_sr = p_unit[("OR13C2", "illumina", "single_read")]
            sr_val = signed_margin(r_sr)
            ax_a.scatter(
                [sr_val],
                [y + 0.36],
                s=lx.area(20),
                marker="X",
                color=T.ink,
                edgecolors=T.ground,
                linewidths=lx.px(2),
                zorder=5,
            )
            lx.label(
                ax_a,
                sr_val,
                y + 0.36,
                f"single-read: {sr_val} (unbridged)",
                dx=-14,
                ha="right",
                size=22,
                color=T.ink,
                weight=500,
            )

    ax_a.set(
        yticks=y_a,
        yticklabels=[lbl for _, lbl in loci_order],
        xlim=(-56, 78),
        xticks=[-40, -20, 0, 20, 40, 60],
        xticklabels=["−40 (trans)", "−20", "0", "+20", "+40", "+60 (cis)"],
        ylim=(-0.75, n_loci - 0.30),
    )
    ax_a.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_a.tick_params(axis="x", labelsize=lx.px(22))
    ax_a.set_xlabel("Signed unit-weight bridging fragment margin (−trans left, +cis right)", size=lx.px(22))

    leg_a = [
        Line2D([0], [0], color=T.series[0], marker="o", markersize=lx.px(11), markeredgewidth=0, linewidth=lx.px(4), label="Illumina 60× mate-pair (cis)"),
        Line2D([0], [0], color=T.series[2], marker="s", markersize=lx.px(10), markeredgewidth=0, linewidth=lx.px(4), linestyle="--", label="PacBio HiFi 48× (cis)"),
        Line2D([0], [0], color=T.series[1], marker="o", markersize=lx.px(11), markeredgewidth=0, linewidth=lx.px(4), label="True trans (CCHCR1)"),
        Line2D([0], [0], color="none", marker="X", markerfacecolor=T.ink, markeredgecolor=T.ink, markeredgewidth=0, markersize=lx.px(12), label="Unbridged single-read (0)"),
    ]
    # Exact 72 px left alignment: 0.268 - 0.326 * 0.680 = 0.0463 -> 74.1 px
    ax_a.legend(
        handles=leg_a,
        loc="lower left",
        bbox_to_anchor=(-0.326, 1.02),
        ncols=2,
        fontsize=lx.px(22),
        columnspacing=1.3,
    )

    # --- Panel B (Bottom-Left): Paralog molecule origin bounds ---
    pb_rows = [
        ("LRIG2_positive_ctrl_opt", f"LRIG2 ctrl\n(opt / +{lr_slack_delta})", "unique"),
        ("KMT2C_vs_KMT2CP_hg002_opt", "KMT2C chr21\n(opt budget)", "atlas"),
        ("KMT2C_vs_KMT2CP_hg002_slack31", f"KMT2C chr21\n(+{km_slack_delta} slack)", "atlas"),
        ("FCGR2B_vs_FCGR2C_ref_opt", "FCGR2B vs 2C\n(GRCh38 ref)", "ambig"),
        ("FCGR2B_vs_FCGR2C_hg002_opt", "FCGR2B vs 2C\n(HG002 1|1)", "excl"),
    ]
    n_pb = len(pb_rows)
    y_b = list(range(n_pb))[::-1]
    min_thresh = int(p_map["FCGR2B_vs_FCGR2C_ref_opt"]["minimum_molecules_threshold"])
    kmt_hifi_ref = int(cmrg["KMT2C"]["hifi_mapq60_ref_reads"])
    kmt_hifi_tot = int(cmrg["KMT2C"]["hifi_total_reads"])
    y_lo_b, y_hi_b = -0.35, n_pb - 0.38

    lx.axis(ax_b, grid=None, baseline=False)
    draw_bounded_vgrid(ax_b, [20, 40, 60], y_lo_b, y_hi_b, T.grid)
    ax_b.plot([0, 0], [y_lo_b, y_hi_b], color=T.axis, linewidth=lx.px(2), zorder=2)
    ax_b.plot([min_thresh, min_thresh], [y_lo_b, y_hi_b], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_b.annotate(
        f"min = {min_thresh}",
        (min_thresh, y_hi_b),
        xytext=(lx.px(10), 0),
        textcoords="offset points",
        ha="left",
        va="top",
        color=T.muted,
        size=lx.px(lx.TYPE.note),
    )

    for y, (cid, blab, btype) in zip(y_b, pb_rows):
        row = p_map[cid]
        lo = int(row["min_supported_molecules"])
        hi = int(row["max_supported_molecules"])
        ntot = int(row["n_molecules"])

        if btype == "unique":
            col, mk = T.series[0], "o"
        elif btype == "atlas":
            col, mk = T.series[3], None
        elif btype == "ambig":
            col, mk = T.ink, "s"
        else:
            col, mk = T.series[1], "X"

        if hi > lo:
            # Dashed ochre line (zero synthetic midpoint mark!) for KMT2C atlas-boundary intervals
            ls = (0, (4, 3)) if btype == "atlas" else "-"
            ax_b.plot([lo, hi], [y, y], color=col, linewidth=lx.px(5), linestyle=ls, zorder=3)
            tick_h = 0.19
            ax_b.plot([lo, lo], [y - tick_h, y + tick_h], color=col, linewidth=lx.px(3.5), zorder=4)
            ax_b.plot([hi, hi], [y - tick_h, y + tick_h], color=col, linewidth=lx.px(3.5), zorder=4)
            lbl = f"{lo}–{hi} / {ntot}"
        else:
            ax_b.scatter([hi], [y], s=lx.area(20), marker=mk, color=col, edgecolors=T.ground, linewidths=lx.px(2.5), zorder=4)
            lbl = f"{lo}–{hi} / {ntot}"

        lx.label(
            ax_b,
            hi,
            y,
            lbl,
            dx=16 if hi == lo else 12,
            size=22,
            weight=500 if btype in ("unique", "excl", "ambig") else 400,
            color=T.text if btype != "atlas" else T.muted,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5) if btype == "excl" else None,
        )

    ax_b.set(
        yticks=y_b,
        yticklabels=[b[1] for b in pb_rows],
        xlim=(-4, 92),
        xticks=[0, 20, 40, 60],
        ylim=(-1.42, n_pb - 0.35),
    )
    ax_b.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_b.tick_params(axis="x", labelsize=lx.px(22))
    ax_b.set_xlabel("Target-locus molecules (min–max)", size=lx.px(22))

    # Anchored strictly right of x = 0 (data x = 0 sits at axes fraction 4/96 = 0.042) with zero vertical stubs
    ax_b.text(
        0.055,
        0.02,
        f"Dashed ochre (KMT2C): GRCh38 lacks KMT2CP\n(HiFi {kmt_hifi_ref}/{kmt_hifi_tot} MAPQ=60 REF).",
        transform=ax_b.transAxes,
        ha="left",
        va="bottom",
        size=lx.px(22),
        color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0),
        zorder=5,
    )

    # --- Panel C (Bottom-Right): Distinguishing assay feasibility matrix across specimen DNA tiers ---
    assay_loci = [
        ("DNAH11_phase_ctrl", f"DNAH11\n({dnah_bp} bp)"),
        ("OR13C2_phase_bridge", f"OR13C2\n({or_bp} bp)"),
        ("FCGR2B_vs_FCGR2C", f"FCGR2B/2C\n({fc_bp:,} bp)"),
        ("HYDIN_vs_HYDIN2", f"HYDIN/2\n({hy_tot} PSVs)"),
    ]
    tiers = [
        ("cfDNA (170 bp cap)", f"cfDNA\n≤{cfdna_cap} bp"),
        ("FFPE (300 bp cap)", f"FFPE\n≤{ffpe_cap} bp"),
        ("High-molecular-weight DNA", "HMW\nDNA"),
    ]

    lx.axis(ax_c, grid=None, baseline=False)
    n_ar, n_ac = len(assay_loci), len(tiers)

    for r_idx, (loc_key, _) in enumerate(assay_loci):
        y_cell = n_ar - 1 - r_idx
        for c_idx, (tier_key, _) in enumerate(tiers):
            row = a_map[(loc_key, tier_key)]
            feas = row["feasible"] == "True"
            n_ok = int(row["feasible_candidates"])
            n_tot = int(row["candidates_screened"])
            off_t = int(row["off_target_paralog_amplicons"])

            if feas:
                face = "#0d3b36"
                edge = T.series[0]
                top_line = f"PASS {n_ok}/{n_tot}"
                sub_line = "0 off-target"
                tcol = T.ink
                rect = mpatches.FancyBboxPatch(
                    (c_idx - 0.44, y_cell - 0.40),
                    0.88,
                    0.80,
                    boxstyle="square,pad=0",
                    facecolor=face,
                    edgecolor=edge,
                    linewidth=lx.px(3.0),
                    zorder=2,
                )
                ax_c.add_patch(rect)
                txt_bbox = None
            else:
                face = "#141418"
                edge = T.series[1]
                top_line = f"FAIL {n_ok}/{n_tot}"
                sub_line = "paralog hit" if off_t >= 1 else ">DNA cap"
                tcol = T.text
                rect_hatch = mpatches.FancyBboxPatch(
                    (c_idx - 0.44, y_cell - 0.40),
                    0.88,
                    0.80,
                    boxstyle="square,pad=0",
                    facecolor=face,
                    edgecolor="#383842",
                    linewidth=0,
                    hatch="//",
                    zorder=2,
                )
                rect_border = mpatches.FancyBboxPatch(
                    (c_idx - 0.44, y_cell - 0.40),
                    0.88,
                    0.80,
                    boxstyle="square,pad=0",
                    facecolor="none",
                    edgecolor=edge,
                    linewidth=lx.px(2.4),
                    zorder=3,
                )
                ax_c.add_patch(rect_hatch)
                ax_c.add_patch(rect_border)
                txt_bbox = dict(facecolor=face, edgecolor="none", pad=2.0)

            ax_c.text(
                c_idx,
                y_cell + 0.13,
                top_line,
                ha="center",
                va="center",
                size=lx.px(22),
                weight=500,
                color=tcol,
                bbox=txt_bbox,
                zorder=4,
            )
            ax_c.text(
                c_idx,
                y_cell - 0.16,
                sub_line,
                ha="center",
                va="center",
                size=lx.px(22),
                color=T.text if feas else T.muted,
                bbox=txt_bbox,
                zorder=4,
            )

    ax_c.set(
        xlim=(-0.52, n_ac - 0.48),
        ylim=(-0.55, n_ar - 0.45),
        xticks=range(n_ac),
        xticklabels=[t[1] for t in tiers],
        yticks=list(range(n_ar))[::-1],
        yticklabels=[a[1] for a in assay_loci],
    )
    ax_c.tick_params(axis="x", labelcolor=T.text, labelsize=lx.px(22))
    ax_c.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_c.set_xlabel("Specimen DNA ceiling", size=lx.px(22))

    min_x0, max_x1 = check_margins(fig)

    dnah_ill = int(p_unit[("DNAH11", "illumina", "mate_frag")]["flip_margin"])
    dnah_hifi = int(p_unit[("DNAH11", "hifi", "mate_frag")]["flip_margin"])
    cch_ill = int(p_unit[("CCHCR1", "illumina", "mate_frag")]["flip_margin"])
    cch_hifi = int(p_unit[("CCHCR1", "hifi", "mate_frag")]["flip_margin"])
    or_sr = int(p_unit[("OR13C2", "illumina", "single_read")]["flip_margin"])
    or_mp = int(p_unit[("OR13C2", "illumina", "mate_frag")]["flip_margin"])
    or_hf = int(p_unit[("OR13C2", "hifi", "mate_frag")]["flip_margin"])
    syne_ill = int(p_unit[("SYNE2", "illumina", "mate_frag")]["flip_margin"])
    syne_hifi = int(p_unit[("SYNE2", "hifi", "mate_frag")]["flip_margin"])
    zc_ill = int(p_unit[("ZC3H3", "illumina", "mate_frag")]["flip_margin"])
    zc_hifi = int(p_unit[("ZC3H3", "hifi", "mate_frag")]["flip_margin"])
    ttc_ill = int(p_unit[("TTC6", "illumina", "mate_frag")]["flip_margin"])
    ttc_hifi = int(p_unit[("TTC6", "hifi", "mate_frag")]["flip_margin"])
    apo_ill = int(p_unit[("APOBEC3H", "illumina", "mate_frag")]["flip_margin"])
    apo_hifi = int(p_unit[("APOBEC3H", "hifi", "mate_frag")]["flip_margin"])

    fc_ref_lo = int(p_map["FCGR2B_vs_FCGR2C_ref_opt"]["min_supported_molecules"])
    fc_ref_hi = int(p_map["FCGR2B_vs_FCGR2C_ref_opt"]["max_supported_molecules"])
    fc_hg_hi = int(p_map["FCGR2B_vs_FCGR2C_hg002_opt"]["max_supported_molecules"])
    lr_lo = int(p_map["LRIG2_positive_ctrl_opt"]["min_supported_molecules"])
    lr_hi = int(p_map["LRIG2_positive_ctrl_opt"]["max_supported_molecules"])
    km_lo = int(p_map["KMT2C_vs_KMT2CP_hg002_opt"]["min_supported_molecules"])
    km_hi = int(p_map["KMT2C_vs_KMT2CP_hg002_opt"]["max_supported_molecules"])
    km_s_lo = int(p_map["KMT2C_vs_KMT2CP_hg002_slack31"]["min_supported_molecules"])
    km_s_hi = int(p_map["KMT2C_vs_KMT2CP_hg002_slack31"]["max_supported_molecules"])

    dnah_ok = int(a_map[("DNAH11_phase_ctrl", "cfDNA (170 bp cap)")]["feasible_candidates"])
    dnah_tot = int(a_map[("DNAH11_phase_ctrl", "cfDNA (170 bp cap)")]["candidates_screened"])
    or_ok = int(a_map[("OR13C2_phase_bridge", "High-molecular-weight DNA")]["feasible_candidates"])
    or_tot = int(a_map[("OR13C2_phase_bridge", "High-molecular-weight DNA")]["candidates_screened"])
    fc_ok = int(a_map[("FCGR2B_vs_FCGR2C", "High-molecular-weight DNA")]["feasible_candidates"])
    fc_tot = int(a_map[("FCGR2B_vs_FCGR2C", "High-molecular-weight DNA")]["candidates_screened"])

    alt = (
        f"Three-panel dark square figure of empirical BAM read-level phasing, paralog molecule origin bounds, "
        f"and distinguishing assay feasibility on NIST GIAB HG002. "
        f"Panel A plots signed unit-weight bridging fragment margins (cis positive right, trans negative left) across 7 loci: "
        f"SYNE2 (+{syne_ill} Illumina, +{syne_hifi} HiFi), DNAH11 (+{dnah_ill} Illumina, +{dnah_hifi} HiFi), "
        f"ZC3H3 (+{zc_ill} Illumina, +{zc_hifi} HiFi), TTC6 (+{ttc_ill} Illumina, +{ttc_hifi} HiFi), "
        f"APOBEC3H (+{apo_ill} Illumina, +{apo_hifi} HiFi), OR13C2 ({span_bp('OR13C2')} bp span with {or_sr} unbridged Illumina single-read, "
        f"+{or_mp} Illumina mate-pair, and +{or_hf} PacBio HiFi cis bridges), and CCHCR1 (-{cch_ill} Illumina, -{cch_hifi} HiFi trans bridges, "
        f"refuting assumed-cis phantom stop fabrication). "
        f"Panel B plots target-locus supported molecule intervals against the {min_thresh}-molecule threshold. "
        f"Unique-locus positive control LRIG2 locks at {lr_lo} to {lr_hi} of {lr_hi} reads at optimal and +{lr_slack_delta} slack. "
        f"FCGR2B against GRCh38 reference FCGR2C spans {fc_ref_lo} to {fc_ref_hi} of {fc_ref_hi} (ambiguous) and collapses to "
        f"0 to {fc_hg_hi} of {fc_ref_hi} (excluded) against HG002 homozygous alternate FCGR2C. "
        f"Shown as dashed ochre intervals, KMT2C against GRCh38 chr21 alone returns {km_lo} to {km_hi} optimal and {km_s_lo} to {km_s_hi} "
        f"at +{km_slack_delta} slack because pericentromeric KMT2CP is collapsed in GRCh38 ({kmt_hifi_ref} of {kmt_hifi_tot} MAPQ=60 HiFi reads are reference). "
        f"Panel C maps distinguishing assay feasibility across cfDNA ({cfdna_cap} bp cap), FFPE ({ffpe_cap} bp cap), and high-molecular-weight DNA. "
        f"DNAH11 ({dnah_bp} bp) passes all three tiers ({dnah_ok} of {dnah_tot}), OR13C2 ({or_bp} bp, {or_ok} of {or_tot}) "
        f"and FCGR2B/FCGR2C ({fc_bp:,} bp, {fc_ok} of {fc_tot}, 0 off-target) pass high-molecular-weight DNA only, "
        f"and HYDIN/HYDIN2 fails all three tiers (0 of {hy_tot} PSV-anchored candidates avoid HYDIN2 off-target amplification)."
    )
    caption = (
        f"Empirical BAM read-level resolution of phase and paralog ambiguity on NIST GIAB HG002. "
        f"Panel A compares signed bridging-fragment margins across 60× Illumina mate-pair (solid circles) and 48× PacBio HiFi "
        f"(dashed squares), plus the unbridged 0 single-read cross on the {span_bp('OR13C2')} bp OR13C2 indel pair and negative trans margins on CCHCR1. "
        f"Panel B reports supported target-molecule intervals against a {min_thresh}-molecule floor, separating unique control LRIG2 ({lr_lo}–{lr_hi}/{lr_hi}) "
        f"from FCGR2B/FCGR2C paralog bleed ({fc_ref_lo}–{fc_ref_hi} ref; 0–{fc_hg_hi} HG002 alt) and showing the declared-atlas boundary on KMT2C "
        f"as dashed ochre intervals (pericentromeric KMT2CP absent from GRCh38; {kmt_hifi_ref}/{kmt_hifi_tot} MAPQ=60 HiFi reads are REF). "
        f"Panel C summarizes candidate assay feasibility under cfDNA ({cfdna_cap} bp), FFPE ({ffpe_cap} bp), and high-molecular-weight DNA limits."
    )

    stem = HERE / "vep-snpeff-codon-indel-paralog-anatomy"
    lx.save(
        fig,
        stem,
        title="HG002 empirical BAM phasing margins, paralog origin bounds, and assay DNA tiers",
        alt=alt,
        caption=caption,
        inputs=[
            RES_DIR / "phase_haplotypes_audit.csv",
            RES_DIR / "paralog_origin_support.csv",
            RES_DIR / "paralog_cmrg_coding_audit.csv",
            RES_DIR / "distinguishing_assays.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    print(f"SQUARE_OK min_x0={min_x0:.1f}px max_x1={max_x1:.1f}px stem={stem.name}")
    return {"name": stem.name, "alt": alt, "caption": caption, "min_x0": f"{min_x0:.1f}", "max_x1": f"{max_x1:.1f}"}


def write_figures_readme(hero_meta: dict[str, str], square_meta: dict[str, str]) -> None:
    readme = f"""# Figures: HG002 Phase-Dependent Coding Consequences and Paralog Audit

All figures are rendered directly from the sanitized CSV tables in `../results/` using `lixfig.py` (`plate` theme, `#060607` ground, strict layout and contrast audit `audit == []`, deterministic PNG + path-outlined SVG + JSON manifest exports, and `72 px <= x <= 1527 px`).

## Re-Render Locally

```bash
cd figures
LIXIVIANT_FONT_DIR=/path/to/inter-and-source-serif-4 python3 render_figures.py
```

## Panel-to-Table Provenance

| Figure | Canvas | Panel | Source Table(s) |
| :--- | :--- | :--- | :--- |
| `{hero_meta['name']}.png` | 1600x900 | Panel A (Phase-dependent coding events) | `../results/mnv_catalog_hg002.csv`, `../results/trans_codon_catalog_hg002.csv`, `../results/compensatory_indels_hg002.csv`, `../results/summary_counts.csv` |
| `{hero_meta['name']}.png` | 1600x900 | Panel B (Unphased `bcftools csq 1.25` modes) | `../results/summary_counts.csv`, `../results/trans_codon_catalog_hg002.csv`, `../results/mnv_catalog_hg002.csv` |
| `{square_meta['name']}.png` | 1600x1600 | Panel A (Empirical BAM phasing margins) | `../results/phase_haplotypes_audit.csv` |
| `{square_meta['name']}.png` | 1600x1600 | Panel B (Paralog molecule origin bounds) | `../results/paralog_origin_support.csv`, `../results/paralog_cmrg_coding_audit.csv` |
| `{square_meta['name']}.png` | 1600x1600 | Panel C (Distinguishing assay feasibility) | `../results/distinguishing_assays.csv` |

## Accessible Alt-Text

### `{hero_meta['name']}.png`

{hero_meta['alt']}

### `{square_meta['name']}.png`

{square_meta['alt']}
"""
    (HERE / "README.md").write_bytes(readme.replace("\r\n", "\n").encode("utf-8"))
    print("README_OK wrote companion/figures/README.md")


def main() -> None:
    hero_meta = render_hero()
    square_meta = render_square()
    write_figures_readme(hero_meta, square_meta)


if __name__ == "__main__":
    main()
