#!/usr/bin/env python3
"""Render dark-plate publication figures for the compound-heterozygote MEC slack study.

Reads strictly from frozen sanitized tables under ../data/ and exports deterministic
PNG, SVG (path-outlined), and JSON manifests via lixfig (strict=True, audit == []).

Run:
    python -B render_figures.py
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
sys.path.insert(0, str(HERE))
import lixfig as lx  # noqa: E402


HERO_ALT = (
    "Two-panel dark-plate comparison of read-backed phasing fragility across 101 PS-bridged "
    "clinical genes (14,374 coding and canonical-splice pairs) in NIST GIAB HG002 at Illumina "
    "29.39x and PacBio HiFi 9.44x against T2T-Q100 v5.0q. Panel A plots exact MEC read flip "
    "margins for six single-read clinical cuts against two locked positive controls: FLG "
    "(90 pairs across a 15x6 Q26 cut), KCNH2 (591 bp, Q34), and KNG1 (2.8 kb, Q40) sit at "
    "1 read despite HapCUT2 PQ 100 (plus 1 NACA pair, totaling 93 of 199 fragile unit pairs), "
    "NACA sits at 1 read across all 4 of 4 audited non-MUC1 WhatsHap switch errors, CYP2D6 "
    "splice (Q24) and TUBGCP6 HiFi (24.4 kb, Q29) sit at 1 read, whereas positive controls "
    "NAT2 (Illumina) and GAA (HiFi 9.44x and 13.90x) lock at 5 and 10 reads. Panel B separates "
    "Illumina 3-stratum switch-error rates (0 to 15% scale) from HiFi 9.44x true-Phred rates "
    "(0 to 100% scale) for fragile calls versus locked calls: outside MUC1, WhatsHap catches "
    "4 of 176 (2.27%, all NACA) versus 0 of 281 locked while HapCUT2 shows 0 of 137 versus "
    "0 of 520; on T2T-CMRG consensus and all 104 genes, MUC1 drives Illumina HapCUT2 ratios "
    "(8.54% vs 1.50% unit; 11.11% vs 2.87% Phred); on HiFi 9.44x, 15 of 19 (78.95%, all from "
    "1 DSPP indel at PQ 24) fragile calls err versus 32 of 927 (3.45%) locked."
)

HERO_CAPTION = (
    "Single-read phasing bridges hide behind HapCUT2 PQ 100 and single PS blocks across "
    "clinical genes in NIST GIAB HG002, and 1-read or Q30 MEC slack isolates fragile calls "
    "across truth strata. Panel A shows exact MEC read flip margins for six single-read clinical "
    "cuts (FLG 90 pairs = 15x6 at Q26, KCNH2 591 bp at Q34, KNG1 2.8 kb at Q40, NACA 4 of 4 "
    "WhatsHap switch errors, CYP2D6 splice at Q24, and TUBGCP6 24.4 kb HiFi at Q29) beside "
    "locked positive controls NAT2 (5 reads on Illumina 29.39x) and GAA (5 reads at HiFi 9.44x, "
    "10 reads at 13.90x); dashed line marks the 1-read slack cutoff. Panel B compares switch-error "
    "rates against T2T-HG002-Q100 v5.0q for fragile (margin 1 read or 1 to 30 Phred, excluding "
    "exact 0-margin ties; filled coral triangles) versus locked (>2 reads or >60 Phred; hollow "
    "teal circles) pairs across non-MUC1, T2T-CMRG consensus, and all 104 genes on Illumina "
    "(upper 0 to 15% axis) and HiFi 9.44x true-Phred (lower 0 to 100% axis; all 15 of 15 fragile "
    "errors arise from 1 DSPP indel at PQ 24; LongPhase v2.1.2 has 0 of 3,786 non-MUC1 HiFi "
    "errors). Data: NIST GIAB HG002 GRCh38 (NISTv4.2.1, CMRG v1.00, T2T-Q100 v5.0q; CC0)."
)

READS_ALT = (
    "Three-panel dark-plate locus audit in NIST GIAB HG002 showing read-level single-molecule "
    "bridges and targeted confirmation panel costs. Panel A displays all 8 Illumina 29.39x "
    "fragments spanning 4 coding sites in NACA (chr12:56,717,735 to 56,718,853; 1,118 bp; two "
    "69-bp indels and two SNVs): four concordant reads (f4 to f7) lock the interior indel-SNV "
    "pair at a 4-read margin, whereas a 2-to-1 split on site 0 (f1 and f2 against f3) and a "
    "single bridging read to site 3 (f8) leave 5 of 6 pairs at flip margin 1 (minimum MEC cost "
    "1, spectrum 1, 2, 1, 0, 1), flagging all 4 of 4 WhatsHap 2.8 switch errors against T2T-Q100 "
    "and CMRG truth. Panel B shows all 29 Illumina fragments across 6 SNVs in KCNH2 "
    "(chr7:150,950,481 to 150,951,898), where 24 left-block reads and 4 right-block reads "
    "connect across the 591 bp coding gap solely through fragment f6 (Q34 and Q41; flip margin "
    "1 read and 34 Phred) even though HapCUT2 stamps all 6 sites with PQ 100. Panel C compares "
    "sequence.design-phasing-panel.v1 amplicon relative costs on standard HMW DNA for KCNH2 "
    "(632 bp, cost 4), CYP2D6 (892 bp, cost 4 after excluding 7 of 11 candidates around an 85.0% "
    "GC flank), and NACA (1,159 bp, cost 6) against a cost-25 targeted long-read panel, while "
    "marking fragmented 300-bp FFPE and strict primer Tm regimes as unresolvable across all 3 loci."
)

READS_CAPTION = (
    "Read-allele matrices explain why single-read cuts evade point-estimate phasers and how "
    "targeted amplicons resolve them on high-molecular-weight DNA. Panel A plots every Illumina "
    "29.39x fragment (f1 to f8) across the 4 coding sites in NACA (GRCh38 chr12:56,717,735 to "
    "56,718,853; Ref allele 0 as teal circles, Alt allele 1 as coral diamonds): f4 to f7 lock "
    "56,718,096 to 56,718,564 at margin 4, while single-read slack on f3 and f8 catches all 4 "
    "WhatsHap 2.8 switch errors (minimum MEC cost 1, spectrum 1, 2, 1, 0, 1). Panel B plots all "
    "29 Illumina fragments across KCNH2 (chr7:150,950,481 to 150,951,898), showing 24 left-block "
    "and 4 right-block reads joined across 591 bp by one fragment (f6, Q34/Q41) behind 6 of 6 "
    "HapCUT2 PQ 100 tags. Panel C shows sequence.design-phasing-panel.v1 relative costs under "
    "standard HMW DNA (cream bars: KCNH2 632 bp cost 4, CYP2D6 892 bp cost 4 after excluding 7 "
    "of 11 candidates around an 85.0% GC flank, NACA 1,159 bp cost 6; dashed line at cost 25 "
    "for targeted long reads) beside unresolvable fragmented 300-bp FFPE and strict primer Tm "
    "regimes (0 of 3 admissible, coral crosses). Data: NIST GIAB HG002 GRCh38 (CC0)."
)


def load_summary() -> dict[tuple[str, str, str, str], dict[str, str]]:
    out = {}
    with (DATA / "sanitized_summary.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            key = (row["arm"], row["matrix_mode"], row["gene_stratum"], row["margin_tier"])
            out[key] = row
    return out


def load_controls() -> dict[str, list[dict[str, str]]]:
    out: dict[str, list[dict[str, str]]] = defaultdict(list)
    with (DATA / "controls_and_spectrum.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            out[row["case_id"]].append(row)
    return out


def load_fragments() -> dict[str, dict]:
    loci: dict[str, dict] = defaultdict(lambda: {"sites": {}, "frags": defaultdict(list)})
    with (DATA / "hero_locus_fragments.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            lid = row["locus_id"]
            sidx = int(row["site_index"])
            loci[lid]["sites"][sidx] = {
                "pos": int(row["site_pos"]),
                "type": row["site_type"],
                "is_coding": row["is_coding"] == "true",
            }
            loci[lid]["frags"][int(row["fragment_num"])].append(
                (sidx, int(row["allele"]), int(row["unit_weight"]), int(row["phred_weight"]))
            )
    return loci


def load_panel_design() -> list[dict[str, str]]:
    with (DATA / "panel_design_summary.csv").open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_locus_margins_from_audit() -> dict[str, int]:
    margins: dict[str, int] = {}
    flg_q26_count = 0
    with (DATA / "pair_level_audit.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if (
                row["arm"] == "illumina30x"
                and row["gene"] == "FLG"
                and row["hairs_unit_status"] == "audited"
                and row["hairs_unit_margin"] == "1"
                and row["hairs_phred_margin"] == "26"
                and row["hapcut2_min_end_pq"]
                and float(row["hapcut2_min_end_pq"]) >= 99.9
            ):
                flg_q26_count += 1
                margins["FLG"] = int(row["hairs_unit_margin"])
            elif row["arm"] == "illumina30x" and row["gene"] == "KNG1" and row["hairs_unit_status"] == "audited":
                margins["KNG1"] = int(row["hairs_unit_margin"])
    margins["FLG_count"] = flg_q26_count
    return margins


def px_rect(x0: float, y0: float, w: float, h: float, W: float, H: float) -> list[float]:
    return [x0 / W, y0 / H, w / W, h / H]


def render_hero() -> dict:
    T = lx.use("plate", strict_fonts=True)
    summ = load_summary()
    ctrl = load_controls()
    audit_m = load_locus_margins_from_audit()

    W, H = 1600.0, 900.0
    fig, ax_dummy = lx.figure(
        headline="Single-read cuts hide behind PQ 100; MEC slack\ncatches 4/4 NACA and 15/19 DSPP HiFi errors.",
        deck="NIST GIAB HG002 · 101 PS-bridged clinical genes (14,374 pairs) · Illumina 29.39× & HiFi 9.44×",
        source="NIST GIAB HG002 (Wagner et al. 2022; T2T-Q100 v5.0q) · GRCh38 · CC0",
        size="wide",
        nrows=1,
        ncols=1,
    )
    ax_dummy.remove()
    fig.set_layout_engine(None)

    # Pixel-exact layout inside [72..1528] x [120..610]
    # Panel titles aligned on y = 602 px; legends on y = 562 px
    fig.text(72 / W, 608 / H, "A  Single-read cuts vs. locked controls", ha="left", va="top",
             size=lx.px(28), weight=600, color=T.text)
    fig.text(838 / W, 608 / H, "B  Switch-error rate (%): fragile vs. locked", ha="left", va="top",
             size=lx.px(28), weight=600, color=T.text)

    axA = fig.add_axes(px_rect(252, 166, 486, 360, W, H))
    axB1 = fig.add_axes(px_rect(1086, 312, 442, 214, W, H))
    axB2 = fig.add_axes(px_rect(1086, 178, 442, 74, W, H))

    # --- Panel A: Exact MEC read margins for 6 fragile cuts vs. 2 positive controls ---
    k_u = int(ctrl["kcnh2_ill30x_unit_s1"][0]["flip_margin"])
    n_u = int(ctrl["naca_ill30x_unit_s1"][0]["flip_margin"])
    c_u = int(ctrl["cyp2d6_ill30x_unit_s1"][0]["flip_margin"])
    t_u = int(ctrl["tubgcp6_hifi10x_unit_s1"][0]["flip_margin"])
    nat_u = int(ctrl["pos_nat2_illumina30x_unit"][0]["flip_margin"])
    gaa10_u = int(ctrl["pos_gaa_hifi10x_unit"][0]["flip_margin"])
    gaa15_u = int(ctrl["pos_gaa_hifi15x_unit"][0]["flip_margin"])

    panel_a_rows = [
        ("FLG (90 pairs)", audit_m["FLG"], "pq100", "1 rd · Q26 · PQ 100"),
        ("KCNH2 (591 bp)", k_u, "pq100", "1 rd · Q34 · PQ 100"),
        ("KNG1 (2.8 kb)", audit_m["KNG1"], "pq100", "1 rd · Q40 · PQ 100"),
        ("NACA (4/4 errs)", n_u, "error", "1 rd · 4/4 WH errs"),
        ("CYP2D6 (splice)", c_u, "other1", "1 rd · Q24 · PQ 24"),
        ("TUBGCP6 (HiFi)", t_u, "other1", "1 rd · 24.4 kb · Q29"),
        ("NAT2 (Ill. ctrl)", nat_u, "ctrl", "5 rds · Q172"),
        ("GAA (HiFi ctrl)", gaa15_u, "ctrl_dual", "5 / 10 rds"),
    ]
    y_pos = list(range(len(panel_a_rows)))[::-1]

    lx.axis(axA, grid="x", baseline=True)
    axA.axvline(1, color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=1)
    axA.text(
        1.35,
        7.82,
        "1-read cutoff",
        color=T.muted,
        size=lx.px(22),
        ha="left",
        va="center",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        zorder=5,
    )

    style_map = {
        "pq100": (T.ink, "D", 20, T.ink, 0),
        "error": (T.up, "o", 20, T.up, 0),
        "other1": (T.series[0], "s", 18, T.series[0], 0),
        "ctrl": (T.ground, "o", 20, T.text, 3.2),
        "ctrl_dual": (T.ground, "o", 20, T.text, 3.2),
    }

    for row_y, (lbl, val, kind, note) in zip(y_pos, panel_a_rows):
        fc, mk, diam, ec, lw = style_map[kind]
        stem_col = T.ink_dim if kind == "pq100" else (T.up if kind == "error" else T.context)
        axA.plot([0, val], [row_y, row_y], color=stem_col, linewidth=lx.px(4), zorder=2)
        if kind == "ctrl_dual":
            axA.scatter(
                [gaa10_u],
                [row_y],
                s=lx.area(19),
                marker="o",
                facecolor=T.ground,
                edgecolor=T.text,
                linewidths=lx.px(3.2),
                zorder=4,
            )
            axA.scatter(
                [gaa15_u],
                [row_y],
                s=lx.area(19),
                marker="s",
                facecolor=T.ground,
                edgecolor=T.text,
                linewidths=lx.px(3.2),
                zorder=4,
            )
            lx.label(
                axA,
                gaa15_u,
                row_y,
                "5 (9.4×) · 10 (13.9×)",
                dx=16,
                color=T.muted,
                size=22,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )
        else:
            axA.scatter(
                [val],
                [row_y],
                s=lx.area(diam),
                marker=mk,
                facecolor=fc,
                edgecolor=ec if lw > 0 else "none",
                linewidths=lx.px(lw),
                zorder=4,
            )
            txt_col = T.text if kind in ("pq100", "error") else T.muted
            lx.label(
                axA,
                val,
                row_y,
                note,
                dx=16,
                color=txt_col,
                weight=500 if kind in ("pq100", "error") else 400,
                size=22,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
            )

    axA.set(
        xlim=(0, 16.5),
        ylim=(-0.65, 8.25),
        xticks=[0, 1, 5, 10],
        xticklabels=["0", "1", "5", "10"],
        yticks=y_pos,
        yticklabels=[r[0] for r in panel_a_rows],
    )
    axA.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    axA.tick_params(axis="x", labelsize=lx.px(22))
    axA.set_xlabel("Exact MEC flip margin (reads)", fontsize=lx.px(22), labelpad=lx.px(8))

    handles_a = [
        Line2D([0], [0], marker="D", color="none", markerfacecolor=T.ink, markeredgecolor="none", markersize=lx.px(13), label="PQ 100 cut"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=T.up, markeredgecolor="none", markersize=lx.px(14), label="WH error"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=T.series[0], markeredgecolor="none", markersize=lx.px(13), label="PQ < 100"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=T.ground, markeredgecolor=T.text, markeredgewidth=lx.px(3), markersize=lx.px(13), label="Control"),
    ]
    fig.legend(
        handles=handles_a,
        loc="upper left",
        bbox_to_anchor=(72 / W, 566 / H),
        ncols=4,
        frameon=False,
        fontsize=lx.px(22),
        columnspacing=0.9,
        handletextpad=0.35,
        labelcolor=T.text,
    )

    # --- Panel B1: Illumina 3-stratum switch-error rates (0–15% linear scale) ---
    def get_pair_rate(arm: str, mode: str, stratum: str, tier: str) -> tuple[int, int, float]:
        r = summ[(arm, mode, stratum, tier)]
        e, n = int(r["n_switch_errors_t2t"]), int(r["n_scored_t2t"])
        return e, n, (100.0 * e / n if n else 0.0)

    b1_spec = [
        ("WH (u) · non-MUC1", "illumina30x", "whatshap_readset_unit", "non_muc1_vntr_consensus", "fragile_1_to_1", "locked_gt_2"),
        ("WH (u) · T2T=CMRG", "illumina30x", "whatshap_readset_unit", "t2t_cmrg_consensus", "fragile_1_to_1", "locked_gt_2"),
        ("WH (u) · all 104", "illumina30x", "whatshap_readset_unit", "all_104_genes", "fragile_1_to_1", "locked_gt_2"),
        ("HC2 (u) · non-MUC1", "illumina30x", "hapcut2_hairs_unit", "non_muc1_vntr_consensus", "fragile_1_to_1", "locked_gt_2"),
        ("HC2 (u) · all 104*", "illumina30x", "hapcut2_hairs_unit", "all_104_genes", "fragile_1_to_1", "locked_gt_2"),
        ("HC2 (Q) · all 104*", "illumina30x", "hapcut2_hairs_true_phred", "all_104_genes", "fragile_1_to_30", "locked_gt_60"),
    ]
    b1_y = list(range(len(b1_spec)))[::-1]
    lx.axis(axB1, grid="x", baseline=True)

    lane = 0.18
    for yy, (lbl, arm, mode, stratum, tf, tl) in zip(b1_y, b1_spec):
        ef, nf, pf = get_pair_rate(arm, mode, stratum, tf)
        el, nl, pl = get_pair_rate(arm, mode, stratum, tl)
        axB1.plot([0, pf], [yy + lane, yy + lane], color=T.up, linewidth=lx.px(3.5), zorder=2)
        axB1.scatter([pf], [yy + lane], s=lx.area(18), marker="^", facecolor=T.up, edgecolor="none", zorder=4)
        axB1.plot([0, pl], [yy - lane, yy - lane], color=T.series[0], linewidth=lx.px(3.5), zorder=2)
        axB1.scatter(
            [pl],
            [yy - lane],
            s=lx.area(17),
            marker="o",
            facecolor=T.ground,
            edgecolor=T.series[0],
            linewidths=lx.px(3.0),
            zorder=4,
        )
        xmax_row = max(pf, pl)
        txt = f"{ef}/{nf} vs {el}/{nl}"
        lx.label(
            axB1,
            xmax_row,
            yy,
            txt,
            dx=16,
            color=T.text if ef > 0 else T.muted,
            weight=500 if (stratum == "non_muc1_vntr_consensus" and ef > 0) else 400,
            size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        )

    axB1.set(
        xlim=(-0.5, 21.0),
        ylim=(-0.6, 5.6),
        xticks=[0, 5, 10, 15],
        xticklabels=["0%", "5%", "10%", "15%"],
        yticks=b1_y,
        yticklabels=[r[0] for r in b1_spec],
    )
    axB1.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    axB1.tick_params(axis="x", labelsize=lx.px(22))

    handles_b = [
        Line2D([0], [0], marker="^", color="none", markerfacecolor=T.up, markeredgecolor="none", markersize=lx.px(14), label="Fragile (1 rd / Q1–30)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=T.ground, markeredgecolor=T.series[0], markeredgewidth=lx.px(3), markersize=lx.px(13), label="Locked (>2 rds / >Q60)"),
    ]
    fig.legend(
        handles=handles_b,
        loc="upper left",
        bbox_to_anchor=(838 / W, 566 / H),
        ncols=2,
        frameon=False,
        fontsize=lx.px(22),
        columnspacing=1.1,
        handletextpad=0.4,
        labelcolor=T.text,
    )

    # --- Panel B2: HiFi 9.44x HapCUT2 true-Phred (0–100% linear scale) ---
    ef_h, nf_h, pf_h = get_pair_rate("hifi10x", "hapcut2_hairs_true_phred", "all_104_genes", "fragile_1_to_30")
    el_h, nl_h, pl_h = get_pair_rate("hifi10x", "hapcut2_hairs_true_phred", "all_104_genes", "locked_gt_60")

    lx.axis(axB2, grid="x", baseline=True)
    axB2.plot([0, pf_h], [0.24, 0.24], color=T.up, linewidth=lx.px(4), zorder=2)
    axB2.scatter([pf_h], [0.24], s=lx.area(19), marker="^", facecolor=T.up, edgecolor="none", zorder=4)
    axB2.plot([0, pl_h], [-0.24, -0.24], color=T.series[0], linewidth=lx.px(4), zorder=2)
    axB2.scatter(
        [pl_h],
        [-0.24],
        s=lx.area(18),
        marker="o",
        facecolor=T.ground,
        edgecolor=T.series[0],
        linewidths=lx.px(3.0),
        zorder=4,
    )
    lx.label(
        axB2,
        pf_h,
        0.24,
        f"{ef_h}/{nf_h} (78.95%)",
        dx=14,
        color=T.text,
        weight=500,
        size=22,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )
    lx.label(
        axB2,
        pl_h,
        -0.24,
        f"{el_h}/{nl_h} (3.45% · 30 DSPP, 2 GP1BA)",
        dx=14,
        color=T.muted,
        size=22,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
    )

    axB2.set(
        xlim=(-2.5, 138.0),
        ylim=(-0.7, 0.72),
        xticks=[0, 25, 50, 75, 100],
        xticklabels=["0%", "25%", "50%", "75%", "100%"],
        yticks=[0],
        yticklabels=["HiFi 9.4× HC2 (Q)\n(all 3 strata)"],
    )
    axB2.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    axB2.tick_params(axis="x", labelsize=lx.px(22))
    fig.text(
        838 / W,
        118 / H,
        "*Ill. HC2 = MUC1; HiFi 15/15 = 1 DSPP indel (PQ 24); LP 0/3,786",
        ha="left",
        va="center",
        size=lx.px(22),
        color=T.muted,
    )

    out = lx.save(
        fig,
        HERE / "mec-slack-compound-het-hero",
        title="Single-read phasing cuts behind PQ 100 and 3-stratum switch-error audit",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[
            DATA / "sanitized_summary.csv",
            DATA / "controls_and_spectrum.csv",
            DATA / "pair_level_audit.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    return out


def render_reads() -> dict:
    T = lx.use("plate", strict_fonts=True)
    loci = load_fragments()
    panel_rows = load_panel_design()

    W, H = 1600.0, 1600.0
    fig, ax_dummy = lx.figure(
        headline="One read flips 4/6 NACA pairs and 6/6 KCNH2\nPQ 100 calls; targeted amplicons resolve HMW DNA.",
        deck="NIST GIAB HG002 · Illumina 29.39× NACA & KCNH2 reads · GRCh38 phasing-panel costs",
        source="NIST GIAB HG002 (Wagner et al. 2022; T2T-Q100 v5.0q) · GRCh38 · CC0",
        size="square",
        nrows=1,
        ncols=1,
    )
    ax_dummy.remove()
    fig.set_layout_engine(None)

    # Top Panel A title & legend
    fig.text(72 / W, 1306 / H, "A  NACA 8-fragment pileup (chr12, 1,118 bp · spectrum [1, 2, 1, 0, 1])",
             ha="left", va="top", size=lx.px(28), weight=600, color=T.text)

    # Bottom row titles
    fig.text(72 / W, 622 / H, "B  KCNH2: 1 bridge in 29 reads",
             ha="left", va="top", size=lx.px(28), weight=600, color=T.text)
    fig.text(838 / W, 622 / H, "C  Targeted phasing-panel costs",
             ha="left", va="top", size=lx.px(28), weight=600, color=T.text)

    axA = fig.add_axes(px_rect(210, 756, 1318, 462, W, H))
    axB = fig.add_axes(px_rect(72, 198, 678, 356, W, H))
    axC = fig.add_axes(px_rect(976, 198, 552, 356, W, H))

    # --- Panel A: NACA 8-fragment pileup ---
    naca = loci["NACA_illumina30x_switch_error"]
    s_pos = [naca["sites"][i]["pos"] for i in range(4)]
    x0 = s_pos[0]
    s_rel = [p - x0 for p in s_pos]

    lx.axis(axA, grid=None, baseline=False)
    for xr in s_rel:
        axA.axvline(xr, color=T.grid, linewidth=lx.px(2), zorder=0)

    frag_nums = sorted(naca["frags"])
    for idx, fnum in enumerate(frag_nums):
        yy = 9.0 - idx
        obs = sorted(naca["frags"][fnum], key=lambda t: t[0])
        xs = [s_rel[o[0]] for o in obs]
        is_fault = fnum in (3, 8)
        is_lock = fnum in (4, 5, 6, 7)
        line_col = T.ink if is_fault else (T.muted if is_lock else T.context)
        line_ls = (0, (5, 3)) if fnum == 3 else "-"
        axA.plot(xs, [yy] * len(xs), color=line_col, linewidth=lx.px(4.5 if is_fault else 3.5), linestyle=line_ls, zorder=2)
        for sidx, al, _, _ in obs:
            mk = "o" if al == 0 else "D"
            col = T.series[0] if al == 0 else T.up
            axA.scatter(
                [s_rel[sidx]],
                [yy],
                s=lx.area(22),
                marker=mk,
                facecolor=col,
                edgecolor=T.ground,
                linewidths=lx.px(2.5),
                zorder=4,
            )

    # Right-side group notes inside Panel A
    axA.plot([1175, 1175], [6.75, 9.25], color=T.ink_dim, linewidth=lx.px(2.5))
    axA.text(
        1202,
        8.0,
        "f1, f2 vs. f3 (2 vs. 1)\nsite 0 flips at +1 read",
        color=T.text,
        size=lx.px(22),
        va="center",
        ha="left",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )
    axA.plot([1175, 1175], [2.75, 6.25], color=T.context, linewidth=lx.px(2.5))
    axA.text(
        1202,
        4.5,
        "f4–f7 (4 concordant)\ns1–s2 locked (margin 4)",
        color=T.muted,
        size=lx.px(22),
        va="center",
        ha="left",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )
    axA.text(
        1202,
        2.0,
        "f8 alone bridges s3\nsite 3 flips at +1 read",
        color=T.text,
        weight=500,
        size=lx.px(22),
        va="center",
        ha="left",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
    )

    axA.axhline(1.12, color=T.faint, linewidth=lx.px(2), zorder=1)
    hap_rows = [
        (0.32, [0, 0, 0, 1], "WhatsHap 2.8 (c* = 1): 4/6 pairs wrong"),
        (-0.58, [1, 0, 0, 0], "T2T & CMRG truth: 4/4 caught at slack 1"),
    ]
    for yy, bits, desc in hap_rows:
        axA.plot([s_rel[0], s_rel[-1]], [yy, yy], color=T.faint, linewidth=lx.px(2.5), zorder=1)
        for sidx, b in enumerate(bits):
            mk = "o" if b == 0 else "D"
            col = T.series[0] if b == 0 else T.up
            axA.scatter(
                [s_rel[sidx]],
                [yy],
                s=lx.area(22),
                marker=mk,
                facecolor=col,
                edgecolor=T.ground,
                linewidths=lx.px(2.5),
                zorder=4,
            )
        axA.text(
            1202,
            yy,
            desc,
            color=T.text if yy < 0 else T.muted,
            weight=500 if yy < 0 else 400,
            size=lx.px(22),
            va="center",
            ha="left",
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=2),
        )

    yticks_a = [9, 8, 7, 6, 5, 4, 3, 2, 0.32, -0.58]
    ylabels_a = [f"f{i}" for i in range(1, 9)] + ["WhatsHap", "T2T truth"]
    axA.set(
        xlim=(-65, 1940),
        ylim=(-1.2, 9.75),
        xticks=s_rel,
        xticklabels=[
            "s0 · 56,717,735\n(69-bp indel)",
            "s1 · 56,718,096\n(69-bp indel)",
            "s2 · 56,718,564\n(SNV)",
            "s3 · 56,718,853\n(SNV)",
        ],
        yticks=yticks_a,
        yticklabels=ylabels_a,
    )
    axA.tick_params(axis="x", labelcolor=T.muted, labelsize=lx.px(22))
    axA.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))

    handles_a = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=T.series[0], markeredgecolor="none", markersize=lx.px(15), label="Ref allele (0)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=T.up, markeredgecolor="none", markersize=lx.px(14), label="Alt allele (1)"),
        Line2D([0], [0], color=T.ink, linewidth=lx.px(4), linestyle=(0, (5, 3)), label="Conflict read (f3)"),
        Line2D([0], [0], color=T.ink, linewidth=lx.px(4), label="Sole bridge read (f8)"),
    ]
    fig.legend(
        handles=handles_a,
        loc="upper left",
        bbox_to_anchor=(72 / W, 1264 / H),
        ncols=4,
        frameon=False,
        fontsize=lx.px(22),
        handlelength=2.2,
        columnspacing=1.3,
        handletextpad=0.45,
        labelcolor=T.text,
    )

    # --- Panel B: KCNH2 29-fragment pileup ---
    kcnh2 = loci["KCNH2_illumina30x_pq100_cut"]
    k_pos = [kcnh2["sites"][i]["pos"] for i in range(6)]
    kx0 = k_pos[0]
    k_rel = [p - kx0 for p in k_pos]

    left_f, bridge_f, right_f = [], [], []
    for fnum in sorted(kcnh2["frags"]):
        obs = sorted(kcnh2["frags"][fnum], key=lambda t: t[0])
        mn, mx = obs[0][0], obs[-1][0]
        if mx <= 3:
            left_f.append((fnum, obs))
        elif mn >= 4:
            right_f.append((fnum, obs))
        else:
            bridge_f.append((fnum, obs))

    lx.axis(axB, grid=None, baseline=True)
    for cidx in (3, 4):
        axB.axvline(k_rel[cidx], color=T.muted, linewidth=lx.px(2), linestyle=(0, (4, 4)), zorder=1)
    for ncidx in (0, 1, 2, 5):
        axB.axvline(k_rel[ncidx], color=T.grid, linewidth=lx.px(1.5), zorder=0)

    for idx, (_, obs) in enumerate(left_f):
        yy = 9.8 + idx * 0.88
        xs = [k_rel[o[0]] for o in obs]
        axB.plot([min(xs), max(xs)], [yy, yy], color=T.context, linewidth=lx.px(3), zorder=2)
        axB.scatter(xs, [yy] * len(xs), s=lx.area(8), color=T.context, edgecolor="none", zorder=3)

    for idx, (_, obs) in enumerate(right_f):
        yy = 0.6 + idx * 0.95
        xs = [k_rel[o[0]] for o in obs]
        axB.plot([min(xs), max(xs)], [yy, yy], color=T.context, linewidth=lx.px(3), zorder=2)
        axB.scatter(xs, [yy] * len(xs), s=lx.area(8), color=T.context, edgecolor="none", zorder=3)

    _, b_obs = bridge_f[0]
    b_xs = [k_rel[o[0]] for o in b_obs]
    axB.plot(b_xs, [6.2, 6.2], color=T.ink, linewidth=lx.px(5.5), zorder=4)
    axB.scatter(b_xs, [6.2, 6.2], s=lx.area(22), marker="D", facecolor=T.ink, edgecolor=T.ground, linewidths=lx.px(2.5), zorder=5)

    axB.text(
        705,
        24.5,
        "24 left-block reads\n(s0–s3 locked)",
        color=T.muted,
        size=lx.px(22),
        ha="left",
        va="center",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )
    axB.text(
        30,
        2.2,
        "4 right-block reads\n(s4–s5 locked)",
        color=T.muted,
        size=lx.px(22),
        ha="left",
        va="center",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
        zorder=6,
    )
    lx.callout(
        axB,
        ((b_xs[0] + b_xs[1]) / 2, 6.2),
        "f6: 1 read (Q34 / Q41)\nmargin 1 rd / 34 Phred",
        dx=0,
        dy=84,
        ha="center",
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=3),
    )

    fig.text(72 / W, 582 / H, "All 6 sites carry HapCUT2 PQ = 100 (single-site mismatch quality)",
             ha="left", va="top", size=lx.px(22), color=T.muted)

    axB.set(
        xlim=(-60, 1500),
        ylim=(-0.8, 32.0),
        xticks=[k_rel[0], k_rel[3], k_rel[4], k_rel[5]],
        xticklabels=["0\n(s0)", "629\ncoding", "1,220\ncoding", "1,417\n(s5)"],
        yticks=[],
    )
    axB.tick_params(axis="x", labelsize=lx.px(22))
    axB.set_xlabel("Relative bp from chr7:150,950,481 (591 bp gap)", fontsize=lx.px(22), labelpad=lx.px(10))

    # --- Panel C: Targeted phasing-panel costs ---
    hmw_by_gene = {r["gene"]: r for r in panel_rows if r["regime"] == "hmw_standard_tm"}
    genes_c = ["KCNH2", "CYP2D6", "NACA"]
    cy_pos = [2.0, 1.0, 0.0]

    lx.axis(axC, grid="x", baseline=True)
    lx.refline(axC, 25, "Long-read (25)", orient="v", side="left")

    bar_h = 0.34
    for yy, g in zip(cy_pos, genes_c):
        row = hmw_by_gene[g]
        cost = int(row["minimum_total_cost"])
        excl = int(row["n_excluded_by_dna_tm"])
        assay = row["selected_assays"]
        amp_len = int(assay.split("_")[-1].replace("bp", ""))
        amp_bp = f"{amp_len:,} bp"
        axC.barh([yy + 0.17], [cost], height=bar_h, color=T.ink, edgecolor="none", zorder=3)
        note = f"cost {cost} ({amp_bp})" if excl == 0 else f"cost {cost} ({amp_bp}; {excl} GC excl.)"
        lx.label(
            axC,
            cost,
            yy + 0.17,
            note,
            dx=12,
            color=T.text,
            weight=500,
            size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        )
        axC.scatter(
            [0.4],
            [yy - 0.21],
            s=lx.area(19),
            marker="x",
            color=T.up,
            linewidths=lx.px(3.5),
            zorder=4,
        )
        lx.label(
            axC,
            0.9,
            yy - 0.21,
            "FFPE 300 bp & strict Tm: 0 plans",
            dx=10,
            color=T.muted,
            size=22,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5),
        )

    axC.set(
        xlim=(-0.6, 28.0),
        ylim=(-0.68, 2.72),
        xticks=[0, 5, 10, 15, 20, 25],
        yticks=cy_pos,
        yticklabels=[
            "KCNH2\n(591 bp)",
            "CYP2D6\n(874 bp)",
            "NACA\n(1,118 bp)",
        ],
    )
    axC.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    axC.tick_params(axis="x", labelsize=lx.px(22))
    axC.set_xlabel("Relative cost (Marmur-Doty Tm ±2–3 °C)", fontsize=lx.px(22), labelpad=lx.px(10))

    handles_c = [
        Patch(facecolor=T.ink, edgecolor="none", label="Standard HMW DNA"),
        Line2D([0], [0], marker="x", color="none", markeredgecolor=T.up, markeredgewidth=lx.px(3.5), markersize=lx.px(13), label="FFPE 300 bp / strict Tm"),
    ]
    fig.legend(
        handles=handles_c,
        loc="upper left",
        bbox_to_anchor=(838 / W, 586 / H),
        ncols=2,
        frameon=False,
        fontsize=lx.px(22),
        columnspacing=1.0,
        handletextpad=0.4,
        labelcolor=T.text,
    )

    out = lx.save(
        fig,
        HERE / "mec-slack-compound-het-reads",
        title="Read-level NACA and KCNH2 bridges and targeted amplicon panel costs",
        alt=READS_ALT,
        caption=READS_CAPTION,
        inputs=[
            DATA / "hero_locus_fragments.tsv",
            DATA / "controls_and_spectrum.csv",
            DATA / "panel_design_summary.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    return out


def main() -> None:
    h = render_hero()
    r = render_reads()
    print(f"HERO_OK  png={h['png'].name} svg={h['svg'].name}")
    print(f"READS_OK png={r['png'].name} svg={r['svg'].name}")


if __name__ == "__main__":
    main()
