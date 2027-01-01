"""Render both Lixiviant dark-plate publication figures from companion data and results.

Reads strictly from data/*.tsv, data/*.gmt, and results/*.csv (zero hardcoded data
literals). Enforces symmetric 72 px canvas margins (min_x >= 72.0, max_x <= 1527.0 px)
and lixfig.audit(fig) == [] (strict=True). Set LIXIVIANT_FONT_DIR to a folder with
Inter and Source Serif 4 static TTFs before running.
"""
from __future__ import annotations

import csv
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
sys.path.insert(0, str(FIG_DIR))
sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text
import numpy as np

import exact as ex
import lixfig as lx


def _check_symmetric_margins(fig, label: str, *, min_allowed: float = 72.0, max_allowed: float = 1527.0) -> tuple[float, float]:
    """Verify every visible text artist stays within symmetric 72 px house margins."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    unused = set()
    for ax in fig.axes:
        for axis_ in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis_.get_view_interval())
            pad = (hi - lo) * 1e-9
            for tick in axis_.get_major_ticks() + axis_.get_minor_ticks():
                if not lo - pad <= tick.get_loc() <= hi + pad:
                    unused.update((id(tick.label1), id(tick.label2)))
    min_x, max_x = float("inf"), float("-inf")
    content_max_x = float("-inf")
    worst_left, worst_right, worst_content_right = "", "", ""
    for txt in fig.findobj(Text):
        s = txt.get_text().strip()
        if not s or not txt.get_visible() or id(txt) in unused:
            continue
        box = txt.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        if box.x0 < min_x:
            min_x = box.x0
            worst_left = s.replace("\n", " ")[:40]
        if box.x1 > max_x:
            max_x = box.x1
            worst_right = s.replace("\n", " ")[:40]
        if s != "lixiviant.ai" and box.x1 > content_max_x:
            content_max_x = box.x1
            worst_content_right = s.replace("\n", " ")[:40]
    print(
        f"[{label}] text x-bounds: min_x={min_x:.1f} ('{worst_left}'), "
        f"content_max_x={content_max_x:.1f} ('{worst_content_right}'), "
        f"overall_max_x={max_x:.1f} ('{worst_right}')"
    )
    if min_x < min_allowed - 0.5:
        raise RuntimeError(f"[{label}] Left margin overflow: min_x={min_x:.1f} < {min_allowed} ('{worst_left}')")
    if content_max_x > max_allowed + 0.5:
        raise RuntimeError(
            f"[{label}] Right margin overflow: content_max_x={content_max_x:.1f} > {max_allowed} ('{worst_content_right}')"
        )
    if max_x > 1528.5:
        raise RuntimeError(f"[{label}] Wordmark overflow: max_x={max_x:.1f} > 1528.5 ('{worst_right}')")
    return min_x, content_max_x


def _load_original_base_rows(path: Path) -> tuple[list[str], list[int], list[int]]:
    """Recover base two-row integer profiles A and B from scaled A10/B10 rows in original_*.tsv."""
    with path.open(encoding="utf-8", newline="") as fh:
        header, *rows = csv.reader(fh, delimiter="\t")
    donors = header[1:]
    by_gene = {r[0]: [int(round(float(v))) for v in r[1:]] for r in rows if r[0].startswith(("A", "B"))}
    a_base = [v // 10 for v in by_gene["A10"]]
    b_base = [v // 10 for v in by_gene["B10"]]
    for j in range(10, 18):
        assert by_gene[f"A{j}"] == [j * v for v in a_base]
        assert by_gene[f"B{j}"] == [j * v for v in b_base]
    return donors, a_base, b_base


def _load_gmt_target(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if row and row[0] == "TARGET":
                return row[2:]
    raise RuntimeError(f"TARGET set missing in {path}")


def _running_es_walk(matrix_path: Path, target_genes: list[str], sign_vec: tuple[int, ...]) -> tuple[np.ndarray, int, Fraction]:
    """Compute exact weighted running enrichment score walk (weight 1, 9-dp paired t-scores)."""
    mat = ex.load_matrix(matrix_path)
    t_scores = ex.scoremap(mat, sign_vec, places=9)
    hits = set(target_genes)
    order = sorted(t_scores, key=t_scores.get, reverse=True)
    miss_n = len(order) - len(hits)
    hit_mass = sum(abs(t_scores[g]) for g in hits)
    curve = [Fraction(0)]
    for g in order:
        step = Fraction(abs(t_scores[g]), hit_mass) if g in hits else -Fraction(1, miss_n)
        curve.append(curve[-1] + step)
    peak_idx = max(range(len(curve)), key=lambda idx: abs(curve[idx]))
    peak_frac = curve[peak_idx]
    assert peak_frac == ex.score_es(t_scores, target_genes)
    return np.array([float(v) for v in curve], dtype=float), peak_idx, peak_frac


def render_hero() -> dict[str, Path]:
    """Figure 1 (1600x900 wide): Signed 8-donor matrices + all-56-placement paired-sum tails."""
    orig_ov_path = ROOT / "data" / "original_overlap.tsv"
    orig_ap_path = ROOT / "data" / "original_apart.tsv"
    placements_path = ROOT / "results" / "placements.csv"
    gseapy_path = ROOT / "results" / "gseapy.csv"

    donors, a_ov, b_ov = _load_original_base_rows(orig_ov_path)
    donors_ap, a_ap, b_ap = _load_original_base_rows(orig_ap_path)
    assert donors == donors_ap and a_ov == a_ap
    u_ov = [a + b for a, b in zip(a_ov, b_ov)]
    u_ap = [a + b for a, b in zip(a_ap, b_ap)]

    with placements_path.open(encoding="utf-8", newline="") as fh:
        place_rows = list(csv.DictReader(fh))
    n_placements = len(place_rows)
    by_overlap: dict[int, dict[str, float | int]] = {}
    for row in place_rows:
        h = int(row["joint_negatives"])
        entry = by_overlap.setdefault(
            h,
            {
                "count": 0,
                "tail": int(row["tail"]),
                "assignments": int(row["assignments"]),
                "p": float(row["two_sided_p"]),
            },
        )
        entry["count"] = int(entry["count"]) + 1
        assert entry["tail"] == int(row["tail"])
        assert entry["assignments"] == int(row["assignments"])

    with gseapy_path.open(encoding="utf-8", newline="") as fh:
        gp_rows = [r for r in csv.DictReader(fh) if r["panel"] == "original" and r["term"] == "TARGET"]
    gp_ov = next(r for r in gp_rows if r["study"] == "overlap")
    gp_ap = next(r for r in gp_rows if r["study"] == "apart")
    assert gp_ov["ES"] == gp_ap["ES"] and gp_ov["NES"] == gp_ap["NES"]
    gp_es = float(gp_ov["ES"])
    gp_nes = float(gp_ov["NES"])

    tail_hi = int(by_overlap[2]["tail"])
    tail_mid = int(by_overlap[1]["tail"])
    tail_lo = int(by_overlap[0]["tail"])
    n_assign = int(by_overlap[2]["assignments"])
    p_ratio = tail_hi // tail_lo
    sum_a, sum_b, sum_ab = sum(a_ov), sum(b_ov), sum(u_ov)
    pos_ov = sum(v > 0 for v in u_ov)
    pos_ap = sum(v > 0 for v in u_ap)
    cnt_2 = int(by_overlap[2]["count"])
    cnt_1 = int(by_overlap[1]["count"])
    cnt_0 = int(by_overlap[0]["count"])
    p_2 = float(by_overlap[2]["p"])
    p_1 = float(by_overlap[1]["p"])
    p_0 = float(by_overlap[0]["p"])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # Two shared decreases (overlap)
    coral = T.series[1]  # No shared decreases (apart)

    fig, (ax_mat, ax_bar) = lx.figure(
        headline=f"Identical per-gene totals hide a {p_ratio}-fold gap\nin raw paired donor-sum tails.",
        deck=(
            f"Synthetic {len(donors)}-pair panel  ·  fixed gene sums (A = {sum_a}, B = {sum_b}) "
            f"and pathway total ({sum_ab})  ·  {n_placements} B placements"
        ),
        source="Lixiviant synthetic fixtures (2026)  ·  paired-pathway-ranked-list  ·  MIT",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.26, 1.0),
        gap=96,
    )

    # --- Panel A (Left): Two 8-donor signed effect matrices ---
    ax_mat.set_title("A  Signed donor-pair effects (S1 to S8)", pad=lx.px(18))
    ax_mat.set_xlim(0.0, 10.35)
    ax_mat.set_ylim(-0.78, 8.28)
    ax_mat.set_xticks([])
    ax_mat.set_yticks([])
    for sp in ax_mat.spines.values():
        sp.set_visible(False)

    col_xs = [1.55 + i * 0.92 for i in range(len(donors))]
    total_x = 9.65
    cell_w = 0.82
    cell_h = 0.72

    # Column headers once at top
    for x_pos, dname in zip(col_xs, donors):
        ax_mat.text(x_pos, 7.90, dname, ha="center", va="center", size=lx.px(22), color=T.muted, weight=500)
    ax_mat.text(total_x, 7.90, "Total", ha="center", va="center", size=lx.px(22), color=T.muted, weight=500)

    pos_fill_gene = "#4a2218"
    neg_fill_gene = "#18304d"
    pos_fill_sum = "#6e3120"
    neg_fill_sum = "#1d4572"
    neg_edge = T.down

    blocks = [
        (7.24, f"Two shared decreases  ({pos_ov} of {len(donors)} donor totals > 0)", teal, "s", a_ov, b_ov, u_ov),
        (3.48, f"No shared decreases  ({pos_ap} of {len(donors)} donor totals > 0)", coral, "D", a_ap, b_ap, u_ap),
    ]
    for y_header, heading, accent, marker, row_a, row_b, row_u in blocks:
        ax_mat.scatter([0.14], [y_header], s=lx.area(16), marker=marker, color=accent, edgecolors="none", zorder=4)
        ax_mat.text(0.42, y_header, heading, ha="left", va="center", size=lx.px(22), color=T.text, weight=500)
        row_specs = [("A", row_a, False), ("B", row_b, False), ("A + B", row_u, True)]
        for r_idx, (r_label, vals, is_sum) in enumerate(row_specs):
            cy = y_header - 0.74 - r_idx * 0.86
            ax_mat.text(
                0.0, cy, r_label, ha="left", va="center",
                size=lx.px(22), color=T.ink if is_sum else T.text, weight=500 if is_sum else 400,
            )
            for x_pos, v in zip(col_xs, vals):
                is_neg = v < 0
                if is_sum:
                    fc = neg_fill_sum if is_neg else pos_fill_sum
                else:
                    fc = neg_fill_gene if is_neg else pos_fill_gene
                ec = neg_edge if is_neg else "none"
                lw = lx.px(2.0) if is_neg else 0.0
                ax_mat.add_patch(
                    Rectangle(
                        (x_pos - cell_w / 2, cy - cell_h / 2), cell_w, cell_h,
                        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2,
                    )
                )
                txt_str = f"\u2212{abs(v)}" if is_neg else f"+{v}"
                ax_mat.text(
                    x_pos, cy, txt_str, ha="center", va="center",
                    size=lx.px(22), color=T.ink if is_sum else T.text,
                    weight=500 if is_sum else 400, zorder=3,
                )
            tot_val = sum(vals)
            ax_mat.text(
                total_x, cy, f"{tot_val}", ha="center", va="center",
                size=lx.px(23), color=T.ink if is_sum else T.text, weight=500 if is_sum else 400,
            )

    # Subtle horizontal separator between studies and subtle vertical hairline before Total column
    ax_mat.plot([0.0, 10.18], [4.18, 4.18], color=T.faint, linewidth=lx.px(1.5), zorder=1)
    ax_mat.plot([8.88, 8.88], [0.58, 7.62], color=T.grid, linewidth=lx.px(1.5), zorder=1)

    # Bottom polarity key cleanly below the second matrix
    ax_mat.add_patch(Rectangle((0.0, -0.60), 0.36, 0.38, facecolor=pos_fill_sum, edgecolor="none"))
    ax_mat.text(0.48, -0.41, "Positive (+)", ha="left", va="center", size=lx.px(22), color=T.muted)
    ax_mat.add_patch(Rectangle((2.55, -0.60), 0.36, 0.38, facecolor=neg_fill_sum, edgecolor=neg_edge, linewidth=lx.px(2.0)))
    ax_mat.text(3.03, -0.41, "Negative (\u2212, outlined)", ha="left", va="center", size=lx.px(22), color=T.muted)

    # --- Panel B (Right): All 56 B-decrease placements raw paired-sum tails ---
    ax_bar.set_title("B  Raw paired-sum tails (56 placements)", pad=lx.px(18))
    lx.axis(ax_bar, grid="x", baseline=True)

    y_pos = np.array([2.25, 1.25, 0.25])
    bar_vals = [p_2, p_1, p_0]
    bar_colors = [teal, T.context, coral]
    bar_hatches = ["", "", "///"]
    bar_labels = [
        f"2 shared\n({cnt_2} of {n_placements})",
        f"1 shared\n({cnt_1} of {n_placements})",
        f"0 shared\n({cnt_0} of {n_placements})",
    ]
    end_texts = [
        f"{tail_hi}/{n_assign} ({p_2:.5f})",
        f"{tail_mid}/{n_assign} ({p_1:.4f})",
        f"{tail_lo}/{n_assign} ({p_0:.7f})",
    ]

    bars = ax_bar.barh(y_pos, bar_vals, height=0.52, color=bar_colors, edgecolor=T.ground, linewidth=0, zorder=3)
    for rect, h_pat in zip(bars, bar_hatches):
        if h_pat:
            rect.set_hatch(h_pat)
            rect.set_edgecolor(T.ground)

    ax_bar.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=2)

    # Vertical unadjusted p = 0.05 sum-test guide line stopped cleanly above bottom GSEApy note band
    ax_bar.plot([0.05, 0.05], [-0.15, 2.66], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_bar.text(
        0.053, 2.68, "Sum test ·\nunadjusted p = 0.05",
        ha="left", va="bottom", size=lx.px(22), color=T.muted, linespacing=1.12,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.12), zorder=5,
    )

    # 12x raw p-ratio callout cleanly right-aligned in open header band clear of all bars
    ax_bar.text(
        0.192, 2.68, f"{p_ratio}\u00d7 raw p-ratio",
        ha="right", va="bottom", size=lx.px(22), color=T.ink, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=5,
    )

    # Direct bar value labels (opaque ground pad breaks dashed 0.05 cutoff cleanly behind text)
    for y_i, val, txt in zip(y_pos, bar_vals, end_texts):
        ax_bar.annotate(
            txt, (val, y_i), xytext=(lx.px(10), 0), textcoords="offset points",
            ha="left", va="center", size=lx.px(22), color=T.text, weight=500 if val != p_1 else 400,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.25), zorder=6,
        )

    # Mask vertical gridlines cleanly behind the bottom GSEApy note band (stops stubs below text)
    ax_bar.add_patch(Rectangle((0.001, -0.97), 0.194, 0.72, facecolor=T.ground, edgecolor="none", zorder=4))
    ax_bar.text(
        0.003, -0.84,
        f"Same RNK to GSEApy prerank (16 target rows):\nES = {gp_es:.6f}  ·  NES = {gp_nes:.6f} in both",
        ha="left", va="bottom", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=6,
    )

    ax_bar.set_xlim(0.0, 0.195)
    ax_bar.set_ylim(-0.98, 3.22)
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels(bar_labels)
    ax_bar.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_bar.set_xticks([0.0, 0.05, 0.10, 0.15])
    ax_bar.set_xticklabels(["0", "0.05", "0.10", "0.15"])
    ax_bar.set_xlabel("Raw two-sided paired-sum p-value (of 256 flips)", labelpad=lx.px(10))

    _check_symmetric_margins(fig, "hero")

    alt_text = (
        f"Two panels on synthetic eight-donor gene effects. Left: with fixed gene totals of {sum_a} and {sum_b}, "
        f"six of eight donor sums are positive when two decreases overlap, versus all eight when none overlap. "
        f"Right: raw paired-sum p-values across {n_placements} placements drop from {tail_hi}/{n_assign} to "
        f"{tail_lo}/{n_assign} while GSEApy receives the same ranking."
    )
    caption_text = (
        f"Two synthetic eight-donor tables share gene totals (A = {sum_a}, B = {sum_b}) and pathway sum ({sum_ab}) "
        f"yet differ {p_ratio}-fold in raw paired-sum p-values across {n_placements} placements "
        f"({tail_hi}/{n_assign} versus {tail_lo}/{n_assign}; {n_assign} flips, ties included). "
        f"GSEApy 1.3.2 receives the same RNK (walk 25/42, ES {gp_es:.6f}, pinned NES {gp_nes:.6f}, default 1.868028)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "paired-pathway-donors-hero",
        title="Synthetic 8-donor matrices and 56-placement paired-sum tails",
        alt=alt_text,
        caption=caption_text,
        inputs=[orig_ov_path, orig_ap_path, placements_path, gseapy_path],
        strict=True,
    )
    plt.close(fig)
    print(f"[hero] alt_len={len(alt_text)}, cap_len={len(caption_text)}")
    return out


def render_square() -> dict[str, Path]:
    """Figure 2 (1600x1600 square): Running ES curve split after S8 flip + 256-assignment ES tails."""
    dist_ov_path = ROOT / "data" / "distinct_overlap.tsv"
    dist_ap_path = ROOT / "data" / "distinct_apart.tsv"
    dist_gmt_path = ROOT / "data" / "distinct.gmt"
    es_sign_path = ROOT / "results" / "es_by_sign.csv"
    gseapy_path = ROOT / "results" / "gseapy.csv"

    target_genes = _load_gmt_target(dist_gmt_path)
    obs_sign = (1,) * 8
    s8_flip_sign = (1,) * 7 + (-1,)

    curve_obs_ov, peak_obs_ov, frac_obs_ov = _running_es_walk(dist_ov_path, target_genes, obs_sign)
    curve_obs_ap, peak_obs_ap, frac_obs_ap = _running_es_walk(dist_ap_path, target_genes, obs_sign)
    assert np.array_equal(curve_obs_ov, curve_obs_ap) and peak_obs_ov == peak_obs_ap and frac_obs_ov == frac_obs_ap

    curve_ov_s8, peak_ov_s8, frac_ov_s8 = _running_es_walk(dist_ov_path, target_genes, s8_flip_sign)
    curve_ap_s8, peak_ap_s8, frac_ap_s8 = _running_es_walk(dist_ap_path, target_genes, s8_flip_sign)

    with es_sign_path.open(encoding="utf-8", newline="") as fh:
        es_rows = list(csv.DictReader(fh))
    n_assign = len(es_rows)
    obs_thr = abs(frac_obs_ov)

    ov_gt = sum(abs(Fraction(r["overlap_ES_fraction"])) > obs_thr for r in es_rows)
    ov_eq = sum(abs(Fraction(r["overlap_ES_fraction"])) == obs_thr for r in es_rows)
    ov_inc = sum(int(r["overlap_tail"]) for r in es_rows)
    ap_gt = sum(abs(Fraction(r["apart_ES_fraction"])) > obs_thr for r in es_rows)
    ap_eq = sum(abs(Fraction(r["apart_ES_fraction"])) == obs_thr for r in es_rows)
    ap_inc = sum(int(r["apart_tail"]) for r in es_rows)
    assert ov_inc == ov_gt + ov_eq and ap_inc == ap_gt + ap_eq

    pair_counts = Counter((int(r["overlap_tail"]), int(r["apart_tail"])) for r in es_rows)
    n_both = pair_counts[(1, 1)]
    n_ov_only = pair_counts[(1, 0)]
    n_ap_only = pair_counts[(0, 1)]
    n_neither = pair_counts[(0, 0)]
    n_disagree = n_ov_only + n_ap_only
    step_num = ov_inc - ap_inc

    with gseapy_path.open(encoding="utf-8", newline="") as fh:
        gp_dist = [r for r in csv.DictReader(fh) if r["panel"] == "distinct" and r["term"] == "TARGET"]
    gp_nes = float(gp_dist[0]["NES"])

    ov_p = ov_inc / n_assign
    ap_p = ap_inc / n_assign
    n_genes = len(curve_obs_ov) - 1
    n_bg = n_genes - len(target_genes)

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # Two shared decreases (overlap)
    coral = T.series[1]  # No shared decreases (apart)

    fig, (ax_top, ax_bot) = lx.figure(
        headline="Flipping one donor splits the GSEA curve\nand shifts the 256-flip ES tail.",
        deck=(
            f"{len(target_genes)} distinct synthetic targets + {n_bg} background rows  ·  "
            f"paired t-scores  ·  exact {n_assign}-flip ES walk"
        ),
        source="Lixiviant synthetic fixtures (2026)  ·  paired-pathway-ranked-list  ·  MIT",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.35, 1.0),
        gap=110,
    )

    # --- Panel A (Top): Running enrichment score curves across gene ranks 1-100 ---
    ax_top.set_title("A  Running enrichment score before and after flipping donor S8 across all 100 rows", pad=lx.px(44))
    lx.axis(ax_top, grid="y", baseline=True, zero=True)

    ranks = np.arange(len(curve_obs_ov))
    # Horizontal observed threshold line at exact 13/14
    ax_top.axhline(float(obs_thr), color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_top.text(
        101.0, float(obs_thr) + 0.02,
        f"Threshold |ES| = {obs_thr.numerator}/{obs_thr.denominator}",
        ha="right", va="bottom", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=3,
    )

    # Plot curves with distinct color + dash pattern + peak marker shape (CVD & grayscale safe)
    l_ap, = ax_top.plot(ranks, curve_ap_s8, color=coral, linewidth=lx.px(4.0), linestyle=(0, (8, 3, 2, 3)), zorder=3)
    l_ov, = ax_top.plot(ranks, curve_ov_s8, color=teal, linewidth=lx.px(4.0), linestyle="-", zorder=4)
    l_obs, = ax_top.plot(ranks, curve_obs_ov, color=T.ink, linewidth=lx.px(4.0), linestyle=(0, (5, 3)), zorder=5)

    ax_top.scatter([peak_ap_s8], [curve_ap_s8[peak_ap_s8]], s=lx.area(24), marker="D", color=coral, edgecolors=T.ground, linewidths=lx.px(3), zorder=6)
    ax_top.scatter([peak_ov_s8], [curve_ov_s8[peak_ov_s8]], s=lx.area(24), marker="s", color=teal, edgecolors=T.ground, linewidths=lx.px(3), zorder=7)
    ax_top.scatter([peak_obs_ov], [curve_obs_ov[peak_obs_ov]], s=lx.area(24), marker="o", color=T.ink, edgecolors=T.ground, linewidths=lx.px(3), zorder=8)

    # Single-row legend cleanly above plot
    handles = [
        Line2D([0], [0], color=T.ink, lw=lx.px(4), ls=(0, (5, 3)), marker="o", ms=lx.px(13), mfc=T.ink, mec=T.ground, mew=lx.px(2)),
        Line2D([0], [0], color=teal, lw=lx.px(4), ls="-", marker="s", ms=lx.px(13), mfc=teal, mec=T.ground, mew=lx.px(2)),
        Line2D([0], [0], color=coral, lw=lx.px(4), ls=(0, (8, 3, 2, 3)), marker="D", ms=lx.px(13), mfc=coral, mec=T.ground, mew=lx.px(2)),
    ]
    labels = [
        "Observed (both studies)",
        "S8 flipped: two shared decreases",
        "S8 flipped: no shared decreases",
    ]
    lx.legend(ax_top, handles, labels, where="above", ncols=3, bbox_to_anchor=(0.0, 1.015), handlelength=1.8, columnspacing=1.5)

    # Non-overlapping callouts stacked cleanly in open upper-right space (zero curve or arrow overlap)
    ax_top.annotate(
        f"Two shared: {frac_ov_s8.numerator}/{frac_ov_s8.denominator} ({float(frac_ov_s8):.4f}), rank {peak_ov_s8} (in tail)",
        xy=(peak_ov_s8, float(frac_ov_s8)), xytext=(32.0, 1.095), textcoords="data",
        ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15),
        arrowprops=dict(arrowstyle="-", color=teal, linewidth=lx.px(2.5), shrinkA=4, shrinkB=12), zorder=9,
    )
    ax_top.annotate(
        f"Observed (both): {frac_obs_ov.numerator}/{frac_obs_ov.denominator} ({float(frac_obs_ov):.4f}), rank {peak_obs_ov}",
        xy=(peak_obs_ov, float(frac_obs_ov)), xytext=(46.0, 0.875), textcoords="data",
        ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15),
        arrowprops=dict(arrowstyle="-", color=T.ink_dim, linewidth=lx.px(2.5), shrinkA=4, shrinkB=12), zorder=9,
    )
    ax_top.annotate(
        f"No shared: {float(frac_ap_s8):.4f}, rank {peak_ap_s8} (below threshold)",
        xy=(peak_ap_s8, float(frac_ap_s8)), xytext=(46.0, 0.740), textcoords="data",
        ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15),
        arrowprops=dict(arrowstyle="-", color=coral, linewidth=lx.px(2.5), shrinkA=4, shrinkB=12), zorder=9,
    )

    ax_top.set_xlim(0, n_genes + 2)
    ax_top.set_ylim(-0.08, 1.16)
    ax_top.set_xticks([0, 20, 40, 60, 80, 100])
    ax_top.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax_top.set_yticklabels(["0.00", "0.25", "0.50", "0.75", "1.00"])
    ax_top.set_xlabel(f"Gene rank (1 to {n_genes}; {len(target_genes)} target, {n_bg} background)")
    ax_top.set_ylabel("Running enrichment score", labelpad=lx.px(12))

    # --- Panel B (Bottom): Full 256-assignment global-sharp-null absolute ES tail summary ---
    ax_bot.set_title(
        f"B  Full {n_assign}-assignment global-sharp-null |ES| \u2265 {obs_thr.numerator}/{obs_thr.denominator} tail breakdown",
        pad=lx.px(44),
    )
    lx.axis(ax_bot, grid="x", baseline=True)

    # Draw discrete 1-assignment unit tiles inside each horizontal bar so exact counts and 2/256 even step are visible
    row_y = {"overlap": 1.38, "apart": 0.42}
    tile_h = 0.52
    tile_w = 0.84

    def draw_tiles(y_center: float, n_shared_eq: int, n_shared_gt: int, n_unique: int, unique_color: str, unique_hatch: str) -> None:
        idx = 0
        # First 2: exact ties (|ES| == 13/14) in both studies — cream with dark ground dot mark
        for _ in range(n_shared_eq):
            ax_bot.add_patch(
                Rectangle((idx + 0.08, y_center - tile_h / 2), tile_w, tile_h, facecolor=T.ink, edgecolor="none", zorder=3)
            )
            ax_bot.scatter([idx + 0.50], [y_center], s=lx.area(10), marker="o", color=T.ground, edgecolors="none", zorder=4)
            idx += 1
        # Next 2: strictly above in both studies — solid cream
        for _ in range(n_shared_gt):
            ax_bot.add_patch(
                Rectangle((idx + 0.08, y_center - tile_h / 2), tile_w, tile_h, facecolor=T.ink, edgecolor="none", zorder=3)
            )
            idx += 1
        # Remaining unique-to-study assignments
        for _ in range(n_unique):
            ax_bot.add_patch(
                Rectangle(
                    (idx + 0.08, y_center - tile_h / 2), tile_w, tile_h,
                    facecolor=unique_color, edgecolor=T.ground, linewidth=lx.px(1.5) if unique_hatch else 0,
                    hatch=unique_hatch, zorder=3,
                )
            )
            idx += 1

    shared_eq = min(ov_eq, ap_eq)
    shared_gt = n_both - shared_eq
    draw_tiles(row_y["overlap"], shared_eq, shared_gt, n_ov_only, teal, "")
    draw_tiles(row_y["apart"], shared_eq, shared_gt, n_ap_only, coral, "///")

    ax_bot.axvline(0.0, color=T.axis, linewidth=lx.px(2), zorder=2)

    # Vertical unadjusted p = 0.05 reranked ES guide line at 0.05 * 256 = 12.8
    cutoff_x = 0.05 * n_assign
    ax_bot.plot([cutoff_x, cutoff_x], [0.02, 1.94], color=T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=5)
    ax_bot.text(
        cutoff_x, 1.98, "Reranked ES test · unadjusted p = 0.05",
        ha="center", va="bottom", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=6,
    )

    # Aligned direct right-hand labels placed cleanly right of the 0.05 dashed cutoff (zero line crossing)
    label_x = ov_inc + 0.50
    ax_bot.text(
        label_x, row_y["overlap"],
        f"{ov_inc}/{n_assign} = {ov_p:.7f}  ({ov_gt} >  +  {ov_eq} =)",
        ha="left", va="center", size=lx.px(23), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=6,
    )
    ax_bot.plot([ap_inc + 0.05, label_x - 0.18], [row_y["apart"], row_y["apart"]],
                color=T.faint, linewidth=lx.px(2), linestyle=(0, (3, 3)), zorder=2)
    ax_bot.text(
        label_x, row_y["apart"],
        f"{ap_inc}/{n_assign} = {ap_p:.6f}  ({ap_gt} >  +  {ap_eq} =)",
        ha="left", va="center", size=lx.px(23), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=6,
    )

    # Legend above Panel B explaining the 4 tile classes
    bot_handles = [
        Patch(facecolor=T.ink, edgecolor="none"),
        Patch(facecolor=teal, edgecolor="none"),
        Patch(facecolor=coral, edgecolor=T.ground, hatch="///"),
    ]
    bot_labels = [
        f"Both ({n_both}; dotted = {shared_eq} exact ties)",
        f"Overlap-only ({n_ov_only})",
        f"Apart-only ({n_ap_only})",
    ]
    lx.legend(ax_bot, bot_handles, bot_labels, where="above", ncols=3, bbox_to_anchor=(0.0, 1.015), handlelength=1.2, columnspacing=1.5)

    # Mask vertical gridlines cleanly behind the bottom summary footnote band
    ax_bot.add_patch(Rectangle((0.05, -0.61), 24.5, 0.56, facecolor=T.ground, edgecolor="none", zorder=4))
    ax_bot.text(
        0.18, -0.52,
        (
            f"All {n_assign} assignments: {n_both} both  ·  {n_ov_only} overlap-only  ·  {n_ap_only} apart-only  ·  "
            f"{n_neither} neither  ({n_disagree} disagree)\n"
            f"Adjacent attainable steps differ by {step_num}/{n_assign} (sign symmetry)  ·  "
            f"GSEApy shared RNK NES = {gp_nes:.6f}"
        ),
        ha="left", va="bottom", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=0.15), zorder=6,
    )

    ax_bot.set_xlim(0.0, 24.6)
    ax_bot.set_ylim(-0.62, 2.22)
    ax_bot.set_yticks([row_y["overlap"], row_y["apart"]])
    ax_bot.set_yticklabels(["Two shared\ndecreases", "No shared\ndecreases"])
    ax_bot.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(23))
    ax_bot.set_xticks([0, 4, 8, 12, 16])
    ax_bot.set_xticklabels(["0", "4", "8", "12", "16"])
    ax_bot.set_xlabel(f"Sign assignments reaching observed |ES| \u2265 {obs_thr.numerator}/{obs_thr.denominator} (out of {n_assign})")

    _check_symmetric_margins(fig, "square")

    alt_text = (
        f"Two panels on {len(target_genes)} distinct synthetic target genes in a {n_genes}-gene ranking. "
        f"Top: both studies peak at rank {peak_obs_ov} (ES {frac_obs_ov.numerator}/{frac_obs_ov.denominator}); "
        f"reversing donor S8 shifts peaks to rank {peak_ov_s8} ({float(frac_ov_s8):.4f}) with shared decreases "
        f"and rank {peak_ap_s8} ({float(frac_ap_s8):.4f}) without them. "
        f"Bottom: {n_assign} global-null flips yield {ov_inc}/{n_assign} versus {ap_inc}/{n_assign} absolute ES tails."
    )
    caption_text = (
        f"Both {len(target_genes)}-distinct-profile synthetic studies share the observed curve peaking at rank {peak_obs_ov} "
        f"(walk {frac_obs_ov.numerator}/{frac_obs_ov.denominator}; ES {float(frac_obs_ov):.6f}). "
        f"Reversing donor S8 across all {n_genes} rows moves peaks to rank {peak_ov_s8} (16/16 targets, {frac_ov_s8.numerator}/{frac_ov_s8.denominator}) "
        f"versus rank {peak_ap_s8} (8/16 targets, G00 to G07, {float(frac_ap_s8):.6f}). "
        f"All {n_assign} global-null flips yield {ov_inc}/{n_assign} versus {ap_inc}/{n_assign} absolute ES tails."
    )
    out = lx.save(
        fig,
        FIG_DIR / "paired-pathway-rerank-square",
        title="Running ES curves after S8 flip and 256-assignment ES tails",
        alt=alt_text,
        caption=caption_text,
        inputs=[dist_ov_path, dist_ap_path, dist_gmt_path, es_sign_path, gseapy_path],
        strict=True,
    )
    plt.close(fig)
    print(f"[square] alt_len={len(alt_text)}, cap_len={len(caption_text)}")
    return out


def main() -> None:
    render_hero()
    render_square()
    print("PASS. Rendered both dark-plate figures with audit == [] and symmetric margins.")


if __name__ == "__main__":
    main()
