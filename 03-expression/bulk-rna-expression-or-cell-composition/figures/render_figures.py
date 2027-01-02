"""Render both Lixiviant dark-plate publication figures from companion tables.

Reads strictly from ../pilot/signature.csv, ../pilot/sprint_mixtures.csv,
../results/profiles.csv, and ../new_checks/paired_change.csv (zero hardcoded
empirical literals). Enforces symmetric 72 px canvas margins (min_x >= 72.0,
content_max_x <= 1527.0 px) and lixfig.audit(fig) == [] (strict=True).

Set LIXIVIANT_FONT_DIR to a folder holding static Inter (400, 500, 600) and
Source Serif 4 (400) TTF files before running.
"""
from __future__ import annotations

import csv
import itertools
import sys
from fractions import Fraction as Q
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent
COMP_DIR = FIG_DIR.parent
PILOT_DIR = COMP_DIR / "pilot"
RESULTS_DIR = COMP_DIR / "results"
NEW_CHECKS_DIR = COMP_DIR / "new_checks"
sys.path.insert(0, str(FIG_DIR))

import matplotlib
matplotlib.use("Agg")
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle
from matplotlib.text import Text

import lixfig as lx


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _box_minmax(y0: Q, y1: Q, w0_lo: Q, w0_hi: Q, w1_lo: Q, w1_hi: Q, b: Q) -> tuple[float, float]:
    vals = [
        (b + (y1 - b) / q) / (b + (y0 - b) / p)
        for p, q in itertools.product((w0_lo, w0_hi), (w1_lo, w1_hi))
    ]
    return float(min(vals)), float(max(vals))


def _check_symmetric_margins(
    fig, label: str, *, min_allowed: float = 72.0, max_allowed: float = 1527.0
) -> tuple[float, float]:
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
    overflows = []
    for txt in fig.findobj(Text):
        s = txt.get_text().strip()
        if not s or not txt.get_visible() or id(txt) in unused:
            continue
        box = txt.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        if box.x0 < min_x:
            min_x = box.x0
            worst_left = s.replace("\n", " ")[:44]
        if box.x1 > max_x:
            max_x = box.x1
            worst_right = s.replace("\n", " ")[:44]
        if s != "lixiviant.ai" and box.x1 > content_max_x:
            content_max_x = box.x1
            worst_content_right = s.replace("\n", " ")[:44]
        if box.x0 < min_allowed - 0.5 or (s != "lixiviant.ai" and box.x1 > max_allowed + 0.5):
            overflows.append((box.x0, box.x1, s.replace("\n", " ")[:48]))
    for x0, x1, txt_s in overflows:
        print(f"  [{label}] OVERFLOW x0={x0:.1f} x1={x1:.1f}: '{txt_s}'")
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


def render_hero() -> dict[str, Path]:
    """Figure 1 (1600x900 wide): 4-donor GSE107011 surge despite -25% CD8A + TIL10 inversion curve."""
    prof_path = RESULTS_DIR / "profiles.csv"
    sig_path = PILOT_DIR / "signature.csv"
    mix_path = PILOT_DIR / "sprint_mixtures.csv"

    prof_rows = _read_csv(prof_path)
    sig_row = _read_csv(sig_path)[0]
    mix_rows = _read_csv(mix_path)

    donors = [r["donor"] for r in prof_rows]
    starts = [float(r["start"]) for r in prof_rows]
    ends = [float(r["end"]) for r in prof_rows]
    ratios = [float(r["ratio"]) for r in prof_rows]
    min_ratio, max_ratio = min(ratios), max(ratios)
    min_start, max_start = min(starts), max(starts)
    min_end, max_end = min(ends), max(ends)

    a_q = Q(sig_row["cd8"])
    b_q = Q(sig_row["cd4"])
    y0_q = Q(1, 10) * a_q + Q(9, 10) * b_q
    y1_q = Q(3, 10) * Q(3, 4) * a_q + Q(7, 10) * b_q
    w_star_q = (y1_q - b_q) / (a_q - b_q)
    w_star_pct = float(w_star_q) * 100.0

    mix_by_w = {round(float(r["final_cd8_weight"]), 4): float(r["cd8_marker_multiplier"]) for r in mix_rows}
    m_at_20 = mix_by_w[0.2]
    m_at_30 = mix_by_w[0.3]

    lo2, hi2 = _box_minmax(y0_q, y1_q, Q("0.08"), Q("0.12"), Q("0.28"), Q("0.32"), b_q)
    lo3, hi3 = _box_minmax(y0_q, y1_q, Q("0.07"), Q("0.13"), Q("0.27"), Q("0.33"), b_q)

    a_f, b_f, y1_f = float(a_q), float(b_q), float(y1_q)
    w_grid_up = np.linspace(0.10, float(w_star_q), 200)
    m_grid_up = (y1_f - (1.0 - w_grid_up) * b_f) / (w_grid_up * a_f)
    w_grid_dn = np.linspace(float(w_star_q), 0.35, 200)
    m_grid_dn = (y1_f - (1.0 - w_grid_dn) * b_f) / (w_grid_dn * a_f)

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]

    fig, (ax_donor, ax_curve) = lx.figure(
        headline=(
            f"Bulk CD8A rises {min_ratio:.2f}\u00d7\u2013{max_ratio:.2f}\u00d7 while falling\n"
            f"25% inside CD8; sign flips at {w_star_pct:.2f}% RNA."
        ),
        deck=(
            f"Left: software mixtures of {len(donors)} GSE107011 profiles (10% \u2192 30% CD8 RNA, \u221225% CD8A)"
            "  \u00b7  Right: TIL10 baseline"
        ),
        source="Monaco et al. (2019) · GSE107011 · Finotello et al. (2019) · TIL10 · CC BY 4.0",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.02, 1.18),
        gap=88,
    )

    # --- Panel A (Left): 4-donor paired start -> end endogenous TPM ---
    ax_donor.set_title("A  Software mixtures of GSE107011 profiles", pad=lx.px(44))
    lx.axis(ax_donor, grid="x", baseline=False)
    ax_donor.spines["left"].set_visible(False)

    leg_a = [
        Line2D([0], [0], marker="o", linestyle="None", markersize=lx.px(13), markerfacecolor=T.ground,
               markeredgecolor=T.muted, markeredgewidth=lx.px(2.6), label="Start (10% CD8)"),
        Line2D([0], [0], marker="D", linestyle="None", markersize=lx.px(13), markerfacecolor=coral,
               markeredgecolor=T.ground, markeredgewidth=lx.px(2.0), label="End (30%, \u221225% CD8A)"),
    ]
    lx.legend(ax_donor, leg_a, [h.get_label() for h in leg_a], where="above", ncols=2, columnspacing=0.9)

    y_pos = list(range(len(donors)))[::-1]
    for yv, d, s_val, e_val, rat in zip(y_pos, donors, starts, ends, ratios):
        ax_donor.plot([s_val, e_val], [yv, yv], color=coral, linewidth=lx.px(3.8), zorder=2)
        ax_donor.scatter(
            [s_val], [yv], s=lx.area(18), marker="o",
            facecolors=T.ground, edgecolors=T.muted, linewidths=lx.px(3.0), zorder=4,
        )
        ax_donor.scatter(
            [e_val], [yv], s=lx.area(20), marker="D",
            facecolors=coral, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=5,
        )
        ax_donor.text(
            s_val - 7.0, yv, f"{s_val:.1f}",
            ha="right", va="center", size=lx.px(22), color=T.muted,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.2), zorder=5,
        )
        ax_donor.text(
            e_val + 8.0, yv, f"{e_val:.1f} ({rat:.2f}\u00d7)",
            ha="left", va="center", size=lx.px(22), weight=500, color=T.text,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.2), zorder=5,
        )

    ax_donor.plot([0, 0], [-0.42, len(donors) - 0.55], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_donor.add_patch(Rectangle((-6.0, -1.28), 308.0, 0.72, facecolor=T.ground, edgecolor="none", zorder=4))
    ax_donor.text(
        4.0, -0.92,
        "Constructed naive CD8 + CD4 mixtures; not clinical shifts.",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.2), zorder=5,
    )

    ax_donor.set_yticks(y_pos)
    ax_donor.set_yticklabels(donors)
    ax_donor.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_donor.set_xlim(-4.0, 296.0)
    ax_donor.set_xticks([0, 50, 100, 150, 200])
    ax_donor.set_xticklabels(["0", "50", "100", "150", "200"])
    ax_donor.set_ylim(-1.26, len(donors) - 0.42)
    ax_donor.set_xlabel("Bulk CD8A (endogenous TPM)", labelpad=lx.px(10))

    # --- Panel B (Right): TIL10 fixed-baseline inversion curve ---
    ax_curve.set_title("B  Fixed-baseline TIL10 inversion curve", pad=lx.px(44))
    lx.axis(ax_curve, grid="y", baseline=True)

    ax_curve.axvspan(20.0, 30.0, color="#1d1d22", alpha=0.95, zorder=1)
    ax_curve.text(
        25.0, 0.28, "20\u201330% range\nspans both signs",
        ha="center", va="bottom", size=lx.px(22), color=T.muted, linespacing=1.18,
        bbox=dict(facecolor="#1d1d22", edgecolor="none", pad=1.5), zorder=4,
    )

    ax_curve.axhline(1.0, color=T.muted, linewidth=lx.px(2.4), linestyle=(0, (5, 4)), zorder=2)
    ax_curve.plot([w_star_pct, w_star_pct], [0.64, 1.0], color=T.faint, linewidth=lx.px(2.0), linestyle=":", zorder=2)

    ax_curve.plot(w_grid_up * 100.0, m_grid_up, color=coral, linewidth=lx.px(4.2), linestyle="-", zorder=3)
    ax_curve.plot(w_grid_dn * 100.0, m_grid_dn, color=teal, linewidth=lx.px(4.2), linestyle="-", zorder=3)

    ax_curve.scatter([20.0], [m_at_20], s=lx.area(20), marker="^", facecolors=coral, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=5)
    ax_curve.scatter([w_star_pct], [1.0], s=lx.area(22), marker="D", facecolors=T.ink, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=6)
    ax_curve.scatter([30.0], [m_at_30], s=lx.area(20), marker="v", facecolors=teal, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=5)

    ax_curve.annotate(
        f"20%: {m_at_20:.3f}\u00d7\n(higher)",
        xy=(20.0, m_at_20), xytext=(10.6, 0.72),
        ha="left", va="center", size=lx.px(22), color=T.text, weight=500, linespacing=1.18,
        arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2.0), shrinkA=4, shrinkB=10),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=6,
    )
    ax_curve.annotate(
        f"Equality: {w_star_pct:.2f}%",
        xy=(w_star_pct, 1.0), xytext=(24.4, 1.32),
        ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
        arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2.0), shrinkA=4, shrinkB=10),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=6,
    )
    ax_curve.annotate(
        f"30%: {m_at_30:.3f}\u00d7\n(lower)",
        xy=(30.0, m_at_30), xytext=(35.3, 0.42),
        ha="right", va="center", multialignment="left", size=lx.px(22), color=T.text, weight=500, linespacing=1.18,
        arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2.0), shrinkA=4, shrinkB=10),
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=6,
    )

    ax_curve.text(
        35.3, 2.34,
        f"Both shares uncertain (10%, 30%):\n"
        f"\u00b12 pp: {lo2:.3f}\u2013{hi2:.3f}\u00d7 (decrease)\n"
        f"\u00b13 pp: {lo3:.3f}\u2013{hi3:.3f}\u00d7 (spans 1)",
        ha="right", va="top", multialignment="left", size=lx.px(22), color=T.text, linespacing=1.34,
        bbox=dict(facecolor="#111114", edgecolor=T.faint, linewidth=lx.px(1.6), pad=8.0), zorder=6,
    )

    leg_b = [
        Line2D([0], [0], color=coral, linewidth=lx.px(4.0), marker="^", markersize=lx.px(11), label="Implies increase (>1\u00d7)"),
        Line2D([0], [0], color=teal, linewidth=lx.px(4.0), marker="v", markersize=lx.px(11), label="Implies decrease (<1\u00d7)"),
    ]
    lx.legend(ax_curve, leg_b, [h.get_label() for h in leg_b], where="above", ncols=2, columnspacing=1.0)

    ax_curve.set_xlim(9.5, 36.2)
    ax_curve.set_xticks([10, 15, 20, 25, 30, 35])
    ax_curve.set_xticklabels(["10%", "15%", "20%", "25%", "30%", "35%"])
    ax_curve.set_ylim(0.20, 2.48)
    ax_curve.set_yticks([0.5, 1.0, 1.5, 2.0])
    ax_curve.set_yticklabels(["0.5\u00d7", "1.0\u00d7", "1.5\u00d7", "2.0\u00d7"])
    ax_curve.set_xlabel("Assumed final CD8 RNA share", labelpad=lx.px(10))
    ax_curve.set_ylabel("Implied within-CD8 multiplier", labelpad=lx.px(10))

    _check_symmetric_margins(fig, "hero")

    alt_text = (
        f"Two panels on constructed immune mixtures. Left: in {len(donors)} GSE107011 donors, bulk CD8A rises "
        f"{min_ratio:.2f}x-{max_ratio:.2f}x ({min_start:.1f}-{max_start:.1f} to {min_end:.1f}-{max_end:.1f} TPM) "
        f"despite -25% within CD8 (10% to 30% CD8 RNA). Right: TIL10 curve crosses 1.000x at {w_star_pct:.2f}% CD8 RNA "
        f"({m_at_20:.3f}x at 20%, {m_at_30:.3f}x at 30%); +/-2 pp bounds decrease ({lo2:.3f}-{hi2:.3f}x) while +/-3 pp "
        f"spans 1 ({lo3:.3f}-{hi3:.3f}x)."
    )
    assert len(alt_text) <= 360, f"Hero alt_text too long ({len(alt_text)} > 360)"
    y1_til = float(y1_q)
    til_ratio = float(y1_q / y0_q)
    caption = (
        f"Constructed bulk CD8A mixtures and fixed-baseline inversion bounds. Left: mixing naive CD8 and naive CD4 "
        f"endogenous TPM profiles from {len(donors)} GSE107011 donors ({', '.join(donors)}) raises bulk CD8A "
        f"{min_ratio:.2f}\u00d7 to {max_ratio:.2f}\u00d7 ({min_start:.1f}\u2013{max_start:.1f} to "
        f"{min_end:.1f}\u2013{max_end:.1f} TPM) when CD8 RNA share increases from 10% to 30% even though within-CD8 "
        f"CD8A was reduced by 25%. Right: under the fixed TIL10 baseline at its constructed final bulk signal "
        f"({y1_til:.2f} TPM, {til_ratio:.2f}\u00d7 baseline), implied within-CD8 expression crosses 1.000\u00d7 at "
        f"{w_star_pct:.2f}% CD8 RNA ({w_star_pct:.4f}% to 4 decimals), giving an increase below that threshold "
        f"({m_at_20:.3f}\u00d7 at 20%) and a decrease above it ({m_at_30:.3f}\u00d7 at 30%); allowing independent error "
        f"around both shares resolves a decrease at \u00b12 pp ({lo2:.3f}\u2013{hi2:.3f}\u00d7) and spans equality at "
        f"\u00b13 pp ({lo3:.3f}\u2013{hi3:.3f}\u00d7)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "bulk-expression-composition-hero",
        title="Bulk CD8A increases despite a 25% within-CD8 drop across four GSE107011 profiles and TIL10 inversion threshold",
        alt=alt_text,
        caption=caption,
        inputs=[prof_path, sig_path, mix_path],
        strict=True,
    )
    return out


def render_paired_change() -> dict[str, Path]:
    """Figure 2 (1600x900 wide): Paired-change sensitivity on TIL10 7-13% x 27-33% share box."""
    sig_path = PILOT_DIR / "signature.csv"
    pc_path = NEW_CHECKS_DIR / "paired_change.csv"

    sig_row = _read_csv(sig_path)[0]
    pc_rows = _read_csv(pc_path)

    a_q = Q(sig_row["cd8"])
    b_q = Q(sig_row["cd4"])
    y0_q = Q(1, 10) * a_q + Q(9, 10) * b_q
    y1_q = Q(3, 10) * Q(3, 4) * a_q + Q(7, 10) * b_q
    R_q = (y1_q - b_q) / (y0_q - b_q)
    R = float(R_q)

    def rel_pct(u: int, v: int) -> float:
        ratio = (b_q + (y1_q - b_q) / Q(v, 100)) / (b_q + (y0_q - b_q) / Q(u, 100))
        return float((ratio - 1) * 100)

    # Verify against paired_change.csv (zero hardcoded literals)
    row_unc = pc_rows[0]   # 14-26 pp (unconstrained corners on 7-13 x 27-33)
    row_17 = pc_rows[3]    # 17-23 pp gain
    assert row_unc["decision"] == "unresolved" and row_17["decision"] == "decrease"
    w0_hi = float(row_unc["min_gap_w0"]) * 100.0   # 13%
    w1_lo = float(row_unc["min_gap_w1"]) * 100.0   # 27%
    hi_corner_ratio = float(row_unc["min_gap_example_ratio"])  # 1.0816x
    higher_pct = (hi_corner_ratio - 1.0) * 100.0  # +8.16%
    w0_lo = float(row_unc["max_gap_w0"]) * 100.0   # 7%
    w1_hi = float(row_unc["max_gap_w1"]) * 100.0   # 33%
    lo_corner_ratio = float(row_unc["max_gap_example_ratio"])  # 0.4780x
    lo_corner_pct = (1.0 - lo_corner_ratio) * 100.0  # 52.20%
    unc_lo_pp = int(round(float(row_unc["gain_min_pp"])))  # 14 pp
    unc_hi_pp = int(round(float(row_unc["gain_max_pp"])))  # 26 pp
    lower_pct = rel_pct(10, 30)  # -25.0%
    corner_w0 = float(row_17["min_gap_w0"]) * 100.0  # 13%
    corner_w1 = float(row_17["min_gap_w1"]) * 100.0  # 30%
    corner_ratio = float(row_17["min_gap_example_ratio"])  # 0.9739x
    corner_pct = (corner_ratio - 1.0) * 100.0  # -2.61%
    gain_lo_pp = int(round(float(row_17["gain_min_pp"])))
    gain_hi_pp = int(round(float(row_17["gain_max_pp"])))
    assert 12.0 < 27.0 / R < 13.0 and 29.0 < 13.0 * R < 30.0

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]
    coral = T.series[1]
    teal_fill = "#0e3b36"
    coral_fill = "#5c281a"
    excl_fill = "#18181d"

    fig, (ax_unc, ax_pair) = lx.figure(
        headline=(
            "Bounding the paired gain in CD8 RNA\n"
            "rules out every within-CD8 increase."
        ),
        deck=(
            f"TIL10 worked example (bulk {float(y0_q):.2f} \u2192 {float(y1_q):.2f}, fixed B = {float(b_q):.4f})"
            f"  \u00b7  No change along w1 = {R:.4f} \u00d7 w0"
        ),
        source="Finotello et al. (2019) · TIL10 (CD8A) · CC BY 4.0",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.0, 1.0),
        gap=96,
    )

    from matplotlib.patches import Rectangle

    for idx, ax in enumerate((ax_unc, ax_pair)):
        title_txt = (
            "A  Both directions fit (any pair in box)"
            if idx == 0
            else f"B  Only a decrease fits ({gain_lo_pp}\u2013{gain_hi_pp} pp gain)"
        )
        ax.set_title(title_txt, pad=lx.px(46))
        lx.axis(ax, grid=None, baseline=True)
        ax.spines["left"].set_visible(True)
        ax.spines["left"].set_color(T.faint)
        ax.spines["bottom"].set_color(T.faint)

        ax.set_xlim(6.72, 13.28)
        ax.set_ylim(26.72, 33.28)
        ax.set_xticks(range(7, 14))
        ax.set_xticklabels([f"{v}%" for v in range(7, 14)])
        ax.set_yticks(range(27, 34))
        ax.set_yticklabels([f"{v}%" for v in range(27, 34)])
        ax.set_xlabel("Starting CD8 RNA share", labelpad=lx.px(10))
        if idx == 0:
            ax.set_ylabel("Final CD8 RNA share", labelpad=lx.px(10))

        # Framed [7, 13] x [27, 33] sensitivity box on dark plate
        if idx == 0:
            ax.add_patch(
                Rectangle((7.0, 27.0), 6.0, 6.0, facecolor=teal_fill, edgecolor=T.faint, linewidth=lx.px(1.8), zorder=1)
            )
            ax.add_patch(
                Polygon(
                    [(27.0 / R, 27.0), (13.0, 27.0), (13.0, 13.0 * R)],
                    facecolor=coral_fill, edgecolor=coral, linewidth=lx.px(1.2), hatch="///", zorder=2,
                )
            )
            leg_a = [
                Patch(facecolor=teal_fill, edgecolor=teal, linewidth=lx.px(1.6), label="Lower within CD8"),
                Patch(facecolor=coral_fill, edgecolor=coral, linewidth=lx.px(1.4), hatch="///", label="Higher within CD8"),
            ]
            lx.legend(ax, leg_a, [h.get_label() for h in leg_a], where="above", ncols=2, columnspacing=1.0)
        else:
            ax.add_patch(
                Rectangle((7.0, 27.0), 6.0, 6.0, facecolor=excl_fill, edgecolor=T.faint, linewidth=lx.px(1.8), zorder=1)
            )
            ax.add_patch(
                Polygon(
                    [(7.0, 27.0), (7.0, 30.0), (10.0, 33.0), (13.0, 33.0), (13.0, 30.0), (10.0, 27.0)],
                    facecolor=teal_fill, edgecolor="none", zorder=2,
                )
            )
            ax.plot([7.0, 10.0], [30.0, 33.0], color=T.muted, linewidth=lx.px(2.4), zorder=3)
            ax.plot([10.0, 13.0], [27.0, 30.0], color=T.muted, linewidth=lx.px(2.4), zorder=3)
            leg_b = [
                Patch(facecolor=excl_fill, edgecolor=T.faint, linewidth=lx.px(1.6), label="Excluded by gain"),
                Line2D([0], [0], color=T.ink, linewidth=lx.px(3.0), linestyle=(0, (3.2, 2.6)), label="No change (1.0\u00d7)"),
            ]
            lx.legend(ax, leg_b, [h.get_label() for h in leg_b], where="above", ncols=2, columnspacing=1.0, handlelength=2.2)

        # Subtle internal gridlines strictly inside [7, 13] x [27, 33]
        for gx in range(8, 13):
            ax.plot([gx, gx], [27.0, 33.0], color="#ffffff", alpha=0.09, linewidth=lx.px(1.2), zorder=2.5)
        for gy in range(28, 33):
            ax.plot([7.0, 13.0], [gy, gy], color="#ffffff", alpha=0.09, linewidth=lx.px(1.2), zorder=2.5)

        # Crisp outer box frame on top of fills
        ax.add_patch(
            Rectangle((7.0, 27.0), 6.0, 6.0, facecolor="none", edgecolor=T.faint, linewidth=lx.px(1.8), zorder=3.5)
        )

        # Dashed cream no-change line w1 = R * w0
        ax.plot([27.0 / R, 13.0], [27.0, 13.0 * R], color=T.ink, linewidth=lx.px(3.4), linestyle=(0, (5, 4)), zorder=4)

        # Reference point (10%, 30%): 25% lower
        ax.scatter(
            [10.0], [30.0], s=lx.area(22), marker="v",
            facecolors=teal, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=6,
        )

        if idx == 0:
            ax.text(
                10.0, 30.98, f"10% \u2192 30%\n{abs(lower_pct):.0f}% lower",
                ha="center", va="center", size=lx.px(22), weight=500, color=T.text, linespacing=1.18,
                bbox=dict(facecolor=teal_fill, edgecolor="none", pad=2.0), zorder=7,
            )
            ax.scatter(
                [w0_hi], [w1_lo], s=lx.area(22), marker="^",
                facecolors=coral, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=7,
            )
            ax.annotate(
                f"{w0_hi:.0f}% \u2192 {w1_lo:.0f}%\n+{higher_pct:.2f}% higher",
                xy=(w0_hi, w1_lo), xytext=(11.15, 28.05),
                ha="right", va="center", multialignment="left", size=lx.px(22), weight=500, color=T.ink, linespacing=1.18,
                arrowprops=dict(arrowstyle="-", color=T.ink, linewidth=lx.px(2.2), shrinkA=4, shrinkB=12),
                bbox=dict(facecolor=teal_fill, edgecolor="none", pad=2.2), zorder=7,
            )
            ax.annotate(
                "No-change line\n(dashed)",
                xy=(12.60, 12.60 * R), xytext=(11.92, 30.85),
                ha="center", va="bottom", size=lx.px(22), color=T.muted, linespacing=1.16,
                arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2.0), shrinkA=4, shrinkB=6),
                bbox=dict(facecolor=teal_fill, edgecolor="none", pad=1.8), zorder=6,
            )
        else:
            ax.text(
                10.0, 29.02, f"10% \u2192 30%\n{abs(lower_pct):.0f}% lower",
                ha="center", va="center", size=lx.px(22), weight=500, color=T.text, linespacing=1.18,
                bbox=dict(facecolor=teal_fill, edgecolor="none", pad=2.0), zorder=7,
            )
            ax.scatter(
                [corner_w0], [corner_w1], s=lx.area(22), marker="D",
                facecolors=T.ink, edgecolors=T.ground, linewidths=lx.px(2.4), zorder=7,
            )
            ax.annotate(
                f"{corner_w0:.0f}% \u2192 {corner_w1:.0f}%\n\u2212{abs(corner_pct):.2f}% ({corner_ratio:.4f}\u00d7)",
                xy=(corner_w0, corner_w1), xytext=(12.40, 31.95),
                ha="right", va="center", multialignment="left", size=lx.px(22), weight=500, color=T.ink, linespacing=1.18,
                arrowprops=dict(arrowstyle="-", color=T.ink, linewidth=lx.px(2.2), shrinkA=4, shrinkB=12),
                bbox=dict(facecolor=teal_fill, edgecolor="none", pad=2.2), zorder=7,
            )
            ax.text(
                7.20, 32.65, "Excluded\n(>23 pp)",
                ha="left", va="top", size=lx.px(22), color=T.muted, linespacing=1.15,
                bbox=dict(facecolor=excl_fill, edgecolor="none", pad=1.5), zorder=6,
            )
            ax.annotate(
                "Excluded\n(<17 pp)",
                xy=(11.55, 27.60), xytext=(9.65, 27.60),
                ha="right", va="center", multialignment="right", size=lx.px(22), color=T.muted, linespacing=1.15,
                arrowprops=dict(arrowstyle="-", color=T.muted, linewidth=lx.px(2.0), shrinkA=4, shrinkB=4),
                bbox=dict(facecolor=teal_fill, edgecolor="none", pad=1.8), zorder=6,
            )

    _check_symmetric_margins(fig, "paired-change")

    alt_text = (
        f"Two panels on the TIL10 CD8A example ({w0_lo:.0f}-{w0_hi:.0f}% start, {w1_lo:.0f}-{w1_hi:.0f}% end CD8 RNA; "
        f"no-change line w1 = {R:.4f} w0). Left: unconstrained share pairs fit both directions, from {w0_hi:.0f}% to "
        f"{w1_lo:.0f}% (+{higher_pct:.2f}% higher) to {w0_lo:.0f}% to {w1_hi:.0f}% ({lo_corner_pct:.2f}% lower; "
        f"center 10% to 30% is {abs(lower_pct):.0f}% lower). Right: requiring a {gain_lo_pp}-{gain_hi_pp} pp paired "
        f"gain cuts off both extreme corners so every remaining pair lies above the line ({corner_w0:.0f}% to "
        f"{corner_w1:.0f}% is {corner_ratio:.4f}x, -{abs(corner_pct):.2f}%)."
    )
    assert len(alt_text) <= 400, f"Paired-change alt_text too long ({len(alt_text)} > 400)"
    caption = (
        f"Paired-change sensitivity on the fixed-background TIL10 CD8A example (bulk {float(y0_q):.2f} to "
        f"{float(y1_q):.2f}, B = {float(b_q):.4f}; no-change boundary w1 = {R:.4f} \u00d7 w0). Left: across all "
        f"share pairs in {w0_lo:.0f}\u2013{w0_hi:.0f}% and {w1_lo:.0f}\u2013{w1_hi:.0f}%, both within-CD8 directions "
        f"fit, spanning the extreme corners {w0_hi:.0f}% to {w1_lo:.0f}% (+{higher_pct:.2f}% higher, "
        f"{hi_corner_ratio:.4f}\u00d7) and {w0_lo:.0f}% to {w1_hi:.0f}% (\u2212{lo_corner_pct:.2f}% lower, "
        f"{lo_corner_ratio:.4f}\u00d7), with the center 10% to 30% at {abs(lower_pct):.0f}% lower. Right: adding "
        f"a paired gain bound of {gain_lo_pp}\u2013{gain_hi_pp} percentage points cuts off both extreme corners "
        f"({unc_lo_pp} pp and {unc_hi_pp} pp gains), placing every remaining valid pair strictly above the "
        f"no-change line (worst surviving corner {corner_w0:.0f}% to {corner_w1:.0f}% yields {corner_ratio:.4f}\u00d7, "
        f"or \u2212{abs(corner_pct):.2f}%)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "bulk-expression-paired-change",
        title="Paired CD8 RNA share gain excludes every within-CD8 increase on the TIL10 sensitivity box",
        alt=alt_text,
        caption=caption,
        inputs=[sig_path, pc_path],
        strict=True,
    )
    return out


def main() -> int:
    hero = render_hero()
    pc = render_paired_change()
    print("Rendered:", hero["png"].name, "and", pc["png"].name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
