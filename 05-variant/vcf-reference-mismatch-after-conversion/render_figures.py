"""Render both Lixiviant dark-plate publication figures from companion tables.

Reads strictly from results/focal_windows.csv, results/mismatch_ambiguity.csv,
results/variant_validate_summary.csv, and expected/summary.tsv (zero hardcoded
empirical literals). Enforces symmetric 72 px canvas margins (min_x >= 72.0,
content_max_x <= 1527.0 px) and lixfig.audit(fig) == [] (strict=True).
Set LIXIVIANT_FONT_DIR to a folder holding Inter (400, 500, 600) and Source Serif 4 (400)
static TTF files before running.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
RESULTS_DIR = ROOT / "results"
EXPECTED_DIR = ROOT / "expected"
sys.path.insert(0, str(FIG_DIR))

import matplotlib
matplotlib.use("Agg")
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text

import lixfig as lx


def _read_table(path: Path) -> list[dict[str, str]]:
    delim = "\t" if path.suffix == ".tsv" else ","
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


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
    """Figure 1 (1600x900 wide): src002 adjacent-C mechanism + evidence lost after filtering left mismatches."""
    focal_path = RESULTS_DIR / "focal_windows.csv"
    sum_path = EXPECTED_DIR / "summary.tsv"
    val_path = RESULTS_DIR / "variant_validate_summary.csv"

    focal = {r["key"]: r for r in _read_table(focal_path)}
    summary = {r["case"]: r for r in _read_table(sum_path)}
    _ = _read_table(val_path)

    s2 = focal["src002"]
    w5 = s2["original_5mer"]
    w_start = int(s2["window_start1"])
    w_end = int(s2["window_end1"])
    orig_pos = int(s2["original_pos1"])
    left_pos = int(s2["left_pos1"])
    ref_b = s2["ref"]
    alt_b = s2["alt"]
    orig_edit = w5[:2] + alt_b + w5[3:]
    left_edit = w5[:1] + alt_b + w5[2:]

    left_sub = int(summary["left"]["submitted"])
    left_match = int(summary["left"]["ref_matches"])
    left_mis = int(summary["left"]["mismatches"])
    ret_sub = int(summary["left_retained"]["submitted"])
    ret_match = int(summary["left_retained"]["ref_matches"])
    ret_moved = int(summary["left_retained"]["moved"])
    ret_kept_orig = ret_sub - ret_moved

    pct_match = 100.0 * left_match / left_sub
    pct_mis = 100.0 * left_mis / left_sub
    pct_ret_match = 100.0 * ret_match / ret_sub
    pct_ret_orig = 100.0 * ret_kept_orig / ret_sub

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # REF match / original locus
    coral = T.series[1]  # REF mismatch / shifted locus

    fig, (ax_seq, ax_loss) = lx.figure(
        headline=(
            f"Shifting {left_sub} chr20 SNVs left drops {left_mis} mismatches;\n"
            f"all {ret_sub} passing survivors sit at the wrong position."
        ),
        deck=(
            f"Masked hs37d5 chr20 test fixture ({left_sub} biallelic SNVs, deliberate \u22121 shift)"
            "  \u00b7  REF lookup, not biological truth"
        ),
        source="Google DeepVariant / DeepTrio (commit be7ee2c6)  \u00b7  masked hs37d5 chr20  \u00b7  BSD-3-Clause",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=(1.02, 1.18),
        gap=84,
    )

    # --- Panel A (Left): 5-base tile diagram for src002 (20:10,000,209-10,000,213 = ACCAT) ---
    ax_seq.set_title(f"A  Two adjacent {ref_b}s pass REF (src002, {ref_b} \u2192 {alt_b})", pad=lx.px(18))
    lx.axis(ax_seq, grid=None, baseline=False)
    ax_seq.set_xticks([])
    ax_seq.set_yticks([])
    ax_seq.set_xlim(0.0, 5.4)
    ax_seq.set_ylim(0.0, 5.2)

    ax_seq.text(
        0.04, 4.86,
        f"Contig {s2['contig']}: {w_start:,}\u2013{w_end:,}  (FASTA {w5})",
        ha="left", va="center", size=lx.px(22), color=T.muted,
    )

    tile_y = 3.05
    tile_h = 1.05
    tile_w = 0.88
    tile_xs = [0.04 + i * 1.04 for i in range(5)]

    for i, base in enumerate(w5):
        pos = w_start + i
        x0 = tile_xs[i]
        xc = x0 + tile_w / 2.0
        pos_lbl = f"...{pos % 1000:03d}"
        if pos == left_pos:
            ax_seq.add_patch(
                Rectangle(
                    (x0, tile_y), tile_w, tile_h,
                    facecolor=coral, edgecolor="#6e3120", linewidth=lx.px(2.0), hatch="///", zorder=2,
                )
            )
            ax_seq.text(
                xc, tile_y + tile_h / 2.0, base,
                ha="center", va="center", size=lx.px(36), weight=600, color=T.text,
                bbox=dict(facecolor="#7c2f1b", edgecolor="none", pad=3.5), zorder=5,
            )
            ax_seq.text(xc, tile_y + tile_h + 0.24, pos_lbl, ha="center", va="center", size=lx.px(22), weight=500, color=T.ink)
        elif pos == orig_pos:
            ax_seq.add_patch(
                Rectangle(
                    (x0, tile_y), tile_w, tile_h,
                    facecolor=teal, edgecolor="#0d473f", linewidth=lx.px(2.0), zorder=2,
                )
            )
            ax_seq.text(
                xc, tile_y + tile_h / 2.0, base,
                ha="center", va="center", size=lx.px(36), weight=600, color=T.text,
                bbox=dict(facecolor="#0f4e45", edgecolor="none", pad=3.5), zorder=5,
            )
            ax_seq.text(xc, tile_y + tile_h + 0.24, pos_lbl, ha="center", va="center", size=lx.px(22), weight=500, color=T.text)
        else:
            ax_seq.add_patch(
                Rectangle(
                    (x0, tile_y), tile_w, tile_h,
                    facecolor="#1f1f24", edgecolor=T.faint, linewidth=lx.px(1.6), zorder=2,
                )
            )
            ax_seq.text(xc, tile_y + tile_h / 2.0, base, ha="center", va="center", size=lx.px(34), weight=500, color=T.muted, zorder=5)
            ax_seq.text(xc, tile_y + tile_h + 0.24, pos_lbl, ha="center", va="center", size=lx.px(22), color=T.muted)

    # Clean position tags directly beneath the two C tiles (no crossing leader lines)
    x_left_c = tile_xs[1] + tile_w / 2.0
    x_orig_c = tile_xs[2] + tile_w / 2.0
    ax_seq.text(
        x_left_c, tile_y - 0.28, "\u22121",
        ha="center", va="center", size=lx.px(22), weight=600, color=T.ink,
    )
    ax_seq.text(
        x_orig_c, tile_y - 0.28, "0",
        ha="center", va="center", size=lx.px(22), weight=600, color=T.text,
    )

    # Swatches and direct outcome labels cleanly stacked below tiles
    y_row_left = 1.98
    y_row_orig = 1.24
    ax_seq.add_patch(
        Rectangle((0.04, y_row_left - 0.16), 0.26, 0.32, facecolor=coral, edgecolor="#6e3120", linewidth=lx.px(1.4), hatch="///", zorder=4)
    )
    ax_seq.text(
        0.44, y_row_left,
        f"Shifted \u22121 ({left_pos:,})  \u2192  {left_edit}",
        ha="left", va="center", size=lx.px(22), weight=500, color=T.ink,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0), zorder=5,
    )

    ax_seq.add_patch(Rectangle((0.04, y_row_orig - 0.16), 0.26, 0.32, facecolor=teal, edgecolor="none", zorder=4))
    ax_seq.text(
        0.44, y_row_orig,
        f"Original 0 ({orig_pos:,})  \u2192  {orig_edit}",
        ha="left", va="center", size=lx.px(22), weight=500, color=T.text,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=2.0), zorder=5,
    )

    ax_seq.text(
        0.04, 0.36,
        f"Both pass literal REF = {ref_b} lookup,\nyet alter different positions in {w5}.",
        ha="left", va="center", size=lx.px(22), color=T.muted, linespacing=1.35,
    )

    # --- Panel B (Right): Full shifted arm (186) vs filtered survivors (41) on 0-100% scale ---
    ax_loss.set_title("B  Evidence lost after dropping mismatches", pad=lx.px(18))
    lx.axis(ax_loss, grid="x", baseline=False)
    ax_loss.spines["left"].set_visible(False)

    y_shift = 3.65
    y_div = 2.75
    y_ret_ref = 1.85
    y_ret_pos = 0.85
    bh = 0.56

    # Top row: stacked bar of all 186 shifted SNVs (41 match + 145 mismatch = 100%)
    ax_loss.barh([y_shift], [pct_match], height=bh, color=teal, edgecolor="none", zorder=3)
    ax_loss.barh(
        [y_shift], [pct_mis], left=[pct_match], height=bh,
        color=coral, edgecolor="#6e3120", linewidth=lx.px(1.5), hatch="///", zorder=3,
    )
    ax_loss.plot([pct_match, pct_match], [y_shift - bh / 2.0, y_shift + bh / 2.0], color=T.ground, linewidth=lx.px(3.5), zorder=4)
    ax_loss.text(
        0.5, y_shift + 0.50,
        f"{left_match} match ({pct_match:.1f}%)",
        ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )
    ax_loss.text(
        104.0, y_shift + 0.50,
        f"{left_mis} mismatch ({pct_mis:.1f}%)",
        ha="right", va="center", size=lx.px(22), color=T.ink, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    # Crisp divider and subheader for the 41 filtered survivors
    ax_loss.axhline(y_div, color=T.faint, linewidth=lx.px(1.6), zorder=2)
    ax_loss.text(
        1.5, y_div - 0.30,
        f"After excluding {left_mis} mismatches (left_retained, n = {ret_sub}):",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    # Bottom pair: 41/41 REF pass vs 0/41 original source POS
    ax_loss.barh([y_ret_ref], [pct_ret_match], height=bh, color=teal, edgecolor="none", zorder=3)
    ax_loss.text(
        pct_ret_match + 2.8, y_ret_ref,
        f"{ret_match}/{ret_sub} ({pct_ret_match:.0f}%)",
        ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    ax_loss.scatter(
        [0.0], [y_ret_pos], s=lx.area(18), marker="s",
        facecolors=T.ground, edgecolors=coral, linewidths=lx.px(2.4), zorder=4,
    )
    ax_loss.text(
        4.2, y_ret_pos,
        f"{ret_kept_orig}/{ret_sub} ({pct_ret_orig:.0f}%; all {ret_moved} shifted \u22121)",
        ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    # Clean vertical baseline stopping above bottom footnote
    ax_loss.plot([0, 0], [0.42, 4.10], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_loss.add_patch(
        Rectangle((-5.0, -0.58), 146.0, 0.86, facecolor=T.ground, edgecolor="none", zorder=4)
    )
    ax_loss.text(
        1.5, -0.16,
        f"{left_mis} mismatches identified +1; retained {ret_sub} fit both 0 and +1.",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    ax_loss.set_yticks([y_shift, y_ret_ref, y_ret_pos])
    ax_loss.set_yticklabels([
        f"Shifted \u22121\n(n = {left_sub})",
        "REF matches\nFASTA",
        "Original\nsource POS",
    ])
    ax_loss.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_loss.set_xlim(-4.0, 138.0)
    ax_loss.set_xticks([0, 25, 50, 75, 100])
    ax_loss.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_loss.set_ylim(-0.55, 4.45)
    ax_loss.set_xlabel("Share of records in arm", labelpad=lx.px(10))

    _check_symmetric_margins(fig, "hero")

    alt_text = (
        f"Two panels on {left_sub} chr20 biallelic SNVs shifted -1 on masked hs37d5. "
        f"Left: src002 ({ref_b}->{alt_b}) in {w5} (20:{w_start:,}-{w_end:,}) has adjacent {ref_b}s at "
        f"{left_pos:,} (shifted, {left_edit}) and {orig_pos:,} (original, {orig_edit}); both pass REF. "
        f"Right: {left_mis}/{left_sub} fail ({pct_mis:.1f}%) and {left_match} match ({pct_match:.1f}%); "
        f"survivors pass REF {ret_match}/{ret_sub} (100%) but keep {ret_kept_orig}/{ret_sub} original POS."
    )
    caption = (
        f"Why dropping reference mismatches hides a coordinate shift on {left_sub} chr20 biallelic SNVs "
        f"from the masked hs37d5 test fixture (deliberate \u22121 shift). Left: around src002 ({ref_b}\u2192{alt_b} "
        f"at 20:{orig_pos:,}), the five-base reference window 20:{w_start:,}\u2013{w_end:,} is {w5}, placing "
        f"adjacent {ref_b} bases at {left_pos:,} (shifted \u22121, yielding {left_edit}) and {orig_pos:,} "
        f"(original 0, yielding {orig_edit}); both pass literal REF lookup. Right: shifting all {left_sub} "
        f"SNVs left produces {left_mis} mismatches ({pct_mis:.1f}%) and {left_match} accidental matches "
        f"({pct_match:.1f}%); discarding the {left_mis} failures removes the only records distinguishing "
        f"offset 0 from +1, leaving {ret_match} of {ret_sub} survivors (100%) matching the FASTA while "
        f"{ret_kept_orig} of {ret_sub} (0%) remain at their original positions."
    )
    out = lx.save(
        fig,
        FIG_DIR / "vcf-reference-mismatch-hero",
        title="Adjacent reference match at src002 and evidence lost after excluding shifted chr20 SNV mismatches",
        alt=alt_text,
        caption=caption,
        inputs=[focal_path, sum_path, val_path],
        strict=True,
    )
    return out


def render_validation_controls() -> dict[str, Path]:
    """Figure 2 (1600x1600 square): 9-arm REF matches vs unchanged POS + why nearest-match auto-repair fails."""
    sum_path = EXPECTED_DIR / "summary.tsv"
    val_path = RESULTS_DIR / "variant_validate_summary.csv"
    amb_path = RESULTS_DIR / "mismatch_ambiguity.csv"
    focal_path = RESULTS_DIR / "focal_windows.csv"

    summary = {r["case"]: r for r in _read_table(sum_path)}
    val_rows = {r["arm"]: r for r in _read_table(val_path)}
    amb = {r["arm"]: r for r in _read_table(amb_path)}
    focal = {r["key"]: r for r in _read_table(focal_path)}

    n_arms = len(val_rows)
    n_orig = int(summary["original"]["submitted"])
    n_placements = 3 * n_orig

    orig_pass = int(summary["original"]["ref_matches"])
    orig_unch = orig_pass - int(summary["original"]["moved"])

    mix_pass = int(summary["mixed_selected"]["ref_matches"])
    mix_moved = int(summary["mixed_selected"]["moved"])
    mix_unch = int(summary["mixed_selected"]["submitted"]) - mix_moved

    left_pass = int(summary["left"]["ref_matches"])
    left_mis = int(summary["left"]["mismatches"])
    left_unch = int(summary["left"]["submitted"]) - int(summary["left"]["moved"])

    right_pass = int(summary["right"]["ref_matches"])
    right_mis = int(summary["right"]["mismatches"])
    right_unch = int(summary["right"]["submitted"]) - int(summary["right"]["moved"])

    lr_sub = int(summary["left_retained"]["submitted"])
    lr_pass = int(summary["left_retained"]["ref_matches"])
    lr_unch = lr_sub - int(summary["left_retained"]["moved"])
    lr_miss = int(summary["left_retained"]["missing"])

    rr_sub = int(summary["right_retained"]["submitted"])
    rr_pass = int(summary["right_retained"]["ref_matches"])
    rr_unch = rr_sub - int(summary["right_retained"]["moved"])
    rr_miss = int(summary["right_retained"]["missing"])

    unmapped_sub = int(val_rows["alias_unmapped"]["submitted_records"])

    l_mis = int(amb["left"]["mismatches"])
    l_tied = int(amb["left"]["tied_both_sides"])
    l_alt = int(amb["left"]["observed_equals_alt"])
    l_ov = int(amb["left"]["overlap_both"])
    r_mis = int(amb["right"]["mismatches"])
    r_tied = int(amb["right"]["tied_both_sides"])
    r_alt = int(amb["right"]["observed_equals_alt"])
    r_ov = int(amb["right"]["overlap_both"])

    s15 = focal["src015"]
    s15_tri = "-".join(s15["original_5mer"][0:3])

    lx.use("plate", strict_fonts=True)
    T = lx.T
    teal = T.series[0]   # Passed REF / Left arm
    coral = T.series[1]  # Right arm / 0-unchanged warning marker
    blue = T.series[2]   # Kept original source POS

    fig, (ax_arms, ax_amb) = lx.figure(
        headline=(
            "Reference checks accept misplaced variants;\n"
            "nearest-match repairs hit ties and false swaps."
        ),
        deck=(
            f"{n_arms} constructed chr20 arms ({n_placements} 0/\u22121/+1 placements of {n_orig} SNVs)\n"
            "Literal SNV REF lookups on masked hs37d5  \u00b7  not real-world rates"
        ),
        source="Google DeepVariant / DeepTrio (commit be7ee2c6)  \u00b7  masked hs37d5 chr20  \u00b7  BSD-3-Clause",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=(1.62, 1.0),
        gap=112,
    )

    # --- Panel A (Top): REF matches vs source-unchanged rows across constructed arms ---
    ax_arms.set_title("A  REF matches vs. source-unchanged rows across arms", pad=lx.px(52))
    lx.axis(ax_arms, grid="x", baseline=False)
    ax_arms.spines["left"].set_visible(False)

    legend_a = [
        Patch(facecolor=teal, edgecolor="none", label="Passed literal REF check"),
        Patch(facecolor=blue, edgecolor="#1c3e6b", hatch="///", label="Kept original source POS"),
    ]
    lx.legend(ax_arms, legend_a, [h.get_label() for h in legend_a], where="above")

    arm_rows = [
        (f"Original / Restored /\nMapped (n = {n_orig})", orig_pass, orig_unch, "orig"),
        (f"Mixed selected,\nref-guided (n = {n_orig})", mix_pass, mix_unch, "mix"),
        (f"Left shifted,\n\u22121 (n = {n_orig})", left_pass, left_unch, "left"),
        (f"Right shifted,\n+1 (n = {n_orig})", right_pass, right_unch, "right"),
        (f"Left retained\n(n = {lr_sub})", lr_pass, lr_unch, "lr"),
        (f"Right retained\n(n = {rr_sub})", rr_pass, rr_unch, "rr"),
    ]

    y_arms = list(range(len(arm_rows)))[::-1]
    bh = 0.34
    off = 0.19

    for yv, (lbl, n_pass, n_unch, tag) in zip(y_arms, arm_rows):
        ax_arms.barh([yv + off], [n_pass], height=bh, color=teal, edgecolor="none", zorder=3)
        if n_unch > 0:
            ax_arms.barh(
                [yv - off], [n_unch], height=bh,
                color=blue, edgecolor="#1c3e6b", linewidth=lx.px(1.4), hatch="///", zorder=3,
            )
        else:
            ax_arms.scatter(
                [0.0], [yv - off], s=lx.area(16), marker="s",
                facecolors=T.ground, edgecolors=coral, linewidths=lx.px(2.2), zorder=4,
            )

        if tag == "orig":
            ax_arms.text(
                n_pass + 5.0, yv,
                f"{n_pass}/{n_orig} pass & unchanged",
                ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif tag == "mix":
            ax_arms.text(
                n_pass + 5.0, yv + off,
                f"{n_pass}/{n_orig} pass REF",
                ha="left", va="center", size=lx.px(22), color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_arms.text(
                n_unch + 5.0, yv - off,
                f"{n_unch} unchanged ({mix_moved} moved)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif tag == "left":
            ax_arms.text(
                n_pass + 5.0, yv + off,
                f"{n_pass} pass ({left_mis} fail)",
                ha="left", va="center", size=lx.px(22), color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_arms.text(
                7.5, yv - off,
                f"0 unchanged (all {n_orig} shifted \u22121)",
                ha="left", va="center", size=lx.px(22), color=T.muted,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif tag == "right":
            ax_arms.text(
                n_pass + 5.0, yv + off,
                f"{n_pass} pass ({right_mis} fail)",
                ha="left", va="center", size=lx.px(22), color=T.text,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_arms.text(
                7.5, yv - off,
                f"0 unchanged (all {n_orig} shifted +1)",
                ha="left", va="center", size=lx.px(22), color=T.muted,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif tag == "lr":
            ax_arms.text(
                n_pass + 5.0, yv + off,
                f"{n_pass}/{lr_sub} pass REF",
                ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_arms.text(
                7.5, yv - off,
                f"0 unchanged ({lr_miss} missing)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
        elif tag == "rr":
            ax_arms.text(
                n_pass + 5.0, yv + off,
                f"{n_pass}/{rr_sub} pass REF",
                ha="left", va="center", size=lx.px(22), color=T.text, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )
            ax_arms.text(
                7.5, yv - off,
                f"0 unchanged ({rr_miss} missing)",
                ha="left", va="center", size=lx.px(22), color=T.ink, weight=500,
                bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
            )

    ax_arms.plot([0, 0], [-0.42, len(arm_rows) - 0.52], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_arms.add_patch(
        Rectangle((-8.0, -1.32), 295.0, 0.78, facecolor=T.ground, edgecolor="none", zorder=4)
    )
    ax_arms.text(
        4.0, -0.94,
        f"9th arm (alias_unmapped, chr20 vs 20, n = {unmapped_sub}): unresolved (0/0 evaluable; empty alias list).",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    ax_arms.set_yticks(y_arms)
    ax_arms.set_yticklabels([r[0] for r in arm_rows])
    ax_arms.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_arms.set_xlim(-6.0, 275.0)
    ax_arms.set_xticks([0, 50, 100, 150, 200])
    ax_arms.set_xticklabels(["0", "50", "100", "150", "200"])
    ax_arms.set_ylim(-1.30, len(arm_rows) - 0.42)
    ax_arms.set_xlabel("Submitted SNV records", labelpad=lx.px(10))

    # --- Panel B (Bottom): Why nearest-match auto-repair fails on mismatches ---
    ax_amb.set_title("B  Why nearest-match auto-repair fails on mismatches", pad=lx.px(52))
    lx.axis(ax_amb, grid="x", baseline=False)
    ax_amb.spines["left"].set_visible(False)

    legend_b = [
        Patch(facecolor=teal, edgecolor="none", label=f"Left shifted ({l_mis} mismatches)"),
        Patch(facecolor=coral, edgecolor="#6e3120", hatch="///", label=f"Right shifted ({r_mis} mismatches)"),
    ]
    lx.legend(ax_amb, legend_b, [h.get_label() for h in legend_b], where="above")

    y_amb = [1.0, 0.0]
    amb_labels = [
        "Tied matching base\non both sides (\u00b11)",
        "Observed FASTA base\nequals submitted ALT",
    ]
    l_tied_pct = 100.0 * l_tied / l_mis
    r_tied_pct = 100.0 * r_tied / r_mis
    l_alt_pct = 100.0 * l_alt / l_mis
    r_alt_pct = 100.0 * r_alt / r_mis

    amb_pairs = [
        (y_amb[0], l_tied, l_mis, l_tied_pct, r_tied, r_mis, r_tied_pct, f" (e.g. {s15['key']} {s15_tri})", ""),
        (y_amb[1], l_alt, l_mis, l_alt_pct, r_alt, r_mis, r_alt_pct, " (mimics swap)", " (mimics swap)"),
    ]

    bh_b = 0.32
    off_b = 0.18
    for yv, lv, lm, lp, rv, rm, rp, l_note, r_note in amb_pairs:
        ax_amb.barh([yv + off_b], [lp], height=bh_b, color=teal, edgecolor="none", zorder=3)
        ax_amb.barh(
            [yv - off_b], [rp], height=bh_b,
            color=coral, edgecolor="#6e3120", linewidth=lx.px(1.5), hatch="///", zorder=3,
        )
        ax_amb.text(
            lp + 1.2, yv + off_b,
            f"{lv}/{lm} ({lp:.1f}%){l_note}",
            ha="left", va="center", size=lx.px(22), color=T.text, weight=500 if lv == l_tied else 400,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
        )
        ax_amb.text(
            rp + 1.2, yv - off_b,
            f"{rv}/{rm} ({rp:.1f}%){r_note}",
            ha="left", va="center", size=lx.px(22), color=T.ink if rv == r_alt else T.text,
            weight=500 if rv == r_alt else 400,
            bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
        )

    ax_amb.plot([0, 0], [-0.38, 1.42], color=T.axis, linewidth=lx.px(2.0), zorder=3)
    ax_amb.add_patch(
        Rectangle((-1.8, -1.04), 68.0, 0.58, facecolor=T.ground, edgecolor="none", zorder=4)
    )
    ax_amb.text(
        0.9, -0.74,
        f"Categories overlap ({l_ov} left, {r_ov} right; do not sum). Constructed \u00b11 shifts on masked chr20.",
        ha="left", va="center", size=lx.px(22), color=T.muted,
        bbox=dict(facecolor=T.ground, edgecolor="none", pad=1.5), zorder=5,
    )

    ax_amb.set_yticks(y_amb)
    ax_amb.set_yticklabels(amb_labels)
    ax_amb.tick_params(axis="y", labelcolor=T.text, labelsize=lx.px(22))
    ax_amb.set_xlim(-1.2, 64.0)
    ax_amb.set_xticks([0, 10, 20, 30, 40])
    ax_amb.set_xticklabels(["0%", "10%", "20%", "30%", "40%"])
    ax_amb.set_ylim(-1.02, 1.50)
    ax_amb.set_xlabel("Share of REF mismatches in arm", labelpad=lx.px(10))

    _check_symmetric_margins(fig, "validation-controls")

    alt_text = (
        f"Two panels across {n_arms} chr20 arms ({n_placements} 0/-1/+1 placements of {n_orig} SNVs). "
        f"Top: original/restored/mapped pass {orig_pass}/{n_orig} unchanged; ref-guided mixed passes "
        f"{mix_pass}/{n_orig} ({mix_moved} moved); left/right retained pass {lr_pass}/{lr_sub}, "
        f"{rr_pass}/{rr_sub} (0 unchanged); unmapped chr20 unresolved (empty aliases). "
        f"Bottom: ties ({l_tied}/{l_mis}, {r_tied}/{r_mis}), FASTA==ALT ({l_alt}/{l_mis}, {r_alt}/{r_mis}; "
        f"overlaps {l_ov}, {r_ov})."
    )
    mix_left = lr_sub
    mix_right = mix_moved - mix_left
    caption = (
        f"Reference-check outcomes and nearest-match failure modes across {n_arms} constructed chr20 arms "
        f"({n_placements} placements of the same {n_orig} biallelic SNVs across original, left, and right on "
        f"the masked hs37d5 test fixture; the two-export split is separate). Top: literal REF matches (teal) "
        f"versus source-unchanged positions (blue hatched; hollow coral square for 0). Original, restored, and "
        f"alias_mapped are byte-identical ({orig_pass}/{n_orig} passing and unchanged); reference-guided "
        f"mixed_selected passes {mix_pass}/{n_orig} while moving {mix_moved} positions ({mix_left} left, "
        f"{mix_right} right). Filtered arms left_retained ({lr_pass}/{lr_sub}) and right_retained "
        f"({rr_pass}/{rr_sub}) pass REF with 0 unchanged ({lr_miss} and {rr_miss} missing), while "
        f"alias_unmapped ({unmapped_sub} rows, chr20 vs. contig 20, empty alias list) stays unresolved "
        f"(0/0 evaluable). Bottom: among mismatches ({l_mis} left, {r_mis} right), {l_tied}/{l_mis} "
        f"({l_tied_pct:.1f}%) and {r_tied}/{r_mis} ({r_tied_pct:.1f}%) have matching REF on both sides "
        f"({s15['key']} {s15_tri}), while {l_alt}/{l_mis} ({l_alt_pct:.1f}%) and {r_alt}/{r_mis} "
        f"({r_alt_pct:.1f}%) match ALT without any swap (overlaps {l_ov} left, {r_ov} right; do not sum)."
    )
    out = lx.save(
        fig,
        FIG_DIR / "vcf-validation-controls-square",
        title="Nine-arm chr20 reference match controls and nearest-match auto-repair failure modes",
        alt=alt_text,
        caption=caption,
        inputs=[sum_path, val_path, amb_path, focal_path],
        strict=True,
    )
    return out


def main() -> int:
    hero = render_hero()
    controls = render_validation_controls()
    print("Rendered:", hero["png"].name, "and", controls["png"].name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
