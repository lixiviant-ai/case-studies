#!/usr/bin/env python3
"""
Render the 1600x900 dark-plate hero figure for the PROTAC static-alias washout case study.
Uses the Lixiviant figure style (lixfig.py) with strict font enforcement and layout audit.
"""
import csv
import shutil
import sys
from pathlib import Path
import numpy as np

STYLE_DIR = Path(r"E:\LixiviantData\case-studies-private\figure-style")
sys.path.insert(0, str(STYLE_DIR))
import lixfig as lx  # noqa: E402

HERE = Path(__file__).resolve().parent
ANALYSIS_DIR = HERE.parent
RESULTS = HERE / "results"
OUT_FIG_ANALYSIS = ANALYSIS_DIR / "figures" / "protac-static-alias-hero"
OUT_FIG_COMPANION = HERE / "figures" / "protac-static-alias-hero.png"


def load_csv(path: Path) -> dict[str, np.ndarray]:
    with path.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for k in rows[0]:
        try:
            out[k] = np.array([float(r[k]) for r in rows], dtype=float)
        except ValueError:
            out[k] = [r[k] for r in rows]
    return out


def main() -> None:
    lx.use("plate", strict_fonts=True)

    hook = load_csv(RESULTS / "static_hook_curve.csv")
    traj = load_csv(RESULTS / "washout_trajectories.csv")
    with (RESULTS / "probe_discrimination.csv").open(encoding="utf-8") as fh:
        probes = {r["probe"]: r for r in csv.DictReader(fh)}

    p1 = probes["frozen_target_washout"]
    a_lo, a_hi = float(p1["declared_low"]), float(p1["declared_high"])
    b_lo, b_hi = float(p1["comparison_low"]), float(p1["comparison_high"])
    gap = float(p1["strict_separation_margin"])

    col_a = lx.T.series[0]  # teal (#2fb5a3) — MZ1-BRD4BD2 cooperative slow-off
    col_b = lx.T.series[1]  # coral (#e8704f) — 8x static alias fast-off
    col_gap = lx.T.ink      # warm cream (#fefdd0) — strict separation gap

    fig, (ax1, ax2) = lx.figure(
        size="wide",
        nrows=1,
        ncols=2,
        headline="Identical static hook curves, opposite washout durability",
        deck="MZ1–BRD4BD2 (α ≈ 17.6, VHL ≈ 10 nM) vs. exact 8× static alias (α ≈ 2.2, VHL ≈ 80 nM)",
        source="Gadd et al. (2017) · Roy et al. (2019) · Riching et al. (2018) · Lixiviant + SciPy · Mechanistic research only",
    )

    # Let lixfig's constrained layout manage clean panel spacing

    # ------------------------------------------------------------------
    # PANEL A: Identical Static Dose-Response Hook Curves
    # ------------------------------------------------------------------
    d = hook["dose_nM"]
    ya = 100.0 * hook["model_a_mid_remaining"]
    yb = 100.0 * hook["model_b_mid_remaining"]
    y_min = 100.0 * hook["box_min_remaining"]
    y_max = 100.0 * hook["box_max_remaining"]

    ax1.set_xscale("log")
    ax1.fill_between(d, y_min, y_max, color=lx.T.context, alpha=0.22, zorder=1, label="Shared box envelope")
    ax1.plot(d, ya, color=col_a, lw=3.6, zorder=3, label="MZ1–BRD4BD2 (α = 16–19.2)")
    ax1.plot(d, yb, color=col_b, lw=2.8, ls=(0, (5, 4)), zorder=4, label="8× static alias (α = 2.0–2.4)")

    # Pulse dose reference line (bounded to lower well so it stays clear of legend & callout)
    ax1.plot([30.0, 30.0], [0.0, 34.0], color=lx.T.muted, lw=1.6, ls=":", zorder=2)
    ax1.text(
        46.0, 17.5, "Pulse dose\n30 nM",
        color=lx.T.muted, fontsize=lx.px(22), ha="left", va="center",
    )

    # Callout box cleanly centered in the empty well above the pulse marker
    ax1.text(
        31.5, 56.5,
        "Exact static alias  ·  max |Δ| < 10⁻¹²\nDmax = 94.8%  ·  d* = 31.5 nM\nStatic Jacobian rank 1 / 5",
        color=lx.T.text, fontsize=lx.px(22), ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#141418", edgecolor=lx.T.faint, lw=1.2),
        zorder=5,
    )

    ax1.set_xlim(1e-2, 1e5)
    ax1.set_ylim(-2, 110)
    ax1.set_xticks([1e-2, 1e0, 1e2, 1e4])
    ax1.set_xticklabels(["0.01", "1", "100", "10⁴"])
    ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Degrader concentration (nM)", fontsize=lx.px(24), color=lx.T.text, labelpad=10)
    ax1.set_ylabel("Steady-state BRD4 remaining (%)", fontsize=lx.px(24), color=lx.T.text, labelpad=10)
    ax1.set_title("A  Static hook assay cannot distinguish them", loc="left",
                  fontsize=lx.px(26), fontweight="bold", color=lx.T.text, pad=16)
    lx.axis(ax1, grid="y")

    # Direct two-row legend in clean upper-center whitespace
    ax1.plot([0.22, 0.72], [99.0, 99.0], color=col_a, lw=3.6, zorder=5)
    ax1.text(1.0, 99.0, "MZ1–BRD4BD2 (slow-off, t½ ≈ 131 s)",
             color=col_a, fontsize=lx.px(22), va="center", ha="left", fontweight="bold")
    ax1.plot([0.22, 0.72], [87.0, 87.0], color=col_b, lw=2.8, ls=(0, (5, 4)), zorder=5)
    ax1.text(1.0, 87.0, "8× static alias (fast-off, t½ ≈ 16 s)",
             color=col_b, fontsize=lx.px(22), va="center", ha="left", fontweight="bold")

    # ------------------------------------------------------------------
    # PANEL B: Pulsed Washout Separation + Bounded Intervals
    # ------------------------------------------------------------------
    t = traj["time_min"]
    ax2.fill_between(t, traj["nce_a_min"], traj["nce_a_max"], color=col_a, alpha=0.24, zorder=2)
    ax2.plot(t, traj["nce_a_mid"], color=col_a, lw=3.4, zorder=4)

    ax2.fill_between(t, traj["nce_b_min"], traj["nce_b_max"], color=col_b, alpha=0.28, zorder=2)
    ax2.plot(t, traj["nce_b_mid"], color=col_b, lw=3.4, zorder=4)

    # Shaded strict separation gap across the full panel
    ax2.axhspan(b_hi, a_lo, color=col_gap, alpha=0.10, zorder=1)
    ax2.axhline(a_lo, color=col_a, lw=1.2, ls="--", alpha=0.65, zorder=2)
    ax2.axhline(b_hi, color=col_b, lw=1.2, ls="--", alpha=0.65, zorder=2)

    # Right-hand bounded interval bars (Lixiviant certified bounds) at x = 16.3
    x_bar = 16.3
    ax2.vlines(x_bar, a_lo, a_hi, color=col_a, lw=7.0, capstyle="butt", zorder=5)
    ax2.hlines([a_lo, a_hi], x_bar - 0.42, x_bar + 0.42, color=col_a, lw=2.2, zorder=5)
    ax2.vlines(x_bar, b_lo, b_hi, color=col_b, lw=7.0, capstyle="butt", zorder=5)
    ax2.hlines([b_lo, b_hi], x_bar - 0.42, x_bar + 0.42, color=col_b, lw=2.2, zorder=5)

    # Vertical separator between ODE trajectory (0..15 min) and Bounded Interval column
    ax2.axvline(15.2, color=lx.T.faint, lw=1.1, ls=":", zorder=1)
    ax2.text(x_bar, 0.145, "Bounds", color=lx.T.muted, fontsize=lx.px(22), ha="center", va="bottom")

    # Direct curve labels clear of shaded bands
    ax2.text(14.7, 0.148, "MZ1–BRD4BD2  [0.0475, 0.1384]",
             color=col_a, fontsize=lx.px(22), ha="right", va="top", fontweight="bold")
    ax2.text(14.7, -0.001, "8× static alias  [0.0066, 0.0196]",
             color=col_b, fontsize=lx.px(22), ha="right", va="bottom", fontweight="bold")

    # Gap callout cleanly placed in right half of separation corridor (clear of rising curve)
    ax2.text(
        8.9, 0.5 * (a_lo + b_hi),
        f"Gap = {gap:.4f}  (≥ 2.42× worst-case)",
        color=col_gap, fontsize=lx.px(22), ha="center", va="center", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#121214", edgecolor=col_gap, lw=1.0, alpha=0.92),
        zorder=6,
    )

    ax2.set_xlim(0.0, 17.5)
    ax2.set_ylim(-0.004, 0.156)
    ax2.set_xticks([0, 3, 6, 9, 12, 15])
    ax2.set_yticks([0.00, 0.04, 0.08, 0.12, 0.15])
    ax2.set_xlabel("Time after drug washout (min)", fontsize=lx.px(24), color=lx.T.text, labelpad=10)
    ax2.set_ylabel("Catalytic events / loaded E3", fontsize=lx.px(24), color=lx.T.text, labelpad=10)
    ax2.set_title("B  Pulsed washout settles the mechanism", loc="left",
                  fontsize=lx.px(26), fontweight="bold", color=lx.T.text, pad=16)
    lx.axis(ax2, grid="y")

    # Audit layout & font sizing before saving
    issues = lx.audit(fig)
    print("LIXFIG_AUDIT_ISSUES:", issues)
    assert not issues, f"lixfig audit failed: {issues}"

    OUT_FIG_ANALYSIS.parent.mkdir(parents=True, exist_ok=True)
    OUT_FIG_COMPANION.parent.mkdir(parents=True, exist_ok=True)
    lx.save(
        fig,
        str(OUT_FIG_ANALYSIS),
        title="Identical static hook curves, opposite washout durability",
        alt=(
            "Two-panel chart showing exact static dose-response equivalence between the "
            "MZ1-BRD4BD2 cooperative degrader model and an 8x low-cooperativity high-E3 "
            "static alias across 0.01 nM to 100 uM (max difference below 1e-12, Dmax 94.8%), "
            "alongside strictly disjoint pulsed-washout catalytic event curves and bounded "
            "intervals ([0.0475, 0.1384] vs [0.0066, 0.0196], gap 0.0279, zero overlap)."
        ),
        inputs=[
            str(RESULTS / "static_hook_curve.csv"),
            str(RESULTS / "washout_trajectories.csv"),
            str(RESULTS / "probe_discrimination.csv"),
        ],
    )
    shutil.copy2(str(OUT_FIG_ANALYSIS) + ".png", OUT_FIG_COMPANION)
    print("SAVED_HERO:", str(OUT_FIG_ANALYSIS) + ".png")
    print("COPIED_COMPANION_HERO:", OUT_FIG_COMPANION)


if __name__ == "__main__":
    main()
