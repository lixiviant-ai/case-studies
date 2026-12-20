#!/usr/bin/env python3
"""Render the 1600x1600 Wave 2 calibration & showcase MURK figure using lixfig.

Reads strictly from sanitized CSV tables in ../data/:
  - erythroid_stage_progression_summary.csv
  - wave2_anchored_569_audit.csv
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"

# Allow loading lixfig from LIXFIG_DIR env var or sibling figure-style directory.
if os.environ.get("LIXFIG_DIR"):
    sys.path.insert(0, os.environ["LIXFIG_DIR"])

import lixfig as lx  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402


SHOWCASE_GENES = ["Hba-x", "Hbb-bh1", "Alad", "Smim1", "Cpox", "Klf1"]


def load_stage_summary(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def load_showcase_rows(path: Path) -> dict[str, dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        rows = {r["gene_symbol"]: r for r in csv.DictReader(f)}
    return {g: rows[g] for g in SHOWCASE_GENES}


def main() -> None:
    lx.use("plate", strict_fonts=True)

    stage_csv = DATA_DIR / "erythroid_stage_progression_summary.csv"
    audit_csv = DATA_DIR / "wave2_anchored_569_audit.csv"
    stages = load_stage_summary(stage_csv)
    showcase = load_showcase_rows(audit_csv)

    alt_text = (
        "Two-panel square dark figure (1600x1600) on 9,815 mouse gastrulation erythroid cells "
        "(E7.0 to E8.5; Pijuan-Sala et al., Nature 2019; Barile et al., Genome Biology 2021). "
        "Panel A plots inferred scVelo time (0 to 1) across all seven physical harvest stages: "
        "coral solid line with circular markers shows scVelo dynamical latent_time falling "
        "from 0.86 at E7.0 (0.87 at E7.25) to 0.23 at E8.5 (Spearman rho = -0.81, mean confidence 0.90), while the "
        "cream dashed line with square markers shows scVelo stochastic velocity_pseudotime reversing "
        "across Erythroid1-3 (rho = -0.77); an annotation notes that confidence >= 0.85 (-0.813), "
        "fit_likelihood >= 0.2 (-0.822), and removing all 89 MURK genes (-0.799) all leave dynamical "
        "latent_time reversed. Panel B displays horizontal bars of true E7.0-to-E8.5 raw spliced "
        "log2 fold change (+0.05 pseudocount) for six surging MURK loci assigned negative scVelo "
        "velocities, colored by live E7.0-to-E8.5 stage-anchored Lixiviant audit outcomes: "
        "amber bars flag multi-rate boosts on Hba-x (+14.1, vel -0.50), Hbb-bh1 (+6.5, vel -0.27), "
        "and Klf1 (+3.4, vel -0.26), while teal bars confirm increasing direction on Alad (+4.6, "
        "vel -0.40), Smim1 (+4.0, vel -0.53), and Cpox (+3.4, vel -3.71), rescuing all three scVelo "
        "dynamical reversals (16 of 569 targets verified increasing at 100% true upward sign, "
        "21 of 2,000 top expressed genes at 100% true upward sign, 0/569 and 0/2,000 directional "
        "calls under permuted-stage null)."
    )

    caption = (
        "scVelo dynamical latent_time falls from E7.0 to E8.5 across all seven physical harvest days "
        "while six surging MURK loci receive negative velocity; adding the E7.0-E8.5 stage anchor in "
        "expression.kinetics.velocity-audit confirms increasing direction on Alad, Smim1, and Cpox "
        "and flags multi-rate kinetics on Hba-x, Hbb-bh1, and Klf1 at zero permuted-null directional calls."
    )

    fig, (ax_a, ax_b) = lx.figure(
        headline="Stage anchoring rescues reversed MURK loci",
        deck=(
            "Mouse erythroid lineage (9,815 cells, E7.0–E8.5) · scVelo time reversal across all 7 days\n"
            "vs. live E7.0→E8.5 anchored expression.kinetics.velocity-audit outcomes"
        ),
        source="Pijuan-Sala et al. (2019) & Barile et al. (2021) · E-MTAB-6967 / GSE87038 · CC BY 4.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.0, 1.32],
        gap=112,
    )

    # Panel A: Single y-axis inferred scVelo time across physical harvest days
    xs = list(range(len(stages)))
    xlabels = [r["stage"] for r in stages]
    dyn_lt = [float(r["dyn_latent_time_mean"]) for r in stages]
    stoch_pt = [float(r["stoch_pseudotime_mean"]) for r in stages]

    coral = lx.T.series[1]  # #e8704f
    teal = lx.T.series[0]   # #2fb5a3
    amber = lx.T.series[3]  # #c58a12

    ax_a.plot(xs, dyn_lt, color=coral, marker="o", linewidth=lx.px(4.5), markersize=lx.px(15), zorder=4)
    ax_a.plot(
        xs, stoch_pt, color=lx.T.ink, linestyle=(0, (5, 3)), marker="s",
        linewidth=lx.px(3.5), markersize=lx.px(13), zorder=3,
    )
    lx.axis(ax_a, grid="y", baseline=True)
    ax_a.set_title("A · Inferred scVelo time runs backwards against physical harvest day", pad=lx.px(26))
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(xlabels)
    ax_a.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_a.set_ylim(-0.04, 1.15)
    ax_a.set_xlim(-0.35, 6.45)
    ax_a.set_ylabel("Mean inferred scVelo time")

    lx.label(
        ax_a, 0.0, 1.06, "Dynamical latent_time (ρ = −0.81 · conf 0.90)",
        ha="left", va="center", color=lx.T.text, weight=500, size=24,
    )
    lx.label(
        ax_a, 4.45, 0.91, "Stochastic pseudotime (Ery1–3 ρ = −0.77)",
        ha="center", va="center", color=lx.T.ink, weight=400, size=23,
    )
    lx.label(
        ax_a, 0.02, 0.07,
        "Filters stay inverted: conf ≥ 0.85 (−0.813) · lik ≥ 0.2 (−0.822) · drop 89 MURKs (−0.799)",
        ha="left", va="center", color=lx.T.muted, size=22,
    )

    # Panel B: Six showcase MURK genes — true E7.0->E8.5 log2FC + Wave 2 anchored verdict
    genes_rev = list(reversed(SHOWCASE_GENES))
    ys = list(range(len(genes_rev)))
    vals = []
    colors = []
    labels_txt = []

    for g in genes_rev:
        r = showcase[g]
        lfc = float(r["true_e70_to_e85_log2fc"])
        vel_str = r["scvelo_dyn_ery_vel"] if r["scvelo_dyn_ery_vel"] else r["scvelo_stoch_ery_vel"]
        vel = float(vel_str)
        status = r["wave2_anchored_stage_status"]
        if status == "verified_increasing":
            colors.append(teal)
            verdict = "Verified increasing"
        else:
            colors.append(amber)
            verdict = "Multi-rate boost"
        vals.append(lfc)
        labels_txt.append(f"+{lfc:.1f} · vel −{abs(vel):.2f} · {verdict}")

    ax_b.barh(ys, vals, height=0.56, color=colors, zorder=3)
    lx.axis(ax_b, grid="x", baseline=True)
    ax_b.set_title("B · Six surging MURK loci: all 6 reversed by scVelo, separated by E7.0→E8.5 anchor", pad=lx.px(74))
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels(genes_rev)
    ax_b.tick_params(axis="y", colors=lx.T.text)
    ax_b.set_xticks([0, 5, 10, 15])
    ax_b.set_xticklabels(["0", "+5", "+10", "+15"])
    ax_b.set_xlim(0, 29.0)
    ax_b.set_ylim(-1.15, 5.65)
    ax_b.set_xlabel("True E7.0→E8.5 raw spliced log₂FC (+0.05 pseudocount)")

    for y, v, txt in zip(ys, vals, labels_txt):
        lx.label(ax_b, v, y, txt, dx=14, ha="left", va="center", color=lx.T.text, weight=500, size=23)

    handles = [
        Patch(facecolor=teal, label="Verified increasing (16 of 569 at 100% true up; 9 scVelo flips rescued)"),
        Patch(facecolor=amber, label="Multi-rate boost flagged (top-2,000 MURK OR = 4.89)"),
    ]
    lx.legend(ax_b, handles=handles, where="above", ncols=1, bbox_to_anchor=(0, 1.01), fontsize=lx.px(22))

    lx.label(
        ax_b, 0.2, -0.82,
        "Unanchored H5AD: 0/569 false reversals · Permuted-stage null: 0/569 & 0/2,000 directional calls",
        ha="left", va="center", color=lx.T.muted, size=22,
    )

    stem = HERE / "erythroid-velocity-calibration"
    out = lx.save(
        fig,
        stem,
        title="Stage anchoring rescues reversed erythroid MURK loci",
        alt=alt_text,
        caption=caption,
        inputs=[stage_csv, audit_csv],
        formats=("png", "svg"),
        strict=True,
    )
    print("WROTE:", {k: str(v) for k, v in out.items()})


if __name__ == "__main__":
    main()
