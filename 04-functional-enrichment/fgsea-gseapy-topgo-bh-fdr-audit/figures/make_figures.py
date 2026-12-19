"""Render publication dark-plate figures for the GSEA + topGO BH FDR case study."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STYLE_DIR = Path(os.environ.get("LIXFIG_DIR", str(Path(__file__).resolve().parent)))
sys.path.insert(0, str(STYLE_DIR))
import lixfig as lx  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG_DIR = ROOT / "figures"
WORK_DIR = Path(os.environ.get("LIX_WORK_DIR", str(ROOT.parent / "work")))
ASSETS_DIR = Path(os.environ.get("LIX_ASSETS_DIR", str(ROOT.parent / "analyses" / "assets")))
ASSETS_DIR.mkdir(parents=True, exist_ok=True)


def render_hero() -> Path:
    lx.use("plate", strict_fonts=True)
    gsea_df = pd.read_csv(RES / "sanitized_gsea_comparison.csv").set_index("pathway_id")
    spread_df = pd.read_csv(RES / "pid_50seed_boundary_spread.csv")
    topgo_df = pd.read_csv(RES / "sanitized_topgo_comparison.csv")

    fig, (ax_l, ax_r) = lx.figure(
        headline="Seed flips in GSEA and uncalibrated BH calls in topGO",
        deck="Airway RNA-seq (GSE52778): 50 unweighted GSEA seeds (weight = 0, 176 PID) and 661 GO:CC terms",
        source="Himes et al. (2014) GSE52778 · MSigDB 2026.2.Hs PID · GO.db 3.24.0 (CC BY 4.0)",
        size="wide",
        nrows=1,
        ncols=2,
        width_ratios=[1.15, 1.05],
        gap=80,
    )

    # ------------------------------------------------------------------
    # Panel A: 7 boundary MSigDB PID pathways across 50 fgseaMultilevel(1k) seeds
    # ------------------------------------------------------------------
    panel_a_terms = [
        ("PID_ATF2_PATHWAY", "ATF2"),
        ("PID_CD40_PATHWAY", "CD40"),
        ("PID_AVB3_OPN_PATHWAY", "AVB3 / OPN"),
        ("PID_S1P_S1P2_PATHWAY", "S1P / S1P2"),
        ("PID_FRA_PATHWAY", "FRA / AP-1"),
        ("PID_FANCONI_PATHWAY", "Fanconi"),
        ("PID_ANGIOPOIETIN_RECEPTOR_PATHWAY", "Angiopoietin R"),
    ]
    ml1 = spread_df[spread_df["method"] == "fgseaMultilevel_1k"]
    rng = np.random.default_rng(42)

    y_pos = np.arange(len(panel_a_terms))[::-1]
    lx.axis(ax_l, grid="x", baseline=True)
    ax_l.set_title("A. GSEA boundary pathways (50 seeds)", pad=lx.px(56))

    # Reference 5% FDR line (label placed cleanly inside bottom-left of dashed line)
    ax_l.axvline(0.05, color=lx.T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
    ax_l.annotate(
        "5% FDR",
        (0.05, -0.56),
        xytext=(lx.px(-8), 0),
        textcoords="offset points",
        ha="right",
        va="center",
        color=lx.T.muted,
        size=lx.px(lx.TYPE.note),
    )

    teal = lx.T.series[0]
    coral = lx.T.series[1]
    blue = lx.T.series[2]
    cream = lx.T.ink

    # Legend proxies (placed cleanly above panel A, explaining all three mark types)
    h_ok = ax_l.scatter([], [], s=lx.area(10), color=blue, alpha=0.85, label="Agrees")
    h_flip = ax_l.scatter([], [], s=lx.area(10.5), color=coral, alpha=0.92, label="Flips call")
    h_exact = ax_l.scatter([], [], s=lx.area(15), marker="D", color=cream, edgecolor=lx.T.ground, linewidth=lx.px(2), label="Lixiviant q")
    ax_l.legend(
        handles=[h_ok, h_flip, h_exact],
        loc="lower left",
        bbox_to_anchor=(0.0, 1.04),
        ncol=3,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handletextpad=0.25,
        columnspacing=0.85,
    )

    for idx, (pid_id, short_name) in enumerate(panel_a_terms):
        y = float(y_pos[idx])
        vals = ml1.loc[ml1["pathway_id"] == pid_id, "padj"].astype(float).to_numpy()
        q_exact = float(gsea_df.loc[pid_id, "lixiviant_bh_q"])
        is_sig = gsea_df.loc[pid_id, "lixiviant_bh_status"] == "Significant (5% FDR)"
        n_pass = int((vals <= 0.05).sum())

        # Range line
        ax_l.plot([vals.min(), vals.max()], [y, y], color=lx.T.faint, linewidth=lx.px(3), zorder=2)
        # Jittered seed dots: highlight discordant seeds in coral, concordant in blue/teal
        jit = rng.uniform(-0.18, 0.18, size=len(vals))
        discordant = (vals > 0.05) if is_sig else (vals <= 0.05)
        ax_l.scatter(
            vals[~discordant],
            y + jit[~discordant],
            s=lx.area(9),
            color=blue,
            alpha=0.62,
            linewidths=0,
            zorder=3,
        )
        ax_l.scatter(
            vals[discordant],
            y + jit[discordant],
            s=lx.area(10.5),
            color=coral,
            alpha=0.88,
            linewidths=0,
            zorder=4,
        )
        # Exact deterministic Lixiviant diamond
        ax_l.scatter(
            [q_exact],
            [y],
            s=lx.area(16),
            marker="D",
            color=cream,
            edgecolor=lx.T.ground,
            linewidths=lx.px(2.5),
            zorder=5,
        )
        # Right-aligned pass rate label (high-contrast teal vs coral)
        txt_col = teal if is_sig else coral
        ax_l.text(
            0.114,
            y,
            f"{n_pass}/50",
            ha="left",
            va="center",
            color=txt_col,
            weight=600,
            size=lx.px(lx.TYPE.note),
        )

    # Subtle separator between exact-BH Supported (top 4) and Not supported (bottom 3)
    ax_l.axhline(2.5, color=lx.T.grid, linewidth=lx.px(2), linestyle="-", zorder=1)
    ax_l.text(
        0.114,
        -0.56,
        "pass/50",
        ha="left",
        va="center",
        color=lx.T.muted,
        size=lx.px(lx.TYPE.note),
    )

    ax_l.set_yticks(y_pos)
    ax_l.set_yticklabels([label for _, label in panel_a_terms], color=lx.T.text)
    ax_l.set_xlim(0.018, 0.134)
    ax_l.set_xticks([0.02, 0.05, 0.08, 0.11])
    ax_l.set_xticklabels(["0.02", "0.05", "0.08", "0.11"])
    ax_l.set_ylim(-0.92, 6.55)
    ax_l.set_xlabel("BH-adjusted p-value (q)")

    # ------------------------------------------------------------------
    # Panel B: GO:CC (661 terms) retained vs not-retained calls
    # ------------------------------------------------------------------
    is_sup = topgo_df["lixiviant_status"] == "Retained (5% DAG)"
    bars_spec = [
        ("classic + BH", int((topgo_df["classic_bh"] < 0.05).sum()), int(((topgo_df["classic_bh"] < 0.05) & is_sup).sum())),
        ("weight01 p<0.01", int((topgo_df["weight01_p"] < 0.01).sum()), int(((topgo_df["weight01_p"] < 0.01) & is_sup).sum())),
        ("elim p<0.01", int((topgo_df["elim_p"] < 0.01).sum()), int(((topgo_df["elim_p"] < 0.01) & is_sup).sum())),
        ("elim + naive BH", int((topgo_df["elim_naive_bh"] < 0.05).sum()), int(((topgo_df["elim_naive_bh"] < 0.05) & is_sup).sum())),
        ("weight01 + BH", int((topgo_df["weight01_naive_bh"] < 0.05).sum()), int(((topgo_df["weight01_naive_bh"] < 0.05) & is_sup).sum())),
        ("Lixiviant DAG", int(is_sup.sum()), int(is_sup.sum())),
    ]

    yb = np.arange(len(bars_spec))[::-1]
    lx.axis(ax_r, grid="x", baseline=True)
    ax_r.set_title("B. GO:CC calls across 661 terms", pad=lx.px(56))

    for i, (lbl, tot, sup) in enumerate(bars_spec):
        y = float(yb[i])
        unsup = tot - sup
        is_lix = lbl == "Lixiviant DAG"
        bar_sup_color = cream if is_lix else teal
        ax_r.barh(y, sup, height=0.56, color=bar_sup_color, zorder=3)
        if unsup > 0:
            ax_r.barh(y, unsup, left=sup, height=0.56, color=coral, zorder=3)
        # Symmetric value labels right of every bar
        val_txt = f"{tot} (all retained)" if is_lix else f"{tot} ({unsup} not ret.)"
        val_col = cream if is_lix else lx.T.text
        ax_r.text(
            tot + 1.4,
            y,
            val_txt,
            ha="left",
            va="center",
            color=val_col,
            weight=600 if is_lix or lbl == "elim + naive BH" else 500,
            size=lx.px(lx.TYPE.note),
        )

    # Compact legend above Panel B
    p_sup = plt.Rectangle((0, 0), 1, 1, fc=teal)
    p_unsup = plt.Rectangle((0, 0), 1, 1, fc=coral)
    p_lix = plt.Rectangle((0, 0), 1, 1, fc=cream)
    ax_r.legend(
        handles=[p_sup, p_unsup, p_lix],
        labels=["Retained", "Not retained", "Lixiviant 5%"],
        loc="lower left",
        bbox_to_anchor=(0.0, 1.04),
        ncol=3,
        frameon=False,
        fontsize=lx.px(lx.TYPE.note),
        handlelength=0.9,
        handletextpad=0.35,
        columnspacing=0.9,
    )

    ax_r.set_yticks(yb)
    ax_r.set_yticklabels([b[0] for b in bars_spec], color=lx.T.text)
    ax_r.set_xlim(0, 79)
    ax_r.set_xticks([0, 20, 40, 60])
    ax_r.set_ylim(-0.65, 5.75)
    ax_r.set_xlabel("Terms reported significant")

    alt = (
        "Two-panel dark-plate chart auditing unweighted GSEA (gseaParam = 0 / weight = 0) seed stability and topGO "
        "ontology calls on airway RNA-seq (GSE52778). Left panel (A): 50-seed BH-adjusted p-value spread from "
        "fgseaMultilevel (1,000 permutations, gseaParam = 0) across seven boundary MSigDB 2026.2.Hs PID pathways "
        "(176 sets) versus Lixiviant exact deterministic BH q-values. Four significant pathways (ATF2, CD40, "
        "AVB3/OPN, S1P/S1P2; exact q 0.0425 to 0.0486) pass in only 31 to 40 of 50 seeds, while three non-significant "
        "pathways (FRA/AP-1 exact q=0.0510, Fanconi q=0.0539, Angiopoietin R q=0.0608) falsely pass in 10 to 23 of "
        "50 seeds. Right panel (B): significant GO:CC calls across 661 terms (size 10 to 200, 493 edges) for "
        "classic+BH (49 calls, 39 not retained), weight01 p<0.01 (36, 27 not retained), elim p<0.01 (35, 26 not "
        "retained), elim+naive BH (23, 14 not retained), weight01+BH (21, 12 not retained), and Lixiviant conditional "
        "DAG 5% control (10 retained, including GO:0140151 which elim and weight01 dropped)."
    )
    stem = FIG_DIR / "gsea_topgo_audit_2panel"
    written = lx.save(
        fig,
        stem,
        title="Unweighted GSEA seed flips and topGO uncalibrated BH calls on airway RNA-seq",
        alt=alt,
        caption="Matched-input audit of unweighted fgsea/GSEApy (weight = 0) on 176 MSigDB 2026.2.Hs PID pathways and topGO on 661 GO:CC terms in GSE52778.",
        inputs=[RES / "sanitized_gsea_comparison.csv", RES / "pid_50seed_boundary_spread.csv", RES / "sanitized_topgo_comparison.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)

    # Copy PNG to analyses/assets and render 560px feed preview in work/
    import shutil
    shutil.copy2(written["png"], ASSETS_DIR / "gsea-topgo-audit-2panel.png")
    prev = lx.preview(written["png"], width=560)
    shutil.move(str(prev), str(WORK_DIR / "gsea_topgo_audit_2panel.feed.png"))
    print(f"[OK] Rendered hero: {written['png']}")
    return written["png"]


def render_thursday_square() -> Path:
    lx.use("plate", strict_fonts=True)
    gsea_df = pd.read_csv(RES / "sanitized_gsea_comparison.csv").set_index("pathway_id")
    spread_df = pd.read_csv(RES / "pid_50seed_boundary_spread.csv")

    fig, (ax_top, ax_bot) = lx.figure(
        headline="Changing only set.seed() flips adjacent\npathways across 5% FDR—even at 10,000 perms",
        deck="50 unweighted GSEA seeds (weight = 0) on ranks 59 and 60 of 176 MSigDB PID pathways (GSE52778)",
        source="Himes et al. (2014) GSE52778 · MSigDB 2026.2.Hs C2:CP:PID (CC BY 4.0) · weight = 0 · 50 seeds",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[1.0, 1.0],
        gap=110,
    )

    methods = [
        ("fgseaSimple_1k", "fgseaSimple (1k)"),
        ("GSEApy_1k_BH", "GSEApy (1k, BH)"),
        ("fgseaMultilevel_1k", "fgseaMultilevel (1k)"),
        ("fgseaMultilevel_10k", "fgseaMultilevel (10k)"),
    ]
    teal = lx.T.series[0]
    coral = lx.T.series[1]
    cream = lx.T.ink
    slate = lx.T.context

    rng = np.random.default_rng(7)
    panels = [
        (
            ax_top,
            "PID_FRA_PATHWAY",
            "A. PID_FRA_PATHWAY (32 genes) — exact BH q = 0.0510 (Not significant)",
            False,
        ),
        (
            ax_bot,
            "PID_S1P_S1P2_PATHWAY",
            "B. PID_S1P_S1P2_PATHWAY (21 genes) — exact BH q = 0.0486 (Significant, BH)",
            True,
        ),
    ]

    for ax, pid_id, title, is_sig in panels:
        lx.axis(ax, grid="x", baseline=True)
        ax.set_title(title, pad=lx.px(44))
        q_exact = float(gsea_df.loc[pid_id, "lixiviant_bh_q"])

        # Threshold & exact deterministic vertical lines
        ax.axvline(0.05, color=lx.T.muted, linewidth=lx.px(2.5), linestyle=(0, (5, 4)), zorder=2)
        ax.axvline(q_exact, color=cream, linewidth=lx.px(3), linestyle="-", zorder=2)

        # Label 5% FDR and exact q cleanly on opposite sides so zero collision!
        if not is_sig:
            # q_exact = 0.0510 > 0.05
            ax.annotate("5% FDR", (0.05, 1.0), xycoords=("data", "axes fraction"),
                        xytext=(lx.px(-10), lx.px(6)), textcoords="offset points",
                        ha="right", va="bottom", color=lx.T.muted, size=lx.px(lx.TYPE.note))
            ax.annotate(f"Exact q = {q_exact:.4f}", (q_exact, 1.0), xycoords=("data", "axes fraction"),
                        xytext=(lx.px(10), lx.px(6)), textcoords="offset points",
                        ha="left", va="bottom", color=cream, weight=600, size=lx.px(lx.TYPE.note))
        else:
            # q_exact = 0.0486 < 0.05
            ax.annotate(f"Exact q = {q_exact:.4f}", (q_exact, 1.0), xycoords=("data", "axes fraction"),
                        xytext=(lx.px(-10), lx.px(6)), textcoords="offset points",
                        ha="right", va="bottom", color=cream, weight=600, size=lx.px(lx.TYPE.note))
            ax.annotate("5% FDR", (0.05, 1.0), xycoords=("data", "axes fraction"),
                        xytext=(lx.px(10), lx.px(6)), textcoords="offset points",
                        ha="left", va="bottom", color=lx.T.muted, size=lx.px(lx.TYPE.note))

        ys = np.arange(len(methods))[::-1]
        for idx, (m_key, m_label) in enumerate(methods):
            y = float(ys[idx])
            sub = spread_df[(spread_df["method"] == m_key) & (spread_df["pathway_id"] == pid_id)]
            vals = sub["padj"].astype(float).to_numpy()
            jit = rng.uniform(-0.18, 0.18, size=len(vals))
            ax.plot([vals.min(), vals.max()], [y, y], color=lx.T.faint, linewidth=lx.px(3), zorder=2)

            if not is_sig:
                wrong = vals <= 0.05
                n_wrong = int(wrong.sum())
                ax.scatter(vals[~wrong], y + jit[~wrong], s=lx.area(11), color=slate, alpha=0.72, linewidths=0, zorder=3)
                ax.scatter(vals[wrong], y + jit[wrong], s=lx.area(12.5), color=coral, alpha=0.92, linewidths=0, zorder=4)
                note = f"{n_wrong}/50 false calls"
                ncol = coral
            else:
                wrong = vals > 0.05
                n_wrong = int(wrong.sum())
                ax.scatter(vals[~wrong], y + jit[~wrong], s=lx.area(11), color=teal, alpha=0.82, linewidths=0, zorder=3)
                ax.scatter(vals[wrong], y + jit[wrong], s=lx.area(12.5), color=coral, alpha=0.92, linewidths=0, zorder=4)
                note = f"{n_wrong}/50 missed"
                ncol = coral

            ax.text(
                0.098,
                y,
                note,
                ha="left",
                va="center",
                color=ncol,
                weight=600,
                size=lx.px(lx.TYPE.label),
            )

        ax.set_yticks(ys)
        ax.set_yticklabels([lbl for _, lbl in methods], color=lx.T.text)
        ax.set_xlim(0.012, 0.128)
        ax.set_xticks([0.02, 0.05, 0.08])
        ax.set_xticklabels(["0.02", "0.05", "0.08"])
        ax.set_ylim(-0.65, 3.65)
        ax.set_xlabel("BH-adjusted p-value (q)")

    alt = (
        "Two-panel square dark-plate chart showing 50-seed unweighted GSEA (weight = 0 / gseaParam = 0) BH-adjusted "
        "p-value spreads on two adjacent MSigDB 2026.2.Hs PID pathways in airway RNA-seq (GSE52778). Top panel (A): "
        "PID_FRA_PATHWAY (32 genes, exact deterministic BH q=0.0510, not significant) receives false-positive calls "
        "below 0.05 in 13/50 fgseaSimple (1k) seeds, 17/50 GSEApy (1k, BH applied to nominal p-values) seeds, 23/50 "
        "fgseaMultilevel (1k) seeds, and 13/50 fgseaMultilevel (10k) seeds (native GSEApy pooled-NES FDR avoids this "
        "false call while flipping 4 other PID pathways). Bottom panel (B): PID_S1P_S1P2_PATHWAY (21 genes, exact "
        "deterministic BH q=0.0486, significant under BH) is missed above 0.05 in 34/50 fgseaSimple (1k) seeds, "
        "24/50 GSEApy (1k, BH) seeds, 19/50 fgseaMultilevel (1k) seeds, and 21/50 fgseaMultilevel (10k) seeds."
    )
    stem = FIG_DIR / "gsea_seed_spread_detail"
    written = lx.save(
        fig,
        stem,
        title="50-seed unweighted GSEA BH q-value spread on PID_FRA_PATHWAY and PID_S1P_S1P2_PATHWAY",
        alt=alt,
        caption="50-seed unweighted GSEA (weight = 0) Monte Carlo spread versus exact deterministic BH q-values on ranks 59 and 60 of 176 MSigDB PID pathways.",
        inputs=[RES / "sanitized_gsea_comparison.csv", RES / "pid_50seed_boundary_spread.csv"],
        formats=("png", "svg"),
        strict=True,
    )
    plt.close(fig)

    import shutil
    shutil.copy2(written["png"], ASSETS_DIR / "gsea-seed-spread-detail.png")
    prev = lx.preview(written["png"], width=560)
    shutil.move(str(prev), str(WORK_DIR / "gsea_seed_spread_detail.feed.png"))
    print(f"[OK] Rendered square detail: {written['png']}")
    return written["png"]


if __name__ == "__main__":
    render_hero()
    render_thursday_square()
