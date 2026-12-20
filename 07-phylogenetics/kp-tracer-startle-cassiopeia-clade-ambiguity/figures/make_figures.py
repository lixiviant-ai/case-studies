#!/usr/bin/env python3
"""Render publication dark-plate figures for the KP-Tracer CRISPR clade-ambiguity study.

Reads strictly from companion data tables and Newick files in `../` and `../outputs/`.
Uses `lixfig.py` (`lx.use("plate")`, `strict=True`, `audit == []`) and exports
deterministic PNG + path-outlined SVG + SHA-256 JSON manifests.

Usage (set LIXIVIANT_FONT_DIR if fonts/ is not beside lixfig.py):
    python make_figures.py
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.pyplot as plt

import lixfig as lx

HERE = Path(__file__).resolve().parent
COMPANION = HERE.parent
OUT = COMPANION / "outputs"

HERO_ALT = (
    "Two-panel cladogram comparing opposite strictly binary trees on KP-Tracer "
    "metastatic family 3457_Apc_T4_Fam (228 of 430 complete cells; 21 profiles, "
    "9 Cas9 sites; primary T4, metastases L1 and L2; Yang et al., Cell 2022, "
    "GSE191015). Left panel shows Tree A keeping 15-profile, 217-cell clade M15 "
    "monophyletic under r5 = 2 (matching Startle v1.1.0 and Cassiopeia 3.0.0 "
    "greedy runs), with the 190-cell T4+L1+L2 hub inside M15 beside L1 and L2 "
    "met-only profiles (4 cells), at 29 origins unweighted and 59.09 prior-weighted "
    "(r5 = 2 once, r7 = 2 twice). Right panel shows Tree B pulling that 190-cell "
    "hub out of M15 into primary T4 under r7 = 2, separated from the met-only "
    "profiles, at the exact same score (29 origins, 59.09 prior-weighted; r7 = 2 "
    "once, r5 = 2 twice). Across 14 k <= 2 lineages (177 profiles), 122/149 "
    "Startle (81.9%) and 44/57 consensus clades (77.2%) are unforced."
)

HERO_CAPTION = (
    "Opposite strictly binary trees (Tree A vs. Tree B) on KP-Tracer metastatic "
    "family 3457_Apc_T4_Fam tie at global minimum parsimony (29 irreversible "
    "origins unweighted; 59.09 prior-weighted under Yang et al. empirical priors). "
    "Tree A matches Startle v1.1.0 and Cassiopeia 3.0.0/2.1.0 greedy runs by "
    "keeping the 190-cell shared T4+L1+L2 hub inside M15 (r5 = 2 once, r7 = 2 "
    "twice); Tree B pulls the hub into primary-only T4 (r7 = 2 once, r5 = 2 twice). "
    "Data: Yang et al. (Cell 2022), GSE191015 / Zenodo 5847462 (CC BY 4.0)."
)

SCALE_ALT = (
    "Two-panel horizontal bar and lollipop chart summarizing live phylo.lineage.scar "
    "empirical-prior clade intervals (3 to 1,024 rows, Bonferroni FWER <= 0.05) "
    "across 85 KP-Tracer tumors (Yang et al., Cell 2022, GSE191015). Top panel "
    "compares runnable tumors locking at least one clade under Laplace versus "
    "Yang et al. supplied priors: 52/77 (67.5%) vs. 70/77 (90.9%) on complete "
    "profiles, 73/81 (90.1%) vs. 80/81 (98.8%) on dropout-preserving unique "
    "profiles, and 64/65 (98.5%) on raw single-cell matrices under Laplace priors. "
    "Bottom panel shows candidate clades locked on controls and focal tumors: "
    "synthetic 12x18 positive locks 3/3 (100%, 0 conflicts); 3457_Apc_T4_Fam raw "
    "430x9 locks 4/20 Laplace (40-cell clade) and 8/20 supplied (390- and 40-cell "
    "clades) with M15 open (FWER 10.0, 12.86); 3732_Lkb1_T1 15x29 locks 2/11 "
    "Laplace and 3/11 supplied; 3457 complete 21x9 locks 0/4; and permuted nulls "
    "lock 0/57, 0/4, and 0/24 (0.0% false positives)."
)

SCALE_CAPTION = (
    "Empirical-prior scar clade intervals from live phylo.lineage.scar (3 to 1,024 "
    "rows, Bonferroni FWER <= 0.05) across 85 KP-Tracer tumors. Top: share of "
    "runnable tumors locking at least one clade across complete-profile (n = 77), "
    "dropout-preserving unique-profile (n = 81), and raw single-cell (n = 65) "
    "views under conservative Laplace vs. Yang et al. supplied priors. Bottom: "
    "share of tested candidate clades locked across synthetic 12x18 positive "
    "control, focal tumors 3457_Apc_T4_Fam (M15 remains open across all views) "
    "and 3732_Lkb1_T1, and column-permuted null controls (seed 20261220, 0.0% "
    "false positives). Data: Yang et al. (Cell 2022), GSE191015 (CC BY 4.0)."
)


def parse_newick(text: str):
    s = text.strip().rstrip(";").strip()
    children: dict[int, list[int]] = defaultdict(list)
    names: dict[int, str] = {}
    counter = [0]

    def parse(pos: int):
        nid = counter[0]
        counter[0] += 1
        if s[pos] == "(":
            pos += 1
            while True:
                cid, pos = parse(pos)
                children[nid].append(cid)
                if pos < len(s) and s[pos] == ",":
                    pos += 1
                elif pos < len(s) and s[pos] == ")":
                    pos += 1
                    break
                else:
                    raise ValueError(f"Malformed Newick at {pos}")
        start = pos
        while pos < len(s) and s[pos] not in ",()":
            pos += 1
        tok = s[start:pos].split(":")[0].strip().strip("'\"")
        if tok and not children[nid]:
            names[nid] = tok
        return nid, pos

    root, _ = parse(0)
    desc: dict[int, frozenset[str]] = {}

    def dfs(u: int) -> frozenset[str]:
        if not children[u]:
            desc[u] = frozenset([names[u]])
        else:
            acc = set()
            for c in children[u]:
                acc.update(dfs(c))
            desc[u] = frozenset(acc)
        return desc[u]

    dfs(root)
    return root, children, names, desc


def load_profile_matrix(path: Path):
    with path.open("r", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    sites = rows[0][1:]
    data = {}
    for row in rows[1:]:
        if row:
            data[row[0]] = {site: int(val) for site, val in zip(sites, row[1:])}
    return sites, data


def count_origins(root, children, names, sites, mat):
    order = []
    parent = {root: None}
    stack = [root]
    while stack:
        u = stack.pop()
        order.append(u)
        for c in children[u]:
            parent[c] = u
            stack.append(c)
    post = list(reversed(order))

    per_state = {}
    for site in sites:
        states = sorted({row[site] for row in mat.values() if row[site] > 0})
        for st in states:
            pure = {}
            for u in post:
                if not children[u]:
                    pure[u] = mat[names[u]][site] == st
                else:
                    pure[u] = all(pure[c] for c in children[u])
            per_state[(site, st)] = sum(
                1 for u in post if pure[u] and (parent[u] is None or not pure[parent[u]])
            )
    return per_state


def layout_cladogram(root, children, names, desc, *, hub: str, met_only: set[str], r5_set: set[str], r7_set: set[str]):
    """Deterministic top-to-bottom leaf ordering preserving exact rooted Newick topology."""
    def sort_key(u: int):
        d = desc[u]
        in_r5_only = d <= r5_set and not (d <= r7_set)
        has_hub = hub in d
        has_met = bool(d & met_only)
        if not in_r5_only:
            return (0, 1 if has_hub else 0, len(d), min(d))
        return (1, 0 if has_hub else (2 if has_met else 1), len(d), min(d))

    ordered_leaves: list[int] = []

    def order_walk(u: int):
        if not children[u]:
            ordered_leaves.append(u)
            return
        kids = sorted(children[u], key=sort_key)
        children[u] = kids
        for c in kids:
            order_walk(c)

    order_walk(root)
    n_leaves = len(ordered_leaves)

    depth_from_leaf: dict[int, int] = {}

    def compute_height(u: int) -> int:
        if not children[u]:
            depth_from_leaf[u] = 0
            return 0
        h = 1 + max(compute_height(c) for c in children[u])
        depth_from_leaf[u] = h
        return h

    max_h = compute_height(root)
    xs: dict[int, float] = {}
    ys: dict[int, float] = {}

    for idx, leaf in enumerate(ordered_leaves):
        ys[leaf] = float(n_leaves - 1 - idx)
        xs[leaf] = 1.0

    def assign_coords(u: int):
        if not children[u]:
            return
        for c in children[u]:
            assign_coords(c)
        ys[u] = 0.5 * (ys[children[u][0]] + ys[children[u][-1]])
        xs[u] = 1.0 - (depth_from_leaf[u] / float(max_h + 0.35))

    assign_coords(root)
    return xs, ys, ordered_leaves


def draw_bracket(ax, x, y_top, y_bot, color, tick=0.022):
    lw = lx.px(2.5)
    ax.plot([x - tick, x, x, x - tick], [y_top, y_top, y_bot, y_bot], color=color, linewidth=lw, zorder=4)


def render_hero() -> dict:
    sites, mat = load_profile_matrix(OUT / "3457_Apc_T4_Fam_complete_profiles.csv")
    m15_leaves = {
        line.strip()
        for line in (OUT / "3457_Apc_T4_Fam_M15_spotlight_clade_leaves.txt").read_text(encoding="utf-8").splitlines()
        if line.strip()
    }
    hub_leaf = "L36.AAAGCAATCACAACGT-1"
    met_only = {"L36.GGGAGATGTTATCGGT-1", "L36.CGAACATAGTGGACGT-1"}
    r5_set = {k for k, v in mat.items() if v["r5"] == 2}
    r7_set = {k for k, v in mat.items() if v["r7"] == 2}
    assert r5_set == m15_leaves

    with (OUT / "kptracer_14lineage_k2_summary.csv").open("r", encoding="utf-8") as fh:
        k14 = [r for r in csv.DictReader(fh) if r["independent_lineage_set"] == "yes"]
    n_lin = len(k14)
    n_prof = sum(int(r["unique_profiles"]) for r in k14)
    st_opt = sum(int(r["startle_unw_optional"]) for r in k14)
    st_tot = sum(int(r["startle_unw_clades"]) for r in k14)
    co_opt = sum(int(r["consensus_optional"]) for r in k14)
    co_tot = sum(int(r["consensus_clades"]) for r in k14)
    assert (n_lin, n_prof, st_opt, st_tot, co_opt, co_tot) == (14, 177, 122, 149, 44, 57)

    tree_a_path = OUT / "3457_Apc_T4_Fam_M15_tree_A_with_clade.nwk"
    tree_b_path = OUT / "3457_Apc_T4_Fam_M15_tree_B_without_clade.nwk"
    ra, cha, nma, desca = parse_newick(tree_a_path.read_text(encoding="utf-8"))
    rb, chb, nmb, descb = parse_newick(tree_b_path.read_text(encoding="utf-8"))

    orig_a = count_origins(ra, cha, nma, sites, mat)
    orig_b = count_origins(rb, chb, nmb, sites, mat)
    assert sum(orig_a.values()) == 29 and sum(orig_b.values()) == 29
    assert orig_a[("r5", 2)] == 1 and orig_a[("r7", 2)] == 2
    assert orig_b[("r5", 2)] == 2 and orig_b[("r7", 2)] == 1

    T = lx.use("plate", strict_fonts=True)
    fig, axes = lx.figure(
        headline="Two opposite tumor trees tie at minimum parsimony.",
        deck=(
            "KP-Tracer 3457_Apc_T4_Fam (228/430 complete cells; 21×9; T4, L1, L2; k ≤ 2) · "
            "Startle v1.1 & Cassiopeia 3.0\n"
            f"{n_lin} k ≤ 2 lineages ({n_prof} profiles): {st_opt}/{st_tot} Startle "
            f"({100 * st_opt / st_tot:.1f}%) and {co_opt}/{co_tot} consensus ({100 * co_opt / co_tot:.1f}%) unforced."
        ),
        source="Yang et al. (2022) · GSE191015 · Zenodo 5847462 · CC BY 4.0",
        size="wide",
        nrows=1,
        ncols=2,
        gap=56,
    )

    teal = T.series[0]
    coral = T.series[1]
    ochre = T.series[3]

    configs = [
        (axes[0], ra, cha, nma, desca, "Tree A: Monophyletic M15 (Startle & greedy)", "A"),
        (axes[1], rb, chb, nmb, descb, "Tree B: Splits 190-cell hub out of M15", "B"),
    ]

    for ax, root, children, names, desc, title, mode in configs:
        xs_raw, ys, _ = layout_cladogram(
            root, children, names, desc, hub=hub_leaf, met_only=met_only, r5_set=r5_set, r7_set=r7_set
        )
        # Keep tree inside [0.03, 0.45] so brackets (0.49), swatch icons (0.535), and labels (0.57) never touch
        x_min, x_max = min(xs_raw.values()), max(xs_raw.values())
        xs = {u: 0.03 + 0.42 * (xs_raw[u] - x_min) / max(1e-9, x_max - x_min) for u in xs_raw}

        r5_stem = None
        r7_stem = None
        for u, d in desc.items():
            if mode == "A" and d == r5_set:
                r5_stem = u
            if mode == "B" and d == (r5_set - {hub_leaf}):
                r5_stem = u
            if mode == "B" and d == r7_set:
                r7_stem = u

        r5_nodes = set()
        r7_nodes = set()

        def collect_subtree(u, bucket):
            bucket.add(u)
            for c in children[u]:
                collect_subtree(c, bucket)

        if r5_stem is not None:
            collect_subtree(r5_stem, r5_nodes)
        if r7_stem is not None:
            collect_subtree(r7_stem, r7_nodes)

        ax.plot([0.0, xs[root]], [ys[root], ys[root]], color=T.context, linewidth=lx.px(2.5), zorder=2)

        def draw_edges(u):
            for c in children[u]:
                is_hub_leaf = (not children[c]) and (names[c] == hub_leaf)
                if is_hub_leaf:
                    col = T.ink
                    lw = lx.px(4.5)
                    ls = "-"
                    z = 5
                elif c == r7_stem:
                    col = ochre
                    lw = lx.px(4.0)
                    ls = (0, (5, 4))
                    z = 4
                elif c in r7_nodes:
                    col = ochre
                    lw = lx.px(3.2)
                    ls = "-"
                    z = 3
                elif c in r5_nodes:
                    col = teal
                    lw = lx.px(3.2)
                    ls = "-"
                    z = 3
                else:
                    col = T.context
                    lw = lx.px(2.4)
                    ls = "-"
                    z = 2

                vcol = col if not is_hub_leaf else (ochre if mode == "B" else teal)
                ax.plot([xs[u], xs[u]], [ys[u], ys[c]], color=vcol, linewidth=lx.px(2.8 if vcol != T.context else 2.2), zorder=z - 1)
                ax.plot([xs[u], xs[c]], [ys[c], ys[c]], color=col, linewidth=lw, linestyle=ls, zorder=z)
                draw_edges(c)

        draw_edges(root)

        if r5_stem is not None:
            ax.scatter([xs[r5_stem]], [ys[r5_stem]], s=lx.area(15), color=teal, edgecolors=T.ground, linewidths=lx.px(2), zorder=6)
        if r7_stem is not None:
            ax.scatter([xs[r7_stem]], [ys[r7_stem]], s=lx.area(15), marker="s", color=ochre, edgecolors=T.ground, linewidths=lx.px(2), zorder=6)

        hub_y = None
        met_ys = []
        r5_ys = []
        r7_only_ys = []
        for u, leaf_name in names.items():
            x_u, y_u = xs[u], ys[u]
            if leaf_name == hub_leaf:
                hub_y = y_u
                ax.scatter([x_u], [y_u], s=lx.area(22), facecolors=T.ground, edgecolors=T.ink, linewidths=lx.px(4), zorder=7)
            elif leaf_name in met_only:
                met_ys.append(y_u)
                ax.scatter([x_u], [y_u], s=lx.area(16), marker="D", color=coral, edgecolors=T.ground, linewidths=lx.px(2), zorder=7)
            elif leaf_name in r5_set:
                ax.scatter([x_u], [y_u], s=lx.area(8), color=teal, linewidths=0, zorder=5)
            elif mode == "B" and leaf_name in r7_set:
                ax.scatter([x_u], [y_u], s=lx.area(8), color=ochre, linewidths=0, zorder=5)
            else:
                ax.scatter([x_u], [y_u], s=lx.area(8), color=T.context, linewidths=0, zorder=5)

            if leaf_name in r5_set and (mode == "A" or leaf_name != hub_leaf):
                r5_ys.append(y_u)
            if leaf_name in r7_set and (mode == "B" or leaf_name != hub_leaf):
                r7_only_ys.append(y_u)

        bx = 0.495
        mx = 0.535
        tx = 0.568
        if mode == "A":
            draw_bracket(ax, bx, max(r7_only_ys) + 0.25, min(r7_only_ys) - 0.25, T.context)
            ax.text(mx - 0.01, 0.5 * (max(r7_only_ys) + min(r7_only_ys)), "5 primary T4\n(r7 = 2; 10 cells)",
                    ha="left", va="center", size=lx.px(22), color=T.muted, linespacing=1.22)

            ax.scatter([mx], [hub_y - 0.1], s=lx.area(16), facecolors=T.ground, edgecolors=T.ink, linewidths=lx.px(3.2), zorder=7)
            ax.text(tx, hub_y - 0.25, "190-cell hub (T4+L1+L2)\ninside M15 clade",
                    ha="left", va="center", size=lx.px(22), weight=500, color=T.text, linespacing=1.2)

            draw_bracket(ax, bx, max(r5_ys) + 0.25, min(r5_ys) - 0.25, teal)
            mid_m15 = 0.5 * (max(r5_ys) + min(r5_ys)) - 0.7
            ax.text(mx - 0.01, mid_m15, "Clade M15 (r5 = 2)\n15 profiles · 217 cells\n(185 T4, 26 L1, 6 L2)",
                    ha="left", va="center", size=lx.px(22), color=T.muted, linespacing=1.22)

            met_y_mid = 0.5 * (min(met_ys) + max(met_ys)) - 1.1
            ax.scatter([mx], [met_y_mid], s=lx.area(14), marker="D", color=coral, edgecolors=T.ground, linewidths=lx.px(1.5), zorder=7)
            ax.text(tx, met_y_mid, "L1 & L2 met-only (4 cells)",
                    ha="left", va="center", size=lx.px(22), color=T.muted)

            ax.text(0.0, -3.1, "Score: 29 origins (59.09 prior-weighted)",
                    ha="left", va="center", size=lx.px(22), weight=500, color=T.text)
            ax.text(0.0, -4.8, "r5 = 2 once (M15)  ·  r7 = 2 twice",
                    ha="left", va="center", size=lx.px(22), color=T.muted)
        else:
            draw_bracket(ax, bx, max(r7_only_ys) + 0.25, min(r7_only_ys) - 0.25, ochre)
            mid_r7 = 0.5 * (max(r7_only_ys) + min(r7_only_ys))
            ax.scatter([mx], [mid_r7 + 1.05], s=lx.area(15), facecolors=T.ground, edgecolors=T.ink, linewidths=lx.px(3.0), zorder=7)
            ax.text(tx, mid_r7, "Same 190-cell hub splits\nout into primary T4\n(r7 = 2 clade; 200 cells)",
                    ha="left", va="center", size=lx.px(22), weight=500, color=T.text, linespacing=1.22)

            draw_bracket(ax, bx, max(r5_ys) + 0.25, min(r5_ys) - 0.25, teal)
            mid_rem = 0.5 * (max(r5_ys) + min(r5_ys)) + 1.4
            ax.text(mx - 0.01, mid_rem, "Remaining 14 of M15\n27 cells (23 T4, 1 L1, 3 L2)",
                    ha="left", va="center", size=lx.px(22), color=T.muted, linespacing=1.22)

            met_y_mid = 0.5 * (min(met_ys) + max(met_ys)) - 2.2
            ax.scatter([mx], [met_y_mid], s=lx.area(14), marker="D", color=coral, edgecolors=T.ground, linewidths=lx.px(1.5), zorder=7)
            ax.text(tx, met_y_mid, "L1 & L2 met-only (4 cells)\nseparated from hub",
                    ha="left", va="center", size=lx.px(22), color=T.muted, linespacing=1.22)

            ax.text(0.0, -3.1, "Score: 29 origins (59.09 prior-weighted)",
                    ha="left", va="center", size=lx.px(22), weight=500, color=T.text)
            ax.text(0.0, -4.8, "r7 = 2 once (upper)  ·  r5 = 2 twice",
                    ha="left", va="center", size=lx.px(22), color=T.muted)

        ax.set_title(title, pad=lx.px(18))
        ax.set_xlim(-0.01, 1.05)
        ax.set_ylim(-5.8, 20.8)
        ax.set_xticks([])
        ax.set_yticks([])
        lx.axis(ax, grid=None, baseline=False)

    out = lx.save(
        fig,
        HERE / "kp-tracer-startle-cassiopeia-clade-ambiguity-hero",
        title="Opposite KP-Tracer tumor trees tie at minimum parsimony",
        alt=HERO_ALT,
        caption=HERO_CAPTION,
        inputs=[
            tree_a_path,
            tree_b_path,
            OUT / "3457_Apc_T4_Fam_complete_profiles.csv",
            OUT / "3457_Apc_T4_Fam_M15_spotlight_clade_leaves.txt",
            OUT / "kptracer_14lineage_k2_summary.csv",
        ],
        strict=True,
    )
    plt.close(fig)
    return out


def _cohort_locked_stats(csv_path: Path):
    with csv_path.open("r", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r["status"] == "completed"]
    locked = sum(1 for r in rows if int(r["locked_clade_intervals"]) >= 1)
    beyond = [r for r in rows if r["in_independent_14"] == "no"]
    beyond_locked = sum(1 for r in beyond if int(r["locked_clade_intervals"]) >= 1)
    return locked, len(rows), beyond_locked, len(beyond)


def render_scale() -> dict:
    p_comp_lap = COMPANION / "scar_audit_complete77_laplace.csv"
    p_comp_sup = COMPANION / "scar_audit_complete77_supplied.csv"
    p_drop_lap = COMPANION / "scar_audit_dropout81_laplace.csv"
    p_drop_sup = COMPANION / "scar_audit_dropout81_supplied.csv"
    p_raw_lap = COMPANION / "scar_audit_raw65_laplace.csv"
    p_raw_sup = COMPANION / "scar_audit_focal_raw_supplied.csv"
    p_ctrl = COMPANION / "scar_audit_controls_and_focals.json"

    c_lap, c_n, c_lap_b14, c_b14 = _cohort_locked_stats(p_comp_lap)
    c_sup, c_n2, c_sup_b14, _ = _cohort_locked_stats(p_comp_sup)
    d_lap, d_n, _, _ = _cohort_locked_stats(p_drop_lap)
    d_sup, d_n2, _, _ = _cohort_locked_stats(p_drop_sup)
    r_lap, r_n, _, _ = _cohort_locked_stats(p_raw_lap)
    r_foc_sup, r_foc_n, _, _ = _cohort_locked_stats(p_raw_sup)
    assert (c_lap, c_n, c_sup, c_n2) == (52, 77, 70, 77)
    assert (c_lap_b14, c_sup_b14, c_b14) == (46, 60, 63)
    assert (d_lap, d_n, d_sup, d_n2) == (73, 81, 80, 81)
    assert (r_lap, r_n, r_foc_sup, r_foc_n) == (64, 65, 8, 8)

    ctrl = json.loads(p_ctrl.read_text(encoding="utf-8"))

    T = lx.use("plate", strict_fonts=True)
    teal = T.series[0]
    coral = T.series[1]
    cream = T.ink
    grey = T.context

    fig, (ax_top, ax_bot) = lx.figure(
        headline="Empirical-prior scar bounds scale across 65 to 81\nKP-Tracer tumors while leaving M15 and nulls open.",
        deck=(
            "Live phylo.lineage.scar (3–1,024 rows, Bonferroni FWER ≤ 0.05) across 85 KP-Tracer tumors\n"
            f"Beyond the 14 k ≤ 2 lineages: {c_lap_b14}/{c_b14} Laplace and {c_sup_b14}/{c_b14} supplied complete tumors lock clades."
        ),
        source="Yang et al. (2022) · GSE191015 · Zenodo 5847462 · CC BY 4.0",
        size="square",
        nrows=2,
        ncols=1,
        height_ratios=[0.85, 1.38],
        gap=126,
    )

    # --- Panel A: Cohort-wide scale across the 3 input views ---
    groups = [
        ("Complete profiles\n(n = 77 of 85)", 100.0 * c_lap / c_n, f"{c_lap}/{c_n} ({100*c_lap/c_n:.1f}%)",
         100.0 * c_sup / c_n, f"{c_sup}/{c_n} ({100*c_sup/c_n:.1f}%)"),
        ("Dropout unique profiles\n(n = 81 of 85)", 100.0 * d_lap / d_n, f"{d_lap}/{d_n} ({100*d_lap/d_n:.1f}%)",
         100.0 * d_sup / d_n, f"{d_sup}/{d_n} ({100*d_sup/d_n:.1f}%)"),
        ("Raw single-cell matrices\n(n = 65 of 85)", 100.0 * r_lap / r_n, f"{r_lap}/{r_n} ({100*r_lap/r_n:.1f}%)",
         None, "8/8 focal raw supplied runs lock clades"),
    ]
    y_centers = [2.0, 1.0, 0.0]
    bar_h = 0.30
    gap_bar = 0.05

    lx.axis(ax_top, grid="x", baseline=False)
    ax_top.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)

    for yc, (_, lap_pct, lap_txt, sup_pct, sup_txt) in zip(y_centers, groups):
        y_lap = yc + bar_h * 0.5 + gap_bar * 0.5
        y_sup = yc - bar_h * 0.5 - gap_bar * 0.5
        ax_top.barh([y_lap], [lap_pct], height=bar_h, color=teal, zorder=3)
        ax_top.scatter([lap_pct], [y_lap], s=lx.area(16), marker="o", color=teal,
                       edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
        lx.label(ax_top, lap_pct, y_lap, lap_txt, dx=16, color=T.text, size=22)

        if sup_pct is not None:
            ax_top.barh([y_sup], [sup_pct], height=bar_h, color=cream, zorder=3)
            ax_top.scatter([sup_pct], [y_sup], s=lx.area(16), marker="D", color=cream,
                           edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
            lx.label(ax_top, sup_pct, y_sup, sup_txt, dx=16, color=T.text, weight=500, size=22)
        else:
            ax_top.text(2.0, y_sup, sup_txt, ha="left", va="center", size=lx.px(22), color=T.muted)

    ax_top.set_yticks(y_centers)
    ax_top.set_yticklabels([g[0] for g in groups], color=T.text, size=lx.px(22))
    ax_top.set_xlim(0, 146)
    ax_top.set_ylim(-0.60, 2.58)
    ax_top.set_xticks([0, 25, 50, 75, 100])
    ax_top.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_top.set_xlabel("Runnable tumors (≤ 1,024 rows) with ≥ 1 locked clade interval", labelpad=lx.px(10))

    h_lap = mlines.Line2D([], [], color=teal, marker="o", markersize=lx.px(14), linewidth=lx.px(6),
                          markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Conservative Laplace priors")
    h_sup = mlines.Line2D([], [], color=cream, marker="D", markersize=lx.px(14), linewidth=lx.px(6),
                          markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Yang et al. supplied priors")
    lx.legend(ax_top, handles=[h_lap, h_sup], where="above", ncols=2)

    # --- Panel B: Positive controls, focal M15 boundary, and 0% FP nulls ---
    syn = ctrl["positive_control_synthetic_12x18"]
    r3457_sup = ctrl["focal_3457_Apc_T4_Fam_raw430_supplied"]
    r3457_lap = ctrl["focal_3457_Apc_T4_Fam_raw430_laplace"]
    c3732_sup = ctrl["positive_control_3732_Lkb1_T1_complete15_supplied"]
    c3732_lap = ctrl["positive_control_3732_Lkb1_T1_complete15_laplace"]
    c3457_lap = ctrl["focal_3457_Apc_T4_Fam_complete21_laplace"]
    n_3732 = ctrl["negative_control_permuted_3732_complete15"]
    n_3457c = ctrl["negative_control_permuted_3457_complete21"]
    n_3457r = ctrl["negative_control_permuted_3457_raw430"]

    rows_b = [
        (
            "Synthetic 12×18 (Laplace)",
            100.0 * syn["locked_clade_intervals"] / syn["candidates_tested"],
            f"{syn['locked_clade_intervals']}/{syn['candidates_tested']} · 1.6e-3–4.7e-2",
            "laplace",
        ),
        (
            "3457_Apc_T4_Fam raw (Yang)",
            100.0 * r3457_sup["locked_clade_intervals"] / r3457_sup["candidates_tested"],
            f"{r3457_sup['locked_clade_intervals']}/{r3457_sup['candidates_tested']} (390 & 40 cells) · M15 open (12.9)",
            "supplied",
        ),
        (
            "3457_Apc_T4_Fam raw (Laplace)",
            100.0 * r3457_lap["locked_clade_intervals"] / r3457_lap["candidates_tested"],
            f"{r3457_lap['locked_clade_intervals']}/{r3457_lap['candidates_tested']} (40 cells only) · M15 open (10.0)",
            "laplace",
        ),
        (
            "3732_Lkb1_T1 15×29 (Yang)",
            100.0 * c3732_sup["locked_clade_intervals"] / c3732_sup["candidates_tested"],
            f"{c3732_sup['locked_clade_intervals']}/{c3732_sup['candidates_tested']} (F9, G6, nested 3) · C4, C5 open",
            "supplied",
        ),
        (
            "3732_Lkb1_T1 15×29 (Laplace)",
            100.0 * c3732_lap["locked_clade_intervals"] / c3732_lap["candidates_tested"],
            f"{c3732_lap['locked_clade_intervals']}/{c3732_lap['candidates_tested']} (F9 1.0e-5, G6 3.7e-8) · C4, C5 open",
            "laplace",
        ),
        (
            "3457_Apc_T4_Fam 21×9 (both)",
            100.0 * c3457_lap["locked_clade_intervals"] / c3457_lap["candidates_tested"],
            f"0/{c3457_lap['candidates_tested']} locked · M15 open (2.00 Lap / 2.57 Yang)",
            "open_focal",
        ),
        (
            "Null: permuted 3732 15×29",
            0.0,
            f"0/{n_3732['candidates_tested']} locked (0.0% FP · seed 20261220)",
            "null",
        ),
        (
            "Nulls: permuted 3457 21×9 & raw",
            0.0,
            f"0/{n_3457c['candidates_tested']} & 0/{n_3457r['candidates_tested']} locked (0.0% FP)",
            "null",
        ),
    ]

    ys_b = list(range(len(rows_b) - 1, -1, -1))
    lx.axis(ax_bot, grid="x", baseline=False)
    ax_bot.axvline(0, color=T.axis, linewidth=lx.px(2), zorder=1)
    ax_bot.axhline(2.5, color=T.faint, linewidth=lx.px(1.5), zorder=1)

    for y, (_, pct, ann, kind) in zip(ys_b, rows_b):
        if kind == "laplace":
            ax_bot.plot([0, pct], [y, y], color=teal, linewidth=lx.px(4.5), zorder=3)
            ax_bot.scatter([pct], [y], s=lx.area(20), marker="o", color=teal,
                           edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
            lx.label(ax_bot, pct, y, ann, dx=18, ha="left", color=T.text, weight=500 if pct >= 95 else 400, size=22)
        elif kind == "supplied":
            ax_bot.plot([0, pct], [y, y], color=cream, linewidth=lx.px(4.5), zorder=3)
            ax_bot.scatter([pct], [y], s=lx.area(20), marker="D", color=cream,
                           edgecolors=T.ground, linewidths=lx.px(2.5), zorder=5)
            lx.label(ax_bot, pct, y, ann, dx=18, ha="left", color=T.text, weight=500, size=22)
        elif kind == "open_focal":
            ax_bot.scatter([0], [y], s=lx.area(20), marker="D", facecolors=T.ground,
                           edgecolors=coral, linewidths=lx.px(3.5), zorder=6)
            lx.label(ax_bot, 0, y, ann, dx=20, ha="left", color=T.text, weight=500, size=22)
        else:
            ax_bot.scatter([0], [y], s=lx.area(18), marker="o", facecolors=T.ground,
                           edgecolors=grey, linewidths=lx.px(3.2), zorder=6)
            lx.label(ax_bot, 0, y, ann, dx=20, ha="left", color=T.muted, size=22)

    ax_bot.set_yticks(ys_b)
    ax_bot.set_yticklabels([r[0] for r in rows_b], color=T.text, size=lx.px(22))
    ax_bot.set_xlim(-3, 146)
    ax_bot.set_ylim(-0.7, len(rows_b) - 0.25)
    ax_bot.set_xticks([0, 25, 50, 75, 100])
    ax_bot.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_bot.set_xlabel("Candidate clades locked at Bonferroni FWER ≤ 0.05 (% of candidates tested)", labelpad=lx.px(10))

    h_lap_b = mlines.Line2D([], [], color=teal, marker="o", markersize=lx.px(13), linewidth=lx.px(5),
                            markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Laplace")
    h_sup_b = mlines.Line2D([], [], color=cream, marker="D", markersize=lx.px(13), linewidth=lx.px(5),
                            markeredgecolor=T.ground, markeredgewidth=lx.px(2), label="Yang priors")
    h_open = mlines.Line2D([], [], color=T.ground, marker="D", markersize=lx.px(13), linewidth=0,
                           markeredgecolor=coral, markeredgewidth=lx.px(3.2), label="Tie open")
    h_null = mlines.Line2D([], [], color=T.ground, marker="o", markersize=lx.px(13), linewidth=0,
                           markeredgecolor=grey, markeredgewidth=lx.px(3.0), label="Null (0% FP)")
    lx.legend(ax_bot, handles=[h_lap_b, h_sup_b, h_open, h_null], where="above", ncols=4, columnspacing=1.1)

    # Align both panel titles cleanly to the 72 px plate left edge (FIGURE_STYLE_GUIDE §4)
    ax_top.set_title(" ", pad=lx.px(48))
    ax_bot.set_title(" ", pad=lx.px(48))
    fig.canvas.draw()
    left_fig = lx.MARGIN / fig.lx.width
    top_y = ax_top.get_position().y1 + 52.0 / fig.lx.height
    bot_y = ax_bot.get_position().y1 + 52.0 / fig.lx.height
    fig.text(left_fig, top_y, "A  Cohort scale: runnable tumors locking ≥ 1 clade interval",
             ha="left", va="bottom", size=lx.px(lx.TYPE.panel), weight=600, color=T.text)
    fig.text(left_fig, bot_y, "B  Calibration: positive controls, contested M15 tie, and 0% FP nulls",
             ha="left", va="bottom", size=lx.px(lx.TYPE.panel), weight=600, color=T.text)

    out = lx.save(
        fig,
        HERE / "kp-tracer-startle-cassiopeia-clade-ambiguity-scale",
        title="KP-Tracer empirical-prior scar clade scale and null calibration",
        alt=SCALE_ALT,
        caption=SCALE_CAPTION,
        inputs=[p_comp_lap, p_comp_sup, p_drop_lap, p_drop_sup, p_raw_lap, p_raw_sup, p_ctrl],
        strict=True,
    )
    plt.close(fig)
    return out


def main():
    hero_out = render_hero()
    print("[OK] Hero:", hero_out["png"].name, hero_out["svg"].name)
    scale_out = render_scale()
    print("[OK] Scale:", scale_out["png"].name, scale_out["svg"].name)


if __name__ == "__main__":
    main()
