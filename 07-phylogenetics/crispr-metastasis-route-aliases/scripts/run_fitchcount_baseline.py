#!/usr/bin/env python3
"""Standalone exact fixed-tree Sankoff / FitchCount baseline on a lineage hierarchy JSON.

Demonstrates why treating unresolved polytomies as fixed multifurcations and averaging
fractional transition counts across optimal labelings conceals route aliases.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def build_tree_from_hierarchy(hier: dict):
    cells = hier["cells"]
    organ_labels = hier["organ_labels"]
    clade_sets = [frozenset(c) for c in hier["clades"]]
    all_set = frozenset(cells)
    if all_set not in clade_sets:
        clade_sets.append(all_set)
    for c in cells:
        clade_sets.append(frozenset([c]))
    unique = sorted(set(clade_sets), key=lambda s: (len(s), sorted(s)))
    # Parent of clade S is smallest proper superset of S
    children = {s: [] for s in unique}
    for s in unique:
        if s == all_set:
            continue
        supers = [p for p in unique if len(p) > len(s) and s.issubset(p)]
        parent = min(supers, key=len)
        children[parent].append(s)
    return unique, all_set, children, organ_labels


def run_fixed_fitchcount(hier: dict, primary: str = "LL"):
    nodes, root, children, organ_labels = build_tree_from_hierarchy(hier)
    organs = sorted(set(organ_labels.values()) | {primary})
    k = len(organs)
    o2i = {o: i for i, o in enumerate(organs)}
    p_idx = o2i[primary]
    INF = 10**9

    dp, cnt = {}, {}
    for u in nodes:
        if not children[u]:
            leaf = next(iter(u))
            dp[u] = [INF] * k
            cnt[u] = [0] * k
            si = o2i[organ_labels[leaf]]
            dp[u][si] = 0
            cnt[u][si] = 1
        else:
            d_row, c_row = [0] * k, [1] * k
            for s in range(k):
                td, tc = 0, 1
                for c in children[u]:
                    best, ways = INF, 0
                    for sc in range(k):
                        v = dp[c][sc] + (0 if sc == s else 1)
                        if v < best:
                            best, ways = v, cnt[c][sc]
                        elif v == best:
                            ways += cnt[c][sc]
                    td += best
                    tc *= ways
                d_row[s], c_row[s] = td, tc
            dp[u], cnt[u] = d_row, c_row

    L_star = dp[root][p_idx]
    n_opt = cnt[root][p_idx]
    top_ways = {u: [0] * k for u in nodes}
    top_ways[root][p_idx] = 1
    fitch = [[0.0] * k for _ in range(k)]

    for u in reversed(nodes):
        if not children[u]:
            continue
        for s in range(k):
            tw = top_ways[u][s]
            if tw == 0:
                continue
            for c in children[u]:
                best = min(dp[c][sc] + (0 if sc == s else 1) for sc in range(k))
                cw = sum(cnt[c][sc] for sc in range(k) if dp[c][sc] + (0 if sc == s else 1) == best)
                ow = cnt[u][s] // cw
                for sc in range(k):
                    if dp[c][sc] + (0 if sc == s else 1) == best:
                        w_edge = tw * ow * cnt[c][sc]
                        top_ways[c][sc] += tw * ow
                        if s != sc and w_edge > 0:
                            fitch[s][sc] += w_edge / n_opt

    weights = {f"{organs[a]}->{organs[b]}": round(fitch[a][b], 3)
               for a in range(k) for b in range(k) if a != b and fitch[a][b] > 0}
    return L_star, n_opt, weights


def main() -> None:
    ap = argparse.ArgumentParser(description="Run fixed-polytomy Sankoff / FitchCount on a clone hierarchy.")
    ap.add_argument("--hierarchy", type=Path, default=DATA_DIR / "m5k_lg70_lineage_hierarchy.json")
    ap.add_argument("--primary", default="LL")
    args = ap.parse_args()
    hier = json.loads(args.hierarchy.read_text(encoding="utf-8"))
    L_star, n_opt, weights = run_fixed_fitchcount(hier, args.primary)
    print(f"Fixed-polytomy FitchCount on {args.hierarchy.name}: L*={L_star}, n_opt={n_opt}")
    print("  Fractional directed edge weights:", weights)


if __name__ == "__main__":
    main()
