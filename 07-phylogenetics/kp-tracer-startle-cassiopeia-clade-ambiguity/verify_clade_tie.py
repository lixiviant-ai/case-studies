#!/usr/bin/env python3
"""Zero-dependency standalone verifier for KP-Tracer CRISPR clade ties (MIT License).

Verifies directly from plain Newick trees and complete-observation barcode matrices that:
  1. Tree A and Tree B are strictly binary rooted trees on the exact same leaf set as the matrix.
  2. Every observed (site, nonzero scar state) is explained by at most k = 2 irreversible origins
     on BOTH Tree A and Tree B (reporting exact single-gain, double-gain, and total origin counts).
  3. The spotlight clade is present in Tree A, absent in Tree B, and strictly crossed by a clade
     of Tree B (proving genuine topological incompatibility rather than an unresolved polytomy).

Usage (default checks all bundled KP-Tracer spotlight tree pairs in < 50 ms):
  python verify_clade_tie.py

Custom check:
  python verify_clade_tie.py --matrix M.csv --tree-a A.nwk --tree-b B.nwk --clade Q.txt --max-origins 2
"""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def parse_newick(text: str):
    s = text.strip().rstrip(";").strip()
    children = defaultdict(list)
    names = {}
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
                    raise ValueError(f"Malformed Newick near index {pos}: {s[pos:pos + 20]}")
        start = pos
        while pos < len(s) and s[pos] not in ",()":
            pos += 1
        tok = s[start:pos].split(":")[0].strip().strip("'\"")
        if tok and not children[nid]:
            names[nid] = tok
        return nid, pos

    root, _ = parse(0)
    desc = {}

    def dfs(u: int) -> frozenset[str]:
        if not children[u]:
            desc[u] = frozenset([names[u]])
        else:
            acc = set()
            for c in children[u]:
                acc.update(dfs(c))
            desc[u] = frozenset(acc)
        return desc[u]

    leaves = dfs(root)
    clades = {d for d in desc.values() if 2 <= len(d) < len(leaves)}
    is_binary = all(len(children[u]) in (0, 2) for u in desc)
    return root, children, names, leaves, clades, is_binary


def load_matrix(path: Path):
    with open(path, "r", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    sites = rows[0][1:]
    leaves = []
    matrix = []
    for row in rows[1:]:
        if not row:
            continue
        leaves.append(row[0])
        matrix.append([int(x) for x in row[1:]])
    return leaves, sites, matrix


def count_irreversible_origins(root, children, names, leaf_idx, matrix, sites):
    """Exact minimum number of irreversible 0 -> s origins per (site, nonzero state s) on a rooted tree.
    A node may carry state s iff every descendant leaf has state s; each maximal such subtree is one origin."""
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
    for j, site in enumerate(sites):
        for state in sorted({row[j] for row in matrix if row[j] > 0}):
            pure = {}
            for u in post:
                if not children[u]:
                    pure[u] = (matrix[leaf_idx[names[u]]][j] == state)
                else:
                    pure[u] = all(pure[c] for c in children[u])
            origins = sum(1 for u in post if pure[u] and (parent[u] is None or not pure[parent[u]]))
            per_state[(site, state)] = origins
    return per_state


def verify_one(label: str, matrix_path: Path, tree_a_path: Path, tree_b_path: Path, clade_path: Path, max_k: int):
    leaves, sites, matrix = load_matrix(matrix_path)
    leaf_set = frozenset(leaves)
    leaf_idx = {name: i for i, name in enumerate(leaves)}
    target_clade = frozenset(x.strip() for x in clade_path.read_text(encoding="utf-8").splitlines() if x.strip())

    ra, cha, nma, la, clsa, bin_a = parse_newick(tree_a_path.read_text(encoding="utf-8"))
    rb, chb, nmb, lb, clsb, bin_b = parse_newick(tree_b_path.read_text(encoding="utf-8"))

    assert la == leaf_set, f"{label}: Tree A leaves do not match matrix"
    assert lb == leaf_set, f"{label}: Tree B leaves do not match matrix"
    assert bin_a and bin_b, f"{label}: Both trees must be strictly binary"
    assert target_clade <= leaf_set, f"{label}: Target clade leaves missing from matrix"

    orig_a = count_irreversible_origins(ra, cha, nma, leaf_idx, matrix, sites)
    orig_b = count_irreversible_origins(rb, chb, nmb, leaf_idx, matrix, sites)

    max_a, tot_a = max(orig_a.values()), sum(orig_a.values())
    max_b, tot_b = max(orig_b.values()), sum(orig_b.values())
    dist_a = dict(sorted(Counter(orig_a.values()).items()))
    dist_b = dict(sorted(Counter(orig_b.values()).items()))
    diffs = [(k, orig_a[k], orig_b[k]) for k in sorted(orig_a) if orig_a[k] != orig_b[k]]

    in_a = target_clade in clsa
    in_b = target_clade in clsb
    crossing = sorted(
        (c for c in clsb if (c & target_clade) and (target_clade - c) and (c - target_clade)),
        key=len,
    )

    assert max_a <= max_k, f"{label}: Tree A exceeded max origins {max_k} (got {max_a})"
    assert max_b <= max_k, f"{label}: Tree B exceeded max origins {max_k} (got {max_b})"
    assert in_a is True, f"{label}: Target clade missing from Tree A"
    assert in_b is False, f"{label}: Target clade unexpectedly present in Tree B"
    assert len(crossing) >= 1, f"{label}: Tree B must contain a clade strictly crossing the target clade"

    ex = crossing[0]
    print(f"[PASS] {label}")
    print(f"  Matrix: {len(leaves)} unique profiles x {len(sites)} sites ({len(orig_a)} observed nonzero scar states)")
    print(f"  Tree A (strictly binary): contains clade={in_a}, max origins/state={max_a} <= {max_k}, total={tot_a} {dist_a}")
    print(f"  Tree B (strictly binary): contains clade={in_b}, max origins/state={max_b} <= {max_k}, total={tot_b} {dist_b}")
    print(f"  Scar states differing in origin count between Tree A & Tree B: {len(diffs)}"
          + (f" {diffs}" if diffs else " (identical per-state vector -> exact tie under ANY prior weights)"))
    print(f"  Tree B crossing clade ({len(ex)} profiles): {sorted(ex & target_clade)} grouped with {sorted(ex - target_clade)[:3]}")


def main():
    ap = argparse.ArgumentParser(description="Verify KP-Tracer CRISPR clade ties independently.")
    ap.add_argument("--matrix", type=Path)
    ap.add_argument("--tree-a", type=Path)
    ap.add_argument("--tree-b", type=Path)
    ap.add_argument("--clade", type=Path)
    ap.add_argument("--max-origins", type=int, default=2)
    args = ap.parse_args()

    if args.matrix:
        verify_one("custom", args.matrix, args.tree_a, args.tree_b, args.clade, args.max_origins)
        return

    out = Path(__file__).resolve().parent / "outputs"
    cases = [
        (
            "3457_Apc_T4_Fam — M15 (228/430 cells; 15 profiles / 217 cells across T4+L1+L2; all 6 configs + published tree; global min tie = 29)",
            out / "3457_Apc_T4_Fam_complete_profiles.csv",
            out / "3457_Apc_T4_Fam_M15_tree_A_with_clade.nwk",
            out / "3457_Apc_T4_Fam_M15_tree_B_without_clade.nwk",
            out / "3457_Apc_T4_Fam_M15_spotlight_clade_leaves.txt",
        ),
        (
            "3732_Lkb1_T1 — C4 (23/3,404 cells; 4 profiles / 8 cells; Startle + Cassiopeia consensus; prior-invariant k<=2 tie = 97)",
            out / "3732_Lkb1_T1_complete_profiles.csv",
            out / "3732_Lkb1_T1_C4_tree_A_with_clade.nwk",
            out / "3732_Lkb1_T1_C4_tree_B_without_clade.nwk",
            out / "3732_Lkb1_T1_C4_spotlight_clade_leaves.txt",
        ),
        (
            "3732_Lkb1_T1 — C5 (23/3,404 cells; 5 profiles / 9 cells; all 6 Startle/Cassiopeia configs + Yang et al. published tree)",
            out / "3732_Lkb1_T1_complete_profiles.csv",
            out / "3732_Lkb1_T1_C5_tree_A_with_clade.nwk",
            out / "3732_Lkb1_T1_C5_tree_B_without_clade.nwk",
            out / "3732_Lkb1_T1_C5_spotlight_clade_leaves.txt",
        ),
    ]
    for label, mp, ta, tb, cp in cases:
        verify_one(label, mp, ta, tb, cp, args.max_origins)
    print("\nAll 3 KP-Tracer clade-tie verifications passed cleanly.")


if __name__ == "__main__":
    main()
