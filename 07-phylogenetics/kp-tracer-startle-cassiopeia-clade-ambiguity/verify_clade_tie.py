#!/usr/bin/env python3
"""Zero-dependency standalone verifier for KP-Tracer CRISPR clade ties and
empirical-prior multi-site clade bounds (MIT License).

Independently verifies directly from plain Newick trees and complete-observation
barcode matrices (Python 3 stdlib only, zero external or Lixiviant dependencies):
  1. Tree A and Tree B are strictly binary rooted trees on the exact same leaf set.
  2. Every observed (site, nonzero scar state) is explained by at most k = 2
     irreversible origins on BOTH Tree A and Tree B (reporting exact single-gain,
     double-gain, and total origin counts).
  3. The spotlight clade is present in Tree A, absent in Tree B, and strictly
     crossed by a clade of Tree B (proving genuine topological incompatibility).
  4. Both complete matrices exhibit direct four-profile (00, 10, 01, 11) k = 1
     homoplasy conflicts (proving strict single-gain k = 1 is infeasible).
  5. Independent exact deterministic Bonferroni FWER empirical-prior clade bounds
     (conservative Laplace priors, alpha = 1/20) leave 3457_Apc_T4_Fam M15 open
     (0/4 locked) while locking 2/11 disjoint multi-site clades on 3732_Lkb1_T1
     (F9 at 11/1048576 and complementary G6 at 3.66e-8, 0 crossing conflicts).
  6. Optional SHA-256 verification of bundled derived matrices and Newick trees.

Usage (runs all bundled KP-Tracer checks in < 1 s):
  python verify_clade_tie.py

Custom tie check:
  python verify_clade_tie.py --matrix M.csv --tree-a A.nwk --tree-b B.nwk --clade Q.txt --max-origins 2
"""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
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


def count_four_profile_k1_conflicts(matrix, sites):
    """Count pairs of (site, nonzero state) exhibiting all four binary combinations (00, 10, 01, 11)."""
    n = len(matrix)
    full = (1 << n) - 1
    chars = []
    for j, site in enumerate(sites):
        by_st = defaultdict(int)
        for i, row in enumerate(matrix):
            if row[j] > 0:
                by_st[row[j]] |= (1 << i)
        for st, mask in sorted(by_st.items()):
            if mask.bit_count() >= 2:
                chars.append(((site, st), mask))
    conflicts = []
    for a in range(len(chars)):
        la, ma = chars[a]
        for b in range(a + 1, len(chars)):
            lb, mb = chars[b]
            if (ma & mb) and (ma & ~mb) and (~ma & mb) and (full & ~(ma | mb)):
                conflicts.append((la, lb))
    return conflicts


def recompute_laplace_empirical_clade_bounds(leaves, sites, matrix, alpha=Fraction(1, 20), min_clade_size=2):
    """Independently recompute exact deterministic conservative Laplace Bonferroni FWER clade bounds."""
    n = len(leaves)
    site_obs = []
    candidate_sets = set()
    for j, site in enumerate(sites):
        by_st = defaultdict(list)
        n_called = 0
        for i, row in enumerate(matrix):
            if row[j] >= 0:
                n_called += 1
                if row[j] > 0:
                    by_st[row[j]].append(i)
        for st, carriers in sorted(by_st.items()):
            if min_clade_size <= len(carriers) < n:
                q = min(Fraction(1, 2), Fraction(len(carriers) + 1, n_called + 2))
                c_tup = tuple(carriers)
                candidate_sets.add(c_tup)
                site_obs.append((j, st, c_tup, q))

    family_size = max(1, len(candidate_sets))
    locked = []
    all_cands = []
    for c_tup in sorted(candidate_sets):
        used_sites = set()
        raw_null = Fraction(1, 1)
        sup_sites = []
        for j, st, cs, q in site_obs:
            if j in used_sites:
                continue
            if cs == c_tup:
                used_sites.add(j)
                raw_null *= q
                sup_sites.append((sites[j], st))
        fwer = raw_null * family_size
        passed = fwer <= alpha
        rec = {
            "core_leaves": [leaves[i] for i in c_tup],
            "supporting_sites": sup_sites,
            "fwer_bound": fwer,
            "passed": passed,
        }
        all_cands.append(rec)
        if passed:
            locked.append(rec)

    crossing = 0
    for i in range(len(locked)):
        ci = set(locked[i]["core_leaves"])
        for j in range(i + 1, len(locked)):
            cj = set(locked[j]["core_leaves"])
            if (ci & cj) and (ci - cj) and (cj - ci):
                crossing += 1
    return family_size, locked, crossing, all_cands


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


def verify_empirical_and_k1(out: Path):
    # 1. 3457_Apc_T4_Fam (21 x 9)
    l1, s1, m1 = load_matrix(out / "3457_Apc_T4_Fam_complete_profiles.csv")
    c1 = count_four_profile_k1_conflicts(m1, s1)
    assert (("r5", 2), ("r7", 2)) in c1, "Expected (r5=2, r7=2) four-profile k=1 conflict"
    fam1, lock1, cr1, _ = recompute_laplace_empirical_clade_bounds(l1, s1, m1)
    assert fam1 == 4 and len(lock1) == 0 and cr1 == 0
    print(f"[PASS] 3457_Apc_T4_Fam k=1 conflict & empirical-prior check: {len(c1)} four-profile k=1 conflict(s) incl. (r5=2, r7=2); empirical-prior Laplace locked={len(lock1)}/{fam1} (M15 open)")

    # 2. 3732_Lkb1_T1 (15 x 29)
    l2, s2, m2 = load_matrix(out / "3732_Lkb1_T1_complete_profiles.csv")
    c2 = count_four_profile_k1_conflicts(m2, s2)
    assert len(c2) >= 1 and (("r0", 5), ("r19", 5)) in c2, "Expected (r0=5, r19=5) four-profile k=1 conflict"
    fam2, lock2, cr2, _ = recompute_laplace_empirical_clade_bounds(l2, s2, m2)
    assert fam2 == 11 and len(lock2) == 2 and cr2 == 0
    f9 = [x for x in lock2 if len(x["core_leaves"]) == 9][0]
    g6 = [x for x in lock2 if len(x["core_leaves"]) == 6][0]
    assert f9["fwer_bound"] == Fraction(11, 1048576)
    print(f"[PASS] 3732_Lkb1_T1 k=1 conflict & empirical-prior check: {len(c2)} four-profile k=1 conflicts incl. (r0=5, r19=5); empirical-prior Laplace locked={len(lock2)}/{fam2} (F9={f9['fwer_bound']}, G6={float(g6['fwer_bound']):.3e}, conflicts={cr2})")


def verify_manifest(base_dir: Path, manifest_path: Path):
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = data.get("bundled_files", {})
    checked = 0
    for rel, expected_sha in files.items():
        p = base_dir / rel
        if not p.exists():
            continue
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        assert got == expected_sha, f"SHA-256 mismatch on {rel}: got {got}, expected {expected_sha}"
        checked += 1
    print(f"[PASS] SHA-256 manifest verified: {checked}/{len(files)} bundled files exact match")


def main():
    ap = argparse.ArgumentParser(description="Verify KP-Tracer CRISPR clade ties and empirical-prior bounds independently.")
    ap.add_argument("--matrix", type=Path)
    ap.add_argument("--tree-a", type=Path)
    ap.add_argument("--tree-b", type=Path)
    ap.add_argument("--clade", type=Path)
    ap.add_argument("--max-origins", type=int, default=2)
    ap.add_argument("--outputs-dir", type=Path, default=None)
    ap.add_argument("--manifest", type=Path, default=None)
    args = ap.parse_args()

    if args.matrix:
        verify_one("custom", args.matrix, args.tree_a, args.tree_b, args.clade, args.max_origins)
        return

    base_dir = Path(__file__).resolve().parent
    out = args.outputs_dir if args.outputs_dir is not None else (base_dir / "outputs")
    cases = [
        (
            "3457_Apc_T4_Fam — M15 (228/430 cells; 15 profiles / 217 cells across T4+L1+L2; global min tie = 29)",
            out / "3457_Apc_T4_Fam_complete_profiles.csv",
            out / "3457_Apc_T4_Fam_M15_tree_A_with_clade.nwk",
            out / "3457_Apc_T4_Fam_M15_tree_B_without_clade.nwk",
            out / "3457_Apc_T4_Fam_M15_spotlight_clade_leaves.txt",
        ),
        (
            "3732_Lkb1_T1 — C4 (23/3,404 cells; 4 profiles / 8 cells; prior-invariant k<=2 tie = 97)",
            out / "3732_Lkb1_T1_complete_profiles.csv",
            out / "3732_Lkb1_T1_C4_tree_A_with_clade.nwk",
            out / "3732_Lkb1_T1_C4_tree_B_without_clade.nwk",
            out / "3732_Lkb1_T1_C4_spotlight_clade_leaves.txt",
        ),
        (
            "3732_Lkb1_T1 — C5 (23/3,404 cells; 5 profiles / 9 cells; all 6 baseline configs + published tree)",
            out / "3732_Lkb1_T1_complete_profiles.csv",
            out / "3732_Lkb1_T1_C5_tree_A_with_clade.nwk",
            out / "3732_Lkb1_T1_C5_tree_B_without_clade.nwk",
            out / "3732_Lkb1_T1_C5_spotlight_clade_leaves.txt",
        ),
    ]
    for label, mp, ta, tb, cp in cases:
        verify_one(label, mp, ta, tb, cp, args.max_origins)
    verify_empirical_and_k1(out)
    manifest_p = args.manifest if args.manifest is not None else (base_dir / "sha256_manifest.json")
    if manifest_p.exists():
        verify_manifest(base_dir, manifest_p)
    print("\nAll KP-Tracer clade-tie, k=1 conflict, and empirical-prior verifications passed cleanly.")


if __name__ == "__main__":
    main()
