#!/usr/bin/env python3
"""Standalone zero-Lixiviant verifier (< 1 s, Python 3 stdlib only) for the
GSE161363 CRISPR metastasis route-alias study.

Independently recomputes and checks directly from sanitized public-safe files in results/:
  1. All 7 equal-parsimony competing binary-refinement pairs in competing_optimal_histories.json
     (m5k_lg70, m5k_lg95, m5k_lg83, m5k_lg47, m100k_lg20, 323-cell m5k_lg19, and 510-cell m5k_lg12):
       - valid rooted binary refinement respecting every declared monophyletic clade;
       - exact leaf organ match and root anchored at primary left lung (LL);
       - exact tie at minimum migration cost L* (tree transitions + 1 if LL unsampled);
       - exact disagreement on the contested migration route.
  2. Standalone fixed-polytomy Sankoff / FitchCount baseline on m5k_lg70, m5k_lg95, m5k_lg83,
     and m100k_lg20 (unanchored default + LL-anchored parity), plus verification of normalized
     pycea-lineage 0.4.0 results (exact match on m5k_lg95/m5k_lg97/m100k_lg20; polytomy downpass
     divergence on m5k_lg47 L=4 vs exact 3).
  3. Exact cohort denominators, unsampled-primary cost decomposition
     (tree_migration_edges_L_star <= fitch_anchored_LL_L_star across all 74+8=82 clones),
     and positive/negative controls (m5k_lg97, m5k_lg99, m5k_lg23, m100k_lg16, synthetic null).
  4. Scar clade-interval audit counts (asserting 68/74 supported clones, 54/74 cross-organ,
     0 cross-organ on m5k_lg70 & m5k_lg95) and all 6/6 focal four-cell single-gain homoplasy
     quartets (11/10/01/00).
"""
from __future__ import annotations

import csv
import json
import time
from collections import Counter
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
SAN_DIR = BASE_DIR / "results" if (BASE_DIR / "results").is_dir() else BASE_DIR.parent / "sanitized"


def verify_history(hist: dict, hier: dict, primary_site: str) -> tuple[int, Counter[tuple[str, str]]]:
    nodes = {nd["id"]: nd for nd in hist["nodes"]}
    root = hist["root"]
    assert nodes[root]["organ"] == primary_site, f"Root organ {nodes[root]['organ']} != {primary_site}"

    clades: set[frozenset[str]] = set()
    seen_leaves: dict[str, str] = {}

    def dfs(nid: int) -> frozenset[str]:
        nd = nodes[nid]
        if "leaf" in nd:
            leaf = nd["leaf"]
            assert leaf not in seen_leaves, f"Duplicate leaf {leaf}"
            seen_leaves[leaf] = nd["organ"]
            return frozenset([leaf])
        ch = nd["children"]
        assert len(ch) == 2, f"Expected binary node, got {len(ch)} children"
        desc = dfs(ch[0]) | dfs(ch[1])
        clades.add(desc)
        return desc

    all_leaves = dfs(root)
    expected_leaves = set(hier["cells"])
    assert all_leaves == expected_leaves, "Leaf set mismatch"
    for cell, org in hier["organ_labels"].items():
        assert seen_leaves[cell] == org, f"Organ mismatch on {cell}"
    for clade in hier["clades"]:
        assert frozenset(clade) in clades, f"Declared clade violated (size {len(clade)})"

    edges: Counter[tuple[str, str]] = Counter()

    def count_edges(nid: int) -> None:
        nd = nodes[nid]
        p_org = nd["organ"]
        for c in nd.get("children", []):
            c_org = nodes[c]["organ"]
            if p_org != c_org:
                edges[(p_org, c_org)] += 1
            count_edges(c)

    count_edges(root)
    unsampled_primary_pen = 0 if primary_site in set(hier["organ_labels"].values()) else 1
    return sum(edges.values()) + unsampled_primary_pen, edges


def run_fixed_fitchcount(hier: dict, primary: str | None) -> tuple[int, int, dict[str, float]]:
    cells = hier["cells"]
    organ_labels = hier["organ_labels"]
    clade_sets = [frozenset(c) for c in hier["clades"]]
    all_set = frozenset(cells)
    if all_set not in clade_sets:
        clade_sets.append(all_set)
    for c in cells:
        clade_sets.append(frozenset([c]))
    nodes = sorted(set(clade_sets), key=lambda s: (len(s), sorted(s)))
    children = {s: [] for s in nodes}
    for s in nodes:
        if s == all_set:
            continue
        parent = min((p for p in nodes if len(p) > len(s) and s.issubset(p)), key=len)
        children[parent].append(s)

    organs = sorted(set(organ_labels.values()) | ({primary} if primary else set()))
    k = len(organs)
    o2i = {o: i for i, o in enumerate(organs)}
    INF = 10**9

    dp, cnt = {}, {}
    for u in nodes:
        if not children[u]:
            leaf = next(iter(u))
            d, c = [INF] * k, [0] * k
            si = o2i[organ_labels[leaf]]
            d[si], c[si] = 0, 1
            dp[u], cnt[u] = d, c
        else:
            d_row, c_row = [0] * k, [1] * k
            for s in range(k):
                td, tc = 0, 1
                for ch in children[u]:
                    best, ways = INF, 0
                    for sc in range(k):
                        v = dp[ch][sc] + (0 if sc == s else 1)
                        if v < best:
                            best, ways = v, cnt[ch][sc]
                        elif v == best:
                            ways += cnt[ch][sc]
                    td += best
                    tc *= ways
                d_row[s], c_row[s] = td, tc
            dp[u], cnt[u] = d_row, c_row

    if primary is not None:
        p_idx = o2i[primary]
        L_star = dp[all_set][p_idx]
        n_opt = cnt[all_set][p_idx]
        opt_roots = [p_idx]
    else:
        L_star = min(dp[all_set])
        opt_roots = [s for s in range(k) if dp[all_set][s] == L_star]
        n_opt = sum(cnt[all_set][s] for s in opt_roots)

    top_ways = {u: [0] * k for u in nodes}
    for s in opt_roots:
        top_ways[all_set][s] = 1
    fitch = [[0.0] * k for _ in range(k)]

    for u in reversed(nodes):
        if not children[u]:
            continue
        for s in range(k):
            tw = top_ways[u][s]
            if tw == 0:
                continue
            for ch in children[u]:
                best = min(dp[ch][sc] + (0 if sc == s else 1) for sc in range(k))
                cw = sum(cnt[ch][sc] for sc in range(k) if dp[ch][sc] + (0 if sc == s else 1) == best)
                ow = cnt[u][s] // cw
                for sc in range(k):
                    if dp[ch][sc] + (0 if sc == s else 1) == best:
                        w_edge = tw * ow * cnt[ch][sc]
                        top_ways[ch][sc] += tw * ow
                        if s != sc and w_edge > 0:
                            fitch[s][sc] += w_edge / n_opt

    weights = {
        f"{organs[a]}->{organs[b]}": round(fitch[a][b], 3)
        for a in range(k)
        for b in range(k)
        if a != b and fitch[a][b] > 0
    }
    return L_star, n_opt, weights


def main() -> None:
    t0 = time.perf_counter()

    # 1. Verify all 7 competing binary-refinement pairs
    bundle = json.loads((SAN_DIR / "competing_optimal_histories.json").read_text(encoding="utf-8"))
    assert len(bundle) == 7, f"Expected 7 competing-history pairs, got {len(bundle)}"
    for key, case in bundle.items():
        hier = case["hierarchy"]
        primary = case["primary_site"]
        L_star = case["L_star"]
        c0, e0 = verify_history(case["history_without"], hier, primary)
        c1, e1 = verify_history(case["history_with"], hier, primary)
        assert c0 == L_star and c1 == L_star, f"{key}: cost mismatch {c0}, {c1} vs {L_star}"
        m2m0 = sum(v for (a, b), v in e0.items() if a != primary and b != primary)
        m2m1 = sum(v for (a, b), v in e1.items() if a != primary and b != primary)
        res0 = sum(v for (a, b), v in e0.items() if b == primary)
        res1 = sum(v for (a, b), v in e1.items() if b == primary)
        feat = case["feature_tested"]
        if feat == "metastasis_to_metastasis":
            assert m2m0 == 0 and m2m1 >= 1
        elif feat == "reseeding_primary":
            assert res0 == 0 and res1 >= 1
        elif "->" in feat:
            src, dst = feat.split("->")
            assert e0[(src, dst)] == 0 and e1[(src, dst)] >= 1
        print(
            f"[TIE OK] {case['clone_id']} ({case['raw_cells']} cells -> {case['contracted_clades']} clades) | "
            f"{feat} | L*={L_star} | without(m2m={m2m0},res={res0}) vs with(m2m={m2m1},res={res1})"
        )

    # 2. Verify standalone FitchCount baseline (LL-anchored parity vs unanchored default) & pycea 0.4.0 record
    L_ll70, n_ll70, w_ll70 = run_fixed_fitchcount(bundle["m5k_lg70"]["hierarchy"], "LL")
    L_df70, n_df70, _ = run_fixed_fitchcount(bundle["m5k_lg70"]["hierarchy"], None)
    assert (L_ll70, n_ll70) == (6, 1) and w_ll70 == {"LL->Liv": 1.0, "LL->M": 2.0, "LL->RL": 3.0}
    assert (L_df70, n_df70) == (6, 6)
    L_ll95, n_ll95, _ = run_fixed_fitchcount(bundle["m5k_lg95"]["hierarchy"], "LL")
    L_df95, n_df95, _ = run_fixed_fitchcount(bundle["m5k_lg95"]["hierarchy"], None)
    assert (L_ll95, n_ll95) == (5, 1) and (L_df95, n_df95) == (5, 1)
    L_ll83, _, w_ll83 = run_fixed_fitchcount(bundle["m5k_lg83_M_to_Liv"]["hierarchy"], "LL")
    assert L_ll83 == 8 and abs(w_ll83["M->Liv"] - 1.667) < 0.002
    L_ll20, _, w_ll20 = run_fixed_fitchcount(bundle["m100k_lg20_reseeding"]["hierarchy"], "LL")
    assert L_ll20 == 6 and abs(w_ll20["MS->LL"] - 1.667) < 0.002

    pycea_rec = json.loads((SAN_DIR / "pycea_0_4_0_fitchcount_verification.json").read_text(encoding="utf-8"))
    pycea_by_id = {x["clone_id"]: x for x in pycea_rec["focal_checks"]}
    for cid in ("m5k_lg95", "m5k_lg97", "m100k_lg20"):
        assert pycea_by_id[cid]["max_abs_diff_normalized_pycea_vs_unanchored_sankoff"] == 0.0
    assert pycea_by_id["m5k_lg47"]["pycea_parsimony_L"] == 4 and pycea_by_id["m5k_lg47"]["sankoff_unanchored_L"] == 3
    assert pycea_by_id["m5k_lg70"]["pycea_n_solutions"] == 10 and pycea_by_id["m5k_lg70"]["sankoff_unanchored_n_opt"] == 6
    print(
        f"[FITCHCOUNT OK] m5k_lg70: LL-anchored(L*={L_ll70}, n_opt={n_ll70}), unanchored(L={L_df70}, n_opt={n_df70}), "
        f"pycea 0.4.0(n_sol=10); m5k_lg95: all modes L*=5, n_opt=1; m5k_lg47 pycea L=4 vs exact 3"
    )

    # 3. Verify migration cohort denominators, +1 unsampled-primary invariant (82/82), & controls
    rows = list(csv.DictReader(open(SAN_DIR / "gse161363_migration_5k_100k.csv", encoding="utf-8")))
    rows_10k = list(csv.DictReader(open(SAN_DIR / "gse161363_migration_10k.csv", encoding="utf-8")))
    assert len(rows) == 74 and len(rows_10k) == 8
    for r in rows + rows_10k:
        assert r["verified_d0"] == "true" and r["verified_d1"] == "true"
        pen = int(r["unsampled_primary_penalty"])
        assert pen == (0 if r["sampled_primary_LL_cells"] == "true" else 1)
        tree_L = int(r["tree_migration_edges_L_star"])
        assert tree_L + pen == int(r["min_migrations_L_star"])
        assert tree_L <= int(r["fitch_anchored_LL_L_star"]), f"Cost inequality violated on {r['clone_id']}"

    decided_d0 = [r for r in rows if r["audit_coverage_d0"] in ("complete", "all_directed_edges_decided")]
    complete_d0 = [r for r in rows if r["audit_coverage_d0"] == "complete"]
    partial_d0 = [r for r in rows if r["audit_coverage_d0"] == "partial_edges_bounded"]
    small_sub = [r for r in rows if r["small_clade_subset"] == "true"]
    larger_decided = [r for r in decided_d0 if r["small_clade_subset"] == "false"]
    decided_d1 = [r for r in rows if r["audit_coverage_d1"] in ("complete", "all_directed_edges_decided")]

    al_dec0 = sum(1 for r in decided_d0 if int(r["aliased_directed_edges_d0"]) > 0)
    al_comp0 = sum(1 for r in complete_d0 if int(r["aliased_directed_edges_d0"]) > 0)
    al_small = sum(1 for r in small_sub if int(r["aliased_directed_edges_d0"]) > 0)
    al_small_d1 = sum(1 for r in small_sub if int(r["aliased_directed_edges_d1"]) > 0)
    al_large = sum(1 for r in larger_decided if int(r["aliased_directed_edges_d0"]) > 0)
    al_dec1 = sum(1 for r in decided_d1 if int(r["aliased_directed_edges_d1"]) > 0)

    assert (len(decided_d0), al_dec0) == (68, 49)
    assert (len(complete_d0), al_comp0) == (50, 33)
    assert len(partial_d0) == 6
    assert (len(small_sub), al_small, al_small_d1) == (23, 13, 22)
    assert (len(larger_decided), al_large) == (45, 36)
    assert (len(decided_d1), al_dec1) == (67, 66)

    # Check positive controls (m5k_lg97, m5k_lg99, 241-cell m5k_lg23) and negative controls (m100k_lg16, synthetic null)
    by_id = {r["clone_id"]: r for r in rows}
    assert int(by_id["m5k_lg97"]["forced_directed_edges_d0"]) == 3 and int(by_id["m5k_lg97"]["aliased_directed_edges_d0"]) == 0
    assert int(by_id["m5k_lg99"]["forced_directed_edges_d0"]) == 3 and int(by_id["m5k_lg99"]["aliased_directed_edges_d0"]) == 0
    assert (
        int(by_id["m5k_lg23"]["total_cells"]) == 241
        and int(by_id["m5k_lg23"]["min_migrations_L_star"]) == 19
        and int(by_id["m5k_lg23"]["forced_directed_edges_d0"]) == 6
        and int(by_id["m5k_lg23"]["aliased_directed_edges_d0"]) == 0
    )
    assert (
        int(by_id["m100k_lg16"]["tree_migration_edges_L_star"]) == 2
        and int(by_id["m100k_lg16"]["unsampled_primary_penalty"]) == 1
        and int(by_id["m100k_lg16"]["min_migrations_L_star"]) == 3
        and int(by_id["m100k_lg16"]["forced_directed_edges_d0"]) == 2
        and int(by_id["m100k_lg16"]["aliased_directed_edges_d0"]) == 0
        and int(by_id["m100k_lg16"]["aliased_directed_edges_d1"]) == 0
        and by_id["m100k_lg16"]["metastasis_to_metastasis_d0"] == "excluded_at_budget"
        and by_id["m100k_lg16"]["primary_reseeding_d0"] == "excluded_at_budget"
    )
    assert (
        int(by_id["m5k_lg47"]["tree_migration_edges_L_star"]) == 4
        and int(by_id["m5k_lg47"]["unsampled_primary_penalty"]) == 1
        and int(by_id["m5k_lg47"]["min_migrations_L_star"]) == 5
    )
    syn = json.loads((SAN_DIR / "synthetic_null_control_migration.json").read_text(encoding="utf-8"))["budget_delta_0"]
    assert syn["L_star"] == 2 and syn["forced_edges"] == ["LL->M", "LL->RL"] and syn["aliased_edges"] == []
    assert syn["m2m_status"] == "excluded_at_budget" and syn["reseed_status"] == "excluded_at_budget"
    print(
        f"[COHORT OK] 5k+100k cohort (N=74; 82/82 tree_L<=fitch_LL): 49/68 (72.1%) all-edges-decided aliased "
        f"[<=16-clade subset: 13/23 (56.5%), larger clones: 36/45 (80.0%); complete: 33/50 (66.0%); L*+1: 66/67 (98.5%)]"
    )

    # 4. Verify scar audit + all 6/6 focal four-cell homoplasy quartets
    scar_rows = list(csv.DictReader(open(SAN_DIR / "gse161363_scar_audit_all.csv", encoding="utf-8")))
    assert len(scar_rows) == 74
    n_scar_sup = sum(1 for r in scar_rows if int(r["supported_clade_intervals_alpha_0_05"]) > 0)
    n_scar_cross = sum(1 for r in scar_rows if int(r["cross_organ_supported_intervals"]) > 0)
    assert n_scar_sup == 68 and n_scar_cross == 54
    scar_by_id = {r["clone_id"]: r for r in scar_rows}
    assert int(scar_by_id["m5k_lg70"]["supported_clade_intervals_alpha_0_05"]) == 7
    assert int(scar_by_id["m5k_lg70"]["cross_organ_supported_intervals"]) == 0
    assert int(scar_by_id["m5k_lg95"]["supported_clade_intervals_alpha_0_05"]) == 8
    assert int(scar_by_id["m5k_lg95"]["cross_organ_supported_intervals"]) == 0

    q_bundle = json.loads((SAN_DIR / "m5k_focal6_homoplasy_quartets.json").read_text(encoding="utf-8"))
    quartets = q_bundle["quartets"]
    assert len(quartets) == 6
    expected_focal = {"m5k_lg70", "m5k_lg83", "m5k_lg84", "m5k_lg95", "m5k_lg97", "m5k_lg99"}
    assert {q["clone_id"] for q in quartets} == expected_focal
    for q in quartets:
        pats = {
            f"{1 if c['site_i_val'] == q['focal_allele_i'] else 0}{1 if c['site_j_val'] == q['focal_allele_j'] else 0}"
            for c in q["cells"]
        }
        assert pats == {"11", "10", "01", "00"}, f"Incomplete quartet on {q['clone_id']}: {pats}"

    dt = time.perf_counter() - t0
    print(
        f"[SCAR & QUARTET OK] {n_scar_sup}/74 clones recover >=1 scar clade interval ({n_scar_cross}/74 cross-organ); "
        f"m5k_lg70 (7/44) & m5k_lg95 (8/42) recover 0 cross-organ clades; 6/6 focal four-cell quartets verified"
    )
    print(f"ALL CHECKS PASSED in {dt:.3f}s (zero Lixiviant dependencies, exit 0).")


if __name__ == "__main__":
    main()
