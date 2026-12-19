"""Fast (<2s) standalone verifier for every quantitative claim in the GSEA + topGO audit.

Uses only NumPy, SciPy, and pandas against the frozen public inputs in `inputs/`
and the sanitized comparison tables in `results/`.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parent
INP = ROOT / "inputs"
RES = ROOT / "results"


def compute_unweighted_ks_es(ranked_genes: list[str], gene_set: set[str]) -> float:
    """Exact unweighted (weight=0) Kolmogorov-Smirnov GSEA enrichment score."""
    n_total = len(ranked_genes)
    in_set = np.array([1 if g in gene_set else 0 for g in ranked_genes], dtype=np.int64)
    n_hit = int(in_set.sum())
    n_miss = n_total - n_hit
    if n_hit == 0 or n_miss == 0:
        return 0.0
    step = np.where(in_set == 1, 1.0 / n_hit, -1.0 / n_miss)
    running = np.cumsum(step)
    max_pos = float(running.max())
    min_neg = float(running.min())
    return max_pos if abs(max_pos) >= abs(min_neg) else min_neg


def main() -> None:
    # ------------------------------------------------------------------
    # 1. Verify frozen Airway ranked input and MSigDB 2026.2.Hs PID sets
    # ------------------------------------------------------------------
    rk = pd.read_csv(INP / "airway_1to1_ranked.tsv", sep="\t")
    assert len(rk) == 13_837, f"Expected 13,837 1-to-1 genes, got {len(rk)}"
    rk = rk.sort_values(["stat", "symbol"], ascending=[False, True]).reset_index(drop=True)
    ranked_genes = rk["symbol"].tolist()
    univ = set(ranked_genes)
    degs = set(rk.loc[rk["padj"] < 0.05, "symbol"])
    assert len(degs) == 3_790, f"Expected 3,790 DEGs at padj < 0.05, got {len(degs)}"

    pid_sets: dict[str, set[str]] = {}
    for line in (INP / "c2.cp.pid.v2026.2.Hs.symbols.gmt").read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        gs = set(parts[2:]) & univ
        if 15 <= len(gs) <= 500:
            pid_sets[parts[0]] = gs
    assert len(pid_sets) == 176, f"Expected 176 eligible PID sets, got {len(pid_sets)}"

    # Check exact ES parity on the two boundary spotlight pathways
    gsea_df = pd.read_csv(RES / "sanitized_gsea_comparison.csv").set_index("pathway_id")
    for pid_id, expected_es in [
        ("PID_S1P_S1P2_PATHWAY", +0.328356),
        ("PID_FRA_PATHWAY", -0.266156),
    ]:
        calc_es = compute_unweighted_ks_es(ranked_genes, pid_sets[pid_id])
        table_es = float(gsea_df.loc[pid_id, "es"])
        assert abs(calc_es - expected_es) < 1e-5, f"{pid_id} ES mismatch: {calc_es} vs {expected_es}"
        assert abs(calc_es - table_es) < 1e-5, f"{pid_id} CSV ES mismatch: {calc_es} vs {table_es}"
        print(f"[OK] Exact unweighted KS ES {pid_id:24s} = {calc_es:+.6f} (size={len(pid_sets[pid_id])})")

    # Verify two-decimal-place tie blocks and GNA13 ES bracket on PID_S1P_S1P2_PATHWAY
    rk_2dp = rk.copy()
    rk_2dp["stat_2dp"] = rk_2dp["stat"].round(2)
    vc_2dp = rk_2dp["stat_2dp"].value_counts()
    n_tie_blocks = int((vc_2dp > 1).sum())
    n_tied_genes = int(vc_2dp[vc_2dp > 1].sum())
    assert n_tie_blocks == 1_226 and n_tied_genes == 13_296, f"Unexpected 2dp ties: {n_tie_blocks}/{n_tied_genes}"
    s1p_set = pid_sets["PID_S1P_S1P2_PATHWAY"]
    rk_2dp["in_s1p"] = rk_2dp["symbol"].isin(s1p_set).astype(int)
    best_es = compute_unweighted_ks_es(
        rk_2dp.sort_values(["stat_2dp", "in_s1p", "symbol"], ascending=[False, False, True])["symbol"].tolist(),
        s1p_set,
    )
    worst_es = compute_unweighted_ks_es(
        rk_2dp.sort_values(["stat_2dp", "in_s1p", "symbol"], ascending=[False, True, True])["symbol"].tolist(),
        s1p_set,
    )
    gna13_blk = int(vc_2dp.loc[0.56])
    assert gna13_blk == 28 and abs(worst_es - 0.327271) < 1e-5 and abs(best_es - 0.329225) < 1e-5
    print(f"[OK] 2-decimal ties: {n_tie_blocks:,} blocks ({n_tied_genes:,} genes); GNA13 block={gna13_blk}; PID_S1P_S1P2 ES=[{worst_es:+.6f}, {best_es:+.6f}]")

    # Verify library-wide flip counts and BH vs BY counts from sanitized table
    n_bh_sig = int((gsea_df["lixiviant_bh_status"] == "Significant (5% FDR)").sum())
    n_by_sig = int((gsea_df["lixiviant_by_status"] == "Significant (5% FDR)").sum())
    assert n_bh_sig == 59 and n_by_sig == 34, f"Unexpected BH/BY counts: {n_bh_sig}/{n_by_sig}"

    for col, label, expected_flips in [
        ("fgsea_simple_1k_pass_of_50", "fgseaSimple (1k)", 24),
        ("gseapy_1k_bh_pass_of_50", "GSEApy (1k, BH)", 18),
        ("fgsea_ml_1k_pass_of_50", "fgseaMultilevel (1k)", 11),
        ("fgsea_ml_10k_pass_of_50", "fgseaMultilevel (10k)", 7),
    ]:
        flips = int(((gsea_df[col] > 0) & (gsea_df[col] < 50)).sum())
        assert flips == expected_flips, f"{label} flips: {flips} != {expected_flips}"
        print(f"[OK] {label:24s}: {flips:2d} / 176 pathways flip across 50 seeds")

    # Verify shared-seed Monte Carlo correlation between disjoint same-size pathways in fgseaMultilevel (1k)
    spread = pd.read_csv(RES / "pid_50seed_boundary_spread.csv")
    ml1 = spread[spread["method"] == "fgseaMultilevel_1k"].pivot(index="pathway_id", columns="seed", values="pval")
    for a, b, expected_ov, min_r in [
        ("PID_IL3_PATHWAY", "PID_S1P_S1P2_PATHWAY", 0, 0.95),
        ("PID_FRA_PATHWAY", "PID_MAPK_TRK_PATHWAY", 0, 0.88),
        ("PID_AVB3_OPN_PATHWAY", "PID_CD40_PATHWAY", 7, 0.99),
    ]:
        ov = len(pid_sets[a] & pid_sets[b])
        r = float(np.corrcoef(ml1.loc[a].astype(float), ml1.loc[b].astype(float))[0, 1])
        assert ov == expected_ov and r >= min_r, f"Coupling check failed for {a} vs {b}: ov={ov}, r={r}"
        print(f"[OK] Shared-seed coupling: {a} ({len(pid_sets[a])}g) vs {b} ({len(pid_sets[b])}g) | shared={ov} genes | r_p={r:+.4f}")

    # Verify PID pairwise gene overlap rate
    names = sorted(pid_sets.keys())
    ov_pairs = sum(
        1
        for i in range(len(names))
        for j in range(i + 1, len(names))
        if pid_sets[names[i]] & pid_sets[names[j]]
    )
    tot_pairs = len(names) * (len(names) - 1) // 2
    assert ov_pairs == 9_325 and tot_pairs == 15_400
    print(f"[OK] PID pairwise gene overlap: {ov_pairs:,} / {tot_pairs:,} ({100*ov_pairs/tot_pairs:.1f}%) pairs share >=1 gene")

    # ------------------------------------------------------------------
    # 2. Verify Part B GO:CC (10..200) exact counts and child-elimination math
    # ------------------------------------------------------------------
    go_univ = set(s for s in (INP / "go_cc_universe.txt").read_text(encoding="utf-8").splitlines() if s)
    go_query = set(s for s in (INP / "go_cc_query_deg05.txt").read_text(encoding="utf-8").splitlines() if s)
    assert len(go_univ) == 12_326 and len(go_query) == 3_583

    go_terms_df = pd.read_csv(INP / "go_cc_10_200_terms.tsv", sep="\t")
    go_edges_df = pd.read_csv(INP / "go_cc_10_200_edges.tsv", sep="\t")
    assert len(go_terms_df) == 661 and len(go_edges_df) == 493
    tmap = {r["go_id"]: set(str(r["genes"]).split(",")) for _, r in go_terms_df.iterrows()}

    topgo_df = pd.read_csv(RES / "sanitized_topgo_comparison.csv").set_index("go_id")
    assert len(topgo_df) == 661
    n_sup = int((topgo_df["lixiviant_status"] == "Retained (5% DAG)").sum())
    n_cl = int((topgo_df["classic_bh"].astype(float) < 0.05).sum())
    n_e01 = int((topgo_df["elim_p"].astype(float) < 0.01).sum())
    n_ebh = int((topgo_df["elim_naive_bh"].astype(float) < 0.05).sum())
    n_w01 = int((topgo_df["weight01_p"].astype(float) < 0.01).sum())
    n_wbh = int((topgo_df["weight01_naive_bh"].astype(float) < 0.05).sum())
    assert (n_cl, n_e01, n_ebh, n_w01, n_wbh, n_sup) == (49, 35, 23, 36, 21, 10)
    # Verify GO:0140151 rescue (dropped by topGO elim/weight01, retained by Lixiviant)
    r_151 = topgo_df.loc["GO:0140151"]
    assert float(r_151["elim_p"]) > 0.05 and float(r_151["weight01_p"]) > 0.5 and r_151["lixiviant_status"] == "Retained (5% DAG)"
    print(f"[OK] GO:CC (M=661, 493 edges): classic+BH={n_cl}, elim<0.01={n_e01}, elim+BH={n_ebh}, w01<0.01={n_w01}, w01+BH={n_wbh}, Lixiviant={n_sup}")
    print(f"[OK] GO:0140151 rescue: classic p={float(r_151['classic_p']):.2e} -> elim p={float(r_151['elim_p']):.4f}, w01 p={float(r_151['weight01_p']):.2f} | Lixiviant={r_151['lixiviant_status']}")

    # Exact 3-tier hypergeometric child-elimination audit on basement membrane (GO:0005604)
    # Tier 1: GO:0140144 (74g, 38 DEGs)
    # Tier 2: GO:0140139 (82g, 45 DEGs) minus GO:0140144 -> 8g, 7 DEGs
    # Tier 3: GO:0005604 (119g, 67 DEGs) minus GO:0140139 -> 37g, 22 DEGs
    for parent, child, exp_cl, exp_el in [
        ("GO:0140139", "GO:0140144", 8.45e-7, 1.01e-3),
        ("GO:0005604", "GO:0140139", 4.38e-10, 1.01e-4),
    ]:
        p_set, c_set = tmap[parent], tmap[child]
        assert c_set.issubset(p_set), f"{child} is not a subset of {parent}"
        p_cl = float(hypergeom.sf(len(p_set & go_query) - 1, len(go_univ), len(go_query), len(p_set)))
        rem_t = p_set - c_set
        rem_u = go_univ - c_set
        rem_q = go_query - c_set
        p_cond = float(hypergeom.sf(len(rem_t & rem_q) - 1, len(rem_u), len(rem_q), len(rem_t)))
        assert abs(p_cl - exp_cl) / exp_cl < 0.02, f"{parent} classic p mismatch: {p_cl}"
        assert abs(p_cond - exp_el) / exp_el < 0.02, f"{parent} elim p mismatch: {p_cond}"
        print(
            f"[OK] {parent} minus {child}: {len(p_set)}g ({len(p_set&go_query)} DEGs, classic p={p_cl:.2e}) -> "
            f"{len(rem_t)}g ({len(rem_t&rem_q)} DEGs, elim p={p_cond:.2e}; {p_cond/p_cl:,.0f}x shift; "
            f"naive elim+BH={float(topgo_df.loc[parent, 'elim_naive_bh']):.4f}; Lixiviant={topgo_df.loc[parent, 'lixiviant_status']})"
        )

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
