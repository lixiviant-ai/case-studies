#!/usr/bin/env python3
"""Standalone 10-second verification of shared-trunk bulk VAF + copy-number aliasing.

Pure Python 3 standard library only (zero external packages, zero proprietary code).
Every scenario enforces a shared clonal trunk (M_trunk >= 1 in 100% of tumor clones)
and uses the actual observed copy-number profiles of HGSOC patient p2 (Zenodo 15065504)
and longitudinal pediatric B-ALL patient SJBALL022611 (morrislab/orchard).

Verifies directly through the textbook bulk mixing equations:
    mean_CN(s, g) = 2 * (1 - rho_s) + sum_c w_{s,c} * C_{c,g}
    BAF(s, g)     = [1 * (1 - rho_s) + sum_c w_{s,c} * A_{c,g}] / mean_CN(s, g)
    VAF(s, m)     = [sum_c w_{s,c} * M_{c,m}] / mean_CN(s, seg(m))
"""
from fractions import Fraction
import sys


def bulk_readouts(W, C, M, seg_of_snv, HA=None):
    n_s, n_c, n_seg, n_snv = len(W), len(C), len(C[0]), len(M[0])
    mc_out, vaf_out, baf_out = [], [], []
    for s in range(n_s):
        rho = sum(W[s])
        assert 0 < rho <= 1, f"Invalid purity {rho}"
        mc_row, baf_row = [], []
        for g in range(n_seg):
            mc = Fraction(2, 1) * (1 - rho) + sum(W[s][c] * C[c][g] for c in range(n_c))
            mc_row.append(mc)
            if HA is not None:
                ha = Fraction(1, 1) * (1 - rho) + sum(W[s][c] * HA[c][g] for c in range(n_c))
                baf_row.append(ha / mc)
        vaf_row = [
            sum(W[s][c] * M[c][m] for c in range(n_c)) / mc_row[seg_of_snv[m]]
            for m in range(n_snv)
        ]
        mc_out.append(mc_row)
        vaf_out.append(vaf_row)
        if HA is not None:
            baf_out.append(baf_row)
    return mc_out, vaf_out, baf_out if HA is not None else None


def assert_shared_trunk(M, trunk_idx=0):
    assert all(row[trunk_idx] >= 1 for row in M), f"Shared clonal trunk violated: {M}"


def check_pair(title, samples, loci, seg_of_snv, sc1, sc2):
    assert_shared_trunk(sc1["M"], 0)
    assert_shared_trunk(sc2["M"], 0)
    print(f"\n=== {title} ===")
    print(f"  Scenario 1 (shared trunk M_trunk>=1): {sc1['label']}")
    print(f"  Scenario 2 (shared trunk M_trunk>=1): {sc2['label']}")
    mc1, vaf1, baf1 = bulk_readouts(sc1["W"], sc1["C"], sc1["M"], seg_of_snv, sc1.get("HA"))
    mc2, vaf2, baf2 = bulk_readouts(sc2["W"], sc2["C"], sc2["M"], seg_of_snv, sc2.get("HA"))

    max_delta = Fraction(0, 1)
    n_ch = 0
    print(f"  {'Sample':<20s} {'Locus':<12s} {'Channel':<8s} {'Scenario 1':>12s} {'Scenario 2':>12s} {'|Delta|':>10s}")
    for si, sname in enumerate(samples):
        for gi, lname in enumerate(loci):
            d_mc = abs(mc1[si][gi] - mc2[si][gi])
            max_delta = max(max_delta, d_mc)
            n_ch += 1
            print(f"  {sname:<20s} {lname:<12s} {'mean_CN':<8s} {float(mc1[si][gi]):12.6f} {float(mc2[si][gi]):12.6f} {float(d_mc):10.6f}")
            if baf1 is not None:
                d_baf = abs(baf1[si][gi] - baf2[si][gi])
                max_delta = max(max_delta, d_baf)
                n_ch += 1
                print(f"  {sname:<20s} {lname:<12s} {'BAF':<8s} {float(baf1[si][gi]):12.6f} {float(baf2[si][gi]):12.6f} {float(d_baf):10.6f}")
            d_vaf = abs(vaf1[si][gi] - vaf2[si][gi])
            max_delta = max(max_delta, d_vaf)
            n_ch += 1
            print(f"  {sname:<20s} {lname:<12s} {'VAF':<8s} {float(vaf1[si][gi]):12.6f} {float(vaf2[si][gi]):12.6f} {float(d_vaf):10.6f}")

    p1 = [float(sum(r)) for r in sc1["W"]]
    p2 = [float(sum(r)) for r in sc2["W"]]
    print(f"  Purity vector: Scenario 1 = {[round(x, 4) for x in p1]} | Scenario 2 = {[round(x, 4) for x in p2]}")
    print(f"  Max |Delta| across all {n_ch} bulk channels = {float(max_delta):.6f}")
    assert max_delta == 0, f"Mismatch detected: {max_delta}"


def main():
    # Check 1: HGSOC p2 (omentum_site_1, right_ovary_site_1, right_ovary_site_2)
    # Actual observed CNs: FLG=(3,1)=4, ESRRG=(3,1)=4, GLIS3=(3,2)=5 in Trunk/C & (3,3)=6 in E.
    # All 3 tumor clones share trunk FLG (M_FLG=1) and all 3 mutations sit on 3-copy Haplotype A.
    # Linear (FLG -> ESRRG -> GLIS3; ESRRG in 90.9% of ro1 tumor) vs.
    # Branching (FLG -> {ESRRG, GLIS3}; ESRRG in 45.5% of ro1 tumor) match all 27 bulk channels!
    check_pair(
        "Check 1: HGSOC p2 3-Site Shared-Trunk — Linear vs. Branching (Total CN + BAF + VAF + Haplotype A)",
        samples=["omentum_site_1", "right_ovary_site_1", "right_ovary_site_2"],
        loci=["FLG (A)", "ESRRG (C)", "GLIS3 (E)"],
        seg_of_snv=[0, 1, 2],
        sc1={
            "label": "Linear FLG -> ESRRG -> GLIS3 | ESRRG M=1 | ESRRG ro1 share = 90.9% (dominant)",
            "W": [
                [Fraction(1, 5), Fraction(0, 1), Fraction(0, 1)],
                [Fraction(5, 100), Fraction(27, 100), Fraction(23, 100)],
                [Fraction(16, 100), Fraction(27, 100), Fraction(3, 100)],
            ],
            "C": [[4, 4, 5], [4, 4, 5], [4, 4, 6]],
            "HA": [[3, 3, 3], [3, 3, 3], [3, 3, 3]],
            "M": [[1, 0, 0], [1, 1, 0], [1, 1, 2]],
        },
        sc2={
            "label": "Branching FLG -> {ESRRG, GLIS3} | ESRRG M=2 on 3-copy Hap A | ESRRG ro1 share = 45.5% (minority)",
            "W": [
                [Fraction(1, 5), Fraction(0, 1), Fraction(0, 1)],
                [Fraction(7, 100), Fraction(25, 100), Fraction(23, 100)],
                [Fraction(28, 100), Fraction(15, 100), Fraction(3, 100)],
            ],
            "C": [[4, 4, 5], [4, 4, 5], [4, 4, 6]],
            "HA": [[3, 3, 3], [3, 3, 3], [3, 3, 3]],
            "M": [[1, 0, 0], [1, 2, 0], [1, 0, 2]],
        },
    )

    # Check 2: Longitudinal Pediatric B-ALL SJBALL022611 (D -> R1 -> R2) WITH Allele-Specific BAF (1,1)
    # Shared-trunk heterozygous diploid Linear (cl1 -> cl5 -> cl6, PDX truth) vs. Branching (cl1 -> {cl5, cl6}).
    check_pair(
        "Check 2: Longitudinal B-ALL SJBALL022611 (D -> R1 -> R2) — Shared-Trunk Heterozygous (1,1) Linear vs. Branching",
        samples=["Diagnosis (D)", "Relapse_1 (R1)", "Relapse_2 (R2)"],
        loci=["cl1_trunk", "cl5_chr2", "cl6_chr22"],
        seg_of_snv=[0, 1, 2],
        sc1={
            "label": "Linear cl1 -> cl5 -> cl6 (PDX Ground Truth) | CN=(1,1) | purity 96% -> 97% -> 97%",
            "W": [
                [Fraction(96, 100), Fraction(0, 100), Fraction(0, 100)],
                [Fraction(52, 100), Fraction(14, 100), Fraction(31, 100)],
                [Fraction(59, 100), Fraction(14, 100), Fraction(24, 100)],
            ],
            "C": [[2, 2, 2], [2, 2, 2], [2, 2, 2]],
            "HA": [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
            "M": [[1, 0, 0], [1, 1, 0], [1, 1, 1]],
        },
        sc2={
            "label": "Parallel Branching cl1 -> {cl5, cl6} | CN=(1,1) | purity 96% -> 97% -> 97%",
            "W": [
                [Fraction(96, 100), Fraction(0, 100), Fraction(0, 100)],
                [Fraction(21, 100), Fraction(45, 100), Fraction(31, 100)],
                [Fraction(35, 100), Fraction(38, 100), Fraction(24, 100)],
            ],
            "C": [[2, 2, 2], [2, 2, 2], [2, 2, 2]],
            "HA": [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
            "M": [[1, 0, 0], [1, 1, 0], [1, 0, 1]],
        },
    )

    # Check 3: Longitudinal Pediatric B-ALL SJBALL022611 (D -> R1 -> R2) WITHOUT BAF (total CN=2)
    # Shared-trunk opposing longitudinal purity trajectories via heterozygous (1,1) vs. copy-neutral LOH (2,0):
    # -46% purity collapse (D 96% -> R1 52% -> R2 59%) vs. +48% purity surge (D 48% -> R1 71% -> R2 67.5%)!
    check_pair(
        "Check 3: Longitudinal B-ALL SJBALL022611 (D -> R1 -> R2) — Shared-Trunk Purity Drop (-46%) vs. Surge (+48%) Without BAF",
        samples=["Diagnosis (D)", "Relapse_1 (R1)", "Relapse_2 (R2)"],
        loci=["cl1_trunk", "cl5_chr2", "cl6_chr22"],
        seg_of_snv=[0, 1, 2],
        sc1={
            "label": "Relapse cnLOH CN=(2,0) at cl1 | Purity drops 46% (96.0% -> 52.0%, ratio 0.54x), rebounds +13% to 59.0%",
            "W": [
                [Fraction(96, 100), Fraction(0, 100), Fraction(0, 100)],
                [Fraction(7, 100), Fraction(14, 100), Fraction(31, 100)],
                [Fraction(21, 100), Fraction(14, 100), Fraction(24, 100)],
            ],
            "C": [[2, 2, 2], [2, 2, 2], [2, 2, 2]],
            "M": [[1, 0, 0], [2, 1, 0], [2, 1, 1]],
        },
        sc2={
            "label": "Diagnosis cnLOH CN=(2,0) at cl1 | Purity surges 48% (48.0% -> 71.0%, ratio 1.48x), dips -5% to 67.5%",
            "W": [
                [Fraction(48, 100), Fraction(0, 100), Fraction(0, 100)],
                [Fraction(26, 100), Fraction(14, 100), Fraction(31, 100)],
                [Fraction(295, 1000), Fraction(14, 100), Fraction(24, 100)],
            ],
            "C": [[2, 2, 2], [2, 2, 2], [2, 2, 2]],
            "M": [[2, 0, 0], [1, 1, 0], [1, 1, 1]],
        },
    )

    print("\nALL THREE SHARED-TRUNK BULK ALIAS CHECKS PASSED (Max |Delta| = 0.000000 across all 72 channels).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
