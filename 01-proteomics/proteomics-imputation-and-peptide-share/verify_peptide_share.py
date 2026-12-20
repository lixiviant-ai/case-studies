#!/usr/bin/env python3
"""
Standalone zero-dependency verifier for shared-peptide protein-share bounds
and finite-sample imputation-free detectability checks (< 1 s, Python stdlib only).

Uses verbatim public peptide intensities from HYE124 Sample A1
(PRIDE PXD028735 / Zenodo 24418695, MaxQuant Q-Exactive DDA peptides.txt)
for three connected peptide-protein components plus a compatible control:

  1. Human paralog pair: STAT5A (P42229) vs. STAT5B (P51692)
     32 detected peptides in Sample A1 (9 STAT5A-unique, 5 STAT5B-unique, 18 shared)
     Declared peptide-response bounds: r_p in [1/5, 5] (25x spread) — MaxQuant razor
     shares (89.50% / 10.50%) breach the feasible intervals [30.85%, 72.11%] and
     [27.89%, 69.15%].
     Compatible control: under [1/10, 10] (100x spread), MaxQuant's 89.50% lies
     inside the wider feasible interval [7.71%, 91.18%].

  2. Cross-species ortholog chimera: CSK21_YEAST (P15790, 2:1 spike-in) vs.
     CSK21_HUMAN (P68400, 1:1) + CSK23_HUMAN (Q8NEV1, 1:1)
     11 detected peptides in Sample A1 (1 yeast-unique, 1 human-unique,
     8 human-shared, 1 pan-shared)
     Declared response bounds: [1/3, 3] (9x) and [1/5, 5] (25x) — MaxQuant's 3.80%
     lies strictly below both lower bounds (16.29% and 5.86%).

  3. Cross-species ortholog chimera: RAN_HUMAN (P62826, 1:1) + GSP1_YEAST (P32835, 2:1)
     + GSP2_YEAST (P32836, 2:1)
     12 detected peptides in Sample A1 (3 RAN-unique, 1 GSP1-unique, 1 GSP2-unique,
     7 pan-shared)
     Declared response bounds: [1/10, 10] (100x spread) — MaxQuant razor shares
     (98.52% RAN_HUMAN, 1.15% GSP1_YEAST) breach the feasible intervals
     [30.50%, 97.09%] and [2.26%, 68.85%] even at 100x response spread.

  4. Finite-sample MNAR abstention check (Foll et al., 2018; 13 metast vs. 6 RDEB):
     Independently verifies why a 12/13 vs. 0/6 detection contrast (TIMP3, observed
     log2 mean 24.4 within [17, 37]) cannot rule out equal latent means at alpha = 0.05
     distribution-free on 6 RDEB donors (0.63^6 = 0.0625 > 0.05).

Standard library only; requires no Lixiviant account or external packages.
"""
from __future__ import annotations

# Verbatim HYE124 Sample A1 peptide intensities (Intensity LFQ_Orbitrap_DDA_Condition_A_Sample_Alpha_01)
# Columns: (sequence, member_proteins, maxquant_leading_razor_protein, intensity_A1)
STAT5_PEPTIDES = [
    ("AEHQVGEDGFLLK", ("STAT5A", "STAT5B"), "STAT5A", 81056000.0),
    ("AGWIQAQQLQGDALR", ("STAT5A",), "STAT5A", 36160000.0),
    ("ATIISEQQAK", ("STAT5A", "STAT5B"), "STAT5A", 77320000.0),
    ("ATQLLEGLVQELQK", ("STAT5B",), "STAT5B", 34976000.0),
    ("AVDGYVKPQIK", ("STAT5A", "STAT5B"), "STAT5A", 89051000.0),
    ("EAQTLQQYR", ("STAT5A", "STAT5B"), "STAT5A", 37053000.0),
    ("ENLVFLAQK", ("STAT5A", "STAT5B"), "STAT5A", 44712000.0),
    ("FSDSEIGGITIAWK", ("STAT5A", "STAT5B"), "STAT5A", 8003600.0),
    ("HILYNEQR", ("STAT5A", "STAT5B"), "STAT5A", 7210600.0),
    ("HLQINQTFEELR", ("STAT5A", "STAT5B"), "STAT5A", 43495000.0),
    ("HVEELLR", ("STAT5A",), "STAT5A", 23419000.0),
    ("HYLAQWIESQPWDAIDLDNPQDR", ("STAT5A",), "STAT5A", 3616600.0),
    ("IQAQFGPLAQLSPQER", ("STAT5B",), "STAT5B", 9142100.0),
    ("LAEIIWQNR", ("STAT5A", "STAT5B"), "STAT5A", 47326000.0),
    ("LFNNSSSHLEDYSGLSVSWSQFNR", ("STAT5A", "STAT5B"), "STAT5A", 13479000.0),
    ("LGDLNYLIYVFPDRPK", ("STAT5B",), "STAT5B", 31184000.0),
    ("LGDLSYLIYVFPDRPK", ("STAT5A",), "STAT5A", 30408000.0),
    ("LNVHMNPPQVK", ("STAT5A", "STAT5B"), "STAT5A", 40935000.0),
    ("LQQTQEYFIIQYQESLR", ("STAT5A", "STAT5B"), "STAT5A", 15648000.0),
    ("LVTQDTENELK", ("STAT5A", "STAT5B"), "STAT5A", 52514000.0),
    ("LVTQDTENELKK", ("STAT5A", "STAT5B"), "STAT5A", 11658000.0),
    ("NECSGEILNNCCVMEYHQATGTLSAHFR", ("STAT5A",), "STAT5A", 11331000.0),
    ("NLWNLKPFTTR", ("STAT5A",), "STAT5A", 9679100.0),
    ("PMDSQWIPHAQS", ("STAT5B",), "STAT5B", 9950300.0),
    ("QMQVLYGQHFPIEVR", ("STAT5A",), "STAT5A", 22815000.0),
    ("QQAHDLLINKPDGTFLLR", ("STAT5A", "STAT5B"), "STAT5A", 52694000.0),
    ("QQTIILDDELIQWK", ("STAT5A", "STAT5B"), "STAT5A", 10757000.0),
    ("QVSLEAWLQR", ("STAT5A", "STAT5B"), "STAT5A", 25568000.0),
    ("RPMDSLDSR", ("STAT5A",), "STAT5A", 10792000.0),
    ("VLWPQLCEALNMK", ("STAT5A", "STAT5B"), "STAT5A", 28796000.0),
    ("YYTPVLAK", ("STAT5A",), "STAT5A", 55604000.0),
    ("YYTPVPCESATAK", ("STAT5B",), "STAT5B", 19249000.0),
]

CSK21_PEPTIDES = [
    ("ALDYCHSMGIMHR", ("CSK21_HUMAN", "CSK23_HUMAN", "CSK21_YEAST"), "CSK21_HUMAN", 7867100.0),
    ("FVHSENQHLVSPEALDFLDK", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 39105000.0),
    ("GGPNIITLADIVK", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 21012000.0),
    ("GGPNIITLADIVKDPVSR", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 36123000.0),
    ("GPELLVDYR", ("CSK21_YEAST",), "CSK21_YEAST", 11532000.0),
    ("LIDWGLAEFYHPGQEYNVR", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 27195000.0),
    ("QLYQTLTDYDIR", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 28499000.0),
    ("TPALVFEHVNNTDFK", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 50746000.0),
    ("VLGTEDLYDYIDK", ("CSK21_HUMAN",), "CSK21_HUMAN", 51248000.0),
    ("VYTDVNTHRPR", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 16411000.0),
    ("YSEVFEAINITNNEK", ("CSK21_HUMAN", "CSK23_HUMAN"), "CSK21_HUMAN", 13369000.0),
]

RAN_PEPTIDES = [
    ("AAQGEPQVQFK", ("RAN_HUMAN",), "RAN_HUMAN", 653920000.0),
    ("FNVWDTAGQEK", ("RAN_HUMAN",), "RAN_HUMAN", 520370000.0),
    ("HLTGEFEK", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 863020000.0),
    ("LVLVGDGGTGK", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 1224200000.0),
    ("NLQYYDISAK", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 681780000.0),
    ("NVPNWHR", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 132230000.0),
    ("PFLWLAR", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 485320000.0),
    ("RHLTGEFEK", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 37348000.0),
    ("SAPAANGEVPTFK", ("GSP1_YEAST",), "GSP1_YEAST", 84432000.0),
    ("SAPAQNNAEVPTFK", ("GSP2_YEAST",), "GSP2_YEAST", 24258000.0),
    ("VCENIPIVLCGNK", ("GSP1_YEAST", "GSP2_YEAST", "RAN_HUMAN"), "RAN_HUMAN", 1492700000.0),
    ("YVATLGVEVHPLVFHTNR", ("RAN_HUMAN",), "RAN_HUMAN", 1139100000.0),
]


def verify_feasible_assignment(
    peptides: list[tuple[str, tuple[str, ...], str, float]],
    x: dict[str, float],
    g_min: float,
    g_max: float,
    tol: float = 1e-9,
) -> tuple[float, float, float]:
    """Verify non-negative abundances x reproduce every peptide y_p within gain bounds [g_min, g_max]."""
    assert all(v >= -tol for v in x.values()), f"Negative abundance in assignment: {x}"
    max_rel_err = 0.0
    r_lo, r_hi = float("inf"), 0.0
    for seq, members, _, y in peptides:
        denom = sum(x[p] for p in members)
        assert denom > 0.0, f"Zero predicted sum for peptide {seq}"
        r_p = y / denom
        assert g_min - tol <= r_p <= g_max + tol, (
            f"Peptide {seq} violates gain bounds [{g_min}, {g_max}]: r_p={r_p:.6f}"
        )
        rel_err = abs(r_p * denom - y) / y
        max_rel_err = max(max_rel_err, rel_err)
        r_lo = min(r_lo, r_p)
        r_hi = max(r_hi, r_p)
    return max_rel_err, r_lo, r_hi


def check_stat5(g_max: float, expect_outside: bool) -> None:
    g_min = 1.0 / g_max
    tot_y = sum(y for _, _, _, y in STAT5_PEPTIDES)
    mq_a = sum(y for _, _, lz, y in STAT5_PEPTIDES if lz == "STAT5A") / tot_y
    mq_b = sum(y for _, _, lz, y in STAT5_PEPTIDES if lz == "STAT5B") / tot_y

    a_lo = max(y / g_max for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5A",))
    a_hi = min(y / g_min for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5A",))
    b_lo = max(y / g_max for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5B",))
    b_hi = min(y / g_min for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5B",))
    s_lo = max(y / g_max for _, m, _, y in STAT5_PEPTIDES if len(m) == 2)
    s_hi = min(y / g_min for _, m, _, y in STAT5_PEPTIDES if len(m) == 2)

    # Endpoint assignment for minimum STAT5A share
    x_a_min = max(a_lo, s_lo - b_hi)
    x_b_for_min_a = min(b_hi, s_hi - x_a_min)
    assign_min = {"STAT5A": x_a_min, "STAT5B": x_b_for_min_a}
    err_min, r1_lo, r1_hi = verify_feasible_assignment(STAT5_PEPTIDES, assign_min, g_min, g_max)
    share_a_min = assign_min["STAT5A"] / (assign_min["STAT5A"] + assign_min["STAT5B"])

    # Endpoint assignment for maximum STAT5A share
    x_a_max = min(a_hi, s_hi - b_lo)
    x_b_for_max_a = max(b_lo, s_lo - x_a_max)
    assign_max = {"STAT5A": x_a_max, "STAT5B": x_b_for_max_a}
    err_max, r2_lo, r2_hi = verify_feasible_assignment(STAT5_PEPTIDES, assign_max, g_min, g_max)
    share_a_max = assign_max["STAT5A"] / (assign_max["STAT5A"] + assign_max["STAT5B"])

    tag = "Positive Audit" if expect_outside else "Compatible Control"
    print(f"=== Case 1 ({tag}): STAT5A / STAT5B (Sample A1, r_p in [1/{int(g_max)}, {int(g_max)}]) ===")
    print(f"  MaxQuant razor shares : STAT5A = {100*mq_a:.2f}%  |  STAT5B = {100*mq_b:.2f}%")
    print(
        f"  Feasible share bounds : STAT5A in [{100*share_a_min:.2f}%, {100*share_a_max:.2f}%]  "
        f"|  STAT5B in [{100*(1-share_a_max):.2f}%, {100*(1-share_a_min):.2f}%]"
    )
    print(
        f"  Lower-endpoint model  : x_A={assign_min['STAT5A']:,.0f}, x_B={assign_min['STAT5B']:,.0f} "
        f"(r_p in [{r1_lo:.4f}, {r1_hi:.4f}], max rel err={err_min:.2e})"
    )
    print(
        f"  Upper-endpoint model  : x_A={assign_max['STAT5A']:,.0f}, x_B={assign_max['STAT5B']:,.0f} "
        f"(r_p in [{r2_lo:.4f}, {r2_hi:.4f}], max rel err={err_max:.2e})"
    )
    if expect_outside:
        assert mq_a > share_a_max and mq_b < (1.0 - share_a_max)
        print(
            f"  VERDICT               : MaxQuant razor shares strictly OUTSIDE feasible bounds "
            f"(STAT5A excess = +{100*(mq_a - share_a_max):.2f} pp).\n"
        )
    else:
        assert share_a_min <= mq_a <= share_a_max
        print(
            f"  VERDICT               : Compatible control confirmed — under {int(g_max*g_max)}x spread "
            f"MaxQuant ({100*mq_a:.2f}%) lies inside [{100*share_a_min:.2f}%, {100*share_a_max:.2f}%].\n"
        )


def check_csk21(g_max: float) -> None:
    g_min = 1.0 / g_max
    tot_y = sum(y for _, _, _, y in CSK21_PEPTIDES)
    mq_yeast = sum(y for _, _, lz, y in CSK21_PEPTIDES if lz == "CSK21_YEAST") / tot_y

    y_lo = max(y / g_max for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_YEAST",))
    y_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_YEAST",))
    h1_lo = max(y / g_max for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN",))
    h1_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN",))
    h_lo = max(h1_lo, max(y / g_max for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN", "CSK23_HUMAN")))
    h_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN", "CSK23_HUMAN"))
    s_lo = max(y / g_max for _, m, _, y in CSK21_PEPTIDES if len(m) == 3)
    s_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if len(m) == 3)

    x_y_min = max(y_lo, s_lo - h_hi)
    x_h_max = min(h_hi, s_hi - x_y_min)
    x_h1_min = min(h1_hi, x_h_max)
    assign_min = {"CSK21_YEAST": x_y_min, "CSK21_HUMAN": x_h1_min, "CSK23_HUMAN": max(0.0, x_h_max - x_h1_min)}
    err_min, r1_lo, r1_hi = verify_feasible_assignment(CSK21_PEPTIDES, assign_min, g_min, g_max)
    share_y_min = assign_min["CSK21_YEAST"] / sum(assign_min.values())

    x_h_min = h_lo
    x_y_max = min(y_hi, s_hi - x_h_min)
    x_h1_for_max = min(h1_hi, x_h_min)
    assign_max = {"CSK21_YEAST": x_y_max, "CSK21_HUMAN": x_h1_for_max, "CSK23_HUMAN": max(0.0, x_h_min - x_h1_for_max)}
    err_max, r2_lo, r2_hi = verify_feasible_assignment(CSK21_PEPTIDES, assign_max, g_min, g_max)
    share_y_max = assign_max["CSK21_YEAST"] / sum(assign_max.values())

    print(f"=== Case 2: CSK21_YEAST + CSK21/23_HUMAN (Sample A1, r_p in [1/{int(g_max)}, {int(g_max)}]) ===")
    print(f"  MaxQuant razor share  : CSK21_YEAST = {100*mq_yeast:.2f}%")
    print(f"  Feasible share bounds : CSK21_YEAST in [{100*share_y_min:.2f}%, {100*share_y_max:.2f}%]")
    print(
        f"  Lower-endpoint model  : x_Y={assign_min['CSK21_YEAST']:,.0f}, x_H1={assign_min['CSK21_HUMAN']:,.0f}, "
        f"x_H3={assign_min['CSK23_HUMAN']:,.0f} (r_p in [{r1_lo:.4f}, {r1_hi:.4f}], max rel err={err_min:.2e})"
    )
    print(
        f"  Upper-endpoint model  : x_Y={assign_max['CSK21_YEAST']:,.0f}, x_H1={assign_max['CSK21_HUMAN']:,.0f}, "
        f"x_H3={assign_max['CSK23_HUMAN']:,.0f} (r_p in [{r2_lo:.4f}, {r2_hi:.4f}], max rel err={err_max:.2e})"
    )
    assert mq_yeast < share_y_min
    print(
        f"  VERDICT               : MaxQuant razor share ({100*mq_yeast:.2f}%) strictly BELOW lower bound "
        f"({100*share_y_min:.2f}%, deficit = -{100*(share_y_min - mq_yeast):.2f} pp).\n"
    )


def check_ran_gsp(g_max: float = 10.0) -> None:
    g_min = 1.0 / g_max
    tot_y = sum(y for _, _, _, y in RAN_PEPTIDES)
    mq_ran = sum(y for _, _, lz, y in RAN_PEPTIDES if lz == "RAN_HUMAN") / tot_y
    mq_gsp1 = sum(y for _, _, lz, y in RAN_PEPTIDES if lz == "GSP1_YEAST") / tot_y

    r_lo = max(y / g_max for _, m, _, y in RAN_PEPTIDES if m == ("RAN_HUMAN",))
    r_hi = min(y / g_min for _, m, _, y in RAN_PEPTIDES if m == ("RAN_HUMAN",))
    g1_lo = max(y / g_max for _, m, _, y in RAN_PEPTIDES if m == ("GSP1_YEAST",))
    g1_hi = min(y / g_min for _, m, _, y in RAN_PEPTIDES if m == ("GSP1_YEAST",))
    g2_lo = max(y / g_max for _, m, _, y in RAN_PEPTIDES if m == ("GSP2_YEAST",))
    g2_hi = min(y / g_min for _, m, _, y in RAN_PEPTIDES if m == ("GSP2_YEAST",))
    s_lo = max(y / g_max for _, m, _, y in RAN_PEPTIDES if len(m) == 3)
    s_hi = min(y / g_min for _, m, _, y in RAN_PEPTIDES if len(m) == 3)

    # Minimum GSP1_YEAST share (also reaches maximum RAN_HUMAN share when GSP2 at g2_lo)
    x_g1_min = g1_lo
    x_g2_min = g2_lo
    x_ran_max = min(r_hi, s_hi - x_g1_min - x_g2_min)
    assign_ran_max = {"RAN_HUMAN": x_ran_max, "GSP1_YEAST": x_g1_min, "GSP2_YEAST": x_g2_min}
    err_1, r1_lo, r1_hi = verify_feasible_assignment(RAN_PEPTIDES, assign_ran_max, g_min, g_max)
    share_ran_max = assign_ran_max["RAN_HUMAN"] / sum(assign_ran_max.values())
    share_gsp1_min = assign_ran_max["GSP1_YEAST"] / sum(assign_ran_max.values())

    # Minimum RAN_HUMAN share (reaches maximum GSP1_YEAST share when GSP2 at g2_lo)
    x_ran_min = r_lo
    x_g1_max = min(g1_hi, s_hi - x_ran_min - g2_lo)
    assign_ran_min = {"RAN_HUMAN": x_ran_min, "GSP1_YEAST": x_g1_max, "GSP2_YEAST": g2_lo}
    err_2, r2_lo, r2_hi = verify_feasible_assignment(RAN_PEPTIDES, assign_ran_min, g_min, g_max)
    share_ran_min = assign_ran_min["RAN_HUMAN"] / sum(assign_ran_min.values())
    share_gsp1_max = assign_ran_min["GSP1_YEAST"] / sum(assign_ran_min.values())

    print(f"=== Case 3: RAN_HUMAN + GSP1/GSP2_YEAST (Sample A1, r_p in [1/{int(g_max)}, {int(g_max)}] = 100x spread) ===")
    print(f"  MaxQuant razor shares : RAN_HUMAN = {100*mq_ran:.2f}%  |  GSP1_YEAST = {100*mq_gsp1:.2f}%")
    print(
        f"  Feasible share bounds : RAN_HUMAN in [{100*share_ran_min:.2f}%, {100*share_ran_max:.2f}%]  "
        f"|  GSP1_YEAST in [{100*share_gsp1_min:.2f}%, {100*share_gsp1_max:.2f}%]"
    )
    print(
        f"  Max-RAN / Min-GSP1    : x_R={assign_ran_max['RAN_HUMAN']:,.0f}, x_G1={assign_ran_max['GSP1_YEAST']:,.0f}, "
        f"x_G2={assign_ran_max['GSP2_YEAST']:,.0f} (r_p in [{r1_lo:.4f}, {r1_hi:.4f}], max rel err={err_1:.2e})"
    )
    print(
        f"  Min-RAN / Max-GSP1    : x_R={assign_ran_min['RAN_HUMAN']:,.0f}, x_G1={assign_ran_min['GSP1_YEAST']:,.0f}, "
        f"x_G2={assign_ran_min['GSP2_YEAST']:,.0f} (r_p in [{r2_lo:.4f}, {r2_hi:.4f}], max rel err={err_2:.2e})"
    )
    assert mq_ran > share_ran_max and mq_gsp1 < share_gsp1_min
    print(
        f"  VERDICT               : BOTH MaxQuant razor shares strictly OUTSIDE 100x feasible bounds "
        f"(RAN excess = +{100*(mq_ran - share_ran_max):.2f} pp; GSP1 deficit = -{100*(share_gsp1_min - mq_gsp1):.2f} pp).\n"
    )


def check_mnar_finite_sample_bound() -> None:
    # Distribution-free counter-world check for TIMP3 (12/13 metast vs 0/6 RDEB, support [17, 37])
    lo, hi = 17.0, 37.0
    obs_mean = 24.4
    p_upper = (obs_mean - lo) / (hi - lo)  # 0.37 mass at upper edge 37 matches mean 24.4
    prob_miss_6 = (1.0 - p_upper) ** 6
    print("=== Case 4: Distribution-Free MNAR Finite-Sample Bound (Foll et al., 2018; TIMP3 12/13 vs 0/6) ===")
    print(f"  Required upper-edge mass on [{lo:.0f}, {hi:.0f}] for mean {obs_mean:.1f}: p = {p_upper:.2f}")
    print(f"  Probability 6 independent donors all miss upper edge: (1 - {p_upper:.2f})^6 = {prob_miss_6:.4f} > 0.05")
    assert prob_miss_6 > 0.05
    print("  VERDICT               : Honest abstention on 6 RDEB donors confirmed algebraically.\n")


def main() -> None:
    check_stat5(g_max=5.0, expect_outside=True)
    check_stat5(g_max=10.0, expect_outside=False)
    check_csk21(g_max=3.0)
    check_csk21(g_max=5.0)
    check_ran_gsp(g_max=10.0)
    check_mnar_finite_sample_bound()
    print("ALL SHARED-PEPTIDE AND FINITE-SAMPLE BOUNDS CHECKS PASSED.")


if __name__ == "__main__":
    main()
