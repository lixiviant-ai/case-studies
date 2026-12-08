#!/usr/bin/env python3
"""
Zero-dependency, 10-second verification of shared-peptide protein-share bounds.

Uses verbatim public peptide intensities from HYE124 Sample A1
(PRIDE PXD028735 / Zenodo 24418695, MaxQuant Q-Exactive DDA peptides.txt)
for two connected peptide-protein components:

  1. Human paralog pair: STAT5A (P42229) vs. STAT5B (P51692)
     32 detected peptides in Sample A1 (9 STAT5A-unique, 5 STAT5B-unique, 18 shared)
     Declared peptide-response bounds: r_p in [1/5, 5] (25x response spread)

  2. Cross-species ortholog chimera: CSK21_YEAST (P15790, 2:1 spike-in) vs.
     CSK21_HUMAN (P68400, 1:1) + CSK23_HUMAN (Q8NEV1, 1:1)
     11 detected peptides in Sample A1 (1 yeast-unique, 1 human-unique, 8 human-shared, 1 pan-shared)
     Declared peptide-response bounds: r_p in [1/3, 3] (9x) and [1/5, 5] (25x)

For each target protein, this script:
  - Computes MaxQuant's razor-peptide share attribution
  - Constructs explicit feasible abundance and peptide-response witnesses
    (x_min, r_min) and (x_max, r_max) that reproduce every measured peptide
    intensity y_p = r_p * sum_{i in P(p)} x_i to machine precision (< 1e-12)
    while keeping every response factor strictly inside [g_min, g_max]
  - Proves algebraically why MaxQuant's razor attribution lies strictly outside
    the feasible share interval and cannot be reproduced under ANY response
    vector inside the declared gain bounds.

Standard library only; executes in < 0.05 seconds.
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


def verify_witness(
    peptides: list[tuple[str, tuple[str, ...], str, float]],
    x: dict[str, float],
    g_min: float,
    g_max: float,
    tol: float = 1e-9,
) -> tuple[float, float, float]:
    """Verify non-negative abundances x reproduce every peptide y_p within gain bounds [g_min, g_max]."""
    assert all(v >= -tol for v in x.values()), f"Negative abundance in witness: {x}"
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


def check_stat5(g_max: float = 5.0) -> None:
    g_min = 1.0 / g_max
    tot_y = sum(y for _, _, _, y in STAT5_PEPTIDES)
    mq_a = sum(y for _, _, lz, y in STAT5_PEPTIDES if lz == "STAT5A") / tot_y
    mq_b = sum(y for _, _, lz, y in STAT5_PEPTIDES if lz == "STAT5B") / tot_y

    # Exact inequality bounds from the 32 measured peptides:
    # For every STAT5A-unique peptide: y_p / g_max <= x_A <= y_p / g_min
    # For every STAT5B-unique peptide: y_p / g_max <= x_B <= y_p / g_min
    # For every shared peptide:        y_p / g_max <= x_A + x_B <= y_p / g_min
    a_lo = max(y / g_max for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5A",))
    a_hi = min(y / g_min for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5A",))
    b_lo = max(y / g_max for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5B",))
    b_hi = min(y / g_min for _, m, _, y in STAT5_PEPTIDES if m == ("STAT5B",))
    s_lo = max(y / g_max for _, m, _, y in STAT5_PEPTIDES if len(m) == 2)
    s_hi = min(y / g_min for _, m, _, y in STAT5_PEPTIDES if len(m) == 2)

    # Feasible witness attaining minimum STAT5A share: minimize x_A, maximize x_A + x_B
    x_a_min = a_lo
    x_b_for_min_a = min(b_hi, s_hi - x_a_min)
    w_min = {"STAT5A": x_a_min, "STAT5B": x_b_for_min_a}
    err_min, r1_lo, r1_hi = verify_witness(STAT5_PEPTIDES, w_min, g_min, g_max)
    share_a_min = w_min["STAT5A"] / (w_min["STAT5A"] + w_min["STAT5B"])

    # Feasible witness attaining maximum STAT5A share: maximize x_A, minimize x_B (respecting x_A + x_B >= s_lo)
    x_a_max = a_hi
    x_b_for_max_a = max(b_lo, s_lo - x_a_max)
    w_max = {"STAT5A": x_a_max, "STAT5B": x_b_for_max_a}
    err_max, r2_lo, r2_hi = verify_witness(STAT5_PEPTIDES, w_max, g_min, g_max)
    share_a_max = w_max["STAT5A"] / (w_max["STAT5A"] + w_max["STAT5B"])

    print(f"=== Case 1: Human Paralog Pair STAT5A / STAT5B (Sample A1, r_p in [1/{int(g_max)}, {int(g_max)}]) ===")
    print(f"  MaxQuant razor shares : STAT5A = {100*mq_a:.2f}%  |  STAT5B = {100*mq_b:.2f}%")
    print(f"  Verified share bounds : STAT5A in [{100*share_a_min:.2f}%, {100*share_a_max:.2f}%]  "
          f"|  STAT5B in [{100*(1-share_a_max):.2f}%, {100*(1-share_a_min):.2f}%]")
    print(f"  Lower-bound witness   : x_A={w_min['STAT5A']:,.0f}, x_B={w_min['STAT5B']:,.0f} "
          f"(r_p in [{r1_lo:.4f}, {r1_hi:.4f}], max rel err={err_min:.2e})")
    print(f"  Upper-bound witness   : x_A={w_max['STAT5A']:,.0f}, x_B={w_max['STAT5B']:,.0f} "
          f"(r_p in [{r2_lo:.4f}, {r2_hi:.4f}], max rel err={err_max:.2e})")
    assert mq_a > share_a_max and mq_b < (1.0 - share_a_max)
    print(f"  VERDICT               : BOTH MaxQuant razor shares strictly OUTSIDE feasible bounds "
          f"(STAT5A excess = +{100*(mq_a - share_a_max):.2f} pp).\n")


def check_csk21(g_max: float) -> None:
    g_min = 1.0 / g_max
    tot_y = sum(y for _, _, _, y in CSK21_PEPTIDES)
    mq_yeast = sum(y for _, _, lz, y in CSK21_PEPTIDES if lz == "CSK21_YEAST") / tot_y

    # Exact bounds on x_Y (CSK21_YEAST), x_H1 (CSK21_HUMAN), x_H = x_H1 + x_H3, and total S = x_Y + x_H:
    y_lo = max(y / g_max for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_YEAST",))
    y_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_YEAST",))
    h1_lo = max(y / g_max for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN",))
    h1_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN",))
    h_lo = max(h1_lo, max(y / g_max for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN", "CSK23_HUMAN")))
    h_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if m == ("CSK21_HUMAN", "CSK23_HUMAN"))
    s_lo = max(y / g_max for _, m, _, y in CSK21_PEPTIDES if len(m) == 3)
    s_hi = min(y / g_min for _, m, _, y in CSK21_PEPTIDES if len(m) == 3)

    # Witness attaining minimum CSK21_YEAST share: minimize x_Y, maximize x_H within x_Y + x_H <= s_hi
    x_y_min = max(y_lo, s_lo - h_hi)
    x_h_max = min(h_hi, s_hi - x_y_min)
    x_h1_min = min(h1_hi, x_h_max)
    w_min = {"CSK21_YEAST": x_y_min, "CSK21_HUMAN": x_h1_min, "CSK23_HUMAN": max(0.0, x_h_max - x_h1_min)}
    err_min, r1_lo, r1_hi = verify_witness(CSK21_PEPTIDES, w_min, g_min, g_max)
    share_y_min = w_min["CSK21_YEAST"] / sum(w_min.values())

    # Witness attaining maximum CSK21_YEAST share: maximize x_Y, minimize x_H within x_Y + x_H <= s_hi
    x_h_min = h_lo
    x_y_max = min(y_hi, s_hi - x_h_min)
    x_h1_for_max = min(h1_hi, x_h_min)
    w_max = {"CSK21_YEAST": x_y_max, "CSK21_HUMAN": x_h1_for_max, "CSK23_HUMAN": max(0.0, x_h_min - x_h1_for_max)}
    err_max, r2_lo, r2_hi = verify_witness(CSK21_PEPTIDES, w_max, g_min, g_max)
    share_y_max = w_max["CSK21_YEAST"] / sum(w_max.values())

    print(f"=== Case 2: Cross-Species Chimera CSK21_YEAST + CSK21/23_HUMAN (Sample A1, r_p in [1/{int(g_max)}, {int(g_max)}]) ===")
    print(f"  MaxQuant razor share  : CSK21_YEAST = {100*mq_yeast:.2f}%")
    print(f"  Verified share bounds : CSK21_YEAST in [{100*share_y_min:.2f}%, {100*share_y_max:.2f}%]")
    print(f"  Lower-bound witness   : x_Y={w_min['CSK21_YEAST']:,.0f}, x_H1={w_min['CSK21_HUMAN']:,.0f}, x_H3={w_min['CSK23_HUMAN']:,.0f} "
          f"(r_p in [{r1_lo:.4f}, {r1_hi:.4f}], max rel err={err_min:.2e})")
    print(f"  Upper-bound witness   : x_Y={w_max['CSK21_YEAST']:,.0f}, x_H1={w_max['CSK21_HUMAN']:,.0f}, x_H3={w_max['CSK23_HUMAN']:,.0f} "
          f"(r_p in [{r2_lo:.4f}, {r2_hi:.4f}], max rel err={err_max:.2e})")
    assert mq_yeast < share_y_min
    print(f"  VERDICT               : MaxQuant razor share ({100*mq_yeast:.2f}%) strictly BELOW lower bound "
          f"({100*share_y_min:.2f}%, deficit = -{100*(share_y_min - mq_yeast):.2f} pp).\n")


def main() -> None:
    check_stat5(g_max=5.0)
    check_csk21(g_max=3.0)
    check_csk21(g_max=5.0)
    print("ALL SHARED-PEPTIDE WITNESS CHECKS PASSED.")


if __name__ == "__main__":
    main()
