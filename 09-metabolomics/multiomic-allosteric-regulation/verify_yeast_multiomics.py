#!/usr/bin/env python3
"""Zero-dependency Python 3 verifier for yeast multi-omic audit findings (<1 s)."""
import json, pathlib, sys

W = json.loads((pathlib.Path(__file__).parent / "tables" / "showcase_witnesses.json").read_text())

# 1. Forced passive-model exclusion at 95% CI (irreversible Michaelis-Menten log-envelope:
#    max passive log2 flux shift <= proteomics_hi + max_passive_metabolite_gain_hi)
for name, rec in W["forced_allostery_95ci_irreversible"].items():
    dv_lo = rec["fluxomics_delta_log2_95ci"][0]
    pass_max = rec["proteomics_delta_log2_95ci"][1] + rec["passive_metabolite_gain_log2_95ci"][1]
    gap_log2 = dv_lo - pass_max
    fold_lb = 2.0 ** gap_log2
    assert gap_log2 > 1.8, f"{name} expected forced 95% CI exclusion, got {fold_lb:.2f}x"
    print(f"[PASS] 95% CI forced allostery ({name}, {rec['pair'][0]}->{rec['pair'][1]}): unexplained >= {fold_lb:.2f}x (+{gap_log2:.2f} log2)")

# 2. Concrete 6-condition reversible Michaelis-Menten passive sufficiency witness for Fum1
#    (fumarase, SIMMER-flagged regulated): every (E*, S*, P*, v*) sits inside its 95% CI box
fum = W["fum1_reversible_mm_6cond_witness_95ci"]
p = fum["params"]
for row in fum["conditions"]:
    e_l, s_l, p_l = row["e_star_log2"], row["s_star_log2"], row["p_star_log2"]
    assert row["e_log2_95ci"][0] <= e_l <= row["e_log2_95ci"][1]
    assert row["s_log2_95ci"][0] <= s_l <= row["s_log2_95ci"][1]
    assert row["p_log2_95ci"][0] <= p_l <= row["p_log2_95ci"][1]
    E, S, P = 2.0 ** e_l, 2.0 ** s_l, 2.0 ** p_l
    v = p["kcat"] * E * ((S / p["Ks"]) * (1.0 - P / (p["Keq"] * S))) / (1.0 + S / p["Ks"] + P / p["Kp"])
    assert row["flux_interval"][0] <= v <= row["flux_interval"][1], f"Fum1 {row['condition']} flux out of box"
print("[PASS] 95% CI passive sufficiency (Fum1 reversible MM): all 6 chemostats matched inside empirical 95% CI boxes")

# 3. Same-culture 3-assay cross-modal consistency on Hackett et al. (2016) at 95% CI:
#    each 2-assay pair admits a passive solution (dv <= de + dm) within empirical ceilings,
#    while all 3 measured assays jointly leave the exact Section 2 unexplained shortfall
for name, c in W["hackett_cross_modal_3way_contradictions_95ci"].items():
    caps = c["physiological_ceilings_log2"]
    de_lo, de_hi = c["de_95ci"]
    dm_lo, dm_hi = c["dm_95ci"]
    dv_lo, dv_hi = c["dv_95ci"]
    pm = c["pair_witnesses_de_dm_dv"]["Proteomics_Metabolomics"]
    assert de_lo <= pm[0] <= de_hi and dm_lo <= pm[1] <= dm_hi and pm[2] <= pm[0] + pm[1]
    pf = c["pair_witnesses_de_dm_dv"]["Proteomics_Fluxomics"]
    assert de_lo <= pf[0] <= de_hi and caps["m_lo_cap"] <= pf[1] <= caps["m_hi_cap"] and dv_lo <= pf[2] <= dv_hi and pf[2] <= pf[0] + pf[1]
    mf = c["pair_witnesses_de_dm_dv"]["Metabolomics_Fluxomics"]
    assert -caps["e_cap"] <= mf[0] <= caps["e_cap"] and dm_lo <= mf[1] <= dm_hi and dv_lo <= mf[2] <= dv_hi and mf[2] <= mf[0] + mf[1]
    shortfall = dv_lo - de_hi - dm_hi
    assert shortfall > 1.8, f"{name} expected 3-way contradiction"
    print(f"[PASS] Hidden 3-way conflict ({name}): all 3 pairs pass; joint 3-assay passive shortfall = +{shortfall:.2f} log2 ({2**shortfall:.2f}x)")

# 4. Calibrated proteomics ATP capacity staircase (Shen et al. 2024 FY4 D=0.28 h^-1, mmol/gDW/h)
cap = W["shen_calibrated_atp_capacity_d028"]
k_c, k_a = cap["turnovers_per_s"]["CDC19"], cap["turnovers_per_s"]["ATPS_m"]
conv = 3600.0 / 1e6  # nmol/gDW/s -> mmol/gDW/h
invs = cap["inventories_nmol_gDW"].values()
totals = [(v["CDC19"] * k_c + v["ATPS_m"] * k_a) * conv for v in invs]
poss, adap = max(totals), min(totals)
comm = (min(v["CDC19"] for v in invs) * k_c + min(v["ATPS_m"] for v in invs) * k_a) * conv
assert abs(poss - 54.94) < 0.05 and abs(adap - 40.92) < 0.05 and abs(comm - 30.29) < 0.05
print(f"[PASS] Calibrated ATP staircase (FY4 D=0.28): Possible {poss:.2f} > Adaptive {adap:.2f} > Committed {comm:.2f} mmol/gDW/h")
sys.exit(0)
