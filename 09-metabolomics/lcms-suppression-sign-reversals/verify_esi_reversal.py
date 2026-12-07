#!/usr/bin/env python3
"""Zero-dependency verifier for the MSV000083353 ESI reversal + EMP MDF study."""
import csv, math, pathlib
COMP = pathlib.Path(__file__).resolve().parent
c18 = {(r["species"], r["group"]): r for r in csv.DictReader(open(COMP / "inputs/msv000083353_nist_tomato_c18.tsv"), delimiter="\t")}
ho  = {(r["column"], r["species"], r["group"]): r for r in csv.DictReader(open(COMP / "inputs/msv000083353_c18rtshift_check.tsv"), delimiter="\t")}
aud = {r["comparison_id"]: r for r in csv.DictReader(open(COMP / "suppression_audit_summary.csv"))}
emp = {r["reaction"]: r for r in csv.DictReader(open(COMP / "thermodynamic_mdf_summary.csv"))}

# 1. Verify 3-of-3 strict C18 upward flip + clean-r2/r3 flip for both DG(18:3/18:3) isomers
for sp, cid in [("DG_18_3_18_3_pk2", "DG_pk2_0_to_25"), ("DG_18_3_18_3_pk1", "DG_pk1_0_to_25")]:
    b_reps = [float(c18[(sp, "0_100")][f"raw_r{k}"]) for k in (1, 2, 3)]
    a_reps = [float(c18[(sp, "25_75")][f"raw_r{k}"]) for k in (1, 2, 3)]
    assert min(a_reps) > max(b_reps), f"Expected 3-of-3 C18 reversal on {sp}"
    assert math.log2((sum(a_reps) / 3) / (sum(b_reps[1:]) / 2)) > 0, f"Expected clean-rep reversal on {sp}"
    # Verify Lixiviant C18-only concentration log2FC interval (anchored by distinct DG(18:2/18:3) @ 14.14m)
    lo, hi = float(aud[cid]["lixiviant_log2fc_lo_all3"]), float(aud[cid]["lixiviant_log2fc_hi_all3"])
    lo_c, hi_c = float(aud[cid]["lixiviant_log2fc_lo_clean"]), float(aud[cid]["lixiviant_log2fc_hi_clean"])
    assert lo < math.log2(0.75) < hi < 0.0 and lo_c < math.log2(0.75) < hi_c < 0.0, f"Interval mismatch on {cid}"
    # Verify held-out C18RTshift restores 3-of-3 strict downward trajectory
    rb = [float(ho[("C18RTshift", sp, "0_100")][f"raw_r{k}"]) for k in (1, 2, 3)]
    ra = [float(ho[("C18RTshift", sp, "25_75")][f"raw_r{k}"]) for k in (1, 2, 3)]
    assert max(ra) < min(rb), f"Expected 3-of-3 C18RTshift downward restoration on {sp}"

# 2. Verify PQN false upward reversal on NIST LysoPC(18:0) vs raw & Lixiviant downward bounds
l0, l1 = c18[("LysoPC_18_0", "100_0")], c18[("LysoPC_18_0", "75_25")]
assert math.log2(float(l1["pqn_mean"]) / float(l0["pqn_mean"])) > 0.70
assert math.log2(float(l1["raw_mean"]) / float(l0["raw_mean"])) < 0.0
assert float(aud["LysoPC18_0_100_to_75"]["lixiviant_log2fc_hi_all3"]) < 0.0

# 3. Verify EMP glycolysis: naive 50/50 plug-in flips TPI & ALD negative, Lixiviant stays > 0
assert float(emp["TPI"]["naive_raw_5050_force_rt"]) < -2.0
assert float(emp["ALD"]["naive_raw_5050_force_rt"]) < -1.0
assert min(float(r["lix_raw_point_force_rt_lo"]) for r in emp.values()) > 0.75

print("VERIFIED: DG(18:3/18:3) C18 3/3 reversal (distinct DG(18:2/18:3) anchor) + C18RTshift 3/3 restoration + LysoPC PQN flip + EMP MDF PASS.")
