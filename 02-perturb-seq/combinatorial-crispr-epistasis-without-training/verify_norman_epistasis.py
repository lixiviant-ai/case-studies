#!/usr/bin/env python3
"""
Standalone zero-dependency verifier for the Norman et al. (2019) combinatorial
CRISPRa Perturb-seq benchmark (`combinatorial-crispr-epistasis-without-training`).
Uses Python 3 standard library ONLY (zero external packages, zero API calls).
"""
import csv
import json
import math
import pathlib
import statistics
import sys
import time
from fractions import Fraction

t0 = time.perf_counter()
ROOT = pathlib.Path(__file__).parent
COUNTS_PATH = ROOT / "inputs" / "state_counts.tsv"
REQ_DIR = ROOT / "inputs" / "requests"
DETAIL_PATH = ROOT / "results" / "norman_double_crispr_comparison.csv"
SUMMARY_PATH = ROOT / "results" / "norman_pair_summary.csv"
SWEEP_PATH = ROOT / "results" / "count_box_methods_and_fitness_sweep.csv"
SIZING_PATH = ROOT / "results" / "band_radius_sizing_119.csv"
AUDIT_PATH = ROOT / "results" / "resolution_and_controls_audit.csv"


def frac_str(f: Fraction) -> str:
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def law_fracs(cnts, alpha=0):
    tot = sum(cnts) + alpha * len(cnts)
    vals = [Fraction(c + alpha, tot) for c in cnts]
    assert sum(vals) == Fraction(1, 1)
    return vals


def compose_stationary_pair(p0, pa, sa, pb, sb):
    """Independent exact 2-guide additive CTMC stationary composition (distinct or shared source)."""
    k = len(p0)
    if sa == sb:
        s = sa
        denom = Fraction(1, 1) / pa[s] + Fraction(1, 1) / pb[s] - Fraction(1, 1) / p0[s]
        assert denom != 0
        w = Fraction(1, 1) / denom
        out = [w if t == s else w * (pa[t] / pa[s] + pb[t] / pb[s] - p0[t] / p0[s]) for t in range(k)]
        assert sum(out) == Fraction(1, 1)
        return out
    da = [pa[t] - p0[t] for t in range(k)]
    db = [pb[t] - p0[t] for t in range(k)]
    m00 = pa[sa] - da[sa]
    m01 = -db[sa]
    m10 = -da[sb]
    m11 = pb[sb] - db[sb]
    det = m00 * m11 - m01 * m10
    assert det != 0
    r0, r1 = p0[sa], p0[sb]
    wa = (m11 * r0 - m01 * r1) / det
    wb = (-m10 * r0 + m00 * r1) / det
    out = [p0[t] + wa * da[t] + wb * db[t] for t in range(k)]
    assert sum(out) == Fraction(1, 1)
    return out


def spearman_rho(xs, ys):
    def rank(arr):
        order = sorted(range(len(arr)), key=lambda i: arr[i])
        r = [0.0] * len(arr)
        i = 0
        while i < len(arr):
            j = i
            while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = rank(xs), rank(ys)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den


def wilson_goodman_interval(c, n, z_sq):
    denom = n + z_sq
    center = (c + 0.5 * z_sq) / denom
    rad = math.sqrt((z_sq / n) * c * (n - c) + 0.25 * z_sq * z_sq) / denom
    lo = 0.0 if c == 0 else max(0.0, center - rad)
    hi = min(1.0, center + rad)
    return lo, hi


# 1. Load frozen zero-leakage integer counts (237 perturbations x 12 states, 111,445 cells)
counts = {}
nperts = {}
with open(COUNTS_PATH, encoding="utf-8") as f:
    rd = csv.reader(f, delimiter="\t")
    states = next(rd)[3:]
    for r in rd:
        counts[r[0]] = [int(x) for x in r[3:]]
        nperts[r[0]] = int(r[1])
K = len(states)
total_cells = sum(sum(v) for v in counts.values())
assert K == 12 and len(counts) == 237 and total_cells == 111445
assert all(c > 0 for c in counts["control"])

c0 = counts["control"]
n0 = sum(c0)
p0_raw = [c / n0 for c in c0]
p0_lp = [(c + 1) / (n0 + K) for c in c0]
p0_raw_frac = law_fracs(c0, alpha=0)
p0_lp_frac = law_fracs(c0, alpha=1)

singles = sorted(k for k, v in nperts.items() if v == 1)
doubles = sorted(k for k, v in nperts.items() if v == 2)
assert len(singles) == 105 and len(doubles) == 131
src = {
    g: min(range(K), key=lambda k: counts[g][k] / sum(counts[g]) - p0_raw[k])
    for g in singles
}

# 2. Verify all 4 public request payloads against state_counts.tsv
req_131 = json.loads((REQ_DIR / "norman_131_batch_wilson_goodman_fit020.json").read_text(encoding="utf-8"))
assert req_131["states"] == states and req_131["baseline_counts"] == c0
assert len(req_131["combinations"]) == 131
for gid, gspec in req_131["guide_library"].items():
    assert gspec["counts"] == counts[gid] and gspec["source"] == src[gid]
for combo in req_131["combinations"]:
    assert combo["observed_counts"] == counts[combo["id"]]

req_119 = json.loads((REQ_DIR / "norman_119_batch_wilson_goodman_fit050.json").read_text(encoding="utf-8"))
assert req_119["states"] == states and req_119["baseline_counts"] == c0
assert len(req_119["combinations"]) == 119
for combo in req_119["combinations"]:
    ga, gb = combo["guides"]
    assert min(sum(counts[ga]), sum(counts[gb]), sum(counts[combo["id"]])) >= 100
    assert combo["observed_counts"] == counts[combo["id"]]

req_res = json.loads((REQ_DIR / "norman_resolution_audit_4cuts.json").read_text(encoding="utf-8"))
assert req_res["states"] == states and req_res["baseline"] == [frac_str(v) for v in p0_lp_frac]
assert len(req_res["queries"]) == 17
for gspec in req_res["guide_library"]:
    assert gspec["source"] == src[gspec["id"]]
    assert gspec["law"] == [frac_str(v) for v in law_fracs(counts[gspec["id"]], alpha=1)]

# Verify 4-way disjoint hypergeometric control split sums identically to control counts (11,855 cells)
req_hg = json.loads((REQ_DIR / "norman_null_hypergeom_split.json").read_text(encoding="utf-8"))
assert req_hg["states"] == states
c_b = req_hg["baseline_counts"]
c_a = req_hg["guide_library"]["CTRL_HG_A_SRC0"]["counts"]
c_b2 = req_hg["guide_library"]["CTRL_HG_B_SRC1"]["counts"]
c_o = req_hg["combinations"][0]["observed_counts"]
assert [c_b[k] + c_a[k] + c_b2[k] + c_o[k] for k in range(K)] == c0
assert [sum(c_b), sum(c_a), sum(c_b2), sum(c_o)] == [2964, 2964, 2964, 2963]
print(
    f"[PASS] Verified 4 public request payloads (131 pairs, 119 N>=100 pairs, 17 non-degenerate 4-cut queries, "
    f"4-way disjoint 11,855-cell control split) match state_counts.tsv ({len(counts)} perturbations, {total_cells:,} cells)"
)

# 3. Independently recompute baselines (both unsmoothed & Laplace +1), exact stationary laws, TVs (<1e-5 parity), & Spearman rho
by_pair = {}
with open(DETAIL_PATH, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        by_pair.setdefault(r["pair_id"], []).append(r)

with open(SUMMARY_PATH, encoding="utf-8") as f:
    summary = list(csv.DictReader(f))
assert len(summary) == 131 and len(by_pair) == 131

z_sq_approx = 11.0224

for label, only_119 in [("119 (N_min>=100)", True), ("131 (all doubles)", False)]:
    subset = [r for r in summary if (not only_119 or r["cohort_n_min_100"] == "Yes")]
    n_oob_raw = n_oob_matched = n_gt1 = n_valid = n_flagged = n_flag_strong = 0
    n_raw_valid = 0
    n_closed = n_dist_closed = n_sh_closed = n_dist_tot = n_sh_tot = 0
    v_counts = {k: {} for k in ("rho000", "rho010", "rho020", "rho050")}
    tv_lin_l, tv_clp_l, tv_sft_l, tv_lix_l = [], [], [], []
    raw_valid_lix, raw_valid_clp = [], []
    low_tv = {"lin": [], "clp": [], "sft": [], "lix": []}
    gi_tv = {"lin": [], "clp": [], "sft": [], "lix": [], "ae": []}

    for row in subset:
        p = row["pair_id"]
        ga, gb = row["guide_A"], row["guide_B"]
        ca, cb, cab = counts[ga], counts[gb], counts[p]
        na, nb, nab = sum(ca), sum(cb), sum(cab)
        pa, pb, pab = [x / na for x in ca], [x / nb for x in cb], [x / nab for x in cab]
        pa_lp, pb_lp = [(x + 1) / (na + K) for x in ca], [(x + 1) / (nb + K) for x in cb]
        distinct = src[ga] != src[gb]
        if distinct:
            n_dist_tot += 1
        else:
            n_sh_tot += 1

        lin_raw = [pa[k] + pb[k] - p0_raw[k] for k in range(K)]
        clp_raw = [max(0.0, v) for v in lin_raw]
        s_cr = sum(clp_raw)
        clp_raw = [v / s_cr for v in clp_raw]
        oob = min(lin_raw) < 0.0 or max(lin_raw) > 1.0
        assert oob == (row["raw_linear_oob"] == "Yes")
        if oob:
            n_oob_raw += 1
        if max(lin_raw) > 1.0:
            n_gt1 += 1

        lin_lp = [pa_lp[k] + pb_lp[k] - p0_lp[k] for k in range(K)]
        clp_lp = [max(0.0, v) for v in lin_lp]
        s_clp = sum(clp_lp)
        clp_lp = [v / s_clp for v in clp_lp]
        sft_lp = [(pa_lp[k] * pb_lp[k]) / p0_lp[k] for k in range(K)]
        s_sft = sum(sft_lp)
        sft_lp = [v / s_sft for v in sft_lp]

        drows = by_pair[p]
        # Exact <1e-5 parity between detail CSV predictions and summary CSV TV columns!
        tv_lin_raw = 0.5 * sum(abs(float(drows[k]["linear_raw_unsmoothed_pred"]) - pab[k]) for k in range(K))
        tv_clp_raw = 0.5 * sum(abs(float(drows[k]["linear_clipped_unsmoothed_pred"]) - pab[k]) for k in range(K))
        tv_lin_lp = 0.5 * sum(abs(float(drows[k]["linear_laplace_pred"]) - pab[k]) for k in range(K))
        tv_clp_lp = 0.5 * sum(abs(float(drows[k]["linear_clipped_laplace_pred"]) - pab[k]) for k in range(K))
        tv_sft_lp = 0.5 * sum(abs(float(drows[k]["softmax_laplace_pred"]) - pab[k]) for k in range(K))
        assert abs(tv_lin_raw - float(row["tv_linear_raw_unsmoothed"])) < 1e-5
        assert abs(tv_clp_raw - float(row["tv_linear_clipped_unsmoothed"])) < 1e-5
        assert abs(tv_lin_lp - float(row["tv_linear_laplace"])) < 1e-5
        assert abs(tv_clp_lp - float(row["tv_linear_clipped_laplace"])) < 1e-5
        assert abs(tv_sft_lp - float(row["tv_softmax_laplace"])) < 1e-5
        # Also verify detail CSV matches counts recomputation to <1e-5
        assert max(abs(float(drows[k]["linear_raw_unsmoothed_pred"]) - lin_raw[k]) for k in range(K)) < 1e-5
        assert max(abs(float(drows[k]["linear_laplace_pred"]) - lin_lp[k]) for k in range(K)) < 1e-5
        assert max(abs(float(drows[k]["linear_clipped_laplace_pred"]) - clp_lp[k]) for k in range(K)) < 1e-5
        assert max(abs(float(drows[k]["softmax_laplace_pred"]) - sft_lp[k]) for k in range(K)) < 1e-5

        # Independently recompute exact Laplace +1 & raw unsmoothed CTMC stationary laws!
        comp_lp = compose_stationary_pair(p0_lp_frac, law_fracs(ca, 1), src[ga], law_fracs(cb, 1), src[gb])
        comp_raw = compose_stationary_pair(p0_raw_frac, law_fracs(ca, 0), src[ga], law_fracs(cb, 0), src[gb])
        is_valid_lp = all(v >= 0 for v in comp_lp)
        is_valid_raw = all(v >= 0 for v in comp_raw)
        assert is_valid_lp == (row["lixiviant_exact_laplace_valid"] == "Yes")
        assert is_valid_raw == (row["lixiviant_raw_nom_valid"] == "Yes")

        if is_valid_raw:
            n_raw_valid += 1
            lix_r_csv = [float(r["lixiviant_nominal_raw"]) for r in drows]
            assert max(abs(float(comp_raw[k]) - lix_r_csv[k]) for k in range(K)) < 1e-5
            tv_lix_r = 0.5 * sum(abs(lix_r_csv[k] - pab[k]) for k in range(K))
            assert abs(tv_lix_r - float(row["tv_lixiviant_raw"])) < 1e-5
            raw_valid_lix.append(tv_lix_r)
            raw_valid_clp.append(tv_clp_raw)

        if is_valid_lp:
            n_valid += 1
            if oob:
                n_oob_matched += 1
            lix_csv = [float(r["lixiviant_nominal_laplace"]) for r in drows]
            assert max(abs(float(comp_lp[k]) - lix_csv[k]) for k in range(K)) < 1e-5
            tv_lix = 0.5 * sum(abs(lix_csv[k] - pab[k]) for k in range(K))
            assert abs(tv_lix - float(row["tv_lixiviant_laplace"])) < 1e-5
            tv_lin_l.append(tv_lin_lp); tv_clp_l.append(tv_clp_lp); tv_sft_l.append(tv_sft_lp); tv_lix_l.append(tv_lix)
            if row["norman_emap"]:
                ae = abs(float(row["norman_emap"]))
                gi_tv["lin"].append(tv_lin_lp); gi_tv["clp"].append(tv_clp_lp)
                gi_tv["sft"].append(tv_sft_lp); gi_tv["lix"].append(tv_lix); gi_tv["ae"].append(ae)
                if ae < 2.0 and row["norman_abs_log_ts_ratio"] and float(row["norman_abs_log_ts_ratio"]) < 0.7:
                    low_tv["lin"].append(tv_lin_lp); low_tv["clp"].append(tv_clp_lp)
                    low_tv["sft"].append(tv_sft_lp); low_tv["lix"].append(tv_lix)
        else:
            n_flagged += 1
            if row["norman_emap"] and abs(float(row["norman_emap"])) >= 3.0:
                n_flag_strong += 1

        if row["wg_box_closed"] == "Yes":
            n_closed += 1
            if distinct:
                n_dist_closed += 1
            else:
                n_sh_closed += 1
            add_disj, fit2_disj, fit5_disj = [], [], []
            for k, dr in enumerate(drows):
                p_lo, p_hi = float(dr["wg_pred_lower"]), float(dr["wg_pred_upper"])
                f2_lo, f2_hi = float(dr["wg_fit020_lower"]), float(dr["wg_fit020_upper"])
                f5_lo, f5_hi = float(dr["wg_fit050_lower"]), float(dr["wg_fit050_upper"])
                o_lo, o_hi = float(dr["wg_obs_lower"]), float(dr["wg_obs_upper"])
                ind_lo, ind_hi = wilson_goodman_interval(cab[k], nab, z_sq_approx)
                assert abs(o_lo - ind_lo) < 0.01 and abs(o_hi - ind_hi) < 0.01
                if o_hi < p_lo or o_lo > p_hi:
                    add_disj.append(dr["state"])
                if o_hi < f2_lo or o_lo > f2_hi:
                    fit2_disj.append(dr["state"])
                if o_hi < f5_lo or o_lo > f5_hi:
                    fit5_disj.append(dr["state"])
            assert set(add_disj) == set(filter(None, row["wg_additive_disjoint_states"].split(";")))
            assert set(fit2_disj) == set(filter(None, row["wg_fit020_disjoint_states"].split(";")))
            assert set(fit5_disj) == set(filter(None, row["wg_fit050_disjoint_states"].split(";")))

        for rk in v_counts:
            v = row[f"wg_verdict_{rk}"]
            v_counts[rk][v] = v_counts[rk].get(v, 0) + 1

    w_lin = sum(1 for a, b in zip(tv_lix_l, tv_lin_l) if a < b)
    w_clp = sum(1 for a, b in zip(tv_lix_l, tv_clp_l) if a < b)
    w_sft = sum(1 for a, b in zip(tv_lix_l, tv_sft_l) if a < b)
    rho_lix = spearman_rho(gi_tv["lix"], gi_tv["ae"])
    rho_lin = spearman_rho(gi_tv["lin"], gi_tv["ae"])
    rho_clp = spearman_rho(gi_tv["clp"], gi_tv["ae"])
    rho_sft = spearman_rho(gi_tv["sft"], gi_tv["ae"])

    if only_119:
        assert len(subset) == 119 and n_oob_raw == 107 and n_oob_matched == 99 and n_gt1 == 2
        assert n_valid == 111 and n_raw_valid == 22 and n_flagged == 8 and n_flag_strong == 6
        assert n_closed == 118 and n_dist_closed == 46 and n_sh_closed == 72
        assert v_counts["rho000"]["non_additive_epistasis"] == 16
        assert v_counts["rho010"]["transcriptional_epistasis"] == 13
        assert v_counts["rho020"]["transcriptional_epistasis"] == 9
        assert v_counts["rho050"]["transcriptional_epistasis"] == 4
        assert v_counts["rho050"]["fitness_explainable"] == 12
        assert rho_lix > 0.35 and abs(rho_lin) < 0.05 and abs(rho_clp) < 0.05
    else:
        assert len(subset) == 131 and n_oob_raw == 119 and n_oob_matched == 111 and n_gt1 == 3
        assert n_valid == 123 and n_raw_valid == 23 and n_flagged == 8 and n_flag_strong == 6
        assert n_closed == 130 and n_dist_closed == 52 and n_sh_closed == 78
        assert v_counts["rho000"]["non_additive_epistasis"] == 16
        assert v_counts["rho050"]["transcriptional_epistasis"] == 4
        assert rho_lix > 0.30 and abs(rho_lin) < 0.05 and abs(rho_clp) < 0.05

    print(
        f"[PASS] Cohort {label}: Raw Linear OOB {n_oob_raw}/{len(subset)} ({100*n_oob_raw/len(subset):.1f}%, {n_gt1} >100%) "
        f"| Laplace valid {n_valid}/{len(subset)} (raw valid {n_raw_valid}/{len(subset)}: Lix TV {statistics.median(raw_valid_lix):.3f} vs Clip {statistics.median(raw_valid_clp):.3f})"
    )
    print(
        f"[PASS] Cohort {label} Laplace TV & e-map: Lix {statistics.median(tv_lix_l):.3f} vs Clip {statistics.median(tv_clp_l):.3f} "
        f"({w_clp}/{n_valid}), Soft {statistics.median(tv_sft_l):.3f} ({w_sft}/{n_valid}), Lin {statistics.median(tv_lin_l):.3f} ({w_lin}/{n_valid}) "
        f"| Low-GI (N={len(low_tv['lix'])}): {statistics.median(low_tv['lix']):.3f} vs {statistics.median(low_tv['clp']):.3f} "
        f"| Spearman rho (N={len(gi_tv['lix'])}): Lix {rho_lix:+.3f} vs Lin {rho_lin:+.3f}, Clip {rho_clp:+.3f}, Soft {rho_sft:+.3f}"
    )
    print(
        f"[PASS] Cohort {label} Wilson-Goodman count boxes: {n_closed}/{len(subset)} ({100*n_closed/len(subset):.1f}%) closed "
        f"(shared {n_sh_closed}/{n_sh_tot}=100%, distinct {n_dist_closed}/{n_dist_tot}) | fitness funnel (rho=0/0.1/0.2/0.5): "
        f"{v_counts['rho000']['non_additive_epistasis']} -> {v_counts['rho010']['transcriptional_epistasis']} -> "
        f"{v_counts['rho020']['transcriptional_epistasis']} -> {v_counts['rho050']['transcriptional_epistasis']} robust "
        f"({v_counts['rho050']['fitness_explainable']} fitness-explainable)"
    )

# 4. Verify non-degenerate 4-cut resolution invariance, common generator, 9 negative controls, and sizing curve
rho05_pairs = sorted(r["pair_id"] for r in summary if r["wg_verdict_rho050"] == "transcriptional_epistasis")
assert rho05_pairs == ["DUSP9_KLF1", "DUSP9_MAPK1", "IGDCC3_MAPK1", "MAPK1_PRTG"]

with open(SWEEP_PATH, encoding="utf-8") as f:
    assert len(list(csv.DictReader(f))) == 16

with open(SIZING_PATH, encoding="utf-8") as f:
    sizing = list(csv.DictReader(f))
assert len(sizing) == 5
assert int(sizing[0]["pairs_closed"]) == 70 and int(sizing[0]["resolved_directions_all_119"]) == 47
assert int(sizing[-1]["pairs_closed"]) == 119 and int(sizing[-1]["resolved_directions_all_119"]) == 553

with open(AUDIT_PATH, encoding="utf-8") as f:
    audits = list(csv.DictReader(f))
res_rows = [r for r in audits if r["audit_type"] == "resolution_4cuts"]
cg_rows = [r for r in audits if r["audit_type"] == "common_generator"]
null_rows = [r for r in audits if r["audit_type"] == "negative_null_control"]
assert len(res_rows) == 17 and len(cg_rows) == 15 and len(null_rows) == 9

# Confirm cut7 != cut8 across all 17 non-degenerate resolution queries
n_nondegen = 0
for r in res_rows:
    parts = dict(kv.split("=") for kv in r["detail"].split("|"))
    if parts["cut7"] != parts["cut8"]:
        n_nondegen += 1
assert n_nondegen == 17

for pid in rho05_pairs:
    matches = [r for r in res_rows if r["pair_id"] == pid]
    assert matches and all(r["status"] == "label_invariant" for r in matches)
assert all(r["status"] == "additive_consistent" for r in null_rows)
assert any(r["pair_id"] == "CTRL_HYPERGEOM_DISTINCT" for r in null_rows)
assert any(r["pair_id"] == "CTRL_HYPERGEOM_SHARED" for r in null_rows)
assert sum(1 for r in cg_rows if r["status"] == "refuted") == 8
assert sum(1 for r in cg_rows if r["status"] == "proved") == 7

dt = time.perf_counter() - t0
print(
    f"[PASS] Verified 4 canonical fitness-robust pairs ({', '.join(rho05_pairs)}) 100% invariant across 4 non-degenerate cuts "
    f"(cut7!=cut8 on 17/17), 8/8 non-law pairs common-generator refuted vs 7/7 proved, 9/9 negative/null controls "
    f"(incl. 4-way disjoint hypergeometric control splits) additive_consistent, and 119-pair band curve (47 -> 553) in {dt:.3f}s"
)
sys.exit(0)
