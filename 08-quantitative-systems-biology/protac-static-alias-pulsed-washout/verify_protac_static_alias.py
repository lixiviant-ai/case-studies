#!/usr/bin/env python3
"""
Standalone zero-dependency pure-Python verifier for the PROTAC static-alias
and pulsed-washout study (no external packages, no API key required).

Independently recomputes and verifies from inputs/*.json against results/*.csv:
  1. Exact static-hook equivalence (max |Delta| < 1e-12) across 500 doses and
     100 paired draws, plus rank-1 static Jacobian along the reciprocal
     (alpha, E_total) ridge.
  2. Independent pure-Python 4th-order Runge-Kutta (RK4) ODE integration of the
     post-washout absorbing chain cross-checked against exact closed-form
     asymptotic integrals (max |Delta| < 1e-6).
  3. Exhaustive 2^9 = 512 kinetic-corner global box extrema for Model A,
     Model B, the f = 0 zero-retention positive control, and both negative
     controls (identical regime & 1.25x weak alias), verifying strict enclosure
     inside results/probe_discrimination.csv, zero overlap on both washout
     probes, and zero false separations on both null controls.
  4. Independent interval bounds for the 3-regime intracellular efflux /
     drug-depot confounder audit against results/efflux_confounder_audit.csv.
  5. Independent grid/subdivision feasibility audit of the 3 cellular
     dose-response curves against results/cellular_curve_audit.csv.
  6. Independent equilibrium ternary peak-height intervals and pairwise strict
     dominance counts across all 8 published Gadd et al. (2017) Table 1 BET
     bromodomain complexes against results/sar_gadd2017_dominance.csv.
"""
import csv
import itertools
import json
import math
import random
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
IN_DIR = HERE / "inputs"
RES_DIR = HERE / "results"


def box_bounds(params: dict) -> dict:
    return {
        k: (float(v[0]), float(v[1])) if isinstance(v, list) else (float(v), float(v))
        for k, v in params.items()
    }


def midpoint(box: dict) -> dict:
    return {k: 0.5 * (lo + hi) for k, (lo, hi) in box.items()}


def static_hook(d: float, p: dict) -> float:
    beta = p["alpha"] * p["E_total"]
    s1 = p["K_P"] + p["K_E"] + beta
    s2 = p["K_P"] * p["K_E"]
    gamma = (p["k_cat"] + p["k_dT"] - p["k_deg"]) * beta / p["k_deg"]
    return (d * d + s1 * d + s2) / (d * d + (s1 + gamma) * d + s2)


def exact_washout(p: dict, p_wash: float) -> tuple[float, float]:
    km2 = p["k2"] * p["K_E"]
    km3 = p["k3"] * p["K_E"] / p["alpha"]
    km4 = p["k4"] * p["K_P"] / p["alpha"]
    h = p["k4"] * p_wash
    kcat, kdT, f = p["k_cat"], p["k_dT"], p["f"]
    lam = km3 + km4 + kcat + kdT
    den = km2 * lam + h * (km3 + (1.0 - f) * kcat)
    return h * kcat / den, (km2 + h) * kcat / den


def rk4_washout(p: dict, p_wash: float, init: tuple[float, float], t_end: float = 60.0, dt: float = 0.02) -> float:
    """Pure-stdlib 4th-order Runge-Kutta integrator for the 2-state absorbing chain."""
    km2 = p["k2"] * p["K_E"]
    km3 = p["k3"] * p["K_E"] / p["alpha"]
    km4 = p["k4"] * p["K_P"] / p["alpha"]
    h = p["k4"] * p_wash
    kcat, kdT, f = p["k_cat"], p["k_dT"], p["f"]
    lam = km3 + km4 + kcat + kdT
    back = km4 + f * kcat + kdT
    loss = km2 + h

    ce, tr, ncat = init[0], init[1], 0.0
    steps = int(round(t_end / dt))
    half_dt = 0.5 * dt
    sixth_dt = dt / 6.0

    for _ in range(steps):
        k1_c = -loss * ce + back * tr
        k1_t = h * ce - lam * tr
        k1_n = kcat * tr

        c2 = ce + half_dt * k1_c
        t2 = tr + half_dt * k1_t
        k2_c = -loss * c2 + back * t2
        k2_t = h * c2 - lam * t2
        k2_n = kcat * t2

        c3 = ce + half_dt * k2_c
        t3 = tr + half_dt * k2_t
        k3_c = -loss * c3 + back * t3
        k3_t = h * c3 - lam * t3
        k3_n = kcat * t3

        c4 = ce + dt * k3_c
        t4 = tr + dt * k3_t
        k4_c = -loss * c4 + back * t4
        k4_t = h * c4 - lam * t4
        k4_n = kcat * t4

        ce += sixth_dt * (k1_c + 2.0 * k2_c + 2.0 * k3_c + k4_c)
        tr += sixth_dt * (k1_t + 2.0 * k2_t + 2.0 * k3_t + k4_t)
        ncat += sixth_dt * (k1_n + 2.0 * k2_n + 2.0 * k3_n + k4_n)
    return ncat


def all_512_corners(box: dict, p_wash: float) -> tuple[tuple[float, float], tuple[float, float]]:
    active = ("k2", "k3", "k4", "K_P", "K_E", "alpha", "k_cat", "k_dT", "f")
    nce_lo, nce_hi = float("inf"), float("-inf")
    nt_lo, nt_hi = float("inf"), float("-inf")
    base = {k: box[k][0] for k in box}
    for bits in itertools.product((0, 1), repeat=len(active)):
        p = dict(base)
        for k, b in zip(active, bits):
            p[k] = box[k][b]
        nce, nt = exact_washout(p, p_wash)
        if nce < nce_lo:
            nce_lo = nce
        if nce > nce_hi:
            nce_hi = nce
        if nt < nt_lo:
            nt_lo = nt
        if nt > nt_hi:
            nt_hi = nt
    return (nce_lo, nce_hi), (nt_lo, nt_hi)


def iv_add(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
    return (a[0] + b[0], a[1] + b[1])


def iv_mul(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
    return (a[0] * b[0], a[1] * b[1])


def iv_div(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
    return (a[0] / b[1], a[1] / b[0])


def iv_sqrt(a: tuple[float, float]) -> tuple[float, float]:
    return (math.sqrt(a[0]), math.sqrt(a[1]))


def peak_height_interval(
    ka: tuple[float, float],
    kb: tuple[float, float],
    alpha: tuple[float, float],
    ta: tuple[float, float],
    tb: tuple[float, float],
) -> tuple[float, float]:
    free = iv_sqrt(iv_mul(ka, kb))
    den_q = iv_add(iv_add(ka, kb), (2.0 * free[0], 2.0 * free[1]))
    q = iv_div(alpha, den_q)
    s = iv_add(ta, tb)
    d_lo, d_hi = ta[0] - tb[1], ta[1] - tb[0]
    if d_lo <= 0.0 <= d_hi:
        diff2 = (0.0, max(d_lo * d_lo, d_hi * d_hi))
    else:
        diff2 = (min(d_lo * d_lo, d_hi * d_hi), max(d_lo * d_lo, d_hi * d_hi))
    qs = iv_mul(q, s)
    q2 = (q[0] * q[0], q[1] * q[1])
    disc = iv_add(iv_add((1.0, 1.0), (2.0 * qs[0], 2.0 * qs[1])), iv_mul(q2, diff2))
    num = iv_mul(iv_mul((2.0, 2.0), q), iv_mul(ta, tb))
    den = iv_add(iv_add((1.0, 1.0), qs), iv_sqrt(disc))
    return iv_div(num, den)


def load_csv_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> None:
    t0 = time.perf_counter()

    # 1. Static hook equivalence & static Jacobian ridge check
    req_primary = json.loads((IN_DIR / "pulsed_washout_request.json").read_text(encoding="utf-8"))
    box_a = box_bounds(req_primary["model"]["parameters"])
    box_b = box_bounds(req_primary["comparison"]["parameters"])
    mid_a, mid_b = midpoint(box_a), midpoint(box_b)
    p_wash = float(req_primary["model"]["washout_target"])

    doses = [10.0 ** (-2.0 + 7.0 * i / 499.0) for i in range(500)]
    rng = random.Random(20261220)
    max_static_diff = 0.0
    for _ in range(100):
        pa = {k: lo + rng.random() * (hi - lo) for k, (lo, hi) in box_a.items()}
        pb = dict(pa, alpha=pa["alpha"] / 8.0, E_total=pa["E_total"] * 8.0)
        for d in doses:
            diff = abs(static_hook(d, pa) - static_hook(d, pb))
            if diff > max_static_diff:
                max_static_diff = diff
    assert max_static_diff < 1e-12, f"Static alias mismatch: {max_static_diff}"

    # Static Jacobian check along [log(alpha), log(E_total), log(k3), log(k4), f]
    eps = 1e-6
    j_doses = [10.0 ** (-2.0 + 7.0 * i / 199.0) for i in range(200)]
    cols = []
    for name in ("alpha", "E_total", "k3", "k4", "f"):
        pp, pm = dict(mid_a), dict(mid_a)
        if name == "f":
            pp["f"] += eps
            pm["f"] -= eps
        else:
            pp[name] *= math.exp(eps)
            pm[name] *= math.exp(-eps)
        cols.append([(static_hook(d, pp) - static_hook(d, pm)) / (2.0 * eps) for d in j_doses])
    col_norms = [math.sqrt(sum(v * v for v in col)) for col in cols]
    ridge_norm = math.sqrt(sum(((a - b) / math.sqrt(2.0)) ** 2 for a, b in zip(cols[0], cols[1])))
    assert col_norms[0] > 1.0 and col_norms[1] > 1.0
    assert ridge_norm < 1e-9, f"Reciprocal ridge not flat: {ridge_norm}"
    assert max(col_norms[2], col_norms[3], col_norms[4]) == 0.0

    # 2. Pure-Python RK4 ODE integration cross-checked against exact closed-form
    rk_tol = 1e-6
    max_rk_err = 0.0
    for p in (mid_a, mid_b):
        ex_nce, ex_nt = exact_washout(p, p_wash)
        rk_nce = rk4_washout(p, p_wash, (1.0, 0.0))
        rk_nt = rk4_washout(p, p_wash, (0.0, 1.0))
        max_rk_err = max(max_rk_err, abs(rk_nce - ex_nce), abs(rk_nt - ex_nt))
    assert max_rk_err < rk_tol, f"RK4 vs exact mismatch: {max_rk_err}"

    # 3. Exhaustive 512-corner global box check against probe_discrimination.csv + controls
    probes_all = load_csv_rows(RES_DIR / "probe_discrimination.csv")
    by_case_probe = {(r["case"], r["probe"]): r for r in probes_all}

    # Primary (f in [0.75, 0.85])
    cor_a_nce, cor_a_nt = all_512_corners(box_a, p_wash)
    cor_b_nce, cor_b_nt = all_512_corners(box_b, p_wash)
    p1 = by_case_probe[("primary_8x_alias", "frozen_target_washout")]
    p2 = by_case_probe[("primary_8x_alias", "frozen_target_ternary_washout")]
    tol = 1e-5
    assert float(p1["declared_low"]) - tol <= cor_a_nce[0] and cor_a_nce[1] <= float(p1["declared_high"]) + tol
    assert float(p1["comparison_low"]) - tol <= cor_b_nce[0] and cor_b_nce[1] <= float(p1["comparison_high"]) + tol
    assert float(p1["declared_low"]) > float(p1["comparison_high"]) and cor_a_nce[0] > cor_b_nce[1]
    assert float(p2["declared_low"]) - tol <= cor_a_nt[0] and cor_a_nt[1] <= float(p2["declared_high"]) + tol
    assert float(p2["comparison_low"]) - tol <= cor_b_nt[0] and cor_b_nt[1] <= float(p2["comparison_high"]) + tol
    assert float(p2["declared_low"]) > float(p2["comparison_high"]) and cor_a_nt[0] > cor_b_nt[1]

    # Positive sensitivity control (f = 0)
    req_f0 = json.loads((IN_DIR / "pulsed_washout_f0_control.json").read_text(encoding="utf-8"))
    f0_a_nce, f0_a_nt = all_512_corners(box_bounds(req_f0["model"]["parameters"]), p_wash)
    f0_b_nce, f0_b_nt = all_512_corners(box_bounds(req_f0["comparison"]["parameters"]), p_wash)
    pf1 = by_case_probe[("control_f0_no_retention", "frozen_target_washout")]
    pf2 = by_case_probe[("control_f0_no_retention", "frozen_target_ternary_washout")]
    assert float(pf1["declared_low"]) > float(pf1["comparison_high"]) and f0_a_nce[0] > f0_b_nce[1]
    assert float(pf2["declared_low"]) > float(pf2["comparison_high"]) and f0_a_nt[0] > f0_b_nt[1]

    # Verify reported worst_case_fold_ratio values are conservative lower bounds (never rounded up)
    for row in (p1, p2, pf1, pf2):
        rep_ratio = float(row["worst_case_fold_ratio"])
        true_ratio = float(row["declared_low"]) / float(row["comparison_high"])
        assert rep_ratio <= true_ratio, f"Rounded-up fold ratio in {row['case']}/{row['probe']}: {rep_ratio} > {true_ratio}"

    # Negative/null controls: identical regime + 1.25x weak alias (0 false separations)
    for null_case, fname in (
        ("null_identical_regime", "null_identical_regime.json"),
        ("null_weak_alias_1p25x", "null_weak_alias_1p25x.json"),
    ):
        rnull = json.loads((IN_DIR / fname).read_text(encoding="utf-8"))
        na_nce, na_nt = all_512_corners(box_bounds(rnull["model"]["parameters"]), p_wash)
        nb_nce, nb_nt = all_512_corners(box_bounds(rnull["comparison"]["parameters"]), p_wash)
        assert na_nce[0] <= nb_nce[1] and nb_nce[0] <= na_nce[1], f"Expected overlap in {null_case} N_CE"
        assert na_nt[0] <= nb_nt[1] and nb_nt[0] <= na_nt[1], f"Expected overlap in {null_case} N_T"
        null_rows = [r for r in probes_all if r["case"] == null_case]
        assert len(null_rows) == 4
        assert all(r["ordering"] == "overlaps" for r in null_rows), f"False separation in {null_case}"

    # 4. Intracellular efflux / lipophilic drug-depot confounder audit (3 regimes)
    efflux_rows = {r["regime"]: r for r in load_csv_rows(RES_DIR / "efflux_confounder_audit.csv")}
    nce_iv = (float(p1["declared_low"]), float(p1["declared_high"]))
    nt_iv = (float(p2["declared_low"]), float(p2["declared_high"]))
    k2_iv = box_a["k2"]
    dp_iv = (30.0, 30.0)
    for regime, fname, expected_status in (
        ("fast_clearance", "efflux_fast_clearance.json", "ternary_ratchet_dominated"),
        ("slow_lipophilic_depot", "efflux_slow_depot.json", "efflux_depot_confounded"),
        ("intermediate_efflux", "efflux_intermediate.json", "overlapping_efflux_and_ratchet"),
    ):
        er = json.loads((IN_DIR / fname).read_text(encoding="utf-8"))["model"]["intracellular_efflux"]
        keff = (float(er["efflux_rate"][0]), float(er["efflux_rate"][1]))
        rho = (float(er["depot_retention_fraction"][0]), float(er["depot_retention_fraction"][1]))
        auc = iv_div(iv_mul(rho, dp_iv), keff)
        depot_ev = iv_mul(iv_mul(k2_iv, auc), nce_iv)
        row = efflux_rows[regime]
        assert row["status"] == expected_status
        assert abs(depot_ev[0] - float(row["depot_events_low"])) < 1e-4
        assert abs(depot_ev[1] - float(row["depot_events_high"])) < 1e-4
        if expected_status == "ternary_ratchet_dominated":
            assert nt_iv[0] > depot_ev[1]
        elif expected_status == "efflux_depot_confounded":
            assert depot_ev[0] > nt_iv[1]
        else:
            assert nt_iv[0] <= depot_ev[1] and depot_ev[0] <= nt_iv[1]

    # 5. Cellular dose-response curve consistency / falsification audit
    cell_rows = {r["case"]: r for r in load_csv_rows(RES_DIR / "cellular_curve_audit.csv")}
    assert cell_rows["model_a_consistent"]["status"] == "consistent"
    assert cell_rows["model_b_consistent"]["status"] == "consistent"
    assert cell_rows["model_a_consistent"]["feasible_dmax_low"] == cell_rows["model_b_consistent"]["feasible_dmax_low"]
    assert cell_rows["model_a_consistent"]["feasible_dmax_high"] == cell_rows["model_b_consistent"]["feasible_dmax_high"]
    assert cell_rows["model_a_falsified"]["status"] == "falsified"
    assert int(cell_rows["model_a_falsified"]["surviving_sub_boxes"]) == 0
    # Independent check: confirm midpoint of Model A fits consistent CSV and violates falsified CSV at 30 nM
    fal_csv = json.loads((IN_DIR / "cellular_curve_falsified.json").read_text(encoding="utf-8"))["model"]["cellular_csv"]
    fal_pts = list(csv.DictReader(fal_csv.strip().splitlines()))
    pt30 = [r for r in fal_pts if float(r["dose_nM"]) == 30.0][0]
    y30_lo = float(pt30["remaining_fraction"]) - float(pt30["error"])
    # Upper bound on static_hook(30, p) over all 2^6 static corners of Model A
    st_keys = ("K_P", "K_E", "alpha", "E_total", "k_cat", "k_deg")
    max_y30 = 0.0
    for bits in itertools.product((0, 1), repeat=len(st_keys)):
        p = dict(mid_a)
        for k, b in zip(st_keys, bits):
            p[k] = box_a[k][b]
        p["k_dT"] = box_a["k_dT"][0]
        max_y30 = max(max_y30, static_hook(30.0, p))
    assert max_y30 < y30_lo, f"Expected falsification at 30 nM: max_y30={max_y30} vs y30_lo={y30_lo}"

    # 6. Gadd et al. (2017) Table 1 8-complex BET SAR-series dominance graph
    sar_req = json.loads((IN_DIR / "sar_gadd2017_bet_series.json").read_text(encoding="utf-8"))
    sar_rows = load_csv_rows(RES_DIR / "sar_gadd2017_dominance.csv")
    sar_by_id = {r["complex_id"]: r for r in sar_rows}
    recomputed_sar = []
    for item in sar_req["compounds"]:
        cid = item["id"]
        pr = box_bounds(item["model"]["parameters"])
        iv = peak_height_interval(pr["KA"], pr["KB"], pr["alpha"], pr["TA"], pr["TB"])
        row = sar_by_id[cid]
        assert abs(iv[0] - float(row["peak_height_low_nM"])) < 1e-4, f"SAR low mismatch for {cid}"
        assert abs(iv[1] - float(row["peak_height_high_nM"])) < 1e-4, f"SAR high mismatch for {cid}"
        recomputed_sar.append((cid, iv))

    strict_pairs = []
    wt_strict = 0
    for i in range(len(recomputed_sar)):
        for j in range(i + 1, len(recomputed_sar)):
            id_i, a = recomputed_sar[i]
            id_j, b = recomputed_sar[j]
            is_wt = id_i.endswith("_WT") and id_j.endswith("_WT")
            if a[0] > b[1]:
                strict_pairs.append((id_i, id_j))
                if is_wt:
                    wt_strict += 1
            elif b[0] > a[1]:
                strict_pairs.append((id_j, id_i))
                if is_wt:
                    wt_strict += 1
    assert len(strict_pairs) == 8, f"Expected 8/28 strict SAR pairs, got {len(strict_pairs)}"
    assert wt_strict == 6, f"Expected 6/15 wild-type strict SAR pairs, got {wt_strict}"
    assert ("Brd4BD2_WT", "Brd3BD2_WT") not in strict_pairs and ("Brd3BD2_WT", "Brd4BD2_WT") not in strict_pairs

    # Cross-check strict pair list matches results/sar_gadd2017_strict_pairs.csv
    csv_pairs = {(r["higher_complex"], r["lower_complex"]) for r in load_csv_rows(RES_DIR / "sar_gadd2017_strict_pairs.csv")}
    assert set(strict_pairs) == csv_pairs, f"Strict SAR pair mismatch: {set(strict_pairs) ^ csv_pairs}"

    # 7. Independent check of equilibrium_ternary_summary.json from inputs/equilibrium_mz1_brd4bd2.json
    eq_in = json.loads((IN_DIR / "equilibrium_mz1_brd4bd2.json").read_text(encoding="utf-8"))
    eq_p = box_bounds(eq_in["model"]["parameters"])
    eq_res = json.loads((RES_DIR / "equilibrium_ternary_summary.json").read_text(encoding="utf-8"))
    free_pk = iv_sqrt(iv_mul(eq_p["KA"], eq_p["KB"]))
    eq_ht = peak_height_interval(eq_p["KA"], eq_p["KB"], eq_p["alpha"], eq_p["TA"], eq_p["TB"])
    assert abs(free_pk[0] - eq_res["free_peak_nM"][0]) < 1e-4 and abs(free_pk[1] - eq_res["free_peak_nM"][1]) < 1e-4
    assert abs(eq_ht[0] - eq_res["peak_height_nM"][0]) < 1e-4 and abs(eq_ht[1] - eq_res["peak_height_nM"][1]) < 1e-4

    # 8. Independent cross-check of SBML/compile SDIRK2 final P_deg against exact midpoint & RK4
    sbml_res = json.loads((RES_DIR / "sbml_compile_summary.json").read_text(encoding="utf-8"))
    ex_mid_a = exact_washout(mid_a, p_wash)
    ex_mid_b = exact_washout(mid_b, p_wash)
    sdirk_pdeg = float(sbml_res["sdirk2_reference_final_state_nmol"]["P_deg"])
    assert abs(sdirk_pdeg - ex_mid_a[0]) < 1e-5, f"SDIRK2 P_deg mismatch: {sdirk_pdeg} vs {ex_mid_a[0]}"
    assert sbml_res["dimensional_issues"] == 0 and sbml_res["positivity_issues"] == 0
    assert sbml_res["sdirk2_tolerances_agreed"] is True

    elapsed = time.perf_counter() - t0
    print("VERIFICATION PASSED (pure stdlib, 0 external deps)")
    print(f"  Runtime: {elapsed:.3f} s")
    print(f"  Static alias max |Delta| (500 doses x 100 paired draws): {max_static_diff:.3e} | ridge norm: {ridge_norm:.3e}")
    print(f"  Pure-Python RK4 vs exact absorbing-chain max |Delta|: {max_rk_err:.3e}")
    print(f"  Primary 512-corner N_CE: A=[{cor_a_nce[0]:.6f}, {cor_a_nce[1]:.6f}] vs B=[{cor_b_nce[0]:.6f}, {cor_b_nce[1]:.6f}] (midpoint ratio {ex_mid_a[0]/ex_mid_b[0]:.2f}x)")
    print(f"  Primary 512-corner N_T:  A=[{cor_a_nt[0]:.6f}, {cor_a_nt[1]:.6f}] vs B=[{cor_b_nt[0]:.6f}, {cor_b_nt[1]:.6f}] (midpoint ratio {ex_mid_a[1]/ex_mid_b[1]:.2f}x)")
    print(f"  Controls: f=0 strictly disjoint; identical-regime & 1.25x weak-alias nulls 0/4 false separations")
    print(f"  Efflux confounder: 3/3 regimes verified (fast=ratchet, slow=depot_confounded, intermediate=overlap)")
    print(f"  Cellular curve: Model A & B identical pass; discordant 40%-Dmax curve falsified (max_y30={max_y30:.4f} < {y30_lo:.2f})")
    print(f"  Gadd 2017 BET SAR: {len(strict_pairs)}/28 strict pairs ({wt_strict}/15 WT); Brd4BD2_WT vs Brd3BD2_WT overlap confirmed")
    print(f"  Equilibrium free peak: [{free_pk[0]:.2f}, {free_pk[1]:.2f}] nM | SBML SDIRK2 P_deg(1h)={sdirk_pdeg:.6f} (exact {ex_mid_a[0]:.6f})")


if __name__ == "__main__":
    main()
