#!/usr/bin/env python3
"""
Conventional QSP static dose-response, profile-likelihood, and ODE Monte Carlo
baselines for the MZ1-BRD4BD2-VHL vs. 8x reciprocal static-alias benchmark.

Requires numpy and scipy (standard open-source scientific Python stack).
Reads inputs/pulsed_washout_request.json and writes:
  - results/static_hook_curve.csv
  - results/washout_trajectories.csv
  - results/baseline_summary.json
"""
import csv
import itertools
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit, least_squares

HERE = Path(__file__).resolve().parent
REQ_PATH = HERE / "inputs" / "pulsed_washout_request.json"
OUT_DIR = HERE / "results"


def parse_box(params: dict) -> dict:
    box = {}
    for k, v in params.items():
        if isinstance(v, list):
            box[k] = (float(v[0]), float(v[1]))
        else:
            x = float(v)
            box[k] = (x, x)
    return box


def midpoint(box: dict) -> dict:
    return {k: 0.5 * (lo + hi) for k, (lo, hi) in box.items()}


def static_curve(d: np.ndarray, p: dict) -> np.ndarray:
    beta = p["alpha"] * p["E_total"]
    s1 = p["K_P"] + p["K_E"] + beta
    s2 = p["K_P"] * p["K_E"]
    kappa = p["k_cat"] + p["k_dT"] - p["k_deg"]
    gamma = kappa * beta / p["k_deg"]
    num = d * d + s1 * d + s2
    den = d * d + (s1 + gamma) * d + s2
    return num / den


def curve_summary(p: dict) -> dict:
    beta = p["alpha"] * p["E_total"]
    s1 = p["K_P"] + p["K_E"] + beta
    s2 = p["K_P"] * p["K_E"]
    kappa = p["k_cat"] + p["k_dT"] - p["k_deg"]
    gamma = kappa * beta / p["k_deg"]
    d_star = float(math.sqrt(s2))
    p_min = float((d_star**2 + s1 * d_star + s2) / (d_star**2 + (s1 + gamma) * d_star + s2))
    disc = (gamma - s1) ** 2 - 4.0 * s2
    dc50 = float(((gamma - s1) - math.sqrt(disc)) / 2.0)
    hook50 = float(((gamma - s1) + math.sqrt(disc)) / 2.0)
    return {
        "d_star_nM": d_star,
        "Dmax_pct": 100.0 * (1.0 - p_min),
        "nadir_remaining_pct": 100.0 * p_min,
        "DC50_nM": dc50,
        "Hook50_nM": hook50,
    }


def four_pl(log_d: np.ndarray, top: float, bottom: float, log_dc50: float, hill: float) -> np.ndarray:
    return bottom + (top - bottom) / (1.0 + 10.0 ** ((log_d - log_dc50) * hill))


def exact_washout(p: dict, p_wash: float) -> tuple[float, float]:
    km2 = p["k2"] * p["K_E"]
    km3 = p["k3"] * p["K_E"] / p["alpha"]
    km4 = p["k4"] * p["K_P"] / p["alpha"]
    h = p["k4"] * p_wash
    kcat, kdT, f = p["k_cat"], p["k_dT"], p["f"]
    lam = km3 + km4 + kcat + kdT
    den = km2 * lam + h * (km3 + (1.0 - f) * kcat)
    return h * kcat / den, (km2 + h) * kcat / den


def integrate_washout_batch(
    draws: list[dict], p_wash: float, t_eval: np.ndarray, init: tuple[float, float], method: str = "RK45"
) -> np.ndarray:
    n = len(draws)
    arr = lambda k: np.array([d[k] for d in draws], dtype=float)
    km2 = arr("k2") * arr("K_E")
    km3 = arr("k3") * arr("K_E") / arr("alpha")
    km4 = arr("k4") * arr("K_P") / arr("alpha")
    h = arr("k4") * p_wash
    kcat, kdT, f = arr("k_cat"), arr("k_dT"), arr("f")
    lam = km3 + km4 + kcat + kdT
    back = km4 + f * kcat + kdT
    loss = km2 + h

    def rhs(_t, y):
        ce, tr = y[:n], y[n : 2 * n]
        return np.concatenate([-loss * ce + back * tr, h * ce - lam * tr, kcat * tr])

    y0 = np.concatenate([np.full(n, init[0]), np.full(n, init[1]), np.zeros(n)])
    sol = solve_ivp(rhs, [0.0, float(t_eval[-1])], y0, t_eval=t_eval, method=method, rtol=1e-10, atol=1e-12)
    assert sol.success, sol.message
    return sol.y[2 * n :, :]


def full_mass_action_steady_state(p: dict, d: float) -> tuple[float, float, float]:
    km1 = p["k1"] * p["K_P"]
    km2 = p["k2"] * p["K_E"]
    km3 = p["k3"] * p["K_E"] / p["alpha"]
    km4 = p["k4"] * p["K_P"] / p["alpha"]
    p0 = p["k_syn"] / p["k_deg"]

    def rhs(_t, y):
        P, CP, CE, T = y
        E = p["E_total"] - CE - T
        v1 = p["k1"] * d * P - km1 * CP
        v2 = p["k2"] * d * E - km2 * CE
        v3 = p["k3"] * CP * E - km3 * T
        v4 = p["k4"] * CE * P - km4 * T
        return [
            p["k_syn"] - p["k_deg"] * P - v1 - v4,
            v1 - v3 - p["sigma"] * p["k_deg"] * CP,
            v2 - v4 + p["f"] * p["k_cat"] * T + p["k_dT"] * T,
            v3 + v4 - (p["k_cat"] + p["k_dT"]) * T,
        ]

    sol = solve_ivp(rhs, [0.0, 5000.0], [p0, 0.0, 0.0, 0.0], method="Radau", rtol=1e-10, atol=1e-12)
    assert sol.success, sol.message
    P, CP, CE, T = sol.y[:, -1]
    return float((P + CP + T) / p0), float(T), float(CE)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    req = json.loads(REQ_PATH.read_text(encoding="utf-8"))
    box_a = parse_box(req["model"]["parameters"])
    box_b = parse_box(req["comparison"]["parameters"])
    p_wash = float(req["model"]["washout_target"])
    mid_a = midpoint(box_a)
    mid_b = midpoint(box_b)

    doses = np.logspace(-2, 5, 1000)
    ya_mid = static_curve(doses, mid_a)
    yb_mid = static_curve(doses, mid_b)
    max_diff_mid = float(np.max(np.abs(ya_mid - yb_mid)))

    rng = np.random.default_rng(20261220)
    max_diff_paired = 0.0
    env_a = np.empty((200, doses.size))
    for i in range(200):
        u = {k: float(rng.uniform(0.0, 1.0)) for k in box_a}
        pa = {k: box_a[k][0] + u[k] * (box_a[k][1] - box_a[k][0]) for k in box_a}
        pb = dict(pa, alpha=pa["alpha"] / 8.0, E_total=pa["E_total"] * 8.0)
        ca, cb = static_curve(doses, pa), static_curve(doses, pb)
        env_a[i] = ca
        max_diff_paired = max(max_diff_paired, float(np.max(np.abs(ca - cb))))

    # Left-flank 4PL baseline (<= 30 nM, 12 doses)
    assay_doses = np.logspace(-2, math.log10(30.0), 12)
    popt_a, _ = curve_fit(four_pl, np.log10(assay_doses), static_curve(assay_doses, mid_a), p0=[1.0, 0.05, -0.5, 1.0])
    popt_b, _ = curve_fit(four_pl, np.log10(assay_doses), static_curve(assay_doses, mid_b), p0=[1.0, 0.05, -0.5, 1.0])

    # Static Jacobian SVD on [log(alpha), log(E_total), log(k3), log(k4), f]
    eps = 1e-6
    theta_names = ["log_alpha", "log_E_total", "log_k3", "log_k4", "f"]
    d_grid = np.logspace(-2, 5, 200)
    J = np.zeros((d_grid.size, len(theta_names)))
    for j, name in enumerate(theta_names):
        pp, pm = dict(mid_a), dict(mid_a)
        if name == "f":
            pp["f"] += eps
            pm["f"] -= eps
        else:
            key = name.replace("log_", "")
            pp[key] *= math.exp(eps)
            pm[key] *= math.exp(-eps)
        J[:, j] = (static_curve(d_grid, pp) - static_curve(d_grid, pm)) / (2.0 * eps)
    svals = np.linalg.svd(J, compute_uv=False)
    ridge_dir = np.array([1.0, -1.0, 0.0, 0.0, 0.0]) / math.sqrt(2.0)
    ridge_sensitivity = float(np.linalg.norm(J @ ridge_dir))

    # Profile-likelihood ridge sweep across alpha in [1.0, 35.2] (24 doses)
    pl_doses = np.logspace(-2, 5, 24)
    y_clean = static_curve(pl_doses, mid_a)
    noise_sd = 0.02
    y_noisy = np.clip(y_clean + rng.normal(0.0, noise_sd, size=pl_doses.size), 0.0, 1.0)
    res_free = least_squares(
        lambda x: (static_curve(pl_doses, dict(mid_a, alpha=x[0], E_total=x[1])) - y_noisy) / noise_sd,
        x0=[17.6, 10.0],
        bounds=([0.1, 0.1], [500.0, 500.0]),
    )
    chi2_min_noisy = float(np.sum(res_free.fun**2))
    pl_max_clean = 0.0
    pl_max_noisy = 0.0
    for a_fix in [1.0, 2.2, 4.4, 8.8, 17.6, 35.2]:
        r0 = least_squares(
            lambda x: (static_curve(pl_doses, dict(mid_a, alpha=a_fix, E_total=x[0])) - y_clean) / noise_sd,
            x0=[176.0 / a_fix],
            bounds=([0.1], [5000.0]),
        )
        r1 = least_squares(
            lambda x: (static_curve(pl_doses, dict(mid_a, alpha=a_fix, E_total=x[0])) - y_noisy) / noise_sd,
            x0=[176.0 / a_fix],
            bounds=([0.1], [5000.0]),
        )
        pl_max_clean = max(pl_max_clean, float(np.sum(r0.fun**2)))
        pl_max_noisy = max(pl_max_noisy, abs(float(np.sum(r1.fun**2)) - chi2_min_noisy))

    # ODE cross-check (RK45 vs Radau), 2000-draw Monte Carlo, and exact 512 kinetic corners
    active_keys = ["k2", "k3", "k4", "K_P", "K_E", "alpha", "k_cat", "k_dT", "f"]

    def all_corners(box: dict) -> list[dict]:
        out = []
        for bits in itertools.product((0, 1), repeat=len(active_keys)):
            p = {k: box[k][0] for k in box}
            for k, b in zip(active_keys, bits):
                p[k] = box[k][b]
            out.append(p)
        return out

    def mc_draws(box: dict, n: int) -> list[dict]:
        return [{k: float(rng.uniform(lo, hi)) for k, (lo, hi) in box.items()} for _ in range(n)]

    corners_a = all_corners(box_a)
    corners_b = all_corners(box_b)
    mc_a_draws = mc_draws(box_a, 2000)
    mc_b_draws = mc_draws(box_b, 2000)

    t_long = np.array([0.0, 60.0])
    rk_mid_nce = integrate_washout_batch([mid_a, mid_b], p_wash, t_long, (1.0, 0.0), "RK45")[:, -1]
    rd_mid_nce = integrate_washout_batch([mid_a, mid_b], p_wash, t_long, (1.0, 0.0), "Radau")[:, -1]
    rk_mid_nt = integrate_washout_batch([mid_a, mid_b], p_wash, t_long, (0.0, 1.0), "RK45")[:, -1]
    rd_mid_nt = integrate_washout_batch([mid_a, mid_b], p_wash, t_long, (0.0, 1.0), "Radau")[:, -1]

    mc_a_nce = integrate_washout_batch(mc_a_draws, p_wash, t_long, (1.0, 0.0), "RK45")[:, -1]
    mc_b_nce = integrate_washout_batch(mc_b_draws, p_wash, t_long, (1.0, 0.0), "RK45")[:, -1]
    mc_a_nt = integrate_washout_batch(mc_a_draws, p_wash, t_long, (0.0, 1.0), "RK45")[:, -1]
    mc_b_nt = integrate_washout_batch(mc_b_draws, p_wash, t_long, (0.0, 1.0), "RK45")[:, -1]

    ex_cor_a = [exact_washout(p, p_wash) for p in corners_a]
    ex_cor_b = [exact_washout(p, p_wash) for p in corners_b]
    cor_a_nce = (min(x[0] for x in ex_cor_a), max(x[0] for x in ex_cor_a))
    cor_a_nt = (min(x[1] for x in ex_cor_a), max(x[1] for x in ex_cor_a))
    cor_b_nce = (min(x[0] for x in ex_cor_b), max(x[0] for x in ex_cor_b))
    cor_b_nt = (min(x[1] for x in ex_cor_b), max(x[1] for x in ex_cor_b))

    # Full 4-species finite-rate mass-action steady-state premise audit
    ma_audit = []
    for d_test in [0.1, 1.0, 10.0, 30.0, 300.0, 5000.0]:
        re_val = float(static_curve(np.array([d_test]), mid_a)[0])
        ma_a, t_a, ce_a = full_mass_action_steady_state(mid_a, d_test)
        ma_b, t_b, ce_b = full_mass_action_steady_state(mid_b, d_test)
        ma_audit.append({
            "dose_nM": d_test,
            "rapid_equilibrium_remaining": re_val,
            "full_mass_action_model_a_remaining": ma_a,
            "full_mass_action_model_b_remaining": ma_b,
            "abs_diff_a_vs_b": abs(ma_a - ma_b),
            "ternary_ss_model_a_nM": t_a,
            "ternary_ss_model_b_nM": t_b,
            "loaded_ligase_ss_model_a_nM": ce_a,
            "loaded_ligase_ss_model_b_nM": ce_b,
        })

    # Write static_hook_curve.csv (250 log-spaced points)
    idx = np.linspace(0, doses.size - 1, 250, dtype=int)
    with (OUT_DIR / "static_hook_curve.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["dose_nM", "model_a_mid_remaining", "model_b_mid_remaining", "box_min_remaining", "box_max_remaining", "abs_diff_mid"])
        for i in idx:
            w.writerow([
                f"{doses[i]:.6g}",
                f"{ya_mid[i]:.10f}",
                f"{yb_mid[i]:.10f}",
                f"{np.min(env_a[:, i]):.10f}",
                f"{np.max(env_a[:, i]):.10f}",
                f"{abs(ya_mid[i] - yb_mid[i]):.3e}",
            ])

    # Write washout_trajectories.csv (0..15 min using all 512 exact corners for true global ODE envelopes)
    t_grid = np.linspace(0.0, 15.0, 91)
    traj_a_mid = integrate_washout_batch([mid_a], p_wash, t_grid, (1.0, 0.0), "RK45")[0]
    traj_b_mid = integrate_washout_batch([mid_b], p_wash, t_grid, (1.0, 0.0), "RK45")[0]
    traj_a_all = integrate_washout_batch(corners_a, p_wash, t_grid, (1.0, 0.0), "RK45")
    traj_b_all = integrate_washout_batch(corners_b, p_wash, t_grid, (1.0, 0.0), "RK45")
    ter_a_mid = integrate_washout_batch([mid_a], p_wash, t_grid, (0.0, 1.0), "RK45")[0]
    ter_b_mid = integrate_washout_batch([mid_b], p_wash, t_grid, (0.0, 1.0), "RK45")[0]
    ter_a_all = integrate_washout_batch(corners_a, p_wash, t_grid, (0.0, 1.0), "RK45")
    ter_b_all = integrate_washout_batch(corners_b, p_wash, t_grid, (0.0, 1.0), "RK45")

    with (OUT_DIR / "washout_trajectories.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "time_min",
            "nce_a_mid", "nce_a_min", "nce_a_max",
            "nce_b_mid", "nce_b_min", "nce_b_max",
            "nt_a_mid", "nt_a_min", "nt_a_max",
            "nt_b_mid", "nt_b_min", "nt_b_max",
        ])
        for i, t in enumerate(t_grid):
            w.writerow([
                f"{t:.4f}",
                f"{traj_a_mid[i]:.6f}", f"{traj_a_all[:, i].min():.6f}", f"{traj_a_all[:, i].max():.6f}",
                f"{traj_b_mid[i]:.6f}", f"{traj_b_all[:, i].min():.6f}", f"{traj_b_all[:, i].max():.6f}",
                f"{ter_a_mid[i]:.6f}", f"{ter_a_all[:, i].min():.6f}", f"{ter_a_all[:, i].max():.6f}",
                f"{ter_b_mid[i]:.6f}", f"{ter_b_all[:, i].min():.6f}", f"{ter_b_all[:, i].max():.6f}",
            ])

    ex_mid_a = exact_washout(mid_a, p_wash)
    ex_mid_b = exact_washout(mid_b, p_wash)
    summary = {
        "model_a_midpoint": curve_summary(mid_a),
        "model_b_midpoint": curve_summary(mid_b),
        "max_abs_diff_midpoint_1000_doses": max_diff_mid,
        "max_abs_diff_200_paired_draws": max_diff_paired,
        "four_pl_dc50_nM_model_a": float(10.0 ** popt_a[2]),
        "four_pl_dc50_nM_model_b": float(10.0 ** popt_b[2]),
        "four_pl_dmax_pct_model_a": float(100.0 * (1.0 - popt_a[1])),
        "four_pl_dmax_pct_model_b": float(100.0 * (1.0 - popt_b[1])),
        "fisher_jacobian_singular_values": [float(s) for s in svals],
        "fisher_effective_rank_tol_1e8": int(np.sum(svals > 1e-8)),
        "reciprocal_ridge_sensitivity_norm": ridge_sensitivity,
        "profile_likelihood_alpha_1_to_35_max_delta_chi2_noiseless": pl_max_clean,
        "profile_likelihood_alpha_1_to_35_max_delta_chi2_noisy": pl_max_noisy,
        "washout_midpoint_exact": {
            "model_a_nce": ex_mid_a[0], "model_b_nce": ex_mid_b[0],
            "model_a_nt": ex_mid_a[1], "model_b_nt": ex_mid_b[1],
            "midpoint_fold_ratio": ex_mid_a[0] / ex_mid_b[0],
        },
        "ode_solver_agreement": {
            "rk45_vs_radau_max_diff": float(max(np.max(np.abs(rk_mid_nce - rd_mid_nce)), np.max(np.abs(rk_mid_nt - rd_mid_nt)))),
            "ode_t60_vs_exact_inf_max_diff": float(max(
                abs(rk_mid_nce[0] - ex_mid_a[0]), abs(rk_mid_nce[1] - ex_mid_b[0]),
                abs(rk_mid_nt[0] - ex_mid_a[1]), abs(rk_mid_nt[1] - ex_mid_b[1]),
            )),
        },
        "monte_carlo_2000_vs_512_corners": {
            "mc_2000_model_a_nce": [float(mc_a_nce.min()), float(mc_a_nce.max())],
            "exact_512_corners_model_a_nce": [cor_a_nce[0], cor_a_nce[1]],
            "mc_width_coverage_model_a_nce_pct": 100.0 * (float(mc_a_nce.max() - mc_a_nce.min()) / (cor_a_nce[1] - cor_a_nce[0])),
            "mc_2000_model_b_nce": [float(mc_b_nce.min()), float(mc_b_nce.max())],
            "exact_512_corners_model_b_nce": [cor_b_nce[0], cor_b_nce[1]],
            "mc_2000_model_a_nt": [float(mc_a_nt.min()), float(mc_a_nt.max())],
            "exact_512_corners_model_a_nt": [cor_a_nt[0], cor_a_nt[1]],
            "mc_width_coverage_model_a_nt_pct": 100.0 * (float(mc_a_nt.max() - mc_a_nt.min()) / (cor_a_nt[1] - cor_a_nt[0])),
            "mc_2000_model_b_nt": [float(mc_b_nt.min()), float(mc_b_nt.max())],
            "exact_512_corners_model_b_nt": [cor_b_nt[0], cor_b_nt[1]],
        },
        "full_mass_action_steady_state_check": ma_audit,
    }
    (OUT_DIR / "baseline_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("STATIC HOOK & ODE BASELINE COMPLETE")
    print(f"  Static alias max |Delta|: {max_diff_paired:.3e} | Jacobian rank: {summary['fisher_effective_rank_tol_1e8']}/5")
    print(f"  Profile-likelihood max delta_chi2 (noisy): {pl_max_noisy:.3e}")
    print(f"  Midpoint washout ratio: {summary['washout_midpoint_exact']['midpoint_fold_ratio']:.4f}x")
    print(f"  2000-draw MC captures {summary['monte_carlo_2000_vs_512_corners']['mc_width_coverage_model_a_nce_pct']:.1f}% of exact 512-corner N_CE box width")


if __name__ == "__main__":
    main()
