#!/usr/bin/env python3
"""
Conventional static dose-response (Hook-curve + 4PL) baseline for the
MZ1-BRD4BD2-VHL vs. 8x low-cooperativity / high-E3 static alias pair.

Demonstrates quantitatively that:
  1. Paired realizations from both parameter boxes yield identical steady-state
     Hook curves across 0.01 nM - 100 uM (max |Delta| < 1e-12).
  2. Standard 4PL (left-flank) and rapid-equilibrium Hook-curve fits return
     identical DC50, Dmax, hook optimum d*, and Hook50 metrics.
  3. The static-curve Fisher Information Matrix is strictly rank-deficient along
     the reciprocal (alpha, E_total) ridge and identically zero along kinetic
     off-rate coordinates (k3, k4, f).
"""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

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
    """Normalized steady-state target P_total(d) / P_0 under rapid equilibrium."""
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
    d_star = float(np.sqrt(s2))
    p_min = float((d_star**2 + s1 * d_star + s2) / (d_star**2 + (s1 + gamma) * d_star + s2))
    disc = (gamma - s1) ** 2 - 4.0 * s2
    dc50 = float(((gamma - s1) - np.sqrt(disc)) / 2.0)
    hook50 = float(((gamma - s1) + np.sqrt(disc)) / 2.0)
    return {
        "d_star_nM": d_star,
        "Dmax_pct": 100.0 * (1.0 - p_min),
        "nadir_remaining_pct": 100.0 * p_min,
        "DC50_nM": dc50,
        "Hook50_nM": hook50,
    }


def four_pl(log_d: np.ndarray, top: float, bottom: float, log_dc50: float, hill: float) -> np.ndarray:
    return bottom + (top - bottom) / (1.0 + 10.0 ** ((log_d - log_dc50) * hill))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    req = json.loads(REQ_PATH.read_text(encoding="utf-8"))
    box_a = parse_box(req["model"]["parameters"])
    box_b = parse_box(req["comparison"]["parameters"])
    mid_a = midpoint(box_a)
    mid_b = midpoint(box_b)

    doses = np.logspace(-2, 5, 1000)  # 0.01 nM to 100,000 nM (100 uM)
    ya_mid = static_curve(doses, mid_a)
    yb_mid = static_curve(doses, mid_b)
    max_diff_mid = float(np.max(np.abs(ya_mid - yb_mid)))

    # 200 paired random draws across the full parameter boxes
    rng = np.random.default_rng(20261207)
    max_diff_paired = 0.0
    env_a = np.empty((200, doses.size))
    env_b = np.empty((200, doses.size))
    for i in range(200):
        u = {k: float(rng.uniform(0.0, 1.0)) for k in box_a}
        pa = {k: box_a[k][0] + u[k] * (box_a[k][1] - box_a[k][0]) for k in box_a}
        # Exact reciprocal pairing: alpha_b = alpha_a / 8, E_total_b = E_total_a * 8
        pb = dict(pa)
        pb["alpha"] = pa["alpha"] / 8.0
        pb["E_total"] = pa["E_total"] * 8.0
        ca = static_curve(doses, pa)
        cb = static_curve(doses, pb)
        env_a[i] = ca
        env_b[i] = cb
        max_diff_paired = max(max_diff_paired, float(np.max(np.abs(ca - cb))))

    # Conventional left-flank 4PL fit on identical 12-point dose grid (<= 30 nM)
    assay_doses = np.logspace(-2, np.log10(30.0), 12)
    y_assay_a = static_curve(assay_doses, mid_a)
    y_assay_b = static_curve(assay_doses, mid_b)
    popt_a, _ = curve_fit(four_pl, np.log10(assay_doses), y_assay_a, p0=[1.0, 0.05, -0.5, 1.0])
    popt_b, _ = curve_fit(four_pl, np.log10(assay_doses), y_assay_b, p0=[1.0, 0.05, -0.5, 1.0])

    # Static Jacobian / Fisher Information Matrix on [log(alpha), log(E_total), log(k3), log(k4), f]
    eps = 1e-6
    theta_names = ["log_alpha", "log_E_total", "log_k3", "log_k4", "f"]
    d_grid = np.logspace(-2, 5, 200)
    J = np.zeros((d_grid.size, len(theta_names)))
    for j, name in enumerate(theta_names):
        p_plus = dict(mid_a)
        p_minus = dict(mid_a)
        if name == "f":
            p_plus["f"] += eps
            p_minus["f"] -= eps
        else:
            key = name.replace("log_", "")
            p_plus[key] *= np.exp(eps)
            p_minus[key] *= np.exp(-eps)
        J[:, j] = (static_curve(d_grid, p_plus) - static_curve(d_grid, p_minus)) / (2.0 * eps)
    svals = np.linalg.svd(J, compute_uv=False)
    # Check exact directional derivative along v = [1, -1, 0, 0, 0]/sqrt(2)
    ridge_dir = np.array([1.0, -1.0, 0.0, 0.0, 0.0]) / np.sqrt(2.0)
    ridge_sensitivity = float(np.linalg.norm(J @ ridge_dir))

    # Write static_hook_curve.csv (250 clean points for plotting & downstream reuse)
    idx = np.linspace(0, doses.size - 1, 250, dtype=int)
    with (OUT_DIR / "static_hook_curve.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "dose_nM",
            "model_a_mid_remaining",
            "model_b_mid_remaining",
            "box_min_remaining",
            "box_max_remaining",
            "abs_diff_mid",
        ])
        for i in idx:
            w.writerow([
                f"{doses[i]:.6g}",
                f"{ya_mid[i]:.10f}",
                f"{yb_mid[i]:.10f}",
                f"{np.min(env_a[:, i]):.10f}",
                f"{np.max(env_a[:, i]):.10f}",
                f"{abs(ya_mid[i] - yb_mid[i]):.3e}",
            ])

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
    }
    (OUT_DIR / "baseline_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("STATIC HOOK BASELINE SUMMARY")
    print(f"  Model A midpoint: Dmax={summary['model_a_midpoint']['Dmax_pct']:.2f}%, "
          f"DC50={summary['model_a_midpoint']['DC50_nM']:.3f} nM, "
          f"d*={summary['model_a_midpoint']['d_star_nM']:.2f} nM, "
          f"Hook50={summary['model_a_midpoint']['Hook50_nM']:.1f} nM")
    print(f"  Model B midpoint: Dmax={summary['model_b_midpoint']['Dmax_pct']:.2f}%, "
          f"DC50={summary['model_b_midpoint']['DC50_nM']:.3f} nM, "
          f"d*={summary['model_b_midpoint']['d_star_nM']:.2f} nM, "
          f"Hook50={summary['model_b_midpoint']['Hook50_nM']:.1f} nM")
    print(f"  Max |Delta| (midpoint, 1000 doses): {max_diff_mid:.3e}")
    print(f"  Max |Delta| (200 paired box draws): {max_diff_paired:.3e}")
    print(f"  4PL DC50 (A vs B): {summary['four_pl_dc50_nM_model_a']:.4f} vs {summary['four_pl_dc50_nM_model_b']:.4f} nM")
    print(f"  Fisher Jacobian singular values on [log(alpha), log(E_total), log(k3), log(k4), f]: {[round(float(x), 6) for x in svals]}")
    print(f"  Effective rank: {summary['fisher_effective_rank_tol_1e8']} / 5  (ridge norm = {ridge_sensitivity:.3e})")


if __name__ == "__main__":
    main()
