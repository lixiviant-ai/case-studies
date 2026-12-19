#!/usr/bin/env python3
"""Standalone objective-gap verifier for PyDESeq2 0.7.0 dispersion and shrinkage checks.

Requires only Python 3, NumPy, and SciPy (no PyDESeq2 installation or API key needed).
Evaluates the exact published Cox-Reid dispersion log-likelihood and adaptive Cauchy
(apeGLM) shrinkage log-posterior on frozen public counts from airway (GSE52778),
Bottomly (SRP004777), and pasilla (GSE18508), comparing Point A (default PyDESeq2 0.7.0
output) against Point B (global optimum of the identical declared objective).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import gammaln


def nb_nll(counts: np.ndarray, mu: np.ndarray, alpha: float) -> float:
    """Exact negative binomial negative log-likelihood matching PyDESeq2 (Love et al. 2014)."""
    r = 1.0 / alpha
    return float(
        np.sum(
            -gammaln(counts + r)
            + gammaln(r)
            + gammaln(counts + 1.0)
            - counts * np.log(alpha * mu / (1.0 + alpha * mu))
            - r * np.log(1.0 / (1.0 + alpha * mu))
        )
    )


def cr_dispersion_loss(
    log_alpha: float,
    counts: np.ndarray,
    mu: np.ndarray,
    design: np.ndarray,
    fitted_disp: float | None = None,
    prior_disp_var: float | None = None,
) -> float:
    """Cox-Reid adjusted negative log-likelihood, plus optional log-normal MAP prior."""
    alpha = float(np.exp(log_alpha))
    w = mu / (1.0 + mu * alpha)
    cr = 0.5 * float(np.linalg.slogdet((design.T * w) @ design)[1])
    prior = 0.0
    if fitted_disp is not None and prior_disp_var is not None:
        prior = (log_alpha - np.log(fitted_disp)) ** 2 / (2.0 * prior_disp_var)
    return nb_nll(counts, mu, alpha) + cr + prior


def global_opt_1d_dispersion(
    counts: np.ndarray,
    mu: np.ndarray,
    design: np.ndarray,
    fitted_disp: float | None = None,
    prior_disp_var: float | None = None,
    min_disp: float = 1e-8,
    max_disp: float = 10.0,
) -> tuple[float, float]:
    """Grid-bracketed bounded global minimization in log-dispersion."""
    grid = np.linspace(np.log(min_disp), np.log(max_disp), 200)
    vals = [
        cr_dispersion_loss(la, counts, mu, design, fitted_disp, prior_disp_var)
        for la in grid
    ]
    k = int(np.argmin(vals))
    lo = grid[max(0, k - 1)]
    hi = grid[min(len(grid) - 1, k + 1)]
    res = minimize_scalar(
        lambda la: cr_dispersion_loss(la, counts, mu, design, fitted_disp, prior_disp_var),
        bounds=(lo, hi),
        method="bounded",
        options={"xatol": 1e-12},
    )
    if res.fun <= vals[k]:
        return float(np.exp(res.x)), float(res.fun)
    return float(np.exp(grid[k])), float(vals[k])


def cauchy_neg_log_posterior(
    beta: np.ndarray,
    design: np.ndarray,
    counts: np.ndarray,
    disp: float,
    offset: np.ndarray,
    coeff_idx: int,
    prior_scale: float,
    prior_no_shrink_scale: float = 15.0,
) -> tuple[float, np.ndarray]:
    """Exact adaptive Cauchy (apeGLM) negative log-posterior matching PyDESeq2 nbinomFn."""
    r = 1.0 / disp
    p = design.shape[1]
    sm = np.zeros(p)
    sm[coeff_idx] = 1.0
    nsm = 1.0 - sm
    xb = design @ beta
    eta = xb + offset
    log_term = np.logaddexp(eta, np.log(r))
    nll = -float(np.sum(counts * eta - (counts + r) * log_term))
    nprior = float(
        0.5 * np.sum((beta * nsm) ** 2) / (prior_no_shrink_scale ** 2)
        + np.log(prior_scale ** 2 + beta[coeff_idx] ** 2)
    )
    frac = np.exp(eta - log_term)
    grad_nll = -(design.T @ (counts - (counts + r) * frac))
    grad_prior = (beta * nsm) / (prior_no_shrink_scale ** 2) + (
        2.0 * beta * sm / (prior_scale ** 2 + beta[coeff_idx] ** 2)
    )
    return nll + nprior, grad_nll + grad_prior


def main() -> None:
    inputs_path = Path(__file__).resolve().parent / "results" / "spotlight_inputs.json"
    data = json.loads(inputs_path.read_text(encoding="utf-8"))
    ver = data.get("pydeseq2_version", "0.7.0")

    print("=" * 84)
    print(f"PyDESeq2 {ver} Objective-Gap Independent Verification (NumPy + SciPy only)")
    print("=" * 84)

    # 1. Genewise 1e-8 boundary lock-in on airway (GSE52778, 16,139 genes)
    air = data["airway_16139"]
    dm_air = np.asarray(air["design"], dtype=float)
    pv_air = float(air["prior_disp_var"])

    print(f"\n[1] Genewise Dispersion Boundary Lock-In (airway GSE52778, PyDESeq2 {ver}, conv=True)")
    for sym in ("ARHGEF40", "HSD11B2"):
        g = air["genes"][sym]
        y = np.asarray(g["counts"], dtype=float)
        mu = np.asarray(g["mu_hat"], dtype=float)
        base_a = float(g["genewise_disp"])
        base_loss = cr_dispersion_loss(np.log(base_a), y, mu, dm_air)
        opt_a, opt_loss = global_opt_1d_dispersion(y, mu, dm_air)
        gap = base_loss - opt_loss
        assert g["gw_conv"] is True and base_a <= 1e-7 and gap > 2.0
        print(f"  {sym} ({g['gene_id']}) [converged={g['gw_conv']}]:")
        print(f"    Point A (PyDESeq2 {ver}): alpha = {base_a:.4e} | CR neg log-lik = {base_loss:8.4f} (dropped from prior < 1e-6)")
        print(f"    Point B (Global CR):     alpha = {opt_a:.4e} | CR neg log-lik = {opt_loss:8.4f} (retained in prior)")
        print(f"    Improvement: Delta log-lik = +{gap:.4f} (dispersion ratio = {opt_a/base_a:,.0f}x)")

    # Confirm SNX1 MAP prior-drop was fixed in 0.6.0/0.7.0
    snx = air["genes"]["SNX1"]
    y_snx = np.asarray(snx["counts"], dtype=float)
    mu_snx = np.asarray(snx["mu_hat"], dtype=float)
    opt_snx_a, opt_snx_f = global_opt_1d_dispersion(y_snx, mu_snx, dm_air, snx["fitted_disp"], pv_air)
    cur_snx_f = cr_dispersion_loss(np.log(snx["map_disp"]), y_snx, mu_snx, dm_air, snx["fitted_disp"], pv_air)
    legacy_snx_f = cr_dispersion_loss(np.log(1e-8), y_snx, mu_snx, dm_air, snx["fitted_disp"], pv_air)
    assert cur_snx_f - opt_snx_f < 1e-3, f"Expected SNX1 MAP resolved in {ver}"
    print(f"\n[2] Legacy Prior-Drop Check: SNX1 ({snx['gene_id']}) in PyDESeq2 {ver} vs. 0.5.4")
    print(f"    PyDESeq2 {ver} MAP: alpha = {snx['map_disp']:.4e} | gap vs. global MAP = {cur_snx_f - opt_snx_f:.6f} | padj = {snx['padj_070']:.4f} (resolved)")
    print(f"    Legacy 0.5.4 fallback at 1e-8: Delta log-posterior = +{legacy_snx_f - opt_snx_f:.4f} (fixed in 0.6.0+)")

    # 3. Bimodal Adaptive Cauchy (apeGLM) Shrinkage Traps on Bottomly & pasilla
    print(f"\n[3] Bimodal Adaptive Cauchy (apeGLM) Shrinkage Traps (PyDESeq2 {ver}, conv=True, padj < 0.05)")
    for ds_key, ds_label, syms in [
        ("bottomly", "Bottomly (SRP004777, N=11,870)", ("Lypd2", "Fgl1")),
        ("pasilla", "pasilla (GSE18508, N=9,921)", ("comm3", "CG18128")),
    ]:
        ds = data[ds_key]
        dm = np.asarray(ds["design"], dtype=float)
        off = np.log(np.asarray(ds["size_factors"], dtype=float))
        cidx = int(ds["coeff_idx"])
        pscale = float(ds["prior_scale"])
        for sym in syms:
            g = ds["genes"][sym]
            y = np.asarray(g["counts"], dtype=float)
            disp = float(g["disp"])
            b_base = np.asarray(g["beta_base"], dtype=float)
            b_mle = np.asarray(g["beta_mle"], dtype=float)
            f_base, grad_base = cauchy_neg_log_posterior(b_base, dm, y, disp, off, cidx, pscale)
            best_f, best_b = f_base, b_base.copy()
            for start in (b_mle, b_mle * 0.5, np.zeros_like(b_mle)):
                r = minimize(
                    lambda b: cauchy_neg_log_posterior(b, dm, y, disp, off, cidx, pscale),
                    start,
                    jac=True,
                    method="BFGS",
                    options={"gtol": 1e-11, "maxiter": 500},
                )
                if r.fun < best_f:
                    best_f, best_b = float(r.fun), r.x.copy()
            gap = f_base - best_f
            lfc_a = float(b_base[cidx] / np.log(2.0))
            lfc_b = float(best_b[cidx] / np.log(2.0))
            assert g["conv"] is True and gap > 0.45
            assert abs(lfc_a) < 1.0 and abs(lfc_b) >= 1.0
            print(f"  {sym} ({g['gene_id']}) [{ds_label}, padj={g['padj']:.4f}, conv={g['conv']}]:")
            print(f"    Point A (PyDESeq2 {ver}): shrunken log2FC = {lfc_a:+.4f} (|LFC| < 1)  | neg log-post = {f_base:8.4f} | ||grad|| = {np.linalg.norm(grad_base):.2e}")
            print(f"    Point B (Global MAP):    shrunken log2FC = {lfc_b:+.4f} (|LFC| >= 1) | neg log-post = {best_f:8.4f}")
            print(f"    Improvement: Delta log-posterior = +{gap:.4f} (flips |shrunken log2FC| >= 1 filter)")

    print("\nALL OBJECTIVE-GAP CHECKS PASSED (zero discrepancies).")


if __name__ == "__main__":
    main()
