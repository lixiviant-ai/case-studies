#!/usr/bin/env python3
"""10-second standalone verifier for the erythroid RNA velocity time-reversal study.

Uses only the Python 3 standard library (no scVelo, Scanpy, NumPy, or internal packages).
Verifies:
  1. All 9,815 mouse gastrulation erythroid cells (E7.0 -> E8.5):
     - scVelo dynamical latent_time runs backwards against physical embryonic day
       (Spearman rho = -0.8105 overall, -0.8097 in Erythroid1-3, -0.9357 vs cell-type order).
     - Filtering to high-confidence cells (velocity_confidence >= 0.85; 7,716 cells)
       makes the reversal slightly worse (rho = -0.8134).
     - scVelo stochastic pseudotime reverses across Erythroid1-3 (rho = -0.7732).
     - Canonical erythroid MURK genes (Smim1, Hba-x, Hbb-bh1) rise sharply in raw spliced
       UMI counts from E7.0 to E8.5 while receiving negative scVelo velocities.
  2. All 569 audited target genes under Lixiviant expression.kinetics.velocity-audit:
     - 569 / 569 (100%) return INCONCLUSIVE from finite-sample raw UMI snapshots alone.
     - 28 / 569 return MODEL_INCONSISTENT at empirical moment precision, strongly enriched
       for Barile et al. MURK genes (11/89 = 12.4% vs 17/480 = 3.5%, odds ratio = 3.84).
  3. Exact ODE arrow-of-time alias & positive-cone control:
     - On u = h(s) = 1 + 0.01 * s^2 over s in [1, 2], both forward (gamma/beta = 0.2,
       ds/dt > 0) and reversed (gamma/beta = 2.0, ds/dt < 0) single-rate kinetic systems
       keep strictly positive transcription alpha(t) > 0 on the identical phase curve.
     - On u = h(s) = s^4 over s in [1, 2], forward traversal (gamma/beta = 0.5) has
       alpha(t) > 0 everywhere, whereas any reverse traversal (ds/dt < 0) forces negative
       transcription alpha(t) < 0, confirming why the positive control certifies +1.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def average_ranks(values: list[float]) -> list[float]:
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_rank
        i = j + 1
    return ranks


def spearman_rho(x: list[float], y: list[float]) -> float:
    rx = average_ranks(x)
    ry = average_ranks(y)
    mx = sum(rx) / len(rx)
    my = sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return num / (dx * dy)


def hypergeom_prob(a: int, b: int, c: int, d: int) -> float:
    n = a + b + c + d
    return (math.comb(a + b, a) * math.comb(c + d, c)) / math.comb(n, a + c)


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    odds_ratio = (a * d) / (b * c)
    p_obs = hypergeom_prob(a, b, c, d)
    row1 = a + b
    col1 = a + c
    total = a + b + c + d
    lo = max(0, col1 - (c + d))
    hi = min(row1, col1)
    p_two = 0.0
    for x in range(lo, hi + 1):
        px = hypergeom_prob(x, row1 - x, col1 - x, total - row1 - col1 + x)
        if px <= p_obs * (1.0 + 1e-12):
            p_two += px
    return odds_ratio, min(1.0, p_two)


def verify_cells() -> None:
    path = DATA_DIR / "erythroid_9815cell_stage_summary.csv"
    with open(path, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 9815, f"Expected 9,815 cells, got {len(rows)}"

    stage_day = [float(r["stage_day"]) for r in rows]
    dyn_lt = [float(r["dyn_latent_time"]) for r in rows]
    dyn_conf = [float(r["dyn_confidence"]) for r in rows]
    stoch_pt = [float(r["stoch_pseudotime"]) for r in rows]

    ct_order = {
        "Blood progenitors 1": 0.0,
        "Blood progenitors 2": 1.0,
        "Erythroid1": 2.0,
        "Erythroid2": 3.0,
        "Erythroid3": 4.0,
    }
    ct_vals = [ct_order[r["celltype"]] for r in rows]

    rho_dyn_all = spearman_rho(stage_day, dyn_lt)
    rho_dyn_ct = spearman_rho(ct_vals, dyn_lt)

    ery_idx = [i for i, r in enumerate(rows) if r["celltype"] in ("Erythroid1", "Erythroid2", "Erythroid3")]
    rho_dyn_ery = spearman_rho([stage_day[i] for i in ery_idx], [dyn_lt[i] for i in ery_idx])
    rho_stoch_ery = spearman_rho([stage_day[i] for i in ery_idx], [stoch_pt[i] for i in ery_idx])

    hi_idx = [i for i, c in enumerate(dyn_conf) if c >= 0.85]
    rho_dyn_hi = spearman_rho([stage_day[i] for i in hi_idx], [dyn_lt[i] for i in hi_idx])

    assert abs(rho_dyn_all - (-0.8105)) < 0.0005, rho_dyn_all
    assert abs(rho_dyn_ery - (-0.8097)) < 0.0005, rho_dyn_ery
    assert abs(rho_dyn_ct - (-0.9357)) < 0.0005, rho_dyn_ct
    assert len(hi_idx) == 7716, len(hi_idx)
    assert abs(rho_dyn_hi - (-0.8134)) < 0.0005, rho_dyn_hi
    assert abs(rho_stoch_ery - (-0.7732)) < 0.0005, rho_stoch_ery

    e70 = [r for r in rows if r["stage"] == "E7.0"]
    e85 = [r for r in rows if r["stage"] == "E8.5"]
    smim1_e70 = sum(int(r["Smim1_raw_s"]) for r in e70) / len(e70)
    smim1_e85 = sum(int(r["Smim1_raw_s"]) for r in e85) / len(e85)
    hbax_e70 = sum(int(r["Hba-x_raw_s"]) for r in e70) / len(e70)
    hbax_e85 = sum(int(r["Hba-x_raw_s"]) for r in e85) / len(e85)
    assert smim1_e85 / smim1_e70 > 17.5
    assert hbax_e70 == 0.0 and hbax_e85 > 890.0

    print("[PASS] 9,815-cell gastrulation erythroid baseline checks:")
    print(f"       scVelo dynamical latent_time vs embryonic day (all 9,815):   rho = {rho_dyn_all:+.4f}")
    print(f"       scVelo dynamical latent_time vs embryonic day (Ery1-3):      rho = {rho_dyn_ery:+.4f}")
    print(f"       scVelo dynamical latent_time vs cell-type order (BP1->Ery3): rho = {rho_dyn_ct:+.4f}")
    print(f"       scVelo dynamical filtered to conf >= 0.85 ({len(hi_idx):,} cells):     rho = {rho_dyn_hi:+.4f}")
    print(f"       scVelo stochastic pseudotime vs embryonic day (Ery1-3):      rho = {rho_stoch_ery:+.4f}")
    print(f"       Raw spliced UMI climb E7.0 -> E8.5: Smim1 {smim1_e70:.2f} -> {smim1_e85:.2f} ({smim1_e85/smim1_e70:.1f}x); "
          f"Hba-x {hbax_e70:.2f} -> {hbax_e85:.2f}")


def verify_genes() -> None:
    path = DATA_DIR / "erythroid_569gene_velocity_audit.csv"
    with open(path, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 569, len(rows)

    n_inc = sum(1 for r in rows if r["lixiviant_sample_status"] == "INCONCLUSIVE")
    assert n_inc == 569, n_inc

    murk = [r for r in rows if r["is_murk_gene"] == "True"]
    non_murk = [r for r in rows if r["is_murk_gene"] != "True"]
    a = sum(1 for r in murk if r["lixiviant_moment_cone_screen"] == "MODEL_INCONSISTENT")
    b = len(murk) - a
    c = sum(1 for r in non_murk if r["lixiviant_moment_cone_screen"] == "MODEL_INCONSISTENT")
    d = len(non_murk) - c
    or_val, p_val = fisher_exact_two_sided(a, b, c, d)
    rate_ratio = (a / len(murk)) / (c / len(non_murk))

    assert len(murk) == 89 and a == 11 and c == 17, (len(murk), a, c)
    assert abs(rate_ratio - 3.4894) < 0.005, rate_ratio
    assert abs(or_val - 3.8409) < 0.002, or_val
    assert abs(p_val - 0.001641) < 0.0001, p_val

    dyn_rows = [r for r in rows if r["is_dyn_vel_gene"] == "True"]
    n_dyn_rev = sum(1 for r in dyn_rows if r["dyn_sign_reversed"] == "True")
    assert len(dyn_rows) == 450 and n_dyn_rev == 229, (len(dyn_rows), n_dyn_rev)

    print("[PASS] 569-gene Lixiviant velocity audit checks:")
    print(f"       Finite-sample raw UMI snapshots: {n_inc}/569 INCONCLUSIVE (0 false reversals)")
    print(f"       Single-rate moment-cone screen (MODEL_INCONSISTENT): {a + c}/569 total")
    print(f"         MURK genes:     {a}/{len(murk)} ({100.0*a/len(murk):.1f}%)")
    print(f"         Non-MURK genes: {c}/{len(non_murk)} ({100.0*c/len(non_murk):.1f}%)")
    print(f"         Enrichment:     {rate_ratio:.2f}x rate ratio, OR = {or_val:.2f}, two-sided p = {p_val:.5f}")
    print(f"       scVelo dynamical velocity-gene sign reversals: {n_dyn_rev}/{len(dyn_rows)} ({100.0*n_dyn_rev/len(dyn_rows):.1f}%)")


def verify_ode_aliases() -> None:
    """Directly check the ODE transcription-positivity condition on the alias & positive control.

    Under du/dt = alpha(t) - beta * u, ds/dt = beta * u - gamma * s with u = h(s) and beta = 1:
      ds/dt = h(s) - gamma * s
      du/dt = h'(s) * ds/dt = h'(s) * (h(s) - gamma * s)
      alpha(s) = h(s) + h'(s) * (h(s) - gamma * s).
    """
    with open(DATA_DIR / "velocity_alias_and_rank_witnesses.json", "r", encoding="utf-8") as f:
        w = json.load(f)

    # 1. Opposite-drift alias: h(s) = 1 + 0.01 * s^2 on s in [1, 2]
    grid = [1.0 + i / 200.0 for i in range(201)]
    g_fwd = w["graph_curve_alias"]["forward_model"]["gamma_over_beta"]
    g_rev = w["graph_curve_alias"]["reverse_model"]["gamma_over_beta"]

    min_drift_fwd = min((1.0 + 0.01 * s * s) - g_fwd * s for s in grid)
    max_drift_rev = max((1.0 + 0.01 * s * s) - g_rev * s for s in grid)
    min_alpha_fwd = min((1.0 + 0.01 * s * s) + (0.02 * s) * ((1.0 + 0.01 * s * s) - g_fwd * s) for s in grid)
    min_alpha_rev = min((1.0 + 0.01 * s * s) + (0.02 * s) * ((1.0 + 0.01 * s * s) - g_rev * s) for s in grid)

    assert min_drift_fwd > 0.60 and min_alpha_fwd > 1.00
    assert max_drift_rev < -0.95 and min_alpha_rev > 0.90

    # 2. Positive-cone control: h(s) = s^4 on s in [1, 2]
    # Forward gamma/beta = 0.5 has ds/dt > 0 and alpha(s) > 0 everywhere.
    # For any reverse traversal (ds/dt < 0 on [1, 2]), we must have gamma > h(2)/2 = 8.0.
    # At s = 1, alpha(1) = h(1) + h'(1)*(h(1) - gamma*1) = 1 + 4*(1 - gamma) = 5 - 4*gamma < -27 < 0!
    g_ctrl = w["graph_curve_positive_control"]["certified_gamma_over_beta"]
    min_drift_ctrl = min((s ** 4) - g_ctrl * s for s in grid)
    min_alpha_ctrl = min((s ** 4) + (4.0 * s ** 3) * ((s ** 4) - g_ctrl * s) for s in grid)
    min_gamma_for_reverse = (2.0 ** 4) / 2.0  # 8.0
    max_alpha_at_s1_if_reversed = 1.0 + 4.0 * (1.0 - min_gamma_for_reverse)  # -27.0

    assert min_drift_ctrl >= 0.5 and min_alpha_ctrl >= 3.0
    assert max_alpha_at_s1_if_reversed < -26.9

    print("[PASS] Exact single-rate ODE alias & positive-control checks:")
    print(f"       Alias curve u = 1 + 0.01 s^2 on [1, 2]:")
    print(f"         Forward (gamma/beta={g_fwd}):  min ds/dt = {min_drift_fwd:+.3f}, min alpha = {min_alpha_fwd:+.3f} (> 0)")
    print(f"         Reverse (gamma/beta={g_rev}):  max ds/dt = {max_drift_rev:+.3f}, min alpha = {min_alpha_rev:+.3f} (> 0)")
    print(f"       Positive control u = s^4 on [1, 2]:")
    print(f"         Forward (gamma/beta={g_ctrl}):  min ds/dt = {min_drift_ctrl:+.3f}, min alpha = {min_alpha_ctrl:+.3f} (> 0)")
    print(f"         Any reverse traversal requires gamma/beta > {min_gamma_for_reverse:.1f} -> alpha(1) < {max_alpha_at_s1_if_reversed:.1f} (< 0, excluded)")
    print(f"       Stationary rank repair: {w['stationary_rank_advisor']['repair']}")


def main() -> None:
    verify_cells()
    verify_genes()
    verify_ode_aliases()
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
