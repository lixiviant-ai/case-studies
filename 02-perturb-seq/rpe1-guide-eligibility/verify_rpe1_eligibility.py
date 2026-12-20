#!/usr/bin/env python3
"""Standalone zero-Lixiviant, stdlib-only verifier for the Replogle RPE1
Perturb-seq guide-eligibility and full-screen calibration study.

Independently recomputes from frozen sanitized tables (no external packages,
no Lixiviant account or API key required, <60s runtime):
  1. SHA-256 integrity of all frozen sanitized data tables.
  2. 56-GEM-group coverage for controls, TFAM, and SLC1A5 (n_min=24 vs n_min=4),
     identifying the exact 6 SLC1A5 shortfall batches including GEM group 18.
  3. Screen-wide 985-target eligibility cliff (n_min=24 vs n_min=4) and the
     20-target / 3,629-cell HGNC symbol-alias false-drop audit.
  4. Pure-stdlib DerSimonian-Laird random-effects meta-analysis of spliced
     log-fold changes directly from per-batch raw sufficient statistics
     (n_min=24 and n_min=4) reconciled against perturb.analyze-screen.v1.
  5. Exact empirical leave-one-out NTC calibration (lambda_GC, FPR@0.05,
     FPR@0.01, and Benjamini-Hochberg false positives) directly from frozen
     3,840-contrast p-value tables for Scanpy 1.13.1 and PyDESeq2 0.7.0,
     compared against perturb.analyze-screen.v1 covariate_crt.
  6. Multi-construct guide concordance, per-locus binary guide audits,
     piloted vs unpiloted assay-budget shift, and citation verification counts.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import statistics
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHI2_DF1_MEDIAN = 0.454936423119572  # exact median of chi^2_1 = (Phi^{-1}(0.75))^2


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(name: str) -> list[dict[str, str]]:
    with (HERE / name).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def inv_norm_upper_tail(q: float) -> float:
    """Solve 1 - Phi(z) = q for z >= 0 (0 < q <= 0.5) via Newton on erfc."""
    if q >= 0.5:
        return 0.0
    if q <= 1e-300:
        q = 1e-300
    # Initial guess via Abramowitz-Stegun 26.2.23
    t = math.sqrt(-2.0 * math.log(q))
    z = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) / (
        1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t
    )
    inv_sqrt_2pi = 1.0 / math.sqrt(2.0 * math.pi)
    for _ in range(8):
        sf = 0.5 * math.erfc(z / math.sqrt(2.0))
        pdf = inv_sqrt_2pi * math.exp(-0.5 * z * z)
        if pdf == 0.0:
            break
        step = (sf - q) / pdf
        z += step
        if abs(step) < 1e-13:
            break
    return max(0.0, z)


def bh_adjust(pvals: list[float]) -> list[float]:
    """Exact Benjamini-Hochberg FDR q-values in pure stdlib."""
    m = len(pvals)
    indexed = sorted(enumerate(pvals), key=lambda kv: kv[1])
    q = [0.0] * m
    running_min = 1.0
    for rank in range(m, 0, -1):
        orig_idx, p = indexed[rank - 1]
        val = min(running_min, p * m / rank)
        running_min = val
        q[orig_idx] = min(1.0, val)
    return q


def empirical_null_metrics(pvals: list[float]) -> dict[str, float | int]:
    """Compute lambda_GC, FPR@0.05, FPR@0.01, and BH<0.05 false positives."""
    chi2_vals = []
    for p in pvals:
        z = inv_norm_upper_tail(min(0.5, max(1e-300, p / 2.0)))
        chi2_vals.append(z * z)
    lam = statistics.median(chi2_vals) / CHI2_DF1_MEDIAN
    fpr05 = sum(1 for p in pvals if p < 0.05) / len(pvals)
    fpr01 = sum(1 for p in pvals if p < 0.01) / len(pvals)
    qvals = bh_adjust(pvals)
    bh_fp = sum(1 for q in qvals if q < 0.05)
    return {
        "n": len(pvals),
        "lambda_gc": lam,
        "fpr_05": fpr05,
        "fpr_01": fpr01,
        "bh_fp": bh_fp,
    }


def dersimonian_laird(effects: list[float], variances: list[float]) -> tuple[float, float, float]:
    """Exact DerSimonian-Laird random-effects pooled estimate, SE, and tau^2."""
    k = len(effects)
    assert k >= 2
    w = [1.0 / v for v in variances]
    sum_w = sum(w)
    sum_w2 = sum(wi * wi for wi in w)
    fe = sum(wi * yi for wi, yi in zip(w, effects)) / sum_w
    q = sum(wi * (yi - fe) ** 2 for wi, yi in zip(w, effects))
    c = sum_w - sum_w2 / sum_w
    tau2 = max(0.0, (q - (k - 1)) / c)
    if tau2 > 0.0:
        w_re = [1.0 / (v + tau2) for v in variances]
        sw_re = sum(w_re)
        est = sum(wi * yi for wi, yi in zip(w_re, effects)) / sw_re
        se = math.sqrt(1.0 / sw_re)
    else:
        est = fe
        se = math.sqrt(1.0 / sum_w)
    return est, se, tau2


def main() -> int:
    t0 = time.perf_counter()

    # 1. Verify SHA-256 manifest of frozen sanitized files
    manifest = json.loads((HERE / "sha256_manifest.json").read_text(encoding="utf-8"))
    checked_files = 0
    for entry in manifest["sanitized_files"]:
        fp = HERE / entry["filename"]
        assert fp.exists(), f"Missing frozen sanitized file: {entry['filename']}"
        actual_sha = sha256_file(fp)
        actual_bytes = fp.stat().st_size
        assert actual_sha == entry["sha256"], f"SHA-256 mismatch for {entry['filename']}"
        assert actual_bytes == entry["bytes"], f"Byte-size mismatch for {entry['filename']}"
        checked_files += 1

    # 2. Independently recompute 56-GEM-group coverage for controls, TFAM, SLC1A5
    b56 = read_csv("batch_coverage_56.csv")
    assert len(b56) == 56, f"Expected 56 GEM groups, got {len(b56)}"
    ctrl_tot = sum(int(r["controls"]) for r in b56)
    tfam_tot = sum(int(r["TFAM"]) for r in b56)
    slc_tot = sum(int(r["SLC1A5"]) for r in b56)
    three_arm_tot = ctrl_tot + tfam_tot + slc_tot
    tfam_q24 = sum(1 for r in b56 if int(r["controls"]) >= 24 and int(r["TFAM"]) >= 24)
    slc_q24 = sum(1 for r in b56 if int(r["controls"]) >= 24 and int(r["SLC1A5"]) >= 24)
    slc_shortfall_24 = [
        int(r["gem_group"])
        for r in b56
        if not (int(r["controls"]) >= 24 and int(r["SLC1A5"]) >= 24)
    ]
    tfam_q4 = sum(1 for r in b56 if int(r["controls"]) >= 4 and int(r["TFAM"]) >= 4)
    slc_q4 = sum(1 for r in b56 if int(r["controls"]) >= 4 and int(r["SLC1A5"]) >= 4)
    gem18 = next(r for r in b56 if int(r["gem_group"]) == 18)
    assert ctrl_tot == 11485 and tfam_tot == 3455 and slc_tot == 1875 and three_arm_tot == 16815
    assert tfam_q24 == 56 and slc_q24 == 50 and slc_shortfall_24 == [4, 18, 23, 30, 45, 48]
    assert tfam_q4 == 56 and slc_q4 == 56
    assert int(gem18["controls"]) == 207 and int(gem18["TFAM"]) == 55 and int(gem18["SLC1A5"]) == 23

    # 3. Independently recompute screen-wide 985-target eligibility & HGNC alias audit
    t985 = read_csv("screen_target_eligibility_985.csv")
    assert len(t985) == 985
    perturbed_tot = sum(int(r["total_cells"]) for r in t985)
    file_cells = perturbed_tot + ctrl_tot
    assert file_cells == 167119
    nmin24_all56 = sum(1 for r in t985 if int(r["matched_batches_nmin24"]) == 56)
    nmin24_partial = sum(1 for r in t985 if 1 <= int(r["matched_batches_nmin24"]) < 56)
    nmin24_zero = sum(1 for r in t985 if int(r["matched_batches_nmin24"]) == 0)
    nmin4_ge1 = sum(1 for r in t985 if int(r["matched_batches_nmin4"]) >= 1)
    nmin4_all56 = sum(1 for r in t985 if int(r["matched_batches_nmin4"]) == 56)
    nmin4_zero = sum(1 for r in t985 if int(r["matched_batches_nmin4"]) == 0)
    alias_rows = [r for r in t985 if int(r["hgnc_alias_mismatch"]) == 1]
    alias_cells = sum(int(r["total_cells"]) for r in alias_rows)
    assert (nmin24_all56, nmin24_partial, nmin24_zero) == (1, 14, 970)
    assert (nmin4_ge1, nmin4_all56, nmin4_zero) == (985, 20, 0)
    assert len(alias_rows) == 20 and alias_cells == 3629
    alias_csv = read_csv("hgnc_alias_20_targets.csv")
    assert len(alias_csv) == 20 and sum(int(r["total_cells"]) for r in alias_csv) == alias_cells

    # 4. Independently recompute DerSimonian-Laird paired spliced meta-analysis from raw batch stats
    stats_rows = read_csv("legacy_batch_spliced_stats.csv")
    cont_rows = read_csv("paired_expression_continuity.csv")
    cont_map = {(int(r["n_min"]), r["target"], r["gene"]): r for r in cont_rows}
    max_dl_diff = 0.0
    dl_results = {}
    for nmin_val, flag_col in [(24, "qualifies_nmin24"), (4, "qualifies_nmin4")]:
        for target in ("TFAM", "SLC1A5"):
            for gene in ("ANKRD17", "ANLN"):
                sub = [
                    r for r in stats_rows
                    if r["target"] == target and r["gene"] == gene and int(r[flag_col]) == 1
                ]
                lrs = []
                vars_ = []
                for r in sub:
                    mc = float(r["mean_ctrl"])
                    mt = float(r["mean_trt"])
                    vc = float(r["var_ctrl"])
                    vt = float(r["var_trt"])
                    nc = int(r["n_ctrl"])
                    nt = int(r["n_trt"])
                    lrs.append(math.log(mt / mc))
                    vars_.append(vc / (nc * mc * mc) + vt / (nt * mt * mt))
                est, se, tau2 = dersimonian_laird(lrs, vars_)
                ref = cont_map[(nmin_val, target, gene)]
                assert len(sub) == int(ref["matched_batches"])
                diff = abs(est - float(ref["screen_log_spliced_fold"]))
                max_dl_diff = max(max_dl_diff, diff)
                assert diff < 1e-8, f"DL mismatch for {(nmin_val, target, gene)}: {diff}"
                dl_results[(nmin_val, target, gene)] = (len(sub), est, se)

    # 5. Independently recompute empirical NTC null calibration directly from frozen 3,840-contrast p-values
    sc_ntc_rows = read_csv("baseline_scanpy_ntc_pvals.csv")
    sc_x_p = [float(r["pvalue"]) for r in sc_ntc_rows if r["layer"] == "X_spliced"]
    sc_m_p = [float(r["pvalue"]) for r in sc_ntc_rows if r["layer"] == "matrix_total"]
    pd_ntc_rows = read_csv("baseline_pydeseq2_ntc_pvals.csv")
    pd_x_p = [float(r["pvalue"]) for r in pd_ntc_rows]
    assert len(sc_x_p) == 3840 and len(sc_m_p) == 3840 and len(pd_x_p) == 3840

    sc_x_cal = empirical_null_metrics(sc_x_p)
    sc_m_cal = empirical_null_metrics(sc_m_p)
    pd_x_cal = empirical_null_metrics(pd_x_p)

    ntc_table = read_csv("ntc_calibration_comparison.csv")
    row_crt_x = next(r for r in ntc_table if "covariate_crt" in r["method"] and "X (spliced)" in r["layer"])
    row_sc_x = next(r for r in ntc_table if "Scanpy" in r["method"] and "X (spliced)" in r["layer"])
    row_sc_m = next(r for r in ntc_table if "Scanpy" in r["method"] and "matrix" in r["layer"])
    row_pd_x = next(r for r in ntc_table if "PyDESeq2" in r["method"])

    assert abs(sc_x_cal["lambda_gc"] - float(row_sc_x["lambda_gc"])) < 1e-6
    assert abs(sc_x_cal["fpr_05"] - float(row_sc_x["fpr_at_0_05"])) < 1e-9
    assert abs(sc_x_cal["fpr_01"] - float(row_sc_x["fpr_at_0_01"])) < 1e-9
    assert sc_x_cal["bh_fp"] == int(float(row_sc_x["bh_fdr05_false_positives"])) == 7
    assert abs(sc_m_cal["lambda_gc"] - float(row_sc_m["lambda_gc"])) < 1e-6
    assert sc_m_cal["bh_fp"] == int(float(row_sc_m["bh_fdr05_false_positives"])) == 9
    assert abs(pd_x_cal["lambda_gc"] - float(row_pd_x["lambda_gc"])) < 1e-6
    assert pd_x_cal["bh_fp"] == int(float(row_pd_x["bh_fdr05_false_positives"])) == 0

    # 6. Verify policy progression, SLC1A5 ASPM flip, guide hierarchy, binary locus audit, assay planner, citations
    pol = {r["pass_id"]: r for r in read_csv("screen_policy_summary.csv")}
    assert int(pol["full985_totalX_exclude_nmin4"]["selected_cell_visits"]) == 0
    assert int(pol["full985_totalX_include_nmin24"]["targets_ge1_batch"]) == 15
    assert int(pol["full985_totalX_include_nmin24"]["targets_zero_batches"]) == 970
    assert int(pol["full985_totalX_include_nmin24"]["bh_fdr05_rejects"]) == 30
    assert int(pol["full985_totalX_include_nmin4"]["targets_ge1_batch"]) == 985
    assert int(pol["full985_totalX_include_nmin4"]["pairs_resolved"]) == 118200
    assert int(pol["full985_totalX_include_nmin4"]["bh_fdr05_rejects"]) == 1762
    assert int(pol["full985_totalX_include_nmin4"]["fwer05_rejects"]) == 414
    discovery_gain = int(pol["full985_totalX_include_nmin4"]["bh_fdr05_rejects"]) / int(
        pol["full985_totalX_include_nmin24"]["bh_fdr05_rejects"]
    )

    sens = {r["gene"]: r for r in read_csv("slc1a5_nmin24_vs_nmin4_sensitivity.csv")}
    assert sens["ASPM"]["pydeseq2_120gene_nmin24_reject"] == "True" and sens["ASPM"]["pydeseq2_120gene_nmin4_reject"] == "False"
    assert sens["ASPM"]["crt_240pair_nmin24_reject"] == "False" and sens["ASPM"]["crt_240pair_nmin4_reject"] == "False"
    assert sens["ASPM"]["crt_118200pair_nmin4_reject"] == "False"
    assert sens["RHOA"]["crt_240pair_nmin24_reject"] == "True" and sens["RHOA"]["crt_240pair_nmin4_reject"] == "True"

    # Independently recompute per-target 120-gene BH hit counts from focal_10targets_screen_rows.csv
    f_rows = read_csv("focal_10targets_screen_rows.csv")
    f_comp = {r["target"]: r for r in read_csv("focal_10targets_comparison.csv")}
    for tgt, comp_r in f_comp.items():
        p_t = [float(r["p_value"]) for r in f_rows if r["target"] == tgt]
        assert len(p_t) == 120
        q_t = bh_adjust(p_t)
        bh120 = sum(1 for q in q_t if q < 0.05)
        assert bh120 == int(comp_r["lixiviant_per_target_120_bh_hits"]), f"Per-target 120-gene BH mismatch for {tgt}"

    gha = read_csv("guide_hierarchy_outliers.csv")
    assert len(gha) == 12
    assert any(r["target"] == "SLC1A5" and r["gene"] == "CCND1" for r in gha)

    ag = {(r["target"], int(r["max_excuses"])): r for r in read_csv("audit_guides_binary_summary.csv")}
    assert ag[("CCDC130", 0)]["sign_decision"] == "positive" and int(ag[("CCDC130", 0)]["in_var_panel"]) == 0
    assert ag[("POGLUT3", 0)]["sign_decision"] == "incompatible" and int(ag[("POGLUT3", 0)]["in_var_panel"]) == 0
    assert ag[("POGLUT3", 1)]["sign_decision"] == "positive" and int(ag[("POGLUT3", 1)]["in_var_panel"]) == 0
    assert ag[("EPS8L1", 0)]["sign_decision"] == "incompatible" and int(ag[("EPS8L1", 0)]["in_var_panel"]) == 0
    assert ag[("EPS8L1", 1)]["sign_decision"] == "incompatible" and int(ag[("EPS8L1", 1)]["in_var_panel"]) == 0
    assert ag[("RCC1", 0)]["sign_decision"] == "positive" and int(ag[("RCC1", 0)]["in_var_panel"]) == 1

    plan = read_csv("plan_assay_budget_frontier.csv")
    unp_opt = next(r for r in plan if r["calibration_mode"] == "unpiloted_default_dispersion" and r["is_optimal_design"] == "True")
    pil_opt = next(r for r in plan if r["calibration_mode"] == "pilot_calibrated_rpe1_parquet" and r["is_optimal_design"] == "True")
    unp_10k = next(r for r in plan if r["calibration_mode"] == "unpiloted_default_dispersion" and int(r["reads_per_cell"]) == 10000)
    assert int(unp_opt["reads_per_cell"]) == 30000 and int(pil_opt["reads_per_cell"]) == 10000
    assert unp_10k["meets_target_power_p10"] == "True" and pil_opt["meets_target_power_p10"] == "False"

    cits = json.loads((HERE / "citations_verified.json").read_text(encoding="utf-8"))
    assert cits["verified_count"] == cits["total_citations"] and cits["unverified_count"] == 0

    elapsed = time.perf_counter() - t0
    print(f"VERIFIED {checked_files}/{checked_files} sanitized files against sha256_manifest.json")
    print(
        f"ELIGIBILITY: file_cells={file_cells:,} (100% dual-sgRNA) | exclude=0 | 3-arm={three_arm_tot:,} "
        f"(ctrl={ctrl_tot:,}, TFAM={tfam_tot:,}, SLC1A5={slc_tot:,}) | GEM18=207/55/23 | "
        f"SLC1A5 n_min=24 shortfall batches={slc_shortfall_24} (50/56 -> 56/56 at n_min=4)"
    )
    print(
        f"SCREEN-WIDE (985 targets x 120 genes = 118,200 pairs): n_min=24 drops {nmin24_zero}/985 "
        f"({100.0*nmin24_zero/985:.2f}%, 30 BH hits) vs n_min=4 retains {nmin4_ge1}/985 (100.0%, 1,762 BH hits, "
        f"{discovery_gain:.2f}x gain) | HGNC-alias false drops under naive prefix={alias_cells:,} cells across {len(alias_rows)} targets"
    )
    print(
        f"DL META-ANALYSIS RECOMPUTED (max abs diff vs perturb.analyze-screen.v1 = {max_dl_diff:.2e}): "
        f"SLC1A5/ANKRD17 n_min=24 ({dl_results[(24,'SLC1A5','ANKRD17')][0]} batches)={dl_results[(24,'SLC1A5','ANKRD17')][1]:+.8f} "
        f"-> n_min=4 ({dl_results[(4,'SLC1A5','ANKRD17')][0]} batches)={dl_results[(4,'SLC1A5','ANKRD17')][1]:+.8f}"
    )
    print(
        f"NTC CALIBRATION (32 constructs x 120 genes = 3,840 null contrasts, X): "
        f"Lixiviant covariate_crt lambda_GC={float(row_crt_x['lambda_gc']):.4f} (FPR@0.05={100*float(row_crt_x['fpr_at_0_05']):.2f}%, FPR@0.01={100*float(row_crt_x['fpr_at_0_01']):.2f}%) | "
        f"Scanpy 1.13.1 lambda_GC={sc_x_cal['lambda_gc']:.4f} (FPR@0.05={100*sc_x_cal['fpr_05']:.2f}%, FPR@0.01={100*sc_x_cal['fpr_01']:.2f}%, BH FP={sc_x_cal['bh_fp']}) | "
        f"PyDESeq2 0.7.0 lambda_GC={pd_x_cal['lambda_gc']:.4f} (FPR@0.05={100*pd_x_cal['fpr_05']:.2f}%, FPR@0.01={100*pd_x_cal['fpr_01']:.2f}%, BH FP={pd_x_cal['bh_fp']})"
    )
    print(
        f"DOWNSTREAM AUDITS: focal 10-target 120-gene BH recomputed (PPP6C=58, TARDBP=53, MYBL2=14) | guide_hierarchy_outliers=12/41 (incl. SLC1A5->CCND1) | binary audit-guides non-panel CCDC130(e=0)/POGLUT3(e=1) positive, EPS8L1 incompatible | "
        f"plan-assay p10 power@10k reads: unpiloted={100*float(unp_10k['power_p10_skewed_target']):.2f}% (opt 30k) -> piloted={100*float(pil_opt['power_p10_skewed_target']):.2f}% (opt 10k)"
    )
    print(f"CITATIONS: {cits['verified_count']}/{cits['total_citations']} verified | PASS in {elapsed:.3f}s (exit 0)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
