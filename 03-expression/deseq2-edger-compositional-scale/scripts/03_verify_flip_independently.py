"""Standalone 5-second zero-Lixiviant verifier for GSE155000 NGP compositional sign inversions.

Requires only Python 3 standard library (no R, no Bioconductor, no API key).
Reads the compact raw-count excerpt (15 spotlight endogenous genes + 21 detected pre-lysis ERCCs)
and the default endogenous DESeq2 size factors from results/, then independently checks:
  1. Exact median-of-ratios pre-lysis ERCC size factors and 2.78x (-1.477 log2) global mRNA collapse
     with 21/21 detected ERCC spike-ins shifting negative.
  2. Exact default vs. pre-lysis ERCC log2 fold-change sign inversions on EEF1A1, TP53, BRD4,
     EP300, RPL3, and B2M — and exact collapse of housekeeping genes ACTB, GAPDH, RPLP0, HPRT1.
  3. Exact unanchored +-2x sensitivity window flagging every inverted spotlight gene without
     seeing a single ERCC count, while leaving CRABP2, FN1, MYCN, and PHOX2B sign-locked.
  4. Exact propagation of observed biological-replicate ERCC uncertainty (+-0.362 log2) leaving
     RARA crossing close to zero while keeping all six spotlight inversions strictly negative.
"""
from __future__ import annotations

import csv
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"


def median_of_ratios(rows: list[list[float]]) -> list[float]:
    n_samples = len(rows[0])
    log_rows = [[math.log(x) for x in r] for r in rows if all(x > 0 for x in r)]
    sfs = []
    for j in range(n_samples):
        ratios = [lr[j] - sum(lr) / n_samples for lr in log_rows]
        sfs.append(math.exp(statistics.median(ratios)))
    return sfs


def mean_lfc(counts: list[float], sfs: list[float]) -> float:
    norm = [c / s for c, s in zip(counts, sfs)]
    m_dmso = sum(norm[:3]) / 3.0
    m_atra = sum(norm[3:]) / 3.0
    return math.log2(m_atra / m_dmso)


def main() -> None:
    summary = json.loads((RES / "summary_metrics.json").read_text(encoding="utf-8"))
    ngp = summary["primary_dataset"]["cell_lines"]["NGP"]
    sf_def_map = ngp["deseq2_default_size_factors"]

    samples = [
        "NGP_DMSO_1", "NGP_DMSO_2", "NGP_DMSO_3",
        "NGP_ATRA_1", "NGP_ATRA_2", "NGP_ATRA_3",
    ]
    sf_def = [sf_def_map[s] for s in samples]

    endo_counts: dict[str, list[float]] = {}
    ercc_counts: dict[str, list[float]] = {}
    with (RES / "ngp_spotlight_and_ercc_counts.csv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            vals = [float(row[s]) for s in samples]
            if row["feature_type"] == "ERCC":
                ercc_counts[row["feature"]] = vals
            else:
                endo_counts[row["feature"]] = vals

    # 1. Independently recompute exact pre-lysis ERCC median-of-ratios size factors
    sf_ercc = median_of_ratios(list(ercc_counts.values()))
    ratios = [d / e for d, e in zip(sf_def, sf_ercc)]
    log_ratios = [math.log2(r) for r in ratios]
    gm_shift_log2 = sum(log_ratios[3:]) / 3.0 - sum(log_ratios[:3]) / 3.0
    gm_shift_factor = 2.0 ** gm_shift_log2

    # Per-ERCC implied shift
    ercc_shifts = []
    for tid, vals in sorted(ercc_counts.items()):
        norm_def = [v / s for v, s in zip(vals, sf_def)]
        ercc_shifts.append(math.log2((sum(norm_def[:3]) / 3.0) / (sum(norm_def[3:]) / 3.0)))
    n_neg = sum(1 for x in ercc_shifts if x < 0)

    # Pooled two-sample t 95% CI on replicate log2(sf_def / sf_ercc) (df = 4, t_0.975,4 = 2.776445)
    v_dmso = statistics.variance(log_ratios[:3])
    v_atra = statistics.variance(log_ratios[3:])
    se_diff = math.sqrt((v_dmso + v_atra) / 3.0)
    ci95_hw = 2.7764451051977987 * se_diff

    print("=== GSE155000 NGP Independent Compositional Scale Check ===")
    print(f"Detected pre-lysis ERCC spike-ins : {len(ercc_counts)} ({n_neg}/{len(ercc_counts)} shift negative)")
    print(f"Global mRNA per-cell shift        : {gm_shift_factor:.4f}x ({gm_shift_log2:+.3f} log2, 2.78x drop)")
    print(f"Per-ERCC median shift (range)     : {statistics.median(ercc_shifts):+.3f} log2 ([{min(ercc_shifts):+.2f}, {max(ercc_shifts):+.2f}])")
    print(f"Replicate 95% t-CI half-width     : +-{ci95_hw:.3f} log2 ([{gm_shift_log2 - ci95_hw:+.3f}, {gm_shift_log2 + ci95_hw:+.3f}])\n")

    assert len(ercc_counts) == 21 and n_neg == 21, "All 21 ERCCs must indicate global mRNA drop"
    assert abs(gm_shift_log2 - (-1.4773)) < 0.002, f"Unexpected global shift {gm_shift_log2}"
    assert abs(ci95_hw - 0.3621) < 0.002, f"Unexpected CI half-width {ci95_hw}"

    print(f"{'Gene':8s} {'Default LFC':>11s} {'+-2x Window':>17s} {'ERCC LFC':>10s} {'ERCC 95% CI':>17s}  Check")
    print("-" * 82)
    inverted_targets = ["EEF1A1", "TP53", "BRD4", "EP300", "RPL3", "B2M"]
    housekeeping = ["ACTB", "RPLP0", "GAPDH", "HPRT1"]
    locked_up = ["CRABP2", "FN1"]
    locked_dn = ["PHOX2B", "MYCN"]

    for g in locked_up + ["RARA"] + inverted_targets + housekeeping + locked_dn:
        lfc_def = mean_lfc(endo_counts[g], sf_def)
        lfc_ercc = mean_lfc(endo_counts[g], sf_ercc)
        lo_2x, hi_2x = lfc_def - 1.0, lfc_def + 1.0
        lo_ci, hi_ci = lfc_ercc - ci95_hw, lfc_ercc + ci95_hw
        crosses_2x = lo_2x <= 0.0 <= hi_2x

        if g in inverted_targets:
            assert lfc_def > 0.2 and lfc_ercc < -0.8, f"Expected sign inversion on {g}"
            assert crosses_2x, f"Expected +-2x window to flag {g}"
            assert hi_ci < -0.45, f"Expected ERCC 95% CI strictly negative on {g}"
            status = "INVERTED (flagged at +-2x; settled DOWN)"
        elif g in housekeeping:
            assert lfc_ercc < -1.4, f"Expected housekeeping drop on {g}"
            status = "HOUSEKEEPING COLLAPSE"
        elif g == "RARA":
            assert lfc_def > 1.9 and 0.4 < lfc_ercc < 0.6 and lo_ci < 0.15
            status = "UNRESOLVED under ERCC scatter"
        elif g in locked_up:
            assert not crosses_2x and lo_ci > 5.0
            status = "SIGN-LOCKED UP"
        else:
            assert not crosses_2x and hi_ci < -4.0
            status = "SIGN-LOCKED DOWN"

        print(
            f"{g:8s} {lfc_def:+11.3f} [{lo_2x:+6.2f}, {hi_2x:+6.2f}] "
            f"{lfc_ercc:+10.3f} [{lo_ci:+6.2f}, {hi_ci:+6.2f}]  {status}"
        )

    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
