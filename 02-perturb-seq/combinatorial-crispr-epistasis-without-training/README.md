# Isolating True Genetic Epistasis in Double-CRISPR Perturb-seq Without Training a Neural Model

Companion verification kit for the Lixiviant analysis at https://lixiviant.ai/analyses/combinatorial-crispr-epistasis-without-training/.

## Quick Verification (< 1 second, Python 3 stdlib only)

```bash
python verify_norman_epistasis.py
```

`verify_norman_epistasis.py` requires **zero external packages** and independently verifies every quantitative claim directly from `inputs/state_counts.tsv`, `inputs/requests/*.json`, and `results/*.csv`:

1. **Exact rational request integrity:** All 17 public `request.json` payloads match the integer cell counts in `inputs/state_counts.tsv`, use exact reduced rational strings summing identically to `1` (`Fraction(1, 1)`), and carry strictly positive baseline occupancy.
2. **Matched simplex validity:** Across all 119 evaluable Norman et al. (2019) double-CRISPRa pairs, Raw Linear addition yields a valid probability distribution on only 12 of 119 (10.1%; 107/119 out-of-bounds, including 127.3% on CEBPE + CEBPA and 102.8% on CEBPE + CEBPB), whereas Lixiviant `perturb.compose-stationary.v1` returns verified distributions on 111 of 119 (93.3%) and flags 8 of 119 upfront as incompatible with a nonnegative single-source additive steady state (6 of those 8 show strong wet-lab growth epistasis, |e-map| ≥ 3.78). Restricted to the exact same 111 matched pairs, Raw Linear violates [0, 1] on 99 of 111 (89.2%) versus 0 of 111 (0.0%) for Lixiviant.
3. **Zero-training accuracy & non-epistatic calibration:** Across the 111 matched pairs, Lixiviant achieves lower median Total Variation error (0.177) than Raw Linear (0.246, winning 79/111), Clipped & Renormalized Linear (0.219, winning 72/111), and Softmax / CLR log-odds addition (0.226, winning 76/111), and cuts median TV error in half on Norman et al.’s non-interacting pairs (0.115 vs. 0.251 / 0.226 / 0.291, N = 24).
4. **Independent wet-lab growth epistasis correlation:** Once progenitor-pool saturation is accounted for, Lixiviant’s state-space residual correlates positively with Norman et al.’s orthogonal pooled-growth e-map (|e-map|, Spearman ρ = +0.354, N = 103), whereas Raw Linear (+0.001), Clipped (+0.037), and Softmax (−0.051) show zero correlation.
5. **Simultaneous perturbation-sensitivity bands:** On distinct-source pairs with growth e-map scores (N = 38), breaking Lixiviant’s nominal ±1% (r = 0.010) simultaneous sensitivity band beyond measured 95% CI is 5.67× enriched for strong wet-lab growth epistasis (|e-map| ≥ 3: 17/20 [85.0%] vs. 9/18 [50.0%], Fisher exact p = 0.0238), while DUSP9 + MAPK1 and DUSP9 + KLF1 break even the wider ±2% (r = 0.020) simultaneous band.

## Contents

| Path | Description |
| --- | --- |
| `verify_norman_epistasis.py` | Zero-dependency Python 3 verifier checking all benchmark tables, correlations, and anchor regimes |
| `DATA_PROVENANCE.md` | Public data provenance (CC BY 4.0), held-out atlas construction protocol, and baseline parity notes |
| `inputs/state_counts.tsv` | Integer cell counts across all 237 perturbations (control, 105 singles, 131 doubles) and 12 reference states |
| `inputs/requests/*.json` | 17 documented public `perturb.compose-stationary.v1` request payloads (exact reduced rationals) for showcase pairs |
| `results/norman_double_crispr_comparison.csv` | Sanitized per-pair × per-state comparison across all 119 evaluable pairs (1,428 rows) |
| `results/norman_pair_summary.csv` | Pair-level summary across all 119 evaluable pairs (TV, L∞, simplex violations, band breaks, Norman e-map) |
| `results/band_radius_sizing.csv` | Simultaneous-band boundedness and sign-resolution curve across 47 distinct-source pairs (r = 0.050 to 0.010) |
| `figures/norman-epistasis-hero.png` | Figure 1: Three biological regimes & matched screen-wide audit |
| `figures/norman-epistasis-calibration.png` | Figure 2: Correlation with independent growth e-map & single-guide capture sizing curve |

## Workflow Documentation

- Quickstart: https://lixiviant.ai/docs/quickstart/
- Perturb-Seq Overview: https://lixiviant.ai/docs/modules/perturb-seq/
- Compose Stationary Guide Combinations: https://lixiviant.ai/docs/modules/perturb-seq/compose-stationary/
- Plan Follow-Up Perturbation Assays: https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/
