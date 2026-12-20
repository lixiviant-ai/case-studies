# Figures: Zero-Training Combinatorial CRISPR Epistasis Audit

All figures are rendered deterministically in Lixiviant's opaque dark-plate idiom (`#060607` ground) directly from `../results/*.csv` using `lixfig.py` (`strict=True`, `audit == []`), with zero external downloads and zero hard-coded statistics.

## Regenerate Locally

```bash
# Requires matplotlib, numpy, and local Inter + Source Serif 4 fonts via LIXIVIANT_FONT_DIR
python3 render_figures.py
```

## Panel-to-Table Provenance

| Figure | Dimensions | Panel | Source CSV & Columns |
| --- | :---: | --- | --- |
| `norman-epistasis-hero.png` (+ `.svg`, `.json`) | 1600 x 900 | Panel A (Target-state share across 7 showcase pairs) | `../results/norman_double_crispr_comparison.csv` (`linear_raw_unsmoothed_pred`, `lixiviant_nominal_laplace`, `measured_AB_share`, `wg_pred_lower`, `wg_pred_upper`, `wg_fit050_lower`, `wg_obs_lower`, `wg_obs_upper`) |
| `norman-epistasis-hero.png` (+ `.svg`, `.json`) | 1600 x 900 | Panel B (Laplace +1 median TV error on 111 matched & 24 low-GI pairs; raw unsmoothed 22/119 parity note) | `../results/norman_pair_summary.csv` (`cohort_n_min_100`, `lixiviant_exact_laplace_valid`, `lixiviant_raw_nom_valid`, `tv_linear_laplace`, `tv_linear_clipped_laplace`, `tv_softmax_laplace`, `tv_lixiviant_laplace`, `tv_lixiviant_raw`, `tv_linear_clipped_unsmoothed`, `norman_emap`, `norman_abs_log_ts_ratio`) |
| `norman-epistasis-square.png` (+ `.svg`, `.json`) | 1600 x 1600 | Panel A (Raw-count Wilson-Goodman box closure vs. distinct-only ±2% bands) | `../results/count_box_methods_and_fitness_sweep.csv` (`cohort`, `shared_closed`, `shared_total`, `distinct_closed`, `distinct_total`, `pairs_closed`, `pairs_total`) |
| `norman-epistasis-square.png` (+ `.svg`, `.json`) | 1600 x 1600 | Panel B (Fitness-selection triage across `max_log_growth_shift = 0, 0.1, 0.2, 0.5`) | `../results/count_box_methods_and_fitness_sweep.csv` (`max_log_growth_shift`, `non_additive_or_transcriptional_epistasis`, `fitness_explainable`) |
| `norman-epistasis-square.png` (+ `.svg`, `.json`) | 1600 x 1600 | Panel C (Four-cut nested clustering resolution invariance 12 -> 9 -> 8 -> 7 vs. measured 95% WG intervals) | `../results/resolution_and_controls_audit.csv` (`audit_type == resolution_4cuts`, `detail`) + `../results/norman_double_crispr_comparison.csv` (`wg_obs_lower`, `wg_obs_upper`) |
