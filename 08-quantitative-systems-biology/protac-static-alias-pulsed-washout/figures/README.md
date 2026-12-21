# Figures & Provenance

Both dark-plate figures in this folder are rendered directly from sanitized tables in `../results/` using `render_figures.py` and `lixfig.py` (`lx.use("plate", strict_fonts=True)`, `audit == []`, deterministic PNG, path-outlined SVG, and SHA-256 JSON manifests).

## Figure Inventory

1. **`protac-static-alias-hero.png` / `.svg` / `.json` (1600x900)**
   - **Panel A (Static hook alias):** Reads `../results/static_hook_curve.csv` (`dose_nM`, `model_a_mid_remaining`, `model_b_mid_remaining`, `box_min_remaining`, `box_max_remaining`) across 0.01 nM to 100 uM, displaying superposed Model A (MZ1-BRD4BD2-VHL) and Model B (8x static alias) curves with the shared uncertainty envelope and 30 nM pulse marker.
   - **Panel B (Pulsed washout separation):** Reads `../results/washout_trajectories.csv` (`time_min`, `nce_a_mid`, `nce_a_min`, `nce_a_max`, `nce_b_mid`, `nce_b_min`, `nce_b_max`), `../results/baseline_summary.json` (`monte_carlo_2000_vs_512_corners`), and `../results/probe_discrimination.csv` (`primary_8x_alias` / `frozen_target_washout`) to compare 512-corner ODE trajectories (0 to 15 min), 2,000-draw Monte Carlo spans (70.8% width), and deterministic bounds ([0.0475, 0.1384] vs. [0.0066, 0.0196], gap 0.0279, at least 2.41x worst-case, 2.419x exact, 7.11x midpoint).

2. **`protac-static-alias-square.png` / `.svg` / `.json` (1600x1600)**
   - **Panel A (Intracellular efflux audit):** Reads `../results/efflux_confounder_audit.csv` (`regime`, `depot_events_low`, `depot_events_high`, `intrinsic_ratchet_low`, `intrinsic_ratchet_high`, `strict_separation_margin`) across fast clearance, intermediate efflux, and slow lipophilic depot regimes on a log10 scale.
   - **Panel B (Gadd 2017 BET ITC SAR vs. Roy 2019 SPR half-lives):** Reads `../results/sar_gadd2017_dominance.csv` (`complex_id`, `class`, `peak_height_low_nM`, `peak_height_high_nM`, `roy2019_spr_t12_s`) across 6 wild-type complexes and 2 interface mutants (8/28 strict pairs, 6/15 wild-type), highlighting static overlap between `Brd4BD2_WT` and `Brd3BD2_WT` despite a 21.7x SPR half-life gap.
   - **Panel C (Washout control calibration):** Reads `../results/probe_discrimination.csv` (`frozen_target_washout` rows for `primary_8x_alias`, `control_f0_no_retention`, `null_weak_alias_1p25x`, and `null_identical_regime`) using perpendicular upper/lower lanes to resolve exact ties cleanly.

## Re-Rendering Locally

Install `matplotlib` and `numpy`, set `LIXIVIANT_FONT_DIR` to a folder containing static Inter (400, 500, 600) and Source Serif 4 (400) font files (not redistributed in this repository), and run:

```bash
python render_figures.py
```

Each JSON manifest records SHA-256 digests of the rendered outputs and the exact input CSV/JSON files read from `../results/`.
