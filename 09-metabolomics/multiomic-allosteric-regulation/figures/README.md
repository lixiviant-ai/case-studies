# Figures & Data Provenance

Both figures are rendered deterministically from `../tables/` by `render.py` using `lixfig.py` (Lixiviant dark-plate theme, `#060607` ground, `strict=True`, `audit == []`).

## Panel-to-Table Mapping

| File | Size | Panels | Source Tables & Columns |
| --- | --- | --- | --- |
| `multiomic-allosteric-hero.png` (`multiomic-allosteric-hero.svg`) | 1600 x 900 px | Panel A: Strict 95% CI non-passive fold lower bounds and `Cdc19` pairwise effector exclusion (`citrate + FBP`). Panel B: Stratum breakdown across 38 reactions comparing C6 (15 pairs) vs. full 20 to 25 chemostat panel (10,512 pairs). | `../tables/allosteric_38reactions_audit.csv` (`reaction_id`, `biochemical_reversibility`, `simmer_called_regulated`, `c6_max_forced_fold_95ci`, `c6_passive_excluded_pairs_95ci`, `full_panel_excluded_pairs_95ci`, `simmer_effector_count`, `full_panel_single_effector_excluded_95ci`); `../tables/showcase_reactions.json` (`cdc19_pairwise_citrate_fbp_exclusion_95ci`). |
| `proteomics-to-metabolomics-handoff.png` (`proteomics-to-metabolomics-handoff.svg`) | 1600 x 1600 px | Panel A: Same-culture 3-assay passive flux decomposition (`Delta e`, `Delta m`, 3-way shortfall / minimal 4-row IIS margin) on Hackett et al. (2016). Panel B: Shen et al. (2024) FY4 D = 0.28 h^-1 calibrated ATP capacity staircase (3.0 ATP per `ATPS_m`) with 13C-MFA 95% CI ticks, measured net glycolytic plus oxphos ATP demands (44.21, 44.73, 47.09 mmol ATP/gDW/h), and unpinned `N4 CDC19` proteoform handoff. | `../tables/cross_modal_24irr_hackett_audit.csv` (`proteomics_log2_95ci_hi`, `max_passive_metabolite_gain_log2_95ci_hi`, `fluxomics_log2_95ci_lo`, `unexplained_shortfall_log2`, `unexplained_fold_lb`); `../tables/calibrated_atp_capacity_ladder.csv`; `../tables/showcase_reactions.json` (`shen_calibrated_atp_capacity_d028`). |

## Re-Rendering

Set `LIXIVIANT_FONT_DIR` to a local folder containing static Inter (400, 500, 600) and Source Serif 4 (400) `.ttf` files, then run:

```bash
python render.py
```

Running `render.py` exports deterministic `.png`, path-outlined `.svg`, and `.json` manifests recording input table SHA-256 digests and confirming `audit == []`.
