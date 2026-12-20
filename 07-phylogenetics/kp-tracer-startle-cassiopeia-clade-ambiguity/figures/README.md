# Figures — KP-Tracer CRISPR Lineage Clade Ambiguity

Deterministic dark-plate publication figures rendered with [`lixfig.py`](lixfig.py) (`lx.use("plate")`, `strict=True`, `audit == []`) directly from the sanitized companion tables and Newick files in `../` and `../outputs/`.

## Re-render Locally

Requires Python 3.10+ and Matplotlib 3.10+ with Inter (400/500/600) and Source Serif 4 (400) fonts installed locally or pointed to via `LIXIVIANT_FONT_DIR`:

```bash
python -B make_figures.py
```

Running `make_figures.py` regenerates both PNGs, path-outlined SVGs, and SHA-256 provenance manifests (`*.json`) byte-deterministically.

## Figure Inventory & Source Table Traceability

### 1. `kp-tracer-startle-cassiopeia-clade-ambiguity-hero.png` (`1600 × 900`)
- **Finding:** Opposite strictly binary trees (`Tree A` vs. `Tree B`) on KP-Tracer metastatic family `3457_Apc_T4_Fam` tie at global minimum parsimony (`29` origins unweighted; `59.09` prior-weighted), while `122/149` Startle (`81.9%`) and `44/57` consensus clades (`77.2%`) across 14 independent `k <= 2` lineages (`177` profiles) remain unforced.
- **Left Panel (`Tree A`):** Drawn directly from `../outputs/3457_Apc_T4_Fam_M15_tree_A_with_clade.nwk`, `../outputs/3457_Apc_T4_Fam_complete_profiles.csv`, and `../outputs/3457_Apc_T4_Fam_M15_spotlight_clade_leaves.txt`.
- **Right Panel (`Tree B`):** Drawn directly from `../outputs/3457_Apc_T4_Fam_M15_tree_B_without_clade.nwk` and `../outputs/3457_Apc_T4_Fam_complete_profiles.csv`.
- **Deck Totals:** Computed directly from `../outputs/kptracer_14lineage_k2_summary.csv`.
- **Alt-Text:**
  > Two-panel cladogram comparing opposite strictly binary trees on KP-Tracer metastatic family 3457_Apc_T4_Fam (228 of 430 complete cells; 21 profiles, 9 Cas9 sites; primary T4, metastases L1 and L2; Yang et al., Cell 2022, GSE191015). Left panel shows Tree A keeping 15-profile, 217-cell clade M15 monophyletic under r5 = 2 (matching Startle v1.1.0 and Cassiopeia 3.0.0 greedy runs), with the 190-cell T4+L1+L2 hub inside M15 beside L1 and L2 met-only profiles (4 cells), at 29 origins unweighted and 59.09 prior-weighted (r5 = 2 once, r7 = 2 twice). Right panel shows Tree B pulling that 190-cell hub out of M15 into primary T4 under r7 = 2, separated from the met-only profiles, at the exact same score (29 origins, 59.09 prior-weighted; r7 = 2 once, r5 = 2 twice). Across 14 k <= 2 lineages (177 profiles), 122/149 Startle (81.9%) and 44/57 consensus clades (77.2%) are unforced.

### 2. `kp-tracer-startle-cassiopeia-clade-ambiguity-scale.png` (`1600 × 1600`)
- **Finding:** Empirical-prior scar bounds from live `phylo.lineage.scar` (`3–1,024` rows, Bonferroni FWER `<= 0.05`) scale across `65` to `81` KP-Tracer tumors while leaving contested `M15` and column-permuted nulls open (`0.0%` false positives).
- **Panel A (Cohort Scale):** Drawn directly from `../scar_audit_complete77_laplace.csv`, `../scar_audit_complete77_supplied.csv`, `../scar_audit_dropout81_laplace.csv`, `../scar_audit_dropout81_supplied.csv`, `../scar_audit_raw65_laplace.csv`, and `../scar_audit_focal_raw_supplied.csv`.
- **Panel B (Controls & Focal Calibration):** Drawn directly from `../scar_audit_controls_and_focals.json`.
- **Alt-Text:**
  > Two-panel horizontal bar and lollipop chart summarizing live phylo.lineage.scar empirical-prior clade intervals (3 to 1,024 rows, Bonferroni FWER <= 0.05) across 85 KP-Tracer tumors (Yang et al., Cell 2022, GSE191015). Top panel compares runnable tumors locking at least one clade under Laplace versus Yang et al. supplied priors: 52/77 (67.5%) vs. 70/77 (90.9%) on complete profiles, 73/81 (90.1%) vs. 80/81 (98.8%) on dropout-preserving unique profiles, and 64/65 (98.5%) on raw single-cell matrices under Laplace priors. Bottom panel shows candidate clades locked on controls and focal tumors: synthetic 12x18 positive locks 3/3 (100%, 0 conflicts); 3457_Apc_T4_Fam raw 430x9 locks 4/20 Laplace (40-cell clade) and 8/20 supplied (390- and 40-cell clades) with M15 open (FWER 10.0, 12.86); 3732_Lkb1_T1 15x29 locks 2/11 Laplace and 3/11 supplied; 3457 complete 21x9 locks 0/4; and permuted nulls lock 0/57, 0/4, and 0/24 (0.0% false positives).

## Provenance & Data License

All empirical data derive from Yang et al. (*Cell* 2022; `GSE191015`, Zenodo `5847462`, https://zenodo.org/records/5847462, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/).
