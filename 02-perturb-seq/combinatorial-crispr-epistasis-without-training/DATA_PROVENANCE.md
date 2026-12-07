# Data Provenance — Zero-Training Combinatorial CRISPR Epistasis Audit

This companion kit redistributes **zero** third-party `.h5ad` count matrices or raw upstream archives. All primary data derive from open public K562 cell-line Perturb-seq research datasets with zero identifiable human-subject data.

## Primary Public Datasets

1. **Norman et al. (*Science* 2019)** — *Exploring genetic interaction manifolds constructed from rich single-cell phenotypes*
   - Publication: *Science* 365(6455), 786–793 (2019); DOI: `10.1126/science.aax4438`; GEO: `GSE133344`
   - Harmonized H5AD fetched from **scPerturb** (Peidli et al., *Nature Methods* 2024; DOI: `10.1038/s41592-023-02144-y`):
     - File: `NormanWeissman2019_filtered.h5ad` (`698,680,199` bytes; MD5 verified: `c870e6967d91c017d9da827bab183cd6`)
     - Zenodo Record: `https://zenodo.org/records/13350497` (`CC BY 4.0`)
     - Dimensions: `111,445` K562 cells × `33,694` genes (`11,855` `control`, `57,831` single-guide across `105` genes, `41,759` double-guide across `131` combinations)
   - External Orthogonal Wet-Lab Growth Epistasis Validation:
     - Published pooled-growth genetic interaction scores (`emap`) and manifold metrics from the Norman et al. (2019) companion repository (`https://github.com/thomasmaxwellnorman/Perturbseq_GI`, `data_sharing/regr_fits_final.csv`), matched to `103 / 111` exact-valid double-CRISPRa pairs.
2. **Benchmark Context:** Ahlmann-Eltze, Huber & Anders (*Nature Methods* 2025; DOI: `10.1038/s41592-025-02772-6`).

## Strict Zero-Leakage State Atlas Protocol

To prevent double-perturbation leakage into transcriptional state definitions:
1. **Hard Split First:** Partition `NormanWeissman2019_filtered.h5ad` into `adata_ref` (`nperts ∈ {0, 1}`, `69,686` control + single-guide cells) and held-out `adata_double` (`nperts == 2`, `41,759` double-guide cells).
2. **Reference State Construction (`adata_ref` ONLY):** Library-size normalization (`target_sum = 1e4`), `log1p`, top `2,000` Seurat HVGs, 50-component PCA (`random_state = 42`), exact symmetric Euclidean $k = 15$ nearest-neighbor graph, and Leiden clustering (`resolution = 0.65`, `seed = 42`) yielding **12 biologically labeled transcriptional states** (`Progenitor_G1`, `Progenitor_S`, `Progenitor_G2M_Early`, `Primed_Baseline`, `Erythroid_Early`, `G1_Arrest_Diff`, `Progenitor_G2M_Mitotic`, `Granulocytic_MAPK`, `Immediate_Early_Stress`, `Erythroid_KLF1`, `SET_Erythroid`, `TBX_Program`), each with strictly positive occupancy in `control` (`6` to `2,777` cells).
3. **Locked Projection of Held-Out Doubles:** `adata_double` was normalized (`1e4` + `log1p`), projected through the locked `adata_ref` HVG mean and 50-PC loadings, and assigned states via a locked distance-weighted $k = 15$ Euclidean kNN classifier trained exclusively on `adata_ref`.
4. **Deterministic Source-State Assignment:** For each single guide $g$, `source(g) = argmin_k (pi^(g)_k - pi^(0)_k)` was computed strictly from `control` and single-guide $g$ counts.

## Cohort Inclusion, Baseline Parity & Refusals

- **Pre-declared cohort filter (`N_min = 100`):** All `119` double-CRISPRa combinations where `control`, `guide_A`, `guide_B`, and `guide_A_guide_B` each have $\ge 100$ cells (`109` at `N_min = 150`; `93` at `N_min = 200`).
- **Laplace `+1` Smoothing Parity:** Because rare effector states have small counts in unrelated single guides, exact-population predictions (`exact_population`) and all three TV baselines (`Raw Linear`, `Clipped Linear`, `Softmax / CLR`) were evaluated on identically smoothed laws `(c_k + 1) / (N + 12)` converted to exact reduced rationals (`sum == 1`). Raw unsmoothed counts are additionally reported for simplex-violation auditing (`107 / 119` pairs out-of-simplex for Raw Linear; `79 / 119` even after Laplace smoothing).
- **Transparent Model Refusals (`8 / 119` pairs):** Under `exact_population`, `111 / 119` pairs produced verified stationary laws (`0 / 111` simplex violations), while `8 / 119` pairs (`DUSP9_PRTG`, `ETS2_MAP7D1`, `IGDCC3_PRTG`, `LHX1_ELMSAN1`, `MAP2K3_IKZF3`, `MAP2K6_ELMSAN1`, `MAP2K6_IKZF3`, `ZC3HAV1_CEBPE`) were refused as incompatible with a valid combined stationary law under the single-source additive premise (`STATIONARY_COMBINATION_NOT_A_LAW`). All `47 / 47` distinct-source pairs executed cleanly under `simultaneous_entrywise_band`.
