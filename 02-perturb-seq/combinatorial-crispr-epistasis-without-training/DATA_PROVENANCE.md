# Data Provenance: Zero-Training Combinatorial CRISPR Epistasis Audit

This companion kit redistributes **zero** third-party `.h5ad` count matrices or raw upstream archives. All primary data derive from open public K562 cell-line Perturb-seq research datasets with zero identifiable human-subject data.

## Primary Public Datasets

1. **Norman et al. (*Science* 2019)**: *Exploring genetic interaction manifolds constructed from rich single-cell phenotypes*
   - Publication: Norman, T. M., Horlbeck, M. A., Replogle, J. M., Ge, A. Y., Xu, A., Jost, M., Gilbert, L. A., & Weissman, J. S. (2019). *Science*, 365(6455), 786–793. DOI: https://doi.org/10.1126/science.aax4438 · GEO: [`GSE133344`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344)
   - Harmonized H5AD fetched from **scPerturb** (Peidli, S., Green, T. D., Shen, C., Gross, T., Min, J., Garda, S., Yuan, B., Schumacher, L. J., Taylor-King, J. P., Marks, D. S., Luna, A., Blüthgen, N., & Sander, C., *Nature Methods* 2024, 21(3), 531–540; DOI: https://doi.org/10.1038/s41592-023-02144-y):
     - File: `NormanWeissman2019_filtered.h5ad` (698,680,199 bytes; MD5 verified: `c870e6967d91c017d9da827bab183cd6`)
     - Zenodo Record: https://zenodo.org/records/13350497 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
     - Dimensions: 111,445 K562 cells x 33,694 genes (11,855 `control`, 57,831 single-guide across 105 genes, 41,759 double-guide across 131 combinations)
   - External Orthogonal Wet-Lab Growth Epistasis Validation:
     - Published pooled-growth genetic interaction scores (`emap`) and manifold metrics from the Norman et al. (2019) companion repository (https://github.com/thomasmaxwellnorman/Perturbseq_GI, `data_sharing/regr_fits_final.csv`, 127,987 bytes, SHA-256 `664331b7374e1dd22dd42c8a7b3f97aecf01dfb034701818101574fca4441ff3`), matched to 103/111 Laplace-valid pairs in the 119 cohort and 113/123 in the full 131-pair cohort.
2. **Benchmark & Method Context (Crossref-Verified in `citations_verified.json`):**
   - Ahlmann-Eltze, C., Huber, W., & Anders, S. (2025). *Nature Methods*, 22(8), 1657–1661. DOI: https://doi.org/10.1038/s41592-025-02772-6
   - Roohani, Y., Huang, K., & Leskovec, J. (2024). *Nature Biotechnology*, 42(6), 927–935. DOI: https://doi.org/10.1038/s41587-023-01905-6 (`cell-gears` 0.1.2)
   - Lotfollahi, M., et al. (2023). *Molecular Systems Biology*, 19(6), MSB202211517. DOI: https://doi.org/10.15252/msb.202211517 (`cpa-tools` 0.8.8)
   - Cui, H., et al. (2024). *Nature Methods*, 21(8), 1470–1480. DOI: https://doi.org/10.1038/s41592-024-02201-0 (`scgpt` 0.2.4)
   - Theodoris, C. V., et al. (2023). *Nature*, 618(7965), 616–624. DOI: https://doi.org/10.1038/s41586-023-06139-9 (`Geneformer V2-104M`)
   - Wolf, F. A., Angerer, P., & Theis, F. J. (2018). *Genome Biology*, 19(1), 15. DOI: https://doi.org/10.1186/s13059-017-1382-0 (`Scanpy` 1.13.1)
   - Heumos, L., et al. (2026). *Nature Methods*, 23(2), 350–359. DOI: https://doi.org/10.1038/s41592-025-02909-7 (`pertpy` 1.6.0)
   - Goodman, L. A. (1965). *Technometrics*, 7(2), 247–254. DOI: https://doi.org/10.1080/00401706.1965.10490252

## Strict Zero-Leakage State Atlas Protocol

To prevent double-perturbation leakage into transcriptional state definitions:

1. **Hard Split First:** Partition `NormanWeissman2019_filtered.h5ad` into `adata_ref` (`nperts in {0, 1}`, 69,686 control + single-guide cells) and evaluation set `adata_double` (`nperts == 2`, 41,759 double-guide cells withheld until projection).
2. **Reference State Construction (`adata_ref` ONLY):** Library-size normalization (target_sum = 10,000), `log1p`, top 2,000 Seurat HVGs, 50-component PCA (`random_state = 42`), exact symmetric Euclidean `k = 15` nearest-neighbor graph, and Leiden clustering (`resolution = 0.65`, `seed = 42`) yielding **12 biologically labeled transcriptional states** (`Progenitor_G1`, `Progenitor_S`, `Progenitor_G2M_Early`, `Primed_Baseline`, `Erythroid_Early`, `G1_Arrest_Diff`, `Progenitor_G2M_Mitotic`, `Granulocytic_MAPK`, `Immediate_Early_Stress`, `Erythroid_KLF1`, `SET_Erythroid`, `TBX_Program`), each with strictly positive occupancy in `control` (6 to 2,777 cells).
3. **Locked Projection of Unseen Doubles:** `adata_double` was normalized (10,000 counts per cell and `log1p`), projected through the locked `adata_ref` HVG mean and 50-PC loadings, and assigned states via a locked distance-weighted `k = 15` Euclidean kNN classifier trained exclusively on `adata_ref`.
4. **Deterministic Source-State Assignment:** For each single guide `g`, `source(g) = argmin_k (p_g[k] - p_0[k])` was computed strictly from `control` and single-guide `g` counts.

## Cohort Inclusion, Smoothing Parity & Nested-Cut Audits

- **Two explicitly separated cohorts:** The pre-declared depth cohort (`N_min >= 100` cells in control, guide A, guide B, and A+B) retains 119 pairs (47 distinct-source, 72 shared-source). All 131 double combinations (53 distinct-source, 78 shared-source, including 12 pairs with 54 to 96 double-guide cells) are reported separately (0/12 false epistasis calls on `N_AB < 100`).
- **Raw unsmoothed vs. Laplace +1 point-law parity:** On raw unsmoothed counts, point-law CTMC predictions dip negative on rare effector states (6 to 7 baseline cells) except on 22/119 (23/131) pairs; on that raw-valid subset, Lixiviant (0.191 / 0.202) and Clipped Linear (0.193 / 0.193) are statistically tied (two-sided Wilcoxon p = 0.85 / p = 0.96). Applying identical +1 Laplace smoothing across all four point estimators (`(c_k + 1) / (N + 12)`) yields 111/119 (123/131) valid stationary distributions and avoids 0/0 log-odds singularities in Softmax/CLR, while 8/119 pairs remain incompatible with a single-source additive steady state (8/8 refuted on simplex faces under common-generator auditing).
- **Raw-count uncertainty boxes & controls:** All `multinomial_count_boxes` runs (`"method": "wilson_goodman"` and `"bernstein"`) ingest raw nonnegative integer cell counts directly without +1 smoothing. Four-cut clustering resolution invariance tests nested partitions `cut_12_full` (12 states), `cut_9_prog_cycle` (9 states), `cut_8_prog_all` (8 states), and `cut_7_prog_stress` (7 states merging `Immediate_Early_Stress` into the progenitor block; `cut_7 != cut_8` on 17/17 queries). Null controls partition the 11,855 control cells without replacement into four disjoint draws (2,964 / 2,964 / 2,964 / 2,963, `seed = 42`) alongside 3 empirical near-zero pairs and 4 saturating paralog controls (9/9 additive-consistent).

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/combinatorial-crispr-epistasis-without-training/
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/02-perturb-seq/combinatorial-crispr-epistasis-without-training
- **Lixiviant Workflows & Platform:**
  - `perturb.compose-stationary.v1`: https://lixiviant.ai/docs/modules/perturb-seq/compose-stationary/
  - `perturb.plan-assay.v1`: https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/
  - Workflow Catalog: https://lixiviant.ai/workflows
  - MCP Integration (`@lixiviant/mcp`): https://lixiviant.ai/mcp
- **Upstream Baseline Tools:** `Scanpy` 1.13.1 (https://github.com/scverse/scanpy), `pertpy` 1.6.0 (https://github.com/scverse/pertpy), `AnnData` 0.14.0 (https://github.com/scverse/anndata), `GEARS` / `cell-gears` 0.1.2 (https://github.com/snap-stanford/GEARS), `CPA` / `cpa-tools` 0.8.8 (https://github.com/theislab/cpa), `scGPT` 0.2.4 (https://github.com/bowang-lab/scGPT), `Geneformer` `V2-104M` (https://huggingface.co/ctheodoris/Geneformer)
- **Primary Dataset & License:** Norman et al. (*Science* 2019, `GSE133344`, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344, DOI https://doi.org/10.1126/science.aax4438; `Perturbseq_GI` https://github.com/thomasmaxwellnorman/Perturbseq_GI); scPerturb harmonized release (Peidli et al., *Nature Methods* 2024, Zenodo 13350497 https://zenodo.org/records/13350497, DOI https://doi.org/10.1038/s41592-023-02144-y, `CC BY 4.0` https://creativecommons.org/licenses/by/4.0/)
