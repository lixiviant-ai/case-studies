---
name: combinatorial-crispr-epistasis-audit
description: Audit double-CRISPR Perturb-seq cell-state screens without double-perturbation training using single-batch raw-count Wilson-Goodman boxes, differential-fitness sweeps, four-cut resolution invariance, and disjoint hypergeometric null controls via perturb.compose-stationary.v1.
---

# Combinatorial CRISPR Epistasis Audit Checklist

Use this skill whenever a combinatorial Perturb-seq screen (`Scanpy`, `pertpy`, `GEARS`, `CPA`, `scGPT`, `Geneformer`, or linear additive baselines) flags candidate genetic interactions and you need to separate finite-pool saturation, sampling variance, differential proliferation, and clustering resolution from robust transcriptional epistasis.

## Step-by-Step Procedure

1. **Build a zero-leakage reference state atlas on control and single-guide cells only:**
   Exclude all double-guide cells before normalization, HVG selection, PCA, kNN graph construction, and Leiden clustering so transcriptional states carry zero double-perturbation leakage. Project double-guide cells afterward through the frozen preprocessing and kNN classifier, and record raw integer counts per state (`inputs/state_counts.tsv`) alongside deterministic single-guide source-state indices `source(g) = argmin_k (p_g[k] - p_0[k])`.
2. **Run single-batch raw-count Wilson-Goodman bounds (`perturb.compose-stationary.v1`):**
   Submit raw integer cell counts (`baseline_counts`, `guide_library[g].counts`, `combinations[i].observed_counts`) in one batch to `perturb.compose-stationary.v1` (https://lixiviant.ai/docs/modules/perturb-seq/compose-stationary/) with `law_assurance: {"kind": "multinomial_count_boxes", "method": "wilson_goodman", "alpha": "1/20", "overdispersion": 1, "per_combination_family": true}`. Report both the pre-declared depth cohort (`N_min >= 100`: 118/119 = 99.2% closed, 72/72 = 100% shared-source) and the full double cohort (130/131 = 99.2%, 0/12 false calls on `N_AB < 100`).
3. **Audit fitness-selection sensitivity (`max_log_growth_shift`) and conservative multiplicity:**
   Sweep `fitness_sensitivity.max_log_growth_shift` across 0, 0.1, 0.2, and 0.5 (for example, `"max_log_growth_shift": "1/2"`) to separate differential growth/survival artifacts (12/16 hits at rho = 0.5) from fitness-robust transcriptional epistasis (16 -> 13 -> 9 -> 4: `DUSP9+MAPK1`, `DUSP9+KLF1`, `IGDCC3+MAPK1`, `MAPK1+PRTG`). Cross-check sensitivity under global batch FWER (`per_combination_family: false`), per-combination Bernstein boxes (`"method": "bernstein"`), and overdispersion = 2 (`DUSP9+KLF1` is the sole survivor under global FWER and Bernstein).
4. **Verify four-cut clustering resolution invariance and common-generator consistency:**
   Run the unified `queries` mode of `perturb.compose-stationary.v1` (https://lixiviant.ai/docs/modules/perturb-seq/compose-stationary/) across nested biologically meaningful state coarsenings (12 -> 9 -> 8 -> 7 states, confirming distinct numerical cuts such as `cut_7_prog_stress != cut_8_prog_all` on 17/17 queries) and common-generator checks on any pairs whose Laplace +1 point laws turn negative (8/8 refuted on simplex faces vs. 7/7 valid pairs supported).
5. **Check negative controls, finite-sample overlap, and follow-up assay sizing (`perturb.plan-assay.v1`):**
   Include 4-way disjoint hypergeometric control splits (2,964 / 2,964 / 2,964 / 2,963 cells, 0/12 signs) and empirical near-zero/paralog saturation controls (9/9 additive-consistent). Keep pairs whose nominal shifts look large yet overlap finite-sample count boxes (`CBL+CNN1`, `DUSP9+SNAI1`, `FOXA1+FOXF1`) explicitly flagged as depth-limited candidates, and route follow-up capture sizing through `perturb.plan-assay.v1` (https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/).
6. **Reproduce independently in under a second:**
   Run `python3 verify_norman_epistasis.py` inside `02-perturb-seq/combinatorial-crispr-epistasis-without-training` (<1s, Python 3 standard library only) to verify all 4 public payloads, both unsmoothed (22/119) and Laplace +1 (111/119) TV comparisons, Wilcoxon/Spearman statistics, fitness sweep, 4-cut invariance, and all 9 controls.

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
