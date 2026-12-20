---
name: rpe1-perturb-seq-eligibility-audit
description: Audit dual-sgRNA Perturb-seq guide eligibility, HGNC alias drops, batch cell floors (n_min), leave-one-out NTC calibration, multi-guide outliers, binary locus concordance, and pilot-calibrated sequencing budgets.
---

# Dual-sgRNA Perturb-Seq Eligibility and Calibration Checklist

Use this skill whenever analyzing a single-cell CRISPRi/CRISPRa Perturb-seq H5AD screen with dual-sgRNA or multi-guide constructs across multiple 10x GEM groups or sequencing batches.

## Step-by-Step Procedure

1. **Audit construct multiplicity and HGNC symbol aliases before filtering:**
   Inspect `sgID_AB` (or equivalent guide-call column) and `obs.gene` against the library manifest. Never apply single-guide exclusion (`multi_guide_policy = "exclude"`) blindly to dual-sgRNA screens (it drops 167,119 of 167,119 cells in Replogle RPE1), and never rely on naive `guide.startswith(gene + "_")` checks (which drop 3,629 valid cells across 20 HGNC-renamed targets such as `POGLUT3` / `KDELC2`). Remember that `include_declared_single_target` relies on `obs.gene` directly without parsing `sgID_AB`.
2. **Audit count layers and upstream pre-filtering:**
   Verify whether root `X` holds spliced counts (`layers/spliced`) or total counts (`layers/matrix`, which can exceed `spliced + unspliced` via ambiguous counts), and check whether upstream QC (`is_real_KO_*`) zeroes target gene counts for in-panel targets (confounding G2/M cell-cycle readouts such as `TACC3` and `RCC1`). Select unbiased positive controls from non-panel targets (`in_var_panel == 0`).
3. **Run full-screen covariate-adjusted testing with leave-one-out NTC calibration (`perturb.analyze-screen.v1`):**
   Upload the raw integer H5AD (up to 1.5 GiB on Standard Compute) to [perturb.analyze-screen.v1](https://lixiviant.ai/docs/modules/perturb-seq/analyze-screen/) with `multi_guide_policy = "include_declared_single_target"`, `n_min = 4`, `inference_mode = "covariate_crt"`, `normalization = "median_ratio"`, and up to 64 `negative_control_strata`.
   - Compare target retention and global BH discoveries at `n_min = 4` vs `n_min = 24` (in RPE1: 985/985 targets and 1,762 BH hits vs 15/985 and 30 BH hits; `SLC1A5` 56/56 vs 50/56 batches).
   - Check empirical lambda_GC, FPR at p < 0.05, and FPR at p < 0.01 against pooled Wilcoxon (`Scanpy` 1.13.1) and GEM-group pseudobulk (`PyDESeq2` 0.7.0, disclosing the >= 2-batch requirement and default `NA` filtering). Keep denominators explicit (118,200-pair global BH vs 120-gene per-target BH vs 3,840-contrast NTC LOO) and note that `analyze-screen` p-values are marginal approximations.
4. **Separate concordant targets from single-guide drivers (`include_guide_hierarchy_audit` and `perturb.audit-guides.v1`):**
   Enable `include_guide_hierarchy_audit = true` and `editing_efficiency_min` (for example 0.75) on focal multi-construct targets to flag single-guide outliers (12/41 hits in the 10-target RPE1 audit, including `SLC1A5` to `CCND1`). For targeted binary readouts (such as G1-phase fraction), run [perturb.audit-guides.v1](https://lixiviant.ai/docs/modules/perturb-seq/audit-guides/) and report all conclusions conditional on declared editing response-rate, residual-TV, and routing-cap premises (for example 0.75 to 1.0, 0.05, and 1%).
5. **Calibrate follow-up sequencing budgets from empirical screen dispersion (`perturb.plan-assay.v1`):**
   Chain `screen_results.parquet` directly into [perturb.plan-assay.v1](https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/) (`perturb_seq_budget` mode) rather than relying on unpiloted default dispersion (in RPE1 on a $25,000, 100-target screen, pilot calibration moves skewed `p10` power at 10,000 reads from 99.98% to 62.50% and shifts optimal depth from 30,000 to 10,000 reads/cell).

## Reference Verification Script

Run `python verify_rpe1_eligibility.py` (under 1 second, Python standard library only) inside `02-perturb-seq/rpe1-guide-eligibility` to check all 22 SHA-256 digests and independently recompute every coverage, HGNC-alias, DerSimonian-Laird, 3,840-contrast NTC calibration, focal BH, binary locus, and budget frontier metric.

## References & Live Backlinks

- **Canonical Analysis:** https://lixiviant.ai/analyses/rpe1-guide-eligibility/
- **Lixiviant Workflows:**
  - `perturb.analyze-screen.v1`: https://lixiviant.ai/docs/modules/perturb-seq/analyze-screen/
  - `perturb.audit-guides.v1`: https://lixiviant.ai/docs/modules/perturb-seq/audit-guides/
  - `perturb.plan-assay.v1`: https://lixiviant.ai/docs/modules/perturb-seq/plan-assay/
- **Lixiviant Platform & Agent Tools:** [Workflows catalog](https://lixiviant.ai/workflows), [MCP overview](https://lixiviant.ai/mcp), [MCP documentation](https://lixiviant.ai/docs/mcp/)
- **Companion Repository:** https://github.com/lixiviant-ai/case-studies/tree/main/02-perturb-seq/rpe1-guide-eligibility
- **Upstream Baseline Tools:** [Scanpy](https://scanpy.readthedocs.io/) v1.13.1, [AnnData](https://anndata.readthedocs.io/) v0.14.0, [PyDESeq2](https://pydeseq2.readthedocs.io/) v0.7.0, [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html) v1.54.2, [statsmodels](https://www.statsmodels.org/) v0.15.0, [pertpy](https://pertpy.readthedocs.io/) v1.6.0, [SCEPTRE](https://github.com/Katsevich-Lab/sceptre) v0.10.3, [Seurat](https://satijalab.org/seurat/) v6.0.1
- **Primary Dataset & License:** Replogle et al. (*Cell* 185, 2559–2575.e28, 2022; [doi:10.1016/j.cell.2022.05.013](https://doi.org/10.1016/j.cell.2022.05.013); Figshare [20029387](https://figshare.com/articles/dataset/20029387), [doi:10.25452/figshare.plus.20029387.v1](https://doi.org/10.25452/figshare.plus.20029387.v1)); Lederer & La Manno (*Nature Methods* 21, 2271–2286, 2024; [doi:10.1038/s41592-024-02471-8](https://doi.org/10.1038/s41592-024-02471-8); Zenodo [12517650](https://zenodo.org/records/12517650) v1, [doi:10.5281/zenodo.12517650](https://doi.org/10.5281/zenodo.12517650), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
