# Replogle RPE1 Perturb-Seq Guide Eligibility, Batch Floors, and Full-Screen Calibration

This companion repository reproduces every count, HGNC-alias audit, 985-target batch-floor comparison, DerSimonian-Laird paired spliced meta-analysis, 3,840-contrast leave-one-out non-targeting control (NTC) calibration metric, focal multi-guide concordance check, binary locus guide audit, and $25,000 pilot-calibrated assay budget comparison from the Replogle RPE1 Perturb-seq case study (167,119 cells, 985 targets, 120 genes, 56 GEM groups; [Zenodo 12517650](https://zenodo.org/records/12517650), CC BY 4.0).

![Two-panel dark-plate chart of guide and batch eligibility across 167,119 cells, 985 targets, 120 genes, and 56 GEM groups in Replogle RPE1 Perturb-seq (Zenodo 12517650). Panel A uses horizontal bars of eligible targets out of 985 across four policies: single-guide filtering retains 0 of 985 targets (0 cells, 0 BH hits); paired-guide retention at n_min = 24 keeps 15 of 985 targets (970 dropped, 98.48%, 30 BH hits across 118,200 pairs); naive gene-prefix matching at n_min = 4 keeps 965 of 985 targets (dropping 20 HGNC-alias targets and 3,629 cells); and declared single-target pairs at n_min = 4 retain all 985 of 985 targets (167,119 cells, 1,762 BH and 414 FWER hits across 413 targets, a 58.7x discovery gain). Panel B plots SLC1A5 cells per GEM group (range 17 to 51; controls 119 to 260) against dashed cutoffs at 24 and 4 cells per arm: 50 qualifying batches appear as grey circles and 6 batches below 24 (GEM groups 4, 18, 23, 30, 45, and 48) appear as cream diamonds, with a callout to GEM 18 at 23 cells (one short of 24; all 56 qualify at n_min = 4).](figures/rpe1-guide-eligibility.png)

## Quick Start: Zero-Dependency Verification (< 1 Second)

Verify all 22 sanitized tables against `sha256_manifest.json` and independently recompute every headline statistic using only Python's standard library (no third-party packages, no Lixiviant account or API key required):

```bash
python verify_rpe1_eligibility.py
```

## Summary of Verified Results

| Dimension | Baseline / Policy Rule | Full-Screen Lixiviant Result (`perturb.analyze-screen.v1`) |
| :--- | :--- | :--- |
| Guide eligibility (167,119 cells, 100% dual-sgRNA) | `exclude`: 0 retained; naive `guide.startswith(gene + "_")` drops 3,629 cells (20 HGNC aliases, e.g. `POGLUT3` / `KDELC2`) | `include_declared_single_target` retains all 167,119 cells (16,815 across controls, `TFAM`, and `SLC1A5`, 0 mismatches; independent manifest audit required) |
| Batch floor across 985 targets by 120 genes (118,200 pairs) | `n_min = 24` drops 970/985 targets (98.48%; 30 global BH hits; `SLC1A5` loses 6/56 batches incl. GEM 18 at 23 cells) | `n_min = 4` retains 985/985 targets (1,762 global BH and 414 FWER hits across 413 targets, 58.7x gain; `SLC1A5` 56/56 batches) |
| Paired spliced meta-analysis (`TFAM`, `SLC1A5` vs `ANKRD17`, `ANLN`) | DerSimonian-Laird (`statsmodels` 0.15.0) agrees within 9.31e-14; restoring 6 `SLC1A5` batches flips 120-gene `PyDESeq2` `ASPM` (q = 0.0204 to 0.1138) | Paired `SLC1A5` to `ANKRD17` moves -0.0372 to -0.0018; `covariate_crt` holds `ASPM` null (240-pair q = 0.630 / 0.682; 118,200-pair 0.782) while retaining `RHOA` (q = 1.23e-4) |
| 3,840-contrast NTC calibration (32 constructs by 120 genes) | `Scanpy` 1.13.1 Wilcoxon: lambda_GC 1.0539 (`X`) / 1.1490 (`matrix`), FPR at p < 0.01 2.21% (7 BH FP) / 2.55% (9 BH FP); `PyDESeq2` 0.7.0: 0.8997 / 0.81% (0 BH FP, >= 2 batches) | `covariate_crt` + `median_ratio`: lambda_GC = 0.9853 (FPR at p < 0.05 = 5.49%, p < 0.01 = 1.07%) on `X`; 1.0411 (5.47%, 1.43%) on `layers/matrix` |
| Multi-guide concordance, binary locus audit, and $25,000 budget | Unpiloted $25,000 budget (100 targets) projects 99.98% `p10` power at 10,000 reads (opt 30,000 reads) | 10-target (1,200-pair, 6 multi-guide, 41-hit) hierarchy flags 12/41 single-guide outliers (`SLC1A5` to `CCND1`); `perturb.audit-guides.v1` resolves non-panel `CCDC130` (`max_excuses = 0`) and `POGLUT3` (`max_excuses = 1`) positive and `EPS8L1` incompatible; piloted `perturb.plan-assay.v1` lowers `p10` power to 62.50% (opt 10,000 reads) |

![Two-panel square dark-plate chart of leave-one-out non-targeting control calibration across 32 constructs and 120 genes (3,840 null contrasts) in Replogle RPE1 Perturb-seq (Zenodo 12517650). Panel A compares empirical false-positive rates at p < 0.01 against the 1.00% nominal dashed line using horizontal bars (solid for X spliced counts, hatched for layers/matrix total counts): Lixiviant covariate_crt holds 1.07% on X (5.49% at p < 0.05) and 1.43% on matrix (5.47% at p < 0.05); PyDESeq2 0.7.0 GEM-group pseudobulk holds 0.81% on X (4.06% at p < 0.05, 0 BH false positives, requiring at least 2 batches); default pooled Scanpy 1.13.1 Wilcoxon inflates tail false positives to 2.21% on X (6.95% at p < 0.05, 7 BH false positives) and 2.55% on matrix (7.63% at p < 0.05, 9 BH false positives). Panel B shows genomic inflation factor (lambda_GC) relative to the 1.00 ideal dashed line using method-shaped lollipops: Lixiviant covariate_crt sits near unity at 0.985 on X (cream circle) and 1.041 on matrix (grey square); PyDESeq2 0.7.0 is conservative at 0.900 (blue triangle); Scanpy 1.13.1 Wilcoxon is inflated at 1.054 on X (filled coral diamond) and 1.149 on matrix (open coral diamond).](figures/rpe1-guide-eligibility-square.png)

## Scope Boundaries and Important Caveats

- **`include_declared_single_target` trust boundary:** Uses `obs.gene` directly without parsing `sgID_AB`. Always audit guide constructs against your library manifest (naive `guide.startswith(gene + "_")` drops 3,629 valid cells across 20 HGNC-renamed targets).
- **Upstream `is_real_KO_*` pre-filtering confound (16 in-panel targets):** Upstream filtering zeroes target expression for all 16 targets present in the 120-gene readout panel, confounding G2/M cell-cycle genes (`NTC[TACC3 == 0]` G1 fraction 55.79% exceeds `TACC3_KO` 38.64%; `RCC1_KO` 79.6% exceeds `NTC[RCC1 == 0]` 38.0%, still in-panel). Unbiased positive controls use non-panel targets (`in_var_panel == 0`).
- **Count layers (`X` vs `layers/matrix`):** Root `X` stores `layers/spliced`, while `layers/matrix` exceeds `spliced + unspliced` because it includes ambiguous counts; both layers are evaluated.
- **Baseline and workflow semantics:** `PyDESeq2` 0.7.0 default filtering sets 14 of 120 `MYBL2` genes to `NA` (default 28 vs unfiltered 27 hits) and requires at least 2 matched batches (omitting 10 of 985 single-batch targets). `perturb.analyze-screen.v1` p-values rest on a marginal approximation over the declared test family and are not finite-sample guarantees. `perturb.audit-guides.v1` bounds are strictly conditional on declared premises (response rate 0.75 to 1.0, residual TV 0.05, and 1% routing caps).

## Repository Contents

- `verify_rpe1_eligibility.py`: Standalone stdlib-only verifier (under 1 second, checks SHA-256 digests and independently recomputes all study metrics).
- `sha256_manifest.json`: Checksums for the external Zenodo H5AD inputs (not redistributed here) and all 22 sanitized summary tables.
- `screen_policy_summary.csv`, `batch_coverage_56.csv`, `screen_target_eligibility_985.csv`, `hgnc_alias_20_targets.csv`: Eligibility and 985-target policy progression tables.
- `paired_expression_continuity.csv`, `legacy_batch_spliced_stats.csv`, `baseline_dl_spliced_robustness.csv`, `slc1a5_nmin24_vs_nmin4_sensitivity.csv`: Paired spliced DerSimonian-Laird sensitivity and `SLC1A5` batch-floor tables.
- `ntc_calibration_comparison.csv`, `baseline_ntc_calibration_summary.json`, `baseline_scanpy_ntc_pvals.csv`, `baseline_pydeseq2_ntc_pvals.csv`: 3,840-contrast leave-one-out NTC calibration tables and frozen p-values.
- `focal_10targets_comparison.csv`, `focal_10targets_screen_rows.csv`, `full985_top25_targets.csv`, `on_target_audit_16.csv`, `baseline_pydeseq2_focal_summary.csv`, `guide_hierarchy_outliers.csv`, `audit_guides_binary_summary.csv`, `plan_assay_budget_frontier.csv`: Positive controls, multi-guide hierarchy, binary locus audit, and sequencing budget tables.
- `citations_verified.json`, `upstream_versions.json`: Crossref and DataCite verified bibliography and upstream tool version records.
- `mapping.json`, `request-include.json`, `request-exclude.json`, `lixiviant_request.json`: Documented API request examples.
- `figures/`: Self-contained `lixfig.py` dark-plate renderer (`render.py`), PNG/SVG exports, JSON manifests (`audit: []`), and [figures/README.md](figures/README.md).
- `AGENTS.md`, `SKILL.md`, `DATA_PROVENANCE.md`: Autonomous agent rules, reusable Perturb-seq eligibility checklist, and complete dataset provenance.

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
