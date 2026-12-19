# Agent Guide — Single-Cell Pseudobulk & Post-Clustering Audit (`GSE96583`)

Use this companion folder when verifying whether single-cell differential-expression findings are sensitive to cell-type boundary labels, post-clustering double-dipping, or donor pseudoreplication.

## Quick Verification Commands

1. **Verify the exact `CXCL16` (74 cells, `1.06%`) and `JUN` (61 cells, `0.87%`) pseudobulk flips in vanilla `PyDESeq2`:**
   ```bash
   python scripts/03_verify_flip_independently.py
   ```
2. **Verify the same flips in R `DESeq2`:**
   ```bash
   Rscript scripts/02b_run_r_baselines.R
   ```
3. **Download and verify raw NCBI GEO `GSE96583` Batch 2 files (not committed to git):**
   ```bash
   python scripts/01_fetch_gse96583.py --out-dir raw
   python scripts/02_run_baselines.py --raw-dir raw --out-dir repro_out
   ```

## Relevant Lixiviant Public Workflows

- [`expression.sc.audit`](https://lixiviant.ai/docs/modules/expression/sc-audit/): Audits boundary-cell label uncertainty (`label_and_capture_envelope`), selection-aware post-clustering marker testing, and direct `.h5ad` differential abundance on raw single-cell integer counts.
- [`expression.complete.explore`](https://lixiviant.ai/docs/modules/expression/complete-explore/): Split-verified unsupervised clustering and marker discovery directly on raw `.h5ad` counts.
- [`expression.complete.pseudobulk`](https://lixiviant.ai/docs/modules/expression/complete-pseudobulk/): Multi-model donor-level pseudobulk differential expression and compositional differential abundance across all cell populations simultaneously.
- [`expression.donor.inference`](https://lixiviant.ai/docs/modules/expression/donor-inference/): Full-transcriptome and pathway-level paired-donor randomization for small multi-donor cohorts.

## Key Guardrails

- Never report `sc.tl.rank_genes_groups` or `Seurat::FindMarkers` p-values computed on clusters discovered from the same count matrix as calibrated false-discovery rates.
- Never treat cells from the same donor as independent biological replicates when contrasting treatments or patient groups.
- Before elevating a moderate-fold-change pseudobulk DEG on an adjacent lineage boundary (such as `CD14+` vs. `FCGR3A+` monocytes) to a biomarker or drug target, audit whether reassigning ambiguous boundary cells moves it across your FDR threshold.
