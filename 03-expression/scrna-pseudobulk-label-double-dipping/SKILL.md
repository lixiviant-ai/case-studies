---
name: scrna-pseudobulk-label-double-dipping-audit
description: Audit single-cell pseudobulk differential expression for boundary-cell label sensitivity, post-clustering double-dipping, and donor pseudoreplication on multi-donor scRNA-seq cohorts.
---

# Auditing Single-Cell Pseudobulk & Cluster-Marker Calls

Use this procedure whenever a single-cell RNA-seq analysis reports either (a) donor-level pseudobulk DEGs from an adjacent cell-type boundary (`PyDESeq2` / `DESeq2`), or (b) cell-level marker genes discovered by `Scanpy::rank_genes_groups` or `Seurat::FindMarkers` after unsupervised clustering.

## Checklist

1. **Preserve raw integer UMI counts and donor metadata.** Confirm exact barcode alignment across lanes and retain donor IDs, condition labels, and singlet filters before any normalization.
2. **Quantify boundary-cell ambiguity before locking pseudobulk labels.** Score cells near adjacent lineage borders (for example `CD14+` vs. `FCGR3A+` monocytes) using unsupervised geometry or out-of-fold classification, and audit whether moving a bounded fraction (`1%–5%`) of ambiguous boundary cells flips reported `5% BH FDR` DEGs using `expression.sc.audit` (`label_and_capture_envelope`).
3. **Separate cluster discovery from marker testing.** Do not cluster cells and run Wilcoxon or t-test marker calls on the same count matrix. Use split-verified exploration (`expression.complete.explore`) for discovery and selection-aware testing (`expression.sc.audit`) for targeted partitions.
4. **Match inference to biological replicates (donors, not cells).** Aggregate across all lineages with multi-model pseudobulk and differential-abundance checking (`expression.complete.pseudobulk`), and cross-check full-transcriptome and pathway calls with exact paired-donor randomization (`expression.donor.inference`).
5. **Independently verify any claimed flip.** Re-run vanilla `PyDESeq2` or R `DESeq2` (`scripts/03_verify_flip_independently.py` / `scripts/02b_run_r_baselines.R`) on plain integer baseline and reassigned pseudobulk count matrices before drawing biological conclusions.
