# Pseudobulk scRNA-seq Label Uncertainty & Post-Clustering Double-Dipping Audit (`GSE96583`)

Companion repository for the Lixiviant analysis:  
**[https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/](https://lixiviant.ai/analyses/scrna-pseudobulk-label-double-dipping/)**

## What This Audit Shows

On open human PBMC single-cell RNA-seq data from **Kang et al. (2018)** (NCBI GEO `GSE96583`, Batch 2: `24,673` singlets across 8 paired donors stimulated with IFN-beta versus unstimulated control), standard single-cell differential-expression workflows encounter two distinct structural failure modes without changing a single raw UMI:

1. **Pseudobulk boundary-cell label sensitivity (`CD14+` vs. `FCGR3A+` monocytes, `6,984` singlets, `10,029` tested genes):**
   - Paired-donor pseudobulk (`~ donor + condition`, 5% BH FDR) calls `3,324` DEGs in `PyDESeq2 0.7.0` and `3,221` in R `DESeq2 1.54.1` (`3,219` shared).
   - Across `6,984` monocytes, `20.3%` (`1,416` cells) sit in an intermediate unsupervised transition zone (`0.10 <= P(CD14+) <= 0.90` in out-of-fold 30-PC classification).
   - Re-clustering the same monocytes with standard `Scanpy` Leiden resolutions (`0.4`, `0.8`, `1.2`) reassigns `8.8%–9.2%` of cells and flips `368–388` paired pseudobulk DEGs across 5% BH FDR. Even reassigning only the strictest `1%–5%` coin-flip boundary monocytes (`60–341` cells) flips `99–254` DEGs in `PyDESeq2` (`81–215` in R `DESeq2`).
   - Auditing exact label-reassignment bounds in Lixiviant's [`expression.sc.audit`](https://lixiviant.ai/docs/modules/expression/sc-audit/) (`mode: label_and_capture_envelope`) identifies concrete, verifiable boundary reassignments that flip individual immune calls while confirming canonical IFN-beta response genes (`ISG15`, `IFIT1`, `MX1`, `STAT1`) remain invariant (`q < 10^-29`):
     - **`CXCL16`** (`baseMean = 208.6`): moving just **74 coin-flip boundary monocytes (`1.06%`)** flips `PyDESeq2` `padj` from `0.0212` to `0.0672` (R `DESeq2`: `0.0257` to `0.0759`); within the 5% boundary band (`177` cells, `2.53%`), `padj` reaches `0.220` (`0.243` in R `DESeq2`).
     - **`JUN`** (`baseMean = 87.1`): moving **61 coin-flip boundary monocytes (`0.87%`)** flips `PyDESeq2` `padj` from `0.0284` to `0.0552` (R `DESeq2`: `0.0302` to `0.0572`).
     - **`C1QB`**, **`BACH1`**, and **`TMEM176B`** similarly lose significance within `<= 2.6%` moved boundary cells (and also fail Leiden `res = 0.8` sensitivity).

2. **Post-clustering double-dipping and donor pseudoreplication (unstimulated `CD14+` monocytes, zero treatment):**
   - Splitting **unstimulated** `CD14+` monocytes from a single donor (Donor `1015`, `779` cells, single lane, zero stimulation) into two subclusters and testing on the same counts produces `276` false-positive markers in `Scanpy 1.13.1` (`BH < 0.05`) and `1,538` in `Seurat 6.0.1` (`409` under default Bonferroni `< 0.05`). Across all 8 unstimulated donors (`2,785` cells), `Scanpy` calls `1,029` and `Seurat` calls `3,917` (`1,304` Bonferroni).
   - On the identical `779 x 500` HVG unstimulated Donor `1015` matrix using median splits of the top Leiden markers (`FTH1` and `S100A8`), same-data `Scanpy` calls `9` (`FTH1 q = 9.67e-21`) and `10` (`S100A8 q = 4.84e-101`), `Seurat` calls `48` (`12` Bonferroni) and `14` (`9` Bonferroni), while Lixiviant's selection-aware post-clustering testing (`expression.sc.audit`) returns **`0 / 500`** false discoveries on both splits. Directly on unmodified `.h5ad` counts, [`expression.complete.explore`](https://lixiviant.ai/docs/modules/expression/complete-explore/) separates genuine lupus monocyte state variation (`586` reproducible markers on Donor `1015`'s `779 x 8,870` matrix, `ARI = 0.990`, led by `HLA-DRB1`, `CD74`, `HSPA8`, and `PRDX1`) and recovers `7,102` split-verified lineage markers across the full `24,673 x 35,635` PBMC atlas (`ARI = 0.957`).
   - Splitting the 8 unstimulated donors 4-vs-4 with zero treatment calls a median of `118` genes (`102–175`) in cell-level `Scanpy` and `263` (`212–425`; median `107` Bonferroni, range `82–124`) in cell-level `Seurat`, versus median **`0`** (`0–1`) in donor-level `PyDESeq2` and R `DESeq2`. On the full `10,029`-gene 8-donor IFN-beta contrast, paired `PyDESeq2` calls `3,324` DEGs (`R DESeq2`: `3,221`), Lixiviant's exact paired-donor randomization ([`expression.donor.inference`](https://lixiviant.ai/docs/modules/expression/donor-inference/)) calls `3,139` DEGs (`2,818` overlapping `PyDESeq2`, rejecting `250 / 269` `Scanpy` and `2,032 / 2,256` `Seurat` cell-only calls while independently flagging `CXCL16`, `JUN`, and `TMEM176B` above `0.05` and calling `37 / 50` MSigDB Hallmark pathways), and [`expression.complete.pseudobulk`](https://lixiviant.ai/docs/modules/expression/complete-pseudobulk/) calls `8,282` cross-model (`3/3`) DEGs across all 8 PBMC lineages (`3,464` in `CD14+`) with `0 / 8` differential-abundance shifts (`padj = 0.964–0.966`, corroborated on the raw `.h5ad` by `expression.sc.audit`).

## 60-Second Independent Verification (No Lixiviant Account Required)

Verify the exact `CXCL16` (`74` boundary cells) and `JUN` (`61` boundary cells) pseudobulk flips locally in vanilla `PyDESeq2` or R `DESeq2` directly from the plain integer count tables in `results/`:

```bash
# Python (PyDESeq2 0.7.0)
python scripts/03_verify_flip_independently.py

# R (DESeq2 1.54.1)
Rscript scripts/02b_run_r_baselines.R
```

## Full Reproduction From Raw NCBI GEO `GSE96583`

Raw GEO matrices are not redistributed in this repository. Download and checksum-verify all six official Batch 2 files directly from NCBI GEO, then run the full baseline suite:

```bash
python scripts/01_fetch_gse96583.py --out-dir raw
python scripts/02_run_baselines.py --raw-dir raw --out-dir repro_out
```

## Repository Contents

- `results/summary_label_uncertainty.csv` — Paired pseudobulk flip counts across boundary-cell perturbations (`1%`, `2%`, `5%`, 5-fold CV, Leiden `0.4 / 0.8 / 1.2`).
- `results/spotlight_panel_audit.csv` — Audited 14-gene monocyte/immune and canonical ISG panel verified in both `PyDESeq2 0.7.0` and R `DESeq2 1.54.1`.
- `results/summary_double_dipping.csv` — Unstimulated null subclustering (`Scanpy`, `Seurat`, Lixiviant), 4-vs-4 donor splits, and 8-donor `stim` vs. `ctrl` comparisons.
- `results/pseudobulk_baseline.csv` — Plain integer `16 x 10,029` baseline `CD14+` monocyte pseudobulk counts (8 paired donors).
- `results/pseudobulk_reassigned.csv` — Plain integer `16 x 10,029` pseudobulk counts after reassigning the 74 coin-flip boundary monocytes for `CXCL16`.
- `results/spotlight_reassignment_cells.csv` — Exact 74 moved boundary cell IDs with out-of-fold `P(CD14+)`, kNN neighbor mixing, donor, condition, and UMI counts.
- `results/pseudobulk_reassigned_cxcl16_5pct.csv` & `results/pseudobulk_reassigned_jun_2pct.csv` — Additional verified boundary-reassignment count matrices (`CXCL16` 177 cells; `JUN` 61 cells) and moved cell tables.
- `figures/fig1_scrna_audit_2panel.{png,svg}` — Hero two-panel audit chart.
- `figures/fig2_spotlight_gene_flip.{png,svg}` — Paired 8-donor trajectory micro-visual for `CXCL16` and `JUN`.
- `DATA_PROVENANCE.md`, `environment.yml`, `AGENTS.md`, `SKILL.md`.
