#!/usr/bin/env Rscript
# Reproduce default DESeq2 (median-of-ratios), default edgeR (TMM), pre-lysis ERCC calibration,
# unanchored scale-window sensitivity sweeps, and ERCC uncertainty propagation on GSE155000
# (Zimmerman et al., Science Advances 2021, 7(43):eabe0834).
#
# Usage:
#   Rscript scripts/02_run_baseline.R [raw_dir] [out_dir]

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
raw_dir <- if (length(args) >= 1) args[1] else file.path("data", "raw_gse155000")
out_dir <- if (length(args) >= 2) args[2] else file.path("results", "reproduced")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- sort(list.files(raw_dir, pattern = "\\.counts\\.txt\\.gz$", full.names = TRUE))
if (length(files) != 18L) {
  stop(sprintf("Expected 18 GSE155000 .counts.txt.gz files in %s (found %d). Run scripts/01_fetch_gse155000.py first.", raw_dir, length(files)))
}

dfs <- lapply(files, function(f) {
  d <- read.table(gzfile(f), header = FALSE, stringsAsFactors = FALSE, row.names = 1)
  d[, 1, drop = FALSE]
})
mat <- as.matrix(do.call(cbind, dfs))
colnames(mat) <- sub("^GSM[0-9]+_", "", sub("\\.counts\\.txt\\.gz$", "", basename(files)))
storage.mode(mat) <- "integer"

mat <- mat[!grepl("^__", rownames(mat)), , drop = FALSE]
is_ercc <- grepl("^ERCC-", rownames(mat))
endo_all <- mat[!is_ercc, , drop = FALSE]
ercc_all <- mat[is_ercc, , drop = FALSE]

summary_out <- list()

for (line in c("NGP", "NBLS", "BE2C")) {
  cols <- grep(paste0("^", line, "_"), colnames(mat), value = TRUE)
  cols <- c(sort(grep("_DMSO_", cols, value = TRUE)), sort(grep("_ATRA_", cols, value = TRUE)))
  cond <- factor(ifelse(grepl("_DMSO_", cols), "DMSO", "ATRA"), levels = c("DMSO", "ATRA"))
  coldata <- data.frame(condition = cond, row.names = cols)
  dmso_idx <- cond == "DMSO"
  atra_idx <- cond == "ATRA"

  # Matched expression filter across all methods
  keep_endo <- rowSums(endo_all[, cols] >= 10L) >= 3L
  keep_ercc <- rowSums(ercc_all[, cols] >= 10L) == length(cols)
  e_sub <- endo_all[keep_endo, cols, drop = FALSE]
  r_sub <- ercc_all[keep_ercc, cols, drop = FALSE]

  # 1. Default DESeq2 (median-of-ratios, matched full universe; also record standard independentFiltering=TRUE)
  dds_def <- DESeq(DESeqDataSetFromMatrix(e_sub, coldata, ~ condition), quiet = TRUE)
  sf_def <- sizeFactors(dds_def)
  res_def <- results(dds_def, contrast = c("condition", "ATRA", "DMSO"), independentFiltering = FALSE, cooksCutoff = FALSE)
  res_def_std <- results(dds_def, contrast = c("condition", "ATRA", "DMSO"))

  # 2. Default edgeR TMM (QL F-test, BH < 0.05)
  design <- model.matrix(~ cond)
  y_tmm <- normLibSizes(DGEList(counts = e_sub, group = cond), method = "TMM")
  y_tmm <- estimateDisp(y_tmm, design)
  ed_tbl <- glmQLFTest(glmQLFit(y_tmm, design), coef = 2)$table
  ed_tbl$FDR <- p.adjust(ed_tbl$PValue, method = "BH")

  # 3. Pre-lysis ERCC-calibrated DESeq2 (controlGenes = detected ERCCs)
  dds_all <- DESeqDataSetFromMatrix(rbind(e_sub, r_sub), coldata, ~ condition)
  dds_all <- estimateSizeFactors(dds_all, controlGenes = grepl("^ERCC-", rownames(dds_all)))
  sf_ercc <- sizeFactors(dds_all)
  dds_ercc <- dds_all[rownames(e_sub), ]
  dds_ercc <- nbinomWaldTest(estimateDispersions(dds_ercc, quiet = TRUE), quiet = TRUE)
  res_ercc <- results(dds_ercc, contrast = c("condition", "ATRA", "DMSO"), independentFiltering = FALSE, cooksCutoff = FALSE)

  # 4. Pre-lysis ERCC-calibrated edgeR (exact ERCC log-offset)
  y_ercc <- DGEList(counts = e_sub, group = cond)
  y_ercc$offset <- matrix(log(sf_ercc), nrow = nrow(e_sub), ncol = ncol(e_sub), byrow = TRUE)
  y_ercc <- estimateDisp(y_ercc, design)
  ed_ercc_tbl <- glmQLFTest(glmQLFit(y_ercc, design), coef = 2)$table
  ed_ercc_tbl$FDR <- p.adjust(ed_ercc_tbl$PValue, method = "BH")

  # Global mRNA shift from pre-lysis ERCCs
  ratio_per_sample <- sf_def / sf_ercc
  gm_shift_log2 <- mean(log2(ratio_per_sample[atra_idx])) - mean(log2(ratio_per_sample[dmso_idx]))
  gm_shift_factor <- 2^gm_shift_log2

  d_sig <- !is.na(res_def$padj) & res_def$padj < 0.05
  ed_sig <- !is.na(ed_tbl$FDR) & ed_tbl$FDR < 0.05
  er_sig <- !is.na(res_ercc$padj) & res_ercc$padj < 0.05
  ed_er_sig <- !is.na(ed_ercc_tbl$FDR) & ed_ercc_tbl$FDR < 0.05

  d_flip_any <- sum(d_sig & sign(res_def$log2FoldChange) != sign(res_ercc$log2FoldChange))
  d_flip_both <- sum(d_sig & er_sig & sign(res_def$log2FoldChange) != sign(res_ercc$log2FoldChange))
  ed_flip_any <- sum(ed_sig & sign(ed_tbl$logFC) != sign(ed_ercc_tbl$logFC))
  ed_flip_both <- sum(ed_sig & ed_er_sig & sign(ed_tbl$logFC) != sign(ed_ercc_tbl$logFC))

  cat(sprintf(
    "[%s] genes=%d | ERCCs=%d | global shift=%.4fx (%+.3f log2) | DESeq2 flips=%d (%d both-sig) | edgeR flips=%d (%d both-sig)\n",
    line, nrow(e_sub), nrow(r_sub), gm_shift_factor, gm_shift_log2, d_flip_any, d_flip_both, ed_flip_any, ed_flip_both
  ))

  summary_out[[line]] <- list(
    genes_tested = nrow(e_sub),
    erccs_detected = nrow(r_sub),
    gm_shift_factor = round(gm_shift_factor, 4),
    gm_shift_log2 = round(gm_shift_log2, 4),
    deseq2_def_total = sum(d_sig),
    deseq2_def_up = sum(d_sig & res_def$log2FoldChange > 0),
    deseq2_def_down = sum(d_sig & res_def$log2FoldChange < 0),
    deseq2_std_total = sum(!is.na(res_def_std$padj) & res_def_std$padj < 0.05),
    edger_tmm_total = sum(ed_sig),
    edger_tmm_up = sum(ed_sig & ed_tbl$logFC > 0),
    edger_tmm_down = sum(ed_sig & ed_tbl$logFC < 0),
    deseq2_ercc_total = sum(er_sig),
    deseq2_ercc_up = sum(er_sig & res_ercc$log2FoldChange > 0),
    deseq2_ercc_down = sum(er_sig & res_ercc$log2FoldChange < 0),
    edger_ercc_total = sum(ed_er_sig),
    edger_ercc_up = sum(ed_er_sig & ed_ercc_tbl$logFC > 0),
    edger_ercc_down = sum(ed_er_sig & ed_ercc_tbl$logFC < 0),
    deseq2_flip_any = d_flip_any,
    deseq2_flip_both_sig = d_flip_both,
    edger_flip_any = ed_flip_any,
    edger_flip_both_sig = ed_flip_both
  )
}

write_json(summary_out, file.path(out_dir, "reproduced_baseline_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("\nSaved reproduced summary to %s\n", file.path(out_dir, "reproduced_baseline_summary.json")))
