# Reproduce R DESeq2 1.54.1 paired pseudobulk verification of the CXCL16 and JUN boundary-cell flips.
# Usage: Rscript scripts/02b_run_r_baselines.R
suppressPackageStartupMessages({
  library(DESeq2)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
res_dir <- normalizePath(file.path(script_dir, "..", "results"))

meta <- read.csv(file.path(res_dir, "pseudobulk_metadata.csv"), row.names = 1, check.names = FALSE)
meta$donor <- factor(meta$donor)
meta$condition <- factor(meta$condition, levels = c("ctrl", "stim"))

run_deseq2 <- function(csv_path) {
  cnt <- read.csv(csv_path, row.names = 1, check.names = FALSE)
  mat <- t(as.matrix(cnt))
  storage.mode(mat) <- "integer"
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ donor + condition)
  dds <- DESeq(dds, quiet = TRUE)
  as.data.frame(results(dds, contrast = c("condition", "stim", "ctrl"), alpha = 0.05))
}

r_base <- run_deseq2(file.path(res_dir, "pseudobulk_baseline.csv"))
r_cx2  <- run_deseq2(file.path(res_dir, "pseudobulk_reassigned.csv"))
r_cx5  <- run_deseq2(file.path(res_dir, "pseudobulk_reassigned_cxcl16_5pct.csv"))
r_jun2 <- run_deseq2(file.path(res_dir, "pseudobulk_reassigned_jun_2pct.csv"))

cat(sprintf("R DESeq2 %s paired pseudobulk baseline DEGs (BH < 0.05): %d / %d\n",
            as.character(packageVersion("DESeq2")),
            sum(!is.na(r_base$padj) & r_base$padj < 0.05), nrow(r_base)))
cat(sprintf("CXCL16 baseline   : log2FC=%+.3f, padj=%.5f\n", r_base["CXCL16", "log2FoldChange"], r_base["CXCL16", "padj"]))
cat(sprintf("CXCL16 (74 cells) : log2FC=%+.3f, padj=%.5f\n", r_cx2["CXCL16", "log2FoldChange"],  r_cx2["CXCL16", "padj"]))
cat(sprintf("CXCL16 (177 cells): log2FC=%+.3f, padj=%.5f\n", r_cx5["CXCL16", "log2FoldChange"],  r_cx5["CXCL16", "padj"]))
cat(sprintf("JUN    baseline   : log2FC=%+.3f, padj=%.5f\n", r_base["JUN", "log2FoldChange"],    r_base["JUN", "padj"]))
cat(sprintf("JUN    (61 cells) : log2FC=%+.3f, padj=%.5f\n", r_jun2["JUN", "log2FoldChange"],    r_jun2["JUN", "padj"]))
cat(sprintf("ISG15  baseline   : log2FC=%+.3f, padj=%.3e | reassigned: log2FC=%+.3f, padj=%.3e\n",
            r_base["ISG15", "log2FoldChange"], r_base["ISG15", "padj"],
            r_cx2["ISG15", "log2FoldChange"],  r_cx2["ISG15", "padj"]))
