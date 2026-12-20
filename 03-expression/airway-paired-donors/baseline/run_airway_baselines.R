# Paired airway smooth muscle RNA-seq baselines (Himes et al. 2014, GSE52778)
# Reconstructs the 16,139-gene paired matrix from Bioconductor airway and fits
# DESeq2 (Wald & LRT, default & matched-family), edgeR (QL-F default & robust),
# limma-voom, all 4 leave-one-donor-out (LODO) refits, and all 3 balanced 2-vs-2 null swaps.
#
# Usage:
#   Rscript baseline/run_airway_baselines.R out
#   Rscript baseline/run_airway_baselines.R out path/to/counts.tsv path/to/metadata.tsv
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(1L, 3L))
out_dir <- args[[1]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tsv <- function(x, path) {
  f <- file(path, open = "wb")
  on.exit(close(f))
  write.table(x, f, row.names = FALSE, quote = FALSE, sep = "\t", eol = "\n")
}

if (length(args) == 1L) {
  suppressPackageStartupMessages(library(airway))
  data(airway, package = "airway")
  airway$cell <- relevel(factor(airway$cell), ref = "N052611")
  airway$dex  <- relevel(factor(airway$dex), ref = "untrt")
  stopifnot(all(table(airway$cell, airway$dex) == 1L), ncol(airway) == 8L)
  keep <- rowSums(assay(airway) >= 10L) >= 4L
  expressed <- airway[keep, ]
  stopifnot(nrow(airway) == 63677L, nrow(expressed) == 16139L, !anyDuplicated(rownames(expressed)))
  samples <- colnames(expressed)
  counts <- as.matrix(assay(expressed))
  storage.mode(counts) <- "integer"
  meta <- data.frame(
    observation_id = samples,
    sample_id = samples,
    donor_id = as.character(expressed$cell),
    condition = as.character(expressed$dex),
    stringsAsFactors = FALSE
  )
  tsv(data.frame(gene_id = rownames(expressed), counts, check.names = FALSE), file.path(out_dir, "counts.tsv"))
  tsv(meta, file.path(out_dir, "metadata.tsv"))
} else {
  counts_df <- read.delim(args[[2]], check.names = FALSE, stringsAsFactors = FALSE)
  counts <- as.matrix(counts_df[, -1, drop = FALSE])
  rownames(counts) <- counts_df[[1]]
  storage.mode(counts) <- "integer"
  meta <- read.delim(args[[3]], check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(identical(colnames(counts), meta$observation_id))
}

meta0 <- meta
meta$donor_id  <- relevel(factor(meta$donor_id), ref = "N052611")
meta$condition <- relevel(factor(meta$condition), ref = "untrt")
rownames(meta) <- meta$observation_id
gene_ids <- rownames(counts)

# 1. DESeq2 Wald (matched-family and default independent filtering) + LRT
dds0 <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ donor_id + condition)
dds_wald <- DESeq(dds0, test = "Wald", fitType = "parametric", quiet = TRUE)
res_wm   <- results(dds_wald, contrast = c("condition", "trt", "untrt"), independentFiltering = FALSE, cooksCutoff = FALSE)
res_wd05 <- results(dds_wald, contrast = c("condition", "trt", "untrt"), alpha = 0.05)
res_wd01 <- results(dds_wald, contrast = c("condition", "trt", "untrt"), alpha = 0.01)

dds_lrt <- DESeq(dds0, test = "LRT", reduced = ~ donor_id, fitType = "parametric", quiet = TRUE)
res_lm  <- results(dds_lrt, independentFiltering = FALSE, cooksCutoff = FALSE)

# 2. edgeR QL-F (default and robust) + limma-voom
design <- model.matrix(~ donor_id + condition, data = meta)
y <- estimateDisp(calcNormFactors(DGEList(counts = counts), method = "TMM"), design)
tab_ql     <- glmQLFTest(glmQLFit(y, design), coef = "conditiontrt")$table
tab_ql$padj <- p.adjust(tab_ql$PValue, method = "BH")
tab_ql_rob <- glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = "conditiontrt")$table
tab_ql_rob$padj <- p.adjust(tab_ql_rob$PValue, method = "BH")
tab_voom   <- topTable(eBayes(lmFit(voom(y, design, plot = FALSE), design)),
                       coef = "conditiontrt", number = Inf, sort.by = "none")

write.csv(data.frame(
  gene_id = gene_ids,
  deseq2_log2fc = res_wm$log2FoldChange, deseq2_lfc_se = res_wm$lfcSE,
  deseq2_wald_p = res_wm$pvalue, deseq2_wald_padj_matched = res_wm$padj,
  deseq2_wald_padj_def01 = res_wd01$padj, deseq2_wald_padj_def05 = res_wd05$padj,
  deseq2_lrt_p = res_lm$pvalue, deseq2_lrt_padj_matched = res_lm$padj,
  edger_ql_logfc = tab_ql$logFC, edger_ql_p = tab_ql$PValue, edger_ql_padj = tab_ql$padj,
  edger_ql_rob_padj = tab_ql_rob$padj,
  voom_logfc = tab_voom$logFC, voom_p = tab_voom$P.Value, voom_padj = tab_voom$adj.P.Val,
  stringsAsFactors = FALSE
), file.path(out_dir, "r_baselines_all_genes.csv"), row.names = FALSE)

# 3. Paired Leave-One-Donor-Out (LODO) across all 4 donors
donors <- levels(meta$donor_id)
lodo <- data.frame(gene_id = gene_ids, stringsAsFactors = FALSE)
for (d in donors) {
  keep_s <- meta$donor_id != d
  ms <- meta[keep_s, , drop = FALSE]
  ms$donor_id <- droplevels(ms$donor_id)
  cs <- counts[, keep_s, drop = FALSE]
  ds <- DESeq(DESeqDataSetFromMatrix(cs, ms, ~ donor_id + condition), test = "Wald", fitType = "parametric", quiet = TRUE)
  rs <- results(ds, contrast = c("condition", "trt", "untrt"), independentFiltering = FALSE, cooksCutoff = FALSE)
  des_s <- model.matrix(~ donor_id + condition, data = ms)
  ys <- estimateDisp(calcNormFactors(DGEList(cs), method = "TMM"), des_s)
  qls <- glmQLFTest(glmQLFit(ys, des_s), coef = "conditiontrt")$table
  qls$padj <- p.adjust(qls$PValue, method = "BH")
  vts <- topTable(eBayes(lmFit(voom(ys, des_s, plot = FALSE), des_s)), coef = "conditiontrt", number = Inf, sort.by = "none")
  lodo[[paste0("deseq2_padj_drop_", d)]]   <- rs$padj
  lodo[[paste0("edger_ql_padj_drop_", d)]] <- qls$padj
  lodo[[paste0("voom_padj_drop_", d)]]     <- vts$adj.P.Val
}
write.csv(lodo, file.path(out_dir, "r_lodo_all_genes.csv"), row.names = FALSE)

# 4. Exhaustive 3 balanced 2-vs-2 donor sign-flip null swaps
swaps <- list(
  swap1_N052611_N080611 = c("N052611", "N080611"),
  swap2_N052611_N061011 = c("N052611", "N061011"),
  swap3_N052611_N61311  = c("N052611", "N61311")
)
null_rows <- list()
for (nm in names(swaps)) {
  m <- meta0
  flip <- m$donor_id %in% swaps[[nm]]
  m$condition[flip] <- ifelse(m$condition[flip] == "trt", "untrt", "trt")
  m$donor_id  <- relevel(factor(m$donor_id), ref = "N052611")
  m$condition <- relevel(factor(m$condition), ref = "untrt")
  rownames(m) <- m$observation_id
  dn <- DESeq(DESeqDataSetFromMatrix(counts, m, ~ donor_id + condition), test = "Wald", fitType = "parametric", quiet = TRUE)
  r_m <- results(dn, contrast = c("condition", "trt", "untrt"), independentFiltering = FALSE, cooksCutoff = FALSE)
  r_d01 <- results(dn, contrast = c("condition", "trt", "untrt"), alpha = 0.01)
  r_d05 <- results(dn, contrast = c("condition", "trt", "untrt"), alpha = 0.05)
  des_n <- model.matrix(~ donor_id + condition, data = m)
  yn <- estimateDisp(calcNormFactors(DGEList(counts), method = "TMM"), des_n)
  qln <- glmQLFTest(glmQLFit(yn, des_n), coef = "conditiontrt")$table
  qln$padj <- p.adjust(qln$PValue, method = "BH")
  vtn <- topTable(eBayes(lmFit(voom(yn, des_n, plot = FALSE), des_n)), coef = "conditiontrt", number = Inf, sort.by = "none")
  for (q in c(0.01, 0.05)) {
    rd <- if (q == 0.01) r_d01 else r_d05
    null_rows[[length(null_rows) + 1L]] <- data.frame(
      swap_id = nm, bh_cutoff = q,
      deseq2_matched = sum(r_m$padj <= q, na.rm = TRUE),
      deseq2_default = sum(rd$padj <= q, na.rm = TRUE),
      edger_ql = sum(qln$padj <= q, na.rm = TRUE),
      voom = sum(vtn$adj.P.Val <= q, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
}
write.csv(do.call(rbind, null_rows), file.path(out_dir, "r_null_swaps.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
