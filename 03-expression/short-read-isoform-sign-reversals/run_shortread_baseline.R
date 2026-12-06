#!/usr/bin/env Rscript
# Companion Script: Illumina Short-Read Baseline (Salmon + tximport + DESeq2 + Swish)
# LRGASP Human Differentiation Benchmark (H1-hESC ENCSR588EJX vs. H1-DE ENCSR266XAJ, n=3 vs. n=3)
# Usage: Rscript run_shortread_baseline.R <salmon_dir> <tx2gene_tsv> <out_dir>

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(fishpond)
  library(SummarizedExperiment)
  library(readr)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
salmon_dir  <- if (length(args) >= 1) args[1] else "data/salmon"
tx2gene_tsv <- if (length(args) >= 2) args[2] else "refs/tx2gene.tsv"
out_dir     <- if (length(args) >= 3) args[3] else "results/shortread_baseline"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tx2gene <- as.data.frame(read_tsv(tx2gene_tsv, show_col_types = FALSE))
rownames(tx2gene) <- tx2gene$transcript_id

samples <- data.frame(
  sample_id = c(
    "H1_hESC_rep1", "H1_hESC_rep2", "H1_hESC_rep3",
    "H1_DE_rep1",   "H1_DE_rep2",   "H1_DE_rep3"
  ),
  condition = factor(
    c("H1_hESC", "H1_hESC", "H1_hESC", "H1_DE", "H1_DE", "H1_DE"),
    levels = c("H1_hESC", "H1_DE")
  ),
  stringsAsFactors = FALSE
)
rownames(samples) <- samples$sample_id

files <- file.path(salmon_dir, samples$sample_id, "quant.sf")
names(files) <- samples$sample_id
stopifnot(all(file.exists(files)))

# Import point estimates and Salmon's 30 inferential bootstrap replicates
txi <- tximport(
  files,
  type = "salmon",
  txOut = TRUE,
  countsFromAbundance = "no",
  dropInfReps = FALSE
)

# Exclude ERCC/SIRV spike-ins from endogenous differential expression
common_tx <- intersect(rownames(txi$counts), tx2gene$transcript_id)
endo_tx   <- common_tx[tx2gene[common_tx, "is_spikein"] == 0]
endo_idx  <- match(endo_tx, rownames(txi$counts))

txi_endo <- list(
  abundance = txi$abundance[endo_tx, , drop = FALSE],
  counts    = txi$counts[endo_tx, , drop = FALSE],
  length    = txi$length[endo_tx, , drop = FALSE],
  countsFromAbundance = txi$countsFromAbundance
)

# 1) DESeq2 transcript-level differential expression (contrast: H1_DE vs. H1_hESC)
keep_deseq <- rowSums(txi_endo$counts >= 10) >= 2
txi_deseq <- list(
  abundance = txi_endo$abundance[keep_deseq, , drop = FALSE],
  counts    = txi_endo$counts[keep_deseq, , drop = FALSE],
  length    = pmax(txi_endo$length[keep_deseq, , drop = FALSE], 1.0),
  countsFromAbundance = txi_endo$countsFromAbundance
)
dds <- DESeqDataSetFromTximport(txi_deseq, colData = samples, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res_deseq <- as.data.frame(results(dds, contrast = c("condition", "H1_DE", "H1_hESC")))
res_deseq$transcript_id <- rownames(res_deseq)

# 2) Swish (fishpond) non-parametric bootstrap differential analysis
n_boot <- ncol(txi$infReps[[1]])
assays_list <- list(
  counts    = txi_endo$counts,
  abundance = txi_endo$abundance,
  length    = txi_endo$length
)
for (b in seq_len(n_boot)) {
  mat <- sapply(seq_along(txi$infReps), function(s_idx) txi$infReps[[s_idx]][endo_idx, b])
  colnames(mat) <- samples$sample_id
  rownames(mat) <- endo_tx
  assays_list[[paste0("infRep", b)]] <- mat
}
se <- SummarizedExperiment(assays = assays_list, colData = samples)
set.seed(20261204L)
se <- scaleInfReps(se, quiet = TRUE)
se <- labelKeep(se, minCount = 10, minN = 2)
se_keep <- swish(se[mcols(se)$keep, ], x = "condition", nperms = 100, quiet = TRUE)
res_swish <- as.data.frame(mcols(se_keep))
res_swish$transcript_id <- rownames(se_keep)

# Filter to multi-isoform human protein-coding loci (>=50 locus reads/sample, >=5 TPM in >=1 condition)
gene_ids <- tx2gene[endo_tx, "gene_id"]
locus_reads <- rowsum(txi_endo$counts, group = gene_ids, reorder = FALSE)
min_locus <- apply(locus_reads, 1, min)

df <- data.frame(
  transcript_id    = endo_tx,
  gene_id          = gene_ids,
  gene_name        = tx2gene[endo_tx, "gene_name"],
  is_multi_iso_pc  = tx2gene[endo_tx, "is_multi_iso_pc"],
  sr_mean_tpm_hesc = rowMeans(txi_endo$abundance[, 1:3, drop = FALSE]),
  sr_mean_tpm_de   = rowMeans(txi_endo$abundance[, 4:6, drop = FALSE]),
  min_locus_reads  = as.numeric(min_locus[gene_ids]),
  stringsAsFactors = FALSE
)
df$max_cond_tpm <- pmax(df$sr_mean_tpm_hesc, df$sr_mean_tpm_de)
di <- match(df$transcript_id, res_deseq$transcript_id)
si <- match(df$transcript_id, res_swish$transcript_id)
df$deseq2_log2FC <- res_deseq$log2FoldChange[di]
df$deseq2_padj   <- res_deseq$padj[di]
df$swish_log2FC  <- res_swish$log2FC[si]
df$swish_qvalue  <- res_swish$qvalue[si]

df$eligible <- (df$is_multi_iso_pc == 1L) & (df$min_locus_reads >= 50) & (df$max_cond_tpm >= 5.0)
df$deseq2_confident <- df$eligible & !is.na(df$deseq2_padj) & (df$deseq2_padj <= 0.05) & (abs(df$deseq2_log2FC) >= 1.0)
df$swish_confident  <- df$eligible & !is.na(df$swish_qvalue) & (df$swish_qvalue <= 0.05) & (abs(df$swish_log2FC) >= 1.0)

write_tsv(df[df$deseq2_confident, ], file.path(out_dir, "shortread_deseq2_confident.tsv"))
cat(sprintf("Wrote %d confident short-read isoform calls across %d multi-isoform PC genes.\n",
            sum(df$deseq2_confident), length(unique(df$gene_id[df$deseq2_confident]))))
