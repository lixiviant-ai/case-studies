# Rscript --vanilla replay_counts.R count_example rrun
# Reproduce the R DESeq2 baseline on the synthetic 256-gene 6v6 count matrix.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) > 0) args[1] else "count_example"
out <- if (length(args) > 1) args[2] else "rrun"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
getit <- function(x) read.delim(file.path(input, paste0(x, ".tsv")), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
counts <- as.matrix(getit("counts"))
meta <- getit("metadata")
sig <- getit("signature")
stopifnot(
  nrow(counts) == 256, ncol(counts) == 12,
  identical(colnames(counts), rownames(meta)),
  identical(rownames(counts), rownames(sig)),
  !anyDuplicated(colnames(counts)),
  all(is.finite(counts)), all(counts >= 0), all(counts == round(counts)),
  !anyNA(meta$condition), all(colSums(counts) == 1e6)
)
meta$condition <- factor(meta$condition, levels = c("control", "comparison"))
stopifnot(!anyNA(meta$condition), all(table(meta$condition) == 6))
dds <- DESeqDataSetFromMatrix(counts, meta, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
contrast <- c("condition", "comparison", "control")
r <- as.data.frame(results(dds, contrast = contrast, alpha = 0.05))
p <- as.data.frame(results(dds, contrast = contrast, alpha = 0.05, independentFiltering = FALSE, cooksCutoff = FALSE))
same <- identical(r, p)
output <- data.frame(gene_id = rownames(r), r, check.names = FALSE, row.names = NULL)
write_tsv <- function(data, name) write.table(data, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
write_tsv(output, "deseq2_results.tsv")
raw <- !is.na(r$pvalue) & r$pvalue < 0.05
adj <- !is.na(r$padj) & r$padj < 0.05
extra <- raw & !adj
shifted <- sig$type_A != sig$type_B
f <- r["SYN_MARK", ]
summary <- data.frame(
  R = as.character(getRversion()),
  DESeq2 = as.character(packageVersion("DESeq2")),
  trend = attr(dispersionFunction(dds), "fitType"),
  identical_numeric_results = same,
  adjusted = sum(adj),
  raw = sum(raw),
  raw_only = sum(extra),
  adjusted_shifted = sum(adj & shifted),
  adjusted_flat = sum(adj & !shifted),
  raw_only_flat = sum(extra & !shifted),
  lfc = f$log2FoldChange,
  padj = f$padj,
  min_adj_extra = min(r$padj[extra]),
  max_adj_extra = max(r$padj[extra])
)
print(summary, digits = 10)
print(r[adj, ], digits = 8)
write_tsv(summary, "comparison.tsv")
write_tsv(data.frame(output, called_adj = adj, called_raw = raw, different_profiles = shifted)[raw | adj, ], "gene_check.tsv")
if (!same) write_tsv(data.frame(gene_id = rownames(p), p, row.names = NULL), "unfiltered.tsv")
capture.output(sessionInfo(), file = file.path(out, "R_session.txt"))
if (sum(adj) != 7L || !adj[match("SYN_MARK", rownames(r))]) {
  message("Check version or input drift before using the published text.")
}
