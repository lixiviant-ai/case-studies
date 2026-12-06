#!/usr/bin/env Rscript
# Reproducible Baseline: Identifier Mapping Row-Order Flips in Reactome Pathway ORA
# Dataset: Himes et al. (2014) human airway smooth muscle RNA-seq (GSE52778; Bioconductor `airway`)
# Annotation: Bioconductor 3.24 `org.Hs.eg.db` 3.24.6 (NCBI 2026-Oct22) + Reactome Release 98 (CC BY 4.0)
#
# Usage:
#   Rscript run_enrichment_mapping_baseline.R [inputs_dir]
# Defaults to `./inputs` (frozen public TSVs + Reactome 98 GMT shipped in companion/inputs/)
# so results reproduce deterministically regardless of the user's local org.Hs.eg.db version.

args <- commandArgs(trailingOnly = TRUE)
inputs_dir <- if (length(args) >= 1L) args[1] else "inputs"

univ_path <- file.path(inputs_dir, "universe.tsv")
query_path <- file.path(inputs_dir, "query.tsv")
map_path <- file.path(inputs_dir, "mapping.tsv")
gmt_path <- file.path(inputs_dir, "pathways.gmt")

stopifnot(file.exists(univ_path), file.exists(query_path), file.exists(map_path), file.exists(gmt_path))

universe <- readLines(univ_path, warn = FALSE)[-1]
qdf      <- read.delim(query_path, stringsAsFactors = FALSE)
mdf      <- read.delim(map_path, stringsAsFactors = FALSE)

N_bg    <- length(universe)
deg_ids <- qdf$source_id[qdf$selected == 1L]
deg_tab <- table(mdf$source_id[mdf$source_id %in% deg_ids])
ambig_n <- sum(deg_tab > 1L)
n_assign <- prod(as.numeric(deg_tab[deg_tab > 1L]))

cat(sprintf("Mapped ENSGs: %d | Canonical background N = %d HGNC symbols\n", nrow(qdf), N_bg))
cat(sprintf("Selected DEGs (padj <= 0.05): %d | Ambiguous DEGs: %d (%.2f%%) | Legal assignments: %.0f\n",
            length(deg_ids), ambig_n, 100 * ambig_n / length(deg_ids), n_assign))

# Parse Reactome Release 98 GMT (term_id \t description \t gene1 \t gene2 ...)
gmt_lines <- readLines(gmt_path, warn = FALSE)
gmt_list <- lapply(gmt_lines, function(ln) {
  p <- strsplit(ln, "\t", fixed = TRUE)[[1]]
  all_genes <- unique(p[3:length(p)])
  bg_genes  <- intersect(all_genes, universe)
  list(term_id = p[1], description = p[2], all_genes = all_genes, bg_genes = bg_genes, sz = length(bg_genes))
})
M_terms <- length(gmt_list)
cat(sprintf("Eligible Reactome Release 98 pathways (10 <= size <= 500 in background): M = %d\n\n", M_terms))

# Collapse 1-to-many mapping table by row order: A->Z (first) vs Z->A (last) vs uncollapsed
m_az <- mdf[order(mdf$source_id, mdf$entity_id), ]
m_az <- m_az[!duplicated(m_az$source_id), ]

m_za <- mdf[order(mdf$source_id, -xtfrm(mdf$entity_id)), ]
m_za <- m_za[!duplicated(m_za$source_id), ]

S_az <- unique(m_az$entity_id[m_az$source_id %in% deg_ids])
S_za <- unique(m_za$entity_id[m_za$source_id %in% deg_ids])
S_uncollapsed <- unique(mdf$entity_id[mdf$source_id %in% deg_ids])

run_ora <- function(S_vec) {
  n_q  <- length(S_vec)
  k    <- vapply(gmt_list, function(g) sum(g$bg_genes %in% S_vec), integer(1))
  m    <- vapply(gmt_list, function(g) g$sz, integer(1))
  p    <- phyper(k - 1L, m, N_bg - m, n_q, lower.tail = FALSE)
  padj <- p.adjust(p, method = "BH")
  data.frame(
    term_id = vapply(gmt_list, `[[`, character(1), "term_id"),
    description = vapply(gmt_list, `[[`, character(1), "description"),
    sz = m, k = k, raw_p = p, padj = padj,
    stringsAsFactors = FALSE
  )
}

ora_az <- run_ora(S_az)
ora_za <- run_ora(S_za)
ora_un <- run_ora(S_uncollapsed)

flips <- which((ora_az$padj <= 0.05) != (ora_za$padj <= 0.05))
cat(sprintf("Standard hypergeometric + BH (N = %d, M = %d):\n", N_bg, M_terms))
cat(sprintf("  A->Z (first):       |S| = %d, significant at 5%% BH = %d\n", length(S_az), sum(ora_az$padj <= 0.05)))
cat(sprintf("  Z->A (last):        |S| = %d, significant at 5%% BH = %d\n", length(S_za), sum(ora_za$padj <= 0.05)))
cat(sprintf("  Uncollapsed (bitr): |S| = %d, significant at 5%% BH = %d (double-counts 1-to-many hits)\n",
            length(S_uncollapsed), sum(ora_un$padj <= 0.05)))
cat(sprintf("  Pathways flipping across 5%% BH FDR between A->Z and Z->A: %d\n", length(flips)))
print(data.frame(
  term_id = ora_az$term_id[flips],
  description = ora_az$description[flips],
  k_az = ora_az$k[flips], padj_az = round(ora_az$padj[flips], 5),
  k_za = ora_za$k[flips], padj_za = round(ora_za$padj[flips], 5)
), row.names = FALSE)

# Direct two-mapping verification check:
# Replace only the 4 priority placeholder/intronic mappings with their canonical HGNC symbols:
#   ENSG00000182621 -> PLCB1, ENSG00000151067 -> CACNA1C, ENSG00000159216 -> RUNX1, ENSG00000197943 -> PLCG2
curated_map <- setNames(m_az$entity_id, m_az$source_id)
curated_map[c("ENSG00000182621", "ENSG00000151067", "ENSG00000159216", "ENSG00000197943")] <-
  c("PLCB1", "CACNA1C", "RUNX1", "PLCG2")
ora_cur <- run_ora(unique(unname(curated_map[deg_ids])))

cat("\nTwo-mapping verification check (A->Z vs Z->A vs canonical 4-row curated mapping):\n")
for (tid in c("R-HSA-4086398", "R-HSA-163685")) {
  idx <- match(tid, ora_az$term_id)
  cat(sprintf("  %s (%s): A->Z k=%d padj=%.5f | Z->A k=%d padj=%.5f | Curated k=%d padj=%.5f\n",
              tid, ora_az$description[idx],
              ora_az$k[idx], ora_az$padj[idx],
              ora_za$k[idx], ora_za$padj[idx],
              ora_cur$k[idx], ora_cur$padj[idx]))
}

# What happens in clusterProfiler::enricher()
if (requireNamespace("clusterProfiler", quietly = TRUE)) {
  suppressPackageStartupMessages(library(clusterProfiler))
  t2g <- do.call(rbind, lapply(gmt_list, function(g) data.frame(term = g$term_id, gene = g$all_genes, stringsAsFactors = FALSE)))
  t2n <- do.call(rbind, lapply(gmt_list, function(g) data.frame(term = g$term_id, name = g$description, stringsAsFactors = FALSE)))
  cp_az <- as.data.frame(enricher(S_az, universe = universe, TERM2GENE = t2g, TERM2NAME = t2n,
                                  pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500))
  cp_za <- as.data.frame(enricher(S_za, universe = universe, TERM2GENE = t2g, TERM2NAME = t2n,
                                  pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500))
  cp_flips <- sort(union(setdiff(cp_az$ID, cp_za$ID), setdiff(cp_za$ID, cp_az$ID)))
  cat(sprintf("\nclusterProfiler::enricher() (intersects background to %d GMT-annotated symbols):\n",
              length(intersect(universe, t2g$gene))))
  cat(sprintf("  A->Z significant = %d | Z->A significant = %d | Flips = %d (%s)\n",
              nrow(cp_az), nrow(cp_za), length(cp_flips), paste(cp_flips, collapse = ", ")))
}
