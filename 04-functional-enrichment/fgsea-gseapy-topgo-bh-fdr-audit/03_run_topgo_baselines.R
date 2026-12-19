#!/usr/bin/env Rscript
# Reproduce the topGO classic, elim, and weight01 baselines on airway (GSE52778) GO:CC (size 10..200).
# Requires Bioconductor packages: topGO, GO.db, org.Hs.eg.db.

suppressPackageStartupMessages({
  library(topGO)
  library(GO.db)
  library(org.Hs.eg.db)
})

args <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args, value = TRUE)
root_dir <- if (length(script_flag) > 0) dirname(normalizePath(sub("^--file=", "", script_flag[1]))) else getwd()
inp_dir <- file.path(root_dir, "inputs")

rk <- read.delim(file.path(inp_dir, "airway_1to1_ranked.tsv"), stringsAsFactors = FALSE)
gl <- factor(as.integer(rk$padj < 0.05), levels = c(0L, 1L))
names(gl) <- rk$symbol

gd <- suppressMessages(new(
  "topGOdata",
  ontology = "CC",
  allGenes = gl,
  nodeSize = 10,
  annot = annFUN.org,
  mapping = "org.Hs.eg.db",
  ID = "symbol"
))

all_terms <- usedGO(gd)
git <- genesInTerm(gd, all_terms)
sz <- lengths(git)
keep <- sort(all_terms[sz >= 10 & sz <= 200])

r_cl <- suppressMessages(runTest(gd, algorithm = "classic", statistic = "fisher"))
r_el <- suppressMessages(runTest(gd, algorithm = "elim", statistic = "fisher"))
r_w1 <- suppressMessages(runTest(gd, algorithm = "weight01", statistic = "fisher"))

p_cl <- as.numeric(score(r_cl)[keep])
p_el <- as.numeric(score(r_el)[keep])
p_w1 <- as.numeric(score(r_w1)[keep])

bh_cl <- p.adjust(p_cl, method = "BH")
bh_el <- p.adjust(p_el, method = "BH")
bh_w1 <- p.adjust(p_w1, method = "BH")

cat(sprintf("topGO %s | GO:CC (size 10..200): M=%d terms | universe=%d | DEGs=%d\n",
            as.character(packageVersion("topGO")), length(keep), length(genes(gd)), length(sigGenes(gd))))
cat(sprintf("  classic  + BH < 0.05 : %d\n", sum(bh_cl < 0.05)))
cat(sprintf("  elim     p < 0.01    : %d\n", sum(p_el < 0.01)))
cat(sprintf("  elim     + BH < 0.05 : %d\n", sum(bh_el < 0.05)))
cat(sprintf("  weight01 p < 0.01    : %d\n", sum(p_w1 < 0.01)))
cat(sprintf("  weight01 + BH < 0.05 : %d\n", sum(bh_w1 < 0.05)))

focus <- c("GO:0005604", "GO:0140139", "GO:0140144", "GO:0098644", "GO:0031594", "GO:0005903", "GO:0014704")
cat("\nFocused GO:CC terms:\n")
for (tid in focus) {
  i <- match(tid, keep)
  if (!is.na(i)) {
    cat(sprintf("  %s | cl_p=%.2e | el_p=%.2e (BH=%.4f) | w01_p=%.2e (BH=%.4f) | %s\n",
                tid, p_cl[i], p_el[i], bh_el[i], p_w1[i], bh_w1[i], as.character(Term(tid))))
  }
}
