#!/usr/bin/env Rscript
# Reproduce the 50-seed fgsea sweep on airway (GSE52778) x MSigDB 2026.2.Hs C2:CP:PID.
# Tests fgseaSimple (1k) and fgseaMultilevel (1k, 10k) at gseaParam = 0 (matched) and gseaParam = 1 (default).

suppressPackageStartupMessages({
  library(fgsea)
})

args <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args, value = TRUE)
root_dir <- if (length(script_flag) > 0) dirname(normalizePath(sub("^--file=", "", script_flag[1]))) else getwd()
inp_dir <- file.path(root_dir, "inputs")

rk <- read.delim(file.path(inp_dir, "airway_1to1_ranked.tsv"), stringsAsFactors = FALSE)
stats <- sort(setNames(as.numeric(rk$stat), rk$symbol), decreasing = TRUE)

read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  res <- list()
  for (ln in lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) >= 3) {
      genes <- sort(intersect(unique(parts[3:length(parts)]), names(stats)))
      if (length(genes) >= 15 && length(genes) <= 500) {
        res[[parts[1]]] <- genes
      }
    }
  }
  res[sort(names(res))]
}

pw <- read_gmt(file.path(inp_dir, "c2.cp.pid.v2026.2.Hs.symbols.gmt"))
cat(sprintf("fgsea %s | M=%d PID sets | N=%d ranked genes\n",
            as.character(packageVersion("fgsea")), length(pw), length(stats)))

run_sweep <- function(label, mode, nperm, gsea_param, seeds = 1:50) {
  out_list <- vector("list", length(seeds))
  for (i in seq_along(seeds)) {
    s <- seeds[i]
    set.seed(s)
    r <- if (mode == "simple") {
      suppressWarnings(fgseaSimple(pathways = pw, stats = stats, nperm = nperm, gseaParam = gsea_param, nproc = 1))
    } else {
      suppressWarnings(fgseaMultilevel(pathways = pw, stats = stats, nPermSimple = nperm, gseaParam = gsea_param, nproc = 1))
    }
    out_list[[i]] <- data.frame(seed = s, pathway_id = r$pathway, padj = r$padj, pval = r$pval, stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, out_list)
  tab <- tapply(!is.na(df$padj) & df$padj <= 0.05, df$pathway_id, sum)
  per_seed <- tapply(!is.na(df$padj) & df$padj <= 0.05, df$seed, sum)
  cat(sprintf("  %-26s always=%3d | seed-flips=%3d | never=%3d | calls/seed=%d..%d\n",
              label, sum(tab == length(seeds)), sum(tab > 0 & tab < length(seeds)),
              sum(tab == 0), min(per_seed), max(per_seed)))
}

run_sweep("fgseaSimple(1k, w=0)",     "simple",     1000,  0, 1:50)
run_sweep("fgseaMultilevel(1k, w=0)", "multilevel", 1000,  0, 1:50)
run_sweep("fgseaMultilevel(10k, w=0)","multilevel", 10000, 0, 1:50)
run_sweep("fgseaSimple(1k, w=1)",     "simple",     1000,  1, 1:50)
run_sweep("fgseaMultilevel(1k, w=1)", "multilevel", 1000,  1, 1:50)
run_sweep("fgseaMultilevel(10k, w=1)","multilevel", 10000, 1, 1:50)
