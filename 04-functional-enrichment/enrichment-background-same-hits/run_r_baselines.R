# Versioned R Baselines for enrichment-background-same-hits
# Runs base R stats::phyper + stats::p.adjust(method = "BH") AND
# Bioconductor clusterProfiler::enricher() on the projected m000111 mapping
# (3,811 selected symbols, 14,001 full candidate universe, 1,564 Reactome 98 terms),
# restoring options(enrichment_force_universe) after each arm and saving sessionInfo().

suppressPackageStartupMessages({
  library(jsonlite)
  library(stats)
})

args <- commandArgs(trailingOnly = TRUE)
study_dir <- if (length(args) >= 1) args[[1]] else "."
out_dir   <- if (length(args) >= 2) args[[2]] else file.path(study_dir, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load exact m000111 inputs & Reactome 98 GMT
batch_full <- fromJSON(file.path(study_dir, "examples", "batch_full.json"), simplifyMatrix = FALSE)
batch_cov  <- fromJSON(file.path(study_dir, "examples", "batch_covered.json"), simplifyMatrix = FALSE)
paired_ref <- read.csv(file.path(study_dir, "results", "paired_terms.csv"), stringsAsFactors = FALSE)

universe_full <- as.character(batch_full$universe)
selected_full <- as.character(batch_full$contrasts[[1]])
universe_cov  <- as.character(batch_cov$universe)
selected_cov  <- as.character(batch_cov$contrasts[[1]])

stopifnot(length(universe_full) == 14001L, length(selected_full) == 3811L)
stopifnot(length(universe_cov)  == 7642L,  length(selected_cov)  == 2285L)

gmt_lines <- readLines(file.path(study_dir, "inputs", "pathways.gmt"), warn = FALSE)
stopifnot(length(gmt_lines) == 1564L)

term_ids   <- character(length(gmt_lines))
term_names <- character(length(gmt_lines))
term_genes <- vector("list", length(gmt_lines))
t2g_term   <- character(0)
t2g_gene   <- character(0)

for (i in seq_along(gmt_lines)) {
  parts <- strsplit(gmt_lines[[i]], "\t", fixed = TRUE)[[1]]
  tid   <- parts[[1]]
  tname <- parts[[2]]
  genes <- unique(intersect(parts[-(1:2)], universe_full))
  term_ids[[i]]   <- tid
  term_names[[i]] <- tname
  term_genes[[i]] <- genes
}
names(term_genes) <- term_ids
term2gene <- data.frame(
  term = rep(term_ids, lengths(term_genes)),
  gene = unlist(term_genes, use.names = FALSE),
  stringsAsFactors = FALSE
)
term2name <- data.frame(
  term = term_ids,
  name = term_names,
  stringsAsFactors = FALSE
)

covered_from_gmt <- unique(term2gene$gene)
stopifnot(length(covered_from_gmt) == 7642L, setequal(covered_from_gmt, universe_cov))
stopifnot(setequal(intersect(selected_full, covered_from_gmt), selected_cov))

K_vec <- lengths(term_genes)
k_vec <- vapply(term_genes, function(g) sum(g %in% selected_full), integer(1))
nz_idx <- which(k_vec > 0L)
stopifnot(length(nz_idx) == 1552L, sum(k_vec == 0L) == 12L)

focal_id <- "R-HSA-2219528"
f_i <- match(focal_id, term_ids)
stopifnot(!is.na(f_i), K_vec[[f_i]] == 74L, k_vec[[f_i]] == 32L)

# 2. Matched base R phyper / p.adjust(method = "BH")
p_full_all <- phyper(k_vec - 1L, K_vec, length(universe_full) - K_vec, length(selected_full), lower.tail = FALSE)
bh_full_all <- p.adjust(p_full_all, method = "BH")

p_cov_all <- phyper(k_vec - 1L, K_vec, length(universe_cov) - K_vec, length(selected_cov), lower.tail = FALSE)
bh_cov_all <- p.adjust(p_cov_all, method = "BH")

bh_full_nz <- rep(NA_real_, length(term_ids))
bh_full_nz[nz_idx] <- p.adjust(p_full_all[nz_idx], method = "BH")

bh_cov_nz <- rep(NA_real_, length(term_ids))
bh_cov_nz[nz_idx] <- p.adjust(p_cov_all[nz_idx], method = "BH")

# Verify 100% parity with reproduce.py (paired_terms.csv)
ref_idx <- match(term_ids, paired_ref$id)
stopifnot(!anyNA(ref_idx))
max_diff_full_p  <- max(abs(p_full_all  - paired_ref$full_p[ref_idx]))
max_diff_full_bh <- max(abs(bh_full_all - paired_ref$full_bh[ref_idx]))
max_diff_cov_p   <- max(abs(p_cov_all   - paired_ref$covered_p[ref_idx]))
max_diff_cov_bh  <- max(abs(bh_cov_all  - paired_ref$covered_bh[ref_idx]))

stopifnot(sum(bh_full_all <= 0.05) == 152L)
stopifnot(sum(bh_cov_all  <= 0.05) == 82L)
stopifnot(sum(bh_full_nz  <= 0.05, na.rm = TRUE) == 154L)
stopifnot(sum(bh_cov_nz   <= 0.05, na.rm = TRUE) == 82L)
stopifnot(max_diff_full_bh < 1e-12, max_diff_cov_bh < 1e-12)

rows <- list()
add_row <- function(method, package_version, parameter_mode, bg_passed, bg_effective,
                    query_passed, query_effective, terms_tested, focal_bg_ratio, focal_gene_ratio,
                    focal_raw_p, focal_bh_padj, focal_decision_05, sig_bh_05, notes) {
  rows[[length(rows) + 1L]] <<- data.frame(
    method = method,
    package_version = package_version,
    parameter_mode = parameter_mode,
    bg_passed = bg_passed,
    bg_effective = bg_effective,
    query_passed = query_passed,
    query_effective = query_effective,
    terms_tested = terms_tested,
    focal_term = focal_id,
    focal_bg_ratio = focal_bg_ratio,
    focal_gene_ratio = focal_gene_ratio,
    focal_raw_p = focal_raw_p,
    focal_bh_padj = focal_bh_padj,
    focal_decision_05 = focal_decision_05,
    sig_bh_05 = sig_bh_05,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

r_ver <- paste0("R ", R.version$major, ".", R.version$minor, " / stats ", as.character(packageVersion("stats")))
add_row("base_R_phyper_full_all", r_ver, "matched_full_family",
        14001L, 14001L, 3811L, 3811L, 1564L, "74/14001", "32/3811",
        p_full_all[[f_i]], bh_full_all[[f_i]],
        ifelse(bh_full_all[[f_i]] <= 0.05, "pass", "miss"),
        sum(bh_full_all <= 0.05),
        sprintf("Exact match to reproduce.py (max|dp|=%.3e, max|dbh|=%.3e)", max_diff_full_p, max_diff_full_bh))

add_row("base_R_phyper_full_nonzero", r_ver, "nonzero_overlap_family_diagnostic",
        14001L, 14001L, 3811L, 3811L, 1552L, "74/14001", "32/3811",
        p_full_all[[f_i]], bh_full_nz[[f_i]],
        ifelse(bh_full_nz[[f_i]] <= 0.05, "pass", "miss"),
        sum(bh_full_nz <= 0.05, na.rm = TRUE),
        "Omits 12 zero-hit terms from BH denominator (M=1552); +2 family flips on full background")

add_row("base_R_phyper_covered_all", r_ver, "matched_covered_family",
        7642L, 7642L, 2285L, 2285L, 1564L, "74/7642", "32/2285",
        p_cov_all[[f_i]], bh_cov_all[[f_i]],
        ifelse(bh_cov_all[[f_i]] <= 0.05, "pass", "miss"),
        sum(bh_cov_all <= 0.05),
        sprintf("Exact match to reproduce.py (max|dp|=%.3e, max|dbh|=%.3e)", max_diff_cov_p, max_diff_cov_bh))

add_row("base_R_phyper_covered_nonzero", r_ver, "covered_nonzero_family_diagnostic",
        7642L, 7642L, 2285L, 2285L, 1552L, "74/7642", "32/2285",
        p_cov_all[[f_i]], bh_cov_nz[[f_i]],
        ifelse(bh_cov_nz[[f_i]] <= 0.05, "pass", "miss"),
        sum(bh_cov_nz <= 0.05, na.rm = TRUE),
        "Omits 12 zero-hit terms on covered background (M=1552); 0 flips vs M=1564")

# 3. Real clusterProfiler::enricher()
cp_installed <- requireNamespace("clusterProfiler", quietly = TRUE)
cp_ver <- if (cp_installed) as.character(packageVersion("clusterProfiler")) else "NOT_INSTALLED"

if (cp_installed) {
  suppressPackageStartupMessages(library(clusterProfiler))

  with_force_opt <- function(val, expr) {
    old <- getOption("enrichment_force_universe")
    on.exit(options(enrichment_force_universe = old), add = TRUE)
    options(enrichment_force_universe = val)
    force(expr)
  }

  # (a) Default option (enrichment_force_universe = FALSE) with pvalueCutoff=1, qvalueCutoff=1
  cp_all <- with_force_opt(FALSE, enricher(
    gene          = selected_full,
    pvalueCutoff  = 1,
    pAdjustMethod = "BH",
    universe      = universe_full,
    minGSSize     = 10,
    maxGSSize     = 500,
    qvalueCutoff  = 1,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name
  ))
  cp_df <- as.data.frame(cp_all)
  stopifnot(nrow(cp_df) == 1552L, setequal(cp_df$ID, term_ids[nz_idx]))

  cp_focal <- cp_df[cp_df$ID == focal_id, , drop = FALSE]
  stopifnot(nrow(cp_focal) == 1L)

  # Parse effective N and n from BgRatio and GeneRatio
  bg_eff_cp <- as.integer(strsplit(cp_focal$BgRatio[[1]], "/", fixed = TRUE)[[1]][[2]])
  q_eff_cp  <- as.integer(strsplit(cp_focal$GeneRatio[[1]], "/", fixed = TRUE)[[1]][[2]])
  stopifnot(cp_focal$BgRatio[[1]] == "74/7642", cp_focal$GeneRatio[[1]] == "32/2285")

  # Compare every single returned row of clusterProfiler against base_R_phyper_covered_nonzero
  cp_match_idx <- match(cp_df$ID, term_ids)
  stopifnot(!anyNA(cp_match_idx))
  max_cp_p_diff  <- max(abs(cp_df$pvalue   - p_cov_all[cp_match_idx]))
  max_cp_bh_diff <- max(abs(cp_df$p.adjust - bh_cov_nz[cp_match_idx]))

  add_row("clusterProfiler_enricher_full_input_cutoff1",
          paste0("clusterProfiler ", cp_ver),
          "enrichment_force_universe=FALSE,pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500,universe=14001",
          14001L, bg_eff_cp, 3811L, q_eff_cp, nrow(cp_df),
          cp_focal$BgRatio[[1]], cp_focal$GeneRatio[[1]],
          cp_focal$pvalue[[1]], cp_focal$p.adjust[[1]],
          ifelse(cp_focal$p.adjust[[1]] <= 0.05, "pass", "miss"),
          sum(cp_df$p.adjust <= 0.05),
          sprintf("Unfiltered as.data.frame() (1,552 nonzero terms): intersects universe with TERM2GENE (%d->%d, query %d->%d) and drops 12 zero-hit terms; matches base_R_phyper_covered_nonzero (max|dp|=%.3e, max|dbh|=%.3e)",
                  14001L, bg_eff_cp, 3811L, q_eff_cp, max_cp_p_diff, max_cp_bh_diff))

  # (b) Opt-in options(enrichment_force_universe = TRUE), restored via on.exit()
  cp_force <- with_force_opt(TRUE, enricher(
    gene          = selected_full,
    pvalueCutoff  = 1,
    pAdjustMethod = "BH",
    universe      = universe_full,
    minGSSize     = 10,
    maxGSSize     = 500,
    qvalueCutoff  = 1,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name
  ))
  cp_force_df <- as.data.frame(cp_force)
  stopifnot(nrow(cp_force_df) == 1552L, setequal(cp_force_df$ID, term_ids[nz_idx]))
  cp_force_focal <- cp_force_df[cp_force_df$ID == focal_id, , drop = FALSE]
  stopifnot(nrow(cp_force_focal) == 1L)
  bg_eff_force <- as.integer(strsplit(cp_force_focal$BgRatio[[1]], "/", fixed = TRUE)[[1]][[2]])
  q_eff_force  <- as.integer(strsplit(cp_force_focal$GeneRatio[[1]], "/", fixed = TRUE)[[1]][[2]])
  stopifnot(cp_force_focal$BgRatio[[1]] == "74/14001", cp_force_focal$GeneRatio[[1]] == "32/3811")
  cp_f_match   <- match(cp_force_df$ID, term_ids)
  max_cpf_p_diff  <- max(abs(cp_force_df$pvalue   - p_full_all[cp_f_match]))
  max_cpf_bh_diff <- max(abs(cp_force_df$p.adjust - bh_full_nz[cp_f_match]))

  add_row("clusterProfiler_enricher_force_universe_cutoff1",
          paste0("clusterProfiler ", cp_ver),
          "enrichment_force_universe=TRUE,pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500,universe=14001",
          14001L, bg_eff_force, 3811L, q_eff_force, nrow(cp_force_df),
          cp_force_focal$BgRatio[[1]], cp_force_focal$GeneRatio[[1]],
          cp_force_focal$pvalue[[1]], cp_force_focal$p.adjust[[1]],
          ifelse(cp_force_focal$p.adjust[[1]] <= 0.05, "pass", "miss"),
          sum(cp_force_df$p.adjust <= 0.05),
          sprintf("Unfiltered as.data.frame() (1,552 nonzero terms): retains full 14,001 background via options(enrichment_force_universe=TRUE) while dropping 12 zero-hit terms (+2 flips vs M=1564); matches base_R_phyper_full_nonzero (max|dp|=%.3e, max|dbh|=%.3e)",
                  max_cpf_p_diff, max_cpf_bh_diff))

  # (c) Default cutoffs (pvalueCutoff = 0.05, qvalueCutoff = 0.2, enrichment_force_universe = FALSE)
  cp_def <- with_force_opt(FALSE, enricher(
    gene          = selected_full,
    universe      = universe_full,
    minGSSize     = 10,
    maxGSSize     = 500,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name
  ))
  cp_def_df <- as.data.frame(cp_def)
  cp_def_has_focal <- focal_id %in% cp_def_df$ID
  add_row("clusterProfiler_enricher_default_cutoffs",
          paste0("clusterProfiler ", cp_ver),
          "default(enrichment_force_universe=FALSE,pvalueCutoff=0.05,qvalueCutoff=0.2,pAdjustMethod=BH,minGSSize=10,maxGSSize=500)",
          14001L, bg_eff_cp, 3811L, q_eff_cp, nrow(cp_df),
          cp_focal$BgRatio[[1]], cp_focal$GeneRatio[[1]],
          cp_focal$pvalue[[1]], cp_focal$p.adjust[[1]],
          ifelse(cp_def_has_focal, "reported", "omitted_above_cutoff"),
          sum(cp_def_df$p.adjust <= 0.05),
          sprintf("Default display table returns %d rows (padj<=0.05: %d rows; focal R-HSA-2219528 omitted because p.adjust=%.8f > 0.05; unfiltered 1,552-row table supplies correction family)",
                  nrow(cp_def_df), sum(cp_def_df$p.adjust <= 0.05), cp_focal$p.adjust[[1]]))
}

res_df <- do.call(rbind, rows)
write.csv(res_df, file.path(out_dir, "r_baseline_comparison.csv"), row.names = FALSE)

# 4. Save exact upstream versions JSON
pkg_ver <- function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NULL
versions <- list(
  r_version = R.version.string,
  platform = R.version$platform,
  bioconductor_release = "3.24",
  packages = list(
    stats = pkg_ver("stats"),
    clusterProfiler = pkg_ver("clusterProfiler"),
    DOSE = pkg_ver("DOSE"),
    enrichit = pkg_ver("enrichit"),
    qvalue = pkg_ver("qvalue"),
    org.Hs.eg.db = pkg_ver("org.Hs.eg.db"),
    AnnotationDbi = pkg_ver("AnnotationDbi"),
    fgsea = pkg_ver("fgsea"),
    goseq = pkg_ver("goseq"),
    ReactomePA = pkg_ver("ReactomePA")
  ),
  parity_checks = list(
    base_r_full_max_abs_p_diff = max_diff_full_p,
    base_r_full_max_abs_bh_diff = max_diff_full_bh,
    base_r_covered_max_abs_p_diff = max_diff_cov_p,
    base_r_covered_max_abs_bh_diff = max_diff_cov_bh
  )
)
if (cp_installed) {
  versions$clusterProfiler_behavior <- list(
    default_call = "clusterProfiler::enricher(gene=selected_full, universe=universe_full, TERM2GENE=term2gene, TERM2NAME=term2name, pAdjustMethod='BH', pvalueCutoff=1, qvalueCutoff=1, minGSSize=10, maxGSSize=500)",
    default_enrichment_force_universe = FALSE,
    universe_passed = 14001L,
    universe_effective_default = bg_eff_cp,
    query_passed = 3811L,
    query_effective_default = q_eff_cp,
    terms_in_gmt = 1564L,
    terms_tested_returned = nrow(cp_df),
    zero_overlap_terms_dropped = 1564L - nrow(cp_df),
    focal_term = focal_id,
    focal_BgRatio_default = cp_focal$BgRatio[[1]],
    focal_GeneRatio_default = cp_focal$GeneRatio[[1]],
    focal_pvalue_default = cp_focal$pvalue[[1]],
    focal_p_adjust_default = cp_focal$p.adjust[[1]],
    focal_qvalue_default = cp_focal$qvalue[[1]],
    sig_padj_le_005_default = sum(cp_df$p.adjust <= 0.05),
    max_abs_diff_vs_base_r_covered_nonzero_p = max_cp_p_diff,
    max_abs_diff_vs_base_r_covered_nonzero_bh = max_cp_bh_diff,
    force_universe_option = "options(enrichment_force_universe = TRUE)",
    universe_effective_force = bg_eff_force,
    query_effective_force = q_eff_force,
    terms_tested_returned_force = nrow(cp_force_df),
    focal_BgRatio_force = cp_force_focal$BgRatio[[1]],
    focal_GeneRatio_force = cp_force_focal$GeneRatio[[1]],
    focal_pvalue_force = cp_force_focal$pvalue[[1]],
    focal_p_adjust_force = cp_force_focal$p.adjust[[1]],
    sig_padj_le_005_force = sum(cp_force_df$p.adjust <= 0.05),
    max_abs_diff_vs_base_r_full_nonzero_p = max_cpf_p_diff,
    max_abs_diff_vs_base_r_full_nonzero_bh = max_cpf_bh_diff
  )
}
write_json(versions, file.path(out_dir, "upstream_versions.json"), auto_unbox = TRUE, pretty = TRUE, digits = 16, null = "null")
session_lines <- c(
  "# Recorded R sessionInfo() and exact clusterProfiler::enricher() parameters",
  paste0("option_restored_after_runs: ", identical(getOption("enrichment_force_universe"), NULL)),
  "projected_TERM2GENE: 1,564 Reactome 98 terms intersected with 14,001 candidate symbols (7,642 covered symbols; 1,552 nonzero-hit terms)",
  "unfiltered_table_source: as.data.frame(enricher(..., pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = 'BH', minGSSize = 10, maxGSSize = 500))",
  "--- sessionInfo() ---",
  capture.output(sessionInfo())
)
writeLines(session_lines, file.path(out_dir, "r_session_info.txt"), useBytes = TRUE)
cat("=== R BASELINE SUMMARY ===\n")
print(res_df[, c("method", "bg_effective", "query_effective", "terms_tested", "focal_bg_ratio", "focal_gene_ratio", "focal_raw_p", "focal_bh_padj", "sig_bh_05")])
cat("DONE\n")
