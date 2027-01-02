#!/usr/bin/env Rscript
# Independent pasilla companion. Run the source-hash check before this script.
# Rscript baseline.R raw r_results [--require-deseq2]
# No downloads, uploads, model fitting, p-values or differential-expression calls.
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(2L, 3L)) ||
    (length(args) == 3L && args[3] != "--require-deseq2")) {
  stop("Usage: Rscript baseline.R raw r_results [--require-deseq2]")
}
src <- args[1]
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(out))
save_tsv <- function(tab, filename) {
  write.table(tab, file.path(out, filename), sep = "\t", row.names = FALSE,
              quote = FALSE, na = "NA", eol = "\n")
}
check_ids <- function(x) {
  stopifnot(is.character(x), length(x) > 0, !anyNA(x), all(nzchar(x)),
            identical(trimws(x), x), !anyDuplicated(x))
}

# Do not let R repair names or guess that the first field holds row names.
cd <- read.delim(file.path(src, "pasilla_gene_counts.tsv"),
                 row.names = NULL, check.names = FALSE, colClasses = "character",
                 fill = FALSE)
md <- read.csv(file.path(src, "pasilla_sample_annotation.csv"),
               row.names = NULL, check.names = FALSE, colClasses = "character",
               fill = FALSE)
check_ids(names(cd))
check_ids(names(md))
stopifnot(nrow(cd) == 14599L, ncol(cd) == 8L, names(cd)[1] == "gene_id",
          nrow(md) == 7L, all(c("file", "condition", "type") %in% names(md)))
check_ids(cd$gene_id)
check_ids(md$file)
ids <- names(cd)[-1]
check_ids(ids)
# This crosswalk is for the seven published pasilla libraries only.
stopifnot(identical(ids, c(paste0("untreated", 1:4), paste0("treated", 1:3))),
          identical(md$file, paste0(ids[c(5:7, 1:4)], "fb")),
          all(md$condition %in% c("treated", "untreated")),
          all(md$type %in% c("paired-end", "single-read")))
key <- sub("fb$", "", md$file)
check_ids(key)
stopifnot(setequal(key, ids))
ix <- match(ids, key)
stopifnot(identical(ix, c(4:7, 1:3)), identical(key[ix], ids))
x <- as.matrix(cd[, -1, drop = FALSE])
stopifnot(!anyNA(x), all(grepl("^[0-9]+$", x)))
storage.mode(x) <- "integer"
rownames(x) <- cd$gene_id
stopifnot(!anyNA(x), all(colSums(x) > 0), identical(colnames(x), ids))

# 'type' is read layout, a technical covariate, not a documented batch.
sheet <- data.frame(
  condition = factor(md$condition, levels = c("untreated", "treated")),
  type = factor(md$type, levels = c("single-read", "paired-end")),
  row.names = key
)
good <- sheet[ix, , drop = FALSE]
stopifnot(identical(rownames(good), colnames(x)))
# NEGATIVE CONTROL ONLY. Erase contradictory IDs to simulate upstream corruption.
false <- sheet
rownames(false) <- ids
stopifnot(sum(good$condition != false$condition) == 6L,
          sum(good$type != false$type) == 2L)
save_tsv(data.frame(sample_id = ids, source_row_1based = ix,
                    keyed_condition = good$condition, positional_condition = false$condition,
                    keyed_type = good$type, positional_type = false$type,
                    full_depth = unname(colSums(x))), "labels.tsv")
tabulate_design <- function(sheet) with(sheet, table(condition, type))
stopifnot(identical(tabulate_design(good), tabulate_design(false)))
save_tsv(as.data.frame(tabulate_design(good)), "shared_cross_tab.tsv")
rank_row <- function(case, d) {
  X <- model.matrix(~ type + condition, data = d)
  data.frame(case = case, n = nrow(X), columns = ncol(X), rank = qr(X)$rank)
}
ranks <- rbind(rank_row("keyed", good), rank_row("false_positional", false))
stopifnot(all(ranks$rank == 3L), all(ranks$columns == 3L))
save_tsv(ranks, "rank.tsv")

# CPM is descriptive only. Calculate depths from all rows before filtering.
cpm <- sweep(x, 2, colSums(x), "/") * 1e6
effects <- function(labels) {
  t <- labels$condition == "treated"
  a <- rowMeans(cpm[, t, drop = FALSE])
  b <- rowMeans(cpm[, !t, drop = FALSE])
  s <- sign(a - b)
  # Ties have direction zero. A positive arm against zero clears the threshold.
  data.frame(treated = a, untreated = b, sign = s,
             strong = s * (pmax(a, b) >= 2 * pmin(a, b)),
             zero_arm = (a == 0 | b == 0))
}
g <- effects(good)
p <- effects(false)
n10 <- rowSums(x >= 10L)
opposite <- g$sign * p$sign < 0
strong <- g$strong * p$strong < 0
tally <- function(k) {
  take <- n10 >= k
  data.frame(min_libraries_ge10 = k, retained = sum(take),
             opposite_direction = sum(take & opposite),
             opposite_both_ge2x = sum(take & strong),
             strong_with_zero_arm = sum(take & strong & (g$zero_arm | p$zero_arm)))
}
summary_tab <- do.call(rbind, lapply(c(1, 3, 4, 7), tally))
save_tsv(summary_tab, "sensitivity.tsv")
save_tsv(data.frame(gene_id = rownames(x), libraries_ge10 = n10,
                    id_direction = g$sign, position_direction = p$sign,
                    id_twofold = g$strong, position_twofold = p$strong), "gene_ledger.tsv")
k <- match("FBgn0000071", rownames(x))
stopifnot(!is.na(k))
focal <- data.frame(case = c("keyed", "false_positional"),
                    treated_mean_cpm = c(g$treated[k], p$treated[k]),
                    untreated_mean_cpm = c(g$untreated[k], p$untreated[k]))
focal$ratio <- focal$treated_mean_cpm / focal$untreated_mean_cpm
save_tsv(focal, "focal.tsv")
stopifnot(all(summary_tab$retained == c(8781, 8148, 7920, 7456)),
          all(summary_tab$opposite_direction == c(7432, 6912, 6732, 6337)),
          all(summary_tab$opposite_both_ge2x == c(232, 147, 131, 85)),
          all(summary_tab$strong_with_zero_arm == c(4, 0, 0, 0)),
          all(round(focal$ratio, 3) == c(6.618, 0.182)))
print(summary_tab)
print(focal)

# Probe the constructor with raw integers, preserving explicit row names.
# Capture actual behavior and review the reason for any rejection manually.
cases <- list(out_of_order = sheet, keyed = good, false_positional = false)
available <- requireNamespace("DESeq2", quietly = TRUE)
clean <- function(x) gsub("[\t\r\n]+", " ", x)
probe <- function(nm) {
  notes <- character()
  state <- if (!available) "not_run" else tryCatch(
    withCallingHandlers({
      obj <- DESeq2::DESeqDataSetFromMatrix(countData = x,
                                            colData = cases[[nm]],
                                            design = ~ type + condition)
      if (identical(colnames(obj), ids)) "accepted" else "unexpected_order"
    }, warning = function(w) {
      notes <<- c(notes, paste("warning", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      notes <<- c(notes, paste("error", conditionMessage(e)))
      "error"
    })
  data.frame(case = nm, outcome = state,
             detail = clean(paste(notes, collapse = " | ")))
}
tests <- do.call(rbind, lapply(names(cases), probe))
save_tsv(tests, "constructor.tsv")
print(tests)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
if (!available) {
  msg <- "DESeq2 unavailable. Only base R was tested. No constructor claim is supported."
  if (length(args) == 3L) stop(msg) else message(msg)
} else {
  if (!identical(tests$outcome, c("error", "accepted", "accepted"))) {
    stop("Unexpected constructor behavior. Inspect constructor.tsv and sessionInfo.txt.")
  }
  message("Inspect constructor.tsv to confirm the error is specifically about row order.")
}
