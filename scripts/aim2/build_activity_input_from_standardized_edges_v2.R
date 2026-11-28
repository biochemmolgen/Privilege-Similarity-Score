suppressPackageStartupMessages({
  # base R only
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop(paste(
    "Usage:",
    "Rscript build_activity_input_from_standardized_edges_v2.R",
    "<before_edges_csv> <after_edges_csv> <out_activity_csv> <alpha>",
    sep = " "
  ))
}

before_csv <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
after_csv  <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
out_csv    <- normalizePath(args[[3]], winslash = "/", mustWork = FALSE)
alpha      <- as.numeric(args[[4]])
if (is.na(alpha) || alpha <= 0 || alpha >= 1) alpha <- 0.05

cat("Reading BEFORE:", before_csv, "\n")
b <- read.csv(before_csv, stringsAsFactors = FALSE)
cat("Reading AFTER :", after_csv, "\n")
a <- read.csv(after_csv, stringsAsFactors = FALSE)

req <- c("dataset_id","context","pathway_bucket","prob","pval","candidate_id","substitute_pair","source","target","lr_index")
miss_b <- setdiff(req, names(b))
miss_a <- setdiff(req, names(a))
if (length(miss_b) > 0) stop("before_edges missing: ", paste(miss_b, collapse=", "))
if (length(miss_a) > 0) stop("after_edges missing: ", paste(miss_a, collapse=", "))

# Use AFTER metadata for labeling this run
cand_id <- unique(a$candidate_id)
pair_id <- unique(a$substitute_pair)
cand_id <- cand_id[!is.na(cand_id) & nzchar(cand_id)]
pair_id <- pair_id[!is.na(pair_id) & nzchar(pair_id)]
if (length(cand_id) != 1) cand_id <- "AFTER"
if (length(pair_id) != 1) pair_id <- "PAIR"
cand_id <- as.character(cand_id[1])
pair_id <- as.character(pair_id[1])

# Define “activity” as sum(prob) among significant edges
b$sig <- !is.na(b$pval) & b$pval < alpha & !is.na(b$prob)
a$sig <- !is.na(a$pval) & a$pval < alpha & !is.na(a$prob)

agg_activity <- function(x) {
  key <- paste(x$dataset_id, x$context, x$pathway_bucket, sep="||")
  sum_prob_sig <- tapply(ifelse(x$sig, x$prob, 0), key, sum, na.rm=TRUE)
  n_sig <- tapply(x$sig, key, sum, na.rm=TRUE)
  n_total <- tapply(!is.na(x$prob), key, sum, na.rm=TRUE)

  out <- data.frame(
    key = names(sum_prob_sig),
    A = as.numeric(sum_prob_sig),
    n_sig = as.integer(n_sig[names(sum_prob_sig)]),
    n_total = as.integer(n_total[names(sum_prob_sig)]),
    stringsAsFactors = FALSE
  )
  parts <- strsplit(out$key, "\\|\\|", fixed = FALSE)
  out$dataset_id <- vapply(parts, `[`, character(1), 1)
  out$context <- vapply(parts, `[`, character(1), 2)
  out$pathway_bucket <- vapply(parts, `[`, character(1), 3)
  out$key <- NULL
  out
}

b_agg <- agg_activity(b)
a_agg <- agg_activity(a)

key_cols <- c("dataset_id","context","pathway_bucket")
m <- merge(b_agg, a_agg, by=key_cols, all=TRUE, suffixes=c("_before","_after"))
m$A_before <- ifelse(is.na(m$A_before), 0, m$A_before)
m$A_after  <- ifelse(is.na(m$A_after), 0, m$A_after)

# Build the exact columns compute_par_from_activity_table_v2.R expects
# - pathway: we map from pathway_bucket
# - A_before_p / A_after_p: we supply the computed activity values (sum of significant prob)
activity <- data.frame(
  dataset_id = m$dataset_id,
  candidate_id = cand_id,
  substitute_pair = pair_id,
  context = m$context,
  pathway = m$pathway_bucket,
  alpha = alpha,
  A_before_p = m$A_before,
  A_after_p = m$A_after,
  n_sig_before = m$n_sig_before,
  n_sig_after = m$n_sig_after,
  n_total_before = m$n_total_before,
  n_total_after = m$n_total_after,
  stringsAsFactors = FALSE
)

activity <- activity[order(activity$dataset_id, activity$context, activity$pathway), , drop=FALSE]
write.csv(activity, out_csv, row.names = FALSE)

cat("Wrote activity input:", out_csv, "\n")
cat("Rows:", nrow(activity), "\n")
cat("Datasets:", length(unique(activity$dataset_id)), "\n")
cat("Contexts:", paste(sort(unique(activity$context)), collapse=", "), "\n")
cat("Pathways:", paste(sort(unique(activity$pathway)), collapse=", "), "\n")
cat("candidate_id:", cand_id, " substitute_pair:", pair_id, "\n")