# Build CellChat PAR vs NicheNet nnPAR comparison table
# Formal set: Heart, Kidney, Lung only
# Compares:
#   CellChat PAR_context_primary
#   NicheNet nn_par_context

par_file <- "G:/ResearchProjects/hlae_biomod/data/NICHENET_READY/PAR_NKT_FORMAL_HKL.csv"
nn_file  <- "G:/ResearchProjects/hlae_biomod/data/NICHENET_READY/NICHENET_NKT_FORMAL_HKL.csv"
out_dir  <- "G:/ResearchProjects/hlae_biomod/data/NICHENET_READY"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

par <- read.csv(par_file, stringsAsFactors = FALSE)
nn  <- read.csv(nn_file, stringsAsFactors = FALSE)

# -----------------------------
# Helper functions
# -----------------------------

clean_gene <- function(x) {
  x <- toupper(as.character(x))
  x <- gsub("-", "", x)
  x <- gsub("_", "", x)
  x
}

clean_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("_full$", "", x)
  x
}

clean_receiver <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

# -----------------------------
# Standardize identifiers
# -----------------------------

par$organ <- as.character(par$organ)
nn$organ  <- as.character(nn$organ)

par$dataset_id <- clean_dataset(par$dataset_id)
nn$dataset_id  <- clean_dataset(nn$dataset_id)

par$target_gene <- clean_gene(par$target_gene)
par$substitute_gene <- clean_gene(par$substitute_gene)

nn$target_gene <- clean_gene(nn$target_gene)
nn$substitute_gene <- clean_gene(nn$substitute_gene)

# Match context names
# PAR uses context_norm; NicheNet uses receiver_group
par$receiver_group <- clean_receiver(par$context_norm)
nn$receiver_group  <- clean_receiver(nn$receiver_group)

# -----------------------------
# Numeric coercion
# -----------------------------

par$PAR_context_primary <- safe_num(par$PAR_context_primary)

if ("A_before_context" %in% names(par)) {
  par$A_before_context <- safe_num(par$A_before_context)
}

if ("A_after_context" %in% names(par)) {
  par$A_after_context <- safe_num(par$A_after_context)
}

nn$nn_par_context <- safe_num(nn$nn_par_context)
nn$rp_before_context <- safe_num(nn$rp_before_context)
nn$rp_after_context <- safe_num(nn$rp_after_context)

# -----------------------------
# Keep only needed columns
# -----------------------------

par_keep_cols <- intersect(
  c(
    "organ", "dataset_id", "receiver_group",
    "target_gene", "substitute_gene", "pair_id",
    "PAR_context_primary", "A_before_context", "A_after_context",
    "buckets_present", "bucket_list"
  ),
  names(par)
)

nn_keep_cols <- intersect(
  c(
    "organ", "dataset_id", "receiver_group",
    "target_gene", "substitute_gene",
    "rp_before_context", "rp_after_context", "nn_par_context"
  ),
  names(nn)
)

par_keep <- par[, par_keep_cols, drop = FALSE]
nn_keep  <- nn[, nn_keep_cols, drop = FALSE]

# -----------------------------
# Merge PAR and nnPAR
# -----------------------------

merge_keys <- c(
  "organ", "dataset_id", "receiver_group",
  "target_gene", "substitute_gene"
)

merged <- merge(
  par_keep,
  nn_keep,
  by = merge_keys,
  all.x = TRUE
)

# -----------------------------
# Concordance classification
# -----------------------------

merged$concordance_class <- ifelse(
  is.na(merged$nn_par_context) | is.na(merged$PAR_context_primary),
  "missing",
  ifelse(
    merged$PAR_context_primary > 0 & merged$nn_par_context > 0,
    "concordant_attenuation",
    ifelse(
      merged$PAR_context_primary < 0 & merged$nn_par_context < 0,
      "concordant_increase",
      ifelse(
        merged$PAR_context_primary > 0 & merged$nn_par_context < 0,
        "PAR_attenuation_NN_increase",
        ifelse(
          merged$PAR_context_primary < 0 & merged$nn_par_context > 0,
          "PAR_increase_NN_attenuation",
          "near_zero_or_mixed"
        )
      )
    )
  )
)

merged$abs_PAR <- abs(merged$PAR_context_primary)
merged$abs_nnPAR <- abs(merged$nn_par_context)

# -----------------------------
# Write merged context-level table
# -----------------------------

write.csv(
  merged,
  file.path(out_dir, "PAR_vs_nnPAR_context_HKL.csv"),
  row.names = FALSE
)

# -----------------------------
# Summary by organ / target / substitute
# -----------------------------

summary_pair <- aggregate(
  cbind(PAR_context_primary, nn_par_context, abs_PAR, abs_nnPAR) ~
    organ + target_gene + substitute_gene,
  data = merged,
  FUN = function(x) mean(x, na.rm = TRUE)
)

names(summary_pair) <- c(
  "organ", "target_gene", "substitute_gene",
  "mean_PAR", "mean_nnPAR", "mean_abs_PAR", "mean_abs_nnPAR"
)

write.csv(
  summary_pair,
  file.path(out_dir, "PAR_vs_nnPAR_pair_summary_HKL.csv"),
  row.names = FALSE
)

# -----------------------------
# Summary by target marker
# -----------------------------

summary_target <- aggregate(
  cbind(PAR_context_primary, nn_par_context, abs_PAR, abs_nnPAR) ~
    target_gene,
  data = merged,
  FUN = function(x) mean(x, na.rm = TRUE)
)

names(summary_target) <- c(
  "target_gene",
  "mean_PAR", "mean_nnPAR", "mean_abs_PAR", "mean_abs_nnPAR"
)

write.csv(
  summary_target,
  file.path(out_dir, "PAR_vs_nnPAR_target_summary_HKL.csv"),
  row.names = FALSE
)

# -----------------------------
# Summary by substitute marker
# -----------------------------

summary_substitute <- aggregate(
  cbind(PAR_context_primary, nn_par_context, abs_PAR, abs_nnPAR) ~
    substitute_gene,
  data = merged,
  FUN = function(x) mean(x, na.rm = TRUE)
)

names(summary_substitute) <- c(
  "substitute_gene",
  "mean_PAR", "mean_nnPAR", "mean_abs_PAR", "mean_abs_nnPAR"
)

write.csv(
  summary_substitute,
  file.path(out_dir, "PAR_vs_nnPAR_substitute_summary_HKL.csv"),
  row.names = FALSE
)

# -----------------------------
# Concordance counts
# -----------------------------

concordance_counts <- as.data.frame(table(merged$concordance_class))
names(concordance_counts) <- c("concordance_class", "n")

write.csv(
  concordance_counts,
  file.path(out_dir, "PAR_vs_nnPAR_concordance_counts_HKL.csv"),
  row.names = FALSE
)

# -----------------------------
# Missingness audit
# -----------------------------

missing_rows <- merged[is.na(merged$nn_par_context), , drop = FALSE]

write.csv(
  missing_rows,
  file.path(out_dir, "PAR_vs_nnPAR_missing_rows_HKL.csv"),
  row.names = FALSE
)

# -----------------------------
# Console summary
# -----------------------------

cat("Rows merged:", nrow(merged), "\n")
cat("Rows with nnPAR:", sum(!is.na(merged$nn_par_context)), "\n")
cat("Rows missing nnPAR:", sum(is.na(merged$nn_par_context)), "\n")

cat("\nConcordance counts:\n")
print(concordance_counts)

cat("\nTop target summaries by mean nnPAR:\n")
print(summary_target[order(-summary_target$mean_nnPAR), ])

cat("\nTop substitute summaries by mean nnPAR:\n")
print(summary_substitute[order(-summary_substitute$mean_nnPAR), ])