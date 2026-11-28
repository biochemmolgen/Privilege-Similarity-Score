args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop(
    paste(
      "Usage:",
      "Rscript compute_par_from_activity_table_v2.R",
      "<activity_input_csv> <par_summary_template_csv> <output_csv>"
    )
  )
}

activity_csv <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
template_csv <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
output_csv <- normalizePath(args[[3]], winslash = "/", mustWork = FALSE)

act <- read.csv(activity_csv, stringsAsFactors = FALSE)
tpl <- read.csv(template_csv, stringsAsFactors = FALSE)

required_act <- c(
  "dataset_id",
  "candidate_id",
  "substitute_pair",
  "context",
  "pathway",
  "A_before_p",
  "A_after_p"
)
missing_act <- setdiff(required_act, names(act))
if (length(missing_act) > 0) {
  stop(paste("Activity input missing required columns:", paste(missing_act, collapse = ", ")))
}

required_tpl <- c(
  "dataset_id",
  "candidate_id",
  "substitute_pair",
  "context",
  "pathway",
  "A_before_p",
  "A_after_p",
  "PAR_p",
  "N_before_p",
  "N_after_p",
  "NN_PAR_p",
  "directional_concordance",
  "ci_low",
  "ci_high",
  "ci_excludes_zero",
  "PAR_mean",
  "advanced_candidate",
  "notes"
)
missing_tpl <- setdiff(required_tpl, names(tpl))
if (length(missing_tpl) > 0) {
  stop(paste("Template missing required columns:", paste(missing_tpl, collapse = ", ")))
}

safe_ratio_par <- function(before, after) {
  if (is.na(before) || is.na(after)) return(NA_real_)
  if (before == 0) return(NA_real_)
  1 - (after / before)
}

# Ensure optional columns exist
if (!"N_before_p" %in% names(act)) act$N_before_p <- NA_real_
if (!"N_after_p"  %in% names(act)) act$N_after_p  <- NA_real_
if (!"ci_low"     %in% names(act)) act$ci_low     <- NA_real_
if (!"ci_high"    %in% names(act)) act$ci_high    <- NA_real_
if (!"notes"      %in% names(act)) act$notes      <- NA_character_

# Pathway-level diagnostic PAR
act$PAR_p <- mapply(safe_ratio_par, act$A_before_p, act$A_after_p)

# Optional NicheNet pathway-level analog
act$NN_PAR_p <- mapply(safe_ratio_par, act$N_before_p, act$N_after_p)

same_direction <- function(x, y) {
  if (is.na(x) || is.na(y)) return(NA)
  sign(x) == sign(y)
}
act$directional_concordance <- mapply(same_direction, act$PAR_p, act$NN_PAR_p)

# Align to template schema
base_tpl <- tpl[0, , drop = FALSE]
for (nm in names(base_tpl)) {
  if (!nm %in% names(act)) {
    act[[nm]] <- NA
  }
}
out <- act[, names(base_tpl), drop = FALSE]

# Group key at the context-primary level
group_key <- paste(
  out$dataset_id,
  out$candidate_id,
  out$substitute_pair,
  out$context,
  sep = "||"
)

unique_keys <- unique(group_key)

# Compute the actual thesis primary metric:
# PAR_context_primary = 1 - sum(A_after_p)/sum(A_before_p)
par_context_map <- setNames(rep(NA_real_, length(unique_keys)), unique_keys)

# Keep PAR_mean too, but as pathway-average diagnostic summary
par_mean_map <- setNames(rep(NA_real_, length(unique_keys)), unique_keys)

# Optional NicheNet aggregate analog
nn_par_context_map <- setNames(rep(NA_real_, length(unique_keys)), unique_keys)

for (k in unique_keys) {
  idx <- which(group_key == k)

  a_before <- out$A_before_p[idx]
  a_after  <- out$A_after_p[idx]

  valid_a <- !is.na(a_before) & !is.na(a_after)
  sum_before <- sum(a_before[valid_a], na.rm = TRUE)
  sum_after  <- sum(a_after[valid_a], na.rm = TRUE)

  if (sum_before > 0) {
    par_context_map[[k]] <- 1 - (sum_after / sum_before)
  } else {
    par_context_map[[k]] <- NA_real_
  }

  par_vals <- out$PAR_p[idx]
  par_vals <- par_vals[!is.na(par_vals)]
  if (length(par_vals) > 0) {
    par_mean_map[[k]] <- mean(par_vals)
  } else {
    par_mean_map[[k]] <- NA_real_
  }

  n_before <- out$N_before_p[idx]
  n_after  <- out$N_after_p[idx]
  valid_n <- !is.na(n_before) & !is.na(n_after)
  sum_n_before <- sum(n_before[valid_n], na.rm = TRUE)
  sum_n_after  <- sum(n_after[valid_n], na.rm = TRUE)

  if (sum_n_before > 0) {
    nn_par_context_map[[k]] <- 1 - (sum_n_after / sum_n_before)
  } else {
    nn_par_context_map[[k]] <- NA_real_
  }
}

# Add group-level metrics back to rows
out$PAR_context_primary <- par_context_map[group_key]
out$PAR_mean <- par_mean_map[group_key]
out$NN_PAR_context_primary <- nn_par_context_map[group_key]

# CI support (if provided)
out$ci_excludes_zero <- ifelse(
  !is.na(out$ci_low) & !is.na(out$ci_high),
  (out$ci_low > 0) | (out$ci_high < 0),
  NA
)

# Aggregate directional concordance at the context-primary level:
# if any non-NA pathway comparisons exist, require all non-NA to agree
dir_map <- setNames(rep(NA, length(unique_keys)), unique_keys)
for (k in unique_keys) {
  idx <- which(group_key == k)
  vals <- out$directional_concordance[idx]
  vals <- vals[!is.na(vals)]
  if (length(vals) == 0) {
    dir_map[[k]] <- NA
  } else {
    dir_map[[k]] <- all(vals)
  }
}
out$directional_concordance_context <- dir_map[group_key]

# Advancement rule at context-primary level:
# PAR_context_primary >= 0.25 and CI excludes 0 and directional concordance present/TRUE
adv_map <- setNames(rep(NA, length(unique_keys)), unique_keys)
for (k in unique_keys) {
  idx <- which(group_key == k)

  par_ctx <- unique(out$PAR_context_primary[idx])
  par_ctx <- par_ctx[!is.na(par_ctx)]

  ci_vals <- unique(out$ci_excludes_zero[idx])
  ci_vals <- ci_vals[!is.na(ci_vals)]

  dir_vals <- unique(out$directional_concordance_context[idx])
  dir_vals <- dir_vals[!is.na(dir_vals)]

  if (length(par_ctx) == 0) {
    adv_map[[k]] <- NA
  } else if (length(ci_vals) == 0 || length(dir_vals) == 0) {
    adv_map[[k]] <- NA
  } else {
    adv_map[[k]] <- (par_ctx[1] >= 0.25) && all(ci_vals) && all(dir_vals)
  }
}
out$advanced_candidate <- adv_map[group_key]

blank_notes <- is.na(out$notes) | out$notes == ""
out$notes[blank_notes] <- "Computed with thesis primary metric: PAR_context_primary = 1 - sum(A_after_p)/sum(A_before_p) across pathway set E"

write.csv(out, file = output_csv, row.names = FALSE)

cat("Wrote computed PAR summary:", output_csv, "\n")
cat("Rows:", nrow(out), "\n")

cat("\nNon-missing PAR_p rows:", sum(!is.na(out$PAR_p)), "\n")
cat("Non-missing PAR_context_primary rows:", sum(!is.na(out$PAR_context_primary)), "\n")
cat("Non-missing PAR_mean rows:", sum(!is.na(out$PAR_mean)), "\n")
cat("Non-missing NN_PAR_context_primary rows:", sum(!is.na(out$NN_PAR_context_primary)), "\n")
cat("Non-missing directional_concordance_context rows:", sum(!is.na(out$directional_concordance_context)), "\n")
cat("Advanced candidate TRUE rows:", sum(out$advanced_candidate %in% TRUE, na.rm = TRUE), "\n")