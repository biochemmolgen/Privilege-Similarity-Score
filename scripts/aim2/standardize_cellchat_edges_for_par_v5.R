suppressPackageStartupMessages({
  # base R only
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 8) {
  stop(paste(
    "Usage:",
    "Rscript standardize_cellchat_edges_for_par_v6.R",
    "<edges_raw_csv> <group_map_csv> <pathway_map_csv>",
    "<dataset_id> <candidate_id> <substitute_pair>",
    "<out_edges_csv> <out_audit_csv>",
    sep = " "
  ))
}

edges_csv   <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
group_csv   <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
path_csv    <- normalizePath(args[[3]], winslash = "/", mustWork = TRUE)

dataset_id  <- args[[4]]
cand_id     <- args[[5]]
pair_id     <- args[[6]]

out_edges   <- normalizePath(args[[7]], winslash = "/", mustWork = FALSE)
out_audit   <- normalizePath(args[[8]], winslash = "/", mustWork = FALSE)

rename_if_present <- function(df, from, to) {
  if (!(to %in% colnames(df)) && (from %in% colnames(df))) {
    colnames(df)[colnames(df) == from] <- to
  }
  df
}

cat("Loading edges:", edges_csv, "\n")
x <- read.csv(edges_csv, stringsAsFactors = FALSE)

# Normalize alternate raw edge schemas
x <- rename_if_present(x, "pathway", "pathway_raw")
x <- rename_if_present(x, "prob", "edge_weight")
x <- rename_if_present(x, "pval", "p_value")

req_edges <- c(
  "source", "target", "edge_weight", "p_value",
  "lr_index", "lr_name", "ligand", "receptor", "pathway_raw"
)
miss <- setdiff(req_edges, colnames(x))
if (length(miss) > 0) {
  stop("edges_raw_csv missing columns: ", paste(miss, collapse = ", "))
}

cat("Loading group map:", group_csv, "\n")
gm <- read.csv(group_csv, stringsAsFactors = FALSE)

# Normalize alternate group map schemas
gm <- rename_if_present(gm, "label", "group_label")
gm <- rename_if_present(gm, "cell_type", "group_label")
gm <- rename_if_present(gm, "group", "group_type")
gm <- rename_if_present(gm, "context", "group_type")

if (!("group_label" %in% colnames(gm))) stop("group_map_csv must have column: group_label")
if (!("group_type" %in% colnames(gm))) stop("group_map_csv must have column: group_type")
if (!("group_type_suggested" %in% colnames(gm))) gm$group_type_suggested <- gm$group_type

gm <- gm[, c("group_label", "group_type_suggested", "group_type")]
gm$group_label <- as.character(gm$group_label)

cat("Loading pathway map:", path_csv, "\n")
pm <- read.csv(path_csv, stringsAsFactors = FALSE)

if (!("pathway_raw" %in% colnames(pm))) stop("pathway_map_csv must have column: pathway_raw")
if (!("bucket" %in% colnames(pm))) stop("pathway_map_csv must have column: bucket")

pm$pathway_raw <- as.character(pm$pathway_raw)
pm$bucket <- as.character(pm$bucket)

valid_buckets <- c(
  "cytotoxic",
  "interferon_inflammatory",
  "co_stimulation_activation",
  "checkpoint_inhibitory",
  "adhesion_ecm",
  "chemotaxis_trafficking"
)

audit <- data.frame(stage = character(0), n = integer(0), stringsAsFactors = FALSE)
add_audit <- function(stage, n) {
  audit <<- rbind(
    audit,
    data.frame(stage = stage, n = as.integer(n), stringsAsFactors = FALSE)
  )
}

add_audit("raw_rows", nrow(x))

x$source <- as.character(x$source)
x$target <- as.character(x$target)
x$pathway_raw <- as.character(x$pathway_raw)

sender_map <- gm
colnames(sender_map) <- c("source", "sender_type_suggested", "sender_type")
x <- merge(x, sender_map, by = "source", all.x = TRUE, sort = FALSE)

receiver_map <- gm
colnames(receiver_map) <- c("target", "receiver_type_suggested", "receiver_type")
x <- merge(x, receiver_map, by = "target", all.x = TRUE, sort = FALSE)

add_audit("after_group_joins", nrow(x))
add_audit("missing_sender_type", sum(is.na(x$sender_type) | !nzchar(x$sender_type)))
add_audit("missing_receiver_type", sum(is.na(x$receiver_type) | !nzchar(x$receiver_type)))

pm2 <- pm[, c("pathway_raw", "bucket")]
x <- merge(x, pm2, by = "pathway_raw", all.x = TRUE, sort = FALSE)
colnames(x)[colnames(x) == "bucket"] <- "pathway_bucket"

add_audit("missing_pathway_bucket", sum(is.na(x$pathway_bucket) | !nzchar(x$pathway_bucket)))

keep_prob <- !is.na(x$edge_weight)
add_audit("kept_nonNA_prob", sum(keep_prob))
x <- x[keep_prob, , drop = FALSE]

keep_rx <- x$receiver_type %in% c("T_cell","NK_cell","CD4_T","CD8_T")
add_audit("kept_receiver_T_or_NK", sum(keep_rx))
x <- x[keep_rx, , drop = FALSE]

keep_bucket <- x$pathway_bucket %in% valid_buckets
add_audit("kept_valid_bucket", sum(keep_bucket))
x <- x[keep_bucket, , drop = FALSE]

add_audit("kept_after_filters", nrow(x))

std <- data.frame(
  pathway_raw = x$pathway_raw,
  target = x$target,
  source = x$source,

  dataset_id = dataset_id,
  lr_index = x$lr_index,
  lr_name = x$lr_name,
  ligand = x$ligand,
  receptor = x$receptor,

  edge_weight = x$edge_weight,
  p_value = x$p_value,

  context = x$receiver_type,
  candidate_id = cand_id,
  substitute_pair = pair_id,

  prob = x$edge_weight,
  pval = x$p_value,

  sender_type = x$sender_type,
  sender_type_suggested = x$sender_type_suggested,
  receiver_type = x$receiver_type,
  receiver_type_suggested = x$receiver_type_suggested,

  pathway_bucket = x$pathway_bucket,
  stringsAsFactors = FALSE
)

write.csv(std, out_edges, row.names = FALSE)
write.csv(audit, out_audit, row.names = FALSE)

cat("Wrote standardized edges:", out_edges, "\n")
cat("Rows raw:", audit$n[audit$stage == "raw_rows"], " Rows kept:", nrow(std), "\n")
cat("Wrote audit:", out_audit, "\n\n")

cat("Kept context counts:\n")
print(table(std$context, useNA = "ifany"))
cat("\nKept pathway counts:\n")
print(table(std$pathway_bucket, useNA = "ifany"))

if (nrow(std) == 0) {
  cat("\nHint: open the audit CSV and check which stage is killing rows.\n")
}