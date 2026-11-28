args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop(
    paste(
      "Usage:",
      "Rscript export_cellchat_edge_table.R <cellchat_rds> <dataset_id> <output_csv>"
    )
  )
}

input_rds <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
dataset_id_arg <- args[[2]]
output_csv <- normalizePath(args[[3]], winslash = "/", mustWork = FALSE)

obj <- readRDS(input_rds)

# Accept either a CellChat object directly, or a list containing $cellchat
cc <- NULL
if (inherits(obj, "CellChat")) {
  cc <- obj
} else if (is.list(obj) && !is.null(obj$cellchat) && inherits(obj$cellchat, "CellChat")) {
  cc <- obj$cellchat
} else {
  stop("Input RDS is neither a CellChat object nor a list containing obj$cellchat")
}

if (is.null(cc@net$prob) || length(dim(cc@net$prob)) != 3) {
  stop("CellChat object does not contain a 3D cc@net$prob array. Run computeCommunProb first.")
}

prob <- cc@net$prob
pval <- NULL
if (!is.null(cc@net$pval) && length(dim(cc@net$pval)) == 3) {
  pval <- cc@net$pval
}

dn <- dimnames(prob)
if (is.null(dn) || length(dn) != 3) {
  stop("cc@net$prob is missing dimnames")
}

source_names <- dn[[1]]
target_names <- dn[[2]]
lr_names <- dn[[3]]

# LR metadata
lr_meta <- NULL
if (!is.null(cc@LR$LRsig) && nrow(cc@LR$LRsig) > 0) {
  lr_meta <- cc@LR$LRsig
} else if (!is.null(cc@LR$LR) && nrow(cc@LR$LR) > 0) {
  lr_meta <- cc@LR$LR
}

# Keep only nonzero edges
idx <- which(prob > 0, arr.ind = TRUE)

if (nrow(idx) == 0) {
  out <- data.frame(
    dataset_id = character(0),
    source = character(0),
    target = character(0),
    lr_index = integer(0),
    lr_name = character(0),
    ligand = character(0),
    receptor = character(0),
    pathway_raw = character(0),
    edge_weight = numeric(0),
    p_value = numeric(0),
    context = character(0),
    candidate_id = character(0),
    substitute_pair = character(0),
    stringsAsFactors = FALSE
  )
  write.csv(out, file = output_csv, row.names = FALSE)
  cat("Wrote edge table:", output_csv, "\n")
  cat("Rows: 0\n")
  quit(save = "no")
}

get_lr_field <- function(i, field) {
  if (is.null(lr_meta)) return(NA_character_)
  if (!field %in% names(lr_meta)) return(NA_character_)
  if (i < 1 || i > nrow(lr_meta)) return(NA_character_)
  as.character(lr_meta[[field]][i])
}

# Try common pathway-like column names
pathway_col <- NA_character_
if (!is.null(lr_meta)) {
  candidates <- c("pathway_name", "pathway", "annotation", "signal", "interaction_name_2")
  hit <- candidates[candidates %in% names(lr_meta)]
  if (length(hit) > 0) pathway_col <- hit[1]
}

rows <- vector("list", nrow(idx))

for (k in seq_len(nrow(idx))) {
  i <- idx[k, 1]
  j <- idx[k, 2]
  l <- idx[k, 3]

  rows[[k]] <- data.frame(
    dataset_id = dataset_id_arg,
    source = source_names[i],
    target = target_names[j],
    lr_index = l,
    lr_name = lr_names[l],
    ligand = get_lr_field(l, "ligand"),
    receptor = get_lr_field(l, "receptor"),
    pathway_raw = if (!is.na(pathway_col)) get_lr_field(l, pathway_col) else NA_character_,
    edge_weight = prob[i, j, l],
    p_value = if (!is.null(pval)) pval[i, j, l] else NA_real_,
    context = "FILL_ME_CONTEXT",
    candidate_id = "FILL_ME_CANDIDATE",
    substitute_pair = "FILL_ME_SUBSTITUTE_PAIR",
    stringsAsFactors = FALSE
  )
}

out <- do.call(rbind, rows)

write.csv(out, file = output_csv, row.names = FALSE)

cat("Wrote edge table:", output_csv, "\n")
cat("Rows:", nrow(out), "\n")
cat("Unique sources:", length(unique(out$source)), "\n")
cat("Unique targets:", length(unique(out$target)), "\n")
cat("Unique LR indices:", length(unique(out$lr_index)), "\n")