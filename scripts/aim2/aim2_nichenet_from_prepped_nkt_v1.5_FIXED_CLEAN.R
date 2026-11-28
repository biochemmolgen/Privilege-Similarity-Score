#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  options(stringsAsFactors = FALSE)
})

# ============================================================
# Aim 2 NicheNet workflow for NK/T (extendable to B/APC later)
# ------------------------------------------------------------
# Purpose:
#   Run a NicheNet-based corroboration workflow in parallel with
#   the existing CellChat PAR pipeline.
#
# Main idea:
#   For each dataset x sender_group x target_gene -> substitute_gene
#   mapping row, and for each receiver context of interest (default:
#   T_cell, NK_cell), compute:
#     1) baseline aggregate NicheNet regulatory-potential support
#     2) post-substitution aggregate support
#     3) NN_PAR = 1 - (RP_after / RP_before)
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
arg_list <- list()
for (a in args) {
  if (grepl("=", a, fixed = TRUE)) {
    kv <- strsplit(a, "=", fixed = TRUE)[[1]]
    key <- kv[1]
    val <- paste(kv[-1], collapse = "=")
    arg_list[[key]] <- val
  }
}

get_arg <- function(name, default = NULL) {
  if (!is.null(arg_list[[name]])) return(arg_list[[name]])
  envv <- Sys.getenv(name, unset = NA_character_)
  if (!is.na(envv) && nzchar(envv)) return(envv)
  default
}

require_arg <- function(name) {
  v <- get_arg(name, NULL)
  if (is.null(v) || !nzchar(v)) {
    stop("Missing required argument: ", name, call. = FALSE)
  }
  v
}

PREPPED_ROOT      <- require_arg("PREPPED_ROOT")
MAP_CSV           <- require_arg("MAP_CSV")
OUT_ROOT          <- require_arg("OUT_ROOT")
CELLCHAT_PAR_CSV  <- get_arg("CELLCHAT_PAR_CSV", "")
MODEL_DIR         <- get_arg("NICHENET_MODEL_DIR", "")
LIGAND_TARGET_RDS <- get_arg("LIGAND_TARGET_RDS", "")
LR_NETWORK_RDS    <- get_arg("LR_NETWORK_RDS", "")
WEIGHTED_NET_RDS  <- get_arg("WEIGHTED_NETWORKS_RDS", "")
DATASET_IDS       <- get_arg("DATASET_IDS", "")
BOOTSTRAP_B       <- as.integer(get_arg("BOOTSTRAP_B", "0"))
PERM_N            <- as.integer(get_arg("PERM_N", "0"))
MIN_PCT_EXPR      <- as.numeric(get_arg("MIN_PCT_EXPR", "0.10"))
MIN_AVG_EXPR      <- as.numeric(get_arg("MIN_AVG_EXPR", "0.05"))
MIN_CELLS_GROUP   <- as.integer(get_arg("MIN_CELLS_GROUP", "25"))
REPLACE_TARGET    <- tolower(get_arg("REPLACE_TARGET", "true")) %in% c("true", "1", "yes", "y")
DOSE_QUANTILE     <- as.numeric(get_arg("DOSE_QUANTILE", "0.75"))
ASSAY_SLOT        <- get_arg("ASSAY_SLOT", "data")
RECEIVERS         <- get_arg("RECEIVERS", "T_cell,NK_cell")
SEED              <- as.integer(get_arg("SEED", "123"))
set.seed(SEED)

receiver_targets <- trimws(unlist(strsplit(RECEIVERS, ",")))
if (!dir.exists(OUT_ROOT)) dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

needed_pkgs <- c("nichenetr", "dplyr", "tibble", "readr", "purrr", "stringr", "Matrix")
missing_pkgs <- needed_pkgs[!vapply(needed_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install them first.",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(purrr)
  library(stringr)
  library(Matrix)
})

has_seurat <- requireNamespace("SeuratObject", quietly = TRUE)
if (has_seurat) suppressPackageStartupMessages(library(SeuratObject))

log_msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
}

first_existing_col <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

norm_label <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

make_receiver_patterns <- function() {
  list(
    T_cell  = c("^t cell$", "^t cells$", "^t_cell$", "^tcell$", "cd4", "cd8", "helper t", "cytotoxic t", "regulatory t", "naive t", "memory t"),
    NK_cell = c("^nk$", "^nk cell$", "^nk cells$", "^nk_cell$", "natural killer", "mature nk t")
  )
}

standardize_matrix <- function(mat) {
  if (!inherits(mat, c("matrix", "dgCMatrix", "dgTMatrix", "dgRMatrix", "CsparseMatrix", "sparseMatrix"))) {
    mat <- as.matrix(mat)
  }
  rn <- rownames(mat)
  cn <- colnames(mat)
  if (is.null(rn) || is.null(cn)) {
    stop("Expression matrix must have rownames (genes) and colnames (cells)", call. = FALSE)
  }
  rownames(mat) <- toupper(rn)
  mat
}

standardize_meta <- function(meta, mat) {
  meta <- as.data.frame(meta)

  if (is.null(rownames(meta))) {
    if (nrow(meta) == ncol(mat)) {
      rownames(meta) <- colnames(mat)
    } else {
      stop("Metadata rownames missing and cannot be aligned to matrix columns", call. = FALSE)
    }
  }

  common <- intersect(colnames(mat), rownames(meta))
  if (length(common) == 0) {
    stop("No overlap between matrix columns and metadata rownames", call. = FALSE)
  }

  mat <- mat[, common, drop = FALSE]
  meta <- meta[common, , drop = FALSE]

  list(mat = mat, meta = meta)
}

find_celltype_col <- function(meta) {
  candidates <- c(
    "cell_ontology_class", "celltype", "cell_type", "celltype_l2", "cell_type_l2",
    "celltype_final", "broad_type", "broad_celltype", "annotation", "free_annotation",
    "predicted_celltype", "predicted.celltype", "group", "cluster_label", "cluster",
    "major_cell_type", "labels", "celltypes"
  )
  col <- first_existing_col(meta, candidates)
  if (!is.na(col)) return(col)

  cand <- colnames(meta)[vapply(meta, function(x) is.character(x) || is.factor(x), logical(1))]
  for (nm in cand) {
    vals <- as.character(meta[[nm]])
    if (length(unique(vals)) > 1 && length(unique(vals)) < nrow(meta)) return(nm)
  }

  stop(
    "Could not find a cell-type annotation column in metadata. Checked: ",
    paste(candidates, collapse = ", "),
    call. = FALSE
  )
}

match_cells_by_label <- function(meta, label, celltype_col) {
  stopifnot(celltype_col %in% colnames(meta))
  vals_norm <- norm_label(meta[[celltype_col]])
  label_norm <- norm_label(label)

  idx <- which(vals_norm == label_norm)
  if (length(idx) > 0) return(idx)

  idx <- which(grepl(label_norm, vals_norm, fixed = TRUE) | grepl(vals_norm, label_norm, fixed = TRUE))
  if (length(idx) > 0) return(idx)

  integer(0)
}

match_receiver_cells <- function(meta, receiver_name, celltype_col) {
  vals <- norm_label(meta[[celltype_col]])

  if (receiver_name == "T_cell") {
    idx <- which(
      grepl("^t cell$", vals) |
      grepl("cd4", vals) |
      grepl("cd8", vals)
    )
    return(idx)
  }

  if (receiver_name == "NK_cell") {
    idx <- which(
      grepl("natural killer", vals) |
      grepl("^nk$", vals) |
      grepl("^nk cell$", vals) |
      grepl("mature nk t", vals)
    )
    return(idx)
  }

  patterns <- make_receiver_patterns()[[receiver_name]]
  if (is.null(patterns)) stop("Unknown receiver name: ", receiver_name, call. = FALSE)

  idx <- integer(0)
  for (p in patterns) {
    idx <- union(idx, which(grepl(p, vals, ignore.case = TRUE)))
  }
  idx
}

extract_counts_and_meta <- function(obj, assay_slot = "data") {
  if (is.list(obj) && "cellchat" %in% names(obj)) {
    cc <- obj$cellchat

    if (!inherits(cc, "CellChat")) {
      stop("Found $cellchat but it is not a CellChat object", call. = FALSE)
    }

    mat <- NULL
    if (!is.null(cc@data.signaling) && length(cc@data.signaling) > 0) {
      mat <- cc@data.signaling
    }
    if (is.null(mat) || length(mat) == 0) {
      mat <- cc@data
    }

    if (is.null(mat) || length(mat) == 0) {
      stop("CellChat wrapper found, but expression matrix is missing from cellchat@data.signaling and cellchat@data", call. = FALSE)
    }

    meta <- cc@meta
    if (is.null(meta)) {
      stop("CellChat wrapper found, but metadata is missing from cellchat@meta", call. = FALSE)
    }

    return(list(mat = mat, meta = as.data.frame(meta)))
  }

  if (has_seurat && inherits(obj, "Seurat")) {
    assay_use <- if ("RNA" %in% names(obj@assays)) "RNA" else names(obj@assays)[1]
    mat <- NULL
    for (slot_try in unique(c(assay_slot, "data", "counts"))) {
      mat <- tryCatch(
        SeuratObject::GetAssayData(obj, assay = assay_use, slot = slot_try),
        error = function(e) NULL
      )
      if (!is.null(mat)) break
    }
    if (is.null(mat)) stop("Unable to extract expression matrix from Seurat object", call. = FALSE)
    meta <- obj@meta.data
    return(list(mat = mat, meta = as.data.frame(meta)))
  }

  if (is.list(obj)) {
    mat <- obj$mat %||% obj$expr %||% obj$expression %||% obj$counts %||% obj$data
    meta <- obj$meta %||% obj$metadata %||% obj$obs
    if (!is.null(mat) && !is.null(meta)) {
      return(list(mat = mat, meta = as.data.frame(meta)))
    }
  }

  stop(
    paste0(
      "Unsupported prepped object structure. Expected one of:\n",
      "  1) Seurat object\n",
      "  2) PREPPED wrapper list containing $cellchat (CellChat object)\n",
      "  3) list with mat/counts/expr/data + meta/metadata/obs\n"
    ),
    call. = FALSE
  )
}

read_mapping_table <- function(path) {
  map <- readr::read_csv(path, show_col_types = FALSE)

  aliases <- list(
    dataset_id = c("dataset_id", "dataset", "dataset_name"),
    sender_group = c("sender_group", "sender", "source_group", "celltype_sender"),
    target_gene = c("target_gene", "target", "gene_target"),
    substitute_gene = c("substitute_gene", "substitute", "gene_substitute", "replacement_gene"),
    candidate_id = c("candidate_id", "pair_id", "mapping_id", "id")
  )

  out <- map
  for (nm in names(aliases)) {
    hit <- aliases[[nm]][aliases[[nm]] %in% colnames(map)]
    if (length(hit) == 0) {
      if (nm == "candidate_id") {
        out[[nm]] <- paste0("cand_", seq_len(nrow(out)))
      } else {
        stop("Mapping table missing required column for ", nm, ". Checked aliases: ", paste(aliases[[nm]], collapse = ", "), call. = FALSE)
      }
    } else if (!(nm %in% colnames(out))) {
      out[[nm]] <- out[[hit[1]]]
    }
  }

  out %>%
    mutate(
      dataset_id = as.character(dataset_id),
      sender_group = as.character(sender_group),
      target_gene = toupper(as.character(target_gene)),
      substitute_gene = toupper(as.character(substitute_gene)),
      candidate_id = as.character(candidate_id)
    )
}

find_prepped_file <- function(prepped_root, dataset_id) {
  files <- list.files(prepped_root, pattern = "\\.rds$", recursive = FALSE, full.names = TRUE)
  hit <- files[grepl(dataset_id, basename(files), ignore.case = TRUE)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

load_nichenet_priors <- function(model_dir = "", ligand_target_rds = "", lr_network_rds = "", weighted_networks_rds = "") {
  if (nzchar(model_dir)) {
    if (!nzchar(ligand_target_rds)) {
      cand <- file.path(model_dir, "ligand_target_matrix_nsga2r_final.rds")
      if (file.exists(cand)) ligand_target_rds <- cand
    }
    if (!nzchar(lr_network_rds)) {
      cand <- file.path(model_dir, "lr_network_human_21122021.rds")
      if (file.exists(cand)) lr_network_rds <- cand
    }
    if (!nzchar(weighted_networks_rds)) {
      cand <- file.path(model_dir, "weighted_networks_nsga2r_final.rds")
      if (file.exists(cand)) weighted_networks_rds <- cand
    }
  }

  priors <- list(ligand_target_matrix = NULL, lr_network = NULL, weighted_networks = NULL)

  if (nzchar(ligand_target_rds) && file.exists(ligand_target_rds)) priors$ligand_target_matrix <- readRDS(ligand_target_rds)
  if (nzchar(lr_network_rds) && file.exists(lr_network_rds)) priors$lr_network <- readRDS(lr_network_rds)
  if (nzchar(weighted_networks_rds) && file.exists(weighted_networks_rds)) priors$weighted_networks <- readRDS(weighted_networks_rds)

  if (is.null(priors$ligand_target_matrix) || is.null(priors$lr_network)) {
    env <- new.env(parent = emptyenv())
    suppressWarnings(try(data("ligand_target_matrix", package = "nichenetr", envir = env), silent = TRUE))
    suppressWarnings(try(data("lr_network", package = "nichenetr", envir = env), silent = TRUE))
    suppressWarnings(try(data("weighted_networks", package = "nichenetr", envir = env), silent = TRUE))
    if (is.null(priors$ligand_target_matrix) && !is.null(env$ligand_target_matrix)) priors$ligand_target_matrix <- env$ligand_target_matrix
    if (is.null(priors$lr_network) && !is.null(env$lr_network)) priors$lr_network <- env$lr_network
    if (is.null(priors$weighted_networks) && !is.null(env$weighted_networks)) priors$weighted_networks <- env$weighted_networks
  }

  if (is.null(priors$ligand_target_matrix) || is.null(priors$lr_network)) {
    stop(
      paste0(
        "Could not load the required NicheNet prior objects.\n",
        "Provide either NICHENET_MODEL_DIR=... containing:\n",
        "  ligand_target_matrix_nsga2r_final.rds\n",
        "  lr_network_human_21122021.rds\n",
        "  weighted_networks_nsga2r_final.rds\n\n",
        "or explicit file paths via:\n",
        "  LIGAND_TARGET_RDS=...\n",
        "  LR_NETWORK_RDS=...\n",
        "  WEIGHTED_NETWORKS_RDS=...\n"
      ),
      call. = FALSE
    )
  }

  priors
}

priors <- load_nichenet_priors(
  model_dir = MODEL_DIR,
  ligand_target_rds = LIGAND_TARGET_RDS,
  lr_network_rds = LR_NETWORK_RDS,
  weighted_networks_rds = WEIGHTED_NET_RDS
)
ligand_target_matrix <- priors$ligand_target_matrix
lr_network <- priors$lr_network %>% mutate(from = toupper(from), to = toupper(to))

programs <- list(
  cytotoxic = c("GZMB", "PRF1", "GNLY", "NKG7"),
  interferon = c("STAT1", "CXCL9", "CXCL10", "IRF1"),
  co_stimulation = c("CD28", "ICOS", "TNFRSF9")
)

write_programs_csv <- function(out_root) {
  rows <- purrr::imap_dfr(programs, ~ tibble(program = .y, gene_symbol = .x))
  readr::write_csv(rows, file.path(out_root, "effector_programs.csv"))
}
write_programs_csv(OUT_ROOT)

calc_expr_summary <- function(mat_sub) {
  if (ncol(mat_sub) == 0) stop("No cells provided to calc_expr_summary", call. = FALSE)
  if (inherits(mat_sub, "dgCMatrix")) {
    pct_expr <- Matrix::rowMeans(mat_sub > 0)
    avg_expr <- Matrix::rowMeans(mat_sub)
  } else {
    pct_expr <- rowMeans(mat_sub > 0)
    avg_expr <- rowMeans(mat_sub)
  }
  tibble(
    gene = rownames(mat_sub),
    pct_expr = as.numeric(pct_expr),
    avg_expr = as.numeric(avg_expr),
    expr_weight = as.numeric(pct_expr * avg_expr)
  )
}

observed_percentile_value <- function(expr_vec, q = 0.75, fallback = 0) {
  expr_vec <- as.numeric(expr_vec)
  expr_vec <- expr_vec[is.finite(expr_vec)]
  expr_vec <- expr_vec[expr_vec > 0]
  if (length(expr_vec) == 0) return(fallback)
  as.numeric(stats::quantile(expr_vec, probs = q, na.rm = TRUE, names = FALSE))
}

apply_substitution <- function(sender_mat, sender_summary, target_gene, substitute_gene, replace_target = TRUE, dose_quantile = 0.75) {
  after <- sender_summary

  if (!(target_gene %in% after$gene)) {
    after <- bind_rows(after, tibble(gene = target_gene, pct_expr = 0, avg_expr = 0, expr_weight = 0))
  }
  if (!(substitute_gene %in% after$gene)) {
    after <- bind_rows(after, tibble(gene = substitute_gene, pct_expr = 0, avg_expr = 0, expr_weight = 0))
  }

  target_row <- which(after$gene == target_gene)[1]
  sub_row <- which(after$gene == substitute_gene)[1]

  fallback_vals <- c(0)
  if (target_gene %in% rownames(sender_mat)) fallback_vals <- c(fallback_vals, observed_percentile_value(sender_mat[target_gene, ], q = dose_quantile, fallback = 0))
  if (substitute_gene %in% rownames(sender_mat)) fallback_vals <- c(fallback_vals, observed_percentile_value(sender_mat[substitute_gene, ], q = dose_quantile, fallback = 0))
  fallback_vals <- c(fallback_vals, observed_percentile_value(as.numeric(sender_mat), q = dose_quantile, fallback = 0))
  dose_value <- max(fallback_vals, na.rm = TRUE)

  if (replace_target) {
    after$pct_expr[target_row] <- 0
    after$avg_expr[target_row] <- 0
    after$expr_weight[target_row] <- 0
  }

  after$pct_expr[sub_row] <- max(after$pct_expr[sub_row], MIN_PCT_EXPR)
  after$avg_expr[sub_row] <- max(after$avg_expr[sub_row], dose_value)
  after$expr_weight[sub_row] <- after$pct_expr[sub_row] * after$avg_expr[sub_row]

  after
}

get_expressed_genes <- function(summary_tbl, min_pct_expr = 0.10, min_avg_expr = 0.05) {
  summary_tbl %>%
    filter(pct_expr >= min_pct_expr | avg_expr >= min_avg_expr) %>%
    pull(gene) %>%
    unique()
}

calc_receptor_weight <- function(ligand, receiver_summary, lr_network) {
  recs <- lr_network %>% filter(from == ligand) %>% pull(to) %>% unique()
  if (length(recs) == 0) return(0)
  vals <- receiver_summary %>% filter(gene %in% recs)
  if (nrow(vals) == 0) return(0)
  mean(vals$expr_weight, na.rm = TRUE)
}

build_potential_ligands <- function(sender_summary, receiver_summary, lr_network, min_pct_expr = 0.10, min_avg_expr = 0.05) {
  sender_genes <- get_expressed_genes(sender_summary, min_pct_expr, min_avg_expr)
  receiver_genes <- get_expressed_genes(receiver_summary, min_pct_expr, min_avg_expr)
  lr_network %>% filter(from %in% sender_genes, to %in% receiver_genes) %>% pull(from) %>% unique()
}

run_program_scoring <- function(program_name, program_genes, receiver_summary, sender_summary_before, sender_summary_after, ligand_target_matrix, lr_network, min_pct_expr, min_avg_expr) {
  bg_genes <- get_expressed_genes(receiver_summary, min_pct_expr, min_avg_expr)
  geneset_oi <- intersect(toupper(program_genes), rownames(ligand_target_matrix))
  geneset_oi <- intersect(geneset_oi, bg_genes)

  if (length(geneset_oi) < 2) {
    return(list(
      baseline = tibble(),
      after = tibble(),
      summary = tibble(
        program = program_name,
        geneset_n = length(geneset_oi),
        rp_before = NA_real_,
        rp_after = NA_real_,
        nn_par = NA_real_,
        potential_ligands_before_n = 0L,
        potential_ligands_after_n = 0L,
        note = "Insufficient receiver program gene coverage"
      )
    ))
  }

  potential_before <- build_potential_ligands(sender_summary_before, receiver_summary, lr_network, min_pct_expr, min_avg_expr)
  potential_after <- build_potential_ligands(sender_summary_after, receiver_summary, lr_network, min_pct_expr, min_avg_expr)

  score_one <- function(potential_ligands, sender_summary) {
    if (length(potential_ligands) == 0) return(tibble())

    lig_activities <- nichenetr::predict_ligand_activities(
      geneset = geneset_oi,
      background_expressed_genes = bg_genes,
      ligand_target_matrix = ligand_target_matrix,
      potential_ligands = potential_ligands
    ) %>% mutate(test_ligand = toupper(test_ligand))

    lig_activities %>%
      left_join(
        sender_summary %>% select(gene, sender_pct_expr = pct_expr, sender_avg_expr = avg_expr, sender_weight = expr_weight),
        by = c("test_ligand" = "gene")
      ) %>%
      mutate(
        receptor_weight = purrr::map_dbl(test_ligand, calc_receptor_weight, receiver_summary = receiver_summary, lr_network = lr_network),
        effective_score = aupr_corrected * sender_weight * receptor_weight
      ) %>%
      arrange(desc(effective_score))
  }

  before_tbl <- score_one(potential_before, sender_summary_before)
  after_tbl <- score_one(potential_after, sender_summary_after)
  rp_before <- if (nrow(before_tbl) == 0) 0 else sum(before_tbl$effective_score, na.rm = TRUE)
  rp_after <- if (nrow(after_tbl) == 0) 0 else sum(after_tbl$effective_score, na.rm = TRUE)
  nn_par <- if (isTRUE(all.equal(rp_before, 0))) NA_real_ else (1 - (rp_after / rp_before))

  list(
    baseline = before_tbl %>% mutate(program = program_name, condition = "baseline"),
    after = after_tbl %>% mutate(program = program_name, condition = "after"),
    summary = tibble(
      program = program_name,
      geneset_n = length(geneset_oi),
      rp_before = rp_before,
      rp_after = rp_after,
      nn_par = nn_par,
      potential_ligands_before_n = length(potential_before),
      potential_ligands_after_n = length(potential_after),
      note = NA_character_
    )
  )
}

aggregate_context_score <- function(program_summary_tbl) {
  good <- program_summary_tbl %>% filter(is.finite(rp_before), is.finite(rp_after))
  if (nrow(good) == 0) {
    return(tibble(rp_before_context = NA_real_, rp_after_context = NA_real_, nn_par_context = NA_real_))
  }
  rp_before <- sum(good$rp_before, na.rm = TRUE)
  rp_after <- sum(good$rp_after, na.rm = TRUE)
  nn_par_context <- if (isTRUE(all.equal(rp_before, 0))) NA_real_ else (1 - (rp_after / rp_before))
  tibble(rp_before_context = rp_before, rp_after_context = rp_after, nn_par_context = nn_par_context)
}

resample_columns <- function(mat_sub) {
  idx <- sample(seq_len(ncol(mat_sub)), size = ncol(mat_sub), replace = TRUE)
  mat_sub[, idx, drop = FALSE]
}

permute_program_genes <- function(program_genes, receiver_bg_genes) {
  n <- length(intersect(program_genes, receiver_bg_genes))
  if (n < 2 || length(receiver_bg_genes) < n) return(character(0))
  sample(receiver_bg_genes, size = n, replace = FALSE)
}

run_one_mapping_row <- function(row, dataset_cache) {
  dataset_id <- row$dataset_id[[1]]
  sender_group <- row$sender_group[[1]]
  target_gene <- row$target_gene[[1]]
  substitute_gene <- row$substitute_gene[[1]]
  candidate_id <- row$candidate_id[[1]]

  ds <- dataset_cache[[dataset_id]]
  if (is.null(ds)) {
    return(list(
      summary = tibble(),
      ligands = tibble(),
      bootstrap = tibble(),
      permutation = tibble(),
      error = paste0("Dataset not loaded: ", dataset_id)
    ))
  }

  mat <- ds$mat
  meta <- ds$meta
  celltype_col <- ds$celltype_col

  sender_idx <- match_cells_by_label(meta, sender_group, celltype_col)
  if (length(sender_idx) < MIN_CELLS_GROUP) {
    return(list(
      summary = tibble(),
      ligands = tibble(),
      bootstrap = tibble(),
      permutation = tibble(),
      error = paste0("Too few sender cells for sender_group='", sender_group, "' in ", dataset_id, ": n=", length(sender_idx))
    ))
  }

  sender_cells <- rownames(meta)[sender_idx]
  sender_mat <- mat[, sender_cells, drop = FALSE]
  sender_summary_before <- calc_expr_summary(sender_mat)
  sender_summary_after <- apply_substitution(
    sender_mat = sender_mat,
    sender_summary = sender_summary_before,
    target_gene = target_gene,
    substitute_gene = substitute_gene,
    replace_target = REPLACE_TARGET,
    dose_quantile = DOSE_QUANTILE
  )

  per_receiver_summaries <- list()
  per_receiver_ligands <- list()
  per_receiver_boot <- list()
  per_receiver_perm <- list()

  for (receiver_name in receiver_targets) {
    recv_idx <- match_receiver_cells(meta, receiver_name, celltype_col)
    if (length(recv_idx) < MIN_CELLS_GROUP) {
      per_receiver_summaries[[receiver_name]] <- tibble(
        dataset_id = dataset_id,
        candidate_id = candidate_id,
        sender_group = sender_group,
        receiver_group = receiver_name,
        target_gene = target_gene,
        substitute_gene = substitute_gene,
        program = NA_character_,
        geneset_n = NA_integer_,
        rp_before = NA_real_,
        rp_after = NA_real_,
        nn_par = NA_real_,
        potential_ligands_before_n = NA_integer_,
        potential_ligands_after_n = NA_integer_,
        note = paste0("Too few receiver cells: n=", length(recv_idx))
      )
      next
    }

    receiver_cells <- rownames(meta)[recv_idx]
    receiver_mat <- mat[, receiver_cells, drop = FALSE]
    receiver_summary <- calc_expr_summary(receiver_mat)

    prog_results <- purrr::imap(programs, function(genes, prog_name) {
      run_program_scoring(
        program_name = prog_name,
        program_genes = genes,
        receiver_summary = receiver_summary,
        sender_summary_before = sender_summary_before,
        sender_summary_after = sender_summary_after,
        ligand_target_matrix = ligand_target_matrix,
        lr_network = lr_network,
        min_pct_expr = MIN_PCT_EXPR,
        min_avg_expr = MIN_AVG_EXPR
      )
    })

    prog_summary <- bind_rows(lapply(prog_results, `[[`, "summary")) %>%
      mutate(
        dataset_id = dataset_id,
        candidate_id = candidate_id,
        sender_group = sender_group,
        receiver_group = receiver_name,
        target_gene = target_gene,
        substitute_gene = substitute_gene,
        .before = 1
      )

    context_summary <- aggregate_context_score(prog_summary) %>%
      mutate(
        dataset_id = dataset_id,
        candidate_id = candidate_id,
        sender_group = sender_group,
        receiver_group = receiver_name,
        target_gene = target_gene,
        substitute_gene = substitute_gene,
        .before = 1
      )

    prog_summary <- prog_summary %>%
      left_join(
        context_summary,
        by = c("dataset_id", "candidate_id", "sender_group", "receiver_group", "target_gene", "substitute_gene")
      )

    lig_tbl <- bind_rows(c(
      lapply(prog_results, `[[`, "baseline"),
      lapply(prog_results, `[[`, "after")
    )) %>%
      mutate(
        dataset_id = dataset_id,
        candidate_id = candidate_id,
        sender_group = sender_group,
        receiver_group = receiver_name,
        target_gene = target_gene,
        substitute_gene = substitute_gene,
        .before = 1
      )

    per_receiver_summaries[[receiver_name]] <- prog_summary
    per_receiver_ligands[[receiver_name]] <- lig_tbl

    if (BOOTSTRAP_B > 0) {
      boot_rows <- vector("list", BOOTSTRAP_B)
      for (b in seq_len(BOOTSTRAP_B)) {
        sender_mat_b <- resample_columns(sender_mat)
        receiver_mat_b <- resample_columns(receiver_mat)
        sender_before_b <- calc_expr_summary(sender_mat_b)
        sender_after_b <- apply_substitution(sender_mat_b, sender_before_b, target_gene, substitute_gene, REPLACE_TARGET, DOSE_QUANTILE)
        receiver_summary_b <- calc_expr_summary(receiver_mat_b)

        boot_prog <- purrr::imap(programs, function(genes, prog_name) {
          run_program_scoring(
            program_name = prog_name,
            program_genes = genes,
            receiver_summary = receiver_summary_b,
            sender_summary_before = sender_before_b,
            sender_summary_after = sender_after_b,
            ligand_target_matrix = ligand_target_matrix,
            lr_network = lr_network,
            min_pct_expr = MIN_PCT_EXPR,
            min_avg_expr = MIN_AVG_EXPR
          )$summary
        })

        boot_rows[[b]] <- bind_rows(boot_prog) %>%
          mutate(
            dataset_id = dataset_id,
            candidate_id = candidate_id,
            sender_group = sender_group,
            receiver_group = receiver_name,
            target_gene = target_gene,
            substitute_gene = substitute_gene,
            bootstrap_id = b,
            .before = 1
          )
      }
      per_receiver_boot[[receiver_name]] <- bind_rows(boot_rows)
    }

    if (PERM_N > 0) {
      receiver_bg_genes <- get_expressed_genes(receiver_summary, MIN_PCT_EXPR, MIN_AVG_EXPR)
      perm_rows <- vector("list", PERM_N)
      for (p in seq_len(PERM_N)) {
        perm_prog <- purrr::imap(programs, function(genes, prog_name) {
          shuffled_genes <- permute_program_genes(genes, receiver_bg_genes)
          run_program_scoring(
            program_name = prog_name,
            program_genes = shuffled_genes,
            receiver_summary = receiver_summary,
            sender_summary_before = sender_summary_before,
            sender_summary_after = sender_summary_after,
            ligand_target_matrix = ligand_target_matrix,
            lr_network = lr_network,
            min_pct_expr = MIN_PCT_EXPR,
            min_avg_expr = MIN_AVG_EXPR
          )$summary
        })

        perm_rows[[p]] <- bind_rows(perm_prog) %>%
          mutate(
            dataset_id = dataset_id,
            candidate_id = candidate_id,
            sender_group = sender_group,
            receiver_group = receiver_name,
            target_gene = target_gene,
            substitute_gene = substitute_gene,
            permutation_id = p,
            .before = 1
          )
      }
      per_receiver_perm[[receiver_name]] <- bind_rows(perm_rows)
    }
  }

  list(
    summary = bind_rows(per_receiver_summaries),
    ligands = bind_rows(per_receiver_ligands),
    bootstrap = bind_rows(per_receiver_boot),
    permutation = bind_rows(per_receiver_perm),
    error = NULL
  )
}

log_msg("Reading mapping table: ", MAP_CSV)
map_tbl <- read_mapping_table(MAP_CSV)
if (nzchar(DATASET_IDS)) {
  keep_ids <- trimws(unlist(strsplit(DATASET_IDS, ",")))
  map_tbl <- map_tbl %>% filter(dataset_id %in% keep_ids)
}
if (nrow(map_tbl) == 0) stop("No mapping rows remain after filtering", call. = FALSE)

log_msg("Preparing dataset cache from PREPPED_ROOT: ", PREPPED_ROOT)
unique_datasets <- unique(map_tbl$dataset_id)
dataset_cache <- list()
dataset_manifest <- vector("list", length(unique_datasets))

for (i in seq_along(unique_datasets)) {
  dsid <- unique_datasets[[i]]
  f <- find_prepped_file(PREPPED_ROOT, dsid)
  if (is.na(f)) {
    log_msg("WARNING: no prepped RDS found for dataset_id=", dsid)
    dataset_manifest[[i]] <- tibble(dataset_id = dsid, file = NA_character_, loaded = FALSE, n_cells = NA_integer_, n_genes = NA_integer_, celltype_col = NA_character_)
    next
  }

  log_msg("Loading dataset ", dsid, " from ", f)
  obj <- readRDS(f)
  ex <- extract_counts_and_meta(obj, assay_slot = ASSAY_SLOT)
  mat <- standardize_matrix(ex$mat)
  mm <- standardize_meta(ex$meta, mat)
  mat <- mm$mat
  meta <- mm$meta
  celltype_col <- find_celltype_col(meta)

  dataset_cache[[dsid]] <- list(mat = mat, meta = meta, celltype_col = celltype_col, file = f)
  dataset_manifest[[i]] <- tibble(dataset_id = dsid, file = f, loaded = TRUE, n_cells = ncol(mat), n_genes = nrow(mat), celltype_col = celltype_col)
}

dataset_manifest <- bind_rows(dataset_manifest)
readr::write_csv(dataset_manifest, file.path(OUT_ROOT, "dataset_manifest.csv"))

log_msg("Starting NicheNet scoring across ", nrow(map_tbl), " mapping rows")

all_summaries <- vector("list", nrow(map_tbl))
all_ligands <- vector("list", nrow(map_tbl))
all_boot <- vector("list", nrow(map_tbl))
all_perm <- vector("list", nrow(map_tbl))
status_rows <- vector("list", nrow(map_tbl))

for (i in seq_len(nrow(map_tbl))) {
  row <- map_tbl[i, , drop = FALSE]
  row_label <- paste(
    row$dataset_id[[1]],
    row$target_gene[[1]],
    "to",
    row$substitute_gene[[1]],
    row$sender_group[[1]],
    sep = "_"
  )

  log_msg("[", i, "/", nrow(map_tbl), "] ", row_label)

  res <- tryCatch(
    run_one_mapping_row(row, dataset_cache),
    error = function(e) list(
      summary = tibble(),
      ligands = tibble(),
      bootstrap = tibble(),
      permutation = tibble(),
      error = conditionMessage(e)
    )
  )

  status_rows[[i]] <- tibble(
    idx = i,
    dataset_id = row$dataset_id[[1]],
    candidate_id = row$candidate_id[[1]],
    sender_group = row$sender_group[[1]],
    target_gene = row$target_gene[[1]],
    substitute_gene = row$substitute_gene[[1]],
    status = ifelse(is.null(res$error), "ok", "error"),
    error = ifelse(is.null(res$error), NA_character_, res$error)
  )

  if (!is.null(res$error)) {
    log_msg("ERROR: ", res$error)
  } else {
    all_summaries[[i]] <- res$summary
    all_ligands[[i]] <- res$ligands
    all_boot[[i]] <- res$bootstrap
    all_perm[[i]] <- res$permutation
  }
}

status_tbl <- bind_rows(status_rows)
readr::write_csv(status_tbl, file.path(OUT_ROOT, "nichenet_run_status.csv"))

summary_tbl <- bind_rows(all_summaries)
ligand_tbl <- bind_rows(all_ligands)
boot_tbl <- bind_rows(all_boot)
perm_tbl <- bind_rows(all_perm)

readr::write_csv(summary_tbl, file.path(OUT_ROOT, "nichenet_program_summary.csv"))
readr::write_csv(ligand_tbl, file.path(OUT_ROOT, "nichenet_ligand_scores_long.csv"))
readr::write_csv(boot_tbl, file.path(OUT_ROOT, "nichenet_bootstrap_program_ci_raw.csv"))
readr::write_csv(perm_tbl, file.path(OUT_ROOT, "nichenet_permutation_eval_raw.csv"))

if (nrow(summary_tbl) > 0) {
  context_summary <- summary_tbl %>%
    distinct(
      dataset_id, candidate_id, sender_group, receiver_group,
      target_gene, substitute_gene,
      rp_before_context, rp_after_context, nn_par_context
    )
} else {
  context_summary <- tibble()
}
readr::write_csv(context_summary, file.path(OUT_ROOT, "nichenet_context_summary.csv"))

if (nrow(boot_tbl) > 0) {
  boot_ci <- boot_tbl %>%
    group_by(dataset_id, candidate_id, sender_group, receiver_group, target_gene, substitute_gene, program) %>%
    summarise(
      rp_before_mean = mean(rp_before, na.rm = TRUE),
      rp_before_lo = quantile(rp_before, 0.025, na.rm = TRUE),
      rp_before_hi = quantile(rp_before, 0.975, na.rm = TRUE),
      rp_after_mean = mean(rp_after, na.rm = TRUE),
      rp_after_lo = quantile(rp_after, 0.025, na.rm = TRUE),
      rp_after_hi = quantile(rp_after, 0.975, na.rm = TRUE),
      nn_par_mean = mean(nn_par, na.rm = TRUE),
      nn_par_lo = quantile(nn_par, 0.025, na.rm = TRUE),
      nn_par_hi = quantile(nn_par, 0.975, na.rm = TRUE),
      .groups = "drop"
    )
} else {
  boot_ci <- tibble()
}
readr::write_csv(boot_ci, file.path(OUT_ROOT, "nichenet_bootstrap_program_ci.csv"))

if (nrow(perm_tbl) > 0 && nrow(summary_tbl) > 0) {
  perm_eval <- perm_tbl %>%
    select(dataset_id, candidate_id, sender_group, receiver_group, target_gene, substitute_gene, program, nn_par_perm = nn_par) %>%
    inner_join(
      summary_tbl %>%
        select(dataset_id, candidate_id, sender_group, receiver_group, target_gene, substitute_gene, program, nn_par_obs = nn_par),
      by = c("dataset_id", "candidate_id", "sender_group", "receiver_group", "target_gene", "substitute_gene", "program")
    ) %>%
    group_by(dataset_id, candidate_id, sender_group, receiver_group, target_gene, substitute_gene, program, nn_par_obs) %>%
    summarise(
      perm_n = sum(is.finite(nn_par_perm)),
      perm_p_ge = mean(nn_par_perm >= nn_par_obs, na.rm = TRUE),
      perm_p_le = mean(nn_par_perm <= nn_par_obs, na.rm = TRUE),
      .groups = "drop"
    )
} else {
  perm_eval <- tibble()
}
readr::write_csv(perm_eval, file.path(OUT_ROOT, "nichenet_permutation_eval.csv"))

if (nzchar(CELLCHAT_PAR_CSV) && file.exists(CELLCHAT_PAR_CSV) && nrow(context_summary) > 0) {
  cc_par <- tryCatch(readr::read_csv(CELLCHAT_PAR_CSV, show_col_types = FALSE), error = function(e) tibble())

  if (nrow(cc_par) > 0) {
    candidate_cols <- c("dataset_id", "candidate_id", "sender_group", "receiver_group", "target_gene", "substitute_gene")
    join_cols <- candidate_cols[candidate_cols %in% colnames(cc_par) & candidate_cols %in% colnames(context_summary)]

    if (length(join_cols) >= 4) {
      merged_context <- context_summary %>%
        left_join(cc_par, by = join_cols, suffix = c("_nn", "_cellchat"))
      readr::write_csv(merged_context, file.path(OUT_ROOT, "nichenet_context_plus_cellchat.csv"))
    }
  }
}

log_msg("Done.")
