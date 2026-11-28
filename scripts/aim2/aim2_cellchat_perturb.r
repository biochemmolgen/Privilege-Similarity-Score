#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)

# ============================================================
# HARD CLAMP START: must happen before ANY heavy package loads
# ============================================================
HARD_CLAMP_TS <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
cat("[", HARD_CLAMP_TS, "] HARD_CLAMP_START\n", sep = "")
flush.console()

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1",
  OMP_THREAD_LIMIT = "1",
  KMP_DUPLICATE_LIB_OK = "TRUE",
  KMP_DEVICE_THREAD_LIMIT = "1",
  KMP_TEAMS_THREAD_LIMIT  = "1"
)

options(
  future.fork.enable = FALSE,
  future.rng.onMisuse = "ignore"
)

# ============================================================
# BOOT: do not load heavy packages here
# ============================================================
BOOT_TS <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
cat("[", BOOT_TS, "] BOOT: aim2_cellchat_perturb.R starting\n", sep = "")
flush.console()

# ----------------------------
# ARG PARSER (minimal, robust)
# ----------------------------
parse_args <- function(x) {
  out <- list()
  i <- 1
  while (i <= length(x)) {
    k <- x[[i]]
    if (startsWith(k, "--")) {
      k2 <- sub("^--", "", k)
      if (i == length(x) || startsWith(x[[i + 1]], "--")) {
        out[[k2]] <- TRUE
        i <- i + 1
      } else {
        out[[k2]] <- x[[i + 1]]
        i <- i + 2
      }
    } else {
      i <- i + 1
    }
  }
  out
}

get_script_path_from_rscript <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", ca, value = TRUE)
  if (length(fa)) return(sub("^--file=", "", fa[[1]]))
  NA_character_
}

args <- parse_args(commandArgs(trailingOnly = TRUE))

MODE <- tolower(if (!is.null(args$mode)) args$mode else if (!is.null(args[["list-only"]])) "list" else "run")
STOP_AFTER <- if (!is.null(args[["stop-after"]])) tolower(args[["stop-after"]]) else NA_character_

# NOTE: --file may now be a file OR a directory. We will handle both.
ONLY_PATH <- if (!is.null(args$file)) args$file else NA_character_

LOG_PATH <- if (!is.null(args$log)) args$log else NA_character_

SCAN_DIRS_RAW <- if (!is.null(args[["scan-dirs"]])) args[["scan-dirs"]] else NA_character_
OUT_ROOT_ARG  <- if (!is.null(args[["out-root"]]))  args[["out-root"]]  else NA_character_
PATTERN_ARG   <- if (!is.null(args[["pattern"]]))   args[["pattern"]]   else NA_character_

PERTURB_GENES_RAW <- if (!is.null(args[["perturb-genes"]])) args[["perturb-genes"]] else NA_character_
PERTURB_ACTION <- tolower(if (!is.null(args[["perturb-action"]])) args[["perturb-action"]] else "none")
PERTURB_SCALE  <- suppressWarnings(as.numeric(if (!is.null(args[["perturb-scale"]])) args[["perturb-scale"]] else NA_character_))
if (is.na(PERTURB_SCALE)) PERTURB_SCALE <- 0

PROB_SUB_IN  <- if (!is.null(args[["prob-in"]]))  args[["prob-in"]]  else NA_character_
PROB_SUB_OUT <- if (!is.null(args[["prob-out"]])) args[["prob-out"]] else NA_character_

SCRIPT_PATH <- get_script_path_from_rscript()
if (!is.na(SCRIPT_PATH)) {
  SCRIPT_PATH <- normalizePath(SCRIPT_PATH, winslash = "\\", mustWork = TRUE)
}

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
stamp_short <- function() format(Sys.time(), "%Y%m%d_%H%M%S")

log_msg <- function(...) {
  msg <- paste0("[", timestamp(), "] ", paste0(..., collapse = ""))
  cat(msg, "\n")
  flush.console()
}

cat("[", timestamp(), "] MODE=", MODE, "\n", sep = "")
if (!is.na(ONLY_PATH)) cat("[", timestamp(), "] FILE/SCAN_PATH=", ONLY_PATH, "\n", sep = "")
if (!is.na(STOP_AFTER)) cat("[", timestamp(), "] STOP_AFTER=", STOP_AFTER, "\n", sep = "")
if (!is.na(LOG_PATH)) cat("[", timestamp(), "] LOG=", LOG_PATH, "\n", sep = "")
flush.console()

# Optional sink to a log file (captures stdout and messages)
if (!is.na(LOG_PATH)) {
  dir.create(dirname(LOG_PATH), recursive = TRUE, showWarnings = FALSE)
  zz <- file(LOG_PATH, open = "wt")
  sink(zz, type = "output", split = TRUE)
  sink(zz, type = "message", append = TRUE)
}

close_logs_and_quit <- function(status = 0L) {
  if (!is.na(LOG_PATH)) {
    sink(type = "message"); sink(type = "output"); close(zz)
  }
  quit(save = "no", status = status)
}

# ----------------------------
# CONFIG
# ----------------------------
SEED <- 20260131

# IMPORTANT: Default scan roots are SDY datasets, not ArrayExpress.
DEFAULT_SCAN_DIRS <- c("L:/SDY293", "L:/SDY1094")
SCAN_DIRS <- DEFAULT_SCAN_DIRS

# Candidate extensions we will consider:
CANDIDATE_EXTS <- c("rds", "rds.gz", "h5ad", "h5seurat", "zip")

# Optional regex filter for direct files (still used), but we don't rely on it alone.
# If pattern not provided, we scan all files and then filter by extensions.
DIRECT_PATTERN <- if (!is.na(PATTERN_ARG)) PATTERN_ARG else ".*"

# Output root (allow override). Shorter paths reduce Windows MAX_PATH failures.
OUT_ROOT <- if (!is.na(OUT_ROOT_ARG)) OUT_ROOT_ARG else "L:/ResearchProjects/hlae_biomod/JHU Independent Research/Aim 2/derived/aim2_cellchat"
dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

# Grouping and gating
PREFERRED_GROUP_COL <- "sample"
GATE_COL <- "compartment_c1"

# Fast settings
FAST_MODE <- TRUE
FAST_MAX_CELLS_PER_GROUP <- 1500
FAST_TARGET_TOTAL_CELLS <- 20000
MIN_CELLS_PER_GROUP <- 10
MIN_CELLS_TO_RUN <- 200

# Saves
SAVE_BIG_RDS <- FALSE
SAVE_FAILURE_RDS <- TRUE
SAVE_NETWORK_TABLES <- TRUE

AUTO_INSTALL_BIOC <- TRUE

# CellChat attempt
USE_PROB_SUBPROCESS <- TRUE

# Fallback LRscore and PAR
ENABLE_LRSCORE_FALLBACK <- TRUE
FALLBACK_EXPR_POS_THRESHOLD <- 0

# Aim 1 surface marker set (required)
AIM1_MARKERS <- c("HLA-E", "CD274", "CD47", "CD55", "CD59", "CD24", "CD44", "ALCAM")

# ----------------------------
# BREADCRUMB HELPERS
# ----------------------------
BREAD_DIR <- file.path(OUT_ROOT, "_BREADCRUMBS")
dir.create(BREAD_DIR, recursive = TRUE, showWarnings = FALSE)
BREAD_FILE <- file.path(BREAD_DIR, paste0("crumb_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))

crumb <- function(step) {
  txt <- paste0("[", timestamp(), "] ", step)
  cat(txt, "\n")
  flush.console()
  write(txt, file = BREAD_FILE, append = TRUE)
}

mem_stat <- function(tag = "mem") {
  g <- gc()
  v_mb <- suppressWarnings(as.numeric(g["Vcells", "used"]) * 8 / (1024^2))
  n_used <- suppressWarnings(as.numeric(g["Ncells", "used"]))
  if (is.na(v_mb)) v_mb <- NA_real_
  if (is.na(n_used)) n_used <- NA_real_
  log_msg("MEM ", tag, ": Vcells_used~", sprintf("%.1f", v_mb), "MB; Ncells_used~", sprintf("%.1f", n_used/1e6), "M")
}

crumb("BOOT_OK")

# ----------------------------
# Parse scan dirs override
# ----------------------------
if (!is.na(SCAN_DIRS_RAW)) {
  parts <- unlist(strsplit(SCAN_DIRS_RAW, "[;,]"))
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]
  if (length(parts)) SCAN_DIRS <- parts
}
SCAN_DIRS <- unique(SCAN_DIRS)

# ============================================================
# Perturb gene parsing + synonym normalization
# ============================================================
normalize_gene_symbol <- function(g) {
  g2 <- toupper(trimws(g))
  g2 <- gsub("[ _]", "", g2)
  if (g2 %in% c("HLAE", "HLA-E")) return("HLA-E")
  if (g2 %in% c("PDL1", "PD-L1", "PDL-1", "CD274")) return("CD274")
  g2
}

parse_gene_list <- function(s) {
  if (is.na(s) || !nzchar(s)) return(character(0))
  if (tolower(trimws(s)) == "aim1") return(AIM1_MARKERS)
  x <- unlist(strsplit(s, "[,;]"))
  x <- x[nzchar(trimws(x))]
  unique(vapply(x, normalize_gene_symbol, character(1)))
}

PERTURB_GENES <- parse_gene_list(PERTURB_GENES_RAW)

if (length(PERTURB_GENES) && PERTURB_ACTION != "none") {
  log_msg("PERTURB genes: ", paste(PERTURB_GENES, collapse = ","))
  log_msg("PERTURB action: ", PERTURB_ACTION, " scale=", PERTURB_SCALE)
}

# ============================================================
# DISCOVERY: folders + direct files + zips
# ============================================================

file_ext2 <- function(p) {
  # handles .rds.gz
  b <- tolower(basename(p))
  if (grepl("\\.rds\\.gz$", b)) return("rds.gz")
  ext <- tolower(tools::file_ext(b))
  if (!nzchar(ext)) return("")
  ext
}

is_candidate_direct <- function(path) {
  ext <- file_ext2(path)
  ext %in% c("rds", "rds.gz", "h5ad", "h5seurat")
}

list_zip_candidates <- function(zip_path) {
  # Return character vector of internal files that look like candidates
  z <- tryCatch(utils::unzip(zip_path, list = TRUE), error = function(e) NULL)
  if (is.null(z) || !"Name" %in% colnames(z)) return(character(0))
  nm <- z$Name
  nm2 <- nm[
    grepl("\\.(rds|h5ad|h5seurat)$", nm, ignore.case = TRUE) |
      grepl("\\.rds\\.gz$", nm, ignore.case = TRUE)
  ]
  nm2
}

discover_inputs <- function(scan_dirs) {
  out <- data.frame(
    kind = character(0),          # direct | zip
    path = character(0),          # file path (zip or direct)
    inner = character(0),         # for zip: internal member; else ""
    ext = character(0),
    stringsAsFactors = FALSE
  )

  for (d in scan_dirs) {
    if (!dir.exists(d)) {
      log_msg("WARN: scan dir missing: ", d)
      next
    }

    # We scan everything (DIRECT_PATTERN is optional extra filter), then classify by extension.
    ff <- list.files(d, pattern = DIRECT_PATTERN, full.names = TRUE, recursive = TRUE)
    if (!length(ff)) next

    for (f in ff) {
      if (dir.exists(f)) next
      ext <- file_ext2(f)

      if (ext %in% c("rds", "rds.gz", "h5ad", "h5seurat")) {
        out <- rbind(out, data.frame(kind = "direct", path = f, inner = "", ext = ext, stringsAsFactors = FALSE))
      } else if (ext == "zip") {
        inn <- list_zip_candidates(f)
        if (length(inn)) {
          for (m in inn) {
            out <- rbind(out, data.frame(kind = "zip", path = f, inner = m, ext = file_ext2(m), stringsAsFactors = FALSE))
          }
        }
      }
    }
  }

  out
}

# If user passed --file and it is a directory, treat it as an additional scan dir.
if (!is.na(ONLY_PATH) && dir.exists(ONLY_PATH)) {
  SCAN_DIRS <- unique(c(SCAN_DIRS, ONLY_PATH))
}

# ============================================================
# LIST MODE (no heavy packages)
# ============================================================
list_mode <- function() {
  crumb("LIST_MODE_START")

  cat("\n=== LIST MODE ===\n")
  cat("Candidate exts:", paste(CANDIDATE_EXTS, collapse = ", "), "\n")
  cat("Scan dirs:\n")
  for (d in SCAN_DIRS) {
    ex <- dir.exists(d)
    dn <- if (ex) normalizePath(d, winslash = "/", mustWork = TRUE) else d
    cat("  ", d, "  exists=", ex, "  normalized=", dn, "\n", sep = "")
  }
  cat("\n")

  inputs <- discover_inputs(SCAN_DIRS)

  if (!nrow(inputs)) {
    cat("Found   : 0 candidate files\n\n")
    # Help the user: show a few top-level files so we can see what we missed
    cat("Hint: Your SDY folders likely contain ZIP archives (as in your screenshot).\n")
    cat("This script only counts ZIPs if they contain rds/h5ad/h5seurat inside.\n\n")
    for (d in SCAN_DIRS) {
      if (!dir.exists(d)) next
      top <- list.files(d, full.names = FALSE, recursive = FALSE)
      top <- head(top, 25)
      if (length(top)) {
        cat("Top-level entries in ", d, ":\n", sep = "")
        for (x in top) cat("  ", x, "\n", sep = "")
        cat("\n")
      }
    }
    crumb("LIST_MODE_DONE")
    return(invisible(NULL))
  }

  # Summarize
  cat("Found   :", nrow(inputs), "candidate inputs\n\n")
  by_kind <- table(inputs$kind)
  cat("By kind:\n")
  for (k in names(by_kind)) cat("  ", k, " -> ", by_kind[[k]], "\n", sep = "")
  cat("\n")

  # Print per-scan-dir rollup (direct count + zip candidate count)
  # (We infer by prefix)
  for (d in SCAN_DIRS) {
    if (!dir.exists(d)) next
    d_norm <- normalizePath(d, winslash = "/", mustWork = TRUE)
    in_d <- inputs[startsWith(normalizePath(inputs$path, winslash = "/", mustWork = TRUE), d_norm), , drop = FALSE]
    cat(d, " -> ", nrow(in_d), "\n", sep = "")
  }
  cat("\n")

  # Print a sample listing (avoid huge spam)
  show_n <- min(50, nrow(inputs))
  cat("First ", show_n, " inputs:\n", sep = "")
  for (i in seq_len(show_n)) {
    row <- inputs[i, ]
    if (row$kind == "direct") {
      cat("  [direct] ", row$path, "\n", sep = "")
    } else {
      cat("  [zip] ", row$path, " :: ", row$inner, "\n", sep = "")
    }
  }
  cat("\n")

  crumb("LIST_MODE_DONE")
}

if (MODE == "list") {
  list_mode()
  close_logs_and_quit(0L)
}

# ============================================================
# HEAVY PACKAGES
# ============================================================
crumb("LOADING_PACKAGES")

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(CellChat)
  library(Matrix)
})

if (requireNamespace("future", quietly = TRUE)) {
  suppressPackageStartupMessages(library(future))
  future::plan("sequential")
  log_msg("future plan set to sequential")
}

if (requireNamespace("BiocParallel", quietly = TRUE)) {
  suppressPackageStartupMessages(library(BiocParallel))
  BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
  log_msg("BiocParallel registered SerialParam")
}

crumb("PACKAGES_OK")

# ----------------------------
# BIOC HELPERS
# ----------------------------
ensure_bioc_package <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) return(TRUE)
  if (!AUTO_INSTALL_BIOC) return(FALSE)
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  BiocManager::install(pkg, ask = FALSE, update = FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

safe_call <- function(fun, object, args = list()) {
  fmls <- names(formals(fun))
  keep <- intersect(names(args), fmls)
  args2 <- args[keep]
  do.call(fun, c(list(object), args2))
}

with_muffled_seurat_slot_warning <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      txt <- conditionMessage(w)
      if (grepl("The `slot` argument of `GetAssayData\\(\\)` is deprecated", txt)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# ----------------------------
# SEURAT LAYER HELPERS
# ----------------------------
layer_to_sample <- function(layer_name) sub("^counts\\.([^\\.]+).*$", "\\1", layer_name)

get_count_layers <- function(assay_obj, prefix = "counts.") {
  ln <- SeuratObject::Layers(assay_obj)
  ln[startsWith(ln, prefix)]
}

get_layer_counts_named <- function(assay_obj, layer_name) {
  m <- SeuratObject::LayerData(assay_obj, layer = layer_name)
  cells <- SeuratObject::Cells(assay_obj, layer = layer_name)
  if (ncol(m) != length(cells)) {
    stop("Layer/cell mismatch for layer: ", layer_name,
         " ncol(m)=", ncol(m), " length(Cells)=", length(cells))
  }
  colnames(m) <- cells
  if (!inherits(m, "dgCMatrix")) m <- as(m, "dgCMatrix")
  m
}

get_nonlayer_counts <- function(assay_obj) {
  m <- SeuratObject::LayerData(assay_obj, layer = "counts")
  if (!inherits(m, "dgCMatrix")) m <- as(m, "dgCMatrix")
  m
}

cbind_sparse_list <- function(mats) {
  if (length(mats) == 1) return(mats[[1]])
  out <- mats[[1]]
  for (i in 2:length(mats)) out <- Matrix::cbind2(out, mats[[i]])
  out
}

make_log_norm_from_counts <- function(counts, scale_factor = 1e4) {
  if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")
  rn <- rownames(counts)
  cn <- colnames(counts)
  if (is.null(cn)) stop("Counts matrix colnames are NULL before normalization.")
  libsize <- Matrix::colSums(counts)
  libsize[libsize == 0] <- 1
  norm <- counts %*% Matrix::Diagonal(x = as.numeric(scale_factor / libsize))
  dimnames(norm) <- list(rn, cn)
  norm@x <- log1p(norm@x)
  norm
}

dedup_gene_symbols_by_rowsum <- function(mat) {
  rn <- rownames(mat)
  if (is.null(rn)) return(mat)
  if (!any(duplicated(rn))) return(mat)
  rs <- Matrix::rowSums(mat)
  o <- order(rs, decreasing = TRUE)
  mat2 <- mat[o, , drop = FALSE]
  mat2 <- mat2[!duplicated(rownames(mat2)), , drop = FALSE]
  mat2
}

# ----------------------------
# FAST MODE DOWNSAMPLE (counts first)
# ----------------------------
downsample_cells_per_group_dynamic <- function(expr_mat, meta_df, group_col, hard_max, target_total, seed = 1L) {
  set.seed(seed)
  groups <- meta_df[[group_col]]
  if (is.null(groups)) stop("Group column not found in meta_df: ", group_col)
  if (any(is.na(groups)) || any(!nzchar(as.character(groups)))) {
    stop("Group column contains NA/empty values.")
  }
  u <- unique(groups)
  n_groups <- length(u)
  dyn_max <- ceiling(target_total / max(1L, n_groups))
  max_per_group <- min(hard_max, dyn_max)

  keep_cells <- character(0)
  for (g in u) {
    idx <- which(groups == g)
    cells_g <- rownames(meta_df)[idx]
    if (length(cells_g) <= max_per_group) {
      keep_cells <- c(keep_cells, cells_g)
    } else {
      keep_cells <- c(keep_cells, sample(cells_g, max_per_group))
    }
  }

  keep_cells <- unique(keep_cells)
  keep_cells <- keep_cells[keep_cells %in% colnames(expr_mat)]
  expr2 <- expr_mat[, keep_cells, drop = FALSE]
  meta2 <- meta_df[keep_cells, , drop = FALSE]

  if (!identical(colnames(expr2), rownames(meta2))) stop("Downsample alignment failure.")
  list(expr = expr2, meta = meta2, max_per_group = max_per_group, n_groups = n_groups)
}

# ----------------------------
# GROUP LABEL SANITIZATION
# ----------------------------
int_to_excel <- function(n) {
  if (n < 1) stop("int_to_excel requires n>=1")
  s <- ""
  while (n > 0) {
    r <- (n - 1) %% 26
    s <- paste0(LETTERS[r + 1], s)
    n <- (n - 1) %/% 26
  }
  s
}

make_safe_group_labels <- function(groups_chr) {
  u <- unique(groups_chr)
  safe <- vapply(seq_along(u), function(i) int_to_excel(i), character(1))
  names(safe) <- u
  list(
    safe = unname(safe[groups_chr]),
    map = data.frame(original = u, safe = safe, stringsAsFactors = FALSE)
  )
}

# ----------------------------
# CELLCHAT DB UNIVERSE
# ----------------------------
if (!exists("CellChatDB.human")) data("CellChatDB.human", package = "CellChat")

get_cellchat_universe <- function(db) {
  if (!is.null(db$geneInfo) && "Symbol" %in% colnames(db$geneInfo)) {
    u <- unique(db$geneInfo$Symbol)
    u <- u[!is.na(u) & nzchar(u)]
    return(u)
  }
  u <- unique(c(db$interaction$ligand, db$interaction$receptor))
  u <- u[!is.na(u) & nzchar(u)]
  u
}
CELLCHAT_UNIVERSE <- get_cellchat_universe(CellChatDB.human)

restrict_to_cellchat_universe <- function(expr_mat, universe, extra_keep = character(0)) {
  rn <- rownames(expr_mat)
  if (is.null(rn)) stop("Expression matrix rownames are NULL.")
  extra_keep <- unique(vapply(extra_keep, normalize_gene_symbol, character(1)))
  keep <- (rn %in% universe) | (rn %in% extra_keep)
  expr2 <- expr_mat[keep, , drop = FALSE]
  list(expr = expr2, kept = sum(keep), total = length(rn), kept_extra = sum(rn %in% extra_keep))
}

# ============================================================
# FALLBACK LRscore + PAR (CellChat-free)
# ============================================================
compute_group_avg_expr <- function(expr_mat, groups_factor) {
  if (!inherits(expr_mat, "dgCMatrix")) expr_mat <- as(expr_mat, "dgCMatrix")
  if (!is.factor(groups_factor)) groups_factor <- factor(groups_factor)
  if (length(levels(groups_factor)) < 2) return(NULL)

  X <- Matrix::sparse.model.matrix(~0 + groups_factor)
  if (ncol(X) < 2) return(NULL)

  colnames(X) <- levels(groups_factor)
  sums <- expr_mat %*% X
  n_per_group <- Matrix::colSums(X)
  n_per_group[n_per_group == 0] <- 1
  sums %*% Matrix::Diagonal(x = as.numeric(1 / n_per_group))
}

apply_perturbation <- function(expr_mat, genes, action, scale) {
  if (!length(genes) || action == "none") return(list(expr = expr_mat, found = character(0), missing = character(0)))
  rn <- rownames(expr_mat)
  genes2 <- unique(vapply(genes, normalize_gene_symbol, character(1)))
  found <- genes2[genes2 %in% rn]
  missing <- setdiff(genes2, found)

  expr2 <- expr_mat
  if (length(found)) {
    if (action == "down") {
      expr2[found, ] <- expr2[found, ] * scale
    } else if (action == "up") {
      expr2[found, ] <- expr2[found, ] * (1 + scale)
    } else if (action == "set") {
      expr2[found, ] <- scale
    }
  }
  list(expr = expr2, found = found, missing = missing)
}

lrscore_network <- function(expr_mat, meta_df, group_col, lr_df) {
  if (is.null(lr_df) || nrow(lr_df) == 0) stop("LR table empty.")
  if (!all(c("ligand", "receptor") %in% colnames(lr_df))) stop("LR table missing ligand/receptor.")
  if (!(group_col %in% colnames(meta_df))) stop("meta_df missing group_col: ", group_col)

  g <- factor(meta_df[[group_col]])
  avg <- compute_group_avg_expr(expr_mat, g)
  if (is.null(avg) || ncol(avg) < 2) stop("avg expression has <2 groups.")

  gnames <- colnames(avg)
  ligs <- as.character(lr_df$ligand)
  recs <- as.character(lr_df$receptor)

  ok <- ligs %in% rownames(avg) & recs %in% rownames(avg)
  ligs <- ligs[ok]; recs <- recs[ok]
  if (!length(ligs)) stop("No LR genes found in avg expression matrix.")

  thr <- FALLBACK_EXPR_POS_THRESHOLD
  W <- matrix(0, nrow = length(gnames), ncol = length(gnames), dimnames = list(gnames, gnames))

  edge_sum <- numeric(length(ligs))
  names(edge_sum) <- paste0(ligs, "->", recs)

  for (i in seq_along(ligs)) {
    lv <- avg[ligs[i], , drop = TRUE]
    rv <- avg[recs[i], , drop = TRUE]
    if (length(lv) != length(gnames) || length(rv) != length(gnames)) next

    lv_num <- as.numeric(lv)
    rv_num <- as.numeric(rv)

    if (thr > 0) {
      lv_num[lv_num <= thr] <- 0
      rv_num[rv_num <= thr] <- 0
    }

    contrib <- (lv_num %o% rv_num)
    W <- W + contrib
    edge_sum[i] <- sum(contrib)
  }

  list(weight = W, edge_total = edge_sum, groups = gnames)
}

group_to_compartment <- function(meta_df, group_col, gate_col) {
  if (!(group_col %in% colnames(meta_df))) stop("missing group_col")
  if (!(gate_col %in% colnames(meta_df))) return(NULL)
  df <- data.frame(group = meta_df[[group_col]], gate = meta_df[[gate_col]], stringsAsFactors = FALSE)
  df <- df[!is.na(df$group) & !is.na(df$gate), , drop = FALSE]
  if (!nrow(df)) return(NULL)
  splitg <- split(df$gate, df$group)
  out <- vapply(splitg, function(v) {
    tb <- sort(table(v), decreasing = TRUE)
    names(tb)[1]
  }, character(1))
  out
}

collapse_matrix_by_compartment <- function(W, g2c) {
  if (is.null(g2c)) return(NULL)
  gnames <- rownames(W)
  comp <- g2c[gnames]
  comp[is.na(comp)] <- "unknown"
  comps <- sort(unique(comp))
  M <- matrix(0, nrow = length(comps), ncol = length(comps), dimnames = list(comps, comps))
  for (i in seq_along(gnames)) {
    for (j in seq_along(gnames)) {
      ci <- comp[i]; cj <- comp[j]
      M[ci, cj] <- M[ci, cj] + W[i, j]
    }
  }
  M
}

compute_PAR_from_networks <- function(W_base, W_pert, meta_df, group_col, gate_col) {
  g2c <- group_to_compartment(meta_df, group_col, gate_col)
  Mc_base <- collapse_matrix_by_compartment(W_base, g2c)
  Mc_pert <- collapse_matrix_by_compartment(W_pert, g2c)

  base_total <- sum(W_base)
  pert_total <- sum(W_pert)
  par_total <- if (base_total > 0) (base_total - pert_total) / base_total else NA_real_

  list(
    base_total = base_total,
    pert_total = pert_total,
    PAR_total = par_total,
    compartment_base = Mc_base,
    compartment_pert = Mc_pert
  )
}

# ============================================================
# ZIP STAGING + INPUT LOADING
# ============================================================
STAGE_ROOT <- file.path(OUT_ROOT, "_STAGING")
dir.create(STAGE_ROOT, recursive = TRUE, showWarnings = FALSE)

stage_from_zip <- function(zip_path, inner_path) {
  if (!file.exists(zip_path)) stop("zip not found: ", zip_path)
  if (!nzchar(inner_path)) stop("inner_path is empty for zip")

  # Create a short unique staging dir
  tag <- paste0("Z_", stamp_short(), "_", sprintf("%04d", sample.int(9999, 1)))
  st_dir <- file.path(STAGE_ROOT, tag)
  dir.create(st_dir, recursive = TRUE, showWarnings = FALSE)

  # Extract only the needed member; junkpaths keeps it flat (short path)
  utils::unzip(zip_path, files = inner_path, exdir = st_dir, junkpaths = TRUE)

  staged <- file.path(st_dir, basename(inner_path))
  if (!file.exists(staged)) stop("Failed to stage from zip. Expected: ", staged)
  staged
}

read_object_any <- function(path, kind = "direct", inner = "") {
  stopifnot(file.exists(path))

  real_path <- path
  if (kind == "zip") {
    real_path <- stage_from_zip(path, inner)
    log_msg("Staged zip member to: ", real_path)
  }

  ext <- file_ext2(real_path)

  if (ext == "rds" || ext == "rds.gz") {
    crumb("READ_RDS_START")
    x <- readRDS(real_path)
    crumb("READ_RDS_DONE")
    return(x)
  }

  if (ext == "h5ad") {
    crumb("READ_H5AD_START")
    if (!requireNamespace("zellkonverter", quietly = TRUE)) {
      stop("zellkonverter is required to read .h5ad. Install with BiocManager::install('zellkonverter').")
    }
    suppressPackageStartupMessages(library(zellkonverter))
    sce <- zellkonverter::readH5AD(real_path)
    x <- Seurat::as.Seurat(sce, counts = "X", data = NULL)
    crumb("READ_H5AD_DONE")
    return(x)
  }

  if (ext == "h5seurat") {
    crumb("READ_H5SEURAT_START")
    if (!requireNamespace("SeuratDisk", quietly = TRUE)) {
      stop("SeuratDisk is required to read .h5seurat. Install.packages('SeuratDisk') or remotes install if needed.")
    }
    suppressPackageStartupMessages(library(SeuratDisk))
    x <- SeuratDisk::LoadH5Seurat(real_path, assays = NULL, meta.data = TRUE)
    crumb("READ_H5SEURAT_DONE")
    return(x)
  }

  stop("Unsupported file extension after staging: ", ext)
}

# ============================================================
# PRE-CELLCHAT PIPELINE FOR ONE OBJECT
# ============================================================
prep_for_cellchat <- function(x, dataset_tag, dataset_out, keep_genes = character(0)) {
  crumb("PREP_START")
  mem_stat("prep_start")

  if (ncol(x) < MIN_CELLS_TO_RUN) {
    log_msg("SKIP: too few cells (", ncol(x), " < ", MIN_CELLS_TO_RUN, ").")
    return(NULL)
  }

  assay_use <- if ("RNA" %in% Assays(x)) "RNA" else Assays(x)[1]
  DefaultAssay(x) <- assay_use
  a <- x[[assay_use]]

  meta <- x@meta.data
  if (!identical(rownames(meta), colnames(x))) rownames(meta) <- colnames(x)

  count_layers <- get_count_layers(a, prefix = "counts.")
  if (length(count_layers) > 0) {
    counts_list <- vector("list", length(count_layers))
    cells_all <- character(0)
    layer_sample_map <- character(0)

    for (i in seq_along(count_layers)) {
      lyr <- count_layers[i]
      samp <- layer_to_sample(lyr)
      m <- get_layer_counts_named(a, lyr)
      counts_list[[i]] <- m
      cells_all <- c(cells_all, colnames(m))
      layer_sample_map <- c(layer_sample_map, rep(samp, ncol(m)))
    }

    counts_combined <- cbind_sparse_list(counts_list)
    meta2 <- meta[cells_all, , drop = FALSE]

    if (!PREFERRED_GROUP_COL %in% colnames(meta2) || all(is.na(meta2[[PREFERRED_GROUP_COL]]))) {
      meta2[[PREFERRED_GROUP_COL]] <- layer_sample_map
      log_msg("Using layer-derived sample labels for grouping.")
    }
  } else {
    counts_combined <- get_nonlayer_counts(a)
    meta2 <- meta[colnames(counts_combined), , drop = FALSE]

    if (!(PREFERRED_GROUP_COL %in% colnames(meta2)) || all(is.na(meta2[[PREFERRED_GROUP_COL]]))) {
      if ("seurat_clusters" %in% colnames(meta2) && !all(is.na(meta2$seurat_clusters))) {
        PREFERRED_GROUP_COL <<- "seurat_clusters"
      } else {
        meta2$seurat_clusters <- as.character(Idents(x)[rownames(meta2)])
        PREFERRED_GROUP_COL <<- "seurat_clusters"
      }
    }
  }

  meta2$group_original <- as.character(meta2[[PREFERRED_GROUP_COL]])
  if (any(is.na(meta2$group_original)) || any(!nzchar(meta2$group_original))) stop("Group assignments contain NA/empty.")

  gs0 <- table(meta2$group_original)
  keep_groups <- names(gs0)[gs0 >= MIN_CELLS_PER_GROUP]
  if (length(keep_groups) < 2) stop("Fewer than 2 groups with >= MIN_CELLS_PER_GROUP.")
  meta2 <- meta2[meta2$group_original %in% keep_groups, , drop = FALSE]
  counts_combined <- counts_combined[, rownames(meta2), drop = FALSE]

  safe <- make_safe_group_labels(meta2$group_original)
  meta2$group <- safe$safe

  map_path <- file.path(dataset_out, paste0(dataset_tag, "_group_label_map.tsv"))
  write.table(safe$map, file = map_path, sep = "\t", quote = FALSE, row.names = FALSE)

  if (!GATE_COL %in% colnames(meta2)) meta2[[GATE_COL]] <- "all_cells"

  if (FAST_MODE) {
    crumb("DOWNSAMPLE_COUNTS_START")
    mem_stat("before_downsample_counts")
    ds <- downsample_cells_per_group_dynamic(
      expr_mat = counts_combined,
      meta_df = meta2,
      group_col = "group",
      hard_max = FAST_MAX_CELLS_PER_GROUP,
      target_total = FAST_TARGET_TOTAL_CELLS,
      seed = SEED
    )
    counts_combined <- ds$expr
    meta2 <- ds$meta
    crumb("DOWNSAMPLE_COUNTS_DONE")
    log_msg("Downsample max_per_group=", ds$max_per_group, " n_groups=", ds$n_groups, " cells=", ncol(counts_combined))
    mem_stat("after_downsample_counts")
  }

  crumb("NORM_START")
  data.input <- make_log_norm_from_counts(counts_combined, scale_factor = 1e4)
  crumb("NORM_DONE")
  mem_stat("after_norm")

  rn <- rownames(data.input)
  sample_n <- min(200, length(rn))
  is_ensg <- mean(grepl("^ENSG", rn[seq_len(sample_n)])) > 0.5

  if (is_ensg) {
    crumb("MAP_ENSG_START")
    ok1 <- ensure_bioc_package("AnnotationDbi")
    ok2 <- ensure_bioc_package("org.Hs.eg.db")
    if (!(ok1 && ok2)) stop("Missing org.Hs.eg.db / AnnotationDbi and install failed or disabled.")

    rn_clean <- sub("\\..*$", "", rn)
    sym <- suppressWarnings(
      AnnotationDbi::mapIds(
        org.Hs.eg.db::org.Hs.eg.db,
        keys = rn_clean,
        column = "SYMBOL",
        keytype = "ENSEMBL",
        multiVals = "first"
      )
    )
    keep <- !is.na(sym) & sym != ""
    data.input <- data.input[keep, , drop = FALSE]
    rownames(data.input) <- sym[keep]
    data.input <- dedup_gene_symbols_by_rowsum(data.input)
    crumb("MAP_ENSG_DONE")
  } else {
    data.input <- dedup_gene_symbols_by_rowsum(data.input)
  }

  # IMPORTANT: keep Aim1 markers / perturb genes even if not in CellChat universe
  # Normalize gene symbols in rownames so HLA-E matches HLAE, etc.
rownames(data.input) <- vapply(rownames(data.input), normalize_gene_symbol, character(1))
data.input <- dedup_gene_symbols_by_rowsum(data.input)

rr <- restrict_to_cellchat_universe(data.input, CELLCHAT_UNIVERSE, extra_keep = keep_genes)
  data.input <- rr$expr
  log_msg("CellChat universe restrict: kept=", rr$kept, " / total=", rr$total, " (kept_extra=", rr$kept_extra, ")")

  if (!identical(colnames(data.input), rownames(meta2))) stop("Final alignment failure after prep.")
  crumb("PREP_DONE")
  list(expr = data.input, meta = meta2)
}

# ============================================================
# RUN CELLCHAT (prep LR table) + ALWAYS compute PAR fallback
# ============================================================
run_cellchat_or_fallback_PAR <- function(expr_mat, meta_df, group.by = "group", out_prefix = "baseline", out_dir = ".",
                                        perturb_genes = character(0), perturb_action = "none", perturb_scale = 0) {

  if (is.null(colnames(expr_mat))) stop("expr_mat colnames are NULL.")
  if (!identical(colnames(expr_mat), rownames(meta_df))) stop("Alignment failure: colnames(expr_mat) must equal rownames(meta_df).")
  if (!(group.by %in% colnames(meta_df))) stop("meta_df missing group.by column: ", group.by)
  if (length(unique(meta_df[[group.by]])) < 2) stop("Too few groups for analysis.")

  diag_dir <- file.path(out_dir, paste0("D_", stamp_short(), "_", sprintf("%04d", sample.int(9999, 1))))
  dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)

  gs <- sort(table(meta_df[[group.by]]), decreasing = TRUE)
  write.table(gs, file = file.path(diag_dir, "group_sizes.tsv"), sep = "\t", quote = FALSE, col.names = NA)

  log_msg("Computing CellChat prep: ", out_prefix)

  cellchat <- with_muffled_seurat_slot_warning(
    createCellChat(object = expr_mat, meta = meta_df, group.by = group.by)
  )
  cellchat@DB <- CellChatDB.human

  log_msg("subsetData...")
  cellchat <- tryCatch(
    {
      fmls <- names(formals(CellChat::subsetData))
      if ("do.normalize" %in% fmls) {
        with_muffled_seurat_slot_warning(CellChat::subsetData(cellchat, do.normalize = FALSE))
      } else {
        with_muffled_seurat_slot_warning(CellChat::subsetData(cellchat))
      }
    },
    error = function(e) {
      log_msg("subsetData failed: ", conditionMessage(e))
      with_muffled_seurat_slot_warning(CellChat::subsetData(cellchat))
    }
  )

  if (is.null(cellchat@data.signaling) || nrow(cellchat@data.signaling) == 0) {
    stop("CellChat data.signaling is empty after subsetData().")
  }

  log_msg("identifyOverExpressedGenes...")
  cellchat <- with_muffled_seurat_slot_warning(identifyOverExpressedGenes(cellchat))

  log_msg("identifyOverExpressedInteractions...")
  cellchat <- with_muffled_seurat_slot_warning(identifyOverExpressedInteractions(cellchat))

  lr_tbl <- NULL
  if (!is.null(cellchat@LR)) {
    if (!is.null(cellchat@LR$LRsig) && nrow(cellchat@LR$LRsig) > 0) lr_tbl <- cellchat@LR$LRsig
    if (is.null(lr_tbl) && !is.null(cellchat@LR$LR) && nrow(cellchat@LR$LR) > 0) lr_tbl <- cellchat@LR$LR
  }
  if (is.null(lr_tbl) || nrow(lr_tbl) == 0) {
    if (SAVE_FAILURE_RDS) saveRDS(cellchat, file = file.path(diag_dir, paste0(out_prefix, "_cellchat_NO_LR.rds")))
    log_msg("No LR pairs available. Cannot compute LRscore/PAR.")
    return(invisible(NULL))
  }
  write.table(lr_tbl, file = file.path(diag_dir, "LRsig_or_LR.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  # Report perturb gene presence in the prepared matrix
  if (length(perturb_genes) && perturb_action != "none") {
    pg <- unique(vapply(perturb_genes, normalize_gene_symbol, character(1)))
    found <- pg[pg %in% rownames(expr_mat)]
    missing <- setdiff(pg, found)
    log_msg("PERTURB check (post-prep) found: ", paste(found, collapse = ","))
    if (length(missing)) log_msg("PERTURB check (post-prep) missing: ", paste(missing, collapse = ","))
    writeLines(found, con = file.path(diag_dir, "PERTURB_found.txt"))
    writeLines(missing, con = file.path(diag_dir, "PERTURB_missing.txt"))
  }

    # Optional computeCommunProb attempt (non-blocking)
ok_cellchat <- FALSE
if (USE_PROB_SUBPROCESS) {
  log_msg("computeCommunProb...")

  prob_in  <- file.path(diag_dir, paste0(out_prefix, "_BEFORE_computeCommunProb.rds"))
  prob_out <- file.path(diag_dir, paste0(out_prefix, "_AFTER_computeCommunProb.rds"))
  prob_log <- file.path(diag_dir, "PROBSUB.log")

  prob_stdout <- file.path(diag_dir, "PROBSUB.stdout.txt")
  prob_stderr <- file.path(diag_dir, "PROBSUB.stderr.txt")

  saveRDS(list(cellchat = cellchat, out_prefix = out_prefix, when = timestamp()), file = prob_in)
  writeLines(paste0("[", timestamp(), "] PROBSUB parent pre-touch"), con = prob_log)

  cmd <- file.path(R.home("bin"), "Rscript.exe")

  script_child <- normalizePath(SCRIPT_PATH, winslash = "/", mustWork = TRUE)
  prob_in_q    <- normalizePath(prob_in,  winslash = "/", mustWork = TRUE)
  prob_out_q   <- normalizePath(prob_out, winslash = "/", mustWork = FALSE)
  prob_log_q   <- normalizePath(prob_log, winslash = "/", mustWork = FALSE)

  args_call <- c(
    "--vanilla",
    shQuote(script_child),
    "--mode", "probsub",
    "--prob-in",  shQuote(prob_in_q),
    "--prob-out", shQuote(prob_out_q),
    "--log",      shQuote(prob_log_q)
  )

  log_msg("  spawning subprocess for computeCommunProb: ", cmd)
  log_msg("  probsub args: ", paste(args_call, collapse = " "))

  exit_status <- suppressWarnings(system2(cmd, args = args_call, stdout = prob_stdout, stderr = prob_stderr))
  if (is.null(exit_status)) exit_status <- 0
  log_msg("  probsub exit status: ", exit_status)
  log_msg("  probsub stdout: ", prob_stdout)
  log_msg("  probsub stderr: ", prob_stderr)

  if (exit_status == 0 && file.exists(prob_out)) {
    cellchat <- readRDS(prob_out)
    ok_cellchat <- TRUE
    log_msg("  subprocess computeCommunProb succeeded")
  } else {
    ok_cellchat <- FALSE
    log_msg("  subprocess computeCommunProb failed or produced no output.")
    log_msg("  check: ", prob_log)
  }
}

  if (!ok_cellchat) log_msg("computeCommunProb failed or crashed (PAR will still be computed).")

  # ALWAYS compute LRscore fallback PAR
  if (ENABLE_LRSCORE_FALLBACK) {
    log_msg("FALLBACK: computing LRscore network for PAR (CellChat-free).")

    base_net <- lrscore_network(expr_mat, meta_df, group.by, lr_tbl)

    pert <- apply_perturbation(expr_mat, perturb_genes, perturb_action, perturb_scale)
    expr_pert <- pert$expr
    pert_net <- lrscore_network(expr_pert, meta_df, group.by, lr_tbl)

    par <- compute_PAR_from_networks(base_net$weight, pert_net$weight, meta_df, group.by, GATE_COL)

    write.table(base_net$weight, file = file.path(out_dir, paste0(out_prefix, "_LRscore_base_net_weight.tsv")),
                sep = "\t", quote = FALSE, col.names = NA)
    write.table(pert_net$weight, file = file.path(out_dir, paste0(out_prefix, "_LRscore_pert_net_weight.tsv")),
                sep = "\t", quote = FALSE, col.names = NA)

    par_path <- file.path(out_dir, paste0(out_prefix, "_PAR.tsv"))
    par_df <- data.frame(
      out_prefix = out_prefix,
      perturb_action = perturb_action,
      perturb_scale = perturb_scale,
      perturb_genes = paste(perturb_genes, collapse = ","),
      perturb_found = paste(pert$found, collapse = ","),
      perturb_missing = paste(pert$missing, collapse = ","),
      base_total = par$base_total,
      pert_total = par$pert_total,
      PAR_total = par$PAR_total,
      stringsAsFactors = FALSE
    )
    write.table(par_df, file = par_path, sep = "\t", quote = FALSE, row.names = FALSE)
    log_msg("PAR saved: ", par_path)

    if (!is.null(par$compartment_base)) {
      write.table(par$compartment_base, file = file.path(out_dir, paste0(out_prefix, "_PAR_compartment_base.tsv")),
                  sep = "\t", quote = FALSE, col.names = NA)
      write.table(par$compartment_pert, file = file.path(out_dir, paste0(out_prefix, "_PAR_compartment_pert.tsv")),
                  sep = "\t", quote = FALSE, col.names = NA)
    }

    edge_df <- data.frame(
      LR = names(base_net$edge_total),
      base_edge_total = as.numeric(base_net$edge_total),
      pert_edge_total = as.numeric(pert_net$edge_total),
      delta = as.numeric(base_net$edge_total) - as.numeric(pert_net$edge_total),
      stringsAsFactors = FALSE
    )
    edge_df <- edge_df[order(abs(edge_df$delta), decreasing = TRUE), , drop = FALSE]
    write.table(edge_df, file = file.path(out_dir, paste0(out_prefix, "_PAR_detail_edges.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)

    log_msg("LRscore network + PAR detail saved: ", out_prefix, " (", length(base_net$edge_total), " LR pairs used)")
  }

  invisible(list(cellchat_ok = ok_cellchat))
}

# ============================================================
# PROBSUB MODE
# ============================================================
if (MODE == "probsub") {
  if (is.na(PROB_SUB_IN) || is.na(PROB_SUB_OUT)) {
    log_msg("PROBSUB missing --prob-in/--prob-out")
    close_logs_and_quit(5L)
  }

  log_msg("PROBSUB loading: ", PROB_SUB_IN)

  obj <- readRDS(PROB_SUB_IN)
  cellchat <- obj$cellchat

  log_msg("PROBSUB computeCommunProb starting")
  ok <- TRUE
  err_txt <- NULL

  cellchat2 <- tryCatch(
    with_muffled_seurat_slot_warning(
      safe_call(CellChat::computeCommunProb, cellchat, list(raw.use = FALSE, population.size = FALSE))
    ),
    error = function(e) {
      ok <<- FALSE
      err_txt <<- conditionMessage(e)
      NULL
    }
  )

  if (!ok || is.null(cellchat2)) {
    log_msg("PROBSUB computeCommunProb ERROR: ", as.character(err_txt))
    tb <- capture.output(traceback(max.lines = 50))
    if (length(tb)) {
      log_msg("PROBSUB traceback:")
      for (ln in tb) log_msg("  ", ln)
    }
    close_logs_and_quit(5L)
  }

  cellchat <- cellchat2
  log_msg("PROBSUB computeCommunProb finished")

  saveRDS(cellchat, file = PROB_SUB_OUT)
  log_msg("PROBSUB saved: ", PROB_SUB_OUT)

  close_logs_and_quit(0L)
}

# ============================================================
# SMOKE MODE
# ============================================================
if (MODE == "smoke") {
  if (is.na(ONLY_PATH)) stop("--mode smoke requires --file (file OR directory).")

  # If user gave a directory, pick the first discovered input in that directory
  if (dir.exists(ONLY_PATH)) {
    log_msg("SMOKE: --file points to a directory. Discovering inputs within it...")
    tmp <- discover_inputs(c(ONLY_PATH))
    if (!nrow(tmp)) stop("No candidate inputs found in directory: ", ONLY_PATH)
    pick <- tmp[1, ]
    log_msg("SMOKE: picked first candidate: kind=", pick$kind, " path=", pick$path, if (pick$kind=="zip") paste0(" :: ", pick$inner) else "")
  } else {
    # Treat as direct file
    pick <- data.frame(kind="direct", path=ONLY_PATH, inner="", ext=file_ext2(ONLY_PATH), stringsAsFactors=FALSE)
  }

  crumb("SMOKE_START")

  dataset_tag <- sub("\\.[^.]+$", "", basename(pick$path))
  dataset_out <- file.path(OUT_ROOT, paste0("SMOKE_", gsub("[^A-Za-z0-9_]+", "_", dataset_tag)))
  dir.create(dataset_out, recursive = TRUE, showWarnings = FALSE)

  x <- read_object_any(pick$path, kind = pick$kind, inner = pick$inner)

  keep_genes <- unique(c(AIM1_MARKERS, PERTURB_GENES))
  pre <- prep_for_cellchat(x, dataset_tag, dataset_out, keep_genes = keep_genes)
  if (is.null(pre)) close_logs_and_quit(0L)

  run_cellchat_or_fallback_PAR(
    pre$expr, pre$meta,
    group.by = "group",
    out_prefix = paste0(dataset_tag, "_smoke"),
    out_dir = dataset_out,
    perturb_genes = PERTURB_GENES,
    perturb_action = PERTURB_ACTION,
    perturb_scale = PERTURB_SCALE
  )

  crumb("SMOKE_DONE")
  close_logs_and_quit(0L)
}

# ============================================================
# RUN MODE (batch): scan SDY dirs, run Aim1 perturb sweep
# ============================================================
crumb("RUN_MODE_START")

set.seed(SEED)
log_msg("Seed: ", SEED)
log_msg("R version: ", R.version.string)
log_msg("CellChat: ", as.character(packageVersion("CellChat")))
log_msg("Seurat: ", as.character(packageVersion("Seurat")))
log_msg("CellChat universe size: ", length(CELLCHAT_UNIVERSE))

# Build input list from scan dirs (folder paths)
inputs <- discover_inputs(SCAN_DIRS)

# If user provided --file and it is a file, run that single file
if (!is.na(ONLY_PATH) && file.exists(ONLY_PATH) && !dir.exists(ONLY_PATH)) {
  inputs <- data.frame(kind="direct", path=ONLY_PATH, inner="", ext=file_ext2(ONLY_PATH), stringsAsFactors=FALSE)
}

if (!nrow(inputs)) stop("No input candidates found. Your SDY folders may only contain zip archives without h5ad/rds inside, or the internal files are not of the expected types.")

log_msg("Inputs queued: ", nrow(inputs))
for (i in seq_len(min(nrow(inputs), 50))) {
  if (inputs$kind[i] == "direct") {
    log_msg("  [direct] ", inputs$path[i])
  } else {
    log_msg("  [zip] ", inputs$path[i], " :: ", inputs$inner[i])
  }
}
if (nrow(inputs) > 50) log_msg("  ... (", nrow(inputs) - 50, " more)")

# In batch mode, default sweep genes to Aim1 markers unless user specified something else
sweep_genes <- if (length(PERTURB_GENES)) PERTURB_GENES else AIM1_MARKERS
action_use <- if (PERTURB_ACTION == "none") "down" else PERTURB_ACTION
scale_use  <- PERTURB_SCALE

keep_genes <- unique(c(AIM1_MARKERS, sweep_genes))

for (ii in seq_len(nrow(inputs))) {
  pick <- inputs[ii, ]

  dataset_tag <- paste0("input", sprintf("%04d", ii), "_", sub("\\.[^.]+$", "", basename(pick$path)))
  dataset_out <- file.path(OUT_ROOT, gsub("[^A-Za-z0-9_]+", "_", dataset_tag))
  dir.create(dataset_out, recursive = TRUE, showWarnings = FALSE)

  log_msg("------------------------------------------------------------")
  log_msg("Dataset: ", dataset_tag)
  if (pick$kind == "direct") {
    log_msg("Loading: ", pick$path)
  } else {
    log_msg("Loading: ", pick$path, " :: ", pick$inner)
  }

  x <- read_object_any(pick$path, kind = pick$kind, inner = pick$inner)
  if (ncol(x) < MIN_CELLS_TO_RUN) {
    log_msg("SKIP: too few cells.")
    next
  }

  pre <- tryCatch(
    prep_for_cellchat(x, dataset_tag, dataset_out, keep_genes = keep_genes),
    error = function(e) {
      log_msg("PREP FAILED: ", conditionMessage(e))
      if (SAVE_FAILURE_RDS) saveRDS(list(error = conditionMessage(e), when = timestamp(), input = pick),
                                    file = file.path(dataset_out, paste0(dataset_tag, "_PREP_FATAL_ERROR.rds")))
      NULL
    }
  )
  if (is.null(pre)) next

  # Baseline
  run_cellchat_or_fallback_PAR(
    pre$expr, pre$meta, group.by = "group",
    out_prefix = paste0(dataset_tag, "_baseline"),
    out_dir = dataset_out,
    perturb_genes = character(0),
    perturb_action = "none",
    perturb_scale = 0
  )

  # Individual sweeps
  for (g in sweep_genes) {
    pref <- paste0(dataset_tag, "_", action_use, "_", g)
    run_cellchat_or_fallback_PAR(
      pre$expr, pre$meta, group.by = "group",
      out_prefix = pref,
      out_dir = dataset_out,
      perturb_genes = g,
      perturb_action = action_use,
      perturb_scale = scale_use
    )
  }

  # Combined panel
  pref2 <- paste0(dataset_tag, "_", action_use, "_AIM1_PANEL")
  run_cellchat_or_fallback_PAR(
    pre$expr, pre$meta, group.by = "group",
    out_prefix = pref2,
    out_dir = dataset_out,
    perturb_genes = sweep_genes,
    perturb_action = action_use,
    perturb_scale = scale_use
  )

  log_msg("Completed dataset: ", dataset_tag)
}

crumb("RUN_MODE_DONE")
log_msg("All done. Output folder: ", OUT_ROOT)

close_logs_and_quit(0L)
