# run_par_from_prepped_cellchat_v1.R
# End-to-end: BASELINE vs AFTER_<PAIR> from a *prepped* CellChat object (CellChat or list(cellchat=CellChat)),
# then export edges -> standardize -> activity -> PAR, with fail-fast provenance checks.
#
# Optional Aim 2 perturbation args:
#   <target_gene> <substitute_gene> <sender_group> <mode:add|replace> <target_quantile>
#
# Usage:
#   Rscript run_par_from_prepped_cellchat_v1.R <prepped_rds> <dataset_id> <pair_id> <out_dir>
#   Rscript run_par_from_prepped_cellchat_v1.R <prepped_rds> <dataset_id> <pair_id> <out_dir> <target_gene> <substitute_gene> <sender_group> <mode> <target_quantile>

options(stringsAsFactors = FALSE)

# ----------------------------
# Args
# ----------------------------
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(4, 9))) {
  stop(paste(
    "Usage:",
    "Rscript run_par_from_prepped_cellchat_v1.R",
    "<prepped_cellchat_list_rds> <dataset_id> <pair_id> <out_dir>",
    "[target_gene substitute_gene sender_group mode target_quantile]"
  ))
}

in_rds     <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
dataset_id <- args[[2]]
pair_id    <- args[[3]]
out_dir    <- normalizePath(args[[4]], winslash = "/", mustWork = FALSE)

target_gene     <- NA_character_
substitute_gene <- NA_character_
sender_group    <- NA_character_
perturb_mode    <- "add"
target_quantile <- 0.90

if (length(args) == 9) {
  target_gene     <- args[[5]]
  substitute_gene <- args[[6]]
  sender_group    <- args[[7]]
  perturb_mode    <- tolower(args[[8]])
  target_quantile <- suppressWarnings(as.numeric(args[[9]]))
}

if (is.na(target_quantile) || target_quantile <= 0 || target_quantile > 1) {
  target_quantile <- 0.90
}
if (!(perturb_mode %in% c("add", "replace"))) {
  stop("perturb_mode must be 'add' or 'replace'")
}

do_perturb <- length(args) == 9

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Dependencies
# ----------------------------
suppressPackageStartupMessages({
  library(CellChat)
  library(digest)
  library(Matrix)
})

# ----------------------------
# Helpers
# ----------------------------
safe_dim <- function(x) {
  d <- tryCatch(dim(x), error = function(e) NULL)
  if (is.null(d) || length(d) == 0) return("NULL")
  paste(d, collapse = " x ")
}

sha256 <- function(path) {
  digest::digest(file = path, algo = "sha256")
}

get_script_path <- function() {
  cmd <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", cmd, value = TRUE)
  if (length(hit) == 0) return(NA_character_)
  f <- sub("^--file=", "", hit[1])
  normalizePath(f, winslash = "/", mustWork = FALSE)
}

get_rscript_bin <- function() {
  env <- Sys.getenv("RSCRIPT_BIN", unset = "")
  if (nzchar(env)) return(env)
  p <- Sys.which("Rscript")
  if (nzchar(p)) return(p)
  "Rscript"
}

run_cmd <- function(bin, argv, log_path, label = "CMD") {
  out <- tryCatch(
    system2(bin, argv, stdout = TRUE, stderr = TRUE),
    error = function(e) {
      writeLines(c(
        paste0(label, " ERROR: ", conditionMessage(e)),
        paste0("BIN: ", bin),
        paste0("ARGV: ", paste(argv, collapse = " "))
      ), con = log_path)
      stop(label, " failed: ", conditionMessage(e))
    }
  )

  st <- attr(out, "status")
  if (is.null(st)) st <- 0L

  writeLines(c(
    paste0(label, " STATUS: ", st),
    paste0("BIN: ", bin),
    paste0("ARGV: ", paste(argv, collapse = " ")),
    "---- OUTPUT ----",
    out
  ), con = log_path)

  if (!identical(as.integer(st), 0L)) {
    stop(label, " returned non-zero exit status: ", st, "\nSee log: ", log_path)
  }
  invisible(out)
}

is_simple_token <- function(x) {
  x <- as.character(x)
  ok <- !is.na(x) & nzchar(x)
  ok <- ok &
    !grepl(" ", x, fixed = TRUE) &
    !grepl("complex", x, ignore.case = TRUE) &
    !grepl("_", x, fixed = TRUE) &
    !grepl("\\+", x) &
    !grepl("/", x, fixed = TRUE)
  ok
}

get_nonempty_tokens <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x) & x != "" & x != "NA" & x != "NaN" & x != "none" & x != "None"]
  unique(x)
}

get_complex_subunits <- function(complex_tbl, token) {
  if (is.null(complex_tbl) || is.null(token) || is.na(token) || !nzchar(token)) return(character(0))
  if (!(token %in% rownames(complex_tbl))) return(character(0))
  vals <- unlist(complex_tbl[token, , drop = FALSE], use.names = FALSE)
  get_nonempty_tokens(vals)
}

token_supported <- function(token, genes_present, complex_tbl = NULL) {
  token <- as.character(token)
  if (is.na(token) || !nzchar(token)) return(FALSE)
  if (token %in% genes_present) return(TRUE)
  subs <- get_complex_subunits(complex_tbl, token)
  if (length(subs) == 0) return(FALSE)
  all(subs %in% genes_present)
}

row_supported_by_genes <- function(row_df, genes_present) {
  vals <- get_nonempty_tokens(unlist(row_df, use.names = FALSE))
  if (length(vals) == 0) return(TRUE)
  all(vals %in% genes_present)
}

# ----------------------------
# Matrix helpers
# ----------------------------
ensure_gene_row <- function(mat, gene) {
  if (gene %in% rownames(mat)) return(mat)
  zero_row <- Matrix::Matrix(0, nrow = 1, ncol = ncol(mat), sparse = TRUE)
  rownames(zero_row) <- gene
  colnames(zero_row) <- colnames(mat)
  out <- rbind(mat, zero_row)
  as(out, "dgCMatrix")
}

set_sparse_values <- function(mat, gene, cols, values) {
  stopifnot(length(cols) == length(values))
  if (!(gene %in% rownames(mat))) {
    mat <- ensure_gene_row(mat, gene)
  }
  ridx <- match(gene, rownames(mat))
  out <- as.matrix(mat[ridx, , drop = FALSE])
  out[1, cols] <- values
  mat[ridx, ] <- Matrix(out, sparse = TRUE)
  as(mat, "dgCMatrix")
}

get_gene_values <- function(mat, gene, cols = NULL) {
  if (!(gene %in% rownames(mat))) return(numeric(0))
  ridx <- match(gene, rownames(mat))
  v <- as.numeric(mat[ridx, ])
  if (!is.null(cols)) v <- v[cols]
  v
}

choose_target_value <- function(mat, gene, sender_cols, q = 0.90) {
  vals_sender <- get_gene_values(mat, gene, sender_cols)
  vals_sender <- vals_sender[is.finite(vals_sender)]
  vals_sender_nz <- vals_sender[vals_sender > 0]

  if (length(vals_sender_nz) > 0) {
    return(as.numeric(stats::quantile(vals_sender_nz, probs = q, names = FALSE, type = 7)))
  }

  vals_all <- get_gene_values(mat, gene, NULL)
  vals_all <- vals_all[is.finite(vals_all)]
  vals_all_nz <- vals_all[vals_all > 0]
  if (length(vals_all_nz) > 0) {
    return(as.numeric(stats::quantile(vals_all_nz, probs = q, names = FALSE, type = 7)))
  }

  1
}

# ----------------------------
# Aim 2 perturbation
# ----------------------------
apply_aim2_substitution <- function(cc_in, target_gene, substitute_gene, sender_group, mode = "add", q = 0.90) {
  if (!inherits(cc_in, "CellChat")) stop("apply_aim2_substitution: input is not CellChat")
  cc <- cc_in

  if (is.null(cc@idents) || length(cc@idents) == 0) {
    stop("apply_aim2_substitution: cc@idents is empty")
  }

  sender_cols <- which(as.character(cc@idents) == sender_group)
  if (length(sender_cols) == 0) {
    stop("apply_aim2_substitution: sender_group not found in idents: ", sender_group)
  }

  expr <- cc@data
  if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")

  expr <- ensure_gene_row(expr, substitute_gene)
  if (!is.na(target_gene) && nzchar(target_gene)) {
    expr <- ensure_gene_row(expr, target_gene)
  }

  target_value <- choose_target_value(expr, substitute_gene, sender_cols, q = q)
  current_sub <- get_gene_values(expr, substitute_gene, sender_cols)

  if (mode == "add") {
    new_sub <- pmax(current_sub, target_value)
  } else if (mode == "replace") {
    if (!is.na(target_gene) && nzchar(target_gene) && target_gene %in% rownames(expr)) {
      zero_vals <- rep(0, length(sender_cols))
      expr <- set_sparse_values(expr, target_gene, sender_cols, zero_vals)
    }
    new_sub <- rep(target_value, length(sender_cols))
  } else {
    stop("apply_aim2_substitution: unsupported mode: ", mode)
  }

  expr <- set_sparse_values(expr, substitute_gene, sender_cols, new_sub)

  cc@data <- expr

  # Important: keep data.signaling as the same matrix family CellChat expects.
  # This clears it so subsetData() can rebuild it later.
  cc@data.signaling <- cc@data[0, , drop = FALSE]

  list(
    cc = cc,
    sender_group = sender_group,
    sender_n = length(sender_cols),
    target_gene = target_gene,
    substitute_gene = substitute_gene,
    mode = mode,
    target_quantile = q,
    target_value = target_value
  )
}

# ----------------------------
# SIMPLELR filter on existing LR slots
# ----------------------------
apply_simplelr_filter <- function(cc_in) {
  if (!inherits(cc_in, "CellChat")) stop("apply_simplelr_filter: input is not CellChat")

  cc <- cc_in

  if (is.null(cc@data.signaling) || nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) {
    stop("apply_simplelr_filter: cc@data.signaling is empty before filtering")
  }

  lr <- NULL
  lr_source <- "NONE"
  if (!is.null(cc@LR)) {
    if (!is.null(cc@LR$LRsig) && nrow(cc@LR$LRsig) > 0) {
      lr <- cc@LR$LRsig
      lr_source <- "LRsig"
    }
    if (is.null(lr) && !is.null(cc@LR$LR) && nrow(cc@LR$LR) > 0) {
      lr <- cc@LR$LR
      lr_source <- "LR"
    }
  }
  if (is.null(lr) || nrow(lr) == 0) stop("apply_simplelr_filter: LR table is empty in cc@LR")
  if (!all(c("ligand", "receptor") %in% colnames(lr))) stop("apply_simplelr_filter: LR table missing ligand/receptor columns")

  sig_genes <- rownames(cc@data.signaling)
  if (is.null(sig_genes) || length(sig_genes) == 0) stop("apply_simplelr_filter: no rownames in cc@data.signaling")

  complex_tokens <- character(0)
  if (!is.null(cc@DB$complex) && nrow(cc@DB$complex) > 0) {
    complex_tokens <- rownames(cc@DB$complex)
  }

  cofactor_tokens <- character(0)
  if (!is.null(cc@DB$cofactor) && nrow(cc@DB$cofactor) > 0) {
    cofactor_tokens <- rownames(cc@DB$cofactor)
  }

  lig <- as.character(lr$ligand)
  rec <- as.character(lr$receptor)

  simple_keep  <- is_simple_token(lig) & is_simple_token(rec)
  present_keep <- lig %in% sig_genes & rec %in% sig_genes
  noncomplex_keep <- !(lig %in% complex_tokens) & !(rec %in% complex_tokens) &
                     !(lig %in% cofactor_tokens) & !(rec %in% cofactor_tokens)

  keep <- simple_keep & present_keep & noncomplex_keep

  lr2 <- lr[keep, , drop = FALSE]
  if (nrow(lr2) == 0) stop("apply_simplelr_filter: 0 LR rows remain after SIMPLELR filtering")

  if (!is.null(cc@LR$LRsig) && nrow(cc@LR$LRsig) > 0) cc@LR$LRsig <- lr2
  if (!is.null(cc@LR$LR)    && nrow(cc@LR$LR)    > 0) cc@LR$LR    <- lr2

  genes.use <- unique(c(as.character(lr2$ligand), as.character(lr2$receptor)))
  genes.use <- intersect(genes.use, sig_genes)
  if (length(genes.use) == 0) stop("apply_simplelr_filter: genes.use empty after filtering")

  cc@data.signaling <- cc@data.signaling[genes.use, , drop = FALSE]
  if (nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) stop("apply_simplelr_filter: data.signaling became empty")

  list(
    cc = cc,
    lr_source = lr_source,
    lr_rows_before = nrow(lr),
    lr_rows_after  = nrow(lr2),
    genes_kept = length(genes.use)
  )
}

# ----------------------------
# DB/LR pruning
# ----------------------------
prune_cellchat_db_to_supported <- function(cc) {
  if (!inherits(cc, "CellChat")) stop("prune_cellchat_db_to_supported: input is not CellChat")
  if (is.null(cc@DB) || length(cc@DB) == 0) stop("prune_cellchat_db_to_supported: cc@DB is missing")
  if (is.null(cc@data.signaling) || nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) {
    stop("prune_cellchat_db_to_supported: cc@data.signaling is empty")
  }

  genes_present <- rownames(cc@data.signaling)
  db <- cc@DB

  if (is.null(db$interaction) || nrow(db$interaction) == 0) {
    stop("prune_cellchat_db_to_supported: DB interaction table is empty")
  }
  if (!all(c("ligand", "receptor") %in% colnames(db$interaction))) {
    stop("prune_cellchat_db_to_supported: DB interaction table missing ligand/receptor columns")
  }

  complex_tbl <- NULL
  if (!is.null(db$complex) && nrow(db$complex) > 0) {
    complex_tbl <- db$complex
  }

  inter <- db$interaction

  keep_inter <- vapply(
    seq_len(nrow(inter)),
    function(i) {
      token_supported(inter$ligand[i], genes_present, complex_tbl) &&
        token_supported(inter$receptor[i], genes_present, complex_tbl)
    },
    logical(1)
  )

  inter2 <- inter[keep_inter, , drop = FALSE]
  if (nrow(inter2) == 0) {
    stop("prune_cellchat_db_to_supported: 0 supported interactions remain after pruning")
  }

  if (!is.null(complex_tbl) && nrow(complex_tbl) > 0) {
    used_tokens <- unique(c(as.character(inter2$ligand), as.character(inter2$receptor)))
    used_complexes <- intersect(used_tokens, rownames(complex_tbl))
    complex2 <- complex_tbl[used_complexes, , drop = FALSE]

    if (nrow(complex2) > 0) {
      keep_complex <- vapply(
        seq_len(nrow(complex2)),
        function(i) row_supported_by_genes(complex2[i, , drop = FALSE], genes_present),
        logical(1)
      )
      complex2 <- complex2[keep_complex, , drop = FALSE]
    }

    db$complex <- complex2
  }

  if (!is.null(db$cofactor) && nrow(db$cofactor) > 0) {
    cof <- db$cofactor
    keep_cof <- vapply(
      seq_len(nrow(cof)),
      function(i) row_supported_by_genes(cof[i, , drop = FALSE], genes_present),
      logical(1)
    )
    db$cofactor <- cof[keep_cof, , drop = FALSE]
  }

  complex_tbl2 <- NULL
  if (!is.null(db$complex) && nrow(db$complex) > 0) {
    complex_tbl2 <- db$complex
  }

  keep_inter2 <- vapply(
    seq_len(nrow(inter2)),
    function(i) {
      token_supported(inter2$ligand[i], genes_present, complex_tbl2) &&
        token_supported(inter2$receptor[i], genes_present, complex_tbl2)
    },
    logical(1)
  )
  inter2 <- inter2[keep_inter2, , drop = FALSE]

  if (nrow(inter2) == 0) {
    stop("prune_cellchat_db_to_supported: 0 supported interactions remain after complex/cofactor pruning")
  }

  db$interaction <- inter2
  cc@DB <- db

  if (!is.null(cc@LR)) {
    for (nm in c("LRsig", "LR")) {
      if (!is.null(cc@LR[[nm]]) && nrow(cc@LR[[nm]]) > 0 &&
          all(c("ligand", "receptor") %in% colnames(cc@LR[[nm]]))) {
        lr <- cc@LR[[nm]]
        keep_lr <- vapply(
          seq_len(nrow(lr)),
          function(i) {
            token_supported(lr$ligand[i], genes_present, complex_tbl2) &&
              token_supported(lr$receptor[i], genes_present, complex_tbl2)
          },
          logical(1)
        )
        cc@LR[[nm]] <- lr[keep_lr, , drop = FALSE]
      }
    }
  }

  cc <- subsetData(cc)

  list(
    cc = cc,
    interaction_rows_after = nrow(cc@DB$interaction),
    complex_rows_after = if (!is.null(cc@DB$complex)) nrow(cc@DB$complex) else 0L,
    cofactor_rows_after = if (!is.null(cc@DB$cofactor)) nrow(cc@DB$cofactor) else 0L,
    signaling_dims_after = safe_dim(cc@data.signaling)
  )
}

prune_cellchat_to_simple_supported <- function(cc) {
  if (!inherits(cc, "CellChat")) stop("prune_cellchat_to_simple_supported: input is not CellChat")

  if (is.null(cc@DB) || length(cc@DB) == 0) {
    cc@DB <- CellChatDB.human
  }

  if (is.null(cc@data.signaling) || nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) {
    cc <- subsetData(cc)
  }

  if (is.null(cc@data.signaling) || nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) {
    stop("prune_cellchat_to_simple_supported: data.signaling is empty")
  }

  sig_genes <- rownames(cc@data.signaling)
  db <- cc@DB

  if (is.null(db$interaction) || nrow(db$interaction) == 0) {
    stop("prune_cellchat_to_simple_supported: DB interaction table is empty")
  }
  if (!all(c("ligand", "receptor") %in% colnames(db$interaction))) {
    stop("prune_cellchat_to_simple_supported: DB interaction table missing ligand/receptor columns")
  }

  complex_tokens <- character(0)
  if (!is.null(db$complex) && nrow(db$complex) > 0) {
    complex_tokens <- rownames(db$complex)
  }

  cofactor_tokens <- character(0)
  if (!is.null(db$cofactor) && nrow(db$cofactor) > 0) {
    cofactor_tokens <- rownames(db$cofactor)
  }

  inter <- db$interaction
  lig <- as.character(inter$ligand)
  rec <- as.character(inter$receptor)

  lig_simple <- is_simple_token(lig) &
    lig %in% sig_genes &
    !(lig %in% complex_tokens) &
    !(lig %in% cofactor_tokens)

  rec_simple <- is_simple_token(rec) &
    rec %in% sig_genes &
    !(rec %in% complex_tokens) &
    !(rec %in% cofactor_tokens)

  keep <- lig_simple & rec_simple

  inter2 <- inter[keep, , drop = FALSE]
  if (nrow(inter2) == 0) {
    stop("prune_cellchat_to_simple_supported: 0 SIMPLELR interactions remain")
  }

  if (!is.null(db$complex))  db$complex  <- db$complex[0, , drop = FALSE]
  if (!is.null(db$cofactor)) db$cofactor <- db$cofactor[0, , drop = FALSE]

  db$interaction <- inter2
  cc@DB <- db

  if (!is.null(cc@LR)) {
    if (!is.null(cc@LR$LRsig)) cc@LR$LRsig <- inter2
    if (!is.null(cc@LR$LR))    cc@LR$LR    <- inter2
  }

  genes_use <- unique(c(as.character(inter2$ligand), as.character(inter2$receptor)))
  genes_use <- intersect(genes_use, sig_genes)
  if (length(genes_use) == 0) {
    stop("prune_cellchat_to_simple_supported: genes_use empty after SIMPLELR pruning")
  }

  cc@data.signaling <- cc@data.signaling[genes_use, , drop = FALSE]

  list(
    cc = cc,
    interaction_rows_after = nrow(cc@DB$interaction),
    signaling_dims_after = safe_dim(cc@data.signaling)
  )
}

# ----------------------------
# Full inference
# ----------------------------
run_full_inference <- function(cc, tag = "BASELINE", force_simple = FALSE) {
  if (!inherits(cc, "CellChat")) stop("run_full_inference: not a CellChat object")

  if (is.null(cc@DB) || length(cc@DB) == 0) {
    cc@DB <- CellChatDB.human
  }

  cc@idents <- droplevels(cc@idents)
  if (length(levels(cc@idents)) < 2) stop("run_full_inference: need >=2 groups")

  if (is.null(cc@data.signaling) || nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) {
    cat("\n[", tag, "] data.signaling empty; running subsetData()\n", sep = "")
    cc <- subsetData(cc)
    cat("[", tag, "] data.signaling dims after subsetData: ", safe_dim(cc@data.signaling), "\n", sep = "")

    if (is.null(cc@data.signaling) || nrow(cc@data.signaling) == 0 || ncol(cc@data.signaling) == 0) {
      db_genes <- unique(c(
        as.character(cc@DB$interaction$ligand),
        as.character(cc@DB$interaction$receptor)
      ))
      expr_genes <- rownames(cc@data)
      overlap_n <- sum(expr_genes %in% db_genes)

      stop(
        "run_full_inference: data.signaling is still empty after subsetData(). ",
        "Possible cause: expression gene identifiers do not match CellChat DB symbols. ",
        "Expression genes=", length(expr_genes),
        "; DB genes=", length(db_genes),
        "; overlap=", overlap_n
      )
    }
  }

  if (isTRUE(force_simple)) {
    cat("[", tag, "] forcing SIMPLELR-only supported interactions\n", sep = "")
    pr <- prune_cellchat_to_simple_supported(cc)
    cc <- pr$cc
    cat("[", tag, "] SIMPLELR interaction rows after pruning: ", pr$interaction_rows_after, "\n", sep = "")
    cat("[", tag, "] data.signaling dims after SIMPLELR pruning: ", pr$signaling_dims_after, "\n", sep = "")
  } else {
    cat("[", tag, "] pruning DB/LR to supported interactions\n", sep = "")
    pr <- prune_cellchat_db_to_supported(cc)
    cc <- pr$cc
    cat("[", tag, "] DB interaction rows after pruning: ", pr$interaction_rows_after, "\n", sep = "")
    cat("[", tag, "] DB complex rows after pruning: ", pr$complex_rows_after, "\n", sep = "")
    cat("[", tag, "] DB cofactor rows after pruning: ", pr$cofactor_rows_after, "\n", sep = "")
    cat("[", tag, "] data.signaling dims after pruning: ", pr$signaling_dims_after, "\n", sep = "")
  }

  cat("[", tag, "] refreshing overexpressed genes/interactions after pruning\n", sep = "")

  cc <- tryCatch(
    CellChat::identifyOverExpressedGenes(cc),
    error = function(e) {
      cat("[", tag, "] identifyOverExpressedGenes warning: ", conditionMessage(e), "\n", sep = "")
      cc
    }
  )

  cc <- tryCatch(
    CellChat::identifyOverExpressedInteractions(cc),
    error = function(e) {
      stop("[", tag, "] identifyOverExpressedInteractions failed after pruning: ", conditionMessage(e), sep = "")
    }
  )

  lr_rows <- 0L
  if (!is.null(cc@LR) && !is.null(cc@LR$LRsig)) {
    lr_rows <- nrow(cc@LR$LRsig)
  }
  cat("[", tag, "] LRsig rows after refresh: ", lr_rows, "\n", sep = "")

  if (lr_rows == 0L) {
    stop("[", tag, "] LRsig is empty after refresh; cannot run computeCommunProb()", sep = "")
  }

  cat("\n[", tag, "] computeCommunProb(raw.use=TRUE, population.size=FALSE)\n", sep = "")
  cc2 <- CellChat::computeCommunProb(cc, raw.use = TRUE, population.size = FALSE)

  cat("[", tag, "] computeCommunProbPathway()\n", sep = "")
  cc2 <- CellChat::computeCommunProbPathway(cc2)

  cat("[", tag, "] aggregateNet()\n", sep = "")
  cc2 <- CellChat::aggregateNet(cc2)

  if (is.null(cc2@net$prob)) stop("run_full_inference: net$prob is NULL after inference")
  cat("[", tag, "] net$prob dims: ", safe_dim(cc2@net$prob), "\n", sep = "")
  cc2
}

# ----------------------------
# Locate downstream scripts
# ----------------------------
SCRIPT_PATH <- get_script_path()
aim2_dir <- if (!is.na(SCRIPT_PATH)) {
  base::dirname(SCRIPT_PATH)
} else {
  "L:/ResearchProjects/hlae_biomod/JHU Independent Research/Aim 2"
}
aim2_dir <- normalizePath(aim2_dir, winslash = "/", mustWork = FALSE)

export_script <- file.path(aim2_dir, "export_cellchat_edge_table.R")
std_script    <- file.path(aim2_dir, "standardize_cellchat_edges_for_par_v5.R")
act_script    <- file.path(aim2_dir, "build_activity_input_from_standardized_edges_v2.R")
par_script    <- file.path(aim2_dir, "compute_par_from_activity_table_v2.R")

template_par  <- "L:/ResearchProjects/hlae_biomod/data/par_summary_template.csv"
group_map     <- "L:/ResearchProjects/hlae_biomod/JHU Independent Research/Aim 2/group_context_map_Lung_TSP1_30_tfix.csv"
path_map      <- "L:/ResearchProjects/hlae_biomod/data/pathway_bucket_map_v3.csv"

need_files <- c(export_script, std_script, act_script, par_script, template_par, group_map, path_map)
missing <- need_files[!file.exists(need_files)]
if (length(missing) > 0) {
  stop("Missing required file(s):\n", paste(missing, collapse = "\n"))
}

# ----------------------------
# Outputs
# ----------------------------
baseline_rds <- file.path(out_dir, "BASELINE_computeCommunProb.rds")
after_rds    <- file.path(out_dir, paste0("AFTER_computeCommunProb_", pair_id, ".rds"))

before_raw   <- file.path(out_dir, "before_edges_raw.csv")
after_raw    <- file.path(out_dir, "after_edges_raw.csv")

before_std   <- file.path(out_dir, "before_edges.csv")
after_std    <- file.path(out_dir, "after_edges.csv")
before_audit <- file.path(out_dir, "before_edges_audit.csv")
after_audit  <- file.path(out_dir, "after_edges_audit.csv")

activity_csv <- file.path(out_dir, "activity_input.csv")
par_out      <- file.path(out_dir, "par_summary.csv")

# ----------------------------
# Load prepped object
# ----------------------------
obj <- readRDS(in_rds)
cc0 <- NULL
if (inherits(obj, "CellChat")) {
  cc0 <- obj
} else if (is.list(obj) && ("cellchat" %in% names(obj)) && inherits(obj$cellchat, "CellChat")) {
  cc0 <- obj$cellchat
} else {
  stop("Input RDS does not contain a CellChat object (neither CellChat nor list(cellchat=CellChat)).")
}

cat("Loaded prepped RDS:", in_rds, "\n")
cat("CellChat class:", paste(class(cc0), collapse = ","), "\n")
cat("data dims:", safe_dim(cc0@data), "\n")
cat("data.signaling dims:", safe_dim(cc0@data.signaling), "\n")
cat("idents levels:", length(levels(cc0@idents)), " length:", length(cc0@idents), "\n")

if (do_perturb) {
  cat("Perturbation requested:\n")
  cat("  target_gene     :", target_gene, "\n")
  cat("  substitute_gene :", substitute_gene, "\n")
  cat("  sender_group    :", sender_group, "\n")
  cat("  mode            :", perturb_mode, "\n")
  cat("  target_quantile :", target_quantile, "\n")
} else {
  cat("Perturbation requested: NONE\n")
}

# ----------------------------
# BASELINE inference
# ----------------------------
cc_baseline <- run_full_inference(
  cc0,
  tag = "BASELINE",
  force_simple = (toupper(pair_id) == "SIMPLELR")
)
saveRDS(cc_baseline, baseline_rds)
cat("Wrote baseline:", baseline_rds, "\n")

# ----------------------------
# AFTER object construction
# ----------------------------
cc_after_input <- cc0

if (do_perturb) {
  pert <- apply_aim2_substitution(
    cc_after_input,
    target_gene = target_gene,
    substitute_gene = substitute_gene,
    sender_group = sender_group,
    mode = perturb_mode,
    q = target_quantile
  )
  cc_after_input <- pert$cc
  cat("\n[AFTER_", pair_id, "] applied Aim 2 perturbation",
      " sender_group=", pert$sender_group,
      " sender_n=", pert$sender_n,
      " target_gene=", pert$target_gene,
      " substitute_gene=", pert$substitute_gene,
      " mode=", pert$mode,
      " target_quantile=", pert$target_quantile,
      " target_value=", pert$target_value, "\n", sep = "")
}

if (toupper(pair_id) == "SIMPLELR") {
  if (is.null(cc_after_input@DB) || length(cc_after_input@DB) == 0) {
    cc_after_input@DB <- CellChatDB.human
  }
  if (is.null(cc_after_input@data.signaling) || nrow(cc_after_input@data.signaling) == 0 || ncol(cc_after_input@data.signaling) == 0) {
    cat("\n[AFTER_", pair_id, "] data.signaling empty before SIMPLELR; running subsetData()\n", sep = "")
    cc_after_input <- subsetData(cc_after_input)
    cat("[AFTER_", pair_id, "] data.signaling dims after subsetData: ", safe_dim(cc_after_input@data.signaling), "\n", sep = "")
  }

  cat("[AFTER_", pair_id, "] refreshing overexpressed genes/interactions before SIMPLELR filter\n", sep = "")

  cc_after_input <- tryCatch(
    CellChat::identifyOverExpressedGenes(cc_after_input),
    error = function(e) {
      cat("[AFTER_", pair_id, "] identifyOverExpressedGenes warning: ", conditionMessage(e), "\n", sep = "")
      cc_after_input
    }
  )

  cc_after_input <- tryCatch(
    CellChat::identifyOverExpressedInteractions(cc_after_input),
    error = function(e) {
      stop("[AFTER_", pair_id, "] identifyOverExpressedInteractions failed before SIMPLELR filter: ", conditionMessage(e), sep = "")
    }
  )

  lr_rows_pre <- 0L
  if (!is.null(cc_after_input@LR) && !is.null(cc_after_input@LR$LRsig)) {
    lr_rows_pre <- nrow(cc_after_input@LR$LRsig)
  }
  cat("[AFTER_", pair_id, "] LRsig rows before SIMPLELR filter: ", lr_rows_pre, "\n", sep = "")

  if (lr_rows_pre == 0L) {
    stop("[AFTER_", pair_id, "] LRsig is empty before SIMPLELR filter", sep = "")
  }

  flt <- apply_simplelr_filter(cc_after_input)
  cat("\n[AFTER_", pair_id, "] SIMPLELR LR source=", flt$lr_source,
      " rows_before=", flt$lr_rows_before, " rows_after=", flt$lr_rows_after,
      " genes_kept=", flt$genes_kept, "\n", sep = "")
  cc_after_input <- flt$cc
} else {
  cat("\n[AFTER_", pair_id, "] No special LR filtering applied (pair_id != SIMPLELR)\n", sep = "")
}

cc_after <- run_full_inference(
  cc_after_input,
  tag = paste0("AFTER_", pair_id),
  force_simple = (toupper(pair_id) == "SIMPLELR")
)
saveRDS(cc_after, after_rds)
cat("Wrote after:", after_rds, "\n")

# ----------------------------
# Export raw edges
# ----------------------------
rscript_bin <- get_rscript_bin()

cat("\nExporting edges via:", export_script, "\n")
run_cmd(
  rscript_bin,
  c("--vanilla",
    shQuote(export_script),
    shQuote(baseline_rds),
    dataset_id,
    shQuote(before_raw)),
  log_path = file.path(out_dir, "export_before_log.txt"),
  label = "EXPORT_BEFORE"
)

run_cmd(
  rscript_bin,
  c("--vanilla",
    shQuote(export_script),
    shQuote(after_rds),
    dataset_id,
    shQuote(after_raw)),
  log_path = file.path(out_dir, "export_after_log.txt"),
  label = "EXPORT_AFTER"
)

if (!file.exists(before_raw)) stop("before_edges_raw.csv not created: ", before_raw)
if (!file.exists(after_raw))  stop("after_edges_raw.csv not created: ", after_raw)

hb <- sha256(before_raw)
ha <- sha256(after_raw)
cat("\nRaw edge hashes:\n")
cat("  BEFORE:", hb, "\n")
cat("  AFTER :", ha, "\n")
if (hb == ha) stop("FAIL: BEFORE/AFTER raw edge CSV are identical. Stop and inspect provenance.")

# ----------------------------
# Standardize edges
# ----------------------------
cat("\nStandardizing edges via:", std_script, "\n")

run_cmd(
  rscript_bin,
  c("--vanilla",
    shQuote(std_script),
    shQuote(before_raw), shQuote(group_map), shQuote(path_map),
    dataset_id, "BASELINE", "none",
    shQuote(before_std), shQuote(before_audit)
  ),
  log_path = file.path(out_dir, "standardize_before_log.txt"),
  label = "STANDARDIZE_BEFORE"
)

run_cmd(
  rscript_bin,
  c("--vanilla",
    shQuote(std_script),
    shQuote(after_raw), shQuote(group_map), shQuote(path_map),
    dataset_id, paste0("AFTER_", pair_id), pair_id,
    shQuote(after_std), shQuote(after_audit)
  ),
  log_path = file.path(out_dir, "standardize_after_log.txt"),
  label = "STANDARDIZE_AFTER"
)

if (!file.exists(before_std)) stop("Missing standardized BEFORE CSV: ", before_std)
if (!file.exists(after_std))  stop("Missing standardized AFTER CSV: ", after_std)

# ----------------------------
# Activity input
# ----------------------------
alpha <- "0.05"
cat("\nBuilding activity input via:", act_script, "\n")

run_cmd(
  rscript_bin,
  c("--vanilla",
    shQuote(act_script),
    shQuote(before_std), shQuote(after_std), shQuote(activity_csv), alpha
  ),
  log_path = file.path(out_dir, "activity_build_log.txt"),
  label = "BUILD_ACTIVITY"
)

if (!file.exists(activity_csv)) stop("activity_input.csv missing: ", activity_csv)

# ----------------------------
# PAR compute
# ----------------------------
cat("\nComputing PAR via:", par_script, "\n")

run_cmd(
  rscript_bin,
  c("--vanilla",
    shQuote(par_script),
    shQuote(activity_csv), shQuote(template_par), shQuote(par_out)
  ),
  log_path = file.path(out_dir, "par_compute_log.txt"),
  label = "COMPUTE_PAR"
)

if (!file.exists(par_out)) stop("par_summary.csv missing: ", par_out)

cat("\nDONE.\nWrote:\n")
cat("  ", baseline_rds, "\n", sep = "")
cat("  ", after_rds, "\n", sep = "")
cat("  ", before_raw, "\n", sep = "")
cat("  ", after_raw, "\n", sep = "")
cat("  ", before_std, "\n", sep = "")
cat("  ", after_std, "\n", sep = "")
cat("  ", activity_csv, "\n", sep = "")
cat("  ", par_out, "\n", sep = "")
