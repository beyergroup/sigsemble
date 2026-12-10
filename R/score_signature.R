#' Score samples, cells or spots with a signature
#'
#' Port of `DS_calc.func()` (Padvitski, Unger Avila et al., `SharedFunctions.R`,
#' HepatocyteDamageScore commit 376b3d2). The top `n_top` signature genes are
#' split into up- and down-regulated sets; each set is scored with AUCell, and
#'
#' `score = w_up * AUC_up - w_down * AUC_down`,
#'
#' where `w = (signature genes of that set found in x) / n_top` if
#' `weighted = TRUE`, else 1. As in the original, if only one of the two sets
#' has genes in `x`, the score is `+AUC_up` or `-AUC_down` without weighting.
#'
#' Before ranking, genes detected (count > 0) in no more than `min_detection`
#' of the columns are dropped, as in the published podocyte scripts
#' (`expr[rowSums(expr > 0) > 0.01 * ncol(expr), ]`). `DS_calc.func()` itself
#' did not filter; the filter was applied by the calling scripts.
#'
#' AUCell's cutoff (`aucMaxRank`) is `ceiling(auc_max_rank * n)`, where `n` is
#' the number of genes after filtering. By default it follows `data_type`: 0.05
#' for single-cell (as published) and 0.2 for bulk. `"auto"` treats sparse
#' matrices and matrices with more than 500 columns as single-cell.
#'
#' Note: the AUCell score depends on sequencing depth in sparse single-cell
#' data (lower-depth cells get higher damage scores). See
#' [check_depth_bias()].
#'
#' @param x Expression matrix (genes x samples/cells), dense or `dgCMatrix`,
#'   or a path to a genes x samples CSV/TSV file (first column = gene IDs).
#'   Any per-sample measure works (counts, CPM, log-normalised); only the
#'   within-sample gene ranks are used. TPM/FPKM can give different ranks.
#' @param signature A [derive_signature()] result, or a table with columns
#'   `gene` (or `gene_symbol`) and `direction` (or `direction_foldchange`),
#'   ordered by rank or with a `mean_rank`/`median_rank` column.
#' @param n_top Number of top signature genes to use (42 as published).
#' @param method Scoring method. Only `"aucell"` in v0.1; UCell, singscore and
#'   RBO follow in v0.2.
#' @param data_type `"auto"`, `"single_cell"` or `"bulk"`; sets the default
#'   `auc_max_rank`.
#' @param auc_max_rank Fraction of genes used as AUCell cutoff; overrides
#'   `data_type`.
#' @param min_detection Keep genes detected in more than this fraction of the
#'   columns of `x`. `NULL` follows `data_type`: 0.01 for single-cell, 0 for
#'   bulk. 0 keeps all genes.
#' @param weighted Weight the up and down parts by their gene counts.
#' @param rank_summary `NULL` (default) uses the signature in the order it was
#'   derived with: its own `rank_summary` for a [derive_signature()] result, the
#'   given order for `method = "meta"`, and `mean_rank` (if present) for bundled
#'   and other tables. `"mean"` or `"median"` re-orders by that rank column.
#' @param seed Optional seed. AUCell breaks ties (e.g. zeros) at random, so set
#'   it for reproducible single-cell scores.
#' @return A data.frame with one row per column of `x`: `sample`, `score`,
#'   `score_up`, `score_down`, `n_up_used`, `n_down_used`, `method`, `n_top`,
#'   `auc_max_rank`, `n_genes` (genes ranked after filtering).
#' @examples
#' if (requireNamespace("AUCell", quietly = TRUE)) {
#'   sim <- simulate_signature_data(seed = 1)
#'   sig <- derive_signature(sim$de_list)
#'   scores <- score_signature(sim$counts, sig, n_top = 40, data_type = "single_cell", seed = 1)
#'   head(scores)
#'   tapply(scores$score, sim$labels, mean)
#' }
#' @export
score_signature <- function(x, signature, n_top = 42, method = "aucell",
                            data_type = c("auto", "single_cell", "bulk"),
                            auc_max_rank = NULL, min_detection = NULL, weighted = TRUE,
                            rank_summary = NULL, seed = NULL) {
  method <- match.arg(method, "aucell")
  data_type <- match.arg(data_type)
  x <- as_expression_matrix(x)
  sig <- as_signature(signature, rank_summary = rank_summary)

  data_type <- .resolve_data_type(x, data_type)
  x <- .filter_genes(x, .resolve_min_detection(data_type, min_detection))
  sets <- .signature_sets(sig, n_top, rownames(x))
  auc_max_rank <- .resolve_auc_max_rank(x, data_type, auc_max_rank)
  auc <- .aucell_auc(x, list(UP = sets$up, DOWN = sets$down), auc_max_rank, seed)
  out <- .combine_score(auc, sets, "UP", "DOWN", weighted, colnames(x), method, auc_max_rank)
  out$n_genes <- nrow(x)
  out
}

.resolve_data_type <- function(x, data_type) {
  if (data_type != "auto") return(data_type)
  if (methods::is(x, "sparseMatrix") || ncol(x) > 500) "single_cell" else "bulk"
}

.resolve_min_detection <- function(data_type, min_detection) {
  if (!is.null(min_detection)) return(min_detection)
  if (data_type == "single_cell") 0.01 else 0
}

# Genes detected in more than `min_detection` of the columns (strict, as in
# the published scripts); 0 keeps all genes.
.filter_genes <- function(x, min_detection) {
  if (min_detection <= 0) return(x)
  keep <- Matrix::rowSums(x > 0) > min_detection * ncol(x)
  x[keep, , drop = FALSE]
}

# Top-n_top genes split by direction and restricted to the genes of x.
.signature_sets <- function(sig, n_top, genes) {
  if (n_top > nrow(sig)) {
    warning("n_top (", n_top, ") is larger than the signature (", nrow(sig),
            " genes); using all genes.", call. = FALSE)
    n_top <- nrow(sig)
  }
  top <- sig[seq_len(n_top), , drop = FALSE]
  up <- intersect(top$gene[top$direction == 1], genes)
  down <- intersect(top$gene[top$direction == -1], genes)
  if (length(up) + length(down) < 0.5 * n_top) {
    stop("Only ", length(up) + length(down), " of the top ", n_top, " signature genes are in x. ",
         "Check that x and the signature use the same gene IDs and species.", call. = FALSE)
  }
  list(up = up, down = down, n_top = n_top)
}

.resolve_auc_max_rank <- function(x, data_type, auc_max_rank) {
  if (!is.null(auc_max_rank)) return(auc_max_rank)
  data_type <- .resolve_data_type(x, data_type)
  if (data_type == "single_cell") 0.05 else 0.2
}

# Weighted up/down combination of DS_calc.func; `up_row`/`down_row` name the
# rows of `auc` that hold this signature's sets.
.combine_score <- function(auc, sets, up_row, down_row, weighted, samples, method, auc_max_rank) {
  n_top <- sets$n_top
  w_up <- if (weighted) length(sets$up) / n_top else 1
  w_down <- if (weighted) length(sets$down) / n_top else 1
  has_up <- length(sets$up) > 0
  has_down <- length(sets$down) > 0
  score_up <- if (has_up) auc[up_row, ] else rep(NA_real_, length(samples))
  score_down <- if (has_down) auc[down_row, ] else rep(NA_real_, length(samples))
  score <- if (has_up && has_down) {
    w_up * score_up - w_down * score_down
  } else if (has_up) {
    score_up
  } else {
    -score_down
  }
  data.frame(
    sample = samples, score = unname(score),
    score_up = unname(score_up), score_down = unname(score_down),
    n_up_used = length(sets$up), n_down_used = length(sets$down),
    method = method, n_top = n_top, auc_max_rank = auc_max_rank,
    stringsAsFactors = FALSE, row.names = NULL
  )
}

# AUC per gene set (rows) and column of x, as in DS_calc.func.
.aucell_auc <- function(x, gene_sets, auc_max_rank, seed = NULL) {
  gene_sets <- gene_sets[lengths(gene_sets) > 0]
  if (!is.null(seed)) set.seed(seed)
  # v0.1 densifies like the original code; sparse ranking comes later.
  rankings <- AUCell::AUCell_buildRankings(as.matrix(x), plotStats = FALSE, verbose = FALSE)
  .auc_from_rankings(rankings, gene_sets, .auc_cutoff(auc_max_rank, nrow(rankings)))[[1]]
}

# AUCell cutoff in genes, ceiling(fraction x genes ranked). Below 2 genes the AUC is
# undefined (0 / 0), so stop with what to change instead of returning NaN scores.
.auc_cutoff <- function(auc_max_rank, n_genes) {
  if (!is.numeric(auc_max_rank) || length(auc_max_rank) != 1L || !is.finite(auc_max_rank) ||
      auc_max_rank <= 0 || auc_max_rank > 1) {
    stop("auc_max_rank must be one fraction in (0, 1].", call. = FALSE)
  }
  th <- ceiling(auc_max_rank * n_genes)
  if (th < 2) {
    stop("The AUCell cutoff is ", th, " gene (auc_max_rank ", auc_max_rank, " x ", n_genes,
         " genes ranked); it needs at least 2. Use more genes (a lower min_detection) or a larger ",
         "auc_max_rank, e.g. ", signif(2 / n_genes, 2), " or more.", call. = FALSE)
  }
  th
}

# AUCell AUCs (gene sets x cells) for one or more cutoffs (aucMaxRank, in genes) from
# one AUCell ranking. Same formula as AUCell:::.AUC.geneSet_norm, so the values equal
# AUCell_calcAUC(): a set's AUC is sum(cutoff - rank) over its genes ranked below the
# cutoff, divided by the same sum for a perfect set. The ranks of the set genes are read
# once, instead of copying rows of the full ranking per set and per cutoff.
.auc_from_rankings <- function(rankings, gene_sets, max_ranks) {
  r <- AUCell::getRanking(rankings)
  ranks <- as.matrix(r[rownames(r) %in% unique(unlist(gene_sets)), , drop = FALSE])
  rows <- lapply(gene_sets, function(g) stats::na.omit(match(unique(g), rownames(ranks))))
  lapply(max_ranks, function(max_rank) {
    th <- round(max_rank)
    v <- vapply(rows, function(i) {
      k <- seq_along(i)
      colSums(pmax(th - ranks[i, , drop = FALSE], 0)) / sum(th - k[k < th])
    }, numeric(ncol(ranks)))
    # explicit dimensions: with one sample vapply returns a vector, not a matrix
    matrix(v, nrow = length(rows), ncol = ncol(ranks), byrow = TRUE,
           dimnames = list(names(gene_sets), colnames(ranks)))
  })
}

as_expression_matrix <- function(x) {
  if (is.character(x) && length(x) == 1L) {
    tab <- .read_table_file(x)
    genes <- as.character(tab[[1]])
    x <- as.matrix(tab[, -1, drop = FALSE])
    rownames(x) <- genes
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!(is.matrix(x) || methods::is(x, "Matrix"))) {
    stop("x must be a matrix, a dgCMatrix or a path to a CSV/TSV file. ",
         "For SingleCellExperiment or Seurat objects pass assay(sce) or LayerData(seu) (v0.1).",
         call. = FALSE)
  }
  if (is.null(rownames(x))) stop("x needs gene IDs as row names.", call. = FALSE)
  if (is.null(colnames(x))) colnames(x) <- paste0("sample", seq_len(ncol(x)))
  if (anyDuplicated(rownames(x))) stop("x has duplicated gene IDs.", call. = FALSE)
  x
}
