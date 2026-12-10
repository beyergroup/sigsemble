#' Check a score for library-size (depth) bias
#'
#' Three diagnostics for whether a signature score depends on sequencing depth.
#' In sparse single-cell data the AUCell damage score tends to rise in low-depth cells, also among controls.
#'
#' 1. **Downsampling.** Each cell's counts are thinned binomially to
#'    `fractions` of their depth and the cells are rescored. The cells stay
#'    the same, so any change of the score is technical. Per cell, the slope of
#'    score against log2 depth summarises it: a negative slope means the score
#'    rises as depth falls.
#' 2. **Correlation with depth.** Spearman correlation of the score with
#'    nCount and nFeature, over all cells, within each label group (e.g.
#'    within controls) and within each sample.
#' 3. **Matched random gene sets.** `n_random` random signatures with the same
#'    number of up and down genes, each gene drawn from the same expression bin
#'    (mean log expression, `n_bins` quantile bins) as the signature gene it
#'    replaces. Their depth correlation is the technical baseline for genes of
#'    that expression level; `rho_excess` is the signature's correlation beyond
#'    it.
#'
#' @param x Raw counts (genes x cells), dense or `dgCMatrix`, or a CSV/TSV path.
#'   Non-integer counts (e.g. after decontX or SoupX) are rounded with a
#'   warning, as in the published scripts; negative values are an error.
#' @param signature,n_top,data_type,auc_max_rank,min_detection,weighted,rank_summary
#'   As in [score_signature()]. The gene filter and `auc_max_rank` are applied
#'   once to the full-depth data; the downsampled data keep the same genes.
#' @param labels Optional label of each cell (e.g. control / experimental).
#' @param sample_id Optional sample of each cell.
#' @param fractions Downsampling fractions (between 0 and 1).
#' @param n_random Number of matched random gene sets (0 to skip).
#' @param n_bins Number of expression bins for matching.
#' @param min_cells Minimum cells in a group to compute a correlation.
#' @param seed Random seed for thinning, matching and AUCell tie-breaking.
#' @return An object of class `sigsemble_depth_bias`, a list with
#'   * `cells`: per cell `n_count`, `n_feature`, label, sample, `score`, and
#'     `slope` (score per doubling of depth, from the downsampling);
#'   * `downsampling`: per cell and fraction (1 = original) the depth, score
#'     and change of score;
#'   * `downsampling_summary`: mean change of score per fraction and group,
#'     and the median slope;
#'   * `correlation`: per group the signature's Spearman correlations with
#'     depth, the random-set mean and SD, and `rho_excess`;
#'   * `random_correlation`: the correlations of every random set;
#'   * `params`.
#' @examples
#' if (requireNamespace("AUCell", quietly = TRUE)) {
#'   sim <- simulate_signature_data(n_genes = 400, n_cells = 20, depth_scale = 0.1, seed = 1)
#'   sig <- derive_signature(sim$de_list)
#'   db <- check_depth_bias(sim$counts, sig, labels = sim$labels, n_top = 40,
#'                          fractions = 0.5, n_random = 3, data_type = "single_cell")
#'   db
#'   db$correlation
#' }
#' @export
check_depth_bias <- function(x, signature, labels = NULL, sample_id = NULL, n_top = 42,
                             fractions = c(0.75, 0.5, 0.25), n_random = 20, n_bins = 25,
                             data_type = c("auto", "single_cell", "bulk"), auc_max_rank = NULL,
                             min_detection = NULL, weighted = TRUE, rank_summary = NULL,
                             min_cells = 5, seed = 1) {
  data_type <- match.arg(data_type)
  x <- as_expression_matrix(x)
  x <- .check_counts(x)
  if (any(fractions <= 0 | fractions >= 1)) stop("fractions must be between 0 and 1.", call. = FALSE)
  labels <- .align_to_columns(labels, x, "labels")
  sample_id <- .align_to_columns(sample_id, x, "sample_id")
  sig <- as_signature(signature, rank_summary = rank_summary)
  data_type <- .resolve_data_type(x, data_type)
  min_detection <- .resolve_min_detection(data_type, min_detection)
  n_genes_input <- nrow(x)
  x <- .filter_genes(x, min_detection)
  auc_max_rank <- .resolve_auc_max_rank(x, data_type, auc_max_rank)
  set.seed(seed)

  cells <- data.frame(
    cell = colnames(x),
    label = if (is.null(labels)) NA_character_ else as.character(labels),
    sample_id = if (is.null(sample_id)) NA_character_ else as.character(sample_id),
    n_count = Matrix::colSums(x), n_feature = Matrix::colSums(x > 0),
    stringsAsFactors = FALSE, row.names = NULL
  )

  # signature and matched random sets, scored on one ranking
  sets <- .signature_sets(sig, n_top, rownames(x))
  rand <- if (n_random > 0) .matched_random_sets(x, sets, n_random, n_bins) else list()
  gene_sets <- list(UP = sets$up, DOWN = sets$down)
  for (i in seq_along(rand)) {
    gene_sets[[paste0("R_UP_", i)]] <- rand[[i]]$up
    gene_sets[[paste0("R_DOWN_", i)]] <- rand[[i]]$down
  }
  auc <- .aucell_auc(x, gene_sets, auc_max_rank, seed)
  cells$score <- .combine_score(auc, sets, "UP", "DOWN", weighted, colnames(x),
                                "aucell", auc_max_rank)$score
  rand_scores <- vapply(seq_along(rand), function(i) {
    .combine_score(auc, rand[[i]], paste0("R_UP_", i), paste0("R_DOWN_", i), weighted,
                   colnames(x), "aucell", auc_max_rank)$score
  }, numeric(ncol(x)))
  rand_scores <- matrix(rand_scores, nrow = ncol(x))

  # 1. downsampling
  ds <- lapply(sort(fractions, decreasing = TRUE), function(f) {
    xf <- .thin_counts(x, f)
    s <- score_signature(xf, sig, n_top = sets$n_top, auc_max_rank = auc_max_rank, min_detection = 0,
                         weighted = weighted, rank_summary = rank_summary, seed = seed)
    data.frame(cell = colnames(x), fraction = f, n_count = Matrix::colSums(xf), score = s$score,
               stringsAsFactors = FALSE)
  })
  downsampling <- rbind(
    data.frame(cell = cells$cell, fraction = 1, n_count = cells$n_count, score = cells$score,
               stringsAsFactors = FALSE),
    do.call(rbind, ds)
  )
  downsampling$delta <- downsampling$score - cells$score[match(downsampling$cell, cells$cell)]
  cells$slope <- .per_cell_slope(downsampling, cells$cell)

  # 2. + 3. correlations with depth, signature and random sets
  groups <- .depth_groups(cells)
  correlation <- .depth_cor(cells$score, cells, groups, min_cells)
  random_correlation <- do.call(rbind, lapply(seq_len(ncol(rand_scores)), function(i) {
    cbind(set = i, .depth_cor(rand_scores[, i], cells, groups, min_cells))
  }))
  if (!is.null(random_correlation)) {
    key <- paste(random_correlation$by, random_correlation$group)
    ckey <- paste(correlation$by, correlation$group)
    for (m in c("rho_n_count", "rho_n_feature")) {
      mu <- tapply(random_correlation[[m]], key, mean, na.rm = TRUE)
      sdv <- tapply(random_correlation[[m]], key, stats::sd, na.rm = TRUE)
      correlation[[paste0(m, "_random_mean")]] <- unname(mu[ckey])
      correlation[[paste0(m, "_random_sd")]] <- unname(sdv[ckey])
    }
    correlation$rho_excess <- correlation$rho_n_count - correlation$rho_n_count_random_mean
  }

  ds_groups <- .depth_groups(cells[match(downsampling$cell, cells$cell), ], include_sample = FALSE)
  downsampling_summary <- do.call(rbind, lapply(seq_along(ds_groups$index), function(j) {
    idx <- ds_groups$index[[j]]
    d <- downsampling[idx, ]
    cell_idx <- which(cells$cell %in% unique(d$cell))
    out <- stats::aggregate(cbind(score, delta) ~ fraction, data = d, FUN = mean)
    names(out)[2:3] <- c("mean_score", "mean_delta")
    cbind(by = ds_groups$by[j], group = ds_groups$group[j], n = length(cell_idx), out,
          median_slope = stats::median(cells$slope[cell_idx], na.rm = TRUE))
  }))

  structure(list(
    cells = cells, downsampling = downsampling, downsampling_summary = downsampling_summary,
    correlation = correlation, random_correlation = random_correlation,
    params = list(n_top = sets$n_top, n_up_used = length(sets$up), n_down_used = length(sets$down),
                  auc_max_rank = auc_max_rank, min_detection = min_detection,
                  n_genes_input = n_genes_input, n_genes = nrow(x),
                  auc_max_rank_genes = ceiling(auc_max_rank * nrow(x)), fractions = fractions, n_random = n_random,
                  n_bins = n_bins, weighted = weighted, seed = seed)
  ), class = "sigsemble_depth_bias")
}

#' @export
print.sigsemble_depth_bias <- function(x, ...) {
  p <- x$params
  cat("<sigsemble_depth_bias> ", nrow(x$cells), " cells; signature top ", p$n_top, " (",
      p$n_up_used, " up, ", p$n_down_used, " down); ", p$n_genes, " of ", p$n_genes_input,
      " genes (detected in > ", p$min_detection, " of cells); aucMaxRank ", p$auc_max_rank_genes,
      " (fraction ", p$auc_max_rank, ")",
      "; ", p$n_random, " matched random sets\n\n", sep = "")
  cat("Spearman correlation of the score with depth (rho_excess = beyond random sets):\n")
  cols <- intersect(c("by", "group", "n", "rho_n_count", "rho_n_feature", "rho_n_count_random_mean",
                      "rho_excess"), names(x$correlation))
  print(format(x$correlation[, cols], digits = 3), row.names = FALSE)
  cat("\nDownsampling: mean change of score per fraction of depth",
      "(negative slope = score rises as depth falls):\n")
  print(format(x$downsampling_summary, digits = 3), row.names = FALSE)
  invisible(x)
}

# Raw counts are needed for thinning. Non-integer counts (ambient-RNA
# correction) are rounded, as the published scripts did.
.check_counts <- function(x) {
  v <- if (methods::is(x, "sparseMatrix")) x@x else as.vector(x)
  if (any(v < 0)) stop("check_depth_bias() needs raw counts (non-negative).", call. = FALSE)
  frac <- mean(v %% 1 != 0)
  if (frac == 0) return(x)
  warning(sprintf("%.1f%% of the stored counts are not integers (e.g. decontX/SoupX); rounding them.",
                  100 * frac), call. = FALSE)
  if (methods::is(x, "sparseMatrix")) {
    x <- methods::as(x, "CsparseMatrix")
    x@x <- round(x@x)
    return(Matrix::drop0(x))
  }
  round(x)
}

# Binomial thinning: every count kept with probability `fraction`.
.thin_counts <- function(x, fraction) {
  if (methods::is(x, "sparseMatrix")) {
    x <- methods::as(x, "CsparseMatrix")
    x@x <- as.numeric(stats::rbinom(length(x@x), size = x@x, prob = fraction))
    return(Matrix::drop0(x))
  }
  matrix(stats::rbinom(length(x), size = x, prob = fraction), nrow = nrow(x), dimnames = dimnames(x))
}

# For every signature gene a random non-signature gene from the same bin of
# mean log expression (sampled without replacement within a set).
# Returns list() (no baseline) with a warning when there are too few other genes.
.matched_random_sets <- function(x, sets, n_random, n_bins) {
  avg <- log1p(Matrix::rowMeans(x))
  breaks <- unique(stats::quantile(avg, probs = seq(0, 1, length.out = n_bins + 1)))
  bin <- if (length(breaks) < 2) {
    stats::setNames(rep(1L, nrow(x)), rownames(x))        # constant means: one bin
  } else {
    stats::setNames(cut(avg, breaks, include.lowest = TRUE, labels = FALSE), rownames(x))
  }
  sig_genes <- c(sets$up, sets$down)
  pool <- setdiff(rownames(x), sig_genes)
  if (length(pool) < length(sig_genes)) {
    warning("Too few non-signature genes (", length(pool), ") for matched random sets of ",
            length(sig_genes), " genes; no random baseline.", call. = FALSE)
    return(list())
  }
  pool_by_bin <- split(pool, bin[pool])
  unmatched <- 0L
  pick <- function() {
    out <- character(0)
    for (g in sig_genes) {
      cand <- setdiff(pool_by_bin[[as.character(bin[[g]])]], out)
      if (!length(cand)) {
        cand <- setdiff(pool, out)
        unmatched <<- unmatched + 1L
      }
      out <- c(out, cand[sample.int(length(cand), 1)])
    }
    out
  }
  n_up <- length(sets$up)
  res <- lapply(seq_len(n_random), function(i) {
    r <- pick()
    list(up = r[seq_len(n_up)], down = r[n_up + seq_along(sets$down)], n_top = sets$n_top)
  })
  if (unmatched > 0) {
    message(sprintf("matched random sets: %.1f%% of the genes drawn outside their expression bin (bin empty)",
                    100 * unmatched / (n_random * length(sig_genes))))
  }
  res
}

.per_cell_slope <- function(downsampling, cell_order) {
  d <- log2(downsampling$n_count + 1)
  s <- downsampling$score
  by_cell <- split(seq_along(d), factor(downsampling$cell, levels = cell_order))
  vapply(by_cell, function(i) {
    dd <- d[i] - mean(d[i])
    if (sum(dd^2) == 0) return(NA_real_)
    sum(dd * (s[i] - mean(s[i]))) / sum(dd^2)
  }, numeric(1), USE.NAMES = FALSE)
}

# Index sets: all cells, each label, each sample.
.depth_groups <- function(cells, include_sample = TRUE) {
  by <- "all"
  group <- "all"
  index <- list(seq_len(nrow(cells)))
  add <- function(col) {
    if (all(is.na(cells[[col]]))) return()
    sp <- split(seq_len(nrow(cells)), cells[[col]])
    by <<- c(by, rep(col, length(sp)))
    group <<- c(group, names(sp))
    index <<- c(index, unname(sp))
  }
  add("label")
  if (include_sample) add("sample_id")
  list(by = by, group = group, index = index)
}

.depth_cor <- function(score, cells, groups, min_cells) {
  rows <- lapply(seq_along(groups$index), function(j) {
    i <- groups$index[[j]]
    sp <- function(v) {
      if (length(i) < min_cells || stats::sd(score[i]) == 0 || stats::sd(v[i]) == 0) {
        return(c(NA_real_, NA_real_))
      }
      ct <- suppressWarnings(stats::cor.test(score[i], v[i], method = "spearman", exact = FALSE))
      c(unname(ct$estimate), ct$p.value)
    }
    a <- sp(cells$n_count)
    b <- sp(cells$n_feature)
    data.frame(by = groups$by[j], group = groups$group[j], n = length(i),
               rho_n_count = a[1], p_n_count = a[2], rho_n_feature = b[1], p_n_feature = b[2],
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
