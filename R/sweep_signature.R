#' Sweep signature sizes against known labels
#'
#' Scores `x` with the top `k` genes of `signature` for every `k` in `sizes`
#' and reports how well the score separates known groups, or follows a
#' continuous label. The score is the one of [score_signature()], and all
#' sizes are scored from a single AUCell ranking of `x`, so the sweep costs
#' little more than one call of [score_signature()].
#'
#' Binary labels (two groups, or more groups with `compare`) give, per size:
#' - `auroc`: the probability that a random cell (or sample) of the compared
#'   group scores above a random control; 0.5 = no separation, 1 = complete;
#' - `t`: the Welch t-statistic of compared minus control;
#' - `mean_diff` and `cohens_d` (pooled standard deviation).
#'
#' Numeric labels with more than two values (e.g. albumin-creatinine ratio)
#' give the Spearman correlation `rho` and its `p_value`.
#'
#' With `sample_id`, the scores are averaged per sample and the metrics are
#' computed on the sample means (`level = "sample"`). Cells of one sample are
#' not independent, so these are the numbers to judge sizes by. Cell-level rows
#' (`level = "cell"`) are returned alongside. Each sample needs one label.
#'
#' No "best size" is chosen: the table (or a plot of a metric against `n_top`)
#' shows where the curve levels off. Choosing a size on the data that is then
#' reported overfits.
#'
#' @param x,signature As in [score_signature()].
#' @param labels One label per column of `x`: groups (character, factor,
#'   logical) or a numeric value. Columns with a missing label are dropped.
#' @param sizes Signature sizes. Default: 1 to 100 by 1, 110 to 300 by 10, then
#'   by 100, and the full signature length. Sizes beyond the signature length are
#'   dropped, and sizes with fewer than half of their genes in `x` are skipped
#'   with a message.
#' @param metric Binary-label metrics to report: `"auroc"`, `"t"`, or both.
#' @param sample_id Optional sample of each column of `x` (single-cell).
#' @param control,compare For group labels: the control group (default: a
#'   group named `control`, `ctrl` or `wt`, ignoring case, else the first
#'   group) and, with more than two groups, the group compared with it.
#' @param data_type,auc_max_rank,min_detection,weighted,rank_summary,seed As in
#'   [score_signature()]; `auc_max_rank` is one fraction for all sizes.
#' @return A data.frame (class `sigsemble_sweep`) with one row per size and
#'   level: `n_top`, `n_up_used`, `n_down_used`, `level`, `n` (cells or samples
#'   used) and the metrics. Its attributes hold the settings (`auc_max_rank`,
#'   `auc_max_rank_genes`, `n_genes`, `control`, `compared`, `label_type`).
#'   `plot()` draws a metric against the signature size ([plot.sigsemble_sweep()]).
#' @examples
#' if (requireNamespace("AUCell", quietly = TRUE)) {
#'   sim <- simulate_signature_data(n_cells = 40, seed = 1)
#'   sig <- derive_signature(sim$de_list)
#'   sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = c(5, 10, 20, 40),
#'                         data_type = "single_cell", seed = 1)
#'   sw[, c("n_top", "auroc", "t")]
#' }
#' @export
sweep_signature <- function(x, signature, labels, sizes = NULL, metric = c("auroc", "t"),
                            sample_id = NULL, control = NULL, compare = NULL,
                            data_type = c("auto", "single_cell", "bulk"), auc_max_rank = NULL,
                            min_detection = NULL, weighted = TRUE,
                            rank_summary = NULL, seed = NULL) {
  metric <- match.arg(metric, several.ok = TRUE)
  data_type <- match.arg(data_type)
  x <- as_expression_matrix(x)
  sig <- as_signature(signature, rank_summary = rank_summary)
  labels <- .align_to_columns(labels, x, "labels")
  sample_id <- .align_to_columns(sample_id, x, "sample_id")
  keep <- !is.na(labels) & (if (is.null(sample_id)) TRUE else !is.na(sample_id))
  if (!all(keep)) {
    message("dropped ", sum(!keep), " columns without a label or sample_id")
    x <- x[, keep, drop = FALSE]
    labels <- labels[keep]
    if (!is.null(sample_id)) sample_id <- sample_id[keep]
  }
  lab <- .sweep_labels(labels, control, compare)

  data_type <- .resolve_data_type(x, data_type)
  x <- .filter_genes(x, .resolve_min_detection(data_type, min_detection))
  auc_max_rank <- .resolve_auc_max_rank(x, data_type, auc_max_rank)
  sizes <- .sweep_sizes(sizes, nrow(sig))

  # one ranking; per signature gene its contribution to the AUC at this cutoff
  top <- sig[seq_len(max(sizes)), , drop = FALSE]
  if (!is.null(seed)) set.seed(seed)
  rankings <- AUCell::AUCell_buildRankings(as.matrix(x), plotStats = FALSE, verbose = FALSE)
  th <- .auc_cutoff(auc_max_rank, nrow(x))
  r <- AUCell::getRanking(rankings)
  in_x <- top$gene[top$gene %in% rownames(r)]
  contrib <- pmax(th - as.matrix(r[in_x, , drop = FALSE]), 0)
  norm <- function(n) {
    k <- seq_len(n)
    sum(th - k[k < th])
  }

  rows <- list()
  skipped <- integer()
  for (k in sizes) {
    sets <- tryCatch(.signature_sets(top, k, rownames(r)), error = function(e) NULL)
    if (is.null(sets)) {
      skipped <- c(skipped, k)
      next
    }
    auc <- rbind(
      UP = if (length(sets$up)) colSums(contrib[sets$up, , drop = FALSE]) / norm(length(sets$up)) else NA,
      DOWN = if (length(sets$down)) colSums(contrib[sets$down, , drop = FALSE]) / norm(length(sets$down)) else NA
    )
    sc <- .combine_score(auc, sets, "UP", "DOWN", weighted, colnames(x), "aucell", auc_max_rank)$score
    base <- data.frame(n_top = k, n_up_used = length(sets$up), n_down_used = length(sets$down))
    rows[[length(rows) + 1]] <- cbind(base, level = "cell", .sweep_metrics(sc, lab, metric))
    if (!is.null(sample_id)) {
      s <- .sample_means(sc, lab$values, sample_id)
      rows[[length(rows) + 1]] <- cbind(base, level = "sample",
                                        .sweep_metrics(s$score, list(type = lab$type, values = s$label,
                                                                     control = lab$control,
                                                                     compared = lab$compared), metric))
    }
  }
  if (length(skipped)) {
    message("skipped ", length(skipped), " sizes with fewer than half of their genes in x: ",
            paste(utils::head(skipped, 10), collapse = ", "), if (length(skipped) > 10) ", ...")
  }
  if (!length(rows)) stop("No signature size could be scored; check the gene IDs.", call. = FALSE)
  out <- do.call(rbind, rows)
  out <- out[order(out$level, out$n_top), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "auc_max_rank") <- auc_max_rank
  attr(out, "auc_max_rank_genes") <- th
  attr(out, "n_genes") <- nrow(x)
  attr(out, "control") <- lab$control
  attr(out, "compared") <- lab$compared
  attr(out, "label_type") <- lab$type
  class(out) <- c("sigsemble_sweep", "data.frame")
  out
}

# Default size grid, cut at the signature length.
.sweep_sizes <- function(sizes, n_sig) {
  if (is.null(sizes)) {
    # up to the full signature: e.g. 381 genes gives ..., 290, 300, 381
    sizes <- c(1:100, seq(110, 300, by = 10), if (n_sig >= 400) seq(400, n_sig, by = 100), n_sig)
    sizes <- sizes[sizes <= n_sig]
  }
  sizes <- sort(unique(as.integer(sizes)))
  if (any(sizes < 1)) stop("sizes must be positive.", call. = FALSE)
  if (any(sizes > n_sig)) {
    message("dropped sizes beyond the signature length (", n_sig, " genes)")
    sizes <- sizes[sizes <= n_sig]
  }
  if (!length(sizes)) stop("No size within the signature length.", call. = FALSE)
  sizes
}

# Binary (two groups, or control + compare) or continuous labels.
.sweep_labels <- function(labels, control, compare) {
  if (is.numeric(labels) && length(unique(labels)) > 2) {
    return(list(type = "continuous", values = labels, control = NA_character_, compared = NA_character_))
  }
  values <- as.character(labels)
  groups <- if (is.factor(labels)) levels(droplevels(labels)) else sort(unique(values))
  if (length(groups) < 2) stop("labels need at least two groups.", call. = FALSE)
  if (is.null(control)) {
    hit <- groups[tolower(groups) %in% c("control", "ctrl", "wt")]
    control <- if (length(hit)) hit[1] else groups[1]
  }
  control <- as.character(control)
  if (!control %in% groups) stop("control '", control, "' is not a label.", call. = FALSE)
  others <- setdiff(groups, control)
  if (is.null(compare)) {
    if (length(others) > 1) {
      stop("labels have ", length(groups), " groups (", paste(groups, collapse = ", "),
           "); choose the one compared with the control via compare.", call. = FALSE)
    }
    compare <- others
  }
  compare <- as.character(compare)
  if (!compare %in% others) stop("compare '", compare, "' is not a label other than the control.", call. = FALSE)
  list(type = "binary", values = values, control = control, compared = compare)
}

# Mean score and the (single) label of each sample.
.sample_means <- function(score, labels, sample_id) {
  sample_id <- as.character(sample_id)
  lab_per_sample <- tapply(labels, sample_id, function(v) unique(v))
  if (any(lengths(lab_per_sample) > 1)) {
    stop("Some samples have more than one label; sample_id must be nested in labels.", call. = FALSE)
  }
  m <- tapply(score, sample_id, mean)
  lv <- unlist(lab_per_sample)[names(m)]
  list(score = unname(m), label = if (is.numeric(labels)) as.numeric(lv) else unname(lv))
}

.sweep_metrics <- function(score, lab, metric) {
  if (lab$type == "continuous") {
    ok <- !is.na(score)
    ct <- if (sum(ok) >= 3) {
      suppressWarnings(stats::cor.test(score[ok], lab$values[ok], method = "spearman"))
    } else NULL
    return(data.frame(n = sum(ok), rho = if (is.null(ct)) NA_real_ else unname(ct$estimate),
                      p_value = if (is.null(ct)) NA_real_ else ct$p.value))
  }
  # only finite scores count; a missing group gives NA metrics, not 0
  a <- score[lab$values == lab$compared & is.finite(score)]
  b <- score[lab$values == lab$control & is.finite(score)]
  na <- length(a); nb <- length(b)
  out <- data.frame(n = na + nb, n_compared = na, n_control = nb,
                    mean_diff = if (na && nb) mean(a) - mean(b) else NA_real_)
  sp <- if (na + nb > 2) sqrt(((na - 1) * stats::var(a) + (nb - 1) * stats::var(b)) / (na + nb - 2)) else NA_real_
  out$cohens_d <- if (na >= 2 && nb >= 2 && is.finite(sp) && sp > 0) out$mean_diff / sp else NA_real_
  if ("auroc" %in% metric) {
    out$auroc <- if (na && nb) {
      rk <- rank(c(a, b))
      (sum(rk[seq_len(na)]) - na * (na + 1) / 2) / (na * nb)
    } else NA_real_
  }
  if ("t" %in% metric) {
    # undefined (NA) when both groups are constant; the AUROC is still reported
    out$t <- if (na >= 2 && nb >= 2) {
      tryCatch(unname(stats::t.test(a, b)$statistic), error = function(e) NA_real_)
    } else NA_real_
  }
  out
}

# Named labels / sample IDs are matched to the column names of x; unnamed ones are
# taken in column order. A named vector whose names do not match is an error, not a
# silent reordering.
.align_to_columns <- function(v, x, what) {
  if (is.null(v)) return(NULL)
  if (length(v) != ncol(x)) stop(what, " needs one value per column of x.", call. = FALSE)
  nm <- names(v)
  if (is.null(nm)) return(v)
  cn <- colnames(x)
  if (is.null(cn)) stop(what, " has names but x has no column names to match them to.", call. = FALSE)
  if (anyDuplicated(nm) || !setequal(nm, cn)) {
    stop("The names of ", what, " do not match the column names of x (",
         sum(!cn %in% nm), " columns without a value). Name them by colnames(x), or drop the names ",
         "to use column order.", call. = FALSE)
  }
  v[match(cn, nm)]
}
