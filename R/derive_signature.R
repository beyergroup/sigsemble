#' Derive a consensus signature from several DE tables
#'
#' Two methods combine the studies:
#'
#' **`method = "rank"`** (default) is a port of `damage_signature.func()`
#' (Padvitski, Unger Avila et al., `SharedFunctions.R`, HepatocyteDamageScore
#' commit 376b3d2). With the default arguments it reproduces the published PDS
#' and HDS gene rankings.
#' 1. Gene universe: the union of genes in all tables, restricted to
#'    `gene_universe` if given (e.g. genes expressed in the target cell type,
#'    see [expressed_genes()]).
#' 2. Keep genes with a p-value in at least `min_frac_detected` of the studies.
#' 3. Keep genes whose fold change has the same sign in at least
#'    `min_frac_consistent` of the studies.
#' 4. Rank the remaining genes within each study (rank 1 = smallest p-value, or
#'    largest |stat| with `rank_by = "stat"`).
#' 5. Average (or take the median of) the ranks across studies; direction is
#'    the sign of the mean fold-change sign (+1 up, -1 down in disease).
#'
#' `missing_rank = "bottom"` (default, as published) gives a gene that is
#' missing from a study the bottom ranks of that study (R's `rank()` with
#' `na.last = TRUE`); `"na"` ignores that study for the gene instead.
#'
#' With `families`, studies of one family (e.g. several arms of one
#' experiment, or several contrasts of one dataset) share one vote: each study
#' gets the weight `1 / (number of studies in its family)`, so every family
#' weighs 1. The filters of steps 2 and 3 then count weighted studies against
#' fractions of the number of families, step 5 uses the weighted mean (or
#' weighted median) rank, and the direction is the sign of the weighted mean
#' fold-change sign. A gene measured in one of the two studies of a family
#' counts as half a family. Without `families` (default) every study is its
#' own family and the result is exactly the published one.
#'
#' **`method = "meta"`** pools the fold changes themselves in a random-effects
#' meta-analysis per gene, adapted from Pavel Grobushkin's Neuronal Damage
#' Score code. It needs the standard error of every fold change (see
#' [read_de()]).
#' 1. Gene universe as above. Estimates with a missing fold change, standard
#'    error or p-value are dropped.
#' 2. Studies that share a control group can be grouped with `families`. Each
#'    family becomes one estimate, the mean fold change of its studies, whose
#'    variance accounts for the shared controls (correlation `rho`; 0.5 for
#'    two arms against one balanced control group).
#' 3. Keep genes measured in at least `min_frac_detected` of the families, and
#'    with the same sign in at least `min_frac_consistent` of the families in
#'    which they were measured.
#' 4. Per gene, the pooled log fold change `effect` weights each family by
#'    `1 / (v + tau2)`, where `v` is its sampling variance and `tau2` the
#'    between-family variance of the true effect. With
#'    `knapp_hartung = TRUE` the standard error and p-value use the
#'    Knapp-Hartung adjustment (t distribution with k - 1 degrees of freedom),
#'    recommended for few studies. Its scaling factor is truncated at 1, so the
#'    adjusted standard error is never smaller than the plain one.
#' 5. Genes are ordered by `lower`, the lower bound of the 95 % confidence
#'    interval of `|effect|`. It is small for a small, an imprecise or an
#'    inconsistent effect. Ties (`lower = 0`) are ordered by p-value.
#'
#' The estimates equal `metafor::rma(yi, vi, method = tau2_method, test =
#' "adhoc")` (or `test = "z"` without Knapp-Hartung) per gene, computed for
#' all genes at once.
#'
#' @param de_list A named list of DE tables, one per study or disease model:
#'   raw tool output or [read_de()] output. Raw tables are passed through
#'   [read_de()] with `...`.
#' @param gene_universe Optional character vector of genes to consider.
#' @param method `"rank"` (default, as published) or `"meta"`.
#' @param rank_by `"pvalue"` (default, as published) or `"stat"`; `"rank"`
#'   only.
#' @param min_frac_detected,min_frac_consistent Fractions of studies (0.75 as
#'   published), or of families when `families` is given. For `"meta"`, the
#'   sign is counted over the families in which the gene was measured.
#' @param rank_summary `"mean"` (default) or `"median"`: the column that orders
#'   the signature; `"rank"` only.
#' @param missing_rank `"bottom"` (default) or `"na"`; `"rank"` only.
#' @param families A vector with one family label per element of `de_list`.
#'   `"meta"`: studies with the same label share a control group and are
#'   collapsed into one estimate. `"rank"`: studies with the same label share
#'   one vote (weights `1 / family size`). Default: every study is its own
#'   family.
#' @param rho `"meta"` only: correlation of the fold changes of studies in one
#'   family (default 0.5).
#' @param tau2_method `"meta"` only: estimator of the between-study variance,
#'   `"REML"` (default), `"DL"` (DerSimonian-Laird, as in the NDS code) or
#'   `"PM"` (Paule-Mandel).
#' @param knapp_hartung `"meta"` only: Knapp-Hartung adjustment (default
#'   `TRUE`).
#' @param se_from_pvalue `"meta"` only: for tables without a standard error
#'   (edgeR, Seurat), back-calculate it as `|lfc| / z` with `z` the upper
#'   `p / 2` quantile of the normal distribution. This is an approximation for
#'   two-sided tests (exact only for Wald tests); use reported standard errors
#'   where a table has them. p-values below `1e-300` (including 0) are set to
#'   `1e-300`; at p = 1 the estimate is undefined and dropped. Default `FALSE`:
#'   such tables are an error.
#' @param ... Passed to [read_de()].
#' @return A `sigsemble_signature`: a data.frame ordered by consensus, with the
#'   parameters and study names as attributes. `"rank"`: columns `gene`,
#'   `mean_rank`, `median_rank`, `direction` and `n_studies` (studies in which
#'   the gene was measured), plus `n_families` (families in which it was
#'   measured in at least one study) when `families` is given. `"meta"`: columns `gene`, `effect` (pooled log2
#'   fold change), `se`, `lower`, `tau2`, `i2` (percent of the variation
#'   between families not explained by sampling error), `pvalue`, `fdr`
#'   (Benjamini-Hochberg over the genes that passed the detection filter),
#'   `concordance` (share of families with the majority sign), `direction`,
#'   `n_studies` and `n_families`.
#' @examples
#' sim <- simulate_signature_data(seed = 1)
#' sig <- derive_signature(sim$de_list)
#' sig
#' head(sig)
#' # random-effects meta-analysis instead of rank aggregation
#' sig_meta <- derive_signature(sim$de_list, method = "meta")
#' head(sig_meta)
#' # studies 1 and 2 are two contrasts of one dataset: one vote between them
#' sig_fam <- derive_signature(sim$de_list, families = c("a", "a", "s3", "s4"))
#' head(sig_fam)
#' @export
derive_signature <- function(de_list, gene_universe = NULL, method = c("rank", "meta"),
                             rank_by = c("pvalue", "stat"),
                             min_frac_detected = 0.75, min_frac_consistent = 0.75,
                             rank_summary = c("mean", "median"),
                             missing_rank = c("bottom", "na"), families = NULL, rho = 0.5,
                             tau2_method = c("REML", "DL", "PM"), knapp_hartung = TRUE,
                             se_from_pvalue = FALSE, ...) {
  method <- match.arg(method)
  rank_by <- match.arg(rank_by)
  rank_summary <- match.arg(rank_summary)
  missing_rank <- match.arg(missing_rank)
  tau2_method <- match.arg(tau2_method)
  if (is.data.frame(de_list)) de_list <- list(de_list)
  if (!is.list(de_list) || length(de_list) == 0L) {
    stop("de_list must be a non-empty list of DE tables.", call. = FALSE)
  }
  if (is.null(names(de_list))) names(de_list) <- paste0("study", seq_len(length(de_list)))
  if (length(de_list) == 1L) {
    warning("Only one DE table: the signature is a single-study ranking, not a consensus.",
            call. = FALSE)
  }
  de_list <- lapply(de_list, read_de, ...)

  genes <- Reduce(union, lapply(de_list, function(d) d$gene))
  if (!is.null(gene_universe)) genes <- genes[genes %in% gene_universe]
  column <- function(col) {
    m <- vapply(de_list, function(d) d[[col]][match(genes, d$gene)], numeric(length(genes)))
    matrix(m, nrow = length(genes), dimnames = list(genes, names(de_list)))
  }

  if (method == "meta") {
    out <- .derive_meta(column("lfc"), column("se"), column("pvalue"), families, rho,
                        tau2_method, knapp_hartung, se_from_pvalue,
                        min_frac_detected, min_frac_consistent)
    return(new_signature(out, params = list(
      method = method, min_frac_detected = min_frac_detected,
      min_frac_consistent = min_frac_consistent, tau2_method = tau2_method,
      knapp_hartung = knapp_hartung, rho = rho, se_from_pvalue = se_from_pvalue,
      n_families = length(unique(if (is.null(families)) names(de_list) else families)),
      gene_universe_size = length(gene_universe)
    ), studies = names(de_list)))
  }

  value_col <- if (rank_by == "pvalue") "pvalue" else "stat"
  if (rank_by == "stat" && any(vapply(de_list, function(d) all(is.na(d$stat)), logical(1)))) {
    stop("rank_by = \"stat\" needs a statistic column in every DE table.", call. = FALSE)
  }
  value <- column(value_col)
  lfc <- column("lfc")
  n_st <- ncol(value)
  fam <- .family_weights(families, names(de_list))
  if (!fam$trivial) {
    return(.derive_rank_weighted(value, lfc, fam, rank_by, min_frac_detected, min_frac_consistent,
                                 rank_summary, missing_rank, method, gene_universe, names(de_list)))
  }

  keep <- rowSums(!is.na(value)) >= min_frac_detected * n_st
  value <- value[keep, , drop = FALSE]
  lfc <- lfc[keep, , drop = FALSE]
  keep <- rowSums(lfc > 0, na.rm = TRUE) >= min_frac_consistent * n_st |
    rowSums(lfc < 0, na.rm = TRUE) >= min_frac_consistent * n_st
  value <- value[keep, , drop = FALSE]
  lfc <- lfc[keep, , drop = FALSE]
  if (nrow(value) == 0L) stop("No gene passed the filters.", call. = FALSE)

  if (rank_by == "stat") value <- -abs(value)
  na_last <- if (missing_rank == "bottom") TRUE else "keep"
  ranks <- apply(value, 2, rank, na.last = na_last)
  ranks <- matrix(ranks, nrow = nrow(value), dimnames = dimnames(value))

  out <- data.frame(
    gene = rownames(ranks),
    mean_rank = rowMeans(ranks, na.rm = TRUE),
    median_rank = apply(ranks, 1, stats::median, na.rm = TRUE),
    direction = sign(rowMeans(sign(lfc), na.rm = TRUE)),
    n_studies = rowSums(!is.na(value)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  out <- out[order(out[[paste0(rank_summary, "_rank")]], decreasing = FALSE, na.last = TRUE), ]
  rownames(out) <- NULL

  new_signature(out, params = list(
    method = method, rank_by = rank_by, min_frac_detected = min_frac_detected,
    min_frac_consistent = min_frac_consistent, rank_summary = rank_summary,
    missing_rank = missing_rank, gene_universe_size = length(gene_universe)
  ), studies = names(de_list))
}

# Study weights from family labels: 1 / family size, so that each family weighs 1.
# trivial = every study is its own family (the published, unweighted rule applies).
.family_weights <- function(families, studies) {
  if (is.null(families)) families <- studies
  if (length(families) != length(studies)) {
    stop("families needs one label per DE table (", length(studies), ").", call. = FALSE)
  }
  families <- as.character(families)
  if (anyNA(families)) stop("families must not contain NA.", call. = FALSE)
  size <- as.vector(table(families)[families])
  list(families = families, w = 1 / size, n = length(unique(families)), trivial = all(size == 1L))
}

# weighted median of x with weights w (NAs dropped); equals median() for equal weights
.weighted_median <- function(x, w) {
  ok <- !is.na(x)
  x <- x[ok]; w <- w[ok]
  if (!length(x)) return(NA_real_)
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w)
  i <- which(cw >= 0.5 - 1e-12)[1]
  if (abs(cw[i] - 0.5) < 1e-12 && i < length(x)) (x[i] + x[i + 1]) / 2 else x[i]
}

# method = "rank" with families: steps 2-5 with study weights 1 / family size.
.derive_rank_weighted <- function(value, lfc, fam, rank_by, min_frac_detected, min_frac_consistent,
                                  rank_summary, missing_rank, method, gene_universe, studies) {
  w <- fam$w
  wsum <- function(m) as.vector((m + 0) %*% w)           # weighted count per gene
  keep <- wsum(!is.na(value)) >= min_frac_detected * fam$n - 1e-9
  value <- value[keep, , drop = FALSE]
  lfc <- lfc[keep, , drop = FALSE]
  pos <- !is.na(lfc) & lfc > 0
  neg <- !is.na(lfc) & lfc < 0
  thr <- min_frac_consistent * fam$n - 1e-9
  keep <- wsum(pos) >= thr | wsum(neg) >= thr
  value <- value[keep, , drop = FALSE]
  lfc <- lfc[keep, , drop = FALSE]
  if (nrow(value) == 0L) stop("No gene passed the filters.", call. = FALSE)

  if (rank_by == "stat") value <- -abs(value)
  na_last <- if (missing_rank == "bottom") TRUE else "keep"
  ranks <- apply(value, 2, rank, na.last = na_last)
  ranks <- matrix(ranks, nrow = nrow(value), dimnames = dimnames(value))
  r0 <- ranks
  r0[is.na(r0)] <- 0
  s <- sign(lfc)
  s[is.na(s)] <- 0
  fam_idx <- split(seq_along(fam$families), fam$families)
  measured <- !is.na(value)

  out <- data.frame(
    gene = rownames(ranks),
    mean_rank = wsum(r0 * 1) / wsum(!is.na(ranks)),
    median_rank = vapply(seq_len(nrow(ranks)), function(i) .weighted_median(ranks[i, ], w), numeric(1)),
    direction = sign(as.vector(s %*% w)),
    n_studies = rowSums(measured),
    n_families = rowSums(matrix(vapply(fam_idx, function(j) rowSums(measured[, j, drop = FALSE]) > 0,
                                       logical(nrow(ranks))), nrow = nrow(ranks))),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  out <- out[order(out[[paste0(rank_summary, "_rank")]], decreasing = FALSE, na.last = TRUE), ]
  rownames(out) <- NULL

  new_signature(out, params = list(
    method = method, rank_by = rank_by, min_frac_detected = min_frac_detected,
    min_frac_consistent = min_frac_consistent, rank_summary = rank_summary,
    missing_rank = missing_rank, families = fam$families, n_families = fam$n,
    gene_universe_size = length(gene_universe)
  ), studies = studies)
}

# method = "meta": genes x studies matrices of fold change, SE and p-value -> signature table.
.derive_meta <- function(lfc, se, pval, families, rho, tau2_method, knapp_hartung,
                         se_from_pvalue, min_frac_detected, min_frac_consistent) {
  studies <- colnames(lfc)
  if (is.null(families)) families <- studies
  if (length(families) != length(studies)) {
    stop("families needs one label per DE table (", length(studies), ").", call. = FALSE)
  }
  families <- as.character(families)
  no_se <- colSums(!is.na(se)) == 0
  if (any(no_se)) {
    if (!se_from_pvalue) {
      stop("method = \"meta\" needs standard errors; none in: ",
           paste(studies[no_se], collapse = ", "),
           ". Use DESeq2/limma tables, se_col in read_de(), or se_from_pvalue = TRUE.",
           call. = FALSE)
    }
    # upper tail directly: 1 - p/2 rounds to 1 for p < 1e-16 and gives z = Inf, se = 0
    # p = 0 (numerical zero, e.g. Seurat) would give se = 0: floor it at 1e-300 (z about 37)
    z <- stats::qnorm(pmax(pval[, no_se, drop = FALSE], 1e-300) / 2, lower.tail = FALSE)
    se[, no_se] <- ifelse(z > 1e-8, abs(lfc[, no_se, drop = FALSE]) / z, NA_real_)
  }
  ok <- !is.na(lfc) & !is.na(se) & !is.na(pval) & se > 0
  lfc[!ok] <- NA
  se[!ok] <- NA

  fam <- .collapse_families(lfc, se, families, rho)
  n_fam <- ncol(fam$y)
  k <- rowSums(!is.na(fam$y))
  keep <- k > 0 & k >= min_frac_detected * n_fam
  y <- fam$y[keep, , drop = FALSE]
  v <- fam$v[keep, , drop = FALSE]
  if (nrow(y) == 0L) stop("No gene passed the filters.", call. = FALSE)

  ma <- .meta_analysis(y, v, tau2_method, knapp_hartung)
  ma$fdr <- stats::p.adjust(ma$pvalue, "BH")
  n_up <- rowSums(y > 0, na.rm = TRUE)
  n_down <- rowSums(y < 0, na.rm = TRUE)
  out <- data.frame(
    gene = rownames(y), effect = ma$effect, se = ma$se, lower = ma$lower, tau2 = ma$tau2,
    i2 = ma$i2, pvalue = ma$pvalue, fdr = ma$fdr, concordance = pmax(n_up, n_down) / ma$k,
    direction = sign(ma$effect), n_studies = rowSums(!is.na(lfc[keep, , drop = FALSE])),
    n_families = ma$k, stringsAsFactors = FALSE, row.names = NULL
  )
  out <- out[out$concordance >= min_frac_consistent, , drop = FALSE]
  if (nrow(out) == 0L) stop("No gene passed the filters.", call. = FALSE)
  out <- out[order(-out$lower, out$pvalue), , drop = FALSE]
  rownames(out) <- NULL
  out
}

new_signature <- function(df, params = list(), studies = character()) {
  attr(df, "params") <- params
  attr(df, "studies") <- studies
  attr(df, "created") <- format(Sys.Date())
  class(df) <- c("sigsemble_signature", "data.frame")
  df
}

#' @export
print.sigsemble_signature <- function(x, n = 10, ...) {
  studies <- attr(x, "studies")
  cat("<sigsemble_signature> ", nrow(x), " genes (", sum(x$direction > 0), " up, ",
      sum(x$direction < 0), " down)", sep = "")
  if (length(studies)) cat(" from ", length(studies), " studies", sep = "")
  cat("\n")
  print(utils::head(as.data.frame(x), n), row.names = FALSE)
  if (nrow(x) > n) cat("... ", nrow(x) - n, " more genes\n", sep = "")
  invisible(x)
}

# Accept a sigsemble_signature, or a plain table as published
# (gene_symbol / mean_rank / direction_foldchange).
# Order: rank_summary = NULL keeps the order the signature was derived with (its own
# rank_summary; a plain table is ordered by mean_rank if it has one, else kept as given);
# "mean" or "median" re-orders by that rank column.
as_signature <- function(signature, rank_summary = NULL) {
  if (!is.null(rank_summary)) rank_summary <- match.arg(rank_summary, c("mean", "median"))
  if (!is.data.frame(signature)) stop("signature must be a data.frame.", call. = FALSE)
  if (is.null(rank_summary)) {
    params <- attr(signature, "params")
    # derived here: its own rank (none for method = "meta"); bundled or plain table: mean_rank
    rank_summary <- if (!is.null(params$method)) params$rank_summary else "mean"
  }
  df <- as.data.frame(signature)
  if (!"gene" %in% names(df)) {
    gcol <- intersect(c("gene_symbol", "Gene.Symbol", "symbol", "HumanGeneID"), names(df))
    if (!length(gcol)) stop("signature needs a 'gene' column.", call. = FALSE)
    df$gene <- df[[gcol[1]]]
  }
  if (!"direction" %in% names(df)) {
    if (!"direction_foldchange" %in% names(df)) {
      stop("signature needs a 'direction' column (+1 / -1).", call. = FALSE)
    }
    df$direction <- df$direction_foldchange
  }
  if (!is.null(rank_summary)) {
    rcol <- paste0(rank_summary, "_rank")
    if (rcol %in% names(df)) df <- df[order(df[[rcol]]), , drop = FALSE]
  }
  df$gene <- as.character(df$gene)
  df$direction <- as.numeric(as.character(df$direction))
  bad <- is.na(df$gene) | df$gene == "" | !df$direction %in% c(-1, 1)
  if (any(bad)) {
    stop("signature has ", sum(bad), " rows with a missing gene or a direction other than +1 / -1.",
         call. = FALSE)
  }
  dup <- unique(df$gene[duplicated(df$gene)])
  if (length(dup)) {
    both <- dup[vapply(dup, function(g) length(unique(df$direction[df$gene == g])) > 1, logical(1))]
    if (length(both)) {
      stop("signature lists genes as both up and down: ", paste(utils::head(both, 5), collapse = ", "),
           if (length(both) > 5) ", ..." else "", ".", call. = FALSE)
    }
    warning("signature lists ", length(dup), " genes twice; the first (best-ranked) entry is used.",
            call. = FALSE)
    df <- df[!duplicated(df$gene), , drop = FALSE]
  }
  df
}
