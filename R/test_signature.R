#' Test whether the studies share a consistent signature
#'
#' [derive_signature()] always returns genes: with many studies, plenty of
#' genes pass its direction filter by chance (about 29 % with 8 studies and
#' the 75 % filter). `test_signature()` asks whether the studies agree more
#' than chance, using the DE tables only. It has two parts.
#'
#' **1. Agreement between studies (the test).** For every pair of studies,
#' the Spearman correlation of their signed statistics (the `stat` column, or
#' sign(log fold change) x -log10 p-value) over the genes measured in both;
#' the statistic is the mean over all pairs. The null flips the signs of all
#' fold changes of a subset of studies. This keeps everything about each study
#' (its DE genes, its p-value distribution, the correlation between genes) and
#' destroys only the agreement between studies. With `families`, studies of
#' one family (sharing controls) are flipped together, pairs within a family
#' are left out, and every pair of families weighs the same: the statistic is
#' the mean correlation between families, so a family with many tables does
#' not count more. Without `families` it is the plain mean over all pairs, as
#' before. With `k` studies (or
#' families) there are `2^(k - 1)` distinct flip patterns; up to `max_exact`
#' studies all are enumerated, beyond that `n_flip` are sampled. The p-value is
#' the share of patterns, the observed one included, with a statistic at least
#' as large as observed. Its smallest possible value is `1 / 2^(k - 1)`: 0.125
#' for 4 studies, 0.0625 for 5 and 0.031 for 6. So **at least 6 studies (or
#' families) are needed** for p < 0.05. The number of genes that pass the
#' detection and direction filters of [derive_signature()] is reported under the
#' same flips, as an estimate of how many passing genes agree by chance; it is
#' not used for the verdict.
#'
#' **2. Held-out concordance (leave one study out).** For each study (or
#' family), the signature is derived from the other studies with the same
#' arguments, and its top `n_top` genes are checked in the left-out study's DE
#' table: the AUROC of the left-out signed statistic between the signature's
#' up- and down-genes (0.5: no agreement, 1: every up-gene above every
#' down-gene), and the share of genes changed in the consensus direction. The
#' null is `n_random` random gene sets with the same numbers of up- and
#' down-genes, drawn from the genes that pass the detection filter in the other
#' studies, each with its majority direction there (both weighted by family,
#' as in [derive_signature()]). It asks whether the
#' signature agrees with the left-out study better than gene sets selected the
#' same way but without the consistency filter. The folds share studies, so
#' their p-values are not combined. With `families`, a family is left out as
#' a whole, and `held_out_family` gives one summary per family: the mean AUROC
#' of its tables against the mean of the same random draws. The tables of a
#' family share the random genes of each draw (drawn from the genes measured in
#' all its tables), so related tables do not narrow the family's null and a
#' copy of a table leaves the family result unchanged. A fold without a
#' result (no signature without it, top genes in one direction only, too few
#' genes for the random sets) says why in `status`; it is not counted as a
#' failed replication.
#'
#' **Verdict.** "yes" when part 1 has p < `alpha` and the held-out AUROC beats
#' the random sets (p < `alpha`) in more than half of the left-out studies (or
#' families) that could be evaluated; "partly" when only part 1 is
#' significant; "no" when part 1 is not significant; "undetermined" when there
#' are too few studies (or families) for part 1 to reach p < `alpha` (6 for
#' 0.05, 8 for 0.01; part 2 is still reported), or when no fold could be
#' evaluated.
#'
#' A "yes" means that the studies agree in direction more than chance; it
#' cannot tell the phenotype from anything else the studies share (dissociation
#' stress, laboratory, sex). Studies that share a control group should be
#' grouped with `families`.
#'
#' @param de_list A named list of DE tables, as for [derive_signature()].
#' @param n_top Size of the top list checked in part 2 (42 as published).
#' @param n_random Random gene sets per left-out study in part 2.
#' @param alpha Significance level of the verdict.
#' @param max_exact Up to this many studies (or families), all flip patterns
#'   are enumerated; beyond, `n_flip` are sampled.
#' @param n_flip Flip patterns sampled when there are more than `max_exact`
#'   studies.
#' @param seed Random seed (part 2, and part 1 when patterns are sampled).
#' @param ... Passed to [derive_signature()] (e.g. `gene_universe`,
#'   `method = "meta"`, `families`, the filters) and to [read_de()].
#' @return An object of class `sigsemble_test`, a list with
#'   * `agreement`: per statistic (mean pairwise correlation, genes passing the
#'     filters) the observed value, the null mean, SD and 95 % quantile, and the
#'     p-value;
#'   * `held_out`: per left-out study its family, the genes in the signature
#'     without it, the up- and down-genes found in its table, the AUROC, the
#'     concordant share, the random-set mean and 2.5-97.5 % range, the p-value,
#'     and `status` ("ok", or why there is no p-value);
#'   * `held_out_family`: with `families`, one row per family (mean AUROC over
#'     its tables, random mean, p-value); `NULL` otherwise;
#'   * `pairwise`: the matrix of pairwise correlations;
#'   * `null`: the two statistics of part 1 under every sign-flip pattern (the
#'     observed one excluded), for [plot.sigsemble_test()];
#'   * `verdict` and `params`.
#'
#'   `plot()` shows part 1 against its null and part 2 per left-out study.
#' @examples
#' sim <- simulate_signature_data(n_studies = 6, seed = 1)
#' test_signature(sim$de_list, n_top = 20, n_random = 200, seed = 1)
#' # no shared signature: each study has its own DE genes
#' null <- simulate_signature_data(n_studies = 6, shared = FALSE, seed = 1)
#' test_signature(null$de_list, n_top = 20, n_random = 200, seed = 1)
#' @export
test_signature <- function(de_list, n_top = 42, n_random = 1000, alpha = 0.05, max_exact = 12,
                           n_flip = 10000, seed = NULL, ...) {
  if (!is.list(de_list) || is.data.frame(de_list) || length(de_list) < 2L) {
    stop("de_list must be a list of at least 2 DE tables.", call. = FALSE)
  }
  if (is.null(names(de_list))) names(de_list) <- paste0("study", seq_len(length(de_list)))
  dots <- list(...)
  read_names <- setdiff(names(formals(read_de)), "x")
  read_args <- dots[names(dots) %in% read_names]
  derive_args <- dots[!names(dots) %in% read_names]
  de <- lapply(de_list, function(d) do.call(read_de, c(list(d), read_args)))
  if (!is.null(seed)) set.seed(seed)

  k <- length(de)
  families <- derive_args$families
  if (is.null(families)) families <- names(de)
  if (length(families) != k) stop("families needs one label per DE table (", k, ").", call. = FALSE)
  families <- as.character(families)
  if (anyNA(families)) stop("families must not contain NA.", call. = FALSE)
  units <- unique(families)
  n_units <- length(units)
  unit_of <- match(families, units)
  grouped <- n_units < k
  if (n_units < 3L) {
    stop("test_signature() needs at least 3 studies (or families); ", n_units, " given.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !(alpha > 0 && alpha < 1)) {
    stop("alpha must be one number in (0, 1).", call. = FALSE)
  }
  p_floor <- 1 / 2^(n_units - 1)
  # fewest units for which the exact sign-flip p-value can fall below alpha (6 for 0.05)
  min_units <- floor(log2(1 / alpha)) + 2L
  if (n_units < min_units) {
    warning("With ", n_units, " studies (or families) the smallest possible p-value of the ",
            "agreement test is ", signif(p_floor, 2), ": it cannot reach p < ", alpha, " below ",
            min_units, ".", call. = FALSE)
  }
  frac_det <- if (is.null(derive_args$min_frac_detected)) 0.75 else derive_args$min_frac_detected
  frac_con <- if (is.null(derive_args$min_frac_consistent)) 0.75 else derive_args$min_frac_consistent
  # the full signature once: invalid arguments stop here, instead of failing every fold silently
  # (no gene passing the filters is a result, not an error)
  tryCatch(suppressWarnings(do.call(derive_signature, c(list(de), derive_args))), error = function(e) {
    if (!grepl("No gene passed", conditionMessage(e))) stop(conditionMessage(e), call. = FALSE)
  })

  genes <- Reduce(union, lapply(de, function(d) d$gene))
  if (!is.null(derive_args$gene_universe)) genes <- genes[genes %in% derive_args$gene_universe]
  column <- function(col) {
    m <- vapply(de, function(d) d[[col]][match(genes, d$gene)], numeric(length(genes)))
    matrix(m, nrow = length(genes), dimnames = list(genes, names(de)))
  }
  lfc <- column("lfc")
  signed <- .signed_statistic(de, genes)

  # ---- part 1: agreement between studies under sign flips ------------------------------------
  # detection as in derive_signature(): the column it ranks by (p-value, statistic or, for
  # "meta", the fold change), counted per family
  w <- 1 / as.vector(table(families)[families])
  meth <- if (is.null(derive_args$method)) "rank" else derive_args$method[1]
  det_col <- if (meth == "meta") "lfc" else if (identical(derive_args$rank_by, "stat")) "stat" else "pvalue"
  measured <- as.vector((!is.na(column(det_col)) + 0) %*% w) >= frac_det * n_units - 1e-9
  if (!any(measured)) stop("No gene passed the detection filter.", call. = FALSE)
  pairwise <- suppressWarnings(stats::cor(signed[measured, , drop = FALSE], method = "spearman",
                                          use = "pairwise.complete.obs"))
  n_pairs_undefined <- sum(is.na(pairwise[upper.tri(pairwise)]))
  if (n_pairs_undefined) {
    warning(n_pairs_undefined, " study pairs have no defined correlation (constant statistics or ",
            "too few shared genes); they count as 0.", call. = FALSE)
  }
  pairwise[is.na(pairwise)] <- 0
  upper <- which(upper.tri(pairwise), arr.ind = TRUE)
  # pairs within a family are left out; every pair of families weighs the same, so the
  # statistic is the mean correlation between families (equal to the plain mean of all
  # pairs when every study is its own family)
  pair_w <- ifelse(unit_of[upper[, 1]] == unit_of[upper[, 2]], 0,
                   w[upper[, 1]] * w[upper[, 2]])
  pair_w <- pair_w / sum(pair_w)
  exact <- n_units <= max_exact
  if (exact) {
    flips <- as.matrix(expand.grid(rep(list(c(1, -1)), n_units - 1L)))
    flips <- cbind(1, flips)                       # first unit fixed: a global flip changes nothing
  } else {
    flips <- rbind(1, matrix(sample(c(1, -1), n_flip * n_units, replace = TRUE), n_flip))
  }
  dimnames(flips) <- NULL
  g <- flips[, unit_of, drop = FALSE]               # patterns x studies
  corr_null <- as.vector(((g[, upper[, 1], drop = FALSE] * g[, upper[, 2], drop = FALSE]) *
                            matrix(pairwise[upper], nrow(g), nrow(upper), byrow = TRUE)) %*% pair_w)
  # as in derive_signature(): each study weighs 1 / family size, thresholds count families
  # (every weight is 1 and the threshold counts studies when there are no families)
  s <- sign(lfc[measured, , drop = FALSE])
  pos <- sweep((!is.na(s) & s > 0) + 0, 2, w, "*")
  neg <- sweep((!is.na(s) & s < 0) + 0, 2, w, "*")
  plus <- t(g > 0) + 0
  minus <- t(g < 0) + 0
  n_pos <- pos %*% plus + neg %*% minus            # genes x patterns, after flipping
  n_neg <- neg %*% plus + pos %*% minus
  thr <- frac_con * n_units - 1e-9
  count_null <- colSums(n_pos >= thr | n_neg >= thr)
  pval <- function(null) {
    if (exact) mean(null >= null[1] - 1e-12) else (sum(null[-1] >= null[1] - 1e-12) + 1) / length(null)
  }
  agreement <- data.frame(
    statistic = c("mean pairwise correlation", "genes passing the filters"),
    observed = c(corr_null[1], count_null[1]),
    null_mean = c(mean(corr_null[-1]), mean(count_null[-1])),
    null_sd = c(stats::sd(corr_null[-1]), stats::sd(count_null[-1])),
    null_q95 = c(stats::quantile(corr_null[-1], 0.95, names = FALSE),
                 stats::quantile(count_null[-1], 0.95, names = FALSE)),
    p_value = c(pval(corr_null), pval(count_null)),
    stringsAsFactors = FALSE
  )

  # ---- part 2: held-out concordance, leave one study (family) out ----------------------------
  rand_by_study <- list()
  held_out <- do.call(rbind, lapply(seq_len(n_units), function(u) {
    out_idx <- which(unit_of == u)
    a <- derive_args
    if (!is.null(a$families)) a$families <- a$families[-out_idx]
    err <- NULL
    sig <- tryCatch(suppressWarnings(do.call(derive_signature, c(list(de[-out_idx]), a))),
                    error = function(e) { err <<- conditionMessage(e); NULL })
    # random pool as the signature: coverage and majority direction weighted by family
    others <- setdiff(seq_len(k), out_idx)
    wo <- 1 / as.vector(table(families[others])[families[others]])
    n_fam_o <- length(unique(families[others]))
    pool_ok <- as.vector((!is.na(column(det_col)[, others, drop = FALSE]) + 0) %*% wo) >=
      frac_det * n_fam_o - 1e-9
    so <- sign(lfc[, others, drop = FALSE]); so[is.na(so)] <- 0
    pool_dir <- sign(as.vector(so %*% wo))
    pool_dir[pool_dir == 0] <- NA
    names(pool_ok) <- names(pool_dir) <- genes
    # a family with several tables: one set of random genes per draw for all its tables
    draws <- if (length(out_idx) > 1L && !is.null(sig)) {
      .family_draws(sig, n_top, signed[, out_idx, drop = FALSE], pool_ok, pool_dir, n_random)
    }
    do.call(rbind, lapply(out_idx, function(j) {
      r <- .held_out_row(names(de)[j], sig, n_top, signed[, j], lfc[, j], pool_ok, pool_dir, n_random, err,
                         draws = draws, multi_table = length(out_idx) > 1L)
      rand_by_study[[names(de)[j]]] <<- attr(r, "random")
      attr(r, "random") <- NULL
      cbind(r[1], family = units[u], r[-1])
    }))
  }))
  rownames(held_out) <- NULL
  held_out_family <- if (grouped) .held_out_family(held_out, rand_by_study, units) else NULL

  # the verdict counts families (one summary each) and only folds with a result
  rep_tab <- if (grouped) held_out_family else held_out
  n_eval <- sum(!is.na(rep_tab$p_value))
  n_rep <- sum(rep_tab$p_value < alpha, na.rm = TRUE)
  n_na <- nrow(rep_tab) - n_eval
  unit_word <- if (grouped) "families" else "studies"
  p1 <- agreement$p_value[1]
  verdict <- if (n_units < min_units) {
    paste0("undetermined: ", n_units, " studies (or families); the agreement test needs at least ",
           min_units, " for alpha = ", alpha)
  } else if (p1 >= alpha) {
    "no: the studies do not agree more than chance"
  } else if (n_eval == 0L) {
    paste0("undetermined: the studies agree overall, but no left-out ", unit_word,
           " could be evaluated (see held_out$status)")
  } else if (n_rep > n_eval / 2) {
    paste0("yes: the studies agree, and the signature replicates in ", n_rep, " of ", n_eval,
           " left-out ", unit_word)
  } else {
    paste0("partly: the studies agree overall, but the top genes replicate in only ", n_rep, " of ",
           n_eval, " left-out ", unit_word)
  }
  if (n_na > 0L && n_eval > 0L) {
    verdict <- paste0(verdict, " (", n_na, " not evaluable, see held_out$status)")
  }
  structure(list(agreement = agreement, held_out = held_out, held_out_family = held_out_family,
                 pairwise = pairwise, verdict = verdict,
                 null = list(correlation = corr_null[-1], genes_passing = count_null[-1]),
                 params = list(n_studies = k, n_units = n_units, n_top = n_top, n_random = n_random,
                               alpha = alpha, min_units = min_units, exact = exact,
                               n_patterns = nrow(flips), p_floor = p_floor, min_frac_detected = frac_det,
                               min_frac_consistent = frac_con, n_genes_tested = sum(measured),
                               n_pairs_undefined = n_pairs_undefined, method = meth)),
            class = "sigsemble_test")
}

# One held-out summary per family: the mean AUROC over its tables against the mean of the
# same random draws (draw r of every table), so families with several tables count once.
.held_out_family <- function(held_out, rand_by_study, units) {
  do.call(rbind, lapply(units, function(f) {
    h <- held_out[held_out$family == f, , drop = FALSE]
    ok <- !is.na(h$auroc) & !is.na(h$p_value)
    out <- data.frame(family = f, n_tables = nrow(h), n_tables_evaluated = sum(ok),
                      auroc = NA_real_, random_mean = NA_real_, p_value = NA_real_,
                      status = if (any(ok)) "ok" else h$status[1], stringsAsFactors = FALSE)
    if (!any(ok)) return(out)
    rr <- do.call(cbind, rand_by_study[h$study[ok]])
    auc <- mean(h$auroc[ok])
    rm <- rowMeans(rr)
    out$auroc <- auc
    out$random_mean <- mean(rm)
    out$p_value <- (sum(rm >= auc) + 1) / (length(rm) + 1)
    out
  }))
}

# genes x studies matrix of signed statistics: the DE statistic where the table has one,
# else sign(lfc) * -log10(p)
.signed_statistic <- function(de, genes) {
  m <- vapply(de, function(d) {
    i <- match(genes, d$gene)
    if (!all(is.na(d$stat))) return(d$stat[i])
    sign(d$lfc[i]) * -log10(pmax(d$pvalue[i], 1e-300))
  }, numeric(length(genes)))
  matrix(m, nrow = length(genes), dimnames = list(genes, names(de)))
}

# AUROC of x (up-genes) against y (down-genes); NA if either is empty
.auroc_xy <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (!length(x) || !length(y)) return(NA_real_)
  r <- rank(c(x, y))
  (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
}

# Random gene sets shared by the tables of one left-out family. Each draw takes as many up- and
# down-genes as the table with the most evaluable top genes, from the pool genes measured in
# every table of the family; a table uses the first n_up and n_down of them. The tables of a
# family are then compared with the same random genes, so a copy of a table adds nothing to the
# family null. Returns NULL when the pool is too small (the tables then report it).
.family_draws <- function(sig, n_top, s_fam, pool_ok, pool_dir, n_random) {
  top <- utils::head(sig, n_top)
  n_up <- n_down <- 0L
  for (j in seq_len(ncol(s_fam))) {
    s <- s_fam[, j]
    t <- top[top$gene %in% names(s) & !is.na(s[top$gene]), , drop = FALSE]
    n_up <- max(n_up, sum(t$direction > 0))
    n_down <- max(n_down, sum(t$direction < 0))
  }
  ok <- pool_ok & !is.na(pool_dir) & rowSums(is.na(s_fam)) == 0
  pool_up <- names(pool_ok)[ok & pool_dir > 0]
  pool_down <- names(pool_ok)[ok & pool_dir < 0]
  if (length(pool_up) < n_up || length(pool_down) < n_down) return(NULL)
  lapply(seq_len(n_random), function(r) list(up = sample(pool_up, n_up), down = sample(pool_down, n_down)))
}

# One left-out table. `status` says why a fold has no p-value ("ok" when it has one);
# the random AUROCs are returned in attribute "random" for the family summary. `draws`, for a
# family with several tables, holds the random genes shared by its tables (.family_draws()).
.held_out_row <- function(study, sig, n_top, s_j, lfc_j, pool_ok, pool_dir, n_random, err = NULL,
                          draws = NULL, multi_table = FALSE) {
  empty <- data.frame(study = study, n_genes_signature = 0L, n_up = NA_integer_, n_down = NA_integer_,
                      auroc = NA_real_, concordance = NA_real_, random_mean = NA_real_,
                      random_q025 = NA_real_, random_q975 = NA_real_, p_value = NA_real_,
                      status = "ok", stringsAsFactors = FALSE)
  if (is.null(sig)) {
    empty$status <- paste0("no signature without this study: ", if (is.null(err)) "error" else err)
    return(empty)
  }
  top <- utils::head(sig, n_top)
  top <- top[top$gene %in% names(s_j) & !is.na(s_j[top$gene]), , drop = FALSE]
  up <- top$gene[top$direction > 0]
  down <- top$gene[top$direction < 0]
  empty$n_genes_signature <- nrow(sig)
  empty$n_up <- length(up)
  empty$n_down <- length(down)
  if (!nrow(top)) {
    empty$status <- "no top gene measured in this table"
    return(empty)
  }
  auc <- .auroc_xy(s_j[up], s_j[down])
  empty$concordance <- mean(sign(lfc_j[top$gene]) == top$direction, na.rm = TRUE)
  if (is.na(auc)) {
    empty$status <- "top genes in one direction only: no AUROC (see concordance)"
    return(empty)
  }
  empty$auroc <- auc
  if (!is.null(draws)) {
    rand <- vapply(draws, function(d) {
      .auroc_xy(s_j[d$up[seq_len(length(up))]], s_j[d$down[seq_len(length(down))]])
    }, numeric(1))
  } else if (multi_table) {
    empty$status <- "too few genes measured in all tables of the family for the random sets"
    return(empty)
  } else {
    ok <- pool_ok & !is.na(s_j) & !is.na(pool_dir)
    pool_up <- names(s_j)[ok & pool_dir > 0]
    pool_down <- names(s_j)[ok & pool_dir < 0]
    if (length(pool_up) < length(up) || length(pool_down) < length(down)) {
      empty$status <- "too few genes for the random sets"
      return(empty)
    }
    rand <- vapply(seq_len(n_random), function(r) {
      .auroc_xy(s_j[sample(pool_up, length(up))], s_j[sample(pool_down, length(down))])
    }, numeric(1))
  }
  empty$random_mean <- mean(rand)
  empty$random_q025 <- stats::quantile(rand, 0.025, names = FALSE)
  empty$random_q975 <- stats::quantile(rand, 0.975, names = FALSE)
  empty$p_value <- (sum(rand >= auc) + 1) / (length(rand) + 1)
  attr(empty, "random") <- rand
  empty
}

#' @export
print.sigsemble_test <- function(x, digits = 3, ...) {
  p <- x$params
  cat("<sigsemble_test> ", p$n_studies, " studies", sep = "")
  if (p$n_units != p$n_studies) cat(" in ", p$n_units, " families", sep = "")
  cat(", ", p$n_genes_tested, " genes\n\n", sep = "")
  cat("1. Agreement between studies (", if (p$exact) "all " else "", p$n_patterns,
      " sign-flip patterns; smallest possible p ", signif(p$p_floor, 2), "):\n", sep = "")
  a <- x$agreement
  num <- vapply(a, is.numeric, logical(1))
  a[num] <- lapply(a[num], signif, digits)
  print(a, row.names = FALSE)
  cat("\n2. Held-out concordance (top ", p$n_top, " genes, ", p$n_random, " random gene sets):\n", sep = "")
  h <- x$held_out
  if (all(h$status == "ok")) h$status <- NULL
  if (identical(h$family, h$study)) h$family <- NULL
  num <- vapply(h, is.numeric, logical(1))
  h[num] <- lapply(h[num], signif, digits)
  print(h, row.names = FALSE)
  if (!is.null(x$held_out_family)) {
    cat("\nPer family (mean AUROC of its tables; the verdict counts these):\n")
    f <- x$held_out_family
    num <- vapply(f, is.numeric, logical(1))
    f[num] <- lapply(f[num], signif, digits)
    print(f, row.names = FALSE)
  }
  cat("\nConsistent signature: ", x$verdict, " (alpha = ", p$alpha, ")\n", sep = "")
  invisible(x)
}
