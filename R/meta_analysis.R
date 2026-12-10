# Random-effects meta-analysis of fold changes, vectorised over genes.
# Adapted from Pavel Grobushkin's 12_random_effects_NDS_signature.R
# (github.com/PavelGrobushkin/NeuronalDamageScore; MIT License, Copyright (c) 2026
# Pavel Grobushkin): the family step and the
# DerSimonian-Laird estimator follow that script; REML, Paule-Mandel, Knapp-Hartung
# (truncated, test = "adhoc") and the I^2 definition follow metafor::rma(), against which
# the tests check.

# Collapse studies that share a control group into one effect per family: the mean
# fold change of the family's studies, with the variance of a mean of estimates that
# correlate by `rho` (Gleser & Olkin): v = [sum s^2 + rho((sum s)^2 - sum s^2)] / m^2.
# lfc, se: genes x studies with NA where a gene is missing. Returns genes x families.
.collapse_families <- function(lfc, se, families, rho) {
  fam <- unique(families)
  if (length(fam) == ncol(lfc)) {
    return(list(y = lfc[, match(fam, families), drop = FALSE],
                v = se[, match(fam, families), drop = FALSE]^2))
  }
  ok <- !is.na(lfc) & !is.na(se)
  per_family <- function(m) {
    s <- vapply(fam, function(f) rowSums(m[, families == f, drop = FALSE], na.rm = TRUE),
                numeric(nrow(m)))
    matrix(s, nrow(m), dimnames = list(rownames(lfc), fam))
  }
  m <- per_family(ok)
  se[!ok] <- NA
  lfc[!ok] <- NA
  s1 <- per_family(se)
  s2 <- per_family(se^2)
  y <- per_family(lfc) / m
  v <- (s2 + rho * (s1^2 - s2)) / m^2
  y[m == 0] <- NA
  v[m == 0] <- NA
  list(y = y, v = v)
}

# Pooled effect for a given tau2 (vector over genes); NA cells of y/v are skipped.
.re_pool <- function(y, v, tau2) {
  w <- 1 / (v + tau2)
  sw <- rowSums(w, na.rm = TRUE)
  theta <- rowSums(w * y, na.rm = TRUE) / sw
  list(w = w, sw = sw, theta = theta)
}

# tau^2 per gene. "DL": DerSimonian-Laird (closed form). "PM": Paule-Mandel, the tau2 at
# which the generalised Q equals k - 1 (bisection). "REML": Fisher scoring as in metafor.
.tau2 <- function(y, v, k, method, max_iter = 100, tol = 1e-10) {
  fe <- .re_pool(y, v, 0)
  q_fe <- rowSums(fe$w * (y - fe$theta)^2, na.rm = TRUE)
  c_dl <- fe$sw - rowSums(fe$w^2, na.rm = TRUE) / fe$sw
  tau2 <- pmax(0, (q_fe - (k - 1)) / c_dl)
  tau2[k < 2] <- 0
  multi <- k >= 2
  if (method == "DL" || !any(multi)) return(tau2)

  if (method == "PM") {
    q_gen <- function(t2) {
      p <- .re_pool(y, v, t2)
      rowSums(p$w * (y - p$theta)^2, na.rm = TRUE)
    }
    pos <- multi & q_fe > k - 1
    lo <- rep(0, length(k))
    hi <- pmax(1, 10 * apply(y, 1, stats::var, na.rm = TRUE), na.rm = TRUE)
    while (any(grow <- pos & q_gen(hi) > k - 1)) hi[grow] <- hi[grow] * 10
    for (i in seq_len(max_iter)) {
      mid <- (lo + hi) / 2
      above <- q_gen(mid) > k - 1
      lo <- ifelse(pos & above, mid, lo)
      hi <- ifelse(pos & !above, mid, hi)
      if (max(hi[pos] - lo[pos], 0) < tol) break
    }
    return(ifelse(pos, (lo + hi) / 2, 0))
  }

  # REML: Fisher scoring on tau2, step-halving to stay >= 0 (metafor's algorithm).
  for (i in seq_len(max_iter)) {
    p <- .re_pool(y, v, tau2)
    w2 <- p$w^2
    # P = W - W 1 1' W / sum(W); score and information of the restricted likelihood
    r <- y - p$theta
    trace_p <- p$sw - rowSums(w2, na.rm = TRUE) / p$sw
    py <- p$w * r
    score <- rowSums(py^2, na.rm = TRUE) - trace_p
    trace_pp <- rowSums(w2, na.rm = TRUE) - 2 * rowSums(p$w^3, na.rm = TRUE) / p$sw +
      rowSums(w2, na.rm = TRUE)^2 / p$sw^2
    step <- score / trace_pp
    step[!multi | !is.finite(step)] <- 0
    new <- tau2 + step
    while (any(neg <- new < 0)) {
      step[neg] <- step[neg] / 2
      new <- tau2 + step
      new[abs(step) < tol] <- pmax(0, new[abs(step) < tol])
    }
    done <- max(abs(new - tau2)) < tol
    tau2 <- new
    if (done) break
  }
  tau2
}

# Random-effects summary per gene (rows of y/v). Returns a data.frame with the pooled
# effect, its SE, tau2, I2, the p-value, the lower confidence bound of |effect| and
# the number of families k.
.meta_analysis <- function(y, v, tau2_method = "REML", knapp_hartung = TRUE, level = 0.95) {
  y[is.na(v)] <- NA
  v[is.na(y)] <- NA
  k <- rowSums(!is.na(y))
  tau2 <- .tau2(y, v, k, tau2_method)
  p <- .re_pool(y, v, tau2)
  se <- sqrt(1 / p$sw)
  # I^2 as in metafor: tau2 / (tau2 + typical within-study variance)
  w0 <- 1 / v
  sw0 <- rowSums(w0, na.rm = TRUE)
  s2 <- (k - 1) * sw0 / (sw0^2 - rowSums(w0^2, na.rm = TRUE))
  i2 <- ifelse(k >= 2, 100 * tau2 / (tau2 + s2), NA_real_)
  if (knapp_hartung) {
    # truncated at 1, so the adjustment never makes the SE smaller (metafor test = "adhoc")
    q_kh <- pmax(1, rowSums(p$w * (y - p$theta)^2, na.rm = TRUE) / (k - 1))
    se <- ifelse(k >= 2, se * sqrt(q_kh), se)
    df <- pmax(k - 1, 1)
    crit <- ifelse(k >= 2, stats::qt(1 - (1 - level) / 2, df), stats::qnorm(1 - (1 - level) / 2))
    pval <- ifelse(k >= 2, 2 * stats::pt(-abs(p$theta / se), df), 2 * stats::pnorm(-abs(p$theta / se)))
  } else {
    crit <- stats::qnorm(1 - (1 - level) / 2)
    pval <- 2 * stats::pnorm(-abs(p$theta / se))
  }
  data.frame(
    effect = p$theta, se = se, tau2 = tau2, i2 = i2, pvalue = pval,
    lower = pmax(0, abs(p$theta) - crit * se), k = k,
    row.names = rownames(y)
  )
}
