# Base-graphics figures for the main results, in the style of the STAR Protocols reports
# (the figure scripts of the analysis repository of the STAR Protocols paper):
# - groups: control black, experimental orange (colour-blind safe pair), label
#   text in the same hues with the orange darkened; further groups from the report palette;
# - signature solid with filled points, matched random gene sets dotted with open points;
# - per-sample scores as horizontal violins of the cells, the cells as dots, a dark 25-75 % bar and
#   a white median dot; samples of fewer than 20 cells as dots and a dashed box; dashed vertical
#   line: group mean of the sample means;
# - titles bold and left-aligned, a small subtitle that explains the encoding; legends without a box.

.col_control <- "black"
.col_damage <- "#E08214"
.col_control_text <- "black"
.col_damage_text <- "#B35806"
.col_up <- "#E08214"                    # up in the condition: as the experimental group
.col_down <- "#2171B5"                  # down: blue, as in the report palette
.col_random <- "grey45"
.heat_cols <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(41)
.pal_more <- c("#2171B5", "#006D2C", "#54278F", "#A50F15", "#00A6A6", "#9E9AC8", "#74C476")
.control_pattern <- "^(control|ctrl|wt|normal|healthy)$"

# Group colours: the control group black, the first other group orange, further groups from the
# report palette. control = NULL: a group named control/ctrl/wt/normal/healthy, else the first group.
.group_cols <- function(groups, control = NULL, text = FALSE, all_orange = FALSE) {
  lev <- if (is.factor(groups)) levels(droplevels(groups)) else unique(as.character(groups))
  if (is.null(control)) {
    hit <- lev[grepl(.control_pattern, lev, ignore.case = TRUE)]
    control <- if (length(hit)) hit[1] else if (length(lev) > 1) lev[1] else NA
  }
  others <- setdiff(lev, control)
  first <- if (text) .col_damage_text else .col_damage
  cols <- if (all_orange) rep(first, length(others)) else c(first, .pal_more)[seq_along(others)]
  out <- stats::setNames(rep(NA_character_, length(lev)), lev)
  out[others] <- cols
  if (!is.na(control) && control %in% lev) out[control] <- if (text) .col_control_text else .col_control
  out
}

.title <- function(main, sub = NULL) {
  graphics::title(main, adj = 0, line = if (is.null(sub)) 1 else 1.9, cex.main = 1.05)
  if (!is.null(sub)) {
    # shrink a long subtitle to the plot width plus the right margin (down to 0.5). In multi-panel
    # layouts strwidth() underestimates mtext() widths, hence cex / par("cex") (errs on the safe side)
    w <- graphics::strwidth(sub, units = "inches", cex = 0.7 / graphics::par("cex"))
    room <- graphics::par("pin")[1] + graphics::par("mai")[4]
    cex <- max(0.5, min(0.7, 0.7 * room / w))
    graphics::mtext(sub, side = 3, line = 0.5, adj = 0, cex = cex)
  }
}

# left margin (lines) wide enough for axis labels
.label_margin <- function(labels, cex = 0.8, min = 4) {
  w <- max(graphics::strwidth(as.character(labels), units = "inches", cex = cex / graphics::par("cex")), 0)
  max(min, 1 + w / graphics::par("csi"))
}

.panels <- function(n) {
  if (n > 1) return(graphics::par(mfrow = c(1, n)))
  NULL
}

# axis range with room at the top for a legend
.headroom <- function(v, top = 0.3) {
  r <- range(v, na.rm = TRUE)
  r + c(0, top * max(diff(r), 1e-8))
}

#' Plot the test of a shared signature
#'
#' Panel 1: the mean pairwise correlation between the studies (black line)
#' against its sign-flip null (grey histogram). Panel 2: per left-out study, the
#' AUROC of the held-out signature (filled when p < `alpha`) and the 95 % range
#' of random gene sets (dotted). Panel 3 (`which = 3`): the pairwise
#' correlations between the studies.
#'
#' @param x A [test_signature()] result.
#' @param which Panels to draw, from 1 to 3; side by side.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' sim <- simulate_signature_data(n_studies = 6, seed = 1)
#' tst <- test_signature(sim$de_list, n_top = 20, n_random = 200, seed = 1)
#' plot(tst)
#' @export
plot.sigsemble_test <- function(x, which = c(1, 2), ...) {
  which <- intersect(which, 1:3)
  op <- .panels(length(which))
  if (!is.null(op)) on.exit(graphics::par(op))
  for (w in which) switch(w, .plot_test_agreement(x), .plot_test_held_out(x), .plot_test_pairwise(x))
  invisible(x)
}

.plot_test_agreement <- function(x) {
  nl <- x$null$correlation
  if (is.null(nl)) {
    stop("This test_signature() result has no null distribution; rerun test_signature() with the current sigsemble.",
         call. = FALSE)
  }
  obs <- x$agreement$observed[1]
  p <- x$agreement$p_value[1]
  xl <- range(c(nl, obs))
  xl <- xl + c(-1, 1) * 0.05 * diff(xl)
  graphics::hist(nl, breaks = 30, col = "grey85", border = "white", xlim = xl, main = "",
                 xlab = "mean pairwise correlation", ylab = "sign-flip patterns")
  graphics::abline(v = obs, col = "black", lwd = 2)
  .title("Agreement between studies",
         paste0("grey: sign-flip null; line: observed ", signif(obs, 2),
                ", p = ", format.pval(p, digits = 2)))
}

.plot_test_held_out <- function(x) {
  h <- x$held_out[!is.na(x$held_out$auroc), , drop = FALSE]
  if (!nrow(h)) {
    graphics::plot.new()
    .title("Held-out concordance", "no study could be scored")
    return(invisible())
  }
  h <- h[order(h$auroc), , drop = FALSE]
  y <- seq_len(nrow(h))
  cex_lab <- if (nrow(h) > 25) 0.55 else 0.8
  op <- graphics::par(mar = c(4, .label_margin(h$study, cex_lab), 3.2, 1))
  on.exit(graphics::par(op))
  xl <- range(c(0.5, 1, h$auroc, h$random_q025, h$random_q975), na.rm = TRUE)
  graphics::plot(NA, xlim = xl, ylim = c(0.5, nrow(h) + 0.5), yaxt = "n", xlab = "held-out AUROC", ylab = "")
  graphics::axis(2, at = y, labels = h$study, las = 1, cex.axis = cex_lab, tick = FALSE, line = -0.6)
  graphics::abline(v = 0.5, col = "grey80")
  graphics::segments(h$random_q025, y, h$random_q975, y, col = .col_random, lty = 3, lwd = 1.5)
  graphics::points(h$random_mean, y, pch = 1, col = .col_random, cex = 0.8)
  sig <- !is.na(h$p_value) & h$p_value < x$params$alpha
  graphics::points(h$auroc, y, pch = ifelse(sig, 19, 1), col = "black", lwd = 1.5)
  .title("Held-out concordance",
         paste0(sum(sig), " of ", nrow(h), " with p < ", x$params$alpha,
                " (filled); dotted: random sets, 95 %"))
}

.plot_test_pairwise <- function(x) {
  m <- x$pairwise
  k <- nrow(m)
  lim <- max(abs(m[upper.tri(m)]), 0.05)
  cex_lab <- if (k > 25) 0.55 else 0.8
  mg <- .label_margin(rownames(m), cex_lab)
  op <- graphics::par(mar = c(mg, mg, 3.2, 1))
  on.exit(graphics::par(op))
  diag(m) <- NA
  graphics::image(seq_len(k), seq_len(k), m, zlim = c(-lim, lim), col = .heat_cols, axes = FALSE,
                  xlab = "", ylab = "")
  graphics::axis(1, at = seq_len(k), labels = rownames(m), las = 2, cex.axis = cex_lab, tick = FALSE)
  graphics::axis(2, at = seq_len(k), labels = rownames(m), las = 1, cex.axis = cex_lab, tick = FALSE)
  .title("Pairwise correlation", paste0("blue -", signif(lim, 2), ", white 0, red +", signif(lim, 2)))
}

#' Plot separation against signature size
#'
#' One line per level of a [sweep_signature()] result: samples (black, when
#' `sample_id` was given) and cells (grey). An open ring marks `mark` (the
#' published size, 42). The function does not choose a "best" size.
#'
#' @param x A [sweep_signature()] result.
#' @param metric Column to plot: by default `auroc` for group labels and `rho`
#'   for numeric labels; also `t`, `cohens_d` or `mean_diff`.
#' @param mark Size to mark with an open ring (`NULL`: none).
#' @param main Plot title.
#' @param log_x Log scale for the size axis (default: when the sizes span a
#'   factor of 10 or more).
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' if (requireNamespace("AUCell", quietly = TRUE)) {
#'   sim <- simulate_signature_data(n_cells = 40, seed = 1)
#'   sig <- derive_signature(sim$de_list)
#'   sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = c(5, 10, 20, 42, 80),
#'                         data_type = "single_cell", seed = 1)
#'   plot(sw)
#' }
#' @export
plot.sigsemble_sweep <- function(x, metric = NULL, mark = 42, main = "Separation by signature size",
                                 log_x = NULL, ...) {
  ctl <- attr(x, "control")
  cmp <- attr(x, "compared")
  x <- as.data.frame(x)
  if (is.null(metric)) metric <- intersect(c("auroc", "rho", "t"), names(x))[1]
  if (is.na(metric) || !metric %in% names(x)) stop("No column '", metric, "' to plot.", call. = FALSE)
  if (!all(c("n_top", "level") %in% names(x))) stop("x needs the columns n_top and level.", call. = FALSE)
  if (is.null(log_x)) log_x <- max(x$n_top) / min(x$n_top) >= 10
  lev <- intersect(c("sample", "cell"), unique(x$level))
  cols <- c(sample = "black", cell = "grey55")
  ref <- if (metric == "auroc") 0.5 else 0
  yl <- range(c(x[[metric]], ref), na.rm = TRUE)
  op <- graphics::par(mar = c(4, 4, 3.2, 1))
  on.exit(graphics::par(op))
  graphics::plot(range(x$n_top), yl, type = "n", log = if (log_x) "x" else "", xlab = "signature size (n_top)",
                 ylab = metric)
  graphics::abline(h = ref, col = "grey80")
  for (l in lev) {
    d <- x[x$level == l, , drop = FALSE]
    d <- d[order(d$n_top), , drop = FALSE]
    graphics::lines(d$n_top, d[[metric]], type = "b", pch = 19, col = cols[l], lwd = 1.5,
                    cex = if (nrow(d) > 40) 0.4 else 0.8)
    if (!is.null(mark) && mark %in% d$n_top) {
      graphics::points(mark, d[[metric]][d$n_top == mark], pch = 1, cex = 2.2, lwd = 1.5, col = cols[l])
    }
  }
  n_lab <- vapply(lev, function(l) paste0(l, "s (n = ", x$n[x$level == l][1], ")"), "")
  graphics::legend("bottomright", n_lab, col = cols[lev], lwd = 1.5, pch = 19, bty = "n", cex = 0.8)
  sub <- if (!is.null(ctl) && !is.null(cmp)) paste(cmp, "vs", ctl) else NULL
  if (!is.null(mark)) sub <- paste0(c(sub, paste0("ring: n_top = ", mark)), collapse = "; ")
  .title(main, sub)
  invisible(x)
}

#' Plot the depth diagnostics
#'
#' Panel 1: score against counts per cell, per label (control black,
#' experimental orange), with a smooth line per label. Panel 2: mean change of
#' the score when the cells are downsampled, per label. Panel 3: the score's
#' correlation with counts per cell (solid points) against matched random gene
#' sets (open points), per label.
#'
#' @param x A [check_depth_bias()] result.
#' @param which Panels to draw, from 1 to 3; side by side.
#' @param control Label of the control group, for the colours (default: a label
#'   named control/ctrl/wt/normal/healthy, else the first). A value that is no
#'   label (e.g. `"none"`) gives every label its own colour.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' if (requireNamespace("AUCell", quietly = TRUE)) {
#'   sim <- simulate_signature_data(n_cells = 40, seed = 1)
#'   sig <- derive_signature(sim$de_list)
#'   db <- check_depth_bias(sim$counts, sig, labels = sim$labels, n_top = 40,
#'                          n_random = 5, data_type = "single_cell", seed = 1)
#'   plot(db)
#' }
#' @export
plot.sigsemble_depth_bias <- function(x, which = 1:3, control = NULL, ...) {
  which <- intersect(which, 1:3)
  op <- .panels(length(which))
  if (!is.null(op)) on.exit(graphics::par(op))
  lab <- .depth_labels(x$cells)
  cols <- .group_cols(lab, control)
  for (w in which) switch(w, .plot_depth_scatter(x, lab, cols), .plot_depth_downsampling(x, cols),
                          .plot_depth_random(x, cols))
  invisible(x)
}

.depth_labels <- function(cells) {
  if (all(is.na(cells$label))) rep("all cells", nrow(cells)) else as.character(cells$label)
}

.plot_depth_scatter <- function(x, lab, cols) {
  cells <- x$cells
  graphics::plot(cells$n_count, cells$score, log = "x", pch = 16, cex = 0.4, ylim = .headroom(cells$score),
                 col = grDevices::adjustcolor(cols[lab], 0.3), xlab = "counts per cell", ylab = "score")
  for (l in names(cols)) {
    i <- lab == l & cells$n_count > 0
    if (sum(i) >= 10) {
      lo <- stats::lowess(log10(cells$n_count[i]), cells$score[i])
      graphics::lines(10^lo$x, lo$y, col = cols[l], lwd = 2)
    }
  }
  graphics::legend("topright", names(cols), col = cols, lwd = 2, bty = "n", cex = 0.8)
  .title("Score and depth", "dots: cells; lines: smoothed per group")
}

.plot_depth_downsampling <- function(x, cols) {
  s <- x$downsampling_summary
  s <- if (any(s$by == "label")) s[s$by == "label", , drop = FALSE] else s[s$by == "all", , drop = FALSE]
  if (all(s$by == "all")) s$group <- names(cols)[1]
  graphics::plot(range(s$fraction), .headroom(c(0, s$mean_delta)), type = "n", xlab = "fraction of counts kept",
                 ylab = "mean change of score")
  graphics::abline(h = 0, col = "grey80")
  for (g in intersect(names(cols), s$group)) {
    d <- s[s$group == g, , drop = FALSE]
    d <- d[order(d$fraction), , drop = FALSE]
    graphics::lines(d$fraction, d$mean_delta, col = cols[g], lwd = 1.5, type = "b", pch = 19)
  }
  graphics::legend("topright", intersect(names(cols), s$group), col = cols[intersect(names(cols), s$group)],
                   lwd = 1.5, pch = 19, bty = "n", cex = 0.8)
  .title("Downsampling", "same cells, fewer counts; above 0: the score rises as depth falls")
}

.plot_depth_random <- function(x, cols) {
  rc <- x$random_correlation
  co <- x$correlation
  co <- if (any(co$by == "label")) co[co$by == "label", , drop = FALSE] else co[co$by == "all", , drop = FALSE]
  if (is.null(rc) || !nrow(co)) {
    graphics::plot.new()
    .title("Signature vs random sets", "no matched random sets (n_random = 0)")
    return(invisible())
  }
  if (all(co$by == "all")) co$group <- names(cols)[1]
  rc <- rc[rc$by == (if (any(x$correlation$by == "label")) "label" else "all"), , drop = FALSE]
  if (all(rc$by == "all")) rc$group <- names(cols)[1]
  grp <- intersect(names(cols), co$group)
  xs <- seq_along(grp)
  graphics::plot(NA, xlim = c(0.5, length(grp) + 0.5), ylim = .headroom(c(rc$rho_n_count, co$rho_n_count, 0)),
                 xaxt = "n", xlab = "", ylab = "Spearman rho with counts per cell")
  graphics::axis(1, at = xs, labels = grp, tick = FALSE)
  graphics::abline(h = 0, col = "grey80")
  for (i in xs) {
    r <- rc$rho_n_count[rc$group == grp[i]]
    graphics::points(i + stats::runif(length(r), -0.12, 0.12), r, pch = 1, cex = 0.8, col = .col_random)
    graphics::points(i, co$rho_n_count[co$group == grp[i]], pch = 19, cex = 1.6, col = cols[grp[i]])
  }
  .title("Signature vs random sets", "filled: signature; open: matched random gene sets")
}

#' Plot a signature
#'
#' Without `de_list`: the top `n` genes by rank, coloured by direction (orange
#' up, blue down in the condition). With `de_list`: a heatmap of the log2 fold
#' changes of the top `n` genes in every study, which shows how consistently
#' they change, with a colour bar on the right.
#'
#' @param x A [derive_signature()] or [get_signature()] result.
#' @param n Number of top genes.
#' @param de_list Optional: the DE tables the signature was derived from (raw
#'   tables or [read_de()] output).
#' @param lfc_max Fold changes beyond +/- this value share the end colours.
#' @param cluster For the heatmap: order genes and studies by hierarchical
#'   clustering of the fold changes (`TRUE`), or keep the signature order of
#'   the genes and the order of `de_list` (`FALSE`).
#' @param ... Passed to [read_de()].
#' @return `x`, invisibly.
#' @examples
#' sim <- simulate_signature_data(seed = 1)
#' sig <- derive_signature(sim$de_list)
#' plot(sig, n = 20)
#' plot(sig, n = 20, de_list = sim$de_list)
#' @export
plot.sigsemble_signature <- function(x, n = 42, de_list = NULL, lfc_max = 2, cluster = TRUE, ...) {
  top <- as.data.frame(x)[seq_len(min(n, nrow(x))), , drop = FALSE]
  gene_col <- ifelse(top$direction > 0, .col_damage_text, .col_down)
  cex_lab <- if (nrow(top) > 40) 0.5 else if (nrow(top) > 25) 0.65 else 0.8
  if (is.null(de_list)) {
    v <- if ("mean_rank" %in% names(top)) top$mean_rank else if ("lower" %in% names(top)) top$lower else
      seq_len(nrow(top))
    xlab <- if ("mean_rank" %in% names(top)) "mean rank over studies" else if ("lower" %in% names(top))
      "lower bound of |effect|" else "position"
    op <- graphics::par(mar = c(4, .label_margin(top$gene, cex_lab), 3.2, 1))
    on.exit(graphics::par(op))
    y <- rev(seq_len(nrow(top)))
    graphics::plot(v, y, pch = 19, col = ifelse(top$direction > 0, .col_up, .col_down), yaxt = "n", ylab = "",
                   xlab = xlab)
    graphics::mtext(top$gene, side = 2, at = y, las = 1, line = 0.3, cex = cex_lab, col = gene_col)
    .title(paste("Top", nrow(top), "signature genes"), "orange: up in the condition; blue: down")
    return(invisible(x))
  }
  if (is.null(names(de_list))) names(de_list) <- paste0("study", seq_along(de_list))
  de <- lapply(de_list, function(d) suppressWarnings(read_de(d, ...)))
  m <- vapply(de, function(d) d$lfc[match(top$gene, d$gene)], numeric(nrow(top)))
  m <- matrix(m, nrow = nrow(top), dimnames = list(top$gene, names(de)))
  m <- pmax(pmin(m, lfc_max), -lfc_max)
  names(gene_col) <- top$gene
  if (cluster) {
    m <- m[.cluster_order(m), , drop = FALSE]
    m <- m[, .cluster_order(t(m)), drop = FALSE]
  }
  k <- ncol(m)
  g <- nrow(m)
  cex_row <- if (g > 40) 1 else if (g > 25) 1.1 else 1.2
  cex_col <- if (k > 25) 1 else 1.1
  op <- graphics::par(mar = c(.label_margin(colnames(m), cex_col), .label_margin(rownames(m), cex_row), 3.2, 6))
  on.exit(graphics::par(op))
  z <- t(m[rev(seq_len(g)), , drop = FALSE])
  graphics::image(seq_len(k), seq_len(g), matrix(1, k, g), col = "grey80", axes = FALSE, xlab = "", ylab = "")
  graphics::image(seq_len(k), seq_len(g), z, zlim = c(-lfc_max, lfc_max), col = .heat_cols, add = TRUE)
  graphics::axis(1, at = seq_len(k), labels = colnames(m), las = 2, cex.axis = cex_col, tick = FALSE)
  graphics::mtext(rev(rownames(m)), side = 2, at = seq_len(g), las = 1, line = 0.3, cex = cex_row,
                  col = gene_col[rev(rownames(m))])
  .colour_bar(lfc_max)
  .title(paste("log2 fold change of the top", g, "genes"),
         paste0(if (cluster) "genes and studies clustered; " else "", "gene names: orange up, blue down"))
  invisible(x)
}

# order of the rows of m by hierarchical clustering (Euclidean distance, average linkage); missing
# values are skipped by dist(), pairs without shared values get the largest distance
.cluster_order <- function(m) {
  if (nrow(m) < 3) return(seq_len(nrow(m)))
  d <- stats::dist(m)
  d[is.na(d)] <- max(d, na.rm = TRUE)
  stats::hclust(d, method = "average")$order
}

# vertical colour bar in the right margin of a heatmap, with a grey key for missing values
.colour_bar <- function(lfc_max) {
  usr <- graphics::par("usr")
  per_in <- c(diff(usr[1:2]) / graphics::par("pin")[1], diff(usr[3:4]) / graphics::par("pin")[2])
  x0 <- usr[2] + 0.2 * per_in[1]
  x1 <- x0 + 0.18 * per_in[1]
  y0 <- usr[3] + 0.45 * diff(usr[3:4])
  y1 <- usr[3] + 0.9 * diff(usr[3:4])
  yy <- seq(y0, y1, length.out = length(.heat_cols) + 1)
  op <- graphics::par(xpd = NA)
  on.exit(graphics::par(op))
  graphics::rect(x0, yy[-length(yy)], x1, yy[-1], col = .heat_cols, border = NA)
  graphics::rect(x0, y0, x1, y1, border = "grey40")
  graphics::text(x1 + 0.06 * per_in[1], c(y0, (y0 + y1) / 2, y1),
                 c(paste0("-", lfc_max), "0", paste0("+", lfc_max)), adj = 0, cex = 0.8)
  graphics::text(x0, y1 + 0.2 * per_in[2], "log2 FC", adj = 0, cex = 0.8)
  ny <- y0 - 0.5 * per_in[2]
  graphics::rect(x0, ny, x1, ny + 0.18 * per_in[2], col = "grey80", border = "grey40")
  graphics::text(x0, ny - 0.15 * per_in[2], "not\nmeasured", adj = c(0, 1), cex = 0.7)
}

#' Plot scores per sample
#'
#' One row per sample (or per group, without `sample_id`): a horizontal violin
#' of the cell scores, the cells as dots, a dark bar for the middle 50 % and a
#' white dot for the median. The control group is black, the experimental
#' group orange. Samples of fewer than `min_cells` cells get no violin (their
#' cells as dots and a dashed box, 25-75 %, whiskers 5-95 %). Dashed vertical
#' lines: the mean of the sample means of each group. Cells of one sample are
#' not independent, so compare the samples.
#'
#' @param scores A [score_signature()] result, or a numeric vector of scores.
#' @param groups One group per score (e.g. condition).
#' @param sample_id Optional sample of each score.
#' @param control The control group (default: a group named
#'   control/ctrl/wt/normal/healthy, else the first group).
#' @param min_cells Samples with fewer cells get no violin.
#' @param main Plot title.
#' @param ... Unused.
#' @return The sample means (a data.frame of `sample`, `group`, `n`, `score`)
#'   in plotting order, invisibly.
#' @examples
#' if (requireNamespace("AUCell", quietly = TRUE)) {
#'   sim <- simulate_signature_data(seed = 1)
#'   sig <- derive_signature(sim$de_list)
#'   sc <- score_signature(sim$counts, sig, n_top = 40, data_type = "single_cell", seed = 1)
#'   mock_sample <- paste(sim$labels, rep(1:3, length.out = length(sim$labels)))
#'   plot_scores(sc, sim$labels, mock_sample)
#' }
#' @export
plot_scores <- function(scores, groups, sample_id = NULL, control = NULL, min_cells = 20,
                        main = "Scores per sample", ...) {
  s <- if (is.data.frame(scores)) scores$score else as.numeric(scores)
  if (length(groups) != length(s)) stop("groups needs one value per score.", call. = FALSE)
  if (!is.null(sample_id) && length(sample_id) != length(s)) stop("sample_id needs one value per score.", call. = FALSE)
  g <- if (is.factor(groups)) droplevels(groups) else factor(groups, levels = unique(groups))
  if (is.null(sample_id)) sample_id <- as.character(g)
  per <- stats::aggregate(s, list(sample = sample_id, group = g), function(v) c(n = length(v), score = mean(v)))
  per <- data.frame(sample = per$sample, group = per$group, n = per$x[, "n"], score = per$x[, "score"],
                    stringsAsFactors = FALSE)
  if (anyDuplicated(per$sample)) stop("Some samples have more than one group.", call. = FALSE)
  cols <- .group_cols(g, control, all_orange = TRUE)
  tcols <- .group_cols(g, control, text = TRUE, all_orange = TRUE)
  ctl <- names(cols)[cols == .col_control][1]
  ord_grp <- c(ctl[!is.na(ctl)], setdiff(levels(g), ctl))
  per$group <- factor(per$group, levels = ord_grp)
  per <- per[order(per$group, per$score), , drop = FALSE]
  n <- nrow(per)
  labs <- paste0(per$sample, " (", per$n, ")")
  if (all(per$sample == as.character(per$group))) labs <- paste0(per$group, " (", per$n, ")")
  cex_lab <- if (n > 25) 0.55 else 0.75
  op <- graphics::par(mar = c(4, .label_margin(labs, cex_lab), 3.2, 1))
  on.exit(graphics::par(op))
  graphics::plot(NULL, xlim = range(s), ylim = c(n + 0.6, 0.4), yaxt = "n", xlab = "score", ylab = "")
  for (j in seq_len(n)) {
    v <- s[sample_id == per$sample[j]]
    .draw_cells_row(v, j, cols[as.character(per$group[j])], min_n = min_cells)
  }
  for (gr in unique(as.character(per$group))) {
    ys <- which(as.character(per$group) == gr)
    if (length(ys) > 1 || any(per$sample != as.character(per$group))) {
      graphics::segments(mean(per$score[ys]), min(ys) - 0.45, mean(per$score[ys]), max(ys) + 0.45,
                         lty = 2, lwd = 1.3, col = cols[gr])
    }
  }
  graphics::mtext(labs, side = 2, at = seq_len(n), las = 1, line = 0.3, cex = cex_lab,
                  col = tcols[as.character(per$group)])
  .title(main, "(n): cells; dashed: mean of the sample means")
  invisible(per)
}

# One sample as a horizontal violin, as in the reports (cells_violin.R).
.draw_cells_row <- function(s, y, col, min_n = 20, half_h = 0.42, dot_cex = 0.2, dot_alpha = 0.3) {
  n <- length(s)
  q <- stats::quantile(s, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)
  if (n >= min_n && stats::sd(s) > 0) {
    d <- stats::density(s, bw = "nrd0", cut = 0, n = 256)
    w <- d$y / max(d$y) * half_h
    graphics::polygon(c(d$x, rev(d$x)), c(y - w, rev(y + w)), col = grDevices::adjustcolor(col, 0.22),
                      border = col, lwd = 1.1)
    graphics::points(s, y + stats::runif(n, -1, 1) * stats::approx(d$x, w, s, rule = 2)$y * 0.9, pch = 16,
                     cex = dot_cex, col = grDevices::adjustcolor(col, dot_alpha))
    graphics::rect(q[2], y - 0.07, q[4], y + 0.07, col = "grey20", border = NA)
    graphics::points(q[3], y, pch = 21, bg = "white", col = "black", cex = 0.75, lwd = 1)
  } else {
    graphics::points(s, y + stats::runif(n, -0.3, 0.3), pch = 16, cex = dot_cex * 1.6,
                     col = grDevices::adjustcolor(col, 0.7))
    if (n > 1) {
      graphics::segments(q[1], y, q[2], y, col = col, lwd = 1.2)
      graphics::segments(q[4], y, q[5], y, col = col, lwd = 1.2)
      graphics::rect(q[2], y - 0.3, q[4], y + 0.3, border = col, lwd = 1.5, lty = 2)
    }
    graphics::segments(q[3], y - 0.3, q[3], y + 0.3, lwd = 2)
  }
  invisible(q)
}
