#' Simulate data with a known signature
#'
#' Small synthetic data for examples and tests: per-study DE tables in which
#' the first `n_up` genes go up and the next `n_down` go down in the
#' experimental group, and a counts matrix of control and experimental cells
#' (or samples) with the same planted changes and variable sequencing depth.
#'
#' @param n_genes Number of genes.
#' @param n_studies Number of DE tables.
#' @param n_cells Cells (or samples) per group in the counts matrix.
#' @param n_up,n_down Number of planted up- and down-regulated genes.
#' @param effect Log2 fold change of the planted genes.
#' @param depth_scale,depth_sd Sequencing depth of the cells: a log-normal
#'   multiplier with median `depth_scale` and log-scale SD `depth_sd`. Small
#'   `depth_scale` (e.g. 0.05) gives sparse, single-nucleus-like data.
#' @param marker_boost Multiplier for the baseline expression of the planted
#'   genes (real identity markers are often highly expressed).
#' @param shared `TRUE` (default): every study has the same planted genes.
#'   `FALSE`: each DE table gets its own randomly chosen planted genes and
#'   directions (same numbers), so the studies are differentially expressed
#'   but share no signature; the counts matrix and `truth` keep the first
#'   layout. Used to check [test_signature()] under its null.
#' @param seed Random seed.
#' @return A list with `de_list` (named list of DESeq2-style data.frames with a
#'   `gene` column; `lfcSE` is a constant 0.4), `counts` (genes x cells integer matrix), `labels`
#'   (`"control"`/`"experimental"`) and `truth` (planted genes and direction).
#' @examples
#' sim <- simulate_signature_data(n_genes = 500, n_cells = 30, seed = 1)
#' names(sim)
#' dim(sim$counts)
#' table(sim$labels)
#' head(sim$de_list[[1]])
#' @export
simulate_signature_data <- function(n_genes = 1000, n_studies = 4, n_cells = 50,
                                    n_up = 10, n_down = 30, effect = 1.5, depth_scale = 1,
                                    depth_sd = 0.4, marker_boost = 1, shared = TRUE, seed = 1) {
  set.seed(seed)
  genes <- sprintf("Gene%04d", seq_len(n_genes))
  direction <- c(rep(1, n_up), rep(-1, n_down), rep(0, n_genes - n_up - n_down))

  de_list <- lapply(seq_len(n_studies), function(s) {
    dir_s <- if (shared) direction else sample(direction)
    lfc <- stats::rnorm(n_genes, 0, 0.3) + dir_s * effect * stats::runif(n_genes, 0.5, 1.5)
    z <- lfc / 0.4 + stats::rnorm(n_genes, 0, 0.5)
    p <- 2 * stats::pnorm(-abs(z))
    present <- stats::runif(n_genes) > 0.05
    data.frame(gene = genes, log2FoldChange = lfc, lfcSE = 0.4, stat = z, pvalue = p)[present, ]
  })
  names(de_list) <- paste0("study", seq_len(n_studies))

  base <- stats::rgamma(n_genes, shape = 0.6, rate = 0.3)
  labels <- rep(c("control", "experimental"), each = n_cells)
  depth <- stats::rlnorm(2 * n_cells, log(depth_scale), depth_sd)
  base[direction != 0] <- base[direction != 0] * marker_boost
  mu <- outer(base, depth)
  exp_cols <- labels == "experimental"
  mu[, exp_cols] <- mu[, exp_cols] * 2^(direction * effect)
  counts <- matrix(stats::rpois(length(mu), mu), nrow = n_genes,
                   dimnames = list(genes, paste0("cell", seq_along(labels))))

  list(de_list = de_list, counts = counts, labels = labels,
       truth = data.frame(gene = genes, direction = direction)[direction != 0, ])
}
