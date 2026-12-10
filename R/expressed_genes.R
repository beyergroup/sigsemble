#' Genes expressed in a cell type
#'
#' Builds the gene universe for [derive_signature()]: genes detected (non-zero
#' count) in at least `min_detection` of the cells. The published PDS and HDS used
#' 3% of quality-filtered cells of the target cell type.
#'
#' @param x Counts matrix (genes x cells), dense or sparse, already restricted
#'   to the target cell type and quality-filtered.
#' @param groups Optional vector with one entry per cell (e.g. sample or
#'   condition). A gene is kept if it passes the threshold in any group.
#' @param min_detection Minimum fraction of cells with a non-zero count.
#' @return Character vector of gene IDs.
#' @examples
#' sim <- simulate_signature_data(seed = 1)
#' length(expressed_genes(sim$counts))
#' # a gene counts as expressed if it is detected in enough cells of any group
#' length(expressed_genes(sim$counts, groups = sim$labels, min_detection = 0.1))
#' @export
expressed_genes <- function(x, groups = NULL, min_detection = 0.03) {
  if (is.null(rownames(x))) stop("x needs gene IDs as row names.", call. = FALSE)
  detected <- x > 0
  if (is.null(groups)) {
    keep <- Matrix::rowMeans(detected) >= min_detection
  } else {
    if (length(groups) != ncol(x)) stop("groups must have one entry per column of x.", call. = FALSE)
    keep <- Reduce(`|`, lapply(split(seq_len(ncol(x)), groups), function(idx) {
      Matrix::rowMeans(detected[, idx, drop = FALSE]) >= min_detection
    }))
  }
  rownames(x)[keep]
}
