#' sigsemble: consensus transcriptomic signatures and rank-based scores
#'
#' Two entry points:
#' * [derive_signature()]: differential-expression tables of several studies
#'   -> a ranked, signed consensus signature.
#' * [score_signature()]: an expression matrix and a signature -> one score per
#'   sample, cell or spot.
#'
#' The defaults reproduce the podocyte and hepatocyte damage scores (PDS, HDS)
#' of Padvitski et al., Cell Genomics 2026, doi:10.1016/j.xgen.2026.101337.
#'
#' @keywords internal
"_PACKAGE"
