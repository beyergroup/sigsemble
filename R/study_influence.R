#' Influence of each study on a consensus signature
#'
#' Leave-one-study-out: derives the signature from all studies and again
#' without each study in turn, with the same arguments, and reports how much
#' the top of the signature changes. A study whose removal changes the top
#' genes a lot drives the signature.
#'
#' @param de_list A named list of DE tables, as for [derive_signature()].
#' @param n_top Size of the top list that is compared (42 as published).
#' @param ... Passed to [derive_signature()] (e.g. `method = "meta"`,
#'   `gene_universe`). `families` is subset along with the studies.
#' @return A data.frame with one row per left-out study: `study`, `n_genes`
#'   (genes in the signature without it), `top_overlap` (share of the full
#'   top `n_top` that stays in the top `n_top`), `top_jaccard`, `rank_cor`
#'   (Spearman correlation of the positions of the genes in both signatures)
#'   and, for `method = "meta"`, `effect_change` (median absolute change of the
#'   pooled effect over the full top `n_top`). Attribute `full`: the signature
#'   from all studies. For `"meta"`, attribute `effect_change`: genes (full
#'   top `n_top`) x left-out studies, the change of the pooled effect.
#' @examples
#' sim <- simulate_signature_data(seed = 1)
#' study_influence(sim$de_list, n_top = 20)
#' @export
study_influence <- function(de_list, n_top = 42, ...) {
  if (!is.list(de_list) || length(de_list) < 3L) {
    stop("study_influence() needs a list of at least 3 DE tables.", call. = FALSE)
  }
  if (is.null(names(de_list))) names(de_list) <- paste0("study", seq_len(length(de_list)))
  args <- list(...)
  full <- do.call(derive_signature, c(list(de_list), args))
  top <- utils::head(full$gene, n_top)
  meta <- identical(attr(full, "params")$method, "meta")
  effect_change <- matrix(NA_real_, length(top), length(de_list),
                          dimnames = list(top, names(de_list)))

  rows <- lapply(seq_along(de_list), function(i) {
    a <- args
    if (!is.null(a$families)) a$families <- a$families[-i]
    loo <- tryCatch(suppressWarnings(do.call(derive_signature, c(list(de_list[-i]), a))),
                    error = function(e) NULL)
    if (is.null(loo)) {
      return(data.frame(study = names(de_list)[i], n_genes = 0L, top_overlap = NA_real_,
                        top_jaccard = NA_real_, rank_cor = NA_real_))
    }
    top_loo <- utils::head(loo$gene, n_top)
    common <- intersect(full$gene, loo$gene)
    if (meta) {
      effect_change[, i] <<- loo$effect[match(top, loo$gene)] - full$effect[match(top, full$gene)]
    }
    data.frame(
      study = names(de_list)[i], n_genes = nrow(loo),
      top_overlap = length(intersect(top, top_loo)) / length(top),
      top_jaccard = length(intersect(top, top_loo)) / length(union(top, top_loo)),
      rank_cor = if (length(common) > 2) {
        stats::cor(match(common, full$gene), match(common, loo$gene), method = "spearman")
      } else NA_real_
    )
  })
  out <- do.call(rbind, rows)
  if (meta) {
    out$effect_change <- apply(abs(effect_change), 2, stats::median, na.rm = TRUE)
    attr(out, "effect_change") <- effect_change
  }
  attr(out, "full") <- full
  out
}
