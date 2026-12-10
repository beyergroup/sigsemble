# Column names written by each supported DE tool. `gene = NA` means the gene
# IDs are in the row names (or in an unnamed first column after writing to CSV).
.de_formats <- list(
  deseq2 = list(lfc = "log2FoldChange", p = "pvalue", stat = "stat", se = "lfcSE"),
  limma  = list(lfc = "logFC", p = "P.Value", stat = "t", se = NA),
  edger  = list(lfc = "logFC", p = "PValue", stat = NA, se = NA),
  seurat = list(lfc = c("avg_log2FC", "avg_logFC"), p = "p_val", stat = NA, se = NA)
)

.gene_col_candidates <- c("gene", "genes", "gene_symbol", "Gene.Symbol",
                          "symbol", "SYMBOL", "ID", "names")

#' Standardise a differential-expression table
#'
#' Reads one DE table (a data.frame or a path to a CSV/TSV file) and returns it
#' with the standard columns `gene`, `lfc`, `pvalue`, `stat` and `se`. Known
#' formats are detected from their column names:
#'
#' | Format | Log fold change | p-value | Statistic | Standard error |
#' |---|---|---|---|---|
#' | `deseq2` (also PyDESeq2) | `log2FoldChange` | `pvalue` | `stat` | `lfcSE` |
#' | `limma` (`topTable()`) | `logFC` | `P.Value` | `t` | `logFC / t` |
#' | `edger` (`topTags()`) | `logFC` | `PValue` | none | none |
#' | `seurat` (`FindMarkers()`) | `avg_log2FC` | `p_val` | none | none |
#'
#' The standard error of the fold change is needed only for
#' `derive_signature(method = "meta")`. For limma it is computed as
#' `logFC / t` (the moderated standard error). edgeR and Seurat tables have
#' none; see `se_from_pvalue` in [derive_signature()].
#'
#' Gene IDs are taken from a gene column (`gene`, `gene_symbol`, `Gene.Symbol`,
#' `symbol`, `ID`, ...), from an unnamed first column (a row index written to
#' CSV), or from the row names. The table must compare experimental against
#' control samples, so that a positive fold change means "up in disease".
#'
#' @param x A data.frame, or a path to a `.csv`, `.tsv` or `.txt` file.
#' @param format One of `"auto"`, `"deseq2"`, `"edger"`, `"limma"`,
#'   `"seurat"` or `"generic"`. `"generic"` needs `lfc_col` and `p_col`.
#' @param gene_col,lfc_col,p_col,stat_col,se_col Column names, overriding
#'   detection.
#' @return A data.frame of class `sigsemble_de` with columns `gene`, `lfc`,
#'   `pvalue`, `stat`, `se` (`NA` where unknown); attribute `format`.
#' @examples
#' sim <- simulate_signature_data(seed = 1)
#' de <- read_de(sim$de_list[[1]])  # DESeq2 columns are detected
#' head(de)
#' # a limma topTable, from a file
#' tab <- data.frame(gene = c("Nphs1", "Nphs2", "Wt1"), logFC = c(-1.2, -0.9, 0.4),
#'                   t = c(-6.1, -4.8, 2.2), P.Value = c(1e-6, 1e-4, 0.03))
#' f <- tempfile(fileext = ".tsv")
#' utils::write.table(tab, f, sep = "\t", quote = FALSE, row.names = FALSE)
#' read_de(f)
#' @export
read_de <- function(x, format = c("auto", "deseq2", "edger", "limma", "seurat", "generic"),
                    gene_col = NULL, lfc_col = NULL, p_col = NULL, stat_col = NULL,
                    se_col = NULL) {
  format <- match.arg(format)
  if (inherits(x, "sigsemble_de")) return(x)
  if (is.character(x) && length(x) == 1L) x <- .read_table_file(x)
  if (!is.data.frame(x)) x <- as.data.frame(x)
  cols <- colnames(x)

  if (format == "auto" && !is.null(lfc_col) && !is.null(p_col)) format <- "generic"
  if (format == "auto") {
    hit <- vapply(.de_formats, function(f) any(f$lfc %in% cols) && f$p %in% cols, logical(1))
    if (!any(hit)) {
      stop("Could not detect the DE table format from its columns (",
           paste(utils::head(cols, 10), collapse = ", "),
           "). Use format = \"generic\" with lfc_col and p_col.", call. = FALSE)
    }
    format <- names(.de_formats)[which(hit)[1]]
  }
  if (format == "generic") {
    if (is.null(lfc_col) || is.null(p_col)) {
      stop("format = \"generic\" needs lfc_col and p_col.", call. = FALSE)
    }
    spec <- list(lfc = lfc_col, p = p_col, stat = if (is.null(stat_col)) NA else stat_col,
                 se = if (is.null(se_col)) NA else se_col)
  } else {
    spec <- .de_formats[[format]]
    spec$lfc <- spec$lfc[spec$lfc %in% cols][1]
    if (!is.null(lfc_col)) spec$lfc <- lfc_col
    if (!is.null(p_col)) spec$p <- p_col
    if (!is.null(stat_col)) spec$stat <- stat_col
    # the statistic is optional (only needed for rank_by = "stat")
    if (is.null(stat_col) && !isTRUE(spec$stat %in% cols)) spec$stat <- NA
    if (!is.null(se_col)) spec$se <- se_col
    if (is.null(se_col) && !isTRUE(spec$se %in% cols)) spec$se <- NA
  }
  for (cl in c(spec$lfc, spec$p, stats::na.omit(c(spec$stat, spec$se)))) {
    if (!cl %in% cols) stop("Column '", cl, "' not found in the DE table.", call. = FALSE)
  }

  genes <- .de_gene_ids(x, gene_col)
  out <- data.frame(
    gene = genes,
    lfc = .as_number(x[[spec$lfc]], spec$lfc),
    pvalue = .as_number(x[[spec$p]], spec$p, upper_bound = TRUE),
    stat = if (is.na(spec$stat)) NA_real_ else .as_number(x[[spec$stat]], spec$stat),
    se = if (is.na(spec$se)) NA_real_ else .as_number(x[[spec$se]], spec$se),
    stringsAsFactors = FALSE
  )
  no_id <- is.na(out$gene) | out$gene == ""
  if (any(no_id)) {
    warning(sum(no_id), " rows without a gene ID were dropped.", call. = FALSE)
    out <- out[!no_id, , drop = FALSE]
    rownames(out) <- NULL
  }
  bad_p <- !is.na(out$pvalue) & (out$pvalue < 0 | out$pvalue > 1 + 1e-8)
  out$pvalue <- pmin(out$pvalue, 1)   # rounding just above 1
  if (any(bad_p)) {
    stop("p-values outside [0, 1] in column '", spec$p, "' (", sum(bad_p), " genes, e.g. ",
         paste(utils::head(out$gene[bad_p], 3), collapse = ", "), ").", call. = FALSE)
  }
  if (any(is.infinite(out$lfc))) {
    stop("Infinite fold changes in column '", spec$lfc, "' (", sum(is.infinite(out$lfc)),
         " genes); set them to NA or cap them.", call. = FALSE)
  }
  bad_se <- !is.na(out$se) & (out$se < 0 | is.infinite(out$se))
  if (any(bad_se)) {
    stop("Negative or infinite standard errors in column '", spec$se, "' (", sum(bad_se), " genes).",
         call. = FALSE)
  }
  # limma's moderated t is logFC / SE
  if (format == "limma" && is.na(spec$se) && !is.na(spec$stat)) {
    out$se <- ifelse(out$stat == 0, NA_real_, abs(out$lfc / out$stat))
  }
  if (anyDuplicated(out$gene)) {
    warning("Duplicated gene IDs in the DE table; the first occurrence is used.", call. = FALSE)
  }
  attr(out, "format") <- format
  class(out) <- c("sigsemble_de", "data.frame")
  out
}

# A numeric column as numbers. Factors go through their labels (not their integer codes);
# text that is not a number is an error instead of a silent NA. NA, "" and "NA" stay NA.
# upper_bound = TRUE (p-values): "<1e-300" or "< 2.2e-16" (a p-value below what the tool
# prints) is read as its bound, which is slightly conservative but keeps the gene at the top.
.as_number <- function(v, col, upper_bound = FALSE) {
  if (is.factor(v)) v <- as.character(v)
  if (is.logical(v) && all(is.na(v))) return(as.numeric(v))
  if (is.numeric(v)) return(as.numeric(v))
  if (!is.character(v)) stop("Column '", col, "' is not numeric.", call. = FALSE)
  v <- trimws(v)
  miss <- is.na(v) | v %in% c("", "NA")
  if (upper_bound) {
    lt <- !miss & grepl("^<=?\\s*[0-9.eE+-]+$", v)
    if (any(lt)) {
      message(sum(lt), " values of '", col, "' given as an upper bound (e.g. '", v[lt][1],
              "') are read as that bound.")
      v[lt] <- sub("^<=?\\s*", "", v[lt])
    }
  }
  num <- suppressWarnings(as.numeric(v))
  bad <- !miss & is.na(num)
  if (any(bad)) {
    stop("Column '", col, "' has values that are not numbers (", sum(bad), ", e.g. '",
         v[bad][1], "').", call. = FALSE)
  }
  num
}

.de_gene_ids <- function(x, gene_col) {
  cols <- colnames(x)
  if (!is.null(gene_col)) {
    if (!gene_col %in% cols) stop("Column '", gene_col, "' not found in the DE table.", call. = FALSE)
    return(as.character(x[[gene_col]]))
  }
  hit <- intersect(.gene_col_candidates, cols)
  if (length(hit)) return(as.character(x[[hit[1]]]))
  # a row index written to CSV comes back as an unnamed first column
  if (cols[1] %in% c("", "X", "...1", "V1") && is.character(x[[1]])) {
    return(x[[1]])
  }
  rn <- rownames(x)
  if (is.null(rn) || identical(rn, as.character(seq_len(nrow(x))))) {
    stop("No gene IDs found: give gene_col, or keep gene IDs as row names.", call. = FALSE)
  }
  rn
}

.read_table_file <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  sep <- if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
  utils::read.table(path, sep = sep, header = TRUE, quote = "\"", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE)
}
