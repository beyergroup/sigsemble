#' Bundled damage signatures
#'
#' The podocyte damage signature (PDS) and hepatocyte damage signature (HDS)
#' of Padvitski et al., *Cell Genomics* 2026, as bundled with the package (with
#' the co-authors' agreement), and an updated PDS (v3). Sources and commits are listed in
#' `system.file("extdata", "signatures", "README.md", package = "sigsemble")`.
#'
#' Available:
#' - `PDS`, mouse: 381 genes ranked by mean rank over the podocyte studies.
#' - `HDS`, mouse: 2,614 genes ranked by mean rank over 18 hepatocyte studies.
#' - `HDS`, human: the published top 42, mapped to human genes and curated by
#'   hand. Use `n_top = 42` (or fewer) with it.
#'
#' There is no published human PDS table; ortholog mapping comes with v0.2.
#'
#' Updated signature, `version = "v3"` (mouse PDS only): 747 genes re-derived
#' with [test_signature()] from 45 podocyte DE tables (the published study set,
#' with the Coq2 single-cell table excluded and 10 tables re-derived from raw
#' data), within the PDS gene universe. Its top 42 has 15 up and 27 down genes
#' and shares 28 genes with the published top 42. Extra columns: `mean_rank`,
#' `median_rank`, `n_studies`.
#'
#' @param name `"PDS"` or `"HDS"`.
#' @param species `"mouse"` or `"human"`.
#' @param version `"published"` (default) or `"v3"`, the updated PDS.
#' @return A `sigsemble_signature`: a data.frame ordered by rank, with columns
#'   `gene`, `direction` (+1 up, -1 down in damage) and the ranks.
#'   Attribute `source` names the file it came from.
#' @examples
#' pds <- get_signature("PDS")
#' pds
#' table(head(pds, 42)$direction)
#' pds3 <- get_signature("PDS", version = "v3")
#' length(intersect(head(pds$gene, 42), head(pds3$gene, 42)))
#' @export
get_signature <- function(name = c("PDS", "HDS"), species = c("mouse", "human"),
                          version = c("published", "v3")) {
  name <- match.arg(name)
  species <- match.arg(species)
  version <- match.arg(version)
  if (version == "v3") {
    if (name != "PDS" || species != "mouse")
      stop("version = \"v3\" exists only for the mouse PDS.", call. = FALSE)
    name <- "PDS_v3"
  }
  file <- switch(paste(name, species),
                 "PDS_v3 mouse" = "PDS_v3_mouse.tsv",
                 "PDS mouse" = "PDS_mouse.tsv",
                 "HDS mouse" = "HDS_mouse.tsv",
                 "HDS human" = "HDS_human_top42.tsv",
                 "PDS human" = stop("There is no published human PDS table. Map the mouse PDS to ",
                                    "human orthologs (planned for sigsemble v0.2), or for a rough ",
                                    "approximation upper-case the mouse symbols.", call. = FALSE))
  path <- system.file("extdata", "signatures", file, package = "sigsemble", mustWork = TRUE)
  df <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  cols <- c("gene", "direction", setdiff(names(df), c("gene", "direction")))
  df <- df[, cols]
  rownames(df) <- NULL
  attr(df, "source") <- file
  class(df) <- c("sigsemble_signature", "data.frame")
  df
}

#' Gene universes of the published signatures
#'
#' The genes expressed in the target cell type, within which the published
#' PDS and HDS were derived: pass them as `gene_universe` to
#' [derive_signature()] or [test_signature()] to reproduce the published
#' method. Sources in
#' `system.file("extdata", "signatures", "README.md", package = "sigsemble")`.
#'
#' - `PDS`: 9,991 genes expressed in mouse podocytes (single-cell and
#'   single-nucleus RNA-seq). 380 of the 381 PDS genes are among them.
#' - `HDS`: 9,453 genes detected in at least 3 % of mouse hepatocytes
#'   (single-cell RNA-seq); attribute `detection_rate` gives the share per gene.
#'
#' @param name `"PDS"` or `"HDS"`.
#' @return A character vector of mouse gene symbols, with attribute `source`
#'   (and `detection_rate` for `"HDS"`).
#' @examples
#' podo <- get_gene_universe("PDS")
#' length(podo)
#' mean(get_signature("PDS")$gene %in% podo)
#' @export
get_gene_universe <- function(name = c("PDS", "HDS")) {
  name <- match.arg(name)
  file <- paste0(name, "_universe_mouse.tsv")
  path <- system.file("extdata", "signatures", file, package = "sigsemble", mustWork = TRUE)
  df <- utils::read.delim(path, stringsAsFactors = FALSE)
  genes <- df$gene
  if ("detection_rate" %in% names(df)) attr(genes, "detection_rate") <- stats::setNames(df$detection_rate, df$gene)
  attr(genes, "source") <- file
  genes
}
