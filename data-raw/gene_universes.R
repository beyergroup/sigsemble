# Bundled gene universes: the genes expressed in podocytes and in hepatocytes within which the
# published PDS and HDS were derived (Padvitski et al., Cell Genomics 2026). Read them with
# get_gene_universe().
#
# Sources (copied from the lab workstation on 2026-11-11; the same files as in the published
# repositories):
#   podocytes:   podocyte_damage_score_TimPadvitski/Code/gene_sets_and_tables/SCSN_allPodoGenes.rda
#                (an RDS file despite the extension: a character vector of 9,991 mouse genes)
#   hepatocytes: HepatocyteDamageScore/gene_sets_and_tables/GenesExpressedInHepatocytes.csv
#                (9,453 mouse genes with their detection rate, all >= 3 %)
#
# Usage, from the repository root:
#   Rscript data-raw/gene_universes.R <SCSN_allPodoGenes.rda> <GenesExpressedInHepatocytes.csv>

args <- commandArgs(TRUE)
stopifnot(length(args) == 2)
out <- file.path("inst", "extdata", "signatures")

read_any <- function(path) {
  e <- new.env()
  o <- tryCatch(suppressWarnings(load(path, envir = e)), error = function(err) NULL)
  if (is.null(o)) readRDS(path) else e[[o[1]]]
}
podo <- unique(as.character(read_any(args[1])))
stopifnot(is.character(podo), length(podo) > 1000, !anyNA(podo))
utils::write.table(data.frame(gene = podo), file.path(out, "PDS_universe_mouse.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

hep <- utils::read.csv(args[2], stringsAsFactors = FALSE, check.names = FALSE)
hep <- data.frame(gene = hep$Genes, detection_rate = hep$detection_rate)
stopifnot(!anyDuplicated(hep$gene), !anyNA(hep$gene))
utils::write.table(hep, file.path(out, "HDS_universe_mouse.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("podocytes:", length(podo), "genes; hepatocytes:", nrow(hep), "genes\n")
