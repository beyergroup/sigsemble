# Builds the bundled published signatures in inst/extdata/signatures/ from the paper
# repositories, at the commits recorded in docs/SOURCES.md. Bundled with the agreement of the
# co-authors (Paula Unger Avila, Andreas Beyer; 2026-11-05), under the package license.
#
# Download the three source files into one folder, e.g. with the GitHub CLI:
#   gh api "repos/beyergroup/PodocyteDamageScore/contents/podocyteDamageSignature.tsv?ref=201cdbc" \
#     -H "Accept: application/vnd.github.raw" > <dir>/podocyteDamageSignature.tsv
#   gh api "repos/beyergroup/HepatocyteDamageScore/contents/gene_sets_and_tables/HDAG.csv?ref=376b3d2" \
#     -H "Accept: application/vnd.github.raw" > <dir>/HDAG.csv
#   gh api "repos/beyergroup/HepatocyteDamageScore/contents/gene_sets_and_tables/HDAGTop42mappedToHumanGenesManuallyModified?ref=376b3d2" \
#     -H "Accept: application/vnd.github.raw" > <dir>/HDAGTop42mappedToHumanGenesManuallyModified
# then, from the repository root:
#   Rscript data-raw/signatures.R <dir>

src <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(src)) stop("Usage: Rscript data-raw/signatures.R <folder with the three source files>")
out <- file.path("inst", "extdata", "signatures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_sig <- function(df, file) {
  utils::write.table(df, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)
}

# PDS, mouse: 381 genes ranked by mean rank over the podocyte studies (sc and bulk ranks kept)
pds <- utils::read.delim(file.path(src, "podocyteDamageSignature.tsv"), check.names = FALSE)
pds <- pds[order(pds$mean_rank), ]
write_sig(data.frame(gene = pds$gene_symbol, mean_rank = pds$mean_rank, direction = pds$direction_foldchange,
                     mean_rank_sc = pds$mean_rankSC, mean_rank_bulk = pds$mean_rankBulk),
          "PDS_mouse.tsv")

# HDS, mouse: 2,614 genes ranked by mean rank over 18 hepatocyte studies
hds <- utils::read.csv(file.path(src, "HDAG.csv"), check.names = FALSE)
hds <- hds[order(hds$mean_rank), ]
write_sig(data.frame(gene = hds$gene_symbol, mean_rank = hds$mean_rank, median_rank = hds$median_rank,
                     direction = hds$direction_foldchange), "HDS_mouse.tsv")

# HDS, human: the published top 42 mapped to human genes (manually curated), in HDS order
hh <- utils::read.delim(file.path(src, "HDAGTop42mappedToHumanGenesManuallyModified"), check.names = FALSE)
write_sig(data.frame(gene = hh$HumanGeneID, rank = seq_len(nrow(hh)), direction = hh$direction_foldchange,
                     ensembl = hh$HumanEnsembl), "HDS_human_top42.tsv")
message("written: ", paste(list.files(out, pattern = "tsv$"), collapse = ", "))
