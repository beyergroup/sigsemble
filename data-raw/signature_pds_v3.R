# Builds inst/extdata/signatures/PDS_v3_mouse.tsv, the updated podocyte damage signature (v3),
# bundled since 2026-11-19.
#
# Source: the analysis repository of the STAR Protocols paper, results/2026-11-18_pds_v3sig_test_signature/
# derived_signature.tsv. It is the output of test_signature() on 45 podocyte DE
# tables (43 families; Coq2_sc excluded and 10 tables re-derived, see that folder's log.txt), within
# the bundled PDS gene universe; 747 genes ranked by mean rank.
#
# Run from the repository root:
#   Rscript data-raw/signature_pds_v3.R <path to derived_signature.tsv>

src <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(src)) stop("Usage: Rscript data-raw/signature_pds_v3.R <derived_signature.tsv>")
d <- utils::read.delim(src, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(identical(names(d), c("gene", "mean_rank", "median_rank", "direction", "n_studies")),
          !anyDuplicated(d$gene), all(d$direction %in% c(-1, 1)))
d <- d[order(d$mean_rank), ]
utils::write.table(d, file.path("inst", "extdata", "signatures", "PDS_v3_mouse.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
message("written: PDS_v3_mouse.tsv, ", nrow(d), " genes")
