# Generates the v0.1 acceptance fixtures: results of the ORIGINAL functions
# damage_signature.func() and DS_calc.func() on synthetic data.
#
# The original code is not copied into sigsemble (it has no license); it is
# downloaded here from the pinned commit of the published repository
# (Zenodo 10.5281/zenodo.20087796). Only the resulting values are stored.
#
# Run from the package root:  Rscript data-raw/reference_fixtures.R
# Needs: AUCell, GSEABase, matrixStats, and the package loadable via pkgload.

source_url <- paste0("https://raw.githubusercontent.com/PauUng/HepatocyteDamageScore/",
                     "376b3d2/misc/SharedFunctions.R")
orig <- new.env()
sys.source(local({ f <- tempfile(fileext = ".R"); utils::download.file(source_url, f, quiet = TRUE); f }),
           envir = orig)

pkgload::load_all(".", quiet = TRUE)
sim <- simulate_signature_data(seed = 42)

# the original expects Gene.Symbol / log2FoldChange / pvalue columns
de_orig <- lapply(sim$de_list, function(d) {
  data.frame(Gene.Symbol = d$gene, log2FoldChange = d$log2FoldChange, pvalue = d$pvalue)
})
sig_orig <- orig$damage_signature.func(de_orig, thresh = 0.75,
                                       geneFilter = rownames(sim$counts))

out_dir <- file.path("tests", "testthat", "fixtures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.table(sig_orig, file.path(out_dir, "reference_signature.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

configs <- expand.grid(ntop = c(10, 40), ceilThrsh = c(0.05, 0.2))
scores <- do.call(rbind, lapply(seq_len(nrow(configs)), function(i) {
  set.seed(1)  # AUCell breaks ties at random; score_signature(seed = 1) does the same
  s <- orig$DS_calc.func(sim$counts, sig_orig, ntop = configs$ntop[i],
                         ceilThrsh = configs$ceilThrsh[i], wghtd = TRUE)
  data.frame(sample = names(s), ntop = configs$ntop[i], ceilThrsh = configs$ceilThrsh[i],
             score = unname(s))
}))
utils::write.table(format(scores, digits = 17), file.path(out_dir, "reference_scores.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
message("Wrote fixtures to ", out_dir, " from ", source_url)
