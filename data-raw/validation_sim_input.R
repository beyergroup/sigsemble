# Simulated input for the validation scripts, shaped like the Nphs2 podocyte data:
# a 42-gene signature with 3 up and 39 down genes (highly expressed identity genes),
# 6,000 expressed genes plus 30,000 almost silent ones (as in an unfiltered 55k-gene
# matrix), and single-nucleus depth. Writes counts.rds, meta.tsv and signature.tsv to the
# folder given as the first argument. Used for the AUCell behaviour report in the analysis repository of the STAR Protocols paper.
#
#   Rscript data-raw/validation_sim_input.R <out_dir>

pkgload::load_all(".", quiet = TRUE)
out <- commandArgs(TRUE)[1]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

sim <- simulate_signature_data(n_genes = 6000, n_cells = 1500, n_up = 3, n_down = 39, effect = 1.5,
                               depth_scale = 0.17, depth_sd = 0.45, marker_boost = 4, seed = 11)
set.seed(12)
n_silent <- 30000
lambda <- outer(stats::rgamma(n_silent, shape = 0.3, rate = 300), colSums(sim$counts) / 1000)
silent <- matrix(stats::rpois(length(lambda), lambda), nrow = n_silent,
                 dimnames = list(sprintf("Silent%05d", seq_len(n_silent)), colnames(sim$counts)))
counts <- Matrix::Matrix(rbind(sim$counts, silent), sparse = TRUE)
saveRDS(counts, file.path(out, "counts.rds"))

meta <- data.frame(cell = colnames(counts), condition = ifelse(sim$labels == "control", "wt", "mutant"))
utils::write.table(meta, file.path(out, "meta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sig <- derive_signature(sim$de_list)
utils::write.table(data.frame(gene = sig$gene, mean_rank = sig$mean_rank, direction = sig$direction),
                   file.path(out, "signature.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("genes ", nrow(counts), "; median detected per cell ", stats::median(Matrix::colSums(counts > 0)),
        "; median nCount ", stats::median(Matrix::colSums(counts)),
        "; top 42: ", sum(sig$direction[1:42] == 1), " up, ", sum(sig$direction[1:42] == -1), " down")
