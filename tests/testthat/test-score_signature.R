test_that("experimental cells score higher than controls", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(seed = 4)
  sig <- derive_signature(sim$de_list)
  sc <- score_signature(sim$counts, sig, n_top = 40, data_type = "single_cell", seed = 1)
  expect_equal(nrow(sc), ncol(sim$counts))
  expect_equal(sc$auc_max_rank[1], 0.05)
  expect_gt(mean(sc$score[sim$labels == "experimental"]),
            mean(sc$score[sim$labels == "control"]))
})

test_that("the score is the weighted difference of the up and down AUCs", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(seed = 5)
  sig <- derive_signature(sim$de_list)
  sc <- score_signature(sim$counts, sig, n_top = 40, auc_max_rank = 0.1, seed = 1)
  w_up <- sc$n_up_used / 40
  w_down <- sc$n_down_used / 40
  expect_equal(sc$score, w_up * sc$score_up - w_down * sc$score_down)
})

test_that("data_type sets the AUCell cutoff and missing genes are caught", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 4, seed = 6)
  sig <- derive_signature(sim$de_list)
  expect_equal(score_signature(sim$counts, sig, n_top = 20)$auc_max_rank[1], 0.2)
  x <- sim$counts
  rownames(x) <- toupper(paste0(rownames(x), "_x"))
  expect_error(score_signature(x, sig, n_top = 20), "same gene IDs")
})

test_that("published-style tables (gene_symbol, direction_foldchange) are accepted", {
  sig <- data.frame(gene_symbol = c("b", "a"), mean_rank = c(2, 1), direction_foldchange = c(-1, 1))
  s <- sigsemble:::as_signature(sig)
  expect_equal(s$gene, c("a", "b"))
  expect_equal(s$direction, c(1, -1))
})

test_that("min_detection drops rarely detected genes before ranking", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(seed = 7)
  sig <- derive_signature(sim$de_list)
  x <- sim$counts
  keep <- rowSums(x > 0) > 0.3 * ncol(x)
  a <- score_signature(x, sig, n_top = 40, auc_max_rank = 0.05, min_detection = 0.3, seed = 1)
  b <- score_signature(x[keep, ], sig, n_top = 40, auc_max_rank = 0.05, min_detection = 0, seed = 1)
  expect_equal(a$score, b$score)
  expect_equal(a$n_genes[1], sum(keep))
  # defaults: 1% for single-cell, no filter for bulk
  expect_equal(.resolve_min_detection("single_cell", NULL), 0.01)
  expect_equal(.resolve_min_detection("bulk", NULL), 0)
})


test_that("AUCs equal AUCell_calcAUC for every cutoff", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 60, seed = 8)
  x <- as.matrix(sim$counts)
  set.seed(2)
  sets <- list(a = sample(rownames(x), 3), b = sample(rownames(x), 25),
               c = c(sample(rownames(x), 10), "not_a_gene"))
  set.seed(1)
  rk <- AUCell::AUCell_buildRankings(x, plotStats = FALSE, verbose = FALSE)
  cutoffs <- c(2, 5, 0.05 * nrow(x), 0.2 * nrow(x), nrow(x))
  fast <- sigsemble:::.auc_from_rankings(rk, sets, cutoffs)
  for (j in seq_along(cutoffs)) {
    ref <- suppressWarnings(AUCell::getAUC(AUCell::AUCell_calcAUC(sets, rk, aucMaxRank = cutoffs[j],
                                                                   verbose = FALSE)))
    expect_equal(fast[[j]], ref[names(sets), , drop = FALSE], ignore_attr = TRUE)
    expect_equal(dimnames(fast[[j]]), list(names(sets), colnames(x)))
  }
})
