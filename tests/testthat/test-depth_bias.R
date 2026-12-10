depth_fixture <- function() {
  sim <- simulate_signature_data(n_genes = 600, n_cells = 40, seed = 7)
  list(sim = sim, sig = derive_signature(sim$de_list))
}

test_that("check_depth_bias() returns the documented tables", {
  skip_if_not_installed("AUCell")
  f <- depth_fixture()
  sid <- rep(paste0("s", 1:4), each = 20)
  res <- check_depth_bias(f$sim$counts, f$sig, labels = f$sim$labels, sample_id = sid,
                          n_top = 40, n_random = 5, auc_max_rank = 0.05)
  expect_s3_class(res, "sigsemble_depth_bias")
  n <- ncol(f$sim$counts)
  expect_equal(nrow(res$cells), n)
  expect_equal(nrow(res$downsampling), n * 4)
  expect_setequal(unique(res$downsampling$fraction), c(1, 0.75, 0.5, 0.25))
  # all, 2 labels, 4 samples
  expect_equal(nrow(res$correlation), 7)
  expect_equal(nrow(res$random_correlation), 5 * 7)
  expect_true(all(c("rho_n_count", "rho_excess", "rho_n_count_random_mean") %in% names(res$correlation)))
  expect_equal(sum(!is.na(res$cells$slope)), n)
  expect_output(print(res), "depth_bias")
})

test_that("the unthinned score equals score_signature() and thinning halves depth", {
  skip_if_not_installed("AUCell")
  f <- depth_fixture()
  res <- check_depth_bias(f$sim$counts, f$sig, n_top = 40, n_random = 0, auc_max_rank = 0.05,
                          fractions = 0.5, seed = 3)
  ref <- score_signature(f$sim$counts, f$sig, n_top = 40, auc_max_rank = 0.05, seed = 3)
  expect_equal(res$cells$score, ref$score)
  half <- res$downsampling[res$downsampling$fraction == 0.5, ]
  ratio <- sum(half$n_count) / sum(res$cells$n_count)
  expect_gt(ratio, 0.45)
  expect_lt(ratio, 0.55)
  expect_equal(res$downsampling$delta[res$downsampling$fraction == 1], rep(0, ncol(f$sim$counts)))
})

test_that("sparse input works and results are reproducible", {
  skip_if_not_installed("AUCell")
  f <- depth_fixture()
  sp <- Matrix::Matrix(f$sim$counts, sparse = TRUE)
  a <- check_depth_bias(sp, f$sig, n_top = 40, n_random = 3, auc_max_rank = 0.05, seed = 9)
  b <- check_depth_bias(sp, f$sig, n_top = 40, n_random = 3, auc_max_rank = 0.05, seed = 9)
  expect_equal(a$downsampling, b$downsampling)
  expect_equal(a$correlation, b$correlation)
})

test_that("random sets are matched, disjoint from the signature, and the same size", {
  f <- depth_fixture()
  x <- f$sim$counts
  sets <- sigsemble:::.signature_sets(f$sig, 40, rownames(x))
  set.seed(1)
  rand <- sigsemble:::.matched_random_sets(x, sets, n_random = 10, n_bins = 10)
  avg <- log1p(rowMeans(x))
  for (r in rand) {
    expect_length(r$up, length(sets$up))
    expect_length(r$down, length(sets$down))
    expect_false(any(c(r$up, r$down) %in% c(sets$up, sets$down)))
    expect_false(anyDuplicated(c(r$up, r$down)) > 0)
  }
  sig_mean <- mean(avg[c(sets$up, sets$down)])
  rand_mean <- mean(vapply(rand, function(r) mean(avg[c(r$up, r$down)]), numeric(1)))
  expect_lt(abs(sig_mean - rand_mean), 0.15)
})

test_that("the known compression bias is detected in sparse data", {
  skip_if_not_installed("AUCell")
  # sparse cells, highly expressed identity markers: lower depth pulls control
  # scores up and experimental scores down
  sim <- simulate_signature_data(n_genes = 4000, n_cells = 200, depth_scale = 0.05, depth_sd = 0.6,
                                 marker_boost = 4, seed = 11)
  sig <- derive_signature(sim$de_list)
  res <- check_depth_bias(sim$counts, sig, labels = sim$labels, n_top = 40, n_random = 5,
                          auc_max_rank = 0.05)
  cor_ctl <- res$correlation[res$correlation$group == "control", ]
  cor_exp <- res$correlation[res$correlation$group == "experimental", ]
  expect_lt(cor_ctl$rho_n_count, -0.2)
  expect_gt(cor_exp$rho_n_count, 0.2)
  expect_lt(median(res$cells$slope[sim$labels == "control"]), 0)
  expect_gt(median(res$cells$slope[sim$labels == "experimental"]), 0)
})

test_that("negative input is rejected and non-integer counts are rounded", {
  f <- depth_fixture()
  expect_error(check_depth_bias(f$sim$counts - 1, f$sig), "raw counts")
  x <- f$sim$counts * 1.0
  x[x > 0] <- x[x > 0] + 0.2
  expect_warning(res <- check_depth_bias(x, f$sig, n_top = 40, n_random = 0, auc_max_rank = 0.05,
                                         fractions = 0.5, seed = 2), "rounding")
  ref <- check_depth_bias(round(x), f$sig, n_top = 40, n_random = 0, auc_max_rank = 0.05,
                          fractions = 0.5, seed = 2)
  expect_equal(res$cells$score, ref$cells$score)
})

test_that("the gene filter is applied once and kept for the downsampled data", {
  f <- depth_fixture()
  x <- f$sim$counts
  res <- check_depth_bias(x, f$sig, n_top = 40, n_random = 2, auc_max_rank = 0.05,
                          min_detection = 0.2, fractions = 0.5, seed = 2)
  n_keep <- sum(rowSums(x > 0) > 0.2 * ncol(x))
  expect_equal(res$params$n_genes, n_keep)
  expect_equal(res$params$n_genes_input, nrow(x))
  ref <- score_signature(x, f$sig, n_top = 40, auc_max_rank = 0.05, min_detection = 0.2, seed = 2)
  expect_equal(res$cells$score, ref$score)
})
