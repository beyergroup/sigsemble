test_that("each size gives the scores of score_signature()", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 40, seed = 11)
  sig <- derive_signature(sim$de_list)
  sizes <- c(3, 10, 25, 40)
  sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = sizes, data_type = "single_cell",
                        auc_max_rank = 0.1, seed = 3)
  expect_equal(sw$n_top, sizes)
  expect_true(all(sw$level == "cell"))
  lab <- sim$labels
  for (k in sizes) {
    sc <- score_signature(sim$counts, sig, n_top = k, data_type = "single_cell", auc_max_rank = 0.1, seed = 3)$score
    a <- sc[lab == "experimental"]
    b <- sc[lab == "control"]
    row <- sw[sw$n_top == k, ]
    expect_equal(row$mean_diff, mean(a) - mean(b))
    expect_equal(row$t, unname(stats::t.test(a, b)$statistic))
    w <- suppressWarnings(stats::wilcox.test(a, b))$statistic
    expect_equal(row$auroc, unname(w) / (length(a) * length(b)))
  }
  expect_equal(attr(sw, "control"), "control")
  expect_equal(attr(sw, "compared"), "experimental")
  expect_equal(attr(sw, "auc_max_rank"), 0.1)
})

test_that("planted signatures separate the groups", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 40, seed = 12)
  sig <- derive_signature(sim$de_list)
  sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = c(10, 40), seed = 1)
  expect_true(all(sw$auroc > 0.8))
  expect_true(all(sw$t > 0))
})

test_that("sample means give sample-level rows next to the cell-level ones", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 40, seed = 13)
  sig <- derive_signature(sim$de_list)
  sample_id <- paste0(sim$labels, "_", rep(1:4, length.out = length(sim$labels)))
  sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = c(10, 20), sample_id = sample_id,
                        data_type = "single_cell", seed = 1)
  expect_setequal(unique(sw$level), c("cell", "sample"))
  s <- sw[sw$level == "sample", ]
  expect_equal(s$n_compared, c(4, 4))
  expect_equal(s$n_control, c(4, 4))
  # sample means by hand
  sc <- score_signature(sim$counts, sig, n_top = 10, data_type = "single_cell", seed = 1)$score
  m <- tapply(sc, sample_id, mean)
  grp <- sub("_[0-9]+$", "", names(m))
  expect_equal(s$mean_diff[s$n_top == 10], mean(m[grp == "experimental"]) - mean(m[grp == "control"]))
  # a sample with two labels is an error
  bad <- sample_id
  bad[1] <- sample_id[sim$labels == "experimental"][1]
  expect_error(sweep_signature(sim$counts, sig, sim$labels, sizes = 10, sample_id = bad, seed = 1),
               "more than one label")
})

test_that("numeric labels give Spearman correlations", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 30, seed = 14)
  sig <- derive_signature(sim$de_list)
  sc <- score_signature(sim$counts, sig, n_top = 20, data_type = "single_cell", seed = 2)$score
  covar <- sc + stats::rnorm(length(sc), sd = 0.01)
  sw <- sweep_signature(sim$counts, sig, covar, sizes = 20, data_type = "single_cell", seed = 2)
  expect_equal(attr(sw, "label_type"), "continuous")
  expect_equal(sw$rho, unname(stats::cor(sc, covar, method = "spearman")))
  expect_false("auroc" %in% names(sw))
})

test_that("groups, sizes and labels are checked", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 20, seed = 15)
  sig <- derive_signature(sim$de_list)
  three <- rep(c("wt", "a", "b"), length.out = length(sim$labels))
  expect_error(sweep_signature(sim$counts, sig, three, sizes = 10), "choose the one compared")
  sw <- sweep_signature(sim$counts, sig, three, sizes = 10, compare = "b", seed = 1)
  expect_equal(attr(sw, "control"), "wt")
  expect_equal(attr(sw, "compared"), "b")
  expect_error(sweep_signature(sim$counts, sig, three, sizes = 10, compare = "zz"), "not a label")
  expect_error(sweep_signature(sim$counts, sig, sim$labels[-1], sizes = 10), "one value per column")
  expect_message(sweep_signature(sim$counts, sig, sim$labels, sizes = c(10, 1e6), seed = 1),
                 "beyond the signature length")
  # missing labels are dropped
  lab <- sim$labels
  lab[1:3] <- NA
  expect_message(sw <- sweep_signature(sim$counts, sig, lab, sizes = 10, seed = 1), "dropped 3 columns")
  expect_equal(sw$n, length(lab) - 3)
  # metric selects the columns
  sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = 10, metric = "t", seed = 1)
  expect_false("auroc" %in% names(sw))
  expect_true("t" %in% names(sw))
})

test_that("the default size grid", {
  expect_equal(.sweep_sizes(NULL, 1000), c(1:100, seq(110, 300, 10), seq(400, 1000, 100)))
  expect_equal(.sweep_sizes(NULL, 42), 1:42)
  # lengths between the steps: the published PDS (381) and HDS (2,614) end at the full length
  expect_equal(.sweep_sizes(NULL, 381), c(1:100, seq(110, 300, 10), 381))
  expect_equal(.sweep_sizes(NULL, 2614), c(1:100, seq(110, 300, 10), seq(400, 2600, 100), 2614))
  expect_equal(.sweep_sizes(NULL, 105), c(1:100, 105))
  expect_equal(.sweep_sizes(NULL, 300), c(1:100, seq(110, 300, 10)))
  expect_error(.sweep_sizes(0, 10), "positive")
})

test_that("sizes whose genes are missing from x are skipped", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 20, seed = 16)
  sig <- derive_signature(sim$de_list)
  x <- sim$counts[!rownames(sim$counts) %in% sig$gene[1:5], ]
  expect_message(sw <- sweep_signature(x, sig, sim$labels, sizes = c(2, 30), seed = 1), "skipped 1 sizes")
  expect_equal(sw$n_top, 30)
})
