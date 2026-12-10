plot_to_null <- function(expr) {
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) })
  force(expr)
}

test_that("test_signature() keeps its null, and plot() draws all panels", {
  sim <- simulate_signature_data(n_studies = 6, seed = 1)
  tst <- test_signature(sim$de_list, n_top = 20, n_random = 50, seed = 1)
  expect_length(tst$null$correlation, tst$params$n_patterns - 1)
  expect_equal(tst$agreement$null_mean[1], mean(tst$null$correlation))
  expect_invisible(plot_to_null(plot(tst, which = 1:3)))
  tst$null <- NULL
  expect_error(plot_to_null(plot(tst, which = 1)), "no null distribution")
})

test_that("plots of signatures, sweeps, depth bias and scores run", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(n_cells = 40, seed = 1)
  sig <- derive_signature(sim$de_list)
  expect_invisible(plot_to_null(plot(sig, n = 20)))
  expect_invisible(plot_to_null(plot(sig, n = 20, de_list = sim$de_list)))

  sample_id <- paste(sim$labels, rep(1:3, length.out = length(sim$labels)))
  sw <- sweep_signature(sim$counts, sig, sim$labels, sizes = c(5, 10, 20, 40), sample_id = sample_id,
                        data_type = "single_cell", seed = 1)
  expect_s3_class(sw, "sigsemble_sweep")
  expect_s3_class(sw, "data.frame")
  expect_invisible(plot_to_null(plot(sw)))
  expect_invisible(plot_to_null(plot(sw, metric = "cohens_d")))
  expect_error(plot_to_null(plot(sw, metric = "nope")), "No column")

  db <- check_depth_bias(sim$counts, sig, labels = sim$labels, n_top = 40, n_random = 3,
                         data_type = "single_cell", seed = 1)
  expect_invisible(plot_to_null(plot(db)))

  sc <- score_signature(sim$counts, sig, n_top = 40, data_type = "single_cell", seed = 1)
  means <- plot_to_null(plot_scores(sc, sim$labels, sample_id))
  expect_equal(nrow(means), length(unique(sample_id)))
  expect_equal(as.character(means$group[1]), "control")       # control first
  expect_equal(sum(means$n), ncol(sim$counts))
  per_group <- plot_to_null(plot_scores(sc$score, sim$labels))
  expect_equal(nrow(per_group), 2)
  expect_error(plot_to_null(plot_scores(sc, sim$labels, rep("one", length(sim$labels)))), "more than one group")
})
