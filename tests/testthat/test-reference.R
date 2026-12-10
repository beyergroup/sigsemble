# Acceptance test of v0.1: identical results to the
# original SharedFunctions.R on synthetic data. Fixtures are produced by
# data-raw/reference_fixtures.R.

fixture <- function(name) test_path("fixtures", name)

test_that("derive_signature() matches damage_signature.func()", {
  skip_if_not(file.exists(fixture("reference_signature.tsv")), "reference fixtures not generated yet")
  ref <- utils::read.delim(fixture("reference_signature.tsv"), stringsAsFactors = FALSE)
  sim <- simulate_signature_data(seed = 42)
  sig <- derive_signature(sim$de_list)
  expect_equal(sig$gene, ref$gene_symbol)
  expect_equal(sig$mean_rank, ref$mean_rank)
  expect_equal(sig$median_rank, ref$median_rank)
  expect_equal(sig$direction, ref$direction_foldchange)
})

test_that("score_signature() matches DS_calc.func()", {
  skip_if_not_installed("AUCell")
  skip_if_not(file.exists(fixture("reference_scores.tsv")), "reference fixtures not generated yet")
  ref <- utils::read.delim(fixture("reference_scores.tsv"), stringsAsFactors = FALSE)
  sim <- simulate_signature_data(seed = 42)
  sig <- derive_signature(sim$de_list)
  for (cfg in split(ref, list(ref$ntop, ref$ceilThrsh), drop = TRUE)) {
    sc <- score_signature(sim$counts, sig, n_top = cfg$ntop[1], auc_max_rank = cfg$ceilThrsh[1],
                          seed = 1)
    expect_equal(sc$score, cfg$score, tolerance = 1e-12)
  }
})
