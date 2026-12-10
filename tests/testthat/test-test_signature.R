test_that("a shared signature gives 'yes', no shared signature 'no'", {
  sim <- simulate_signature_data(n_studies = 6, seed = 1)
  res <- test_signature(sim$de_list, n_top = 20, n_random = 100, seed = 1)
  expect_s3_class(res, "sigsemble_test")
  expect_match(res$verdict, "^yes")
  expect_equal(res$agreement$p_value[1], 1 / 2^5)
  expect_true(all(res$held_out$auroc > 0.9))

  null <- simulate_signature_data(n_studies = 6, shared = FALSE, seed = 1)
  res0 <- test_signature(null$de_list, n_top = 20, n_random = 100, seed = 1)
  expect_match(res0$verdict, "^no")
})

test_that("the flip enumeration is exact and complete", {
  sim <- simulate_signature_data(n_studies = 5, seed = 2)
  res <- suppressWarnings(test_signature(sim$de_list, n_top = 10, n_random = 20, seed = 1))
  expect_true(res$params$exact)
  expect_equal(res$params$n_patterns, 2^4)
  expect_equal(res$params$p_floor, 1 / 16)
  # brute force: the observed mean pairwise correlation from cor() directly
  sig <- sigsemble:::.signed_statistic(lapply(sim$de_list, read_de),
                                       Reduce(union, lapply(sim$de_list, function(d) d$gene)))
  keep <- rowSums(!is.na(sig)) >= 0.75 * 5
  r <- suppressWarnings(stats::cor(sig[keep, ], method = "spearman", use = "pairwise.complete.obs"))
  expect_equal(res$agreement$observed[1], mean(r[upper.tri(r)]))
  # flipping every study changes nothing
  flipped <- lapply(sim$de_list, function(d) { d$log2FoldChange <- -d$log2FoldChange; d$stat <- -d$stat; d })
  res_f <- suppressWarnings(test_signature(flipped, n_top = 10, n_random = 20, seed = 1))
  expect_equal(res_f$agreement$observed, res$agreement$observed)
  expect_equal(res_f$agreement$p_value, res$agreement$p_value)
})

test_that("few studies warn or stop, and the verdict is undetermined", {
  sim <- simulate_signature_data(n_studies = 4, seed = 1)
  expect_warning(res <- test_signature(sim$de_list, n_top = 10, n_random = 20, seed = 1),
                 "cannot reach p < 0.05")
  expect_match(res$verdict, "^undetermined")
  expect_equal(nrow(res$held_out), 4)
  expect_error(test_signature(sim$de_list[1:2]), "at least 3")
})

test_that("sampled flips and seeds are reproducible", {
  sim <- simulate_signature_data(n_studies = 7, n_genes = 300, seed = 3)
  a <- test_signature(sim$de_list, n_top = 10, n_random = 50, max_exact = 4, n_flip = 200, seed = 9)
  b <- test_signature(sim$de_list, n_top = 10, n_random = 50, max_exact = 4, n_flip = 200, seed = 9)
  expect_false(a$params$exact)
  expect_equal(a$params$n_patterns, 201)
  expect_identical(a, b)
})

test_that("families are flipped and left out together", {
  sim <- simulate_signature_data(n_studies = 7, seed = 4)
  fam <- c("a", "a", "b", "c", "d", "e", "f")
  res <- test_signature(sim$de_list, n_top = 10, n_random = 20, seed = 1, families = fam, method = "meta")
  expect_equal(res$params$n_units, 6)
  expect_equal(res$params$n_patterns, 2^5)
  expect_equal(nrow(res$held_out), 7)
  expect_output(print(res), "in 6 families")
})

test_that("shared = TRUE leaves the simulation unchanged", {
  expect_identical(simulate_signature_data(seed = 1), simulate_signature_data(shared = TRUE, seed = 1))
})

test_that("with families, the genes-passing count matches derive_signature()", {
  sim <- simulate_signature_data(n_studies = 7, seed = 5)
  fam <- c("A", "A", "A", "B", "C", "D", "E")
  res <- suppressWarnings(test_signature(sim$de_list, n_top = 10, n_random = 20, seed = 1, families = fam))
  sig <- derive_signature(sim$de_list, families = fam)
  expect_equal(res$agreement$observed[2], nrow(sig))
  plain <- suppressWarnings(test_signature(sim$de_list, n_top = 10, n_random = 20, seed = 1))
  expect_equal(plain$agreement$observed[2], nrow(derive_signature(sim$de_list)))
})

test_that("a copy of a table leaves its family's held-out result unchanged", {
  sim <- simulate_signature_data(n_studies = 7, seed = 5)
  de <- sim$de_list
  dup <- c(de, de[1])
  names(dup)[8] <- "copy1"
  fam <- c(names(de), names(de)[1])
  res <- suppressWarnings(test_signature(dup, n_top = 10, n_random = 200, seed = 1, families = fam))
  h <- res$held_out
  orig <- h[h$study == names(de)[1], ]
  copy <- h[h$study == "copy1", ]
  # the copy is compared with the same random genes as its original
  expect_equal(copy$random_mean, orig$random_mean)
  expect_equal(copy$random_q975, orig$random_q975)
  # so the family summary is that of one table: no narrower null from the copy
  hf <- res$held_out_family[res$held_out_family$family == names(de)[1], ]
  expect_equal(hf$n_tables, 2)
  expect_equal(hf$auroc, orig$auroc)
  expect_equal(hf$random_mean, orig$random_mean)
  expect_equal(hf$p_value, orig$p_value)
})

test_that("tables without families draw their random genes as before", {
  # one table per unit uses the per-table pool; this keeps ungrouped results unchanged
  sim <- simulate_signature_data(n_studies = 6, seed = 3)
  a <- suppressWarnings(test_signature(sim$de_list, n_top = 10, n_random = 50, seed = 2))
  b <- suppressWarnings(test_signature(sim$de_list, n_top = 10, n_random = 50, seed = 2,
                                       families = names(sim$de_list)))
  expect_equal(a$held_out$p_value, b$held_out$p_value)
  expect_equal(a$held_out$random_mean, b$held_out$random_mean)
})

test_that("families: pairs within a family are left out, families weigh the same", {
  sim <- simulate_signature_data(n_studies = 6, seed = 3)
  base <- suppressWarnings(test_signature(sim$de_list, n_top = 10, n_random = 20, seed = 1))
  # copy study 1 forty times into its own family: the statistic must not move
  dup <- c(sim$de_list, rep(sim$de_list[1], 40))
  names(dup) <- c(names(sim$de_list), paste0("copy", 1:40))
  fam <- c(names(sim$de_list), rep(names(sim$de_list)[1], 40))
  res <- suppressWarnings(test_signature(dup, n_top = 10, n_random = 20, seed = 1, families = fam))
  expect_equal(res$params$n_units, 6)
  expect_equal(res$agreement$observed[1], base$agreement$observed[1], tolerance = 1e-12)
  expect_equal(res$agreement$p_value[1], base$agreement$p_value[1])
  # one summary per family; the verdict counts families
  expect_equal(nrow(res$held_out_family), 6)
  expect_equal(res$held_out_family$n_tables[1], 41)
  expect_match(res$verdict, "of 6 left-out families")
  expect_null(base$held_out_family)
})

test_that("failed folds say why and do not count as failed replication", {
  sim <- simulate_signature_data(n_studies = 6, seed = 1)
  expect_error(test_signature(sim$de_list, n_top = 10, n_random = 20, method = "nonsense"),
               "should be one of|arg")
  # only up-genes in the top list: no AUROC, status says so, verdict does not count them
  res <- suppressWarnings(test_signature(sim$de_list, n_top = 1, n_random = 20, seed = 1))
  expect_true(all(res$held_out$status != "ok"))
  expect_match(res$held_out$status[1], "one direction only")
  expect_match(res$verdict, "^undetermined|^no")
})

test_that("the minimum number of studies follows alpha", {
  sim <- simulate_signature_data(n_studies = 6, seed = 1)
  expect_warning(res <- test_signature(sim$de_list, n_top = 10, n_random = 20, alpha = 0.01, seed = 1),
                 "cannot reach p < 0.01 below 8")
  expect_match(res$verdict, "at least 8")
})
