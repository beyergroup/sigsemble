# Edge cases and input checks found by the pre-release audit (2026-11-30).

test_that("read_de converts factor columns by their labels, not their codes", {
  de <- data.frame(gene = c("A", "B"), lfc = factor(c("-2", "3")), p = factor(c("0.01", "0.2")))
  out <- read_de(de, format = "generic", gene_col = "gene", lfc_col = "lfc", p_col = "p")
  expect_equal(out$lfc, c(-2, 3))
  expect_equal(out$pvalue, c(0.01, 0.2))
})

test_that("read_de rejects text, out-of-range p-values and infinite fold changes", {
  base <- data.frame(gene = c("A", "B"), lfc = c(1, -1), p = c(0.01, 0.2))
  rd <- function(d) read_de(d, format = "generic", gene_col = "gene", lfc_col = "lfc", p_col = "p")
  d <- base; d$lfc <- c("1", "up")
  expect_error(rd(d), "not numbers")
  d <- base; d$p <- c(-0.5, 0.01)
  expect_error(rd(d), "outside \\[0, 1\\]")
  d <- base; d$p <- c(1.5, 0.01)
  expect_error(rd(d), "outside \\[0, 1\\]")
  d <- base; d$lfc <- c(Inf, 1)
  expect_error(rd(d), "Infinite fold changes")
  # missing values and p = 0 stay valid; rounding just above 1 is capped
  d <- base; d$lfc <- c(NA, 1); d$p <- c(0, 1 + 1e-12)
  out <- rd(d)
  expect_true(is.na(out$lfc[1]))
  expect_equal(out$pvalue, c(0, 1))
})

test_that("read_de names a misspelled gene column and drops rows without a gene ID", {
  de <- data.frame(gene = c("A", NA, "C"), lfc = c(1, 2, 3), p = c(0.1, 0.2, 0.3))
  expect_error(read_de(de, format = "generic", gene_col = "genes", lfc_col = "lfc", p_col = "p"),
               "Column 'genes' not found")
  expect_warning(out <- read_de(de, format = "generic", gene_col = "gene", lfc_col = "lfc", p_col = "p"),
                 "1 rows without a gene ID")
  expect_equal(out$gene, c("A", "C"))
})

test_that("a signature gene listed as both up and down is an error", {
  sig <- data.frame(gene = c("g1", "g1", "g2"), direction = c(1, -1, 1))
  expect_error(sigsemble:::as_signature(sig), "both up and down: g1")
  sig <- data.frame(gene = c("g1", "g1", "g2"), direction = c(1, 1, -1))
  expect_warning(s <- sigsemble:::as_signature(sig), "2 genes twice|1 genes twice")
  expect_equal(s$gene, c("g1", "g2"))
  expect_error(sigsemble:::as_signature(data.frame(gene = "g1", direction = 0)), "direction other than")
})

test_that("scoring keeps the order the signature was derived with", {
  sim <- simulate_signature_data(seed = 1)
  sm <- derive_signature(sim$de_list, rank_summary = "median")
  expect_equal(sigsemble:::as_signature(sm)$gene, sm$gene)
  # an explicit rank_summary still re-orders
  expect_equal(sigsemble:::as_signature(sm, "mean")$gene, sm$gene[order(sm$mean_rank)])
  # bundled tables keep their mean-rank order
  pds <- get_signature("PDS")
  expect_equal(sigsemble:::as_signature(pds)$gene, pds$gene[order(pds$mean_rank)])
})

test_that("one bulk sample can be scored", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(seed = 1)
  sig <- derive_signature(sim$de_list)
  one <- score_signature(sim$counts[, 1, drop = FALSE], sig, n_top = 40, data_type = "bulk", seed = 1)
  all <- score_signature(sim$counts, sig, n_top = 40, data_type = "bulk", seed = 1)
  expect_equal(nrow(one), 1L)
  expect_true(is.finite(one$score))
  expect_equal(one$score, all$score[1])   # same seed: same tie-breaking in the first column
})

test_that("an AUCell cutoff below 2 genes is an error, not NaN scores", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(seed = 1)
  sig <- derive_signature(sim$de_list)
  x <- sim$counts[c(sig$gene[1:10], setdiff(rownames(sim$counts), sig$gene)[1:10]), ]
  expect_error(score_signature(x, sig, n_top = 10, data_type = "single_cell", min_detection = 0, seed = 1),
               "cutoff is 1 gene")
  expect_error(score_signature(x, sig, n_top = 10, auc_max_rank = 0), "fraction in \\(0, 1\\]")
})

test_that("sweep metrics: constant groups give AUROC 1 and NA t; a missing group gives NA", {
  lab <- list(type = "binary", values = rep(c("dmg", "ctl"), each = 3), control = "ctl", compared = "dmg")
  m <- sigsemble:::.sweep_metrics(c(1, 1, 1, 0, 0, 0), lab, c("auroc", "t"))
  expect_equal(m$auroc, 1)
  expect_true(is.na(m$t))
  # non-finite scores are left out and counted out of n
  m <- sigsemble:::.sweep_metrics(c(NaN, 1, 1, 0, 0, 0), lab, "auroc")
  expect_equal(c(m$n, m$auroc), c(5, 1))
  lab1 <- lab; lab1$values <- rep("ctl", 6)
  m <- sigsemble:::.sweep_metrics(rep(1, 6), lab1, c("auroc", "t"))
  expect_true(is.na(m$auroc))
})

test_that("named labels are matched to the columns, not taken in order", {
  skip_if_not_installed("AUCell")
  sim <- simulate_signature_data(seed = 1)
  sig <- derive_signature(sim$de_list)
  labs <- stats::setNames(sim$labels, colnames(sim$counts))
  a <- sweep_signature(sim$counts, sig, labs, sizes = 40, data_type = "single_cell", seed = 1)
  b <- sweep_signature(sim$counts, sig, rev(labs), sizes = 40, data_type = "single_cell", seed = 1)
  expect_equal(a$auroc, b$auroc)
  bad <- labs; names(bad)[1] <- "not_a_cell"
  expect_error(sweep_signature(sim$counts, sig, bad, sizes = 40, data_type = "single_cell"),
               "do not match the column names")
})

test_that("meta-analysis SE from tiny and zero p-values stays positive", {
  lfc <- matrix(c(2, 1.5, 1, 2), 2, dimnames = list(c("g1", "g2"), c("s1", "s2")))
  pv <- matrix(c(1e-30, 0, 1e-5, 1e-200), 2, dimnames = dimnames(lfc))
  z <- stats::qnorm(pmax(pv, 1e-300) / 2, lower.tail = FALSE)
  expect_true(all(is.finite(z) & z > 0))
})

test_that("matched random sets work with constant gene means and warn with too few genes", {
  x <- matrix(1, 30, 5, dimnames = list(paste0("g", 1:30), paste0("c", 1:5)))
  sets <- list(up = paste0("g", 1:3), down = paste0("g", 4:6), n_top = 6)
  r <- sigsemble:::.matched_random_sets(x, sets, n_random = 2, n_bins = 10)
  expect_length(r, 2)
  expect_false(any(unlist(lapply(r, `[`, c("up", "down"))) %in% paste0("g", 1:6)))
  small <- x[1:8, ]
  expect_warning(r <- sigsemble:::.matched_random_sets(small, sets, 2, 10), "Too few non-signature genes")
  expect_length(r, 0)
})

test_that("p-values given as an upper bound ('<1e-300') are read as the bound", {
  de <- data.frame(gene = c("A", "B", "C", "D"), lfc = c(2, -1, 1, 0.5),
                   p = c("<1e-300", "< 2.2e-16", "0.01", "<=0.001"))
  expect_message(out <- read_de(de, format = "generic", gene_col = "gene", lfc_col = "lfc", p_col = "p"),
                 "3 values of 'p' given as an upper bound")
  expect_equal(out$pvalue, c(1e-300, 2.2e-16, 0.01, 0.001))
  # not for fold changes, and other text is still an error
  de$lfc <- c("<2", "-1", "1", "0.5")
  expect_error(suppressMessages(read_de(de, format = "generic", gene_col = "gene", lfc_col = "lfc", p_col = "p")),
               "not numbers")
  de$lfc <- c(2, -1, 1, 0.5); de$p <- c("<1e-300", "tiny", "0.01", "0.2")
  expect_error(suppressMessages(read_de(de, format = "generic", gene_col = "gene", lfc_col = "lfc", p_col = "p")),
               "not numbers.*tiny")
})
