test_that("planted genes come out on top with the right direction", {
  sim <- simulate_signature_data(seed = 2)
  sig <- derive_signature(sim$de_list)
  expect_s3_class(sig, "sigsemble_signature")
  k <- nrow(sim$truth)
  # published rule: genes missing from a study get its bottom rank and drop
  # down, so check genes measured in every study ...
  full <- sig[sig$n_studies == length(sim$de_list), ]
  n_full <- sum(sim$truth$gene %in% full$gene)
  expect_gt(mean(full$gene[seq_len(n_full)] %in% sim$truth$gene), 0.9)
  # ... while ignoring missing studies keeps all planted genes on top
  na <- derive_signature(sim$de_list, missing_rank = "na")
  expect_gt(mean(na$gene[seq_len(k)] %in% sim$truth$gene), 0.9)
  top <- sig[seq_len(k), ]
  truth_dir <- sim$truth$direction[match(top$gene, sim$truth$gene)]
  expect_equal(top$direction[!is.na(truth_dir)], truth_dir[!is.na(truth_dir)])
  expect_false(is.unsorted(sig$mean_rank))
})

test_that("filters follow the 75% rules", {
  mk <- function(lfc, p, genes = c("g1", "g2", "g3")) {
    data.frame(gene = genes, log2FoldChange = lfc, pvalue = p)
  }
  de <- list(
    s1 = mk(c(1, 1, 1), c(0.01, 0.02, 0.03)),
    s2 = mk(c(1, -1, 1), c(0.01, 0.02, 0.03)),
    s3 = mk(c(1, -1, 1), c(0.01, 0.02, 0.03)),
    s4 = mk(c(1, 1), c(0.01, 0.02), genes = c("g1", "g2"))
  )
  sig <- derive_signature(de)
  # g2: signs split 2/2 -> dropped; g3: in 3/4 studies -> kept
  expect_setequal(sig$gene, c("g1", "g3"))
  expect_equal(sig$n_studies[sig$gene == "g3"], 3)
})

test_that("missing genes get the bottom rank by default, or are ignored with 'na'", {
  de <- list(
    s1 = data.frame(gene = c("a", "b", "c"), log2FoldChange = 1, pvalue = c(0.01, 0.02, 0.03)),
    s2 = data.frame(gene = c("a", "b", "c"), log2FoldChange = 1, pvalue = c(0.01, 0.02, 0.03)),
    s3 = data.frame(gene = c("a", "b", "c"), log2FoldChange = 1, pvalue = c(0.01, 0.02, 0.03)),
    s4 = data.frame(gene = c("b", "c"), log2FoldChange = 1, pvalue = c(0.01, 0.02))
  )
  bottom <- derive_signature(de)
  expect_equal(bottom$mean_rank[bottom$gene == "a"], (1 + 1 + 1 + 3) / 4)
  na <- derive_signature(de, missing_rank = "na")
  expect_equal(na$mean_rank[na$gene == "a"], 1)
})

test_that("gene_universe restricts the genes and one table only warns", {
  sim <- simulate_signature_data(seed = 3)
  sig <- derive_signature(sim$de_list, gene_universe = sim$truth$gene)
  expect_true(all(sig$gene %in% sim$truth$gene))
  expect_warning(derive_signature(sim$de_list[1]), "single-study")
})

test_that("rank method: families give each family one vote", {
  mk <- function(p, lfc = 1, genes = c("a", "b", "c")) {
    data.frame(gene = genes, log2FoldChange = lfc, pvalue = p)
  }
  # f1 has three near-identical contrasts that favour "c"; f2 and f3 favour "a"
  de <- list(x1 = mk(c(0.03, 0.02, 0.01)), x2 = mk(c(0.03, 0.02, 0.01)), x3 = mk(c(0.03, 0.02, 0.01)),
             y = mk(c(0.01, 0.02, 0.03)), z = mk(c(0.01, 0.02, 0.03)))
  plain <- derive_signature(de)
  expect_equal(plain$gene[1], "c")                       # the repeated family outvotes the others
  fam <- derive_signature(de, families = c("f1", "f1", "f1", "f2", "f3"))
  expect_equal(fam$gene[1], "a")
  # weighted mean rank of "a": f1 contributes rank 3 once, f2 and f3 rank 1 -> (3 + 1 + 1) / 3
  expect_equal(fam$mean_rank[fam$gene == "a"], 5 / 3)
  expect_equal(fam$median_rank[fam$gene == "a"], 1)
  expect_equal(fam$n_families, c(3, 3, 3))
  expect_equal(attr(fam, "params")$n_families, 3)
})

test_that("rank method: filters count families, a half-measured family counts half", {
  mk <- function(lfc, genes) data.frame(gene = genes, log2FoldChange = lfc, pvalue = 0.01)
  de <- list(a1 = mk(c(1, -1), c("g", "h")), a2 = mk(1, "g"),
             b = mk(c(1, -1), c("g", "h")), c = mk(c(1, -1), c("g", "h")))
  fams <- c("A", "A", "B", "C")
  # h: measured in 0.5 + 1 + 1 = 2.5 of 3 families (83 %), down wherever measured
  sig <- derive_signature(de, families = fams)
  expect_setequal(sig$gene, c("g", "h"))
  expect_equal(sig$direction[sig$gene == "h"], -1)
  expect_equal(sig$n_families[sig$gene == "h"], 3)
  expect_equal(sig$n_studies[sig$gene == "h"], 3)
  expect_true("h" %in% derive_signature(de, families = fams, min_frac_detected = 0.8)$gene)
  expect_false("h" %in% derive_signature(de, families = fams, min_frac_detected = 0.9)$gene)
  # direction filter at 100 %: h has 2.5 of 3 family votes down -> dropped; g has 3 of 3 up
  strict <- derive_signature(de, families = fams, min_frac_consistent = 1)
  expect_equal(strict$gene, "g")
})

test_that("rank method: singleton families reproduce the unweighted result exactly", {
  sim <- simulate_signature_data(seed = 4)
  a <- derive_signature(sim$de_list)
  b <- derive_signature(sim$de_list, families = names(sim$de_list))
  expect_identical(as.data.frame(a), as.data.frame(b))
  # weighted path with equal weights (all families of size 2) keeps the unweighted order
  dup <- stats::setNames(sim$de_list[c(1, 1, 2, 2, 3, 3)], paste0("s", 1:6))
  w <- derive_signature(dup, families = rep(c("A", "B", "C"), each = 2))
  u <- derive_signature(sim$de_list[1:3])
  expect_equal(w$gene, u$gene)
  expect_equal(w$mean_rank, u$mean_rank)
  expect_equal(w$median_rank, u$median_rank)
  expect_error(derive_signature(sim$de_list, families = c("a", "b")), "one label per DE table")
})

test_that(".weighted_median equals median() for equal weights", {
  for (x in list(c(3, 1, 2), c(4, 1, 3, 2), c(5, NA, 1))) {
    expect_equal(sigsemble:::.weighted_median(x, rep(0.5, length(x))), stats::median(x, na.rm = TRUE))
  }
  expect_equal(sigsemble:::.weighted_median(c(1, 2, 3), c(0.2, 0.2, 1)), 3)
})
