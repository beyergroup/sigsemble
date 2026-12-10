sim_meta <- function(n_genes = 120, n_studies = 7, seed = 1) {
  set.seed(seed)
  s <- matrix(stats::runif(n_genes * n_studies, 0.1, 0.6), n_genes)
  y <- stats::rnorm(n_genes, 0, 0.5) +
    matrix(stats::rnorm(n_genes * n_studies, 0, stats::runif(n_genes, 0, 0.4)), n_genes) +
    matrix(stats::rnorm(n_genes * n_studies), n_genes) * s
  y[sample(length(y), 80)] <- NA
  s[is.na(y)] <- NA
  rownames(y) <- rownames(s) <- sprintf("g%03d", seq_len(n_genes))
  list(y = y, s = s)
}

test_that("per-gene estimates equal metafor::rma for DL, PM and REML", {
  skip_if_not_installed("metafor")
  d <- sim_meta()
  for (m in c("DL", "PM", "REML")) {
    for (kh in c(FALSE, TRUE)) {
      r <- .meta_analysis(d$y, d$s^2, m, kh)
      ref <- t(vapply(seq_len(nrow(d$y)), function(g) {
        ok <- !is.na(d$y[g, ])
        f <- metafor::rma(d$y[g, ok], d$s[g, ok]^2, method = m,
                          test = if (kh) "adhoc" else "z",
                          control = list(threshold = 1e-12, maxiter = 1000, tol = 1e-12))
        c(f$beta[1], f$se, f$tau2, f$I2, f$pval)
      }, numeric(5)))
      got <- as.matrix(r[, c("effect", "se", "tau2", "i2", "pvalue")])
      expect_equal(unname(got), unname(ref), tolerance = 1e-6, info = paste(m, kh))
    }
  }
})

test_that("a family of studies sharing controls has the Gleser-Olkin variance", {
  lfc <- matrix(c(1, 2, 3), 1, dimnames = list("g", c("a", "b", "c")))
  se <- matrix(c(0.2, 0.3, 0.5), 1, dimnames = dimnames(lfc))
  fam <- .collapse_families(lfc, se, c("f", "f", "f"), rho = 0.5)
  cov <- outer(c(0.2, 0.3, 0.5), c(0.2, 0.3, 0.5)) * 0.5
  diag(cov) <- c(0.2, 0.3, 0.5)^2
  expect_equal(fam$y[1, 1], 2)
  expect_equal(fam$v[1, 1], sum(cov) / 9)
  # one family per study leaves the estimates unchanged
  one <- .collapse_families(lfc, se, c("a", "b", "c"), rho = 0.5)
  expect_equal(one$y, lfc)
  expect_equal(one$v, se^2)
})

test_that("method = 'meta' finds the planted genes and orders by the lower bound", {
  sim <- simulate_signature_data(n_studies = 6, seed = 2)
  sig <- derive_signature(sim$de_list, method = "meta")
  expect_s3_class(sig, "sigsemble_signature")
  expect_gt(mean(sig$gene[1:30] %in% sim$truth$gene), 0.9)
  top <- sig[1:30, ]
  truth_dir <- sim$truth$direction[match(top$gene, sim$truth$gene)]
  ok <- !is.na(truth_dir)
  expect_equal(top$direction[ok], truth_dir[ok])
  expect_false(is.unsorted(-sig$lower))
  expect_true(all(sig$concordance >= 0.75))
  expect_equal(attr(sig, "params")$method, "meta")
  # the signature scores like a rank signature
  sc <- score_signature(sim$counts, sig, n_top = 20, seed = 1)
  expect_gt(mean(sc$score[sim$labels == "experimental"]), mean(sc$score[sim$labels == "control"]))
})

test_that("method = 'meta' needs standard errors unless se_from_pvalue", {
  de <- lapply(1:3, function(i) {
    data.frame(gene = c("a", "b", "c"), logFC = c(1, -1, 0.5) * i, PValue = c(0.01, 0.02, 0.5))
  })
  expect_error(derive_signature(de, method = "meta"), "standard errors")
  sig <- derive_signature(de, method = "meta", se_from_pvalue = TRUE, min_frac_consistent = 0.5)
  expect_setequal(sig$gene, c("a", "b", "c"))
  expect_error(derive_signature(de, method = "meta", families = c("x", "y")), "one label")
})

test_that("read_de keeps the DESeq2 lfcSE and derives limma's SE from t", {
  deseq <- data.frame(gene = c("A", "B"), log2FoldChange = c(1, -1), lfcSE = c(0.2, 0.4),
                      pvalue = c(0.01, 0.2))
  expect_equal(read_de(deseq)$se, c(0.2, 0.4))
  limma <- data.frame(ID = c("A", "B"), logFC = c(1, -1), t = c(4, -2), P.Value = c(0.01, 0.2))
  expect_equal(read_de(limma)$se, c(0.25, 0.5))
  edger <- data.frame(gene = c("A", "B"), logFC = c(1, -1), PValue = c(0.01, 0.2))
  expect_true(all(is.na(read_de(edger)$se)))
})

test_that("study_influence reports one row per left-out study", {
  sim <- simulate_signature_data(n_studies = 5, seed = 4)
  # a contradicting study: flip all fold changes of study 5
  sim$de_list$study5$log2FoldChange <- -sim$de_list$study5$log2FoldChange
  inf <- study_influence(sim$de_list, n_top = 20, method = "meta", min_frac_consistent = 0.6)
  expect_equal(inf$study, names(sim$de_list))
  expect_true(all(c("top_overlap", "rank_cor", "effect_change") %in% names(inf)))
  expect_equal(dim(attr(inf, "effect_change")), c(20L, 5L))
  # removing the flipped study moves the pooled effects most
  expect_equal(which.max(inf$effect_change), 5L)
  rk <- study_influence(sim$de_list, n_top = 20, min_frac_consistent = 0.6)
  expect_false("effect_change" %in% names(rk))
})
