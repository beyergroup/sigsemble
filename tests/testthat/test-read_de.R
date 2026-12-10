test_that("DESeq2, limma, edgeR and Seurat tables are detected", {
  genes <- c("A", "B", "C")
  deseq <- data.frame(baseMean = 1:3, log2FoldChange = c(1, -1, 0.5), stat = c(3, -2, 1),
                      pvalue = c(0.01, 0.02, 0.5), padj = 1, row.names = genes)
  limma <- data.frame(ID = genes, logFC = c(1, -1, 0.5), t = c(3, -2, 1), P.Value = c(0.01, 0.02, 0.5))
  edger <- data.frame(logFC = c(1, -1, 0.5), PValue = c(0.01, 0.02, 0.5), row.names = genes)
  seurat <- data.frame(p_val = c(0.01, 0.02, 0.5), avg_log2FC = c(1, -1, 0.5), row.names = genes)

  expect_equal(attr(read_de(deseq), "format"), "deseq2")
  expect_equal(attr(read_de(limma), "format"), "limma")
  expect_equal(attr(read_de(edger), "format"), "edger")
  expect_equal(attr(read_de(seurat), "format"), "seurat")
  for (tab in list(deseq, limma, edger, seurat)) {
    d <- read_de(tab)
    expect_equal(d$gene, genes)
    expect_equal(d$lfc, c(1, -1, 0.5))
    expect_equal(d$pvalue, c(0.01, 0.02, 0.5))
  }
  expect_equal(read_de(limma)$stat, c(3, -2, 1))
  expect_true(all(is.na(read_de(edger)$stat)))
})

test_that("a PyDESeq2 / write.csv file with an unnamed index column is read", {
  f <- tempfile(fileext = ".csv")
  writeLines(c(",baseMean,log2FoldChange,lfcSE,stat,pvalue,padj",
               "Nphs1,10,-2,0.3,-6,1e-9,1e-8",
               "Nphs2,20,-1,0.3,-3,1e-3,1e-2"), f)
  d <- read_de(f)
  expect_equal(d$gene, c("Nphs1", "Nphs2"))
  expect_equal(attr(d, "format"), "deseq2")
})

test_that("generic tables need lfc_col and p_col", {
  tab <- data.frame(sym = c("A", "B"), fc = c(1, -1), p = c(0.1, 0.2))
  expect_error(read_de(tab), "Could not detect")
  d <- read_de(tab, gene_col = "sym", lfc_col = "fc", p_col = "p")
  expect_equal(attr(d, "format"), "generic")
  expect_equal(d$gene, c("A", "B"))
})
