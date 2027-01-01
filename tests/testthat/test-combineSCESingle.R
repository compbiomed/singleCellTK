# With one cell, gene or dimension, a matrix must not become a vector
context("Testing objects with a single cell or gene in combineSCE")

makeSCE <- function(cells, genes, value, sparse = TRUE) {
  counts <- outer(seq_along(genes), value, "+")
  dimnames(counts) <- list(genes, cells)
  if (sparse) counts <- as(counts, "dgCMatrix")
  sce <- SingleCellExperiment(list(counts = counts))
  sce$score <- value
  rowData(sce)$symbol <- toupper(genes)
  sce
}
genes <- paste0("g", 1:3)

test_that("an object with a single cell can be combined", {
  for (sparse in c(TRUE, FALSE)) {
    one <- makeSCE("a1", genes[2:3], 10, sparse)
    two <- makeSCE(c("b1", "b2"), genes, c(20, 30), sparse)
    for (combined in c(TRUE, FALSE)) {
      expect_no_error(
        res <- combineSCE(list(a = one, b = two), combined = combined)
      )
      if (!combined) {
        expect_equal(dim(res$a), c(3, 1))
        res <- cbind(res$a, res$b)
      }
      expect_equal(res$score, c(10, 20, 30))
      # The first object doesn't have the last gene
      expected <- cbind(a1 = c(11, 12, 0), b1 = c(22, 23, 21),
                        b2 = c(32, 33, 31))
      rownames(expected) <- c("g2", "g3", "g1")
      expect_equal(as.matrix(assay(res, "counts")), expected)
    }
  }
})

test_that("objects that only share a single gene can be combined", {
  one <- makeSCE(c("a1", "a2"), "g1", c(10, 20))
  two <- makeSCE(c("b1", "b2"), "g1", c(30, 40))
  expect_no_error(res <- combineSCE(list(a = one, b = two)))
  expect_equal(dim(res), c(1, 4))
  expect_equal(assay(res, "counts")["g1", ],
               c(a1 = 11, a2 = 21, b1 = 31, b2 = 41))
  expect_equal(rownames(res), "g1")
})

test_that("repeated genes are still removed for a single cell", {
  one <- makeSCE("a1", c("g1", "g1", "g2"), 10)
  two <- makeSCE(c("b1", "b2"), genes, c(20, 30))
  expect_no_error(
    res <- suppressWarnings(combineSCE(list(a = one, b = two)))
  )
  expect_equal(assay(res, "counts")[, "a1"], c(g1 = 11, g2 = 13, g3 = 0))
  expect_equal(rowData(res)$symbol, c("G1", "G2", "G3"))
})

test_that("objects without rowData variables can be combined", {
  one <- makeSCE(c("a1", "a2"), c("g1", "g1", "g2"), c(10, 20))
  two <- makeSCE(c("b1", "b2"), genes, c(20, 30))
  three <- makeSCE(c("c1", "c2"), genes[2:3], c(40, 50))
  rowData(one) <- rowData(two) <- rowData(three) <- NULL
  res <- combineSCE(list(a = two, b = three))
  # The same variable as for objects with rowData
  expect_equal(as.list(rowData(res)), list(rownames = genes))
  # With a repeated gene, which is removed
  expect_no_error(
    res <- suppressWarnings(combineSCE(list(a = one, b = two)))
  )
  expect_equal(as.list(rowData(res)), list(rownames = genes))
  expect_equal(assay(res, "counts")[, "a1"], c(g1 = 11, g2 = 13, g3 = 0))
})

test_that("embeddings with a single dimension can be combined", {
  one <- makeSCE("a1", genes, 10)
  two <- makeSCE(c("b1", "b2"), genes, c(20, 30))
  reducedDim(one, "PCA") <- cbind(PC1 = 10)
  reducedDim(two, "PCA") <- cbind(PC1 = c(20, 30))
  expect_no_error(res <- combineSCE(list(a = one, b = two)))
  expect_equal(unname(reducedDim(res, "PCA")), cbind(c(10, 20, 30)))
  # and with more dimensions in the other object
  reducedDim(two, "PCA") <- cbind(PC1 = c(20, 30), PC2 = c(21, 31))
  expect_no_error(res <- combineSCE(list(a = one, b = two)))
  expect_equal(unname(reducedDim(res, "PCA")),
               cbind(c(10, 20, 30), c(NA, 21, 31)))
})
