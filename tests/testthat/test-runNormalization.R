context("Testing runNormalization")

set.seed(1)
counts <- Matrix::Matrix(matrix(rpois(20 * 10, 2), nrow = 20,
                                dimnames = list(paste0("g", 1:20),
                                                paste0("c", 1:10))),
                         sparse = TRUE)
sce <- SingleCellExperiment(list(counts = counts))

test_that("pseudocountsBeforeNorm leaves the input assay unchanged", {
  plusOne <- sce
  assay(plusOne, "counts") <- counts + 1
  # one Seurat method, one scater method, and no normalization
  for (method in list("LogNormalize", "logNormCounts", NULL)) {
    res <- runNormalization(sce, useAssay = "counts", outAssayName = "norm",
                            normalizationMethod = method,
                            transformation = if (is.null(method)) "log2",
                            pseudocountsBeforeNorm = 1, verbose = FALSE)
    expected <- runNormalization(plusOne, useAssay = "counts",
                                 outAssayName = "norm",
                                 normalizationMethod = method,
                                 transformation = if (is.null(method)) "log2",
                                 verbose = FALSE)
    expect_identical(assay(res, "counts"), counts)
    expect_equal(as.matrix(assay(res, "norm")),
                 as.matrix(assay(expected, "norm")))
  }
})

test_that("the later steps leave the input assay unchanged", {
  res <- runNormalization(sce, useAssay = "counts", outAssayName = "norm",
                          normalizationMethod = NULL, scale = TRUE,
                          transformation = "log2", pseudocountsBeforeNorm = 1,
                          pseudocountsBeforeTransform = 1, trim = c(1, -1),
                          verbose = FALSE)
  expect_identical(assay(res, "counts"), counts)
  logged <- log2(as.matrix(counts) + 2)
  expected <- t(scale(t(logged)))
  expect_equal(as.matrix(assay(res, "norm")),
               pmax(pmin(expected[, ], 1), -1))
})

test_that("runNormalization can still replace its input assay", {
  res <- runNormalization(sce, useAssay = "counts", outAssayName = "counts",
                          normalizationMethod = NULL,
                          pseudocountsBeforeNorm = 1, verbose = FALSE)
  expect_equal(as.matrix(assay(res, "counts")), as.matrix(counts) + 1)
})
