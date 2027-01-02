# Batch Correction Functions
library(singleCellTK)
context("Testing Batch Correction functions")
data(sceBatches, package = "singleCellTK")

sceBatches <- scaterlogNormCounts(sceBatches, "logcounts")

test_that(desc = "Testing Limma Batch Correction", {
  sceBatches <- runLimmaBC(inSCE = sceBatches)
  testthat::expect_true("LIMMA" %in% assayNames(sceBatches))

  # Also plotting function at this point
  p <- plotBatchCorrCompare(sceBatches, "LIMMA")
  testthat::expect_is(p, "gtable")
})

test_that(desc = "Testing ComBat_seq without covariate", {
  sceBatches <- runComBatSeq(inSCE = sceBatches, assayName = "CBS1")

  testthat::expect_true("CBS1" %in% assayNames(sceBatches))
})

test_that(desc = "Testing ComBat_seq with covariate", {
  sceBatches <- runComBatSeq(inSCE = sceBatches, assayName = "CBS2",
                             covariates = "cell_type")

  testthat::expect_true("CBS2" %in% assayNames(sceBatches))
})

test_that(desc = "Testing MNN", {
  sceBatches <- runMNNCorrect(inSCE = sceBatches)

  testthat::expect_true("MNN" %in% assayNames(sceBatches))
})

test_that(desc = "Testing Harmony", {
  testthat::skip_if_not_installed("harmony")
  sceBatches <- scaterPCA(sceBatches, useAssay = "logcounts",
                          reducedDimName = "PCA", nComponents = 10,
                          useFeatureSubset = NULL)

  # from a reducedDim
  sceRD <- runHarmony(inSCE = sceBatches, useReducedDim = "PCA",
                      nComponents = 10, verbose = FALSE)
  testthat::expect_true("HARMONY" %in% reducedDimNames(sceRD))
  hRD <- SingleCellExperiment::reducedDim(sceRD, "HARMONY")
  testthat::expect_equal(nrow(hRD), ncol(sceBatches))
  testthat::expect_equal(ncol(hRD), 10)
  testthat::expect_true(all(is.finite(hRD)))
  testthat::expect_equal(metadata(sceRD)$batchCorr$HARMONY$method, "harmony")

  # from a full-size assay: PCA is computed internally for harmony >= 1.0.0.
  # The assay input is expected to warn; pin that warning rather than
  # suppressing all of them.
  testthat::expect_warning(
    sceAssay <- runHarmony(inSCE = sceBatches, useAssay = "logcounts",
                           nComponents = 10, verbose = FALSE),
    "recommended")
  testthat::expect_true("HARMONY" %in% reducedDimNames(sceAssay))
  hAssay <- SingleCellExperiment::reducedDim(sceAssay, "HARMONY")
  testthat::expect_equal(nrow(hAssay), ncol(sceBatches))
  testthat::expect_equal(ncol(hAssay), 10)
  testthat::expect_true(all(is.finite(hAssay)))

  # same seed gives the same result
  sceRD2 <- runHarmony(inSCE = sceBatches, useReducedDim = "PCA",
                       nComponents = 10, verbose = FALSE)
  testthat::expect_equal(
    hRD, SingleCellExperiment::reducedDim(sceRD2, "HARMONY"))
})

test_that("BBKNN stores an embedding of the corrected data (#857)", {
  skip_if_not(reticulate::py_module_available("bbknn"),
              "BBKNN is not available")
  # runBBKNN() also uses it
  skip_if_not(reticulate::py_module_available("scanpy"),
              "Scanpy is not available")
  res <- runBBKNN(inSCE = sceBatches)
  expect_true("BBKNN" %in% reducedDimNames(res))
  embedding <- reducedDim(res, "BBKNN")
  expect_equal(dim(embedding), c(ncol(sceBatches), 50))
  expect_true(all(is.finite(embedding)))
})

test_that("Scanorama works for dense and sparse data (#857)", {
  skip_if_not(reticulate::py_module_available("scanorama"),
              "Scanorama is not available")
  # runSCANORAMA() uses it to make the AnnData object
  skip_if_not(reticulate::py_module_available("scanpy"),
              "Scanpy is not available")
  res <- runSCANORAMA(inSCE = sceBatches)
  expect_true("SCANORAMA" %in% assayNames(res))
  corrected <- assay(res, "SCANORAMA")
  expect_equal(dimnames(corrected), dimnames(sceBatches))
  expect_true(all(is.finite(corrected)))

  assay(sceBatches, "sparse") <- methods::as(
    as.matrix(assay(sceBatches, "logcounts")), "CsparseMatrix"
  )
  res <- runSCANORAMA(inSCE = sceBatches, useAssay = "sparse")
  expect_equal(assay(res, "SCANORAMA"), corrected)
})

test_that(desc = "runMNNCorrect hides batchelor's internal deprecations", {
  expect_no_warning(runMNNCorrect(inSCE = sceBatches, assayName = "MNN2"),
                    class = "deprecatedWarning")
})

test_that(desc = "runFastMNN hides batchelor's internal deprecations", {
  expect_no_warning(
    res <- runFastMNN(sceBatches, useAssay = "logcounts",
                      reducedDimName = "fastMNN"),
    class = "deprecatedWarning"
  )
  expect_true("fastMNN" %in% reducedDimNames(res))
  expect_equal(nrow(reducedDim(res, "fastMNN")), ncol(sceBatches))
})

test_that(desc = "runFastMNN on a reducedDim hides batchelor's deprecations", {
  scePCA <- scaterPCA(sceBatches, useAssay = "logcounts",
                      useFeatureSubset = NULL, reducedDimName = "PCA")
  expect_no_warning(
    res <- runFastMNN(scePCA, useAssay = NULL, useReducedDim = "PCA",
                      reducedDimName = "reducedMNN"),
    class = "deprecatedWarning"
  )
  expect_equal(nrow(reducedDim(res, "reducedMNN")), ncol(sceBatches))
})
