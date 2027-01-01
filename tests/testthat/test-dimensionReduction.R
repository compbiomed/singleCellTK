# dimension reduction
library(singleCellTK)
library(testthat)
context("Testing dimension reduction")
data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
sce <- scaterlogNormCounts(sce, "logcounts")
sce <- runFeatureSelection(sce, useAssay = "counts", method="vst")
sce <- setTopHVG(sce, featureSubsetName = "hvf")
sce <- setTopHVG(sce, featureSubsetName = "hvfAltExp", altExp = TRUE)

test_that(desc = "Testing scaterPCA", {
    sce <- scaterPCA(sce, useAssay = "logcounts", useFeatureSubset = "hvf",
                     reducedDimName = "PCA1")
    testthat::expect_true("PCA1" %in% reducedDimNames(sce))

    sce <- scaterPCA(sce, useAssay = "hvfAltExplogcounts", useAltExp = "hvfAltExp",
                     useFeatureSubset = NULL, reducedDimName = "PCA2")
    testthat::expect_true("PCA2" %in% reducedDimNames(sce))

    expect_error({
        scaterPCA(sce, useAssay = "null", useFeatureSubset = "hvf")
    }, "Specified `useAssay` 'null' not found.")
    expect_error({
        scaterPCA(sce, useAssay = "null", useAltExp = "null", useFeatureSubset = "hvf")
    }, "Specified `useAltExp` 'null' not found.")
    expect_error({
        scaterPCA(sce, useAssay = "null", useAltExp = "hvfAltExp", useFeatureSubset = "hvf")
    }, "Specified `useAssay` 'null' not found in the altExp.")

    p1 <- plotPCA(sce, reducedDimName = "PCA1", colorBy = "type", shape = "type")
    p2 <- plotPCA(sce, reducedDimName = "PCA3", runPCA = TRUE)
    expect_is(p1, "ggplot")
    expect_is(p2, "ggplot")
    expect_error({
        plotPCA(sce, pcX = "foo", reducedDimName = "PCA1")
    }, regexp = "pcX dimension")
    expect_error({
        plotPCA(sce, pcY = "bar", reducedDimName = "PCA1")
    }, regexp = "pcY dimension")
    expect_error({
        plotPCA(sce, reducedDimName = "UMAP")
    }, regexp = "dimension not found")
})

test_that(desc = "Testing scater UMAP", {
    sce <- scaterPCA(sce, useFeatureSubset = "hvf", seed = 12345, reducedDimName = "PCA1")
    sce <- runUMAP(sce, useReducedDim = "PCA1", reducedDimName = "UMAP1", initialDims = 25)
    testthat::expect_true("UMAP1" %in% reducedDimNames(sce))
    sce <- runUMAP(sce, useAssay = "hvfAltExplogcounts", useReducedDim = NULL,
                   useAltExp = "hvfAltExp",
                   reducedDimName = "UMAP2", initialDims = 25)
    testthat::expect_true("UMAP2" %in% reducedDimNames(sce))
    # TODO: Still some runable conditions
    expect_error({
        runUMAP(inSCE = 1, initialDims = 25)
    }, "`inSCE` should be a SingleCellExperiment Object.")
    expect_error({
        runUMAP(sce, useAssay = NULL, initialDims = 25, useReducedDim = NULL)
    }, "Either `useAssay` or `useReducedDim` has to be specified.")
    expect_error({
        runUMAP(sce, initialDims = 25, useAltExp = "altexp")
    }, "Specified `useAltExp` 'altexp' not found.")
    expect_error({
        runUMAP(sce, initialDims = 25, useReducedDim = "TSNE")
    }, "Specified `useReducedDim` 'TSNE' not found.")
    expect_error({
        runUMAP(sce, initialDims = 25, useAssay = "TSNE", useReducedDim = NULL)
    }, regexp = "Specified `useAssay` 'TSNE' not found.")
    expect_error({
        runUMAP(sce, initialDims = 25, useReducedDim = "PCA1", sample = "batch")
    }, regexp = "Specified variable 'batch'")
    expect_error({
        runUMAP(sce, initialDims = 25, useReducedDim = "PCA1", sample = letters)
    }, regexp = "Invalid variable length")

    p1 <- plotUMAP(sce, reducedDimName = "UMAP1", colorBy = "type", shape = "type")
    p2 <- plotUMAP(sce, reducedDimName = "UMAP3", runUMAP = TRUE)
    expect_is(p1, "ggplot")
    expect_is(p2, "ggplot")
    expect_error({
        plotUMAP(sce, reducedDimName = "TSNE")
    }, regexp = "dimension not found")
    reducedDim(sce, "UMAP4") <- cbind(reducedDim(sce, "UMAP1"), reducedDim(sce, "UMAP1"))
    expect_warning({
        plotUMAP(sce, reducedDimName = "UMAP4")
    }, "More than two UMAP dimensions")
})

test_that(desc = "Testing Rtsne TSNE", {
    sce <- scaterPCA(sce, useFeatureSubset = "hvf", seed = 12345, reducedDimName = "PCA1")
    sce <- runTSNE(sce, useReducedDim = "PCA1", reducedDimName = "TSNE1")
    testthat::expect_true("TSNE1" %in% reducedDimNames(sce))
    sce <- runQuickTSNE(sce, useAssay = "hvfAltExpcounts", useAltExp = "hvfAltExp",
                        reducedDimName = "TSNE2", logNorm = TRUE, nTop = 50)
    testthat::expect_true("TSNE2" %in% reducedDimNames(sce))
    # TODO: Still some runable conditions
    expect_error({
        runTSNE(sce, useAssay = NULL, useReducedDim = NULL)
    }, "Either `useAssay` or `useReducedDim` has to be specified.")
    expect_error({
        runTSNE(sce, useAltExp = "altexp")
    }, "Specified `useAltExp` 'altexp' not found.")

    p1 <- plotTSNE(sce, reducedDimName = "TSNE1", colorBy = "type", shape = "type")
    p2 <- plotTSNE(sce, reducedDimName = "TSNE3", runTSNE = TRUE)
    expect_is(p1, "ggplot")
    expect_is(p2, "ggplot")
    expect_error({
        plotTSNE(sce, reducedDimName = "UMAP")
    }, regexp = "dimension not found")
    reducedDim(sce, "TSNE4") <- cbind(reducedDim(sce, "TSNE1"), reducedDim(sce, "TSNE1"))
    expect_warning({
        plotTSNE(sce, reducedDimName = "TSNE4")
    }, "More than two t-SNE dimensions")

    p3 <- plotDimRed(sce, useReduction = "PCA1")
    p4 <- plotDimRed(sce, useReduction = "PCA1", xAxisLabel = "PC_1", yAxisLabel = "PC_2")
    expect_is(p3, "ggplot")
    expect_is(p4, "ggplot")
})

# Seurat embeddings from a reducedDim that Seurat didn't make (#774)
seuratEmbeddings <- c("seuratUMAP", "seuratTSNE")
pcs <- stats::prcomp(t(as.matrix(assay(sce, "logcounts"))), rank. = 15)$x

.embed <- function(method, reduction, name = "PCA", ...) {
  reducedDim(sce, name) <- reduction
  suppressMessages(suppressWarnings(
    res <- runDimReduce(sce, method = method, useReducedDim = name,
                        reducedDimName = "embedding", seed = 1, ...)
  ))
  unname(reducedDim(res, "embedding"))
}

test_that("Seurat embeddings use a PCA from another method", {
  res <- runDimReduce(sce, method = "scaterPCA", useAssay = "logcounts",
                      useFeatureSubset = "hvf", reducedDimName = "My_PCA")
  for (method in seuratEmbeddings) {
    fromScater <- suppressMessages(suppressWarnings(
      runDimReduce(res, method = method, useReducedDim = "My_PCA",
                   reducedDimName = "embedding", seed = 1)
    ))
    expect_equal(dim(reducedDim(fromScater, "embedding")), c(ncol(sce), 2))
    # A PCA that Seurat stored earlier must not be used instead
    withPCA <- suppressMessages(
      runSeuratPCA(res, useAssay = "logcounts", verbose = FALSE)
    )
    again <- suppressMessages(suppressWarnings(
      runDimReduce(withPCA, method = method, useReducedDim = "My_PCA",
                   reducedDimName = "embedding", seed = 1)
    ))
    expect_equal(reducedDim(again, "embedding"),
                 reducedDim(fromScater, "embedding"))
  }
})

test_that("Seurat embeddings accept any reducedDim", {
  for (method in seuratEmbeddings) {
    ref <- .embed(method, pcs)
    noNames <- unname(pcs)
    rownames(noNames) <- rownames(pcs)
    expect_equal(try(.embed(method, noNames), silent = TRUE), ref,
                 info = paste(method, "without column names"))
    expect_equal(try(.embed(method, as.data.frame(pcs)), silent = TRUE), ref,
                 info = paste(method, "with a data.frame"))
    expect_equal(try(.embed(method, pcs, "2D_My.PCA"), silent = TRUE), ref,
                 info = paste(method, "with a name that starts with a digit"))
  }
})

test_that("Seurat embeddings use all components if there are fewer", {
  for (method in seuratEmbeddings) {
    reducedDim(sce, "PCA5") <- pcs[, 1:5]
    expect_equal(try(.embed(method, pcs[, 1:5]), silent = TRUE),
                 .embed(method, pcs[, 1:5], dims = 5), info = method)
    messages <- testthat::capture_messages(suppressWarnings(try(
      runDimReduce(sce, method = method, useReducedDim = "PCA5",
                   reducedDimName = "embedding", seed = 1), silent = TRUE
    )))
    expect_match(messages, "'dims' .*10.* only 5 components", all = FALSE)
    # A missing reduction still gives Seurat's own error
    run <- if (method == "seuratUMAP") runSeuratUMAP else runSeuratTSNE
    expect_error(suppressWarnings(run(sce)), "pca.*not found")
  }
})

test_that("Seurat embeddings accept 'dims' as a vector", {
  for (method in seuratEmbeddings) {
    expect_equal(try(.embed(method, pcs, dims = 1:8), silent = TRUE),
                 .embed(method, pcs, dims = 8), info = method)
    expect_equal(try(.embed(method, pcs[, 1:5], dims = 1:8), silent = TRUE),
                 .embed(method, pcs[, 1:5], dims = 5), info = method)
  }
})

test_that("a small sample doesn't change the UMAP of the next sample", {
  sce$size <- rep(c("small", "big"), c(15, ncol(sce) - 15))
  reducedDim(sce, "PCs") <- pcs
  umap <- function(x, ...) {
    reducedDim(runUMAP(x, useReducedDim = "PCs", verbose = FALSE, ...), "UMAP")
  }
  isBig <- sce$size == "big"
  expect_equal(unname(umap(sce, sample = "size")[isBig, ]),
               unname(umap(sce[, isBig])))
})

test_that("runDimReduce uses nComponents for UMAP and tSNE", {
  reducedDim(sce, "PCs") <- pcs
  reduce <- function(...) {
    reducedDim(suppressWarnings(suppressMessages(
      runDimReduce(sce, useReducedDim = "PCs", reducedDimName = "embedding",
                   seed = 1, ...)
    )), "embedding")
  }
  dimsArgs <- c(scaterUMAP = "initialDims", rTSNE = "initialDims",
                seuratUMAP = "dims", seuratTSNE = "dims")
  defaults <- c(scaterUMAP = 10, rTSNE = 25, seuratUMAP = 10, seuratTSNE = 10)
  for (method in names(dimsArgs)) {
    withDims <- function(n) {
      do.call(reduce, c(list(method = method),
                        stats::setNames(list(n), dimsArgs[[method]])))
    }
    expect_equal(reduce(method = method, nComponents = 4), withDims(4),
                 info = method)
    # Without it, each method keeps its own default
    expect_equal(reduce(method = method), withDims(defaults[[method]]),
                 info = method)
    # The method's own argument is used if both are given
    both <- stats::setNames(list(5), dimsArgs[[method]])
    expect_equal(do.call(reduce, c(list(method = method, nComponents = 4),
                                   both)), withDims(5), info = method)
    messages <- testthat::capture_warnings(suppressMessages(do.call(
      runDimReduce, c(list(sce, method = method, useReducedDim = "PCs",
                           reducedDimName = "embedding", nComponents = 4), both)
    )))
    expect_match(messages, paste0("'nComponents' is ignored.*",
                                  dimsArgs[[method]]), all = FALSE)
  }
})

test_that("runDimReduce passes nComponents to Scanpy's UMAP and tSNE", {
  used <- NULL
  fake <- function(inSCE, useAssay, useReducedDim, reducedDimName, dims = 40) {
    used <<- dims
    inSCE
  }
  testthat::local_mocked_bindings(runScanpyUMAP = fake, runScanpyTSNE = fake,
                                  .package = "singleCellTK")
  for (method in c("scanpyUMAP", "scanpyTSNE")) {
    runDimReduce(sce, method = method, nComponents = 4)
    expect_equal(used, 4, info = method)
    runDimReduce(sce, method = method)
    expect_equal(used, 40, info = method)
  }
})

# Seurat's UMAP of an assay, with the PCA or ICA that is computed first
.embedAssay <- function(..., useReduction = "pca") {
  suppressWarnings(
    runDimReduce(sce, method = "seuratUMAP", useAssay = "logcounts",
                 useReduction = useReduction, reducedDimName = "embedding",
                 seed = 1, ...)
  )
}

test_that("Seurat embeddings of an assay can use more than 20 components", {
  # The PCA has 20 components by default
  messages <- testthat::capture_messages(res <- .embedAssay(dims = 25))
  expect_no_match(messages, "only 20 components")
  embedding <- reducedDim(res, "embedding")
  suppressMessages({
    expect_equal(reducedDim(.embedAssay(nComponents = 25), "embedding"),
                 embedding)
    expect_false(isTRUE(all.equal(
      reducedDim(.embedAssay(dims = 20), "embedding"), embedding
    )))
  })
})

test_that("Seurat embeddings don't ask for more components than genes", {
  genes <- rownames(sce)[1:25]
  for (useReduction in c("pca", "ica")) {
    res <- suppressMessages(.embedAssay(
      dims = 40, useReduction = useReduction, useFeatureSubset = genes
    ))
    expect_true(all(is.finite(reducedDim(res, "embedding"))),
                info = useReduction)
  }
})

test_that("Seurat embeddings of an assay check 'dims' first", {
  for (dims in list(c(1, NA), "5", "bad", Inf, 0)) {
    expect_error(suppressMessages(.embedAssay(dims = dims)),
                 "'dims' must be one number of components")
  }
})
