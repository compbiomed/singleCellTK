# computeHeatmap.R
library(singleCellTK)
library(ggplot2)
context("Testing computeHeatmap.R")
data(scExample, package = "singleCellTK")

test_that(desc = "Testing computeHeatmap.R", {
  sce <- runSeuratNormalizeData(sce)
  sce <- runSeuratScaleData(sce)
  sce <- runSeuratFindHVG(sce)
  sce <- runSeuratPCA(sce)
  heatmap_gTree_objects <- computeHeatmap(sce, useAssay = "seuratNormData", dims = 10)
  heatmapPlot <- singleCellTK:::.plotHeatmapMulti(heatmap_gTree_objects)
  
  testthat::expect_equal(length(heatmap_gTree_objects), 10)
  testthat::expect_true(is.ggplot(heatmapPlot))
})

.quiet <- function(code) suppressMessages(suppressWarnings(code))

# The genes and values of the heatmaps that are drawn, one matrix for each
.drawnBy <- function(...) {
  drawn <- list()
  original <- ComplexHeatmap::Heatmap
  testthat::with_mocked_bindings(
    plots <- .quiet(computeHeatmap(useAssay = "seuratNormData", ...)),
    Heatmap = function(matrix, ...) {
      drawn <<- c(drawn, list(matrix))
      original(matrix, ...)
    },
    .package = "ComplexHeatmap"
  )
  list(plots = plots, drawn = drawn)
}

test_that("computeHeatmap uses exactly the components in 'dims'", {
  sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
  sce <- .quiet({
    sce <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
    sce <- runSeuratFindHVG(sce, hvgNumber = 100, verbose = FALSE)
    runSeuratPCA(sce, nPCs = 6, verbose = FALSE)
  })
  pca <- .quiet(convertSCEToSeurat(sce))[["pca"]]
  .topGenes <- function(dim) {
    sort(unlist(Seurat::TopFeatures(pca, dim = dim, nfeatures = 30,
                                    balanced = TRUE), use.names = FALSE))
  }

  some <- .drawnBy(sce, dims = c(5, 2))
  expect_equal(lapply(some$drawn, function(m) sort(rownames(m))),
               list(.topGenes(5), .topGenes(2)))

  # One number n is the same as 1:n, which the app uses
  all <- .drawnBy(sce, dims = 1:6)
  expect_equal(lapply(all$drawn, function(m) sort(rownames(m))),
               lapply(1:6, .topGenes))
  expect_equal(.drawnBy(sce, dims = 6)$drawn, all$drawn)
  expect_null(names(all$plots))

  # A heatmap has no title, so the names tell which component it shows
  expect_equal(names(some$plots), c("5", "2"))
  picked <- NULL
  testthat::with_mocked_bindings(
    singleCellTK:::.plotHeatmapMulti(some$plots, "PC2"),
    plot_grid = function(plotlist, ...) picked <<- plotlist,
    .package = "cowplot"
  )
  expect_identical(picked[[1]], some$plots[[2]])

  expect_message(plots <- suppressWarnings(
    computeHeatmap(sce, "seuratNormData", dims = c(2, 9))
  ), "only 6 components")
  expect_length(plots, 1)
  for (dims in list("5", NA, 0, 2.5, c(2, 2))) {
    expect_error(.quiet(computeHeatmap(sce, "seuratNormData", dims = dims)),
                 "'dims' must", info = deparse(dims))
  }
  expect_error(.quiet(computeHeatmap(sce, "seuratNormData", reduction = "ica")),
               "ica.*not found")
})
