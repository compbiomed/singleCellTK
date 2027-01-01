library(singleCellTK)
context("Testing plotSCEHeatmap")

data("scExample", package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
sce <- scaterlogNormCounts(sce, "logcounts")
rowData(sce)$fgrp <- rep(c("f1", "f2", "f3"), length.out = nrow(sce))
features <- rownames(sce)[1:30]

heatmapMatrix <- function(hm) {
  if (methods::is(hm, "HeatmapList")) hm <- hm@ht_list[[1]]
  hm@matrix
}

test_that("aggregateCol averages cells per group without deprecations", {
  expect_no_warning(
    hm <- plotSCEHeatmap(sce, useAssay = "logcounts",
                         featureIndex = features, aggregateCol = "type",
                         scale = FALSE, trim = NULL),
    class = "deprecatedWarning"
  )
  mat <- heatmapMatrix(hm)
  logc <- as.matrix(assay(sce, "logcounts")[features, ])
  expected <- vapply(sort(unique(sce$type)),
                     function(g) rowMeans(logc[, sce$type == g, drop = FALSE]),
                     numeric(length(features)))
  expect_equal(colnames(mat), colnames(expected))
  expect_equal(unname(mat), unname(expected))
})

test_that("aggregateRow averages features per group", {
  hm <- plotSCEHeatmap(sce, useAssay = "logcounts",
                       featureIndex = features, aggregateRow = "fgrp",
                       scale = FALSE, trim = NULL)
  mat <- heatmapMatrix(hm)
  logc <- as.matrix(assay(sce, "logcounts")[features, ])
  grp <- rowData(sce)[features, "fgrp"]
  expected <- rowsum(logc, grp) / as.vector(table(grp))
  expect_equal(unname(mat), unname(expected))
})

test_that("annotations follow the cells when a reducedDim is sorted by PC1", {
  # c1 to c12 in random order along the first component
  position <- c(5, 11, 2, 8, 12, 1, 9, 4, 7, 3, 10, 6)
  dims <- cbind(D1 = position * 10, D2 = rep(c(0, 1), 6), D3 = 0)
  small <- SingleCellExperiment(list(counts = matrix(1, 3, 12)))
  # "-" as in 10x barcodes
  colnames(small) <- rownames(dims) <- paste0("c", 1:12, "-1")
  reducedDim(small, "dims") <- dims
  small$half <- ifelse(position > 6, "high", "low")
  heatmap <- function(colLabel) {
    plotSCEHeatmap(small, useAssay = NULL, useReducedDim = "dims",
                   scale = FALSE, trim = NULL, colLabel = colLabel,
                   colDataName = "half", colSplitBy = "half")
  }
  hm <- heatmap(colLabel = FALSE)
  mat <- heatmapMatrix(hm)
  shown <- match(mat[1, ], dims[, "D1"])
  expect_true(identical(shown, order(position)) ||
                identical(shown, order(-position)))
  expect_equal(unname(mat), unname(t(dims[shown, ])))
  bar <- hm@top_annotation@anno_list[["half"]]@fun@var_env$value
  expect_equal(as.character(bar), small$half[shown])
  expect_equal(as.character(hm@matrix_param$column_split[[1]]),
               small$half[shown])
  # Showing the cell names stopped with an error
  expect_no_error(hm <- heatmap(colLabel = TRUE))
  expect_equal(colnames(heatmapMatrix(hm)), colnames(small)[shown])
})
