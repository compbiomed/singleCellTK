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

# Three genes with different levels, a gene that never varies, and one outlier
small <- SingleCellExperiment(list(logcounts = rbind(
  low = c(0, 1, 2, 1, 0, 1, 2, 1, 0, 1),
  high = c(10, 12, 11, 13, 10, 12, 11, 13, 10, 12),
  outlier = c(rep(0, 9), 50),
  constant = rep(3, 10)
)))
colnames(small) <- paste0("c", 1:10)
smallMat <- assay(small, "logcounts")
varying <- c("low", "high", "outlier")
heatmapColors <- function(hm) hm@matrix_color_mapping@col_fun

test_that("z-scores are calculated for each feature", {
  expected <- t(scale(t(smallMat[varying, ])))[, ]
  for (scale in list(TRUE, "zscore")) {
    hm <- plotSCEHeatmap(small, scale = scale, trim = NULL, rowLabel = TRUE)
    mat <- heatmapMatrix(hm)
    expect_equal(unname(mat[varying, ]), unname(expected))
    expect_equal(unname(mat["constant", ]), rep(0, 10))
  }
  # only the cells that are plotted count
  expect_no_error(
    hm <- plotSCEHeatmap(small, cellIndex = 1:4, featureIndex = "high",
                         trim = NULL)
  )
  expect_equal(as.vector(heatmapMatrix(hm)),
               as.vector(scale(smallMat["high", 1:4])))
})

test_that("min-max scaling is per feature, in both spellings", {
  expected <- t(apply(smallMat[varying, ], 1, function(x) {
    (x - min(x)) / (max(x) - min(x))
  }))
  for (scale in c("min-max", "min_max")) {
    hm <- plotSCEHeatmap(small, scale = scale, rowLabel = TRUE)
    mat <- heatmapMatrix(hm)
    expect_equal(unname(mat[varying, ]), unname(expected))
    expect_equal(unname(mat["constant", ]), rep(0, 10))
    expect_equal(range(attr(heatmapColors(hm), "breaks")), c(0, 1))
  }
})

test_that("trim limits the plotted z-scores, not unscaled values", {
  hm <- plotSCEHeatmap(small, rowLabel = TRUE)
  mat <- heatmapMatrix(hm)
  zscore <- t(scale(t(smallMat[varying, ])))[, ]
  expect_gt(max(zscore), 2)
  expect_equal(unname(mat[varying, ]),
               unname(pmax(pmin(zscore, 2), -2)))
  hm <- plotSCEHeatmap(small, scale = FALSE)
  expect_equal(unname(heatmapMatrix(hm)), unname(smallMat))
})

test_that("the colors of z-scores are centered on zero", {
  hm <- plotSCEHeatmap(small)
  expect_equal(unname(attr(heatmapColors(hm), "breaks")), c(-2, -1, 0, 1, 2))
  # nothing varies: still a valid color scale
  expect_no_error(hm <- plotSCEHeatmap(small, featureIndex = "constant"))
  expect_equal(as.vector(heatmapMatrix(hm)), rep(0, 10))
  expect_equal(attr(heatmapColors(hm), "breaks")[3], 0)
})

test_that("scaling handles one cell, missing values and sparse input", {
  hm <- plotSCEHeatmap(small, cellIndex = 1)
  expect_equal(as.vector(heatmapMatrix(hm)), rep(0, 4))
  missingValue <- small
  assay(missingValue, "logcounts")["low", 2] <- NA
  hm <- plotSCEHeatmap(missingValue, trim = NULL)
  mat <- heatmapMatrix(hm)
  expect_equal(which(is.na(mat)), 5)
  expect_equal(unname(mat[1, ]),
               as.vector(scale(c(0, NA, smallMat["low", -(1:2)]))))
  # also in a feature that is otherwise constant
  expect_equal(.scaleRows(rbind(c(5, 5, NA), c(5, NA, NA)), "zscore"),
               rbind(c(0, 0, NA), c(0, NA, NA)))
  expect_equal(.scaleRows(rbind(c(1, 3), c(-Inf, -Inf), c(NA, NA)), "min-max"),
               rbind(c(0, 1), c(NaN, NaN), c(NA, NA)))
  sparse <- small
  assay(sparse, "logcounts") <- Matrix::Matrix(smallMat, sparse = TRUE)
  expect_equal(unname(heatmapMatrix(plotSCEHeatmap(sparse))),
               unname(heatmapMatrix(plotSCEHeatmap(small))))
})

test_that("an unknown scale is an error", {
  expect_error(plotSCEHeatmap(small, scale = "log"), regexp = "`scale`")
})
