# colData can hold matrices (such as the scores of runSingleR) and nested
# DataFrames (such as those of runPerCellQC with flatten = FALSE)
context("Testing matrices and DataFrames in colData in combineSCE")

makeSCE <- function(cells) {
  counts <- Matrix::Matrix(1, 3, length(cells), sparse = TRUE,
                           dimnames = list(paste0("g", 1:3), cells))
  sce <- SingleCellExperiment(list(counts = as(counts, "generalMatrix")))
  sce$id <- cells
  sce
}
# Cells aren't in alphabetical order, which merge() would sort them in
cellsA <- c("a3", "a1", "a2")
cellsB <- c("b2", "b1")
sceA <- makeSCE(cellsA)
sceB <- makeSCE(cellsB)
# Each value shows its cell (the number) and its label (the hundreds)
scoresFor <- function(cells, labels) {
  value <- c(B = 100, NK = 200, T = 300)
  outer(as.numeric(sub("^[a-z]", "", cells)), value[labels], "+")
}

test_that("matrix columns keep the values of every cell", {
  sceA$scores <- scoresFor(cellsA, c("B", "T"))
  sceB$scores <- scoresFor(cellsB, c("B", "T"))
  expect_no_error(res <- combineSCE(list(x = sceA, y = sceB)))
  expect_equal(colnames(res), c(cellsA, cellsB))
  expect_equal(res$id, c(cellsA, cellsB))
  expect_equal(res$scores, scoresFor(c(cellsA, cellsB), c("B", "T")))
  res <- combineSCE(list(x = sceA, y = sceB), by.c = "id")
  expect_equal(res$scores, scoresFor(c(cellsA, cellsB), c("B", "T")))
  res <- combineSCE(list(x = sceA, y = sceB), combined = FALSE)
  expect_equal(res$y$scores, scoresFor(cellsB, c("B", "T")))
})

test_that("a matrix column in only some objects is NA for the others", {
  sceB$scores <- scoresFor(cellsB, c("B", "T"))
  third <- makeSCE(c("c5", "c4"))
  res <- combineSCE(list(x = sceA, y = sceB, z = third))
  expect_equal(res$id, c(cellsA, cellsB, "c5", "c4"))
  expected <- rbind(matrix(NA, 3, 2), scoresFor(cellsB, c("B", "T")), NA, NA)
  expect_equal(res$scores, expected)
})

test_that("matrix columns are matched by name", {
  sceA$scores <- scoresFor(cellsA, c("T", "B"))
  sceB$scores <- scoresFor(cellsB, c("B", "NK"))
  expect_no_error(res <- combineSCE(list(x = sceA, y = sceB)))
  expected <- scoresFor(c(cellsA, cellsB), c("T", "B", "NK"))
  expected[1:3, "NK"] <- NA
  expected[4:5, "T"] <- NA
  expect_equal(res$scores, expected)
})

test_that("matrix columns that can't be matched are an error", {
  sceA$scores <- unname(scoresFor(cellsA, c("B", "T")))
  sceB$scores <- unname(scoresFor(cellsB, c("B", "T")))
  res <- combineSCE(list(x = sceA, y = sceB))
  expect_equal(res$scores,
               unname(scoresFor(c(cellsA, cellsB), c("B", "T"))))
  sceB$scores <- scoresFor(cellsB, c("B", "NK"))
  expect_error(combineSCE(list(x = sceA, y = sceB)), regexp = "'scores'")
  sceB$scores <- 1:2
  expect_error(combineSCE(list(x = sceA, y = sceB)), regexp = "'scores'")
})

test_that("nested DataFrames keep the values of every cell", {
  nested <- function(cells, sets) {
    res <- S4Vectors::DataFrame(cell = cells, type = factor(cells))
    res$sets <- S4Vectors::DataFrame(scoresFor(cells, sets))
    res$top <- scoresFor(cells, "B")
    res
  }
  sceA$qc <- nested(cellsA, c("B", "T"))
  sceB$qc <- nested(cellsB, c("B", "NK"))
  third <- makeSCE(c("c5", "c4"))
  expect_no_error(
    res <- combineSCE(list(x = sceA, y = sceB, z = third))
  )
  cells <- c(cellsA, cellsB)
  expect_equal(res$qc$cell, c(cells, NA, NA))
  expect_equal(as.character(res$qc$type), c(cells, NA, NA))
  expect_equal(res$qc$sets$B, c(103, 101, 102, 102, 101, NA, NA))
  expect_equal(res$qc$sets$T, c(303, 301, 302, NA, NA, NA, NA))
  expect_equal(res$qc$sets$NK, c(NA, NA, NA, 202, 201, NA, NA))
  expect_equal(res$qc$top, rbind(scoresFor(cells, "B"), NA, NA))
})

test_that("colData names with spaces are kept (#838)", {
  sceA$`cell type` <- c("T", "B", "T")
  sceB$`cell type` <- c("B", "T")
  sceB$`only here` <- 1:2
  sceB$`50%` <- 3:4
  expect_no_error(res <- combineSCE(list(x = sceA, y = sceB)))
  expect_equal(names(colData(res)),
               c("rownames", "id", "cell type", "only here", "50%"))
  expect_equal(res$`cell type`, c("T", "B", "T", "B", "T"))
  expect_equal(res$`only here`, c(NA, NA, NA, 1, 2))
  res <- combineSCE(list(x = sceA, y = sceB), by.c = "cell type")
  expect_equal(res$`cell type`, c("T", "B", "T", "B", "T"))
  res <- combineSCE(list(x = sceA, y = sceB), combined = FALSE)
  expect_equal(res$y$`cell type`, c("B", "T"))
})

test_that("repeated colData names still get numbers (#838)", {
  sceA$`cell type` <- "T"
  colData(sceA) <- cbind(colData(sceA), DataFrame(a = 1:3), DataFrame(a = 4:6))
  res <- combineSCE(list(x = sceA, y = sceB))
  expect_equal(names(colData(res)),
               c("rownames", "id", "cell type", "a", "a.1"))
  expect_equal(res$a, c(1:3, NA, NA))
  expect_equal(res$a.1, c(4:6, NA, NA))
})
