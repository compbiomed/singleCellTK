context("Testing subsetSCECols and subsetSCERows")

counts <- matrix(1:36, nrow = 6,
                 dimnames = list(paste0("g", 1:6), paste0("c", 1:6)))
info <- data.frame(group = c("a", NA, "b", "a", NA, "b"),
                   score = c(1, 2, 3, NA, 5, 6))
sce <- SingleCellExperiment(list(counts = counts), colData = info,
                            rowData = info)
keptCols <- function(...) colnames(subsetSCECols(sce, ...))
keptRows <- function(...) {
  rownames(subsetSCERows(sce, ..., returnAsAltExp = FALSE))
}

test_that("text filters remove cells and features with NA", {
  expect_equal(keptCols(colData = "group == 'a'"), c("c1", "c4"))
  expect_equal(keptCols(colData = "score > 2"), c("c3", "c5", "c6"))
  expect_equal(keptCols(colData = c("group == 'a'", "score < 5")), "c1")
  expect_equal(keptRows(rowData = "group == 'a'"), c("g1", "g4"))
  expect_equal(keptRows(rowData = "score > 2"), c("g3", "g5", "g6"))
  expect_equal(keptRows(rowData = c("group == 'a'", "score < 5")), "g1")
  expect_equal(keptCols(colData = "is.na(group)"), c("c2", "c5"))
})

test_that("NA in 'bool' does not pass", {
  pass <- c(TRUE, NA, FALSE, TRUE, NA, FALSE)
  expect_equal(keptCols(bool = pass), c("c1", "c4"))
  expect_equal(keptRows(bool = pass), c("g1", "g4"))
  expect_length(keptCols(bool = rep(NA, 6)), 0)
  expect_length(keptRows(bool = rep(NA, 6)), 0)
})

test_that("NA in 'index' gives a clear error", {
  expect_error(keptCols(index = c(1, NA)), regexp = "must contain integers")
  expect_error(keptRows(index = c(1, NA)), regexp = "must contain integers")
  expect_equal(keptCols(index = c(5, 1)), c("c1", "c5"))
  expect_equal(keptRows(index = c(5, 1)), c("g1", "g5"))
})
