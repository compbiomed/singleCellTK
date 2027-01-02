# Sample labels and repeated runs of the doublet and droplet tools
data("scExample", package = "singleCellTK")
doubletInput <- sce[, which(sce$type != "EmptyDroplet")[1:100]]

test_that("a second runScDblFinder() replaces the results of the first (#840)", {
  run <- function(x, seed) {
    suppressWarnings(suppressMessages(runScDblFinder(x, seed = seed)))
  }
  first <- run(doubletInput, 1)
  expected <- run(doubletInput, 2)
  expect_false(identical(first$scDblFinder_doublet_score,
                         expected$scDblFinder_doublet_score))
  second <- run(first, 2)
  expect_equal(names(colData(second)), names(colData(expected)))
  expect_equal(second$scDblFinder_doublet_score,
               expected$scDblFinder_doublet_score)

  # Only columns that the tool writes are removed
  first$scDblFinder_mine <- seq_len(ncol(first))
  expect_identical(run(first, 2)$scDblFinder_mine, first$scDblFinder_mine)
  first$scDblFinder_mine <- NULL

  # Cells without counts are set apart and put back
  counts(first)[, 1] <- 0
  second <- run(first, 2)
  expect_equal(anyDuplicated(names(colData(second))), 0)
  expect_equal(sort(names(colData(second))), sort(names(colData(expected))))
  expect_true(is.na(second$scDblFinder_doublet_score[1]))
  expect_false(anyNA(second$scDblFinder_doublet_score[-1]))
})
