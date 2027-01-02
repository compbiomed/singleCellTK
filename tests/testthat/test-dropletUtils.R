
# QC algorithms for all barcodes, pre-filter
library(singleCellTK)
context("Testing dropletUtils algorithms")
data(scExample, package = "singleCellTK")

test_that(desc = "Testing runBarcodeRankDrops", {
        sce <- runBarcodeRankDrops(inSCE = sce)
        expect_equal(length(colData(sce)$dropletUtils_BarcodeRank_Inflection),ncol(sce))
        expect_equal(class(colData(sce)$dropletUtils_BarcodeRank_Inflection), "integer")
        gg <- plotBarcodeRankDropsResults(sce)
        expect_is(gg$scatterBarcodeRank, "ggplot")
})


test_that("a second run replaces the droplet results of the first (#840)", {
  first <- suppressMessages(runBarcodeRankDrops(sce, lower = 100))
  first <- suppressMessages(runEmptyDrops(first, lower = 100, niters = 100))
  # Fewer counts give other knees and totals
  counts(first) <- round(counts(first) / 2)
  second <- suppressMessages(runBarcodeRankDrops(first, lower = 50))
  second <- suppressMessages(runEmptyDrops(second, lower = 50, niters = 100))
  expect_equal(names(colData(second)), names(colData(first)))
  expect_equal(second$dropletUtils_emptyDrops_total,
               unname(colSums(counts(first))))
  alone <- first
  colData(alone) <- colData(sce)
  alone <- suppressMessages(runBarcodeRankDrops(alone, lower = 50))
  expect_false(identical(alone$dropletUtils_BarcodeRank_Knee,
                         first$dropletUtils_BarcodeRank_Knee))
  expect_identical(second$dropletUtils_BarcodeRank_Knee,
                   alone$dropletUtils_BarcodeRank_Knee)
})
