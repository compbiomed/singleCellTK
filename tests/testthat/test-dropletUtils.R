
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

# Two samples with other counts. In the factor, the levels are in another order
# than the samples' first cells.
rankInput <- sce
rankInput$text <- rep(c("s2", "s1"), length.out = ncol(sce))
counts(rankInput)[, rankInput$text == "s1"] <-
  counts(rankInput)[, rankInput$text == "s1"] * 3
rankInput <- suppressMessages(runBarcodeRankDrops(rankInput, sample = "text"))

# The total counts that the plot of each sample shows
plottedTotals <- function(x, sample) {
  plots <- suppressWarnings(plotBarcodeRankDropsResults(x, sample = sample))
  plots <- plots$scatterBarcodeRank
  if (inherits(plots, "ggplot")) {
    return(sort(plots$data$umi))
  }
  lapply(plots$Sample, function(p) sort(p$data$umi))
}
expectedTotals <- lapply(list(s2 = "s2", s1 = "s1"), function(s) {
  as.numeric(sort(unique(unname(
    colSums(counts(rankInput)[, rankInput$text == s])
  ))))
})

test_that("barcode rank plots of a factor show the right sample (#842)", {
  labels <- factor(rankInput$text, levels = c("s1", "s2"))
  expect_equal(plottedTotals(rankInput, "text"), expectedTotals)
  expect_equal(plottedTotals(rankInput, labels), expectedTotals)
})

test_that("barcode rank plots work for objects of older versions (#842)", {
  runs <- S4Vectors::metadata(rankInput)$sctk$runBarcodeRankDrops
  # Results for the labels 4 and 2 were stored by position
  older <- rankInput
  S4Vectors::metadata(older)$sctk$runBarcodeRankDrops <-
    list(NULL, runs$s1, NULL, runs$s2)
  labels <- ifelse(rankInput$text == "s2", 4, 2)
  expect_equal(unname(plottedTotals(older, labels)), unname(expectedTotals))
  # and for the label 1 in every cell as "all_cells"
  S4Vectors::metadata(older)$sctk$runBarcodeRankDrops <-
    list(all_cells = runs$s1)
  expect_equal(plottedTotals(older, rep(1, ncol(older))), expectedTotals$s1)
})

test_that("barcode rank plots leave out cells without a label (#842)", {
  for (labels in list(rankInput$text, factor(rankInput$text))) {
    labels[1] <- NA
    plotted <- plottedTotals(rankInput, labels)
    expect_equal(plotted[names(expectedTotals)], expectedTotals)
  }
})
