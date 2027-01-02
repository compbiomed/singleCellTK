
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

test_that("barcode rank plots don't show the curve of other cells (#842)", {
  plain <- rankInput
  S4Vectors::metadata(plain)$sctk <- NULL
  # A run on all cells isn't the curve of one of the samples
  pooled <- suppressMessages(runBarcodeRankDrops(plain))
  one <- pooled[, pooled$text == "s1"]
  expect_length(plottedTotals(one, "text"), 0)
  expect_warning(plotBarcodeRankScatter(one, sample = "text"),
                 "sample 's1'.*runBarcodeRankDrops\\(\\) with the same 'sample'")

  # Older versions stored the run of the label 2 without a name. combineSCE()
  # keeps only the run of the other object, but the columns of both.
  isOne <- rankInput$text == "s1"
  new <- suppressMessages(runBarcodeRankDrops(plain[, isOne]))
  older <- rankInput[, !isOne]
  S4Vectors::metadata(older)$sctk$runBarcodeRankDrops <-
    list(NULL, S4Vectors::metadata(rankInput)$sctk$runBarcodeRankDrops$s2)
  both <- suppressMessages(combineSCE(list(a = new, b = older)))
  expect_length(plottedTotals(both, NULL), 0)
  expect_warning(plotBarcodeRankScatter(both), "all cells together")
})

test_that("barcode rank plots take 1 for every cell as no samples (#842)", {
  n <- ncol(rankInput)
  for (ran in list(NULL, rep(1, n))) {
    res <- suppressMessages(runBarcodeRankDrops(rankInput, sample = ran))
    runs <- S4Vectors::metadata(res)$sctk$runBarcodeRankDrops
    totals <- sort(runs$all_cells$metaOutput$dropletUtils_barcodeRank_total)
    for (shown in list(NULL, rep(1, n), rep(1L, n))) {
      expect_equal(plottedTotals(res, shown), totals)
      expect_no_warning(plotBarcodeRankScatter(res, sample = shown),
                        message = "barcode rank results")
    }
  }
})

test_that("only numbers find older results by their position (#842)", {
  runs <- S4Vectors::metadata(rankInput)$sctk$runBarcodeRankDrops
  older <- rankInput
  older$number <- ifelse(older$text == "s1", 1, 2)
  S4Vectors::metadata(older)$sctk$runBarcodeRankDrops <-
    unname(runs[c("s1", "s2")])
  one <- older[, older$number == 1]
  expect_equal(plottedTotals(one, one$number), expectedTotals$s1)
  expect_length(plottedTotals(one, as.character(one$number)), 0)
  # The entries between those of the labels are empty
  S4Vectors::metadata(one)$sctk$runBarcodeRankDrops <- list(NULL, runs$s1)
  expect_warning(plotBarcodeRankScatter(one, sample = one$number),
                 "No barcode rank results")
  # A later run could add entries with names
  S4Vectors::metadata(one)$sctk$runBarcodeRankDrops <- unname(runs)
  names(S4Vectors::metadata(one)$sctk$runBarcodeRankDrops) <- c("", "s1")
  expect_equal(plottedTotals(one, one$number), expectedTotals$s2)
})

test_that("barcode rank plots leave out cells without a label (#842)", {
  for (labels in list(rankInput$text, factor(rankInput$text))) {
    labels[1] <- NA
    plotted <- plottedTotals(rankInput, labels)
    expect_equal(plotted[names(expectedTotals)], expectedTotals)
    expect_warning(plotBarcodeRankScatter(rankInput, sample = labels),
                   "without a label")
  }
})

test_that("a run on some of the cells isn't shown for all (#842)", {
  # Only the first object has results
  half <- seq_len(ncol(sce)) %% 2 == 1
  first <- suppressMessages(runBarcodeRankDrops(sce[, half], lower = 77))
  for (sampleNames in list(c("1", "2"), c("a", "b"))) {
    both <- suppressMessages(combineSCE(
      stats::setNames(list(first, sce[, !half]), sampleNames)
    ))
    runs <- S4Vectors::metadata(both)$sctk$runBarcodeRankDrops
    expect_identical(names(runs), sampleNames[1])
    expect_length(plottedTotals(both, NULL), 0)
    labels <- rep(sampleNames, c(sum(half), sum(!half)))
    expect_gt(length(plottedTotals(both, labels)[[sampleNames[1]]]), 0)
    params <- .getReportParams(both, "runBarcodeRankDrops", sampleNames[2],
                               sampleNames)
    expect_named(params, "note")
    expect_identical(.matchReportRuns(c("A", "B"), names(runs))$titles,
                     c("A", "B"))
  }
})

test_that("reports find the run of the label 1 for every cell (#842)", {
  one <- suppressMessages(
    runBarcodeRankDrops(rankInput, sample = rep(1, ncol(rankInput)))
  )
  runs <- S4Vectors::metadata(one)$sctk$runBarcodeRankDrops
  expect_identical(.matchReportRuns(rankInput$text, names(runs))$titles,
                   "All samples")
  params <- .getReportParams(one, "runBarcodeRankDrops", "s2", c("s1", "s2"))
  expect_identical(params$argsList$lower, 100)
})
