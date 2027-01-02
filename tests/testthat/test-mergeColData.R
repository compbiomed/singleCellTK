library(singleCellTK)
context("Testing mergeSCColData")

data(scExample, package = "singleCellTK")

sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")

colData(sce)$column_name = rownames(colData(sce))
test_that(desc = "Testing mergeSCEColData", {
    sce2 <- sce
    colData(sce2)$test <- 0

    #test again
    mergedsce <- mergeSCEColData(sce, sce2)

    expect_equal(ncol(colData(sce)) + 1, ncol(colData(mergedsce)))
})



test_that("mergeSCEColData() keeps column names with spaces (#838)", {
  sce2 <- sce[, 5:1]
  sce2$`new column` <- 5:1
  sce$`cell type` <- "T"
  merged <- mergeSCEColData(sce, sce2)
  expect_setequal(setdiff(names(colData(merged)), names(colData(sce2))),
                  "cell type")
  expect_equal(merged$`new column`, c(1:5, rep(NA, ncol(sce) - 5)))
  expect_equal(colnames(merged), colnames(sce))
})
