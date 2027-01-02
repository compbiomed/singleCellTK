# The ids of the inputs and outputs of the Shiny app
context("Testing the ids in the Shiny app")

# Runs one of the calculations of the Sample Size Calculator with the numbers
# on the page. Returns the arguments that the function got.
.runCalculator <- function(button, name, inputs) {
  calls <- .recordCalls(name)
  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  suppressWarnings(
    .testServerCode(.serverCode(inputs = button), sce, {
      do.call(session$setInputs, inputs)
      do.call(session$setInputs, stats::setNames(list(1), button))
    }, .appEnv(calls$functions))
  )
  # The first argument is the object
  as.list(unlist(calls$of(name), recursive = FALSE))[-1]
}

test_that("the Sample Size Calculator reads the boxes of its tab (#802)", {
  inputs <- list(
    depthAssay = "counts", depthMinCount = 1, depthMinCells = 2,
    depthIterations = 3, depthResolution = 5, maxDepth = 2,
    selectReadDepthCondition = "a", cellsAssay = "counts", cellsMinCount = 11,
    cellsMinCells = 12, cellsIterations = 13, cellsResolution = 15,
    minCellNum = 16, maxCellNum = 17, totalReads = 18, useReadCount = FALSE,
    selectCellNumCondition = "b"
  )
  expect_equal(
    .runCalculator("runSubsampleDepth", "downSampleDepth", inputs),
    list(useAssay = "counts", minCount = 1, minCells = 2, maxDepth = 100,
         realLabels = "a", depthResolution = 5, iterations = 3)
  )
  cells <- list(useAssay = "counts", realLabels = "b", totalReads = 18,
                minCellnum = 16, maxCellnum = 17, minCountDetec = 11,
                minCellsDetec = 12, depthResolution = 15, iterations = 13)
  expect_equal(.runCalculator("runSubsampleCells", "downSampleCells", inputs),
               cells)
  # The number of reads in the object
  inputs$useReadCount <- TRUE
  cells$totalReads <- 6
  expect_equal(.runCalculator("runSubsampleCells", "downSampleCells", inputs),
               cells)
  # The page has each of these boxes
  ui <- .uiIds("ui_07_subsample.R")
  expect_true(all(names(inputs) %in% ui))
  expect_equal(ui[duplicated(ui)], character())
})
