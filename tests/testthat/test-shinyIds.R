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

# All ids in the files that the app loads for its page
.pageIds <- function(file = "ui.R") {
  path <- system.file("shiny", file, package = "singleCellTK")
  code <- parse(path, keep.source = FALSE)
  sourced <- Filter(function(x) is.call(x) && identical(x[[1]], quote(source)),
                    as.list(code))
  sourced <- vapply(sourced, function(x) x[[2]], character(1))
  sourced <- sourced[grepl("^ui_", sourced)]
  c(.idsIn(code), unlist(lapply(sourced, .pageIds)))
}

test_that("each id of the page is used once (#802)", {
  page <- .pageIds()
  # One from each level of files that load each other
  expect_true(all(c("consoleText", "fmDownload", "qcSampleSelect") %in% page))
  expect_equal(page[duplicated(page)], character())
  # What the server draws later doesn't repeat an id. Most of it is for an
  # output that is filled by the server.
  server <- parse(system.file("shiny", "server.R", package = "singleCellTK"),
                  keep.source = FALSE)
  drawn <- unique(.idsIn(server))
  expect_true(all(c("deC1G1", "hmCellCol") %in% drawn))
  expect_equal(intersect(drawn, page), character())
})

test_that("the server fills the areas of the annotation tabs (#802)", {
  for (file in c("ui_01_columnAnnotation.R", "ui_01_rowAnnotation.R")) {
    areas <- grep("^inputSelect.*UI$", .uiIds(file), value = TRUE)
    expect_gt(length(areas), 6)
    expect_length(.serverCode(outputs = areas), length(areas))
  }
})

test_that("the page script only scrolls the console (#802)", {
  script <- NULL
  path <- system.file("shiny", "ui.R", package = "singleCellTK")
  for (x in as.list(parse(path, keep.source = FALSE))) {
    if (is.call(x) && identical(x[[2]], quote(jsScriptAutoScrollConsole))) {
      script <- x[[3]]
    }
  }
  expect_match(script, "function startAutoScroll")
  # It looked for the console before the page had one, which is an error
  expect_no_match(script, "MutationObserver|alert")
})
