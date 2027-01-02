# The Differential Expression tab of the Shiny app. The code is taken from
# server.R, since the whole server needs every tab's inputs and packages to
# start.
context("Testing Shiny differential expression")

set.seed(1)
cellGroup <- rep(c("A", "B"), each = 10)
mat <- matrix(stats::rnorm(20 * 20, mean = 5), nrow = 20,
              dimnames = list(paste0("g", 1:20), paste0("c", 1:20)))
# Genes 1-3 are higher in group A, genes 4-6 in group B.
mat[1:3, 1:10] <- mat[1:3, 1:10] + 5
mat[4:6, 11:20] <- mat[4:6, 11:20] + 5
sim <- SingleCellExperiment(list(logcounts = mat),
                            colData = DataFrame(cellGroup = cellGroup))

# Clicks "Run" on the tab and returns the DE table. Functions that only
# update the page are replaced. With `calls`, an environment, the analysis is
# not run. Its arguments are stored there instead. `button` is "runDE" or
# "runFM", which is "Run" on the Find Marker tab.
.runDETab <- function(inputs, calls = NULL, button = "runDE") {
  env <- new.env(parent = asNamespace("singleCellTK"))
  for (name in c("updateDEAnalysisNames", "updateCheckboxGroupInput",
                 "renderPlot", "callModule", "shinyalert", "updateFMPlot")) {
    env[[name]] <- function(...) NULL
  }
  if (!is.null(calls)) {
    calls$args <- NULL
    env$runDEAnalysis <- env$runFindMarker <- function(inSCE, ...) {
      calls$args <- list(...)
      inSCE
    }
  }
  env$handleEmptyInput <- identity
  env$withConsoleMsgRedirect <- function(expr, msg) expr
  env$str_trim <- stringr::str_trim
  code <- list()
  findCode <- function(part) {
    isRunDE <- identical(part[[1]], quote(observeEvent)) &&
      identical(part[[2]], call("$", quote(input), as.name(button)))
    isFunction <- identical(part[[1]], quote(`<-`)) &&
      identical(part[[2]], quote(runDEfromShiny))
    if (isRunDE || isFunction) code[[length(code) + 1]] <<- part
    for (child in Filter(is.call, as.list(part))) findCode(child)
  }
  serverFile <- file.path(system.file("shiny", package = "singleCellTK"),
                          "server.R")
  for (part in Filter(is.call, as.list(parse(serverFile)))) findCode(part)
  result <- NULL
  server <- function(input, output, session) {
    vals <- shiny::reactiveValues(counts = sim)
    env$observeEvent <- shiny::observeEvent
    env$req <- shiny::req
    for (name in c("input", "output", "session", "vals")) {
      env[[name]] <- get(name)
    }
    for (part in code) eval(part, env)
  }
  suppressMessages(shiny::testServer(server, {
    do.call(session$setInputs, inputs)
    do.call(session$setInputs, stats::setNames(list(1), button))
    result <<- metadata(vals$counts)$diffExp$tab$result
  }))
  result
}

tabInputs <- list(deAssay = "logcounts",
                  deAnalysisName = "tab", deG1Name = "A", deG2Name = "B",
                  deFDRThresh = 0.001,
                  deC1Class = "cellGroup", deC1G1 = "A", deC1G2 = "B",
                  deC2G1Table_rows_selected = 1:10,
                  deC2G2Table_rows_selected = 11:20,
                  deC3G1Cell = paste0("c", 1:10, collapse = "\n"),
                  deC3G2Cell = paste0("c", 11:20, collapse = "\n"))

test_that("'Only up-regulated genes' works for every way to select cells", {
  inputs <- c(tabInputs, deMethod = "Limma")
  for (condMethod in 1:3) {
    inputs$deCondMethod <- condMethod
    inputs$dePosOnly <- FALSE
    expect_setequal(.runDETab(inputs)$Gene, paste0("g", 1:6))
    inputs$dePosOnly <- TRUE
    expect_setequal(.runDETab(inputs)$Gene, paste0("g", 1:3))
  }
})

test_that("The threshold box is passed to MAST only", {
  calls <- new.env()
  for (condMethod in 1:3) {
    inputs <- c(tabInputs, deCondMethod = condMethod, dePosOnly = FALSE)
    for (box in list(TRUE, FALSE, NULL)) {
      inputs$deUseThresh <- box
      inputs$deMethod <- "MAST"
      .runDETab(inputs, calls)
      expect_identical(calls$args$useThresh, isTRUE(box))
      # The box keeps its value when another method is chosen.
      inputs$deMethod <- "wilcox"
      .runDETab(inputs, calls)
      expect_equal(calls$args$method, "wilcox")
      expect_false("useThresh" %in% names(calls$args))
    }
  }
})

test_that("The Find Marker tab passes the threshold box on", {
  calls <- new.env()
  inputs <- list(fmMethod = "MAST", fmAssay = "logcounts", fmFDR = 0.05,
                 fmCluster = "cellGroup")
  for (box in list(TRUE, FALSE, NULL)) {
    inputs$fmUseThresh <- box
    .runDETab(inputs, calls, button = "runFM")
    expect_equal(calls$args$method, "MAST")
    expect_identical(calls$args$useThresh, isTRUE(box))
  }
})

# Clicks "View Thresholding" with a stand-in for plotMASTThresholdGenes().
# Returns the calls that change the page, and the error, if there is one.
.viewThreshold <- function(plotFunction) {
  calls <- .recordCalls(c("shinyalert", "showElement", "hideElement",
                          "updateActionButton", "toggleState", "toggle"))
  env <- .appEnv(c(calls$functions, list(
    plotMASTThresholdGenes = plotFunction,
    withConsoleMsgRedirect = function(expr, msg) {
      tryCatch(expr, error = function(e) calls$error <- e$message)
    }
  )))
  code <- .serverCode(inputs = "deViewThresh", objects = "hideThreshold")
  .testServerCode(code, sim, {
    session$setInputs(deAssay = "logcounts", deViewThresh = 1)
  }, env)
  calls
}

test_that("the threshold panel is only opened with a plot (#846)", {
  page <- .viewThreshold(function(...) {
    list(childrenOrder = c("axis-l-1", "panel-1-5"))
  })
  expect_null(page$error)
  expect_equal(page$of("showElement"), list(list(id = "deThreshpanel")))
  page <- .viewThreshold(function(...) stop("fewer than 30 genes"))
  # The app shows this message in a pop-up
  expect_equal(page$error, "fewer than 30 genes")
  expect_length(page$of("showElement"), 0)
  expect_length(page$of("hideElement"), 1)
})

test_that("View Thresholding is off for a dimension reduction (#846)", {
  calls <- .recordCalls(c("toggleState", "toggle", "hideElement",
                          "updateActionButton"))
  sce <- sim
  reducedDims(sce) <- list(PCA = matrix(1, 20, 2))
  code <- .serverCode(inputs = "deAssay", objects = "hideThreshold")
  .testServerCode(code, sce, {
    for (assay in c("logcounts", "PCA", "logcounts")) {
      isAssay <- assay == "logcounts"
      calls$clear()
      session$setInputs(deAssay = assay)
      expect_equal(calls$of("toggleState"), list(list("deViewThresh", isAssay)))
      # A note is shown if the button is off
      expect_equal(calls$of("toggle"),
                   list(list("deThreshNote", condition = !isAssay)))
      # The plot of an assay isn't left open
      expect_length(calls$of("hideElement"), if (isAssay) 0 else 1)
    }
  }, .appEnv(calls$functions))
  # The list is empty if the app starts without an object
  .testServerCode(code, NULL, {
    session$setInputs(deAssay = "")
    expect_false(session$isClosed())
  }, .appEnv(calls$functions))
})
