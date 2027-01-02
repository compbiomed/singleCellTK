# How the Shiny app calls the package's functions
context("Testing the calls of the Shiny app")

# The calls in the app's files to functions of the package with arguments that
# they don't have
.badCalls <- function() {
  path <- system.file("shiny", package = "singleCellTK")
  files <- list.files(path, "\\.R$", recursive = TRUE, full.names = TRUE)
  exported <- getNamespaceExports("singleCellTK")
  bad <- character()
  checked <- 0
  # Some calls are in a function with `...`
  withDots <- (function(...) environment())()
  walk <- function(x) {
    if (!is.call(x)) return()
    name <- x[[1]]
    if (is.call(name) && identical(name[[1]], quote(`::`))) name <- name[[3]]
    if (is.name(name) && as.character(name) %in% exported) {
      name <- as.character(name)
      checked <<- checked + 1
      tryCatch(
        match.call(getExportedValue("singleCellTK", name), x,
                   envir = withDots),
        error = function(e) bad <<- c(bad, paste0(name, ": ", e$message))
      )
    }
    for (part in as.list(x)) if (!missing(part)) walk(part)
  }
  for (file in files) {
    for (x in as.list(parse(file, keep.source = FALSE))) walk(x)
  }
  list(bad = bad, checked = checked)
}

test_that("the app only uses arguments that the functions have (#850)", {
  calls <- .badCalls()
  expect_gt(calls$checked, 200)
  expect_equal(calls$bad, character())
})

set.seed(1)
clusterSCE <- SingleCellExperiment(
  list(counts = matrix(1, 3, 6, dimnames = list(NULL, paste0("c", 1:6)))),
  reducedDims = list(PCA = matrix(stats::rnorm(12), 6, 2,
                                  dimnames = list(NULL, c("PC1", "PC2"))))
)

# Clicks "Run" on the Clustering tab. `scanpy` stands in for
# runScanpyFindClusters(). Returns its arguments, the clusters that are
# plotted, the names in the box, and the error, if there is one.
.runScanpyTab <- function(scanpy, inputs = list(), sce = clusterSCE) {
  result <- new.env()
  result$error <- ""
  calls <- .recordCalls(c("updateSelectInput", "updateTextInput", "callModule",
                          "updateColDataNames", "enable", "disable"))
  # renderPlotly() and the plot functions aren't the topic of this test
  env <- .appEnv(c(calls$functions, list(
    nonLinearWorkflow = NULL,
    renderPlotly = shiny::renderText,
    plotSCEDimReduceColData = function(inSCE, colorBy, ...) colorBy,
    withConsoleMsgRedirect = function(expr, msg) {
      tryCatch(expr, error = function(e) result$error <- e$message)
    },
    runScanpyFindClusters = function(inSCE, ...) {
      result$args <- list(...)
      scanpy(inSCE, ...)
    }
  )))
  code <- .serverCode(inputs = c("clustRun", "clustAlgo", "clustScanpyRes"),
                      objects = c("clustResults", "scanpyNames",
                                  "updateScanpyClustName"))
  inputs <- utils::modifyList(
    list(clustAlgo = "15", clustName = "my clusters", clustScanpyRes = 2,
         clustSeuratRes = 0.8, clustKMeansReddim = "PCA",
         clustScanpyDims = 10),
    inputs
  )
  .testServerCode(code, sce, {
    do.call(session$setInputs, inputs)
    result$name <- .lastUpdate(calls, "clustName", "value")
    # The page returns the new name, but not before the next change
    default <- result$name
    session$setInputs(clustScanpyRes = 2.5, clustName = default)
    session$setInputs(clustScanpyRes = 3)
    result$nextName <- .lastUpdate(calls, "clustName", "value")
    session$setInputs(clustName = inputs$clustName)
    session$setInputs(clustScanpyRes = 3.5)
    result$typedName <- .lastUpdate(calls, "clustName", "value")
    session$setInputs(clustScanpyRes = 3)
    session$setInputs(clustRun = 1)
    if (!is.null(result$args) && result$error == "") {
      result$plotted <- output$clustVisPlot
    }
    result$sce <- vals$counts
  }, env)
  result$enabled <- length(calls$of("enable")) > 0
  result
}

test_that("Scanpy clustering is run with the choices on the tab (#850)", {
  works <- function(inSCE, method, useReducedDim, colDataName, ...) {
    colData(inSCE)[[colDataName]] <- factor(rep(1:2, 3))
    inSCE
  }
  res <- .runScanpyTab(works)
  expect_equal(res$error, "")
  expect_equal(res$args$method, "leiden")
  expect_equal(res$args$useReducedDim, "PCA")
  expect_equal(res$args$resolution, 3)
  # Scanpy stops for more dimensions than there are, and for column names
  expect_equal(res$args$dims, 2)
  expect_equal(res$args$externalReduction,
               unname(reducedDim(clusterSCE, "PCA")))
  # The column is stored and plotted under the same name
  expect_equal(res$args$colDataName, "my_clusters")
  expect_equal(res$plotted, "my_clusters")
  expect_equal(levels(res$sce$my_clusters), c("1", "2"))
  # The default name has the resolution of Scanpy's own box
  expect_equal(res$name, "Scanpy_leiden_2")
  expect_equal(res$nextName, "Scanpy_leiden_3")
  # but no new name is sent once the user has typed one
  expect_equal(res$typedName, "Scanpy_leiden_3")
  # Seurat turns the box off
  expect_true(res$enabled)
})

test_that("the app says so if Scanpy didn't run (#850)", {
  notAvailable <- function(inSCE, ...) inSCE
  res <- .runScanpyTab(notAvailable)
  expect_match(res$error, "Scanpy")
  # Also if there are clusters with this name from an earlier run
  before <- clusterSCE
  before$my_clusters <- factor(rep(1, 6))
  res <- .runScanpyTab(notAvailable, sce = before)
  expect_match(res$error, "Scanpy")
  expect_equal(res$sce, before)
  # or if there is no dimension reduction
  for (empty in list("", NULL)) {
    res <- .runScanpyTab(notAvailable, list(clustKMeansReddim = empty))
    expect_match(res$error, "reducedDim")
  }
})

test_that("FastMNN uses the assay or the dimension reduction (#850)", {
  args <- NULL
  env <- .appEnv(list(
    updateReddimInputs = function() NULL,
    runFastMNN = function(inSCE, ...) {
      args <<- list(...)
      inSCE
    }
  ))
  .testServerCode(.serverCode("FastMNNRun"), clusterSCE, {
    session$setInputs(FastMNNSaveReddim = "my MNN", FastMNNReddim = "PCA",
                      batchCorrAssay = "counts", batchCorrVar = "batch",
                      FastMNNPcInput = FALSE, FastMNNRun = 1)
    expect_equal(args, list(useAssay = "counts", batch = "batch",
                            reducedDimName = "my_MNN"))
    session$setInputs(FastMNNPcInput = TRUE, FastMNNRun = 2)
    expect_equal(args$useReducedDim, "PCA")
    expect_false("useAssay" %in% names(args))
  }, env)
})
