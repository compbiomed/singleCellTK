# The Find Marker tab of the Shiny app
context("Testing the Find Marker tab of the Shiny app")

markers <- data.frame(Gene = c("a", "b", "a"), Log2_FC = c(3, 2, 1),
                      Pvalue = 0.01, FDR = c(0.01, 0.02, 0.2),
                      group = c("x", "x", "y"), clusterExprPerc = 0.5,
                      ControlExprPerc = 0.1, clusterAveExpr = 2)
markerSCE <- SingleCellExperiment(
  list(counts = matrix(1, 2, 4, dimnames = list(c("a", "b"), LETTERS[1:4]))),
  colData = DataFrame(group = c("x", "x", "y", "y")),
  metadata = list(findMarker = markers)
)

test_that("all markers are in the downloaded file", {
  .testServerCode(.serverCode(outputs = "fmDownload"), markerSCE, {
    session$setInputs(fmCluster = "group")
    file <- output$fmDownload
    expect_equal(basename(file), "findMarkerResult_group.csv")
    expect_equal(utils::read.csv(file), markers)
  })
})

# Clicks "Run" on the tab with a stand-in for runFindMarker() that returns
# these markers. Returns the calls that change the page.
.runMarkerTab <- function(found) {
  calls <- .recordCalls(c("shinyalert", "enable", "disable", "updateFMPlot",
                          "callModule"))
  calls$error <- ""
  env <- .appEnv(c(calls$functions, list(
    filterTableServer = NULL,
    runFindMarker = function(inSCE, ...) {
      metadata(inSCE)$findMarker <- found
      inSCE
    },
    withConsoleMsgRedirect = function(expr, msg) {
      tryCatch(expr, error = function(e) calls$error <- e$message)
    }
  )))
  sce <- markerSCE
  metadata(sce)$findMarker <- NULL
  code <- .serverCode(inputs = "runFM", text = "\"fmDownload\"")
  .testServerCode(code, sce, {
    session$setInputs(fmCluster = "group", fmFDR = 0.05)
    # The button is off until there are markers
    calls$before <- calls$of("disable")
    calls$clear()
    session$setInputs(runFM = 1)
  }, env)
  calls
}

test_that("the app says so if there are no markers", {
  page <- .runMarkerTab(markers)
  expect_equal(page$before, list(list("fmDownload")))
  expect_length(page$of("shinyalert"), 0)
  # The table has those with an FDR of up to 0.05
  expect_equal(nrow(page$of("callModule")[[1]]$dataframe), 2)
  expect_equal(page$of("enable"), list(list("fmDownload")))
  page <- .runMarkerTab(markers[0, ])
  expect_equal(page$error, "")
  expect_length(page$of("shinyalert"), 1)
  expect_match(c("", unlist(page$of("shinyalert"))), "No markers were found",
               all = FALSE)
  # There is nothing to download, and the table is emptied
  expect_length(page$of("enable"), 0)
  expect_equal(page$of("disable"), list(list("fmDownload")))
  expect_equal(nrow(page$of("callModule")[[1]]$dataframe), 0)
})
