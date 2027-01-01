# Opening the app with an object, as singleCellTK(sce) does
context("Testing the start of the Shiny app with an object")

# The observeEvent() call in server.R for one input. The whole server needs
# every tab's inputs and packages to start.
.findObserver <- function(name) {
  path <- system.file("shiny", "server.R", package = "singleCellTK")
  event <- call("$", quote(input), as.name(name))
  found <- NULL
  walk <- function(x) {
    if (identical(x[[1]], quote(observeEvent)) && identical(x[[2]], event)) {
      found <<- x
    }
    for (part in Filter(is.call, as.list(x))) walk(part)
  }
  for (x in Filter(is.call, as.list(parse(path)))) walk(x)
  found
}

# Runs one of these observers for a value of its input. Returns the choices that
# it offers in a select box, "not updated", or "session ended": an error in an
# observer ends the session, in the app and here.
.runObserver <- function(name, value, sce) {
  observer <- .findObserver(name)
  env <- new.env(parent = asNamespace("singleCellTK"))
  result <- "not updated"
  env$observeEvent <- shiny::observeEvent
  env$req <- shiny::req
  update <- function(..., choices) result <<- choices
  env$updateSelectizeInput <- env$updatePickerInput <- update
  server <- function(input, output, session) {
    env$vals <- shiny::reactiveValues(counts = sce)
    env$input <- input
    env$session <- session
    eval(observer, env)
  }
  suppressWarnings(shiny::testServer(server, {
    do.call(session$setInputs, stats::setNames(list(value), name))
    if (session$isClosed()) result <<- "session ended"
  }))
  result
}

test_that("an object without pathway scores doesn't end the session", {
  noScores <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  scores <- noScores
  reducedDim(scores, "VAM_CDF") <- matrix(1, 2, 2,
                                          dimnames = list(NULL, c("s1", "s2")))
  offered <- function(sce, name) .runObserver("pathwayRedDimNames", name, sce)
  # The box is empty until there are scores
  expect_equal(offered(noScores, ""), "not updated")
  expect_equal(offered(scores, ""), "not updated")
  expect_equal(offered(scores, "removed"), "not updated")
  expect_equal(offered(scores, "VAM_CDF"), c("s1", "s2"))
})

test_that("an object without TSCAN results doesn't end the session", {
  noTSCAN <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  paths <- noTSCAN
  metadata(paths)$sctk$Traj$TSCAN <- list(
    Pseudotime = list(pathClusters = list(`2` = c("1", "2"))),
    ClusterDEAnalysis = list(`1` = list(terminalNodes = cbind(`3` = 1)))
  )
  # The boxes are empty until there are results
  clusterDE <- "plotTSCANClusterDEG_useCluster"
  for (name in c("pathIndexx", clusterDE)) {
    expect_equal(.runObserver(name, "", noTSCAN), "not updated")
    expect_equal(.runObserver(name, "", paths), "not updated")
  }
  expect_equal(.runObserver("pathIndexx", "2", paths), c("1", "2"))
  expect_equal(.runObserver(clusterDE, "1", paths), "3")
})

test_that("a preloaded object gets the assay tags that the app needs", {
  env <- new.env(parent = asNamespace("singleCellTK"))
  sys.source(system.file("shiny", "helpers.R", package = "singleCellTK"),
             envir = env)
  mat <- matrix(1, 3, 2)
  sce <- SingleCellExperiment(list(counts = mat, logcounts = mat, other = mat))
  tagged <- env$.tagAssays(sce)
  expect_equal(expTaggedData(tagged),
               expTaggedData(expSetDataTag(expSetDataTag(expSetDataTag(
                 sce, "raw", "counts"
               ), "transformed", "logcounts"), "uncategorized", "other")))
  # As the app's select boxes use them
  expect_no_error(expTaggedData(tagged, tags = "raw", recommended = "raw"))
  # Existing tags are kept, and the app can start without an object
  own <- expSetDataTag(sce, "scaled", "other")
  expect_equal(env$.tagAssays(own), own)
  expect_null(env$.tagAssays(NULL))
})
