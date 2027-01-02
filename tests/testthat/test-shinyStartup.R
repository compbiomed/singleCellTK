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

test_that("an object without a sample column gets one (#854)", {
  env <- .appEnv()
  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  expect_equal(env$.addSampleVariable(sce)$sample, rep("sample", 2))
  for (name in c("sample", "Sample")) {
    own <- sce
    colData(own)[[name]] <- c("a", "b")
    expect_equal(env$.addSampleVariable(own), own)
    expect_equal(env$.sampleVariable(own), name)
  }
  # The app can start without an object
  expect_null(env$.addSampleVariable(NULL))
})

# Starts the app's server with an object, with the functions that fill the
# lists. Returns what was sent to the page, and the app's objects. With
# `import`, the app starts without an object, and `sce` is imported after an
# analysis of an earlier one. `replace` has stand-ins for functions.
.startWith <- function(sce, import = FALSE, replace = list()) {
  updates <- c("updateColDataNames", "updateFeatureAnnots", "updateNumSamples",
               "updateSelectInputTag", "updateAssayInputs", "updateGeneNames",
               "updateReddimInputs", "updateGeneSetSelection", "cleanGSTable",
               "updateSeuratUIFromRDS", "updateHVGMetricSelection",
               "updateHVGListSelection", "updateDEAnalysisNames",
               "updateEnrichRAnalysisNames", "updateFeatureDisplaySelect",
               "updateTSCANUICollapse", "updateInputsForNewData",
               "updateChoices")
  calls <- .recordCalls(c("updateSelectInput", "updateSelectizeInput",
                          "updateCheckboxGroupInput", "show", "hide",
                          "toggleState", "enable", "disable", "shinyalert",
                          "updateTextInput", "updateNumericInput",
                          "updateMaterialSwitch", "updatePickerInput",
                          "updateCollapse", "updateTabsetPanel", "removeTab",
                          "showTab", "removeUI", "insertUI", "callModule"))
  env <- .appEnv(utils::modifyList(c(calls$functions, list(
    # singleCellTK() gives the object to the app with this option
    getShinyOption = function(name) {
      if (name == "inputSCEset" && !import) sce
    },
    importMultipleSources = function(...) sce,
    allImportEntries = list(samples = list(list(id = "sample1"))),
    js = list(enableTabs = function() NULL),
    nonLinearWorkflow = NULL,
    filterTableServer = NULL,
    # The plots and notes aren't the topic of these tests
    appendTab = function(...) NULL,
    showNotification = function(...) NULL,
    renderPlotly = function(...) NULL
  )), replace))
  code <- .serverCode(objects = c("startSCE", "vals", "hmTemp", "numGS",
                                  updates), inputs = "uploadData")
  .testServerCode(code, sce, {
    session$flushReact()
    if (import) {
      env$vals$batchRes <- env$vals$enrichRes <- "old"
      session$setInputs(combineSCEChoice = "new", uploadData = 1)
    }
    calls$closed <- session$isClosed()
    calls$vals <- shiny::reactiveValuesToList(env$vals)
  }, env)
  calls
}

test_that("the lists are filled if the app starts with an object (#854)", {
  sce <- SingleCellExperiment(
    list(counts = matrix(1, 3, 2, dimnames = list(letters[1:3], NULL))),
    colData = DataFrame(barcode = c("x", "y"), group = c("A", "B")),
    rowData = DataFrame(symbol = c("d", "e", "f"), other = c("g", NA, "h")),
    reducedDims = list(PCA = matrix(1, 2, 2))
  )
  page <- .startWith(sce)
  expect_false(page$closed)
  expect_length(page$of("shinyalert"), 0)
  choices <- function(id) .lastUpdate(page, id, "choices")
  expect_equal(.lastUpdate(page, "qcSampleSelect"), "sample")
  expect_equal(choices("soupXCluster"), c("None", "barcode", "group", "sample"))
  expect_equal(choices("gsByParam"), c("rownames", "symbol", "other"))
  expect_equal(choices("colorGenes"), c("a", "b", "c"))
  expect_equal(choices("importFeatureDispOpt"),
               c("Default (e.g. a,b,c)" = "Default",
                 "symbol (e.g. d,e,f)" = "symbol",
                 "other (e.g. g,NA,h)" = "other"))
  # Columns with missing values can't be used as names
  expect_equal(choices("importFeatureNamesOpt"),
               c("Default (e.g. a,b,c)" = "Default",
                 "symbol (e.g. d,e,f)" = "symbol"))
  # QC reads `original`, the lists are those of `counts`
  expect_equal(page$vals$original$sample, rep("sample", 2))
  expect_equal(page$vals$counts, page$vals$original)
})

test_that("the lists can be filled without feature annotations (#854)", {
  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  someNA <- sce
  rowData(someNA)$symbol <- c("a", NA, "b")
  for (object in list(sce, someNA)) {
    page <- .startWith(object)
    expect_false(page$closed)
    expect_length(page$of("shinyalert"), 0)
    expect_equal(.lastUpdate(page, "gsByParam", "choices"),
                 c("rownames", names(rowData(object))))
    expect_length(.lastUpdate(page, "importFeatureNamesOpt", "choices"), 1)
  }
})

test_that("nothing is filled if the app starts without an object (#854)", {
  page <- .startWith(NULL)
  expect_false(page$closed)
  expect_length(page$all, 0)
})

test_that("one failing update doesn't keep the others from running (#854)", {
  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  fails <- list(getMSigDBTable = function() stop("no gene set table"))
  for (import in c(FALSE, TRUE)) {
    suppressMessages(page <- .startWith(sce, import, fails))
    expect_false(page$closed)
    # Before and after the failing one
    expect_equal(.lastUpdate(page, "soupXCluster", "choices"),
                 c("None", "sample"))
    expect_equal(.lastUpdate(page, "deVioLabel"), "Rownames (Default)")
    # The user is told once
    alerts <- page$of("shinyalert")
    expect_length(alerts, 1)
    expect_match(unlist(alerts), "no gene set table", all = FALSE)
    # The results of the object before the import
    expect_null(page$vals$batchRes)
    expect_null(page$vals$enrichRes)
  }
})

test_that("annotations can be lists or tables (#854)", {
  sce <- SingleCellExperiment(
    list(counts = matrix(1, 3, 2, dimnames = list(letters[1:3], NULL)))
  )
  rowData(sce)$nested <- DataFrame(a = 1:3, b = 1)
  rowData(sce)$ids <- S4Vectors::SimpleList("x", c("y", "z"), character())
  rowData(sce)$type <- S4Vectors::Rle(c("t", "t", "u"))
  colData(sce)$nested <- DataFrame(a = 1:2, b = 1)
  page <- .startWith(sce)
  expect_false(page$closed)
  expect_length(page$of("shinyalert"), 0)
  columns <- c("nested", "ids", "type")
  expect_equal(.lastUpdate(page, "gsByParam", "choices"),
               c("rownames", columns))
  choices <- function(id) .lastUpdate(page, id, "choices")
  # Only a column with one value for each gene can be used as names
  for (id in c("importFeatureDispOpt", "importFeatureNamesOpt")) {
    expect_equal(choices(id)[-1], c("type (e.g. t,t,u)" = "type"))
  }
  # The heatmap's colors are updated with the lists, after the first time
  colors <- .appEnv()$dataAnnotationColor
  expect_named(colors(sce, "row"), "type")
  expect_length(colors(sce, "col"), 0)
})

test_that("a Seurat report without markers can be loaded (#854)", {
  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 2)))
  # As reportSeuratDimRed() stores it
  metadata(sce)$seurat <- list(count_pc = 2, plots = list(heatmap = list()))
  markerTable <- function(page) {
    Filter(function(x) identical(x$id, "filterSeuratFindMarker"),
           page$of("callModule"))
  }
  page <- .startWith(sce)
  expect_length(markerTable(page), 0)
  expect_length(page$of("shinyalert"), 0)
  expect_equal(.lastUpdate(page, "picker_dimheatmap_components_pca",
                           "choices"), list("PC1", "PC2"))
  metadata(sce)$seurat$plots$top9 <- data.frame(gene.id = "a")
  page <- .startWith(sce)
  expect_equal(markerTable(page)[[1]]$dataframe, data.frame(gene.id = "a"))
})

test_that("the selected feature names are used (#854)", {
  sce <- SingleCellExperiment(
    list(counts = matrix(1, 3, 2, dimnames = list(letters[1:3], NULL))),
    rowData = DataFrame(`gene name` = c("g", "h", "i"),
                        symbol = c("d", "e", "f"), check.names = FALSE)
  )
  calls <- .recordCalls("updateFeatureDisplaySelect")
  env <- .appEnv(c(calls$functions, list(
    withBusyIndicatorServer = function(buttonId, expr) expr
  )))
  .testServerCode(.serverCode("importFeatureDipSet"), sce, {
    set <- function(names, display, click) {
      session$setInputs(importFeatureNamesOpt = names,
                        importFeatureDispOpt = display,
                        importFeatureDipSet = click)
    }
    set("Default", "Default", 1)
    expect_equal(rownames(vals$counts), letters[1:3])
    expect_null(metadata(vals$counts)$featureDisplay)
    set("gene name", "symbol", 2)
    expect_equal(rownames(vals$counts), c("g", "h", "i"))
    expect_equal(metadata(vals$counts)$featureDisplay, "symbol")
  }, env)
})

test_that("the variable for Seurat's markers can be a list (#854)", {
  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 3)))
  colData(sce)$ids <- I(list(1, 2:3, "a"))
  colData(sce)$nested <- DataFrame(a = 1:3, b = 1)
  colData(sce)$cluster <- factor(c("b", "a", "b"))
  calls <- .recordCalls("updateSelectInput")
  env <- .appEnv()
  # The real one checks the choices
  env$updateSelectInput <- function(...) {
    calls$functions$updateSelectInput(...)
    shiny::updateSelectInput(...)
  }
  code <- .serverCode(c("seuratFindMarkerSelectPhenotype",
                        "seuratFindMarkerGroup1"),
                      objects = "seuratMarkerGroups")
  for (column in c("ids", "nested", "cluster")) {
    .testServerCode(code, sce, {
      session$setInputs(seuratFindMarkerSelectPhenotype = column)
      values <- if (column == "cluster") c("b", "a") else character()
      for (id in c("seuratFindMarkerGroup1", "seuratFindMarkerGroup2")) {
        expect_equal(as.character(.lastUpdate(calls, id, "choices")), values)
      }
      session$setInputs(seuratFindMarkerGroup1 = "b")
      if (column == "cluster") values <- "a"
      expect_equal(as.character(.lastUpdate(calls, "seuratFindMarkerGroup2",
                                            "choices")), values)
    }, env)
  }
})
