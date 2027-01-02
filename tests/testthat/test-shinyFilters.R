# Filter helpers of the Shiny app. They live in inst/shiny, not in the
# package namespace, so they are sourced into a private environment. The
# injection payloads only set the option "sctkInjected"; if it is set
# afterwards, text sent by a client was run as R code.
context("Testing Shiny app filters")

.sourceShinyFilters <- function() {
  env <- new.env(parent = asNamespace("singleCellTK"))
  # The app attaches shiny; the feature filters need reactiveValues().
  env$reactiveValues <- shiny::reactiveValues
  shinyDir <- system.file("shiny", package = "singleCellTK")
  sys.source(file.path(shinyDir, "helpers.R"), envir = env)
  sys.source(file.path(shinyDir, "module_filterTable.R"), envir = env)
  env
}

.filterParams <- function() {
  params <- new.env()
  params$params <- list()
  params$id_count <- 0
  params
}

shinyEnv <- .sourceShinyFilters()

# Adds a cell filter the way the app's "Add filter" dialog does.
.addColFilter <- function(params, name, criteria = NULL, gt = NULL,
                          lt = NULL) {
  shinyEnv$addToColFilterParams(name = name,
                                categorial = !is.null(criteria),
                                criteria = criteria, criteriaGT = gt,
                                criteriaLT = lt,
                                id = paste0("f", params$id_count),
                                paramsReactive = params)
}
markerTable <- data.frame(Gene = c("a", "b", "c", "d"),
                          Log2_FC = c(2, -1, 0.5, -3),
                          FDR = c(0.01, 0.2, 0.04, 0.5),
                          stringsAsFactors = FALSE)
noFilter <- rep("NULL", 3)

test_that(".filterDF does not run code in a quoted filter value", {
  withr::local_options(sctkInjected = NULL)
  payload <- "x')));options(sctkInjected = TRUE);#"
  res <- try(shinyEnv$.filterDF(markerTable,
                                operators = c("!=", "NULL", "NULL"),
                                cols = colnames(markerTable),
                                values = c(payload, "NULL", "NULL"),
                                topN = 100), silent = TRUE)
  expect_null(getOption("sctkInjected"))
  expect_equal(res, markerTable)
})

test_that(".filterDF does not run code in a range or extremes value", {
  withr::local_options(sctkInjected = NULL)
  payload <- "{options(sctkInjected = TRUE); 0},5"
  for (op in c("range", "extremes")) {
    expect_error(shinyEnv$.filterDF(markerTable,
                                    operators = c("NULL", op, "NULL"),
                                    cols = colnames(markerTable),
                                    values = c("NULL", payload, "NULL"),
                                    topN = 100),
                 regexp = "must be numbers")
  }
  expect_null(getOption("sctkInjected"))
})

test_that(".filterDF does not run code in topN", {
  withr::local_options(sctkInjected = NULL)
  payload <- "1);options(sctkInjected = TRUE);(1"
  expect_error(shinyEnv$.filterDF(markerTable,
                                  operators = noFilter,
                                  cols = colnames(markerTable),
                                  values = noFilter,
                                  topN = payload),
               regexp = "topN")
  expect_null(getOption("sctkInjected"))
})

test_that(".filterDF rejects an operator it does not know", {
  expect_error(shinyEnv$.filterDF(markerTable,
                                  operators = c("paste", "NULL", "NULL"),
                                  cols = colnames(markerTable),
                                  values = c("a", "NULL", "NULL"),
                                  topN = 100),
               regexp = "operator")
})

test_that(".filterDF applies numeric filters", {
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("NULL", ">", "<"),
                            cols = colnames(markerTable),
                            values = c("NULL", "0", "0.05"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "c"))
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("NULL", "range", "NULL"),
                            cols = colnames(markerTable),
                            values = c("NULL", "-1,0.5", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("b", "c"))
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("NULL", "extremes", "NULL"),
                            cols = colnames(markerTable),
                            values = c("NULL", "1,-2", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "d"))
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("NULL", "=", "NULL"),
                            cols = colnames(markerTable),
                            values = c("NULL", "-1", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, "b")
})

test_that(".filterDF matches any of several selected text values", {
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("=", "NULL", "NULL"),
                            cols = colnames(markerTable),
                            values = list(c("a", "c"), "NULL", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "c"))
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("!=", "NULL", "NULL"),
                            cols = colnames(markerTable),
                            values = list(c("a", "c"), "NULL", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("b", "d"))
})

test_that(".filterDF keeps a selected text value with a comma whole", {
  commaTable <- markerTable
  commaTable$Gene[2] <- "a,c"
  res <- shinyEnv$.filterDF(commaTable,
                            operators = c("!=", "NULL", "NULL"),
                            cols = colnames(commaTable),
                            values = list("a,c", "NULL", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "c", "d"))
})

test_that(".filterDF uses the value of the column being filtered", {
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("NULL", "NULL", "="),
                            cols = colnames(markerTable),
                            values = c("NULL", "NULL", "0.2"),
                            topN = 100)
  expect_equal(res$Gene, "b")
})

test_that(".filterDF works on a table with a column named keep", {
  withKeep <- markerTable
  withKeep$keep <- TRUE
  res <- shinyEnv$.filterDF(withKeep,
                            operators = c("NULL", ">", "NULL", "NULL"),
                            cols = colnames(withKeep),
                            values = c("NULL", "0", "NULL", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "c"))
})

test_that(".filterDF takes operators and values as lists, as the app does", {
  res <- shinyEnv$.filterDF(markerTable,
                            operators = list("=", ">", "NULL"),
                            cols = colnames(markerTable),
                            values = list(c("a", "b", "c"), "0", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "c"))
})

test_that(".filterDF filters factor columns", {
  factorTable <- markerTable
  factorTable$Gene <- factor(factorTable$Gene)
  res <- shinyEnv$.filterDF(factorTable,
                            operators = c("!=", "NULL", "NULL"),
                            cols = colnames(factorTable),
                            values = c("b", "NULL", "NULL"),
                            topN = 100)
  expect_equal(as.character(res$Gene), c("a", "c", "d"))
})

test_that(".filterDF leaves a filter off when its number box is blank", {
  blanks <- list(c("<", "NA"), c("range", "NA,1"), c(">=", ""))
  for (filter in blanks) {
    res <- shinyEnv$.filterDF(markerTable,
                              operators = c("NULL", filter[1], "NULL"),
                              cols = colnames(markerTable),
                              values = c("NULL", filter[2], "NULL"),
                              topN = 100)
    expect_equal(res, markerTable)
  }
  # the app sends a blank numericInput as NA
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("NULL", "<", "NULL"),
                            cols = colnames(markerTable),
                            values = list("NULL", NA, "NULL"),
                            topN = 100)
  expect_equal(res, markerTable)
})

test_that(".filterDF drops rows with NA in a filtered column", {
  naTable <- markerTable
  naTable$Gene[2] <- NA
  naTable$Log2_FC[3] <- NA
  res <- shinyEnv$.filterDF(naTable,
                            operators = c("!=", "<", "NULL"),
                            cols = colnames(naTable),
                            values = c("a", "1", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, "d")
})

test_that(".filterDF keeps at most topN rows", {
  res <- shinyEnv$.filterDF(markerTable, topN = 2)
  expect_equal(res, markerTable[1:2, ])
  res <- shinyEnv$.filterDF(markerTable, topN = NULL)
  expect_equal(res, markerTable)
})

data(scExample, package = "singleCellTK")
cellsSCE <- sce[, 1:12]
colData(cellsSCE)$group <- rep(c("x", "y", "z"), length.out = 12)
colData(cellsSCE)$score <- seq_len(12) / 10

test_that("filterSCE does not run code in a cell filter value", {
  withr::local_options(sctkInjected = NULL)
  params <- .filterParams()
  payload <- "x' | {options(sctkInjected = TRUE); TRUE} | 'y"
  .addColFilter(params, name = "group", criteria = payload)
  # No cell has this value
  expect_error(shinyEnv$filterSCE(cellsSCE, params, NULL),
               "will clear all cells")
  expect_null(getOption("sctkInjected"))
})

test_that("filterSCE does not run code in a cell filter column name", {
  withr::local_options(sctkInjected = NULL)
  params <- .filterParams()
  payload <- "{options(sctkInjected = TRUE); group}"
  .addColFilter(params, name = payload, criteria = "x")
  expect_error(shinyEnv$filterSCE(cellsSCE, params, NULL),
               regexp = "not a column of colData")
  expect_null(getOption("sctkInjected"))
})

test_that("filterSCE applies categorical and numeric cell filters", {
  params <- .filterParams()
  .addColFilter(params, name = "group", criteria = c("x", "z"))
  res <- shinyEnv$filterSCE(cellsSCE, params, NULL)
  expect_equal(colnames(res),
               colnames(cellsSCE)[cellsSCE$group %in% c("x", "z")])
  .addColFilter(params, name = "score", gt = 0.2, lt = 1.05)
  res <- shinyEnv$filterSCE(cellsSCE, params, NULL)
  keep <- cellsSCE$group %in% c("x", "z") &
    cellsSCE$score > 0.2 & cellsSCE$score < 1.05
  expect_equal(colnames(res), colnames(cellsSCE)[keep])
  params <- .filterParams()
  .addColFilter(params, name = "score", lt = 0.35)
  res <- shinyEnv$filterSCE(cellsSCE, params, NULL)
  expect_equal(colnames(res), colnames(cellsSCE)[1:3])
})

test_that("filterSCE drops cells with NA in a filtered column", {
  naSCE <- cellsSCE
  naSCE$group[2] <- NA
  naSCE$score[1] <- NA
  keptCells <- function(...) {
    params <- .filterParams()
    for (filter in list(...)) {
      do.call(.addColFilter, c(list(params), filter))
    }
    match(colnames(shinyEnv$filterSCE(naSCE, params, NULL)), colnames(naSCE))
  }
  groupX <- list(name = "group", criteria = "x")
  groupXY <- list(name = "group", criteria = c("x", "y"))
  expect_equal(keptCells(groupX), c(1, 4, 7, 10))
  expect_equal(keptCells(groupXY), c(1, 4, 5, 7, 8, 10, 11))
  expect_equal(keptCells(list(name = "score", gt = 0.35)), 4:12)
  expect_equal(keptCells(list(name = "score", lt = 0.35)), 2:3)
  expect_equal(keptCells(list(name = "score", gt = 0.15, lt = 0.35)), 2:3)
  # several filters, in both orders
  low <- list(name = "score", lt = 0.75)
  expect_equal(keptCells(groupXY, low), c(4, 5, 7))
  expect_equal(keptCells(low, groupXY), c(4, 5, 7))
  naSCE$score <- NA_real_
  expect_error(keptCells(low), "will clear all cells")
})

test_that("filterSCE keeps cells with NA if NA is one of the categories", {
  # The browser sends "" for the NA box of the dialog
  keptCells <- function(sce, criteria, gt = NULL) {
    params <- .filterParams()
    .addColFilter(params, name = "group", criteria = criteria)
    if (!is.null(gt)) .addColFilter(params, name = "score", gt = gt)
    match(colnames(shinyEnv$filterSCE(sce, params, NULL)), colnames(sce))
  }
  naSCE <- cellsSCE
  naSCE$group[c(2, 6)] <- NA
  asNumbers <- naSCE
  asNumbers$group <- match(naSCE$group, c("x", "y", "z"))
  asFactor <- naSCE
  asFactor$group <- factor(naSCE$group)
  expect_equal(keptCells(naSCE, ""), c(2, 6))
  expect_equal(keptCells(naSCE, NA), c(2, 6))
  expect_equal(keptCells(naSCE, c("x", "")), c(1, 2, 4, 6, 7, 10))
  expect_equal(keptCells(asFactor, c("x", "")), c(1, 2, 4, 6, 7, 10))
  expect_equal(keptCells(asNumbers, c("1", "")), c(1, 2, 4, 6, 7, 10))
  # The other filters still apply
  expect_equal(keptCells(naSCE, "", gt = 0.35), 6)
  naSCE$score[6] <- NA
  expect_error(keptCells(naSCE, "", gt = 0.35), "will clear all cells")
})

test_that("filterSCE stops if the cell filters leave no cells", {
  params <- .filterParams()
  .addColFilter(params, name = "score", lt = 0.15)
  res <- shinyEnv$filterSCE(cellsSCE, params, NULL)
  expect_equal(colnames(res), colnames(cellsSCE)[1])
  # Each filter keeps cells, but both together don't
  .addColFilter(params, name = "group", criteria = "y")
  expect_error(shinyEnv$filterSCE(cellsSCE, params, NULL),
               "will clear all cells.*data is unchanged")
  # and before the feature filters are used
  rowParams <- .filterParams()
  shinyEnv$addToRowFilterParams("counts", 0, 1, "r0", rowParams)
  expect_error(shiny::isolate(shinyEnv$filterSCE(cellsSCE, params, rowParams)),
               "will clear all cells")
  # In the console, subsetSCECols() can still return no cells
  expect_equal(ncol(subsetSCECols(cellsSCE, bool = rep(FALSE, 12))), 0)
})

test_that("the app shows filterSCE's error and keeps its data", {
  skip_if_not_installed("shinyjs")
  local_mocked_bindings(html = function(...) NULL, .package = "shinyjs")
  # Without a browser, the pop-up and the spinner are replaced
  env <- .sourceShinyFilters()
  env$.loadOpen <- env$.loadClose <- function(...) NULL
  shown <- NULL
  env$shinyalert <- function(title, text, ...) shown <<- c(title, text)
  params <- .filterParams()
  .addColFilter(params, name = "score", gt = 5)
  # As in observeEvent(input$filterSCE)
  vals <- list(original = cellsSCE, counts = cellsSCE[, 1:3])
  reached <- FALSE
  suppressMessages(env$withConsoleMsgRedirect({
    vals$counts <- env$filterSCE(vals$original, params, NULL)
    reached <- TRUE
  }))
  expect_equal(shown[1], "Error")
  expect_match(shown[2], "will clear all cells")
  expect_equal(vals$counts, cellsSCE[, 1:3])
  expect_false(reached)
})

test_that("filterSCE rounds thresholds to five decimals", {
  params <- .filterParams()
  .addColFilter(params, name = "score", gt = 0.300004)
  roundedSCE <- cellsSCE
  roundedSCE$score[3] <- 0.300002
  res <- shinyEnv$filterSCE(roundedSCE, params, NULL)
  expect_true(colnames(roundedSCE)[3] %in% colnames(res))
})

test_that("filterSCE does not run code in a feature filter's assay name", {
  withr::local_options(sctkInjected = NULL)
  payload <- "{options(sctkInjected = TRUE)}+counts"
  rowSCE <- cellsSCE
  assay(rowSCE, payload) <- assay(rowSCE, "counts")
  params <- .filterParams()
  shinyEnv$addToRowFilterParams(payload, 0, 1, "r0", params)
  res <- shiny::isolate(shinyEnv$filterSCE(rowSCE, NULL, params))
  expect_null(getOption("sctkInjected"))
})

test_that("filterSCE applies feature filters", {
  params <- .filterParams()
  shinyEnv$addToRowFilterParams("counts", 0, 1, "r0", params)
  res <- shiny::isolate(shinyEnv$filterSCE(cellsSCE, NULL, params))
  keep <- rowSums(assay(cellsSCE, "counts") > 0) > 1
  expect_equal(rownames(res), rownames(cellsSCE)[keep])
  expect_true("counts_filter" %in% colnames(rowData(res)))
})

test_that("filterSCE applies every feature filter on the same assay", {
  countsMat <- as.matrix(assay(cellsSCE, "counts"))
  strict <- rowSums(countsMat > 0) > 8
  lenient <- rowSums(countsMat > 5) > 1
  both <- strict & lenient
  # each filter must remove features that the other one keeps
  expect_true(sum(both) > 0 && sum(both) < min(sum(strict), sum(lenient)))
  thresholds <- list(c(0, 8), c(5, 1))
  for (order in list(1:2, 2:1)) {
    params <- .filterParams()
    for (i in order) {
      shinyEnv$addToRowFilterParams("counts", thresholds[[i]][1],
                                    thresholds[[i]][2], paste0("r", i),
                                    params)
    }
    res <- shiny::isolate(shinyEnv$filterSCE(cellsSCE, NULL, params))
    expect_equal(rownames(res), rownames(cellsSCE)[both])
    expect_true(all(rowData(res)$counts_filter))
  }
})

test_that("filterSCE applies feature filters on different assays", {
  twoSCE <- cellsSCE
  assay(twoSCE, "doubled") <- assay(twoSCE, "counts") * 2
  params <- .filterParams()
  shinyEnv$addToRowFilterParams("counts", 0, 8, "r0", params)
  shinyEnv$addToRowFilterParams("doubled", 10, 1, "r1", params)
  res <- shiny::isolate(shinyEnv$filterSCE(twoSCE, NULL, params))
  keep <- rowSums(assay(twoSCE, "counts") > 0) > 8 &
    rowSums(assay(twoSCE, "doubled") > 10) > 1
  expect_equal(rownames(res), rownames(twoSCE)[keep])
})

test_that("filterSCE drops features with NA in a filtered assay", {
  naSCE <- cellsSCE
  counts <- as.matrix(assay(naSCE, "counts"))
  passes <- which(rowSums(counts > 0) > 1)
  # A feature that passes, and still would without its missing value
  missing <- passes[which.max(rowSums(counts[passes, ] > 0))]
  counts[missing, 1] <- NA
  assay(naSCE, "scaled") <- counts
  expected <- rownames(naSCE)[setdiff(passes, missing)]
  params <- .filterParams()
  shinyEnv$addToRowFilterParams("scaled", 0, 1, "r0", params)
  res <- shiny::isolate(shinyEnv$filterSCE(naSCE, NULL, params))
  expect_equal(rownames(res), expected)
  expect_true(all(rowData(res)$scaled_filter))
  # with a filter on another assay too
  shinyEnv$addToRowFilterParams("counts", 0, 1, "r1", params)
  res <- shiny::isolate(shinyEnv$filterSCE(naSCE, NULL, params))
  expect_equal(rownames(res), expected)
  # and if nothing is left
  assay(naSCE, "scaled")[, 1] <- NA
  expect_error(shiny::isolate(shinyEnv$filterSCE(naSCE, NULL, params)),
               "will clear all rows")
})

test_that("filterSCE ignores the result of an earlier feature filter", {
  earlierSCE <- cellsSCE
  rowData(earlierSCE)$counts_filter <- FALSE
  params <- .filterParams()
  shinyEnv$addToRowFilterParams("counts", 0, 8, "r0", params)
  res <- shiny::isolate(shinyEnv$filterSCE(earlierSCE, NULL, params))
  keep <- rowSums(assay(cellsSCE, "counts") > 0) > 8
  expect_equal(rownames(res), rownames(cellsSCE)[keep])
})

test_that("a feature filter label shows its thresholds as entered", {
  expect_equal(shinyEnv$.rowFilterLabel(0.5, 10),
               "> 0.5 counts in > 10 cells")
  expect_equal(shinyEnv$.rowFilterLabel(100000, 0),
               "> 100000 counts in > 0 cells")
})

test_that("the list of cell filters shows NA for the NA box", {
  # see "filterSCE keeps cells with NA if NA is one of the categories"
  label <- shinyEnv$.categoryFilterLabel
  expect_equal(label(c("x", "y", NA), c("x", "")), "x, NA")
  expect_equal(label(c("x", "y", NA), ""), "NA")
  expect_equal(label(c("x", "y", ""), c("x", "y")), "x, y")
  # Here the box is a real, empty value
  expect_equal(label(c("x", ""), c("x", "")), "x, ")
})

# Choices as the cell filter dialog sends them. An input keeps its last value
# after the dialog closes, so a test can pass left-over values too.
.readChoices <- function(x, convertToCat = NULL, criteria = NULL,
                         useGT = FALSE, criteriaGT = 0, useLT = FALSE,
                         criteriaLT = 0) {
  shinyEnv$.readColFilterChoices(x, convertToCat, criteria, useGT,
                                 criteriaGT, useLT, criteriaLT)
}

test_that("a numeric cell filter ignores values left from another column", {
  choices <- .readChoices(1:50 / 10, convertToCat = TRUE, criteria = "x",
                          useLT = TRUE, criteriaLT = 2)
  expect_false(choices$categorical)
  expect_null(choices$criteria)
  expect_null(choices$criteriaGT)
  expect_equal(choices$criteriaLT, 2)
})

test_that("a categorical cell filter ignores left-over thresholds", {
  choices <- .readChoices(c("x", "y"), criteria = "x", useGT = TRUE,
                          criteriaGT = 2)
  expect_true(choices$categorical)
  expect_equal(choices$criteria, "x")
  expect_null(choices$criteriaGT)
})

test_that("a numeric column with few values can be filtered as categories", {
  choices <- .readChoices(c(1, 2, 1), convertToCat = TRUE, criteria = "1")
  expect_true(choices$categorical)
  expect_equal(choices$criteria, "1")
  choices <- .readChoices(c(1, 2, 1), convertToCat = FALSE, criteria = "1",
                          useGT = TRUE, criteriaGT = 1)
  expect_false(choices$categorical)
  expect_equal(choices$criteriaGT, 1)
})

test_that("an incomplete cell filter is refused with a message", {
  scores <- 1:50 / 10
  expect_match(.readChoices(scores)$error, "Greater than")
  expect_match(.readChoices(scores, useLT = TRUE, criteriaLT = NA)$error,
               "number")
  expect_match(.readChoices(scores, useGT = TRUE, criteriaGT = NULL)$error,
               "number")
  expect_match(.readChoices(scores, useGT = TRUE, criteriaGT = 3,
                            useLT = TRUE, criteriaLT = 2)$error,
               "valid range")
  expect_match(.readChoices(c("x", "y"))$error, "at least one value")
  expect_null(.readChoices(scores, useGT = TRUE, criteriaGT = 1,
                           useLT = TRUE, criteriaLT = 2)$error)
})

# The table module calls functions of the packages that the app attaches.
.moduleEnv <- function() {
  appPackages <- c("shiny", "shinyjs", "shinyWidgets", "shinycssloaders")
  for (package in appPackages) {
    skip_if_not_installed(package)
  }
  env <- new.env(parent = asNamespace("singleCellTK"))
  for (package in appPackages) {
    exported <- getNamespaceExports(package)
    list2env(mget(exported, envir = asNamespace(package), inherits = TRUE),
             envir = env)
  }
  shinyDir <- system.file("shiny", package = "singleCellTK")
  sys.source(file.path(shinyDir, "module_filterTable.R"), envir = env)
  env
}

.testFilterTable <- function(expr) {
  env <- .moduleEnv()
  server <- function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      env$filterTableServer(input, output, session, dataframe = markerTable)
    })
  }
  suppressMessages(shiny::testServer(server, {{ expr }}))
}

test_that("the table filter uses one operator when two are sent", {
  .testFilterTable({
    session$setInputs(seuratFindMarkerSelectFilter = "FDR",
                      option_FDR = c("<", "range"),
                      inputFirst_FDR = 0.05, inputSecond_FDR = 1)
    session$setInputs(seuratFindMarkerFilterRun = 1)
    expect_equal(session$returned$data$Gene, c("a", "c"))
    expect_equal(session$returned$parameters$operators[[3]], "<")
  })
})

test_that("the table filter applies a range", {
  .testFilterTable({
    session$setInputs(seuratFindMarkerSelectFilter = "FDR",
                      option_FDR = "range",
                      inputFirst_FDR = 0.03, inputSecond_FDR = 0.3)
    session$setInputs(seuratFindMarkerFilterRun = 1)
    expect_equal(session$returned$data$Gene, c("b", "c"))
  })
})

test_that("the table filter ignores a column set back to none", {
  .testFilterTable({
    session$setInputs(seuratFindMarkerSelectFilter = "FDR",
                      option_Gene = "none", inputFirst_Gene = "a",
                      option_Log2_FC = "none", inputFirst_Log2_FC = 0,
                      option_FDR = "<", inputFirst_FDR = 0.05)
    session$setInputs(seuratFindMarkerFilterRun = 1)
    expect_equal(session$returned$data$Gene, c("a", "c"))
    expect_equal(unlist(session$returned$parameters$operators),
                 c("NULL", "NULL", "<"))
  })
})

test_that("operator buttons allow one choice and start on none", {
  .testFilterTable({
    for (outputName in c("filterOutput1", "filterOutput2")) {
      html <- as.character(output[[outputName]]$html)
      expect_match(html, 'type="radio"', fixed = TRUE)
      expect_no_match(html, 'type="checkbox"', fixed = TRUE)
      expect_match(html, 'value="none" checked', fixed = TRUE)
      expect_length(gregexpr(" checked=", html, fixed = TRUE)[[1]], 1)
    }
  })
})

# The boxes that the cell filter shows for these values, as HTML
.thresholdBoxes <- function(values) {
  shown <- ""
  env <- .appEnv(list(insertUI = function(selector, ui) {
    shown <<- as.character(ui)
  }))
  suppressWarnings(env$addFilteringThresholdOptions(values))
  shown
}

test_that("the cell filter ignores missing values in the range (#856)", {
  complete <- .thresholdBoxes(c(1, 2.5, 4))
  expect_match(complete, "between 1.00000 and 4.00000")
  expect_no_match(complete, "no value")
  # Also if there are infinite values, such as log10(0)
  someNA <- .thresholdBoxes(c(1, NA, 4, -Inf, NaN))
  expect_match(someNA, "between 1.00000 and 4.00000")
  expect_match(someNA, 'value="1"')
  expect_match(someNA, "2 cells have no value")
  expect_match(.thresholdBoxes(c(1, NA)), "1 cell has no value")
  for (none in list(c(NA_real_, NA), c(NaN, NA))) {
    none <- .thresholdBoxes(none)
    expect_match(none, "no values")
    expect_no_match(none, "input")
  }
})

test_that("a column without values can't be used as a filter (#856)", {
  # The page still has the numbers of an earlier filter
  choices <- function(x, convertToCat = FALSE) {
    shinyEnv$.readColFilterChoices(x, convertToCat, "a", TRUE, 10, FALSE, NULL)
  }
  for (convert in c(TRUE, FALSE)) {
    expect_match(c("", choices(c(NA_real_, NA), convert)$error), "no values",
                 all = FALSE)
  }
  expect_equal(choices(c(1, NA))$criteriaGT, 10)
})

test_that("a heatmap can have annotations with missing values (#856)", {
  drawn <- NULL
  env <- .appEnv(list(
    unit = grid::unit,
    shinyalert = function(..., callbackR) callbackR(TRUE),
    withBusyIndicatorServer = function(buttonId, expr) expr,
    plotSCEHeatmap = function(...) {
      drawn <<- list(...)
      plot(1)
    }
  ))
  mat <- matrix(1:400, 20)
  score <- replace(as.numeric(1:20), 20, NA)
  sce <- SingleCellExperiment(list(logcounts = mat),
                              colData = DataFrame(score = score),
                              rowData = DataFrame(size = rev(score)))
  code <- .serverCode(inputs = "plotHeatmap", objects = "hmTemp")
  suppressWarnings(.testServerCode(code, sce, {
    env$hmTemp$sce <- sce
    env$hmTemp$colDataName <- "score"
    env$hmTemp$rowDataName <- "size"
    session$setInputs(hmcolscoretype = "Continuous", hmcolscoreLow = "white",
                      hmcolscoreHigh = "red", hmrowsizetype = "Continuous",
                      hmrowsizeLow = "white", hmrowsizeHigh = "blue",
                      hmTrim = c(-2, 2), hmCSLow = "blue", hmCSMedium = "white",
                      hmCSHigh = "red", hmAssay = "logcounts", hmScale = TRUE)
    session$setInputs(plotHeatmap = 1)
    if (!session$isClosed()) output$Heatmap
  }, env))
  # The same colors as without the missing value
  expect_type(drawn$cellAnnotationColor$score, "closure")
  values <- c(1, 10, 19)
  expect_equal(drawn$cellAnnotationColor$score(values),
               circlize::colorRamp2(c(1, 19), c("white", "red"))(values))
  expect_equal(drawn$featureAnnotationColor$size(values),
               circlize::colorRamp2(c(1, 19), c("white", "blue"))(values))
})

test_that("the limits of the trim slider ignore missing values (#856)", {
  sce <- SingleCellExperiment(list(logcounts = matrix(c(-3, NA, 1, 4.5), 2)))
  limits <- NULL
  env <- .appEnv(list(sliderInput = function(inputId, label, min, max, ...) {
    limits <<- c(min, max)
    shiny::sliderInput(inputId, label, min, max, ...)
  }))
  .testServerCode(.serverCode(outputs = "hmTrimUI"), sce, {
    session$setInputs(hmAssay = "logcounts", hmScale = FALSE)
    output$hmTrimUI
  }, env)
  expect_equal(limits, c(-3, 5))
})
