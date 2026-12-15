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
  res <- try(shinyEnv$filterSCE(cellsSCE, params, NULL), silent = TRUE)
  expect_null(getOption("sctkInjected"))
  expect_equal(ncol(res), 0)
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

test_that("filterSCE keeps cells with NA in a filtered column", {
  naSCE <- cellsSCE
  naSCE$group[2] <- NA
  naSCE$score[1] <- NA
  params <- .filterParams()
  .addColFilter(params, name = "group", criteria = "x")
  res <- shinyEnv$filterSCE(naSCE, params, NULL)
  expect_equal(colnames(res), colnames(naSCE)[c(1, 2, 4, 7, 10)])
  params <- .filterParams()
  .addColFilter(params, name = "score", gt = 0.35)
  res <- shinyEnv$filterSCE(naSCE, params, NULL)
  expect_equal(colnames(res), colnames(naSCE)[c(1, 4:12)])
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
