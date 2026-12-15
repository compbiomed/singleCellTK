# Filter helpers of the Shiny app. They live in inst/shiny, not in the
# package namespace, so they are sourced into a private environment. The
# injection payloads only set the option "sctkInjected"; if it is set
# afterwards, text sent by a client was run as R code.
context("Testing Shiny app filters")

.sourceShinyFilters <- function() {
  env <- new.env(parent = asNamespace("singleCellTK"))
  # The app attaches dplyr; the filter table module relies on that.
  env$slice_head <- dplyr::slice_head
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
                            values = c("a,c", "NULL", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("a", "c"))
  res <- shinyEnv$.filterDF(markerTable,
                            operators = c("!=", "NULL", "NULL"),
                            cols = colnames(markerTable),
                            values = c("a,c", "NULL", "NULL"),
                            topN = 100)
  expect_equal(res$Gene, c("b", "d"))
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

test_that(".filterDF keeps at most topN rows", {
  res <- shinyEnv$.filterDF(markerTable, topN = 2)
  expect_equal(res, markerTable[1:2, ])
  res <- shinyEnv$.filterDF(markerTable, topN = NULL)
  expect_equal(res, markerTable)
})

data(scExample, package = "singleCellTK")
filterSCE <- sce[, 1:12]
colData(filterSCE)$group <- rep(c("x", "y", "z"), length.out = 12)
colData(filterSCE)$score <- seq_len(12) / 10

test_that("filterSCE does not run code in a cell filter value", {
  withr::local_options(sctkInjected = NULL)
  params <- .filterParams()
  payload <- "x' | {options(sctkInjected = TRUE); TRUE} | 'y"
  .addColFilter(params, name = "group", criteria = payload)
  res <- try(shinyEnv$filterSCE(filterSCE, params, NULL), silent = TRUE)
  expect_null(getOption("sctkInjected"))
  expect_equal(ncol(res), 0)
})

test_that("filterSCE does not run code in a cell filter column name", {
  withr::local_options(sctkInjected = NULL)
  params <- .filterParams()
  payload <- "{options(sctkInjected = TRUE); group}"
  .addColFilter(params, name = payload, criteria = "x")
  expect_error(shinyEnv$filterSCE(filterSCE, params, NULL),
               regexp = "not a column of colData")
  expect_null(getOption("sctkInjected"))
})

test_that("filterSCE applies categorical and numeric cell filters", {
  params <- .filterParams()
  .addColFilter(params, name = "group", criteria = c("x", "z"))
  res <- shinyEnv$filterSCE(filterSCE, params, NULL)
  expect_equal(colnames(res),
               colnames(filterSCE)[filterSCE$group %in% c("x", "z")])
  .addColFilter(params, name = "score", gt = 0.2, lt = 1.05)
  res <- shinyEnv$filterSCE(filterSCE, params, NULL)
  keep <- filterSCE$group %in% c("x", "z") &
    filterSCE$score > 0.2 & filterSCE$score < 1.05
  expect_equal(colnames(res), colnames(filterSCE)[keep])
  params <- .filterParams()
  .addColFilter(params, name = "score", lt = 0.35)
  res <- shinyEnv$filterSCE(filterSCE, params, NULL)
  expect_equal(colnames(res), colnames(filterSCE)[1:3])
})
