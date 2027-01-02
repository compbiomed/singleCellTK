# What the user selected in the lists of the Shiny app is kept after a run
context("Testing the selections in the Shiny app")

test_that("the part of a selection that still exists is kept (#615)", {
  keep <- .appEnv()$.keepSelected
  expect_equal(keep("b", c("a", "b")), "b")
  expect_equal(keep(c("c", "b", "x"), c("a", "b", "c")), c("c", "b"))
  # Clusters are numbers, but the page sends text
  expect_equal(keep("2", 1:3), "2")
  # Shiny chooses if nothing is left, or the default is used
  for (gone in list("x", "", NULL, character())) {
    expect_null(keep(gone, c("a", "b")))
    expect_equal(keep(gone, c("a", "b"), "a"), "a")
  }
  expect_null(keep("a", NULL))
})

selectSCE <- SingleCellExperiment(
  list(counts = matrix(1, 3, 4, dimnames = list(letters[1:3], LETTERS[1:4]))),
  colData = DataFrame(barcode = 1:4, sample = "s",
                      group = c("x", "x", "y", "z")),
  rowData = DataFrame(id = 1:3, type = "t", symbol = c("d", "e", "f")),
  reducedDims = list(PCA = matrix(1, 4, 2), UMAP = matrix(1, 4, 2)),
  metadata = list(pathwayAnalysisResultNames = c("VAM_a_CDF", "VAM_b_CDF"))
)

# Runs one of the functions that update many lists, after the last choice was
# selected in each list, and returns the new selections. With `change`, the
# object changes in between.
.selectLastOfEach <- function(name, change = identity) {
  calls <- .recordCalls(c("updateSelectInput", "updateSelectizeInput"))
  code <- .serverCode(objects = c("updateChoices", "hmTemp", name))
  env <- .appEnv(calls$functions)
  result <- new.env()
  lastChoices <- function() {
    args <- lapply(calls$all, `[[`, "args")
    ids <- vapply(args, function(x) x[[2]], character(1))
    stats::setNames(lapply(args, function(x) utils::tail(x$choices, 1)), ids)
  }
  .testServerCode(code, selectSCE, {
    shiny::isolate(env[[name]]())
    result$last <- lastChoices()
    do.call(session$setInputs, result$last)
    calls$clear()
    vals$counts <- change(vals$counts)
    shiny::isolate(env[[name]]())
  }, env)
  result$now <- lapply(stats::setNames(nm = names(result$last)), .lastUpdate,
                       calls = calls)
  result
}

test_that("all lists of annotations keep their selection (#615)", {
  lists <- c(updateColDataNames = 32, updateFeatureAnnots = 20,
             updateReddimInputs = 16)
  for (name in names(lists)) {
    res <- .selectLastOfEach(name)
    expect_length(res$last, lists[[name]])
    expect_equal(res$now, res$last)
  }
})

test_that("a selection that no longer exists is dropped (#615)", {
  res <- .selectLastOfEach("updateColDataNames", function(sce) {
    sce$group <- NULL
    sce
  })
  expect_equal(unlist(res$now), c(deHMSplitCol = "condition"))
  res <- .selectLastOfEach("updateFeatureAnnots", function(sce) {
    rowData(sce)$symbol <- NULL
    sce
  })
  expect_equal(unlist(res$now), c(deHMSplitRow = "regulation"))
})

test_that("labels are compared by name (#615)", {
  same <- .appEnv()$.sameLabels
  old <- c(a = "1", b = "1", c = "2")
  expect_true(same(old, old))
  # After filtering, in another order, and with new cells
  expect_true(same(old, old[c("c", "a")]))
  expect_true(same(old, c(old, d = "3")))
  expect_false(same(old, c(a = "2", b = "2", c = "1")))
  expect_false(same(old, c(d = "1", e = "2")))
  expect_false(same(NULL, old))
  expect_false(same(old, NULL))
  # Without unique names, only the same labels are safe
  for (names in list(NULL, c("a", "a", "b"))) {
    other <- stats::setNames(old, names)
    expect_true(same(other, other))
    expect_false(same(other, other[1:2]))
  }
})

test_that("feature names keep their selection after a filter (#615)", {
  res <- .selectLastOfEach("updateFeatureAnnots", function(sce) sce[2:3, ])
  expect_equal(res$now, res$last)
  expect_equal(unname(res$now$importFeatureDispOpt), "symbol")
})

test_that("the tables to select cells show the selected columns (#615)", {
  code <- .serverCode(outputs = c("deC2G1Table", "deC2G2Table"))
  # The numbers of the hidden columns; 0 has the cell names
  hidden <- function(table) {
    sent <- regmatches(table, regexpr('"visible":false,"targets":[][0-9,]+',
                                      table))
    if (length(sent) == 0) return(NULL)
    as.numeric(regmatches(sent, gregexpr("[0-9]+", sent))[[1]])
  }
  .testServerCode(code, selectSCE, {
    expect_null(hidden(output$deC2G1Table))
    session$setInputs(deC2G1Col = c("group", "barcode"), deC2G2Col = "sample")
    vals$counts <- vals$counts[, 1:3]
    session$flushReact()
    expect_equal(hidden(output$deC2G1Table), 2)
    expect_equal(hidden(output$deC2G2Table), c(1, 3))
    # All columns are shown if none of the selected ones is left
    vals$counts$sample <- NULL
    session$flushReact()
    expect_null(hidden(output$deC2G2Table))
  }, .appEnv())
})

test_that("the group and genes of the bubble plot are kept (#615)", {
  calls <- .recordCalls("updateSelectizeInput")
  code <- .serverCode(outputs = "bpClusterUI", objects = "bpNames",
                      text = "bpFeatures")
  expect_length(code, 3)
  sce <- selectSCE
  metadata(sce)$featureDisplay <- "symbol"
  .testServerCode(code, sce, {
    session$setInputs(bpCluster = "group")
    session$setInputs(bpFeatures = c("d", "f"))
    vals$counts$new <- 1
    session$flushReact()
    expect_match(output$bpClusterUI$html, 'value="group" selected')
    expect_equal(.lastUpdate(calls, "bpFeatures"), c("d", "f"))
    vals$counts <- vals$counts[1:2, ]
    session$flushReact()
    expect_equal(.lastUpdate(calls, "bpFeatures"), "d")
    # Another column of names, or other names, are other genes
    session$setInputs(bpFeatures = "d")
    rowData(vals$counts)$alias <- c("x", "d")
    metadata(vals$counts)$featureDisplay <- "alias"
    session$flushReact()
    expect_null(.lastUpdate(calls, "bpFeatures"))
    session$setInputs(bpFeatures = "d")
    rowData(vals$counts)$alias <- c("d", "x")
    session$flushReact()
    expect_null(.lastUpdate(calls, "bpFeatures"))
    # A list or a table has no names to choose from
    calls$clear()
    rowData(vals$counts)$alias <- DataFrame(a = 1:2, b = 1, c = 1)
    session$flushReact()
    expect_false(session$isClosed())
    expect_length(calls$all, 0)
  }, .appEnv(calls$functions))
})

test_that("number boxes are only drawn again for other genes (#615)", {
  outputs <- c("Srt3IntNAnchUI", "zinbwaveNHvgUI", "zinbwaveEpsUI")
  drawn <- character()
  env <- .appEnv(list(numericInput = function(inputId, label, value, ...) {
    drawn <<- c(drawn, paste(inputId, value))
    shiny::numericInput(inputId, label, value, ...)
  }))
  code <- .serverCode(outputs = outputs, objects = "nFeatures",
                      text = "nFeatures(")
  .testServerCode(code, selectSCE, {
    draw <- function() {
      drawn <<- character()
      session$flushReact()
      for (id in outputs) output[[id]]
      drawn
    }
    draw()
    vals$counts$new <- 1
    expect_equal(draw(), character())
    vals$counts <- vals$counts[1:2, ]
    expect_true(all(c("Srt3IntNAnch 2", "zinbwaveNHVG 2", "zinbwaveEps 2")
                    %in% draw()))
  }, env)
})
