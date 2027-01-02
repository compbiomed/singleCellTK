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

test_that("the groups of a DE analysis are kept (#855)", {
  drawn <- 0
  env <- .appEnv(list(selectInput = function(...) {
    drawn <<- drawn + 1
    shiny::selectInput(...)
  }))
  code <- .serverCode(outputs = c("deC1G1UI", "deC1G2UI"),
                      objects = c("deC1Conditions", "deC1GroupInput",
                                  "deC1Drawn"),
                      text = "deC1Conditions(")
  sce <- selectSCE
  sce$number <- c(1, 1, 2, 3)
  .testServerCode(code, sce, {
    # The selected conditions in the two boxes
    shown <- function() {
      session$flushReact()
      lapply(c(output$deC1G1UI$html, output$deC1G2UI$html), function(html) {
        found <- regmatches(html, gregexpr('value="[^"]*" selected', html))
        sub('value="([^"]*)" selected', "\\1", found[[1]])
      })
    }
    session$setInputs(deC1Class = "group")
    expect_equal(shown(), list(character(), character()))
    expect_match(output$deC1G1UI$html, 'value="z"')
    session$setInputs(deC1G1 = "x", deC1G2 = c("y", "z"))
    # An analysis stores its result in the object
    shown()
    drawn <<- 0
    metadata(vals$counts)$diffExp <- list(1)
    vals$counts$cluster <- 1:4
    shown()
    expect_equal(drawn, 0)
    # A condition that was filtered out is dropped
    vals$counts <- vals$counts[, 1:3]
    expect_equal(shown(), list("x", "y"))
    expect_no_match(output$deC1G2UI$html, 'value="z"')
    # Another class has other conditions, also if they have the same names
    vals$counts$copy <- vals$counts$group
    session$setInputs(deC1Class = "copy")
    expect_equal(shown(), list(character(), character()))
    # Numbers
    session$setInputs(deC1Class = "number", deC1G1 = "1", deC1G2 = "2")
    shown()
    vals$counts <- vals$counts[, 1:2]
    expect_equal(shown(), list("1", character()))
    # A class that no longer exists, or isn't known yet
    for (class in list("removed", "", NULL)) {
      session$setInputs(deC1Class = class)
      expect_equal(shown(), list(character(), character()))
    }
  }, env)
  # The app can start without an object
  .testServerCode(code, NULL, {
    session$setInputs(deC1Class = "")
    expect_match(output$deC1G1UI$html, "deC1G1")
    expect_false(session$isClosed())
  }, env)
})

# The selected conditions in the code of a box
.selectedIn <- function(html) {
  found <- regmatches(html, gregexpr('value="[^"]*" selected', html))[[1]]
  sub('value="([^"]*)" selected', "\\1", found)
}

.groupCode <- function(outputs = c("deC1G1UI", "deC1G2UI")) {
  .serverCode(outputs = outputs, text = "deC1Conditions(",
              objects = c("deC1Conditions", "deC1GroupInput", "deC1Drawn"))
}

test_that("groups aren't kept if the cells have other labels (#855)", {
  sce <- selectSCE
  sce$cluster <- c("1", "1", "2", "2")
  drawn <- 0
  env <- .appEnv(list(selectInput = function(...) {
    drawn <<- drawn + 1
    shiny::selectInput(...)
  }))
  .testServerCode(.groupCode(), sce, {
    # What the page shows: the user's choice until the boxes are drawn again
    shown <- function() {
      before <- drawn
      session$flushReact()
      html <- c(output$deC1G1UI$html, output$deC1G2UI$html)
      if (drawn == before) return(list(input$deC1G1, input$deC1G2))
      lapply(html, .selectedIn)
    }
    session$setInputs(deC1Class = "cluster")
    shown()
    session$setInputs(deC1G1 = "1", deC1G2 = "2")
    # Filtering, and undoing it
    vals$counts <- vals$counts[, 2:3]
    expect_equal(shown(), list("1", "2"))
    vals$counts <- sce
    expect_equal(shown(), list("1", "2"))
    # Clustering again under the same name
    vals$counts$cluster <- c("2", "1", "1", "2")
    expect_equal(shown(), list(character(), character()))
    expect_match(output$deC1G1UI$html, 'value="1"')
  }, env)
})

test_that("groups are kept if only an annotation has the cells' names (#855)", {
  sce <- selectSCE
  colnames(sce) <- NULL
  sce$barcode <- c("AA", "AC", "AG", "AT")
  sce$cluster <- c("1", "1", "2", "2")
  .testServerCode(.groupCode(), sce, {
    shown <- function() .selectedIn(output$deC1G1UI$html)
    session$setInputs(deC1Class = "cluster")
    shown()
    session$setInputs(deC1G1 = "1")
    vals$counts <- vals$counts[, 2:4]
    session$flushReact()
    expect_equal(shown(), "1")
    vals$counts$cluster <- c("2", "1", "1")
    session$flushReact()
    expect_equal(shown(), character())
  })
  cellNames <- .appEnv()$.cellNames
  expect_equal(cellNames(selectSCE), LETTERS[1:4])
  expect_equal(cellNames(sce), sce$barcode)
  sce$barcode <- NULL
  expect_null(cellNames(sce))
  # A table of text doesn't have one name for each cell
  sce$table <- matrix(letters[1:8], 4)
  expect_null(cellNames(sce))
  .testServerCode(.groupCode(), sce, {
    session$setInputs(deC1Class = "cluster")
    expect_match(output$deC1G1UI$html, 'value="1"')
  })
})

test_that("groups of a class that changed on another tab are dropped (#855)", {
  sce <- selectSCE
  sce$old <- c("1", "1", "2", "2")
  sce$new <- c("1", "2", "3", "4")
  env <- .appEnv()
  # Shiny doesn't draw the boxes while their tab is hidden
  .testServerCode(.groupCode(NULL), sce, {
    draw <- function() {
      .selectedIn(as.character(shiny::isolate(env$deC1GroupInput("deC1G1"))))
    }
    session$setInputs(deC1Class = "old")
    draw()
    session$setInputs(deC1G1 = "1")
    vals$counts$old <- NULL
    session$setInputs(deC1Class = "new")
    vals$counts <- vals$counts[, 1:3]
    session$flushReact()
    expect_equal(draw(), character())
  }, env)
})

test_that("a class can be a list or table (#855)", {
  sce <- selectSCE
  sce$list <- I(list(1, 2:3, 4, "a"))
  sce$integers <- S4Vectors::SimpleList(1, 2, 3, 4)
  sce$nested <- DataFrame(a = 1:4, b = 2)
  sce$table <- matrix(1:8, 4)
  sce$raw <- as.raw(1:4)
  sce$run <- S4Vectors::Rle(c("b", "b", "a", "a"))
  choices <- function(html) {
    found <- regmatches(html, gregexpr('<option value="[^"]*"', html))[[1]]
    sub('<option value="([^"]*)"', "\\1", found)
  }
  offered <- list(list = character(), integers = character(),
                  nested = character(), table = character(), raw = character(),
                  run = c("a", "b"))
  for (class in names(offered)) {
    .testServerCode(.groupCode(), sce, {
      session$setInputs(deC1Class = class)
      expect_false(session$isClosed())
      if (!session$isClosed()) {
        expect_equal(choices(output$deC1G1UI$html), offered[[class]])
      }
    })
  }
})
