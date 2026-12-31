# The tabs with the QC plots of each tool and sample in the Shiny app
context("Testing the QC plots of the Shiny app")

# A page that only records what is added to it. A plot is the text that it
# would show.
.newPage <- function() {
  env <- new.env(parent = asNamespace("singleCellTK"))
  sys.source(system.file("shiny", "helpers.R", package = "singleCellTK"),
             envir = env)
  page <- new.env()
  page$tabs <- character()
  page$output <- new.env()
  env$renderPlot <- function(expr) expr
  env$renderUI <- function(expr) expr
  env$plotOutput <- function(outputId) paste("plot", outputId)
  env$uiOutput <- function(outputId) outputId
  env$tagList <- function(...) list(...)
  env$tags <- shiny::tags
  env$tabPanel <- function(title, content) {
    list(title = title, content = content)
  }
  env$appendTab <- function(inputId, tab, select) {
    page$tabs <- c(page$tabs, stats::setNames(tab$content, tab$title))
  }
  page$env <- env
  page$statuses <- new.env()
  page$ids <- list(cxds = "CXplots", bcds = "BCplots", soupX = "SoupXPlots",
                   scrublet = "Splots", doubletFinder = "DFplots")
  page
}

# What the tab with this label shows
.shownInTab <- function(page, label) {
  plots <- unlist(page$output[[page$tabs[[label]]]])
  ids <- sub("^plot ", "", plots)
  unname(vapply(ids, function(id) page$output[[id]], character(1)))
}

.plotsOf <- function(samples) {
  samples <- as.character(samples)
  list(Sample = lapply(stats::setNames(nm = samples), function(s) {
    list(scatter = paste("scatter of", s), density = paste("density of", s))
  }))
}

.addPlots <- function(page, algo, samples, plots = .plotsOf(samples)) {
  page$env$combineQCSubPlots(page$output, "none", algo, samples, plots,
                             page$ids, page$statuses)
  page$env$.recordQCTabs(page$statuses, algo, samples)
}

test_that("every tab shows the plots of its own sample", {
  # None of these are in sorted order
  labels <- list(factor(c("S2", "S3", "S1")), c(3, 1, 2), c(101, 7),
                 c("S2", "S3", "S1"), factor(c("Patient 2", "Patient 1")),
                 c("self", "other"))
  for (samples in labels) {
    page <- .newPage()
    .addPlots(page, "cxds", samples)
    text <- as.character(samples)
    expect_equal(names(page$tabs), text)
    for (s in text) {
      expect_equal(.shownInTab(page, s),
                   paste(c("scatter of", "density of"), s))
    }
    # Another run doesn't add the tabs again
    .addPlots(page, "cxds", samples)
    expect_equal(names(page$tabs), text)
  }
})

test_that("tabs aren't added again after using another sample variable", {
  page <- .newPage()
  .addPlots(page, "cxds", c("S1", "S2"))
  .addPlots(page, "cxds", c("batch1", "batch2"))
  .addPlots(page, "cxds", c("S1", "S2"))
  expect_equal(names(page$tabs), c("S1", "S2", "batch1", "batch2"))
})

test_that("the labels match those of the plot functions", {
  data(scExample, package = "singleCellTK")
  cells <- sce[, 1:30]
  cells$batch <- factor(rep(c("B", "C", "A"), each = 10))
  cells$decontX_contamination <- rep(c(0.2, 0.3, 0.1), each = 10)
  cells$decontX_clusters <- factor(rep(1, 30))
  reducedDim(cells, "UMAP") <- matrix(rnorm(60), 30, 2)
  plots <- plotDecontXResults(cells, sample = cells$batch,
                              reducedDimName = "UMAP", combinePlot = "none")
  expect_equal(names(plots$Sample), c("B", "C", "A"))
})

# Runs arrangeQCPlots() with plot functions that give `results[[tool]]`, or
# stop if that is a text. Returns the tools that failed and the pop-ups.
.arrange <- function(page, results, samples) {
  functions <- c(cxds = "plotCxdsResults", bcds = "plotBcdsResults",
                 soupX = "plotSoupXResults", scrublet = "plotScrubletResults",
                 doubletFinder = "plotDoubletFinderResults")
  for (algo in names(results)) {
    local({
      result <- results[[algo]]
      page$env[[functions[[algo]]]] <- function(...) {
        if (is.character(result)) stop(result)
        result
      }
    })
  }
  popups <- character()
  page$env$shinyalert <- function(title, text, ...) popups <<- c(popups, text)
  failed <- suppressMessages(page$env$arrangeQCPlots(
    NULL, NULL, page$output, as.list(names(results)), samples, page$ids,
    page$statuses, "UMAP"
  ))
  page$env$.recordQCTabs(page$statuses, names(results), unique(samples),
                         failed)
  list(failed = failed, popups = popups)
}

test_that("a tool that can't be plotted doesn't stop the others", {
  page <- .newPage()
  samples <- c("S1", "S1", "S2")
  good <- .plotsOf(c("S1", "S2"))
  expect_no_error(
    res <- .arrange(page, list(cxds = good, bcds = "no scores", soupX = good),
                    samples)
  )
  expect_equal(res$failed, "bcds")
  # One pop-up, which names the tool
  expect_length(res$popups, 1)
  expect_match(res$popups, "bcds.*no scores")
  tabs <- c("cxdsS1Tab", "cxdsS2Tab", "soupXS1Tab", "soupXS2Tab")
  expect_equal(unname(page$tabs), tabs)
  # Running all again only adds the tabs of the tool that failed
  .arrange(page, list(cxds = good, bcds = good, soupX = good), samples)
  expect_equal(unname(page$tabs), c(tabs, "bcdsS1Tab", "bcdsS2Tab"))
})

test_that("tabs are added once when a tool fails in between", {
  samples <- c("S1", "S2")
  good <- .plotsOf(samples)
  # fails first
  page <- .newPage()
  for (result in list("no scores", good, "no scores", good)) {
    res <- .arrange(page, list(bcds = result), samples)
    expect_equal(res$failed, if (is.character(result)) "bcds" else character())
  }
  expect_equal(names(page$tabs), samples)
  expect_equal(.shownInTab(page, "S2"), c("scatter of S2", "density of S2"))
})

test_that("scrublet and doubletFinder are plotted together", {
  page <- .newPage()
  good <- .plotsOf(c("S1", "S2"))
  .arrange(page, list(scrublet = good, doubletFinder = good), c("S1", "S2"))
  expect_equal(unname(page$tabs),
               c("scrubletS1Tab", "scrubletS2Tab", "doubletFinderS1Tab",
                 "doubletFinderS2Tab"))
})

test_that("the tab of a sample without plots has a note", {
  page <- .newPage()
  samples <- c("S1", "S2", "S3")
  res <- .arrange(page, list(soupX = .plotsOf(c("S1", "S3"))), samples)
  expect_length(res$popups, 0)
  expect_equal(names(page$tabs), samples)
  expect_match(as.character(page$output[["soupXS2Tab"]]),
               "no results to plot for this sample")
  expect_equal(.shownInTab(page, "S3"), c("scatter of S3", "density of S3"))
  # until it has plots
  .arrange(page, list(soupX = .plotsOf(samples)), samples)
  expect_equal(.shownInTab(page, "S2"), c("scatter of S2", "density of S2"))
  expect_equal(names(page$tabs), samples)
})

test_that("a failed SoupX run doesn't show the plots of an earlier run", {
  page <- .newPage()
  set.seed(1)
  group <- rep(1:3, length.out = 90)
  means <- matrix(1, 300, 90)
  means[1:120, ] <- 0.02
  for (k in 1:3) means[((k - 1) * 40 + 1):(k * 40), group == k] <- 15
  counts <- matrix(stats::rpois(length(means), means), nrow(means),
                   dimnames = list(paste0("g", 1:300), paste0("c", 1:90)))
  sce <- SingleCellExperiment(list(counts = methods::as(counts, "dgCMatrix")))
  run <- function(inSCE, params) {
    suppressWarnings(suppressMessages(
      runCellQC(page$env$.dropSoupXRun(inSCE, list("soupX")),
                algorithms = "soupX",
                paramsList = list(soupX = c(list(cluster = group), params)))
    ))
  }
  first <- run(sce, list())
  expect_named(getSoupX(first), "all_cells")
  # No gene is specific enough for this limit, so SoupX fails
  second <- run(first, list(tfidfMin = 100))
  expect_error(plotSoupXResults(second), "SoupX")
  # Other tools leave the results of SoupX alone
  expect_identical(page$env$.dropSoupXRun(first, list("cxds")), first)
})
