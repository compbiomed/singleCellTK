# The tabs with the QC plots of each tool and sample in the Shiny app
context("Testing the QC plots of the Shiny app")

shinyEnv <- new.env(parent = asNamespace("singleCellTK"))
sys.source(system.file("shiny", "helpers.R", package = "singleCellTK"),
           envir = shinyEnv)

# A page that only records what is added to it. A plot is the text that it
# would show.
.newPage <- function() {
  env <- new.env(parent = shinyEnv)
  page <- new.env()
  page$tabs <- character()
  page$output <- new.env()
  env$renderPlot <- function(expr) expr
  env$renderUI <- function(expr) expr
  env$plotOutput <- function(outputId) paste("plot", outputId)
  env$uiOutput <- function(outputId) outputId
  env$tagList <- function(...) list(...)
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

# Runs one of the app's functions on that page
.onPage <- function(page, name, ...) {
  f <- get(name, envir = shinyEnv)
  environment(f) <- page$env
  f(...)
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
  .onPage(page, "combineQCSubPlots", page$output, "none", algo, samples,
          plots, page$ids, page$statuses)
  .onPage(page, ".recordQCTabs", page$statuses, algo, samples)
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
