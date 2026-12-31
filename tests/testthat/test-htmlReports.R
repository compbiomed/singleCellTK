# Tests of the HTML reports. Most of them knit a copy of the template without
# the kableExtra styling calls, so they also run where that suggested package is
# missing. The test that makes the HTML file needs it, and pandoc.

templatePath <- function(name) {
  system.file("rmarkdown", "qc", name, package = "singleCellTK")
}

# A quick stand-in for runQuickUMAP(), which takes most of the knitting time
fakeUMAP <- function(inSCE, reducedDimName, ...) {
  coords <- cbind(sin(seq_len(ncol(inSCE))), cos(seq_len(ncol(inSCE))))
  dimnames(coords) <- list(colnames(inSCE), c("UMAP_1", "UMAP_2"))
  SingleCellExperiment::reducedDim(inSCE, reducedDimName) <- coords
  inSCE
}

# Knit a template the way rmarkdown::render() does, up to the markdown. With
# `cacheChunk`, knit twice, the second time with that chunk from the cache.
# Returns the markdown lines and the environment the chunks ran in.
knitTemplate <- function(name, ..., cacheChunk = NULL) {
  lines <- readLines(templatePath(name), warn = FALSE)
  lines <- gsub("kableExtra::[a-z_]+\\([^()]*\\)", "identity()", lines)
  times <- 1
  if (!is.null(cacheChunk)) {
    isChunk <- grepl(cacheChunk, lines, fixed = TRUE)
    lines[isChunk] <- sub("}$", ", cache=TRUE}", lines[isChunk])
    times <- 2
  }
  withr::local_dir(withr::local_tempdir())
  oldOptions <- knitr::opts_chunk$get()
  on.exit(knitr::opts_chunk$restore(oldOptions), add = TRUE)
  knitr::opts_chunk$set(error = FALSE, dpi = 30)
  writeLines(lines, "template.Rmd")
  for (i in seq_len(times)) {
    env <- new.env(parent = asNamespace("singleCellTK"))
    env$params <- list(...)
    env$runQuickUMAP <- fakeUMAP
    suppressWarnings(suppressMessages(
      knitr::knit("template.Rmd", "template.md", envir = env, quiet = TRUE)
    ))
  }
  list(text = readLines("template.md"), env = env)
}

# The lines from a heading to the next one of the same or a higher level
reportSection <- function(text, heading) {
  text <- as.character(text)
  level <- function(x) nchar(sub("^(#+) .*", "\\1", x))
  isHeading <- grepl("^#+ [^{]", text)
  start <- which(isHeading & startsWith(text, heading))[1]
  if (is.na(start)) {
    return(character())
  }
  isEnd <- isHeading & level(text) <= level(heading)
  end <- min(which(isEnd & seq_along(text) > start), length(text) + 1)
  text[seq(start, end - 1)]
}
nImages <- function(text) sum(grepl("!\\[|<img ", text))
hasText <- function(text, words) {
  vapply(words, function(x) any(grepl(x, text, fixed = TRUE)), logical(1),
         USE.NAMES = FALSE)
}
# Whether each parameter has a row in one of the tables
hasParameter <- function(text, names) {
  hasText(grep("<td", text, value = TRUE), paste0(" ", names, " <"))
}
quietly <- function(expr) suppressWarnings(suppressMessages(expr))

data(scExample, package = "singleCellTK")
cells <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")[, seq_len(90)]
cells$sample <- NULL
sampleLabels <- rep(c("B", "A", "B"), length.out = ncol(cells))
twoSamples <- quietly(runCellQC(cells, algorithms = c("QCMetrics", "cxds"),
                                sample = sampleLabels))
allTools <- quietly(runCellQC(
  cells, algorithms = c("QCMetrics", "scDblFinder", "cxds", "bcds",
                        "cxds_bcds_hybrid", "decontX")
))

test_that("the cell QC report uses the sample column it is given", {
  inSCE <- twoSamples
  inSCE$Sample <- factor(sampleLabels)
  res <- NULL
  expect_no_error(res <- knitTemplate("CellQC.Rmd", object = inSCE,
                                      sample = "Sample"))
  expect_equal(nImages(reportSection(res$text, "### A ")), 4)
  expect_equal(nImages(reportSection(res$text, "### B ")), 4)
  expect_equal(as.character(res$env$sampleUMAP$data$color), sampleLabels)

  # A column called "sample" must not be used instead
  inSCE$Sample <- sampleLabels
  inSCE$sample <- "other"
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "Sample")
  expect_equal(as.character(res$env$sampleUMAP$data$color), sampleLabels)
})

test_that("the cell QC report treats data without samples as one sample", {
  res <- NULL
  expect_no_error(res <- knitTemplate("CellQC.Rmd", object = allTools,
                                      sample = "sample"))
  cxds <- reportSection(res$text, "## Cxds")
  expect_equal(nImages(reportSection(cxds, "### sample ")), 4)
})

test_that("the cell QC report lists the parameters each tool used", {
  inSCE <- allTools
  inSCE$sample <- "S1"
  inSCE$scrublet_score <- seq(0, 1, length.out = ncol(inSCE))
  inSCE$scrublet_call <- inSCE$scrublet_score > 0.8
  inSCE$doubletFinder_doublet_score_resolution_1.5 <- inSCE$scrublet_score
  inSCE$doubletFinder_doublet_label_resolution_1.5 <-
    ifelse(inSCE$scrublet_call, "Doublet", "Singlet")
  metadata(inSCE)$sctk$runScrublet$all_cells <- list(simDoubletRatio = 2)
  metadata(inSCE)$sctk$runDoubletFinder$all_cells <- list(seuratNfeatures = 99)
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")

  sections <- c(runPerCellQC = "## Parameters", runScDblFinder = "## ScDbl",
                runCxds = "## Cxds", runBcds = "## Bcds",
                runCxdsBcdsHybrid = "## ScdsHybrid", runDecontX = "## DecontX",
                runScrublet = "## Scrublet",
                runDoubletFinder = "## DoubletFinder")
  ignored <- c("geneSetCollection", "sample", "batch", "batchBackground",
               "bgBatch")
  for (tool in names(sections)) {
    used <- names(metadata(inSCE)$sctk[[tool]]$all_cells)
    section <- reportSection(res$text, sections[[tool]])
    expect_gt(length(used), 0)
    expect_true(all(hasParameter(section, setdiff(used, ignored))), info = tool)
  }
})

test_that("the cell QC report works when knitr caches its functions", {
  inSCE <- allTools
  inSCE$sample <- "S1"
  res <- NULL
  expect_no_error(res <- knitTemplate("CellQC.Rmd", object = inSCE,
                                      sample = "sample",
                                      cacheChunk = "CellQC-lib"))
  decontX <- reportSection(res$text, "## DecontX")
  expect_true(hasParameter(decontX, "maxIter"))
})

test_that("the cell QC report uses the parameters of the right sample", {
  inSCE <- twoSamples
  inSCE$sample <- sampleLabels
  metadata(inSCE)$sctk$runCxds$A$ntop <- 1111
  metadata(inSCE)$sctk$runCxds$B$ntop <- 2222
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  cxds <- reportSection(res$text, "## Cxds")
  expect_identical(hasText(reportSection(cxds, "### A "), c("1111", "2222")),
                   c(TRUE, FALSE))
  expect_identical(hasText(reportSection(cxds, "### B "), c("1111", "2222")),
                   c(FALSE, TRUE))
})

test_that("the cell QC report finds one run stored under another name", {
  inSCE <- cells
  inSCE$run <- "S1"
  inSCE <- quietly(runCellQC(inSCE, algorithms = c("cxds", "decontX"),
                             sample = "run"))
  inSCE$sample <- "pbmc"
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  expect_true(hasParameter(reportSection(res$text, "## DecontX"), "maxIter"))
  expect_true(hasParameter(reportSection(res$text, "## Cxds"), "ntop"))

  # With several samples, it isn't known which one the run is of
  inSCE$sample <- sampleLabels
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  section <- reportSection(res$text, "## DecontX")
  expect_false(hasParameter(section, "maxIter"))
  expect_true(hasText(section, "No parameters are stored for this sample"))
})

test_that("the cell QC report summarizes parameters with a value per cell", {
  clusters <- factor(rep(seq_len(3), length.out = ncol(cells)))
  inSCE <- quietly(runDecontX(cells, z = clusters))
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  section <- reportSection(res$text, "## DecontX")
  expect_true(hasParameter(section, "maxIter"))
  expect_true(hasText(section, "vector of 90 values"))
  # The name and the value of each parameter
  row <- grep("maxIter <", section, fixed = TRUE)
  cellsInRow <- which(grepl("</tr>", section) & seq_along(section) > row)[1]
  expect_equal(sum(grepl("<td", section[seq(row, cellsInRow)])), 2)

  local_mocked_bindings(plotSoupXResults = function(...) list("plot"))
  params <- list(cluster = clusters, tfidfMin = 1, contaminationRange = 1:2)
  metadata(inSCE)$sctk$runSoupX$S1 <- list(param = params)
  report <- .getSoupXReport(inSCE, rep("S1", ncol(inSCE)))
  params$cluster <- "vector of 90 values"
  expect_equal(report$S1$param, params)
})

test_that("reportCellQC() checks the sample column", {
  inSCE <- twoSamples
  inSCE$sample <- "S1"
  expect_error(reportCellQC(inSCE, sample = "nope"), "no column 'nope'")
  expect_error(reportCellQC(inSCE, sample = c("A", "B")), "'sample' must be")
  inSCE$sample[3] <- NA
  expect_error(reportCellQC(inSCE), "missing values")
})

# Two samples of 60 cells with three groups, each with its own marker genes
set.seed(1)
soupGroups <- rep(rep(seq_len(3), each = 20), 2)
soupCounts <- matrix(rpois(200 * 120, 1), nrow = 200,
                     dimnames = list(paste0("g", seq_len(200)),
                                     paste0("c", seq_len(120))))
for (g in seq_len(3)) {
  markers <- seq((g - 1) * 30 + 1, g * 30)
  soupCounts[markers, ] <- rbinom(30 * 120, 1, 0.02)
  soupCounts[markers, soupGroups == g] <- rpois(30 * 40, 15)
}
dropCounts <- matrix(rpois(200 * 120, 0.1), nrow = 200,
                     dimnames = list(rownames(soupCounts),
                                     paste0("d", seq_len(120))))
sparseSCE <- function(counts) {
  counts <- methods::as(counts, "CsparseMatrix")
  SingleCellExperiment::SingleCellExperiment(list(counts = counts))
}
soupCells <- sparseSCE(soupCounts)
soupCells$sample <- rep(c("S1", "S2"), each = 60)
soupCells$group <- as.character(soupGroups)
soupS1 <- soupCells[, soupCells$sample == "S1"]

test_that("the cell QC report finds SoupX results run without samples", {
  inSCE <- quietly(runSoupX(soupS1, cluster = "group"))
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  section <- reportSection(res$text, "## SoupX")
  expect_false(hasText(section, "did not complete"))
  expect_equal(nImages(reportSection(section, "### S1 ")), 6)

  # One run for the cells of two samples together
  inSCE <- quietly(runSoupX(soupCells, cluster = "group"))
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  section <- reportSection(res$text, "## SoupX")
  expect_equal(nImages(reportSection(section, "### All samples ")), 6)
})

test_that("the cell QC report shows SoupX with background for one sample", {
  inSCE <- quietly(runSoupX(soupS1, sample = "sample", cluster = "group",
                            background = sparseSCE(dropCounts)))
  res <- NULL
  expect_no_error(res <- knitTemplate("CellQC.Rmd", object = inSCE,
                                      sample = "sample"))
  section <- reportSection(res$text, "## SoupX with raw/droplet matrix")
  expect_equal(nImages(reportSection(section, "### S1 ")), 6)
  expect_true(hasParameter(section, "tfidfMin"))
})

test_that("the cell QC report says which samples have no SoupX result", {
  inSCE <- quietly(runSoupX(soupCells, sample = "sample", cluster = "group"))
  metadata(inSCE)$sctk$runSoupX$S2 <- NULL
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  section <- reportSection(res$text, "## SoupX")
  expect_equal(nImages(reportSection(section, "### S1 ")), 6)
  second <- reportSection(section, "### S2 ")
  expect_equal(nImages(second), 0)
  expect_true(hasText(second, "no SoupX result"))
  expect_true(hasText(second, "It was skipped, or"))

  # An empty entry is no result either
  metadata(inSCE)$sctk$runSoupX["S2"] <- list(NULL)
  report <- .getSoupXReport(inSCE, inSCE$sample)
  expect_length(report$S1$plots, 6)
  expect_match(report$S2$note, "no SoupX result")

  # SoupX ran, but has a result for none of the samples
  metadata(inSCE)$sctk$runSoupX <- NULL
  res <- knitTemplate("CellQC.Rmd", object = inSCE, sample = "sample")
  section <- reportSection(res$text, "## SoupX")
  expect_true(hasText(reportSection(section, "### S1 "), "no SoupX result"))
  expect_true(hasText(reportSection(section, "### S2 "), "no SoupX result"))
})

test_that("reportCellQC() writes an HTML report", {
  skip_if_not_installed("kableExtra")
  skip_if_not(rmarkdown::pandoc_available("1.14"), "pandoc is not available")
  inSCE <- twoSamples
  inSCE$Sample <- sampleLabels
  dir <- withr::local_tempdir()
  utils::capture.output(quietly(
    reportCellQC(inSCE, sample = "Sample", output_file = "cells.html",
                 output_dir = dir)
  ))
  expect_true(file.exists(file.path(dir, "cells.html")))
})

# Counts of real droplets, in two samples
drops <- sce
drops$sample <- NULL
dropLabels <- rep(c("B", "A", "B"), length.out = ncol(drops))
set.seed(1)
dropsBySample <- quietly(runDropletQC(drops, sample = dropLabels))
dropsOneRun <- quietly(runDropletQC(drops))
storedRanks <- function(inSCE, run) {
  runs <- metadata(inSCE)$sctk$runBarcodeRankDrops
  runs[[run]]$metaOutput$dropletUtils_barcodeRank_total
}

test_that("the droplet QC report uses the sample column it is given", {
  inSCE <- dropsBySample
  inSCE$Sample <- factor(dropLabels)
  res <- knitTemplate("DropletQC.Rmd", object = inSCE, sample = "Sample")
  ranks <- reportSection(res$text, "## BarcodeRanks")
  emptyDrops <- reportSection(res$text, "## EmptyDrops")
  for (label in c("### A ", "### B ")) {
    expect_equal(nImages(reportSection(emptyDrops, label)), 1)
    expect_equal(nImages(reportSection(ranks, label)), 1)
    expect_true(hasParameter(reportSection(emptyDrops, label), "niters"))
    expect_true(hasParameter(reportSection(ranks, label), "lower"))
  }
  shown <- lapply(res$env$plotsBarcodeRank, function(x) x$data$umi)
  expect_equal(shown, list(storedRanks(inSCE, "B"), storedRanks(inSCE, "A")))

  # The summary table of the last sample, A
  isCell <- which(inSCE$dropletUtils_emptyDrops_fdr < 0.01 & dropLabels == "A")
  expect_equal(res$env$SummaryTable$EmptyDrops[["Number of cells"]],
               length(isCell))
  expect_equal(res$env$SummaryTable$EmptyDrops[["Median UMI"]],
               median(inSCE$sum[isCell]))
})

test_that("the droplet QC report shows one run for all droplets", {
  # No sample column: one sample
  res <- knitTemplate("DropletQC.Rmd", object = dropsOneRun, sample = "sample")
  ranks <- reportSection(res$text, "## BarcodeRanks")
  emptyDrops <- reportSection(res$text, "## EmptyDrops")
  expect_equal(nImages(reportSection(emptyDrops, "### sample ")), 1)
  expect_equal(nImages(reportSection(ranks, "### sample ")), 1)

  # Two samples whose droplets were ranked together
  inSCE <- dropsOneRun
  inSCE$sample <- dropLabels
  res <- knitTemplate("DropletQC.Rmd", object = inSCE, sample = "sample")
  ranks <- reportSection(res$text, "## BarcodeRanks")
  expect_equal(nImages(reportSection(ranks, "### All samples ")), 1)
  expect_equal(res$env$plotsBarcodeRank[[1]]$data$umi,
               storedRanks(inSCE, "all_cells"))
})

test_that("the droplet QC report finds one run stored under another name", {
  inSCE <- quietly(runDropletQC(drops, sample = rep("S1", ncol(drops))))
  inSCE$sample <- "pbmc"
  res <- knitTemplate("DropletQC.Rmd", object = inSCE, sample = "sample")
  expect_true(hasParameter(reportSection(res$text, "## EmptyDrops"), "niters"))
  expect_true(hasParameter(reportSection(res$text, "## BarcodeRanks"), "lower"))
})

test_that("the droplet QC report says which samples have no barcode ranks", {
  inSCE <- dropsBySample
  inSCE$sample <- dropLabels
  # Without an entry for the sample, and with an empty one
  for (entry in list(list(), list(B = NULL))) {
    runs <- metadata(dropsBySample)$sctk$runBarcodeRankDrops
    metadata(inSCE)$sctk$runBarcodeRankDrops <- c(runs["A"], entry)
    res <- NULL
    expect_no_error(res <- knitTemplate("DropletQC.Rmd", object = inSCE,
                                        sample = "sample"))
    ranks <- reportSection(res$text, "## BarcodeRanks")
    expect_equal(nImages(reportSection(ranks, "### A ")), 1)
    expect_true(hasText(reportSection(ranks, "### B "),
                        "no barcode rank result"))
  }
})

test_that("the droplet QC report works without runPerCellQC()", {
  inSCE <- quietly(runDropletQC(drops, algorithms = "emptyDrops"))
  inSCE$sample <- "S1"
  res <- NULL
  expect_no_error(res <- knitTemplate("DropletQC.Rmd", object = inSCE,
                                      sample = "sample"))
  isCell <- which(inSCE$dropletUtils_emptyDrops_fdr < 0.01)
  expect_equal(res$env$SummaryTable$EmptyDrops[["Median UMI"]],
               median(colSums(assay(inSCE, "counts"))[isCell]))
})

test_that("reportDropletQC() checks the sample column", {
  expect_error(reportDropletQC(dropsOneRun, sample = "nope"),
               "no column 'nope'")
})

test_that("the report of each QC tool has its plots and parameters", {
  inSCE <- fakeUMAP(allTools, "UMAP")
  score <- seq(0, 1, length.out = ncol(inSCE))
  inSCE$scrublet_score <- score
  inSCE$scrublet_call <- score > 0.8
  metadata(inSCE)$sctk$runScrublet$all_cells <- list(simDoubletRatio = 2)
  for (resolution in c("0.8", "1.5")) {
    column <- paste0("doubletFinder_doublet_", c("score", "label"),
                     "_resolution_", resolution)
    inSCE[[column[1]]] <- score
    inSCE[[column[2]]] <- ifelse(score > 0.8, "Doublet", "Singlet")
  }
  metadata(inSCE)$sctk$runDoubletFinder$all_cells <- list(seuratNfeatures = 99)

  # The number of plots, and a parameter that is not in the template's text
  plots <- c(QCMetrics = 5, Cxds = 3, Bcds = 4, CxdsBcdsHybrid = 3,
             ScDblFinder = 3, DecontX = 4, Scrublet = 4, DoubletFinder = 8)
  parameters <- c(QCMetrics = "percent_top", Cxds = "ntop", Bcds = "nmax",
                  CxdsBcdsHybrid = "nTop", ScDblFinder = "nNeighbors",
                  DecontX = "maxIter", Scrublet = "simDoubletRatio",
                  DoubletFinder = "seuratNfeatures")
  for (tool in names(plots)) {
    res <- NULL
    expect_no_error(res <- knitTemplate(paste0(tool, ".Rmd"), object = inSCE))
    expect_equal(nImages(res$text), plots[[tool]], info = tool)
    expect_true(hasText(res$text, paste0("$", parameters[[tool]])),
                info = tool)
  }

  for (tool in c("EmptyDrops", "BarcodeRankDrops")) {
    res <- NULL
    expect_no_error(res <- knitTemplate(paste0(tool, ".Rmd"),
                                        object = dropsOneRun))
    expect_equal(nImages(res$text), 1, info = tool)
    expect_true(hasText(res$text, "$lower"), info = tool)
  }
})

test_that("the QC metrics report shows mitochondrial plots if there are any", {
  isMito <- grepl("^mito_", names(colData(allTools)))
  expect_true(any(isMito))
  res <- knitTemplate("QCMetrics.Rmd", object = allTools)
  expect_equal(sum(grepl("^## Subsets mito", res$text)), 3)
  expect_equal(nImages(res$text), 5)

  inSCE <- allTools
  colData(inSCE) <- colData(inSCE)[, !isMito]
  res <- NULL
  expect_no_error(res <- knitTemplate("QCMetrics.Rmd", object = inSCE))
  expect_equal(sum(grepl("^## Subsets mito", res$text)), 0)
  expect_equal(nImages(res$text), 2)
})

test_that("the BCDS report works without doublet calls", {
  inSCE <- fakeUMAP(quietly(runBcds(cells, estNdbl = FALSE)), "UMAP")
  res <- NULL
  expect_no_error(res <- knitTemplate("Bcds.Rmd", object = inSCE))
  expect_equal(nImages(res$text), 3)
  expect_false(any(grepl("^## Scatter Call", res$text)))
})
