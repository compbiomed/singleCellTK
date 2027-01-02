# Sample labels and repeated runs of the doublet and droplet tools
data("scExample", package = "singleCellTK")
doubletInput <- sce[, which(sce$type != "EmptyDroplet")[1:100]]

test_that("a second runScDblFinder() replaces the first one's results (#840)", {
  run <- function(x, seed) {
    suppressWarnings(suppressMessages(runScDblFinder(x, seed = seed)))
  }
  first <- run(doubletInput, 1)
  expected <- run(doubletInput, 2)
  expect_false(identical(first$scDblFinder_doublet_score,
                         expected$scDblFinder_doublet_score))
  second <- run(first, 2)
  expect_equal(names(colData(second)), names(colData(expected)))
  expect_equal(second$scDblFinder_doublet_score,
               expected$scDblFinder_doublet_score)

  # Only columns that the tool writes are removed
  first$scDblFinder_mine <- seq_len(ncol(first))
  expect_identical(run(first, 2)$scDblFinder_mine, first$scDblFinder_mine)
  first$scDblFinder_mine <- NULL

  # Cells without counts are set apart and put back
  counts(first)[, 1] <- 0
  second <- run(first, 2)
  expect_equal(anyDuplicated(names(colData(second))), 0)
  expect_equal(sort(names(colData(second))), sort(names(colData(expected))))
  expect_true(is.na(second$scDblFinder_doublet_score[1]))
  expect_false(anyNA(second$scDblFinder_doublet_score[-1]))
})

# The tools store their parameters by sample label (#842). The stand-ins for the
# other packages are fast, and give each cell a score from its own counts.
labelInput <- doubletInput[, 1:20]
textLabels <- rep(c("10", "3"), 10)
labelTypes <- list(
  numeric = as.numeric(textLabels), integer = as.integer(textLabels),
  factor = factor(textLabels, levels = c("3", "10")),
  logical = rep(c(TRUE, FALSE), 10)
)
scoreOf <- function(x) unname(colSums(as.matrix(x)))

fakeScds <- function(name) {
  function(sce, ...) {
    sce[[paste0(name, "_score")]] <- scoreOf(counts(sce))
    sce
  }
}
fakeDoubletFinder <- function(counts, ...) {
  res <- suppressWarnings(SeuratObject::CreateSeuratObject(counts))
  res$doubletFinderAnnScore <- scoreOf(counts)
  res$doubletFinderLabel <- "Singlet"
  res
}
fakeUMAP <- function(object, ...) {
  umap <- matrix(0, ncol(object), 2, dimnames = list(colnames(object), NULL))
  object[["umap"]] <- suppressWarnings(
    SeuratObject::CreateDimReducObject(umap, key = "UMAP_", assay = "RNA")
  )
  object
}
fakeScrublet <- list(
  Scrublet = function(counts_matrix, ...) {
    list(
      scrub_doublets = function(...) {
        list(unname(rowSums(as.matrix(counts_matrix))),
             rep(FALSE, nrow(counts_matrix)))
      },
      manifold_obs_ = nrow(counts_matrix)
    )
  },
  get_umap = function(manifold, ...) matrix(0, manifold, 2),
  get_tsne = function(manifold, ...) matrix(0, manifold, 2)
)
fakeEmptyDrops <- function(barcode.matrix, ...) {
  S4Vectors::DataFrame(scoreOf(barcode.matrix), 0, 1, FALSE, 1)
}

mockDoubletTools <- function(env = parent.frame()) {
  local_mocked_bindings(
    cxds = fakeScds("cxds"), bcds = fakeScds("bcds"),
    cxds_bcds_hybrid = fakeScds("hybrid"), .package = "scds", .env = env
  )
  local_mocked_bindings(RunUMAP = fakeUMAP, .package = "Seurat", .env = env)
  local_mocked_bindings(
    .runDoubletFinder = fakeDoubletFinder, .runEmptyDrops = fakeEmptyDrops,
    scrublet = fakeScrublet, .checkPythonModule = function(...) TRUE,
    .getPythonPackageVersion = function(...) "0", .package = "singleCellTK",
    .env = env
  )
  local_mocked_bindings(py_set_seed = function(...) NULL,
                        .package = "reticulate", .env = env)
}
# Each tool with the column of its scores
sampleTools <- list(
  runCxds = "scds_cxds_score", runBcds = "scds_bcds_score",
  runCxdsBcdsHybrid = "scds_hybrid_score", runScrublet = "scrublet_score",
  runDoubletFinder = "doubletFinder_doublet_score_resolution_1.5",
  runEmptyDrops = "dropletUtils_emptyDrops_total"
)
runTool <- function(tool, x, sample) {
  suppressMessages(do.call(tool, list(x, sample = sample)))
}
storedRuns <- function(x, tool) names(S4Vectors::metadata(x)$sctk[[tool]])
expectMissingStops <- function(tool, x) {
  labels <- c(NA, rep(c(1, 2), length.out = ncol(x) - 1))
  expect_error(suppressWarnings(runTool(tool, x, labels)),
               "'sample' must not have missing values", label = tool)
}

test_that("parameters are stored by sample name for all label types (#842)", {
  mockDoubletTools()
  for (tool in names(sampleTools)) {
    for (type in names(labelTypes)) {
      labels <- labelTypes[[type]]
      res <- runTool(tool, labelInput, labels)
      expect_identical(storedRuns(res, tool), as.character(unique(labels)),
                       label = paste(tool, type))
      expect_equal(res[[sampleTools[[tool]]]], scoreOf(counts(labelInput)),
                   label = paste(tool, type))
    }
    # A second run leaves nothing of the first
    res <- runTool(tool, res, rep("one", 20))
    expect_identical(storedRuns(res, tool), "one", label = tool)
    # The number 1 for every cell is the same as no samples
    for (none in list(NULL, rep(1, 20), rep(1L, 20))) {
      res <- runTool(tool, res, none)
      expect_identical(storedRuns(res, tool), "all_cells", label = tool)
    }
    for (one in list("1", TRUE)) {
      res <- runTool(tool, res, rep(one, 20))
      expect_identical(storedRuns(res, tool), as.character(one), label = tool)
    }
    # runScrublet() turns its errors into warnings
    if (tool != "runScrublet") {
      expectMissingStops(tool, labelInput)
    }
  }
})

test_that("runBarcodeRankDrops() stores all label types by name (#842)", {
  for (labels in labelTypes) {
    labels <- rep(labels, length.out = ncol(sce))
    res <- runTool("runBarcodeRankDrops", sce, labels)
    expect_identical(storedRuns(res, "runBarcodeRankDrops"),
                     as.character(unique(labels)))
  }
  res <- runTool("runBarcodeRankDrops", res, NULL)
  expect_identical(storedRuns(res, "runBarcodeRankDrops"), "all_cells")
  expectMissingStops("runBarcodeRankDrops", sce)
})

test_that("runScDblFinder() stores names but passes the labels on (#842)", {
  passed <- NULL
  local_mocked_bindings(
    scDblFinder = function(sce, samples, ...) {
      passed <<- samples
      sce$scDblFinder.score <- scoreOf(counts(sce))
      sce$scDblFinder.class <- factor("singlet", c("singlet", "doublet"))
      sce
    }, .package = "scDblFinder"
  )
  for (labels in labelTypes) {
    res <- runTool("runScDblFinder", labelInput, labels)
    expect_identical(passed, labels)
    expect_identical(storedRuns(res, "runScDblFinder"),
                     as.character(unique(labels)))
  }
  # Earlier versions took all of these as no samples
  for (none in list(NULL, rep(1, 20), rep(TRUE, 20), rep("1", 20),
                    c(NA, rep(1, 19)))) {
    res <- runTool("runScDblFinder", res, none)
    expect_identical(storedRuns(res, "runScDblFinder"), "all_cells")
  }
  labels <- labelTypes$factor
  labels[1] <- NA
  res <- runTool("runScDblFinder", labelInput, labels)
  expect_identical(storedRuns(res, "runScDblFinder"), c("3", "10"))
})

test_that("runScDblFinder() leaves out cells without a label (#842)", {
  labels <- labelTypes$numeric
  labels[1] <- NA
  run <- function(x, labels) {
    suppressWarnings(runTool("runScDblFinder", x, labels))
  }
  res <- run(labelInput, labels)
  expected <- run(labelInput[, -1], labels[-1])
  expect_identical(storedRuns(res, "runScDblFinder"), c("3", "10"))
  expect_equal(res$scDblFinder_doublet_score,
               c(NA, expected$scDblFinder_doublet_score))
  expect_equal(as.character(res$scDblFinder_doublet_call),
               c(NA, as.character(expected$scDblFinder_doublet_call)))
})

test_that("runDecontX() stores names but passes the labels on (#842)", {
  passed <- NULL
  decontX <- decontX::decontX
  local_mocked_bindings(
    decontX = function(x, batch, ...) {
      passed <<- batch
      decontX(x, batch = batch, ...)
    }, .package = "decontX"
  )
  # decontX takes 2 seconds for the UMAP of each sample, from which it gets the
  # starting clusters. A PCA is enough for that.
  local_mocked_bindings(
    calculateUMAP = function(x, ...) {
      stats::prcomp(t(as.matrix(SingleCellExperiment::logcounts(x))),
                    rank. = 2)$x
    }, .package = "scater"
  )
  # decontX uses deprecated functions of other packages
  run <- function(x, labels) suppressWarnings(runTool("runDecontX", x, labels))
  text <- rep(textLabels, 5)
  expected <- run(doubletInput, text)
  for (type in names(labelTypes)) {
    labels <- rep(labelTypes[[type]], 5)
    res <- run(doubletInput, labels)
    # decontX() accepts neither factors nor logical labels
    isNumber <- is.numeric(labels)
    expect_identical(passed, if (isNumber) labels else as.character(labels))
    expect_identical(storedRuns(res, "runDecontX"),
                     as.character(unique(labels)), label = type)
    runs <- S4Vectors::metadata(res)$sctk$runDecontX
    expect_equal(unname(lengths(lapply(runs, `[[`, "batch"))), c(50, 50))
    expect_equal(res$decontX_contamination, expected$decontX_contamination,
                 label = type)
  }
  # A second run leaves nothing of the first
  res <- run(res, rep("one", 100))
  expect_identical(storedRuns(res, "runDecontX"), "one")
  res <- run(res, rep(TRUE, 100))
  expect_identical(storedRuns(res, "runDecontX"), "TRUE")
  res <- run(res, rep(1, 100))
  expect_identical(storedRuns(res, "runDecontX"), "all_cells")
  res <- run(res, NULL)
  expect_identical(storedRuns(res, "runDecontX"), "all_cells")
  expectMissingStops("runDecontX", doubletInput)
})

test_that("runCxds() doesn't store the hybrid's parameters (#842)", {
  # $runCxds also finds runCxdsBcdsHybrid
  mockDoubletTools()
  res <- runTool("runCxdsBcdsHybrid", labelInput, labelTypes$factor)
  res <- runTool("runCxds", res, rep("one", 20))
  expect_identical(storedRuns(res, "runCxds"), "one")
  expect_identical(storedRuns(res, "runCxdsBcdsHybrid"), c("10", "3"))
})
