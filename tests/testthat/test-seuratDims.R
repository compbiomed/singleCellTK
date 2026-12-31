# The components chosen with 'dims'. One number n means 1 to n, and a vector
# means exactly the components in it. Compared with calling Seurat directly.
context("Testing 'dims' of the Seurat functions")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")

.quiet <- function(code) suppressMessages(suppressWarnings(code))

done <- .quiet({
  done <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
  done <- runSeuratFindHVG(done, hvgNumber = 100, verbose = FALSE)
  runSeuratPCA(done, nPCs = 10, verbose = FALSE)
})
obj <- .quiet(convertSCEToSeurat(done))

.clusters <- function(...) {
  res <- .quiet(runSeuratFindClusters(done, verbose = FALSE, ...))
  list(graph = metadata(res)$seurat$obj@graphs$RNA_snn,
       clusters = unname(res$Seurat_louvain_Resolution0.8))
}
.tsne <- function(...) {
  unname(reducedDim(.quiet(runSeuratTSNE(done, ...)), "seuratTSNE"))
}
.umap <- function(...) {
  unname(reducedDim(.quiet(runSeuratUMAP(done, verbose = FALSE, ...)),
                    "seuratUMAP"))
}
.heatmap <- function(...) {
  .quiet(runSeuratHeatmap(done, useAssay = "seuratNormData", fast = FALSE,
                          combine = FALSE, ...))
}
.titles <- function(heatmaps) {
  unname(vapply(heatmaps, function(p) p$labels$title, character(1)))
}
.jackStraw <- function(...) {
  set.seed(1)
  .quiet(runSeuratJackStraw(done, useAssay = "seuratNormData",
                            numReplicate = 10, propFreq = 0.05, ...))
}
.scores <- function(inSCE) {
  metadata(inSCE)$seurat$obj@reductions$pca@jackstraw@overall.p.values
}

test_that("a vector gives exactly those components for clustering", {
  ref <- .quiet(Seurat::FindNeighbors(obj, dims = 2:8, verbose = FALSE))
  ref <- withr::with_seed(12345, .quiet(
    Seurat::FindClusters(ref, resolution = 0.8, verbose = FALSE)
  ))
  res <- .clusters(dims = 2:8)
  expect_equal(as.matrix(res$graph), as.matrix(ref@graphs$RNA_snn))
  expect_equal(res$clusters, unname(ref$seurat_clusters))
  expect_false(isTRUE(all.equal(res$graph, .clusters(dims = 7)$graph)))
})

test_that("a vector gives exactly those components for tSNE and UMAP", {
  ref <- .quiet(Seurat::RunTSNE(obj, dims = 2:8, perplexity = 30, seed.use = 1,
                                check_duplicates = FALSE))
  res <- .tsne(dims = 2:8)
  expect_equal(res, unname(Seurat::Embeddings(ref, "tsne")))
  expect_false(isTRUE(all.equal(res, .tsne(dims = 7))))

  ref <- .quiet(Seurat::RunUMAP(obj, dims = c(1, 3, 5), min.dist = 0.3,
                                n.neighbors = 30L, spread = 1, seed.use = 42,
                                verbose = FALSE))
  res <- .umap(dims = c(1, 3, 5))
  expect_equal(res, unname(Seurat::Embeddings(ref, "umap")))
  expect_false(isTRUE(all.equal(res, .umap(dims = 3))))
})

test_that("a vector gives exactly those components for integration", {
  data(sceBatches, package = "singleCellTK")
  batches <- .quiet(runSeuratNormalizeData(sceBatches, "counts",
                                           verbose = FALSE))
  .integrate <- function(ndims) {
    res <- .quiet(runSeuratIntegration(batches, "counts", batch = "batch",
                                       kAnchor = 5, kFilter = 20, kWeight = 10,
                                       ndims = ndims))
    as.matrix(assay(altExp(res, "SeuratIntegratedAssay")))
  }
  ref <- .quiet({
    obj <- convertSCEToSeurat(batches, "counts")
    obj$batch <- batches$batch
    parts <- Seurat::SplitObject(obj, split.by = "batch")
    anchors <- Seurat::FindIntegrationAnchors(parts, dims = 2:8, k.anchor = 5,
                                              k.filter = 20)
    obj <- Seurat::IntegrateData(anchors, dims = 2:8, k.weight = 10)
    as.matrix(Seurat::GetAssayData(obj@assays$integrated, "data"))
  })
  ref[is.na(ref)] <- 0
  res <- .integrate(2:8)
  expect_equal(unname(res), unname(ref))
  expect_false(isTRUE(all.equal(res, .integrate(7))))
  expect_error(.integrate(0), "'ndims'")
})

test_that("a vector gives exactly those heatmaps", {
  all <- .heatmap(dims = 5)
  expect_null(names(all))
  expect_equal(.titles(all), paste0("PC_", 1:5))
  some <- .heatmap(dims = c(5, 2))
  expect_equal(.titles(some), c("PC_5", "PC_2"))

  # plotSeuratHeatmap() picks the component that is named in the label
  drawn <- NULL
  .draw <- function(heatmaps, labels) {
    testthat::with_mocked_bindings(
      plotSeuratHeatmap(heatmaps, ncol = 2, labels = labels),
      plot_grid = function(plotlist, ...) drawn <<- .titles(plotlist),
      .package = "cowplot"
    )
    drawn
  }
  expect_equal(.draw(all, c("PC2", "PC5")), c("PC_2", "PC_5"))
  expect_equal(.draw(some, c("PC2", "PC5")), c("PC_2", "PC_5"))
  expect_error(.draw(some, "PC1"), "component.*1")

  # Seurat draws these itself and returns NULL
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_null(.quiet(runSeuratHeatmap(done, useAssay = "seuratNormData",
                                      dims = c(5, 2), combine = FALSE)))
})

test_that("the heatmap calls of the app work with a number given as text", {
  # The ICA tab of the app has a text input, and always gives four labels
  res <- .heatmap(dims = "5")
  expect_equal(.titles(res), paste0("PC_", 1:5))
  expect_null(names(res))
  labels <- paste0("PC", 1:4)
  p <- plotSeuratHeatmap(res, dims = "5", ncol = 2, labels = labels)
  expect_true(ggplot2::is_ggplot(p))
  # No empty panel for a component that wasn't computed
  .panels <- function(p) {
    sum(vapply(p$layers, function(l) inherits(l$geom, "GeomCustomAnn"),
               logical(1)))
  }
  expect_equal(.panels(p), 4)
  expect_message(
    p <- plotSeuratHeatmap(.heatmap(dims = "3"), ncol = 2, labels = labels),
    "no heatmap for component 4"
  )
  expect_equal(.panels(p), 3)
  expect_length(p$layers, 6)
  for (text in c("abc", "", "0", "-5", "2.5", "Inf")) {
    expect_error(.heatmap(dims = text), "'dims' must", info = text)
  }
})

test_that("JackStraw tests 1 to n, and any of them can be plotted", {
  res <- .jackStraw(dims = 5)
  expect_equal(.scores(res)[, "PC"], 1:5)
  expect_equal(.scores(try(.jackStraw(dims = 1:5), silent = TRUE)),
               .scores(res))
  # Seurat would give the scores of other components without an error
  expect_error(.jackStraw(dims = 2:5), "dims = 5.*plotSeuratJackStraw")
  expect_error(.jackStraw(dims = c(1, 2, 12)), "plotSeuratJackStraw")

  p <- .quiet(plotSeuratJackStraw(res, dims = c(2, 4)))
  expect_equal(sub(":.*", "", levels(p$data$PC.Score)), c("PC 2", "PC 4"))
  expect_error(.quiet(plotSeuratJackStraw(res, dims = 1:8)), "Max dimension")
  expect_equal(nrow(.scores(.jackStraw(dims = 50))), 10)
})

test_that("one number n is the same as 1:n", {
  expect_equal(.clusters(dims = 1:6), .clusters(dims = 6))
  expect_equal(.tsne(dims = 1:6), .tsne(dims = 6))
  expect_equal(.umap(dims = 1:6), .umap(dims = 6))
  expect_null(names(.heatmap(dims = 1:3)))
})

test_that("components that don't exist are left out with a message", {
  .messages <- function(...) {
    testthat::capture_messages(suppressWarnings(
      runSeuratTSNE(done, ...)
    ))
  }
  expect_match(.messages(dims = c(2, 9, 12)),
               "'dims' .*12.* only 10 components.* 2 of the 3", all = FALSE)
  expect_equal(.tsne(dims = c(2, 9, 12)), .tsne(dims = c(2, 9)))
  expect_equal(.clusters(dims = 50), .clusters(dims = 10))
  expect_equal(.titles(.heatmap(dims = c(9, 12))), "PC_9")
  expect_error(.tsne(dims = 11:12), "None of the components in 'dims'")
  # A missing reduction still gives Seurat's own error
  for (dims in list(NULL, 3)) {
    expect_error(.quiet(runSeuratHeatmap(sce, useAssay = "counts",
                                         dims = dims)), "pca.*not found")
  }
})

test_that("values that can't be components are rejected", {
  bad <- list("5", TRUE, NA, NA_real_, c(1, NA), 0, 0:5, -1, -1:3, 2.5, Inf,
              numeric(0), c(2, 2, 5), factor(2))
  for (dims in bad) {
    for (run in list(.clusters, .tsne, .umap, .jackStraw)) {
      expect_error(run(dims = dims), "'dims' must", info = deparse(dims))
    }
    expect_error(.quiet(plotSeuratJackStraw(done, dims = dims)), "'dims' must",
                 info = deparse(dims))
    if (!is.character(dims)) {
      expect_error(.heatmap(dims = dims), "'dims' must", info = deparse(dims))
    }
  }
})
