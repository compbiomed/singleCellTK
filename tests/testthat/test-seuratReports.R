# Templates of the Seurat reports
context("Testing the Seurat report templates")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")

.quiet <- function(code) suppressMessages(suppressWarnings(code))

# Knits the templates of reportSeuratRun() in order, without making the HTML
# file, or another template alone. 'kableExtra' and 'ggpubr' are loaded by the
# templates but not used.
.knitRun <- function(inSCE, forceRun = FALSE, ...,
                     template = "reportSeuratRun.Rmd") {
  template <- system.file("rmarkdown/seurat", template,
                          package = "singleCellTK")
  withr::local_dir(withr::local_tempdir())
  env <- new.env(parent = asNamespace("singleCellTK"))
  env$library <- function(package) {
    name <- as.character(substitute(package))
    if (!name %in% c("kableExtra", "ggpubr")) {
      base::library(name, character.only = TRUE)
    }
  }
  args <- utils::modifyList(
    list(biological.group = "type", phenotype.groups = NULL, runHVG = TRUE,
         plotHVG = TRUE, runDimRed = TRUE, plotJackStraw = FALSE,
         plotElbowPlot = TRUE, plotHeatmaps = TRUE, runClustering = TRUE,
         plotTSNE = TRUE, plotUMAP = TRUE, minResolution = 0.3,
         maxResolution = 0.3, variable.features = 50, pc.count = 10,
         showSession = FALSE, pdf = FALSE, forceRun = forceRun),
    list(...), keep.null = TRUE
  )
  list2env(args, env)
  env$data <- inSCE
  env$params <- c(list(authors = NULL, subtitle = NULL, sce = inSCE), args)
  oldOptions <- knitr::opts_chunk$get()
  withr::defer(knitr::opts_chunk$restore(oldOptions))
  knitr::opts_chunk$set(error = FALSE, dpi = 30)
  utils::capture.output(
    .quiet(knitr::knit(template, output = "report.md", envir = env,
                       quiet = TRUE))
  )
  list(sce = env$data, text = paste(readLines("report.md"), collapse = "\n"),
       repeatClusters = env$repeatClusters)
}

.skipIfNoRun <- function() {
  packages <- c("cowplot", "dplyr", "gridExtra", "knitr", "patchwork",
                "RColorBrewer", "scater")
  for (package in packages) skip_if_not_installed(package)
}

.pca <- function(inSCE) metadata(inSCE)$seurat$obj[["pca"]]

test_that("reportSeuratRun() reuses or repeats the PCA as asked", {
  .skipIfNoRun()
  x <- .quiet({
    x <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
    x <- runSeuratFindHVG(x, "counts", hvgNumber = 40, verbose = FALSE)
    # The report's clustering needs 10 components
    runSeuratPCA(x, nPCs = 12, verbose = FALSE)
  })
  args <- list(x, plotTSNE = FALSE, plotUMAP = FALSE)
  res <- try(do.call(.knitRun, args), silent = TRUE)
  expect_type(res, "list")
  skip_if(inherits(res, "try-error"))
  expect_equal(.pca(res$sce), .pca(x))

  # Clusters, tSNE and UMAP are made again after a new PCA
  cluster <- "Seurat_louvain_Resolution0.3"
  x <- .quiet({
    x <- runSeuratFindClusters(x, resolution = 0.3, dims = 2, verbose = FALSE)
    x <- runSeuratTSNE(x, useReduction = "pca", dims = 2)
    runSeuratUMAP(x, useReduction = "pca", dims = 2)
  })
  expect_true(cluster %in% names(colData(x)))
  x[[cluster]] <- rep("old", ncol(x))
  .reduction <- function(inSCE, name) {
    Seurat::Embeddings(metadata(inSCE)$seurat$obj[[name]])
  }
  for (forceRun in c(FALSE, TRUE)) {
    res <- .knitRun(x, forceRun = forceRun, plotHeatmaps = FALSE)
    # reportSeurat() makes the clusters of its final resolution afterwards
    expect_equal(isTRUE(res$repeatClusters), forceRun)
    expect_equal(all(res$sce[[cluster]] == "old"), !forceRun)
    for (name in c("tsne", "umap")) {
      isSame <- all.equal(.reduction(res$sce, name), .reduction(x, name),
                          check.attributes = FALSE)
      expect_equal(isTRUE(isSame), !forceRun)
    }
  }

  # The clustering report alone has no new PCA, and keeps the clusters
  for (plots in c(FALSE, TRUE)) {
    res <- .knitRun(x, forceRun = TRUE, plotTSNE = plots, plotUMAP = plots,
                    significant_PC = 5, numClusters = 10,
                    template = "reportSeuratClustering.Rmd")
    expect_true(all(res$sce[[cluster]] == "old"))
    if (!plots) next
    for (name in c("tsne", "umap")) {
      expect_equal(.reduction(res$sce, name), .reduction(x, name),
                   check.attributes = FALSE)
    }
  }

  # The significant components come from the JackStraw scores, and the app reads
  # the settings of a PCA that was made for the report
  res <- .knitRun(x, forceRun = TRUE, plotJackStraw = TRUE,
                  plotTSNE = FALSE, plotUMAP = FALSE)
  expect_equal(ncol(.pca(res$sce)), 10)
  expect_equal(nrow(Seurat::Loadings(.pca(res$sce))), 50)
  scores <- Seurat::JS(.pca(res$sce), slot = "overall")
  expected <- which.min(scores[, 2] < 0.01) - 1
  if (expected == 0) expected <- 10
  pcaParams <- metadata(res$sce)$seurat$sctk$report$pcaParams
  expect_equal(pcaParams$nPCs, 10)
  expect_equal(pcaParams$significant_PC, expected)
})
