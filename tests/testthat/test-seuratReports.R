# Templates of the Seurat reports
context("Testing the Seurat report templates")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")

.quiet <- function(code) suppressMessages(suppressWarnings(code))

# Knits the feature selection template, which reads its input from variables.
# Returns the object that the report stores, and the text.
.knitFeatureSelection <- function(inSCE, forceRun, runHVG = TRUE) {
  template <- system.file("rmarkdown/seurat/reportSeuratFeatureSelection.Rmd",
                          package = "singleCellTK")
  withr::local_dir(withr::local_tempdir())
  env <- new.env(parent = asNamespace("singleCellTK"))
  env$params <- list(authors = NULL, subtitle = NULL)
  env$data <- inSCE
  env$forceRun <- forceRun
  env$runHVG <- runHVG
  env$plotHVG <- TRUE
  env$variable.features <- 50
  env$showSession <- FALSE
  # An error in a chunk would only be printed in the report otherwise
  oldOptions <- knitr::opts_chunk$get()
  withr::defer(knitr::opts_chunk$restore(oldOptions))
  knitr::opts_chunk$set(error = FALSE, dpi = 30)
  .quiet(knitr::knit(template, output = "report.md", envir = env,
                     quiet = TRUE))
  list(sce = env$data, text = paste(readLines("report.md"), collapse = "\n"))
}

.genes <- function(inSCE) as.character(getSeuratVariableFeatures(inSCE))

.params <- function(inSCE) metadata(inSCE)$seurat$sctk$report$hvgParams

test_that("the report keeps the variable genes that were chosen (#849)", {
  versions <- if (packageVersion("SeuratObject") < "5.0") "v3" else
    c("v5", "v3")
  for (version in versions) {
    withr::local_options(Seurat.object.assay.version = version)
    normalized <- .quiet(runSeuratNormalizeData(sce, "counts"))
    chosen <- .quiet(runSeuratFindHVG(normalized, "seuratNormData",
                                      method = "dispersion", hvgNumber = 8))
    expect_length(.genes(chosen), 8)
    expected <- .genes(.quiet(runSeuratFindHVG(normalized, "counts",
                                               hvgNumber = 50)))

    for (args in list(list(forceRun = FALSE),
                      list(forceRun = FALSE, runHVG = FALSE),
                      list(forceRun = TRUE, runHVG = FALSE))) {
      res <- try(do.call(.knitFeatureSelection, c(list(chosen), args)),
                 silent = TRUE)
      expect_type(res, "list")
      if (inherits(res, "try-error")) next
      expect_equal(.genes(res$sce), .genes(chosen))
      # The app reads these
      expect_equal(.params(res$sce)$hvgNumber, 8)
      expect_equal(.params(res$sce)$labelPoints, 8)
      expect_match(res$text, "'*8*' variable genes that were selected before",
                   fixed = TRUE)
      expect_false(grepl("*vst*", res$text, fixed = TRUE))
    }

    # Genes are selected if there are none, or if both arguments ask for it
    runs <- list(list(normalized, forceRun = FALSE),
                 list(normalized, forceRun = FALSE, runHVG = FALSE),
                 list(chosen, forceRun = TRUE))
    for (args in runs) {
      res <- try(do.call(.knitFeatureSelection, args), silent = TRUE)
      expect_type(res, "list")
      if (inherits(res, "try-error")) next
      expect_equal(.genes(res$sce), expected)
      expect_equal(.params(res$sce)[c("method", "hvgNumber", "labelPoints")],
                   list(method = "vst", hvgNumber = 50, labelPoints = 10))
      expect_match(res$text, "'*50*' top variable genes", fixed = TRUE)
    }
  }
})

test_that("the report keeps imported genes that can't be plotted (#849)", {
  obj <- .quiet(Seurat::NormalizeData(Seurat::CreateSeuratObject(counts(sce)),
                                      verbose = FALSE))
  Seurat::VariableFeatures(obj) <- rownames(obj)[5:16]
  imported <- .quiet(convertSeuratToSCE(obj))
  expect_error(.quiet(plotSeuratHVG(imported)))
  res <- try(.knitFeatureSelection(imported, forceRun = FALSE), silent = TRUE)
  expect_type(res, "list")
  skip_if(inherits(res, "try-error"))
  expect_equal(.genes(res$sce), rownames(obj)[5:16])
  expect_match(res$text, "variable genes are not plotted")
})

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

test_that("reportSeuratRun() uses the kept genes for the PCA (#849)", {
  .skipIfNoRun()
  versions <- if (packageVersion("SeuratObject") < "5.0") "v3" else
    c("v5", "v3")
  for (version in versions) {
    withr::local_options(Seurat.object.assay.version = version)
    obj <- .quiet(Seurat::NormalizeData(
      Seurat::CreateSeuratObject(counts(sce)), verbose = FALSE
    ))
    Seurat::VariableFeatures(obj) <- rownames(obj)[5:44]
    # An imported object has no "hvf" column
    imported <- .quiet(convertSeuratToSCE(obj))
    imported$type <- sce$type
    # The "hvf" column has the genes of an earlier selection
    older <- .quiet({
      x <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
      x <- runSeuratFindHVG(x, "counts", hvgNumber = 100, verbose = FALSE)
      runSeuratFindHVG(x, "counts", hvgNumber = 40, verbose = FALSE,
                       createFeatureSubset = "other")
    })
    expect_equal(sum(rowData(older)$hvf), 100)

    runs <- list(list(imported), list(older),
                 list(imported, forceRun = TRUE, runHVG = FALSE))
    for (args in runs) {
      res <- try(do.call(.knitRun, args), silent = TRUE)
      expect_type(res, "list")
      if (inherits(res, "try-error")) next
      genes <- .genes(args[[1]])
      expect_length(genes, 40)
      expect_equal(.genes(res$sce), genes)
      expect_setequal(rownames(Seurat::Loadings(.pca(res$sce))), genes)
      expect_match(res$text, "contained the +40 +top most variable")
      expect_false(grepl("contained the +50 ", res$text))
      expect_true(all(c("tsne", "umap") %in%
                        Seurat::Reductions(metadata(res$sce)$seurat$obj)))
    }
  }
})

test_that("reportSeuratRun() reuses or repeats the PCA as asked", {
  .skipIfNoRun()
  x <- .quiet({
    x <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
    x <- runSeuratFindHVG(x, "counts", hvgNumber = 40, verbose = FALSE)
    runSeuratPCA(x, nPCs = 8, verbose = FALSE)
  })
  args <- list(x, pc.count = 6, plotTSNE = FALSE, plotUMAP = FALSE)
  res <- try(do.call(.knitRun, args), silent = TRUE)
  expect_type(res, "list")
  skip_if(inherits(res, "try-error"))
  expect_equal(.pca(res$sce), .pca(x))
  expect_match(res$text, "contained the +40 +top most variable")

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
    res <- .knitRun(x, forceRun = forceRun, pc.count = 10, plotHeatmaps = FALSE)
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
  res <- .knitRun(x, forceRun = TRUE, pc.count = 6, plotJackStraw = TRUE,
                  plotTSNE = FALSE, plotUMAP = FALSE)
  expect_equal(ncol(.pca(res$sce)), 6)
  expect_equal(nrow(Seurat::Loadings(.pca(res$sce))), 50)
  scores <- Seurat::JS(.pca(res$sce), slot = "overall")
  expected <- which.min(scores[, 2] < 0.01) - 1
  if (expected == 0) expected <- 6
  pcaParams <- metadata(res$sce)$seurat$sctk$report$pcaParams
  expect_equal(pcaParams$nPCs, 6)
  expect_equal(pcaParams$significant_PC, expected)
})
