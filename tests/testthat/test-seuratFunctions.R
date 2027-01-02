# seurat functions
library(singleCellTK)
library(ggplot2)
context("Testing seurat functions")
data(scExample, package = "singleCellTK")

# allow some additional memory over default
options(future.globals.maxSize = 786432000)

test_that(desc = "Testing standard seurat workflow", {
  # Test Normalization Method
  sce <- runSeuratNormalizeData(sce)
  testthat::expect_true("seuratNormData" %in% assayNames(sce))
  
  # Test Scaling Method
  sce <- runSeuratScaleData(sce)
  testthat::expect_true("seuratScaledData" %in% expDataNames(sce))
  
  # Test Feature Selection Method
  sce <- runSeuratFindHVG(sce)
  testthat::expect_true("seurat_variableFeatures_vst_varianceStandardized"
                        %in% names(rowData(sce)))
  
  # Test PCA
  sce <- runSeuratPCA(sce, useAssay = "seuratScaledData")
  testthat::expect_true("seuratPCA" %in% reducedDimNames(sce))
  
  # Test ICA
  #sce <- runSeuratICA(sce, useAssay = "seuratScaledData")
  #testthat::expect_true("seuratICA" %in% reducedDimNames(sce))
  
  # Test JackStraw on PCA
  sce <- suppressWarnings({runSeuratJackStraw(sce, useAssay = "seuratScaledData")})
  jsPlot <- plotSeuratJackStraw(sce)
  testthat::expect_true(is.ggplot(jsPlot))
  
  # Test HVG Plot 
  hvgPlot <- plotSeuratHVG(sce, labelPoints = 10)
  testthat::expect_true(is.ggplot(hvgPlot))
  
  # Test PCA Component Plot
  pcaPlot <- plotSeuratReduction(sce, useReduction = "pca")
  testthat::expect_true(is.ggplot(pcaPlot))
  pcaPlot <- plotSeuratReduction(sce, useReduction = "pca", showLegend = TRUE)
  testthat::expect_true(is.ggplot(pcaPlot))
  
  # Test Clustering
  sce <- runSeuratFindClusters(sce, useAssay = "seuratScaledData")
  testthat::expect_true("Seurat_louvain_Resolution0.8" %in% names(colData(sce)))
  
  # Test TSNE
  sce <- runSeuratTSNE(sce, useReduction = "pca")
  testthat::expect_true("seuratTSNE" %in% reducedDimNames(sce))
  
  # Test UMAP
  sce <- suppressWarnings({runSeuratUMAP(sce, useReduction = "pca")})
  testthat::expect_true("seuratUMAP" %in% reducedDimNames(sce))
  
  # Test ElbowPlot on PCA
  elbowPlot <- plotSeuratElbow(sce)
  testthat::expect_true(is.ggplot(elbowPlot))
  
  # Test Heatmap on PCA
  heatmapPlot <- runSeuratHeatmap(sce, useAssay = "seuratScaledData", dims = 4, fast = FALSE)
  testthat::expect_true(is.ggplot(heatmapPlot))
  
  # Test SCTransform (requires removal of zero rowSums/colSums)
  zeroCols <- which(colSums(assay(sce, "counts")) == 0)
  sce2 <- sce[, -zeroCols]
  metadata(sce2)$seurat <- NULL
  sce2 <- runSeuratSCTransform(sce2)
  testthat::expect_true("SCTCounts" %in% c(altExpNames(sce2), assayNames(sce2)))

  # Test Batch-Correction
  sce <- suppressWarnings(runSeuratIntegration(sce, batch = "type", kAnchor = 10, kFilter = 4, kWeight = 5, ndims = 10))
  testthat::expect_true("SeuratIntegratedAssay" %in% altExpNames(sce))
  
  # Test Marker Selection - Conserved Between 2 Groups
  cells1 <- colnames(sce)[which(colData(sce)$type == "Singlet")]
  cells2 <- colnames(sce)[which(colData(sce)$type == "Doublet")]
  sce <- runSeuratFindMarkers(sce, cells1 = cells1, cells2 = cells2, group1 = "Singlet", group2 = "Doublet", conserved = TRUE)
  testthat::expect_true("seuratMarkers" %in% names(metadata(sce)))
  
  # Test Marker Selection - Standard Between All Groups
  testthat::expect_true(!is.null(metadata(sce)$seurat))
  sce <- runSeuratFindMarkers(sce, allGroup = "type")
  testthat::expect_true("seuratMarkers" %in% names(metadata(sce)))
  
  # Test Plots for Top Marker Genes
  top2Features <- metadata(sce)$seuratMarkers[1:2, ]$gene.id
  genePlot1 <- plotSeuratGenes(sce, plotType = "ridge", features = top2Features, groupVariable = "type", combine = TRUE)
  genePlot2 <- plotSeuratGenes(sce, plotType = "violin", features = top2Features, groupVariable = "type", combine = TRUE)
  genePlot3 <- plotSeuratGenes(sce, plotType = "heatmap", features = top2Features, groupVariable = "type")
  genePlot4 <- plotSeuratGenes(sce, plotType = "feature", features = top2Features, groupVariable = "type", combine = TRUE)
  genePlot5 <- plotSeuratGenes(sce, plotType = "dot", features = top2Features, groupVariable = "Seurat_louvain_Resolution0.8")
  testthat::expect_true(is.ggplot(genePlot1))
  testthat::expect_true(is.ggplot(genePlot2))
  testthat::expect_true(is.ggplot(genePlot3))
  testthat::expect_true(is.ggplot(genePlot4))
  testthat::expect_true(is.ggplot(genePlot5))
})



# Gene names that Seurat changes (#847)

.quiet <- function(code) suppressMessages(suppressWarnings(code))

.assayVersions <- if (packageVersion("SeuratObject") < "5.0") "v3" else
  c("v3", "v5")

# The same data with names that Seurat keeps, and with names that it changes.
# "A-1" is the second gene, but the name that Seurat gives to the first one.
# ICA needs fewer genes than cells.
.plainNames <- paste0("gene", 1:150)
.changedNames <- paste0(c("gene_", "gene|"), 1:150)
.changedNames[1:2] <- c("A_1", "A-1")

.normalized <- function(geneNames) {
  data(scExample, package = "singleCellTK", envir = environment())
  sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")[1:150, ]
  rownames(sce) <- geneNames
  .quiet(runSeuratNormalizeData(sce, "counts", verbose = FALSE))
}

test_that("PCA and ICA work for gene names that Seurat changes (#847)", {
  reductions <- list(
    seuratPCA = function(...) runSeuratPCA(..., nPCs = 5, verbose = FALSE),
    seuratICA = function(...) runSeuratICA(..., nics = 5)
  )
  subsets <- list(all = NULL, some = c(1:50, 100:140))
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    plain <- .normalized(.plainNames)
    changed <- .normalized(.changedNames)
    for (name in names(reductions)) {
      for (subset in subsets) {
        for (scale in c(TRUE, FALSE)) {
          run <- function(x) {
            .quiet(reductions[[name]](x, useAssay = "seuratNormData",
                                      useFeatureSubset = subset,
                                      scale = scale))
          }
          expected <- reducedDim(run(plain), name)
          res <- try(run(changed), silent = TRUE)
          expect_s4_class(res, "SingleCellExperiment")
          if (inherits(res, "try-error")) next
          expect_equal(reducedDim(res, name), expected)
        }
      }
    }
  }
})

test_that("plotSeuratGenes() works for names that Seurat changes (#847)", {
  # The values of each gene in the plot
  .plotted <- function(plotType, x, features) {
    plot <- .quiet(try(
      plotSeuratGenes(x, plotType = plotType, features = features,
                      groupVariable = "type", combine = FALSE),
      silent = TRUE
    ))
    if (inherits(plot, "try-error")) return(as.character(plot))
    if (plotType == "dot") return(c(plot$data$avg.exp, plot$data$pct.exp))
    if (plotType == "heatmap") return(plot$data$Expression)
    lapply(plot, function(p) {
      # Seurat 6 adds a column with the name of the gene
      isOther <- c("ident", "feature", "UMAP_1", "UMAP_2")
      p$data[, rev(setdiff(colnames(p$data), isOther))[1]]
    })
  }
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    inputs <- lapply(list(plain = .plainNames, changed = .changedNames),
                     function(geneNames) {
      x <- .normalized(geneNames)
      reducedDim(x, "seuratUMAP") <- cbind(UMAP_1 = seq_len(ncol(x)),
                                           UMAP_2 = seq_len(ncol(x)))
      x
    })
    for (plotType in c("ridge", "violin", "feature", "dot", "heatmap")) {
      # Genes 1, 11 and 12 are "A_1", "gene_11" and "gene|12"
      for (genes in list(1, 11, 12, 11:12)) {
        expected <- .plotted(plotType, inputs$plain, .plainNames[genes])
        seuratNames <- .seuratGeneNames(inputs$changed)
        for (geneNames in list(.changedNames, seuratNames)) {
          res <- .plotted(plotType, inputs$changed, geneNames[genes])
          expect_equal(res, expected, check.attributes = FALSE,
                       info = paste(version, plotType, geneNames[genes]))
        }
      }
    }
  }
  # Columns of the cell data can be plotted too
  for (x in inputs) {
    expect_equal(.plotted("violin", x, "nCount_RNA")[[1]],
                 unname(colSums(counts(x))), check.attributes = FALSE)
  }
  # "A-1" is the name of gene 2, and the name that Seurat uses for gene 1
  expect_warning(
    plotSeuratGenes(inputs$changed, plotType = "violin", features = "A-1"),
    "'A-1'.*more than one gene"
  )
  expect_equal(.plotted("violin", inputs$changed, "A-1"),
               .plotted("violin", inputs$plain, .plainNames[1]),
               check.attributes = FALSE)
})
