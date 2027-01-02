# Trajectory Analysis
library(singleCellTK)
context("Testing Trajectory analysis function")

data("scExample", package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
sce <- runNormalization(sce,
                        normalizationMethod = "LogNormalize",
                        useAssay = "counts",
                        outAssayName = "logcounts")
sce <- runDimReduce(inSCE = sce,
                    method = "scaterPCA",
                    useAssay = "logcounts",
                    reducedDimName = "PCA")
sce <- runDimReduce(inSCE = sce,
                    method = "rTSNE",
                    useReducedDim = "PCA",
                    reducedDimName = "TSNE")

test_that(desc = "Testing TSCAN", {
  sce <- runTSCAN(inSCE = sce, useReducedDim = "PCA", seed = NULL)
  terminalNodes <- listTSCANTerminalNodes(sce)
  sce <- runTSCANDEG(inSCE = sce, pathIndex = terminalNodes[1])
  sce <- runTSCANClusterDEAnalysis(inSCE = sce, useCluster = 1)
  testthat::expect_true(!is.null(names(
                          getTSCANResults(sce,
                                          analysisName = "Pseudotime"))))
  testthat::expect_true(!is.null(names(
                          getTSCANResults(sce,
                                          analysisName = "DEG",
                                          terminalNodes[1]))))
  testthat::expect_true(!is.null(names(
                          getTSCANResults(sce,
                                          analysisName = "ClusterDEAnalysis",
                                          1))))


  TSCANResultsPlot <- plotTSCANResults(inSCE = sce, useReducedDim = "TSNE")
  TSCANPseudotimeHeatmapPlot1 <- plotTSCANPseudotimeHeatmap(inSCE = sce,
                                                           pathIndex = terminalNodes[1],
                                                           direction = "both",
                                                           log2fcThreshold = 0.001,
                                                           topN = 5)
  TSCANPseudotimeHeatmapPlot2 <- plotTSCANPseudotimeHeatmap(inSCE = sce,
                                                            pathIndex = terminalNodes[1],
                                                            direction = "inc",
                                                            log2fcThreshold = 0.001,
                                                            topN = 5)
  TSCANPseudotimeGenesPlot <- plotTSCANPseudotimeGenes(inSCE = sce,
                                                       pathIndex = terminalNodes[1],
                                                       direction = "increasing")
  ClusterPseudoPlot <- plotTSCANClusterPseudo(inSCE = sce,
                                              useCluster = 1,
                                              useReducedDim = "TSNE")
  TSCANBranchGenesPlot <- plotTSCANClusterDEG(inSCE = sce,
                                             useCluster = 1,
                                             useReducedDim = "TSNE")
  TSCANFeaturePlot <- plotTSCANDimReduceFeatures(inSCE = sce,
                                                 feature = "CD74",
                                                 by = "feature_name",
                                                 useReducedDim = "TSNE",
                                                 featureDisplay = "feature_name")

  testthat::expect_is(TSCANResultsPlot, "ggplot")
  testthat::expect_is(TSCANPseudotimeHeatmapPlot1, "Heatmap")
  testthat::expect_is(TSCANPseudotimeHeatmapPlot2, "Heatmap")
  testthat::expect_is(TSCANPseudotimeGenesPlot, "ggplot")
  testthat::expect_is(ClusterPseudoPlot, "ggplot")
  testthat::expect_is(TSCANFeaturePlot, "ggplot")
})



test_that(desc = "TSCAN cluster centroids match base R without deprecations", {
  sceT <- suppressWarnings(runTSCAN(inSCE = sce, useReducedDim = "PCA",
                                    seed = NULL))
  expect_no_warning(plotTSCANResults(inSCE = sceT, useReducedDim = "TSNE"),
                    class = "deprecatedWarning")
  clusters <- sceT$TSCAN_clusters
  emb <- reducedDim(sceT, "PCA")
  ids <- levels(factor(clusters))
  clusterMean <- function(cl) colMeans(emb[clusters == cl, , drop = FALSE])
  expected <- t(vapply(ids, clusterMean, numeric(ncol(emb))))
  expect_equal(.clusterCentroids(sceT, clusters, "PCA"), expected)
})

test_that(desc = "TSCAN cluster centroids ignore cells without a cluster", {
  clusters <- rep(c("a", "b", NA), length.out = ncol(sce))
  emb <- reducedDim(sce, "PCA")
  expected <- rbind(a = colMeans(emb[which(clusters == "a"), ]),
                    b = colMeans(emb[which(clusters == "b"), ]))
  expect_equal(.clusterCentroids(sce, clusters, "PCA"), expected)
})

test_that("TSCAN branch DE compares the same gene between paths", {
  set.seed(1)
  # Cluster 1 is the root of three arms. Genes 1-5, 6-10 and 11-15 increase
  # along one arm each, genes 16-20 along all of them.
  angles <- c(90, 210, 330) * pi / 180
  arms <- cbind(cos(angles), sin(angles))
  cluster <- rep(1:4, each = 60)
  emb <- rbind(c(0, 0), 6 * arms)[cluster, ] + stats::rnorm(480)
  dimnames(emb) <- list(paste0("c", 1:240), c("PC1", "PC2"))
  mat <- matrix(stats::rnorm(100 * 240, mean = 5, sd = 0.5), nrow = 100,
                dimnames = list(paste0("g", 1:100), rownames(emb)))
  along <- pmax(emb %*% t(arms), 0)
  for (arm in 1:3) {
    genes <- 5 * (arm - 1) + 1:5
    mat[genes, ] <- mat[genes, ] + rep(along[, arm], each = 5)
  }
  mat[16:20, ] <- mat[16:20, ] + rep(sqrt(rowSums(emb^2)), each = 5)
  sim <- SingleCellExperiment(list(counts = round(2^mat), logcounts = mat),
                              reducedDims = list(PCA = emb),
                              colData = DataFrame(cluster = factor(cluster)))
  sim <- suppressMessages(runTSCAN(sim, useReducedDim = "PCA",
                                   cluster = "cluster"))
  sim <- suppressMessages(runTSCANClusterDEAnalysis(sim, useCluster = 1))
  res <- getTSCANResults(sim, "ClusterDEAnalysis", 1)$DEgenes
  expect_named(res, c("2", "3", "4"))

  # The same tests with TSCAN directly, matched by gene name.
  root <- cluster == 1
  tests <- lapply(names(res), function(path) {
    pseudotime <- sim[[paste0("TSCAN_Cluster1_Path_", path, "_pseudotime")]]
    TSCAN::testPseudotime(sim[, root], df = 1, pseudotime = pseudotime[root])
  })
  for (i in 1:3) {
    keep <- tests[[i]]$FDR < 0.05
    names(keep) <- rownames(tests[[i]])
    for (other in tests[-i]) {
      other <- other[names(keep), ]
      keep <- keep & (other$p.value >= 0.05 |
                        sign(other$logFC) != sign(tests[[i]]$logFC))
    }
    expect_setequal(rownames(res[[i]]), names(keep)[keep])
    # Most genes of this arm are found, and none that all arms share.
    expect_gte(sum(paste0("g", 5 * (i - 1) + 1:5) %in% rownames(res[[i]])), 3)
    expect_false(any(paste0("g", 16:20) %in% rownames(res[[i]])))
    expect_false(is.unsorted(res[[i]]$FDR))
  }
})

test_that("TSCAN says which cluster labels it can't use (#845)", {
  cluster <- rep(c("a", "b", "c"), length.out = ncol(sce))
  .run <- function(cluster) {
    suppressMessages(runTSCAN(sce, useReducedDim = "PCA", cluster = cluster))
  }
  isMissing <- cluster
  isMissing[4:5] <- NA
  expect_error(.run(isMissing), "'cluster'.*2 cells")
  single <- cluster
  single[7] <- "lonely"
  expect_error(.run(single), "only one cell.*lonely")
  # Two cells are enough, and levels without cells don't matter
  two <- cluster
  two[7:8] <- "pair"
  expect_s4_class(.run(two), "SingleCellExperiment")
  unused <- factor(cluster, levels = c("x", "a", "b", "c"))
  res <- try(.run(unused), silent = TRUE)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if(inherits(res, "try-error"))
  expect_equal(res$TSCAN_pseudotime, .run(cluster)$TSCAN_pseudotime)
})
