# Differential Abundance Tests
library(singleCellTK)
context("Testing differential abundance functions")
data(sceBatches, package = "singleCellTK")

test_that(desc = "Testing diffAbundanceFET", {
    
    sceBatches <- diffAbundanceFET(sceBatches,
                                   cluster = "batch", variable = "cell_type", 
                                   control = "alpha", case = "beta", 
                                   analysisName = "daTest")
    result <- getDiffAbundanceResults(sceBatches, "daTest")
    
    testthat::expect_is(result, "data.frame")
    testthat::expect_equal(nrow(result), length(unique(sceBatches$batch)))
    testthat::expect_equal(ncol(result), 12)
})

test_that("diffAbundanceFET counts cells for any kind of cluster label", {
  # Control and case cells in each of three clusters.
  counts <- cbind(control = c(12, 5, 3), case = c(4, 6, 20))
  cluster <- rep(rep(1:3, 2), counts)
  variable <- rep(c("control", "case"), colSums(counts))
  labels <- list(
    integer = 1:3,
    zeroBased = 0:2,
    character = c("B cell", "Other", "T cell"),
    factor = factor(c("z", "y", "x"), levels = c("z", "y", "x")),
    subsetFactor = factor(c("b", "c", "d"), levels = c("a", "b", "c", "d"))
  )
  for (i in names(labels)) {
    label <- labels[[i]]
    sim <- SingleCellExperiment(list(counts = matrix(1, 2, length(cluster))),
                                colData = DataFrame(cluster = label[cluster],
                                                    variable = variable))
    sim <- diffAbundanceFET(sim, cluster = "cluster", variable = "variable",
                            control = "control", case = "case",
                            analysisName = "sim")
    res <- getDiffAbundanceResults(sim, "sim")
    expect_equal(as.character(res$Cluster), as.character(label), info = i)
    pValues <- numeric(3)
    for (k in 1:3) {
      cells <- rbind(counts[k, ], colSums(counts[-k, ]))
      fet <- stats::fisher.test(cells)
      pValues[k] <- fet$p.value
      expected <- c(cells, prop.table(cells, 2), fet$estimate, fet$p.value)
      expect_equal(unlist(res[k, 2:11], use.names = FALSE), unname(expected),
                   info = paste(i, k))
    }
    expect_equal(res$FDR, stats::p.adjust(pValues, "fdr"), info = i)
  }
})

test_that(desc = "Testing diffAbundanceFET", {
    plot1 <- plotClusterAbundance(sceBatches,
                                  cluster = "batch", 
                                  variable = "cell_type",
                                  combinePlot = "all")
    testthat::expect_is(plot1, "ggplot")
    
    plot2 <- plotClusterAbundance(sceBatches,
                                  cluster = "batch", 
                                  variable = "cell_type",
                                  combinePlot = "none")
    testthat::expect_is(plot2, "list")
    testthat::expect_is(plot2[[1]], "ggplot")
})

test_that("diffAbundanceFET stops if cells have no cluster label (#845)", {
  sim <- SingleCellExperiment(
    list(counts = matrix(1, 2, 40)),
    colData = DataFrame(cluster = rep(1:2, 20),
                        variable = rep(c("a", "b", "c", "a"), each = 10))
  )
  run <- function(x) {
    x <- diffAbundanceFET(x, cluster = "cluster", variable = "variable",
                          control = "a", case = "b", analysisName = "sim")
    getDiffAbundanceResults(x, "sim")
  }
  missingLabel <- sim
  missingLabel$cluster[c(1, 22, 23)] <- NA
  expect_error(run(missingLabel), "'cluster'.*3 cells")
  # Cells without a value in 'variable' are left out, as before
  missingVariable <- sim
  missingVariable$variable[21:30] <- NA
  expect_equal(run(missingVariable), run(sim))
})
