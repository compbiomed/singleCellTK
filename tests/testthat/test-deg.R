# DEG Functions
library(singleCellTK)
context("Testing DEG functions")
data(sceBatches, package = "singleCellTK")

logcounts(sceBatches) <- log1p(counts(sceBatches))
sceBatches <- subsetSCECols(sceBatches, colData = "batch == 'w'")

test_that(desc = "Testing Limma DE", {
  sceBatches <- runLimmaDE(inSCE = sceBatches,
                           class = "cell_type",
                           classGroup1 = "alpha", classGroup2 = "beta",
                           groupName1 = "a", groupName2 = "b",
                           analysisName = "aVSbLimma")

  testthat::expect_true("diffExp" %in% names(metadata(sceBatches)))
  testthat::expect_true("aVSbLimma" %in% names(metadata(sceBatches)$diffExp))
})

test_that("Limma DE with covariates tests only the condition", {
  set.seed(1)
  # Genes 1-20 differ only by batch, genes 21-25 only by condition.
  cond <- rep(c("A", "B"), each = 30)
  batch <- rep(c("x", "y", "z"), 20)
  depth <- stats::rnorm(60)
  mat <- matrix(stats::rnorm(100 * 60, mean = 5), nrow = 100,
                dimnames = list(paste0("g", 1:100), paste0("c", 1:60)))
  mat[1:20, batch == "y"] <- mat[1:20, batch == "y"] + 4
  mat[21:25, cond == "A"] <- mat[21:25, cond == "A"] + 3
  sim <- SingleCellExperiment(list(logcounts = mat),
                              colData = DataFrame(cond = cond,
                                                  batch = factor(batch),
                                                  depth = depth))
  # Group B is the reference, so positive values are higher in group A.
  group <- factor(cond, levels = c("B", "A"))
  designs <- list(none = stats::model.matrix(~ group),
                  batch = stats::model.matrix(~ group + batch),
                  depth = stats::model.matrix(~ group + depth),
                  both = stats::model.matrix(~ group + batch + depth))
  covariates <- list(none = NULL, batch = "batch", depth = "depth",
                     both = c("batch", "depth"))
  for (i in names(designs)) {
    res <- runLimmaDE(sim, class = "cond", classGroup1 = "A",
                      classGroup2 = "B", groupName1 = "A", groupName2 = "B",
                      analysisName = "sim", covariates = covariates[[i]],
                      verbose = FALSE)
    res <- metadata(res)$diffExp$sim$result
    expect_named(res, c("Gene", "Log2_FC", "Pvalue", "FDR", "group1MeanExp",
                        "group2MeanExp", "group1ExprPerc", "group2ExprPerc"))
    fit <- limma::eBayes(limma::lmFit(mat, designs[[i]]))
    ref <- limma::topTable(fit, coef = "groupA", number = Inf)
    ref <- ref[res$Gene, ]
    expect_equal(res$Log2_FC, ref$logFC, info = i)
    expect_equal(res$Pvalue, ref$P.Value, info = i)
    expect_equal(res$FDR, ref$adj.P.Val, info = i)
    significant <- res$Gene[res$FDR < 0.001]
    expect_setequal(significant, paste0("g", 21:25))
  }
  # runFindMarker() passes the covariates on.
  markers <- suppressMessages(
    runFindMarker(sim, method = "Limma", cluster = "cond",
                  covariates = c("batch", "depth"), fdrThreshold = 0.001)
  )
  markers <- metadata(markers)$findMarker
  expect_setequal(markers$Gene, paste0("g", 21:25))
  expect_setequal(markers$cond, "A")
})

test_that("Limma DE stops only if covariates determine the condition", {
  set.seed(1)
  cond <- rep(c("A", "B", "C"), each = 24)
  # Each sample belongs to one condition. Cells of group C are not used, and
  # only they have the first level of `batch`. Each batch is from one lab.
  colData <- DataFrame(cond = cond,
                       samp = paste0("s", rep(1:6, each = 12)),
                       batch = factor(ifelse(cond == "C", "a",
                                             rep(c("b", "c", "d"), 24))),
                       lab = rep(c("l1", "l1", "l2"), 24),
                       depth = stats::rnorm(72))
  mat <- matrix(stats::rnorm(50 * 72, mean = 5), nrow = 50,
                dimnames = list(paste0("g", 1:50), paste0("c", 1:72)))
  # Genes 1-5 are higher in one sample of group A, not in the other.
  mat[1:5, colData$samp == "s1"] <- mat[1:5, colData$samp == "s1"] + 5
  sim <- SingleCellExperiment(list(logcounts = mat), colData = colData)
  .limma <- function(covariates) {
    res <- suppressMessages(
      runLimmaDE(sim, class = "cond", classGroup1 = "A", classGroup2 = "B",
                 groupName1 = "A", groupName2 = "B", analysisName = "sim",
                 covariates = covariates, verbose = FALSE)
    )
    metadata(res)$diffExp$sim$result
  }
  expect_error(suppressWarnings(.limma("samp")),
               regexp = "cannot be separated from the covariates: samp")
  expect_error(suppressWarnings(.limma(c("depth", "samp"))),
               regexp = "cannot be separated from the covariates: depth, samp")

  used <- cond != "C"
  group <- factor(cond[used], levels = c("B", "A"))
  batch <- droplevels(colData$batch[used])
  fit <- limma::lmFit(mat[, used], stats::model.matrix(~ group + batch))
  ref <- limma::topTable(limma::eBayes(fit), coef = "groupA", number = Inf)
  .expectRef <- function(res) {
    expect_equal(res[c("Log2_FC", "Pvalue", "FDR")],
                 ref[res$Gene, c("logFC", "P.Value", "adj.P.Val")],
                 check.attributes = FALSE)
  }
  # A level that no selected cell has is ignored.
  expect_no_warning(res <- .limma("batch"))
  .expectRef(res)
  # The lab adds nothing to the batch, which does not affect the condition.
  .expectRef(suppressWarnings(.limma(c("batch", "lab"))))
  .expectRef(suppressWarnings(.limma(c("lab", "batch"))))
})

test_that(desc = "Testing MAST DE", {
  sceBatches <- runMAST(inSCE = sceBatches,
                        class = "cell_type",
                        classGroup1 = "alpha", classGroup2 = "beta",
                        groupName1 = "a", groupName2 = "b",
                        analysisName = "aVSbMAST")

  testthat::expect_true("diffExp" %in% names(metadata(sceBatches)))
  testthat::expect_true("aVSbMAST" %in% names(metadata(sceBatches)$diffExp))
})

test_that(desc = "Testing DESeq2 DE", {
  sceBatches <- runDESeq2(inSCE = sceBatches,
                          class = "cell_type",
                          classGroup1 = "alpha", classGroup2 = "beta",
                          groupName1 = "a", groupName2 = "b",
                          analysisName = "aVSbDESeq2")

  testthat::expect_true("diffExp" %in% names(metadata(sceBatches)))
  testthat::expect_true("aVSbDESeq2" %in% names(metadata(sceBatches)$diffExp))
})

test_that(desc = "Testing ANOVA DE", {
  sceBatches <- runANOVA(inSCE = sceBatches,
                         class = "cell_type",
                         classGroup1 = "alpha", classGroup2 = "beta",
                         groupName1 = "a", groupName2 = "b",
                         analysisName = "aVSbANOVA")

  testthat::expect_true("diffExp" %in% names(metadata(sceBatches)))
  testthat::expect_true("aVSbANOVA" %in% names(metadata(sceBatches)$diffExp))
})

test_that(desc = "Testing Wilcoxon DE", {
  sceBatches <- runWilcox(inSCE = sceBatches,
                          class = "cell_type",
                          classGroup1 = "alpha", classGroup2 = "beta",
                          groupName1 = "a", groupName2 = "b",
                          analysisName = "aVSbWilcox")

  testthat::expect_true("diffExp" %in% names(metadata(sceBatches)))
  testthat::expect_true("aVSbWilcox" %in% names(metadata(sceBatches)$diffExp))

  # Also Plotting functions at this point
  vlcn <- plotDEGVolcano(sceBatches, "aVSbWilcox")
  testthat::expect_is(vlcn, "ggplot")

  hm <- plotDEGHeatmap(sceBatches, "aVSbWilcox",
                       minGroup1ExprPerc = NULL, maxGroup2ExprPerc = NULL)
  testthat::expect_is(hm, "Heatmap")

  pR <- plotDEGRegression(sceBatches, "aVSbWilcox")
  testthat::expect_is(pR, "ggplot")

  pV <- plotDEGViolin(sceBatches, "aVSbWilcox")
  testthat::expect_is(pV, "ggplot")
})

test_that(desc = "Testing findMarker", {
  sceBatches <- runFindMarker(inSCE = sceBatches,
                              cluster = "cell_type")
  testthat::expect_true("findMarker" %in% names(metadata(sceBatches)))

  topTable <- getFindMarkerTopTable(sceBatches, log2fcThreshold = 1,
                                    fdrThreshold = 0.05, minClustExprPerc = 0.7,
                                    maxCtrlExprPerc = 0.4, minMeanExpr = 1,
                                    topN = 10)
  testthat::expect_is(topTable, "data.frame")
  testthat::expect_named(topTable, c("Gene", "Log2_FC", "Pvalue", "FDR",
                                     "cell_type", "clusterExprPerc",
                                     "ControlExprPerc", "clusterAveExpr"))
  testthat::expect_gt(nrow(topTable), 0)

  hmFM <- plotFindMarkerHeatmap(sceBatches)
  testthat::expect_is(hmFM, "Heatmap")
})

test_that(desc = "Internal Wilcoxon test matches stats::wilcox.test", {
  set.seed(1)
  mat <- matrix(rpois(30 * 25, 2), nrow = 30,
                dimnames = list(paste0("g", 1:30), NULL))
  mat[1, ] <- 3
  mat[2, ] <- c(rep(0, 20), 1:5)
  ix1 <- 1:12
  ix2 <- 13:25
  res <- .wilcoxTest(mat, ix1, ix2, chunkSize = 7)
  expected <- apply(mat, 1, function(v) {
    p <- suppressWarnings(stats::wilcox.test(v[ix1], v[ix2], exact = FALSE,
                                             correct = TRUE)$p.value)
    if (is.na(p)) 1 else p
  })
  expect_equal(res$p.value, unname(expected))
  expect_equal(res$FDR, stats::p.adjust(unname(expected), method = "BH"))
  expect_equal(rownames(res), rownames(mat))
})

test_that(desc = "runWilcox runs without deprecations", {
  expect_no_warning(
    runWilcox(inSCE = sceBatches, class = "cell_type",
              classGroup1 = "alpha", classGroup2 = "beta",
              groupName1 = "a", groupName2 = "b",
              analysisName = "aVSbWilcox2"),
    class = "deprecatedWarning"
  )
})
