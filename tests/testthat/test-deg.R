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

# MAST on groups A and B of `cond`, returning the result table
.runSimMAST <- function(sim, ...) {
  res <- suppressMessages(
    runMAST(sim, class = "cond", classGroup1 = "A", classGroup2 = "B",
            groupName1 = "A", groupName2 = "B", analysisName = "sim",
            verbose = FALSE, ...)
  )
  metadata(res)$diffExp$sim$result
}

test_that("MAST DE stops only if covariates determine the condition", {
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
  detected <- stats::rbinom(50 * 72, 1, 0.7)
  mat <- matrix(detected * stats::rnorm(50 * 72, mean = 6), nrow = 50,
                dimnames = list(paste0("g", 1:50), paste0("c", 1:72)))
  sim <- SingleCellExperiment(list(logcounts = mat), colData = colData)
  expect_error(suppressWarnings(.runSimMAST(sim, covariates = "samp")),
               regexp = "cannot be separated from the covariates: samp")
  expect_error(suppressWarnings(
    .runSimMAST(sim, covariates = c("depth", "samp"))
  ), regexp = "cannot be separated from the covariates: depth, samp")

  # A level that no selected cell has is ignored.
  expect_no_warning(res <- .runSimMAST(sim, covariates = "batch"))
  used <- sim[, cond != "C"]
  used$batch <- droplevels(used$batch)
  expect_equal(res, .runSimMAST(used, covariates = "batch"))
  # The lab adds nothing to the batch, which does not affect the condition.
  res2 <- suppressWarnings(.runSimMAST(sim, covariates = c("batch", "lab")))
  expect_equal(res2$Pvalue[match(res$Gene, res2$Gene)], res$Pvalue,
               tolerance = 1e-4)

  # The number of detected genes separates the groups, but no covariate does.
  mat[] <- stats::rnorm(50 * 72, mean = 6)
  for (cell in 1:72) {
    genes <- sample(50, if (cond[cell] == "A") 10 else 20)
    mat[genes, cell] <- 0
  }
  assay(sim, "logcounts") <- mat
  for (covariates in list(NULL, character(0), "batch")) {
    res <- suppressWarnings(.runSimMAST(sim, covariates = covariates))
    expect_equal(nrow(res), 50)
  }
})

test_that("MAST returns a plain data.frame, like the other methods", {
  # The app picks the columns of result tables by position
  set.seed(1)
  mat <- matrix(stats::rbinom(40 * 60, 1, 0.8) * stats::rnorm(40 * 60, 6), 40,
                dimnames = list(paste0("g", 1:40), paste0("c", 1:60)))
  sim <- SingleCellExperiment(list(logcounts = mat),
                              colData = DataFrame(cond = rep(c("A", "B"), 30)))
  res <- .runSimMAST(sim)
  expect_identical(class(res), "data.frame")
  expect_identical(res[, match("Pvalue", colnames(res))], res$Pvalue)
})

# Counts-like data for MAST: groups A and B of 40 cells. Gene 1 is detected
# only in group A and gene 2 only in group B. Gene 3 is detected in one cell of
# each group. Gene 4 is high in group A and at background level in group B.
.simOnOff <- function() {
  set.seed(1)
  cond <- rep(c("A", "B"), each = 40)
  detected <- matrix(stats::rbinom(100 * 80, 1, 0.6), nrow = 100)
  mat <- detected * stats::rnorm(100 * 80, mean = 7, sd = 0.7)
  background <- detected == 0 & stats::runif(100 * 80) < 0.3
  mat[background] <- stats::runif(sum(background), 0.3, 0.8)
  dimnames(mat) <- list(paste0("g", 1:100), paste0("c", 1:80))
  mat[1, ] <- ifelse(cond == "A", 7, 0)
  mat[2, ] <- ifelse(cond == "B", 7, 0)
  mat[3, ] <- 0
  mat[3, c(1, 41)] <- 7
  mat[4, ] <- ifelse(cond == "A", 7, 0.5)
  # Not constant, since MAST needs some variation
  high <- mat[1:4, ] > 1
  mat[1:4, ][high] <- mat[1:4, ][high] + stats::rnorm(sum(high), sd = 0.3)
  SingleCellExperiment(list(logcounts = mat),
                       colData = DataFrame(cond = cond,
                                           batch = rep(c("x", "y"), 40)))
}

# The hurdle test of MAST, called directly. Returns p-values and fold changes.
.fitMAST <- function(mat, group, batch = NULL) {
  colData <- data.frame(wellKey = colnames(mat), batch = "x",
                        group = factor(group, levels = c("B", "A")),
                        detected = as.numeric(scale(colSums(mat > 0))))
  design <- ~ group + detected
  if (!is.null(batch)) {
    colData$batch <- batch
    design <- ~ group + detected + batch
  }
  sca <- suppressMessages(MAST::FromMatrix(mat, colData))
  fit <- suppressMessages(MAST::zlm(design, sca))
  res <- suppressMessages(MAST::summary(fit, doLRT = "groupA"))$datatable
  res <- as.data.frame(res[res$contrast == "groupA", ])
  res$primerid <- as.character(res$primerid)
  pvalue <- res[res$component == "H", ]
  logFC <- res[res$component == "logFC", ]
  data.frame(Pvalue = pvalue[match(rownames(mat), pvalue$primerid),
                             "Pr(>Chisq)"],
             Log2_FC = logFC$coef[match(rownames(mat), logFC$primerid)],
             row.names = rownames(mat))
}

# The values after the adaptive threshold
.thresholdMAST <- function(mat) {
  invisible(utils::capture.output(
    res <- suppressMessages(
      MAST::thresholdSCRNACountMatrix(mat, nbins = 20, min_per_bin = 30)
    )
  ))
  res$counts_threshold
}

test_that("MAST gives a fold change to genes that one group lacks", {
  sim <- .simOnOff()
  isA <- sim$cond == "A"
  # The threshold leaves gene 4 no cell in group B, and gene 3 one per group.
  thresh <- .thresholdMAST(logcounts(sim))
  expect_equal(unname(rowSums(thresh[1:4, isA] > 0)), c(40, 0, 1, 40))
  expect_equal(unname(rowSums(thresh[1:4, !isA] > 0)), c(0, 40, 1, 0))

  for (useThresh in c(FALSE, TRUE)) {
    # The values that MAST is given, and the genes that only one group has
    mat <- if (useThresh) thresh else logcounts(sim)
    filled <- if (useThresh) c("g1", "g2", "g4") else c("g1", "g2")
    means <- rowMeans(mat[, isA]) - rowMeans(mat[, !isA])
    for (covariates in list(NULL, "batch")) {
      args <- list(sim, class = "cond", classGroup1 = "A", classGroup2 = "B",
                   groupName1 = "A", groupName2 = "B", analysisName = "sim",
                   verbose = FALSE, covariates = covariates)
      # FALSE is the default.
      if (useThresh) args$useThresh <- TRUE
      expect_message(res <- do.call(runMAST, args),
                     regexp = paste("no fold change for", length(filled)))
      res <- metadata(res)$diffExp$sim$result
      rownames(res) <- res$Gene
      batch <- if (is.null(covariates)) NULL else sim$batch
      ref <- .fitMAST(mat, sim$cond, batch)[res$Gene, ]
      # Only the missing fold changes of genes in one group are filled in, with
      # the means of the values that MAST was given.
      expect_setequal(rownames(ref)[is.na(ref$Log2_FC)], c(filled, "g3"))
      ref[filled, "Log2_FC"] <- means[filled]
      expect_equal(res$Log2_FC, ref$Log2_FC)
      expect_equal(res$Pvalue, ref$Pvalue)
      expect_equal(res$FDR, stats::p.adjust(ref$Pvalue, "fdr"))
    }
    up <- .runSimMAST(sim, onlyPos = TRUE, fdrThreshold = 0.001,
                      useThresh = useThresh)
    expect_setequal(up$Gene, c("g1", "g4"))
    # Gene 4 was filled in with the values after the threshold.
    expect_equal(up$Log2_FC[up$Gene == "g4"] > 6.8, useThresh)
    markers <- suppressMessages(
      runFindMarker(sim, method = "MAST", cluster = "cond",
                    fdrThreshold = 0.001, useThresh = useThresh)
    )
    markers <- metadata(markers)$findMarker
    expect_setequal(paste(markers$Gene, markers$cond),
                    c("g1 A", "g4 A", "g2 B"))
    expect_equal(markers$Log2_FC[markers$Gene == "g4"],
                 up$Log2_FC[up$Gene == "g4"])
  }

  # Nothing to fill in, nothing to say
  expect_no_message(
    runMAST(sim[-(1:4), ], class = "cond", classGroup1 = "A",
            classGroup2 = "B", groupName1 = "A", groupName2 = "B",
            analysisName = "sim", verbose = FALSE),
    message = "no fold change"
  )
})

test_that("MAST uses its adaptive threshold only if it can", {
  sim <- .simOnOff()
  # With few genes, MAST's threshold never stops. The time limit makes a
  # regression fail instead.
  .limited <- function(...) {
    setTimeLimit(elapsed = 60, transient = TRUE)
    on.exit(setTimeLimit())
    .runSimMAST(...)
  }
  res <- try(.limited(sim[1:10, ]), silent = TRUE)
  expect_s3_class(res, "data.frame")
  expect_error(.limited(sim[1:10, ], useThresh = TRUE),
               regexp = "needs at least 30 expressed genes, but there are 10")

  # It is for expression, not for scores.
  scores <- t(logcounts(sim))
  reducedDim(sim, "scores") <- scores
  expect_error(.runSimMAST(sim, useAssay = NULL, useReducedDim = "scores",
                           useThresh = TRUE),
               regexp = "not for a reducedDim")

  # Other methods do not have this argument, and runFindMarker() ignores it.
  .markers <- function(...) {
    res <- suppressMessages(runFindMarker(sim, cluster = "cond", ...))
    metadata(res)$findMarker
  }
  expect_equal(.markers(useThresh = TRUE), .markers())
  expect_error(runDEAnalysis(sim, index1 = 1:40, groupName1 = "A",
                             groupName2 = "B", analysisName = "sim",
                             useThresh = TRUE), regexp = "unused argument")

  # MAST takes values that are not above zero as not detected, so they count as
  # zero in the fold changes that are filled in.
  negative <- sim
  logcounts(negative)[logcounts(sim) == 0] <- -20
  res <- .runSimMAST(sim)
  res2 <- .runSimMAST(negative)
  expect_equal(res2$Log2_FC[match(res$Gene, res2$Gene)], res$Log2_FC)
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

test_that("DESeq2 DE with covariates tests only the condition", {
  set.seed(1)
  # Genes 1-20 differ only by batch, genes 21-25 only by condition.
  cond <- rep(c("A", "B"), each = 30)
  batch <- rep(c("x", "y", "z"), 20)
  depth <- stats::rnorm(60)
  mu <- matrix(10, nrow = 100, ncol = 60)
  mu[1:20, batch == "y"] <- 40
  mu[21:25, cond == "A"] <- 40
  mat <- matrix(stats::rnbinom(100 * 60, mu = mu, size = 5), nrow = 100,
                dimnames = list(paste0("g", 1:100), paste0("c", 1:60)))
  sim <- SingleCellExperiment(list(counts = mat),
                              colData = DataFrame(cond = cond,
                                                  batch = factor(batch),
                                                  depth = depth))
  # Group B is the reference, so positive values are higher in group A.
  coldata <- data.frame(group = factor(cond, levels = c("B", "A")),
                        batch = factor(batch), depth = depth)
  covariates <- list(none = NULL, empty = character(0), batch = "batch",
                     depth = "depth", both = c("batch", "depth"))
  full <- list(none = ~ group, empty = ~ group, batch = ~ group + batch,
               depth = ~ group + depth, both = ~ group + batch + depth)
  reduced <- list(none = ~ 1, empty = ~ 1, batch = ~ batch, depth = ~ depth,
                  both = ~ batch + depth)
  for (i in names(full)) {
    dds <- suppressMessages(
      DESeq2::DESeqDataSetFromMatrix(mat, coldata, design = full[[i]])
    )
    # fullReduced = TRUE is a likelihood ratio test of the condition,
    # fullReduced = FALSE the Wald test that DESeq2 uses by default.
    fits <- list("TRUE" = DESeq2::DESeq(dds, test = "LRT", quiet = TRUE,
                                        reduced = reduced[[i]]),
                 "FALSE" = DESeq2::DESeq(dds, quiet = TRUE))
    for (fullReduced in c(TRUE, FALSE)) {
      info <- paste(i, fullReduced)
      res <- try(suppressMessages(
        runDESeq2(sim, class = "cond", classGroup1 = "A", classGroup2 = "B",
                  groupName1 = "A", groupName2 = "B", analysisName = "sim",
                  covariates = covariates[[i]], fullReduced = fullReduced,
                  verbose = FALSE)
      ), silent = TRUE)
      expect_s4_class(res, "SingleCellExperiment")
      if (inherits(res, "try-error")) next
      res <- metadata(res)$diffExp$sim$result
      ref <- DESeq2::results(fits[[as.character(fullReduced)]],
                             name = "group_A_vs_B", pAdjustMethod = "fdr")
      ref <- data.frame(ref)[res$Gene, c("log2FoldChange", "pvalue", "padj")]
      expect_equal(res[c("Log2_FC", "Pvalue", "FDR")], ref, info = info,
                   tolerance = 1e-4, check.attributes = FALSE)
      significant <- res[which(res$FDR < 0.001), ]
      expect_setequal(significant$Gene, paste0("g", 21:25))
      expect_true(all(significant$Log2_FC > 1), info = info)
    }
  }
  # runFindMarker() passes the covariates on.
  markers <- suppressMessages(
    runFindMarker(sim, useAssay = "counts", method = "DESeq2",
                  cluster = "cond", covariates = c("batch", "depth"),
                  fdrThreshold = 0.001)
  )
  markers <- metadata(markers)$findMarker
  expect_setequal(markers$Gene, paste0("g", 21:25))
  expect_setequal(markers$cond, "A")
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

test_that("Wilcoxon DE by index works with the default arguments", {
  alpha <- which(sceBatches$cell_type == "alpha")
  beta <- which(sceBatches$cell_type == "beta")
  .result <- function(...) {
    res <- try(runDEAnalysis(sceBatches, groupName1 = "a", groupName2 = "b",
                             analysisName = "aVSb", verbose = FALSE, ...),
               silent = TRUE)
    if (inherits(res, "try-error")) return(as.character(res))
    metadata(res)$diffExp$aVSb$result
  }
  expect_equal(.result(index1 = alpha, index2 = beta),
               .result(class = "cell_type", classGroup1 = "alpha",
                       classGroup2 = "beta"))
  # Without index2, all other cells are the control group.
  expect_equal(.result(index1 = alpha),
               .result(class = "cell_type", classGroup1 = "alpha",
                       classGroup2 = NULL))
  # Giving both ways to select cells is still an error.
  expect_error(runDEAnalysis(sceBatches, index1 = alpha, class = "cell_type"),
               regexp = "Only one of")
  expect_error(runWilcox(sceBatches, index1 = alpha, class = "cell_type"),
               regexp = "Only one of")
  expect_error(runWilcox(sceBatches, index1 = alpha, classGroup1 = "alpha"),
               regexp = "Only one of")
})

# Scores of 60 cells in three groups. Score 1 is higher in group A.
.simScores <- function(nScore, nGene) {
  set.seed(1)
  cond <- rep(c("A", "B", "C"), 20)
  scores <- abs(matrix(stats::rnorm(60 * nScore, mean = 3), nrow = 60))
  scores[cond == "A", 1] <- scores[cond == "A", 1] + 3
  dimnames(scores) <- list(paste0("c", 1:60), paste0("score", 1:nScore))
  mat <- matrix(stats::rpois(60 * nGene, 5), ncol = 60,
                dimnames = list(paste0("g", 1:nGene), rownames(scores)))
  SingleCellExperiment(list(counts = mat), colData = DataFrame(cond = cond),
                       reducedDims = list(scores = scores,
                                          signed = scores - 3))
}

.runScores <- function(inSCE, method, useReducedDim = "scores") {
  res <- suppressMessages(
    runDEAnalysis(inSCE, method = method, useReducedDim = useReducedDim,
                  class = "cond", classGroup1 = "A", classGroup2 = "B",
                  groupName1 = "A", groupName2 = "B", analysisName = "sim",
                  verbose = FALSE)
  )
  metadata(res)$diffExp$sim$result
}

test_that("Limma, ANOVA and MAST run on a reducedDim", {
  # The 20 cells of group C are not used. There are more scores than genes.
  sim <- .simScores(nScore = 40, nGene = 10)
  used <- sim$cond != "C"
  scores <- t(reducedDim(sim, "scores"))[, used]
  group <- factor(sim$cond[used], levels = c("B", "A"))
  fit <- limma::eBayes(limma::lmFit(scores, stats::model.matrix(~ group)))
  ref <- list(Limma = fit$p.value[, "groupA"],
              ANOVA = apply(scores, 1, function(score) {
                stats::anova(stats::lm(score ~ group))[1, "Pr(>F)"]
              }))
  means <- cbind(A = rowMeans(scores[, group == "A"]),
                 B = rowMeans(scores[, group == "B"]))
  for (method in c("Limma", "ANOVA", "MAST")) {
    res <- try(.runScores(sim, method), silent = TRUE)
    expect_s3_class(res, "data.frame")
    if (inherits(res, "try-error")) next
    expect_setequal(res$Gene, rownames(scores))
    expect_equal(res$group1MeanExp, unname(means[res$Gene, "A"]),
                 info = method, check.attributes = FALSE)
    expect_equal(res$group2MeanExp, unname(means[res$Gene, "B"]),
                 info = method, check.attributes = FALSE)
    expect_equal(res$Gene[which(res$FDR < 0.001)], "score1", info = method)
    if (method == "MAST") next
    expect_equal(res$Pvalue, unname(ref[[method]][res$Gene]), info = method,
                 check.attributes = FALSE)
    expect_equal(res$Log2_FC, info = method, check.attributes = FALSE,
                 unname(means[res$Gene, "A"] - means[res$Gene, "B"]))
  }
})

test_that("MAST runs on a reducedDim with few dimensions", {
  res <- try(.runScores(.simScores(nScore = 5, nGene = 10), "MAST"),
             silent = TRUE)
  expect_s3_class(res, "data.frame")
  if (inherits(res, "try-error")) return()
  expect_setequal(res$Gene, paste0("score", 1:5))
  expect_equal(res$Gene[res$FDR < 0.001], "score1")
  expect_equal(res$Log2_FC, res$group1MeanExp - res$group2MeanExp,
               tolerance = 0.01)
})

test_that("Limma keeps the name of a single dimension", {
  sim <- .simScores(nScore = 1, nGene = 10)
  res <- .runScores(sim, "Limma")
  expect_equal(res$Gene, "score1")
  means <- tapply(reducedDim(sim, "scores")[, 1], sim$cond, mean)
  expect_equal(res$Log2_FC, unname(means["A"] - means["B"]))
})

test_that("DE on a reducedDim without dimension names says what to do", {
  sim <- .simScores(nScore = 5, nGene = 10)
  unnamed <- reducedDim(sim, "scores")
  colnames(unnamed) <- NULL
  reducedDim(sim, "unnamed") <- unnamed
  for (method in c("wilcox", "Limma", "ANOVA", "MAST")) {
    expect_error(suppressWarnings(.runScores(sim, method, "unnamed")),
                 regexp = "reducedDim 'unnamed' has no column names")
  }
})

test_that("DE methods refuse a reducedDim that they cannot model", {
  sim <- .simScores(nScore = 40, nGene = 10)
  expect_error(.runScores(sim, "DESeq2"),
               regexp = "'useReducedDim' is not supported by DESeq2")
  expect_error(.runScores(sim, "MAST", "signed"),
               regexp = "MAST needs non-negative values")
})

test_that("the scale of a numeric covariate doesn't change MAST's fold changes", {
  sim <- .simOnOff()
  age <- withr::with_seed(2, sample(20:80, ncol(sim), replace = TRUE))
  run <- function(values) {
    sim$age <- values
    .runSimMAST(sim, covariates = c("age", "batch"))
  }
  res <- run(age - mean(age))
  expect_false(all(is.na(res$Log2_FC)))
  for (values in list(age, age + 1000, age - 1000)) {
    shifted <- run(values)
    shifted <- shifted[match(res$Gene, shifted$Gene), ]
    expect_equal(shifted$Log2_FC, res$Log2_FC, tolerance = 1e-5)
    expect_equal(shifted$Pvalue, res$Pvalue, tolerance = 1e-5)
  }
  # Only the cells of the two groups count, not the others
  other <- sim
  colnames(other) <- paste0("other", seq_len(ncol(other)))
  other$cond <- "C"
  other$age <- 5000
  sim$age <- age
  all <- .runSimMAST(cbind(sim, other), covariates = c("age", "batch"))
  expect_equal(all$Log2_FC[match(res$Gene, all$Gene)], res$Log2_FC,
               tolerance = 1e-5)
})

# Clear messages for input that the methods can't use (#845)

.simMarkers <- function() {
  set.seed(1)
  cond <- rep(c("A", "B", "C"), each = 20)
  mat <- matrix(stats::rpois(40 * 60, 5), nrow = 40,
                dimnames = list(paste0("g", 1:40), paste0("c", 1:60)))
  mat[1:3, cond == "A"] <- mat[1:3, cond == "A"] + 20L
  sim <- SingleCellExperiment(list(counts = mat, logcounts = log1p(mat)),
                              colData = DataFrame(cond = cond))
  sim$batch <- rep(c("x", "y"), 30)
  sim$age <- seq_len(60) / 10
  reducedDim(sim, "scores") <- t(logcounts(sim)[1:6, ])
  colnames(reducedDim(sim, "scores")) <- paste0("score", 1:6)
  sim
}

.runMethod <- function(sim, method, covariates = NULL) {
  useAssay <- if (method == "DESeq2") "counts" else "logcounts"
  res <- suppressMessages(suppressWarnings(
    runDEAnalysis(sim, method = method, useAssay = useAssay, class = "cond",
                  classGroup1 = "A", classGroup2 = "B", groupName1 = "A",
                  groupName2 = "B", analysisName = "sim", verbose = FALSE,
                  covariates = covariates)
  ))
  metadata(res)$diffExp$sim$result
}

test_that("missing values in covariates are named (#845)", {
  sim <- .simMarkers()
  sim$batch[c(1, 2, 21)] <- NA
  sim$age[30] <- NA
  for (method in c("MAST", "DESeq2", "Limma", "ANOVA")) {
    expect_error(.runMethod(sim, method, "batch"),
                 "covariate 'batch'.*3 of the selected cells")
    expect_error(.runMethod(sim, method, c("cond2", "age")), "covariates exist")
    expect_error(.runMethod(sim, method, "age"),
                 "covariate 'age'.*1 of the selected cells")
  }
  # The Wilcoxon test doesn't use covariates
  expect_equal(.runMethod(sim, "wilcox", "batch"), .runMethod(sim, "wilcox"))
  # Cells of other groups don't matter
  sim <- .simMarkers()
  expected <- .runMethod(sim, "Limma", "batch")
  sim$batch[60] <- NA
  expect_equal(.runMethod(sim, "Limma", "batch"), expected)
})

test_that("ANOVA handles covariates like Limma and MAST (#845)", {
  sim <- .simMarkers()
  expected <- .runMethod(sim, "ANOVA", "batch")
  # Level "z" is only found in the other cells, or nowhere
  sim$batch[60] <- "z"
  sim$batch <- factor(sim$batch, levels = c("v", "x", "y", "z"))
  res <- try(.runMethod(sim, "ANOVA", "batch"), silent = TRUE)
  expect_equal(res, expected)
  sim$samp <- paste0(sim$cond, rep(1:2, 30))
  expect_error(.runMethod(sim, "ANOVA", "samp"),
               "cannot be separated from the covariates: samp")
})

test_that("MAST says that it needs two expressed genes (#845)", {
  sim <- .simMarkers()
  expect_error(.runMethod(sim[1, ], "MAST"),
               "at least two expressed.*there is 1.*wilcox.*Limma.*ANOVA")
  logcounts(sim)[-1, ] <- 0
  expect_error(.runMethod(sim[1:10, ], "MAST"), "at least two expressed")
  for (method in c("wilcox", "Limma", "ANOVA")) {
    expect_equal(.runMethod(sim[1, ], method)$Gene, "g1")
  }
})

test_that("runFindMarker() returns an empty table if no gene passes (#845)", {
  sim <- .simMarkers()
  expected <- metadata(suppressMessages(runFindMarker(sim, cluster = "cond")))
  expected <- expected$findMarker
  for (args in list(list(fdrThreshold = 0), list(minMeanExpr = 1000))) {
    expect_warning(
      res <- try(suppressMessages(
        do.call(runFindMarker, c(list(sim, cluster = "cond"), args))
      ), silent = TRUE), "No marker"
    )
    expect_s4_class(res, "SingleCellExperiment")
    if (inherits(res, "try-error")) next
    markers <- metadata(res)$findMarker
    expect_equal(nrow(markers), 0)
    expect_equal(vapply(markers, class, character(1)),
                 vapply(expected, class, character(1)))
    expect_equal(nrow(getFindMarkerTopTable(res)), 0)
    expect_error(plotFindMarkerHeatmap(res), "No marker passes")
  }
  # Here, only the filters of the plot leave nothing
  res <- suppressMessages(runFindMarker(sim, cluster = "cond"))
  expect_error(plotFindMarkerHeatmap(res, minMeanExpr = 1000),
               "No marker passes")
})

test_that("runFindMarker() uses a reducedDim if it is given (#845)", {
  sim <- .simMarkers()
  expected <- suppressMessages(
    runFindMarker(sim, useAssay = NULL, useReducedDim = "scores",
                  cluster = "cond")
  )
  res <- try(suppressMessages(
    runFindMarker(sim, useReducedDim = "scores", cluster = "cond")
  ), silent = TRUE)
  expect_s4_class(res, "SingleCellExperiment")
  top <- getFindMarkerTopTable(expected, maxCtrlExprPerc = 1, topN = 10)
  expect_setequal(top$Gene, paste0("score", 1:3))
  skip_if(inherits(res, "try-error"))
  expect_equal(metadata(res)$findMarker, metadata(expected)$findMarker)
})

test_that("runFindMarker() stops if cells have no label (#845)", {
  sim <- .simMarkers()
  sim$cond[c(3, 5)] <- NA
  for (cluster in list("cond", sim$cond, factor(sim$cond))) {
    expect_error(suppressMessages(runFindMarker(sim, cluster = cluster)),
                 "'cluster'.*2 cells")
  }
})

# MAST's adaptive threshold never stops if there are too few genes (#846)
test_that("the plots with MAST's threshold stop for few genes (#846)", {
  # The time limit makes a regression fail instead of blocking the tests.
  .limited <- function(code) {
    setTimeLimit(elapsed = 60, transient = TRUE)
    on.exit(setTimeLimit())
    suppressMessages(suppressWarnings(code))
  }
  plots <- list(
    threshold = function(x) plotMASTThresholdGenes(x, doPlot = FALSE),
    violin = function(x) plotDEGViolin(x, "sim", threshP = TRUE),
    regression = function(x) plotDEGRegression(x, "sim", threshP = TRUE)
  )
  # Results with the given number of expressed genes, and two that no cell has
  simulate <- function(nGenes) {
    sim <- .simOnOff()[seq_len(nGenes + 2), ]
    logcounts(sim)[nGenes + 1:2, ] <- 0
    suppressMessages(
      runDEAnalysis(sim, method = "wilcox", class = "cond", classGroup1 = "A",
                    classGroup2 = "B", groupName1 = "A", groupName2 = "B",
                    analysisName = "sim", verbose = FALSE)
    )
  }
  enough <- simulate(30)
  few <- simulate(29)
  for (name in names(plots)) {
    expect_error(.limited(plots[[name]](few)),
                 "needs at least 30 expressed genes, but there are 29")
    res <- try(.limited(plots[[name]](enough)), silent = TRUE)
    expect_false(inherits(res, "try-error"), info = name)
  }

  scores <- .simScores(nScore = 40, nGene = 10)
  scores <- suppressMessages(
    runDEAnalysis(scores, method = "wilcox", useReducedDim = "scores",
                  class = "cond", classGroup1 = "A", classGroup2 = "B",
                  groupName1 = "A", groupName2 = "B", analysisName = "sim",
                  verbose = FALSE)
  )
  plots$threshold <- function(x) {
    plotMASTThresholdGenes(x, useAssay = "scores", doPlot = FALSE)
  }
  for (name in names(plots)) {
    expect_error(.limited(plots[[name]](scores)), "not for a reducedDim")
  }
  # expData() uses the reducedDim if an assay has the same name
  assay(scores, "scores") <- assay(scores)
  expect_error(.limited(plots$threshold(scores)), "not for a reducedDim")
})
