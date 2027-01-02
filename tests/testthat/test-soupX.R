library(singleCellTK)
context("Testing SoupX clustering")

set.seed(1)
nGenes <- 600
nCells <- 300
means <- rep(1, nGenes)
counts <- matrix(rpois(nGenes * nCells, 1), nrow = nGenes,
                 dimnames = list(paste0("g", seq_len(nGenes)),
                                 paste0("c", seq_len(nCells))))
groups <- rep(1:3, each = nCells / 3)
for (g in 1:3) {
  markers <- ((g - 1) * 50 + 1):(g * 50)
  counts[markers, groups == g] <- rpois(50 * sum(groups == g), 15)
}

test_that("quick clustering for SoupX recovers groups without deprecations", {
  expect_no_warning(cl <- .quickClusterRNA(counts),
                    class = "deprecatedWarning")
  expect_s3_class(cl, "factor")
  expect_length(cl, nCells)
  expect_true(all(table(cl) >= 100))
  ari <- bluster::pairwiseRand(groups, as.integer(cl), mode = "index")
  expect_gt(ari, 0.95)
})

test_that("quick clustering for SoupX stops on too few cells", {
  expect_error(.quickClusterRNA(counts[, 1:50]),
               "at least 100 cells.*Supply cluster labels")
})

test_that("small clusters merge into the neighbor that best keeps modularity", {
  g <- igraph::make_graph(c(1, 2, 2, 3, 3, 1, 4, 5, 5, 6, 6, 4, 3, 7),
                          directed = FALSE)
  igraph::E(g)$weight <- 1
  merged <- .mergeSmallClusters(g, c(1, 1, 1, 2, 2, 2, 3), minSize = 2)
  expect_equal(merged, c(1L, 1L, 1L, 2L, 2L, 2L, 1L))
})

# Counts for four cell groups with known markers plus ambient RNA, on which
# SoupX finds marker genes
simulateSoup <- function(n, prefix, seed) {
  withr::with_seed(seed, {
    group <- rep(1:4, length.out = n)
    expected <- matrix(0.5, 600, n)
    for (k in 1:4) {
      markers <- ((k - 1) * 12 + 1):(k * 12)
      expected[markers, ] <- 0
      expected[markers, group == k] <- 20
    }
    soup <- rowSums(expected) / sum(expected)
    lambda <- expected + 0.03 * outer(soup, colSums(expected))
    mat <- matrix(rpois(length(lambda), lambda), 600,
                  dimnames = list(paste0("g", 1:600),
                                  paste0(prefix, seq_len(n))))
  })
  sce <- SingleCellExperiment::SingleCellExperiment(
    list(counts = methods::as(mat, "CsparseMatrix"))
  )
  sce$sample <- prefix
  sce$group <- paste0("k", group)
  sce
}

test_that("SoupX explains that it needs at least two clusters", {
  small <- simulateSoup(120, "B", 2)
  soupXDefaults <- as.list(formals(runSoupX))
  runOne <- function(...) {
    args <- list(inSCE = small, reducedDimName = "SoupX_UMAP_",
                 contaminationRange = c(0.01, 0.8),
                 adjustMethod = "subtraction", ...)
    others <- setdiff(names(formals(.SoupXOneBatch)), names(args))
    suppressWarnings(suppressMessages(
      do.call(.SoupXOneBatch, c(args, soupXDefaults[others]))
    ))
  }
  # Automatic clustering merges clusters below 100 cells into one
  expect_error(runOne(cluster = NULL), "at least two cell clusters")
  expect_error(runOne(cluster = rep("all", 120)), "at least two cell clusters")
})

quietly <- function(expr) suppressWarnings(suppressMessages(expr))

# Runs expr and collects the warnings that mention SoupX. Others come from
# SoupX's own use of deprecated Matrix arguments.
soupXWarnings <- function(expr) {
  found <- character()
  value <- withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      if (grepl("^SoupX", conditionMessage(w))) {
        found <<- c(found, conditionMessage(w))
      }
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = found)
}

# Three samples with their cells interleaved. "clusters" has a single label in
# sample B, on which SoupX fails; "group" works in all of them.
threeSamples <- cbind(simulateSoup(80, "A", 1), simulateSoup(60, "B", 2),
                      simulateSoup(80, "C", 3))
threeSamples <- threeSamples[, withr::with_seed(9, sample(220))]
threeSamples$clusters <- ifelse(threeSamples$sample == "B", "k1",
                                threeSamples$group)

test_that("runSoupX skips a failing sample and keeps the others", {
  res <- soupXWarnings(
    runSoupX(threeSamples, sample = "sample", cluster = "clusters")
  )
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "'B'.*at least two cell clusters.*uncorrected")

  sce <- res$value
  isB <- sce$sample == "B"
  expect_identical(as.matrix(assay(sce, "SoupX")[, isB]),
                   as.matrix(counts(sce)[, isB]))
  expect_true(all(is.na(sce$soupX_contamination[isB])))
  expect_true(all(is.na(sce$soupX_nUMIs[isB])))
  expect_true(all(is.na(sce$soupX_clusters[isB])))
  expect_setequal(names(getSoupX(sce)), c("A", "C"))
  expect_setequal(reducedDimNames(sce), c("SoupX_UMAP_A", "SoupX_UMAP_C"))

  # Each good sample gets what it gets when it is run alone
  for (s in c("A", "C")) {
    isS <- threeSamples$sample == s
    alone <- quietly(runSoupX(threeSamples[, isS], cluster = "clusters"))
    expect_equal(assay(sce, "SoupX")[, isS], assay(alone, "SoupX"))
    expect_gt(sum(counts(sce)[, isS]) - sum(assay(sce, "SoupX")[, isS]), 0)
    expect_equal(sce$soupX_contamination[isS], alone$soupX_contamination)
    expect_equal(sce$soupX_nUMIs[isS], unname(colSums(counts(alone))))
  }
})

test_that("runSoupX removes older results of a sample that now fails", {
  first <- quietly(runSoupX(threeSamples, sample = "sample",
                            cluster = "group"))
  expect_setequal(names(getSoupX(first)), c("A", "B", "C"))
  again <- quietly(runSoupX(first, sample = "sample", cluster = "clusters"))
  expect_setequal(names(getSoupX(again)), c("A", "C"))
  expect_false("SoupX_UMAP_B" %in% reducedDimNames(again))
  expect_false(any(grepl("^soupX_B_", names(rowData(again)))))
  expect_true(all(is.na(again$soupX_contamination[again$sample == "B"])))

  # If every sample fails, nothing is touched
  first$single <- "k1"
  failed <- soupXWarnings(
    runSoupX(first, sample = "sample", cluster = "single")
  )
  expect_identical(failed$value, first)
})

# Names of the rowData columns with the results of a run
soupXColumns <- function(sce) {
  grep("^soupX", names(rowData(sce)), value = TRUE)
}

test_that("runSoupX removes the results of other sample labels (#844)", {
  threeSamples$pair <- ifelse(threeSamples$sample == "A", "P1", "P2")
  run <- function(sce, ...) quietly(runSoupX(sce, cluster = "group", ...))
  first <- run(threeSamples, sample = "sample")
  # Results with a background are separate, and users have their own embeddings
  rowData(first)$soupX_bg_A_est <- 1
  umap <- reducedDim(first, "SoupX_UMAP_A")
  reducedDim(first, "SoupX_bg_UMAP_A") <- umap
  reducedDim(first, "SoupX_UMAP_mine") <- umap
  getSoupX(first, sampleID = "A", background = TRUE) <- list(rho = 0.1)

  second <- run(first, sample = "pair")
  expect_setequal(names(getSoupX(second)), c("P1", "P2"))
  expect_setequal(reducedDimNames(second),
                  c("SoupX_UMAP_P1", "SoupX_UMAP_P2", "SoupX_UMAP_mine",
                    "SoupX_bg_UMAP_A"))
  expect_setequal(soupXColumns(second),
                  c("soupX_bg_A_est", "soupX_P1_est", "soupX_P1_counts",
                    "soupX_P2_est", "soupX_P2_counts"))
  expect_named(getSoupX(second, background = TRUE), "A")
  alone <- run(threeSamples, sample = "pair")
  expect_equal(assay(second, "SoupX"), assay(alone, "SoupX"))

  # combineSCE() gives the results the names of the objects
  isA <- threeSamples$sample == "A"
  combined <- quietly(combineSCE(list(
    o1 = run(threeSamples[, isA], sample = "sample"),
    o2 = run(threeSamples[, !isA], sample = "sample")
  )))
  expect_setequal(names(getSoupX(combined)), c("o1", "o2_B", "o2_C"))
  second <- run(combined, sample = "pair")
  expect_setequal(reducedDimNames(second), c("SoupX_UMAP_P1", "SoupX_UMAP_P2"))
  expect_length(soupXColumns(second), 4)
})

test_that("getSoupX() keeps the two kinds of results apart (#844)", {
  sce <- threeSamples
  getSoupX(sce, sampleID = "A", background = TRUE) <- list(rho = 0.1)
  expect_error(getSoupX(sce), "No result from 'SoupX' is found")
  getSoupX(sce, sampleID = "B") <- list(rho = 0.2)
  expect_named(getSoupX(sce), "B")
  expect_named(getSoupX(sce, background = TRUE), "A")
})

test_that("runSoupX keeps embeddings with other names (#844)", {
  threeSamples$pair <- ifelse(threeSamples$sample == "A", "P1", "P2")
  run <- function(sce, ...) quietly(runSoupX(sce, cluster = "group", ...))
  first <- run(threeSamples, sample = "sample", reducedDimName = "other_")
  # Not from runSoupX(), although it could have this name
  reducedDim(first, "SoupX_UMAP_A") <- reducedDim(first, "other_A")
  second <- run(first, sample = "pair")
  expect_setequal(reducedDimNames(second),
                  c("other_A", "other_B", "other_C", "SoupX_UMAP_A",
                    "SoupX_UMAP_P1", "SoupX_UMAP_P2"))
  expect_length(soupXColumns(second), 4)
})

test_that("runSoupX with a background also skips a failing sample", {
  # Droplets that contain only ambient RNA
  cells <- as.matrix(counts(threeSamples))
  soup <- rowSums(cells) / sum(cells)
  empty <- withr::with_seed(4, matrix(rpois(600 * 100, 20 * soup), 600))
  dimnames(empty) <- list(rownames(cells), paste0("empty", 1:100))
  background <- methods::as(cbind(cells, empty), "CsparseMatrix")

  first <- quietly(runSoupX(threeSamples, sample = "sample",
                            cluster = "group", background = background))
  expect_setequal(names(getSoupX(first, background = TRUE)),
                  c("A", "B", "C"))
  res <- soupXWarnings(runSoupX(first, sample = "sample",
                                cluster = "clusters",
                                background = background))
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "'B'.*'SoupX_bg' are uncorrected")
  sce <- res$value
  isB <- sce$sample == "B"
  expect_setequal(names(getSoupX(sce, background = TRUE)), c("A", "C"))
  expect_false(any(grepl("^soupX_bg_B_", names(rowData(sce)))))
  expect_true(all(is.na(sce$soupX_bg_contamination[isB])))
  expect_identical(as.matrix(assay(sce, "SoupX_bg")[, isB]),
                   as.matrix(counts(sce)[, isB]))
  expect_equal(assay(sce, "SoupX_bg")[, !isB],
               assay(first, "SoupX_bg")[, !isB])
})

test_that("runSoupX warns and changes nothing when every sample fails", {
  threeSamples$single <- "k1"
  # Also inside a caller's tryCatch(), where the error used to escape
  res <- tryCatch(
    soupXWarnings(runSoupX(threeSamples, cluster = "single")),
    error = function(e) stop("the error escaped: ", conditionMessage(e))
  )
  expect_identical(res$value, threeSamples)
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "unchanged.*at least two cell clusters")
  expect_no_match(res$warnings, "uncorrected")

  qc <- tryCatch(
    soupXWarnings(runCellQC(threeSamples, algorithms = c("cxds", "soupX"),
                            paramsList = list(soupX = list(
                              cluster = "single"
                            )))),
    error = function(e) stop("the error escaped: ", conditionMessage(e))
  )
  expect_length(qc$warnings, 1)
  expect_true("scds_cxds_score" %in% names(colData(qc$value)))
})

test_that("runCellQC keeps the other results when runSoupX stops", {
  sce <- threeSamples[-1, ]
  res <- soupXWarnings(
    runCellQC(sce, algorithms = c("QCMetrics", "soupX", "soupX_bg"),
              background = threeSamples,
              paramsList = list(soupX = list(cluster = "missing")))
  )
  expect_length(res$warnings, 2)
  expect_match(res$warnings[1], "'soupX': .*'cluster'")
  expect_match(res$warnings[2], "'soupX_bg': .*the same features")
  expect_equal(res$value$total, unname(colSums(counts(sce))))
  expect_identical(assayNames(res$value), "counts")

  # The results of SoupX without a background are kept too
  res <- soupXWarnings(
    runCellQC(threeSamples, algorithms = c("soupX", "soupX_bg"),
              background = sce,
              paramsList = list(soupX = list(cluster = "group")))
  )
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "'soupX_bg': .*the same features")
  expect_identical(assayNames(res$value), c("counts", "SoupX"))
})

test_that("runSoupX uses a cluster vector and any type of sample label", {
  expected <- quietly(runSoupX(threeSamples, sample = "sample",
                               cluster = "group"))
  byVector <- quietly(runSoupX(threeSamples, sample = "sample",
                               cluster = threeSamples$group))
  expect_true("SoupX" %in% assayNames(byVector))
  expect_equal(assay(byVector, "SoupX"), assay(expected, "SoupX"))

  # Labels that are not 1, 2, 3, so they can't work as list positions
  numeric <- c(A = 10, B = 2, C = 30)[threeSamples$sample]
  byNumber <- quietly(runSoupX(threeSamples, sample = unname(numeric),
                               cluster = "group"))
  expect_equal(assay(byNumber, "SoupX"), assay(expected, "SoupX"))
  expect_setequal(names(getSoupX(byNumber)), c("10", "2", "30"))
})

test_that("runSoupX corrects a dense count matrix", {
  one <- threeSamples[, threeSamples$sample == "A"]
  dense <- one
  counts(dense) <- as.matrix(counts(dense))
  expected <- quietly(runSoupX(one, cluster = "group"))
  result <- quietly(runSoupX(dense, cluster = "group"))
  expect_true("SoupX" %in% assayNames(result))
  expect_equal(as.matrix(assay(result, "SoupX")),
               as.matrix(assay(expected, "SoupX")))
})

test_that("runSoupX stops on invalid arguments", {
  run <- function(...) quietly(runSoupX(threeSamples, ...))
  expect_error(run(useAssay = "missing"), "'useAssay'")
  expect_error(run(cluster = "missing"), "'cluster'")
  expect_error(run(cluster = c("k1", "k2")), "'cluster'")
  expect_error(run(background = threeSamples, bgAssayName = "missing"),
               "'bgAssayName'")
  sameFeatures <- "'background' must have the same features"
  expect_error(run(background = threeSamples[-1, ]), sameFeatures)
  background <- as.matrix(counts(threeSamples))
  expect_error(run(background = unname(background)), sameFeatures)
  missingName <- background
  rownames(missingName)[1] <- NA
  expect_error(run(background = missingName), sameFeatures)
  expect_error(run(background = background[, 1]), "a numeric matrix")
  asText <- background
  storage.mode(asText) <- "character"
  expect_error(run(background = asText), "a numeric matrix")
  withNA <- threeSamples$sample
  withNA[1] <- NA
  expect_error(run(sample = withNA, cluster = "group"), "'sample'")
  expect_error(run(sample = "sample", background = threeSamples,
                   bgBatch = withNA, cluster = "group"), "'bgBatch'")
})

test_that("plotSoupXResults works without 'sample'", {
  one <- threeSamples[, threeSamples$sample == "A"]
  sce <- quietly(runSoupX(one, cluster = "group"))
  plots <- quietly(plotSoupXResults(sce, combinePlot = "none"))
  # The clusters and five markers
  expect_length(plots, 6)
  clusterPlot <- plots$scatter_soupXClusters
  expect_equal(as.character(clusterPlot$data$color), one$group)
  expect_s3_class(quietly(plotSoupXResults(sce)), "ggplot")

  bySample <- quietly(runSoupX(one, sample = "sample", cluster = "group"))
  expect_error(plotSoupXResults(bySample), "Supply 'sample'")
})

test_that("plotSoupXResults splits a run without 'sample' by sample", {
  sce <- quietly(runSoupX(threeSamples, cluster = "group"))
  plots <- quietly(
    plotSoupXResults(sce, sample = "sample", combinePlot = "none")
  )
  expect_setequal(names(plots$Sample), c("A", "B", "C"))
  umap <- reducedDim(sce, "SoupX_UMAP_all_cells")
  for (s in c("A", "B", "C")) {
    clusterPlot <- plots$Sample[[s]]$scatter_soupXClusters
    isS <- sce$sample == s
    expect_equal(as.character(clusterPlot$data$color), sce$group[isS])
    expect_equal(unname(clusterPlot$data[[1]]), unname(umap[isS, 1]))
  }
})

test_that("plotSoupXResults plots the other samples when one was skipped", {
  sce <- quietly(runSoupX(threeSamples, sample = "sample",
                          cluster = "clusters"))
  plotSoupX <- function(...) {
    soupXWarnings(plotSoupXResults(..., sample = "sample"))
  }
  res <- plotSoupX(sce, combinePlot = "none")
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "no results for.*'B'")
  expect_setequal(names(res$value$Sample), c("A", "C"))
  expect_equal(lengths(res$value$Sample, use.names = FALSE), c(6, 6))

  res <- plotSoupX(sce, combinePlot = "sample")
  expect_setequal(names(res$value$Sample), c("A", "C"))
  res <- plotSoupX(sce, combinePlot = "all")
  expect_s3_class(res$value, "ggplot")
  expect_length(res$warnings, 1)

  # With one sample left, the plots are still stored under its name
  noC <- sce[, sce$sample != "C"]
  for (combinePlot in c("none", "sample")) {
    res <- plotSoupX(noC, combinePlot = combinePlot)
    expect_named(res$value, "Sample")
    expect_named(res$value$Sample, "A")
  }
})

test_that("plotSoupXResults stops when it has nothing to plot", {
  sce <- quietly(runSoupX(threeSamples, sample = "sample",
                          cluster = "clusters"))
  onlyB <- sce[, sce$sample == "B"]
  expect_error(plotSoupXResults(onlyB, sample = "sample"), "not found.*B")

  # Objects from earlier versions can also hold an older run on all cells
  getSoupX(sce, sampleID = "all_cells") <- getSoupX(sce, sampleID = "A")[[1]]
  onlyB <- sce[, sce$sample == "B"]
  expect_error(plotSoupXResults(onlyB, sample = "sample"), "not found.*B")
  expect_error(plotSoupXResults(sce), "Supply 'sample'")
  res <- soupXWarnings(
    plotSoupXResults(sce, sample = "sample", combinePlot = "none")
  )
  expect_match(res$warnings, "'B'")
  expect_setequal(names(res$value$Sample), c("A", "C"))
})

test_that("plotSoupXResults stops on missing sample labels", {
  one <- threeSamples[, threeSamples$sample == "A"]
  sce <- quietly(runSoupX(one, cluster = "group"))
  sce$sample[1] <- NA
  expect_error(plotSoupXResults(sce, sample = "sample"), "'sample'")
})

test_that("SoupX results can be set with a number as the sample label", {
  sce <- threeSamples
  getSoupX(sce, sampleID = 2) <- list(rho = 0.1)
  expect_named(getSoupX(sce), "2")
  expect_equal(getSoupX(sce, sampleID = 2)[["2"]]$rho, 0.1)
})

test_that("plotSoupXResults uses a cluster vector and any sample label", {
  # As a factor or number, these labels are not in the order of the results
  labels <- c(A = 3, B = 2, C = 1)[threeSamples$sample]
  threeSamples$number <- unname(labels)
  threeSamples$factor <- factor(labels, levels = 0:3)
  sce <- quietly(runSoupX(threeSamples, sample = "number",
                          cluster = threeSamples$group))
  for (column in c("number", "factor")) {
    plots <- quietly(
      plotSoupXResults(sce, sample = column, combinePlot = "none")
    )
    expect_setequal(names(plots$Sample), c("1", "2", "3"))
    for (s in c("1", "2", "3")) {
      isS <- sce$number == s
      clusterPlot <- plots$Sample[[s]]$scatter_soupXClusters
      expect_equal(as.character(clusterPlot$data$color),
                   paste0(s, "-", sce$group[isS]))
      markers <- getSoupX(sce, sampleID = sce$factor[isS][1])[[1]]$markersUsed
      expect_true(all(names(plots$Sample[[s]])[-1] %in% markers$gene))
    }
  }
})
