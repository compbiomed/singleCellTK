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
