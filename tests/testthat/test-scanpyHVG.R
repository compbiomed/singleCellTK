# Scanpy may not be installed, so a stand-in calculates simple statistics that
# show which gene they belong to.
context("Testing runScanpyFindHVG")

test_that("the cell_ranger method keeps each gene's own rowData", {
  standIn <- list(pp = list(highly_variable_genes = function(adata, ...) {
    total <- rowSums(adata$counts)
    adata$var <- data.frame(means = total, dispersions = total * 10,
                            dispersions_norm = total * 100,
                            highly_variable = total > 15)
  }))
  local_mocked_bindings(sc = standIn)
  local_mocked_bindings(py_module_available = function(module) TRUE,
                        .package = "reticulate")
  local_mocked_bindings(SCE2AnnData = function(sce, X_name, ...) {
    list2env(list(counts = assay(sce, X_name), uns = list()))
  }, .package = "zellkonverter")

  # Genes aren't in alphabetical order, and "a" isn't expressed
  genes <- c("d", "a", "c", "b")
  counts <- matrix(c(4, 0, 6, 5), nrow = 4, ncol = 3,
                   dimnames = list(genes, paste0("cell", 1:3)))
  sce <- SingleCellExperiment(list(counts = counts))
  rowData(sce)$symbol <- toupper(genes)
  total <- c(12, NA, 18, 15)

  res <- runScanpyFindHVG(sce, useAssay = "counts", method = "cell_ranger")
  # Running it again must replace the statistics
  for (i in 1:2) {
    expect_equal(rownames(res), genes)
    expect_equal(rowData(res)$symbol, toupper(genes))
    expect_equal(unname(rowData(res)$means), total)
    expect_equal(unname(rowData(res)$dispersions), total * 10)
    expect_equal(unname(rowData(res)$dispersions_norm), total * 100)
    expect_equal(unname(rowData(res)$highly_variable),
                 c(FALSE, NA, TRUE, FALSE))
    expect_equal(getTopHVG(res, method = "cell_ranger", hvgNumber = 2,
                           useFeatureSubset = NULL), c("c", "b"))
    res <- runScanpyFindHVG(res, useAssay = "counts", method = "cell_ranger")
  }
  record <- metadata(res)$sctk$runFeatureSelection$cell_ranger
  expect_equal(record$useAssay, "counts")
  res <- setTopHVG(res, method = "cell_ranger", hvgNumber = 2,
                   featureSubsetName = "top")
  expect_no_error(top <- getTopHVG(res, useFeatureSubset = "top"))
  expect_equal(top, c("c", "b"))
})

# An altExp with fewer genes than the main object, in another order (#851)
.withAltExp <- function() {
  genes <- paste0("g", 1:8)
  counts <- matrix(c(4, 0, 6, 5, 1, 9, 2, 7), nrow = 8, ncol = 3,
                   dimnames = list(genes, paste0("cell", 1:3)))
  sce <- SingleCellExperiment(list(counts = counts))
  altExp(sce, "subset") <- SingleCellExperiment(
    list(counts = counts[c(7, 2, 6, 3, 1), ])
  )
  sce
}

test_that("altExp = TRUE gives the results of the altExp (#851)", {
  standIn <- list(pp = list(highly_variable_genes = function(adata, ...) {
    total <- rowSums(adata$counts)
    adata$var <- data.frame(means = total, dispersions = total * 10,
                            dispersions_norm = total * 100,
                            highly_variable = total > 15)
  }))
  local_mocked_bindings(sc = standIn)
  local_mocked_bindings(py_module_available = function(module) TRUE,
                        .package = "reticulate")
  local_mocked_bindings(SCE2AnnData = function(sce, X_name, ...) {
    list2env(list(counts = assay(sce, X_name), uns = list()))
  }, .package = "zellkonverter")

  sce <- .withAltExp()
  for (method in c("seurat", "cell_ranger")) {
    res <- try(runScanpyFindHVG(sce, useAssay = "counts", method = method,
                                altExp = TRUE, altExpName = "subset"),
               silent = TRUE)
    expect_s4_class(res, "SingleCellExperiment")
    if (inherits(res, "try-error")) next
    alt <- altExp(res, "subset")
    expect_equal(alt, runScanpyFindHVG(altExp(sce, "subset"), method = method,
                                       useAssay = "counts"))
    # "g2", the second gene here, isn't expressed
    total <- c(6, if (method == "seurat") 0 else NA, 27, 18, 12)
    expect_equal(unname(rowData(alt)$means), total)
    expect_equal(getTopHVG(alt, method = method, hvgNumber = 2,
                           useFeatureSubset = NULL), c("g6", "g3"))
    altExp(res, "subset") <- altExp(sce, "subset")
    expect_equal(res, sce)
  }
  expect_error(runScanpyFindHVG(sce, useAssay = "counts", altExp = TRUE,
                                altExpName = "other"),
               "'other'.*not found.*subset")
  expect_error(runScanpyFindHVG(sce, useAssay = "counts", altExp = TRUE,
                                altExpName = NULL),
               "not found.*subset")
})

test_that("altExp = TRUE works with Scanpy (#851)", {
  skip_if_not(reticulate::py_module_available("scanpy"),
              "Scanpy is not available")
  data("scExample", package = "singleCellTK", envir = environment())
  sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
  sce <- scaterlogNormCounts(sce, "logcounts")
  altExp(sce, "subset") <- SingleCellExperiment(
    assays(sce)["logcounts"]
  )[150:1, ]
  for (method in c("seurat", "cell_ranger")) {
    res <- try(runScanpyFindHVG(sce, useAssay = "logcounts", method = method,
                                hvgNumber = 20, altExp = TRUE,
                                altExpName = "subset"), silent = TRUE)
    expect_s4_class(res, "SingleCellExperiment")
    if (inherits(res, "try-error")) next
    stats <- rowData(altExp(res, "subset"))
    expect_equal(sum(stats$highly_variable, na.rm = TRUE), 20)
    expect_gt(stats::cor(stats$means, rowMeans(assay(altExp(res, "subset"))),
                         method = "spearman", use = "complete.obs"), 0.9)
    expect_equal(rowData(res), rowData(sce))
  }
})
