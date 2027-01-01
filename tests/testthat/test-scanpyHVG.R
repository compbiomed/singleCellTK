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
