# Scanpy may not be installed, so this uses stand-ins for its functions.
context("Testing the Python modules needed by runScanpyFindClusters")

test_that("runScanpyFindClusters needs only the module of its method", {
  cluster <- function(adata, key_added, ...) {
    adata$obs[[key_added]] <- rep(c("0", "1"), length.out = 6)
  }
  standIn <- list(pp = list(neighbors = function(...) NULL),
                  tl = list(louvain = cluster, leiden = cluster))
  installed <- character()
  local_mocked_bindings(sc = standIn)
  local_mocked_bindings(
    py_module_available = function(module) module %in% installed,
    py_set_seed = function(...) NULL, .package = "reticulate"
  )
  local_mocked_bindings(SCE2AnnData = function(...) {
    list2env(list(obs = list()))
  }, .package = "zellkonverter")

  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 6)))
  modules <- c(louvain = "louvain", leiden = "leidenalg")
  for (method in names(modules)) {
    other <- setdiff(names(modules), method)
    installed <- c("scanpy", modules[[method]])
    expect_no_warning(
      res <- runScanpyFindClusters(sce, useAssay = "counts", method = method,
                                   colDataName = "cluster")
    )
    expect_equal(as.character(res$cluster), rep(c("0", "1"), 3))
    expect_warning(
      res <- runScanpyFindClusters(sce, useAssay = "counts", method = other,
                                   colDataName = "cluster"),
      regexp = modules[[other]]
    )
    expect_null(res$cluster)
  }
})
