# Scanpy may not be installed, so stand-ins for its functions record the
# arguments they receive.
context("Testing runScanpyFindClusters")

test_that("runScanpyFindClusters passes the resolution to scanpy", {
  calls <- list()
  cluster <- function(name) {
    function(adata, key_added, ...) {
      calls[[name]] <<- list(...)
      adata$obs[[key_added]] <- rep(c("0", "1"), length.out = 6)
    }
  }
  standIn <- list(pp = list(neighbors = function(...) NULL),
                  tl = list(louvain = cluster("louvain"),
                            leiden = cluster("leiden")))
  local_mocked_bindings(sc = standIn)
  local_mocked_bindings(py_module_available = function(module) TRUE,
                        py_set_seed = function(...) NULL,
                        .package = "reticulate")
  local_mocked_bindings(SCE2AnnData = function(...) {
    list2env(list(obs = list()))
  }, .package = "zellkonverter")

  sce <- SingleCellExperiment(list(counts = matrix(1, 3, 6)))
  for (method in c("louvain", "leiden")) {
    res <- runScanpyFindClusters(sce, useAssay = "counts", method = method,
                                 resolution = 0.2)
    expect_equal(calls[[method]]$resolution, 0.2)
    expect_equal(as.character(res[[paste0("Scanpy_", method, "_0.2")]]),
                 rep(c("0", "1"), 3))
  }
})
