# zellkonverter turns a reducedDim with column names into a pandas table, which
# Scanpy cannot use as a representation.
context("Testing Scanpy functions on a reducedDim with column names")

namedPCA <- function(nCells = 40) {
  set.seed(1)
  counts <- matrix(rpois(30 * nCells, 5), 30, nCells,
                   dimnames = list(paste0("g", 1:30), paste0("c", 1:nCells)))
  sce <- SingleCellExperiment(list(counts = counts, log = log1p(counts)))
  pca <- prcomp(t(log1p(counts)), rank. = 6)$x
  reducedDim(sce, "named") <- pca
  colnames(pca) <- NULL
  reducedDim(sce, "plain") <- pca
  sce
}

test_that("Scanpy functions pass on a reducedDim without column names", {
  seen <- NULL
  local_mocked_bindings(py_module_available = function(module) TRUE,
                        py_set_seed = function(...) NULL,
                        .package = "reticulate")
  local_mocked_bindings(SCE2AnnData = function(sce, reducedDims, ...) {
    seen <<- reducedDim(sce, reducedDims)
    list2env(list(obs = list(), obsm = list(X_umap = matrix(0, 40, 2),
                                            X_tsne = matrix(0, 40, 2))))
  }, .package = "zellkonverter")
  nothing <- function(...) NULL
  cluster <- function(adata, key_added, ...) adata$obs[[key_added]] <- rep(0, 40)
  local_mocked_bindings(sc = list(
    pp = list(neighbors = nothing),
    tl = list(umap = nothing, tsne = nothing, leiden = cluster)
  ))

  sce <- namedPCA()
  runs <- list(
    function(x) runScanpyFindClusters(sce, "log", x, dims = 5),
    function(x) runScanpyUMAP(sce, "log", x, dims = 5),
    function(x) runScanpyUMAP(sce, NULL, x, dims = 5),
    function(x) runScanpyTSNE(sce, "log", x, dims = 5),
    function(x) runScanpyTSNE(sce, NULL, x, dims = 5)
  )
  for (run in runs) {
    res <- run("named")
    expect_null(colnames(seen))
    expect_equal(seen, reducedDim(sce, "plain"))
    # The object that is returned keeps its own names
    expect_equal(reducedDim(res, "named"), reducedDim(sce, "named"))
  }
})

test_that("column names of a reducedDim do not change Scanpy's results", {
  skip_if_not(reticulate::py_module_available("scanpy"),
              "scanpy is not available")
  sce <- namedPCA()
  embed <- function(run, x, ...) {
    res <- suppressWarnings(run(sce, "log", x, reducedDimName = "out",
                                dims = 5, ...))
    reducedDim(res, "out")
  }
  expect_equal(embed(runScanpyUMAP, "named"), embed(runScanpyUMAP, "plain"))
  expect_equal(embed(runScanpyTSNE, "named", perplexity = 5),
               embed(runScanpyTSNE, "plain", perplexity = 5))

  skip_if_not(reticulate::py_module_available("leidenalg"),
              "leidenalg is not available")
  clusters <- function(x) {
    res <- suppressWarnings(runScanpyFindClusters(sce, "log", x, dims = 5))
    res$Scanpy_leiden_1
  }
  expect_length(clusters("named"), 40)
  expect_equal(clusters("named"), clusters("plain"))
})
