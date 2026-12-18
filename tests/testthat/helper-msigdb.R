# Since msigdbr 24.1.0, the MSigDB gene sets are not in the package: they
# are downloaded from Zenodo the first time they are used. Skip tests that
# need them when that download isn't possible (no network, or Zenodo
# refusing the machine, as it did for a Bioconductor builder in
# December 2026).
skipIfNoMSigDB <- function() {
  problem <- tryCatch({
    msigdbr::msigdbr_collections()
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(problem)) {
    testthat::skip(paste("MSigDB gene sets could not be downloaded:",
                         problem))
  }
}
