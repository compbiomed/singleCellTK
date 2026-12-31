# runScrublet() with an R stand-in for the Python module, so that these tests
# don't need Python. failOn is the number of the sample that fails (0: none).
runFakeScrublet <- function(inSCE, failOn) {
  calls <- 0
  fakeScrublet <- list(
    Scrublet = function(counts_matrix, ...) {
      calls <<- calls + 1
      if (calls == failOn) {
        stop("no variable genes in the stand-in")
      }
      n <- nrow(counts_matrix)
      list(
        scrub_doublets = function(...) {
          list(rep(calls / 10, n), rep(c(TRUE, FALSE), length.out = n))
        },
        manifold_obs_ = n
      )
    },
    get_umap = function(manifold, ...) matrix(calls, manifold, 2),
    get_tsne = function(manifold, ...) matrix(calls, manifold, 2)
  )
  local_mocked_bindings(
    scrublet = fakeScrublet,
    pkg_resources = list(require = function(...) list("stand-in")),
    .package = "singleCellTK"
  )
  local_mocked_bindings(
    py_module_available = function(...) TRUE,
    py_set_seed = function(...) NULL,
    .package = "reticulate"
  )
  suppressMessages(runScrublet(inSCE, sample = "sample"))
}

data("scExample", package = "singleCellTK")
scrubletInput <- sce[, 1:20]
scrubletInput$sample <- rep(c("one", "two"), 10)

test_that("runScrublet stores the results of each sample", {
  res <- runFakeScrublet(scrubletInput, failOn = 0)
  expect_equal(res$scrublet_score, rep(c(0.1, 0.2), 10))
  expect_setequal(names(metadata(res)$sctk$runScrublet), c("one", "two"))
  expect_equal(unname(reducedDim(res, "scrublet_UMAP")[, 1]), rep(1:2, 10))
})

test_that("runScrublet warns and changes nothing when a sample fails", {
  # Also inside a caller's tryCatch()
  expect_warning(
    res <- tryCatch(runFakeScrublet(scrubletInput, failOn = 2),
                    error = function(e) stop("the error escaped")),
    "Scrublet failed.*unchanged.*no variable genes in the stand-in"
  )
  expect_identical(res, scrubletInput)
})
