# runScrublet() with an R stand-in for the Python module, so that these tests
# don't need Python. failOn is the number of the sample that fails (0: none).
# getVersion stands in for the version lookup of Python's importlib.metadata.
# pkg_resources is missing, as with new versions of setuptools.
runFakeScrublet <- function(inSCE, failOn,
                            getVersion = function(package) "0.2.3") {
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
    pkg_resources = list(require = function(...) {
      stop("Python module pkg_resources was not found.")
    }),
    .checkPythonModule = function(...) TRUE,
    .package = "singleCellTK"
  )
  local_mocked_bindings(
    import = function(module, ...) {
      if (module != "importlib.metadata") {
        stop("no stand-in for ", module)
      }
      list(version = getVersion)
    },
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

test_that("runScrublet doesn't need pkg_resources for its version", {
  versionOf <- function(sce) {
    metadata(sce)$sctk$runScrublet$one$packageVersion
  }
  expect_no_error(res <- runFakeScrublet(scrubletInput, failOn = 0))
  expect_identical(versionOf(res), "0.2.3")
  # A version that can't be found doesn't stop the analysis
  noVersion <- function(package) stop("No package metadata was found")
  expect_no_error(
    res <- runFakeScrublet(scrubletInput, failOn = 0, getVersion = noVersion)
  )
  expect_identical(versionOf(res), NA_character_)
  expect_equal(res$scrublet_score, rep(c(0.1, 0.2), 10))
})

test_that("runScrublet warns and changes nothing if a label is missing", {
  scrubletInput$sample[1] <- NA
  expect_warning(res <- runFakeScrublet(scrubletInput, failOn = 0),
                 "Scrublet failed.*'sample' must not have missing values")
  expect_identical(res, scrubletInput)
})
