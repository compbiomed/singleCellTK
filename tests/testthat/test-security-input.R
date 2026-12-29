# Security regression tests: user-supplied column names must never be parsed
# as R code when they are used to build model formulas or ggplot aesthetics.
#
# Column names in a SingleCellExperiment can originate from data a user
# uploads (for example a colData column chosen as a covariate or batch
# variable in the Shiny app). Before the fix, such a name was pasted into a
# formula string and handed to as.formula(); model.matrix() then evaluated
# the name, so a crafted name like "options(...)" ran as code. These tests
# pin that shut: the payload must not execute, and legitimate covariates must
# still produce the same design matrix.
library(singleCellTK)
context("Testing input-safety against code execution")

# A harmless, detectable payload. As a bare R expression this sets an option;
# as a genuine column name it is just a label. We assert the option is never
# set as a side effect.
.injPayload <- "options(sctk.injtest = 'EXECUTED')"

.clearInj <- function() {
  options(sctk.injtest = NULL)
}

test_that(".sctkSafeTerms renames payloads and preserves the design matrix", {
  .clearInj()
  on.exit(.clearInj(), add = TRUE)

  df <- data.frame(condition = factor(c("a", "a", "b", "b")),
                   x = c(1, 2, 3, 4),
                   check.names = FALSE)
  names(df)[2] <- .injPayload

  safe <- singleCellTK:::.sctkSafeTerms(df, .injPayload)

  # The dangerous name is replaced by a developer-controlled placeholder.
  testthat::expect_equal(safe$terms, ".sctkVar1")
  testthat::expect_true(".sctkVar1" %in% colnames(safe$data))
  testthat::expect_false(.injPayload %in% colnames(safe$data))

  # Building and evaluating a model from the safe names must not execute the
  # payload, yet must yield the same design matrix values as a benign column
  # holding identical values under an ordinary name. (A reference built by
  # pasting the original name into a formula would itself run the payload --
  # which is exactly the vulnerability this guards against.)
  dfBenign <- data.frame(condition = df$condition, mycov = c(1, 2, 3, 4),
                         check.names = FALSE)
  fSafe <- stats::as.formula(paste0("~condition+", safe$terms))
  mmSafe <- stats::model.matrix(fSafe, data = safe$data)
  mmRef <- stats::model.matrix(~condition + mycov, data = dfBenign)

  testthat::expect_equal(unname(mmSafe), unname(mmRef))
  testthat::expect_null(getOption("sctk.injtest"))
})

test_that(".sctkSafeTerms keeps non-syntactic names from a DataFrame", {
  df <- S4Vectors::DataFrame(condition = c("a", "b"), check.names = FALSE)
  df[[.injPayload]] <- c(1, 2)
  df[["my cov"]] <- c(3, 4)

  safe <- singleCellTK:::.sctkSafeTerms(df, c(.injPayload, "my cov"))
  testthat::expect_identical(safe$terms, c(".sctkVar1", ".sctkVar2"))
  testthat::expect_identical(safe$data$.sctkVar1, c(1, 2))
  testthat::expect_identical(safe$data$.sctkVar2, c(3, 4))
})

test_that(".sctkSafeTerms errors on an unknown column and tolerates no terms", {
  df <- data.frame(a = 1:3, check.names = FALSE)
  testthat::expect_error(singleCellTK:::.sctkSafeTerms(df, "no_such_col"))

  empty <- singleCellTK:::.sctkSafeTerms(df, NULL)
  testthat::expect_identical(empty$terms, character(0))
  testthat::expect_identical(colnames(empty$data), "a")
})

test_that("A crafted covariate name does not execute code in Limma DE", {
  .clearInj()
  on.exit(.clearInj(), add = TRUE)

  data(sceBatches, package = "singleCellTK")
  logcounts(sceBatches) <- log1p(counts(sceBatches))
  sceBatches <- subsetSCECols(sceBatches, colData = "batch == 'w'")

  # A legitimate numeric covariate carried under a malicious column name.
  cov <- as.numeric(seq_len(ncol(sceBatches)))
  cd <- SummarizedExperiment::colData(sceBatches)
  cd[[.injPayload]] <- cov
  SummarizedExperiment::colData(sceBatches) <- cd

  sceBatches <- runLimmaDE(inSCE = sceBatches,
                           class = "cell_type",
                           classGroup1 = "alpha", classGroup2 = "beta",
                           groupName1 = "a", groupName2 = "b",
                           covariates = .injPayload,
                           analysisName = "injLimma")

  # The payload must not have run, and the analysis must still complete.
  testthat::expect_null(getOption("sctk.injtest"))
  testthat::expect_true("injLimma" %in% names(metadata(sceBatches)$diffExp))
})

test_that("A crafted covariate name does not execute code in ComBat-Seq", {
  .clearInj()
  on.exit(.clearInj(), add = TRUE)

  data(sceBatches, package = "singleCellTK")
  sceBatches[[.injPayload]] <- rep(c("u", "v"), length.out = ncol(sceBatches))

  sceBatches <- runComBatSeq(sceBatches, useAssay = "counts", batch = "batch",
                             covariates = .injPayload, assayName = "injCB")

  testthat::expect_null(getOption("sctk.injtest"))
  outAssays <- SummarizedExperiment::assayNames(sceBatches)
  testthat::expect_true("injCB" %in% outAssays)
})

test_that("Local file access is off when the option or the variable says so", {
  allow <- singleCellTK:::.sctkAllowLocalFileAccess
  # Defaults: option unset (TRUE) and variable unset.
  testthat::expect_true(allow(option = TRUE, envValue = ""))
  for (v in c("true", "TRUE", "1", "yes", " on ")) {
    testthat::expect_true(allow(option = TRUE, envValue = v))
  }
  for (v in c("false", "FALSE", "0", "no", "off")) {
    testthat::expect_false(allow(option = TRUE, envValue = v))
  }
  # A value it does not recognise turns access off rather than on.
  testthat::expect_false(allow(option = TRUE, envValue = "disabled"))
  # singleCellTK(allowLocalFileAccess = FALSE) wins over the variable.
  testthat::expect_false(allow(option = FALSE, envValue = "true"))
  testthat::expect_false(allow(option = FALSE, envValue = ""))
  testthat::expect_false(allow(option = NULL, envValue = ""))
})

test_that("Local file access reads the environment variable by default", {
  old <- Sys.getenv("SCTK_ALLOW_LOCAL_FILE_ACCESS", unset = NA)
  on.exit({
    if (is.na(old)) {
      Sys.unsetenv("SCTK_ALLOW_LOCAL_FILE_ACCESS")
    } else {
      Sys.setenv(SCTK_ALLOW_LOCAL_FILE_ACCESS = old)
    }
  }, add = TRUE)

  Sys.setenv(SCTK_ALLOW_LOCAL_FILE_ACCESS = "false")
  testthat::expect_false(singleCellTK:::.sctkAllowLocalFileAccess(TRUE))
  Sys.unsetenv("SCTK_ALLOW_LOCAL_FILE_ACCESS")
  testthat::expect_true(singleCellTK:::.sctkAllowLocalFileAccess(TRUE))
})

test_that("Directory selections cannot leave the browser root", {
  resolve <- singleCellTK:::.sctkResolveDirSelection
  roots <- c(home = "~/")
  sel <- function(...) list(root = "home", path = list("", ...))

  # Ordinary selections resolve under the root.
  testthat::expect_identical(resolve(roots, sel("data", "run1")),
                             file.path("~", "data", "run1"))

  # '..' as a whole segment, inside a segment, or with either separator.
  for (bad in list(list(".."), list("../../etc"), list("./../.."),
                   list("data", "..", ".."), list("a\\..\\..\\etc"))) {
    testthat::expect_error(do.call(resolve, list(roots, do.call(sel, bad))),
                           "traversal")
  }
  # An unknown root is refused.
  testthat::expect_error(resolve(roots, list(root = "other",
                                             path = list("", "x"))))
})

test_that("Directory selections are refused when the browser is off", {
  resolve <- singleCellTK:::.sctkResolveDirSelection
  sel <- list(root = "home", path = list("", "data"))
  testthat::expect_error(resolve(c(home = "~/"), sel, allowed = FALSE),
                         "turned off")
})

test_that("Optimus index files load without unrestricted unpickling", {
  testthat::skip_if_not(reticulate::py_module_available("numpy"),
                        "numpy not available")
  numpy <- reticulate::import("numpy")
  dir <- system.file("extdata/Optimus_20x1000/call-MergeCountFiles",
                     package = "singleCellTK")
  for (f in c("sparse_counts_col_index.npy", "sparse_counts_row_index.npy")) {
    path <- file.path(dir, f)
    # The package's own example data is trusted, so a full load is the
    # reference. The shipped files are object arrays, which need unpickling.
    ref <- as.character(as.vector(numpy$load(path, allow_pickle = TRUE)))
    testthat::expect_identical(singleCellTK:::.sctkLoadNpyStrings(path), ref)
  }
})

test_that("Other harmless string .npy layouts load as before", {
  testthat::skip_if_not(reticulate::py_module_available("numpy"),
                        "numpy not available")
  numpy <- reticulate::import("numpy")
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  # An object array of numpy string scalars pickles each item through
  # numpy's scalar(); a fixed-width bytes array needs no pickle at all.
  writer <- paste(
    "def write(dir):",
    "    import os",
    "    import numpy as np",
    "    u = np.array(['AAAC', 'GGGT'])",
    "    np.save(os.path.join(dir, 'scalars.npy'),",
    "            np.array([x for x in u], dtype=object), allow_pickle=True)",
    "    np.save(os.path.join(dir, 'bytes.npy'),",
    "            np.array([b'ENSG01', b'ENSG02']))",
    sep = "\n"
  )
  py <- reticulate::py_run_string(writer, local = TRUE)
  py[["write"]](dir)
  for (f in c("scalars.npy", "bytes.npy")) {
    path <- file.path(dir, f)
    ref <- as.character(as.vector(numpy$load(path, allow_pickle = TRUE)))
    testthat::expect_identical(singleCellTK:::.sctkLoadNpyStrings(path), ref)
  }
})

test_that("A crafted .npy file is refused, not run", {
  testthat::skip_if_not(reticulate::py_module_available("numpy"),
                        "numpy not available")
  path <- tempfile(fileext = ".npy")
  on.exit(unlink(path), add = TRUE)
  # An object array whose element unpickles by calling a function. Saving it
  # here is safe; only loading it with unrestricted unpickling would run it.
  writer <- paste(
    "def write(path):",
    "    import os",
    "    import numpy as np",
    "    class Crafted:",
    "        def __reduce__(self):",
    "            return (os.putenv, ('SCTK_NPY_INJECTED', '1'))",
    "    np.save(path, np.array([Crafted()], dtype=object), allow_pickle=True)",
    sep = "\n"
  )
  py <- reticulate::py_run_string(writer, local = TRUE)
  py[["write"]](path)
  Sys.unsetenv("SCTK_NPY_INJECTED")
  testthat::expect_error(singleCellTK:::.sctkLoadNpyStrings(path), "refusing")
  testthat::expect_identical(Sys.getenv("SCTK_NPY_INJECTED", "unset"), "unset")
})

test_that("A covariate's name does not change DE results", {
  data(sceBatches, package = "singleCellTK")
  logcounts(sceBatches) <- log1p(counts(sceBatches))
  sce <- subsetSCECols(sceBatches, colData = "batch == 'w'")
  set.seed(1)
  covValues <- stats::rnorm(ncol(sce))
  # The same values under an ordinary name, under the name "condition"
  # (which the DE functions also use for the groups), and a crafted name.
  for (nm in c("othercov", "condition", .injPayload)) {
    sce[[nm]] <- covValues
  }
  args <- list(class = "cell_type", classGroup1 = "alpha",
               classGroup2 = "beta", groupName1 = "a", groupName2 = "b")
  for (fn in c("runANOVA", "runLimmaDE")) {
    res <- lapply(c("othercov", "condition", .injPayload), function(nm) {
      out <- do.call(fn, c(list(inSCE = sce, covariates = nm,
                                analysisName = "x"), args))
      metadata(out)$diffExp$x$result
    })
    testthat::expect_equal(res[[2]], res[[1]], info = fn)
    testthat::expect_equal(res[[3]], res[[1]], info = fn)
  }
})

test_that("Density plot values are not parsed as code", {
  data("scExample", package = "singleCellTK", envir = environment())
  .clearInj()
  on.exit(.clearInj(), add = TRUE)
  sce <- sce[, 1:2]
  # One cell per sample, so each panel gets a single text value.
  SummarizedExperiment::colData(sce)$crafted <- .injPayload
  plots <- tryCatch(
    plotSCEDensity(sce, slotName = "colData", itemName = "crafted",
                   sample = c("a", "b"), combinePlot = "none"),
    error = function(e) NULL
  )
  if (inherits(plots, "ggplot")) plots <- list(plots)
  # Drawing the plot is where a parsed value would run. Text cannot be
  # drawn as a density, so an error here is fine; running it is not.
  for (p in plots) try(ggplot2::ggplot_build(p), silent = TRUE)
  testthat::expect_null(getOption("sctk.injtest"))
})
