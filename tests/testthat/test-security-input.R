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
