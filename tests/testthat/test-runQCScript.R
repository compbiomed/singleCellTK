# The command-line QC pipeline, exec/SCTK_runQC.R (#853). These tests run parts
# of the script, because the whole pipeline needs Scrublet and takes long.
scriptPath <- system.file("exec", "SCTK_runQC.R", package = "singleCellTK")
script <- parse(scriptPath, keep.source = FALSE)

# The first top-level expression of the script that starts with `start`
scriptPart <- function(start) {
  code <- vapply(script, function(x) deparse(x)[1], character(1))
  found <- which(startsWith(code, start))
  expect_gt(length(found), 0)
  script[[found[1]]]
}

test_that("the script's --help needs neither Python nor Scrublet", {
  skip_if_not_installed("optparse")
  out <- withr::with_envvar(
    c(RETICULATE_PYTHON = file.path(tempdir(), "no-python"),
      R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
    suppressWarnings(
      system2(file.path(R.home("bin"), "Rscript"),
              c("--vanilla", shQuote(scriptPath), "--help"),
              stdout = TRUE, stderr = TRUE)
    )
  )
  expect_null(attr(out, "status"))
  expect_match(out, "--splitSample", all = FALSE)
})

test_that("the script needs Scrublet only if it analyzes cells", {
  checkScrublet <- eval(scriptPart(".checkScrublet <- "))
  found <- FALSE
  local_mocked_bindings(py_module_available = function(module) found,
                        .package = "reticulate")
  expect_no_error(checkScrublet("Droplet", FALSE))
  message <- "pip install --user scrublet"
  expect_error(checkScrublet("Droplet", TRUE), message)
  expect_error(checkScrublet("Both", FALSE), message)
  expect_error(checkScrublet("Cell", FALSE), message)
  found <- TRUE
  expect_no_error(checkScrublet("Cell", FALSE))
})

test_that("the script stops if R packages are missing", {
  checkPackages <- eval(scriptPart(".checkPackages <- "))
  environment(checkPackages) <- list2env(list(
    requireNamespace = function(package, ...) package == "stats"
  ))
  expect_no_error(checkPackages("stats"))
  expect_error(checkPackages(c("stats", "missing1", "missing2")),
               'BiocManager::install(c("missing1", "missing2"))', fixed = TRUE)
  # and never installs them
  expect_no_match(
    grep("stop|\"", deparse(script), value = TRUE, invert = TRUE),
    "install.packages(", fixed = TRUE
  )
})

# Runs the last part of the script, which exports one sample without splitting,
# and returns the metadata of the exported objects
exportedMetadata <- function(dataType) {
  counts <- matrix(1, 2, 2, dimnames = list(c("g1", "g2"), c("c1", "c2")))
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  S4Vectors::metadata(sce) <- list(
    scDblFinder.threshold = 0.4, assayType = "tags",
    sctk = list(runBarcodeRankDrops = list(all_cells = list()))
  )
  exported <- list()
  env <- list2env(list(
    split = FALSE, sample = "S1", samplename = "S1", dataType = dataType,
    detectCell = TRUE, formats = "SCE", QCReport = FALSE, directory = tempdir(),
    dropletSCE_list = list(S1 = sce), cellSCE_list = list(S1 = sce),
    cellSCE = sce, mergedFilteredSCE = sce,
    exportSCE = function(inSCE, type, ...) {
      exported[[type]] <<- S4Vectors::metadata(inSCE)
    },
    getSceParams = function(...) NULL,
    sampleSummaryStats = function(inSCE, ...) inSCE,
    getSampleSummaryStatsTable = function(...) NULL,
    write.csv = function(...) NULL
  ), parent = environment())
  suppressWarnings(eval(scriptPart("if (!isTRUE(split))"), env))
  exported
}

test_that("one sample's metadata gets its name for every data type", {
  for (dataType in c("Cell", "Both", "Droplet")) {
    cells <- exportedMetadata(dataType)$Cells
    expect_equal(cells$scDblFinder.threshold, list(S1 = 0.4))
    expect_equal(cells$assayType, "tags")
  }
})
