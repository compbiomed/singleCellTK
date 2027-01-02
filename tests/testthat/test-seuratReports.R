# Templates of the Seurat reports
context("Testing the Seurat report templates")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")

.quiet <- function(code) suppressMessages(suppressWarnings(code))

# Knits the feature selection template, which reads its input from variables.
# Returns the object that the report stores, and the text.
.knitFeatureSelection <- function(inSCE, forceRun, runHVG = TRUE) {
  template <- system.file("rmarkdown/seurat/reportSeuratFeatureSelection.Rmd",
                          package = "singleCellTK")
  withr::local_dir(withr::local_tempdir())
  env <- new.env(parent = asNamespace("singleCellTK"))
  env$params <- list(authors = NULL, subtitle = NULL)
  env$data <- inSCE
  env$forceRun <- forceRun
  env$runHVG <- runHVG
  env$plotHVG <- TRUE
  env$variable.features <- 50
  env$showSession <- FALSE
  # An error in a chunk would only be printed in the report otherwise
  oldOptions <- knitr::opts_chunk$get()
  withr::defer(knitr::opts_chunk$restore(oldOptions))
  knitr::opts_chunk$set(error = FALSE, dpi = 30)
  .quiet(knitr::knit(template, output = "report.md", envir = env,
                     quiet = TRUE))
  list(sce = env$data, text = paste(readLines("report.md"), collapse = "\n"))
}

.genes <- function(inSCE) as.character(getSeuratVariableFeatures(inSCE))

.params <- function(inSCE) metadata(inSCE)$seurat$sctk$report$hvgParams

test_that("the report keeps the variable genes that were chosen (#849)", {
  versions <- if (packageVersion("SeuratObject") < "5.0") "v3" else
    c("v5", "v3")
  for (version in versions) {
    withr::local_options(Seurat.object.assay.version = version)
    normalized <- .quiet(runSeuratNormalizeData(sce, "counts"))
    chosen <- .quiet(runSeuratFindHVG(normalized, "seuratNormData",
                                      method = "dispersion", hvgNumber = 8))
    expect_length(.genes(chosen), 8)
    expected <- .genes(.quiet(runSeuratFindHVG(normalized, "counts",
                                               hvgNumber = 50)))

    for (args in list(list(forceRun = FALSE),
                      list(forceRun = FALSE, runHVG = FALSE),
                      list(forceRun = TRUE, runHVG = FALSE))) {
      res <- try(do.call(.knitFeatureSelection, c(list(chosen), args)),
                 silent = TRUE)
      expect_type(res, "list")
      if (inherits(res, "try-error")) next
      expect_equal(.genes(res$sce), .genes(chosen))
      # The app reads these
      expect_equal(.params(res$sce)$hvgNumber, 8)
      expect_equal(.params(res$sce)$labelPoints, 8)
      expect_match(res$text, "'*8*' variable genes that were selected before",
                   fixed = TRUE)
      expect_false(grepl("*vst*", res$text, fixed = TRUE))
    }

    # Genes are selected if there are none, or if both arguments ask for it
    runs <- list(list(normalized, forceRun = FALSE),
                 list(normalized, forceRun = FALSE, runHVG = FALSE),
                 list(chosen, forceRun = TRUE))
    for (args in runs) {
      res <- try(do.call(.knitFeatureSelection, args), silent = TRUE)
      expect_type(res, "list")
      if (inherits(res, "try-error")) next
      expect_equal(.genes(res$sce), expected)
      expect_equal(.params(res$sce)[c("method", "hvgNumber", "labelPoints")],
                   list(method = "vst", hvgNumber = 50, labelPoints = 10))
      expect_match(res$text, "'*50*' top variable genes", fixed = TRUE)
    }
  }
})

test_that("the report keeps imported genes that can't be plotted (#849)", {
  obj <- .quiet(Seurat::NormalizeData(Seurat::CreateSeuratObject(counts(sce)),
                                      verbose = FALSE))
  Seurat::VariableFeatures(obj) <- rownames(obj)[5:16]
  imported <- .quiet(convertSeuratToSCE(obj))
  expect_error(.quiet(plotSeuratHVG(imported)))
  res <- try(.knitFeatureSelection(imported, forceRun = FALSE), silent = TRUE)
  expect_type(res, "list")
  skip_if(inherits(res, "try-error"))
  expect_equal(.genes(res$sce), rownames(obj)[5:16])
  expect_match(res$text, "variable genes are not plotted")
})
