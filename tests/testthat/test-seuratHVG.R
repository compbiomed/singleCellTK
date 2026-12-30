# Variable feature selection with Seurat: runSeuratFindHVG(), the list of
# genes shown on the Seurat tab, and how the Shiny app picks the assay.
context("Testing Seurat variable feature selection")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
sce <- suppressMessages(runSeuratNormalizeData(sce, useAssay = "counts",
                                               verbose = FALSE))

.findHVG <- function(inSCE, useAssay, method) {
  suppressMessages(suppressWarnings(
    runSeuratFindHVG(inSCE, useAssay = useAssay, method = method,
                     hvgNumber = 50, verbose = FALSE)
  ))
}

# The same analysis run with Seurat alone, starting from the raw counts.
.seuratReference <- function(method) {
  suppressMessages(suppressWarnings({
    obj <- Seurat::CreateSeuratObject(counts(sce))
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, selection.method = method,
                                        nfeatures = 50, verbose = FALSE)
    list(info = Seurat::HVFInfo(obj, method = method),
         genes = Seurat::VariableFeatures(obj))
  }))
}

.expectDispersionMetrics <- function(res, method, prefix) {
  ref <- .seuratReference(method)
  metrics <- rowData(res)[paste0(prefix, c("mean", "dispersion",
                                           "dispersionScaled"))]
  expect_equal(unname(as.list(metrics)), unname(as.list(ref$info)))
  hvg <- rownames(res)[rowData(res)$hvf]
  expect_setequal(gsub("_", "-", hvg), ref$genes)
}

dispersionMethods <- c(
  dispersion = "seurat_variableFeatures_dispersion_",
  mean.var.plot = "seurat_variableFeatures_mvp_"
)

test_that("dispersion methods match Seurat on a new object", {
  skip_if(packageVersion("SeuratObject") < "5.0")
  for (method in names(dispersionMethods)) {
    res <- try(.findHVG(sce, "seuratNormData", method), silent = TRUE)
    expect_s4_class(res, "SingleCellExperiment")
    if (is(res, "SingleCellExperiment")) {
      .expectDispersionMetrics(res, method, dispersionMethods[[method]])
    }
  }
})

test_that("dispersion methods do not reuse the results of an earlier vst", {
  skip_if(packageVersion("SeuratObject") < "5.0")
  afterVst <- .findHVG(sce, "counts", "vst")
  for (method in names(dispersionMethods)) {
    res <- .findHVG(afterVst, "seuratNormData", method)
    .expectDispersionMetrics(res, method, dispersionMethods[[method]])
  }
})

test_that("vst matches Seurat run on the raw counts", {
  skip_if(packageVersion("SeuratObject") < "5.0")
  ref <- .seuratReference("vst")
  res <- .findHVG(sce, "counts", "vst")
  metrics <- rowData(res)
  expect_equal(unname(metrics$seurat_variableFeatures_vst_mean),
               ref$info$mean)
  expect_equal(
    unname(metrics$seurat_variableFeatures_vst_varianceStandardized),
    ref$info$variance.standardized
  )
  expect_setequal(gsub("_", "-", rownames(res)[metrics$hvf]), ref$genes)
})

test_that("dispersion methods reject an assay that is not log-normalized", {
  tooLarge <- sce
  assay(tooLarge, "scaled") <- assay(sce, "counts") * 1.5
  for (method in names(dispersionMethods)) {
    expect_error(.findHVG(sce, "counts", method),
                 regexp = "'useAssay'.*log-normalized.*'counts'")
    expect_error(.findHVG(tooLarge, "scaled", method),
                 regexp = "'useAssay'.*log-normalized.*'scaled'")
  }
})

test_that("getTopHVG returns only genes when fewer qualify than requested", {
  # mean.var.plot selects by cutoffs, so it can find fewer than hvgNumber
  res <- .findHVG(sce, "seuratNormData", "mean.var.plot")
  nSelected <- sum(rowData(res)$hvf)
  expect_lt(nSelected, 50)
  ranked <- getTopHVG(res, "mean.var.plot", hvgNumber = 50,
                      useFeatureSubset = NULL)
  expect_false(anyNA(ranked))
  expect_length(ranked, nSelected)
  expect_equal(metadata(res)$sctk$featureSubsets$hvf$number, nSelected)
  # Genes without a scaled dispersion don't take up places in the ranking
  expect_equal(getTopHVG(res, "mean.var.plot", hvgNumber = nSelected - 1,
                         useFeatureSubset = NULL),
               head(ranked, nSelected - 1))
  stored <- getTopHVG(res, "mean.var.plot", hvgNumber = 500,
                      useFeatureSubset = "hvf")
  expect_setequal(stored, ranked)
})

test_that("the Seurat tab lists the top variable genes", {
  res <- .findHVG(sce, "counts", "vst")
  top <- head(getSeuratVariableFeatures(res), 10)
  expect_false(identical(top, head(rownames(res), 10)))
  expect_equal(.seuratGetVariableFeatures(res, 10), top)
  expect_length(.seuratGetVariableFeatures(res, 1000), 50)
  # Nothing to list before variable genes have been selected
  expect_length(.seuratGetVariableFeatures(sce, 10), 0)
})

test_that("the Shiny app uses raw counts for vst only", {
  shinyEnv <- new.env(parent = asNamespace("singleCellTK"))
  sys.source(system.file("shiny", "helpers.R", package = "singleCellTK"),
             envir = shinyEnv)
  expect_equal(shinyEnv$.seuratHVGAssay("vst", "counts"), "counts")
  for (method in c("vst", names(dispersionMethods))) {
    useAssay <- shinyEnv$.seuratHVGAssay(method, "counts")
    res <- .findHVG(sce, useAssay, method)
    skip_if(packageVersion("SeuratObject") < "5.0")
    expect_setequal(gsub("_", "-", rownames(res)[rowData(res)$hvf]),
                    .seuratReference(method)$genes)
  }
})
