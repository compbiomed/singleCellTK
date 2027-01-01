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

test_that("vst gives the same results with altExp = TRUE (#825)", {
  ref <- .findHVG(sce, "counts", "vst")
  res <- try(suppressMessages(
    runSeuratFindHVG(sce, method = "vst", hvgNumber = 50, altExp = TRUE,
                     verbose = FALSE)
  ), silent = TRUE)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  expect_equal(rowData(res), rowData(ref))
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

test_that("running a method again replaces the results of the first run", {
  # Reversing the genes gives an assay with different variable genes
  other <- sce
  for (name in c("counts", "seuratNormData")) {
    reversed <- assay(sce, name)[rev(seq_len(nrow(sce))), ]
    rownames(reversed) <- rownames(sce)
    assay(other, paste0(name, "Reversed")) <- reversed
  }
  for (method in c("vst", names(dispersionMethods))) {
    useAssay <- if (method == "vst") "counts" else "seuratNormData"
    first <- .findHVG(other, useAssay, method)
    fresh <- .findHVG(other, paste0(useAssay, "Reversed"), method)
    again <- .findHVG(first, paste0(useAssay, "Reversed"), method)
    stored <- metadata(fresh)$sctk$runFeatureSelection[[method]]$rowData
    expect_false(identical(rowData(first)$hvf, rowData(fresh)$hvf))
    expect_equal(rowData(again)[stored], rowData(fresh)[stored])
    expect_equal(rowData(again)$hvf, rowData(fresh)$hvf)
  }
})

test_that("dispersion methods accept a sparse DelayedArray assay", {
  delayed <- sce
  assay(delayed, "seuratNormData") <-
    DelayedArray::DelayedArray(assay(sce, "seuratNormData"))
  assay(delayed, "counts") <- DelayedArray::DelayedArray(counts(sce))
  for (method in names(dispersionMethods)) {
    res <- try(.findHVG(delayed, "seuratNormData", method), silent = TRUE)
    expect_s4_class(res, "SingleCellExperiment")
    if (is(res, "SingleCellExperiment")) {
      expect_equal(rowData(res)$hvf,
                   rowData(.findHVG(sce, "seuratNormData", method))$hvf)
    }
    expect_error(.findHVG(delayed, "counts", method),
                 regexp = "log-normalized")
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

# Runs the code behind one button of the app. It is taken from server.R, since
# the whole server needs every tab's inputs and packages to start. Functions
# that only update the page or run Celda are replaced.
.clickButton <- function(button, inputs) {
  shinyDir <- system.file("shiny", package = "singleCellTK")
  env <- new.env(parent = asNamespace("singleCellTK"))
  sys.source(file.path(shinyDir, "helpers.R"), envir = env)
  doNothing <- function(...) NULL
  for (name in c("removeTab", "appendTab", "updateCollapse", "renderPlotly",
                 "updateNumericInput", "recursiveSplitModule", "modsplit")) {
    env[[name]] <- doNothing
  }
  env$selectFeatures <- celda::selectFeatures
  env$withConsoleMsgRedirect <- function(expr, msg) expr
  handler <- NULL
  findHandler <- function(code) {
    if (identical(code[[1]], quote(observeEvent)) &&
          identical(code[[2]], call("$", quote(input), as.name(button)))) {
      handler <<- code
    }
    for (part in Filter(is.call, as.list(code))) findHandler(part)
  }
  for (code in Filter(is.call, as.list(parse(file.path(shinyDir,
                                                       "server.R"))))) {
    findHandler(code)
  }
  result <- NULL
  server <- function(input, output, session) {
    start <- sce
    metadata(start)$sctk$seuratUseAssay <- "counts"
    vals <- shiny::reactiveValues(counts = start)
    env$observeEvent <- shiny::observeEvent
    env$req <- shiny::req
    for (name in c("input", "output", "session", "vals")) {
      env[[name]] <- get(name)
    }
    eval(handler, env)
  }
  suppressMessages(suppressWarnings(shiny::testServer(server, {
    do.call(session$setInputs, inputs)
    do.call(session$setInputs, stats::setNames(list(1), button))
    result <<- vals$counts
  })))
  result
}

test_that("the Celda and Seurat tabs give the same genes as Seurat", {
  skip_if(packageVersion("SeuratObject") < "5.0")
  for (method in c("vst", names(dispersionMethods))) {
    celdaTab <- .clickButton("celdamodsplit", list(
      celdafeatureselect = "SeuratFindHVG", celdaassayselect = "counts",
      celdaseurathvgmethod = method, celdafeaturenum = 50,
      celdarowcountsmin = 1, celdacolcountsmin = 1,
      celdaLinit = 3, celdaLmax = 5
    ))
    seuratTab <- .clickButton("find_hvg_button", list(
      hvg_method = method, hvg_no_features = "50", hvg_no_features_view = 10
    ))
    genes <- .seuratReference(method)$genes
    for (res in list(celdaTab, seuratTab)) {
      hvg <- rownames(res)[rowData(res)$hvf]
      expect_setequal(gsub("_", "-", hvg), genes)
    }
  }
})
