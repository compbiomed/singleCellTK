# SeuratObject 5 can hold the new "Assay5" class and the older "Assay" class.
# It creates the older one if an option is set, as it does itself when an older
# Seurat is loaded. Both have to give the same results.
context("Testing Seurat functions with both assay classes")

skip_if(packageVersion("SeuratObject") < "5.0")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
rownames(sce)[1:10] <- paste0("gene_", 1:10)

.quiet <- function(code) suppressMessages(suppressWarnings(code))

.withAssayClass <- function(version, code) {
  .quiet(withr::with_options(list(Seurat.object.assay.version = version),
                             code))
}

.runWorkflow <- function(inSCE) {
  res <- runSeuratNormalizeData(inSCE, "counts", verbose = FALSE)
  res <- .seuratInvalidate(res)
  for (method in c("dispersion", "mean.var.plot", "vst")) {
    useAssay <- if (method == "vst") "counts" else "seuratNormData"
    res <- runSeuratFindHVG(res, useAssay = useAssay, method = method,
                            hvgNumber = 50, verbose = FALSE)
  }
  res <- runSeuratScaleData(res, verbose = FALSE)
  # NULL: use the variable features stored in the Seurat object
  res <- runSeuratPCA(res, useFeatureSubset = NULL, verbose = FALSE)
  res <- runSeuratFindClusters(res, verbose = FALSE)
  res <- runSeuratUMAP(res, verbose = FALSE)
  runSeuratFindMarkers(res, allGroup = "type", verbose = FALSE)
}

.assayClass <- function(inSCE) {
  class(metadata(inSCE)$seurat$obj[["RNA"]])[1]
}

new <- .withAssayClass("v5", .runWorkflow(sce))
old <- .withAssayClass("v3", try(.runWorkflow(sce), silent = TRUE))

test_that("the Seurat workflow gives the same results with both classes", {
  expect_equal(.assayClass(new), "Assay5")
  expect_s4_class(old, "SingleCellExperiment")
  skip_if_not(is(old, "SingleCellExperiment"))
  expect_equal(.assayClass(old), "Assay")
  expect_equal(assay(old, "seuratNormData"), assay(new, "seuratNormData"))
  stored <- c("hvf", grep("^seurat_variableFeatures",
                          colnames(rowData(new)), value = TRUE))
  expect_length(stored, 9)
  for (name in stored) {
    expect_equal(unname(rowData(old)[[name]]), unname(rowData(new)[[name]]))
  }
  expect_equal(getSeuratVariableFeatures(old), getSeuratVariableFeatures(new))
  scaled <- lapply(list(old, new), function(x) {
    assay(altExp(x, "seuratScaledData"))
  })
  expect_equal(scaled[[1]][rownames(scaled[[2]]), ], scaled[[2]])
  expect_equal(reducedDims(old), reducedDims(new))
  expect_equal(old$Seurat_louvain_Resolution0.8,
               new$Seurat_louvain_Resolution0.8)
  expect_equal(metadata(old)$seuratMarkers, metadata(new)$seuratMarkers)
  expect_s3_class(.withAssayClass("v3", plotSeuratHVG(old)), "ggplot")
})

test_that("results stored with one class can be used with the other", {
  skip_if_not(is(old, "SingleCellExperiment"))
  genes <- getSeuratVariableFeatures(new)
  results <- list(v5 = old, v3 = new)
  for (version in names(results)) {
    obj <- .withAssayClass(version, convertSCEToSeurat(results[[version]]))
    expect_setequal(Seurat::VariableFeatures(obj), genes)
    res <- .withAssayClass(version, runSeuratPCA(
      results[[version]], useFeatureSubset = NULL, verbose = FALSE
    ))
    expect_equal(abs(reducedDim(res, "seuratPCA")[, 1:5]),
                 abs(reducedDim(new, "seuratPCA")[, 1:5]))
  }
})

test_that("SCTransform and convertSeuratToSCE work with the older class", {
  expected <- .withAssayClass("v5", runSeuratSCTransform(sce, "sct",
                                                         verbose = FALSE))
  res <- .withAssayClass("v3", try(
    runSeuratSCTransform(sce, "sct", verbose = FALSE), silent = TRUE
  ))
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  expect_equal(assay(res, "sct"), assay(expected, "sct"))

  obj <- .withAssayClass("v3", {
    obj <- Seurat::CreateSeuratObject(counts(sce))
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    Seurat::ScaleData(obj, features = rownames(obj)[1:20], verbose = FALSE)
  })
  res <- .quiet(try(convertSeuratToSCE(obj), silent = TRUE))
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  expect_equal(unname(as.matrix(counts(res))), unname(as.matrix(counts(sce))))
  expect_equal(unname(assay(res, "seuratNormData")),
               unname(assay(new, "seuratNormData")))
  expect_equal(nrow(altExp(res, "seuratScaledData")), 20)
})

test_that("gene names that Seurat has to change don't lose or mix up genes", {
  renamed <- sce
  # Seurat changes "|" too, and the last two get the same name
  rownames(renamed)[11:14] <- c("a|11", "b|12", "same_name", "same-name")
  for (version in c("v5", "v3")) {
    res <- .withAssayClass(version, try({
      res <- runSeuratNormalizeData(renamed, "counts", verbose = FALSE)
      runSeuratFindHVG(res, hvgNumber = 50, verbose = FALSE)
    }, silent = TRUE))
    expect_s4_class(res, "SingleCellExperiment")
    if (is(res, "SingleCellExperiment")) {
      expect_equal(unname(assay(res, "seuratNormData")),
                   unname(assay(new, "seuratNormData")))
      expect_equal(rowData(res)$hvf, rowData(new)$hvf)
      obj <- .withAssayClass(version, convertSCEToSeurat(
        res, normAssay = "seuratNormData"
      ))
      expect_equal(unname(Seurat::GetAssayData(obj[["RNA"]], "data")),
                   unname(assay(new, "seuratNormData")))
    }
  }
})

test_that("all assays of a converted object have the same class", {
  assay(sce, "decontXcounts") <- counts(sce)
  for (version in c("v5", "v3")) {
    obj <- .withAssayClass(version,
                           convertSCEToSeurat(sce, copyDecontX = TRUE))
    expect_equal(class(obj[["decontXcounts"]]), class(obj[["RNA"]]))
  }
})

test_that("convertSeuratToSCE rejects an object that isn't from Seurat", {
  expect_error(convertSeuratToSCE(sce), "Seurat.*SingleCellExperiment")
})
