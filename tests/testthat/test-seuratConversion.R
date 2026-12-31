# convertSeuratToSCE()
context("Testing conversion from Seurat objects")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
rawCounts <- counts(sce)

.quiet <- function(code) suppressMessages(suppressWarnings(code))

.convert <- function(...) {
  try(.quiet(convertSeuratToSCE(...)), silent = TRUE)
}

test_that("a Seurat object with only raw counts is converted", {
  obj <- .quiet(Seurat::CreateSeuratObject(rawCounts))
  res <- .convert(obj)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  expect_equal(assayNames(res), "counts")
  expect_equal(as.matrix(counts(res)), as.matrix(rawCounts))
  expect_equal(altExpNames(res), character(0))
  # The next steps have to work without the normalized assay
  res <- .quiet(runSeuratNormalizeData(res, "counts", verbose = FALSE))
  expect_true("seuratNormData" %in% assayNames(res))
})

test_that("an empty layer is treated like a missing one", {
  skip_if(packageVersion("SeuratObject") < "5.0")
  obj <- .quiet(Seurat::CreateSeuratObject(rawCounts))
  obj@assays$RNA@layers$data <- methods::new("dgCMatrix")
  res <- .convert(obj)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  expect_equal(assayNames(res), "counts")
})

test_that("a Seurat object with normalized and scaled data keeps them", {
  obj <- .quiet({
    obj <- Seurat::CreateSeuratObject(rawCounts)
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    Seurat::ScaleData(obj, features = rownames(obj)[1:20], verbose = FALSE)
  })
  res <- .convert(obj)
  expect_equal(assayNames(res), c("counts", "seuratNormData"))
  expect_equal(as.matrix(assay(res, "seuratNormData")),
               as.matrix(Seurat::GetAssayData(obj[["RNA"]], "data")))
  expect_equal(as.matrix(assay(altExp(res, "seuratScaledData"))),
               as.matrix(Seurat::GetAssayData(obj[["RNA"]], "scale.data")))
})
