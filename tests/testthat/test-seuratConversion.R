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

# Genes found in too few cells, which SCTransform drops
lowCounts <- rawCounts
lowCounts[c(2, 5, 100), ] <- 0
sctObject <- .quiet({
  obj <- Seurat::CreateSeuratObject(lowCounts)
  obj <- Seurat::SCTransform(obj, verbose = FALSE)
  Seurat::RunPCA(obj, npcs = 15, verbose = FALSE)
})

.expectLayers <- function(sce, assay) {
  ref <- lapply(c(counts = "counts", data = "data"), function(layer) {
    as.matrix(Seurat::GetAssayData(assay, layer))
  })
  expect_equal(as.matrix(counts(sce)), ref$counts)
  expect_equal(as.matrix(assay(sce, "seuratNormData")), ref$data)
}

test_that("useAssay selects the assay to convert (#785)", {
  res <- .convert(sctObject, useAssay = "SCT")
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  expect_equal(nrow(res), nrow(rawCounts) - 3)
  .expectLayers(res, sctObject[["SCT"]])
  expect_equal(as.matrix(assay(altExp(res, "seuratScaledData"))),
               as.matrix(Seurat::GetAssayData(sctObject[["SCT"]],
                                              "scale.data")))
  expect_setequal(getSeuratVariableFeatures(res),
                  Seurat::VariableFeatures(sctObject[["SCT"]]))
})

test_that("a converted assay can be used for further Seurat steps", {
  # The PCA was made by Seurat on the assay "SCT"
  for (useAssay in c("SCT", "RNA")) {
    res <- .convert(sctObject, useAssay = useAssay)
    expect_s4_class(res, "SingleCellExperiment")
    skip_if_not(is(res, "SingleCellExperiment"))
    back <- .quiet(try(convertSCEToSeurat(res), silent = TRUE))
    expect_s4_class(back, "Seurat")
    expect_equal(dim(back), dim(res))
    expect_setequal(
      as.character(Seurat::VariableFeatures(back)),
      as.character(Seurat::VariableFeatures(sctObject[[useAssay]]))
    )
    expect_equal(unname(Seurat::Embeddings(back, "pca")),
                 unname(Seurat::Embeddings(sctObject, "pca")))
    clustered <- .quiet(try(runSeuratFindClusters(res), silent = TRUE))
    expect_s4_class(clustered, "SingleCellExperiment")
    hvg <- .quiet(try(runSeuratFindHVG(res, hvgNumber = 50), silent = TRUE))
    expect_s4_class(hvg, "SingleCellExperiment")
  }
})

test_that("the variable features of an imported object are used for a PCA", {
  obj <- .quiet({
    obj <- Seurat::CreateSeuratObject(rawCounts)
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, nfeatures = 50, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    Seurat::RunPCA(obj, npcs = 5, verbose = FALSE)
  })
  res <- .quiet(runSeuratPCA(.convert(obj), useFeatureSubset = NULL, nPCs = 5,
                             verbose = FALSE))
  # The PCA is approximate and depends a little on the order of the genes
  expect_equal(unname(abs(reducedDim(res, "seuratPCA"))),
               unname(abs(Seurat::Embeddings(obj, "pca"))), tolerance = 1e-3)
})

test_that("RNA is converted by default and the others are named", {
  obj <- .quiet({
    obj <- Seurat::CreateSeuratObject(rawCounts[1:5, ], assay = "ADT")
    obj[["RNA"]] <- Seurat::CreateAssayObject(rawCounts)
    Seurat::NormalizeData(obj, assay = "RNA", verbose = FALSE)
  })
  expect_equal(names(obj@assays), c("ADT", "RNA"))
  res <- .convert(obj)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  .expectLayers(res, obj[["RNA"]])
  expect_message(convertSeuratToSCE(obj), "'RNA'.* 'ADT'.*useAssay")
})

test_that("an object without an assay called RNA is converted", {
  obj <- .quiet(Seurat::NormalizeData(
    Seurat::CreateSeuratObject(rawCounts, assay = "Spatial"), verbose = FALSE
  ))
  res <- .convert(obj)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  .expectLayers(res, obj[["Spatial"]])
  expect_equal(dim(.quiet(convertSCEToSeurat(res))), dim(obj))
})

test_that("assays that can't be converted give a clear error", {
  obj <- .quiet(Seurat::NormalizeData(Seurat::CreateSeuratObject(rawCounts),
                                      verbose = FALSE))
  expect_error(convertSeuratToSCE(obj, useAssay = "SCT"),
               "'useAssay'.*'SCT'.*RNA")

  noCounts <- obj
  .quiet(noCounts[["integrated"]] <- Seurat::CreateAssayObject(
    data = as.matrix(Seurat::GetAssayData(obj[["RNA"]], "data"))
  ))
  expect_error(suppressMessages(
    convertSeuratToSCE(noCounts, useAssay = "integrated")
  ), "'integrated' has no counts")

  skip_if(packageVersion("SeuratObject") < "5.0")
  obj$batch <- rep(c("b1", "b2"), length.out = ncol(obj))
  obj[["RNA"]] <- .quiet(split(obj[["RNA"]], f = obj$batch))
  expect_error(convertSeuratToSCE(obj), "split.*JoinLayers")
  oneBatch <- .quiet(subset(obj, cells = colnames(obj)[obj$batch == "b1"]))
  expect_error(convertSeuratToSCE(oneBatch), "split.*JoinLayers")
})
