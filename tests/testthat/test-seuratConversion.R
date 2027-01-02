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

# An altExp as input of convertSCEToSeurat() (#841)

.layer <- function(obj, layer) {
  as.matrix(Seurat::GetAssayData(obj[["RNA"]], layer))
}

# Genes in another order than in the main object, each with its own value
.withAltExp <- function(genes, values = seq_along(genes), assayName = "alt") {
  mat <- matrix(values, length(genes), ncol(sce),
                dimnames = list(genes, colnames(sce)))
  assays <- stats::setNames(list(mat), assayName)
  altExp(sce, "alt") <- SingleCellExperiment(assays)
  sce
}

.assayVersions <- if (packageVersion("SeuratObject") < "5.0") "v3" else
  c("v3", "v5")

test_that("the values of an altExp are used (#841)", {
  values <- stats::setNames(seq_len(nrow(sce)) / 10, rownames(sce))
  input <- .withAltExp(rev(rownames(sce)), rev(values))
  other <- .withAltExp(rev(rownames(sce)), rev(values), assayName = "other")
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    for (x in list(input, other)) {
      obj <- .quiet(convertSCEToSeurat(x, normAssay = "alt"))
      expect_equal(unname(.layer(obj, "data")[, 1]), unname(values))
      obj <- .quiet(convertSCEToSeurat(x, scaledAssay = "alt"))
      scaled <- .layer(obj, "scale.data")
      expect_equal(dim(scaled), dim(sce))
      skip_if_not(identical(dim(scaled), dim(sce)))
      expect_equal(unname(scaled[rownames(obj), ][, 1]), unname(values))
      obj <- .quiet(convertSCEToSeurat(x, countsAssay = "alt"))
      expect_equal(unname(.layer(obj, "counts")[, 1]), unname(values))
    }
  }
})

test_that("an assay is used before an altExp of the same name", {
  x <- .withAltExp(rownames(sce))
  assay(x, "alt", withDimnames = FALSE) <- as.matrix(counts(sce)) + 1
  obj <- .quiet(convertSCEToSeurat(x, normAssay = "alt"))
  expect_equal(unname(.layer(obj, "data")), unname(as.matrix(assay(x, "alt"))))
})

test_that("an altExp with some of the genes is used or reported (#841)", {
  genes <- rownames(sce)[c(30, 3, 12)]
  x <- .withAltExp(genes)
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    obj <- .quiet(convertSCEToSeurat(x, scaledAssay = "alt"))
    scaled <- .layer(obj, "scale.data")
    expect_equal(nrow(scaled), 3)
    skip_if_not(nrow(scaled) == 3)
    expect_setequal(rownames(scaled), genes)
    expect_equal(unname(scaled[genes, 1]), 1:3)
    expect_error(convertSCEToSeurat(x, countsAssay = "alt"),
                 paste(nrow(sce) - 3, "of the", nrow(sce), "genes"))
    expect_warning(obj <- convertSCEToSeurat(x, normAssay = "alt"),
                   "'alt'.*not used")
    expect_equal(.layer(obj, "data"),
                 .layer(.quiet(convertSCEToSeurat(sce)), "data"))
  }
})

test_that("genes that the object doesn't have give a clear error (#841)", {
  x <- .withAltExp(c(rownames(sce)[1:3], "unknownGene"))
  for (argument in c("countsAssay", "normAssay", "scaledAssay")) {
    args <- stats::setNames(list(x, "alt"), c("inSCE", argument))
    expect_error(.quiet(do.call(convertSCEToSeurat, args)), "unknownGene")
  }
})

test_that("the name of a reducedDim gives a clear error (#841)", {
  x <- sce
  reducedDim(x, "PCA") <- matrix(0, ncol(sce), 2)
  for (argument in c("countsAssay", "normAssay", "scaledAssay")) {
    args <- stats::setNames(list(x, "PCA"), c("inSCE", argument))
    expect_error(.quiet(do.call(convertSCEToSeurat, args)),
                 "'PCA' is a reducedDim")
  }
})

test_that("genes of an altExp can have Seurat's names (#841)", {
  renamed <- sce
  rownames(renamed)[1:4] <- c("A_1", "A-1", "B|2", "C_3")
  seuratNames <- .seuratGeneNames(renamed)
  for (genes in list(rownames(renamed), seuratNames)) {
    x <- renamed
    mat <- matrix(seq_along(genes), length(genes), ncol(x),
                  dimnames = list(genes, colnames(x)))
    altExp(x, "alt") <- SingleCellExperiment(list(counts = mat[nrow(x):1, ]))
    obj <- .quiet(convertSCEToSeurat(x, normAssay = "alt"))
    expect_equal(unname(.layer(obj, "data")[, 1]), seq_len(nrow(x)))
    # The scaled data of runSeuratScaleData() have only the variable genes
    altExp(x, "alt") <- SingleCellExperiment(list(counts = mat[c(4, 3, 1), ]))
    obj <- .quiet(convertSCEToSeurat(x, scaledAssay = "alt"))
    scaled <- .layer(obj, "scale.data")
    expect_equal(nrow(scaled), 3)
    skip_if_not(nrow(scaled) == 3)
    expect_equal(unname(scaled[seuratNames[c(1, 3, 4)], 1]), c(1, 3, 4))
  }
  # "A-1" is the second gene here, but the first one for Seurat
  mat <- mat["A-1", , drop = FALSE]
  altExp(x, "alt") <- SingleCellExperiment(list(counts = mat))
  expect_error(.quiet(convertSCEToSeurat(x, scaledAssay = "alt")),
               "more than one gene.*A-1")
})

test_that("raw counts in an altExp are normalized before scaling (#841)", {
  x <- sce
  altExp(x, "raw") <- SingleCellExperiment(list(counts = counts(sce)[200:1, ]))
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    expected <- .quiet(runSeuratScaleData(x, "counts", verbose = FALSE))
    expect_message(
      res <- suppressWarnings(runSeuratScaleData(x, "raw", verbose = FALSE)),
      "looks like raw"
    )
    expect_equal(assay(altExp(res, "seuratScaledData")),
                 assay(altExp(expected, "seuratScaledData")))
  }
  expect_error(.quiet(runSeuratFindHVG(x, "raw", method = "dispersion")),
               "log-normalized")
})

test_that("the default input of runSeuratICA() fits 'scale' (#841)", {
  x <- .quiet({
    x <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
    x <- runSeuratFindHVG(x, "counts", hvgNumber = 50, verbose = FALSE)
    runSeuratScaleData(x, verbose = FALSE)
  })
  expect_no_warning(res <- suppressMessages(runSeuratICA(x, nics = 5)),
                    message = "not used")
  params <- metadata(res)$sctk$runDimReduce$reddim$seuratICA
  expect_equal(params$useAssay, "seuratNormData")
  res <- try(.quiet(runSeuratICA(x, nics = 5, scale = FALSE)), silent = TRUE)
  expect_s4_class(res, "SingleCellExperiment")
})
