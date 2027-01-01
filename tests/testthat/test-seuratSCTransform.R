# SCTransform through runSeuratSCTransform() and runNormalization()
context("Testing Seurat SCTransform")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
# Seurat changes "_" to "-", so genes can't be matched on the original names
rownames(sce)[1:10] <- paste0("gene_", 1:10)
# SCTransform drops genes found in fewer than 5 cells. Take them from the
# start and the middle, so that results stored by position would be shifted.
lowGenes <- c(2, 5, 100)
sceLow <- sce
counts(sceLow)[lowGenes, ] <- 0
counts(sceLow)[lowGenes[3], 1:2] <- 1

.seuratSCT <- function(counts) {
  suppressMessages(suppressWarnings({
    obj <- Seurat::CreateSeuratObject(counts)
    obj <- Seurat::SCTransform(obj, verbose = FALSE)
  }))
  as.matrix(Seurat::GetAssayData(obj, assay = "SCT"))
}

test_that("runSeuratSCTransform gives the values of Seurat::SCTransform", {
  ref <- .seuratSCT(counts(sce))
  res <- runSeuratSCTransform(sce, normAssayName = "sct", verbose = FALSE)
  sct <- as.matrix(assay(res, "sct"))
  expect_equal(dim(ref), dim(sce))
  expect_equal(unname(sct), unname(ref))
  expect_equal(dimnames(sct), dimnames(sce))
})

test_that("genes dropped by SCTransform are zero and the others line up", {
  ref <- .seuratSCT(counts(sceLow))
  expect_message(
    res <- runSeuratSCTransform(sceLow, normAssayName = "sct",
                                verbose = FALSE),
    regexp = "3 gene.s. were dropped.*gene_2, gene_5"
  )
  sct <- as.matrix(assay(res, "sct"))
  expect_equal(dimnames(sct), dimnames(sceLow))
  expect_true(all(sct[lowGenes, ] == 0))
  rownames(sct) <- gsub("_", "-", rownames(sct))
  expect_setequal(rownames(ref), rownames(sct)[-lowGenes])
  expect_equal(sct[rownames(ref), ], ref)
})

test_that("SCTransform is stored as an assay under any name", {
  ref <- .seuratSCT(counts(sce))
  res <- runSeuratSCTransform(sce, verbose = FALSE)
  expect_true("SCTCounts" %in% assayNames(res))
  res <- try(runNormalization(sce, normalizationMethod = "SCTransform",
                              outAssayName = "SCTCounts", verbose = FALSE),
             silent = TRUE)
  expect_s4_class(res, "SingleCellExperiment")
  if (is(res, "SingleCellExperiment")) {
    expect_equal(unname(as.matrix(assay(res, "SCTCounts"))), unname(ref))
  }
})

test_that("a result stored by an older version doesn't hide the new one", {
  old <- sce
  altExp(old, "SCTCounts") <-
    SingleCellExperiment(list(counts = log1p(counts(sce))))
  ref <- unname(.seuratSCT(counts(sce)))
  res <- runSeuratSCTransform(old, verbose = FALSE)
  expect_equal(unname(as.matrix(expData(res, "SCTCounts"))), ref)
  res <- runNormalization(old, normalizationMethod = "SCTransform",
                          outAssayName = "SCTCounts", verbose = FALSE)
  expect_equal(unname(as.matrix(expData(res, "SCTCounts"))), ref)
})
