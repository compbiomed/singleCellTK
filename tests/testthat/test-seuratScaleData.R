# runSeuratScaleData() must log-normalize its input exactly once
context("Testing Seurat scaling")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
rownames(sce)[1:10] <- paste0("gene_", 1:10)
sce <- suppressMessages(
  runSeuratNormalizeData(sce, useAssay = "counts", verbose = FALSE)
)
sce <- suppressMessages(
  runSeuratFindHVG(sce, useAssay = "counts", hvgNumber = 50, verbose = FALSE)
)

# The same steps run with Seurat alone
.seuratScaled <- function(counts) {
  suppressMessages(suppressWarnings({
    obj <- Seurat::CreateSeuratObject(counts)
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, features = getSeuratVariableFeatures(sce),
                             verbose = FALSE)
  }))
  as.matrix(Seurat::GetAssayData(obj[["RNA"]], "scale.data"))
}

.expectScaled <- function(res, ref) {
  scaled <- as.matrix(assay(altExp(res, "seuratScaledData")))
  expect_setequal(rownames(scaled), rownames(ref))
  expect_equal(unname(scaled[rownames(ref), ]), unname(ref))
}

test_that("a normalized assay is scaled without normalizing it again", {
  res <- runSeuratScaleData(sce, useAssay = "seuratNormData",
                            verbose = FALSE)
  .expectScaled(res, .seuratScaled(counts(sce)))
})

test_that("raw counts are log-normalized once before scaling", {
  expect_message(
    res <- runSeuratScaleData(sce, useAssay = "counts", verbose = FALSE),
    regexp = "'counts' .*log-normalized"
  )
  .expectScaled(res, .seuratScaled(counts(sce)))
})

test_that("an assay tagged as raw is normalized even if it has fractions", {
  # Such as the counts that decontX has corrected
  corrected <- counts(sce) * 0.5
  corrected[corrected > 700] <- 700.5
  assay(sce, "corrected") <- corrected
  sce <- expSetDataTag(sce, "raw", "corrected")
  res <- suppressMessages(
    runSeuratScaleData(sce, useAssay = "corrected", verbose = FALSE)
  )
  .expectScaled(res, .seuratScaled(corrected))
})

test_that("the last tag of an assay decides if it is raw", {
  assay(sce, "overwritten") <- counts(sce)
  sce <- expSetDataTag(sce, "raw", "overwritten")
  sce <- suppressMessages(
    runSeuratNormalizeData(sce, useAssay = "counts", verbose = FALSE,
                           normAssayName = "overwritten")
  )
  sce <- suppressMessages(runSeuratFindHVG(sce, hvgNumber = 50,
                                           verbose = FALSE))
  res <- runSeuratScaleData(sce, useAssay = "overwritten", verbose = FALSE)
  .expectScaled(res, .seuratScaled(counts(sce)))
})
