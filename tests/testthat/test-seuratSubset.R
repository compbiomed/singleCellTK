# Seurat steps on an object whose genes or cells were subset after an earlier
# Seurat step. The results of that step are stored for all genes and cells.
context("Testing Seurat functions on subsets")

data(scExample, package = "singleCellTK")
sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
rownames(sce)[1:10] <- paste0("gene_", 1:10)

.quiet <- function(code) suppressMessages(suppressWarnings(code))

.normalizeAndFindHVG <- function(inSCE) {
  res <- .quiet(runSeuratNormalizeData(inSCE, "counts", verbose = FALSE))
  .quiet(runSeuratFindHVG(res, hvgNumber = 50, verbose = FALSE))
}

done <- .normalizeAndFindHVG(sce)
done <- .quiet(runSeuratPCA(done, useFeatureSubset = NULL, verbose = FALSE))
someGenes <- c(3:1, 6, 200:120)
someCells <- rev(seq(1, ncol(sce), by = 2))

.pcaOf <- function(seuratObject) {
  unname(Seurat::Embeddings(seuratObject, "pca"))
}

test_that("Seurat steps run after genes were subset", {
  res <- try(.normalizeAndFindHVG(done[someGenes, ]), silent = TRUE)
  expect_s4_class(res, "SingleCellExperiment")
  skip_if_not(is(res, "SingleCellExperiment"))
  fresh <- .normalizeAndFindHVG(sce[someGenes, ])
  expect_equal(rowData(res)$hvf, rowData(fresh)$hvf)
  expect_equal(rowData(res)$seurat_variableFeatures_vst_mean,
               rowData(fresh)$seurat_variableFeatures_vst_mean)
})

test_that("only variable features that are still present are returned", {
  before <- getSeuratVariableFeatures(done)
  genes <- gsub("_", "-", rownames(done)[someGenes])
  after <- getSeuratVariableFeatures(done[someGenes, ])
  expect_equal(after, before[before %in% genes])
  expect_true(any(startsWith(after, "gene-")))
  expect_lt(length(after), length(before))
  notVariable <- !gsub("_", "-", rownames(done)) %in% before
  expect_null(getSeuratVariableFeatures(done[notVariable, ]))
})

test_that("Seurat steps use the current cells after cells were subset", {
  subset <- done[, someCells]
  obj <- .quiet(convertSCEToSeurat(subset))
  expect_equal(.pcaOf(obj), unname(reducedDim(done, "seuratPCA")[someCells, ]))
  for (step in list(runSeuratFindClusters, runSeuratUMAP, runSeuratTSNE)) {
    res <- try(.quiet(step(subset)), silent = TRUE)
    expect_s4_class(res, "SingleCellExperiment")
  }
})

test_that("the loadings of a stored reduction are limited to current genes", {
  loadings <- Seurat::Loadings(.quiet(convertSCEToSeurat(done)), "pca")
  # Reversed, and without the gene that contributes most
  top <- names(which.max(abs(loadings[, 1])))
  keep <- rev(which(gsub("_", "-", rownames(done)) != top))
  subset <- done[keep, ]
  obj <- .quiet(convertSCEToSeurat(subset))
  expect_equal(Seurat::Loadings(obj, "pca"),
               loadings[rownames(loadings) != top, ])
  heatmap <- try(.quiet(runSeuratHeatmap(subset, useAssay = "seuratNormData",
                                         dims = 2, nfeatures = 10,
                                         fast = FALSE)), silent = TRUE)
  expect_s3_class(heatmap, "ggplot")
  heatmap <- try(.quiet(computeHeatmap(subset, useAssay = "seuratNormData",
                                       dims = 2, nfeatures = 10)),
                 silent = TRUE)
  expect_length(heatmap, 2)
})

test_that("JackStraw asks for a new PCA after genes or cells were removed", {
  # It compares the PCA with PCAs of the current data, so both have to be made
  # from the same genes and cells
  jackStraw <- function(inSCE) {
    .quiet(runSeuratJackStraw(inSCE, useAssay = "seuratNormData", dims = 2,
                              numReplicate = 3))
  }
  gene <- match(getSeuratVariableFeatures(done)[1],
                gsub("_", "-", rownames(done)))
  subsets <- list(genes = done[-gene, ], cells = done[, someCells])
  for (subset in subsets) {
    expect_error(jackStraw(subset), "Run 'runSeuratPCA' again")
    # Also if another step has stored its results since
    later <- .quiet(runSeuratFindClusters(subset, verbose = FALSE))
    expect_error(jackStraw(later), "Run 'runSeuratPCA' again")
    again <- .quiet(runSeuratPCA(subset, useFeatureSubset = NULL,
                                 verbose = FALSE))
    expect_s4_class(try(jackStraw(again), silent = TRUE),
                    "SingleCellExperiment")
  }
  # Another order, or removing a gene that the PCA didn't use, is fine
  unused <- which(!gsub("_", "-", rownames(done)) %in%
                    getSeuratVariableFeatures(done))[1]
  expect_s4_class(try(jackStraw(done[-unused, rev(seq_len(ncol(done)))]),
                      silent = TRUE), "SingleCellExperiment")
})

test_that("a stored reduction without some of the cells is left out", {
  renamed <- done
  colnames(renamed)[1] <- "newCell"
  obj <- .quiet(convertSCEToSeurat(renamed))
  expect_null(obj@reductions$pca)
})

test_that("the totals per cell are those of the current genes", {
  obj <- .quiet(convertSCEToSeurat(done[someGenes, ]))
  expect_equal(unname(obj$nCount_RNA),
               unname(Matrix::colSums(counts(done)[someGenes, ])))
  renamed <- done
  colnames(renamed)[1] <- "newCell"
  expect_false(anyNA(.quiet(convertSCEToSeurat(renamed))$nCount_RNA))
})

test_that("results of an imported Seurat object match cells with '_'", {
  counts <- counts(sce)
  rownames(counts) <- gsub("_", "-", rownames(counts))
  # Only some of the names have a "_"
  colnames(counts)[1:50] <- paste0("cell", 1:50)
  obj <- .quiet({
    obj <- Seurat::CreateSeuratObject(counts)
    obj$sample <- paste0("sample", seq_len(ncol(obj)))
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, features = rownames(obj), verbose = FALSE)
    Seurat::RunPCA(obj, npcs = 10, features = rownames(obj), verbose = FALSE)
  })
  res <- .quiet(convertSeuratToSCE(obj))
  back <- .quiet(convertSCEToSeurat(res))
  expect_equal(unname(back$sample), unname(obj$sample))
  expect_equal(.pcaOf(back), .pcaOf(obj))
  clustered <- try(.quiet(runSeuratFindClusters(res)), silent = TRUE)
  expect_s4_class(clustered, "SingleCellExperiment")
})
