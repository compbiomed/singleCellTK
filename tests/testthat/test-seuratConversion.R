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

test_that("an altExp without any gene of the object isn't used (#841)", {
  x <- .withAltExp(c("protein1", "protein2"))
  expect_error(convertSCEToSeurat(x, countsAssay = "alt"),
               "'alt'.*lacks 200 of the 200 genes")
  expect_error(convertSCEToSeurat(x, scaledAssay = "alt"),
               "'alt' has no gene of the object.*protein1")
  expect_warning(obj <- try(convertSCEToSeurat(x, normAssay = "alt"),
                            silent = TRUE),
                 "'alt' has only 0 of the 200 genes.*not used")
  expect_s4_class(obj, "Seurat")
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
  rownames(renamed)[1:4] <- c("A_1", "HLA-A", "B|2", "C_3")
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

test_that("an altExp can have genes that the object no longer has (#841)", {
  # All genes are in the altExp, and some were then removed from the object
  values <- stats::setNames(seq_len(nrow(sce)) / 10, rownames(sce))
  x <- .withAltExp(rev(rownames(sce)), rev(values))[1:150, ]
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    for (layer in c("counts", "data", "scale.data")) {
      argument <- c(counts = "countsAssay", data = "normAssay",
                    scale.data = "scaledAssay")[[layer]]
      args <- stats::setNames(list(x, "alt"), c("inSCE", argument))
      obj <- NULL
      expect_warning(obj <- try(do.call(convertSCEToSeurat, args),
                                silent = TRUE),
                     "'alt' has 50 gene\\(s\\) that the object doesn't have")
      expect_s4_class(obj, "Seurat")
      if (!inherits(obj, "Seurat")) next
      expect_equal(unname(.layer(obj, layer)[rownames(obj), 1]),
                   unname(values[1:150]))
    }
  }
})

test_that("scripts still run after genes are removed (#841)", {
  x <- .quiet({
    x <- runSeuratNormalizeData(sce, "counts", verbose = FALSE)
    x <- runSeuratFindHVG(x, "counts", hvgNumber = 60, verbose = FALSE)
    x <- runSeuratScaleData(x, verbose = FALSE)
    runSeuratPCA(x, nPCs = 5, verbose = FALSE)
  })
  # The scaled data have only the variable genes
  x <- x[1:150, ]
  expect_lt(sum(rownames(altExp(x, "seuratScaledData")) %in% rownames(x)), 60)
  expect_warning(
    res <- try(suppressMessages(
      runSeuratHeatmap(x, "seuratScaledData", dims = 2, nfeatures = 5)
    ), silent = TRUE),
    "'seuratScaledData'.*not used"
  )
  expect_false(inherits(res, "try-error"))
  obj <- try(.quiet(convertSCEToSeurat(x, normAssay = "seuratScaledData")),
             silent = TRUE)
  expect_s4_class(obj, "Seurat")
  skip_if(inherits(obj, "try-error"))
  expect_equal(.layer(obj, "data"), .layer(convertSCEToSeurat(x), "data"))

  # None of the variable genes is left
  x <- x[!.seuratGeneNames(x) %in% rownames(altExp(x, "seuratScaledData")), ]
  expect_warning(convertSCEToSeurat(x, normAssay = "seuratScaledData"),
                 "'seuratScaledData'.*not used")
})

# An object with scaled data of all genes, and the scaled values that belong to
# each gene, by its id
.scaledObject <- function(names) {
  x <- sce[seq_len(40), seq_len(30)]
  rownames(x)[seq_along(names)] <- names
  rowData(x)$id <- paste0("id", seq_len(nrow(x)))
  x <- .quiet({
    x <- runSeuratNormalizeData(x, "counts", verbose = FALSE)
    runSeuratScaleData(x, verbose = FALSE)
  })
  # No gene was removed yet, so Seurat's names tell which row is which gene
  scaled <- altExp(x, "seuratScaledData")
  index <- match(.seuratGeneNames(x), rownames(scaled))
  altExp(x, "seuratScaledData") <- scaled[index, ]
  truth <- as.matrix(assay(scaled))[index, ]
  rownames(truth) <- rowData(x)$id
  list(sce = x, truth = truth)
}

# Changes the genes of the object, and compares the values of each gene with
# those of its source. Returns "right", "wrong", "stop", or "counts" if the
# counts were normalized instead.
.checkSources <- function(object, genes, argument = "scaledAssay",
                          scaledGenes = NULL, isOld = FALSE) {
  x <- object$sce
  if (isOld) {
    # Objects of earlier versions don't have the original names
    rowData(altExp(x, "seuratScaledData")) <- NULL
  }
  if (!is.null(scaledGenes)) {
    scaled <- altExp(x, "seuratScaledData")
    altExp(x, "seuratScaledData") <- scaled[scaledGenes, ]
  }
  x <- x[genes, ]
  ids <- rowData(x)$id
  if (argument == "input") {
    # The values that convertSCEToSeurat() uses. This is faster.
    input <- try(.getSeuratInput(x, "seuratScaledData"), silent = TRUE)
    if (inherits(input, "try-error") || !is.null(input$problem)) return("stop")
    isSame <- all.equal(unname(as.matrix(input$mat)),
                        unname(object$truth[ids[input$genes], ]))
    return(if (isTRUE(isSame)) "right" else "wrong")
  }
  args <- stats::setNames(list(x, "seuratScaledData"), c("inSCE", argument))
  messages <- testthat::capture_warnings(
    obj <- try(suppressMessages(do.call(convertSCEToSeurat, args)),
               silent = TRUE)
  )
  if (inherits(obj, "try-error")) return("stop")
  if (any(grepl("counts are normalized", messages))) return("counts")
  values <- .layer(obj, if (argument == "normAssay") "data" else "scale.data")
  ids <- ids[match(rownames(values), rownames(obj))]
  isSame <- all.equal(unname(values), unname(object$truth[ids, ]))
  if (isTRUE(isSame)) "right" else "wrong"
}

test_that("no gene gets the values of another gene (#841)", {
  all <- seq_len(40)
  changes <- list(none = all, first = all[-1], second = all[-2],
                  both = all[-(1:2)], reversed = rev(all),
                  firstReversed = rev(all[-1]))
  # Names that are unique in the object always find their gene. Duplicated names
  # only don't matter if none of them is left.
  cases <- list(c("TBCE", "TBCE"), c("HLA-A", "HLA-A"), c("A_1", "A_1"),
                c("A_1", "A-1"), c("A-1", "A_1"), c("A", "A.1"),
                c("RP11-34P13.7", "RP11-34P13.8"))
  for (version in .assayVersions) {
    withr::local_options(Seurat.object.assay.version = version)
    for (case in cases) {
      object <- .scaledObject(case)
      for (name in names(changes)) {
        info <- paste(version, toString(case), name)
        genes <- changes[[name]]
        isRight <- anyDuplicated(case) == 0 || name == "both"
        # Scaled values of all genes, or of the first or second one and others
        for (scaledGenes in list(all, c(1, 10:30), c(2, 10:30))) {
          expect_equal(.checkSources(object, genes, "input", scaledGenes),
                       if (isRight) "right" else "stop", info = info)
        }
        if (name %in% c("first", "reversed")) {
          expect_equal(.checkSources(object, genes),
                       if (isRight) "right" else "stop", info = info)
          expect_equal(.checkSources(object, genes, "normAssay"),
                       if (isRight) "right" else "counts", info = info)
        }
        # Without the original names, it stops if it can't tell
        result <- .checkSources(object, genes, "input", isOld = TRUE)
        expect_true(result %in% c("right", "stop"), info = info)
      }
    }
    object <- .scaledObject(c("A_1", "A|1", "A-1"))
    expect_equal(.checkSources(object, all[-1]), "right")
    expect_equal(.checkSources(object, all[-1], isOld = TRUE), "stop")
    # Names that aren't like those of other genes don't need the original names
    object <- .scaledObject(c("HLA-A", "RP11-34P13.7", "RP11-34P13.8", "C_3"))
    for (name in names(changes)) {
      expect_equal(
        .checkSources(object, changes[[name]], "input", isOld = TRUE),
        "right", info = name
      )
    }
  }
})

test_that("a gene that is added later isn't taken for an old one (#841)", {
  x <- sce
  rownames(x)[1:3] <- c("A_1", "A-1", "A-1.1")
  # Made when the third gene wasn't there, "A-1.1" was the second gene
  mat <- matrix(1:2, 2, ncol(x), dimnames = list(c("A-1.1", rownames(x)[9]),
                                                 colnames(x)))
  altExp(x, "alt") <- SingleCellExperiment(list(alt = mat))
  expect_error(convertSCEToSeurat(x, scaledAssay = "alt"),
               "more than one gene.*A-1.1")
})

test_that("altExps of Seurat's results have the original names (#841)", {
  # An imported object
  counts <- as.matrix(counts(sce))
  rownames(counts)[1:2] <- c("A", "A.1")
  obj <- .quiet({
    obj <- Seurat::NormalizeData(Seurat::CreateSeuratObject(counts))
    Seurat::ScaleData(obj, features = rownames(obj))
  })
  imported <- .quiet(convertSeuratToSCE(obj))[-2, ]
  res <- try(.quiet(
    convertSCEToSeurat(imported, scaledAssay = "seuratScaledData")
  ), silent = TRUE)
  expect_s4_class(res, "Seurat")
  skip_if(inherits(res, "try-error"))
  expect_equal(unname(.layer(res, "scale.data")[rownames(res), ]),
               unname(.layer(obj, "scale.data")[rownames(obj)[-2], ]))

  # An integrated assay
  batches <- sce
  rownames(batches)[1:3] <- c("A_1", "A-1", "C_3")
  batches$batch <- rep(c("b1", "b2"), length.out = ncol(batches))
  batches <- .quiet(runSeuratIntegration(batches, "counts", batch = "batch",
                                         newAssayName = "integrated",
                                         kAnchor = 5, kFilter = 20,
                                         kWeight = 20, ndims = 5))
  integrated <- altExp(batches, "integrated")
  index <- match(.seuratGeneNames(batches), rownames(integrated))
  expect_equal(rowData(integrated)$sctkGeneName[index], rownames(batches))
})

test_that("unclear genes of an altExp are named (#841)", {
  x <- sce
  rownames(x)[1:2] <- "TBCE"
  x <- .quiet(runSeuratScaleData(x, "counts", verbose = FALSE))[-1, ]
  expect_error(convertSCEToSeurat(x, scaledAssay = "seuratScaledData"),
               "'seuratScaledData'.*more than one gene.*TBCE")
  warnings <- testthat::capture_warnings(
    obj <- convertSCEToSeurat(x, normAssay = "seuratScaledData")
  )
  expect_length(warnings, 1)
  expect_match(warnings, "more than one gene.*TBCE.*not used")
  expect_equal(.layer(obj, "data"),
               .layer(.quiet(convertSCEToSeurat(x)), "data"))
})

test_that("an altExp can have one gene of the object (#841)", {
  x <- .withAltExp(rownames(sce)[1:2], c(0.5, 1.5))[-2, ]
  expect_false(.isRawAssay(x, "alt"))
  altExp(x, "alt") <- SingleCellExperiment(
    list(counts = counts(sce)[1:2, , drop = FALSE])
  )
  expect_true(.isRawAssay(x, "alt"))
})

test_that("genes with the same name are matched by position (#841)", {
  x <- sce
  rownames(x)[5] <- rownames(x)[6]
  mat <- matrix(seq_len(nrow(x)) / 10, nrow(x), ncol(x), dimnames = dimnames(x))
  altExp(x, "alt") <- SingleCellExperiment(list(alt = mat))
  for (argument in c("countsAssay", "normAssay", "scaledAssay")) {
    args <- stats::setNames(list(x, "alt"), c("inSCE", argument))
    obj <- try(.quiet(do.call(convertSCEToSeurat, args)), silent = TRUE)
    expect_s4_class(obj, "Seurat")
    if (!inherits(obj, "Seurat")) next
    layer <- c(countsAssay = "counts", normAssay = "data",
               scaledAssay = "scale.data")[[argument]]
    expect_equal(unname(.layer(obj, layer)[rownames(obj), 1]),
                 seq_len(nrow(x)) / 10)
  }
  # In another order, it isn't clear which row is which gene
  altExp(x, "alt") <- altExp(x, "alt")[rev(seq_len(nrow(x))), ]
  expect_error(.quiet(convertSCEToSeurat(x, scaledAssay = "alt")),
               "more than one gene")
})
