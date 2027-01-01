# Two small objects. Only the second has SoupX results, laid out as
# runSoupX() stores them: an embedding without column names, and the names of
# the input and output assays in the metadata. The first has no assay type tags,
# like the objects from most import functions.
makeCounts <- function(genes, cells) {
  values <- seq_len(length(genes) * length(cells))
  methods::as(matrix(values, length(genes), dimnames = list(genes, cells)),
              "CsparseMatrix")
}

makePair <- function(background = FALSE) {
  assayName <- if (background) "SoupX_bg" else "SoupX"
  skipped <- SingleCellExperiment::SingleCellExperiment(
    list(counts = makeCounts(c("g3", "g1", "g2"), c("s1", "s2")))
  )
  corrected <- SingleCellExperiment::SingleCellExperiment(
    list(counts = makeCounts(c("g1", "g2", "g4"), c("c1", "c2", "c3")))
  )
  # The corrected assay comes first, so it is combined before the counts
  assays(corrected) <- stats::setNames(
    list(counts(corrected) / 2, counts(corrected)), c(assayName, "counts")
  )
  corrected <- expSetDataTag(corrected, "raw", c("counts", assayName))
  corrected$soupX_contamination <- 0.5
  reducedDim(corrected, "SoupX_UMAP_all_cells") <- matrix(
    1:6, 3, dimnames = list(colnames(corrected), NULL)
  )
  getSoupX(corrected, sampleID = "all_cells", background = background) <-
    list(param = list(useAssay = "counts", assayName = assayName))
  list(skipped = skipped, corrected = corrected)
}

test_that("combineSCE keeps raw counts for an object without SoupX results", {
  for (background in c(FALSE, TRUE)) {
    pair <- makePair(background)
    assayName <- if (background) "SoupX_bg" else "SoupX"
    expect_warning(res <- combineSCE(pair),
                   paste0("'skipped'.*'", assayName, "'.*uncorrected"))
    skippedCells <- colnames(pair$skipped)
    soupX <- as.matrix(assay(res, assayName))
    raw <- as.matrix(counts(res))
    expect_equal(soupX[, skippedCells], raw[, skippedCells])
    # Aligned by gene name, although the objects have different genes
    expect_equal(soupX[c("g3", "g1", "g2", "g4"), "s1"],
                 c(g3 = 1, g1 = 2, g2 = 3, g4 = 0))
    expect_equal(soupX[, colnames(pair$corrected)],
                 raw[, colnames(pair$corrected)] / 2)

    expect_true(all(is.na(res[, skippedCells]$soupX_contamination)))
    umap <- reducedDim(res, "SoupX_UMAP_all_cells")
    expect_true(all(is.na(umap[skippedCells, ])))
    expect_equal(unname(umap[colnames(pair$corrected), ]), matrix(1:6, 3))
    expect_named(getSoupX(res, background = background), "corrected")
  }
})

test_that("combineSCE gives the same result in either order", {
  pair <- makePair()
  first <- suppressWarnings(combineSCE(pair))
  second <- suppressWarnings(combineSCE(rev(pair)))
  expect_equal(as.matrix(assay(second, "SoupX"))[rownames(first),
                                                 colnames(first)],
               as.matrix(assay(first, "SoupX")))
  for (res in list(first, second)) {
    tags <- S4Vectors::metadata(res)$assayType
    expect_setequal(tags$assayName, c("counts", "SoupX"))
  }
})

test_that("combineSCE works when no object or every object has tags", {
  untagged <- makePair()
  S4Vectors::metadata(untagged$corrected)$assayType <- NULL
  res <- suppressWarnings(combineSCE(untagged))
  expect_null(S4Vectors::metadata(res)$assayType)
  expect_named(getSoupX(res), "corrected")

  tagged <- makePair()
  tagged$skipped <- expSetDataTag(tagged$skipped, "raw", "counts")
  res <- suppressWarnings(combineSCE(tagged))
  expect_setequal(S4Vectors::metadata(res)$assayType$assayName,
                  c("counts", "SoupX"))
})

test_that("combineSCE warns if the uncorrected counts are missing too", {
  pair <- makePair()
  assayNames(pair$skipped) <- "logcounts"
  # In the order of runSoupX(), the missing counts are filled in before SoupX
  countsFirst <- pair
  assays(countsFirst$corrected) <- rev(assays(pair$corrected))
  for (sceList in list(pair, rev(pair), countsFirst, rev(countsFirst))) {
    warnings <- testthat::capture_warnings(res <- combineSCE(sceList))
    expect_match(warnings, "'skipped' has no assay 'SoupX'.*'counts'.*zeros",
                 all = FALSE)
    # One more warning, about the counts and the logcounts
    expect_length(warnings, 2)
    soupX <- as.matrix(assay(res, "SoupX"))
    expect_true(all(soupX[, colnames(pair$skipped)] == 0))
    expect_equal(soupX[rownames(pair$corrected), colnames(pair$corrected)],
                 as.matrix(assay(pair$corrected, "SoupX")))
    logcounts <- as.matrix(assay(res, "logcounts"))
    expect_equal(logcounts[rownames(pair$skipped), colnames(pair$skipped)],
                 as.matrix(assay(pair$skipped, "logcounts")))
  }
})

test_that("combineSCE warns when it fills missing assays with zeros", {
  pair <- makePair()
  S4Vectors::metadata(pair$corrected)$sctk <- NULL
  sceList <- c(pair, list(third = pair$skipped))
  colnames(sceList$third) <- c("t1", "t2")
  assay(sceList$third, "logcounts") <- log1p(counts(sceList$third))
  warnings <- testthat::capture_warnings(res <- combineSCE(sceList))
  # One warning names every such assay, and the objects without it
  expect_length(warnings, 1)
  expect_match(warnings, "zeros")
  expect_match(warnings, "'SoupX': 'skipped', 'third'")
  expect_match(warnings, "'logcounts': 'skipped', 'corrected'")
  expect_no_match(warnings, "'counts'")
  expect_equal(sum(assay(res, "SoupX")[, c("s1", "s2", "t1", "t2")]), 0)

  # Nothing is missing, so there is no warning
  expect_no_warning(combineSCE(list(pair$skipped, pair$skipped)))
})

test_that("combineSCE ignores SoupX metadata without assay names", {
  pair <- makePair()
  getSoupX(pair$corrected, sampleID = "all_cells") <- list(rhoEst = 0.1)
  expect_warning(res <- combineSCE(pair), "'SoupX': 'skipped'")
  expect_equal(getSoupX(res)$corrected$rhoEst, 0.1)
})
