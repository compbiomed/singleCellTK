# Objects from different samples can use the same cell names, such as plain
# 10x barcodes
context("Testing cell names that several objects share in combineSCE")

makeSCE <- function(cells, value) {
  counts <- outer(1:3, value, "+")
  dimnames(counts) <- list(paste0("g", 1:3), cells)
  sce <- SingleCellExperiment(list(counts = as(counts, "dgCMatrix")))
  reducedDim(sce, "UMAP") <- cbind(UMAP1 = value, UMAP2 = -value)
  sce
}
# `value` is different in every cell and shows which cell it is
valueA <- c(10, 20, 30)
valueB <- c(40, 50, 60)
sceA <- makeSCE(c("AAA", "CCC", "GGG"), valueA)
sceB <- makeSCE(c("CCC", "TTT", "AAA"), valueB)

# The assay and the embedding of each cell must belong to the same cell
expectAligned <- function(sce, value) {
  expect_equal(unname(assay(sce, "counts")["g1", ]), value + 1)
  expect_equal(unname(reducedDim(sce, "UMAP")[, "UMAP1"]), value)
  expect_equal(rownames(reducedDim(sce, "UMAP")), colnames(sce))
}

test_that("a variable of one object isn't copied to another object's cells", {
  sceA$score <- valueA
  sceA$batch <- "same"
  sceB$batch <- "same"
  for (by.c in list(NULL, "batch")) {
    parts <- combineSCE(list(a = sceA, b = sceB), by.c = by.c,
                        combined = FALSE)
    expect_equal(parts$a$score, valueA)
    expect_equal(parts$b$score, rep(NA_real_, 3))
    res <- suppressMessages(
      combineSCE(list(a = sceA, b = sceB), by.c = by.c)
    )
    expect_equal(res$score, c(valueA, NA, NA, NA))
    expectAligned(res, c(valueA, valueB))
  }
})

test_that("cells with the same name keep different values", {
  sceA$score <- valueA
  sceB$score <- valueB
  sceA$batch <- "A"
  sceB$batch <- "B"
  sceA$scores <- cbind(T = valueA)
  sceB$scores <- cbind(T = valueB)
  sceC <- makeSCE(c("GGG", "AAA"), c(70, 80))
  sceC$score <- c(70, 80)
  sceC$batch <- "C"
  sces <- list(a = sceA, b = sceB, c = sceC)
  value <- c(valueA, valueB, 70, 80)
  for (by.c in list(NULL, c("score", "batch"))) {
    expect_no_error(
      res <- suppressMessages(combineSCE(sces, by.c = by.c))
    )
    expect_equal(res$score, value)
    expect_equal(res$batch, rep(c("A", "B", "C"), c(3, 3, 2)))
    expect_equal(res$scores, cbind(T = c(valueA, valueB, NA, NA)))
    expectAligned(res, value)
    parts <- combineSCE(sces, by.c = by.c, combined = FALSE)
    expect_equal(lapply(parts, function(x) x$score),
                 list(a = valueA, b = valueB, c = c(70, 80)))
    expectAligned(parts$b, valueB)
  }
})

test_that("variables that aren't in by.c stay with their object", {
  sceA$score <- valueA
  sceB$score <- valueB
  sceA$batch <- "A"
  sceB$batch <- "B"
  expect_no_error(res <- suppressMessages(
    combineSCE(list(a = sceA, b = sceB), by.c = "batch")
  ))
  expect_equal(res$batch, rep(c("A", "B"), each = 3))
  expect_equal(res$score.x, c(valueA, NA, NA, NA))
  expect_equal(res$score.y, c(NA, NA, NA, valueB))
})

test_that("only shared cell names get their object's name", {
  expect_message(res <- combineSCE(list(a = sceA, b = sceB)),
                 "have the same name")
  expected <- c("a_AAA", "a_CCC", "GGG", "b_CCC", "TTT", "b_AAA")
  expect_equal(colnames(res), expected)
  expect_equal(rownames(colData(res)), expected)
  expect_equal(colnames(assay(res, "counts")), expected)
  expect_equal(rownames(reducedDim(res, "UMAP")), expected)
  # The original names stay available
  expect_equal(res$rownames, c(colnames(sceA), colnames(sceB)))
  # Without names, the objects are called sample1, sample2, ...
  res <- suppressMessages(combineSCE(list(sceA, sceB)))
  expect_equal(colnames(res)[1], "sample1_AAA")
  # Also if only some of them have a name
  metadata(sceB)$run <- "B"
  res <- suppressMessages(combineSCE(list(a = sceA, sceB)))
  expect_equal(colnames(res)[4:6], c("sample2_CCC", "TTT", "sample2_AAA"))
  expect_equal(metadata(res)$run$sample2, "B")
  # Objects with the same name must not replace each other
  for (sces in list(list(a = sceA, a = sceB), list(sample2 = sceA, sceB))) {
    res <- suppressMessages(combineSCE(sces))
    expectAligned(res, c(valueA, valueB))
    expect_equal(anyDuplicated(colnames(res)), 0)
    expect_length(combineSCE(sces, combined = FALSE), 2)
  }
  # Separate objects keep their names
  parts <- combineSCE(list(a = sceA, b = sceB), combined = FALSE)
  expect_equal(colnames(parts$b), colnames(sceB))
})

test_that("unique cell names don't change", {
  colnames(sceB) <- c("ACA", "TTT", "CAC")
  expect_no_message(res <- combineSCE(list(a = sceA, b = sceB)),
                    message = "have the same name")
  expect_equal(colnames(res), c(colnames(sceA), colnames(sceB)))
})

test_that("cell names repeated within one object are made unique too", {
  colnames(sceA)[2] <- "AAA"
  sceA$score <- valueA
  sceB$score <- valueB
  expect_no_error(
    res <- suppressMessages(combineSCE(list(a = sceA, b = sceB)))
  )
  expect_equal(res$score, c(valueA, valueB))
  expect_equal(anyDuplicated(colnames(res)), 0)
  expectAligned(res, c(valueA, valueB))
})
