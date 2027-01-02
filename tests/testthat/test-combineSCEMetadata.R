# Sample summary tables and gene set collections in combineSCE() (#837)
makeMetaSCE <- function(prefix, genes = c("g1", "g2", "g3")) {
  counts <- matrix(seq_len(3 * length(genes)), length(genes),
                   dimnames = list(genes, paste0(prefix, 1:3)))
  SingleCellExperiment::SingleCellExperiment(
    list(counts = methods::as(counts, "CsparseMatrix"))
  )
}
# A table with these values, one column for each name in `columns`
makeTable <- function(values, rows, columns) {
  matrix(values, length(rows), dimnames = list(rows, columns))
}
withTable <- function(prefix, table, name = "qc_table") {
  sce <- makeMetaSCE(prefix)
  setSampleSummaryStatsTable(sce, statsName = name) <- table
  sce
}
tableOf <- function(sce, name = "qc_table") {
  getSampleSummaryStatsTable(sce, statsName = name)
}
combineTables <- function(first, second) {
  combineSCE(list(a = withTable("x", first), b = withTable("y", second)))
}

test_that("the QC tables of all objects can be found", {
  a <- makeMetaSCE("x")
  b <- makeMetaSCE("y")
  a$Sample <- c("s1", "s1", "s2")
  b$Sample <- "s3"
  a <- suppressMessages(sampleSummaryStats(a, sample = "Sample"))
  b <- suppressMessages(sampleSummaryStats(b, sample = "Sample"))
  setSampleSummaryStatsTable(a, statsName = "cellranger") <-
    makeTable("1,001", "Number of Reads", "s1")
  res <- combineSCE(list(a = a, b = b))
  expect_equal(listSampleSummaryStatsTables(res), c("qc_table", "cellranger"))
  expect_equal(colnames(tableOf(res)),
               c("s1", "s2", "a_All Samples", "b_All Samples"),
               ignore_attr = TRUE)
  expect_equal(tableOf(res, "cellranger"), tableOf(a, "cellranger"))

  # The table for all cells replaces the others
  res <- suppressMessages(sampleSummaryStats(res, sample = "Sample"))
  expect_equal(colnames(tableOf(res)), c("s1", "s2", "s3", "All Samples"))
})

test_that("tables with other rows are matched by row name", {
  first <- makeTable(1:4, c("r1", "r2"), c("s1", "s2"))
  second <- makeTable(5:7, c("r3", "r2", "r4"), "s3")
  expected <- makeTable(c(1, 2, NA, NA, 3, 4, NA, NA, NA, 6, 5, 7),
                        c("r1", "r2", "r3", "r4"), c("s1", "s2", "s3"))
  expect_equal(tableOf(combineTables(first, second)), expected)
  # A data.frame keeps the type of each column
  second <- data.frame(s3 = c("five", "six", "seven"),
                       row.names = c("r3", "r2", "r4"))
  res <- tableOf(combineTables(first, second))
  expect_s3_class(res, "data.frame")
  expect_equal(res$s2, c(3, 4, NA, NA))
  expect_equal(res$s3, c(NA, "six", "five", "seven"))
  expect_equal(rownames(res), rownames(expected))
})

test_that("columns that can't be told apart get their object's name", {
  first <- makeTable(1:3, "r1", c("s1", "s2", "b_s1"))
  second <- makeTable(4:5, "r1", c("s1", NA))
  expect_equal(tableOf(combineTables(first, second)),
               makeTable(1:5, "r1", c("a_s1", "s2", "b_s1", "b_s1.1", "b_NA")))
  # Without column names
  first <- makeTable(1:2, "r1", NULL)
  second <- makeTable(3, "r1", NULL)
  expect_equal(tableOf(combineTables(first, second)),
               makeTable(1:3, "r1", c("a", "a.1", "b")))
})

test_that("tables that can't be joined are all kept", {
  repeated <- makeTable(1:2, c("r1", "r1"), "s1")
  noName <- makeTable(1:2, c("r1", NA), "s1")
  good <- makeTable(3, "r1", "s2")
  for (bad in list(repeated, noName, unname(repeated), "text")) {
    # The new name of the first is taken by a table of the second object
    a <- withTable("x", bad, "tab")
    b <- withTable("y", good, "tab")
    setSampleSummaryStatsTable(b, statsName = "a_tab") <- good + 1
    res <- combineSCE(list(a = a, b = b))
    expect_setequal(listSampleSummaryStatsTables(res),
                    c("a_tab.1", "b_tab", "a_tab"))
    expect_identical(tableOf(res, "a_tab.1"), bad)
    expect_equal(tableOf(res, "b_tab"), good)
    expect_equal(tableOf(res, "a_tab"), good + 1)
  }
})

test_that("a combined object can be combined again", {
  table <- makeTable(1, "r1", "s1")
  first <- combineTables(table, makeTable(2, "r1", "s2"))
  third <- withTable("z", makeTable(3, "r1", "s3"))
  res <- combineSCE(list(ab = first, c = third))
  expect_equal(tableOf(res), makeTable(1:3, "r1", c("s1", "s2", "s3")))
})

test_that("gene set collections keep their names", {
  a <- makeMetaSCE("x")
  b <- makeMetaSCE("y", c("g2", "g3", "g4"))
  add <- function(sce, sets, name) {
    importGeneSetsFromList(sce, sets, collectionName = name)
  }
  a <- add(a, list(set1 = c("g1", "g2"), onlyA = "g3"), "mine")
  a <- add(a, list(set1 = "g3"), "other")
  b <- add(b, list(set1 = c("g2", "g4"), onlyB = "g3"), "mine")
  res <- combineSCE(list(a = a, b = b))
  expect_equal(sctkListGeneSetCollections(res), c("mine", "other"))
  sets <- S4Vectors::metadata(res)$sctk$genesets
  expect_s4_class(sets$mine, "GeneSetCollection")
  expect_equal(GSEABase::geneIds(sets$mine),
               list(set1 = c("g1", "g2", "g4"), onlyA = "g3", onlyB = "g3"))
  expect_equal(GSEABase::geneIds(sets$other), list(set1 = "g3"))
  res <- suppressMessages(runPerCellQC(res, collectionName = "mine"))
  expect_equal(res$subsets_set1_sum,
               unname(colSums(as.matrix(counts(res))[c("g1", "g2", "g4"), ])))
})
