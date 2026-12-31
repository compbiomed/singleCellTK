# importSTARsolo()

# Copies the example STARsolo output to a new sample folder. The counts under
# GeneFull are 100 times those under Gene, to tell the two apart.
makeSTARsoloSample <- function(root, name) {
  sampleDir <- file.path(root, name)
  dir.create(sampleDir)
  example <- system.file("extdata/STARsolo_PBMC_1k_v3_20x20",
                         package = "singleCellTK")
  for (feature in c("Gene", "GeneFull")) {
    dir.create(file.path(sampleDir, feature))
    file.copy(file.path(example, "Gene", "filtered"),
              file.path(sampleDir, feature), recursive = TRUE)
  }
  fullPath <- file.path(sampleDir, "GeneFull", "filtered", "matrix.mtx")
  full <- as(Matrix::readMM(fullPath), "CsparseMatrix")
  Matrix::writeMM(full * 100, fullPath)
  sampleDir
}

sampleTotals <- function(sce) {
  totals <- tapply(colSums(as.matrix(SingleCellExperiment::counts(sce))),
                   sce$sample, sum)
  c(totals)
}

test_that("importSTARsolo reads Gene for every sample by default", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("A", "B", "C"), makeSTARsoloSample, character(1),
                 root = root)
  geneMatrix <- Matrix::readMM(file.path(dirs[["A"]],
                                         "Gene/filtered/matrix.mtx"))
  geneTotal <- sum(geneMatrix)

  two <- importSTARsolo(dirs[c("A", "B")], c("A", "B"))
  expect_equal(sampleTotals(two), c(A = geneTotal, B = geneTotal))

  three <- importSTARsolo(dirs, c("A", "B", "C"))
  expect_equal(sampleTotals(three),
               c(A = geneTotal, B = geneTotal, C = geneTotal))
})

test_that("importSTARsolo still accepts one folder per sample", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("A", "B"), makeSTARsoloSample, character(1), root = root)
  geneTotal <- sum(Matrix::readMM(file.path(dirs[["A"]],
                                            "Gene/filtered/matrix.mtx")))

  sce <- importSTARsolo(dirs, c("A", "B"),
                        STARsoloOuts = c("Gene", "GeneFull"))
  expect_equal(sampleTotals(sce), c(A = geneTotal, B = 100 * geneTotal))

  sce <- importSTARsolo(dirs, c("A", "B"),
                        STARsoloOuts = c("GeneFull/filtered", "Gene/filtered"))
  expect_equal(sampleTotals(sce), c(A = 100 * geneTotal, B = geneTotal))

  sce <- importSTARsolo(dirs, c("A", "B"),
                        STARsoloOuts = c("GeneFull", "Gene"))
  expect_equal(sampleTotals(sce), c(A = 100 * geneTotal, B = geneTotal))
})
