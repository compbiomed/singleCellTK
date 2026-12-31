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

# Writes the Summary.csv that STARsolo puts beside the raw and filtered folders
writeSummary <- function(sampleDir, reads, feature = "Gene") {
  writeLines(c(paste0("Number of Reads,", reads), "Sequencing Saturation,0.5"),
             file.path(sampleDir, feature, "Summary.csv"))
}

starsoloTable <- function(sce) {
  S4Vectors::metadata(sce)$sctk$sample_summary$starsolo
}

# The table expected for these numbers of reads
expectedTable <- function(reads) {
  saturation <- ifelse(is.na(reads), NA, 0.5)
  rbind("Number of Reads" = reads, "Sequencing Saturation" = saturation)
}

test_that("importSTARsolo stores the metrics of every sample", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("A", "B"), makeSTARsoloSample, character(1), root = root)
  writeSummary(dirs[["A"]], 11)
  writeSummary(dirs[["B"]], 22)
  writeSummary(dirs[["B"]], 44, feature = "GeneFull")

  for (folder in c("Gene", "Gene/filtered", "Gene/raw")) {
    if (folder == "Gene/raw") {
      for (dir in dirs) {
        file.rename(file.path(dir, "Gene/filtered"),
                    file.path(dir, "Gene/raw"))
      }
    }
    sce <- importSTARsolo(dirs, c("A", "B"), STARsoloOuts = folder)
    expect_equal(starsoloTable(sce), expectedTable(c(A = 11, B = 22)),
                 info = folder)
  }

  sce <- importSTARsolo(dirs, c("A", "B"),
                        STARsoloOuts = c("Gene/raw", "GeneFull"))
  expect_equal(starsoloTable(sce), expectedTable(c(A = 11, B = 44)))
})

test_that("importSTARsolo fills in NA for samples without metrics", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("A", "B"), makeSTARsoloSample, character(1), root = root)
  sce <- importSTARsolo(dirs, c("A", "B"))
  expect_null(starsoloTable(sce))

  writeSummary(dirs[["B"]], 22)
  expect_message(sce <- importSTARsolo(dirs, c("A", "B")),
                 "not found for sample: A")
  expect_equal(starsoloTable(sce), expectedTable(c(A = NA, B = 22)))
  sce <- importSTARsolo(dirs[c("B", "A")], c("B", "A"))
  expect_equal(starsoloTable(sce), expectedTable(c(B = 22, A = NA)))
})

test_that("an unreadable Summary.csv doesn't stop importSTARsolo", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("A", "B"), makeSTARsoloSample, character(1), root = root)
  file.create(file.path(dirs[["A"]], "Gene", "Summary.csv"))
  writeSummary(dirs[["B"]], 22)
  expect_message(sce <- importSTARsolo(dirs, c("A", "B")), "A was skipped")
  expect_equal(starsoloTable(sce), expectedTable(c(A = NA, B = 22)))
})
