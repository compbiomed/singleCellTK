# importDropEst()

dropEstDir <- system.file("extdata/dropEst_scg71", package = "singleCellTK")
dropEstFields <- c("mean_reads_per_umi", "aligned_reads_per_cell",
                   "aligned_umis_per_cell", "requested_umis_per_cb",
                   "requested_reads_per_cb")

# Checks the counts and QC values of every cell, by barcode, against the RDS
# file they come from.
expectMatchesRDS <- function(sce, rds, matrixName) {
  original <- rds[[matrixName]]
  barcodes <- colnames(original)
  expect_equal(colnames(sce), paste0("s_", barcodes))
  expect_equal(sce$cell, barcodes)

  imported <- as.matrix(SingleCellExperiment::counts(sce))
  expect_equal(unname(imported[, paste0("s_", barcodes)]),
               unname(as.matrix(original)))

  for (field in dropEstFields) {
    expect_type(sce[[field]], typeof(rds[[field]]))
    expect_equal(sce[[field]], unname(rds[[field]][barcodes]), info = field)
  }
}

test_that("importDropEst gives each cell its own barcode and QC values", {
  rds <- readRDS(file.path(dropEstDir, "cell.counts.rds"))
  # sorting the barcodes must change their order, or this can't fail
  expect_false(identical(colnames(rds$cm), sort(colnames(rds$cm))))

  sce <- importDropEst(dropEstDir, sampleNames = "s")
  expectMatchesRDS(sce, rds, "cm")
})

test_that("importDropEst adds the QC values to raw data", {
  rds <- readRDS(file.path(dropEstDir, "cell.counts.rds"))
  sce <- expect_no_warning(
    importDropEst(dropEstDir, sampleNames = "s", dataType = "raw"))
  expectMatchesRDS(sce, rds, "cm_raw")
})

test_that("importDropEst uses NA for cells without QC values", {
  rds <- readRDS(file.path(dropEstDir, "cell.counts.rds"))
  # this cell is in the counts, but in none of the QC fields
  missingCell <- colnames(rds$cm)[2]
  for (field in dropEstFields) {
    values <- rds[[field]]
    rds[[field]] <- values[names(values) != missingCell]
  }
  sampleDir <- withr::local_tempdir()
  saveRDS(rds, file.path(sampleDir, "cell.counts.rds"))

  sce <- importDropEst(sampleDir, sampleNames = "s")
  expect_true(is.na(sce$aligned_reads_per_cell[2]))
  expectMatchesRDS(sce, rds, "cm")
})
