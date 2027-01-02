# Cell Ranger import: metrics_summary.csv (#773) and sample names

# Creates a sample folder from the example data. `layout` is "outs" for the
# standard folders, or "flat" for the matrix files directly in the sample
# folder. Returns the sample folder.
makeCellRangerSample <- function(root, name, layout = "outs", version = 3) {
  if (version == 3) {
    example <- "extdata/hgmm_1k_v3_20x20/outs"
    matrixDir <- "filtered_feature_bc_matrix"
  } else {
    example <- "extdata/pbmc_4k_v2_20x20/outs"
    matrixDir <- "filtered_gene_bc_matrices/GRCh38"
  }
  example <- system.file(example, package = "singleCellTK")
  sampleDir <- file.path(root, name)
  dir.create(sampleDir)
  if (layout == "outs") {
    file.copy(example, sampleDir, recursive = TRUE)
  } else {
    file.copy(list.files(file.path(example, matrixDir), full.names = TRUE),
              sampleDir)
  }
  sampleDir
}

writeMetrics <- function(dir, cells, file = "metrics_summary.csv") {
  writeLines(c("Estimated Number of Cells,Valid Barcodes",
               paste0("\"", cells, "\",97%")),
             file.path(dir, file))
}

cellRangerTable <- function(sce) {
  S4Vectors::metadata(sce)$sctk$sample_summary$cellranger
}

# The "Estimated Number of Cells" of each sample, or NULL without metrics
metricCells <- function(sce) {
  metrics <- cellRangerTable(sce)
  if (!"Estimated Number of Cells" %in% rownames(metrics)) {
    return(NULL)
  }
  stats::setNames(as.vector(metrics["Estimated Number of Cells", ]),
                  colnames(metrics))
}

test_that("metrics_summary.csv is found in the usual places (#773)", {
  root <- withr::local_tempdir()
  # in outs/, beside outs/, and with the matrix files
  standard <- makeCellRangerSample(root, "standard")
  writeMetrics(file.path(standard, "outs"), "1,001")
  beside <- makeCellRangerSample(root, "beside")
  writeMetrics(beside, "2,002")
  flat <- makeCellRangerSample(root, "flat", layout = "flat")
  writeMetrics(flat, "3,003")

  sce <- importCellRanger(sampleDirs = c(standard, beside))
  expect_equal(metricCells(sce), c(standard = "1,001", beside = "2,002"))
  sce <- importCellRangerV3(sampleDirs = c(beside, standard))
  expect_equal(metricCells(sce), c(beside = "2,002", standard = "1,001"))
  sce <- importCellRanger(sampleDirs = flat, cellRangerOuts = "")
  expect_equal(metricCells(sce), c(flat = "3,003"))
  expect_equal(rownames(cellRangerTable(sce)),
               c("Estimated Number of Cells", "Valid Barcodes"))

  # in outs/, the name may have a prefix
  file.rename(file.path(standard, "outs", "metrics_summary.csv"),
              file.path(standard, "outs", "run1_metrics_summary.csv"))
  sce <- importCellRanger(sampleDirs = standard)
  expect_equal(metricCells(sce), c(standard = "1,001"))
})

test_that("metrics are found from the matrix folder (#773)", {
  root <- withr::local_tempdir()
  v3 <- makeCellRangerSample(root, "v3")
  writeMetrics(file.path(v3, "outs"), "1,001")
  v3Matrix <- file.path(v3, "outs", "filtered_feature_bc_matrix")
  v2 <- makeCellRangerSample(root, "v2", version = 2)
  writeMetrics(file.path(v2, "outs"), "2,002")
  v2Matrix <- file.path(v2, "outs", "filtered_gene_bc_matrices", "GRCh38")
  v2Flat <- makeCellRangerSample(root, "v2Flat", "flat", version = 2)
  writeMetrics(v2Flat, "3,003")

  sce <- importCellRangerV3Sample(v3Matrix, "a")
  expect_equal(metricCells(sce), c(a = "1,001"))
  sce <- importCellRangerV2Sample(v2Matrix, "b")
  expect_equal(metricCells(sce), c(b = "2,002"))
  sce <- importCellRangerV2Sample(v2Flat, "c")
  expect_equal(metricCells(sce), c(c = "3,003"))
  sce <- importCellRangerV2(sampleDirs = v2, reference = "GRCh38")
  expect_equal(metricCells(sce), c(v2 = "2,002"))

  withr::local_dir(v3Matrix)
  sce <- importCellRangerV3Sample("./", "d")
  expect_equal(metricCells(sce), c(d = "1,001"))
})

test_that("each sample keeps its own metrics when some have none (#773)", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("s1", "s2", "s3"), makeCellRangerSample, character(1),
                 root = root)
  writeMetrics(dirs[["s2"]], "2,002")
  # A file above the sample folder belongs to something else
  writeMetrics(root, "9,999")
  # Only the exact name counts outside outs/
  writeMetrics(dirs[["s3"]], "8,888", file = "other_metrics_summary.csv")

  sce <- importCellRanger(sampleDirs = unname(dirs))
  expect_equal(metricCells(sce), c(s1 = NA, s2 = "2,002", s3 = NA))
  sce <- importCellRanger(sampleDirs = unname(dirs[c("s2", "s1")]),
                          sampleNames = c("x", "y"))
  expect_equal(metricCells(sce), c(x = "2,002", y = NA))
})

test_that("no metrics table is stored when there is no file (#773)", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("s1", "s2"), makeCellRangerSample, character(1),
                 root = root)
  expect_message(sce <- importCellRanger(sampleDirs = unname(dirs)),
                 "not found for sample: s2")
  expect_null(cellRangerTable(sce))
})

test_that("a metrics file in another format doesn't stop the import (#773)", {
  root <- withr::local_tempdir()
  dirs <- vapply(c("s1", "s2", "s3"), makeCellRangerSample, character(1),
                 root = root)
  # one row per metric, instead of one row per sample
  writeLines(c("Category,Metric Name,Metric Value", "Cells,Cells,10",
               "Cells,Median genes,20"),
             file.path(dirs[["s1"]], "metrics_summary.csv"))
  file.create(file.path(dirs[["s2"]], "metrics_summary.csv"))
  writeMetrics(file.path(dirs[["s3"]], "outs"), "3,003")

  expect_message(sce <- importCellRanger(sampleDirs = unname(dirs)),
                 "s1.*was skipped")
  expect_equal(ncol(sce), 60)
  expect_equal(metricCells(sce), c(s1 = NA, s2 = NA, s3 = "3,003"))
})

test_that("sampleNames works with cellRangerDirs alone", {
  root <- withr::local_tempdir()
  run1 <- file.path(root, "run1")
  run2 <- file.path(root, "run2")
  dir.create(run1)
  dir.create(run2)
  makeCellRangerSample(run1, "s1")
  makeCellRangerSample(run1, "s2")
  makeCellRangerSample(run2, "s3")

  for (importer in c(importCellRanger, importCellRangerV3)) {
    expect_no_error(
      sce <- importer(cellRangerDirs = c(run1, run2),
                      sampleNames = c("a", "b", "c")))
    expect_equal(rle(sce$sample)$values, c("a", "b", "c"))
    expect_equal(sub("_.*", "", colnames(sce)), sce$sample)
    expect_error(importer(cellRangerDirs = c(run1, run2),
                          sampleNames = c("a", "b")),
                 "length of 'sampleNames' does not match")
  }
})

test_that("importCellRanger() accepts 'gzipped' for each sample (#852)", {
  root <- withr::local_tempdir()
  zipped <- makeCellRangerSample(root, "zipped")
  plain <- makeCellRangerSample(root, "plain")
  # The second sample isn't compressed
  matrixDir <- file.path(plain, "outs", "filtered_feature_bc_matrix")
  for (file in list.files(matrixDir, full.names = TRUE)) {
    writeLines(readLines(file), sub("[.]gz$", "", file))
    unlink(file)
  }
  # By folder name, as in `cellRangerDirs`
  fileNames <- function(name) paste0(name, c("", ".gz"))
  run <- function(gzipped, reverse = FALSE, ...) {
    order <- if (reverse) 2:1 else 1:2
    importCellRanger(
      ..., gzipped = gzipped[order], sampleNames = c("plain", "zipped")[order],
      matrixFileNames = fileNames("matrix.mtx")[order],
      featuresFileNames = fileNames("features.tsv")[order],
      barcodesFileNames = fileNames("barcodes.tsv")[order]
    )
  }
  folders <- list(
    list(sampleDirs = c(zipped, plain), reverse = TRUE),
    list(cellRangerDirs = root),
    list(cellRangerDirs = root, sampleDirs = list(c("plain", "zipped")))
  )
  for (folder in folders) {
    for (gzipped in list(c(FALSE, TRUE), c("auto", "auto"), c("auto", TRUE))) {
      expect_no_error(sce <- do.call(run, c(list(gzipped), folder)))
      cells <- split(seq_len(ncol(sce)), sce$sample)
      expect_setequal(names(cells), c("plain", "zipped"))
      expect_equal(unname(as.matrix(counts(sce)[, cells$plain])),
                   unname(as.matrix(counts(sce)[, cells$zipped])))
    }
    tooMany <- c(list(gzipped = rep("auto", 3)),
                 folder[names(folder) != "reverse"])
    expect_error(do.call(importCellRanger, tooMany), "'gzipped'")
  }
})
