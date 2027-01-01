context("Testing gene sets in runPerCellQC")

set.seed(1)
genes <- c(paste0("g", 1:17), "MT-A", "MT-B", "MT-C")
counts <- matrix(rpois(20 * 6, 3), nrow = 20,
                 dimnames = list(genes, paste0("c", 1:6)))
sce <- SingleCellExperiment(list(counts = counts))
rowData(sce)$other <- paste0("id", 1:20)
geneSet <- function(name, ids, location = "") {
  GSEABase::GeneSet(ids, setName = name, shortDescription = location)
}
# "one" has no location, which means rownames; "two" is found in rowData
sets <- GSEABase::GeneSetCollection(list(
  geneSet("one", genes[1:5]),
  geneSet("two", paste0("id", 6:9), location = "other")
))

expectSetMetrics <- function(res, prefix, rows) {
  cd <- colData(res)
  sums <- colSums(counts[rows, ])
  expect_equal(cd[[paste0(prefix, "_sum")]], unname(sums))
  expect_equal(cd[[paste0(prefix, "_detected")]],
               unname(colSums(counts[rows, ] > 0)))
  expect_equal(cd[[paste0(prefix, "_percent")]],
               unname(sums / colSums(counts) * 100))
}

test_that("mitoGeneLocation = NULL skips the mitochondrial metrics", {
  expect_no_error(res <- runPerCellQC(sce, mitoGeneLocation = NULL))
  expect_equal(res$sum, unname(colSums(counts)))
  expect_equal(res$detected, unname(colSums(counts > 0)))
  expect_false(any(grepl("mito", names(colData(res)))))
})

test_that("a wrong mitoGeneLocation still stops", {
  expect_error(runPerCellQC(sce, mitoGeneLocation = "nope"),
               regexp = "mitoGeneLocation")
})

test_that("a collection may have two gene sets", {
  expect_no_error(
    res <- runPerCellQC(sce, mitoGeneLocation = NULL, geneSetCollection = sets)
  )
  expectSetMetrics(res, "subsets_one", 1:5)
  expectSetMetrics(res, "subsets_two", 6:9)
})

test_that("a collection is measured together with mitochondrial genes", {
  expect_no_error(res <- runPerCellQC(sce, geneSetCollection = sets))
  expectSetMetrics(res, "subsets_one", 1:5)
  expectSetMetrics(res, "subsets_two", 6:9)
  expectSetMetrics(res, "mito", 18:20)
  expect_equal(res$sum, unname(colSums(counts)))
})
