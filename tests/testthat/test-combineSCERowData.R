# rowData in combineSCE(): column names, conflicts between the objects, and the
# order of genes and columns (#838)
makeRowSCE <- function(genes, ..., prefix = "c") {
  counts <- matrix(seq_len(2 * length(genes)), length(genes),
                   dimnames = list(genes, paste0(prefix, 1:2)))
  sce <- SingleCellExperiment::SingleCellExperiment(
    list(counts = methods::as(counts, "CsparseMatrix"))
  )
  rowData(sce) <- S4Vectors::DataFrame(..., row.names = genes,
                                       check.names = FALSE)
  sce
}
conflict <- "Conflicts were found.*first object"

test_that("rowData names with spaces are kept", {
  a <- makeRowSCE(c("g2", "g1"), `gene name` = c("two", "one"))
  b <- makeRowSCE(c("g3", "g1"), `gene name` = c("three", "one"),
                  `only b` = c(3, 1), prefix = "d")
  expect_no_warning(res <- combineSCE(list(a = a, b = b)))
  expect_equal(rownames(res), c("g2", "g1", "g3"))
  expect_equal(names(rowData(res)), c("rownames", "gene name", "only b"))
  expect_equal(rowData(res)$`gene name`, c("two", "one", "three"))
  expect_equal(rowData(res)$`only b`, c(NA, 1, 3))
  expect_no_error(res <- combineSCE(list(a = a, b = b), by.r = "gene name"))
  expect_equal(rowData(res)$`gene name`, c("two", "one", "three"))
})

test_that("the first object's rowData is kept in a conflict", {
  a <- makeRowSCE(c("g1", "g2"), info = c("zzz", "same"))
  b <- makeRowSCE(c("g1", "g2"), info = c("aaa", "same"), prefix = "d")
  expect_warning(res <- combineSCE(list(a = a, b = b)), conflict)
  expect_equal(rowData(res)$info, c("zzz", "same"))
  expect_warning(res <- combineSCE(list(b = b, a = a)), conflict)
  expect_equal(rowData(res)$info, c("aaa", "same"))
})

test_that("conflicts between three objects follow their order", {
  a <- makeRowSCE(c("g1", "g2", "g3"), info = c("z", NA, NA),
                  kind = factor(c("u", "v", "u")))
  b <- makeRowSCE(c("g3", "g2", "g1"), info = c(NA, "y", "b"), onlyB = 3:1,
                  kind = factor(c("w", "v", "u")), prefix = "d")
  third <- makeRowSCE(c("g2", "g3", "g1", "g4"), info = c("a", "x", "a", "q"),
                      onlyC = 1:4, prefix = "e")
  expect_warning(res <- combineSCE(list(a = a, b = b, third = third)), conflict)
  info <- as.data.frame(rowData(res))
  expect_equal(rownames(info), c("g1", "g2", "g3", "g4"))
  # A missing value comes from the next object that has one
  expect_equal(info$info, c("z", "y", "x", "q"))
  expect_equal(as.character(info$kind), c("u", "v", "u", NA))
  expect_equal(levels(info$kind), c("u", "v", "w"))
  expect_equal(info$onlyB, c(1, 2, 3, NA))
  expect_equal(info$onlyC, c(3, 1, 2, 4))
})

test_that("a gene that is repeated in an object keeps its first row", {
  a <- makeRowSCE(c("g2", "g1", "g2"), info = c("z", "one", "a"))
  b <- makeRowSCE(c("g1", "g2"), info = c("one", "b"), prefix = "d")
  expect_warning(res <- combineSCE(list(a = a, b = b)), conflict)
  expect_equal(rowData(res)$info, c("z", "one"))
  expect_equal(unname(as.matrix(counts(res))[, "c1"]), c(1, 2))
  # Without a conflict between the objects, there is nothing to warn about
  expect_no_warning(res <- combineSCE(list(a = a, a[1:2, ])))
  expect_equal(rowData(res)$info, c("z", "one"))
})

test_that("by.r keeps the values of each object apart", {
  a <- makeRowSCE(c("g2", "g1"), id = c("i2", "i1"), info = c("z", "y"))
  b <- makeRowSCE(c("g1", "g3"), id = c("i1", "i3"), info = c("b", "c"),
                  prefix = "d")
  expect_no_warning(res <- combineSCE(list(a = a, b = b), by.r = "id"))
  expect_equal(rowData(res)$id, c("i2", "i1", "i3"))
  expect_equal(rowData(res)$info.x, c("z", "y", NA))
  expect_equal(rowData(res)$info.y, c(NA, "b", "c"))
})

test_that("objects without rowData columns can be combined", {
  a <- makeRowSCE(c("g2", "g1"))
  b <- makeRowSCE(c("g1", "g3"), prefix = "d")
  res <- combineSCE(list(a = a, b = b))
  expect_equal(rowData(res)$rownames, c("g2", "g1", "g3"))
})
