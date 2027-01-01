# Uses a small simulated reference, so nothing is downloaded.
context("Testing runSingleR with a custom reference")

set.seed(1)
genes <- paste0("g", 1:200)
types <- c("B", "NK", "T")
profiles <- matrix(rexp(600), nrow = 200, dimnames = list(genes, types))
simulateCells <- function(type) {
  counts <- matrix(rpois(200 * length(type), profiles[, type] * 5),
                   nrow = 200, dimnames = list(genes, NULL))
  sce <- SingleCellExperiment(list(logcounts = log2(counts + 1)))
  sce$cellType <- type
  sce
}
ref <- simulateCells(rep(types, each = 10))
truth <- rep(c("T", "B", "NK"), c(12, 10, 8))
sce <- simulateCells(truth)
colnames(sce) <- paste0("c", seq_len(ncol(sce)))
# Cluster names that aren't in the order of the cells
sce$cluster <- rep(c("k3", "k1", "k2"), c(12, 10, 8))

test_that("runSingleR labels cells with a custom reference", {
  expect_no_error(
    res <- runSingleR(sce, useSCERef = ref, labelColName = "cellType")
  )
  direct <- SingleR::SingleR(assay(sce, "logcounts"), ref = ref,
                             labels = ref$cellType)
  added <- setdiff(names(colData(res)), names(colData(sce)))
  expect_setequal(added,
                  paste0("SingleR_custom_cellType_",
                         c("scores", "labels", "delta.next", "pruned.labels")))
  expect_equal(res$SingleR_custom_cellType_labels, truth)
  expect_equal(res$SingleR_custom_cellType_scores, direct$scores)
  expect_equal(res$SingleR_custom_cellType_delta.next, direct$delta.next)
})

test_that("runSingleR stops if labelColName isn't in the reference", {
  expect_error(runSingleR(sce, useSCERef = ref, labelColName = "nope"),
               regexp = "labelColName not found")
})

test_that("runSingleR stores all scores when labeling by cluster", {
  # The simulated reference takes the place of the default built-in one
  local_mocked_bindings(HumanPrimaryCellAtlasData = function(...) {
    ref$label.main <- ref$cellType
    ref
  }, .package = "celldex")
  res <- runSingleR(sce, level = "main", labelByCluster = "cluster")
  direct <- SingleR::SingleR(assay(sce, "logcounts"), ref = ref,
                             labels = ref$cellType, clusters = sce$cluster)
  row <- match(sce$cluster, rownames(direct))
  expect_equal(res$SingleR_hpca_main_labels, truth)
  expect_equal(unname(res$SingleR_hpca_main_scores),
               unname(direct$scores[row, ]))
  expect_equal(colnames(res$SingleR_hpca_main_scores), types)
  expect_equal(res$SingleR_hpca_main_delta.next, direct$delta.next[row])
  expect_equal(res$SingleR_hpca_main_pruned.labels, direct$pruned.labels[row])
})

test_that("objects labeled by cluster can be combined", {
  label <- function(cells) {
    runSingleR(sce[, cells], useSCERef = ref, labelColName = "cellType",
               labelByCluster = "cluster")
  }
  # The clusters k3 and k1, then k1 and k2
  parts <- list(x = label(1:16), y = label(17:30))
  expect_no_error(res <- combineSCE(parts))
  expect_equal(res$SingleR_custom_cellType_labels, truth)
  expect_equal(res$SingleR_custom_cellType_scores,
               rbind(parts$x$SingleR_custom_cellType_scores,
                     parts$y$SingleR_custom_cellType_scores))
})
