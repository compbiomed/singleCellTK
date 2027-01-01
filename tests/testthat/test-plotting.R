library(singleCellTK)
library(ggplot2)

test_that(desc = "Testing plotBubble.R", {
  data("scExample")
  
  bubblePlot <- plotBubble(sce, useAssay="counts", feature="B2M", displayName="feature_name", groupNames="type", title="cluster test")
  
  testthat::expect_true(is.ggplot(bubblePlot))
})

test_that("plotBcdsResults() plots the BCDS results", {
  counts <- matrix(seq_len(80), nrow = 4,
                   dimnames = list(paste0("g", seq_len(4)),
                                   paste0("c", seq_len(20))))
  inSCE <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  umap <- matrix(sin(seq_len(40)), ncol = 2,
                 dimnames = list(colnames(inSCE), c("UMAP_1", "UMAP_2")))
  reducedDim(inSCE, "UMAP") <- umap
  sample <- rep(c("A", "B"), 10)
  score <- seq(0, 1, length.out = 20)
  inSCE$scds_bcds_score <- score
  inSCE$scds_bcds_call <- ifelse(score > 0.8, "Doublet", "Singlet")

  # Only runBcds() was run
  expect_no_error(plotBcdsResults(inSCE, sample = sample,
                                  combinePlot = "none"))

  # With CXDS results as well, every plot must still use the BCDS columns
  inSCE$scds_cxds_score <- rev(score)
  inSCE$scds_cxds_call <- "Singlet"
  plotted <- character()
  record <- function(column) {
    plotted <<- c(plotted, column)
    ggplot2::ggplot()
  }
  local_mocked_bindings(
    plotSCEViolinColData = function(..., coldata) record(coldata),
    plotSCEDensityColData = function(..., coldata) record(coldata),
    plotSCEDimReduceColData = function(..., colorBy) record(colorBy),
    .package = "singleCellTK"
  )
  plotBcdsResults(inSCE, sample = sample, combinePlot = "none")
  # One violin plot of all samples, then for each sample a density plot, a
  # violin plot, and UMAPs of the score and the call
  expect_identical(sort(plotted), rep(c("scds_bcds_call", "scds_bcds_score"),
                                      c(2, 7)))
})
