# The Find Marker tab of the Shiny app
context("Testing the Find Marker tab of the Shiny app")

markers <- data.frame(Gene = c("a", "b", "a"), Log2_FC = c(3, 2, 1),
                      Pvalue = 0.01, FDR = c(0.01, 0.02, 0.2),
                      group = c("x", "x", "y"))
markerSCE <- SingleCellExperiment(
  list(counts = matrix(1, 2, 4, dimnames = list(c("a", "b"), LETTERS[1:4]))),
  colData = DataFrame(group = c("x", "x", "y", "y")),
  metadata = list(findMarker = markers)
)

test_that("all markers are in the downloaded file", {
  .testServerCode(.serverCode(outputs = "fmDownload"), markerSCE, {
    session$setInputs(fmCluster = "group")
    file <- output$fmDownload
    expect_equal(basename(file), "findMarkerResult_group.csv")
    expect_equal(utils::read.csv(file), markers)
  })
})
