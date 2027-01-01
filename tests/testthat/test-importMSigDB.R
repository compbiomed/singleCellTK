# importGeneSetsFromMSigDB(), with msigdbr replaced so that nothing is
# downloaded

test_that("importGeneSetsFromMSigDB keeps categories apart", {
  data("scExample", package = "singleCellTK", envir = environment())
  genes <- rownames(sce)
  # "H" has more gene sets than "C2-CP"
  fakeMsigdbr <- function(species, collection, subcollection) {
    setNames <- if (collection == "H") paste0("H_", 1:3) else "CP_1"
    data.frame(gs_name = rep(setNames, each = 2),
               gene_symbol = genes[seq_len(2 * length(setNames))])
  }
  testthat::local_mocked_bindings(
    msigdbr = fakeMsigdbr,
    msigdbr_species = function() data.frame(species_name = "Homo sapiens"),
    .package = "msigdbr")

  sce <- importGeneSetsFromMSigDB(sce, categoryIDs = c("H", "C2-CP"),
                                  verbose = FALSE)
  expect_equal(getGenesetNamesFromCollection(sce, "H"),
               c("H_1", "H_2", "H_3"))
  expect_equal(getGenesetNamesFromCollection(sce, "C2-CP"), "CP_1")
})
