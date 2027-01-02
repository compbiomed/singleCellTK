# The scds tools with few genes: scds fails if 'ntop' is larger than the number
# of genes, so runCxds() and the others try again with fewer
makeScdsInput <- function(nGenes, nCells, seed) {
  withr::with_seed(seed, {
    means <- outer(rep(c(1, 6), length.out = nGenes), rep(1, nCells))
    group <- rep(c(FALSE, TRUE), length.out = nCells)
    means[seq_len(20), group] <- 15
    counts <- matrix(stats::rpois(length(means), means), nGenes)
  })
  dimnames(counts) <- list(paste0("g", seq_len(nGenes)),
                           paste0("s", seed, "c", seq_len(nCells)))
  sce <- SingleCellExperiment::SingleCellExperiment(
    list(counts = methods::as(counts, "CsparseMatrix"))
  )
  sce$sample <- paste0("s", seed)
  sce
}
scdsInput <- cbind(makeScdsInput(200, 60, 1), makeScdsInput(200, 50, 2))

test_that("the hybrid uses ntop of cxdsArgs and bcdsArgs in every sample", {
  run <- function(x, ...) {
    suppressMessages(
      runCxdsBcdsHybrid(x, sample = "sample", cxdsArgs = list(ntop = 40),
                        bcdsArgs = list(ntop = 90), ...)
    )
  }
  # A lower nTop, so that it doesn't fail if it is used by mistake
  both <- run(scdsInput, nTop = 150)$scds_hybrid_score
  for (s in unique(scdsInput$sample)) {
    isSample <- scdsInput$sample == s
    alone <- run(scdsInput[, isSample], nTop = 150)$scds_hybrid_score
    expect_equal(both[isSample], alone)
  }
})
