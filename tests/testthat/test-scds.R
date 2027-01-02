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

# 200 genes: cxds and bcds fail for ntop = 250 and work for 150
runScds <- function(tool, x, ...) {
  messages <- testthat::capture_messages(
    res <- do.call(tool, list(x, sample = "sample", ...))
  )
  list(res = res, messages = grep("ntop", messages, value = TRUE),
       params = S4Vectors::metadata(res)$sctk[[tool]])
}

test_that("runCxds() and runBcds() report the ntop that they used (#843)", {
  one <- scdsInput[, scdsInput$sample == "s1"]
  for (tool in c("cxds", "bcds")) {
    run <- c(cxds = "runCxds", bcds = "runBcds")[[tool]]
    lowered <- runScds(run, scdsInput, ntop = 250)
    expect_length(lowered$messages, 2)
    expect_match(lowered$messages[1],
                 paste0("'", tool, "'.*'s1'.*ntop = 150.*250"))
    expect_equal(lapply(lowered$params, `[[`, "ntop"),
                 list(s1 = 150, s2 = 150))

    # The score is that of scds with the ntop that is reported
    expected <- withr::with_seed(
      12345, getExportedValue("scds", tool)(one, ntop = 150)
    )
    score <- lowered$res[[paste0("scds_", tool, "_score")]]
    expect_equal(score[scdsInput$sample == "s1"],
                 unname(expected[[paste0(tool, "_score")]]))

    enough <- runScds(run, one, ntop = 100)
    expect_length(enough$messages, 0)
    expect_equal(enough$params$s1$ntop, 100)
  }
})

test_that("runCxdsBcdsHybrid() reports the ntop that it used (#843)", {
  one <- scdsInput[, scdsInput$sample == "s1"]
  lowered <- runScds("runCxdsBcdsHybrid", one, nTop = 250)
  expect_match(lowered$messages, "'cxds_bcds_hybrid'.*'s1'.*150.*250")
  expect_equal(lowered$params$s1$nTop, 150)
  expected <- withr::with_seed(12345, {
    scds::cxds_bcds_hybrid(one, cxdsArgs = list(ntop = 150),
                           bcdsArgs = list(ntop = 150))
  })
  expect_equal(lowered$res$scds_hybrid_score, unname(expected$hybrid_score))

  # Only one of the two values is in the lists
  lowered <- runScds("runCxdsBcdsHybrid", one, nTop = 190,
                     cxdsArgs = list(ntop = 260, binThresh = 0))
  expect_equal(lowered$params$s1$nTop, 90)
  expect_equal(lowered$params$s1$cxdsArgs, list(ntop = 160, binThresh = 0))
  expect_length(lowered$params$s1$bcdsArgs, 0)
})

test_that("the scds tools say why a sample failed (#843)", {
  input <- scdsInput[, c(which(scdsInput$sample == "s1"), 61)]
  for (tool in c("runCxds", "runBcds", "runCxdsBcdsHybrid")) {
    n <- if (tool == "runCxdsBcdsHybrid") "nTop" else "ntop"
    args <- stats::setNames(list(tool, input, 150), c("tool", "x", n))
    expect_warning(res <- do.call(runScds, args),
                   "did not complete successfully for sample: s2.*Error:.*[a-z]")
    scores <- colData(res$res)[[ncol(colData(res$res))]]
    expect_equal(is.na(scores), input$sample == "s2")
    # Nothing worked, so this is the value that was asked for
    expect_equal(res$params$s2[[n]], 150)
  }
})
