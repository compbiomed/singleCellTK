context("Testing the code of the Shiny server")

test_that("server.R has no leftover debug saveRDS() calls", {
  path <- system.file("shiny", "server.R", package = "singleCellTK")
  code <- parse(path, keep.source = FALSE)
  fixedNames <- character()
  walk <- function(x) {
    if (is.call(x)) {
      if (identical(x[[1]], as.name("saveRDS"))) {
        file <- match.call(saveRDS, x)$file
        if (is.character(file)) fixedNames <<- c(fixedNames, file)
      }
    }
    if (is.call(x) || is.expression(x) || is.pairlist(x)) {
      for (part in as.list(x)) {
        if (!missing(part)) walk(part)
      }
    }
  }
  walk(code)
  expect_equal(fixedNames, character())
})
