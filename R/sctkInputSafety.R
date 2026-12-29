# Internal helpers that keep user-supplied names from being parsed as code.
#
# Column names in a SingleCellExperiment can come from data a user uploads
# (for example a colData column chosen as a covariate or batch variable).
# Pasting such a name into a formula string and calling as.formula() would
# evaluate a crafted name as R code. These helpers build models from safe,
# developer-controlled placeholder names instead.

#' Rename selected columns to safe placeholder names for model building
#'
#' Copies \code{data} with the columns named in \code{terms} renamed to
#' \code{prefix}1, \code{prefix}2, ... in order, and returns those safe names.
#' Building a model formula from the returned names, against the returned data
#' frame, produces the same design matrix as using the original names (only
#' the output column names differ) but never parses a user-supplied name as
#' code.
#'
#' @param data A data frame, or an object coercible to one (for example a
#'   \code{DataFrame}), holding the columns named in \code{terms}.
#' @param terms Character vector of column names to rename, in the order they
#'   should appear in the model. May be \code{NULL} or empty.
#' @param prefix Character scalar used to build the placeholder names. Default
#'   \code{".sctkVar"}.
#' @return A list with \code{data} (the renamed data frame) and \code{terms}
#'   (the safe names, in the same order as the input \code{terms}).
#' @noRd
.sctkSafeTerms <- function(data, terms, prefix = ".sctkVar") {
  data <- as.data.frame(data, check.names = FALSE, stringsAsFactors = FALSE)
  if (length(terms) == 0) {
    return(list(data = data, terms = character(0)))
  }
  idx <- match(terms, colnames(data))
  if (anyNA(idx)) {
    stop("Internal error in .sctkSafeTerms(): column(s) not found: ",
         paste(terms[is.na(idx)], collapse = ", "))
  }
  safe <- paste0(prefix, seq_along(terms))
  if (any(safe %in% colnames(data)[-idx])) {
    stop("Internal error in .sctkSafeTerms(): placeholder name collision.")
  }
  colnames(data)[idx] <- safe
  list(data = data, terms = safe)
}

#' Decide whether the Shiny app may browse the server's filesystem
#'
#' @param option The \code{allowLocalFileAccess} Shiny option, set by
#'   \code{singleCellTK()}. Read from Shiny when missing.
#' @param envValue The value of the \code{SCTK_ALLOW_LOCAL_FILE_ACCESS}
#'   environment variable. Read from the environment when missing.
#' @return \code{TRUE} if the server-side directory browser may be used.
#'   Access is off if either setting turns it off. The variable is for
#'   deployments that run the app folder directly (such as Shiny Server)
#'   and so never call \code{singleCellTK()}. A value it does not recognise
#'   turns access off.
#' @noRd
.sctkAllowLocalFileAccess <- function(option, envValue) {
  if (missing(option)) {
    option <- shiny::getShinyOption("allowLocalFileAccess", default = TRUE)
  }
  if (missing(envValue)) {
    envValue <- Sys.getenv("SCTK_ALLOW_LOCAL_FILE_ACCESS", unset = "")
  }
  envValue <- tolower(trimws(envValue))
  envAllows <- envValue %in% c("", "true", "t", "1", "yes", "on")
  isTRUE(option) && envAllows
}
