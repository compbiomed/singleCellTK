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
  # optional = TRUE keeps names as they are; check.names is ignored for a
  # Bioconductor DataFrame, which would otherwise rewrite them.
  data <- as.data.frame(data, optional = TRUE, stringsAsFactors = FALSE)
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

#' Resolve a Shiny directory-browser selection to a path under its root
#'
#' @param roots Named character vector of browser roots.
#' @param selection The value of a \code{shinyDirButton} input.
#' @param allowed Whether the server-side directory browser is turned on.
#' @return The selected directory as a path string. The selection comes from
#'   the client, which can send any value, so this refuses when the browser
#'   is turned off, refuses an unknown root, and refuses any '..' path part,
#'   including one inside a segment such as "../../etc" or "a\\..\\b".
#' @noRd
.sctkResolveDirSelection <- function(roots, selection, allowed = TRUE) {
  if (!isTRUE(allowed)) {
    stop("The server-side directory browser is turned off.")
  }
  root <- selection$root
  if (!is.character(root) || length(root) != 1 || !root %in% names(roots)) {
    stop("Invalid directory selection: unknown root.")
  }
  segments <- as.character(unlist(selection$path[-1]))
  parts <- unlist(strsplit(segments, "[/\\\\]"))
  if (any(parts == "..")) {
    stop("Invalid directory selection: path traversal ('..') is not allowed.")
  }
  paste0(roots[[root]], paste(segments, collapse = .Platform$file.sep))
}

# Python source for .sctkLoadNpyStrings(). An object-dtype .npy file stores
# a pickle, and numpy.load(allow_pickle = TRUE) would run any code a crafted
# pickle names. This unpickler allows only the numpy names that a pickled
# object array of strings needs (scalar() rebuilds numpy string items), and
# the result must be an array of strings. A bytes array is decoded.
.sctkNpyLoaderPy <- paste(
  "def load_strings(path):",
  "    import pickle",
  "    import numpy as np",
  "    from numpy.lib import format as npformat",
  "    allowed = {('numpy.core.multiarray', '_reconstruct'),",
  "               ('numpy._core.multiarray', '_reconstruct'),",
  "               ('numpy.core.multiarray', 'scalar'),",
  "               ('numpy._core.multiarray', 'scalar'),",
  "               ('numpy', 'ndarray'), ('numpy', 'dtype')}",
  "    class SafeUnpickler(pickle.Unpickler):",
  "        def find_class(self, module, name):",
  "            if (module, name) in allowed:",
  "                return super().find_class(module, name)",
  "            raise pickle.UnpicklingError(",
  "                'refusing to load %s.%s from a .npy file' % (module, name))",
  "    with open(path, 'rb') as fh:",
  "        version = npformat.read_magic(fh)",
  "        if version == (1, 0):",
  "            dtype = npformat.read_array_header_1_0(fh)[2]",
  "        elif version == (2, 0):",
  "            dtype = npformat.read_array_header_2_0(fh)[2]",
  "        else:",
  "            raise ValueError('unsupported .npy version %s' % (version,))",
  "        if dtype.hasobject:",
  "            arr = SafeUnpickler(fh).load()",
  "        else:",
  "            fh.seek(0)",
  "            arr = np.load(fh, allow_pickle=False)",
  "    if not isinstance(arr, np.ndarray):",
  "        raise ValueError('the .npy file does not hold an array')",
  "    values = arr.ravel().tolist()",
  "    if arr.dtype.hasobject:",
  "        if not all(isinstance(v, str) for v in values):",
  "            raise ValueError('the .npy object array is not all strings')",
  "        return values",
  "    return [v.decode('utf-8') if isinstance(v, bytes) else str(v)",
  "            for v in values]",
  sep = "\n"
)

#' Load a .npy array of strings without unpickling arbitrary objects
#'
#' Optimus writes its cell and gene index files as object-dtype arrays,
#' which numpy can only read by unpickling. This reads them with a
#' restricted unpickler (see \code{.sctkNpyLoaderPy}) so a crafted file
#' cannot run code.
#'
#' @param path Path to a .npy file.
#' @return A character vector.
#' @noRd
.sctkLoadNpyStrings <- function(path) {
  py <- reticulate::py_run_string(.sctkNpyLoaderPy, local = TRUE)
  as.character(unlist(py[["load_strings"]](path)))
}
