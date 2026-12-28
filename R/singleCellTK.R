#' Run the single cell analysis app
#'
#' Use this function to run the single cell analysis app.
#'
#' @param inSCE Input \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object.
#' @param includeVersion Include the version number in the SCTK header. The
#' default is TRUE.
#' @param theme The bootswatch theme to use for the singleCellTK UI. The default
#' is 'flatly'.
#' @param allowLocalFileAccess Logical scalar. Whether the app may read files
#' from the server it runs on: the server-side directory browser used to import
#' preprocessing output, and the import of serialized objects (\code{.rds})
#' uploaded by the user. Keep the default \code{TRUE} for the usual single-user
#' or local use. Set to \code{FALSE} for a shared or public deployment, where
#' an anonymous visitor should not be able to browse the server's filesystem or
#' have the server load arbitrary serialized objects.
#'
#' @import GSVAdata Biobase DelayedArray
#'
#' @return The shiny app will open
#' @export
#' @examples
#' \dontrun{
#' #Upload data through the app
#' singleCellTK()
#'
#' # Load the app with a SingleCellExperiment object
#' data("mouseBrainSubsetSCE")
#' singleCellTK(mouseBrainSubsetSCE)
#' }
singleCellTK <- function(inSCE=NULL, includeVersion=TRUE, theme='yeti',
                         allowLocalFileAccess=TRUE) {
  appDir <- system.file("shiny", package = "singleCellTK")
  if (!is.null(inSCE) & is.null(rownames(inSCE))){
    stop("ERROR: No row names (gene names) found.")
  }
  shiny::shinyOptions(inputSCEset = inSCE)
  shiny::shinyOptions(includeVersion = includeVersion)
  shiny::shinyOptions(theme = theme)
  shiny::shinyOptions(allowLocalFileAccess = isTRUE(allowLocalFileAccess))
  shiny::runApp(appDir, display.mode = "normal")
}
