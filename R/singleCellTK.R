#' Run the single cell analysis app
#'
#' Use this function to run the single cell analysis app.
#'
#' @param inSCE Input \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object.
#' @param includeVersion Include the version number in the SCTK header. The
#' default is TRUE.
#' @param theme The bootswatch theme to use for the singleCellTK UI. The default
#' is 'flatly'.
#' @param allowLocalFileAccess Logical scalar. Whether the app offers the
#' server-side directory browser, used to import preprocessing output from
#' folders on the machine the app runs on. Keep the default \code{TRUE} for
#' the usual single-user or local use. Set to \code{FALSE} for a shared or
#' public deployment, so that visitors cannot browse the server's files.
#' Deployments that run the app folder directly (such as Shiny Server) and
#' never call \code{singleCellTK()} can instead set the environment variable
#' \code{SCTK_ALLOW_LOCAL_FILE_ACCESS=false}. The browser is off if either
#' setting turns it off.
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
                         allowLocalFileAccess = TRUE) {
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
