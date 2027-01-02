#' @title Detecting and correct contamination with SoupX
#' @description A wrapper function for \link[SoupX]{autoEstCont} and
#' \link[SoupX]{adjustCounts}. Identify potential contamination from
#' experimental factors such as ambient RNA. Visit
#' \href{https://rawcdn.githack.com/constantAmateur/SoupX/204b602418df12e9fdb4b68775a8b486c6504fe4/inst/doc/pbmcTutorial.html}{their vignette}
#' for better understanding.
#' @param inSCE A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object.
#' @param sample A single character specifying a name that can be found in
#' \code{colData(inSCE)} to directly use the cell annotation; or a character
#' vector with as many elements as cells to indicates which sample each cell
#' belongs to. SoupX will be run on cells from each sample separately. Default
#' \code{NULL}.
#' @param useAssay A single character string specifying which assay in
#' \code{inSCE} to use. Default \code{'counts'}.
#' @param background A numeric matrix of counts or a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object with the matrix in \code{assay}
#' slot. It should have the same structure as \code{inSCE} except it contains
#' the matrix including empty droplets. Default \code{NULL}.
#' @param bgAssayName A single character string specifying which assay in
#' \code{background} to use when \code{background} is a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. If \code{NULL}, the function
#' will use the same value as \code{useAssay}. Default \code{NULL}.
#' @param bgBatch The same thing as \code{sample} but for \code{background}. Can
#' be a single character only when \code{background} is a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. Default \code{NULL}.
#' @param assayName A single character string of the output corrected matrix.
#' Default \code{"SoupX"} when not using a background, otherwise,
#' \code{"SoupX_bg"}.
#' @param cluster Prior knowledge of clustering labels on cells. A single
#' character string for specifying clustering label stored in
#' \code{colData(inSCE)}, or a character vector with as many elements as cells.
#' When not supplied, cells are clustered with the steps of
#' \code{scran::quickCluster} (method "igraph"), computed with scrapper and
#' bluster.
#' Each sample needs at least two clusters. Automatic clustering merges clusters
#' with fewer than 100 cells, so supply labels for small samples.
#' @param reducedDimName A single character string of the prefix of output
#' corrected embedding matrix for each sample. Default \code{"SoupX_UMAP_"} when
#' not using a background, otherwise, \code{"SoupX_bg_UMAP_"}.
#' @param tfidfMin Numeric. Minimum value of tfidf to accept for a marker gene.
#' Default \code{1}. See \code{?SoupX::autoEstCont}.
#' @param soupQuantile Numeric. Only use genes that are at or above this
#' expression quantile in the soup. This prevents inaccurate estimates due to
#' using genes with poorly constrained contribution to the background. Default
#' \code{0.9}. See \code{?SoupX::autoEstCont}.
#' @param maxMarkers Integer. If we have heaps of good markers, keep only the
#' best maxMarkers of them. Default \code{100}. See \code{?SoupX::autoEstCont}.
#' @param contaminationRange Numeric vector of two elements. This constrains
#' the contamination fraction to lie within this range. Must be between 0 and 1.
#' The high end of this range is passed to
#' \code{\link[SoupX]{estimateNonExpressingCells}} as
#' \code{maximumContamination}. Default \code{c(0.01, 0.8)}. See
#' \code{?SoupX::autoEstCont}.
#' @param rhoMaxFDR Numeric. False discovery rate passed to
#' \code{\link[SoupX]{estimateNonExpressingCells}}, to test if rho is less than
#' \code{maximumContamination}. Default \code{0.2}. See
#' \code{?SoupX::autoEstCont}.
#' @param priorRho Numeric. Mode of gamma distribution prior on contamination
#' fraction. Default \code{0.05}. See \code{?SoupX::autoEstCont}.
#' @param priorRhoStdDev Numeric. Standard deviation of gamma distribution prior
#' on contamination fraction. Default \code{0.1}. See
#' \code{?SoupX::autoEstCont}.
#' @param forceAccept Logical. Should we allow very high contamination fractions
#' to be used. Passed to \code{\link[SoupX]{setContaminationFraction}}. Default
#' \code{FALSE}. See \code{?SoupX::autoEstCont}.
#' @param adjustMethod Character. Method to use for correction. One of
#' \code{'subtraction'}, \code{'soupOnly'}, or \code{'multinomial'}. Default
#' \code{'subtraction'}. See \code{?SoupX::adjustCounts}.
#' @param roundToInt Logical. Should the resulting matrix be rounded to
#' integers? Default \code{FALSE}. See \code{?SoupX::adjustCounts}.
#' @param tol Numeric. Allowed deviation from expected number of soup counts.
#' Don't change this. Default \code{0.001}. See \code{?SoupX::adjustCounts}.
#' @param pCut Numeric. The p-value cut-off used when
#' \code{method = 'soupOnly'}. Default \code{0.01}. See
#' \code{?SoupX::adjustCounts}.
#' @return The input \code{inSCE} object with \code{soupX_nUMIs},
#' \code{soupX_clustrers}, \code{soupX_contamination} appended to \code{colData}
#' slot; \code{soupX_{sample}_est} and \code{soupX_{sample}_counts} for each
#' sample appended to \code{rowData} slot; and other computational metrics at
#' \code{getSoupX(inSCE)}. Replace "soupX" to "soupX_bg" when \code{background}
#' is used.
#' @details SoupX can fail on a sample, for example when it has too few cells or
#' no clear marker genes. That sample is skipped with a warning that gives the
#' reason, and the other samples are still corrected. For the cells of a skipped
#' sample, the output assay holds their \bold{uncorrected} counts, the new
#' \code{colData} columns are \code{NA}, and \code{getSoupX(inSCE)} has no
#' entry. If SoupX fails on every sample, \code{inSCE} is returned unchanged,
#' with a warning. Check for warnings before using the corrected assay.
#' @seealso plotSoupXResults
#' @export
#' @author Yichen Wang
#' @examples
#' \dontrun{
#' # SoupX does not work for toy example,
#' sce <- importExampleData("pbmc3k")
#' sce <- runSoupX(sce, sample = "sample")
#' plotSoupXResults(sce, sample = "sample")
#' }
runSoupX <- function(inSCE,
                     sample = NULL,
                     useAssay = "counts",
                     background = NULL,
                     bgAssayName = NULL,
                     bgBatch = NULL,
                     assayName = ifelse(is.null(background),
                                        "SoupX", "SoupX_bg"),
                     cluster = NULL,
                     reducedDimName = ifelse(is.null(background),
                                        "SoupX_UMAP_", "SoupX_bg_UMAP_"),
                     tfidfMin = 1,
                     soupQuantile = 0.9,
                     maxMarkers = 100,
                     contaminationRange = c(0.01, 0.8),
                     rhoMaxFDR = 0.2,
                     priorRho = 0.05,
                     priorRhoStdDev = 0.1,
                     forceAccept = FALSE,
                     adjustMethod = c("subtraction", "soupOnly", "multinomial"),
                     roundToInt = FALSE,
                     tol = 0.001,
                     pCut = 0.01) {
  SingleBGBatchForAllBatch <- FALSE
  adjustMethod <- match.arg(adjustMethod)
  .checkSoupXAssays(inSCE, useAssay, background, bgAssayName)
  cellCluster <- .getSoupXClusters(inSCE, cluster)
  if (!is.null(sample)) {
    # Results are stored by sample name, so labels must be character
    sample <- as.character(.manageCellVar(inSCE, var = sample))
    if (anyNA(sample)) {
      stop("'sample' must not have missing values")
    }
    uniqSample <- unique(sample)
    if (!is.null(background)) {
      if (is.null(bgBatch)) {
        # 'sample' specified, 'bgBatch' not
        bgBatch <- rep("all_cells", ncol(background))
        SingleBGBatchForAllBatch <- TRUE
      } else {
        # 'sample' & 'bgBatch' both specified
        if (length(bgBatch) == 1) {
          bgAnnotations <- SummarizedExperiment::colData(background)
          if (!bgBatch %in% names(bgAnnotations)) {
            stop("Specified bgBatch variable not found in background colData")
          }
          bgBatch <- bgAnnotations[[bgBatch]]
        } else if (length(bgBatch) != ncol(background)) {
          stop("'bgBatch' must be the same length as the number of columns ",
               "in 'background'")
        }
        bgBatch <- as.character(bgBatch)
        if (anyNA(bgBatch)) {
          stop("'bgBatch' must not have missing values")
        }
        # Check 'sample's in cell matrix can all be found in bgBatch
        if (!all(sample %in% bgBatch)) {
          stop("Not all samples can be found in 'bgBatch'.")
        }
      }
    }
  } else {
    # 'sample' not specified.
    sample <- rep("all_cells", ncol(inSCE))
    if (!is.null(background)) {
      if (!is.null(bgBatch)) {
        warning("Using all background because 'sample' not specified.")
      }
      bgBatch <- rep("all_cells", ncol(background))
    }
    uniqSample <- "all_cells"
  }

  message(date(), " ... Running 'SoupX'")

  results <- list()
  sampleIdx <- list()
  failures <- character()
  for (s in uniqSample) {
    message(date(), " ... Running 'SoupX' on sample: ", s)
    cellIdx <- sample == s
    sampleIdx[[s]] <- cellIdx
    tempBG <- background
    if (!is.null(background) && !isTRUE(SingleBGBatchForAllBatch)) {
      tempBG <- background[, bgBatch == s, drop = FALSE]
    }
    # SoupX can fail on one sample, for example if it finds no marker genes
    res <- tryCatch(
      .SoupXOneBatch(inSCE = inSCE[, cellIdx],
                     useAssay = useAssay,
                     background = tempBG,
                     bgAssayName = bgAssayName,
                     cluster = cellCluster[cellIdx],
                     reducedDimName = reducedDimName,
                     tfidfMin = tfidfMin,
                     soupQuantile = soupQuantile,
                     maxMarkers = maxMarkers,
                     contaminationRange = contaminationRange,
                     rhoMaxFDR = rhoMaxFDR,
                     priorRho = priorRho,
                     priorRhoStdDev = priorRhoStdDev,
                     forceAccept = forceAccept,
                     adjustMethod = adjustMethod,
                     roundToInt = roundToInt,
                     tol = tol,
                     pCut = pCut),
      error = function(cond) cond
    )
    if (inherits(res, "error")) {
      failures[s] <- conditionMessage(res)
    } else {
      results[[s]] <- res
    }
  }
  if (length(results) == 0) {
    warning("SoupX failed, so 'inSCE' is returned unchanged.",
            paste0("\nSample '", names(failures), "': ", failures),
            call. = FALSE)
    return(inSCE)
  }

  # Names of the outputs in colData and rowData, and in the metadata
  resultName <- ifelse(is.null(background), "soupX", "soupX_bg")
  metaName <- ifelse(is.null(background), "runSoupX", "runSoupX_bg")
  nUMIsCol <- paste0(resultName, "_nUMIs")
  clustersCol <- paste0(resultName, "_clusters")
  contaminationCol <- paste0(resultName, "_contamination")

  # Initiate new assay by copying the input selection
  # And then replace with new value at sample indices
  # Similarly for colData and rowData
  corrAssay <- SummarizedExperiment::assay(inSCE, useAssay)
  newColData <- SummarizedExperiment::colData(inSCE)
  newColData[[nUMIsCol]] <- NA
  newColData[[clustersCol]] <- NA
  newColData[[contaminationCol]] <- NA
  newRowData <- SummarizedExperiment::rowData(inSCE)

  # The new columns replace those of an earlier run, so drop the rest of it. Its
  # sample labels can be different, and are not always the names of oldRuns,
  # because combineSCE() changes these.
  oldRuns <- S4Vectors::metadata(inSCE)$sctk[[metaName]]
  oldLabels <- lapply(names(oldRuns), function(run) {
    labels <- oldRuns[[run]]$param$sample
    if (is.null(labels)) run else unique(as.character(labels))
  })
  oldDims <- unlist(lapply(oldRuns, function(x) x$param$reducedDimName))
  S4Vectors::metadata(inSCE)$sctk[[metaName]] <- NULL
  for (s in union(unlist(oldLabels), names(failures))) {
    newRowData[[paste0(resultName, "_", s, "_est")]] <- NULL
    newRowData[[paste0(resultName, "_", s, "_counts")]] <- NULL
    oldDim <- paste0(reducedDimName, s)
    # Users can have an embedding of their own with such a name
    isOwn <- !oldDim %in% oldDims && !s %in% names(failures)
    if (oldDim %in% SingleCellExperiment::reducedDimNames(inSCE) && !isOwn) {
      SingleCellExperiment::reducedDim(inSCE, oldDim) <- NULL
    }
  }

  for (s in names(results)) {
    idx <- sampleIdx[[s]]
    sc <- results[[s]]$sc
    corrected <- results[[s]]$out
    if (is.matrix(corrAssay)) {
      # A sparse matrix can't be assigned into a dense one
      corrected <- as.matrix(corrected)
    }
    corrAssay[, idx] <- corrected
    meta <- sc$fit
    meta$nDropUMIs <- sc$nDropUMIs
    meta$param <- list(sample = sample, useAssay = useAssay,
                       bgAssayName = bgAssayName, bgBatch = bgBatch,
                       assayName = assayName,
                       tfidfMin = tfidfMin,
                       soupQuantile = soupQuantile,
                       maxMarkers = maxMarkers,
                       contaminationRange = contaminationRange,
                       rhoMaxFDR = rhoMaxFDR,
                       priorRho = priorRho,
                       priorRhoStdDev = priorRhoStdDev,
                       forceAccept = forceAccept,
                       adjustMethod = adjustMethod,
                       roundToInt = roundToInt,
                       tol = tol,
                       pCut = pCut,
                       reducedDimName = paste0(reducedDimName, s),
                       sessionInfo = utils::sessionInfo())
    if (!is.null(cluster)) {
      meta$param$cluster <- cluster
    } else {
      meta$param$cluster <- clustersCol
    }
    getSoupX(inSCE, sampleID = s, background = !is.null(background)) <- meta

    # Output inSCE need to have separated UMAP calculated for each sample
    sampleUMAP <- matrix(nrow = ncol(inSCE), ncol = 2)
    rownames(sampleUMAP) <- colnames(inSCE)
    sampleUMAP[idx] <- results[[s]]$umap
    newDim <- paste0(reducedDimName, s)
    SingleCellExperiment::reducedDim(inSCE, newDim) <- sampleUMAP

    newColData[[nUMIsCol]][idx] <- sc$metaData$nUMIs
    newColData[[clustersCol]][idx] <- paste0(s, "-", sc$metaData$clusters)
    newColData[[contaminationCol]][idx] <- sc$metaData$rho
    newRowData[[paste0(resultName, "_", s, "_est")]] <- sc$soupProfile$est
    newRowData[[paste0(resultName, "_", s, "_counts")]] <-
      sc$soupProfile$counts
  }
  expData(inSCE, assayName, tag = "raw") <- corrAssay
  inSCE <- expSetDataTag(inSCE, "raw", assayName)
  SummarizedExperiment::colData(inSCE) <- newColData
  SummarizedExperiment::rowData(inSCE) <- newRowData

  for (s in names(failures)) {
    warning("SoupX failed for sample '", s, "', which was skipped: ",
            failures[s], "\nThe counts of this sample in assay '", assayName,
            "' are uncorrected.", call. = FALSE)
  }
  inSCE
}

# Stop if the assays that runSoupX() needs are missing or don't match
.checkSoupXAssays <- function(inSCE, useAssay, background, bgAssayName) {
  if (!isTRUE(useAssay %in% SummarizedExperiment::assayNames(inSCE))) {
    stop("'useAssay' must be the name of one assay in 'inSCE'")
  }
  if (is.null(background)) {
    return(invisible(NULL))
  }
  if (inherits(background, "SingleCellExperiment")) {
    if (is.null(bgAssayName)) {
      bgAssayName <- useAssay
    }
    bgAssays <- SummarizedExperiment::assayNames(background)
    if (!isTRUE(bgAssayName %in% bgAssays)) {
      stop("'bgAssayName' must be the name of one assay in 'background'. If ",
           "it is NULL, 'useAssay' is used.")
    }
  }
  if (length(dim(background)) != 2 || is.character(background)) {
    stop("'background' must be a SingleCellExperiment or a numeric matrix")
  }
  if (nrow(background) != nrow(inSCE) ||
        !identical(rownames(background), rownames(inSCE))) {
    stop("'background' must have the same features (row names) as 'inSCE', ",
         "in the same order")
  }
}

# The cluster label of each cell, or NULL if 'cluster' is not supplied
.getSoupXClusters <- function(inSCE, cluster) {
  if (is.null(cluster)) {
    return(NULL)
  }
  annotations <- SummarizedExperiment::colData(inSCE)
  if (is.character(cluster) && length(cluster) == 1 &&
        cluster %in% names(annotations)) {
    return(annotations[[cluster]])
  }
  if (length(cluster) != ncol(inSCE)) {
    stop("'cluster' must be the name of one column in colData(inSCE), or have ",
         "one label for each cell")
  }
  cluster
}

.SoupXOneBatch <- function(inSCE,
                           useAssay,
                           background,
                           bgAssayName,
                           cluster,
                           reducedDimName,
                           tfidfMin,
                           soupQuantile,
                           maxMarkers,
                           contaminationRange,
                           rhoMaxFDR,
                           priorRho,
                           priorRhoStdDev,
                           forceAccept,
                           adjustMethod,
                           roundToInt,
                           tol,
                           pCut) {
    # Building SoupX's SoupChannel object
    toc <- expData(inSCE, useAssay)
    if (is.null(background)) {
        scNoDrops <- SoupX::SoupChannel(toc, toc, calcSoupProfile = FALSE)
        soupProf <- data.frame(row.names = rownames(toc),
                               est = rowSums(toc)/sum(toc),
                               counts = rowSums(toc))
        sc <- SoupX::setSoupProfile(scNoDrops, soupProf)
    } else {
        if (inherits(background, "SingleCellExperiment")) {
            if (is.null(bgAssayName)) {
                bgAssayName <- useAssay
            }
            tod <- SummarizedExperiment::assay(background, bgAssayName)
        } else {
            tod <- background
        }
        sc <- SoupX::SoupChannel(tod, toc)
    }

    # Adding cluster info
    if (!is.null(cluster)) {
        names(cluster) <- colnames(inSCE)
        sc <- SoupX::setClusters(sc, cluster)
    } else {
        p <- paste0(date(), " ... Cluster info not supplied. ",
                    "Generating clusters with SNN graph")
        message(p)
        suppressMessages({
            c <- .quickClusterRNA(assay(inSCE, useAssay))
            inSCE$SoupX_cluster <- c
        })
        sc <- SoupX::setClusters(sc, stats::setNames(inSCE$SoupX_cluster,
                                                    colnames(inSCE)))
    }
    .checkSoupXClusters(sc$metaData$clusters)

    sc <- SoupX::autoEstCont(sc, doPlot = FALSE, tfidfMin = tfidfMin,
                             soupQuantile = soupQuantile,
                             maxMarkers = maxMarkers,
                             contaminationRange = contaminationRange,
                             rhoMaxFDR = rhoMaxFDR, priorRho = priorRho,
                             priorRhoStdDev = priorRhoStdDev,
                             forceAccept = forceAccept)

    out <- SoupX::adjustCounts(sc, method = adjustMethod,
                               roundToInt = roundToInt, tol = tol, pCut = pCut)
    inSCE <- runQuickUMAP(inSCE, useAssay = useAssay, sample = NULL,
                          reducedDimName = "sampleUMAP", verbose = FALSE)
    return(list(sc = sc, out = out,
                umap = SingleCellExperiment::reducedDim(inSCE, "sampleUMAP")))
}

# SoupX finds marker genes by comparing clusters, so one cluster is not enough
.checkSoupXClusters <- function(clusters) {
  if (length(unique(clusters)) < 2) {
    stop("SoupX needs at least two cell clusters, but there is only one. ",
         "Automatic clustering merges clusters with fewer than 100 cells, so ",
         "it often finds only one in small samples. Supply cluster labels ",
         "with 'cluster'.")
  }
}

#' @title Get or Set SoupX Result
#' @rdname getSoupX
#' @description S4 method for getting and setting SoupX results that cannot be
#' appended to either \code{rowData(inSCE)} or \code{colData(inSCE)}.
#' @param inSCE A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. For getter method,
#' \code{\link{runSoupX}} must have been already applied.
#' @param sampleID Character vector. For getter method, the samples that should
#' be included in the returned list. Leave this \code{NULL} for all samples.
#' Default \code{NULL}. For setter method, only one sample allowed.
#' @param background Logical. Whether \code{background} was applied when
#' running \code{\link{runSoupX}}. Default \code{FALSE}.
#' @param value Dedicated list object of SoupX results.
#' @return For getter method, a list with SoupX results for specified samples.
#' For setter method, \code{inSCE} with SoupX results updated.
#' @seealso runSoupX, plotSoupXResults
#' @export
#' @examples
#' \dontrun{
#' sce <- importExampleData("pbmc3k")
#' sce <- runSoupX(sce, sample = "sample")
#' soupXResults <- getSoupX(sce)
#' }
setGeneric("getSoupX<-", function(inSCE, sampleID, background = FALSE, value)
    standardGeneric("getSoupX<-") )

#' @title Insert SoupX result to SCE object
#' @rdname getSoupX
#' @export
setGeneric("getSoupX", function(inSCE, sampleID = NULL, background = FALSE)
    standardGeneric("getSoupX") )

#' @title Get or Set SoupX Result
#' @rdname getSoupX
#' @description S4 method for getting and setting SoupX results that cannot be
#' appended to either \code{rowData(inSCE)} or \code{colData(inSCE)}.
#' @param inSCE A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. For getter method,
#' \code{\link{runSoupX}} must have been already applied.
#' @param sampleID Character vector. For getter method, the samples that should
#' be included in the returned list. Leave this \code{NULL} for all samples.
#' Default \code{NULL}. For setter method, only one sample allowed.
#' @param background Logical. Whether \code{background} was applied when
#' running \code{\link{runSoupX}}. Default \code{FALSE}.
#' @param value Dedicated list object of SoupX results.
#' @return For getter method, a list with SoupX results for specified samples.
#' For setter method, \code{inSCE} with SoupX results updated.
#' @export
setMethod("getSoupX",
          "SingleCellExperiment",
          function(inSCE,
                   sampleID = NULL,
                   background = FALSE){
    if (isTRUE(background)) {
        all.results <- S4Vectors::metadata(inSCE)$sctk$runSoupX_bg
    } else {
        # Not $runSoupX, which also finds runSoupX_bg
        all.results <- S4Vectors::metadata(inSCE)$sctk[["runSoupX"]]
    }
    if (is.null(all.results)) {
        stop("No result from 'SoupX' is found. Please run `runSoupX()` first, ",
             "or check the setting of `background`.")
    }
    results <- all.results
    if (!is.null(sampleID)) {
        # A factor or number would select results by position
        sampleID <- as.character(sampleID)
        if (!all(sampleID  %in% names(all.results))) {
            stop("Sample(s) not found in the results for tool 'SoupX': ",
                 paste(sampleID[!sampleID %in% names(all.results)], 
                       collapse = ", "))
        }
        results <- all.results[sampleID]
    }
    return(results)
})

#' @title Insert SoupX result to SCE object
#' @rdname getSoupX
#' @export
setReplaceMethod("getSoupX",
                 c("SingleCellExperiment"),
                 function(inSCE,
                          sampleID,
                          background = FALSE,
                          value) {
                     # A factor or number would set results by position
                     sampleID <- as.character(sampleID)
                     # Not $runSoupX, which also finds runSoupX_bg
                     runs <- ifelse(isTRUE(background), "runSoupX_bg",
                                    "runSoupX")
                     metadata(inSCE)$sctk[[runs]][[sampleID]] <- value
                     return(inSCE)
                 })

# The sample label of each cell and the results to plot for each sample. Results
# of a run without 'sample' are saved as "all_cells", which users won't know.
.getSoupXToPlot <- function(inSCE, sample, background) {
  results <- getSoupX(inSCE, background = background)
  # Objects from earlier versions can also hold "all_cells" from an older run
  # next to the results of each sample. Don't use it for a skipped sample.
  ranTogether <- identical(names(results), "all_cells")
  if (is.null(sample)) {
    if (!ranTogether) {
      stop("runSoupX() was run separately for each sample. Supply 'sample' ",
           "to plot the results.")
    }
    sample <- rep("all_cells", ncol(inSCE))
  } else {
    sample <- as.character(.manageCellVar(inSCE, var = sample))
    if (anyNA(sample)) {
      stop("'sample' must not have missing values")
    }
  }
  samples <- unique(sample)
  if (ranTogether) {
    # The samples were run together, so each one shows its part of that run
    results <- results[rep("all_cells", length(samples))]
    names(results) <- samples
  } else {
    skipped <- setdiff(samples, names(results))
    if (length(skipped) == length(samples)) {
      stop("Sample(s) not found in the results for tool 'SoupX': ",
           paste(samples, collapse = ", "))
    }
    results <- results[setdiff(samples, skipped)]
    if (length(skipped) > 0) {
      warning("SoupX has no results for sample(s) ",
              paste0("'", skipped, "'", collapse = ", "),
              ", so they are not plotted. runSoupX() skips samples on which ",
              "SoupX fails.", call. = FALSE)
    }
  }
  list(sample = sample, results = results)
}

#' Plot SoupX Result
#' @description This function will generate a combination of plots basing on the
#' correction done by SoupX. For each sample, there will be a UMAP with cluster
#' labeling, followed by a number of UMAPs showing the change in selected top
#' markers. The cluster labeling is what should be used for SoupX to estimate
#' the contamination. The Soup Fraction is calculated by subtracting the gene
#' expression value of the output corrected matrix from that of the original
#' input matrix, and then devided by the input.
#' @param inSCE A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. With
#' \code{\link{runSoupX}} already applied.
#' @param sample A single character specifying a name that can be found in
#' \code{colData(inSCE)}, or a vector with the sample of each cell. Use the same
#' as for \code{\link{runSoupX}}. If that was run without \code{sample}, all
#' cells are plotted together when this is \code{NULL}, or separately for each
#' sample given here. Default \code{NULL}.
#' @param background Logical. Whether \code{background} was applied when
#' running \code{\link{runSoupX}}. Default \code{FALSE}.
#' @param reducedDimName Character. The embedding to use for plotting. Leave it
#' \code{NULL} for using the sample-specific UMAPs generated when running
#' \code{\link{runSoupX}}. Default \code{NULL}.
#' @param plotNCols Integer. Number of columns for the plot grid per sample.
#' Will determine the number of top markers to show together with
#' \code{plotNRows}. Default \code{3}.
#' @param plotNRows Integer. Number of rows for the plot grid per sample. Will
#' determine the number of top markers to show together with \code{plotNCols}.
#' Default \code{2}.
#' @param baseSize Numeric. The base font size for all text. Default 12. Can be
#' overwritten by titleSize, axisSize, and axisLabelSize, legendSize,
#' legendTitleSize. Default \code{8}.
#' @param combinePlot Must be either \code{"all"}, \code{"sample"}, or
#' \code{"none"}. \code{"all"} will combine all plots into a single
#' \code{.ggplot} object, while \code{"sample"} will output a list of plots
#' separated by sample. Default \code{"all"}.
#' @param xlab Character vector. Label for x-axis. Default \code{NULL}.
#' @param ylab Character vector. Label for y-axis. Default \code{NULL}.
#' @param dim1 See \code{\link{plotSCEDimReduceColData}}. Default \code{NULL}.
#' @param dim2 See \code{\link{plotSCEDimReduceColData}}. Default \code{NULL}.
#' @param labelClusters Logical. Whether the cluster labels are plotted. Default
#' \code{FALSE}.
#' @param clusterLabelSize Numeric. Determines the size of cluster label when
#' \code{labelClusters} is set to \code{TRUE}. Default \code{3.5}.
#' @param defaultTheme Logical. Adds grid to plot when \code{TRUE}. Default
#' \code{TRUE}.
#' @param dotSize Numeric. Size of dots. Default \code{0.5}.
#' @param transparency Numeric. Transparency of the dots, values will be from 0
#' to 1. Default \code{1}.
#' @param titleSize Numeric. Size of title of plot. Default \code{15}.
#' @param axisLabelSize Numeric. Size of x/y-axis labels. Default \code{NULL}.
#' @param axisSize Numeric. Size of x/y-axis ticks. Default \code{NULL}.
#' @param legendSize Numeric. Size of legend. Default \code{NULL}.
#' @param legendTitleSize Numeric. Size of legend title. Default \code{NULL}.
#' @return ggplot object of the combination of UMAPs. See description. Samples
#' that \code{\link{runSoupX}} skipped have no plots, with a warning that names
#' them.
#' @seealso runSoupX
#' @export
#' @examples
#' \dontrun{
#' sce <- importExampleData("pbmc3k")
#' sce <- runSoupX(sce, sample = "sample")
#' plotSoupXResults(sce, sample = "sample")
#' }
plotSoupXResults <- function(inSCE,
                            sample = NULL,
                            background = FALSE,
                            reducedDimName=NULL,
                            plotNCols = 3,
                            plotNRows = 2,
                            baseSize=8,
                            combinePlot = c("all", "sample", "none"),
                            xlab=NULL,
                            ylab=NULL,
                            dim1=NULL,
                            dim2=NULL,
                            labelClusters = FALSE,
                            clusterLabelSize = 3.5,
                            defaultTheme=TRUE,
                            dotSize=0.5,
                            transparency=1,
                            titleSize=NULL,
                            axisLabelSize=NULL,
                            axisSize=NULL,
                            legendSize=NULL,
                            legendTitleSize=NULL
                            )
{
    combinePlot <- match.arg(combinePlot)
    saved <- .getSoupXToPlot(inSCE, sample, background)
    sample <- saved$sample
    samples <- unique(sample)
    results <- saved$results
    samplePlots <- list()
    # Without the samples that have no results
    for (s in names(results)) {
        param <- results[[s]]$param
        sampleIdx <- sample == s
        tmpSCE <- inSCE[,sampleIdx]
        markerTable <- results[[s]]$markersUsed
        markerTable <- markerTable[order(markerTable$qval),]
        # Iteratively pop out the top significant marker from each cluster.
        # i.e. Get top marker from c1 to cn, then the second top marker again
        # from c1 to cn, as long as there is still a marker for cn.
        uniqCluster <- unique(markerTable$cluster)
        markerToUse <- character()
        markerClusterMap <- character()
        nMarkerToUse <- plotNCols * plotNRows - 1
        nIter <- 0
        while (length(markerToUse) < nMarkerToUse) {
            nIter <- nIter + 1
            # c is the cluster to look at in this iteration
            c <- uniqCluster[(nIter - 1) %% length(uniqCluster) + 1]
            markerPerCluster <- markerTable[markerTable$cluster == c,]
            topMarker <- markerPerCluster[1, "gene"]
            markerToUse <- c(markerToUse, topMarker)
            markerClusterMap <- c(markerClusterMap, c)
            markerTable <- markerTable[-which(markerTable$gene == topMarker),]
        }
        names(markerClusterMap) <- markerToUse
        # Get the per-sample UMAP if not specifying one
        useRedDim <- reducedDimName
        if (is.null(reducedDimName)) {
            useRedDim <- param$reducedDimName
        }
        clusterCol <- param$cluster
        if (length(clusterCol) > 1) {
            # A vector of labels. runSoupX() also saved them in colData.
            clusterCol <- ifelse(isTRUE(background),
                                 "soupX_bg_clusters", "soupX_clusters")
        }
        plotList <- list(
            scatter_soupXClusters =
                plotSCEDimReduceColData(tmpSCE,
                                        clusterCol,
                                        useRedDim,
                                        title = "Cluster",
                                        labelClusters = labelClusters,
                                        clusterLabelSize = clusterLabelSize,
                                        xlab = xlab,
                                        ylab = ylab,
                                        dim1 = dim1,
                                        dim2 = dim2,
                                        defaultTheme = defaultTheme,
                                        dotSize = dotSize,
                                        transparency = transparency,
                                        baseSize = baseSize,
                                        titleSize = titleSize,
                                        axisLabelSize = axisLabelSize,
                                        axisSize = axisSize,
                                        legendSize = legendSize,
                                        legendTitleSize = legendTitleSize)
            )
        for (g in markerToUse) {
            # Soup fraction was calculated basing on SoupX's original method.
            # Credit to SoupX::plotChangeMap
            oldName <- param$useAssay
            newName <- param$assayName
            old <- colSums(assay(tmpSCE, oldName)[g, , drop = FALSE])
            new <- colSums(assay(tmpSCE, newName)[g, , drop = FALSE])
            relChange = (old - new)/old
            zLims = c(0, 1)
            relChange[which(relChange < zLims[1])] = zLims[1]
            relChange[which(relChange > zLims[2])] = zLims[2]
            relChange[which(is.na(relChange))] = 0
            # Start to generate the plot
            tmpSCE$Soup_Frac <- relChange
            legendTitle <- paste0(markerClusterMap[g], ":", g, ", ", s)
            plotList[[g]] <- plotSCEDimReduceColData(tmpSCE,
                                                     "Soup_Frac",
                                                     useRedDim,
                                                     legendTitle = "Soup_Frac",
                                                     title = legendTitle,
                                                     xlab=xlab,
                                                     ylab=ylab,
                                                     dim1=dim1,
                                                     dim2=dim2,
                                                     defaultTheme=defaultTheme,
                                                     dotSize=dotSize,
                                                     transparency=transparency,
                                                     baseSize=baseSize,
                                                     titleSize=titleSize,
                                                     axisLabelSize=axisLabelSize,
                                                     axisSize=axisSize,
                                                     legendSize=legendSize,
                                                     legendTitleSize=legendTitleSize
                                                     )
        }
        if (combinePlot %in% c("sample", "all")) {
            samplePlots[[s]] <- .ggSCTKCombinePlots(plotList,
                                                    plotNCols)
        } else if (combinePlot == "none") {
            samplePlots[[s]] <- plotList
        }
    }
    finalPlotList <- list(Sample = samplePlots)
    if (combinePlot == "all") {
        finalPlotList <- .ggSCTKCombinePlots(finalPlotList$Sample, ncols = 1)
    }
    if (length(samples) == 1) {
        if (combinePlot %in% c("none", "sample")) {
            finalPlotList <- finalPlotList$Sample[[1]]
        }
    }
    return(finalPlotList)
}
