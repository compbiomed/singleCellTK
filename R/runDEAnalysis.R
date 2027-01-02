#' Helper function for differential expression analysis methods that accepts
#' multiple ways of conditional subsetting and returns stable index format.
#' Meanwhile it does all the input checkings.
#' @param inSCE \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} inherited object. Required.
#' @param useAssay character. A string specifying which assay to use. Required.
#' @param useReducedDim character. A string specifying which reducedDim to use
#' for DE analysis. Usually a pathway analysis result matrix. Set
#' \code{useAssay} to \code{NULL} when using. Required.
#' @param index1 Any type of indices that can subset a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} inherited object by cells. Specifies
#' which cells are of interests. Default \code{NULL}.
#' @param index2 Any type of indices that can subset a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} inherited object by cells. specifies
#' the control group against those specified by \code{index1}. If
#' \code{NULL} when using index specification, \code{index1} cells will be
#' compared with all other cells. Default \code{NULL}.
#' @param class A vector/factor with \code{ncol(inSCE)} elements, or a character
#' scalar that specifies a column name of \code{colData(inSCE)}. Default
#' \code{NULL}.
#' @param classGroup1 a vector specifying which "levels" given in \code{class}
#' are of interests. Default \code{NULL}.
#' @param classGroup2 a vector specifying which "levels" given in \code{class}
#' is the control group against those specified by \code{classGroup1}. If
#' \code{NULL} when using annotation specification, \code{classGroup1} cells
#' will be compared with all other cells.
#' @param groupName1 A character scalar naming the group of interests. Required.
#' @param groupName2 A character scalar naming the control group. Required.
#' @param analysisName A character scalar naming the DEG analysis. Required
#' @param covariates A character vector of additional covariates used in linear
#' regression methods such as Limma and DESeq2. Default \code{NULL}
#' @param overwrite A logical scalar. Whether to overwrite result if exists.
#' Default \code{FALSE}.
#' @param useCovariates Whether the method uses the covariates. If so, missing
#' values in them are an error.
#' @return A list object with part of formatted DE analysis information
#' @author Yichen Wang
#' @noRd
.formatDEAList <- function(inSCE, useAssay, useReducedDim, index1 = NULL, index2 = NULL,
                           class = NULL, classGroup1 = NULL,
                           classGroup2 = NULL, groupName1, groupName2,
                           analysisName, covariates = NULL, overwrite = FALSE,
                           useCovariates = TRUE){
    # Input checks
    useMat <- .selectSCEMatrix(inSCE, useAssay = useAssay,
                               useReducedDim = useReducedDim,
                               returnMatrix = FALSE)
    # The dimensions are the features, so the results need their names.
    if (!is.null(useReducedDim) &&
        is.null(colnames(expData(inSCE, useReducedDim)))) {
      stop("The reducedDim '", useReducedDim, "' has no column names, which ",
           "are used to name the dimensions in the results. Set ",
           "`colnames(reducedDim(inSCE, \"", useReducedDim, "\"))` first.")
    }
    if ("diffExp" %in% names(S4Vectors::metadata(inSCE))){
      if(analysisName %in% names(S4Vectors::metadata(inSCE)$diffExp)){
        if(!isTRUE(overwrite)){
          stop("analysisName '", analysisName, "' already exists. ",
               "Set `overwrite` to `TRUE` to overwrite.")
        }
      }
    }
    if(is.null(index1) && (is.null(classGroup1) || is.null(class))){
        stop('At least "index1" or "classGroup1" should be specified.')
    } else if(!is.null(index1) && (!is.null(classGroup1) || !is.null(class))){
        stop('Only one of "index" and "class"/"classGroup1" ',
             'should be specified.')
    }
    if(!is.null(covariates) &&
       !all(covariates %in% names(SummarizedExperiment::colData(inSCE)))){
        stop("Not all specified covariates exist.")
    }

    groupNames <- c(groupName1, groupName2)
    annotation <- c(class, covariates)
    if(!is.null(index1)){
        cells1 <- colnames(inSCE[,index1])
        if(!is.null(index2)){
            cells2 <- colnames(inSCE[,index2])
        } else {
            cells2 <- sort(setdiff(colnames(inSCE), cells1))
        }
    } else {
        class <- .manageCellVar(inSCE, var = class)
        uniqCats <- unique(as.vector(class))
        index1 <- class %in% classGroup1
        if(is.null(classGroup2)){
            index2 <- !class %in% classGroup1
        } else {
            index2 <- class %in% classGroup2
        }
        cells1 <- colnames(inSCE[,index1])
        cells2 <- colnames(inSCE[,index2])
    }
    if(length(cells1) == 0){
        stop("Number of cells selected for group1 equals to zero.")
    }
    if(length(cells2) == 0){
        stop("Number of cells selected for group2 equals to zero.")
    }
    ix1 <- colnames(inSCE) %in% cells1
    ix2 <- colnames(inSCE) %in% cells2
    isec <- intersect(which(ix1), which(ix2))
    if (length(isec) > 0) {
      stop("Cell(s) selected for both conditions: ",
           paste(colnames(inSCE)[isec], collapse = ", "))
    }
    select <- list(ix1 = ix1, ix2 = ix2)
    if(!is.null(covariates)){
        for (c in covariates){
            col <- SummarizedExperiment::colData(inSCE)[(ix1 | ix2),c]
            if (isTRUE(useCovariates) && anyNA(col)) {
              stop("The covariate '", c, "' has missing values in ",
                   sum(is.na(col)), " of the selected cells. Leave out these ",
                   "cells or the covariate.")
            }
            if(length(unique(as.vector(col))) < 2){
                stop("Less than 2 levels in specified covariate: ", c)
            }
        }
    }
    return(
        list(useAssay = useMat$names$useAssay,
             useReducedDim = useMat$names$useReducedDim,
             groupNames = groupNames,
             select = select,
             annotation = annotation)
    )
}

# Stop if cells have no cluster label. `argument` is where the labels come from.
.checkNoMissingLabels <- function(labels, argument = "cluster") {
  missingLabels <- sum(is.na(labels))
  if (missingLabels > 0) {
    stop("The labels given by '", argument, "' are missing (NA) for ",
         missingLabels, " cells. Leave out these cells or give them a label.")
  }
}

# Filter the formated DEG table
# Could be used in runDE, getTable and plotDE functions
.filterDETable <- function(deg, onlyPos = FALSE, log2fcThreshold = NULL,
                           fdrThreshold = NULL, minGroup1MeanExp = NULL,
                           maxGroup2MeanExp = NULL, minGroup1ExprPerc = NULL,
                           maxGroup2ExprPerc = NULL) {
  if (isTRUE(onlyPos)) {
    deg <- deg[deg$Log2_FC > 0,]
  }
  if (!is.null(fdrThreshold)) {
    deg <- deg[deg$FDR < fdrThreshold,]
  }
  if (!is.null(log2fcThreshold)) {
    deg <- deg[abs(deg$Log2_FC) >= log2fcThreshold,]
  }
  if (!is.null(minGroup1MeanExp)) {
    deg <- deg[deg$group1MeanExp >= minGroup1MeanExp,]
  }
  if (!is.null(maxGroup2MeanExp)) {
    deg <- deg[deg$group2MeanExp <= maxGroup2MeanExp,]
  }
  if (!is.null(minGroup1ExprPerc)) {
    deg <- deg[deg$group1ExprPerc >= minGroup1ExprPerc,]
  }
  if (!is.null(maxGroup2ExprPerc)) {
    deg <- deg[deg$group2ExprPerc <= maxGroup2ExprPerc,]
  }
  # Format output
  deg <- deg[order(deg$Log2_FC, na.last = TRUE, decreasing = TRUE),]
  if (length(which(rowSums(is.na(deg)) > 2)) > 0) {
    deg <- deg[-which(rowSums(is.na(deg)) > 2),]
  }
  return(deg)
}

# Stop if the covariates determine the condition. limma and MAST leave out a
# design column that the others determine, and the condition coefficient then
# compares other cells than the two groups. Covariates may repeat each other.
.checkCondEstimable <- function(design, condColumn, covariates) {
  covDesign <- design[, colnames(design) != condColumn, drop = FALSE]
  if (qr(design)$rank == qr(covDesign)$rank) {
    stop("The condition cannot be separated from the covariates: ",
         paste(covariates, collapse = ", "),
         ". Remove the covariate(s) that determine the group of a cell.")
  }
}

# Calculate extra metrics for each deg
# Including the mean expression value in group1,
# Percentage of cells in group1 that express each gene
# Percentage of cells in group2 that express each gene
.calculateDEMetrics <- function(deg, mat, ix1, ix2) {
  geneIdx <- rownames(mat) %in% deg$Gene
  # Mean expression in group1
  meanExp1 <- rowMeans(mat[geneIdx, ix1, drop=FALSE])
  meanExp1 <- meanExp1[deg$Gene]
  deg$group1MeanExp <- meanExp1
  # Mean expression in group2
  meanExp2 <- rowMeans(mat[geneIdx, ix2, drop=FALSE])
  meanExp2 <- meanExp2[deg$Gene]
  deg$group2MeanExp <- meanExp2
  # Expressed percentage in group1
  group1ExprPerc <- rowMeans(mat[geneIdx, ix1, drop=FALSE] > 0)
  group1ExprPerc <- group1ExprPerc[deg$Gene]
  deg$group1ExprPerc <-group1ExprPerc
  # Expressed percentage in group2
  group2ExprPerc <- rowMeans(mat[geneIdx, ix2, drop=FALSE] > 0)
  group2ExprPerc <- group2ExprPerc[deg$Gene]
  deg$group2ExprPerc <-group2ExprPerc
  return(deg)
}

# Get the matrix used for DE, with features in rows and all cells in columns
.getDEMatrix <- function(inSCE, useAssay = NULL, useReducedDim = NULL) {
  if (!is.null(useAssay)) {
    return(expData(inSCE, useAssay))
  }
  t(expData(inSCE, useReducedDim))
}

#' Perform differential expression analysis on SCE object
#' @rdname runDEAnalysis
#' @details
#' SCTK provides Limma, MAST, DESeq2, ANOVA and Wilcoxon test for differential
#' expression analysis, where DESeq2 expects non-negtive integer assay input
#' while others expect logcounts.
#'
#' Condition specification allows two methods:
#' 1. Index level selection. Only use arguments \code{index1} and \code{index2}.
#' 2. Annotation level selection. Only use arguments \code{class},
#' \code{classGroup1} and \code{classGroup2}.
#'
#' MAST cannot estimate a fold change if one of the groups has no cell in which
#' the feature is detected. \code{Log2_FC} is then the difference between the
#' group means of the values that MAST was given. It is not adjusted for
#' covariates or for the number of detected features per cell, so it is only
#' roughly comparable to the other fold changes. A message gives the number of
#' such features, also when \code{verbose = FALSE}. The p-values are those of
#' MAST. If too few cells are left to estimate a fold change for another reason,
#' \code{Log2_FC} stays missing, and filters on it leave the feature out.
#'
#' With numeric covariates, \code{Log2_FC} from MAST is the fold change for cells
#' with the average value of each covariate among the compared cells. With
#' categorical covariates, it is the fold change for the first level.
#'
#' MAST adjusts for the number of detected features per cell. If the two groups
#' differ strongly in sequencing depth, this does not remove the whole
#' difference, and some genes can be reported only because of it.
#' \code{useThresh = TRUE} does not correct for depth either.
#' @seealso See \code{\link{plotDEGHeatmap}}, \code{\link{plotDEGRegression}},
#' \code{\link{plotDEGViolin}} and \code{\link{plotDEGVolcano}} for
#' visualization method after running DE analysis.
#' @param inSCE \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} inherited object.
#' @param method Character. Specify which method to use when using
#' \code{runDEAnalysis()}. Choose from \code{"wilcox"}, \code{"MAST"},
#' \code{"DESeq2"}, \code{"Limma"}, \code{"ANOVA"}. Default \code{"wilcox"}.
#' @param useAssay character. A string specifying which assay to use for the
#' DE regression. Ignored when \code{useReducedDim} is specified. Default
#' \code{"counts"} for DESeq2, \code{"logcounts"} for other methods.
#' @param useReducedDim character. A string specifying which reducedDim to use
#' for DE analysis. Will treat the dimensions as features. Not supported by
#' DESeq2, which needs counts. MAST needs non-negative values. Default
#' \code{NULL}.
#' @param index1 Any type of indices that can subset a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} inherited object by cells. Specifies
#' which cells are of interests. Default \code{NULL}.
#' @param index2 Any type of indices that can subset a
#' \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} inherited object by cells. specifies
#' the control group against those specified by \code{index1}. If
#' \code{NULL} when using index specification, \code{index1} cells will be
#' compared with all other cells. Default \code{NULL}.
#' @param class A vector/factor with \code{ncol(inSCE)} elements, or a character
#' scalar that specifies a column name of \code{colData(inSCE)}. Default
#' \code{"cluster"}.
#' @param classGroup1 a vector specifying which "levels" given in \code{class}
#' are of interests. Default \code{c(1)}.
#' @param classGroup2 a vector specifying which "levels" given in \code{class}
#' is the control group against those specified by \code{classGroup1}. If
#' \code{NULL} when using annotation specification, \code{classGroup1} cells
#' will be compared with all other cells. Default \code{c(2)}.
#' @param analysisName A character scalar naming the DEG analysis. 
#' Default \code{"cluster1_VS_2"}.
#' @param groupName1 A character scalar naming the group of interests. 
#' Default \code{"cluster1"}.
#' @param groupName2 A character scalar naming the control group. 
#' Default \code{"cluster2"}.
#' @param covariates A character vector of additional covariates to use when
#' building the model. All covariates must exist in
#' \code{names(colData(inSCE))} and can't have missing values in the compared
#' cells. Not used by \code{"wilcox"}. Default \code{NULL}.
#' @param onlyPos Whether to only output DEG with positive log2_FC value.
#' Default \code{FALSE}.
#' @param log2fcThreshold Only out put DEGs with the absolute values of log2FC
#' greater than this value. Default \code{NULL}.
#' @param fdrThreshold Only out put DEGs with FDR value less than this
#' value. Default \code{NULL}.
#' @param minGroup1MeanExp Only out put DEGs with mean expression in group1
#' greater then this value. Default \code{NULL}.
#' @param maxGroup2MeanExp Only out put DEGs with mean expression in group2
#' less then this value. Default \code{NULL}.
#' @param minGroup1ExprPerc Only out put DEGs expressed in greater then this
#' fraction of cells in group1. Default \code{NULL}.
#' @param maxGroup2ExprPerc Only out put DEGs expressed in less then this
#' fraction of cells in group2. Default \code{NULL}.
#' @param overwrite A logical scalar. Whether to overwrite result if exists.
#' Default \code{FALSE}.
#' @param verbose A logical scalar. Whether to show messages. Default
#' \code{TRUE}.
#' @param fullReduced Logical, DESeq2 only argument. If \code{TRUE}, apply LRT
#' (Likelihood ratio test) comparing the 'full' model, with the condition and
#' any covariates, to a 'reduced' model without the condition. If
#' \code{FALSE}, apply the Wald test on the condition. Default \code{TRUE}.
#' @param check_sanity Logical, MAST only argument. Whether to perform MAST's
#' sanity check to see if the counts are logged. Default \code{TRUE}.
#' @param useThresh Logical, MAST only argument. If \code{TRUE}, values below
#' MAST's adaptive threshold are set to zero before the test. If \code{FALSE},
#' all values are used as they are. Turn it on for full-length data (such as
#' Smart-seq2) with a background signal, which shows as a second, low peak in
#' \code{\link{plotMASTThresholdGenes}}. Leave it off for UMI data, where it
#' removes real expression. It needs at least 30 expressed genes and cannot be
#' used with \code{useReducedDim}. Default \code{FALSE}.
#' @param ... Arguments to pass to specific methods when using the generic
#' \code{runDEAnalysis()}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' sce <- subsetSCECols(sce, colData = "type != 'EmptyDroplet'")
#' sce <- scaterlogNormCounts(sce, assayName = "logcounts")
#' sce <- runDEAnalysis(method = "Limma", inSCE = sce, groupName1 = "group1",
#'  groupName2 = "group2", index1 = seq(20), index2 = seq(21,40),
#'  analysisName = "Limma")
#'
#' @return The input \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object, where
#' \code{metadata(inSCE)$diffExp} is updated with a list named by
#' \code{analysisName}, with elements of:
#' \item{$groupNames}{the naming of the two conditions}
#' \item{$useAssay, $useReducedDim}{the matrix name that was used for
#' calculation}
#' \item{$select}{the cell selection indices (logical) for each condition}
#' \item{$result}{a \code{data.frame} of the DEGs table}
#' \item{$method}{the method used}
#' @export
runDEAnalysis <- function(inSCE, method = 'wilcox', ...){
  validMethods <- c('wilcox', 'MAST', 'DESeq2', 'Limma', 'ANOVA')
  method <- match.arg(method, choices = validMethods)
  funcList <- list(wilcox = runWilcox, 
                   MAST = runMAST,
                   DESeq2 = runDESeq2,
                   Limma = runLimmaDE,
                   ANOVA = runANOVA)
  do.call(funcList[[method]], c(list(inSCE = inSCE), list(...)))
}



#' @rdname runDEAnalysis
#' @export
runDESeq2 <- function(inSCE, useAssay = 'counts', useReducedDim = NULL,
                      index1 = NULL, index2 = NULL, class = NULL,
                      classGroup1 = NULL, classGroup2 = NULL, analysisName,
                      groupName1, groupName2, covariates = NULL,
                      fullReduced = TRUE, onlyPos = FALSE,
                      log2fcThreshold = NULL, fdrThreshold = NULL,
                      minGroup1MeanExp = NULL, maxGroup2MeanExp = NULL,
                      minGroup1ExprPerc = NULL, maxGroup2ExprPerc = NULL,
                      overwrite = FALSE, verbose = TRUE){
    if (!is.null(useReducedDim)) {
      stop("'useReducedDim' is not supported by DESeq2, which needs raw ",
           "counts. Use 'useAssay' or another method.")
    }
    resultList <- .formatDEAList(inSCE, useAssay, useReducedDim, index1, index2,
                                 class, classGroup1, classGroup2, groupName1,
                                 groupName2, analysisName, covariates,
                                 overwrite)
    useAssay <- resultList$useAssay
    ix1 <- resultList$select$ix1
    ix2 <- resultList$select$ix2
    subsetIdx <- (ix1 | ix2)
    conditions <- rep(NA, ncol(inSCE))
    conditions[ix1] <- 'cond1'
    conditions[ix2] <- 'cond2'
    conditions <- conditions[!is.na(conditions)]
    annotData <- data.frame(condition = factor(conditions),
                            row.names = colnames(inSCE)[subsetIdx])
    cov <- SummarizedExperiment::colData(inSCE)[subsetIdx, covariates,
                                                drop = FALSE]
    # Covariate names can come from user-supplied data. Rename only the
    # covariate columns to safe placeholders, before they join the condition
    # column, so no name is parsed as code and a covariate that is itself
    # called "condition" cannot replace the groups (see .sctkSafeTerms).
    covSafe <- .sctkSafeTerms(cov, covariates)
    annotData <- cbind(annotData, covSafe$data)
    mat <- expData(inSCE[, subsetIdx], useAssay)

    if(!inherits(mat, 'matrix')){
        mat <- as.matrix(mat)
    }
    if (any(duplicated(rownames(mat)))) {
      warning("Duplicated feature names found in given dataset. Making them ",
              "unique in the result. They will not show in plots.")
      mat <- dedupRowNames(mat)
    }
    if (isTRUE(verbose)) {
      message(date(), " ... Running DE with DESeq2. Analysis name: ",
              analysisName)
    }
    design <- paste(c("condition", covSafe$terms), collapse = "+")
    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = mat, colData = annotData,
        design = stats::as.formula(paste0("~", design))
    )
    if(isTRUE(fullReduced)){
        # Leave only the condition out of the reduced model, so that the
        # condition is tested and the covariates are adjusted for.
        reduced <- paste(c("1", covSafe$terms), collapse = "+")
        dds <- DESeq2::DESeq(
            dds, test = "LRT",
            reduced = stats::as.formula(paste0("~", reduced)),
            quiet = !verbose
        )
    } else {
        dds <- DESeq2::DESeq(dds, test = "Wald", quiet = !verbose)
    }
    # Name the coefficient: by default results() takes the last one, which
    # belongs to a covariate when there are any.
    res <- DESeq2::results(dds, name = "condition_cond2_vs_cond1",
                           pAdjustMethod = "fdr")
    deg <- data.frame(res)[, c("log2FoldChange", "pvalue", "padj")]
    deg <- cbind(data.frame(Gene = as.character(rownames(deg)),
                            stringsAsFactors = FALSE),
                 deg)
    rownames(deg) <- NULL
    colnames(deg) <- c('Gene', 'Log2_FC', 'Pvalue', 'FDR')
    deg$Log2_FC <- - deg$Log2_FC # JNMLP
    deg <- .calculateDEMetrics(deg, expData(inSCE, useAssay), ix1, ix2)
    deg <- .filterDETable(deg, onlyPos, log2fcThreshold, fdrThreshold,
                          minGroup1MeanExp, maxGroup2MeanExp,
                          minGroup1ExprPerc, maxGroup2ExprPerc)

    resultList$result <- deg
    resultList$method <- 'DESeq2'
    if ("diffExp" %in% names(S4Vectors::metadata(inSCE))){
        S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    } else {
        S4Vectors::metadata(inSCE)$diffExp <- list()
        S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    }
    return(inSCE)
}

#' @rdname runDEAnalysis
#' @export
runLimmaDE <- function(inSCE, useAssay = 'logcounts', useReducedDim = NULL,
                       index1 = NULL, index2 = NULL, class = NULL,
                       classGroup1 = NULL, classGroup2 = NULL, analysisName,
                       groupName1, groupName2, covariates = NULL,
                       onlyPos = FALSE, log2fcThreshold = NULL,
                       fdrThreshold = NULL, minGroup1MeanExp = NULL,
                       maxGroup2MeanExp = NULL, minGroup1ExprPerc = NULL,
                       maxGroup2ExprPerc = NULL, overwrite = FALSE,
                       verbose = TRUE){
    resultList <- .formatDEAList(inSCE, useAssay, useReducedDim, index1, index2,
                                 class, classGroup1, classGroup2, groupName1,
                                 groupName2, analysisName, covariates,
                                 overwrite)
    useAssay <- resultList$useAssay
    ix1 <- resultList$select$ix1
    ix2 <- resultList$select$ix2
    subsetIdx <- (ix1 | ix2)
    conditions <- rep(NA, ncol(inSCE))
    conditions[ix1] <- 'cond1'
    conditions[ix2] <- 'cond2'
    conditions <- conditions[!is.na(conditions)]
    annotData <- data.frame(condition = conditions,
                            row.names = colnames(inSCE)[subsetIdx])
    cov <- SummarizedExperiment::colData(inSCE)[subsetIdx, covariates,
                                                drop = FALSE]
    # Covariate names can come from user-supplied data. Rename only the
    # covariate columns to safe placeholders, before they join the condition
    # column, so no name is parsed as code and a covariate that is itself
    # called "condition" cannot replace the groups (see .sctkSafeTerms).
    covSafe <- .sctkSafeTerms(cov, covariates)
    # A level that no selected cell has cannot be estimated.
    annotData <- droplevels(cbind(annotData, covSafe$data))
    if (!is.null(useAssay)) {
      mat <- expData(inSCE[,subsetIdx], useAssay)
    } else {
      mat <- t(expData(inSCE[,subsetIdx], useReducedDim))
    }

    if(!inherits(mat, 'matrix')){
        mat <- as.matrix(mat)
    }
    if (any(duplicated(rownames(mat)))) {
      warning("Duplicated feature names found in given dataset. Making them ",
              "unique in the result. They will not show in plots.")
      mat <- dedupRowNames(mat)
    }
    if (isTRUE(verbose)) {
      message(date(), " ... Running DE with limma, Analysis name: ",
              analysisName)
    }
    design <- stats::model.matrix(
        stats::as.formula(paste0("~", paste0(c('condition', covSafe$terms),
                                             collapse = "+"))),
        data = annotData)
    .checkCondEstimable(design, "conditioncond2", covariates)
    fit <- limma::lmFit(mat, design)
    ebayes <- limma::eBayes(fit)
    # Only the condition is tested; covariates are adjusted for. The columns
    # of topTable() depend on the coefficients tested, so pick them by name.
    deg <- limma::topTable(ebayes, coef = "conditioncond2", adjust = "fdr",
                           number = Inf)
    deg <- deg[, c("logFC", "P.Value", "adj.P.Val")]
    # topTable() drops the name when there is a single feature.
    if (nrow(mat) == 1) rownames(deg) <- rownames(mat)
    deg <- cbind(data.frame(Gene = as.character(rownames(deg)),
                            stringsAsFactors = FALSE),
                 deg)
    rownames(deg) <- NULL
    colnames(deg) <- c("Gene", "Log2_FC", "Pvalue", "FDR")
    deg$Log2_FC <- - deg$Log2_FC # JNMLP
    deg <- .calculateDEMetrics(deg,
                               .getDEMatrix(inSCE, useAssay, useReducedDim),
                               ix1, ix2)
    deg <- .filterDETable(deg, onlyPos, log2fcThreshold, fdrThreshold,
                          minGroup1MeanExp, maxGroup2MeanExp,
                          minGroup1ExprPerc, maxGroup2ExprPerc)

    resultList$result <- deg
    resultList$method <- 'Limma'
    if ("diffExp" %in% names(S4Vectors::metadata(inSCE))){
      S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    } else {
      S4Vectors::metadata(inSCE)$diffExp <- list()
      S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    }
    return(inSCE)
}

#' @rdname runDEAnalysis
#' @export
runANOVA <- function(inSCE, useAssay = 'logcounts', useReducedDim = NULL,
                     index1 = NULL, index2 = NULL, class = NULL,
                     classGroup1 = NULL, classGroup2 = NULL, analysisName,
                     groupName1, groupName2, covariates = NULL, onlyPos = FALSE,
                     log2fcThreshold = NULL, fdrThreshold = NULL,
                     minGroup1MeanExp = NULL, maxGroup2MeanExp = NULL,
                     minGroup1ExprPerc = NULL, maxGroup2ExprPerc = NULL,
                     overwrite = FALSE, verbose = TRUE){
    resultList <- .formatDEAList(inSCE, useAssay, useReducedDim, index1, index2,
                                 class, classGroup1, classGroup2, groupName1,
                                 groupName2, analysisName, covariates,
                                 overwrite)
    useAssay <- resultList$useAssay
    ix1 <- resultList$select$ix1
    ix2 <- resultList$select$ix2
    subsetIdx <- (ix1 | ix2)
    conditions <- rep(NA, ncol(inSCE))
    conditions[ix1] <- 'cond1'
    conditions[ix2] <- 'cond2'
    conditions <- conditions[!is.na(conditions)]
    annotData <- data.frame(condition = conditions,
                            row.names = colnames(inSCE)[subsetIdx])
    cov <- SummarizedExperiment::colData(inSCE)[subsetIdx, covariates,
                                                drop = FALSE]
    # Covariate names can come from user-supplied data. Rename only the
    # covariate columns to safe placeholders, before they join the condition
    # column, so no name is parsed as code and a covariate that is itself
    # called "condition" cannot replace the groups (see .sctkSafeTerms).
    covSafe <- .sctkSafeTerms(cov, covariates)
    # A level that no selected cell has cannot be estimated.
    annotData <- droplevels(cbind(annotData, covSafe$data))
    if (is.null(covariates)) {
      mod <- stats::model.matrix(~condition, annotData)
      mod0 <- stats::model.matrix(~1, annotData)
    } else {
      mod <- stats::model.matrix(
        stats::as.formula(paste0("~", paste0(c("condition", covSafe$terms),
                                             collapse = "+"))),
        data = annotData)
      mod0 <- stats::model.matrix(
        stats::as.formula(paste0("~", paste0(covSafe$terms, collapse = "+"))),
        data = annotData)
      .checkCondEstimable(mod, "conditioncond2", covariates)
    }
    if (!is.null(useAssay)) {
      dat <- expData(inSCE[,subsetIdx], useAssay)
    } else {
      dat <- t(expData(inSCE[,subsetIdx], useReducedDim))
    }
    if(!inherits(dat, 'matrix')){
        dat <- as.matrix(dat)
    }
    if (any(duplicated(rownames(dat)))) {
      warning("Duplicated feature names found in given dataset. Making them ",
              "unique in the result. They will not show in plots.")
      dat <- dedupRowNames(dat)
    }
    if (isTRUE(verbose)) {
      message(date(), " ... Running DE with ANOVA, Analysis name: ",
              analysisName)
    }
    n <- dim(dat)[2]
    m <- dim(dat)[1]
    df1 <- dim(mod)[2]
    df0 <- dim(mod0)[2]
    p <- rep(0, m)
    Id <- diag(n)
    resid <- dat %*% (Id - mod %*% solve(t(mod) %*% mod) %*%
                        t(mod))
    resid0 <- dat %*% (Id - mod0 %*% solve(t(mod0) %*% mod0) %*%
                         t(mod0))
    rss1 <- resid ^ 2 %*% rep(1, n)
    rss0 <- resid0 ^ 2 %*% rep(1, n)
    fstats <- ((rss0 - rss1) / (df1 - df0)) / (rss1 / (n - df1))
    p <- 1 - stats::pf(fstats, df1 = (df1 - df0), df2 = (n - df1))
    deg <- data.frame(Gene = as.character(rownames(dat)),
                      Log2_FC =NA, Pvalue = p,
                      FDR = stats::p.adjust(p, method = 'fdr'),
                      stringsAsFactors = FALSE)
    rownames(deg) <- NULL

    if (!is.null(useAssay)) {
      cond1.assay <- expData(inSCE, useAssay)[, ix1, drop=FALSE]
      cond2.assay <- expData(inSCE, useAssay)[, ix2, drop=FALSE]
    } else {
      cond1.assay <- t(expData(inSCE, useReducedDim))[, ix1, drop=FALSE]
      cond2.assay <- t(expData(inSCE, useReducedDim))[, ix2, drop=FALSE]
    }
    # Assuming that useAssay is log-normalized counts
    deg$Log2_FC <- rowMeans(cond1.assay) - rowMeans(cond2.assay)
    deg <- .calculateDEMetrics(deg,
                               .getDEMatrix(inSCE, useAssay, useReducedDim),
                               ix1, ix2)
    deg <- .filterDETable(deg, onlyPos, log2fcThreshold, fdrThreshold,
                          minGroup1MeanExp, maxGroup2MeanExp,
                          minGroup1ExprPerc, maxGroup2ExprPerc)

    resultList$result <- deg
    resultList$method <- 'ANOVA'

    if ("diffExp" %in% names(S4Vectors::metadata(inSCE))){
      S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    } else {
      S4Vectors::metadata(inSCE)$diffExp <- list()
      S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    }
    return(inSCE)
}

# Apply MAST's adaptive threshold to a matrix of expression values.
# MAST merges bins until each has min_per_bin genes, and never stops if fewer
# genes are expressed. `hint` tells the user what to do then.
.applyMASTThreshold <- function(mat, hint, ...) {
  minPerBin <- 30
  nExpressed <- sum(rowSums(mat > 0, na.rm = TRUE) > 0)
  if (nExpressed < minPerBin) {
    stop("MAST's adaptive threshold needs at least ", minPerBin,
         " expressed genes, but there are ", nExpressed, ". ", hint)
  }
  invisible(utils::capture.output(
    res <- MAST::thresholdSCRNACountMatrix(mat, nbins = 20,
                                           min_per_bin = minPerBin, ...)
  ))
  res
}

.stopThresholdReducedDim <- function(hint) {
  stop("MAST's adaptive threshold is for expression values, not for a ",
       "reducedDim. ", hint)
}

#' @rdname runDEAnalysis
#' @export
runMAST <- function(inSCE, useAssay = 'logcounts', useReducedDim = NULL,
                    index1 = NULL, index2 = NULL, class = NULL,
                    classGroup1 = NULL, classGroup2 = NULL, analysisName,
                    groupName1, groupName2, covariates = NULL, onlyPos = FALSE,
                    log2fcThreshold = NULL, fdrThreshold = NULL,
                    minGroup1MeanExp = NULL, maxGroup2MeanExp = NULL,
                    minGroup1ExprPerc = NULL, maxGroup2ExprPerc = NULL,
                    overwrite = FALSE, check_sanity = TRUE, verbose = TRUE,
                    useThresh = FALSE) {
    resultList <- .formatDEAList(inSCE, useAssay, useReducedDim, index1, index2,
                                 class, classGroup1, classGroup2, groupName1,
                                 groupName2, analysisName, covariates,
                                 overwrite)
    useAssay <- resultList$useAssay
    ix1 <- resultList$select$ix1
    ix2 <- resultList$select$ix2
    cells1 <- which(ix1)
    cells2 <- which(ix2)
    subsetIdx <- (ix1 | ix2)
    ## Extract
    if (!is.null(useAssay)) {
      mat <- expData(inSCE[,subsetIdx], useAssay)
    } else {
      mat <- t(expData(inSCE[,subsetIdx], useReducedDim))
    }
    # MAST takes values that are not above zero as "not detected".
    if (!is.null(useReducedDim) && any(mat < 0, na.rm = TRUE)) {
      stop("MAST needs non-negative values, but the reducedDim '",
           useReducedDim, "' has negative values. Use another method.")
    }
    if (!is.null(useReducedDim) && isTRUE(useThresh)) {
      .stopThresholdReducedDim("Turn it off (`useThresh = FALSE`).")
    }

    if(!inherits(mat, 'matrix')){
      mat <- as.matrix(mat)
    }
    if (any(duplicated(rownames(mat)))) {
      warning("Duplicated feature names found in given dataset. Making them ",
              "unique in the result. They will not show in plots.")
      mat <- dedupRowNames(mat)
    }
    nExpressed <- sum(rowSums(mat > 0, na.rm = TRUE) > 0)
    if (nExpressed < 2) {
      stop("MAST needs at least two expressed features, but there is ",
           nExpressed, ". The methods 'wilcox', 'Limma' and 'ANOVA' can test ",
           "a single feature.")
    }
    if (isTRUE(verbose)) {
      message(date(), " ... Running DE with MAST, Analysis name: ",
              analysisName)
    }
    cond <- rep(NA, ncol(inSCE))
    cond[ix1] <- 'c1'
    cond[ix2] <- 'c2'
    cond <- cond[subsetIdx]
    cdat <- data.frame(wellKey = colnames(mat),
                       condition = as.factor(cond),
                       ngeneson = rep("", (length(cells1) + length(cells2))),
                       stringsAsFactors = FALSE)
    covariateDat <-
      data.frame(SummarizedExperiment::colData(inSCE[,subsetIdx])[,
                                                                  covariates,
                                                                  drop = FALSE])
    # Covariate names can come from user-supplied data. Rename the covariate
    # columns to safe placeholders so they are never parsed as code when
    # built into the zlm() model formula below.
    covSafe <- character(0)
    if (!is.null(covariates) && length(covariates) > 0) {
      covSafe <- paste0(".sctkVar", seq_along(covariates))
      names(covariateDat) <- covSafe
    }
    # MAST computes fold changes for cells in which every covariate is zero.
    # Centering makes that the average cell. It does not change the p-values.
    isNumeric <- vapply(covariateDat, is.numeric, logical(1))
    covariateDat[isNumeric] <- lapply(covariateDat[isNumeric], function(x) {
      x - mean(x, na.rm = TRUE)
    })
    # A level that no selected cell has cannot be estimated.
    cdat <- cbind(cdat, droplevels(covariateDat))
    if (length(covSafe) > 0) {
      # Without cngeneson, which the user did not choose
      design <- stats::model.matrix(
        stats::reformulate(c("condition", covSafe)), data = cdat)
      .checkCondEstimable(design, "conditionc2", covariates)
    }
    sca <- MAST::FromMatrix(mat, cdat, check_sanity = check_sanity)
    cdr2 <- colSums(SummarizedExperiment::assay(sca) > 0)
    SummarizedExperiment::colData(sca)$cngeneson <- scale(cdr2)
    cond <- factor(SummarizedExperiment::colData(sca)$condition)
    cond <- stats::relevel(cond, "c2")
    SummarizedExperiment::colData(sca)$condition <- cond
    # Calculation
    sca <- sca[which(MAST::freq(sca) > 0),]
    # The threshold separates expression from background noise.
    if (isTRUE(useThresh)) {
      thresh <- .applyMASTThreshold(SummarizedExperiment::assay(sca),
                                    "Turn it off (`useThresh = FALSE`).")
      SummarizedExperiment::assays(sca) <-
          list(thresh = thresh$counts_threshold,
               tpm = SummarizedExperiment::assay(sca))
    }
    SummarizedExperiment::colData(sca)$cngeneson <-
        scale(colSums(SummarizedExperiment::assay(sca) > 0))
    if(all(is.na(SummarizedExperiment::colData(sca)$cngeneson))){
        SummarizedExperiment::colData(sca)$cngeneson <- 0
    }
    zlmCond <- MAST::zlm(
        stats::as.formula(
            paste0("~", paste(c("condition", "cngeneson", covSafe),
                              collapse = '+'))),
        sca)
    summaryCond <- MAST::summary(zlmCond, doLRT = "conditionc1")
    summaryDt <- summaryCond$datatable
    fcHurdle <- merge(summaryDt[summaryDt$contrast == "conditionc1" &
                                    summaryDt$component == "H",
                                c('primerid', 'Pr(>Chisq)')],
                      summaryDt[summaryDt$contrast == "conditionc1" &
                                    summaryDt$component == "logFC",
                                c('primerid', 'coef', 'ci.hi', 'ci.lo')],
                      by = "primerid")
    fcHurdle$fdr <- stats::p.adjust(fcHurdle$`Pr(>Chisq)`, "fdr")
    # MAST gives no fold change if a group has no detected cell. Such genes can
    # be the best markers, so use the difference of the group means of the
    # fitted values. Other missing values stay, because they come from too few
    # cells to tell the direction.
    genes <- as.character(fcHurdle$primerid)
    # MAST takes values that are not above zero as not detected.
    fitted <- pmax(SummarizedExperiment::assay(sca)[genes, , drop = FALSE], 0)
    isGroup1 <- SummarizedExperiment::colData(sca)$condition == "c1"
    fitted1 <- fitted[, isGroup1, drop = FALSE]
    fitted2 <- fitted[, !isGroup1, drop = FALSE]
    fill <- which(is.na(fcHurdle$coef) &
                    xor(rowSums(fitted1 > 0) == 0, rowSums(fitted2 > 0) == 0))
    if (length(fill) > 0) {
      fcHurdle$coef[fill] <- (rowMeans(fitted1) - rowMeans(fitted2))[fill]
      message("MAST gave no fold change for ", length(fill), " feature(s) ",
              "that are not detected in one of the groups. Using the ",
              "difference of the group means for them.")
    }
    fcHurdleSig <- merge(fcHurdle,
                         data.table::as.data.table(S4Vectors::mcols(sca)),
                         by = "primerid")
    fcHurdleSig <- fcHurdleSig[, -c(4, 5)]
    names(fcHurdleSig)[c(1, 2, 3, 4)] <- c("Gene", "Pvalue",
                                           "Log2_FC", "FDR")
    fcHurdleSig$Gene <- as.character(fcHurdleSig$Gene)
    fcHurdleSig <- .calculateDEMetrics(fcHurdleSig,
                                       .getDEMatrix(inSCE, useAssay,
                                                    useReducedDim),
                                       ix1, ix2)
    fcHurdleSig <- .filterDETable(fcHurdleSig, onlyPos, log2fcThreshold,
                                  fdrThreshold, minGroup1MeanExp,
                                  maxGroup2MeanExp, minGroup1ExprPerc,
                                  maxGroup2ExprPerc)

    # A data.frame like those of the other methods, not a data.table
    resultList$result <- as.data.frame(fcHurdleSig)
    resultList$method <- 'MAST'

    if ("diffExp" %in% names(S4Vectors::metadata(inSCE))){
        S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    } else {
        S4Vectors::metadata(inSCE)$diffExp <- list()
        S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
    }
    return(inSCE)
}

#' @rdname runDEAnalysis
#' @export
runWilcox <- function(inSCE, useAssay = 'logcounts', useReducedDim = NULL,
                      index1 = NULL, index2 = NULL, class = "cluster",
                      classGroup1 = c(1), classGroup2 = c(2), analysisName = "cluster1_VS_2",
                      groupName1 = "cluster1", groupName2 = "cluster2", covariates = NULL,
                      onlyPos = FALSE, log2fcThreshold = NULL,
                      fdrThreshold = NULL, minGroup1MeanExp = NULL,
                      maxGroup2MeanExp = NULL, minGroup1ExprPerc = NULL,
                      maxGroup2ExprPerc = NULL, overwrite = FALSE,
                      verbose = TRUE){
  # The defaults select groups by class. Drop those that were not asked for
  # when the cells are selected by index.
  if (!is.null(index1)) {
    if (missing(class)) class <- NULL
    if (missing(classGroup1)) classGroup1 <- NULL
    if (missing(classGroup2)) classGroup2 <- NULL
  }
  resultList <- .formatDEAList(inSCE, useAssay, useReducedDim, index1, index2,
                               class, classGroup1, classGroup2, groupName1,
                               groupName2, analysisName, covariates,
                               overwrite, useCovariates = FALSE)
  useAssay <- resultList$useAssay
  if (!is.null(covariates)) {
    warning("Wilcoxon test from Scran does not support covariate modeling.
            Ignoring this argument in calculation, but will be included in
            plotting.")
  }
  ix1 <- resultList$select$ix1
  ix2 <- resultList$select$ix2
  if (!is.null(useAssay)) {
    mat <- expData(inSCE, useAssay)
  } else {
    mat <- t(SingleCellExperiment::reducedDim(inSCE, useReducedDim))
  }
  if (isTRUE(verbose)) {
    message(date(), " ... Running DE with wilcox, Analysis name: ",
            analysisName)
  }
  table <- .wilcoxTest(mat, ix1, ix2)
  # Generate LogFC value

  if (!is.null(useAssay)) {
    cond1.assay <- expData(inSCE, useAssay)[rownames(table), ix1, drop=FALSE]
    cond2.assay <- expData(inSCE, useAssay)[rownames(table), ix2, drop=FALSE]
  } else {
    cond1.assay <- t(expData(inSCE, useReducedDim))[rownames(table), ix1, drop=FALSE]
    cond2.assay <- t(expData(inSCE, useReducedDim))[rownames(table), ix2, drop=FALSE]
  }
  # Assuming that useAssay is log-normalized counts
  table$Log2_FC <- rowMeans(cond1.assay) - rowMeans(cond2.assay)

  deg <- data.frame(Gene = as.character(rownames(table)),
                    Log2_FC = table$Log2_FC,
                    Pvalue = table$p.value,
                    FDR = table$FDR)
  rownames(deg) <- NULL
  deg <- .calculateDEMetrics(deg, mat, ix1, ix2)
  deg <- .filterDETable(deg, onlyPos, log2fcThreshold, fdrThreshold,
                        minGroup1MeanExp, maxGroup2MeanExp,
                        minGroup1ExprPerc, maxGroup2ExprPerc)

  resultList$result <- deg
  resultList$method <- 'wilcox'
  if ("diffExp" %in% names(S4Vectors::metadata(inSCE))){
    S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
  } else {
    S4Vectors::metadata(inSCE)$diffExp <- list()
    S4Vectors::metadata(inSCE)$diffExp[[analysisName]] <- resultList
  }
  return(inSCE)
}
