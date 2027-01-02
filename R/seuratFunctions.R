# Helper function to get the Seurat object version number
.getSeuratObjectMajorVersion <- function(seuratObject){
    if(!methods::is(seuratObject, "Seurat")) {
        stop("The object was not a 'Seurat' object but was of class: ", class(seuratObject))
    }
    v <- slot(seuratObject, "version")$major
    return(v)
}

#' Check whether a Seurat assay has the class of Seurat 5
#' SeuratObject 5 can also hold the older class \code{Assay}, and SCTransform
#' always returns one, so the version of the package or object doesn't tell.
#' @param assay An assay of a Seurat object
#' @return \code{TRUE} for \code{Assay5}, \code{FALSE} for \code{Assay}
#' @noRd
.isAssay5 <- function(assay) {
  methods::is(assay, "Assay5")
}

#' Get the names that Seurat uses for the genes of an object
#' Seurat changes "_" and "|" to "-" and needs unique names.
#' @param inSCE Input \code{SingleCellExperiment} object
#' @return Character vector, in the order of \code{rownames(inSCE)}
#' @noRd
.seuratGeneNames <- function(inSCE) {
  make.unique(gsub("[_|]", "-", rownames(inSCE)))
}

#' Store the original gene names in an altExp made from a Seurat object
#' Seurat changes the names of genes, and the object can lose genes later. Then
#' "A-1" in the altExp could be another gene than "A-1" in the object.
#' @param altObject \code{SingleCellExperiment} object with Seurat's gene names
#' @param inSCE The object that the Seurat object was made from, with the same
#' genes as then
#' @return \code{altObject} with the column \code{sctkGeneName} in its
#' \code{rowData}. It is \code{NA} for names that more than one gene has.
#' @noRd
.addOriginalNames <- function(altObject, inSCE) {
  genes <- rownames(inSCE)
  genes[genes %in% genes[duplicated(genes)]] <- NA
  index <- match(rownames(altObject), .seuratGeneNames(inSCE))
  rowData(altObject)$sctkGeneName <- genes[index]
  altObject
}

#' Find the genes of an altExp in the main object
#' The genes can be in another order, and the object can have lost some of them.
#' A wrong gene is worse than an error, so a name is only used if it can't be
#' seen to mean another gene.
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param altObject The altExp
#' @return List with \code{index}, the row of \code{inSCE} for each gene, or
#' \code{NA} for genes that the object doesn't have, and \code{unclear}, the
#' names that can mean more than one gene
#' @noRd
.matchAltExpGenes <- function(inSCE, altObject) {
  genes <- rownames(altObject)
  objectNames <- rownames(inSCE)
  original <- rowData(altObject)$sctkGeneName
  if (is.null(original) && identical(genes, objectNames)) {
    return(list(index = seq_along(genes), unclear = character()))
  }

  # Seurat's make.unique() can have added the number of "A-1.1"
  seuratNames <- gsub("[_|]", "-", objectNames)
  firstNames <- sub("\\.[0-9]+$", "", genes)
  isLikeObject <- genes %in% seuratNames | firstNames %in% seuratNames
  if (!is.null(original)) {
    # Nothing tells duplicated genes apart
    isUnclear <- is.na(original) & isLikeObject
    genesToMatch <- original
  } else if (any(grepl("[_|]", genes)) || anyDuplicated(genes) > 0) {
    # These aren't Seurat's names
    isUnclear <- rep(FALSE, length(genes))
    genesToMatch <- genes
  } else {
    # These can be Seurat's names. If "A-1.1" isn't in the object but "A-1" is,
    # the object lost one of two genes, and "A-1" can be either. If the object
    # has two genes "A-1", then "A-1.1" can be the second one.
    isUnclear <- (!genes %in% seuratNames & isLikeObject) |
      firstNames %in% seuratNames[duplicated(seuratNames)]
    genesToMatch <- genes
    objectNames <- seuratNames
  }
  index <- match(genesToMatch, objectNames, incomparables = NA)
  isRepeated <- genesToMatch %in% genesToMatch[duplicated(genesToMatch)] |
    genesToMatch %in% objectNames[duplicated(objectNames)]
  isUnclear <- isUnclear | (!is.na(index) & isRepeated)
  list(index = index, unclear = genes[isUnclear])
}

#' Get the matrix of an assay or altExp
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param useAssay Name of an assay, or else of an altExp. In an altExp with
#' more than one assay, the one with the name of the altExp is used, or else the
#' first.
#' @return Matrix with all genes of the assay or altExp
#' @noRd
.getAssayOrAltExp <- function(inSCE, useAssay) {
  if (useAssay %in% SummarizedExperiment::assayNames(inSCE)) {
    return(assay(inSCE, useAssay))
  }
  if (!useAssay %in% SingleCellExperiment::altExpNames(inSCE)) {
    if (useAssay %in% SingleCellExperiment::reducedDimNames(inSCE)) {
      stop("'", useAssay, "' is a reducedDim. Use the name of an assay or ",
           "altExp, which have genes.")
    }
    stop("'", useAssay, "' not found in the list of assays: ",
         paste(SummarizedExperiment::assayNames(inSCE), collapse = ","))
  }
  altObject <- SingleCellExperiment::altExp(inSCE, useAssay)
  altAssays <- SummarizedExperiment::assayNames(altObject)
  if (length(assays(altObject)) == 0) {
    stop("The altExp '", useAssay, "' has no assays.")
  }
  assay(altObject, if (useAssay %in% altAssays) useAssay else 1)
}

#' Get the matrix that is used as input for Seurat
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param useAssay Name of an assay, or else of an altExp with genes of
#' \code{inSCE}
#' @return List with the matrix \code{mat}, \code{genes}, the row of
#' \code{inSCE} for each of its rows, in increasing order, \code{unknown}, the
#' names of genes that were left out because the object doesn't have them, and
#' \code{problem}, which says why the genes can't be matched, or is \code{NULL}
#' @noRd
.getSeuratInput <- function(inSCE, useAssay) {
  mat <- .getAssayOrAltExp(inSCE, useAssay)
  if (useAssay %in% SummarizedExperiment::assayNames(inSCE)) {
    return(list(mat = mat, genes = seq_len(nrow(inSCE))))
  }
  altObject <- SingleCellExperiment::altExp(inSCE, useAssay)
  if (is.null(rownames(altObject))) {
    return(list(problem = paste0(
      "The altExp '", useAssay, "' has no row names, so its genes can't be ",
      "found in the object."
    )))
  }
  genes <- .matchAltExpGenes(inSCE, altObject)
  if (length(genes$unclear) > 0) {
    return(list(problem = paste0(
      "Names in the altExp '", useAssay, "' can mean more than one gene of ",
      "the object: ", .listGenes(genes$unclear), ". Seurat changes \"_\" and ",
      "\"|\" to \"-\", and adds numbers to duplicated names. Make the altExp ",
      "again, from an object with unique row names."
    )))
  }
  index <- genes$index
  # Both leave out the genes that the object doesn't have
  list(mat = mat[order(index, na.last = NA), , drop = FALSE],
       genes = sort(index), unknown = rownames(altObject)[is.na(index)])
}

.listGenes <- function(genes) {
  paste0(toString(utils::head(genes, 5)), if (length(genes) > 5) ", ...")
}

#' Translate names of genes to the names that Seurat uses
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param features Character vector of names. They can be Seurat's names
#' already, such as those in the marker table. Names that aren't genes, such as
#' columns of the cell data, stay as they are.
#' @return Character vector of the same length
#' @noRd
.toSeuratFeatures <- function(inSCE, features) {
  features <- as.character(features)
  seuratNames <- .seuratGeneNames(inSCE)
  translated <- seuratNames[match(features, rownames(inSCE))]
  isSeuratName <- features %in% seuratNames
  isUnclear <- isSeuratName & !is.na(translated) & translated != features
  if (any(isUnclear)) {
    warning("'", paste(unique(features[isUnclear]), collapse = "', '"), "' ",
            "can mean more than one gene, because Seurat changes \"_\" and ",
            "\"|\" to \"-\". The gene that Seurat calls so is used.",
            call. = FALSE)
  }
  ifelse(isSeuratName | is.na(translated), features, translated)
}

# Helper/Wrapper Functions ---

#' .getComponentNames
#' Creates a list of PC/IC components to populate the picker for PC/IC heatmap
#' generation
#' @param maxComponents Number of components to return for the picker
#' @param component Which component to use. Choices are \code{PC} or \code{IC}.
#' @return List of component names (appended with \code{PC} or \code{IC})
#' @noRd
.getComponentNames <-
  function(maxComponents, component = c("PC", "IC")) {
    componentNames <- list()
    for (i in seq(maxComponents)) {
      componentNames[i] <- paste0(component, i)
    }
    return(componentNames)
  }

#' .getSeuratObject
#' Retrieves the Seurat object stored in the input SCE, if exists
#' @param inSCE (sce) object containing the Seurat data, located
#' in inSCE\@\metadata$seurat$obj
#' @return the Seurat object if it exists
#' @noRd
.getSeuratObject <- function(inSCE) {
  return(metadata(inSCE)$seurat$obj)
}

#' .addSeuratToMetaDataSCE
#' Adds the input seurat object to the metadata slot of the input sce object
#' (after removing the data matrices)
#' @param inSCE (sce) object to which seurat object should be added in the
#' metadata slot (copy to)
#' @param seuratObject seurat object which should be added to the metadata slot
#' of sce object (copy from)
#' @return Updated \code{SingleCellExperiment} object which now contains the
#' seurat object in its metadata slot (excluding data matrices)
#' @noRd
.addSeuratToMetaDataSCE <- function(inSCE, seuratObject) {
  if (.isAssay5(seuratObject@assays$RNA)) {

    seuratObject@assays$RNA@layers$counts <- methods::new("dgCMatrix")
    seuratObject@assays$RNA@layers$data <- methods::new("dgCMatrix")
    seuratObject@assays$RNA@layers$scale.data <- methods::new("dgCMatrix")
    inSCE@metadata$seurat$obj <- seuratObject

    # add var features if exists
    #if (!is.null(Seurat::VariableFeatures(seuratObject)) && length(Seurat::VariableFeatures(seuratObject)) > 0) {
    #  inSCE@metadata$seurat$obj@assays$RNA$"var.features" <-
    #    Seurat::VariableFeatures(object = seuratObject)
    #}

    #inSCE@metadata$seurat$obj@assays$RNA@layers$counts <- methods::new("dgCMatrix")
    #inSCE@metadata$seurat$obj@assays$RNA@layers$data <- methods::new("dgCMatrix")
    #inSCE@metadata$seurat$obj@assays$RNA@layers$scale.data <- matrix()

    # Determine if slot is called "meta.data" or "meta.features"
      if("meta.data" %in% methods::slotNames(seuratObject@assays$RNA)) {
         inSCE@metadata$seurat$obj@assays$RNA@meta.data  <- seuratObject@assays$RNA@meta.data
      } else if ("meta.features" %in% methods::slotNames(seuratObject@assays$RNA)) {
         inSCE@metadata$seurat$obj@assays$RNA@meta.features  <- seuratObject@assays$RNA@meta.features
      }

    inSCE@metadata$seurat$obj@meta.data <- seuratObject@meta.data

    inSCE@metadata$seurat$obj@commands <- seuratObject@commands

    inSCE@metadata$seurat$obj@reductions$pca <- seuratObject@reductions$pca
    inSCE@metadata$seurat$obj@reductions$ica <- seuratObject@reductions$ica
    inSCE@metadata$seurat$obj@reductions$tsne <- seuratObject@reductions$tsne
    inSCE@metadata$seurat$obj@reductions$umap <- seuratObject@reductions$umap

  }
  else{
    seuratObject@assays$RNA@counts <- methods::new("dgCMatrix")
    seuratObject@assays$RNA@data <- methods::new("dgCMatrix")
    seuratObject@assays$RNA@scale.data <- matrix()
    inSCE@metadata$seurat$obj <- seuratObject
  }

  return(inSCE)
}

#' .computeSignificantPC
#' Computes the significant principal components from an input sce object (must
#' contain pca slot) using stdev
#' @param inSCE (sce) object with pca computed
#' @return A numerical value indicating how many number of components are
#' considered significant
#' @noRd
.computeSignificantPC <- function(inSCE) {
  seuratObject <- convertSCEToSeurat(inSCE)
  max_components <- 0
  currentDistance <- 0
  previousDistance <- 0
  for (i in seq(seuratObject[["pca"]]@stdev)[-1] - 1) {
    currentDistance <- abs(seuratObject[["pca"]]@stdev[i + 1] -
                             seuratObject[["pca"]]@stdev[i])
    if (abs(currentDistance - previousDistance) > 0.01) {
      previousDistance <- currentDistance
      max_components <- i
    }
    else{
      break
    }
  }
  return(max_components)
}

#' runSeuratNormalizeData
#' Wrapper for NormalizeData() function from seurat library
#' Normalizes the sce object according to the input parameters
#' @param inSCE (sce) object to normalize
#' @param useAssay Assay containing raw counts to use for normalization.
#' @param normAssayName Name of new assay containing normalized data. Default
#' \code{seuratNormData}.
#' @param normalizationMethod selected normalization method. Default
#' \code{"LogNormalize"}.
#' @param scaleFactor numeric value that represents the scaling factor. Default
#' \code{10000}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' }
#' @return Normalized \code{SingleCellExperiment} object
#' @export
runSeuratNormalizeData <- function(inSCE,
                                   useAssay,
                                   normAssayName = "seuratNormData",
                                   normalizationMethod = "LogNormalize",
                                   scaleFactor = 10000,
                                   verbose = TRUE) {
  if (missing(useAssay)) {
    useAssay <- SummarizedExperiment::assayNames(inSCE)[1]
    message(
      "'useAssay' parameter missing. Using the first available assay ",
      "instead: '",
      useAssay,
      "'"
    )
  }
  seuratObject <-
    Seurat::NormalizeData(
      convertSCEToSeurat(inSCE, useAssay),
      normalization.method = normalizationMethod,
      scale.factor = scaleFactor,
      verbose = verbose
    )
  inSCE <-
    .updateAssaySCE(inSCE, seuratObject, normAssayName, "data")
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
  inSCE@metadata$seurat$normAssay <- normAssayName
  inSCE <- expSetDataTag(inSCE = inSCE,
                         assayType = "normalized",
                         assays = normAssayName)
  return(inSCE)
}

#' runSeuratScaleData
#' Scales the input sce object according to the input parameters
#' @param inSCE (sce) object to scale
#' @param useAssay Assay containing log-normalized values to scale, such as the
#' output of \code{\link{runSeuratNormalizeData}}. Default
#' \code{"seuratNormData"}. Raw counts are also accepted: they are
#' log-normalized with Seurat's default settings first, and a message says so.
#' An assay is treated as raw counts if it is tagged as "raw", has only whole
#' numbers, or has values too large to be on a log scale. Other corrected counts
#' that have fractions can't be recognized, so normalize them first.
#' @param scaledAssayName Name of new assay containing scaled data. Default
#' \code{seuratScaledData}.
#' @param model selected model to use for scaling data. Default \code{"linear"}.
#' @param scale boolean if data should be scaled or not. Default \code{TRUE}.
#' @param center boolean if data should be centered or not. Default \code{TRUE}
#' @param scaleMax maximum numeric value to return for scaled data. Default
#' \code{10}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "seuratNormData")
#' }
#' @return Scaled \code{SingleCellExperiment} object
#' @export
runSeuratScaleData <- function(inSCE,
                               useAssay = "seuratNormData",
                               scaledAssayName = "seuratScaledData",
                               model = "linear",
                               scale = TRUE,
                               center = TRUE,
                               scaleMax = 10,
                               verbose = TRUE) {
  if (.isRawAssay(inSCE, useAssay)) {
    seuratObject <- convertSCEToSeurat(inSCE, countsAssay = useAssay)
    message("'", useAssay, "' looks like raw or unlogged counts. It is ",
            "log-normalized before scaling.")
  } else {
    # With 'countsAssay', convertSCEToSeurat() would normalize the values again
    seuratObject <- convertSCEToSeurat(inSCE, normAssay = useAssay)
  }
  seuratObject <- Seurat::ScaleData(
    seuratObject,
    features = getSeuratVariableFeatures(inSCE),
    model.use = model,
    do.scale = scale,
    do.center = center,
    scale.max = as.double(scaleMax),
    verbose = verbose
  )
  inSCE <-
    .updateAssaySCE(inSCE, seuratObject, scaledAssayName, "scale.data")
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
  # inSCE@metadata$seurat$scaledAssay <- scaledAssayName
  # inSCE <- expSetDataTag(inSCE = inSCE, assayType = "scaled",
  #                        assays = scaledAssayName)
  return(inSCE)
}

#' Check whether a matrix can't be log-normalized data
#' @param mat Matrix of expression values
#' @return \code{TRUE} if all values are whole numbers, or if some are too
#' large to be on a log scale
#' @noRd
.isUnlogged <- function(mat) {
  mat <- .convertToMatrix(mat)
  # '!=' keeps sparse matrices sparse
  isWhole <- !any(mat != round(mat), na.rm = TRUE)
  isWhole || max(mat, na.rm = TRUE) > log(.Machine$double.xmax)
}

#' Check whether an assay holds raw or unlogged counts
#' The tag is checked too, since corrected counts, such as those from decontX,
#' can have fractions.
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param useAssay Name of the assay or altExp to check
#' @return \code{TRUE} or \code{FALSE}
#' @noRd
.isRawAssay <- function(inSCE, useAssay) {
  tags <- S4Vectors::metadata(inSCE)$assayType
  # Storing an assay again adds a tag and keeps the old one, so use the last
  tag <- utils::tail(tags$assayTag[which(tags$assayName == useAssay)], 1)
  mat <- .getAssayOrAltExp(inSCE, useAssay)
  identical(tag, "raw") || .isUnlogged(mat)
}

#' Stop if an assay can't be log-normalized data
#' Seurat's \code{"dispersion"} and \code{"mean.var.plot"} methods take the
#' exponential of the values, so raw counts give wrong results or overflow.
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param useAssay Name of the assay or altExp to check
#' @param method Name of the method, for the error message
#' @return \code{NULL}, invisibly
#' @noRd
.checkLogNormalized <- function(inSCE, useAssay, method) {
  if (.isUnlogged(.getAssayOrAltExp(inSCE, useAssay))) {
    stop("'useAssay' must be a log-normalized assay for method '", method,
         "', but '", useAssay, "' looks like raw or unlogged counts. ",
         "Use the output of runSeuratNormalizeData() with ",
         "normalizationMethod 'LogNormalize', or use method 'vst' for raw ",
         "counts.")
  }
  invisible(NULL)
}

#' Get the metrics of the dispersion-based variable feature methods
#' @param seuratObject Seurat object after \code{FindVariableFeatures()}
#' @param method \code{"dispersion"} or \code{"mean.var.plot"}
#' @return data.frame with the columns \code{dispersion},
#' \code{dispersionScaled} and \code{mean}, one row per feature
#' @noRd
.getSeuratDispersionMetrics <- function(seuratObject, method) {
  if (.isAssay5(seuratObject[["RNA"]])) {
    # Name the method: metrics of earlier runs are kept in the same object
    key <- switch(method, dispersion = "disp", mean.var.plot = "mvp")
    info <- Seurat::HVFInfo(seuratObject[["RNA"]], method = key,
                            layer = "data")
  } else {
    info <- seuratObject@assays$RNA@meta.features
  }
  data.frame(dispersion = info[["mvp.dispersion"]],
             dispersionScaled = info[["mvp.dispersion.scaled"]],
             mean = info[["mvp.mean"]])
}

#' runSeuratFindHVG
#' Find highly variable genes and store in the input sce object
#' @param inSCE (sce) object to compute highly variable genes from and to store
#' back to it
#' @param useAssay Specify the name of the assay to use for computation
#'  of variable genes. Use a raw counts assay with the \code{"vst"} method, and
#'  a log-normalized assay, such as the output of
#'  \code{\link{runSeuratNormalizeData}}, with all other methods. Default
#'  is \code{"counts"}.
#' @param method selected method to use for computation of highly variable
#' genes. One of \code{'vst'}, \code{'dispersion'}, or \code{'mean.var.plot'}.
#' Default \code{"vst"} which uses the raw counts. All other methods use
#' log-normalized values, and give an error for raw counts.
#' @param hvgNumber numeric value of how many genes to select as highly
#' variable. Default \code{2000}
#' @param createFeatureSubset Specify a name of the subset to create
#' for the identified variable features. Default is \code{"hvf"}.
#' Leave it \code{NULL} if you do not want to create a subset of
#' variable features.
#' @param altExp Logical value indicating if the input object is an
#' altExperiment. The result is the same for both values. Default
#' \code{FALSE}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' # The default method, "vst", uses raw counts
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' # The other methods use log-normalized values
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "seuratNormData",
#'                         method = "dispersion")
#' @return Updated \code{SingleCellExperiment} object with highly variable genes
#' computation stored
#' @seealso \code{\link{runFeatureSelection}}, \code{\link{runModelGeneVar}},
#' \code{\link{getTopHVG}}, \code{\link{plotTopHVG}}
#' @export
#' @importFrom SummarizedExperiment rowData rowData<-
#' @importFrom S4Vectors metadata<-
runSeuratFindHVG <- function(inSCE,
                             useAssay = "counts",
                             method = c("vst", "dispersion", "mean.var.plot"),
                             hvgNumber = 2000,
                             createFeatureSubset = "hvf",
                             altExp = FALSE,
                             verbose = TRUE) {
  method <- match.arg(method)
  # Drop the results of an earlier run. convertSCEToSeurat() copies rowData, so
  # they would come back below and replace the new results.
  prefix <- paste0("seurat_variableFeatures_",
                   switch(method, mean.var.plot = "mvp", method), "_")
  isOld <- startsWith(colnames(rowData(inSCE)), prefix)
  rowData(inSCE) <- rowData(inSCE)[, !isOld, drop = FALSE]

  if (method == "vst") {
    seuratObject <- convertSCEToSeurat(inSCE, countsAssay = useAssay)
  } else {
    .checkLogNormalized(inSCE, useAssay, method)
    # With 'countsAssay', convertSCEToSeurat() would normalize the values again
    seuratObject <- convertSCEToSeurat(inSCE, normAssay = useAssay)
  }

  isAssay5 <- .isAssay5(seuratObject[["RNA"]])

  seuratObject <- Seurat::FindVariableFeatures(
    seuratObject,
    selection.method = method,
    nfeatures = hvgNumber,
    verbose = verbose
  )
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
  if (method == "vst") {
    if (isAssay5) {
      featureData <- seuratObject@assays$RNA@meta.data
      vstPrefix <- "vf_vst_counts_"
    } else {
      featureData <- seuratObject@assays$RNA@meta.features
      vstPrefix <- "vst."
    }
    rowData(inSCE)$seurat_variableFeatures_vst_varianceStandardized <-
      unlist(featureData[paste0(vstPrefix, "variance.standardized")])
    rowData(inSCE)$seurat_variableFeatures_vst_mean <-
      unlist(featureData[paste0(vstPrefix, "mean")])
    rowData(inSCE)[, colnames(featureData)] <- featureData

    metadata(inSCE)$sctk$runFeatureSelection$vst <-
      list(
        useAssay = useAssay,
        rowData = c(
          "seurat_variableFeatures_vst_varianceStandardized",
          "seurat_variableFeatures_vst_mean"
        )
      )
  } else {
    metrics <- .getSeuratDispersionMetrics(seuratObject, method)
    metricNames <- paste0(prefix, colnames(metrics))
    rowData(inSCE)[, metricNames] <- metrics
    if (isAssay5) {
      featureData <- seuratObject@assays$RNA@meta.data
    } else {
      featureData <- seuratObject@assays$RNA@meta.features
    }
    rowData(inSCE)[, colnames(featureData)] <- featureData
    metadata(inSCE)$sctk$runFeatureSelection[[method]] <-
      list(useAssay = useAssay, rowData = metricNames)
  }

  # create a feature subset
  if(!is.null(createFeatureSubset)){
    inSCE <- setTopHVG(inSCE = inSCE,
                       method = method,
                       hvgNumber = hvgNumber,
                       featureSubsetName = createFeatureSubset)
  }

  return(inSCE)
}

#' Prepare the Seurat object and the genes for PCA and ICA
#' @param inSCE,useAssay,useFeatureSubset,scale,verbose See
#' \code{\link{runSeuratPCA}}
#' @return List with the \code{seuratObject}, which has scaled data, and its
#' \code{features} to use. \code{NULL} stands for its variable features.
#' @noRd
.getReductionInput <- function(inSCE, useAssay, useFeatureSubset, scale,
                               verbose) {
  if (isTRUE(scale)) {
    # ScaleData() below uses the normalized data
    seuratObject <- convertSCEToSeurat(inSCE, normAssay = useAssay)
  } else {
    # RunPCA() and RunICA() use the scaled data
    seuratObject <- convertSCEToSeurat(inSCE, scaledAssay = useAssay)
  }

  features <- .parseUseFeatureSubset(inSCE, useFeatureSubset,
                                     altExpObj = NULL,
                                     returnType = "character")
  if (!is.null(features)) {
    features <- .seuratGeneNames(inSCE)[match(features, rownames(inSCE))]
  } else if (length(Seurat::VariableFeatures(seuratObject)) == 0) {
    features <- .seuratGeneNames(inSCE)
  }

  if (isTRUE(scale)) {
    seuratObject <- Seurat::ScaleData(seuratObject, features = features,
                                      verbose = verbose)
  }
  list(seuratObject = seuratObject, features = features)
}

#' runSeuratPCA
#' Computes PCA on the input sce object and stores the calculated principal
#' components within the sce object
#' @param inSCE (sce) object on which to compute PCA
#' @param useAssay Assay containing scaled counts to use in PCA. Default
#' \code{"seuratNormData"}.
#' @param reducedDimName Name of new reducedDims object containing Seurat PCA.
#' Default \code{seuratPCA}.
#' @param nPCs numeric value of how many components to compute. Default
#' \code{20}.
#' @param useFeatureSubset Subset of feature to use for dimension reduction. A
#' character string indicating a \code{rowData} variable that stores the logical
#' vector of HVG selection, or a vector that can subset the rows of
#' \code{inSCE}. Default \code{"hvf"}.
#' @param scale Logical scalar, whether to standardize the expression values
#' using \code{\link[Seurat]{ScaleData}}. Default \code{TRUE}.
#' @param seed Random seed for reproducibility of results.
#' Default \code{NULL} will use global seed in use by the R environment.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @details
#' For features used for computation, it can be controlled by \code{features} or
#' \code{useFeatureSubset}. When \code{features} is specified, the scaling and
#' dimensionality reduction will only be processed with these features. When
#' \code{features} is \code{NULL} but \code{useFeatureSubset} is specified, will
#' use the features that the HVG list points to. If both parameters are
#' \code{NULL}, the function will see if any Seurat's variable feature detection
#' has been ever performed, and use them if found. Otherwise, all features are
#' used.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- setTopHVG(sce, method = "vst", featureSubsetName = "hvf")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' }
#' @return Updated \code{SingleCellExperiment} object which now contains the
#' computed principal components
#' @export
#' @importFrom SingleCellExperiment reducedDim<- rowSubset
#' @importFrom S4Vectors metadata<-
runSeuratPCA <-
  function(inSCE,
           useAssay = "seuratNormData",
           useFeatureSubset = "hvf",
           scale = TRUE,
           reducedDimName = "seuratPCA",
           nPCs = 20,
           seed = 12345,
           verbose = TRUE) {
    params <- as.list(environment())
    params$inSCE <- NULL
    input <- .getReductionInput(inSCE, useAssay, useFeatureSubset, scale,
                                verbose)
    seuratObject <- Seurat::RunPCA(
      input$seuratObject,
      npcs = as.double(nPCs),
      verbose = verbose,
      features = input$features,
      seed.use = seed
    )
    inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)

    temp <- seuratObject@reductions$pca@cell.embeddings
    rownames(temp) <- colnames(inSCE)
    reducedDim(inSCE, reducedDimName) <- temp
    metadata(inSCE)$sctk$runDimReduce$reddim[[reducedDimName]] <- params
    return(inSCE)
  }

#' runSeuratICA
#' Computes ICA on the input sce object and stores the calculated independent
#' components within the sce object
#' @param inSCE (sce) object on which to compute ICA
#' @param useAssay Assay to use in ICA. It should have normalized values if
#' \code{scale = TRUE}, and scaled values if \code{scale = FALSE}. Default
#' \code{"seuratNormData"} if \code{scale = TRUE}, and
#' \code{"seuratScaledData"} if \code{scale = FALSE}.
#' @param reducedDimName Name of new reducedDims object containing Seurat ICA
#' Default \code{seuratICA}.
#' @param useFeatureSubset Subset of feature to use for dimension reduction. A
#' character string indicating a \code{rowData} variable that stores the logical
#' vector of HVG selection, or a vector that can subset the rows of
#' \code{inSCE}. Default \code{NULL}.
#' @param scale Logical scalar, whether to standardize the expression values
#' using \code{\link[Seurat]{ScaleData}}. Default \code{TRUE}.
#' @param nics Number of independent components to compute. Default \code{20}.
#' @param seed Random seed for reproducibility of results.
#' Default \code{NULL} will use global seed in use by the R environment.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @details
#' For features used for computation, it can be controlled by \code{features} or
#' \code{useFeatureSubset}. When \code{features} is specified, the scaling and
#' dimensionality reduction will only be processed with these features. When
#' \code{features} is \code{NULL} but \code{useFeatureSubset} is specified, will
#' use the features that the HVG list points to. If both parameters are
#' \code{NULL}, the function will see if any Seurat's variable feature detection
#' has been ever performed, and use them if found. Otherwise, all features are
#' used.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratICA(sce, useAssay = "counts")
#' }
#' @return Updated \code{SingleCellExperiment} object which now contains the
#' computed independent components
#' @export
#' @importFrom SingleCellExperiment reducedDim<- rowSubset
#' @importFrom S4Vectors metadata<-
runSeuratICA <-
  function(inSCE,
           useAssay = if (isTRUE(scale)) "seuratNormData" else
             "seuratScaledData",
           useFeatureSubset = NULL,
           scale = TRUE,
           reducedDimName = "seuratICA",
           nics = 20,
           seed = 12345,
           verbose = FALSE) {
    params <- as.list(environment())
    params$inSCE <- NULL

    input <- .getReductionInput(inSCE, useAssay, useFeatureSubset, scale,
                                verbose)
    seuratObject <- Seurat::RunICA(
      input$seuratObject,
      nics = as.double(nics),
      features = input$features,
      verbose = verbose,
      seed.use = seed
    )
    inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)

    temp <- seuratObject@reductions$ica@cell.embeddings
    rownames(temp) <- colnames(inSCE)
    reducedDim(inSCE, reducedDimName) <- temp
    metadata(inSCE)$sctk$runDimReduce$reddim[[reducedDimName]] <- params
    return(inSCE)
  }

#' runSeuratJackStraw
#' Compute jackstraw plot and store the computations in the input sce object
#' @param inSCE (sce) object on which to compute and store jackstraw plot
#' @param useAssay Specify name of the assay to use for scaling. Assay name
#'  provided against this parameter is scaled by the function and used
#'  for the computation of JackStraw scores along with the reduced dimensions
#'  specified by the \code{dims} parameter.
#' @param dims Number of components to test in Jackstraw, starting with the
#' first. A vector is only accepted if it is \code{1:n}, because Seurat always
#' tests the components from 1 to n. Components that the reduction doesn't have
#' are left out, with a message. If \code{NULL}, then all components are used.
#' Default \code{NULL}.
#' @param numReplicate Numeric value indicating the number of replicate
#' samplings to perform.
#'  Default value is \code{100}.
#' @param propFreq Numeric value indicating the proportion of data to randomly
#' permute for each replicate.
#'  Default value is \code{0.025}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' sce <- runSeuratJackStraw(sce, useAssay = "counts")
#' }
#' @return Updated \code{SingleCellExperiment} object with jackstraw
#' computations stored in it
#' @export
runSeuratJackStraw <- function(inSCE,
                               useAssay,
                               dims = NULL,
                               numReplicate = 100,
                               propFreq = 0.025,
                               externalReduction = NULL) {
  seuratObject <- convertSCEToSeurat(inSCE, normAssay = useAssay)
  seuratObject <- Seurat::ScaleData(seuratObject)
  if (!is.null(externalReduction)) {
    #convert (_) to (-) as required by Seurat

    rownames(externalReduction@cell.embeddings) <-
      .convertToHyphen(rownames(externalReduction@cell.embeddings))
    seuratObject <- Seurat::FindVariableFeatures(seuratObject)
    seuratObject <- Seurat::ScaleData(seuratObject)
    seuratObject@reductions <- list(pca = externalReduction)
    
    if (packageVersion("SeuratObject")$major >= 5) {
      
      # Access assay data with "layer" parameter in v5 and above
      seuratObject@reductions$pca@feature.loadings <-
        seuratObject@reductions$pca@feature.loadings[match(
          rownames(
            Seurat::GetAssayData(seuratObject, assay = "RNA", layer = "scale.data")
          ),
          rownames(seuratObject@reductions$pca@feature.loadings)
        ), ]
      
    } else {
      
      # Access assay data with "slot" parameter in v4 and below
      seuratObject@reductions$pca@feature.loadings <-
        seuratObject@reductions$pca@feature.loadings[match(
          rownames(
            Seurat::GetAssayData(seuratObject, assay = "RNA", slot = "scale.data")
          ),
          rownames(seuratObject@reductions$pca@feature.loadings)
        ), ]
    }
    
    if (any(is.na(seuratObject@reductions$pca@feature.loadings))) {
      seuratObject@reductions$pca@feature.loadings <-
        stats::na.omit(seuratObject@reductions$pca@feature.loadings)
    }
    seuratObject@commands$RunPCA.RNA <-
      seuratObject@commands$ScaleData.RNA
    seuratObject@commands$RunPCA.RNA@params$rev.pca <- FALSE
    seuratObject@commands$RunPCA.RNA@params$weight.by.var <- TRUE
  }
  if (is.null(seuratObject@reductions[["pca"]])) {
    stop("'runSeuratPCA' must be run before JackStraw can be computed.")
  }
  if (isTRUE(seuratObject@reductions[["pca"]]@misc$isSubset)) {
    # JackStraw compares the PCA with PCAs of permuted current data
    stop("Genes or cells were removed after the PCA was computed, so ",
         "JackStraw can't use it. Run 'runSeuratPCA' again first.")
  }
  available <- ncol(seuratObject@reductions[["pca"]])
  if (is.null(dims)) {
    dims <- available
  }
  asked <- dims
  dims <- .getDims(dims, available)
  if (length(asked) > 1 && any(asked != seq_along(asked))) {
    # ScoreJackStraw() would give the scores of other components
    stop("JackStraw always tests the components from 1 to a number. Use ",
         "'dims = ", max(dims), "', and choose the components to plot with ",
         "'dims' in 'plotSeuratJackStraw'.")
  }
  seuratObject <-
    Seurat::JackStraw(
      seuratObject,
      dims = as.double(length(dims)),
      num.replicate = numReplicate,
      prop.freq = propFreq
    )
  seuratObject <-
    Seurat::ScoreJackStraw(seuratObject, dims = dims)
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
  return(inSCE)
}

#' plotSeuratJackStraw
#' Computes the plot object for jackstraw plot from the pca slot in the input
#' sce object
#' @param inSCE (sce) object from which to compute the jackstraw plot (pca
#' should be computed)
#' @param dims Components to plot in Jackstraw. One number n means the
#' components 1 to n, and a vector such as \code{2:8} means exactly those
#' components. One later component can't be chosen alone. They must have been
#' tested by \code{\link{runSeuratJackStraw}}. Components that the reduction
#' doesn't have are left out, with a message. If \code{NULL}, then all
#' components are plotted. Default \code{NULL}.
#' @param xmax X-axis maximum on each QQ plot. Default \code{0.1}.
#' @param ymax Y-axis maximum on each QQ plot. Default \code{0.3}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' sce <- runSeuratJackStraw(sce, useAssay = "counts")
#' plotSeuratJackStraw(sce)
#' }
#' @return plot object
#' @export
plotSeuratJackStraw <-
  function(inSCE,
           dims = NULL,
           xmax = 0.1,
           ymax = 0.3,
           externalReduction = NULL) {
    seuratObject <- convertSCEToSeurat(inSCE)
    if (!is.null(externalReduction)) {
      seuratObject@reductions <- list(pca = externalReduction)
    }
    if (is.null(seuratObject@reductions[["pca"]])) {
      stop("'runSeuratPCA' must be run before JackStraw can be computed.")
    }
    available <- ncol(seuratObject@reductions[["pca"]])
    if (is.null(dims)) {
      dims <- available
    }
    return(Seurat::JackStrawPlot(
      seuratObject,
      dims = .getDims(dims, available),
      xmax = xmax,
      ymax = ymax
    ))
  }

#' plotSeuratHVG
#' Plot highly variable genes from input sce object (must have highly variable
#' genes computations stored)
#' @param inSCE (sce) object that contains the highly variable genes
#' computations
#' @param labelPoints Numeric value indicating the number of top genes that
#' should be labeled.
#'  Default is \code{0}, which will not label any point.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' plotSeuratHVG(sce)
#' }
#' @return plot object
#' @export
plotSeuratHVG <- function(inSCE, labelPoints = 0) {
  seuratObject <- convertSCEToSeurat(inSCE)
  plot <- Seurat::VariableFeaturePlot(seuratObject)
  plot$labels$colour <- "Variable"
  if (requireNamespace("stringr", quietly = TRUE)) {
    plot$data$colors <- stringr::str_to_title(plot$data$colors)
  }
  if (labelPoints > 0) {
    plot <- Seurat::LabelPoints(plot,
                                points = Seurat::VariableFeatures(object = seuratObject)[seq(labelPoints)])
  }
  return(plot)
}

#' plotSeuratReduction
#' Plots the selected dimensionality reduction method
#' @param inSCE (sce) object which has the selected dimensionality reduction
#' algorithm already computed and stored
#' @param useReduction Dimentionality reduction to plot. One of "pca", "ica",
#' "tsne", or "umap". Default \code{"umap"}.
#' @param showLegend Select if legends and labels should be shown on the output
#' plot or not. Either "TRUE" or "FALSE". Default \code{FALSE}.
#' @param groupBy Specify a colData column name that be used for grouping.
#' Default is \code{NULL}.
#' @param splitBy Specify a colData column name that be used for splitting the
#' output plot. Default is \code{NULL}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' plotSeuratReduction(sce, useReduction = "pca")
#' }
#' @return plot object
#' @export
plotSeuratReduction <-
  function(inSCE,
           useReduction = c("pca", "ica",
                            "tsne", "umap"),
           showLegend = FALSE,
           groupBy = NULL,
           splitBy = NULL) {
    seuratObject <- convertSCEToSeurat(inSCE)
    if (!is.null(seuratObject@meta.data$seurat_cluster)) {
      seuratObject@meta.data <-
        seuratObject@meta.data[, "seurat_clusters", drop = FALSE]
    }
    else{
      seuratObject@meta.data <- data.frame()
    }

    if (showLegend) {
      if (!is.null(seuratObject@meta.data$seurat_clusters)) {
        Seurat::Idents(seuratObject) <-
          seuratObject@meta.data$seurat_clusters
        #seuratObject@meta.data <- data.frame()
      }
    }

    if (!is.null(groupBy)) {
      seuratObject[[groupBy]] <- colData(inSCE)[[groupBy]]
    }

    if (!is.null(splitBy)) {
      seuratObject[[splitBy]] <- colData(inSCE)[[splitBy]]
    }

    if (showLegend) {
      plot <- Seurat::DimPlot(
        object = seuratObject,
        reduction = useReduction,
        group.by = groupBy,
        split.by = splitBy,
        label = TRUE
      )
    }
    else{
      plot <- Seurat::DimPlot(
        object = seuratObject,
        reduction = useReduction,
        group.by = groupBy,
        split.by = splitBy,
        label = FALSE
      ) + Seurat::NoLegend()
    }

    if ("ident" %in% names(plot$data) &&
        "seurat_clusters" %in% names(seuratObject@meta.data)) {
      plot$data$ident <- seuratObject@meta.data$seurat_clusters
    }
    return(plot)
  }


#' runSeuratFindClusters
#' Computes the clusters from the input sce object and stores them back in sce
#' object
#' @param inSCE (sce) object from which clusters should be computed and stored
#' in
#' @param useAssay Assay containing scaled counts to use for clustering.
#' @param useReduction Reduction method to use for computing clusters. One of
#' "pca" or "ica". Default \code{"pca"}.
#' @param dims Components to use for computing clusters. One number n means the
#' components 1 to n, and a vector such as \code{2:10} means exactly those
#' components. Components that the reduction doesn't have are left out with a
#' message. Default \code{10}.
#' @param algorithm selected algorithm to compute clusters. One of "louvain",
#' "multilevel", or "SLM". Use \code{louvain} for "original Louvain algorithm"
#' and \code{multilevel} for "Louvain algorithm with multilevel refinement".
#' Default \code{louvain}.
#' @param groupSingletons boolean if singletons should be grouped together or
#' not. Default \code{TRUE}.
#' @param resolution Set the resolution parameter to find larger (value above 1)
#' or smaller (value below 1) number of communities. Default \code{0.8}.
#' @param seed Specify the seed value. Default \code{12345}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' sce <- runSeuratFindClusters(sce, useAssay = "counts")
#' }
#' @return Updated sce object which now contains the computed clusters
#' @export
runSeuratFindClusters <- function(inSCE,
                                  useAssay = "seuratNormData",
                                  useReduction = c("pca", "ica"),
                                  dims = 10,
                                  algorithm = c("louvain", "multilevel", "SLM"),
                                  groupSingletons = TRUE,
                                  resolution = 0.8,
                                  seed = 12345,
                                  externalReduction = NULL,
                                  verbose = TRUE) {
  algorithm <- match.arg(algorithm)
  useReduction <- match.arg(useReduction)

  if (!is.null(externalReduction)) {
    seuratObject <- convertSCEToSeurat(inSCE)
    seuratObject@reductions <- list(pca = externalReduction)
    useReduction <- "pca"
  } else {
    if (is.null(useReduction)) {
      seuratObject <- convertSCEToSeurat(inSCE, scaledAssay = useAssay)
    }
    else{
      seuratObject <- convertSCEToSeurat(inSCE)
    }
  }

  # Get version number of object
  seurat.version <- .getSeuratObjectMajorVersion(seuratObject)

  dims <- .getDims(dims, ncol(seuratObject@reductions[[useReduction]]))
  seuratObject <- withr::with_seed(seed, {
    Seurat::FindNeighbors(
      seuratObject,
      reduction = useReduction,
      dims = dims,
      verbose = verbose
    )
  })

  no_algorithm <- 1
  if (algorithm == "louvain") {
    no_algorithm = 1
  } else if (algorithm == "multilevel") {
    no_algorithm = 2
  } else if (algorithm == "SLM") {
    no_algorithm = 3
  }
  tempSeuratObject <- seuratObject
  if(seurat.version < 5.0){
    tempSeuratObject@meta.data <- data.frame()
  }
  tempSeuratObject <- withr::with_seed(seed, {
    Seurat::FindClusters(
      tempSeuratObject,
      algorithm = no_algorithm,
      group.singletons = groupSingletons,
      resolution = resolution,
      verbose = verbose
    )
  })
  seuratObject@meta.data$seurat_clusters <-
    tempSeuratObject@meta.data$seurat_clusters
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
  colData(inSCE)[[paste0("Seurat", "_", algorithm, "_", "Resolution", resolution)]] <-
    seuratObject@meta.data$seurat_clusters
  S4Vectors::metadata(inSCE)$seurat$clusterName <- paste0("Seurat", "_",
                                                         algorithm, "_",
                                                         "Resolution",
                                                         resolution)
  return(inSCE)
}

#' .getDims
#' Gets the components that a \code{dims} argument asks for
#' @param dims One number n for the components 1 to n, or a vector with exactly
#' the components to use
#' @param available Number of components that exist. Others are left out with a
#' message. \code{NULL} if not known.
#' @param argName Name of the argument, used in messages
#' @return Integer vector with the components to use
#' @noRd
.getDims <- function(dims, available = NULL, argName = "dims") {
  if (!is.numeric(dims) || length(dims) == 0 || !all(is.finite(dims)) ||
        any(dims < 1 | dims != round(dims)) || anyDuplicated(dims) > 0) {
    stop("'", argName, "' must be one number of components, such as 10, or a ",
         "vector of different components, such as 2:10. Only whole numbers ",
         "from 1 are possible.")
  }
  asked <- if (length(dims) == 1) dims else length(dims)
  highest <- max(dims)
  if (length(dims) == 1) {
    dims <- seq_len(min(dims, available))
  } else if (!is.null(available)) {
    dims <- dims[dims <= available]
  }
  if (length(dims) == 0) {
    stop("None of the components in '", argName, "' exist. The reduction has ",
         "only ", available, " components.")
  }
  if (length(dims) < asked) {
    message("'", argName, "' asks for components up to ", highest, ", but the ",
            "reduction has only ", available, " components. Using ",
            length(dims), " of the ", asked, " components.")
  }
  as.integer(dims)
}

#' runSeuratTSNE
#' Computes tSNE from the given sce object and stores the tSNE computations back
#' into the sce object
#' @param inSCE (sce) object on which to compute the tSNE
#' @param useReduction selected reduction algorithm to use for computing tSNE.
#' One of "pca" or "ica". Default \code{"pca"}.
#' @param reducedDimName Name of new reducedDims object containing Seurat tSNE
#' Default \code{seuratTSNE}.
#' @param dims Reduction components to use for tSNE computation. One number n
#' means the components 1 to n, and a vector such as \code{2:10} means exactly
#' those components. Components that the reduction doesn't have are left out,
#' with a message. Default \code{10}.
#' @param perplexity Adjust the perplexity tuneable parameter for the underlying
#' tSNE call. Default \code{30}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @param seed Random seed for reproducibility of results.
#' Default \code{1}.
#' @return Updated sce object with tSNE computations stored
#' @export
#' @importFrom SingleCellExperiment reducedDim<-
runSeuratTSNE <- function(inSCE,
                          useReduction = c("pca", "ica"),
                          reducedDimName = "seuratTSNE",
                          dims = 10,
                          perplexity = 30,
                          externalReduction = NULL,
                          seed = 1) {
  useReduction <- match.arg(useReduction)
  seuratObject <- convertSCEToSeurat(inSCE)

  if (!is.null(externalReduction)) {
    seuratObject@reductions <- list(pca = externalReduction)
    useReduction <- "pca"
  }

  seuratObject <-
    Seurat::RunTSNE(
      seuratObject,
      reduction = useReduction,
      dims = .getDims(dims, ncol(seuratObject@reductions[[useReduction]])),
      perplexity = perplexity,
      check_duplicates = FALSE,
      seed.use = seed
    )
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
  temp <- seuratObject@reductions$tsne@cell.embeddings
  rownames(temp) <- colnames(inSCE)
  reducedDim(inSCE, reducedDimName) <- temp

  return(inSCE)
}

#' runSeuratUMAP
#' Computes UMAP from the given sce object and stores the UMAP computations back
#' into the sce object
#' @param inSCE (sce) object on which to compute the UMAP
#' @param useReduction Reduction to use for computing UMAP. One of "pca" or
#' "ica". Default is \code{"pca"}.
#' @param reducedDimName Name of new reducedDims object containing Seurat UMAP
#' Default \code{seuratUMAP}.
#' @param dims Reduction components to use for UMAP computation. One number n
#' means the components 1 to n, and a vector such as \code{2:10} means exactly
#' those components. Components that the reduction doesn't have are left out,
#' with a message. Default \code{10}.
#' @param minDist Sets the \code{"min.dist"} parameter to the underlying UMAP
#' call. See \link[Seurat]{RunUMAP} for more information. Default \code{0.3}.
#' @param nNeighbors Sets the \code{"n.neighbors"} parameter to the underlying
#' UMAP call. See \link[Seurat]{RunUMAP} for more information. Default
#' \code{30L}.
#' @param spread Sets the \code{"spread"} parameter to the underlying UMAP call.
#' See \link[Seurat]{RunUMAP} for more information. Default \code{1}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @param seed Random seed for reproducibility of results.
#' Default \code{42}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' sce <- runSeuratFindClusters(sce, useAssay = "counts")
#' sce <- runSeuratUMAP(sce, useReduction = "pca")
#' }
#' @return Updated sce object with UMAP computations stored
#' @export
#' @importFrom SingleCellExperiment reducedDim<-
runSeuratUMAP <- function(inSCE,
                          useReduction = c("pca", "ica"),
                          reducedDimName = "seuratUMAP",
                          dims = 10,
                          minDist = 0.3,
                          nNeighbors = 30L,
                          spread = 1,
                          externalReduction = NULL,
                          seed = 42,
                          verbose = TRUE) {
  useReduction <- match.arg(useReduction)
  seuratObject <- convertSCEToSeurat(inSCE)

  if (!is.null(externalReduction)) {
    seuratObject@reductions <- list(pca = externalReduction)
    useReduction <- "pca"
  }

  seuratObject <- Seurat::RunUMAP(
    seuratObject,
    reduction = useReduction,
    dims = .getDims(dims, ncol(seuratObject@reductions[[useReduction]])),
    min.dist = minDist,
    n.neighbors = nNeighbors,
    spread = spread,
    verbose = verbose,
    seed.use = seed
  )
  inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)

  temp <- seuratObject@reductions$umap@cell.embeddings
  rownames(temp) <- colnames(inSCE)
  reducedDim(inSCE, reducedDimName) <- temp

  return(inSCE)
}

#' .seuratGetVariableFeatures
#' Retrieves the requested number of variable feature names
#' @param inSCE (sce) object from which to extract the variable feature names
#' @param numberOfFeatures numerical value indicating how many feature names
#' should be retrieved (default is 100)
#' @return list() of variable feature names
#' @noRd
.seuratGetVariableFeatures <- function(inSCE, numberOfFeatures) {
  utils::head(getSeuratVariableFeatures(inSCE), numberOfFeatures)
}

#' plotSeuratElbow
#' Computes the plot object for elbow plot from the pca slot in the input sce
#' object
#' @param inSCE (sce) object from which to compute the elbow plot (pca should
#' be computed)
#' @param significantPC Number of significant principal components to plot.
#' This is used to alter the color of the points for the corresponding PCs.
#' If \code{NULL}, all points will be the same color. Default \code{NULL}.
#' @param reduction Reduction to use for elbow plot generation. Either
#' \code{"pca"} or \code{"ica"}. Default \code{"pca"}.
#' @param ndims Number of components to use. Default \code{20}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @param interactive Logical value indicating if the returned object should
#'  be an interactive plotly object if \code{TRUE} or a ggplot object if
#'  set to \code{FALSE}. Default is \code{FALSE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' plotSeuratElbow(sce)
#' }
#' @return plot object
#' @export
plotSeuratElbow <- function(inSCE,
                            significantPC = NULL,
                            reduction = "pca",
                            ndims = 20,
                            externalReduction = NULL,
                            interactive = FALSE) {
  seuratObject <- convertSCEToSeurat(inSCE)
  if (!is.null(externalReduction)) {
    seuratObject@reductions <- list(pca = externalReduction)
    reduction <- "pca"
  }
  plot <-
    Seurat::ElbowPlot(seuratObject, reduction = reduction, ndims = ndims)
  if (!is.null(significantPC)) {
    if (significantPC > ndims) {
      significantPC <- ndims
    }
    plot$data$Significant <- c(rep("Yes", significantPC),
                               rep("No", length(rownames(plot$data)) - significantPC))
    plot <- ggplot2::ggplot(
      data = plot$data,
      ggplot2::aes(
        x = plot$data$dims,
        y = plot$data$stdev,
        color = plot$data$Significant
      )
    ) +
      ggplot2::geom_point()
  }
  plot$labels$x <- "PC"
  plot$labels$y <- "Standard Deviation"
  plot$labels$colour <- "Significant"

  if (interactive) {
    hoverText <-
      paste(
        "Dimension:",
        plot$data$dims,
        "\nStandard Deviation:",
        round(plot$data$stdev, 1),
        "\nIs Significant?",
        plot$data$Significant
      )
    significant <- plot$data$Significant
    if (length(unique(significant)) > 1) {
      plot <-
        plotly::style(plot, text = hoverText[seq(which(significant == "No")[1]) -
                                               1])
      plot <-
        plotly::style(plot, text = hoverText[which(significant == "No")[1]:length(significant)], traces = 1)
    }
    else{
      plot <- plotly::style(plot, text = hoverText)
    }
  }

  return(plot)
}

#' runSeuratHeatmap
#' Computes the heatmap plot object from the pca slot in the input sce object
#' @param inSCE (sce) object from which to compute heatmap (pca should be
#' computed)
#' @param useAssay Specify name of the assay that will be scaled
#'  by this function. The output scaled assay will be used for computation
#'  of the heatmap.
#' @param useReduction Reduction method to use for computing clusters. One of
#' "pca" or "ica". Default \code{"pca"}.
#' @param dims Components to generate heatmap plot objects for. One number n
#' means the components 1 to n, and a vector such as \code{c(2, 5)} means
#' exactly those components. One later component can't be chosen alone.
#' Components that the reduction doesn't have are left out, with a message. If
#' \code{NULL}, a heatmap will be generated for all components. Default
#' \code{NULL}.
#' @param nfeatures Number of features to include in the heatmap. Default
#' \code{30}.
#' @param cells Numeric value indicating the number of top cells to plot.
#'  Default is \code{NULL} which indicates all cells.
#' @param ncol Numeric value indicating the number of columns to use for plot.
#'  Default is \code{NULL} which will automatically compute accordingly.
#' @param balanced Plot equal number of genes with positive and negative scores.
#'  Default is \code{TRUE}.
#' @param fast See \link[Seurat]{DimHeatmap} for more information. Default
#' \code{TRUE}.
#' @param combine See \link[Seurat]{DimHeatmap} for more information. Default
#' \code{TRUE}.
#' @param raster See \link[Seurat]{DimHeatmap} for more information. Default
#' \code{TRUE}.
#' @param externalReduction Pass DimReduc object if PCA/ICA computed through
#' other libraries. Default \code{NULL}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' \dontrun{
#' sce <- runSeuratNormalizeData(sce, useAssay = "counts")
#' sce <- runSeuratFindHVG(sce, useAssay = "counts")
#' sce <- runSeuratScaleData(sce, useAssay = "counts")
#' sce <- runSeuratPCA(sce, useAssay = "counts")
#' heatmap <- runSeuratHeatmap(sce, useAssay = "counts")
#' plotSeuratHeatmap(heatmap)
#' }
#' @return plot object
#' @export
runSeuratHeatmap <- function(inSCE,
                             useAssay,
                             useReduction = c("pca", "ica"),
                             dims = NULL,
                             nfeatures = 30,
                             cells = NULL,
                             ncol = NULL,
                             balanced = TRUE,
                             fast = TRUE,
                             combine = TRUE,
                             raster = TRUE,
                             externalReduction = NULL) {
  useReduction <- match.arg(useReduction)
  # seuratObject <- convertSCEToSeurat(inSCE, scaledAssay = useAssay)
  seuratObject <- convertSCEToSeurat(inSCE, normAssay = useAssay)

  if (!is.null(externalReduction)) {
    seuratObject@reductions <- list(pca = externalReduction)
    useReduction <- "pca"
  }
  # Only scale requested features
  featuresToScale <- NULL
  temp <-
    as.data.frame(seuratObject[[useReduction]]@feature.loadings)
  available <- ncol(seuratObject[[useReduction]])
  if (is.null(dims)) {
    dims <- available
  }
  if (is.character(dims) && length(dims) == 1) {
    # The ICA tab of the app has a text input, so it passes "20"
    dims <- suppressWarnings(as.numeric(dims))
  }
  dims <- .getDims(dims, available)
  for (i in dims) {
    featuresToScale <-
      c(featuresToScale, rownames(temp[order(-temp[[i]]),])[seq(nfeatures)])
    featuresToScale <-
      c(featuresToScale, rownames(temp[order(temp[[i]]),])[seq(nfeatures)])
  }
  seuratObject <-
    Seurat::ScaleData(seuratObject, features = featuresToScale)

  plotObject <- Seurat::DimHeatmap(
    seuratObject,
    dims = dims,
    nfeatures = nfeatures,
    cells = cells,
    reduction = useReduction,
    ncol = ncol,
    fast = fast,
    combine = combine,
    raster = raster,
    balanced = balanced
  )
  # Without names, plotSeuratHeatmap() takes the position as the component.
  # With fast = TRUE there is no list, since Seurat draws the heatmaps itself.
  if (!combine && !is.null(plotObject) && !identical(dims, seq_along(dims))) {
    names(plotObject) <- dims
  }
  return(plotObject)
}

#' plotSeuratHeatmap
#' Modifies the heatmap plot object so it contains specified number of heatmaps
#' in a single plot
#' @param plotObject plot object computed from runSeuratHeatmap() function
#' @param dims numerical value of how many heatmaps to draw (default is 0)
#' @param ncol numerical value indicating that in how many columns should the
#' heatmaps be distrbuted (default is 2)
#' @param labels list() of labels to draw on heatmaps, such as \code{"PC2"}. The
#' number in a label selects the component to plot. Labels of components that
#' \code{plotObject} doesn't have are left out, with a message.
#' @return modified plot object
#' @export
plotSeuratHeatmap <- function(plotObject, dims, ncol, labels) {
  componentsToPlot <- as.integer(gsub("[^0-9.]", "", labels))
  if (inherits(plotObject, "list")) {
    # runSeuratHeatmap() names the heatmaps if they aren't 1 to n
    available <- names(plotObject)
    if (is.null(available)) {
      available <- seq_along(plotObject)
    }
    index <- match(componentsToPlot, available)
    notFound <- is.na(index)
    if (any(notFound)) {
      p <- paste0("'plotObject' has no heatmap for component ",
                  paste(componentsToPlot[notFound], collapse = ", "),
                  ". It has: ", paste(available, collapse = ", "), ".")
      if (all(notFound)) {
        stop(p)
      }
      message(p)
    }
    componentsToPlot <- index[!notFound]
    labels <- labels[!notFound]
  }
  return(cowplot::plot_grid(
    plotlist = plotObject[c(componentsToPlot)],
    ncol = ncol,
    labels = labels
  ))
}

#' .updateAssaySCE
#' Update/Modify/Add an assay in the provided SingleCellExperiment object from
#' a Seurat object
#' @param inSCE Input SingleCellExperiment object
#' @param seuratObject Input Seurat object
#' @param assaySlotSCE Selected assay to update in the input
#' SingleCellExperiment object
#' @param seuratDataSlot Selected data slot from the Seurat object. Default
#' \code{"counts"}.
#' @param seuratAssaySlot Selected assay from Seurat object. Default
#' \code{"RNA"}.
#' @return A \link[SingleCellExperiment]{SingleCellExperiment} object with
#'  data from Seurat object appended to the \link[SummarizedExperiment]{assay} slot.
#' @importFrom SummarizedExperiment assay<-
#' @noRd
.updateAssaySCE <- function(inSCE,
                            seuratObject,
                            assaySlotSCE,
                            seuratDataSlot = "counts",
                            seuratAssaySlot = "RNA") {
  assay(inSCE, assaySlotSCE) <- NULL

  if (.isAssay5(seuratObject[[seuratAssaySlot]])) {
    temp.matrix <- seuratObject[[seuratAssaySlot]][seuratDataSlot]
  }
  else{
    temp.matrix <-
      methods::slot(Seurat::GetAssay(seuratObject, seuratAssaySlot),
                    seuratDataSlot)
  }
  colnames(temp.matrix) <- colnames(inSCE)

  if (seuratDataSlot == "scale.data") {
    altExp(inSCE, assaySlotSCE) <- .addOriginalNames(
      SingleCellExperiment(list(counts = temp.matrix)), inSCE
    )
  }
  else{
    temp.matrix <- .fillDroppedGenes(temp.matrix,
                                     rownames(seuratObject[["RNA"]]),
                                     rownames(inSCE))
    assay(inSCE, assaySlotSCE) <- temp.matrix
  }
  return(inSCE)
}

#' .fillDroppedGenes
#' Adds genes that a Seurat method dropped back to its result, filled with
#' zeros, so that the result has the same genes as the input
#' @param mat Matrix with genes in rows, named as in the Seurat object
#' @param seuratGenes Character vector. All genes of the input, as named in the
#' Seurat object
#' @param genes Character vector. The same genes, as named in the input
#' @return Matrix with one row for each of \code{genes}, in that order
#' @noRd
.fillDroppedGenes <- function(mat, seuratGenes, genes) {
  isDropped <- !seuratGenes %in% rownames(mat)
  if (any(isDropped)) {
    dropped <- genes[isDropped]
    message(length(dropped), " gene(s) were dropped by Seurat, for ",
            "example because they were found in too few cells. Their values ",
            "are set to 0: ", paste(utils::head(dropped, 5), collapse = ", "),
            if (length(dropped) > 5) ", ...")
    zeros <- Matrix::Matrix(0, nrow = length(dropped), ncol = ncol(mat),
                            sparse = TRUE,
                            dimnames = list(seuratGenes[isDropped],
                                            colnames(mat)))
    mat <- rbind(mat, zeros)
  }
  if (!identical(rownames(mat), seuratGenes)) {
    mat <- mat[seuratGenes, , drop = FALSE]
  }
  rownames(mat) <- genes
  mat
}

#' .removeOldSCTCounts
#' Earlier versions stored SCTransform results named "SCTCounts" as an altExp.
#' expData() looks there first, so an old result would hide the new assay.
#' @param inSCE Input \code{SingleCellExperiment} object
#' @param assayName Name of the assay that is about to be stored
#' @return \code{inSCE} without an altExp "SCTCounts", if that is the name
#' @noRd
.removeOldSCTCounts <- function(inSCE, assayName) {
  if (assayName == "SCTCounts" && assayName %in% altExpNames(inSCE)) {
    altExp(inSCE, assayName) <- NULL
  }
  inSCE
}

#' .getSeuratLayer
#' Gets the data of one layer of a Seurat assay
#' @param assay An assay of a Seurat object, of class \code{Assay5} or
#' \code{Assay}
#' @param layer One of \code{"counts"}, \code{"data"} and \code{"scale.data"}
#' @return Matrix, or \code{NULL} if the assay has no such layer
#' @noRd
.getSeuratLayer <- function(assay, layer) {
  if (.isAssay5(assay)) {
    if (!layer %in% SeuratObject::Layers(assay)) {
      return(NULL)
    }
    # Read the slot first, since LayerData() fails for an emptied layer
    if (length(assay@layers[[layer]]) == 0) {
      return(NULL)
    }
    return(SeuratObject::LayerData(assay, layer = layer))
  }
  mat <- methods::slot(assay, layer)
  # The older class has an empty matrix, or one NA without names, instead
  if (is.null(rownames(mat)) || length(mat) == 0) {
    return(NULL)
  }
  mat
}

#' .selectSeuratAssay
#' Checks the choice of the Seurat assay to convert
#' @param seuratObject Seurat object
#' @param useAssay Name of an assay, or \code{NULL} for the default
#' @return Name of the assay to convert
#' @noRd
.selectSeuratAssay <- function(seuratObject, useAssay = NULL) {
  available <- names(seuratObject@assays)
  if (is.null(useAssay)) {
    useAssay <- if ("RNA" %in% available) "RNA" else available[1]
  } else if (!isTRUE(useAssay %in% available)) {
    stop("'useAssay' must be one assay of the Seurat object, but '",
         paste(useAssay, collapse = ", "), "' is not. Available assays: ",
         paste(available, collapse = ", "))
  }
  if (.isAssay5(seuratObject[[useAssay]])) {
    # The layers of a split assay are named "counts.<group>"
    layers <- SeuratObject::Layers(seuratObject[[useAssay]])
    for (layer in setdiff(c("counts", "data", "scale.data"), layers)) {
      if (any(startsWith(layers, paste0(layer, ".")))) {
        stop("The layers of the Seurat assay '", useAssay, "' are split. Run ",
             "Seurat's JoinLayers() on the object first.")
      }
    }
  }
  others <- setdiff(available, useAssay)
  if (length(others) > 0) {
    message("Converting the Seurat assay '", useAssay, "'. Left out: '",
            paste(others, collapse = "', '"), "'. Use 'useAssay' to choose ",
            "another one.")
  }
  useAssay
}

#' .useAsRNAAssay
#' Makes one assay the "RNA" assay of a Seurat object, since the other
#' functions only use an assay of that name
#' @param seuratObject Seurat object
#' @param useAssay Name of the assay
#' @return Seurat object with the same cell data and reductions
#' @noRd
.useAsRNAAssay <- function(seuratObject, useAssay) {
  result <- seuratObject
  if (useAssay != "RNA") {
    seuratAssay <- seuratObject[[useAssay]]
    counts <- .getSeuratLayer(seuratAssay, "counts")
    result <- Seurat::CreateSeuratObject(counts = counts)
    result@meta.data <- seuratObject@meta.data[colnames(counts), ,
                                               drop = FALSE]
    result@reductions <- seuratObject@reductions
    result@commands <- seuratObject@commands
    variableFeatures <- Seurat::VariableFeatures(seuratAssay)
    if (length(variableFeatures) > 0) {
      Seurat::VariableFeatures(result) <- variableFeatures
    }
  }
  Seurat::DefaultAssay(result) <- "RNA"
  # Seurat names the results of later steps after the assay of the reduction
  for (name in names(result@reductions)) {
    result@reductions[[name]]@assay.used <- "RNA"
  }
  result
}

#' convertSeuratToSCE
#' Converts the input seurat object to a sce object
#' @param seuratObject Input Seurat object
#' @param normAssayName Name of assay to store the normalized data. Default
#' \code{"seuratNormData"}.
#' @param scaledAssayName Name of assay to store the scaled data. Default
#' \code{"seuratScaledData"}.
#' @param useAssay Name of the Seurat assay to convert, such as \code{"SCT"} for
#' the results of SCTransform. The counts, normalized data and scaled data all
#' come from this assay, and a message names the assays that are left out.
#' Default \code{NULL} uses \code{"RNA"}, or the first assay if there is none
#' with that name. An assay with split layers has to be joined first with
#' \code{JoinLayers()} from Seurat.
#' @examples
#' data(scExample, package = "singleCellTK")
#' seurat <- convertSCEToSeurat(sce)
#' sce <- convertSeuratToSCE(seurat)
#' @return \code{SingleCellExperiment} output object. The normalized assay and
#' the scaled data are only added if the Seurat object has them.
#' @export
convertSeuratToSCE <-
  function(seuratObject,
           normAssayName = "seuratNormData",
           scaledAssayName = "seuratScaledData",
           useAssay = NULL) {
    if (!methods::is(seuratObject, "Seurat")) {
      stop("'seuratObject' must be a Seurat object, but its class is ",
           class(seuratObject)[1], ".")
    }

    useAssay <- .selectSeuratAssay(seuratObject, useAssay)
    seuratAssay <- seuratObject[[useAssay]]
    countsData <- .getSeuratLayer(seuratAssay, "counts")
    if (is.null(countsData)) {
      stop("The Seurat assay '", useAssay, "' has no counts. Use 'useAssay' ",
           "to choose an assay that has them.")
    }
    inSCE <- SingleCellExperiment(
      assays = list(counts = countsData),
      colData = seuratObject@meta.data[colnames(countsData), , drop = FALSE]
    )
    normData <- .getSeuratLayer(seuratAssay, "data")
    if (!is.null(normData)) {
      assay(inSCE, normAssayName) <- normData
    }
    scaledData <- .getSeuratLayer(seuratAssay, "scale.data")
    if (!is.null(scaledData)) {
      altExp(inSCE, scaledAssayName) <- .addOriginalNames(
        SingleCellExperiment(list(counts = scaledData)), inSCE
      )
    }

    seuratObject <- .useAsRNAAssay(seuratObject, useAssay)
    inSCE <- .addSeuratToMetaDataSCE(inSCE, seuratObject)
    return(inSCE)
  }

#' .matchReduction
#' Limits a stored Seurat reduction to the given cells, in the given order, and
#' its loadings to the given genes. If cells or loadings were removed, this is
#' noted in the reduction for \code{runSeuratJackStraw()}.
#' @param reduction A \code{DimReduc} object
#' @param cells Character vector of cell names, with "-" instead of "_"
#' @param genes Character vector of gene names, as named by Seurat
#' @return The reduction for \code{cells}, or \code{NULL} if it doesn't have
#' all of them
#' @noRd
.matchReduction <- function(reduction, cells, genes) {
  embeddings <- reduction@cell.embeddings
  index <- match(cells, gsub("_", "-", rownames(embeddings)))
  if (anyNA(index)) {
    return(NULL)
  }
  isSubset <- length(cells) < nrow(embeddings)
  embeddings <- embeddings[index, , drop = FALSE]
  rownames(embeddings) <- cells
  reduction@cell.embeddings <- embeddings
  for (name in c("feature.loadings", "feature.loadings.projected")) {
    loadings <- methods::slot(reduction, name)
    isPresent <- rownames(loadings) %in% genes
    if (!all(isPresent)) {
      methods::slot(reduction, name) <- loadings[isPresent, , drop = FALSE]
      isSubset <- TRUE
    }
  }
  if (isSubset) {
    reduction@misc$isSubset <- TRUE
  }
  reduction
}

#' convertSCEToSeurat
#' Converts sce object to seurat while retaining all assays and metadata
#' @param inSCE A \code{SingleCellExperiment} object to convert to a Seurat
#'  object.
#' @param countsAssay Which assay to use from sce object for raw counts. This
#'  can also be the name of an \code{altExp} that has all genes of the object.
#'  Default \code{NULL}, which uses the first assay.
#' @param normAssay Which assay to use from sce object for normalized data. This
#'  can also be the name of an \code{altExp}. If it doesn't have all genes of
#'  the object, a warning is given and the counts are normalized instead. Default
#'  \code{NULL}, which also normalizes the counts.
#' @param scaledAssay Which assay to use from sce object for scaled data. This
#'  can also be the name of an \code{altExp}, which may have only some of the
#'  genes. Default \code{NULL}. In each of these three arguments, genes of an
#'  \code{altExp} that the object doesn't have, for example because they were
#'  removed, are left out with a warning.
#' @param copyColData Boolean. Whether copy 'colData' of SCE object to
#'  the 'meta.data' of Seurat object. Default \code{FALSE}.
#' @param copyReducedDim Boolean. Whether copy 'reducedDims' of the SCE
#'  object to the 'reductions' of Seurat object. Default \code{FALSE}.
#' @param copyDecontX Boolean. Whether copy 'decontXcounts' assay of the
#'  SCE object to the 'assays' of Seurat object. Default \code{TRUE}.
#' @param pcaReducedDim Specify a character value indicating the name of
#'  the reducedDim to store as default pca computation in the output seurat
#'  object. Default is \code{NULL} which will not store any reducedDim as the
#'  default pca. This will only work when \code{copyReducedDim} parameter is
#'  set to \code{TRUE}.
#' @param icaReducedDim Specify a character value indicating the name of
#'  the reducedDim to store as default ica computation in the output seurat
#'  object. Default is \code{NULL} which will not store any reducedDim as the
#'  default ica. This will only work when \code{copyReducedDim} parameter is
#'  set to \code{TRUE}.
#' @param tsneReducedDim Specify a character value indicating the name of
#'  the reducedDim to store as default tsne computation in the output seurat
#'  object. Default is \code{NULL} which will not store any reducedDim as the
#'  default tsne. This will only work when \code{copyReducedDim} parameter is
#'  set to \code{TRUE}.
#' @param umapReducedDim Specify a character value indicating the name of
#'  the reducedDim to store as default umap computation in the output seurat
#'  object. Default is \code{NULL} which will not store any reducedDim as the
#'  default umap. This will only work when \code{copyReducedDim} parameter is
#'  set to \code{TRUE}.
#' @examples
#' data(scExample, package = "singleCellTK")
#' seurat <- convertSCEToSeurat(sce)
#' @return Updated seurat object that contains all data from the input sce
#' object
#' @export
#' @importFrom SummarizedExperiment assay assays
#' @importFrom utils packageVersion
convertSCEToSeurat <-
  function(inSCE,
           countsAssay = NULL,
           normAssay = NULL,
           scaledAssay = NULL,
           copyColData = FALSE,
           copyReducedDim = FALSE,
           copyDecontX = FALSE,
           pcaReducedDim = NULL,
           icaReducedDim = NULL,
           tsneReducedDim = NULL,
           umapReducedDim = NULL) {
    .checkSCEValidity(inSCE)

    # Get the input first, so that a wrong name is reported before any work
    input <- lapply(list(counts = countsAssay, norm = normAssay,
                         scaled = scaledAssay), function(name) {
      if (!is.null(name)) .getSeuratInput(inSCE, name)
    })
    for (name in c("counts", "scaled")) {
      if (!is.null(input[[name]]$problem)) {
        stop(input[[name]]$problem)
      }
    }
    if (!is.null(countsAssay)) {
      missingGenes <- nrow(inSCE) - length(input$counts$genes)
      if (missingGenes > 0) {
        stop("The altExp '", countsAssay, "' can't be used for 'countsAssay', ",
             "because it lacks ", missingGenes, " of the ", nrow(inSCE),
             " genes of the object.")
      }
    }
    if (!is.null(normAssay) && length(input$norm$genes) < nrow(inSCE)) {
      problem <- input$norm$problem
      if (is.null(problem)) {
        problem <- paste0("The altExp '", normAssay, "' has only ",
                          length(input$norm$genes), " of the ", nrow(inSCE),
                          " genes of the object.")
      }
      warning(problem, " Its values are not used as normalized data. The ",
              "counts are normalized with Seurat's default settings instead.",
              call. = FALSE)
      input["norm"] <- list(NULL)
    }
    altExpNames <- list(counts = countsAssay, norm = normAssay,
                        scaled = scaledAssay)
    for (name in names(input)) {
      unknown <- input[[name]]$unknown
      if (length(unknown) == 0) next
      if (length(input[[name]]$genes) == 0) {
        stop("The altExp '", altExpNames[[name]], "' has no gene of the ",
             "object. It has: ", .listGenes(unknown))
      }
      warning("The altExp '", altExpNames[[name]], "' has ", length(unknown),
              " gene(s) that the object doesn't have. They are left out: ",
              .listGenes(unknown), call. = FALSE)
    }
    if (!is.null(pcaReducedDim) &&
        !(pcaReducedDim %in% reducedDimNames(inSCE))) {
      stop(paste0(
        "'",
        pcaReducedDim,
        "' not found in the list of reducedDims: ",
        paste(reducedDimNames(inSCE), collapse = ",")
      ))
    }
    if (!is.null(icaReducedDim) &&
        !(icaReducedDim %in% reducedDimNames(inSCE))) {
      stop(paste0(
        "'",
        icaReducedDim,
        "' not found in the list of reducedDims: ",
        paste(reducedDimNames(inSCE), collapse = ",")
      ))
    }
    if (!is.null(tsneReducedDim) &&
        !(tsneReducedDim %in% reducedDimNames(inSCE))) {
      stop(paste0(
        "'",
        tsneReducedDim,
        "' not found in the list of reducedDims: ",
        paste(reducedDimNames(inSCE), collapse = ",")
      ))
    }
    if (!is.null(umapReducedDim) &&
        !(umapReducedDim %in% reducedDimNames(inSCE))) {
      stop(paste0(
        "'",
        umapReducedDim,
        "' not found in the list of reducedDims: ",
        paste(reducedDimNames(inSCE), collapse = ",")
      ))
    }

    # Seurat has a particular way of modifying row/colnames
    # Save row/colnames in metadata
    seuratRowNames <- .seuratGeneNames(inSCE)
    seuratColNames <- gsub("_", "-", colnames(inSCE))
    inSCE@metadata$seurat$colNames <- seuratColNames
    inSCE@metadata$seurat$rowNames <- seuratRowNames

    # Create Seurat object and Set counts assay
    # If no counts assay is supplied, the first assay is used
    if (!is.null(input$counts)) {
      temp <- .convertToMatrix(input$counts$mat)
    } else {
      temp <- .convertToMatrix(assays(inSCE)[[1]])
    }
    rownames(temp) <- seuratRowNames
    colnames(temp) <- seuratColNames
    seuratObject <- Seurat::CreateSeuratObject(counts = temp)
    isAssay5 <- .isAssay5(seuratObject[["RNA"]])

    # Set normalized assay
    if (!is.null(input$norm)) {
      tempMatrix <- .convertToMatrix(input$norm$mat)
      if (inherits(tempMatrix, "dgeMatrix")) {
        tempMatrix <- methods::as(tempMatrix, "CsparseMatrix")
      }
      rownames(tempMatrix) <- seuratRowNames
      colnames(tempMatrix) <- seuratColNames
    } else {
      # An older assay would keep raw counts as its normalized data
      tempMatrix <- Seurat::NormalizeData(
        Seurat::GetAssayData(seuratObject[["RNA"]], "counts"),
        verbose = FALSE
      )
      rownames(tempMatrix) <- seuratRowNames
      colnames(tempMatrix) <- seuratColNames
    }
    if (isAssay5) {
      seuratObject[["RNA"]]$data <- tempMatrix
    } else {
      seuratObject@assays$RNA@data <- tempMatrix
    }

    # Set Scaled Assay
    if (!is.null(input$scaled)) {
      tempMatrix <- as.matrix(input$scaled$mat)
      rownames(tempMatrix) <- seuratRowNames[input$scaled$genes]
      colnames(tempMatrix) <- seuratColNames

      if (isAssay5) {
        seuratObject[["RNA"]]$scale.data  <- tempMatrix
      }
      else{
        seuratObject@assays$RNA@scale.data <- tempMatrix
      }
    }

    # Restore the results of earlier steps. The stored object can have another
    # assay class than the new one, for example after reading a saved object.
    stored <- inSCE@metadata$seurat$obj
    if (!is.null(stored)) {
      isStoredAssay5 <- .isAssay5(stored@assays$RNA)
      # The cells can be a subset of the stored ones, or in another order
      cells <- colnames(seuratObject)
      for (name in c("pca", "ica", "tsne", "umap")) {
        if (!is.null(stored@reductions[[name]])) {
          seuratObject@reductions[[name]] <-
            .matchReduction(stored@reductions[[name]], cells,
                            rownames(seuratObject))
        }
      }
      # The new object has the totals of the current genes
      isTotal <- colnames(stored@meta.data) %in% c("nCount_RNA",
                                                   "nFeature_RNA")
      storedMetaData <- stored@meta.data[, !isTotal, drop = FALSE]
      storedCells <- gsub("_", "-", rownames(storedMetaData))
      if (any(cells %in% storedCells)) {
        storedMetaData <- storedMetaData[match(cells, storedCells), ,
                                         drop = FALSE]
        rownames(storedMetaData) <- cells
        seuratObject <- SeuratObject::AddMetaData(seuratObject, storedMetaData)
      }
      seuratObject@commands <- stored@commands
    }
    # Set colData from inSCE object if required
    if (!is.null(colData(inSCE)) && copyColData) {
      seuratObject@meta.data <-
        cbind(seuratObject@meta.data, colData(inSCE))
      #seuratObject <- SeuratObject::AddMetaData(seuratObject, colData(inSCE))
    }

    # Set additional reducedDims from inSCE object if required
    if (length(SingleCellExperiment::reducedDims(inSCE)) > 0 &&
        copyReducedDim) {
      for (redc in SingleCellExperiment::reducedDimNames(inSCE)) {
        reDim <- SingleCellExperiment::reducedDim(inSCE, redc)
        colnames(reDim) <-
          paste0(redc, "_", seq_len(ncol(reDim))) #length(colnames(reDim)))
        rownames(reDim) <- gsub('_', '-', rownames(reDim))
        key <-  gsub('_', '', redc)
        seuratObject@reductions[[redc]] <-
          Seurat::CreateDimReducObject(embeddings = reDim,
                                       key = paste0(key, "_"),
                                       assay = "RNA")
      }

      availReducedDims <- c("pca", "ica", "tsne", "umap")
      for (i in availReducedDims) {
        if (!is.null(eval(parse(text = paste0(
          i, "ReducedDim"
        ))))) {
          seuratObject@reductions[[i]] <-
            seuratObject@reductions[[eval(parse(text = paste0(i, "ReducedDim")))]]
          seuratObject@reductions[[eval(parse(text = paste0(i, "ReducedDim")))]] <-
            NULL
          p <- paste0(
            i, "ReducedDim"
          )
          message(
            "'",
            eval(parse(text = p)),
            "' reducedDim from input SCE object saved to the default ",
            i,
            " slot of seurat object."
          )
        }
      }
    }

    # Set row data
    if (isAssay5) {
      seuratObject@assays$RNA@meta.data <- as.data.frame(rowData(inSCE))
    } else {
      featureData <- as.data.frame(rowData(inSCE))
      rownames(featureData) <- rownames(seuratObject@assays$RNA)
      seuratObject@assays$RNA@meta.features <- featureData
    }
    # rowData holds the variable features only if both assays are an Assay5 and
    # they were selected with this package, not before convertSeuratToSCE()
    if (!is.null(stored) &&
          (!(isAssay5 && isStoredAssay5) ||
             length(Seurat::VariableFeatures(seuratObject)) == 0)) {
      variableFeatures <- getSeuratVariableFeatures(inSCE)
      if (length(variableFeatures) > 0) {
        Seurat::VariableFeatures(seuratObject) <- variableFeatures
      }
    }

    # Set 'decontXCounts' assay to seurat object if required
    if ("decontXcounts" %in% SummarizedExperiment::assayNames(inSCE) &&
        copyDecontX) {
      decontM <- SummarizedExperiment::assay(inSCE, "decontXcounts")
      colnames(decontM) <- colnames(seuratObject)
      rownames(decontM) <- seuratRowNames
      if (isAssay5) {
        # CreateAssayObject and similar were moved to SeuratObject now (added it to suggests)
        seuratObject[["decontXcounts"]] <-
          SeuratObject::CreateAssay5Object(counts = .convertToMatrix(decontM))
      }
      else{
        seuratObject[["decontXcounts"]] <-
          SeuratObject::CreateAssayObject(counts = .convertToMatrix(decontM))
      }

    }

    # Ensuring that colnames from input SCE converted to Seurat object are same in the Seurat metadata slot
    seuratObject@meta.data <- seuratObject@meta.data[colnames(seuratObject),]
    rownames(seuratObject@meta.data) <- colnames(seuratObject)

    return(seuratObject)
  }

#' runSeuratSCTransform
#' Runs the \link[Seurat]{SCTransform} function to transform/normalize the input
#' data
#' @details The output assay is the \code{data} layer of Seurat's SCTransform
#' assay: the log1p of the counts after correction for sequencing depth.
#' SCTransform drops genes that are found in fewer than 5 cells. These genes
#' are kept in the output with a value of 0 in every cell, and a message says
#' how many there are.
#' @param inSCE Input SingleCellExperiment object
#' @param normAssayName Name for the output data assay. Default
#' \code{"SCTCounts"}.
#' @param useAssay Name for the input data assay. Default \code{"counts"}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @return Updated SingleCellExperiment object containing the transformed data
#' in the assay \code{normAssayName}
#' @export
#' @examples
#' data("mouseBrainSubsetSCE", package = "singleCellTK")
#' mouseBrainSubsetSCE <- runSeuratSCTransform(mouseBrainSubsetSCE)
runSeuratSCTransform <- function(inSCE,
                                 normAssayName = "SCTCounts",
                                 useAssay = "counts",
                                 verbose = TRUE) {
  inSCE <- .removeOldSCTCounts(inSCE, normAssayName)
  seuratObject <- base::suppressWarnings(
    Seurat::SCTransform(
      object = convertSCEToSeurat(inSCE, useAssay),
      assay = "RNA",
      new.assay.name = "SCTransform",
      verbose = verbose
    )
  )
  inSCE <-
    .updateAssaySCE(
      inSCE = inSCE,
      seuratObject = seuratObject,
      assaySlotSCE = normAssayName,
      seuratDataSlot = "data",
      seuratAssaySlot = "SCTransform"
    )
  inSCE <- expSetDataTag(inSCE = inSCE,
                         assayType = "normalized",
                         assays = normAssayName)
  return(inSCE)
}


#' .seuratInvalidate
#' Removes seurat data from the input SingleCellExperiment object specified by
#' the task in the Seurat workflow.
#' @param inSCE Input \code{SingleCellExperiment} object to remove Seurat data
#' from.
#' @param scaleData Remove scaled data from seurat. Default \code{TRUE}.
#' @param varFeatures Remove variable features from seurat. Default \code{TRUE}.
#' @param PCA Remove PCA from seurat. Default \code{TRUE}.
#' @param ICA Remove ICA from seurat. Default \code{TRUE}.
#' @param tSNE Remove tSNE from seurat. Default \code{TRUE}.
#' @param UMAP Remove UMAP from seurat. Default \code{TRUE}.
#' @param clusters Remove clusters from seurat. Default \code{TRUE}.
#' @return Updated SingleCellExperiment object containing the Seurat object in
#' the metadata slot with the data removed
#' @importFrom SummarizedExperiment assay<-
#' @noRd
.seuratInvalidate <-
  function(inSCE,
           scaleData = TRUE,
           varFeatures = TRUE,
           PCA = TRUE,
           ICA = TRUE,
           tSNE = TRUE,
           UMAP = TRUE,
           clusters = TRUE) {

    if (scaleData) {
      altExp(inSCE, "seuratScaledData") <- NULL
    }

    if(methods::is(inSCE@metadata$seurat$obj, "list")){
      if (varFeatures) {
        inSCE@metadata$seurat$obj$RNA$"var.features" <- NULL
        inSCE@metadata$seurat$obj$RNA$meta.features <-
          data.frame(row.names = .seuratGeneNames(inSCE))
        #inSCE@metadata$seurat$heatmap_pca <- NULL
      }
      if (PCA) {
        inSCE@metadata$seurat$obj@reductions$pca <- NULL
      }
      if (ICA) {
        inSCE@metadata$seurat$obj@reductions$ica <- NULL
      }
      if (tSNE) {
        inSCE@metadata$seurat$obj@reductions$tsne <- NULL
      }
      if (UMAP) {
        inSCE@metadata$seurat$obj@reductions$umap <- NULL
      }
      if (clusters) {
        inSCE@metadata$seurat$obj$meta.data$seurat_clusters <- NULL
      }
    }
    if(methods::is(inSCE@metadata$seurat$obj, "Seurat")) {
      if (varFeatures) {
        if (.isAssay5(inSCE@metadata$seurat$obj@assays$RNA)) {
          #methods::slot(inSCE@metadata$seurat$obj, "assays")[["RNA"]]@meta.data$var.features <-
          #  logical()
          methods::slot(inSCE@metadata$seurat$obj, "assays")[["RNA"]]@meta.data <-
          data.frame(row.names = .seuratGeneNames(inSCE))
        }
        else {
          methods::slot(inSCE@metadata$seurat$obj, "assays")[["RNA"]]@var.features <-
            logical()
          methods::slot(inSCE@metadata$seurat$obj, "assays")[["RNA"]]@meta.features <-
            data.frame(row.names = .seuratGeneNames(inSCE))
        }
        inSCE@metadata$seurat$heatmap_pca <- NULL
      }
      if (PCA) {
        inSCE@metadata$seurat$obj@reductions$pca <- NULL
      }
      if (ICA) {
        inSCE@metadata$seurat$obj@reductions$ica <- NULL
      }
      if (tSNE) {
        inSCE@metadata$seurat$obj@reductions$tsne <- NULL
      }
      if (UMAP) {
        inSCE@metadata$seurat$obj@reductions$umap <- NULL
      }
      if (clusters) {
        inSCE@metadata$seurat$obj@meta.data$seurat_clusters <- NULL
      }

    }

    return(inSCE)
  }


#' runSeuratIntegration
#' A wrapper function to Seurat Batch-Correction/Integration workflow.
#' @param inSCE Input \code{SingleCellExperiment} object that contains the assay
#' to batch-correct.
#' @param useAssay Assay to batch-correct.
#' @param batch Batch variable from \code{colData} slot of
#' \code{SingleCellExperiment} object.
#' @param newAssayName Assay name for the batch-corrected output assay.
#' @param kAnchor Number of neighbours to use for finding the anchors in the
#' \link[Seurat]{FindIntegrationAnchors} function.
#' @param kFilter Number of neighbours to use for filtering the anchors in the
#' \link[Seurat]{FindIntegrationAnchors} function.
#' @param kWeight Number of neighbours to use when weigthing the anchors in the
#' \link[Seurat]{IntegrateData} function.
#' @param ndims Dimensions to use. One number n means the dimensions 1 to n, and
#' a vector such as \code{2:10} means exactly those dimensions. Default
#' \code{10}.
#'
#' @return A \code{SingleCellExperiment} object that contains the
#' batch-corrected assay inside the \code{altExp} slot of the object
#' @export
runSeuratIntegration <- function(inSCE,
                                 useAssay = "counts",
                                 batch,
                                 newAssayName = "SeuratIntegratedAssay",
                                 kAnchor,
                                 kFilter,
                                 kWeight,
                                 ndims = 10) {
  if (!useAssay %in% SummarizedExperiment::assayNames(inSCE)) {
    p <- paste(useAssay, "not found in the input object assays")
    stop(p)
  }
  if (is.null(batch)) {
    stop("batch variable must be provided for batch-correction")
  }
  if (kAnchor == 0 || kFilter == 0 || kWeight == 0) {
    stop("kAnchor, kFilter or kWeight cannot be zero. Please input correct ",
         "parameters.")
  }

  dims <- .getDims(ndims, argName = "ndims")

  #create seurat object
  seuratObject <- convertSCEToSeurat(inSCE, useAssay)
  rownames(seuratObject@meta.data) <- gsub("_", "-",
                                           rownames(seuratObject@meta.data))
  seuratObject@meta.data <-
    cbind(seuratObject@meta.data, colData(inSCE))

  #split seurat object by batch variable
  seurat.list <- Seurat::SplitObject(seuratObject, split.by = batch)
  seurat.list <-
    seurat.list[c(unique(seuratObject@meta.data[[batch]]))]

  #find anchors
  seurat.anchors <-
    Seurat::FindIntegrationAnchors(
      object.list = seurat.list,
      dims = dims,
      k.anchor = kAnchor,
      k.filter = kFilter
    )
  seurat.integrated <-
    Seurat::IntegrateData(anchorset = seurat.anchors,
                          dims = dims,
                          k.weight = kWeight)
  
  #store results back in altExp slot of sce object
  if (packageVersion("SeuratObject")$major >= 5) {
    
    # Access assay data with "layer" parameter in v5 and above
    altExp(inSCE, newAssayName) <-
      SingleCellExperiment(list(
        counts = Seurat::GetAssayData(seurat.integrated@assays$integrated, layer = "data")
      ))
  } else {
    
    # Access assay data with "slot" parameter in v4 and below
    altExp(inSCE, newAssayName) <-
      SingleCellExperiment(list(
        counts = Seurat::GetAssayData(seurat.integrated@assays$integrated, slot = "data")
      ))    
  }
  
  SummarizedExperiment::assayNames(altExp(inSCE, newAssayName)) <-
    newAssayName
  # remove this if counts in above line set to altExp
  altExp(inSCE, newAssayName) <-
    .addOriginalNames(altExp(inSCE, newAssayName), inSCE)

  # store back colData from sce into the altExp slot
  colData(altExp(inSCE, newAssayName)) <- colData(inSCE)

  #counts <- assay(altExp(inSCE, newAssayName), "altExp")
  # remove NA values from counts and replace with zero so can be used properly
  # by dgCMatrix
  counts <- assay(altExp(inSCE, newAssayName), newAssayName)
  counts[is.na(counts)] <- 0

  #store back counts
  #assay(altExp(inSCE, newAssayName), "altExp") <- counts
  assay(altExp(inSCE, newAssayName), newAssayName) <- counts

  return(inSCE)
}

#' runSeuratFindMarkers
#'
#' @param inSCE Input \code{SingleCellExperiment} object.
#' @param cells1 A \code{list} of sample names included in group1.
#' @param cells2 A \code{list} of sample names included in group2.
#' @param group1 Name of group1.
#' @param group2 Name of group2.
#' @param allGroup Name of all groups.
#' @param conserved Logical value indicating if markers conserved between two
#' groups should be identified. Default is \code{FALSE}.
#' @param test Test to use for DE. Default \code{"wilcox"}.
#' @param onlyPos Logical value indicating if only positive markers should be
#' returned.
#' @param minPCT Numeric value indicating the minimum fraction of min.pct
#'  cells in which genes are detected. Default is \code{0.1}.
#' @param threshUse Numeric value indicating the logFC threshold value on
#'  which on average, at least X-fold difference (log-scale) between the
#'  two groups of cells exists. Default is \code{0.25}.
#' @param verbose Logical value indicating if informative messages should
#'  be displayed. Default is \code{TRUE}.
#' @return A \code{SingleCellExperiment} object that contains marker genes
#' populated in a data.frame stored inside metadata slot.
#' @export
runSeuratFindMarkers <- function(inSCE,
                                 cells1 = NULL,
                                 cells2 = NULL,
                                 group1 = NULL,
                                 group2 = NULL,
                                 allGroup = NULL,
                                 conserved = FALSE,
                                 test = "wilcox",
                                 onlyPos = FALSE,
                                 minPCT = 0.1,
                                 threshUse = 0.25,
                                 verbose = TRUE) {
  seuratObject <- convertSCEToSeurat(inSCE)
  seurat.version <- .getSeuratObjectMajorVersion(seuratObject)
  markerGenes <- NULL
  if (is.null(allGroup)
      && (!is.null(group1) && !is.null(group2))) {
    #convert (_) to (-) as required by Seurat
    cells1 <- .convertToHyphen(cells1)
    cells2 <- .convertToHyphen(cells2)
    if(seurat.version >= 5.0){
      cells1 <- unlist(cells1)
      cells2 <- unlist(cells2)
    }
    Seurat::Idents(seuratObject, cells = cells1) <- group1
    Seurat::Idents(seuratObject, cells = cells2) <- group2
    markerGenes <- NULL
    if (!conserved) {
      markerGenes <- Seurat::FindMarkers(
        object = seuratObject,
        ident.1 = group1,
        ident.2 = group2,
        test.use = test,
        only.pos = onlyPos
      )
    }
    else{
      seuratObject[["groups"]] <- Seurat::Idents(seuratObject)
      markerGenes <- .findConservedMarkers(
        object = seuratObject,
        ident.1 = group1,
        ident.2 = group2,
        grouping.var = "groups",
        test.use = test,
        only.pos = onlyPos,
        cells1 = cells1,
        cells2 = cells2
      )
    }
    markerGenes$cluster1 <- group1
    markerGenes$cluster2 <- group2
    gene.id <- rownames(markerGenes)
    markerGenes <- cbind(gene.id, markerGenes)
  }
  else if (!is.null(allGroup)
           && (is.null(group1) && is.null(group2))) {
    Seurat::Idents(seuratObject,
                   cells = colnames(seuratObject)) <-
      colData(inSCE)[[allGroup]]
    markerGenes <- Seurat::FindAllMarkers(
      seuratObject,
      test.use = test,
      only.pos = onlyPos,
      logfc.threshold = threshUse,
      min.pct = minPCT,
      verbose = verbose
    )
    gene.id <- markerGenes$gene
    markerGenes <- cbind(gene.id, markerGenes)
    markerGenes$gene <- NULL
    # grp <- unique(colData(inSCE)[[allGroup]])
    # clust <- as.integer(unique(Seurat::Idents(seuratObject)))
    # for(i in seq(length(clust))){
    #   levels(markerGenes$cluster)[clust[i]] <- grp[i]
    # }
    colnames(markerGenes)[which(colnames(markerGenes) == "cluster")] <-
      "cluster1"
    markerGenes$cluster2 <- rep("all", nrow(markerGenes))
  }
  else if (is.null(allGroup)
           && (is.null(group1) && is.null(group2))) {
    Seurat::Idents(seuratObject,
                   cells = colnames(seuratObject)) <-
      colData(inSCE)[[S4Vectors::metadata(inSCE)$seurat$clusterName]]
    markerGenes <- Seurat::FindAllMarkers(
      seuratObject,
      test.use = test,
      only.pos = onlyPos,
      logfc.threshold = threshUse,
      min.pct = minPCT,
      verbose = verbose
    )
    gene.id <- markerGenes$gene
    markerGenes <- cbind(gene.id, markerGenes)
    markerGenes$gene <- NULL
    # grp <- unique(colData(inSCE)[[S4Vectors::metadata(inSCE)$seurat$clusterName]])
    # clust <- as.integer(unique(Seurat::Idents(seuratObject)))
    # for(i in seq(length(clust))){
    #   levels(markerGenes$cluster)[clust[i]] <- grp[i]
    # }
  }
  rownames(markerGenes) <- NULL
  S4Vectors::metadata(inSCE)$seuratMarkers <- markerGenes
  return(inSCE)
}

#' Compute and plot visualizations for marker genes
#'
#' @param inSCE Input \code{SingleCellExperiment} object.
#' @param useAssay Specify the name of the assay that will be scaled by this
#'  function.
#' @param plotType Specify the type of the plot to compute. Options are limited
#' to "ridge", "violin", "feature", "dot" and "heatmap".
#' @param features Specify the features to compute the plot against. Genes can
#' have the names of \code{inSCE} or those that Seurat uses, with "-" instead of
#' "_" and "|".
#' @param groupVariable Specify the column name from the colData slot that
#' should be used as grouping variable.
#'  Default is \code{NULL}.
#' @param reducedDimName Specify the name of the dimensional reduction to be used.
#' Default is "seuratNormData".
#' @param splitBy Specify the column name from the colData slot that should be
#' used to split samples.
#'  Default is \code{NULL}.
#' @param reducedDimName saved dimension reduction name in the
#' SingleCellExperiment object. Default \code{seuratUMAP}.
#' @param cols Specify two colors to form a gradient between. Default is
#' \code{c("lightgrey", "blue")}.
#' @param ncol Visualizations will be adjusted in "ncol" number of columns.
#'  Default is \code{1}.
#' @param combine A logical value that indicates if the plots should be combined
#'  together into a single plot if \code{TRUE}, else if \code{FALSE} returns
#'  separate ggplot objects for each feature. Only works when \code{plotType}
#'  parameter is \code{"feature"}, \code{"violin"} or \code{"ridge"}. For
#'  \code{"heatmap"} and \code{"dot"}, plots for all features are always
#'  combined into a single plot. Default \code{FALSE}.
#' @return Plot object
#' @export
plotSeuratGenes <- function(inSCE,
                            useAssay = "seuratNormData",
                            plotType,
                            features,
                            groupVariable = NULL,
                            reducedDimName = "seuratUMAP",
                            splitBy = NULL,
                            cols = c("lightgrey", "blue"),
                            ncol = 1,
                            combine = FALSE) {
    plotType <- match.arg(plotType, c("dot", "feature", "ridge", "heatmap", "violin"))

    #setup seurat object and the corresponding groups
    seuratObject <- convertSCEToSeurat(inSCE, normAssay = useAssay, copyReducedDim = TRUE)
    seurat.version <- .getSeuratObjectMajorVersion(seuratObject)
    features <- .toSeuratFeatures(inSCE, features)

    if(plotType %in% c("dot", "heatmap")){
        if (length(features) == 1) {
            dummyfeature <- setdiff(rownames(seuratObject), features)[1]
            seuratObject <-
                Seurat::ScaleData(seuratObject, features = c(features,dummyfeature))
        }else{
            seuratObject <-
                Seurat::ScaleData(seuratObject, features = features)
        }
    }

    indices <- list()
    cells <- list()
    if(!is.null(groupVariable)){
        groups <- unique(colData(inSCE)[[groupVariable]])
        for (i in seq(length(groups))) {
            indices[[i]] <- which(colData(inSCE)[[groupVariable]] == groups[i],
                                  arr.ind = TRUE)
            cells[[i]] <- colnames(inSCE)[indices[[i]]]
            cells[[i]] <- .convertToHyphen(cells[[i]])
            if(seurat.version >= 5.0){
                cells[[i]] <- unlist(cells[[i]])
            }
            Seurat::Idents(seuratObject, cells = cells[[i]]) <- groups[i]
        }
    }

    if (!is.null(splitBy)) {
        seuratObject[[splitBy]] <- colData(inSCE)[[splitBy]]
    }

    #plot required visualization
    if (plotType == "ridge") {
        return(
            Seurat::RidgePlot(
                seuratObject,
                features = features,
                ncol = ncol,
                combine = combine
            )
        )
    }
    else if (plotType == "violin") {
        return(
            Seurat::VlnPlot(
                seuratObject,
                features = features,
                ncol = ncol,
                split.by = splitBy,
                combine = combine
            )
        )
    }
    else if (plotType == "feature") {
        return(
            Seurat::FeaturePlot(
                seuratObject,
                features = features,
                cols = cols,
                ncol = ncol,
                split.by = splitBy,
                combine = combine,
                reduction = reducedDimName
            )
        )
    }
    else if (plotType == "dot") {
        return(Seurat::DotPlot(
            seuratObject,
            features = unique(features),
            split.by = splitBy
        ))
    }
    else if (plotType == "heatmap") {
        return(Seurat::DoHeatmap(seuratObject, features = features))
    }
}


.findConservedMarkers <- function(object,
                                  ident.1,
                                  ident.2,
                                  grouping.var = "groups",
                                  test.use,
                                  only.pos,
                                  cells1,
                                  cells2) {
  meta.method <- metap::minimump
  verbose <- TRUE
  slot <- "data"
  assay <- "RNA"
  marker.test <- list()

  object.var <-
    Seurat::FetchData(object = object, vars = grouping.var)
  levels.split <- names(x = sort(x = table(object.var[, 1])))
  num.groups <- length(levels.split)

  marker.test[[1]] <- Seurat::FindMarkers(
    object = object,
    assay = assay,
    slot = slot,
    ident.1 = levels.split[1],
    ident.2 = levels.split[2],
  )

  marker.test[[2]] <- Seurat::FindMarkers(
    object = object,
    assay = assay,
    slot = slot,
    ident.1 = levels.split[2],
    ident.2 = levels.split[3],
  )

  marker.test[[3]] <- Seurat::FindMarkers(
    object = object,
    assay = assay,
    slot = slot,
    ident.1 = levels.split[3],
    ident.2 = levels.split[1],
  )

  names(x = marker.test)[1] <- levels.split[1]
  names(x = marker.test)[2] <- levels.split[2]
  names(x = marker.test)[3] <- levels.split[3]

  marker.test <- Filter(f = Negate(f = is.null), x = marker.test)
  genes.conserved <- Reduce(f = intersect,
                            x = lapply(
                              X = marker.test,
                              FUN = function(x) {
                                return(rownames(x = x))
                              }
                            ))
  markers.conserved <- list()
  for (i in seq_len(length(x = marker.test))) {
    markers.conserved[[i]] <- marker.test[[i]][genes.conserved,]
    colnames(x = markers.conserved[[i]]) <- paste(names(x = marker.test)[i],
                                                  colnames(x = markers.conserved[[i]]),
                                                  sep = "_")
  }
  markers.combined <- Reduce(cbind, markers.conserved)
  pval.codes <-
    colnames(x = markers.combined)[grepl(pattern = "*_p_val$", x = colnames(x = markers.combined))]
  if (length(x = pval.codes) > 1) {
    markers.combined$max_pval <- apply(X = markers.combined[, pval.codes, drop = FALSE],
                                       MARGIN = 1,
                                       FUN = max)
    combined.pval <- data.frame(cp = apply(
      X = markers.combined[, pval.codes, drop = FALSE],
      MARGIN = 1,
      FUN = function(x) {
        return(meta.method(x)$p)
      }
    ))
    meta.method.name <- as.character(x = formals()$meta.method)
    if (length(x = meta.method.name) == 3) {
      meta.method.name <- meta.method.name[3]
    }
    colnames(x = combined.pval) <-
      paste0(meta.method.name, "_p_val")
    markers.combined <- cbind(markers.combined, combined.pval)
    markers.combined <-
      markers.combined[order(markers.combined[, paste0(meta.method.name, "_p_val")]),]
  }
  lfcCol <-
    colnames(markers.combined)[grep(paste0(ident.1, "_avg"), colnames(markers.combined))]
  markers.combined <- markers.combined[, c(
    paste0(ident.1, "_p_val"),
    lfcCol,
    paste0(ident.1, "_pct.1"),
    paste0(ident.1, "_pct.2"),
    paste0("_p_val")
  )]
  colnames(markers.combined) <- gsub(
    pattern = paste0(ident.1, "_"),
    replacement = "",
    x = colnames(markers.combined)
  )
  colnames(markers.combined) <-
    c(colnames(markers.combined)[-length(colnames(markers.combined))], "p_val_adj")
  return(markers.combined)
}

#' Get variable feature names after running runSeuratFindHVG function
#'
#' @param inSCE Input \code{SingleCellExperiment} object.
#'
#' @return A character vector of the variable features that are still in
#' \code{inSCE}, as named by Seurat (with "-" instead of "_" or "|"), or
#' \code{NULL} if there are none.
#' @export
getSeuratVariableFeatures <- function(inSCE) {
  obj <- S4Vectors::metadata(inSCE)$seurat$obj
  result <- NULL
  if (!is.null(obj)) {
    if(methods::is(obj, "list")) {
      result <- obj$RNA$var.features
    }
    if (methods::is(obj, "Seurat")) {
      result <- Seurat::VariableFeatures(obj)
    }
  }
  # Leave out genes that were removed since
  result <- result[result %in% .seuratGeneNames(inSCE)]
  if (length(result) == 0) {
    result <- NULL
  }
  return(result)
}
