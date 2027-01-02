.constructSCE <- function(
    matrices,
    features,
    barcodes,
    metadata,
    reducedDims) {
  
  sce <- SingleCellExperiment::SingleCellExperiment(assays = matrices)
  SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(features,
                                                             check.names = FALSE)
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(barcodes,
                                                             check.names = FALSE)
  S4Vectors::metadata(sce) <- metadata
  SingleCellExperiment::reducedDims(sce) <- reducedDims
  return(sce)
}

.getDimUnion <- function(dataList){
  Row <- lapply(dataList, function(x) {rownames(x)})
  RowUnion <- base::Reduce(union, Row)
  Col <- lapply(dataList, function(x) {colnames(x)})
  ColUnion <- base::Reduce(union, Col)
  return(list(RowUnion, ColUnion))
}

.getMatUnion <- function(dimsList, x,
                         combineRow, combineCol,
                         sparse = FALSE,
                         fill = c("NA", "0")){
  row <- dimsList[[1]]
  col <- dimsList[[2]]
  matOrigin <- x
  fill <- match.arg(fill)
  if (fill == "0") {
    fill <- 0
  } else {
    fill <- NA
  }
  
  ### combine row
  if (isTRUE(combineRow) & (!is.null(row))) {
    missRow <- row[!row %in% rownames(x)]
    missMat <- Matrix::Matrix(fill, nrow = length(missRow), ncol = ncol(matOrigin),
                              dimnames = list(missRow, colnames(matOrigin)))
    if (!isTRUE(sparse)) {
      missMat <- as.matrix(missMat)
    }
    
    mat <- rbind(matOrigin, missMat)
    if (anyDuplicated(rownames(mat))) {
      mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
    }
    matOrigin <- mat[row, , drop = FALSE]
  }
  
  ### combine cols
  if (isTRUE(combineCol) & (!is.null(col))) {
    missCol <- col[!col %in% colnames(x)]
    missMat <- Matrix::Matrix(fill, nrow = nrow(matOrigin), ncol = length(missCol),
                              dimnames = list(rownames(matOrigin), missCol))
    if (!isTRUE(sparse)) {
      missMat <- as.matrix(missMat)
    }
    
    mat <- cbind(matOrigin, missMat)
    if (anyDuplicated(colnames(mat))) {
      mat <- mat[, !duplicated(colnames(mat)), drop = FALSE]
    }
    matOrigin <- mat[, col, drop = FALSE]
  }
  return(matOrigin)
}


# A data.frame for merge(), with the same column names (such as "cell type").
# merge() needs them to be unique, so repeated ones get a number.
.toMergeTable <- function(x) {
  x <- as.data.frame(x, optional = TRUE)
  names(x) <- make.unique(names(x))
  x
}

# Merge the tables of all objects, keeping every row. Without `by`, the tables
# are merged by `id` and by all columns that they share.
.mergeTables <- function(tables, id, by = NULL) {
  Reduce(function(x, y) {
    shared <- if (is.null(by)) intersect(names(x), names(y)) else by
    res <- merge(x, y, by = unique(c(id, shared)), all = TRUE)
    names(res) <- make.unique(names(res))
    res
  }, lapply(tables, .toMergeTable))
}

.mergeRowDataSCE <- function(sce.list, by.r) {
  # merge() sorts the rows, so each object's order is kept in its own column
  positions <- paste0(".combineSCEPosition", seq_along(sce.list))
  feList <- lapply(seq_along(sce.list), function(i) {
    rw <- SummarizedExperiment::rowData(sce.list[[i]])
    # For a repeated gene, the first row is used, as in the assays
    rw <- rw[!duplicated(rownames(rw)), , drop = FALSE]
    rw[["rownames"]] <- rownames(rw)
    rw[[positions[i]]] <- seq_len(nrow(rw))
    rw
  })
  allGenes <- unique(unlist(lapply(feList, rownames)))
  unionFe <- .mergeTables(feList, id = "rownames", by = by.r)

  if (nrow(unionFe) == length(allGenes)) {
    newFe <- unionFe[match(allGenes, unionFe$rownames), , drop = FALSE]
  } else {
    warning("Conflicts were found when merging two rowData. Each was resolved ",
            "by choosing the value of the first object that has one. To avoid ",
            "conflicts, please use the 'by.r' argument to specify columns in ",
            "rowData that do not have conflicts between the objects.")
    # A gene with conflicts has several rows. Sort them by object, and take the
    # first value of each column that isn't missing.
    unionFe <- unionFe[do.call(order, unname(as.list(unionFe[positions]))), ,
                       drop = FALSE]
    newFe <- unionFe[match(allGenes, unionFe$rownames), , drop = FALSE]
    for (v in names(unionFe)) {
      found <- which(!is.na(unionFe[[v]]))
      newFe[[v]] <- unionFe[[v]][found][match(allGenes,
                                              unionFe$rownames[found])]
    }
  }
  newFe <- newFe[!names(newFe) %in% positions]
  rownames(newFe) <- allGenes
  S4Vectors::DataFrame(newFe, check.names = FALSE)
}

.isTable <- function(x) length(dim(x)) == 2

# Give one colData column the same form in all objects, so that they can be
# combined. `values` has the column of each object, or NULL if an object doesn't
# have it, and `nCells` their numbers of cells. Matrices and nested DataFrames
# get the union of their columns, matched by name. What is missing becomes NA.
.alignColData <- function(values, nCells, name) {
  present <- values[!vapply(values, is.null, logical(1))]
  template <- present[[1]]
  tables <- vapply(present, .isTable, logical(1))
  frames <- vapply(present, function(x) {
    methods::is(x, "DataFrame") || is.data.frame(x)
  }, logical(1))
  if (length(unique(tables)) > 1 || length(unique(frames)) > 1) {
    stop("The colData variable '", name, "' is a table in some objects, but ",
         "not of the same type in the others. Rename or remove it first.")
  }
  if (!tables[1]) {
    return(Map(function(x, n) {
      if (is.null(x)) template[rep(NA_integer_, n)] else x
    }, values, nCells))
  }
  columns <- lapply(present, colnames)
  if (frames[1]) {
    parts <- lapply(stats::setNames(nm = unique(unlist(columns))), function(v) {
      .alignColData(lapply(values, function(x) x[[v]]), nCells,
                    paste0(name, "$", v))
    })
    return(lapply(seq_along(values), function(i) {
      res <- S4Vectors::make_zero_col_DFrame(nCells[i])
      for (v in names(parts)) res[[v]] <- parts[[v]][[i]]
      res
    }))
  }
  same <- length(unique(columns)) == 1 &&
    length(unique(vapply(present, ncol, integer(1)))) == 1
  unnamed <- vapply(columns, function(x) {
    is.null(x) || anyDuplicated(x) > 0
  }, logical(1))
  if (!same && any(unnamed)) {
    stop("The columns of the colData variable '", name, "' can't be matched ",
         "between the objects, because they don't have unique names.")
  }
  allColumns <- if (same) columns[[1]] else unique(unlist(columns))
  nColumns <- if (same) ncol(template) else length(allColumns)
  Map(function(x, n) {
    if (same && !is.null(x)) return(x)
    res <- matrix(template[NA_integer_], nrow = n, ncol = nColumns,
                  dimnames = list(NULL, allColumns))
    if (!is.null(x)) res[, colnames(x)] <- as.matrix(x)
    res
  }, values, nCells)
}

.mergeColDataSCE <- function(sceList, by.c) {
  # merge() can't handle matrices and nested DataFrames, so they are set apart
  # here and added at the end
  tableNames <- unique(unlist(lapply(sceList, function(x) {
    cD <- SummarizedExperiment::colData(x)
    names(cD)[vapply(as.list(cD), .isTable, logical(1))]
  })))
  by.c <- setdiff(by.c, tableNames)
  if (length(by.c) == 0) by.c <- NULL
  # Different objects can use the same cell names, so cells are told apart by
  # their object and position. Without this, merge() would join their rows.
  cellID <- ".combineSCECellID"
  cellIDs <- lapply(seq_along(sceList), function(i) {
    paste(rep(i, ncol(sceList[[i]])), seq_len(ncol(sceList[[i]])))
  })
  cbList <- lapply(seq_along(sceList), function(i) {
    cD <- SummarizedExperiment::colData(sceList[[i]])
    cD <- cD[, !names(cD) %in% tableNames, drop = FALSE]
    cD[['rownames']] <- rownames(cD)
    cD[[cellID]] <- cellIDs[[i]]
    rownames(cD) <- NULL
    return(cD)
  })
  
  # Merge columns
  unionCb <- .mergeTables(cbList, id = c(cellID, "rownames"), by = by.c)
  # Unlike the data.frame from merge(), this allows repeated row names
  unionCb <- S4Vectors::DataFrame(unionCb, check.names = FALSE)
  newCbList <- list()
  for (i in seq_along(sceList)) {
    cells <- match(cellIDs[[i]], unionCb[[cellID]])
    newCbList[[i]] <- unionCb[cells, names(unionCb) != cellID, drop = FALSE]
    rownames(newCbList[[i]]) <- colnames(sceList[[i]])
  }
  for (v in tableNames) {
    aligned <- .alignColData(lapply(sceList, function(x) x[[v]]),
                             vapply(sceList, ncol, integer(1)), v)
    for (i in seq_along(sceList)) newCbList[[i]][[v]] <- aligned[[i]]
  }
  return(newCbList)
}

# Names for the cells of the combined object. `samples` has the object of each
# cell. Names that occur once are kept, and the others get their object's name.
.getCombinedCellNames <- function(cellNames, samples) {
  shared <- cellNames %in% cellNames[duplicated(cellNames)]
  if (!any(shared)) {
    return(cellNames)
  }
  message("Some cells have the same name. In the combined object, the names ",
          "of these ", sum(shared), " cells start with their object's name, ",
          "such as '", samples[shared][1], "_", cellNames[shared][1], "'.")
  cellNames[shared] <- paste(samples, cellNames, sep = "_")[shared]
  make.unique(cellNames)
}

# Columns of embeddings are matched by name. An embedding without column names
# gets those of the first object whose embedding has names and the same size.
.nameReducedDims <- function(reduceList, dimName, sceNames) {
  hasDim <- which(vapply(reduceList, function(x) dimName %in% names(x),
                         logical(1)))
  sizes <- vapply(reduceList[hasDim], function(x) ncol(x[[dimName]]),
                  integer(1))
  named <- !vapply(reduceList[hasDim], function(x) {
    is.null(colnames(x[[dimName]]))
  }, logical(1))
  if (!any(named)) {
    if (length(unique(sizes)) > 1) {
      stop("The embedding '", dimName, "' has no column names and different ",
           "numbers of columns in the objects (",
           paste0("'", sceNames[hasDim], "': ", sizes, collapse = ", "),
           "), so it can't be combined. Add column names or remove it.")
    }
    return(reduceList)
  }
  for (i in which(!named)) {
    idx <- hasDim[i]
    same <- hasDim[named & sizes == sizes[i]]
    if (length(same) > 0) {
      colnames(reduceList[[idx]][[dimName]]) <-
        colnames(reduceList[[same[1]]][[dimName]])
    } else {
      warning("The embedding '", dimName, "' of '", sceNames[idx], "' has no ",
              "column names, and its number of columns (", sizes[i], ") ",
              "differs from those of the other objects. In the combined ",
              "object, its values are NA.", call. = FALSE)
    }
  }
  reduceList
}

.mergeRedimSCE <- function(sceList, sceNames) {
  ## get reducedDims for each SCE SummarizedExperiment::
  reduceList <- lapply(sceList, SingleCellExperiment::reducedDims)
  ## get every reducedDim exists in at least one SCEs
  UnionReducedDims <- unique(unlist(lapply(sceList, SingleCellExperiment::reducedDimNames)))
  for (dimName in UnionReducedDims) {
    reduceList <- .nameReducedDims(reduceList, dimName, sceNames)
  }

  ## for each reducedDim, get union row/cols
  reducedDims <- list()
  for (reduceDim in UnionReducedDims) {
    x <- lapply(reduceList, function(x) {
      if (reduceDim %in% names(x)) x[[reduceDim]]
    })
    reducedDims[[reduceDim]] <- .getDimUnion(x)
  }
  
  ## Merge reducedDim for each SCE
  redList <- list()
  for (idx in seq_along(sceList)){
    redMat <- reduceList[[idx]]
    
    for (DimName in UnionReducedDims) {
      if (DimName %in% names(redMat)) {
        redMat[[DimName]] <- .getMatUnion(reducedDims[[DimName]], redMat[[DimName]],
                                          combineRow = FALSE, combineCol = TRUE,
                                          sparse = FALSE, fill = "NA")
      } else {
        dimCols <- reducedDims[[DimName]][[2]]
        nDims <- length(dimCols)
        if (is.null(dimCols)) {
          # Without column names, use the size of the embedding that exists
          nDims <- max(vapply(reduceList, function(x) {
            if (DimName %in% names(x)) ncol(x[[DimName]]) else 0L
          }, integer(1)))
        }
        redMat[[DimName]] <- base::matrix(NA, nrow = ncol(sceList[[idx]]),
                                          ncol = nDims,
                                          dimnames = list(
                                            colnames(sceList[[idx]]), dimCols
                                          ))
      }
    }
    
    redList[[idx]] <- redMat
  }
  
  return(redList)
}

# The assays that runSoupX() wrote in any of the objects, as a list with the
# input assays of each
.getSoupXAssays <- function(sceList) {
  soupXAssays <- list()
  for (sce in sceList) {
    sctk <- S4Vectors::metadata(sce)$sctk
    for (res in c(sctk$runSoupX, sctk$runSoupX_bg)) {
      assayName <- res$param$assayName
      if (is.null(assayName)) {
        next
      }
      soupXAssays[[assayName]] <- union(soupXAssays[[assayName]],
                                        res$param$useAssay)
    }
  }
  soupXAssays
}

# For an object without SoupX results, the name of the assay with its
# uncorrected counts, or NULL if it has none. Zeros would look like corrected
# counts, so the user must be warned about them.
.getUncorrectedAssay <- function(assayName, useAssays, available, sceName) {
  useAssay <- intersect(useAssays, available)
  if (length(useAssay) == 0) {
    warning("'", sceName, "' has no assay '", assayName, "' from runSoupX(), ",
            "and no assay ", paste0("'", useAssays, "'", collapse = " or "),
            " with the uncorrected counts to use instead. In the combined ",
            "assay, its values are zeros, not corrected counts.",
            call. = FALSE)
    return(NULL)
  }
  warning("'", sceName, "' has no assay '", assayName, "' from runSoupX(). In ",
          "the combined assay, its counts are uncorrected (from '",
          useAssay[1], "').", call. = FALSE)
  useAssay[1]
}

# Zeros look like real values, so tell which assays of which objects get them.
# Assays from runSoupX() have their own warnings.
.warnMissingAssays <- function(assayList, assayNames, sceNames) {
  missingFrom <- lapply(stats::setNames(nm = assayNames), function(assayName) {
    hasAssay <- vapply(assayList, function(x) assayName %in% names(x),
                       logical(1))
    sceNames[!hasAssay]
  })
  missingFrom <- missingFrom[lengths(missingFrom) > 0]
  if (length(missingFrom) == 0) {
    return(invisible())
  }
  objects <- vapply(missingFrom, function(x) {
    paste0("'", x, "'", collapse = ", ")
  }, character(1))
  warning("Some objects don't have every assay. In the combined object, these ",
          "assays are zeros for their cells, which are not real values:",
          paste0("\n'", names(missingFrom), "': ", objects), call. = FALSE)
}

.mergeAssaySCE <- function(sceList, sceNames) {
  soupXAssays <- .getSoupXAssays(sceList)
  UnionAssays <- Reduce(function(d1, d2) base::union(d1, d2),
                        lapply(sceList, SummarizedExperiment::assayNames))
  assayList <- lapply(sceList, assays)
  assayDims <- list(
    unique(unlist(lapply(sceList, rownames))),
    unique(unlist(lapply(sceList, colnames)))
  )
  
  .warnMissingAssays(assayList, setdiff(UnionAssays, names(soupXAssays)),
                     sceNames)

  asList <- list()
  for (idx in seq_along(assayList)){
    assay <- assayList[[idx]]
    for (assayName in UnionAssays) {
      useAssay <- NULL
      if (!assayName %in% names(assay) && assayName %in% names(soupXAssays)) {
        useAssay <- .getUncorrectedAssay(assayName, soupXAssays[[assayName]],
                                         names(assayList[[idx]]),
                                         sceNames[idx])
      }
      if (assayName %in% names(assay)) {
        assay[[assayName]] <- .getMatUnion(assayDims, assay[[assayName]],
                                           combineRow = TRUE, combineCol = FALSE,
                                           sparse = TRUE, fill = "0")
      } else if (!is.null(useAssay)) {
        assay[[assayName]] <- .getMatUnion(assayDims,
                                           assayList[[idx]][[useAssay]],
                                           combineRow = TRUE,
                                           combineCol = FALSE,
                                           sparse = TRUE, fill = "0")
      } else{
        assay[[assayName]] <- Matrix::Matrix(0, nrow = length(assayDims[[1]]),
                                             ncol = ncol(sceList[[idx]]),
                                             dimnames = list(assayDims[[1]], colnames(sceList[[idx]]))) #assayDims[[assayName]])
      }
    }
    asList[[idx]] <- assay
  }
  
  return(asList)
}

# .mergeMetaSCE <- function(sceList) {
#   metaList <- lapply(sceList, S4Vectors::metadata)
#   metaNames <- unlist(lapply(metaList, names))

#   if ("runBarcodeRanksMetaOutput" %in% metaNames) {
#     barcodeMetas <- lapply(metaList, function(x) {x[["runBarcodeRanksMetaOutput"]]})
#     barcodeMetas <- do.call(rbind, barcodeMetas)

#     for (i in seq_along(metaList)) {
#       metaList[[i]][["runBarcodeRanksMetaOutput"]] <- NULL
#     }

#     metaList[["runBarcodeRanksMetaOutput"]] <- barcodeMetas
#   }

#   return(metaList)
# }

# Merge metadata that is stored by entry name, not by sample, such as the sample
# summary tables. `entries` has the named list of each object. Entries with the
# same name are joined if `canJoin` allows it for all of them. If not, each is
# kept with its object's name.
.mergeNamedEntries <- function(entries, sceNames, canJoin, join) {
  allNames <- unique(unlist(lapply(entries, names)))
  merged <- list()
  for (name in allNames) {
    found <- which(vapply(entries, function(x) name %in% names(x), logical(1)))
    values <- lapply(entries[found], function(x) x[[name]])
    if (all(vapply(values, canJoin, logical(1)))) {
      merged[[name]] <- join(values, sceNames[found])
      next
    }
    for (i in seq_along(values)) {
      taken <- union(allNames, names(merged))
      newName <- paste(sceNames[found[i]], name, sep = "_")
      newName <- utils::tail(make.unique(c(taken, newName)), 1)
      merged[[newName]] <- values[[i]]
    }
  }
  merged
}

.canJoinTable <- function(x) {
  (is.matrix(x) || is.data.frame(x)) && !is.null(rownames(x)) &&
    !anyNA(rownames(x)) && !anyDuplicated(rownames(x))
}

# Put sample summary tables side by side. Rows are matched by name, and columns
# are samples. Names that several tables have, and "All Samples", get the name
# of their object.
.joinSummaryTables <- function(tables, sceNames) {
  tables <- unname(tables)
  columns <- lapply(tables, colnames)
  repeated <- unlist(lapply(columns, unique))
  repeated <- c("All Samples", repeated[duplicated(repeated)])
  newNames <- lapply(seq_along(tables), function(i) {
    if (is.null(columns[[i]])) {
      return(rep(sceNames[i], ncol(tables[[i]])))
    }
    prefixed <- is.na(columns[[i]]) | columns[[i]] %in% repeated
    ifelse(prefixed, paste(sceNames[i], columns[[i]], sep = "_"), columns[[i]])
  })
  rows <- unique(unlist(lapply(tables, rownames)))
  aligned <- lapply(tables, function(x) {
    x <- x[match(rows, rownames(x)), , drop = FALSE]
    rownames(x) <- rows
    x
  })
  joined <- do.call(cbind, aligned)
  colnames(joined) <- make.unique(unlist(newNames))
  joined
}

.isGeneSetCollection <- function(x) methods::is(x, "GeneSetCollection")

# Join gene set collections. A gene set that several have gets the genes of all.
.joinGeneSets <- function(collections, sceNames) {
  sets <- list()
  for (set in unlist(lapply(unname(collections), as.list))) {
    name <- GSEABase::setName(set)
    if (name %in% names(sets)) {
      GSEABase::geneIds(sets[[name]]) <- union(GSEABase::geneIds(sets[[name]]),
                                               GSEABase::geneIds(set))
    } else {
      sets[[name]] <- set
    }
  }
  GSEABase::GeneSetCollection(unname(sets))
}

.mergeMetaSCE <- function(SCE_list) {
  # Merge highest level metadata entries (except "sctk") by sample names in
  # SCE_list. For analysis results in "sctk", merge by SCE_list sample name if 
  # given "all_cells" in one object, else, use existing sample names. 
  # "sample_summary" and "genesets" are not stored by sample, so their entries
  # are merged by name.
  samples <- names(SCE_list)
  sampleMeta <- lapply(SCE_list, S4Vectors::metadata)
  metaNames <- unique(unlist(lapply(sampleMeta, names)))
  sampleSctkMeta <- lapply(SCE_list, function(x) {S4Vectors::metadata(x)$sctk})
  sctkMetaNames <- unique(unlist(lapply(sampleMeta, 
                                        function(x) names(x$sctk))))
  sampleMeta$sctk <- NULL
  metaNames <- metaNames[!metaNames %in% c("sctk")]
  NewMeta <- list()
  for (meta in sctkMetaNames) {
    if (meta %in% c("sample_summary", "genesets")) {
      isTables <- meta == "sample_summary"
      NewMeta$sctk[[meta]] <- .mergeNamedEntries(
        lapply(sampleSctkMeta, function(x) x[[meta]]), samples,
        canJoin = if (isTables) .canJoinTable else .isGeneSetCollection,
        join = if (isTables) .joinSummaryTables else .joinGeneSets
      )
      next
    }
    for (i in seq_along(sampleSctkMeta)) {
      # `i` is for identifying each SCE object, usually matching a sample in 
      # the pipeline. `sampleAvail` for samples stored in metadata entry, in
      # case users are merging merged objects. 
      sampleAvail <- names(sampleSctkMeta[[i]][[meta]])
      if (length(sampleAvail) == 1) {
        NewMeta$sctk[[meta]][[samples[i]]] <- sampleSctkMeta[[i]][[meta]][[1]]
      } else if (length(sampleAvail) > 1) {
        names(sampleSctkMeta[[i]][[meta]]) <- 
          paste(names(sampleSctkMeta)[i], 
                names(sampleSctkMeta[[i]][[meta]]), sep = "_")
        NewMeta$sctk[[meta]] <- c(NewMeta$sctk[[meta]], 
                                  sampleSctkMeta[[i]][[meta]])
      }
    }
  }
  for (meta in metaNames) {
    for (i in seq_along(sampleMeta)) {
      NewMeta[[meta]][[samples[i]]] <- sampleMeta[[i]][[meta]]
    }
  }
  
  if ("assayType" %in% metaNames) {
    assayType <- lapply(SCE_list, function(x){S4Vectors::metadata(x)$assayType})
    # Objects without tags have none to add
    assayType <- assayType[!vapply(assayType, is.null, logical(1))]
    assayType <- BiocGenerics::Reduce(dplyr::union, assayType)
    
    NewMeta[["assayType"]] <- assayType
  }
  
  return(NewMeta)
}

#' Combine a list of SingleCellExperiment objects as one SingleCellExperiment object
#' @details Every cell keeps its own values. Cell names that occur more than
#' once in the combined object get the name of their object in \code{sceList} as
#' a prefix (\code{sample1}, \code{sample2} and so on if \code{sceList} has no
#' names). The original names are in the colData variable \code{rownames}.
#'
#' Sample summary tables and gene set collections with the same name are joined.
#' In the tables, a column name that several objects have, and \code{All
#' Samples}, get the name of their object as a prefix.
#'
#' If a gene has different rowData values in the objects, the value of the first
#' object that has one is kept, with a warning.
#' @param sceList A list contains \link[SingleCellExperiment]{SingleCellExperiment} objects.
#' Currently, combineSCE function only support combining SCE objects with assay in dgCMatrix format.
#' It does not support combining SCE with assay in delayedArray format.
#' @param by.r Specifications of the columns used for merging rowData. If set as NULL, 
#' the rownames of rowData tables will be used to merging rowData. Default is NULL. 
#' @param by.c Specifications of the columns used for merging colData. If set as NULL, 
#' the rownames of colData tables will be used to merging colData. Default is NULL.
#' @param combined logical; if TRUE, it will combine the list of SingleCellExperiment objects 
#' and return a SingleCellExperiment. If FALSE, it will return a list of SingleCellExperiment whose
#' rowData, colData, assay and reducedDim data slot are compatible within SCE objects in the list. 
#' Default is TRUE.
#' @return A \link[SingleCellExperiment]{SingleCellExperiment} object which combines all
#' objects in sceList. The colData is merged. If only some objects have results
#' of \code{\link{runSoupX}}, the others get their uncorrected counts in the
#' SoupX assay, with a warning. An object without the assay of uncorrected
#' counts gets zeros there, also with a warning. The same happens with any other
#' assay that only some objects have, such as \code{logcounts}: the cells of the
#' others get zeros, and a warning names the assay and the objects.
#' @examples
#' data(scExample, package = "singleCellTK")
#' combinedsce <- combineSCE(list(sce,sce), by.r = NULL, by.c = NULL, combined = TRUE)
#' @export

combineSCE <- function(sceList, by.r = NULL, by.c = NULL, combined = TRUE){
  if (length(sceList) == 1) {
    return(sceList[[1]])
  }
  if (typeof(sceList) != "list") {
    stop("Error in combineSCE: input must be a list of SCE objects")
  }
  if (!is.null(names(sceList))) {
    # Every object needs its own name, or it would replace another one
    unnamed <- which(names(sceList) %in% c("", NA))
    names(sceList)[unnamed] <- paste0("sample", unnamed)
    names(sceList) <- make.unique(names(sceList))
  }
  ##  rowData
  newFeList <- .mergeRowDataSCE(sceList, by.r)
  ## colData
  newCbList <- .mergeColDataSCE(sceList, by.c)
  samples <- names(sceList)
  if (is.null(samples)) {
    samples <- paste0("sample", seq_along(sceList))
  }
  ## reducedDim
  redMatList <- .mergeRedimSCE(sceList, samples)
  ## assay
  assayList <- .mergeAssaySCE(sceList, samples)
  New_SCE <- list()
  for (i in seq(length(sceList))) {
    ## create new sce
    sampleName <- samples[i]
    New_SCE[[sampleName]] <- .constructSCE(matrices = assayList[[i]], 
                                           features = newFeList,
                                           barcodes = newCbList[[i]],
                                           metadata = S4Vectors::metadata(sceList[[i]]),
                                           reducedDims = redMatList[[i]])
  }
  
  if (isTRUE(combined)) {
    sce <- do.call(SingleCellExperiment::cbind, New_SCE)
    nCells <- vapply(New_SCE, ncol, integer(1))
    colnames(sce) <- .getCombinedCellNames(colnames(sce),
                                           rep(names(New_SCE), nCells))
    meta <- .mergeMetaSCE(New_SCE)
    S4Vectors::metadata(sce) <- meta
    return(sce)
  }
  return(New_SCE)
}
