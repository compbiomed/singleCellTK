# All the code in this file needs to be copied to your Shiny app, and you need
# to call `withBusyIndicatorUI()` and `withBusyIndicatorServer()` in your app.
# You can also include the `appCSS` in your UI, as the example app shows.

# =============================================

# Set up a button to have an animated loading indicator and a checkmark
# for better user experience
# Need to use with the corresponding `withBusyIndicator` server function
withBusyIndicatorUI <- function(button) {
  id <- button[["attribs"]][["id"]]
  div(
    `data-for-btn` = id,
    button,
    span(
      class = "btn-loading-container",
      hidden(
        img(src = "ajax-loader-bar.gif", class = "btn-loading-indicator"),
        icon("check", class = "btn-done-indicator")
      )
    ),
    hidden(
      div(class = "btn-err",
          div(icon("exclamation-circle"),
              tags$b("Error: "),
              span(class = "btn-err-msg")
          )
      )
    )
  )
}

# does the same thing as above, but put the animation inside the button label
actionButtonBusy <- function(buttonId, buttonTitle) {
  tags$div(
    `data-for-btn` = buttonId,
    actionButton(
      buttonId,
      tags$div(
        buttonTitle,
        tags$span( class = "btn-loading-container", style = "float:right",
                   hidden(
                     img(src = "ajax-loader-bar.gif", class = "btn-loading-indicator"),
                     icon("check", class = "btn-done-indicator")
                   )
        )
      )
    ),
    hidden(
      div(class = "btn-err",
          div(icon("exclamation-circle"),
              tags$b("Error: "),
              span(class = "btn-err-msg")
          )
      )
    )
  )
}

# Call this function from the server with the button id that is clicked and the
# expression to run when the button is clicked
withBusyIndicatorServer <- function(buttonId, expr) {
  # UX stuff: show the "busy" message, hide the other messages, disable the button
  loadingEl <- sprintf("[data-for-btn=%s] .btn-loading-indicator", buttonId)
  doneEl <- sprintf("[data-for-btn=%s] .btn-done-indicator", buttonId)
  errEl <- sprintf("[data-for-btn=%s] .btn-err", buttonId)
  shinyjs::disable(buttonId)
  shinyjs::show(selector = loadingEl)
  shinyjs::hide(selector = doneEl)
  shinyjs::hide(selector = errEl)
  on.exit({
    shinyjs::enable(buttonId)
    shinyjs::hide(selector = loadingEl)
  })

  # Try to run the code when the button is clicked and show an error message if
  # an error occurs or a success message if it completes
  tryCatch({
    value <- expr
    shinyjs::show(selector = doneEl)
    shinyjs::delay(2000, shinyjs::hide(selector = doneEl, anim = TRUE, animType = "fade",
                                       time = 0.5))
    value
  }, error = function(err){
    errorFunc(err, buttonId)
  })
}

# When an error happens after a button click, show the error
errorFunc <- function(err, buttonId) {
  message(paste0(date(), " !!! ", err))
  shinyalert("Error", text = err$message, type = "error")
  errEl <- sprintf("[data-for-btn=%s] .btn-err", buttonId)
  errElMsg <- sprintf("[data-for-btn=%s] .btn-err-msg", buttonId)
  errMessage <- gsub("^ddpcr: (.*)", "\\1", err$message)
  shinyjs::html(html = errMessage, selector = errElMsg)
  shinyjs::show(selector = errEl, anim = TRUE, animType = "fade")
}

appCSS <- "
.btn-loading-container {
  margin-left: 10px;
  font-size: 1.2em;
}
.btn-done-indicator {
  color: green;
}
.btn-err {
  margin-top: 10px;
  color: red;
}
"

# Accordion - formatting for collapsible section in an accordion
# Use example:
#     HTML('<div class="accordion" id="myAccordion">
#       <div class="panel">'),

#         HTML(accordionSection("1","2","myAccordion")),
#           # panel content code,
#         HTML('</div>'),

#       HTML('</div>
#     </div>')
accordionSection <- function(collapseId, panelTitle, accordionId) {
  return(
    paste(
      '<button type="button" class="btn btn-default btn-block" ',
      'data-toggle="collapse" data-target="#', collapseId, '" data-parent="#', accordionId, '">',
      panelTitle,
      '</button>
      <div id="', collapseId, '" class="collapse">',
      sep = ""
    )
  )
}

# show or hide all collapses in a list
allSections <- function(action, collapseList) {
  if (action == "hide"){
    for (i in collapseList){
      shinyjs::hide(i, anim = TRUE)
    }
  }
  else if (action == "show"){
    for (i in collapseList){
      shinyjs::show(i, anim = TRUE)
    }
  }
}

withConsoleRedirect <- function(expr) {
  options(warn = 1)
  tmpSinkfileName <- tempfile()
  tmpFD <- file(tmpSinkfileName, open = "wt")
  sink(tmpFD, type="output", split = TRUE)
  sink(tmpFD, type = "message")

  result <- expr

  sink(type = "message")
  sink()
  console.out <- readChar(tmpSinkfileName, file.info(tmpSinkfileName)$size)
  unlink(tmpSinkfileName)
  if (length(console.out) > 0) {
    insertUI(paste0("#", "console"), where = "beforeEnd",
             ui = tags$p(paste0(console.out, "\n", collapse = ""))
    )
  }
  result
}

withConsoleMsgRedirect <- function(expr, msg="Please wait. See console log for progress.") {
  withCallingHandlers(
    expr = {
      .loadOpen(msg)
      tryCatch(
        {
          result <- expr
        },
        error = function(e) {
          message(paste0(date(), " !!! ", e))
          shinyalert("Error", text = e$message, type = "error",
                     callbackR = .loadClose())
        }
      )
      .loadClose()
    },
    message = function(m) {
      shinyjs::html(id = "consoleText", html = m$message, add = TRUE)
    }
  )
}


# A preloaded object may have no assay tags, which the select boxes for assays
# need. Uses the same tags as importMultipleSources() for an RDS file.
.tagAssays <- function(inSCE) {
  if (is.null(inSCE) || !is.null(S4Vectors::metadata(inSCE)$assayType)) {
    return(inSCE)
  }
  tags <- c(counts = "raw", decontXcounts = "raw",
            logcounts = "transformed", normcounts = "transformed")
  for (assayName in SummarizedExperiment::assayNames(inSCE)) {
    known <- assayName %in% names(tags)
    tag <- if (known) tags[[assayName]] else "uncategorized"
    inSCE <- expSetDataTag(inSCE, tag, assayName)
  }
  inSCE
}

# The part of the selection in a list that is among its new choices. If nothing
# is left, `default`; NULL lets Shiny choose.
.keepSelected <- function(selected, choices, default = NULL) {
  kept <- selected[selected %in% choices]
  if (length(kept) == 0) default else kept
}

# Do the cells or features that are in both `old` and `new` still have the same
# labels? These are vectors with the names of the cells or features. A selected
# label, such as cluster "1", only means the same as before in this case.
.sameLabels <- function(old, new) {
  isUnique <- function(x) !is.null(names(x)) && !anyDuplicated(names(x))
  if (!isUnique(old) || !isUnique(new)) {
    return(!is.null(new) && identical(old, new))
  }
  both <- intersect(names(old), names(new))
  length(both) > 0 && identical(old[both], new[both])
}

# A name for each cell, to find it again in a changed object: the column names,
# or an annotation with another text for each cell, such as the barcode. NULL if
# there is none.
.cellNames <- function(inSCE) {
  annotations <- as.list(SummarizedExperiment::colData(inSCE))
  isName <- function(x) {
    is.character(x) && NCOL(x) == 1 && !anyNA(x) && !anyDuplicated(x)
  }
  as.vector(Find(isName, c(list(colnames(inSCE)), annotations)))
}

# For DT: hides the columns of a table that aren't in `shown`, or none if the
# table has none of these. Column 0 has the row names.
.hideColumns <- function(columns, shown) {
  shown <- .keepSelected(shown, columns)
  if (is.null(shown)) return(list())
  list(list(visible = FALSE, targets = which(!columns %in% shown)))
}

# The values of a column of cells or features. NULL if it doesn't have a single
# value for each of them, such as a list or a nested table, or if the values
# can't be sorted (raw).
.columnValues <- function(x) {
  if (NCOL(x) > 1) return(NULL)
  values <- tryCatch(as.vector(x), error = function(e) NULL)
  if (is.atomic(values) && !is.raw(values)) values
}

# The names of the columns, with the first values as examples
.withExamples <- function(annotations) {
  vapply(names(annotations), function(name) {
    column <- annotations[[name]]
    examples <- paste(as.character(utils::head(column, 3)), collapse = ",")
    paste0(name, " (e.g. ", examples, ")")
  }, character(1), USE.NAMES = FALSE)
}

# Runs all functions in the list `steps`, also if one of them stops. Returns
# the error messages.
.runAll <- function(steps) {
  errors <- lapply(steps, function(step) {
    tryCatch({
      step()
      NULL
    }, error = function(e) {
      message(date(), " !!! ", conditionMessage(e))
      conditionMessage(e)
    })
  })
  as.character(unlist(errors))
}

# The colData column with the sample of each cell
.sampleVariable <- function(inSCE) {
  columns <- names(SummarizedExperiment::colData(inSCE))
  intersect(c("sample", "Sample"), columns)[1]
}

# The QC tab needs such a column. If there is none, all cells are one sample.
.addSampleVariable <- function(inSCE) {
  if (!is.null(inSCE) && is.na(.sampleVariable(inSCE))) {
    inSCE$sample <- rep("sample", ncol(inSCE))
  }
  inSCE
}

#-----------#
# Gene Sets #
#-----------#
formatGeneSetList <- function(setListStr) {
  setListArr <- strsplit(setListStr, "\n")[[1]]
  setListList <- list()
  for (set in setListArr) {
    setListList[[set]] <- set
  }
  return(setListList)
}

formatGeneSetDBChoices <- function(dbIDs, dbCats) {
  splitIds = strsplit(dbIDs, " ")
  choices <- list()

  for (i in seq_along(splitIds)) {
    entry <- splitIds[i][[1]]
    choices[[sprintf("%s - %s", entry, dbCats[i])]] <- entry
  }

  return(choices)
}


#--------------#
# QC/Filtering #
#--------------#
combineQCMPlots <- function(input, output, combineP, sampleList, plots, plotIds, statuses) {
  if (length(sampleList) == 1) {
    # Plot output code from https://gist.github.com/wch/5436415/
    output[[plotIds$QCMetrics]] <- renderUI({
      plot_output_list <- lapply(names(plots), function(subScore) {
        subPlotID <- paste0("QCMetrics", subScore)
        plotOutput(subPlotID)
      })

      # Convert the list to a tagList - this is necessary for the list of items
      # to display properly.
      do.call(tagList, plot_output_list)
    })

    for (subScore in names(plots)) {
      # Need local so that each item gets its own number. Without it, the value
      # of i in the renderPlot() will be the same across all instances, because
      # of when the expression is evaluated.
      local({
        my_subScore <- subScore
        subPlotID <- paste0("QCMetrics", subScore)
        output[[subPlotID]] <- renderPlot(plots[[my_subScore]])
      })
    }
  } else {
    output[[plotIds$QCMetrics]] <- renderUI({
      plot_output_list <- lapply(names(plots$Violin), function(subScore) {
        subPlotID <- paste0("QCMetrics", subScore)
        if (is.null(input$subScore)){
          plotOutput(subPlotID)
        }
      })

      # Convert the list to a tagList - this is necessary for the list of items
      # to display properly.
      do.call(tagList, plot_output_list)
    })

    for (subScore in names(plots$Violin)) {
      # Need local so that each item gets its own number. Without it, the value
      # of i in the renderPlot() will be the same across all instances, because
      # of when the expression is evaluated.
      local({
        my_subScore <- subScore
        subPlotID <- paste0("QCMetrics", my_subScore)

        output[[subPlotID]] <- renderPlot(plots$Violin[[my_subScore]])
      })
    }
  }
}

# Shown instead of the plots of a sample that a tool has no results for
.noQCPlotsNote <- function() {
  tags$p("There are no results to plot for this sample. ",
         "The R console may say why.")
}

combineQCSubPlots <- function(output, combineP, algo, sampleList, plots, plotIds, statuses) {
  # Plots are looked up by label. Factors and numbers would be used as positions
  sampleList <- as.character(sampleList)
  if (length(sampleList) == 1) {
    # Plot output code from https://gist.github.com/wch/5436415/
    output[[plotIds[[algo]]]] <- renderUI({
      plot_output_list <- lapply(names(plots), function(subScore) {
        subPlotID <- paste(c(algo, subScore), collapse="")
        plotOutput(subPlotID)
      })
      if (length(plot_output_list) == 0) {
        plot_output_list <- list(.noQCPlotsNote())
      }

      # Convert the list to a tagList - this is necessary for the list of items
      # to display properly.
      do.call(tagList, plot_output_list)
    })

    for (subScore in names(plots)) {
      # Need local so that each item gets its own number. Without it, the value
      # of i in the renderPlot() will be the same across all instances, because
      # of when the expression is evaluated.
      local({
        my_subScore <- subScore
        subPlotID <- paste(c(algo, my_subScore), collapse="")
        output[[subPlotID]] <- renderPlot(plots[[my_subScore]])
      })
    }
  } else {
    tabsetID <- paste0(algo, "Tabs") # for the tabsetPanel within a tab
    mainPlotID <- paste0(plotIds[[algo]], "Main")
    if (!is.null(plots$Violin)) {
      output[[plotIds[[algo]]]] <- renderUI(plotOutput(mainPlotID))
      output[[mainPlotID]] <- renderPlot(plots$Violin)
    }


    for (i in seq_along(sampleList)) {
      local({
        s <- sampleList[[i]]
        sID <- paste(c(algo, s, "Tab"), collapse = "")
        if (!s %in% statuses[[algo]]$samples) {
          if (i == 1) {
            appendTab(tabsetID, tabPanel(s, uiOutput(sID)), select = TRUE)
          } else {
            appendTab(tabsetID, tabPanel(s, uiOutput(sID)), select = FALSE)
          }

        }
        # Plot output code from https://gist.github.com/wch/5436415/
        output[[sID]] <- renderUI({
          plot_output_list <- lapply(names(plots$Sample[[s]]), function(subScore) {
            subPlotID <- paste(c(algo, s, subScore), collapse="")
            plotOutput(subPlotID)
          })
          if (length(plot_output_list) == 0) {
            plot_output_list <- list(.noQCPlotsNote())
          }

          # Convert the list to a tagList - this is necessary for the list of items
          # to display properly.
          do.call(tagList, plot_output_list)
        })

        for (subScore in names(plots$Sample[[s]])) {
          # Need local so that each item gets its own number. Without it, the value
          # of i in the renderPlot() will be the same across all instances, because
          # of when the expression is evaluated.
          local({
            my_subScore <- subScore
            subPlotID <- paste(c(algo, s, my_subScore), collapse="")

            output[[subPlotID]] <- renderPlot(plots$Sample[[s]][[my_subScore]])
          })
        }
      })
    }
  }
}


# If SoupX fails, runCellQC() keeps the results of an earlier run. Without this,
# the app would plot them as if they came from the new run.
.dropSoupXRun <- function(inSCE, algoList) {
  if ("soupX" %in% algoList) {
    S4Vectors::metadata(inSCE)$sctk$runSoupX <- NULL
  }
  inSCE
}

# Remembers which QC tabs the page has, so that they aren't added again.
# `statuses` has a list for each tool, with the labels of its sample tabs.
# For the tools in `failed`, no tabs were added for the samples.
.recordQCTabs <- function(statuses, algoList, sampleNames,
                          failed = character()) {
  sampleNames <- as.character(sampleNames)
  if (length(sampleNames) < 2) sampleNames <- character()
  for (algo in algoList) {
    added <- if (algo %in% failed) character() else sampleNames
    known <- statuses[[algo]]$samples
    statuses[[algo]] <- list(samples = union(known, added))
  }
}

# Shows the plots of each tool. If one can't be plotted, the error is shown and
# the others go on. Returns the names of the tools that failed.
arrangeQCPlots <- function(inSCE, input, output, algoList, sampleList, plotIDs, statuses, redDimName) {
  failed <- character()
  uniqueSampleNames <- unique(sampleList)
  combineP <- "none"
  for (a in algoList) tryCatch({
    if (a == "scDblFinder") {
      dcPlots <- plotScDblFinderResults(inSCE, combinePlot = combineP, sample = sampleList,
                                         reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, dcPlots, plotIDs, statuses)
    } else if (a == "cxds") {
      cxPlots <- plotCxdsResults(inSCE, combinePlot = combineP, sample = sampleList,
                                 reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, cxPlots, plotIDs, statuses)
    } else if (a == "bcds") {
      bcPlots <- plotBcdsResults(inSCE, combinePlot = combineP, sample = sampleList,
                                 reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, bcPlots, plotIDs, statuses)
    } else if (a == "cxds_bcds_hybrid") {
      cxbcPlots <- plotScdsHybridResults(inSCE, combinePlot = combineP, sample = sampleList,
                                         reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, cxbcPlots, plotIDs, statuses)
    } else if (a == "decontX") {
      dxPlots <- plotDecontXResults(inSCE, combinePlot = combineP, sample = sampleList,
                                    reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, dxPlots, plotIDs, statuses)
    } else if (a == "soupX") {
      soupXPlots <- plotSoupXResults(inSCE, combinePlot = combineP, 
                                     sample = sampleList)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, soupXPlots, plotIDs, statuses)
    } else if (a == "QCMetrics") {
      qcmPlots <- plotRunPerCellQCResults(inSCE, sample = sampleList, combinePlot = combineP)
      combineQCMPlots(input, output, combineP, uniqueSampleNames, qcmPlots, plotIDs, statuses)

    } else if (a == "scrublet") {
      sPlots <- plotScrubletResults(inSCE, combinePlot = combineP, sample = sampleList,
                                    reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, sPlots, plotIDs, statuses)

    } else if (a == "doubletFinder") {
      dfPlots <- plotDoubletFinderResults(inSCE, combinePlot = combineP, sample = sampleList,
                                          reducedDimName = redDimName)
      combineQCSubPlots(output, combineP, a, uniqueSampleNames, dfPlots, plotIDs, statuses)
    }
  }, error = function(e) {
    text <- paste0("Could not plot the results of ", a, ": ",
                   conditionMessage(e))
    message(paste0(date(), " !!! ", text))
    shinyalert("Error", text = text, type = "error")
    failed <<- c(failed, a)
  })
  failed
}


findOverlapping <- function(arr1, arr2) {
  filter <- vector()
  for (x in arr1) {
    if (x %in% arr2) {
      filter <- c(filter, TRUE)
    } else {
      filter <- c(filter, FALSE)
    }
  }
  return(arr1[filter])
}

# A numeric column with this few distinct values may stand for categories, so
# the app offers to filter it as such.
.hasFewValues <- function(x) {
  length(unique(x)) < 25
}

.noValuesMessage <- "This column has no values to filter by."

.isSingleNumber <- function(value) {
  is.numeric(value) && length(value) == 1 && !is.na(value)
}

# Text shown for a feature filter in the list of filters. Thresholds may be
# fractions, for example on a normalized assay.
.rowFilterLabel <- function(minCounts, minCells) {
  asText <- function(value) format(value, scientific = FALSE, digits = 15)
  paste(">", asText(minCounts), "counts in >", asText(minCells), "cells")
}

# Text shown for a filter on categories of `x` in the list of filters.
# The browser sends "" for the NA box of the dialog.
.categoryFilterLabel <- function(x, criteria) {
  if (anyNA(x)) criteria[criteria == ""] <- "NA"
  paste(criteria, collapse = ", ")
}

# Turns the choices in the "Add a Filter" dialog for cells into a filter.
# Shiny keeps the last value of an input after it is removed from the page, so
# the column itself decides which choices count. Returns a list with either
# `error`, a message for the user, or `categorical`, `criteria`, `criteriaGT`
# and `criteriaLT`.
.readColFilterChoices <- function(x, convertToCat, criteria, useGT,
                                  criteriaGT, useLT, criteriaLT) {
  # No boxes are shown then, but the other arguments still have the values of
  # an earlier filter.
  if (is.numeric(x) && !any(is.finite(x))) {
    return(list(error = .noValuesMessage))
  }
  if (!is.numeric(x) || (.hasFewValues(x) && isTRUE(convertToCat))) {
    if (length(criteria) == 0) {
      return(list(error = "Please select at least one value to keep."))
    }
    return(list(categorical = TRUE, criteria = criteria,
                criteriaGT = NULL, criteriaLT = NULL))
  }
  useGT <- isTRUE(useGT)
  useLT <- isTRUE(useLT)
  if (!useGT && !useLT) {
    return(list(error = "Please tick 'Greater than', 'Less than' or both."))
  }
  badGT <- useGT && !.isSingleNumber(criteriaGT)
  badLT <- useLT && !.isSingleNumber(criteriaLT)
  if (badGT || badLT) {
    return(list(error = "Please enter a number for each ticked option."))
  }
  if (useGT && useLT && criteriaGT > criteriaLT) {
    return(list(error = "Please set a valid range."))
  }
  list(categorical = FALSE, criteria = NULL,
       criteriaGT = if (useGT) criteriaGT,
       criteriaLT = if (useLT) criteriaLT)
}

addToColFilterParams <- function(name, categorial, criteria, criteriaGT, criteriaLT, id, paramsReactive) {
  # Store the choices as data; .colFilterKeep() applies them.
  entry <- list(col = name, categorical = isTRUE(categorial),
                criteria = criteria, criteriaGT = criteriaGT,
                criteriaLT = criteriaLT, id = id)
  paramsReactive$params <- c(paramsReactive$params, list(entry))
  paramsReactive$id_count <- paramsReactive$id_count + 1
}

# Which cells pass one cell filter. The column name and the values come from
# the client, so they are looked up and compared as data, never parsed as R
# code.
.colFilterKeep <- function(inSCE, entry) {
  cellData <- SummarizedExperiment::colData(inSCE)
  name <- entry$col
  isColumn <- is.character(name) && length(name) == 1 &&
    name %in% colnames(cellData)
  if (!isColumn) {
    stop("'", paste(name, collapse = ", "), "' is not a column of colData.")
  }
  x <- cellData[[name]]
  if (isTRUE(entry$categorical)) {
    criteria <- as.character(entry$criteria)
    if (length(criteria) == 0) {
      stop("Select at least one value of '", name, "' to keep.")
    }
    # The browser sends "" for the NA box of the dialog
    keepNA <- any(is.na(criteria) | criteria == "")
    criteria <- criteria[!is.na(criteria)]
    # Same as the app's earlier expression: x == "a" | x == "b"
    keep <- Reduce(`|`, lapply(criteria, function(value) x == value),
                   rep(FALSE, length(x)))
    if (keepNA) keep <- keep | is.na(x)
  } else {
    keep <- rep(TRUE, length(x))
    if (!is.null(entry$criteriaGT)) {
      keep <- keep & x > .colFilterThreshold(entry$criteriaGT)
    }
    if (!is.null(entry$criteriaLT)) {
      keep <- keep & x < .colFilterThreshold(entry$criteriaLT)
    }
  }
  # As in subsetSCECols(), a cell with NA doesn't pass
  keep & !is.na(keep)
}

# The app shows thresholds with five decimals and has always filtered on
# that rounded value.
.colFilterThreshold <- function(value) {
  value <- suppressWarnings(as.numeric(value))
  if (length(value) != 1 || is.na(value)) {
    stop("Cell filter thresholds must be numbers.")
  }
  as.numeric(sprintf("%.5f", value))
}

addToRowFilterParams <- function(name, X, Y, id, paramsReactive) {
  entry <- reactiveValues(row=name, X=X, Y=Y, id=id)
  paramsReactive$params <- c(paramsReactive$params, list(entry))
  paramsReactive$id_count <- paramsReactive$id_count + 1
}


# Stores one logical rowData column per filtered assay, named
# "<assay>_filter": whether a feature passes every filter on that assay.
addRowFiltersToSCE <- function(inSCE, paramsReactive) {
  passes <- list()
  for (entry in paramsReactive$params) {
    rowName <- paste0(entry$row, "_filter")
    a <- assay(inSCE, entry$row)
    vec <- rowSums(a > entry$X) > entry$Y
    if (!is.null(passes[[rowName]])) {
      vec <- passes[[rowName]] & vec
    }
    passes[[rowName]] <- vec
  }
  for (rowName in names(passes)) {
    rowData(inSCE)[[rowName]] <- passes[[rowName]]
  }
  return(inSCE)
}

filterSCE <- function(inSCE, colFilter, rowFilter) {
  if (!is.null(colFilter)) {
    # handle column filtering: keep the cells that pass every filter
    if (length(colFilter$params) > 0) {
      keep <- rep(TRUE, ncol(inSCE))
      for (entry in colFilter$params) {
        keep <- keep & .colFilterKeep(inSCE, entry)
      }
      if (!any(keep)) {
        stop("This filter will clear all cells. Filter has not been applied, ",
             "and the data is unchanged.")
      }
      inSCE <- subsetSCECols(inSCE, bool = keep)
    }
  }
  if (!is.null(rowFilter) && length(rowFilter$params) > 0) {
    # handle row filtering: addRowFiltersToSCE() stores one logical rowData
    # column per assay; keep the features that pass all of them. The assay
    # name comes from the client, so it is only used to look up columns.
    inSCE <- addRowFiltersToSCE(inSCE, rowFilter)
    keep <- rep(TRUE, nrow(inSCE))
    for (entry in rowFilter$params) {
      rowName <- paste0(entry$row, "_filter")
      keep <- keep & SummarizedExperiment::rowData(inSCE)[[rowName]]
    }
    # As in subsetSCERows(), a feature with NA doesn't pass
    keep <- keep & !is.na(keep)
    if (!any(keep)) {
      stop("This filter will clear all rows. Filter has not been applied.")
    }
    inSCE <- subsetSCERows(inSCE, bool = keep, returnAsAltExp = FALSE)
  }
  inSCE
}

#helper function to add notification bar while code is executing
spinnerShape <- "orbit"
spinnerColor <- "gainsboro"

.loadOpen <- function(message) {
  shinybusy::show_modal_spinner(
    spin = spinnerShape,
    color = spinnerColor,
    text = message
  ) # show the notification spinner

  shinyjs::runjs("var intervalVarAutoScrollConsole =  setInterval(startAutoScroll, 1000); Shiny.onInputChange('logDataAutoScrollStatus', intervalVarAutoScrollConsole);")

  shinyjs::show(id = "consolePanel") # open console

}

.loadClose <- function(){
  shinyjs::hide(id = "consolePanel") # close console
  shinybusy::remove_modal_spinner() #closes the notification spinner
}

#' Usually numericInput returns NA when not entering anything in UI, but
#' directly using NA causes error. Similarly, character inputs (selectionInput)
#' returns empty string "", which should usually be changed to NULL.
#' @return if not identified as empty inputs, returns as is; otherwise,
#' changeTo to `changeTo`
handleEmptyInput <- function(x,
                             type = c("auto", "numeric", "character"),
                             changeTo = NULL) {
  type = match.arg(type)
  if (type == "auto") {
    if (is.numeric(x) || is.na(x)) {
      type <- "numeric"
    } else if (is.character(x)) {
      type <- "character"
    }
  }
  if (type == "numeric" & is.na(x)) {
    x <- changeTo
  } else if (type == "character" & x == "") {
    x <- changeTo
  }
  return(x)
}

getTypeByMat <- function(inSCE, matName) {
  if (matName %in% assayNames(inSCE)) {
    return("assay")
  } else if (matName %in% altExpNames(inSCE)) {
    return("altExp")
  } else if (matName %in% reducedDimNames(inSCE)) {
    return("reducedDim")
  } else {
    for (i in altExpNames(inSCE)) {
      if (matName %in% reducedDimNames(altExp(inSCE, i))) {
        return(c("reducedDim", i))
      }
    }
    return()
  }
}

#' Generate distinct colors for all categorical col/rowData entries.
#' Character columns will be considered as well as all-integer columns. Any
#' column with all-distinct values will be excluded.
#' @param inSCE \linkS4class{SingleCellExperiment} inherited object.
#' @param axis Choose from \code{"col"} or \code{"row"}.
#' @param colorGen A function that generates color code vector by giving an
#' integer for the number of colors. Alternatively,
#' \code{\link{rainbow}}. Default \code{\link{distinctColors}}.
#' @return A \code{list} object containing distinct colors mapped to all
#' possible categorical entries in \code{rowData(inSCE)} or
#' \code{colData(inSCE)}.
#' @author Yichen Wang
dataAnnotationColor <- function(inSCE, axis = NULL,
                                colorGen = distinctColors){
    if(!is.null(axis) && axis == 'col'){
        data <- SummarizedExperiment::colData(inSCE)
    } else if(!is.null(axis) && axis == 'row'){
        data <- SummarizedExperiment::rowData(inSCE)
    } else {
        stop('please specify "col" or "row"')
    }
    # Lists and nested tables have no colors
    hasValues <- !vapply(data, function(x) is.null(.columnValues(x)),
                         logical(1))
    data <- data[hasValues]
    nColor <- 0
    for(i in names(data)){
        if(length(grep('counts', i)) > 0){
            next
        }
        column <- stats::na.omit(data[[i]])
        if(is.numeric(column)){
            if(!all(as.integer(column) == column)){
                # Temporarily the way to tell whether numeric categorical
                next
            }
        }
        if(is.factor(column)){
            uniqLevel <- levels(column)
        } else {
            uniqLevel <- unique(column)
        }
        if(!length(uniqLevel) == nrow(data)){
            # Don't generate color for all-uniq annotation (such as IDs/symbols)
            nColor <- nColor + length(uniqLevel)
        }
    }
    if (nColor == 0) {
        return(list())
    }
    allColors <- colorGen(nColor)
    nUsed <- 0
    allColorMap <- list()
    for(i in names(data)){
        if(length(grep('counts', i)) > 0){
            next
        }
        column <- stats::na.omit(data[[i]])
        if(is.numeric(column)){
            if(!all(as.integer(column) == column)){
                # Temporarily the way to tell whether numeric categorical
                next
            }
        }
        if(is.factor(column)){
            uniqLevel <- levels(column)
        } else {
            uniqLevel <- unique(column)
        }
        if(!length(uniqLevel) == nrow(data)){
            subColors <- allColors[(nUsed+1):(nUsed+length(uniqLevel))]
            names(subColors) <- uniqLevel
            allColorMap[[i]] <- subColors
            nUsed <- nUsed + length(uniqLevel)
        }
    }
    return(allColorMap)
}

# Pass newly generated QC metric variable from vals$original to vals$counts, the
# latter might be a subset.
passQCVar <- function(sce.original, sce.counts, algoList) {
  vars <- c()
  for (a in algoList) {
    if (a == "scDblFinder") {
      new <- grep("scDblFinder", names(colData(sce.original)), value = TRUE)
    } else if (a == "cxds") {
      new <- grep("scds_cxds", names(colData(sce.original)), value = TRUE)
    } else if (a == "bcds") {
      new <- grep("scds_bcds", names(colData(sce.original)), value = TRUE)
    } else if (a == "cxds_bcds_hybrid") {
      new <- grep("scds_hybrid", names(colData(sce.original)), value = TRUE)
    } else if (a == "decontX") {
      new <- grep("decontX", names(colData(sce.original)), value = TRUE)
    } else if (a == "soupX") {
      new <- grep("soupX", names(colData(sce.original)), value = TRUE)
    } else if (a == "scrublet") {
      new <- grep("scrublet", names(colData(sce.original)), value = TRUE)
    } else if (a == "doubletFinder") {
      new <- grep("doubletFinder", names(colData(sce.original)), value = TRUE)
    } else if (a == "QCMetrics") {
      new <- c("total", "sum", "detected")
      new <- c(new, grep("percent.top", names(colData(sce.original)), value = TRUE))
      new <- c(new, grep("mito_", names(colData(sce.original)), value = TRUE))
      new <- c(new, grep("^subsets_.+_sum$", names(colData(sce.original)), value = TRUE))
      new <- c(new, grep("^subsets_.+_detected$", names(colData(sce.original)), value = TRUE))
      new <- c(new, grep("^subsets_.+_percent$", names(colData(sce.original)), value = TRUE))
    } 
    vars <- c(vars, new)
  }
  sce.original <- sce.original[rownames(sce.counts), colnames(sce.counts)]
  colData(sce.counts)[vars] <- colData(sce.original)[vars]
  return(sce.counts)
}

# The assay to pass to runSeuratFindHVG(). Seurat's "vst" method models raw
# counts; "dispersion" and "mean.var.plot" need log-normalized values.
.seuratHVGAssay <- function(method, rawAssay, normAssay = "seuratNormData") {
  if (method == "vst") rawAssay else normAssay
}
