# Runs parts of the Shiny app's server in tests. The whole server needs every
# tab's inputs and packages to start, so the tests take the code that they need
# from server.R. Only used by the test-shiny*.R files.

# The code in server.R that reacts to `input$<name>` for the names in `inputs`,
# sets `output$<name>` for those in `outputs`, and defines or observes the
# objects in `objects`, in the order of the file. Code without such a name is
# found by `text` that it contains, in a call of observe().
.serverCode <- function(inputs = NULL, outputs = NULL, objects = NULL,
                        text = NULL) {
  path <- system.file("shiny", "server.R", package = "singleCellTK")
  isSlot <- function(x, parent, names) {
    is.call(x) && identical(x[[1]], quote(`$`)) && identical(x[[2]], parent) &&
      as.character(x[[3]]) %in% names
  }
  isWanted <- function(x) {
    if (identical(x[[1]], quote(observe)) && !is.null(text)) {
      return(grepl(text, paste(deparse(x), collapse = " "), fixed = TRUE))
    }
    if (length(x) < 3) return(FALSE)
    if (identical(x[[1]], quote(observeEvent))) {
      return(isSlot(x[[2]], quote(input), inputs) ||
               deparse1(x[[2]]) %in% objects)
    }
    identical(x[[1]], quote(`<-`)) &&
      (isSlot(x[[2]], quote(output), outputs) || deparse1(x[[2]]) %in% objects)
  }
  found <- list()
  walk <- function(x) {
    if (isWanted(x)) {
      found[[length(found) + 1]] <<- x
    } else {
      for (part in Filter(is.call, as.list(x))) walk(part)
    }
  }
  for (x in Filter(is.call, as.list(parse(path)))) walk(x)
  # Otherwise, a test of code that was renamed would do nothing
  code <- paste(vapply(found, deparse1, character(1)), collapse = "\n")
  for (name in c(inputs, outputs, objects, text)) {
    if (!grepl(name, code, fixed = TRUE)) {
      stop("server.R has no code for '", name, "'.")
    }
  }
  found
}

# A place to run code of the app: it has the functions of singleCellTK, shiny,
# and the app's helper files. The functions in `replace` are used instead of
# those with the same name, also if the app calls them as `pkg::name()`.
.appEnv <- function(replace = list()) {
  # As ui.R does with library()
  attached <- new.env(parent = asNamespace("singleCellTK"))
  for (pkg in c("shinyWidgets", "shinyjs", "shinyalert", "shiny")) {
    # shinyWidgets is only suggested
    if (!requireNamespace(pkg, quietly = TRUE)) next
    exports <- getNamespaceExports(pkg)
    list2env(mget(exports, envir = asNamespace(pkg), inherits = TRUE,
                  ifnotfound = list(NULL)), envir = attached)
  }
  env <- new.env(parent = attached)
  for (file in c("helpers.R", "partials.R")) {
    sys.source(system.file("shiny", file, package = "singleCellTK"),
               envir = env)
  }
  # The real one shows errors in a pop-up. Here they should fail the test.
  env$withConsoleMsgRedirect <- function(expr, msg) expr
  list2env(replace, envir = env)
  env$`::` <- function(pkg, name) {
    name <- as.character(substitute(name))
    if (name %in% names(replace)) return(replace[[name]])
    getExportedValue(as.character(substitute(pkg)), name)
  }
  env
}

# Functions that only store their arguments. `calls$of(name)` is a list of the
# arguments of each call to that function.
.recordCalls <- function(names) {
  calls <- new.env()
  calls$all <- list()
  calls$clear <- function() calls$all <- list()
  calls$of <- function(name) {
    lapply(Filter(function(x) x$name == name, calls$all), `[[`, "args")
  }
  calls$functions <- lapply(stats::setNames(nm = names), function(name) {
    function(...) {
      args <- lapply(seq_len(...length()), function(i) ...elt(i))
      names(args) <- ...names()
      calls$all[[length(calls$all) + 1]] <- list(name = name, args = args)
      invisible(NULL)
    }
  })
  calls
}

# The last value of `arg` given to an update function for the input `id`
.lastUpdate <- function(calls, id, arg = "selected") {
  sent <- Filter(function(x) {
    length(x$args) > 1 && identical(x$args[[2]], id)
  }, calls$all)
  if (length(sent) == 0) return("not updated")
  sent[[length(sent)]]$args[[arg]]
}

# Runs `test` as in shiny::testServer(), in a server that consists of `code`.
# `vals` has the object of the app, as `vals$counts` and `vals$original`. An
# error in an observer ends the session, which fails the test.
.testServerCode <- function(code, sce, test, env = .appEnv()) {
  test <- substitute(test)
  caller <- parent.frame()
  server <- function(input, output, session) {
    env$vals <- vals <- shiny::reactiveValues(counts = sce, original = sce)
    env$input <- input
    env$output <- output
    env$session <- session
    for (part in code) eval(part, env)
  }
  eval(bquote(shiny::testServer(.(server), {
    .(test)
    testthat::expect_false(session$isClosed())
  })), caller)
}

# The functions of shiny and its extensions that make an input or output with
# an id, and the ids of those in the code `x`, for example of a UI file
.idsIn <- function(x) {
  ids <- character()
  walk <- function(x) {
    if (!is.call(x)) return()
    name <- x[[1]]
    if (is.call(name) && identical(name[[1]], quote(`::`))) name <- name[[3]]
    isElement <- is.name(name) && !grepl("^(update|render)", name) &&
      grepl("(Input|Output|Buttons?|ButtonBusy|Link|Group|Switch|Bttn)$", name)
    if (isElement && length(x) > 1) {
      args <- as.list(x)[-1]
      named <- intersect(c("inputId", "outputId"), names(args))
      id <- if (length(named) > 0) args[[named[1]]] else args[[1]]
      if (is.character(id)) ids <<- c(ids, id)
    }
    for (part in as.list(x)) if (!missing(part)) walk(part)
  }
  for (part in as.list(x)) walk(part)
  ids
}

.uiIds <- function(file) {
  path <- system.file("shiny", file, package = "singleCellTK")
  .idsIn(parse(path, keep.source = FALSE))
}
