# Messages about Python modules that can't be used (#702)

# Python modules that are found, but raise an error when they are loaded.
# Versions that are already loaded are set aside and restored afterwards.
localBrokenModules <- function(modules, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  for (module in modules) {
    writeLines(paste0("raise ImportError('", module, " is broken')"),
               file.path(dir, paste0(module, ".py")))
  }
  py <- reticulate::py_run_string(paste(
    "def hide(path, names):",
    "    import sys, importlib",
    "    loaded = {k: v for k, v in sys.modules.items()",
    "              if k.split('.')[0] in names}",
    "    for k in loaded:",
    "        del sys.modules[k]",
    "    sys.path.insert(0, path)",
    "    importlib.invalidate_caches()",
    "    return lambda: (sys.path.remove(path), sys.modules.update(loaded))",
    sep = "\n"), local = TRUE)
  restore <- py$hide(dir, as.list(modules))
  withr::defer(restore(), envir = env)
}

test_that("the error of an installed Python module is shown (#702)", {
  skip_if_not(reticulate::py_available(initialize = TRUE),
              "Python is not available")
  data("scExample", package = "singleCellTK", envir = environment())
  localBrokenModules(c("bbknn", "scanorama", "scrublet"))

  expect_warning(result <- runBBKNN(sce), "bbknn is broken")
  expect_identical(result, sce)
  expect_warning(result <- runSCANORAMA(sce), "scanorama is broken")
  expect_identical(result, sce)
  expect_warning(result <- runScrublet(sce), "scrublet is broken")
  expect_identical(result, sce)
})

test_that("a missing Python module still gets installation advice (#702)", {
  skip_if_not(reticulate::py_available(initialize = TRUE),
              "Python is not available")
  expect_warning(available <- .checkPythonModule("sctk_no_such_module"),
                 "Cannot find python module.*sctkPythonInstallConda")
  expect_false(available)
  expect_warning(.checkPythonModule("sctk_no_such_module"),
                 reticulate::py_config()$python, fixed = TRUE)
  # Python gives an error when it looks for a part of a missing module
  expect_warning(.checkPythonModule("sctk_no_such_module.part"),
                 "Cannot find python module")
  expect_no_warning(available <- .checkPythonModule("json"))
  expect_true(available)
})

test_that("advice is given when there is no Python (#702)", {
  noPython <- function(...) stop("Python not found")
  local_mocked_bindings(import = noPython, py_config = noPython,
                        py_available = function(...) FALSE,
                        .package = "reticulate")
  expect_warning(available <- .checkPythonModule("bbknn"),
                 "Cannot find python module 'bbknn'. Please install",
                 fixed = TRUE)
  expect_false(available)
})

test_that("the virtual environment is installed in one step (#702)", {
  # Packages that are installed one by one can replace the version of a
  # package that an earlier one needs
  calls <- list()
  local_mocked_bindings(
    virtualenv_create = function(...) "env",
    virtualenv_install = function(...) calls[[length(calls) + 1]] <<- list(...),
    .package = "reticulate"
  )
  path <- sctkPythonInstallVirtualEnv("env", selectEnvironment = FALSE)
  expect_identical(path, "env")
  expect_length(calls, 1)
  expect_identical(calls[[1]]$envname, "env")
  expect_true(all(c("numpy", "scanpy", "louvain", "scanorama", "bbknn") %in%
                    calls[[1]]$packages))
  # louvain needs pkg_resources, which newer versions don't have
  expect_true("setuptools<81" %in% calls[[1]]$packages)

  calls <- list()
  sctkPythonInstallVirtualEnv("env", packages = c("a", "b"),
                              selectEnvironment = FALSE)
  expect_length(calls, 1)
  expect_identical(calls[[1]]$packages, c("a", "b"))
})
