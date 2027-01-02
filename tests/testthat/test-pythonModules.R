# Installing Python packages (#702)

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
