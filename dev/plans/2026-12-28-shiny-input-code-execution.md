# Fix: code execution through user-controlled names in the Shiny app

Private security work. Do not open a public issue or PR; this ships through
the GitHub Security Advisory private fork, as GHSA-9j4c-f7c8-9hvf did. One
combined advisory covers all items.

## Background

The 2.24.1/2.25.1 fix (GHSA-9j4c) closed the result-table and cell filters.
A follow-up audit (2026-12-28) found more paths where a string that
originates from the browser or from uploaded data is pasted into something
that parses it as R (or Python, or a shell command). Findings 1–3 were
confirmed to execute on the installed package; 4 is a known pickle
primitive confirmed by code path; 5 is defense-in-depth (plain `readRDS`
is not a load-time RCE, but loading untrusted serialized data is unsafe on
a shared instance).

## Changes

### R/ (the core of the advisory)

1. **`aes_string()` with data/user-derived names → `aes(.data[[...]])`.**
   Sites where the string comes from an axis label, dimension name, or assay
   name: `.ggScatter()` (`R/ggPlotting.R`), `plotPCA()`, `plotUMAP()`,
   `plotTSNE()`, and the regression/violin plots in `R/plotDEAnalysis.R`.
   `.data[[x]]` is a pure column lookup and never parses `x`. `aes_string`
   with a *literal constant* (e.g. `"color"`) is not a vulnerability and is
   left for a separate deprecation cleanup.

2. **Covariate / batch / assay names pasted into `as.formula()`.** New
   internal helper `.sctkSafeTerms()` (`R/sctkInputSafety.R`) copies the
   needed columns under safe placeholder names and returns those names, so
   the formula is built only from developer-controlled tokens. The design
   matrix values are unchanged (only output column names differ, which no
   caller depends on). Applied in `runComBatSeq()` and the ComBat-SVA batch
   term (`R/runBatchCorrection.R`), and in `runDESeq2`/`runLimmaDE`/
   `runANOVA`/`runMAST` (`R/runDEAnalysis.R`). The DESeq2 reduced-model
   string shape is preserved exactly (safe tokens only) so results do not
   change.

3. **`data.table::fread(path)` → `fread(file = path)`** in the CellRanger,
   SEQC, and Optimus importers, and conditionally in `readSingleCellMatrix()`.
   Passing a path positionally lets `fread` run a missing path that contains
   a space as a shell command; `file=` disables that heuristic.

4. **Optimus `.npy`: `numpy$load(allow_pickle = TRUE)` → `FALSE`**
   (`R/importOptimus.R`). `allow_pickle = TRUE` executes code from a crafted
   array. **Needs maintainer verification** that genuine Optimus index files
   still load (no numpy in this dev env).

### inst/shiny

5. **Directory browser path traversal.** The import handlers rebuild a path
   from `input$<dir>$path` by hand, bypassing shinyFiles' own `..` guard.
   New app helper `.resolveShinyDirSelection()` (`inst/shiny/helpers.R`)
   rejects any `..` segment; used at the three sites in `server.R`.

6. **`allowLocalFileAccess` switch (defense-in-depth, default `TRUE`).**
   New `singleCellTK(allowLocalFileAccess = TRUE)` argument, passed as a
   shiny option. When `FALSE`, the server-directory browser and the
   arbitrary-RDS/serialized-object importers refuse, for shared/public
   deployments. Default preserves current behavior.

## Tests

`tests/testthat/test-security-input.R`: each asserts a crafted input does
**not** execute (writes a marker file that must be absent afterwards) and
that legitimate input still produces the expected result. Written to fail
on the current code.

## Checks / release

- Version bump 2.25.2 → 2.25.3.
- NEWS entry under the new version.
- `make docs` after editing `R/singleCellTK.R` roxygen.
- Hand off before any push; push path is the advisory fork, not `devel`.
