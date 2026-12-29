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
   Also `.ggDensity()`, which passed the plotted *values* to `aes_string()`:
   a single text value (one cell per sample) was parsed and run when the
   plot was drawn; it now maps the data frame column.
   `.data[[x]]` is a pure column lookup and never parses `x`. `aes_string`
   with a *literal constant* (e.g. `"color"`) is not a vulnerability and is
   left for a separate deprecation cleanup.

2. **Covariate / batch / assay names pasted into `as.formula()`.** New
   internal helper `.sctkSafeTerms()` (`R/sctkInputSafety.R`) copies the
   needed columns under safe placeholder names and returns those names, so
   the formula is built only from developer-controlled tokens. The design
   matrix values are unchanged (only output column names differ, which no
   caller depends on). Applied in `runComBatSeq()` and the ComBat-SVA batch
   term and `runZINBWaVE()` (which now passes zinbwave a design matrix
   built from the placeholder instead of the formula string "~<batch>")
   (`R/runBatchCorrection.R`), in `runDESeq2`/`runLimmaDE`/`runANOVA`
   (`R/runDEAnalysis.R`), and in the `lm()` formula of
   `plotDEGRegression()`. `runMAST()` renames its covariate columns to the
   same placeholders inline, because it builds its data table itself.
   `.sctkSafeTerms()` keeps non-syntactic names from a Bioconductor
   `DataFrame` (`as.data.frame(optional = TRUE)`). In the DE functions only
   the covariate columns are renamed, before they join the `condition`
   column, so a covariate named `condition` is modelled, not confused with
   the groups. The TSCAN trajectory plots also move to `.data[[...]]`
   (their names are cleaned by TSCAN today; this removes the dependence). The DESeq2 reduced-model
   string shape is preserved exactly (safe tokens only) so results do not
   change. `runComBatSeq()` builds its annotation table with
   `check.names = FALSE`, so non-syntactic names are found (before, they
   were rewritten and the call failed).

3. **`data.table::fread(path)` → `fread(file = path)`** in the CellRanger
   (and so BUStools), SEQC, and Optimus importers, the count-matrix input of
   the command-line QC pipeline (`qcInputProcess()` in `R/sctkQCUtils.R`),
   and conditionally in `readSingleCellMatrix()`.
   Passing a path positionally lets `fread` run a missing path that contains
   a space as a shell command; `file=` disables that heuristic.

4. **Optimus `.npy`: no unrestricted unpickling** (`R/importOptimus.R`).
   `allow_pickle = TRUE` executes code from a crafted array. Optimus writes
   its index files as object arrays (the shipped example is `'|O'`), so
   `allow_pickle = FALSE` cannot read them. New internal
   `.sctkLoadNpyStrings()` reads them with a restricted unpickler that
   allows only numpy's `_reconstruct`, `scalar`, `ndarray` and `dtype`
   (`scalar` rebuilds numpy string items), and requires an array of
   strings; a bytes array is decoded, as a full load would give. Tested on the shipped example (numpy 2.6); the full
   `importOptimus()` run needs scipy, which this dev env lacks.

### inst/shiny

5. **Directory browser path traversal.** The import handlers rebuild a path
   from `input$<dir>$path` by hand, bypassing shinyFiles' own `..` guard.
   New internal helper `.sctkResolveDirSelection()` (`R/sctkInputSafety.R`,
   in R/ so it is tested) splits each segment on `/` and `\`, rejects any
   `..` part and any unknown root, and refuses outright when the browser is
   turned off; used at the three sites in `server.R`, whose observers also
   skip work when the browser is off. With the browser off, the three
   directory paths start empty, so the import OK buttons show their
   "no directory selected" message instead of using the app's working
   directory.

6. **`allowLocalFileAccess` switch (defense-in-depth, default `TRUE`).**
   New `singleCellTK(allowLocalFileAccess = TRUE)` argument, passed as a
   shiny option, and the `SCTK_ALLOW_LOCAL_FILE_ACCESS` environment
   variable for deployments that run the app folder directly (Shiny
   Server). The server-directory browser is off if either turns it off; an
   unrecognised variable value turns it off. Decided by the internal helper
   `.sctkAllowLocalFileAccess()`. Default preserves current behavior.
   The RDS upload handler is deliberately not gated: it is an upload, not
   server-file access, and plain `readRDS()` does not run code on load.

## Tests

`tests/testthat/test-security-input.R`: crafted covariate names (Limma DE,
ComBat-Seq) must not execute (the payload would set an R option, which must
stay unset) and the analysis must still complete; `.sctkSafeTerms()` must
give the same design matrix as a benign column; `.sctkAllowLocalFileAccess()`
must honour both settings; `.sctkResolveDirSelection()` must refuse `..`
in every form tried, unknown roots, and any selection when the browser is
off; `.sctkSafeTerms()` must keep non-syntactic `DataFrame` names. The
A covariate's name must not change DE results (ANOVA, limma); the
restricted `.npy` loader must match a full load of the shipped Optimus
files, of an object array of numpy string items and of a bytes array, and
refuse a crafted file. The ZINBWaVE, plot and import fixes were checked by
running proofs of concept against the unfixed and fixed trees.

## Checks / release

- Version bump 2.25.2 → 2.25.3 (devel) and 2.24.1 → 2.24.2 (release port
  of the same commits to `RELEASE_3_24`, branch
  `fix/shiny-input-code-execution-3.24`).
- NEWS entry under the new version on each branch.
- `make docs` after editing `R/singleCellTK.R` roxygen.
- Hand off before any push; push path is the advisory fork, not `devel`.
