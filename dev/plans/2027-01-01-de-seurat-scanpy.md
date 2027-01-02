# Fix: DE, Seurat and Scanpy bugs (#841, #845, #846, #847, #849, #851, #857, #702)

Branch `fix/de-seurat-scanpy`, from `devel` at 2.25.7. This is one of three
PRs that are made at the same time and change different files. NEWS and the
version number are changed in one place for all three, not here.

Every problem below was reproduced on `devel` unless it says otherwise. The
Python parts were run with Python 3.12 and the same versions of NumPy, Scanpy,
BBKNN and Scanorama as in CI.

## #841: convertSCEToSeurat() ignores an altExp

**Wrong:** `countsAssay`, `normAssay` and `scaledAssay` accept the name of an
`altExp` or a `reducedDim`, but only values from `assays()` are used. Without a
message, the Seurat object gets the first assay as counts, newly normalized
values, or no scaled data. The issue names two arguments; `countsAssay` and
`reducedDim` names have the same problem, and so do the functions that pass
their `useAssay` on, such as `runSeuratNormalizeData()`.

**Cause:** the check uses `expDataNames()`, which also lists altExps and
reducedDims. The code that copies looks in `names(assays(inSCE))`.

**Change** (`R/seuratFunctions.R`): one helper finds the matrix for all three
arguments. It reads an altExp itself and not with `expData()`, as the issue
suggests: `expData()` only works if the assay in the altExp has the same name as
the altExp, and the scaled data that this package stores does not.

- If an assay and an altExp have the same name, the assay is used, as now.
- In an altExp with several assays, the one with the name of the altExp is used,
  otherwise the first.
- Genes are matched by name and put in the order of the object. A name is only
  used if it can't be seen to mean another gene (see "Which gene is which").
- Genes that the object doesn't have are left out with a warning (see below).
- An altExp with all genes is used.
- `scaledAssay` may have fewer genes, because Seurat allows that.
- `countsAssay` with fewer genes: stop, and say how many genes are missing.
- `normAssay` with fewer genes: normalize the counts, as now, but give a warning
  that the values of the altExp weren't used (see decision 3).
- The name of a `reducedDim` is an error.

**Genes that the object no longer has** (changed after review). Subsetting the
genes of an object, as in `sce[1:150, ]`, doesn't subset its altExps. At first,
an unknown gene was an error for all three arguments, so that
`runSeuratHeatmap(sce[1:150, ], useAssay = "seuratScaledData")` stopped, against
decision 3. Now:

- The rows of the other genes are still right, so they are used for all three
  arguments, with a warning that names the genes that are left out. Ignoring
  `scaledAssay` instead would give an object without scaled data, and PCA would
  then fail without saying why.
- After that, the rules for fewer genes above apply. So `normAssay` gives one
  warning and normalized counts, as before.
- An altExp without any gene of the object can't be used for `countsAssay` and
  `scaledAssay` (error). `normAssay` gives the same warning as above, because
  all variable genes may have been removed.
- `.convertToMatrix()` failed for a matrix with one row, which such an altExp can
  have now.

**Which gene is which** (changed after review). Seurat calls both "A_1" and
"A-1" "A-1", and a second "TBCE" "TBCE.1". If a gene is then removed from the
object, the name in the altExp can be that of another gene, which would get the
wrong values. A wrong gene is worse than an error, so there is one rule: match a
name only if nothing shows that it can mean another gene. Otherwise stop, or for
`normAssay` give a warning and normalize the counts.

- The altExps that this package makes from Seurat's results now store the
  original gene names in their `rowData` (`sctkGeneName`), or `NA` for a name
  that several genes had. They are matched by these names only. Genes with `NA`
  are unclear, unless the object has no gene with such a name any more. No other
  code reads this column. `exportSCE()` writes it with the other `rowData`.
- Other altExps are those of the user and those in objects saved by earlier
  versions. If the row names are identical to those of the object, they are
  matched by position. Else, a name is unclear if the object or the altExp has
  it more than once (after changing "_" and "|" to "-", if the altExp can have
  Seurat's names), or if the altExp has "TBCE.1" and the object only has "TBCE".

This can't notice two cases. Without the stored names, nothing shows a mix-up if
the altExp and the object each have only one of two such genes. For example, the
altExp has the scaled "A_1" as "A-1", and the object has lost "A_1" but still has
"A-1". It can also be hidden if a gene with the missing name was added later.
And genes with the same name that only changed places look unchanged if the
altExp is matched by position. So do different genes with the same name: for
example, a user's altExp has the first and second of three genes "TBCE", and the
object kept the second and third. Objects with duplicated names now stop for
`runSeuratPCA(scale = FALSE)` with the scaled data, also if no gene was removed.
On `devel`, this call always failed.

`.isRawAssay()` and `.checkLogNormalized()` will read altExps too. Otherwise
raw counts in an altExp would now be scaled without being normalized.

Some of our own code passes `"seuratScaledData"`, which usually has only the
variable genes, where normalized data are expected. To avoid the warning there,
`reportSeuratDimRed.Rmd` (two chunks, in the calls and in the parameter lists,
which are stored and reused by the app) changes to `"seuratNormData"`, which
`runSeuratPCA()` already uses. So does the default of `runSeuratICA()`, but only
with `scale = TRUE`. With `scale = FALSE` it stays `"seuratScaledData"`, which is
right there. If there is no `"seuratNormData"`, `runSeuratICA()` stops, as
`runSeuratPCA()` does.

**Results change:** yes, if an altExp with all genes is given by name: its values
are now used. This includes `useAssay = "seuratScaledData"` if all genes were
scaled. Those values are then scaled a second time, which changes PCA, JackStraw
and heatmaps slightly. The report and the ICA give the same numbers, unless the
data were normalized in another way than Seurat's default. Then the new numbers
fit the PCA.

**Test:** the two cases in the issue, `countsAssay`, a gene order that differs,
fewer genes for each argument, genes that were removed from the object, an
altExp without any of its genes, a table of duplicated and similar names with
removed and reordered genes that compares each value with its source gene, a `reducedDim` name, gene
names with "_", and raw counts in an altExp with `runSeuratScaleData()`, for both
Seurat assay classes.

## #845: unclear errors in the DE, marker, abundance and TSCAN functions

All ten cases were reproduced. Four related ones were found:

- Missing cluster labels also give unclear errors in `runFindMarker()` and
  `runTSCAN()`.
- `runTSCAN()` stops with "zero cells in one of the clusters" if a factor has an
  unused level, which is common after subsetting.
- `getFindMarkerTopTable()` is always empty for markers of a `reducedDim`,
  because it removes names that aren't genes.

| Case | Change |
|---|---|
| Missing values in a covariate (ANOVA, Limma, MAST, DESeq2) | `.formatDEAList()` stops and names the covariate and the number of cells |
| `runANOVA()`, unused factor level | Drop the level, as Limma and MAST do |
| `runANOVA()`, covariate that determines the groups | Use the check that Limma and MAST have |
| `runMAST()`, fewer than two expressed genes | Stop before MAST is called, and name `wilcox`, `Limma` and `ANOVA`, which can test one gene |
| `runFindMarker()`, no gene passes, also after the expression filters | Warning, and an empty table with the usual columns |
| `runFindMarker(useReducedDim = )` | It takes priority over the default `useAssay`, as in the DE functions. The help page says so |
| `getFindMarkerTopTable()` for a `reducedDim` | Compare with the names of the dimensions |
| `diffAbundanceFET()`, `runFindMarker()`, `runTSCAN()`: missing cluster labels | Stop, and name the argument and the number of cells |
| `runTSCAN()`, cluster with one cell | Stop, and name the cluster. Two cells are enough |
| `runTSCAN()`, unused factor level | Drop the level |

- The issue suggests one check for all DE methods. That would stop the Wilcoxon
  method, which ignores covariates and works today, so that method is left out.
- Only the cells of the two groups are checked. Missing values in other cells
  don't matter, and such analyses work today.
- `diffAbundanceFET()` checks the labels of all cells. Today, any missing label
  gives the error, also in cells that aren't in `control` or `case`.
- `plotFindMarkerHeatmap()` stops with a clear message if no marker passes its
  filters.
- Help page of `runFindMarker()`: covariates apply to MAST, but not to
  `"wilcox"`.

**Results change:** no, except that `getFindMarkerTopTable()` is no longer empty
for a `reducedDim`. Every other changed input gives an error today.

**Test:** one for each row, which checks the message or the table, and one that
`wilcox` still works with missing values in a covariate. During development, the
full result tables of all five DE methods, with and without covariates, are
compared before and after the change and must be identical. Stored numbers in a
test would break with new versions of MAST or DESeq2.

## #846: plotMASTThresholdGenes() never finishes for small gene sets

**Wrong:** the function runs without end for fewer than 30 expressed genes (20
genes were stopped after 20 seconds; 30, 31, 35 and 40 finish). For a
`reducedDim` it gives an unclear error.

**Cause:** MAST merges bins until each has 30 genes. `runMAST()` has a check for
this since 2.25.6, the plot function (`R/plotDEAnalysis.R`) doesn't. Two more
functions call MAST in the same way: `plotDEGViolin()` and `plotDEGRegression()`
with `threshP = TRUE`, which isn't the default. They use only the plotted genes,
so they never finish either if there are fewer than 30 (confirmed with 29).

**Change:** move the check from `runMAST()` to a small helper that all four use,
and stop for the name of a `reducedDim`. It counts the genes that are expressed
in the cells used, not all rows, because the two DE plots keep genes without any
expression. Each function says what the user can do
there. The button in the app is in the app PR.

**Results change:** no. **Test:** for each plot function, 29 genes and a
`reducedDim` give the message. 30 genes give a plot. The tests have a time limit,
so they can't block CI.

## #847: Seurat functions fail for gene names with "_"

**Wrong:** Seurat changes "_" and "|" in gene names to "-". Functions that pass
the original names to Seurat fail. Confirmed for `runSeuratPCA()` and
`runSeuratICA()`, with and without scaling, also with `useFeatureSubset = NULL`
if no variable genes were selected, and for all five plot types of
`plotSeuratGenes()`. `runSeuratHeatmap()`, `computeHeatmap()`,
`runSeuratScaleData()` and `runSeuratFindMarkers()` take their names from the
Seurat object and work.

**Change** (`R/seuratFunctions.R`): one helper translates names by their
position in the object, not with `gsub()`, because "A_1" and "A-1" would become
the same. PCA and ICA use it in one shared function for their identical code.

`plotSeuratGenes()` is also called with the names from the marker table, which
are Seurat's names. It will accept both kinds. If a name can mean two genes, it
keeps today's meaning (Seurat's name) and gives a warning. Names that aren't
genes are passed on unchanged. For a single gene, dot plots and heatmaps add a
second gene, which is chosen from the original names. It must be a translated
name too, and not the plotted gene.

**Results change:** no, these calls failed. **Test:** PCA and ICA give the same
values for names with and without "_" and "|"; the same with "A_1" and "A-1" in
one object; all five plot types with one and two genes, names from the marker
table, and a name with two meanings; both assay classes.

## #849: the feature selection report replaces the chosen genes

**Wrong:** with `forceRun = FALSE`, `reportSeuratFeatureSelection()` still
selects the genes again with "vst" (30 chosen genes became 50 others). With the
older assay class the report can't be made.

**Cause:** the template looks in `obj$RNA$var.features` in two places.

**Change** (`reportSeuratFeatureSelection.Rmd`): decide once, at the start, with
`getSeuratVariableFeatures()`, and use that in both chunks. The issue suggests
changing the condition in both, but the second chunk runs after the genes are
selected. It would always find genes then, and would no longer store
`hvgParams`, which the app reads. If existing genes are used, the report stores
`hvgNumber`, `totalFeatures` and `labelPoints`, and the text no longer says that
they come from "vst" and that their number is `variable.features`.

Also in this template:

- `runHVG = FALSE` does the opposite of its help page and always selects the
  genes again. They are now selected only if there are none, or if both
  `runHVG` and `forceRun` are `TRUE`.
- Label at most as many genes as there are. It is always 10 now.
- Kept genes of an imported Seurat object may not have the statistics for the
  plot. The report then says so and leaves out the plot, instead of failing.
- Don't load `ggpubr` and `kableExtra`, which the template doesn't use. `ggpubr`
  isn't in `DESCRIPTION`, so the report fails where it isn't installed.

In `reportSeuratDimRed.Rmd` (found in review):

- The PCA used the genes in the `"hvf"` column, which only `runSeuratFindHVG()`
  makes. An imported object doesn't have it, and it can hold the genes of an
  earlier selection. The PCA now uses the variable genes of the Seurat object
  (`useFeatureSubset = NULL`), and `"hvf"` only if there are none.
- The text named `variable.features` as the number of genes in the PCA. It now
  gives the number that the PCA has.

`forceRun` is `TRUE` by default, so by default the genes are still selected
again. That is documented and doesn't change.

**Results change:** yes, with `forceRun = FALSE` or `runHVG = FALSE`: the report,
and the object it saves, keep the genes that were chosen and use them for the
PCA. With the default arguments the PCA is identical.

**Test:** knit the template for both assay classes, with and without existing
genes and with `forceRun` and `runHVG`, and check the genes and `hvgParams`. A
trial version of this change was rendered to HTML. For the PCA, knit
`reportSeuratRun.Rmd` with an imported object and one with an older `"hvf"`.

### Found in review: reportSeuratRun() fails with current SeuratObject

**Wrong:** `reportSeuratRun()` always stops with SeuratObject 5.4.0, on `devel`
too. `reportSeuratDimRed.Rmd` and `reportSeuratClustering.Rmd` read the
reductions with `obj$reductions`, but `$` on a Seurat object means a column of
the cell data.

**Change:** use Seurat's `Reductions()`, `[["pca"]]` and `JS()`. Whether the PCA
is run is decided once, at the start. Otherwise the PCA would always be found
afterwards, and its settings, which the app reads, would not be stored. No other
template has this pattern. If `reportSeuratRun()` makes a new PCA, it also makes
existing clusters, tSNE and UMAP again. Otherwise the working check would keep
those of the earlier PCA. `reportSeurat()` does the same for the clusters of its
final resolution. `reportSeuratClustering()` and `reportSeuratResults()` alone keep existing clusters, as before. This has its own commits.

**Results change:** no, the reports failed. **Test:** knit `reportSeuratRun.Rmd`
with all of its templates, with existing results that are kept or made again,
and with JackStraw scores.

## #851: runScanpyFindHVG(altExp = TRUE)

**Wrong:** confirmed with Scanpy. `"cell_ranger"` always fails. `"seurat"` fails
unless the altExp has as many genes as the main object, and then stores the
altExp's statistics in the main object. `"seurat_v3"` has the same code, but
wasn't run, because it needs the Python package `scikit-misc`.

**Cause:** the code for altExps reads genes from one object and writes to the
other.

**Change** (`R/scanpyFunctions.R`): run the function on the altExp itself and put
the result back into it. This replaces all separate altExp code. An unknown
`altExpName` gives a clear message. The help page explains both arguments.

**Results change:** only for `"seurat"` with an altExp of the same size: the
statistics are now in the altExp. Nothing in the package, app or articles uses
`altExp = TRUE`.

**Test:** the existing stand-in for Scanpy, for an altExp with fewer genes in
another order, for two methods. The main object must stay the same. One more
test uses the real Scanpy if it is installed.

### Found in review: Scanpy fails for a reducedDim with column names

**Wrong:** `runScanpyFindClusters()`, `runScanpyUMAP()` and `runScanpyTSNE()`
stop with `InvalidIndexError` if the reducedDim has column names, such as "PC1"
from scater. The result of `runScanpyPCA()` has none.

**Cause:** zellkonverter converts such a matrix to a pandas table, and Scanpy
takes the first `dims` columns as from an array.

**Change** (`R/scanpyFunctions.R`, added with the maintainer's OK on
2027-01-02): these functions give Scanpy a copy without column names. The object
that is returned keeps its names.

**Results change:** no. These calls always failed.

**Test:** stand-ins record what Scanpy gets. With the real Scanpy, the results
are the same with and without column names. CI has no `leidenalg`, so the real
clustering is only tested on a computer that has it.

## #857 and #702: the BBKNN and Scanorama tests, and broken Python installs

**Wrong:** there are four problems. The CI log and local runs show that the
change suggested in #857 isn't enough.

1. The tests are left out, as #857 says: no Python is running when the file is
   read.
2. Even if they ran, they would be skipped in CI. The workflow installs the
   modules in Python 3.12 and selects it with `use_python()`, but `R CMD check`
   runs the tests in a new R session. There, reticulate downloads its own Python
   with NumPy only. The Ubuntu log shows this: "Downloading cpython-3.13.18".
3. `runSCANORAMA()` fails with the current Python packages. It uses `np.NAN`,
   which NumPy 2.0 removed. It also fails for sparse matrices, the usual format
   of single-cell data, because Scanorama only accepts another sparse format.
4. `sctkPythonInstallVirtualEnv()` makes an environment in which BBKNN, Scanpy
   and louvain can't be loaded ("Numba needs NumPy 2.5 or less"). It installs the
   packages one by one and ignores what is installed, so a later package
   replaces the NumPy that an earlier one needs. This fits the report in #702:
   BBKNN was installed, but R said that it couldn't be found.

`runBBKNN()` itself works with current packages.

**Change:**

- `tests/testthat/test-batchCorrection.R`: replace the conditions by
  `skip_if_not(reticulate::py_module_available(...))` in each test. This starts
  Python, and skipped tests are reported. The check whether Python is already
  running is removed.
- `.github/workflows/R-CMD-check.yaml`: one step that sets `RETICULATE_PYTHON`
  to the Python that has the modules. The new R session and the coverage step get
  it too. Only on Ubuntu (see decision 1). This is the only way to run these
  tests in CI.
- `R/runBatchCorrection.R`: use `np.nan`, and convert sparse values to the
  format that Scanorama accepts.
- `R/reticulate_setup.R`: install all packages in one step, so that pip chooses
  versions that fit together. `ignore_installed = TRUE` stays. Add
  `"setuptools<81"` to the list, because louvain needs a module
  (`pkg_resources`) that newer versions don't have. With both changes, all the
  modules load, and `pip check` finds no conflict.

**Results change:** no for `runBBKNN()`. `runSCANORAMA()` fails today with NumPy
2 or sparse data. For dense data and an older NumPy, the values stay the same.

**Test:** both functions store finite values of the right size. Scanorama gives
the same result for dense and sparse input. A test with a stand-in for
reticulate checks that all packages are installed in one call. In a trial copy
with these changes and the Python versions from CI, the BBKNN, Scanorama and
other Python tests ran and passed on macOS.

**Closes #702?** Yes. The unclear message was fixed in 2.25.6, and the cause
most likely is an environment with packages that don't fit together. But its
reporter used the Conda installer, which couldn't be tested here (no Conda), so
please ask for a new report if it still happens.

## Left out

- `runBBKNN()` gives slightly different values each time. It has no `seed`
  argument. New issue.
- Covariates that repeat each other still give "system is exactly singular" in
  `runANOVA()`. New issue.
- `gene.id` in the marker table and `getSeuratVariableFeatures()` keep Seurat's
  names. The app passes them straight to Seurat, so a change would break it.
- `"seurat_v3"` needs `scikit-misc`, which the installers don't include.
- The Conda installer, because it can't be tested here. It still installs
  its Conda packages one by one, and louvain probably can't be loaded there.
- `reportSeurat.Rmd` also says "vst" and the number in `variable.features` in its
  summary, even if other genes are kept. The other Seurat templates load
  `ggpubr` too. New issue.
- `reportSeuratDimRed()` on its own stops with "object 'significant_PC' not
  found", unless `plotJackStraw = TRUE`. Only `reportSeuratRun()` sets this
  number. New issue.
- `runDimRed = FALSE`, `plotTSNE = FALSE` and `plotUMAP = FALSE` still run these
  steps in the reports, against their help. New issue.

## Files

`R/runDEAnalysis.R`, `R/plotDEAnalysis.R`, `R/runFindMarker.R`,
`R/plotFindMarkerHeatmap.R`, `R/abundance.R`, `R/runTSCAN.R`,
`R/seuratFunctions.R`, `R/scanpyFunctions.R`, `R/runBatchCorrection.R`,
`R/reticulate_setup.R`, `R/miscFunctions.R`, their `man/` pages (generated),
`inst/rmarkdown/seurat/reportSeuratFeatureSelection.Rmd`,
`inst/rmarkdown/seurat/reportSeuratDimRed.Rmd`,
`inst/rmarkdown/seurat/reportSeuratClustering.Rmd`,
`.github/workflows/R-CMD-check.yaml`. Tests: `test-deg.R`,
`test-diffAbundanceDET.R`, `test-trajectory.R`, `test-seuratConversion.R`,
`test-seuratFunctions.R`, `test-scanpyHVG.R`, `test-batchCorrection.R`,
`test-pythonModules.R`, and new `test-seuratReports.R` and
`test-scanpyReducedDim.R`.

About 350 changed lines without tests and `man/`. One commit for each issue. The
workflow and the BBKNN test of #857 have a separate commit, because they
aren't ported.

## Draft NEWS

* `convertSCEToSeurat()` now uses the values of an `altExp` that is given as
  `countsAssay`, `normAssay` or `scaledAssay`. Before, it ignored them without a
  message. This also applies to Seurat functions with the name of an `altExp` in
  `useAssay`. Rerun these if the `altExp` has all genes. If it has fewer, there
  is now a warning or an error. Genes that were removed from the object are left
  out with a warning. If gene names can mean more than one gene, there is an
  error, or a warning for normalized data. By default, `runSeuratICA()` now uses
  `"seuratNormData"` if `scale = TRUE` (#841).
* The differential expression functions, `runFindMarker()`,
  `diffAbundanceFET()` and `runTSCAN()` now say what is wrong if covariates or
  cluster labels are missing, if a cluster has one cell, or if there are too few
  genes. `runFindMarker()` gives an empty table and a warning if no gene passes
  the filters, and uses `useReducedDim` when it is set.
  `getFindMarkerTopTable()` now works for such markers. `runANOVA()` and
  `runTSCAN()` now accept factors with unused levels (#845).
* `plotMASTThresholdGenes()`, and `plotDEGViolin()` and `plotDEGRegression()`
  with `threshP = TRUE`, now stop with a message for fewer than 30 expressed
  genes. Before, they never finished (#846).
* `runSeuratPCA()`, `runSeuratICA()` and `plotSeuratGenes()` now work for gene
  names with "_" or "|" (#847).
* `reportSeuratFeatureSelection()` and `reportSeuratRun()` now keep the variable
  genes that were already selected if `forceRun` or `runHVG` is `FALSE`, also
  for imported Seurat objects, and use them for the PCA. They also work with the
  older Seurat assay class (#849).
* `reportSeuratRun()` and `reportSeuratClustering()` no longer fail with
  SeuratObject 5.4. If `reportSeuratRun()` makes a new PCA, it also makes
  tSNE, UMAP and the clusters in the report again.
* `runScanpyFindHVG()` now works with `altExp = TRUE`, and stores the results in
  the `altExp` (#851).
* `runScanpyFindClusters()`, `runScanpyUMAP()` and `runScanpyTSNE()` now work for
  dimension reductions with column names, which stopped with an error.
* `runSCANORAMA()` now works with NumPy 2 and with sparse matrices (#857).
* `sctkPythonInstallVirtualEnv()` now installs Python packages that fit
  together. Before, BBKNN, Scanpy and louvain could be installed but not loaded. If you
  have this problem, install them again under a new `envname` (#702).

## Port to RELEASE_3_24

Yes: #841 (wrong values), #847 (common crash), #857/#702 without the workflow and
test parts (functions that fail, broken install). Also the `reportSeuratRun()`
fix without #849, because the report always fails there (added on 2027-01-02). No:
#845, #846, #849, #851, and Scanpy with column names.

## Decisions (approved by the maintainer on 2027-01-01)

1. **Python tests in CI run on Ubuntu only.** On macOS and Windows they are
   reported as skipped. The functions behave the same everywhere, and Python
   inside R on Windows couldn't be tried here. CI installs the newest Python
   packages, so a new release of one of them can make these tests fail.
2. **Missing cluster labels in `diffAbundanceFET()` are an error.** Leaving the
   cells out changes the fractions and the test, so that is the user's choice.
3. **`normAssay` with an altExp that has only some of the genes gives a warning,
   and the counts are normalized as before.** Scripts that pass
   `"seuratScaledData"` keep working with the same numbers, and the user learns
   that those values aren't used.
