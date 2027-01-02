# Fix the Shiny app's tabs and startup

Issues #850, #854, #855, #856, #802, #615, and the app part of #846, plus an
empty download on the Find Marker tab. #801 and #803 need no code of their own
(see below). One PR into `devel`, only in
`inst/shiny/` and its tests. Code is from `devel` at 2.25.7.

Each problem below was reproduced in the running app with headless Chrome,
unless it says otherwise. The object was `scExample` without empty droplets,
with a PCA and two extra `colData` columns.

## What changes

### 1. Scanpy clustering and FastMNN always stop (#850)

**Wrong:** on the Clustering tab, both Scanpy algorithms stop with "unused
arguments (algorithm, useReduction)". On the Batch Correction tab, FastMNN
always stops with "unused argument (pcInput)". The issue doesn't mention
FastMNN.

**Cause:** `server.R` uses argument names that `runScanpyFindClusters()` and
`runFastMNN()` don't have. All calls in the app were compared with the
functions' arguments (about 7,800 calls, including the `do.call()` lists,
which were checked by hand). These two are the only mismatches.

**Correction to the issue:** Scanpy does have a `reducedDim` selector. The
K-means selector is also shown for Scanpy, so no new one is needed.

**Change:**

- Scanpy: pass `method` and `useReducedDim`.
- FastMNN: pass `useReducedDim` if "Use low-dimension input instead" is
  ticked, otherwise `useAssay`.
- Four more problems in the same Scanpy code, found by reading it. They would
  show as soon as the call works:
    - The result is stored under the name as typed, but plotted under the name
      with spaces replaced by `_`. Use the second for both.
    - The default name contains the resolution of the Seurat box. Use the
      Scanpy box, and update the name when it changes, but not after the user
      typed another one.
    - The name box stays turned off after Seurat was selected. Turn it on.
    - Without Python, `runScanpyFindClusters()` only gives a warning and
      returns the object unchanged. The app would then plot a column that
      doesn't exist, or the column of an earlier run with the same name. Remove
      an old column with that name from the copy that is passed on, and stop with
      a message that Scanpy isn't available if no column comes back. The app's
      object is only replaced if the run worked. Also stop if no `reducedDim` is
      selected, as for K-means.
- Added during the work: `runScanpyFindClusters()` stops for a `reducedDim` with
  column names, such as a PCA of scater ("InvalidIndexError"). This was seen in
  the first real run with Scanpy. The app passes the matrix without names, as
  `externalReduction`. As for Seurat, it uses at most the dimensions that the
  matrix has; the default of 10 would fail for a UMAP. The function itself
  (`R/scanpyFunctions.R`) isn't changed here, so the same call still fails in
  the console.

**Results:** none change, because neither worked before.

**Test:** compare every call in the app's R files to a singleCellTK function
with its arguments (`match.call()`). It fails today for exactly these two
calls. A second test runs the "Run" code with a stand-in for
`runScanpyFindClusters()`, and checks the arguments, the name, and the message
if nothing was added.

### 2. Lists that stay empty if the app starts with an object (#854)

**Wrong:** after `singleCellTK(inSCE = sce)`, these are empty: the sample
variable on the QC tab, the SoupX cluster variable, and "Gene set by" on the
gene set tab. Without a sample variable, the QC code looks up a column with
an empty name, which is an error. The gene lists that are filled by the same
code are affected too.

**Cause:** the import code calls about 15 update functions, such as
`updateColDataNames()`. Nothing calls them at startup.

**Change:** move these calls from the import code into one function,
`updateInputsForNewData()`. Call it after an import, as now, and once at
startup, from an observer that runs one time, if the app was given an object.
It contains every `update...()` call of the import code, `cleanGSTable()`, the
gene set database choices, and showing the annotation area. Emptying old
results, closing the import panels, and the "next step" buttons stay in the
import code.

Two of the functions can stop with an error at startup, which would end the
session. Both are made safe:

- `updateFeatureAnnots()`, if `rowData` has no columns, or each column has a
  missing value. An import can also hit the second case.
- `updateAssayInputs()`, if the feature selection method isn't known yet.

Added after the review: an error in one of these updates would end the session
at startup, and keep the later ones from running.

- Each update now runs on its own. The errors are logged and shown in one message,
  and the rest of the page is filled. After an import, the results of the
  earlier object are therefore always cleared.
- A Seurat report without markers, as `reportSeuratDimRed()` makes, stopped with
  an error, because the app expected a table of markers. This part is now left
  out. No report writes this table today.
- `updateFeatureAnnots()` stopped for a nested table in `rowData`. Such columns,
  and lists, are no longer offered as feature IDs or names, which need one value
  for each feature. The same columns no longer stop the colors of
  the heatmap tab and the groups for Seurat's markers, which a report opens on
  the first column.
- The values of the two lists for feature names are now the names of the
  columns, and the examples are only shown. So the lists can keep their
  selection (section 3), and names with spaces work.

An import also adds a `sample` column if there is no `sample` or `Sample`
column, and selects it on the QC tab. Do the same at startup (decision 1).
Move this step into a helper, `.addSampleVariable()`, used by both. At startup
it is applied to both copies of the object (`vals$original` and `vals$counts`),
because the QC tab lists the columns of one and reads the other.

**Results:** none change.

**Test:** run the startup code with `testServer()` with and without an object,
and check which functions are called and what is selected. Let one update fail, at
startup and after an import: the others run, there is one message, and the old
results are gone. Start with a report without markers, and with lists and tables
as annotations. Run `updateFeatureAnnots()` with an empty `rowData` and with missing values in each
column. Test the helper on objects with `sample`, `Sample`, and neither.

### 3. Selections are lost after a run (#855, and the rest of #615)

**What is left of #615:** nothing in the filters. The steps of the issue were
repeated in the running app, and every count is right: 195 cells; 95 with
score > 10; 195 after "Clear"; 45 with score > 15 on the same column; 195 after
removing the filter with "X"; 145 with score > 5. #816, #820 and #822 fixed
this. The issue also says that other tabs have similar problems. They do:

**Wrong:**

- a. After a differential expression run, the conditions of both groups are
  empty. The class is kept.
- b. After filtering, every list of annotations in the app goes back to its
  first entry. In the test, the class or cluster variable on the Differential
  Expression, Find Marker, Clustering, and Batch Correction tabs all changed
  from `grp` to `cell_barcode`, and the covariates were emptied. The same code
  runs after QC, clustering, cell type labeling, deleting data, and editing
  annotations. This can give wrong results without a message: the sample
  variable on the QC tab also goes back, so a second QC run would treat each
  cell barcode as a sample.

**Cause:**

- a. `output$deC1G1UI` and `output$deC1G2UI` draw the boxes again each time the
  object changes, and every analysis stores its result in the object.
- b. `updateColDataNames()`, `updateFeatureAnnots()` and
  `updateReddimInputs()` set new choices without saying what is selected. Shiny
  then selects the first one, or none in a box for several values.

**Change:**

- a. Keep the class and the value of each cell in a `reactiveVal()`, which only
  reacts if they really change. The boxes are drawn again only then. Chosen
  values are kept if the class is the same and the cells that were there before
  still have their values, for example after filtering. Cells are compared by
  name, or by an annotation that is different for each cell, such as the barcode,
  if the object has no cell names. Otherwise the boxes are emptied: cluster
  "1" of one clustering isn't cluster "1" of another, also if both have the same
  name. The comparison is with what the box last showed, because Shiny doesn't
  draw it while its tab is hidden. (Changed after the review: the first version only compared the values,
  and with the last change.)
- A list, nested table or raw vector can't be used as a class. The boxes then
  have no choices.
- b. A small helper, `.keepSelected()`, returns the part of the selection that
  still exists. The three functions use it for every list. If nothing is left,
  the default is used, as now. Lists that already set a selection on purpose,
  such as the sample variable after an import, still do. Boxes for several
  values stay empty if nothing is left. The current selection is read with
  `isolate()`, so that a choice by the user doesn't run the functions again.
- The list of variables on the Pathway tab also goes back when switching between
  VAM and GSVA. The genes on the Bubble Plot tab are emptied after each change
  if the object has a default gene name column. Use the helper in both places. The
  genes are emptied if the names come from another column, or if the genes have
  other names.
- "Columns to display" for the manual selection of cells keeps its columns, but
  its table is drawn again with all of them. Draw it with the selected ones.
- The box for the cluster variable on the Bubble Plot tab
  (`output$bpClusterUI`), and the number boxes of Seurat integration and ZINB-WaVE, are also drawn again after
  each change. Found by reading the code. They get the same treatment: keep the
  variable, and draw the number boxes again only if the number of genes changes.

**Left as it is:** the lists of assays. They deliberately go to the recommended
assay, for example to `logcounts` after normalization. Keeping the old choice
would leave `counts` selected, which is worse.

**Results:** no function gives other results. Users who didn't notice that a
list had gone back will now get the variable that they chose.

**Test:** `.keepSelected()` on its own. With `testServer()`: change the object
without changing the class (selection kept, box not drawn again), remove a
value (only that one is dropped), change the class (emptied), give the cells
other values under the same name (emptied), and change the class twice before the
boxes are drawn (emptied). Use lists and tables as the class. For the three
functions, check that each list gets the current selection, and the default if
it no longer exists.

### 4. "Between NA and NA" in the cell filter (#856)

**Wrong:** as in the issue. The number box also starts empty.

**Cause:** `addFilteringThresholdOptions()` in `partials.R` uses `min()` and
`max()` without removing missing values.

**Change:** use the range of the finite values. If some cells have no value, add
a line: "3 cells have no value. A filter on this column removes them." If no
cell has a value, say so instead of showing the boxes, and show the same message
if the user clicks OK. Without this check, OK would use the numbers of the
previous filter, because Shiny keeps the values of removed boxes.

The heatmap has the same mistake: `circlize::colorRamp2()` stops if a
"Continuous" annotation has missing values. In the two places that compute the
color range, use the finite values. The limits of the "Trim" slider on the same
tab also ignore missing values. The errors were reproduced with the function,
not in the app. (Changed during the work: no extra handling for columns with one
value or none. "Continuous" is only offered for more than 12 different values.)

**Results:** none change.

**Test:** call the function with `c(1, 2, NA)`, values without `NA`, and only
`NA`, and check the text. Check that OK on a column with only `NA` gives the
message, also with numbers from a previous filter. Draw a heatmap with missing
values in an annotation of the cells and of the genes, and check the colors and
the limits of the slider.

### 5. Duplicate ids and the console script (#802)

**Wrong:**

- "Sequencing Depth" and "Number of cells" on the Sample Size Calculator use
  the same ids for four boxes. Both tabs use the value that was typed last. In
  the test, one box showed 33 and the other 7, and both tabs would have used 7.
  So the calculator can use another number than the one on the page.
- The buttons that update the TSCAN and pathway plots have the same id as the
  plot. They work, but shinytest2 and Shiny give a warning.
- On the two annotation tabs, 16 lists have the same id as the area that they
  are drawn in. The issue doesn't mention them, because they only exist after
  the tab is opened.
- The console script stops with an error each time the page loads.

**Change:**

| Now | New |
|---|---|
| `minCount`, `minCells`, `iterations` (depth tab) | `depthMinCount`, `depthMinCells`, `depthIterations` |
| `minCount`, `minCells`, `iterations`, `depthResolution` (cells tab) | `cellsMinCount`, `cellsMinCells`, `cellsIterations`, `cellsResolution` |
| button `TSCANPlot` | `updateTSCANPlot` |
| button `pathwayPlot` | `updatePathwayPlot` |
| 16 outputs `inputSelectAttribute..._colData` and `..._rowData` | the same, with `UI` at the end |

`depthResolution` keeps its name on the depth tab. All places that read these
ids are in `server.R`. No JavaScript or shinyjs call uses them. The file
`ui_06_1_pathway.R` also has a `pathwayPlot`, but the app doesn't load it.

Remove the `MutationObserver` part of the script. It only ever showed an
`alert()` for each change. Scrolling is done by `startAutoScroll()`, which a
timer in `helpers.R` calls, and it stays. Starting the observer later, as the
issue suggests, would do nothing useful.

**Results:** the numbers of the Sample Size Calculator change if the values on
the two tabs differed.

**Test:** read the ids of all inputs and outputs in the UI files that `ui.R`
loads, including files loaded by those files. Check that each is used once, and
that none is the same as an output or input drawn in `server.R`, or as the
output that it is drawn in. Ids that `server.R` uses in two branches of an `if`,
or in tabs that replace each other, are allowed. Check
that the Sample Size Calculator code of each tab reads only its own boxes. Check
that the page script has no `MutationObserver` or `alert()`.

### 6. "View Thresholding" (#846, app part)

**Wrong:** for a `reducedDim`, the button gives the error "`cData` must contain
as many rows as `exprsArray`", and leaves an empty panel open.

**Change:** turn the button off while a `reducedDim` is selected, with a short
note why, and close a panel that is still open from an assay. Open the panel only
after the plot was made. If the function stops, the app already shows its
message. So the new messages proposed in the spec of the analysis PR
(`2027-01-01-de-seurat-scanpy.md`) will appear without more changes. Until that
PR is merged, the button still hangs for fewer than 30 expressed genes.

**Results:** none change.

**Test:** run the two pieces of code with `testServer()`: the button is off for
a `reducedDim` and on for an assay; the panel stays closed if the function
stops, and the message is shown.

### 7. Find Marker: empty download, and no markers

**Wrong:**

- "Download Results" on the Find Marker tab gives a file with column names but
  no rows, also if there are markers. There is no issue for this. Found by
  reading the code and repeating its one line in R, not by clicking.
- The analysis PR proposes that `runFindMarker()` returns an empty table with a
  warning if no gene passes. Today it stops with an unclear error, which the app
  shows. The app doesn't show warnings, so the user would only see an empty
  table.

**Cause of the first:** the code keeps the rows that are visible in
`fmResTable`. That table was replaced by another one, so the list of rows is
always empty.

**Change:**

- Write all markers to the file. "Export" in the table still saves only the
  filtered rows, to R's working directory.
- If the table has no rows after a run, show the message "No markers were found"
  with the advice to use a higher FDR. The code that turns the download button
  on and off now also checks that the table has rows.

The rest already works with an empty table: the table on the tab is drawn
without rows and the session goes on, and importing markers on the Heatmap tab
checks for it. The heatmap area shows the error of `plotFindMarkerHeatmap()`
instead of an old plot. That text is unclear today, and the analysis PR replaces
it. This PR and the analysis PR can be merged in any order: until the analysis PR
is merged, the table is never empty, and the message isn't used.

**Results:** the downloaded file now has the markers.

**Test:** the download code writes each row of a table with markers. The run code
with a stand-in for `runFindMarker()` that returns an empty table shows the
message, turns the button off, and doesn't stop.

## Issues that can be closed without a code change

**Cause of both:** an error in an observer ends the session. The app folder from
just before #831 was run with the same object: the log shows the four errors of
#801, and the session then disconnects within a second. The page stays "busy"
with the "Loading..." overlay, because Shiny's idle message never comes. This is
what #803 describes.

**#801: fixed by #831.** The errors came from lookups with an empty name, and
from objects without assay tags. In 2.25.7, the log has no errors after starting
with an object and opening every tab. `test-shinyStartup.R` covers these cases.

**#803: also fixed by #831.** In 2.25.7, the app becomes idle, the overlay goes
away, and `wait_for_idle()` of `shinytest2` works on every tab, including Celda.
Two notes for the future test suite:

- `shinytest2` can report the app as idle too early, because the server needs a
  while before its first message. Wait until the page has its first output.
- On a slow computer, the page takes longer than the 10 seconds that `chromote`
  waits by default.

## Not included

- A `shinytest2` suite. It is a separate roadmap item, and needs `shinytest2`
  in DESCRIPTION.
- The "Trim" slider on the Heatmap tab goes back to -2 to 2 when the object
  changes. Its limits depend on the data, so it needs its own decision.
- "Export" as PDF in the filter tables of the app goes wrong for tables with 35
  rows or fewer, because its loop over the pages counts backwards. Found by
  reading the code. It needs its own issue.
- "Add a Filter" ends the session if the first annotation is a list or a nested
  table. Seen in the running app; `devel` has the same code.
- `plotSCEDimReduceColData()` needs cell names, so the plot on the Clustering tab
  shows an error for an object without them. This is in `R/ggPlotting.R`.

## Tests

The app has no test of the whole server, because that needs every tab's inputs
and packages. As in `test-shinyStartup.R` and `test-shinyDE.R`, the tests take
the code under test from `server.R` and run it with `shiny::testServer()`, load
`helpers.R` and `partials.R` directly, or check the code without running it.
After the change, the steps above are repeated in the running app, with
screenshots of the changed tabs.

## Files and size

`inst/shiny/`: `server.R`, `helpers.R`, `partials.R`, `ui.R`,
`ui_01_columnAnnotation.R`, `ui_01_rowAnnotation.R`, `ui_05_1_diffex.R`,
`ui_06_1_pathwayAnalysis.R`, `ui_07_subsample.R`, `ui_10_1_TSCAN.R`.
Tests: new `test-shinyServerCalls.R`, `test-shinySelections.R`,
`test-shinyIds.R`, `test-shinyFindMarker.R`; additions to `test-shinyStartup.R`,
`test-shinyFilters.R` and `test-shinyDE.R`.

`NEWS.md` and the version in `DESCRIPTION` are changed once for all PRs of this
wave, not here.

About 400 changed lines without tests. Most are new names and the same small
change to each list. One commit for each numbered section.

## Draft NEWS

* Shiny app: lists of cell and feature annotations and dimension reductions keep
  your choice after filtering, QC, clustering, and other steps. They went back
  to the first entry. Check earlier results if you ran QC twice in one session:
  the second run may have used another variable for the samples (#615). The
  groups on the Differential Expression tab are also kept after a run (#855).
* Shiny app: fixed Scanpy on the Clustering tab and FastMNN on the Batch
  Correction tab, which always stopped with an error (#850).
* Shiny app: the two tabs of the Sample Size Calculator no longer share their
  settings. A number typed on one tab was also used by the other, which still
  showed its old number (#802).
* Shiny app: `singleCellTK(inSCE = sce)` now fills all lists, such as the sample
  variable on the QC tab (#854).
* Shiny app: the cell filter shows the range of a column with missing values,
  and how many cells have no value (#856). Heatmaps can show such a column as a
  continuous annotation.
* Shiny app: "View Thresholding" is turned off for dimension reductions, where
  it gave an error (#846).
* Shiny app: "Download Results" on the Find Marker tab now contains the markers.
  The file was always empty. If no markers are found, the app says so.

## Release port

Recommended for `RELEASE_3_24`: sections 1, 2, 3, the Sample Size Calculator ids
in 5, and the download in 7. They are errors in common steps, or can lead to
wrong results. The rest can stay on `devel`.

## Decisions for the maintainer

Approved on 2027-01-01, all as recommended.

1. **Add a `sample` column at startup if the object has none?** An import
   already does this. Without it, the QC tab would select the first column,
   which is often the cell barcode. The column is then also in the exported
   object. Recommended: yes.
2. **Include the lists that go back to the first entry (3b) in this PR?** They
   go further than #855, but are what #615 describes, and can lead to wrong
   results. Recommended: yes.
3. **Include the empty Find Marker download (7)?** It has no issue, but it is a
   small fix next to the code that has to change for the analysis PR.
   Recommended: yes.
4. **Close #615, #801 and #803 with this PR?** Recommended: yes.
