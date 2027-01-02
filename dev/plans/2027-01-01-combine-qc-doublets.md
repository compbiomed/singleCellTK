# Fix combineSCE(), QC reruns, doublet metadata, and the QC script

One PR into `devel` for issues #836, #837, #838, #840, #842, #843, #844, #852
and #853, and for a failure of `runScrublet()` that has no issue. One commit and
at least one regression test per issue. Checked on `devel` at fa866db6 (2.25.7).
All of them were reproduced, and so was every extra problem below.

## Combining objects (`R/combineSCE.R`)

### #836: embeddings become NA

**Wrong:** if two objects have the same embedding, but only one has column names
(`PC1`, `PC2`), the coordinates of the other become `NA`, without a warning.

**Cause:** `.mergeRedimSCE()` takes the union of the column names and looks up
each object's columns in it. An embedding without names matches nothing. If no
object has names and the numbers of columns differ, `combineSCE()` stops with an
unreadable error from `cbind()`.

**Change:** before the union, an embedding without names gets the names of the
first named embedding with the same number of columns. If there is none, its
cells get `NA` as today, but a warning names the embedding and the object. If no
object has names and the numbers of columns differ, stop with a message that
says so.

Not changed: embeddings with *different* names (`PC1` and `PC_1`) keep separate
columns. Their values are kept, and they may be different things.

**Results:** the affected cells now have their coordinates. Nothing else
changes.

**Test:** the issue's example, in both orders; a third object without the
embedding; the warning; the error. In `test-combineSCE.R`.

### #837: sample summary tables can't be found

**Wrong:** after combining, `getSampleSummaryStatsTable(sce, "qc_table")` stops.
The tables of QC, Cell Ranger and STARsolo are stored under the objects' names,
so the Cell Ranger and STARsolo tabs are also missing from the cell QC report.

**Cause:** `.mergeMetaSCE()` treats each entry of `metadata(sce)$sctk` as a list
with one item per sample. In `sample_summary`, the items are tables. An object
with one table gets `a`, and one with two gets `a_qc_table`, `a_cellranger`.

**Change:** merge `sample_summary` separately. Table names are kept. Tables with
the same name are joined side by side, with rows matched by name and `NA` where
an object has no such row. Columns are samples:

- "All Samples" describes one object, not the combined one. It becomes
  `<object>_All Samples`, also if only one object has the table.
- Any other column name found in several objects gets the same prefix.
- Names that are still equal after this get a number (`make.unique()`). Tables
  without column names get `<object>`. A missing name (`NA`, from cells without
  a sample) becomes `<object>_NA`.

Values are not calculated again. `sampleSummaryStats()` on the combined object
replaces the table, as before.

Users can store anything here. Entries are joined only if all entries with that
name are matrices or data frames with unique row names, none of them missing.
Otherwise, each is kept as `<object>_<table>`, made unique among the names of
all tables of all objects, so that none replaces another.

**Who reads this:** the three accessor functions, `CellQC.Rmd` and the QC
script. All expect table names as the first level, so they start to work and
none needs a change. Nothing in the package or the app reads the names that
`combineSCE()` gave them. Other entries, such as `runCxds`, really are per
sample, and keep their current names.

**Objects combined by an older version:** they are not repaired, because a table
called `a` can't be told apart from one that a user named `a`. Combining them
again works and keeps those names. To get a `qc_table`, run
`sampleSummaryStats()`; for Cell Ranger metrics, combine the originals again.

**Same mistake elsewhere:** gene set collections
(`metadata(sce)$sctk$genesets`). A collection "mine" in both objects becomes "a"
and "b", so `sctkListGeneSetCollections()` lists the wrong names, and
`runVAM()`, `runGSVA()` or `runPerCellQC(collectionName = "mine")` stop. Merge
these by collection name too. Gene sets with the same name in the same
collection get the genes of all objects. See Decisions.

**Test:** new `test-combineSCEMetadata.R`: two QC tables with different rows;
two objects with the same sample name; a table in one object only; missing and
repeated column names; a table that can't be joined, also if its new name is
taken; an object that was combined before. For gene sets: the same collection in
both objects, with a set that has other genes, and a collection in one object
only.

### #838: column names with spaces, and the wrong value in conflicts

**Wrong:** (1) `combineSCE()` stops if objects share a column such as "cell
type". If only one has it, it is renamed to `cell.type`. This applies to
`colData` and `rowData`. (2) If a gene has different `rowData` values, the
warning says that the first entry is kept, but the one that sorts first is kept.

**Cause:** (1) `merge()` here is the base R function, which turns the
`DataFrame` into a `data.frame` and changes the names; the conversion back does
so again. (2) `merge()` sorts its rows, and the code takes the first row of each
gene.

**Change:** the issue suggests replacing `merge()`. We keep it, because it also
decides the column order, how different types are combined (factors with
different levels, a factor with text, numbers with text), what `by.r` and `by.c`
do, and the `.x`/`.y` suffixes that an existing test expects. Instead:

1. Convert with `as.data.frame(x, optional = TRUE)` and back with
   `check.names = FALSE`, also in `.constructSCE()`, which keep the names.
   Before the merge, repeated names get a number (`make.unique()`), as today.
2. In each object's `rowData`, keep the first row of a repeated gene, as is done
   for the counts.
3. Give the `rowData` of each object its own temporary column (one name per
   object) with its row positions, and sort the merged rows by these columns in
   the order of the objects. In a conflict, take the first object's row. If a
   value is missing there, take it from the next object that has it. Reword the
   warning to say this.

| Case | Today | After |
|---|---|---|
| Order of genes and cells | that of the objects | same |
| Order of columns | shared first, then the others | same |
| Factors and mixed types | combined by `merge()` | same |
| Column in only some objects | `NA` for the others | same |
| Cells with the same name (fixed in 2.25.6) | kept apart | same |
| Gene twice in one object | count of the first, `rowData` by sort order | both of the first |
| First value is `NA` | the other value | same |
| Conflict, column only in the second object | can be lost (`NA`) | kept |
| Column "cell type" | error, or `cell.type` | "cell type" |

**Same mistake elsewhere:** `mergeSCEColData()` also uses base `merge()` and
renames "cell type" to `cell.type`. `runScDblFinder()` and `runDecontX()` call
it if a cell has no counts, so there it renames the user's columns. Same
conversion.

**Results:** `rowData` of genes with conflicts can change. Code that used
`cell.type` after combining must use the original name.

**Test:** both examples of the issue; `by.r` and `by.c` with a space; each row
of the table that has no test yet; conflicts between three objects, and with a
gene that is repeated in one of them; `mergeSCEColData()` with a space. In
`test-combineSCEColData.R`, `test-mergeColData.R` and a new
`test-combineSCERowData.R`.

## QC metrics

### #840: old gene set values after a second run

**Wrong:** running `runPerCellQC()` again with a gene set of the same name adds
new columns next to the old ones, and `$` returns the old values. The `mito_*`
columns have the same problem, and so have all columns with `flatten = FALSE`,
`percent.top_N` for other N than 50, 100, 200 and 500, and the `altexps_*`
columns.

**Cause:** only a fixed list of columns is removed first (`R/runPerCellQC.R`).

**Same mistake elsewhere:** `runEmptyDrops()` and `runBarcodeRankDrops()` remove
nothing, so a second run adds duplicates. In `runScDblFinder()`, the old
`scDblFinder_doublet_*` columns stay, and the new columns are renamed to the
same names. The scds tools, DoubletFinder and Scrublet are correct.

**Change:** a small helper, `.replaceColData(inSCE, new)`, removes every column
that has the name of a new one and then adds the new ones. Use it in the
functions above, except `runScDblFinder()`: its columns get their final names
after the run, so it removes its old `scDblFinder_*` columns first, before it
sets cells without counts apart. In `runPerCellQC()`, rename `subsets_mito` to
`mito` in the new columns before this, not in the whole `colData`. The fixed
list stays. Columns of gene sets that are not in the new run stay, as before.

**Results:** after a second run, `$` gives the new values. First runs don't
change.

**Test:** run twice with other genes and compare with sums from base R; the same
for mitochondrial genes, `flatten = FALSE`, `use_altexps = TRUE`, another
`percent_top`, and the other functions (`runScDblFinder()` also with an empty
cell). In `test-perCellQC.R`, `test-dropletUtils.R` and `test-doubletSamples.R`.

## Doublet and droplet tools

### #842: results stored without sample names

**Wrong:** these tools store their parameters per sample in
`metadata(sce)$sctk$<tool>`. With numbers as labels, the entries have no names
and there are empty ones between them: labels 3 and 5 give five entries. Logical
labels stop with an error.

**Cause:** `x[[s]] <- value` with a number uses it as a position.
`runScDblFinder()` uses `sapply()`, which gives names only for text.
`runDecontX()` has the same mistake with numbers and isn't in the issue. The
issue says that only `runScDblFinder()` loses the names of factors; that is
right, because a `for` loop turns factor values into text.

**A wrong plot, not in the issue:** `plotBarcodeRankScatter()` reads these
results with `meta[[x]]`. With a factor, R uses the position of its level, so
samples whose levels are in another order than their first cells get each
other's curve. Reproduced with two samples, whose curves were swapped.
`plotBarcodeRankDropsResults()` has the same problem. The reports use text
labels and aren't affected.

**Change:** not in `.manageCellVar()`. Batch correction, DE and heatmaps use it
too, and need numbers and factors as they are. Instead, a new helper in
`R/validityFunctions.R`, `.getSampleLabels(inSCE, sample)`, returns text labels,
or "all_cells" if `sample` is `NULL`. Used in `runCxds()`, `runBcds()`,
`runCxdsBcdsHybrid()`, `runDoubletFinder()`, `runScrublet()`, `runEmptyDrops()`
and `runBarcodeRankDrops()`. `plotBarcodeRankScatter()` uses the same text.

Missing labels (corrected after the second review; checked with each tool on the
merge base):

- `runCxds()`, `runBcds()`, `runCxdsBcdsHybrid()`, `runDoubletFinder()`,
  `runEmptyDrops()`, `runBarcodeRankDrops()` and `runDecontX()` already stopped,
  with an unclear error. They now stop with a clear one.
- `runScDblFinder()` worked: cells without a label get `NA`. This stays, and the
  parameters are stored for the other samples only. It failed if all other
  labels were 1, which now works.
- `runScrublet()` warned and returned the object unchanged. This stays, with a
  clear reason.
- `plotBarcodeRankScatter()` worked, with an empty plot for these cells. This
  stays, with a warning.

- `runScDblFinder()` and `runDecontX()` pass the original labels to the other
  package, and use text only for the metadata. Text sorts differently (10 before
  3), which changes the order of the samples and so the random numbers. In a
  test with labels 3, 5 and 10, the scDblFinder scores changed.
- Each run now replaces the tool's stored entries. Otherwise, entries of other
  sample labels, or the unnamed ones of older versions, would stay next to the
  new ones.
- `runCxds()` stored its parameters in `$sctk$runCxds`, but `$` also finds
  `runCxdsBcdsHybrid` if there is no `runCxds` yet, and copied its entries. It
  now uses `[["runCxds"]]`. (Found during the implementation.)
- If every cell has the number 1 as its label, the results are stored as
  "all_cells", as before, because the plots and reports look for this name. This
  is one rule for all tools, in `.sampleToText()`. The plan was to store them as
  "1". `TRUE` for every cell is stored as "TRUE". Only `runScDblFinder()` also
  takes `TRUE` and the text "1" as "all_cells", as it did before.
- `plotBarcodeRankScatter()` looks up a run only by the label of the sample,
  made in the same way. It never uses another run, such as the only one or one
  on all cells together: after subsetting or `combineSCE()`, that run can be of
  other cells. If there is none, the plot is empty, and a warning names the
  sample and says to run `runBarcodeRankDrops()` with the same `sample`.
- It still works for objects of older versions: an entry without a name is found
  by its position if the label is a number (or `TRUE`), as it was stored. The
  reports already handle these objects (2.25.6), and that code stays.
- One plot that was right before is now empty: run with the numbers 1 and 2,
  keep only the cells of sample 1, and plot with the same column. The column is
  then 1 for every cell, so it means "all_cells". Text labels work.

**Who reads the names:** `plotBarcodeRankScatter()`, and `.getReportParams()`
and `.matchReportRuns()` for the reports. They compare text, so they now find
the right sample. `combineSCE()` loses unnamed entries; named ones are kept.
`getSceParams()` doesn't use the names.

**Results:** scores and calls don't change. Names in the metadata do, and the
barcode rank plots of factor labels.

**Test:** numbers, whole numbers, factors with reversed levels, and logical
labels give the same names as text, for each tool (Scrublet with the mock that
`test-scrublet.R` has). Scores are the same for all label types, and for
`runScDblFinder()` and `runDecontX()` the same as from the other package with
the original labels. Missing labels behave as listed above; the number 1 for
every cell is stored as "all_cells". The plot of each sample has that sample's
points, also for both kinds of older objects, and never those of other cells. A second run with other labels
leaves no old entries, and `runCxds()` after the hybrid stores only its own. In
a new `test-doubletSamples.R` and `test-dropletUtils.R`.

**Added after the code review:** `runDecontX()` stopped with an error from
decontX for logical labels, so it passes them on as text, as it does factors.

### #843: hidden errors and a changed `ntop`

**Wrong:** if scds fails, `runCxds()`, `runBcds()` and `runCxdsBcdsHybrid()` try
again with 100 genes fewer, without telling, and record the `ntop` that was
asked for. If every try fails, the scores are `NA` and the reason isn't shown.

**Cause:** the `while` loops in `R/scds_doubletdetection.R` use
`try(silent = TRUE)`. scds fails if `ntop` is larger than the number of genes,
or for bcds, of genes found in more than 1% of the cells.

**Change:** one helper replaces the three loops.

- It tries the same values of `ntop` in the same order, so **scores don't
  change**.
- A message gives the `ntop` that was used, if it is not the one asked for, and
  the sample.
- The metadata of each sample has the `ntop` that was used (`nTop` for the
  hybrid, and `ntop` in `cxdsArgs` and `bcdsArgs` if the user gave them). If
  every try failed, it has the one that was asked for.
- The warning includes the error of the last try. Earlier errors are often only
  about `ntop`.

The issue suggests limiting `ntop` to the number of genes instead. That uses
more of the genes (with 200 genes and `ntop = 250`, all 200, and not 150), but
it changes scores. See Decisions.

**Wrong scores, not in the issue:** in `runCxdsBcdsHybrid()`, `ntop` in
`cxdsArgs` or `bcdsArgs` is used for the first sample only. The loop deletes it
from the lists, so the other samples get `nTop`. Read both values once, before
the loop. This changes the scores of the second and later samples, only if the
user set them.

**Results:** scores change only for the hybrid case above. Recorded `ntop`
changes if it was lowered.

**Test:** in a new `test-scds.R`, for all three functions: recorded `ntop` and
message for 200 genes; scores equal to those of scds with that `ntop`; for one
cell, the reason in the warning and the `ntop` that was asked for in the
metadata. For the hybrid: two samples with `ntop` in `cxdsArgs` and `bcdsArgs`,
each equal to a run of that sample alone.

### No issue yet: `runScrublet()` stops with current Python versions

**Wrong:** `runScrublet()` stops with "Python module pkg_resources was not
found", although Scrublet is installed. `runCellQC()` with "scrublet" and the QC
script stop too. Reproduced with Python 3.12 and setuptools 84, and without
setuptools.

**Cause:** the version of Scrublet is looked up with Python's `pkg_resources`,
which was part of setuptools. New setuptools versions don't have it, and Python
3.12 no longer installs setuptools by itself. The line is outside the
`tryCatch()` that returns the object unchanged if Scrublet fails. No other file
looks up a version this way.

**Change:** read the version with `reticulate::import("importlib.metadata")`,
which is part of Python since 3.8. If that fails, store `NA`: a missing version
number must not stop the analysis. `pkg_resources` in `R/reticulate_setup.R` is
then unused. It must stay until this PR is merged, and can be removed later.

**Results:** scores don't change. The stored version is now text ("0.2.3").
Before, it was a Python object, which is empty after the object is saved and
loaded.

**Test:** in `test-scrublet.R`, with stand-ins: `pkg_resources` fails and
`importlib.metadata` works, and both fail. `runFakeScrublet()` there gets a
stand-in for `reticulate::import()`, so these tests still don't need Python.
Then once by hand with real Python that has no `pkg_resources`.

**Checked with real Scrublet 0.2.3** (macOS, Python 3.12, no `pkg_resources`):
`runScrublet()` with default settings gives scores, calls, UMAP and t-SNE, if
NumPy is older than 2.6 (Numba 0.68 needs that) and annoy 1.17.3 is built
without its `-ffast-math` flag. With that flag, Apple Clang 17 makes annoy
return one neighbor per cell. Then, or with NumPy 2.6, `runScrublet()` warns and
returns the object unchanged. Not tested on Linux or Windows.

### #844: SoupX results of an earlier run

**Wrong:** after `runSoupX()` with other sample labels, the UMAPs and `rowData`
columns of the old samples stay next to the new ones.

**Cause:** `runSoupX()` removes the earlier metadata, and the earlier results of
samples that fail now, but not those of labels that aren't in the new run.

**Change:** before the old metadata is removed, read the old labels from
`param$sample` in it. The names of the entries are used only if that is missing,
because `combineSCE()` changes them. Remove the `rowData` columns of these
labels. Remove a UMAP only if the old metadata lists it (`param$reducedDimName`)
and it has the name that the new run would give it for that label. So a user's
own embedding is kept, and so are UMAPs and assays stored under another
`reducedDimName` or `assayName`. Results with and without a background stay
separate. If all samples fail, nothing is changed, as today.

`getSoupX()` and its setter used `$runSoupX`, which also finds `runSoupX_bg`. So
a run without a background copied the entries of an earlier run with one, and the
getter returned these instead of its error message. Both now use the exact name.
(Found during the implementation.)

**Results:** old UMAPs and columns are gone after the second run. Values don't
change.

**Test:** the issue's example; the same on a combined object; an earlier run
with a background, one with another `reducedDimName`, and a user's own embedding
are kept. In `test-soupX.R`.

## Import and the QC script

### #852: `gzipped` with one value per sample

**Wrong:** `importCellRanger(gzipped = c(TRUE, TRUE))` stops, although the help
page allows it.

**Cause:** three places in `.checkArgsImportCellRanger()` use
`if (gzipped != "auto")` on the whole vector. The other importers don't.

**Change:** remove that condition and check the length as for the other
arguments (one value, or one per sample). This also allows `c("auto", "auto")`.

**Results:** none change.

**Test:** one compressed and one uncompressed sample, for the three ways to give
folders; `c("auto", "auto")` and `c("auto", TRUE)`; a wrong length stops with
the existing message. In `test-importCellRanger.R`.

### #853: `exec/SCTK_runQC.R`

**Wrong:** (1) for one sample with `--splitSample FALSE`, the sample name is
missing in the exported cell metadata with `--dataType Both`, or `Droplet` with
`--detectCells TRUE`. (2) `--help` stops if Scrublet isn't installed, and so
does a droplet-only run, which never uses it. (3) Missing R packages are
installed without asking.

**Cause:** (1) the code changes `mergedFilteredSCE`, but exports `cellSCE`. (2,
3) The checks come before the arguments are read.

**Change:** no option changes.

1. Change `cellSCE`, as the code for `Cell` does. Such metadata is, for example,
   scDblFinder's threshold: `0.4` becomes `list(Sample1 = 0.4)`, as with
   `--dataType Cell` or `--splitSample TRUE`. `getSceParams()` reads both forms.
2. Check only for optparse, read the arguments, and then attach singleCellTK and
   BiocParallel. Stop if Scrublet is missing and cells will be analyzed (`Cell`,
   `Both`, or `Droplet` with `--detectCells TRUE`). The text of that error is
   corrected: it says to install scanpy, not scrublet.
3. If a package is missing, stop and give the command that installs it. The
   script no longer loads igraph, Rtsne, spam, MCMCprecision and celda: it never
   calls them by name, and those that singleCellTK needs are installed with it.

**Results:** only the metadata in (1).

**Test:** new `test-runQCScript.R`, which skips if optparse isn't installed:
`--help` in a separate R process without Python. The other tests run parts of
the script with stand-ins: the last block, to check the exported metadata for
the three data types; the Scrublet check, which stops for cells but not for
droplets only; and the package check, which stops and installs nothing.

**Run so far:** `--help` (fails without Scrublet) and that last block with
stand-ins. Not run: the full pipeline, because the default Python here has no
Scrublet. A copy of the script without the Scrublet check, with only three cell
QC tools, ran to the end on the package's example data (`--dataType Both`, one
sample, no split). The exported object had the threshold without the sample
name.

## Left out

- `.checkCell()`, `.checkDroplet()` and `.checkBoth()` are never called by the
  script, because it compares "cell" with "Cell". `--subTitle` always stops: the
  script reads an option called `subTitles`. New issues.
- `sampleSummaryStats()` ignores `useAssay`, and with `simple = FALSE` it never
  reports barcode ranks, because it looks for other column names. New issue.
- `sampleSummaryStats()` adds a second `sum` if the object has only one of `sum`
  and `detected`. New issue.
- `combineSCE()` stops if a `colData` column is a list. It did before.
- `runScDblFinder()` renames a user's own `scDblFinder_score` column, as before.
- Analysis entries such as `runFeatureSelection` are still renamed by object.
  They describe one object and should be run again on the combined one.

## Files

`R/combineSCE.R`, `R/runPerCellQC.R`, `R/validityFunctions.R`,
`R/scds_doubletdetection.R`, `R/scDblFinder_doubletDetection.R`,
`R/scrublet_doubletDetection.R`, `R/doubletFinder_doubletDetection.R`,
`R/dropletUtils_barcodeRank.R`, `R/dropletUtils_emptyDrops.R`, `R/runSoupX.R`,
`R/importCellRanger.R`, `exec/SCTK_runQC.R`, the help pages made by `make docs`,
and the tests above. Not in the agreed file list, and not claimed by another
group: `R/celda_decontX.R`, `R/mergeSCEColData.R`, and
`plotBarcodeRankScatter()` in `R/ggPlotting.R`.

About 385 changed lines without tests. No new dependency, export or argument.

## Draft NEWS

* `combineSCE()` no longer replaces the coordinates of an embedding with `NA` if
  only some objects have column names for it. Combine the objects again if an
  embedding has missing values (#836).
* `combineSCE()` now keeps the names of the sample summary tables, so
  `getSampleSummaryStatsTable()` and the Cell Ranger and STARsolo tabs of the
  cell QC report work for combined objects. Tables with the same name are
  joined. Gene set collections keep their names too (#837).
* `combineSCE()` and `mergeSCEColData()` now accept and keep column names with
  spaces, such as "cell type", which was an error or became `cell.type`. If a
  gene has different `rowData` values, `combineSCE()` now keeps the value of the
  first object, as its warning says. It kept the one that sorts first (#838).
* `runPerCellQC()`, `runScDblFinder()`, `runEmptyDrops()` and
  `runBarcodeRankDrops()` now replace the results of an earlier run. They added
  columns with the same names, and `$` returned the old values. If you ran one
  of these twice on an object, run it again (#840).
* Doublet, empty droplet and decontX results are now stored by sample name if
  the labels are numbers, and for `runScDblFinder()` also if they are factors.
  `plotBarcodeRankScatter()` and `plotBarcodeRankDropsResults()` could show the
  curve of another sample if the labels were a factor (#842).
* `runCxds()`, `runBcds()` and `runCxdsBcdsHybrid()` now say when they use a
  lower `ntop` than you asked for, and store the one that was used. If scds
  fails, the warning gives the reason. `runCxdsBcdsHybrid()` used `ntop` in
  `cxdsArgs` and `bcdsArgs` for the first sample only. Run it again if you set
  these and have several samples (#843).
* `runScrublet()` no longer stops if Python has no `pkg_resources`, which new
  versions of setuptools don't include.
* `runSoupX()` now removes the UMAPs and `rowData` columns of an earlier run
  with other sample labels. `getSoupX()` no longer returns the results with a
  background if you ask for those without one (#844).
* `importCellRanger()` now accepts one value of `gzipped` for each sample
  (#852).
* `SCTK_runQC.R`: `--help` and droplet-only runs work without Scrublet. Missing
  R packages are listed in an error and no longer installed without asking. With
  `--splitSample FALSE` and one sample, the exported cell metadata has the
  sample name for every `--dataType` (#853).

## Port to RELEASE_3_24

Port the wrong results: #836, #838, #840, the barcode rank plots of #842, and
the hybrid `ntop` of #843. Also port the `runScrublet()` fix, because the
function stops without `pkg_resources`. Each is its own commit, so
it can be picked. Devel only: the rest.

## Decisions for the maintainer

Approved on 2027-01-01, all as recommended: gene set collections are fixed in
this PR, the steps of `ntop` are kept and reported, and the QC script stops with
the install command. The port to RELEASE_3_24 is as listed above, so the barcode
rank plots (#842) and the hybrid `ntop` (#843) have their own commits.

1. **Gene set collections in `combineSCE()` (#837).** Fix them in this PR, or
   open an issue? Recommended: fix now. It is the same mistake in the same
   function, about 20 lines.
2. **`ntop` in the scds tools (#843).** Keep the steps of 100 and report them,
   or limit `ntop` to the number of genes? Recommended: keep the steps, so that
   no score changes in a fix about messages. Only objects with fewer genes than
   `ntop` (500 by default) are affected either way.
3. **Missing R packages in the QC script (#853).** Stop with the install
   command, or keep installing them? Recommended: stop. Anyone who relies on the
   automatic installation has to run one command first. The Docker image isn't
   affected: it has the packages.
