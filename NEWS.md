Changes in Version 2.25.5 (2026-12-30)
================================================================================
* Fixed variable feature selection with Seurat 5. Select variable features
  again if you used one of these:
    * `runSeuratFindHVG()` and `runFeatureSelection()` with the methods
      "dispersion" and "mean.var.plot" stopped with "undefined columns
      selected". If "vst" had been run first, there was no error, but the
      "vst" values were stored as the dispersion and used to select the
      genes. Both methods now give the same results as Seurat (#804).
    * Running any of the three Seurat methods again on the same object, for
      example with another assay, kept the results of the first run.
    * On the Celda tab of the Shiny app, the "vst" method used normalized
      data. It now uses the raw counts of the chosen assay, like the Seurat
      tab (#805).
* `getTopHVG()` no longer adds missing values (`NA`) to its result when fewer
  genes are available than requested. These could make later steps fail, for
  example on the Celda tab with "mean.var.plot".
* `runSeuratFindHVG()` now stops with a clear message if "dispersion" or
  "mean.var.plot" is used with raw counts. These methods need log-normalized
  data, such as the output of `runSeuratNormalizeData()`.
* The Seurat tab of the Shiny app now lists the top variable genes. With
  Seurat 5, it listed the first genes in the dataset instead (#824).

Changes in Version 2.25.4 (2026-12-29)
================================================================================
* Fixed filters in the Shiny app that gave wrong results. Filter a dataset
  again if you used one of these on the QC & Filtering tab:
    * With several feature filters on the same assay, only the last one was
      applied. Features now have to pass all of them (#820).
    * A numeric cell filter added after a categorical one was compared with
      the categories of the earlier filter, which could remove every cell.
    * Adding a filter again on the same annotation or assay showed no
      threshold boxes and silently used the earlier threshold (#615).
    * A cell filter with neither "Greater than" nor "Less than" ticked was
      listed as a filter but not applied. The app now asks for a threshold.
* "Clear Filters" for feature filters now works; before, it did nothing.
* In the filters on result tables (Find Marker, differential expression and
  similar), only one operator can be chosen for a column. Choosing two ended
  the session (#816). A new "none" button takes back a choice that has not
  been applied yet; "Remove Filter" still removes an active filter.
* Feature filters now accept fractions such as 0.5 as a threshold, which
  caused an error before.

Changes in Version 2.25.3 (2026-12-28)
================================================================================
* Further security fixes for the Shiny app, continuing the work in 2.25.1.
  Several functions turned text from the app, or column names from
  uploaded data, into R code, so a crafted name or axis label could run
  commands on the server. Differential expression (`runDESeq2()`,
  `runLimmaDE()`, `runANOVA()`, `runMAST()`) and batch correction
  (`runComBatSeq()`, `runZINBWaVE()`) now build their models from safe
  internal placeholder names instead of pasting user-supplied names into a
  formula. The values in the design matrices, and so the results, are
  unchanged. As a side effect, covariate and batch columns whose names
  contain spaces or other non-syntactic characters now work in these
  functions instead of failing, and a covariate column that is itself
  named `condition` is now included in the model (before, it was silently
  dropped).
* `plotSCEScatter()`, `plotSCEDimReduceColData()` and
  `plotSCEDimReduceFeatures()` (used by the Cell Viewer and by many QC and
  analysis plots), `plotPCA()`, `plotUMAP()`, `plotTSNE()`,
  `plotDEGViolin()`, `plotDEGRegression()` and the TSCAN trajectory plots
  now reference columns through `.data[[...]]` instead of parsing column
  names and axis labels with the deprecated `aes_string()`. The density
  plots (`plotSCEDensity()` and the QC density plots built on it) no
  longer parse the plotted values, which ran a single text value as code.
* Data import no longer lets a file path be interpreted as a shell command:
  `importCellRanger*()` (and `importBUStools()`, which uses the same
  readers), `importSEQC()`, `importOptimus()`, `readSingleCellMatrix()`
  and the count-matrix input of the command-line QC pipeline now call
  `data.table::fread(file = ...)` so the path is always read as a file.
  `importOptimus()` reads its `.npy` index files with a restricted loader
  that accepts only arrays of strings, instead of `numpy.load()` with
  pickling allowed, so a crafted NumPy file can no longer run code.
* The Shiny directory browser rejects any `..` part of a selected path,
  so a selection sent by the browser can no longer escape the configured
  root. A new `allowLocalFileAccess` argument to `singleCellTK()` (default
  `TRUE`, preserving current behaviour) turns off the server-side
  directory browser, so a shared deployment can stop visitors browsing the
  host's files. Deployments that run the app folder directly, such as
  Shiny Server, can set the environment variable
  `SCTK_ALLOW_LOCAL_FILE_ACCESS=false` instead. The browser is off if
  either setting turns it off, and the app then also refuses directory
  selections that a client sends without it.

Changes in Version 2.25.2 (2026-12-17)
================================================================================
* Bioconductor's checks no longer fail when the MSigDB gene sets can't be
  downloaded. Since msigdbr 24.1.0 they come from Zenodo on first use, and
  a Bioconductor builder was refused. The download in the
  `importGeneSetsFromMSigDB()` example is now in `\donttest{}`, which
  R CMD check runs only with `--as-cran` or `--run-donttest`; the MSigDB
  import test is skipped when the download fails; and the runVAM and
  runGSVA tests use a small gene set list instead of MSigDB.
  `importGeneSetsFromMSigDB()` itself is unchanged.

Changes in Version 2.25.1 (2026-12-14)
================================================================================
* Security fix for the Shiny app: filters no longer run text sent by the
  browser as R code. Before, anyone who could reach the app could run
  commands on its server through the filter on result tables (Find Marker,
  differential expression and similar) or through the cell filters on the
  Filtering tab. Filter values are now only compared with the data, and
  unknown operators and columns are rejected. The gene filters on the
  Filtering tab no longer build R code from the assay name either.
* Gene filters on the Filtering tab of the Shiny app now work. Before,
  they were never applied.
* Fixed the result table filters in the Shiny app: "=" used the value
  entered for the first column instead of the filtered one, and "=" and
  "!=" on a text column with several selected values compared only one of
  them. A text value that contains a comma is now matched whole. A filter
  whose number box is left blank is now ignored; before, "range" and
  "extremes" with a blank box removed every row.

Changes in Version 2.23.6 (2026-10-08)
================================================================================
* Help pages link to other packages' topics with package anchors (for example
  \link[SummarizedExperiment]{colData}), as R CMD check and Bioconductor now
  require. No change to functionality.

Changes in Version 2.23.5 (2026-10-08)
================================================================================
* runFastMNN() hides deprecation warnings raised inside batchelor's
  fastMNN() and reducedMNN(), as runMNNCorrect() already did for
  mnnCorrect(). batchelor still calls deprecated scuttle functions. Other
  warnings are unchanged.

Changes in Version 2.23.4 (2026-10-07)
================================================================================
* Fixed feature selection on the Celda tab of the Shiny app. Both the
  Scran_modelGeneVar and SeuratFindHVG options failed: the first called a
  function that does not exist, the second was never run because its option
  value did not match, and both requested the top genes with an argument
  that getTopHVG() does not accept. With SeuratFindHVG, only the vst method
  works with Seurat 5. The selected genes are now stored in the
  featureSubset alternative experiment used by Celda; the main dataset keeps
  all genes, as with the None option, instead of being reduced to them.
* Fixed starting the Shiny app with data, singleCellTK(inSCE = sce), which
  failed for any object without alternative experiments.
* The SoupX help page in the app describes the new clustering method.

Changes in Version 2.23.3 (2026-10-07)
================================================================================
* runModelGeneVar() now models gene variances with
  scrapper::modelGeneVariances() instead of the deprecated
  scran::modelGeneVar(). Means and total variances are unchanged, but the
  biological component comes from a different trend fit, so the ranking of
  highly variable genes changes (about 90-97% of the top 500 genes are the
  same on the test datasets). Results that depend on modelGeneVar HVGs, such
  as PCA, UMAP, and clusters, can change.
* runSoupX() clusters cells (when no clusters are supplied) with the steps of
  scran::quickCluster(), computed with scrapper and bluster. The automatic
  clusters, and therefore SoupX's contamination estimates, can change
  slightly.

Changes in Version 2.23.2 (2026-10-07)
================================================================================
* Replaced functions deprecated in scuttle 1.22 and scran 1.40. Results are
  unchanged (identical, or within floating-point error):
  * runClusterSummaryMetrics(), plotSCEHeatmap(), and the TSCAN functions
    aggregate with scrapper or base R instead of
    scuttle::aggregateAcrossCells().
  * scaterlogNormCounts() normalizes with scrapper::normalizeRnaCounts.se().
  * runPerCellQC() and sampleSummaryStats() compute the per-cell QC metrics
    with scrapper::computeRnaQcMetrics() and singleCellTK code (for the
    top-N, gene-set, and altExp columns) instead of scater::addPerCellQC().
    This is about 4 times faster on large data. runPerCellQC() uses BPPARAM
    to set the number of threads. The metadata packageVersion recorded by
    runPerCellQC() is now singleCellTK's.
  * runScranSNN() builds graphs with bluster::makeSNNGraph().
  * runWilcox() uses an internal Wilcoxon rank-sum test, the same test
    scran::pairwiseWilcox() performed.
* New dependencies: scrapper, bluster, and BiocSingular. scuttle is no longer
  imported directly.
* runMNNCorrect() hides deprecation warnings raised inside
  batchelor::mnnCorrect(), which still calls deprecated scuttle functions.
  Other warnings are unchanged.
* Fixed plotSCEHeatmap() with aggregateRow, which always failed.
* Fixed runScranSNN() with useAltExp and altExpRedDim, which always failed.

Changes in Version 2.23.1 (2026-10-06)
================================================================================
* runDecontX() now calls the decontX package directly instead of going
  through celda. Since celda 1.23.0, celda::decontX() requires decontX to be
  installed, which made runDecontX() and runCellQC() fail where it was not.
  decontX is now imported, and the run metadata records the decontX version.
  Results are unchanged. Note that decontX 1.11 initializes its cell clusters
  with scrapper, so contamination estimates can differ slightly from earlier
  Bioconductor releases.
* Moved scMerge from Imports to Suggests. It is only used by runSCMerge(), and
  it cannot currently be installed on all platforms (an unrelated toolchain
  problem in one of its dependencies), which blocked installing singleCellTK
  there entirely. runSCMerge() now stops with an informative message if scMerge
  is not installed.
* Fixed runHarmony() with harmony >= 1.0.0, where HarmonyMatrix() was removed.
  The function now detects the installed harmony version and calls RunHarmony()
  on 1.0.0 and above, while keeping the original HarmonyMatrix() code path for
  older installations. With harmony >= 1.0.0 the PCA for a full-size assay is
  computed by singleCellTK, since harmony no longer performs it, using all
  features of the selected assay with scaling so that it matches the PCA the
  legacy interface performed internally. Corrected embeddings are not expected
  to match between harmony versions. After upgrading harmony, the legacy
  tuning arguments (tau, block.size, max.iter.cluster, epsilon.cluster,
  epsilon.harmony) are no longer accepted through '...'; harmony raises an
  error for them, and they must be passed through
  .options = harmony::harmony_options(...) instead.
* Changed `runScDblFinder()` defaults for `nNeighbors` and `simDoublets` to
  `NULL`, so scDblFinder chooses these values itself

Changes in Version 2.21.1 (2026-01-1)
================================================================================
* Updated depreciated parameters in Seurat function calls

Changes in Version 2.20.0 (2025-10-29)
================================================================================
* Updated version to match Bioconductor 3.22

Changes in Version 2.18.1 (2025-07-01)
================================================================================
* Updated enrichR examples

Changes in Version 2.18.0 (2025-04-15)
================================================================================
* Updated call to msigdbr to work with newer version
* Updated version to match Bioconductor 3.21
* Fixed reproducibility with scDblFinder

Changes in Version 2.16.1 (2024-02-12)
================================================================================
* Fixed decontX/soupX webapp error
* Fixed error in reportCellQC 
* Fixed additional bugs with Seurat V5 integration

Changes in Version 2.16.0 (2024-10-29)
================================================================================
* Updated version to match Bioconductor 3.20

Changes in Version 2.14.0 (2024-05-03)
================================================================================
* Updated version to match Bioconductor 3.19
* Update runGSVA function to work with newer GSVA package

Changes in Version 2.12.2 (2024-01-28)
================================================================================
* Added support for Seurat V5

Changes in Version 2.12.1 (2024-01-10)
================================================================================
* Updates to documentation
* Fixes to runTSCAN and plotSeurat Genes
* Added support for flat file import into SCTK-QC
* Fixed directory issue in importCellRanger
* Added Bubble plot to Shiny GUI
* Updated Dockerfile

Changes in Version 2.12.0 (2023-10-24)
================================================================================
* Updated version to match Bioconductor 3.18

Changes in Version 2.10.1 (2023-07-26)
================================================================================
* Added function for bubble plot
* In SCTK-QC pipeline, added support for batch processing multiple inputs
* In SCTK-QC pipeline, added support for importing and exporting AnnData objects
* In SCTK-QC pipeline, fixed a bug causing YAML output files to be empty
* Update the SCTK-QC tutorial 
* Fixed bug in combineSCE causing it to create multiple copies of row or column data

Changes in Version 2.10.0 (2023-04-25)
================================================================================
* Updated version to match Bioconductor 3.17

Changes in Version 2.8.1 (2023-03-10)
================================================================================
* Added scanpy wrapper functions for use from console
* Added scanpy UI curated workflow
* Integrated scanpy to a la carte workflow
* Fixed a bug in importing fluidigm dataset
* Updated downloading features in the Shiny app
* Added error checking around Enrichr functions
* Minor tweaks to plot defaults

Changes in Version 2.8.0 (2022-12-19)
================================================================================
* Updated version to match Bioconductor version

Changes in Version 2.7.3 (2022-10-25)
================================================================================
* Fixed bugs related to dependency updates

Changes in Version 2.7.2 (2022-10-19)
================================================================================
* Deprecated `findMarkerDiffExp()`, `findMarkerTopTable()` and `plotMarkerDiffExp()`, which are replaced by `runFindMarker()`, `getFindMarkerTopTable()` and `plotFindMarkerHeatmap()`, respectively
* Added `useReducedDim`, `detectThresh` arguments for find marker functions
* Deprecated `getUMAP()` and `getTSNE()`, which are replaced by `runUMAP()` and `runTSNE()`, respectively
* Added `runQuickUMAP()` and `runQuickTSNE()` functions which directly compute the proper embedding from raw counts matrices with a simplified argument set
* Added arguments `aggregateRow` and `aggregateCol` to `plotSCEHeatmap()`
* Updated output metadata structure of QC functions, as well as `combineSCE()` which merges the new structure properly
* Refined batch correction function set
* Fixed bugs related to UI and console functions

Changes in Version 2.7.1 (2022-06-29)
================================================================================
* Refactored scaling related parts of the workflow, including variable feature
detection, dimension reduction and 2D embedding
* Redesigned UI landing page and UI running prompt
* Added marker table module across UI
* Added more unit tests
* Fixed bugs in TSCAN UI
* Other minor bug fixes

Changes in Version 2.6.0 (2022-04-28)
================================================================================
* Updated version to match Bioconductor

Changes in Version 2.5.2 (2022-04-23)
================================================================================
* Added Seurat report functions
* Added TSCAN trajectory analysis functions
* Refactored EnrichR wrapper function (runEnrichR)
* Added new cut-offs for DE functions
* Other refactors and bug fixes

Changes in Version 2.5.1 (2022-03-31)
================================================================================
* Added SoupX method for decontamination (runSoupX)
* Added useReducedDim parameter for DE analysis and Heatmap
* Added Differential Abundance section to the tutorials
* Fixed Mitochondrial gene list
* Other refactors and bug fixes

Changes in Version 2.4.1 (2021-12-22)
================================================================================
* Added new function for DEG volcano plot (plotDEGVolcano)
* Added new function for plotting pathway scores (plotPathway)
* Added Pathway Analysis section to the tutorials
* Added seed parameter to several functions and UI for reproducibility
* Updated R console and GUI tutorials to match each other
* Fixed console logging in the GUI

Changes in Version 2.4.0 (2021-10-27)
================================================================================
* Updated version to match Bioconductor

Changes in Version 2.3.2 (2021-10-24)
================================================================================

* Added summary table into the cellQC report
* Improved formatting in QC report
* Added functions getDEGTopTable() & plotBatchCorrCompare()
* Other refactors and bug fixes

Changes in Version 2.3.1 (2021-10-15)
================================================================================

* Several bug fixes

Changes in Version 2.2.2 (2021-10-10)
================================================================================

* Several enhancements, refactors, and bug fixes to the UI
* Refactor documentation and pkgdown site
* Added tutorials for R console analysis
* Updates to the UMAP generation in the SCTK-QC pipeline
* Addition of VAM to Pathway prediction tab
* Bug fix to the mitochondrial gene set functions

Changes in Version 2.1.3 (2021-05-14)
================================================================================

* Added diffAbundanceFET and plotClusterAbundance function
* Linked Shiny UI help buttons to new online help pages
* Several bug fixes

Changes in Version 2.0.2 (2021-05-08)
================================================================================

* Expanded convertSCEtoSeurat() function to copy additional data
* Updated and merged pkgdown docs
* Added HTML reports for Seurat curated workflow
* Refactor of Normalization UI
* Added generic wrapper function for dimensionality reduction
* Added tagging system for matrix type
* Several bug fixes
* Added missing documentation
* Added wrapper functions for normalization, dimensionality reduction and feature selection
* Added function seuratReport() to generate a seurat report from input SCE object

Changes in Version 2.0.1 (2021-01-07)
================================================================================

* Added cell type labeling functional, wrapping SingleR method
* Added cell type labeling UI under differential expression tab
* Added marker identification in Seurat workflow

Changes in Version 2.0.0 (2020-10-16)
================================================================================

* Added quality control (empty droplet detection, doublet detection, etc) functionality
* Ability to import data from varying preprocessing tools
* Ability to export SingleCellExperiment object as varying file types (flat file, Python anndata)
* Added functions for visualization of data
* New CellViewer functionality in UI
* Improvements to differential expression, now includes DESeq2, limma, ANOVA
* Incorporates Seurat workflow

Changes in Version 1.1.26 (2018-10-23)
================================================================================

* New UI design for the Differential Expression tab.
* New UI design for the Data Summary & Filtering tab.
* Support for additional assay modification including log transforming any assay and renaming assays.
* New function visPlot for creating scatterplots, boxplots, heatmaps, and barplots for custom gene sets.
* The Downsample tab now works on a generic counts matrix
* You can upload a SCtkExperiment object or a SingleCellExperiment object saved in an RDS file on the Upload tab.
* Differential Expression results can now be saved in the rowData of the object and loaded for later analysis.
* Improved ability to save a biomarker based on user options.
* The Differential Expression plot is not automatically created, for more user control with large datasets.

Changes in Version 1.1.3
================================================================================

* Improvements to plotting, change text size and hide labels in gsva plots.
* MAST violin and linear model plots are now more square when plotting less than 49 facets.
* Changed y axis label in plotBatchVariance to "Percent Explained Variation"

Changes in Version 1.1.2
================================================================================

* Ability to hide version number in the SCTK GUI.

Changes in Version 1.1.1
================================================================================

* Fixed a bug that would cause the diffex color bar to not display when special
characters were in the annotation.

Changes in Version 0.99.3
================================================================================

* Consistent use of camel case throughout package

Changes in Version 0.6.3
================================================================================

* Additional links to help documentation
* Example matrices on upload page.

Changes in Version 0.4.7
================================================================================

* Ability to download/reupload annotation data frame and convert annotations to
factors/numerics

Changes in Version 0.4.5
================================================================================

* Documentation updates to fix NOTES and pass BiocCheck
