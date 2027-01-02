Changes in Version 2.25.8 (2027-01-02)
================================================================================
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
  curve of another sample if the labels were a factor (#842). If there are no
  results for the chosen cells, they give a warning.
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
* `convertSCEToSeurat()` now uses the values of an `altExp` that is given as
  `countsAssay`, `normAssay` or `scaledAssay`. Before, it ignored them without a
  message. This also applies to Seurat functions with the name of an `altExp` in
  `useAssay`. Rerun these if the `altExp` has all genes. If it has fewer, there
  is now a warning or an error. Genes that were removed from the object are left
  out with a warning. If gene names can mean more than one gene, there is an
  error, or a warning for normalized data. By default, `runSeuratICA()` now uses
  `"seuratNormData"` if `scale = TRUE`. `cbind()` of objects that were scaled
  separately now stops if their scaled genes differ. Before, it could mix up the
  genes (#841).
* The differential expression functions, `runFindMarker()`, `diffAbundanceFET()`
  and `runTSCAN()` now say what is wrong if covariates or cluster labels are
  missing, if a cluster has one cell, or if there are too few genes.
  `runFindMarker()` gives an empty table and a warning if no gene passes the
  filters, and uses `useReducedDim` when it is set. `getFindMarkerTopTable()`
  now works for such markers. `runANOVA()` and `runTSCAN()` now accept factors
  with unused levels (#845).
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
  dimension reductions with column names. They stopped with an error.
* `runSCANORAMA()` now works with NumPy 2 and with sparse matrices (#857).
* `sctkPythonInstallVirtualEnv()` now installs Python packages that fit
  together. Before, BBKNN, Scanpy and louvain could be installed but not loaded.
  If you have this problem, install them again under a new `envname` (#702).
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

Changes in Version 2.25.7 (2027-01-01)
================================================================================
* `runMAST()` now centers numeric covariates, such as age. Before, `Log2_FC` was
  the fold change for cells in which the covariate is zero, so it could be far
  off and even have the wrong sign. It is now the fold change for the average
  cell. Rerun any `runMAST()`, `runDEAnalysis()` or `runFindMarker()` analysis
  that used MAST with a numeric covariate. P-values do not change, but
  filters on `Log2_FC`, such as `onlyPos`, can now give other genes (#834).
* `combineSCE()` now gives a warning when only some objects have an assay, such
  as `logcounts`. The cells of the other objects get zeros in it, as before, and
  these are not real values. The warning names the assay and the objects (#835).
* `runUMAP()` with several samples now uses `nNeighbors` for every sample. A
  sample with fewer cells than that also lowered the number for all samples
  after it. UMAPs change for those samples. The help page now says that
  `initialDims`, 10 by default, also limits the dimensions of `useReducedDim`
  (#839).
* `runDimReduce()` now uses `nComponents` for UMAP and tSNE, as its help page
  says. It was ignored, without a message. Results change only if you set it.
  Without it, every method keeps its own default. Seurat UMAP and tSNE of an
  assay can now also use more than 20 components (#848).

Changes in Version 2.25.6 (2026-12-31)
================================================================================
* This version fixes wrong results in several functions. If you used one of
  these, check the entry below to see if you need to run it again:
    * Differential expression with Limma or DESeq2 and covariates, and with MAST,
    * `diffAbundanceFET()` and `runTSCANClusterDEAnalysis()`,
    * SCTransform and `runSeuratScaleData()`,
    * Seurat functions with a vector for `dims` that does not start at 1,
    * `importSTARsolo()`, `importDropEst()` and `importGeneSetsFromMSigDB()`,
    * `runNormalization()` with `pseudocountsBeforeNorm`,
    * Filters on a variable with missing values,
    * `combineSCE()` for objects with cell names in common,
    * `runScanpyFindClusters()` and `runScanpyFindHVG()`,
    * `runSoupX()` with numeric sample labels,
    * `sampleSummaryStats()`, BCDS plots and cell QC reports,
    * Heatmaps from `plotSCEHeatmap()` and the functions that use it.
* Fixed `runDEAnalysis()` with `method = "Limma"` and covariates. It tested
  the condition and the covariates together, so genes that differ only by a
  covariate such as batch were reported as differentially expressed, and the
  `Pvalue` and `FDR` columns held other statistics. It now tests only the
  condition, adjusted for the covariates. Rerun any `runLimmaDE()`,
  `runDEAnalysis()` or `runFindMarker()` analysis that used Limma with
  covariates. Results without covariates do not change. If the covariates
  determine the condition, for example the sample when each sample belongs to
  one group, the analysis stops with a message.
* Fixed `runDEAnalysis()` with `method = "DESeq2"` and covariates. It reported
  the fold change of a covariate instead of the condition, and tested the
  condition and the covariates together. Rerun any `runDESeq2()`,
  `runDEAnalysis()` or `runFindMarker()` analysis that used DESeq2 with
  covariates. Results without covariates do not change.
  `fullReduced = FALSE`, which always stopped with an error, now runs the Wald
  test.
* `runMAST()` no longer sets low values to zero by default. It always applied MAST's
  adaptive threshold, which is meant for full-length data with a background signal. On
  UMI data it removed most of the real expression, and many markers with it. **All
  MAST results change.** For the results of before, use the new argument
  `useThresh = TRUE` in `runMAST()`, `runDEAnalysis()` or `runFindMarker()`, for
  example for Smart-seq2 data with a background signal. If the groups differ strongly in
  sequencing depth, some genes can be reported only because of that.
* `runMAST()` no longer loses genes that only one of the two groups expresses. MAST
  gives them no fold change, so `onlyPos`, `log2fcThreshold` and `runFindMarker()`
  dropped them without a message, although they can be the best markers. `Log2_FC` is
  now the difference of the group means for these genes, and a message gives their
  number. P-values and other fold changes do not change. Rerun any `runFindMarker()`
  analysis, and any filtered `runDEAnalysis()` analysis, that used MAST.
* `runMAST()` now stops with a message if the covariates determine the condition, for
  example the sample when each sample belongs to one group. MAST then compared single
  samples instead of the two groups.
* `runMAST()` now works with fewer than 30 expressed genes. It used to stop or never
  finish.
* Fixed `diffAbundanceFET()` for most kinds of cluster labels: names, numbers
  that start from 0 or have gaps, numbers stored as text (such as "1" to "12"),
  and factors with unused levels. The affected clusters were reported with
  0 cells and a p-value of 1, which also changed the `FDR` of the others. Rerun
  the analysis if the table shows 0 cells for a cluster that is not empty. Not
  affected: numbers 1, 2, 3, ... without gaps that are stored as numbers, and
  factors with every level in use.
* Fixed `runTSCANClusterDEAnalysis()` for clusters with two or more paths. Genes
  were compared with unrelated genes of the other paths, so genes specific to a
  path could be missed or wrongly reported. Rerun this analysis and
  `plotTSCANClusterDEG()`.
* Fixed SCTransform, which returned wrong values. `runSeuratSCTransform()` and
  `runNormalization()` with the method "SCTransform" gave the log of the raw
  counts, without correction for sequencing depth. Run SCTransform again, and
  anything that used its result, also if you used it in the Shiny app.
    * The values are now those of the "data" layer of Seurat's SCTransform.
    * SCTransform drops genes that are found in fewer than 5 cells. They are
      kept with a value of 0 in every cell, and a message says how many there
      are.
    * The result is now always an assay. With the default name "SCTCounts" it
      was an `altExp`, so use `assay(sce, "SCTCounts")` instead of
      `altExp(sce, "SCTCounts")`. `runNormalization()` failed with that name.
* Fixed `runSeuratScaleData()`, which log-normalized data that was already
  normalized once more before scaling when used with Seurat 5. Run it again,
  and anything that used the scaled data. The results of `runSeuratPCA()` are
  not affected. Raw counts are still log-normalized first, now with a message.
* A vector for `dims` in the Seurat functions now means exactly those
  components, as in Seurat. Before, only its length was used, so `dims = 2:10`
  used the components 1 to 9 without notice. **Results change for vectors that
  don't start at 1 or that skip components.** Run these steps again if you used
  one. One number, such as `dims = 10`, and `1:10` give the same results as
  before.
    * This applies to `runSeuratFindClusters()`, `runSeuratTSNE()`,
      `runSeuratUMAP()`, `runSeuratHeatmap()`, `plotSeuratJackStraw()`,
      `computeHeatmap()`, and `ndims` in `runSeuratIntegration()`. It also
      applies to `runDimReduce()` with the methods "seuratTSNE" and
      "seuratUMAP".
    * `runSeuratJackStraw()` always tests the components from 1 to a number, so
      it accepts only a number or `1:n`.
    * Except in `runSeuratIntegration()`, components that the reduction doesn't
      have are left out with a message.
    * Values that can't be components, such as 0, 2.5 or `c(2, 2)`, now give an
      error.
* Fixed three importers that gave wrong data. Import again if you used one of
  these:
    * `importSTARsolo()` with two samples and the default `STARsoloOuts` read
      the first sample from the "Gene" folder and the second from "GeneFull".
      All samples are now read from "Gene", as documented. With three or more
      samples, the default stopped with an error. A vector with one folder per
      sample, such as `c("GeneFull", "Gene")`, now works in any order.
    * `importDropEst()` gave each cell the barcode and QC values of another
      cell, and stored the QC values as text. They now match the counts and
      are numbers. Data imported with `dataType = "raw"` now gets its QC
      values too.
    * `importGeneSetsFromMSigDB()` with several categories in one call could
      add gene sets of an earlier category to a later, smaller one. This also
      affected scores calculated from these collections.
* Fixed several functions that gave wrong results without a message:
    * `runNormalization()` with `pseudocountsBeforeNorm` also added the
      pseudocount to the input assay, so the raw counts in the returned object
      were changed. The input assay is now left alone. The normalized assay is
      the same as before. If you used this option, import or recreate the
      counts, and rerun later steps that used them.
    * `subsetSCECols()` and `subsetSCERows()` kept cells or features with `NA`
      in the variable used to filter, as if they had passed. They are now
      removed, also for `NA` in `bool`. Filter again if your variable has
      missing values. To keep them, add `| is.na(variable)` to the expression.
    * The filters in the Shiny app also kept cells and features with `NA`. They
      are now removed too, unless you tick `NA` in a filter on categories.
    * The Shiny app could show the QC plots of one sample in the tab of
      another, if the sample variable is a factor or a number. The stored QC
      results were right. Plot again if you used plots from these tabs.
    * `combineSCE()` matched cells of different objects by name. If objects
      had cells with the same name, such as plain barcodes, a `colData`
      variable that only some of them had was copied to the wrong cells.
      Combine the objects again if this applies to you. If the values
      differed, it stopped with an error. Every cell now keeps its own
      values. Cell names that occur more than once now start with the name of
      their object in the list, such as `sample1_`; other names don't change.
      Cells are also no longer lost if two objects in the list have the same
      name.
    * `runScanpyFindClusters()` ignored `resolution` and always used Scanpy's
      default of 1. Cluster again if you set another value.
    * `runScanpyFindHVG(method = "cell_ranger")` gave each gene the statistics
      and the other `rowData` (such as symbols) of another gene, unless the
      genes were sorted by name. Recreate the object and run it again if you
      used this method. Running it twice, and using a feature subset made from
      it, now also work.
    * `plotSCEHeatmap()` with `useReducedDim` showed cell annotations and
      `colSplitBy` groups next to the wrong cells. Plot again if you used them.
      It also no longer stops with `colLabel = TRUE` when cell names contain
      "-".
    * `runSingleR()` with `labelByCluster` stored only the score of the first
      label. It now stores the scores of all labels, as a matrix. The labels
      themselves were right.
* `plotSCEHeatmap()` now scales each feature across cells, as documented.
  Before, it scaled each cell across features, so a marker could look highest
  in the wrong cells. Heatmaps with the default settings look different,
  including those of `plotDEGHeatmap()`, `plotFindMarkerHeatmap()` and
  `plotTSCANPseudotimeHeatmap()`, and those in the app and the HTML reports.
  Plot again if you used one of them. In addition:
    * `scale = "min-max"` now works. It was ignored without a message.
      `"min_max"` still works, and an unknown value is an error.
    * `trim` now limits the plotted z-scores, and not only their colors. It
      doesn't apply to min-max scaled or unscaled values.
    * The default colors of z-scores are centered on 0, the mean of the
      feature.
    * Features with the same value in all cells are shown as 0.
* `runSoupX()` with numeric `sample` labels, such as batches 1, 2 and 3,
  returned the uncorrected counts as its result, without a warning. Run it
  again if you used numeric labels.
* `sampleSummaryStats()` gave a wrong table when `sample` was the name of a
  `colData` column: it had one column per `colData` column, each with 0 or 1
  cells, instead of one per sample. Run it again if you passed a column name.
  A vector with the sample of each cell gave the right results, except that
  cells without a sample (`NA`) were reported as 0 cells.
* `plotBcdsResults()` used CXDS results in two plots: the "BCDS Doublet
  Assignment" plot, and the violin plot that compares the scores of several
  samples. Without CXDS results, it stopped with an error. Make these plots,
  and QC reports with a BCDS section, again. The stored BCDS scores and calls
  were right.
* `runDEAnalysis()` with the default Wilcoxon method no longer stops when cells
  are selected with `index1`. This also fixes the two options of the app's
  Differential Expression tab that select individual cells.
* `runDEAnalysis()` with `useReducedDim` now works with Limma and ANOVA, and with
  MAST for non-negative values such as pathway scores. MAST does not apply its
  expression threshold to a reducedDim. DESeq2 needs counts and now says so.
  A reducedDim without column names now gives a clear message.
* `runLimmaDE()` no longer returns an empty table when there is only one feature.
* The Seurat functions and the Seurat tab of the Shiny app no longer fail with
  "'meta.data' is not a slot in class 'Assay'". This happened when Seurat 5
  objects used the older assay class, for example with
  `options(Seurat.object.assay.version = "v3")` (#775).
* The Seurat functions now work with gene names that contain "|", and with names
  that become the same when Seurat changes "_" to "-". They failed, or with
  Seurat 5 could leave out the genes with "|".
* `runSeuratFindHVG()` no longer fails with `altExp = TRUE` and the method
  "vst" (#825).
* Seurat functions such as clustering, UMAP, tSNE, variable feature selection
  and heatmaps no longer fail after genes or cells were removed from an object
  that had been used with them before. The errors included "replacement has ...
  rows", "Cannot add cells" and "undefined columns selected".
    * They keep using the stored PCA. Run `runSeuratPCA()` again to compute it
      from the remaining genes and cells.
    * `runSeuratJackStraw()` needs a new PCA in this case, and now says so.
    * `getSeuratVariableFeatures()` now returns only genes that are still in
      the object.
    * `nCount_RNA` and `nFeature_RNA` in the result of `convertSCEToSeurat()`
      are now the totals of the genes in the object, not of an earlier step.
* Reductions and cell annotations of an object from `convertSeuratToSCE()` are
  now kept when the cell names contain "_".
* `runDimReduce()` with the methods "seuratUMAP" and "seuratTSNE" now accepts
  any `reducedDim`, including one without column names (#774). If it has fewer
  components than `dims`, all of them are used and a message says so.
* `convertSeuratToSCE()` now converts Seurat 5 objects without normalized data,
  such as one with only raw counts. Importing such an RDS file in the Shiny
  app also works again (#785).
* `convertSeuratToSCE()` has a new argument `useAssay` to choose the Seurat
  assay to convert, for example "SCT" for the results of SCTransform (#785).
    * By default, the counts now come from the assay "RNA", like the normalized
      data. They came from the first assay in the object. This only matters if
      the object has another assay in the first place.
    * A message names the assays that are left out. Split layers give an error
      that says to run `JoinLayers()` first.
    * The variable features of the Seurat object are now kept when it is
      converted back. Because of this, `runSeuratPCA(useFeatureSubset = NULL)`
      and similar calls on an imported Seurat 5 object use these genes, as
      Seurat does. They used all genes before, so their results change.
* `runSingleR()` now works with your own reference (`useSCERef`), which always
  stopped with an error. The names of the results start with
  `SingleR_custom_<labelColName>_`.
* `combineSCE()` now combines matrices and nested DataFrames in `colData`, such
  as the scores of `runSingleR()`. It stopped with an error if two objects had
  them. If only one did, or with `by.c`, it split them into separate variables
  (such as `scores.B`); they now stay one variable, with `NA` for cells without
  values.
* `combineSCE()` now works if an object has a single cell, if there is only one
  gene, if a reduced dimension has one column, or if genes are repeated and
  there is no other `rowData`. Without other `rowData`, the variable with the
  gene names is now always called `rownames`, not `features`.
* `combineSCE()` can combine objects when only some of them have SoupX results.
  The others get their uncorrected counts in the SoupX assay, with a warning. An
  object without those counts gets zeros there, also with a warning.
  Before, it stopped with "number of columns of matrices must match", also in
  the command-line QC pipeline with `--splitSample FALSE`.
* `combineSCE()` no longer stops with "`y` must be a data frame" when a later
  object in the list has no assay type tags, for example because only the first
  one was processed.
* `runPerCellQC()` now works with `mitoGeneLocation = NULL`, which skips the
  mitochondrial metrics, and with a `geneSetCollection` of two or more gene
  sets. Both stopped with an error.
* `importCellRanger()` and the related V2, V3 and Sample functions now also
  find `metrics_summary.csv` in the sample folder, with the matrix files, or
  in the `outs` folder that contains the matrix folder. A metrics file in
  another format is skipped with a message instead of stopping the import. If
  there are no metrics, no empty table is stored (#773).
* `importSTARsolo()` now stores the metrics of every sample. Before, only the
  first sample's were found, and none if `STARsoloOuts` was a "filtered" or
  "raw" folder, as in the command-line QC pipeline.
* `importCellRanger()` and `importCellRangerV3()` now accept `sampleNames`
  when only `cellRangerDirs` is given.
* `runBBKNN()`, `runSCANORAMA()` and `runScrublet()` now show the Python error
  if a module is installed but can't be loaded, instead of saying that it
  can't be found (#702).
* Fixed `runSoupX()` when SoupX fails on a sample, for example a small one:
    * One failing sample no longer discards the results of the others. It is
      skipped with a warning that gives the reason. Its counts in the SoupX
      assay are uncorrected, and its SoupX annotations are `NA`, so check for
      this warning before you use the assay. If SoupX fails on every sample,
      the input is returned unchanged, with a warning (#798).
    * In `runCellQC()` and the Shiny app, a SoupX failure no longer loses the
      other QC results of the same run (#798). This includes invalid arguments,
      such as a `background` with other genes: `runCellQC()` then gives a
      warning and returns the results of the other algorithms.
    * The error for samples with only one cell cluster now explains the cause
      and suggests supplying `cluster`. It was "length of 'dimnames' [1] not
      equal to array extent" (#797).
    * Invalid arguments, such as a misspelled assay name, now stop with an
      error. Before, the input could be returned without SoupX results.
* `runSoupX()` now works with a dense count matrix, and with a vector of
  cluster labels for data with several samples.
* `runScrublet()` now gives a warning when Scrublet fails, instead of only a
  message, and no longer keeps settings of samples that finished before the
  failure.
* `plotSoupXResults()` now works without `sample`, with a run of `runSoupX()`
  that did not use `sample`, and with numeric or factor sample labels. Samples
  that SoupX skipped are left out, with a warning, so the others can be plotted.
* Fixed the report of `reportCellQC()`:
    * It works again for data without a sample column, which is treated as one
      sample (#778), and for sample columns with another name or stored as a
      factor.
    * If `sample` named another column but the data also had one called
      "sample", the doublet summary was split by the wrong column. Make the
      report again if this applies to you.
    * It no longer stops with "cannot coerce type 'closure' to vector of type
      'character'" (#751).
    * The tables with the parameters of each tool were empty, except those of
      DecontX. They now show the settings that were used for each sample.
      Settings with a value for each cell, such as cluster labels, are
      summarized.
    * SoupX results are now shown for runs without `sample`. A sample without a
      SoupX result is named, and the other samples are still shown.
    * A sample column that does not exist, or that has missing values, now
      gives a clear error.
* `reportDropletQC()` has a new argument `sample`, the name of the column with
  the sample of each droplet. The report now has the section with the barcode
  ranks, which was always skipped, and works without `runPerCellQC()`.
* The reports of `reportQCTool()` now show their plots and parameters, which
  were missing for most tools.
* `singleCellTK(inSCE)` now opens the Shiny app with your object. The session
  ended right after the start.
* The filters in the Shiny app now stop with a message if they would remove
  every cell, as they already did for features. The data stays as it was.
  Before, the app continued with an empty object.
* If plotting the results of one QC tool fails in the Shiny app, the results of
  the other tools are now still plotted, and a message names the tool. Samples
  without results get a note in their tab. The results of doubletFinder are now
  also plotted if you run scrublet at the same time.
* "Update All" on the app's Differential Expression tab no longer ends the
  session after a MAST run. `runMAST()` now stores its results as a plain
  `data.frame`, like the other methods.
* In the app, the Differential Expression and Find Marker tabs have a checkbox that
  turns MAST's adaptive threshold on. "View Thresholding" is shown for MAST only.
* In the app's Differential Expression tab, "Only up-regulated genes" now also
  works when the groups are selected by annotation.
* The Seurat tab of the Shiny app now draws the ICA heatmaps of the first four
  components. Only the first was drawn, and the other panels were empty.
    * `plotSeuratHeatmap()` leaves out labels of components that weren't
      computed, with a message, instead of drawing an empty panel.
* `runScanpyFindClusters()` now needs only the Python module of the chosen
  method (`louvain` or `leidenalg`), not both.
* Fixed example code that could not run in the Celda and cell QC articles
  (#810).
* Updated the security policy: how to report a vulnerability privately, which
  versions get fixes, and advice for hosting the Shiny app (#817).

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
