# singleCellTK Roadmap

This file tells contributors (human and agent) where the package is heading
and in what order. It is not a changelog (see `NEWS.md`) or a decision
record (see `dev/adr/`). Items marked `TODO` or listed under
[Decisions needed](#decisions-needed) are open: ask the maintainer before
working on them, and don't infer an answer.

Each phase gets its own spec in `dev/plans/` before work starts, and an ADR
where the standards require one. This file sets direction only.

## Where we are going

Every analysis operation (for example filtering or clustering) should have
the same matching parts:

| Part | What it does | Where it lives |
|---|---|---|
| Core functions | Run the analysis and plot the result | `R/` |
| Summary | Returns the few numbers needed to judge the result | `R/` |
| Shiny module | Runs the core functions from a user interface | `R/` |
| Report section | Shows the result, alone or inside a larger report | `inst/rmarkdown/` |

The console, the app, the reports, and AI agents then all use the same
functions, and no analysis logic exists in only one of them.

**Real analysis is iterative.** Clustering often shows that the filters were
wrong, and the analyst goes back. The design has to make going back easy:
nothing should assume that steps run once, in order. The data object should
therefore hold several subsets of the same data, with a record of how each
result was made.

**Use what Bioconductor already has.** Before writing or repairing a
function, look for one in the packages singleCellTK already imports, then in
the rest of Bioconductor and CRAN. A wrapper should add something: consistent
arguments, subset support, a provenance record, or a place in the app and
reports.

## Overview

| Phase | Work | Done when |
|---|---|---|
| 1 | Open PRs, issues, and security fixes | Every PR and issue listed here is finished or closed with a reason |
| 2 | Cleanup | Files are named consistently; no R file has 0% coverage |
| 3 | Data object and provenance | One object holds several subsets, and every analysis step is recorded |
| 4 | Core R functions | Every operation has complete, tested run, plot, and summary functions |
| 5 | Shiny modules | `server.R` only connects modules |
| 6 | Report sections | Any set of operations can be combined into one report |
| 7 | Agent tools and skills | An agent can run an analysis and justify its choices |
| Later | Public module interface | Other developers can use the modules in their own apps |
| Side | Command-line QC image | CI builds it for each release |

The work goes layer by layer: one layer is finished for all operations
before the next begins. The exception is a small
[agent trial](#agent-trial-during-phase-2) during phase 2. Bug fixes and
Bioconductor release work always take priority over the current phase.

## Phase 1: Open PRs, issues, and security fixes

This covers every PR and issue open on 2026-12-29. Reproduce older issues on
the current version first, since some may already be fixed. Within each
group, wrong results and crashes come first.

**Shiny app**

- [x] Only the last gene filter on an assay is applied (#820).
- [x] Choosing two operators in a table filter ends the session (#816).
- [x] The Celda tab selects variable features from normalized data instead
      of raw counts (#805).
- [x] The Normalize tab of the Seurat workflow fails with "'meta.data' is not
      a slot in class 'Assay'" (#775).
- [ ] Changed filter settings aren't picked up (#615), and an error can't be
      cleared without restarting the app (#617). Fix the filtering cases now;
      resetting any step comes with the modules in phase 5.

**R functions**

- [x] Seurat 5: two of three variable-feature methods fail (#804).
- [x] `seuratUMAP` can't find the reductions (#774).
- [x] `convertSeuratToSCE()` can't choose the assay, so SCTransform results
      are missed (#785).
- [x] SoupX error handling (#797, #798).
- [x] `importCellRanger()` finds `metrics_summary.csv` only in the standard
      folder layout (#773).
- [ ] `runBBKNN()` doesn't find an installed bbknn (#702). Since 2.25.6 it
      shows the Python error, which is needed to find the cause.
- [ ] Support alevin-fry import (#579). `fishpond::loadFry()` already reads
      it into a `SingleCellExperiment`, so a thin wrapper may be enough.

**Reports and documentation**

- [x] `reportCellQC()` ignores its `sample` argument in places (#778) and
      fails on some data (#751). The two may share a cause.
- [x] The Celda article calls `plotRPC()` with an argument it doesn't have
      (#810).

**Open pull requests**

- [ ] #747, rename clusters from the app: update it to the current `devel`,
      then export, document, and test `renameClusters()`.
- [ ] #779, website menu: keep the `_pkgdown.yml` and README changes and drop
      the `docs/` files, which only the site owner rebuilds. The new menu
      leaves out the a la carte tutorial, so add it back.
- [ ] #812, CI on Bioconductor 3.25: waiting for packages (see phase 2).

**Security and checks**

- [ ] Finish the security follow-ups (#818). The policy (#817) is done.
- [ ] Clear `R CMD check` and BiocCheck ERRORs and WARNINGs.
- [ ] **After the Shiny fixes:** rebuild the `sctk_shiny` Docker image so the
      maintainer can deploy it. Its Dockerfile isn't in this repo, so add it.

The remaining open issues (#801, #802, #803) are about testing the app and
are in phase 2.

## Phase 2: Cleanup

- [ ] **Agree on the list of operations** (draft [below](#operations)). File
      names, modules, and report sections all follow it.
- [ ] **Rename R files** to match. Names currently mix actions (`runUMAP.R`)
      with source packages (`scater_PCA.R`, `scds_doubletdetection.R`). Name
      test files the same way. Renames only, with no code changes, in one PR.
- [ ] **Split the largest files** by operation, for example `ggPlotting.R`
      and `ggPerQCWrapper.R` (needs an ADR).
- [ ] **Raise coverage** from 53% to about 70%. Start with the 11 files at
      0%, which include scanpy, SoupX, the HTML reports, and downsampling.
- [ ] **Basic app tests.** Fix what stops `shinytest2` from running (#803,
      #802, #801), then add a small set that opens each tab and runs the main
      steps. Phase 5 shouldn't start without these.
- [ ] **Lint.** New code must be clean. Reduce the backlog in its own PRs.
- [ ] **CI.** Move to Bioconductor 3.25 when its packages are available
      (#812), and add `check_pkgdown()`.

### Agent trial (during phase 2)

Most of the basic functions already exist, so one small trial can test the
agent idea before the later phases depend on it. It is a throwaway
prototype.

- **Scope:** one MCP tool set and one skill covering one loop: QC, filter,
  cluster, check the clusters, and go back to change the filters if needed.
- **Questions to answer:** Can an agent choose filters sensibly from numeric
  summaries? Does it recognize when it should go back? Which summaries were
  missing? Is an MCP server needed, or is a skill enough for agents that can
  already run R?
- **Output:** a short findings document in `dev/plans/`. It feeds into the
  designs for phases 3 and 4.

## Phase 3: Data object and provenance

This comes before the other layers because every function, module, report
section, and agent tool reads and writes the data object.

**Store subsets with [ExperimentSubset](https://github.com/campbio/ExperimentSubset).**
Its objects extend `SingleCellExperiment` and keep named subsets, each with
its own assays and embeddings, without copying the shared data. A new filter
becomes a new subset, and the original cells stay available.

- [ ] Trial: run the existing functions on an ExperimentSubset object and
      list what breaks. One known limit is that `[` doesn't work yet on an
      object that contains subsets.
- [ ] ADR: how functions choose a subset, and whether to accept the new
      dependencies (`SpatialExperiment` and `TreeSummarizedExperiment`). A
      simple start is to take the subset out with `getSubsetExperiment()`,
      run the existing code, and put it back with `setSubsetExperiment()`.
- [ ] Replace the `altExp`s that now hold variable-feature subsets.
- [ ] Keep accepting plain `SingleCellExperiment` objects, and keep reading
      objects saved by earlier versions.

**Record provenance in the object**, as Seurat does with its `commands` slot.
Today most QC functions store their parameters in `metadata()`, but
normalization, dimensionality reduction, and clustering don't.

- [ ] Build the storage in ExperimentSubset, which already knows the subsets
      and their parents, and have singleCellTK write to it through functions
      that ExperimentSubset exports. Other packages, such as decontX, could
      then use it too. Proposed in campbio/ExperimentSubset#152; it needs an
      ADR there.
- [ ] Settle one design question there: `getSubsetExperiment()` returns a
      plain `SingleCellExperiment`, which has no such slot. Records written
      while working on it need a temporary place, such as `metadata()`, and
      must be moved to the slot by `setSubsetExperiment()`.
- [ ] Each record holds the package, version, function, parameters, time,
      input data, subset, and names of the outputs. Take field names from
      [MAMS](https://github.com/single-cell-mams/mams)
      ([paper](https://pubmed.ncbi.nlm.nih.gov/39090672/)) where they fit.
- [ ] Every `run*` function writes a record through one shared helper.
- [ ] `getSceParams()` and the reports read from these records.

## Phase 4: Core R functions

- [ ] **Move analysis logic out of the app.** Filtering is the main case:
      `filterSCE()` exists only in `inst/shiny/helpers.R`. The new function
      creates a subset and records why each cell or feature was removed.
- [ ] **Review every operation** for missing or broken functions, especially
      plots. Known gaps are in the [operations table](#operations).
- [ ] **Remove overlap with other packages.** For each exported function,
      decide whether to keep it, make it a thin wrapper, or deprecate it.
- [ ] **Clean up the plots.** Start with the marker dot plot: `plotBubble()`
      has its own code, although scater, already imported, has `plotDots()`.
      The Seurat and Scanpy tabs each use a different dot plot.
- [ ] **Add slingshot** as a second trajectory method. It uses the same
      `TrajectoryUtils` classes as TSCAN, so the two should share plots and
      result accessors where possible.
- [ ] **Summaries** for each operation. Include cluster-level QC (QC metrics,
      doublet rate, and sample mix per cluster), because that is the evidence
      for going back to filtering.
- [ ] **Rerun from a changed step.** Use the provenance records to repeat the
      later steps after an earlier one changes.
- [ ] **Compare two subsets**, for example which clusters appear, merge, or
      disappear after filters change.
- [ ] **Consistent arguments** across functions. Renamed arguments go through
      deprecation.

Existing exported functions keep working throughout.

## Phase 5: Shiny modules

`server.R` has about 10,000 lines and 255 observers sharing one state object.
Update functions such as `updateColDataNames()` set inputs on many tabs at
once, which is what ties the tabs together.

- [ ] Write an ADR for the module design: what a module receives, what it
      returns, and how modules learn that the data changed.
- [ ] Convert one operation per PR, on a `refactor/` branch.
- [ ] Each module only calls exported functions and has `testServer()` tests.
- [ ] Each module can also be opened alone from the console on a user's own
      object, and returns the updated object.
- [ ] Rebuild the Seurat, Scanpy, and Celda workflow tabs from the modules.

## Phase 6: Report sections

- [ ] One child R Markdown section per operation. The Seurat reports already
      work this way.
- [ ] One function that builds a report from the operations found in the
      object.
- [ ] Rebuild `CellQC.Rmd` (1,320 lines) and the single-tool QC reports from
      shared sections.
- [ ] Keep the existing `report*()` functions working.
- [ ] Let users create reports from the app, which can't be done today.

This phase doesn't depend on Shiny, so it can overlap with phase 5.

## Phase 7: Agent tools and skills

This builds on phases 3, 4, and 6 and doesn't need Shiny.

**Reusing the code.** Agents should call singleCellTK instead of rewriting
it.

- [ ] A usage skill for coding agents: which function to use for each task,
      with working examples.
- [ ] An MCP server for agents that can't run R themselves, or that need to
      keep a dataset loaded between steps. Tools refer to a dataset by name
      and return summaries and plots, never the full object. The `mcptools`
      package on CRAN is the likely base.
- [ ] Decide whether this lives in singleCellTK or a companion package.

**Interpreting the data.** Skills record how an experienced analyst judges
results.

- [ ] Organize skills around decisions and loops, not single steps. An
      example is "does this cluster reflect biology or poor-quality cells,
      and should the filters change?"
- [ ] Write each skill from an interview with the maintainer: what to look
      at, what good and bad look like, what is misleading, and when to go
      back.
- [ ] Turn anything that can be computed into a tested R check, such as
      missing biological replicates or batch confounded with condition. Keep
      only the judgment in the skill.
- [ ] Test skills on datasets with known answers, including flawed ones, and
      compare the conclusions with the maintainer's.

**Pipelines.**

- [ ] Combine the tools and skills into a full analysis that can go back to
      earlier steps, with a limit on the number of rounds.
- [ ] Stop for a person at key decisions.
- [ ] Record each decision, the evidence, and rejected alternatives in the
      report, next to the provenance records.

## Later: public module interface

- [ ] Export and document the Shiny modules so that other developers can use
      them in their own apps. From then on, changes to a module's interface
      go through Bioconductor's deprecation process, so wait until the
      modules have been stable for at least one release.

## Side track: command-line QC image (lower priority)

The latest `sctk_qc` image is 2.14.0 (May 2024), and the `Dockerfile`
installs 2.12.2. The tutorial builds its `docker pull` command from the
installed package version, so it now names an image that doesn't exist.

- [ ] Correct the tutorial.
- [ ] Base the image on the Bioconductor image for the matching release.
- [ ] Build and test the image in CI for each release.
- [ ] Add a small end-to-end test of `exec/SCTK_runQC.R`.

## Operations

Draft list, based on the current functions and app tabs. The gaps come from
a quick search of the code, not a full review.

| Operation | In the app | Report today | Known gaps |
|---|---|---|---|
| Import and annotation | Yes | No | |
| Droplet QC | No | Yes | Not in the app |
| Cell QC | Yes | Yes | |
| Filtering | Yes, with logic only in the app | No | No console function; no before/after plot |
| Normalization | Yes | Seurat only | No plot |
| Batch correction | Yes | No | |
| Feature selection | Yes | Seurat only | Seurat 5 failures (#804) |
| Dimensionality reduction | Yes | Seurat only | |
| Clustering | Yes | Seurat only | |
| Marker detection | Yes | Yes | Three different dot plots |
| Differential expression | Yes | Yes | |
| Differential abundance | No | Yes | Not in the app, including `plotClusterAbundance()` |
| Cell type labeling | Yes | No | No plot of labels or scores; the tab shows no result |
| Enrichment and pathways | Yes | No | `plotEnrichR()` isn't in the app |
| Trajectory | Yes | No | TSCAN only; add slingshot |
| Sample size calculation | Yes | No | |
| Visualization (viewer, heatmap, bubble plot) | Yes | No | |
| Export | Yes | Not needed | |

## Decisions needed

- **Target releases** for each phase. Bioconductor 3.25 is due in April 2027.
- **Dependencies.** The package has 87 Imports. Which can move to
  Suggests? ExperimentSubset would add more.
- **Retired methods.** Which wrappers should be deprecated? The overlap
  review in phase 4 proposes a list; decide before phase 5, so retired
  functions don't get modules.
- **New methods.** Slingshot is planned (phase 4). TODO: any others.
- **Indentation.** Convert from 2 to 4 spaces, as Bioconductor recommends? If
  so, do it in its own PR during phase 2, with `.lintr` changed at the same
  time.
- **Website.** Moving the pkgdown site to GitHub Pages, deployed by CI, is
  planned but not scheduled. Until then `_pkgdown.yml` `url:` is
  `https://www.camplab.net/sctk/`, matching `URL` in `DESCRIPTION`. Update
  both when the site moves.
- **Out of scope.** TODO: directions the lab has decided against.
