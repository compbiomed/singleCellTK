# 0007. Run GitHub CI against Bioconductor devel

- **Status:** Proposed
- **Date:** 2026-10-08
- **Deciders:** TODO (maintainer approval required)

## Context

The `devel` branch is the Bioconductor devel version of singleCellTK, but
GitHub CI installed the Bioconductor *release* packages that match the
runner's R version (Bioc 3.23 for R 4.6). CI therefore tested devel code
against older dependencies than the Bioconductor builders use. It failed
on warnings the builders don't see, such as decontX 1.10's deprecated
scuttle calls, which decontX 1.11 in devel no longer makes, and it could
miss problems they do see.

The macOS jobs never reached the check: `alabaster.base` (needed by
celldex and scRNAseq) has no macOS binary for the current release, and its
source build fails to link OpenSSL. The BiocCheck job ran on macOS, so it
failed the same way.

## Decision

We will:

- Set `R_BIOC_VERSION` to the current Bioconductor devel version ("3.24")
  in `R-CMD-check.yaml` and `BioC-check.yaml`. pak, used by
  `setup-r-dependencies`, then installs Bioconductor devel packages.
- Before installing dependencies on macOS, install Homebrew's
  `openssl@3` and add its `lib` and `include` directories to `LDFLAGS` and
  `CPPFLAGS` in `~/.R/Makevars`.
- Run BiocCheck on `ubuntu-latest` and install it with the other
  dependencies (`bioc::BiocCheck`), so it also comes from devel.
- Wrap singleCellTK's calls into batchelor (`fastMNN`, `reducedMNN`,
  `mnnCorrect`) in `.muffleUpstreamDeprecations()`, which muffles only
  base R deprecation warnings raised inside batchelor.

## Consequences

- CI tests what the Bioconductor devel builders build, so a green CI
  should predict a clean build report.
- `R_BIOC_VERSION` must be updated at each Bioconductor release (April and
  October). `dev/RELEASE.md` should gain that step. If it is forgotten, CI
  silently tests against an old devel.
- This works directly only in the April–October half of the year, when
  Bioconductor devel runs on the released R. After an October release,
  devel needs R-devel: Bioc 3.25's `BiocVersion` requires R >= 4.7.0, so
  on R release pak cannot install AnnotationHub, ExperimentHub, or
  anything that depends on them. In December 2026 the 3.25 repository was
  also still missing several packages singleCellTK needs (scran,
  DropletUtils, decontX, ensembldb, scDblFinder, scMerge, scRNAseq, and
  BSgenome, which ensembldb needs), whose devel builds were failing. CI
  therefore stayed on 3.24 and R release after the October 2026 release
  (see #812). Moving CI to 3.25 needs `r: 'devel'` in the matrix, and
  waits until that repository is complete.
- The first CI runs build many Bioconductor packages from source on Linux
  until the cache is warm.
- The macOS OpenSSL step and the batchelor muffling are workarounds. Remove
  them once binaries exist or batchelor updates.

## Alternatives considered

- **Keep testing against release.** Rejected: it tests the wrong
  dependencies and fails on warnings that are already fixed in devel.
- **Use the `bioconductor/bioconductor_docker:devel` container.** This
  matches the builders' system libraries more closely, but only runs on
  Linux and would replace the existing r-lib/actions setup. It is worth
  revisiting when CI is modernized (ROADMAP).
- **Drop macOS from CI.** Rejected: one of the Bioconductor builders is
  macOS, and the OpenSSL fix is small.
