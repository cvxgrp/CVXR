# CVXR 1.9.4 — CRAN Submission Comments

## Overview

CVXR 1.9.4 tracks CVXPY 1.9.4 and carries its fixes. It is chiefly a
performance release: `psolve()` takes 47% less time than in 1.9.3 on CVXR's 19
benchmark problems (geometric mean), and a problem with parameters needs far
less memory. It requires S7 1.0.0 or later and scs 3.3.2 or later. NEWS has the
details.

## Resubmission

This replaces the CVXR 1.9.4 tarball submitted on 2026-12-03. Changes:

- scs 3.3.2 or later is required again. The earlier tarball asked for 3.3.1 only
  because CRAN's Windows binaries were still at scs 3.3.1.
- With `R_KEEP_PKG_SOURCE=yes`, a few S7 generics missed CVXR's faster dispatch
  path. They no longer do. Results are unchanged.
- Test updates for ECOSolveR 0.7.1 and for Windows.

## R CMD check results

**0 errors | 0 warnings | 0 notes**

- macOS 27.2.1 (aarch64-apple-darwin23), R 4.6.2 (2026-10-29), `--as-cran`,
  2026-12-05: Status OK; the CRAN test subset passes (1491 expectations, 0
  failures). Two INFO lines: the Enhances packages gurobi, xpress and ipopt are
  not in mainstream repositories but are available from the
  `Additional_repositories` listed in DESCRIPTION; and the installed size is
  6.9 Mb.
- Windows, R-devel: a check there is expected to report "Package required and
  available but unsuitable version: 'scs'". This is a false positive:
  - scs 3.3.2 has been on CRAN since 2026-11-28;
  - its Windows binaries for R-release and R-oldrel appeared on 2026-12-04;
  - the R-devel index (`bin/windows/contrib/4.7`) still lists scs 3.3.1,
    because Windows binary builds for R-devel stopped on 29 November.

  The 2026-12-03 tarball, which needed only scs 3.3.1, passed on win-builder
  R-devel (2026-11-17 r90926 ucrt, x86_64-w64-mingw32): 1490 expectations, 0
  failures, 0 warnings, 3 skips (two need complex sparse matrices, which Matrix
  lacks; one needs ECOSolveR, not installed there).

## Reverse dependencies

2026-12-03, `revdepcheck` 1.0.0.9002, R 4.6.2, macOS 27.2.1 (aarch64),
Bioconductor included. We checked all 46 reverse dependencies (45 CRAN, 1
Bioconductor), comparing CVXR 1.9.3 (CRAN) with 1.9.4.

- **0 packages broken.**
- `aramappings` was reported as a new problem, an artifact of the parallel
  check: its tests start their own PSOCK cluster, which could not open a port
  among 15 concurrent checks ("creation of server socket failed: port 11901
  cannot be opened"). Re-checked serially against the same CVXR 1.9.4 library,
  its tests pass. Its remaining ERROR, a vignette figure that is not found
  (`../man/figures/vignette_cereals_ara_bb.jpg`), occurs with CVXR 1.9.3 as well.
- `SCMs`: `R CMD check` timed out with both versions.
- `SIHR`, `fairml`: `revdepcheck` recorded no result, but their check logs show
  Status OK with both versions.

## Previous submission

CVXR 1.9.3 is the current CRAN version.
