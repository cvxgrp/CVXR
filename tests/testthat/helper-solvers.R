## Solver availability guard for tests.
## Delegates to CVXR:::.solver_package_available() so the package owns the
## "is this solver usable?" policy (including the Rmosek >= 10 stub guard).
## Usage: require_solver("GLPK_MI")  -- skips test if Rglpk not installed
require_solver <- function(solver_name) {
  if (!CVXR:::.solver_package_available(solver_name)) {
    testthat::skip(paste0("Solver unavailable: ", solver_name))
  }
}

## Solvers CVXR does NOT Import. Imports: clarabel, highs, osqp, scs.
.NON_IMPORTS_SOLVERS <- c("MOSEK", "GUROBI", "CPLEX", "SCIP", "XPRESS",
                          "GLPK", "GLPK_MI", "ECOS", "ECOS_BB", "CVXOPT",
                          "PIQP")

## Run `code` with AUTOMATIC solver selection restricted to the Imports
## solvers, restoring the previous exclusion list afterwards.
##
## WHY, and why it is SCOPED rather than suite-wide. A maintainer's machine may
## have all 15 solvers licensed, so `psolve(prob)` with no `solver=` picks the
## highest-priority INSTALLED solver -- MOSEK here, which CI and CRAN never
## have. A test relying on auto-selection then measures a different solver for
## the maintainer than for anyone else. That is not theoretical: three DQCP
## bisection tests failed locally and passed on CI because auto-selection
## reached MOSEK and MOSEK could not solve the bisection subproblems. The
## failure looks exactly like a code regression, which is the expensive part.
##
## Excluding suite-wide is NOT the fix, and was tried: this package has whole
## files of tests that exist to exercise XPRESS, MIQP, MI-SOCP and other
## capabilities the Imports solvers do not have, and a blanket exclusion makes
## those error out with "no installed solver supports ...". Determinism is
## wanted for the tests that do not care which solver runs; the solver-specific
## tests must keep seeing their solver.
##
## So wrap only the tests whose POINT is the result, not the solver:
##     val <- with_imports_solvers(psolve(prob, qcp = TRUE))
##
## Exclusion governs AUTOMATIC selection only -- an explicit `solver = "ECOS"`
## inside the block still runs, and `installed_solvers()` still reports the
## full set, so `require_solver()` guards are unaffected.
with_imports_solvers <- function(code) {
  old <- CVXR:::.cvxr_env$excluded_solvers
  CVXR::set_excluded_solvers(.NON_IMPORTS_SOLVERS)
  ## on.exit, not a trailing call: the list must be restored even when `code`
  ## signals, or one failing test silently re-scopes every test after it.
  on.exit(CVXR::set_excluded_solvers(old), add = TRUE)
  force(code)
}

## The warnings of a DQCP solve. Bisection ends within `eps` of the optimum,
## and just past the optimum the feasibility sub-problem is infeasible by less
## than the solver can certify. Clarabel then returns InsufficientProgress or
## NumericalError (both SOLVER_ERROR), or AlmostPrimalInfeasible. A failed
## sub-solve warns twice (bisection.py:38-43 and :147-151); an inaccurate one
## warns once. CVXPY 1.9.4 raises the same warnings, in the same numbers, on
## the problems measured at 1.9.3.9147 (minimize x / y: 59; maximize x * y: 80);
## the number depends on the solver build and the platform. All of them carry
## class BisectionWarning, so a test about the ANSWER of a DQCP solve muffles
## that class and nothing else:
##     suppressWarnings(val <- psolve(prob, qcp = TRUE), classes = "BisectionWarning")
## This is the one use of suppressWarnings() in the suite. What the warnings
## say, and how many there are, is tested in test-bisection-solver-failure.R.

## A solve whose outcome depends on the platform. SCS and Clarabel follow
## different iterates under different BLAS builds and CPUs, so the same
## problem can end `optimal` on one machine and `optimal_inaccurate` on
## another (CI, 2026-12-06: the SCS solve in test-matrix-frac-conditioning.R
## warned on macOS and on GitHub's arm64 runner, not on ubuntu-latest). Such a
## solve may or may not warn, so neither expect_warning() nor a bare call is
## right everywhere. Wrap it:
##     expect_solver_warnings(val <- psolve(prob, solver = "SCS"), prob)
## Any warning other than InaccurateSolutionWarning and BisectionWarning fails
## the test. With `prob`, "Solution may be inaccurate" is required exactly when
## status(prob) is inaccurate after the solve. Without it, for a DQCP solve
## (its final status says nothing about the sub-solves) or a solve expected to
## error, those two classes are allowed and not required.
expect_solver_warnings <- function(code, prob = NULL) {
  warned <- FALSE
  value <- withCallingHandlers(code, warning = function(w) {
    if (inherits(w, "InaccurateSolutionWarning")) {
      warned <<- TRUE
    } else if (!inherits(w, "BisectionWarning")) {
      testthat::fail(paste("Unexpected warning:", conditionMessage(w)))
    }
    invokeRestart("muffleWarning")
  })
  if (!is.null(prob)) {
    st <- CVXR::status(prob)
    if (is.null(st)) {
      testthat::fail("The problem has no status after the solve.")
    } else {
      testthat::expect(
        identical(st %in% CVXR:::INACCURATE_STATUS, warned),
        sprintf("status is \"%s\" but \"Solution may be inaccurate\" was %s",
                st, if (warned) "raised" else "not raised"))
    }
  }
  invisible(value)
}
