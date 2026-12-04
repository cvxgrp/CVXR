## Guards for recorded divergences from CVXPY that had none (ADR D_PORT.19; the
## registry is notes/audit/departures.tsv, and each test names its row). Each
## test pins what CVXR does where CVXPY 1.9.3 does something else, so that a
## later change, or a port of upstream's behavior, fails here instead of passing
## silently. The upstream lines are cited per test.

# -- D_PORT.14/C0757: diffcp defaults to Clarabel, `verbose` not forwarded ------
## Upstream defaults `solve_method` to SCS (diffcp_conif.py:154) and forwards
## `verbose` (:174). CVXR defaults to Clarabel, and does not forward `verbose`:
## diffcp R's Clarabel branch has its own, so passing it errors "formal argument
## "verbose" matched by multiple actual arguments" (measured with diffcp 0.1.2).

## @cvxpy NONE
test_that("D_PORT.14/C0757: DIFFCP defaults to Clarabel and solves with verbose = TRUE", {
  skip_if_not_installed("diffcp")
  x <- Variable(2)
  prob <- Problem(Minimize(sum_squares(x - c(1, 2))), list(x >= 0))
  pd <- problem_data(prob, solver = "DIFFCP")
  raw <- solve_via_data(pd$chain, pd$data, warm_start = FALSE, verbose = TRUE,
                        solver_opts = list())
  expect_null(raw$error)
  expect_identical(raw$solve_method, CVXR:::CLARABEL_SOLVER)
  expect_identical(unname(raw$info$status), "Solved")
  ## and the default solve is right end to end
  val <- psolve(prob, solver = "DIFFCP")
  expect_equal(status(prob), "optimal")
  expect_equal(as.numeric(value(x)), c(1, 2), tolerance = 1e-4)  # measured 3e-5 off
})

# -- D_PORT.14/C1011: tree_copy keeps a shared subtree shared ------------------
## Upstream's Canonical.copy only READS `id_objects` (canonical.py:86-112), so a
## subtree that appears twice in one tree is copied twice. CVXR's expr_copy also
## stores each copy in `id_objects`, so within one tree_copy the shared subtree
## is copied once and both parents point at the same copy.

## @cvxpy NONE
test_that("D_PORT.14/C1011: a subtree shared within one tree_copy is copied once", {
  y <- Variable(3)
  s <- exp(y)
  e <- abs(s) + square(s)
  expect_identical(e@args[[1L]]@args[[1L]]@id, e@args[[2L]]@args[[1L]]@id)
  cp <- CVXR:::tree_copy(e)
  a <- cp@args[[1L]]@args[[1L]]
  b <- cp@args[[2L]]@args[[1L]]
  expect_false(identical(a@id, s@id))   # it is a copy
  expect_identical(a@id, b@id)          # and only one
  ## The same holds directly under an AddExpression (its own expr_copy method).
  cp2 <- CVXR:::tree_copy(s + s)
  expect_identical(cp2@args[[1L]]@id, cp2@args[[2L]]@id)
  expect_false(identical(cp2@args[[1L]]@id, s@id))
})

# -- D_19.8/highs-qp-ray: an infeasible QP on HiGHS returns the Farkas ray ------
## Upstream's QP interface returns no dual on an infeasible solve
## (highs_qpif.py:117, failure_solution with no duals); CVXR's keeps HiGHS's
## dual ray (user, 2026-10-14; docsreg_9204/highs_ray_probe.R gives 1, 1, 1).
## A quadratic objective is what sends a named-HiGHS problem to the QP
## interface since the D_19.8 port.

## @cvxpy NONE
test_that("D_19.8/highs-qp-ray: an infeasible QP on HIGHS carries the Farkas certificate", {
  require_solver("HIGHS")
  A <- matrix(c(1, 0, 0, 1, -1, -1), nrow = 3, byrow = TRUE)
  b <- c(0, 0, -1)
  x <- Variable(2)
  con <- A %*% x <= b
  prob <- Problem(Minimize(sum_squares(x)), list(con))
  expect_true(S7::S7_inherits(problem_data(prob, solver = "HIGHS")$chain@solver,
                              CVXR:::HiGHS_QP_Solver))
  psolve(prob, solver = "HIGHS")
  expect_equal(status(prob), "infeasible")
  y <- as.numeric(dual_value(con))
  expect_length(y, 3L)
  ## Farkas certificate for A x <= b: y >= 0, A^T y == 0, b^T y < 0.
  expect_true(all(y >= -1e-6))
  expect_equal(as.numeric(t(A) %*% y), c(0, 0), tolerance = 1e-6)
  expect_lt(sum(b * y), 0)
})

# -- D_PORT.20/highs-status: unmapped HiGHS statuses are SOLVER_ERROR -----------
## Upstream falls back to `s.UNKNOWN` (highs_conif.py:170, highs_qpif.py:82),
## the sign/curvature sentinel, which no status set contains; CVXR falls back
## to SOLVER_ERROR in both interfaces, so the solve raises a SolverError.

## @cvxpy NONE
test_that("D_PORT.20/highs-status: every unmapped HiGHS model status inverts to solver_error", {
  mapped <- as.integer(names(CVXR:::HIGHS_STATUS_MAP))
  unmapped <- setdiff(0:19, mapped)   # HighsModelStatus runs 0..19 (kHighsInterrupt)
  expect_true(all(c(0L, 15L, 17L, 18L, 19L) %in% unmapped))
  for (slv in list(CVXR:::HiGHS_Conic_Solver(), CVXR:::HiGHS_QP_Solver())) {
    got <- vapply(unmapped, function(code)
      CVXR:::reduction_invert(slv, list(status = code), list())@status, "")
    expect_identical(unique(got), CVXR:::SOLVER_ERROR, info = class(slv)[[1L]])
  }
  ## upstream's fallback is the sentinel "UNKNOWN" (settings.py:202), which
  ## CVXR holds as UNKNOWN_SIGN / UNKNOWN_CURVATURE
  expect_false(identical(CVXR:::SOLVER_ERROR, CVXR:::UNKNOWN_SIGN))
})

# -- D_PORT.20/mosek-psd-scaling: MOSEK takes the sqrt(2)-scaled triangle --------
## Upstream's MOSEK sets PSD_SQRT2_SCALING = False (mosek_conif.py:111); CVXR's
## MOSEK interface uses SVEC_PSD_CONE with SCS's sqrt(2)-scaled lower triangle
## (DM.2), so the flag is TRUE. The solve checks the flag where it matters: the
## optimum depends on an off-diagonal entry.

## @cvxpy NONE
test_that("D_PORT.20/mosek-psd-scaling: MOSEK's PSD format is the sqrt(2)-scaled triangle", {
  slv <- CVXR:::Mosek_Solver()
  expect_true(slv@PSD_SQRT2_SCALING)
  expect_identical(slv@PSD_TRIANGLE_KIND, CVXR:::TriangleKind$LOWER)
  require_solver("MOSEK")
  X <- Variable(c(2, 2), symmetric = TRUE)
  prob <- Problem(Maximize(X[1, 2]), list(X %>>% 0, X[1, 1] == 1, X[2, 2] == 4))
  val <- psolve(prob, solver = "MOSEK")
  expect_equal(status(prob), "optimal")
  expect_equal(val, 2, tolerance = 1e-6)   # |X12| <= sqrt(X11 X22) = 2
  expect_equal(value(X), matrix(c(1, 2, 2, 4), 2), tolerance = 1e-5)
})

# -- D_PORT.21: the UNO interface primes the oracles at x0 ---------------------
## Upstream's UNO interface runs no forward pass before uno_solver.optimize()
## (uno_nlpif.py:286), and its gradient oracle reads the last forward pass
## (nlp_solver.py:197-199). Uno's "ipopt" preset (CVXPY's uno_ipm) asks for the
## gradient at x0 before the objective, so upstream stops at the initial iterate
## with an evaluation error on this problem (cvxpy 1.9.3, unopy 0.4.17, Uno
## 2.9.3). CVXR primes the oracles at x0, as upstream's IPOPT and COPT interfaces
## do (ipopt_nlpif.py:207-211, copt_nlpif.py:259-266).

## @cvxpy NONE
test_that("D_PORT.21: UNO's ipopt preset solves when Uno asks for the gradient first", {
  skip_if_not_installed("sparsediff")
  skip_if_not_installed("Uno")
  K <- 5
  p <- Variable(K, nonneg = TRUE)
  prob <- Problem(Minimize(sum(p * log(p))),
                  list(sum(p) == 1, sum((1:K) * p) == 2))
  val <- psolve(prob, nlp = TRUE, solver = "UNO", preset = "ipopt")
  expect_equal(status(prob), "optimal")
  ## the maximum-entropy distribution on 1:5 with mean 2 (CVXPY, oracles primed)
  expect_equal(val, -1.3440226833, tolerance = 1e-6)
  expect_equal(as.numeric(value(p)),
               c(0.45936, 0.26079, 0.14806, 0.08406, 0.04772), tolerance = 1e-4)
})

# -- D_PORT.22: Uno is quiet unless verbose, and prints no solution vectors ----
## Upstream's UNO interface sets only print_solution = False when not verbose
## (uno_nlpif.py:278-279), which is Uno's default, and never sets `logger`. So
## Uno prints its options, iteration log and summary whatever `verbose` says,
## and never the vectors (cvxpy 1.9.3, unopy 0.4.17, Uno 2.9.3). The R Uno
## package sets print_solution = verbose. CVXR sets logger = "SILENT" when not
## verbose, and print_solution = FALSE; an option the user passes wins.

.d_port22_problem <- function() {
  x <- Variable()
  value(x) <- 1
  Problem(Minimize(sinh(x)), list(x >= 0.5))
}

## @cvxpy NONE
test_that("D_PORT.22: a UNO solve prints nothing unless verbose", {
  skip_if_not_installed("sparsediff")
  skip_if_not_installed("Uno")
  prob <- .d_port22_problem()
  output <- capture.output(val <- psolve(prob, nlp = TRUE, solver = "UNO"))
  expect_identical(output, character(0))
  expect_equal(val, sinh(0.5), tolerance = 1e-6)
})

## @cvxpy NONE
test_that("D_PORT.22: verbose = TRUE prints Uno's log, without the solution vectors", {
  skip_if_not_installed("sparsediff")
  skip_if_not_installed("Uno")
  prob <- .d_port22_problem()
  output <- capture.output(
    suppressMessages(psolve(prob, nlp = TRUE, solver = "UNO", verbose = TRUE)))
  expect_true(any(grepl("Optimization status", output, fixed = TRUE)))
  expect_false(any(grepl("Primal solution", output, fixed = TRUE)))
})

## @cvxpy NONE
test_that("D_PORT.22: the user's logger and print_solution win", {
  skip_if_not_installed("sparsediff")
  skip_if_not_installed("Uno")
  prob <- .d_port22_problem()
  output <- capture.output(
    psolve(prob, nlp = TRUE, solver = "UNO", logger = "INFO",
           print_solution = TRUE))
  expect_true(any(grepl("Optimization status", output, fixed = TRUE)))
  expect_true(any(grepl("Primal solution", output, fixed = TRUE)))
})

# -- D_PORT.23: a HiGHS run refused for its thread count is run again -----------
## HiGHS creates its thread pool at the first run in a process, with that run's
## `threads`, and a later run asking for another count returns kError. Upstream
## creates the solver and runs it once (highs_conif.py:307-340,
## highs_qpif.py:206-239) and sets no `threads`; CVXR passes
## highs::highs_control()'s `threads = 1`, so after such a run it resets the
## pool and runs the solver again. Temporary: the row goes when the R highs
## package does this itself (ADR D_PORT.23, "Revisit").
##
## COMMENTED OUT on all platforms (user decision, 2026-12-04). On Windows,
## resetting a HiGHS thread pool that has more than one thread kills R
## (0xC0000005), and each of these four tests does that: the first, second and
## fourth when `threads` goes from 2 back to 1, the third once UNO's HiGHS has
## made a pool of half the cores. Measured on GitHub's Windows runner with
## highs 1.15.1-2, where R dies inside hi_reset_global_scheduler(TRUE), and with
## highs 1.16.1-1, whose own automatic reset dies the same way; macOS and Linux
## pass. A pool of one thread resets safely, so CVXR gets there only after a
## solve has left the pool with more than one thread: one with `threads` above
## 1, or UNO starting the pool. Uncomment these tests, as they are, when a
## highs release resets a multi-thread pool safely on Windows (ADR D_PORT.23,
## "Windows"). Until then D_PORT.23 has no running guard.

# .d_port23_lp <- function(...) {
#   x <- Variable(2)
#   psolve(Problem(Minimize(sum(x)), list(x >= 1)), solver = "HIGHS", ...)
# }
# .d_port23_qp <- function(...) {
#   x <- Variable(2)
#   psolve(Problem(Minimize(sum_squares(x)), list(x >= 1)), solver = "HIGHS", ...)
# }
#
# ## @cvxpy NONE
# test_that("D_PORT.23: HIGHS solves after `threads` changes, conic interface", {
#   require_solver("HIGHS")
#   expect_equal(.d_port23_lp(), 2, tolerance = 1e-6)
#   expect_equal(.d_port23_lp(threads = 2L), 2, tolerance = 1e-6)
#   expect_equal(.d_port23_lp(), 2, tolerance = 1e-6)
# })
#
# ## @cvxpy NONE
# test_that("D_PORT.23: HIGHS solves after `threads` changes, QP interface", {
#   require_solver("HIGHS")
#   expect_equal(.d_port23_qp(), 2, tolerance = 1e-6)
#   expect_equal(.d_port23_qp(threads = 2L), 2, tolerance = 1e-6)
#   expect_equal(.d_port23_qp(), 2, tolerance = 1e-6)
# })
#
# ## @cvxpy NONE
# test_that("D_PORT.23: HIGHS solves after UNO has started HiGHS's thread pool", {
#   require_solver("HIGHS")
#   skip_if_not_installed("sparsediff")
#   skip_if_not_installed("Uno")
#   ## Start from no pool, so that UNO's HiGHS creates it, with HiGHS's default
#   ## thread count (half the cores) instead of CVXR's 1.
#   highs::hi_reset_global_scheduler(TRUE)
#   x <- Variable(2)
#   prob <- Problem(Minimize(sum(exp(x))), list(x >= 1))
#   psolve(prob, solver = "UNO", nlp = TRUE, preset = "filtersqp")
#   expect_equal(status(prob), "optimal")
#   expect_equal(.d_port23_lp(), 2, tolerance = 1e-6)
# })
#
# ## @cvxpy NONE
# test_that("D_PORT.23: a verbose solve that is run again prints the second run's log only", {
#   require_solver("HIGHS")
#   expect_equal(.d_port23_lp(), 2, tolerance = 1e-6)
#   ## `threads = 2` after a solve at 1: the first run is refused, and its log
#   ## (HiGHS's "ERROR: Option 'threads' is set to 2 but ...") is not shown.
#   output <- capture.output(
#     suppressMessages(val <- .d_port23_lp(threads = 2L, verbose = TRUE)))
#   expect_equal(val, 2, tolerance = 1e-6)
#   expect_true(any(grepl("Model status", output, fixed = TRUE)))
#   expect_false(any(grepl("ERROR", output, fixed = TRUE)))
#   expect_equal(.d_port23_lp(), 2, tolerance = 1e-6)
# })
