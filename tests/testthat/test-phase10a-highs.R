## Phase 10a: HiGHS Solver Tests
## Tests for HiGHS solver interface: LP, QP, equality/inequality,
## infeasible/unbounded, dual values, solver options, cross-solver parity,
## error handling for unsupported cones, solver stats.

skip_if_not_installed("highs")

# ── LP Tests ─────────────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS solves simple LP", {
  x <- Variable(2)
  prob <- Problem(Minimize(x[1] + 2 * x[2]),
                  list(x >= 0, x[1] + x[2] >= 1))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 1.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x[1])), 1.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x[2])), 0.0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS solves LP with equality constraints", {
  z <- Variable(3)
  prob <- Problem(Minimize(z[1] + z[2] + z[3]),
                  list(z[1] + z[2] == 1, z[2] + z[3] == 2, z >= 0))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## x = (0, 1, 1) is optimal: x1+x2=1, x2+x3=2, sum=2
  expect_equal(result, 2.0, tolerance = 1e-5)
  xval <- as.numeric(value(z))
  expect_equal(xval[2], 1.0, tolerance = 1e-5)
  expect_equal(xval[3], 1.0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS solves LP maximize", {
  b <- Variable(2)
  prob <- Problem(Maximize(b[1] + b[2]),
                  list(b <= 1, b >= 0))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 2.0, tolerance = 1e-5)
  bval <- as.numeric(value(b))
  expect_equal(bval, c(1, 1), tolerance = 1e-5)
})

## @cvxpy test_param_quad_prog.py::TestParamQuadProg::test_var_bounds
test_that("HiGHS conic path receives dense variable bounds directly", {
  upper <- matrix(0:5, nrow = 3, ncol = 2)
  x <- Variable(c(3, 2), bounds = list(-10, upper))
  prob <- Problem(Minimize(sum_entries(x)), list())
  data <- problem_data(prob, HIGHS_SOLVER)$data

  expect_equal(data[[LOWER_BOUNDS]], rep(-10, 6))
  expect_equal(data[[UPPER_BOUNDS]], as.numeric(upper))
  expect_equal(data[[SD_DIMS]]@nonneg, 0L)

  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, -60, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), rep(-10, 6), tolerance = 1e-5)
})

## @cvxpy test_param_cone_prog.py::TestParamConeProg::test_var_bounds
test_that("HiGHS conic path receives parametric variable bounds directly", {
  lo <- Parameter(value = -2)
  hi <- Parameter(value = 4)
  x <- Variable(3, bounds = list(lo, hi))
  prob <- Problem(Minimize(sum_entries(x)), list())
  data <- problem_data(prob, HIGHS_SOLVER)$data

  expect_equal(data[[LOWER_BOUNDS]], rep(-2, 3))
  expect_equal(data[[UPPER_BOUNDS]], rep(4, 3))
  expect_equal(data[[SD_DIMS]]@nonneg, 0L)
})

## @cvxpy NONE
test_that("HiGHS solves LP with mixed constraints", {
  x <- Variable(3)
  prob <- Problem(Minimize(x[1] - x[2] + 2 * x[3]),
                  list(x >= 0, x[1] + x[2] + x[3] <= 10,
                       x[1] + 2 * x[2] == 6))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## Optimal: x1=0, x2=3, x3=0, value=-3
  expect_equal(result, -3.0, tolerance = 1e-5)
})

# ── QP Tests ─────────────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS solves simple QP", {
  y <- Variable(2)
  P <- matrix(c(2, 0, 0, 1), 2, 2)
  prob <- Problem(Minimize(quad_form(y, P) + sum_entries(y)),
                  list(y >= 0))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## Unconstrained minimum at y = -P^{-1}*1/2 = (-0.25, -0.5), but y >= 0
  ## so optimal is y = (0, 0), value = 0
  expect_equal(result, 0.0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS solves QP with equality constraint", {
  a <- Variable(2)
  prob <- Problem(Minimize(sum_squares(a)),
                  list(a[1] + a[2] == 1))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## Minimum of ||a||^2 s.t. a1 + a2 = 1 is a = (0.5, 0.5), value = 0.5
  expect_equal(result, 0.5, tolerance = 1e-5)
  aval <- as.numeric(value(a))
  expect_equal(aval, c(0.5, 0.5), tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS solves QP with inequality constraints", {
  x <- Variable(2)
  P <- matrix(c(2, 0, 0, 1), 2, 2)
  prob <- Problem(Minimize(quad_form(x, P) + 3 * x[1] + 2 * x[2]),
                  list(x >= 0, x[1] + x[2] >= 1))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## CVXPY reference: value = 35/12 ≈ 2.916667
  expect_equal(result, 35 / 12, tolerance = 1e-4)
})

## @cvxpy NONE
test_that("HiGHS solves sum_squares QP", {
  x <- Variable(3)
  target <- c(1, 2, 3)
  prob <- Problem(Minimize(sum_squares(x - target)),
                  list(x >= 0, sum_entries(x) <= 5))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## x = target - lambda*1 where lambda = 1/3, value = 1/3
  expect_equal(result, 1.0 / 3.0, tolerance = 1e-4)
})

## @cvxpy test_param_quad_prog.py::TestParamQuadProg::test_highs_var_bounds
test_that("HiGHS QP path receives dense variable bounds directly", {
  x1 <- Variable(bounds = list(-1, 1))
  x2 <- Variable(bounds = list(-0.5, 1))
  x3 <- Variable()
  objective <- (x1^2 + x2^2) / 2 + x1 + x2 + x3
  constraints <- list(-3 <= x1 + x2, x1 + x2 <= 3,
                      -4 <= x1 - x2, x1 - x2 <= 4, x3 >= -2)
  prob <- Problem(Minimize(objective), constraints)
  data <- problem_data(prob, HIGHS_SOLVER)$data

  expect_equal(data[[LOWER_BOUNDS]], c(-1, -0.5, -Inf))
  expect_equal(data[[UPPER_BOUNDS]], c(1, 1, Inf))

  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(as.numeric(value(x1)), -1, tolerance = 1e-5)
  expect_equal(as.numeric(value(x2)), -0.5, tolerance = 1e-5)
  expect_equal(as.numeric(value(x3)), -2, tolerance = 1e-5)
})

## @cvxpy test_param_quad_prog.py::TestParamQuadProg::test_var_bounds
test_that("HiGHS QP path receives parametric variable bounds directly", {
  lo <- Parameter(value = -1)
  hi <- Parameter(value = 2)
  x <- Variable(bounds = list(lo, hi))
  prob <- Problem(Minimize(sum_squares(x) + x), list())
  data <- problem_data(prob, HIGHS_SOLVER)$data

  expect_equal(data[[LOWER_BOUNDS]], -1)
  expect_equal(data[[UPPER_BOUNDS]], 2)
  expect_equal(psolve(prob, solver = HIGHS_SOLVER), -0.25, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), -0.5, tolerance = 1e-5)
})

# ── Infeasible / Unbounded ───────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS detects infeasible problem", {
  w <- Variable(2)
  prob <- Problem(Minimize(w[1] + w[2]),
                  list(w >= 1, w <= -1))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_true(status(prob) %in%
    c("infeasible", "infeasible_inaccurate", "infeasible_or_unbounded"))
})

## @cvxpy NONE
test_that("HiGHS detects unbounded problem", {
  v <- Variable(2)
  prob <- Problem(Minimize(-v[1] - v[2]),
                  list(v >= 0))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_true(status(prob) %in%
    c("unbounded", "unbounded_inaccurate", "infeasible_or_unbounded"))
})

# ── Dual Values ──────────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS returns correct dual values for equality constraints", {
  x <- Variable(2)
  con_eq <- x[1] + x[2] == 1
  con_nn <- x >= 0
  prob <- Problem(Minimize(2 * x[1] + 3 * x[2]), list(con_eq, con_nn))
  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## Optimal: x = (1, 0), value = 2. Eq dual = -2.0
  dv <- dual_value(con_eq)
  expect_equal(as.numeric(dv), -2.0, tolerance = 0.05)
})

## @cvxpy NONE
test_that("HiGHS returns dual values for inequality constraints", {
  x <- Variable(2)
  con_nn <- x >= 0
  con_ub <- x[1] + x[2] <= 1
  prob <- Problem(Minimize(-x[1] - x[2]), list(con_nn, con_ub))
  val <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(val, -1.0, tolerance = 1e-5)
  dv_ub <- dual_value(con_ub)
  expect_true(!is.null(dv_ub))
  expect_true(abs(as.numeric(dv_ub)) > 0.1)
})

## @cvxpy NONE
test_that("HiGHS dual values match OSQP on LP", {
  skip_if_not_installed("osqp")
  x <- Variable(2)
  con_eq <- x[1] + x[2] == 2
  con_nn <- x >= 0
  prob <- Problem(Minimize(x[1] + 3 * x[2]), list(con_eq, con_nn))

  psolve(prob, solver = OSQP_SOLVER, verbose = FALSE)
  dv_osqp <- as.numeric(dual_value(con_eq))

  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  dv_highs <- as.numeric(dual_value(con_eq))

  expect_equal(dv_highs, dv_osqp, tolerance = 0.05)
})

## @cvxpy NONE
test_that("HiGHS dual values match OSQP on QP", {
  skip_if_not_installed("osqp")
  x <- Variable(2)
  con_eq <- x[1] + x[2] == 1
  prob <- Problem(Minimize(sum_squares(x)), list(con_eq))

  psolve(prob, solver = OSQP_SOLVER, verbose = FALSE)
  dv_osqp <- as.numeric(dual_value(con_eq))

  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  dv_highs <- as.numeric(dual_value(con_eq))

  expect_equal(dv_highs, dv_osqp, tolerance = 0.05)
})

# ── Cross-Solver Parity ─────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS matches Clarabel on LP", {
  skip_if_not_installed("clarabel")
  x <- Variable(3)
  prob <- Problem(Minimize(x[1] + 2 * x[2] + 3 * x[3]),
                  list(x >= 0, x[1] + x[2] + x[3] >= 2,
                       x[1] - x[2] >= 0))
  val_highs <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  val_clar <- psolve(prob, solver = CLARABEL_SOLVER, verbose = FALSE)
  expect_equal(val_highs, val_clar, tolerance = 1e-4)
})

## @cvxpy NONE
test_that("HiGHS matches Clarabel on QP", {
  skip_if_not_installed("clarabel")
  x <- Variable(2)
  P <- matrix(c(4, 1, 1, 2), 2, 2)
  prob <- Problem(Minimize(quad_form(x, P) + x[1] + x[2]),
                  list(x >= 0, x[1] + x[2] <= 1))
  val_highs <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  val_clar <- psolve(prob, solver = CLARABEL_SOLVER, verbose = FALSE)
  expect_equal(val_highs, val_clar, tolerance = 1e-4)
})

## @cvxpy NONE
test_that("HiGHS matches OSQP on LP", {
  skip_if_not_installed("osqp")
  x <- Variable(3)
  prob <- Problem(Minimize(x[1] + 2 * x[2] + 3 * x[3]),
                  list(x >= 0, x[1] + x[2] + x[3] >= 2,
                       x[1] - x[2] >= 0))
  val_highs <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  val_osqp <- psolve(prob, solver = OSQP_SOLVER, verbose = FALSE)
  expect_equal(val_highs, val_osqp, tolerance = 1e-3)
})

## @cvxpy NONE
test_that("HiGHS matches OSQP on QP", {
  skip_if_not_installed("osqp")
  x <- Variable(2)
  prob <- Problem(Minimize(sum_squares(x) + x[1] - 2 * x[2]),
                  list(x >= -1, x <= 1))
  val_highs <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  val_osqp <- psolve(prob, solver = OSQP_SOLVER, verbose = FALSE)
  expect_equal(val_highs, val_osqp, tolerance = 1e-3)
})

# ── Error Handling ───────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS rejects SOCP problems", {
  x <- Variable(2)
  prob <- Problem(Minimize(cvxr_norm(x)),
                  list(x >= 0, sum_entries(x) >= 1))
  expect_error(psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE),
               "SOC")
})

## @cvxpy NONE
test_that("HiGHS rejects SDP problems", {
  X <- Variable(c(2, 2), symmetric = TRUE)
  prob <- Problem(Minimize(matrix_trace(X)),
                  list(PSD(X), matrix_trace(X) >= 1))
  expect_error(psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE),
               "PSD")
})

## @cvxpy NONE
test_that("HiGHS rejects ExpCone problems", {
  x <- Variable()
  y <- Variable()
  prob <- Problem(Minimize(x),
                  list(ExpCone(x, Constant(1), y), y <= 1, x >= 0))
  expect_error(psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE),
               "ExpCone")
})

# ── Edge Cases ───────────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS handles unconstrained QP", {
  x <- Variable(2)
  prob <- Problem(Minimize(sum_squares(x - c(3, 4))))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 0.0, tolerance = 1e-5)
  xval <- as.numeric(value(x))
  expect_equal(xval, c(3, 4), tolerance = 1e-4)
})

## @cvxpy NONE
test_that("HiGHS handles single variable", {
  x <- Variable(1)
  prob <- Problem(Minimize(square(x - 5)),
                  list(x >= 0, x <= 3))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 4.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), 3.0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS handles large sparse LP", {
  n <- 100
  x <- Variable(n)
  target <- seq_len(n) / n
  prob <- Problem(Minimize(sum_entries(x)),
                  list(x >= target, sum_entries(x) <= 200))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  xval <- as.numeric(value(x))
  ## Optimal: x_i = target_i = i/n (all lower bounds active, sum=50.5 < 200)
  expect_equal(xval, target, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS handles equality-only problem", {
  x <- Variable(2)
  prob <- Problem(Minimize(sum_squares(x)),
                  list(x[1] == 3, x[2] == 4))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 25.0, tolerance = 1e-5)
  xval <- as.numeric(value(x))
  expect_equal(xval, c(3, 4), tolerance = 1e-4)
})

## @cvxpy NONE
test_that("HiGHS handles inequality-only problem", {
  x <- Variable(2)
  prob <- Problem(Minimize(x[1] + x[2]),
                  list(x >= 3))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 6.0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("HiGHS solver_stats populated", {
  x <- Variable(2)
  prob <- Problem(Minimize(sum_squares(x - c(1, 2))),
                  list(x >= 0))
  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  stats <- solver_stats(prob)
  expect_true(!is.null(stats))
  expect_equal(stats@solver_name, "HIGHS")
  ## highs_qpif.py:76-79: SOLVE_TIME = run_time, EXTRA_STATS = info;
  ## :108-114 NUM_ITERS summed in the solution branch. Claims-audit row C0863,
  ## ported 1.9.2.9137 (this QP goes through HiGHS_QP_Solver).
  expect_true(is.numeric(stats@solve_time))
  expect_gte(stats@solve_time, 0)
  expect_true(is.list(stats@extra_stats))
  expect_true("objective_function_value" %in% names(stats@extra_stats))
  expect_true(is.numeric(stats@num_iters))
})

## @cvxpy NONE
test_that("HiGHS conic-path solver_stats populated (integer LP)", {
  ## highs_conif.py:164-167 and :194-200, same fields as the QP path. Claims-
  ## audit row C0863, ported 1.9.2.9137 (an integer LP goes through
  ## HiGHS_Conic_Solver).
  xi <- Variable(2L, integer = TRUE)
  prob <- Problem(Minimize(sum_entries(xi)), list(xi >= 1.5))
  val <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(val, 4, tolerance = 1e-6)
  stats <- solver_stats(prob)
  expect_equal(stats@solver_name, "HIGHS")
  expect_true(is.numeric(stats@solve_time))
  expect_gte(stats@solve_time, 0)
  expect_true(is.list(stats@extra_stats))
  expect_true("mip_node_count" %in% names(stats@extra_stats))
  expect_true(is.numeric(stats@num_iters))
})

# ── Solver constant exported ────────────────────────────────────────────────

## @cvxpy NONE
test_that("HIGHS_SOLVER constant is exported and correct", {
  expect_equal(HIGHS_SOLVER, "HIGHS")
  expect_true(exists("HIGHS_SOLVER"))
})

# ── Warm start ───────────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS warm start does not crash", {
  ## warm_start = TRUE drives the persistent-solver path (hi_solver_set_solution),
  ## available in R highs >= 1.14.
  skip_if_not_installed("highs", minimum_version = "1.14")
  x <- Variable(2)
  prob <- Problem(Minimize(sum_squares(x - c(1, 2))),
                  list(x >= 0))
  ## First solve
  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  ## Second solve (warm_start=TRUE)
  psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE, warm_start = TRUE)
  expect_equal(status(prob), "optimal")
  expect_equal(as.numeric(value(x)), c(1, 2), tolerance = 1e-5)
})

# ── Nonneg attribute ────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("HiGHS handles nonneg attribute", {
  x <- Variable(2, nonneg = TRUE)
  prob <- Problem(Minimize(x[1] + 2 * x[2]),
                  list(x[1] + x[2] >= 1))
  result <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE)
  expect_equal(status(prob), "optimal")
  expect_equal(result, 1.0, tolerance = 1e-5)
})

# ── Status map ───────────────────────────────────────────────────────────────

## @cvxpy highs_conif.py::HIGHS::STATUS_MAP highs_qpif.py::HIGHS::STATUS_MAP
test_that("HiGHS solution limit maps to user_limit, as kSolutionLimit upstream", {
  ## R highs returns HighsModelStatus as an integer: 16 is kSolutionLimit
  ## ("Solution limit reached", hit by mip_max_improving_sols), 15 is kUnknown.
  ## CVXPY 1.9.3 highs_conif.py:118-131 maps kSolutionLimit to USER_LIMIT and
  ## returns the incumbent; kUnknown is not in the map. Until 1.9.2.9145 CVXR
  ## had the two codes swapped, so a solution-limit stop aborted with
  ## "Solver HIGHS failed" (claims-audit row C0776).
  skip_if_not_installed("highs", minimum_version = "1.14")
  expect_identical(HIGHS_STATUS_MAP[["16"]], USER_LIMIT)
  expect_null(HIGHS_STATUS_MAP[["15"]])

  set.seed(1)
  n <- 60L
  w <- runif(n, 1, 10)
  v <- runif(n, 1, 10)
  cap <- sum(w) / 3
  x <- Variable(n, boolean = TRUE)
  prob <- Problem(Maximize(sum(v * x)), list(sum(w * x) <= cap))
  ## USER_LIMIT is in INACCURATE on both sides (settings.py:66-67), so the
  ## "Solution may be inaccurate" warning is expected, as problem.py:1444-1449.
  expect_warning(
    val <- psolve(prob, solver = HIGHS_SOLVER, verbose = FALSE,
                  mip_max_improving_sols = 1L),
    "inaccurate")
  expect_equal(status(prob), "user_limit")
  expect_true(is.finite(val))
  xv <- as.numeric(value(x))
  expect_equal(xv, round(xv), tolerance = 1e-6)
  expect_lte(sum(w * xv), cap + 1e-5)
  expect_equal(sum(v * xv), val, tolerance = 1e-6)
})

## -- HiGHS's own log under verbose --------------------------------------------
## Upstream sets log_to_console = verbose (highs_conif.py:312, highs_qpif.py:211)
## and HiGHS prints its log. highs::hi_solver_run() captures the log and prints
## it only when its own `verbose` is TRUE, so CVXR passes `verbose` on; until
## 1.9.4 it did not, and a verbose solve printed no HiGHS log.

## @cvxpy NONE
test_that("HiGHS prints its log when verbose and nothing otherwise, conic interface", {
  require_solver("HIGHS")
  mk <- function() {
    x <- Variable(2)
    Problem(Minimize(sum(x)), list(x >= 1))
  }
  out <- capture.output(
    suppressMessages(val <- psolve(mk(), solver = HIGHS_SOLVER, verbose = TRUE)))
  expect_true(any(grepl("Model status", out, fixed = TRUE)))
  expect_equal(val, 2, tolerance = 1e-6)
  out <- capture.output(val <- psolve(mk(), solver = HIGHS_SOLVER))
  expect_identical(out, character(0))
})

## @cvxpy NONE
test_that("HiGHS prints its log when verbose and nothing otherwise, QP interface", {
  require_solver("HIGHS")
  mk <- function() {
    x <- Variable(2)
    Problem(Minimize(sum_squares(x)), list(x >= 1))
  }
  out <- capture.output(
    suppressMessages(val <- psolve(mk(), solver = HIGHS_SOLVER, verbose = TRUE)))
  expect_true(any(grepl("Model status", out, fixed = TRUE)))
  expect_equal(val, 2, tolerance = 1e-6)
  out <- capture.output(val <- psolve(mk(), solver = HIGHS_SOLVER))
  expect_identical(out, character(0))
})
