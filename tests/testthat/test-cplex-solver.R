## Tests for CPLEX solver (QP/conic paths via Rcplex)

# ── Constant / infrastructure tests (no solver needed) ──────────────

## @cvxpy NONE
test_that("CPLEX_SOLVER constant is exported", {
  expect_equal(CPLEX_SOLVER, "CPLEX")
})

## @cvxpy NONE
test_that("CPLEX appears in installed_solvers() when Rcplex available", {
  skip_if_not_installed("Rcplex")
  expect_true("CPLEX" %in% installed_solvers())
})

# ── LP tests ────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("CPLEX solves basic LP", {
  skip_if_not_installed("Rcplex")
  ## min x1 + 2*x2  s.t. x1 + x2 >= 3, x >= 0
  x <- Variable(2)
  prob <- Problem(Minimize(x[1] + 2 * x[2]),
                  list(x[1] + x[2] >= 3, x >= 0))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 3.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(3, 0), tolerance = 1e-5)
})

## @cvxpy NONE
test_that("CPLEX solves LP with equality constraint", {
  skip_if_not_installed("Rcplex")
  ## min x1 + 2*x2  s.t. x1 + x2 == 4, x1 <= 3, x >= 0
  x <- Variable(2)
  prob <- Problem(Minimize(x[1] + 2 * x[2]),
                  list(x[1] + x[2] == 4, x[1] <= 3, x >= 0))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 5.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(3, 1), tolerance = 1e-5)
})

## @cvxpy NONE
test_that("CPLEX solves Maximize LP", {
  skip_if_not_installed("Rcplex")
  ## max x1 + 2*x2  s.t. x1 + x2 <= 3, x1 <= 2, x2 <= 2, x >= 0
  x <- Variable(2)
  prob <- Problem(Maximize(x[1] + 2 * x[2]),
                  list(x[1] + x[2] <= 3, x[1] <= 2, x[2] <= 2, x >= 0))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 5.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(1, 2), tolerance = 1e-5)
})

## @cvxpy test_conic_solvers.py::TestCPLEX::test_cplex_lp_bound_attr
test_that("CPLEX LP path receives native variable bounds", {
  skip_if_not_installed("Rcplex")
  x <- Variable(2, bounds = list(c(1, 2), c(3, 4)))
  prob <- Problem(Minimize(sum_entries(x)), list())

  data <- problem_data(prob, solver = CPLEX_SOLVER)$data
  expect_equal(data[[LOWER_BOUNDS]], c(1, 2))
  expect_equal(data[[UPPER_BOUNDS]], c(3, 4))
  expect_equal(data[[SD_DIMS]]@nonneg, 0L)

  val <- psolve(prob, solver = CPLEX_SOLVER)
  expect_equal(val, 3, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(1, 2), tolerance = 1e-4)
})

# ── QP tests ────────────────────────────────────────────────────────

## @cvxpy NONE
test_that("CPLEX solves basic QP", {
  skip_if_not_installed("Rcplex")
  ## min quad_form(y, 2*I) + sum(y)  s.t. y1 + y2 == 1, y >= 0
  ## quad_form(y, 2I) = y'(2I)y = 2*(y1^2 + y2^2). At y=(0.5,0.5): 1+1 = 2.
  y <- Variable(2)
  prob <- Problem(Minimize(quad_form(y, 2 * diag(2)) + sum(y)),
                  list(sum(y) == 1, y >= 0))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 2.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(y)), c(0.5, 0.5), tolerance = 1e-5)
})

## @cvxpy test_param_quad_prog.py::TestParamQuadProg::test_var_bounds
test_that("CPLEX QP receives native variable bounds", {
  skip_if_not_installed("Rcplex")
  x <- Variable(2, bounds = list(c(-1, 2), c(3, 4)))
  prob <- Problem(Minimize(sum_squares(x) + x[1] - 6 * x[2]))

  data <- problem_data(prob, solver = CPLEX_SOLVER)$data
  expect_equal(data[[LOWER_BOUNDS]], c(-1, 2))
  expect_equal(data[[UPPER_BOUNDS]], c(3, 4))
  expect_equal(data[[SD_DIMS]]@nonneg, 0L)

  val <- psolve(prob, solver = CPLEX_SOLVER)
  expect_equal(val, -9.25, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(-0.5, 3), tolerance = 1e-4)
})

## @cvxpy test_param_quad_prog.py::TestParamQuadProg::test_var_bounds
test_that("CPLEX QP updates parametric native bounds", {
  skip_if_not_installed("Rcplex")
  lo <- Parameter(value = -1)
  hi <- Parameter(value = 2)
  x <- Variable(bounds = list(lo, hi))
  prob <- Problem(Minimize(square(x) + x))

  data <- problem_data(prob, solver = CPLEX_SOLVER)$data
  expect_equal(data[[LOWER_BOUNDS]], -1)
  expect_equal(data[[UPPER_BOUNDS]], 2)

  val <- psolve(prob, solver = CPLEX_SOLVER)
  expect_equal(val, -0.25, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), -0.5, tolerance = 1e-4)

  value(lo) <- 0
  val2 <- psolve(prob, solver = CPLEX_SOLVER)
  expect_equal(val2, 0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), 0, tolerance = 1e-4)
})

# ── MIP tests ───────────────────────────────────────────────────────

## @cvxpy NONE
test_that("CPLEX solves boolean MIP", {
  skip_if_not_installed("Rcplex")
  ## max 3*b1 + 2*b2 + b3  s.t. b1 + b2 + b3 <= 2
  b <- Variable(3, boolean = TRUE)
  prob <- Problem(Maximize(3 * b[1] + 2 * b[2] + b[3]),
                  list(b[1] + b[2] + b[3] <= 2))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 5.0, tolerance = 1e-5)
  bval <- as.numeric(value(b))
  expect_equal(bval[1], 1, tolerance = 1e-5)
  expect_equal(bval[2], 1, tolerance = 1e-5)
  expect_equal(bval[3], 0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("CPLEX solves integer MIP", {
  skip_if_not_installed("Rcplex")
  ## min w1 + 2*w2 + 3*w3  s.t. w1 + w2 + w3 >= 5, w >= 0
  w <- Variable(3, integer = TRUE)
  prob <- Problem(Minimize(w[1] + 2 * w[2] + 3 * w[3]),
                  list(w[1] + w[2] + w[3] >= 5, w >= 0))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 5.0, tolerance = 1e-5)
  wval <- as.numeric(value(w))
  expect_equal(wval[1], 5, tolerance = 1e-5)
  expect_equal(wval[2], 0, tolerance = 1e-5)
  expect_equal(wval[3], 0, tolerance = 1e-5)
})

## @cvxpy NONE
test_that("CPLEX solves MIQP", {
  skip_if_not_installed("Rcplex")
  ## min quad_form(z, I) + sum(z)  s.t. sum(z) >= 3, z integer, z >= 0
  z <- Variable(2, integer = TRUE)
  prob <- Problem(Minimize(quad_form(z, diag(2)) + sum(z)),
                  list(sum(z) >= 3, z >= 0))
  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  ## z=(1,2) or z=(2,1): obj = 1+4+3 = 8 or 4+1+3 = 8
  expect_equal(val, 8.0, tolerance = 1e-5)
})

# ── SOCP / MI-SOCP tests ────────────────────────────────────────────

## @cvxpy reductions/solvers/conic_solvers/cplex_conif.py::CPLEX.add_model_soc_constr
test_that("CPLEX solves SOCP through Rcplex QCP constraints", {
  skip_if_not_installed("Rcplex")
  x <- Variable(2)
  t <- Variable()
  prob <- Problem(Minimize(t), list(SOC(t, x), x == c(3, 4)))

  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 5.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(t)), 5.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(3, 4), tolerance = 1e-5)
})

## @cvxpy test_conic_solvers.py::TestCPLEX::test_cplex_mi_socp_1
test_that("CPLEX solves MI-SOCP through Rcplex QCP constraints", {
  skip_if_not_installed("Rcplex")
  b <- Variable(2, boolean = TRUE)
  t <- Variable()
  prob <- Problem(Minimize(t),
                  list(SOC(t, b), sum(b) >= 1))

  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 1.0, tolerance = 1e-5)
  expect_equal(sum(as.numeric(value(b))), 1.0, tolerance = 1e-5)
})

## CVXPY SOURCE: cplex_conif.py:255-283 (invert: y = -get_dual_values() over
## EQ_CONSTR + NEQ_CONSTR, SOC rows last) and :440-522 (each SOC row is the
## linear row A_i x + s_i = b_i). Expected values measured against CVXPY 1.9.3
## + cplex 2026-10-15: soc [1], [-0.39384, -0.91918]; lin -0.91918;
## bnd 0.52534 (CLARABEL: [1], [-0.39392, -0.91915]; -0.91915; 0.52523).
## Before 9301 CVXR returned no duals at all when any SOC was present.
## @cvxpy reductions/solvers/conic_solvers/cplex_conif.py::CPLEX.invert
test_that("CPLEX conic path recovers SOC and linear duals", {
  skip_if_not_installed("Rcplex")
  x <- Variable(2)
  t <- Variable()
  soc <- SOC(t, x)
  lin <- x[1] + x[2] == 1
  bnd <- x[1] <= 0.3
  prob <- Problem(Minimize(t), list(soc, lin, bnd))

  val <- psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(val, 0.76157731, tolerance = 1e-5)
  dv <- dual_value(soc)
  expect_equal(as.numeric(dv[[1]]), 1.0, tolerance = 1e-3)
  expect_equal(as.numeric(dv[[2]]), c(-0.39383792, -0.91917989), tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(lin)), -0.91917989, tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(bnd)), 0.52534199, tolerance = 1e-3)
})

# ── reoptimize, solve_time, option contract (decision 21, 9156) ─────
## CVXPY SOURCE: cplex_conif.py:42-62 (set_parameters), :376-396 and
## cplex_qpif.py:176-199 (reoptimize re-solve, timed), :46-47 /
## cplex_conif.py:260-261 (SOLVE_TIME). Measured against CVXPY 1.9.3 +
## cplex 2026-10-10: lp_3 is INFEASIBLE_OR_UNBOUNDED by default and
## `unbounded` / -inf with reoptimize=True; an unknown keyword raises
## ValueError. Before 9156 CVXR
## forwarded every option into the Rcplex control list, Rcplex warned
## "Unknown CPLEX parameter reoptimize. Ignoring it." and the ambiguous status
## stood; solver_stats() carried no solve_time.

## @cvxpy test_conic_solvers.py::TestCPLEX::test_cplex_lp_3
test_that("CPLEX lp_3: ambiguous by default, unbounded with reoptimize", {
  skip_if_not_installed("Rcplex")
  sth <- sth_lp_3()
  expect_warning(val <- psolve(sth$prob, solver = "CPLEX"),
                 "infeasible or unbounded")
  expect_equal(status(sth$prob), INFEASIBLE_OR_UNBOUNDED)
  expect_true(is.na(val))

  ## QP interface (CVXR routes an LP for a dual-interface solver there)
  sth <- sth_lp_3()
  expect_no_warning(val <- psolve(sth$prob, solver = "CPLEX", reoptimize = TRUE))
  expect_equal(status(sth$prob), UNBOUNDED)
  expect_equal(val, -Inf)

  ## conic interface, where CVXPY 1.9.3 runs this problem
  sth <- sth_lp_3()
  expect_no_warning(val <- psolve(sth$prob, solver = "CPLEX", reoptimize = TRUE,
                                  use_quad_obj = FALSE))
  expect_equal(status(sth$prob), UNBOUNDED)
  expect_equal(val, -Inf)
})

## @cvxpy test_conic_solvers.py::TestCPLEX::test_cplex_lp_4
test_that("CPLEX lp_4: infeasible with and without reoptimize", {
  skip_if_not_installed("Rcplex")
  sth <- sth_lp_4()
  val <- psolve(sth$prob, solver = "CPLEX")
  expect_equal(status(sth$prob), INFEASIBLE)
  expect_equal(val, Inf)

  sth <- sth_lp_4()
  expect_no_warning(val <- psolve(sth$prob, solver = "CPLEX", reoptimize = TRUE))
  expect_equal(status(sth$prob), INFEASIBLE)
  expect_equal(val, Inf)
})

## @cvxpy NONE -- cplex_qpif.py:46-47 and cplex_conif.py:260-261 set
## SOLVE_TIME; upstream has no test reading it back. NUM_ITERS
## (cplex_qpif.py:48-51) is not ported: Rcplex returns no iteration count.
test_that("CPLEX records solve_time on both interfaces; num_iters stays NULL", {
  skip_if_not_installed("Rcplex")
  check_stats <- function(prob) {
    st <- solver_stats(prob)
    expect_true(is.numeric(st@solve_time))
    expect_true(is.finite(st@solve_time) && st@solve_time >= 0)
    expect_null(st@num_iters)
  }
  x <- Variable(3)
  prob <- Problem(Minimize(sum_entries(x)), list(x >= 1))      # QP interface
  expect_equal(psolve(prob, solver = "CPLEX"), 3, tolerance = 1e-6)
  check_stats(prob)

  x <- Variable(3)
  prob <- Problem(Minimize(p_norm(x - 1, 2)), list(x >= 0))   # conic interface
  expect_equal(psolve(prob, solver = "CPLEX"), 0, tolerance = 1e-6)
  check_stats(prob)

  w <- Variable(3, integer = TRUE)
  prob <- Problem(Minimize(sum_entries(w)), list(w >= 0.5))   # MIP
  expect_equal(psolve(prob, solver = "CPLEX"), 3, tolerance = 1e-6)
  check_stats(prob)

  sth <- sth_lp_3()                                           # two timed runs
  psolve(sth$prob, solver = "CPLEX", reoptimize = TRUE)
  check_stats(sth$prob)
})

## @cvxpy test_conic_solvers.py::TestCPLEX::test_cplex_params
test_that("CPLEX options: cplex_params routed, unknown names abort", {
  skip_if_not_installed("Rcplex")
  lp <- function() {
    x <- Variable(3)
    Problem(Minimize(sum_entries(x)), list(x >= 1))
  }
  ## Rcplex's flat control names, either bare or inside cplex_params
  expect_equal(psolve(lp(), solver = "CPLEX", preind = 0L, itlim = 100L), 3,
               tolerance = 1e-6)
  expect_equal(psolve(lp(), solver = "CPLEX", cplex_params = list(preind = 0L)),
               3, tolerance = 1e-6)
  ## set_parameters raises on anything else (cplex_conif.py:51-54, :61-62)
  expect_error(psolve(lp(), solver = "CPLEX", foo = 1), "Invalid option")
  expect_error(psolve(lp(), solver = "CPLEX", cplex_params = list(no_such = 0)),
               "Invalid CPLEX parameter")
  ## model writing has no Rcplex entry point
  expect_error(psolve(lp(), solver = "CPLEX", cplex_filename = "m.lp"),
               "cplex_filename")
})

# ── Infeasible ──────────────────────────────────────────────────────

## @cvxpy NONE
test_that("CPLEX detects infeasible problem", {
  skip_if_not_installed("Rcplex")
  z <- Variable(1)
  prob <- Problem(Minimize(z), list(z >= 5, z <= 3))
  val <- psolve(prob, solver = "CPLEX")
  expect_true(status(prob) %in%
                c(INFEASIBLE, INFEASIBLE_OR_UNBOUNDED))
})

# ── Dual values ─────────────────────────────────────────────────────

## @cvxpy NONE
test_that("CPLEX returns correct LP duals", {
  skip_if_not_installed("Rcplex")
  ## min x1 + 2*x2  s.t. x1 + x2 == 4 (c1), x1 <= 3 (c2), x >= 0
  x <- Variable(2)
  c1 <- x[1] + x[2] == 4
  c2 <- x[1] <= 3
  prob <- Problem(Minimize(x[1] + 2 * x[2]),
                  list(c1, c2, x >= 0))
  psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  ## CVXPY verified: eq_dual = -2.0, ineq_dual = 1.0
  expect_equal(as.numeric(dual_value(c1)), -2.0, tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c2)), 1.0, tolerance = 1e-4)
})

## @cvxpy NONE
test_that("CPLEX returns correct QP duals", {
  skip_if_not_installed("Rcplex")
  ## min 0.5*quad_form(y, [[2,0],[0,1]]) + y1
  ##     s.t. y1 + y2 == 1 (c1), y1 >= 0.1 (c2), y >= 0
  y <- Variable(2)
  Q <- matrix(c(2, 0, 0, 1), 2, 2)
  c1 <- y[1] + y[2] == 1
  c2 <- y[1] >= 0.1
  prob <- Problem(Minimize(0.5 * quad_form(y, Q) + y[1]),
                  list(c1, c2, y >= 0))
  psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  expect_equal(as.numeric(value(y)), c(0.1, 0.9), tolerance = 1e-3)
  ## CVXPY verified: eq_dual = -0.9, ineq_dual = 0.3
  expect_equal(as.numeric(dual_value(c1)), -0.9, tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(c2)), 0.3, tolerance = 1e-3)
})

## @cvxpy NONE
test_that("CPLEX Maximize LP duals", {
  skip_if_not_installed("Rcplex")
  ## max x1 + 2*x2  s.t. x1+x2<=3 (c1), x1<=2 (c2), x2<=2 (c3), x>=0
  x <- Variable(2)
  c1 <- x[1] + x[2] <= 3
  c2 <- x[1] <= 2
  c3 <- x[2] <= 2
  prob <- Problem(Maximize(x[1] + 2 * x[2]),
                  list(c1, c2, c3, x >= 0))
  psolve(prob, solver = "CPLEX")
  expect_equal(status(prob), OPTIMAL)
  ## CVXPY verified: c1 dual=1.0, c2 dual=0.0, c3 dual=1.0
  expect_equal(as.numeric(dual_value(c1)), 1.0, tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c2)), 0.0, tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c3)), 1.0, tolerance = 1e-4)
})

# ── Cross-solver parity ─────────────────────────────────────────────

## @cvxpy NONE
test_that("CPLEX matches Clarabel on LP values and duals", {
  skip_if_not_installed("Rcplex")
  skip_if_not_installed("clarabel")
  ## min 3*x1 + x2  s.t. x1 + x2 == 5 (c1), x1 >= 1 (c2), x2 >= 1 (c3)
  x <- Variable(2)
  c1_cplex <- x[1] + x[2] == 5
  c2_cplex <- x[1] >= 1
  c3_cplex <- x[2] >= 1
  prob_cplex <- Problem(Minimize(3 * x[1] + x[2]),
                        list(c1_cplex, c2_cplex, c3_cplex))
  psolve(prob_cplex, solver = "CPLEX")

  x2 <- Variable(2)
  c1_clar <- x2[1] + x2[2] == 5
  c2_clar <- x2[1] >= 1
  c3_clar <- x2[2] >= 1
  prob_clar <- Problem(Minimize(3 * x2[1] + x2[2]),
                       list(c1_clar, c2_clar, c3_clar))
  psolve(prob_clar, solver = "CLARABEL")

  expect_equal(value(prob_cplex), value(prob_clar), tolerance = 1e-4)
  expect_equal(as.numeric(value(x)), as.numeric(value(x2)), tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c1_cplex)),
               as.numeric(dual_value(c1_clar)), tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(c2_cplex)),
               as.numeric(dual_value(c2_clar)), tolerance = 1e-3)
})

## @cvxpy NONE
test_that("CPLEX matches OSQP on QP values and duals", {
  skip_if_not_installed("Rcplex")
  skip_if_not_installed("osqp")
  ## min quad_form(y, I) + sum(y)  s.t. y1+y2==2 (c1), y>=0
  y <- Variable(2)
  c1_cplex <- y[1] + y[2] == 2
  prob_cplex <- Problem(Minimize(quad_form(y, diag(2)) + sum(y)),
                        list(c1_cplex, y >= 0))
  psolve(prob_cplex, solver = "CPLEX")

  y2 <- Variable(2)
  c1_osqp <- y2[1] + y2[2] == 2
  prob_osqp <- Problem(Minimize(quad_form(y2, diag(2)) + sum(y2)),
                       list(c1_osqp, y2 >= 0))
  psolve(prob_osqp, solver = "OSQP")

  expect_equal(value(prob_cplex), value(prob_osqp), tolerance = 1e-3)
  expect_equal(as.numeric(value(y)), as.numeric(value(y2)), tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(c1_cplex)),
               as.numeric(dual_value(c1_osqp)), tolerance = 1e-2)
})

## @cvxpy NONE
test_that("CPLEX matches HiGHS on MIP values", {
  skip_if_not_installed("Rcplex")
  skip_if_not_installed("highs")
  ## min w1 + 2*w2  s.t. w1 + w2 >= 4, w integer, w >= 0
  w <- Variable(2, integer = TRUE)
  prob_cplex <- Problem(Minimize(w[1] + 2 * w[2]),
                        list(w[1] + w[2] >= 4, w >= 0))
  val_cplex <- psolve(prob_cplex, solver = "CPLEX")

  w2 <- Variable(2, integer = TRUE)
  prob_highs <- Problem(Minimize(w2[1] + 2 * w2[2]),
                        list(w2[1] + w2[2] >= 4, w2 >= 0))
  val_highs <- psolve(prob_highs, solver = "HIGHS")

  expect_equal(val_cplex, val_highs, tolerance = 1e-4)
})

## @cvxpy NONE
test_that("CPLEX gets no quadratic objective when every entry of P is zero", {
  ## CVXPY SOURCE: cplex_qpif.py:162 -- the quadratic objective is set only
  ## if P.count_nonzero(). At g = 0 this problem is an LP with a non-unique
  ## optimum, while P keeps its stored entries, all zero. Handed that zero Q,
  ## CPLEX solves a QP (barrier) and returns another optimal point than the
  ## LP (notes/reduced_mat_stage6_2026-11-16.md, section 7.1).
  skip_if_not_installed("Rcplex")
  set.seed(7)
  m <- 30; n <- 20
  A <- matrix(rnorm(m * n), m, n); b <- runif(m, 1, 2)
  x <- Variable(n); g <- Parameter(nonneg = TRUE); value(g) <- 0
  prob <- Problem(Minimize(g * sum_squares(x) + sum(x[1:5])),
                  list(A %*% x <= b, x >= -1, x <= 1))
  val <- psolve(prob, solver = "CPLEX")
  d <- problem_data(prob, solver = "CPLEX")$data
  expect_true(length(d$P@x) > 0L && all(d$P@x == 0))
  lp <- Rcplex::Rcplex(cvec = d$q, Amat = methods::as(d$F_ineq, "dgCMatrix"),
                       bvec = d$g_ineq, lb = rep(-Inf, n), ub = rep(Inf, n),
                       control = list(trace = 0), objsense = "min",
                       sense = rep("L", nrow(d$F_ineq)))
  expect_equal(val, lp$obj, tolerance = 1e-6)
  expect_equal(as.numeric(value(x)), lp$xopt, tolerance = 1e-6)
})
