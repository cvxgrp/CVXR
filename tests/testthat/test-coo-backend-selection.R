## Stage 7b of the COO backend port (ADR D_PERF.11; mapping note sections 6.2,
## 6.3 and 7.4): the `canon_backend` argument of psolve() and problem_data(),
## its path to the ConeMatrixStuffing reduction, and the automatic selection of
## the COO backend for a DPP problem whose parameters have 1000 or more
## entries (solving_chain.py:208-212).
##
## Port of cvxpy/tests/test_backend_selection.py. Upstream's tests that need a
## 3-D expression or the SCIPY backend are not applicable (N/A ledger); its
## SCIPY override test becomes the match.arg error.
##
## The compile cache key excludes the backend, as upstream's does, so a test
## that compares two backends builds a fresh Problem for each.

## The canon_backend the chain's ConeMatrixStuffing reduction carries.
stuffing_backend <- function(chain) {
  hit <- Filter(function(r) S7::S7_inherits(r, CVXR:::ConeMatrixStuffing),
                chain@reductions)
  expect_length(hit, 1L)
  hit[[1L]]@canon_backend
}

total_param_size <- function(prob) {
  sum(vapply(parameters(prob), function(p) prod(dim(p)), numeric(1L)))
}

## min sum_squares(A x) with A an m x n Parameter (upstream's test problem).
selection_problem <- function(m, n) {
  A <- Parameter(c(m, n))
  x <- Variable(n)
  Problem(Minimize(sum_squares(A %*% x)))
}

# -- TestBackendSelectionDPP ---------------------------------------------------

## @cvxpy test_backend_selection.py::TestBackendSelectionDPP::test_large_dpp_selects_coo
test_that("a DPP problem with 1000 or more parameter entries selects COO", {
  prob <- selection_problem(100, 20)   # 2000 entries
  expect_true(is_dpp(prob))
  expect_gte(total_param_size(prob), CVXR:::DPP_PARAM_THRESHOLD)

  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL")
  expect_identical(stuffing_backend(chain), COO_CANON_BACKEND)
})

## @cvxpy test_backend_selection.py::TestBackendSelectionDPP::test_small_dpp_selects_cpp
test_that("a DPP problem with fewer than 1000 parameter entries keeps the default", {
  prob <- selection_problem(10, 10)    # 100 entries
  expect_true(is_dpp(prob))
  expect_lt(total_param_size(prob), CVXR:::DPP_PARAM_THRESHOLD)

  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL")
  ## NULL means the default backend, resolved in canonInterface.R.
  expect_null(stuffing_backend(chain))
})

## @cvxpy test_backend_selection.py::TestBackendSelectionDPP::test_exactly_threshold_selects_coo
test_that("exactly 1000 parameter entries selects COO; 999 does not", {
  prob <- selection_problem(50, 20)    # 1000 entries
  expect_true(is_dpp(prob))
  expect_equal(total_param_size(prob), CVXR:::DPP_PARAM_THRESHOLD)
  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL")
  expect_identical(stuffing_backend(chain), COO_CANON_BACKEND)

  ## R addition: the other side of the boundary, and a total over several
  ## parameters (the sum is over the problem's parameters, not the largest).
  prob <- selection_problem(27, 37)    # 999 entries
  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL")
  expect_null(stuffing_backend(chain))

  A <- Parameter(c(27, 37))
  b <- Parameter()
  x <- Variable(37)
  prob <- Problem(Minimize(sum_squares(A %*% x) + b * sum(x)))   # 999 + 1
  expect_true(is_dpp(prob))
  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL")
  expect_identical(stuffing_backend(chain), COO_CANON_BACKEND)
})

## @cvxpy test_backend_selection.py::TestBackendSelectionDPP::test_non_dpp_with_large_params_uses_cpp
test_that("a non-DPP problem with many parameter entries does not select COO", {
  A <- Parameter(c(100, 20))   # 2000 entries
  B <- Parameter(c(20, 20))    # 400 more
  x <- Variable(20)
  ## A %*% B %*% x is not DPP (parameter times parameter).
  prob <- Problem(Minimize(sum_squares(A %*% B %*% x)))
  expect_false(is_dpp(prob))
  expect_gte(total_param_size(prob), CVXR:::DPP_PARAM_THRESHOLD)

  chain <- NULL
  expect_warning(
    chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL"),
    class = "DPPWarning")
  expect_null(stuffing_backend(chain))
})

## @cvxpy test_backend_selection.py::TestBackendSelectionDPP::test_ignore_dpp_skips_coo_selection
test_that("ignore_dpp = TRUE skips the COO selection", {
  prob <- selection_problem(100, 20)
  expect_true(is_dpp(prob))

  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL",
                                          ignore_dpp = TRUE)
  expect_null(stuffing_backend(chain))
})

## @cvxpy NONE
test_that("a large complex parameter keeps the default backend", {
  ## CVXR evaluates complex parameters before Complex2Real even when the
  ## problem is DPP (solving_chain.R), so the tensor is not built over them.
  A <- Parameter(c(100, 20), complex = TRUE)
  x <- Variable(20)
  prob <- Problem(Minimize(sum_squares(A %*% x)))

  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL")
  expect_null(stuffing_backend(chain))
})

# -- TestBackendSelectionUserOverride ------------------------------------------

## CVXR implements "CPP" and "COO"; any other name is match.arg's error at the
## two entry points (user decision 8, 2026-11-13). Upstream accepts SCIPY here.
## @cvxpy test_backend_selection.py::TestBackendSelectionUserOverride::test_user_scipy_overrides_dpp_coo
test_that("a backend CVXR does not implement is a match.arg error", {
  mk <- function() {
    prob <- selection_problem(100, 20)
    set.seed(42)
    A <- parameters(prob)[[1L]]
    value(A) <- matrix(rnorm(2000), 100, 20)
    prob
  }
  expect_error(psolve(mk(), solver = "CLARABEL", canon_backend = "SCIPY"),
               "'arg' should be one of")
  expect_error(problem_data(mk(), solver = "CLARABEL", canon_backend = "RUST"),
               "'arg' should be one of")
  expect_error(psolve(mk(), solver_path = c("CLARABEL"), canon_backend = "coo"),
               "'arg' should be one of")
  expect_error(psolve(mk(), solver = "CLARABEL", canon_backend = c("COO", "CPP")),
               "'arg' must be of length 1")
  expect_error(psolve(mk(), solver = "CLARABEL", canon_backend = c("CPP", "COO")),
               "'arg' must be of length 1")
  expect_error(psolve(mk(), solver = "CLARABEL", canon_backend = "auto"),
               "'arg' should be one of")
})

## "AUTO" is CVXR's spelling of upstream's None (user decision, 2026-11-14).
## @cvxpy NONE
test_that("AUTO, the default, lets CVXR choose the backend", {
  require_solver("CLARABEL")
  ## 2000 parameter entries: the threshold selects COO.
  large <- function() {
    prob <- selection_problem(100, 20)
    set.seed(42)
    A <- parameters(prob)[[1L]]
    value(A) <- matrix(rnorm(2000), 100, 20)
    prob
  }
  for (given in list("AUTO", c("AUTO", "CPP", "COO"), NULL)) {
    prob <- large()
    psolve(prob, solver = "CLARABEL", canon_backend = given)
    expect_identical(stuffing_backend(prob@.cache$compile_chain), "COO")
  }
  pd <- problem_data(large(), solver = "CLARABEL", canon_backend = "AUTO")
  expect_identical(stuffing_backend(pd$chain), "COO")

  ## Below the threshold "AUTO" reaches the reduction as NULL, the default.
  small <- selection_problem(10, 5)
  set.seed(42)
  A <- parameters(small)[[1L]]
  value(A) <- matrix(rnorm(50), 10, 5)
  psolve(small, solver = "CLARABEL", canon_backend = "AUTO")
  expect_null(stuffing_backend(small@.cache$compile_chain))
  expect_identical(formals(psolve)$canon_backend,
                   quote(c("AUTO", "CPP", "COO")))
})

## @cvxpy test_backend_selection.py::TestBackendSelectionUserOverride::test_user_cpp_overrides_dpp_coo
test_that("a named CPP overrides the COO selection", {
  prob <- selection_problem(100, 20)
  expect_true(is_dpp(prob))

  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL",
                                          canon_backend = CPP_CANON_BACKEND)
  expect_identical(stuffing_backend(chain), CPP_CANON_BACKEND)
})

## @cvxpy test_backend_selection.py::TestBackendSelectionUserOverride::test_user_coo_for_small_problem
test_that("COO can be named for a small problem", {
  x <- Variable(10)
  prob <- Problem(Minimize(sum_squares(x)))

  chain <- CVXR:::construct_solving_chain(prob, solver = "CLARABEL",
                                          canon_backend = COO_CANON_BACKEND)
  expect_identical(stuffing_backend(chain), COO_CANON_BACKEND)
})

# -- TestBackendSelectionSolve -------------------------------------------------

## min ||A x - b||^2 with A an m x n Parameter; `seed` fixes the data.
lstsq_problem <- function(m, n, seed = 42) {
  set.seed(seed)
  A <- Parameter(c(m, n))
  value(A) <- matrix(rnorm(m * n), m, n)
  b <- rnorm(m)
  x <- Variable(n)
  list(prob = Problem(Minimize(sum_squares(A %*% x - b))), x = x, A = A, b = b)
}

## @cvxpy test_backend_selection.py::TestBackendSelectionSolve::test_large_dpp_solves_with_coo
test_that("a large DPP problem solves with the automatically selected COO", {
  require_solver("CLARABEL")
  auto <- lstsq_problem(100, 20)
  val <- psolve(auto$prob, solver = "CLARABEL")
  expect_identical(status(auto$prob), OPTIMAL)
  expect_identical(stuffing_backend(auto$prob@.cache$compile_chain),
                   COO_CANON_BACKEND)

  ## R additions: the answer is the least-squares one, and the same as under
  ## a named CPP; a re-solve with a new parameter value goes through the
  ## parameter program built by COO.
  ls <- qr.solve(value(auto$A), auto$b)
  expect_equal(as.numeric(value(auto$x)), ls, tolerance = 1e-5)

  cpp <- lstsq_problem(100, 20)
  val_cpp <- psolve(cpp$prob, solver = "CLARABEL", canon_backend = "CPP")
  expect_identical(stuffing_backend(cpp$prob@.cache$compile_chain),
                   CPP_CANON_BACKEND)
  expect_equal(val, val_cpp, tolerance = 1e-6)
  expect_equal(as.numeric(value(auto$x)), as.numeric(value(cpp$x)),
               tolerance = 1e-6)

  set.seed(7)
  A2 <- matrix(rnorm(2000), 100, 20)
  value(auto$A) <- A2
  psolve(auto$prob, solver = "CLARABEL")
  expect_identical(status(auto$prob), OPTIMAL)
  expect_equal(as.numeric(value(auto$x)), qr.solve(A2, auto$b),
               tolerance = 1e-5)
})

## @cvxpy test_backend_selection.py::TestBackendSelectionSolve::test_small_dpp_solves_with_cpp
test_that("a small DPP problem solves with the default backend", {
  require_solver("CLARABEL")
  small <- lstsq_problem(10, 10)
  psolve(small$prob, solver = "CLARABEL")
  expect_identical(status(small$prob), OPTIMAL)
  expect_null(stuffing_backend(small$prob@.cache$compile_chain))
})

# -- R-specific: the argument's path ---------------------------------------------

## @cvxpy NONE
test_that("problem_data gives the same data under CPP, COO and the selection", {
  require_solver("CLARABEL")
  get <- function(...) {
    pd <- problem_data(lstsq_problem(100, 20)$prob, solver = "CLARABEL", ...)
    list(backend = stuffing_backend(pd$chain), data = pd$data)
  }
  cpp  <- get(canon_backend = "CPP")
  coo  <- get(canon_backend = "COO")
  auto <- get()
  expect_identical(cpp$backend, "CPP")
  expect_identical(coo$backend, "COO")
  expect_identical(auto$backend, "COO")
  for (other in list(coo, auto)) {
    expect_equal(as.matrix(other$data$A), as.matrix(cpp$data$A), tolerance = 1e-12)
    expect_equal(as.numeric(other$data$b), as.numeric(cpp$data$b), tolerance = 1e-12)
    expect_equal(as.numeric(other$data$c), as.numeric(cpp$data$c), tolerance = 1e-12)
    expect_equal(as.matrix(other$data$P), as.matrix(cpp$data$P), tolerance = 1e-12)
  }
})

## @cvxpy NONE
test_that("the compile cache key excludes the backend", {
  require_solver("CLARABEL")
  ## problem.py:118-119: make_key has no backend, so a second call that names
  ## another backend reuses the chain the first one built.
  small <- lstsq_problem(10, 10)
  psolve(small$prob, solver = "CLARABEL", canon_backend = "COO")
  chain1 <- small$prob@.cache$compile_chain
  expect_identical(stuffing_backend(chain1), "COO")
  psolve(small$prob, solver = "CLARABEL", canon_backend = "CPP")
  expect_identical(stuffing_backend(small$prob@.cache$compile_chain), "COO")
  expect_identical(status(small$prob), OPTIMAL)
})

## @cvxpy NONE
test_that("solver_path passes canon_backend to each attempt", {
  require_solver("CLARABEL")
  small <- lstsq_problem(10, 10)
  psolve(small$prob, solver_path = c("CLARABEL"), canon_backend = "COO")
  expect_identical(status(small$prob), OPTIMAL)
  expect_identical(stuffing_backend(small$prob@.cache$compile_chain), "COO")

  ## Not given: the attempt sees NULL, not a missing argument.
  small <- lstsq_problem(10, 10)
  psolve(small$prob, solver_path = c("CLARABEL"))
  expect_identical(status(small$prob), OPTIMAL)
  expect_null(stuffing_backend(small$prob@.cache$compile_chain))
})

## @cvxpy NONE
test_that("verbose names the backend the chain uses", {
  require_solver("CLARABEL")
  ## problem.py:1057-1059 names the backend given, else the constant default.
  ## CVXR prints the line once the chain is built and names the backend used
  ## (user decision, 2026-11-14; ADR D_PERF.11, deviation 9).
  ## The solve is stopped once the problem is compiled, before the solver
  ## (whose own verbose output cannot be captured) is called.
  testthat::local_mocked_bindings(
    .validate_problem_data = function(data) stop("stop before the solver"),
    .package = "CVXR")
  line <- function(prob, ...) {
    msgs <- character()
    tryCatch(
      withCallingHandlers(
        psolve(prob, solver = "CLARABEL", verbose = TRUE, ...),
        message = function(m) {
          msgs <<- c(msgs, conditionMessage(m))
          invokeRestart("muffleMessage")
        }),
      error = function(e) NULL)
    grep("canonicalization backend", msgs, value = TRUE)
  }
  cpp <- "compiled with the CPP canonicalization backend"
  coo <- "compiled with the COO canonicalization backend"
  small <- function() lstsq_problem(10, 10)$prob     # 100 parameter entries
  large <- function() lstsq_problem(40, 40)$prob     # 1600: the threshold
  expect_match(line(small()), cpp)
  expect_match(line(small(), canon_backend = "COO"), coo)
  ## What upstream's line gets wrong: the threshold's selection.
  expect_match(line(large()), coo)
  expect_match(line(large(), canon_backend = "AUTO"), coo)
  expect_match(line(large(), canon_backend = "CPP"), cpp)
  ## The session default.
  old <- options(CVXR.default_canon_backend = "COO")
  on.exit(options(old), add = TRUE)
  expect_match(line(small()), coo)
  expect_match(line(small(), canon_backend = "CPP"), cpp)
})

## @cvxpy NONE
test_that("parametric variable bounds go through the named backend", {
  require_solver("HIGHS")
  ## matrix_stuffing.py:132-209: the bound tensors are built by the same
  ## backend as the rest of the problem.
  solve_with <- function(backend) {
    p <- Parameter(3, value = c(1, 2, 3), nonneg = TRUE)
    x <- Variable(3, bounds = list(-p, 2 * p))
    prob <- Problem(Minimize(sum(x)), list(sum(x) >= -5))
    val <- psolve(prob, solver = "HIGHS", canon_backend = backend)
    first <- as.numeric(value(x))
    value(p) <- c(3, 2, 1) / 2
    val2 <- psolve(prob, solver = "HIGHS", canon_backend = backend)
    list(val = val, x = first, val2 = val2, status = status(prob),
         backend = stuffing_backend(prob@.cache$compile_chain))
  }
  cpp <- solve_with("CPP")
  coo <- solve_with("COO")
  expect_identical(coo$backend, "COO")
  expect_identical(coo$status, OPTIMAL)
  expect_equal(cpp$val, -5, tolerance = 1e-7)
  expect_equal(coo$val, cpp$val, tolerance = 1e-9)
  expect_equal(coo$val2, cpp$val2, tolerance = 1e-9)
  expect_equal(cpp$val2, -3, tolerance = 1e-7)
})

## @cvxpy NONE
test_that("every tensor build of a solve receives the backend of the reduction", {
  require_solver("HIGHS")
  require_solver("CLARABEL")
  ## The two backends give the same numbers, so equal answers do not show
  ## that the argument arrived. Record what the two canonInterface.R entry
  ## points are called with: constraints and objective (coeff_extractor.py:77,
  ## :106, :207) and the bound tensors (matrix_stuffing.py:208).
  seen <- list()
  orig_tensor <- CVXR:::get_problem_matrix_tensor
  orig_matrix <- CVXR:::get_problem_matrix
  testthat::local_mocked_bindings(
    get_problem_matrix_tensor = function(..., canon_backend = NULL) {
      seen[[length(seen) + 1L]] <<- list("tensor", canon_backend)
      orig_tensor(..., canon_backend = canon_backend)
    },
    get_problem_matrix = function(..., canon_backend = NULL) {
      seen[[length(seen) + 1L]] <<- list("matrix", canon_backend)
      orig_matrix(..., canon_backend = canon_backend)
    },
    .package = "CVXR"
  )
  backends <- function() vapply(seen, function(s) {
    if (is.null(s[[2L]])) NA_character_ else s[[2L]]
  }, character(1L))

  ## DPP, parametric bounds, bounded-variable solver: constraint tensor plus
  ## two bound tensors.
  p <- Parameter(3, value = c(1, 2, 3), nonneg = TRUE)
  x <- Variable(3, bounds = list(-p, 2 * p))
  psolve(Problem(Minimize(sum(x)), list(sum(x) >= -5)),
         solver = "HIGHS", canon_backend = "COO")
  expect_gte(sum(vapply(seen, function(s) s[[1L]] == "tensor", logical(1L))), 3L)
  expect_true(all(backends() == "COO"))

  ## DPP with a quadratic objective and a parametric P (quad-form tensors).
  seen <- list()
  P <- Parameter(c(2, 2), PSD = TRUE, value = diag(2))
  q <- Parameter(2, value = c(1, -1))
  y <- Variable(2)
  psolve(Problem(Minimize(quad_form(y, P) + sum(q * y)), list(y >= -1)),
         solver = "CLARABEL", canon_backend = "COO")
  expect_gte(length(seen), 2L)
  expect_true(all(backends() == "COO"))

  ## No parameters: the same tensor entry point (since 1.9.3.9124, as
  ## upstream; through 9123 CVXR took a parameter-free entry point here,
  ## ADR D_PORT.18 removed).
  seen <- list()
  z <- Variable(2)
  psolve(Problem(Minimize(sum_squares(z - c(1, 2))), list(z >= 0)),
         solver = "CLARABEL", canon_backend = "COO")
  expect_true(any(vapply(seen, function(s) s[[1L]] == "tensor", logical(1L))))
  expect_true(all(backends() == "COO"))

  ## Not given, below the threshold: NULL all the way down.
  seen <- list()
  z <- Variable(2)
  psolve(Problem(Minimize(sum_squares(z - c(1, 2))), list(z >= 0)),
         solver = "CLARABEL")
  expect_gte(length(seen), 1L)
  expect_true(all(is.na(backends())))
})

# -- test_python_backends.py: solves that name a backend -------------------------

## Solve a freshly built problem under each backend (SCS, as upstream) and
## compare the optimal values. Upstream's reference backend is SCIPY; CVXR's is
## cvxcore.
expect_same_value_both_backends <- function(make_prob) {
  require_solver("SCS")
  val_cpp <- psolve(make_prob(), solver = "SCS", canon_backend = "CPP")
  prob <- make_prob()
  val_coo <- psolve(prob, solver = "SCS", canon_backend = "COO")
  expect_identical(stuffing_backend(prob@.cache$compile_chain), "COO")
  expect_true(is.finite(val_coo))
  expect_equal(val_coo, val_cpp, tolerance = 1e-3)
}

## Regression tests for CVXPY issue #3092 (transformed parameters in
## reshape_parametric_constant). The two upstream tests on a 3-D parameter are
## not applicable; coo_backend's N-D handling is tested in
## test-coo-backend-nd.R.

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_transposed_parameter
test_that("transposed parameter: t(P) %*% x under COO equals cvxcore", {
  expect_same_value_both_backends(function() {
    n <- 3
    set.seed(1)
    x <- Variable(n)
    P <- Parameter(c(n, n))
    value(P) <- diag(n) + 0.1 * matrix(rnorm(n * n), n, n)
    Problem(Minimize(sum_squares(x)), list(t(P) %*% x == rep(1, n)))
  })
})

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_reshaped_parameter
test_that("reshaped parameter in a product under COO equals cvxcore", {
  expect_same_value_both_backends(function() {
    n <- 4
    x <- Variable(n)
    P <- Parameter(n * n)
    ## R addition to upstream's identity: an asymmetric value, so the order of
    ## the reshape matters.
    value(P) <- as.numeric(diag(n) + 0.1 * matrix(seq_len(n * n), n, n) / (n * n))
    P_mat <- reshape_expr(P, c(n, n))
    Problem(Minimize(sum_squares(x)), list(P_mat %*% x == rep(1, n)))
  })
})

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_rectangular_transposed_parameter
test_that("transposed rectangular parameter under COO equals cvxcore", {
  expect_same_value_both_backends(function() {
    m <- 4; k <- 3
    set.seed(2)
    x <- Variable(m)
    P <- Parameter(c(m, k))
    value(P) <- matrix(rnorm(m * k), m, k)
    ## t(P) is k x m, so t(P) %*% x has k rows.
    Problem(Minimize(sum_squares(x)), list(t(P) %*% x == rep(1, k)))
  })
})

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_partial_slice_parameter
test_that("column slice of a parameter under COO equals cvxcore", {
  expect_same_value_both_backends(function() {
    m <- 4; k <- 5
    set.seed(3)
    x <- Variable(k - 1)
    P <- Parameter(c(m, k))
    value(P) <- matrix(rnorm(m * k), m, k)
    Problem(Minimize(sum_squares(x)), list(P[, 2:k] %*% x == rep(1, m)))
  })
})

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_rmul_transposed_parameter
test_that("right-multiplication by a transposed parameter under COO equals cvxcore", {
  expect_same_value_both_backends(function() {
    n <- 3
    set.seed(4)
    x <- Variable(n)
    P <- Parameter(c(n, n))
    value(P) <- diag(n) + 0.1 * matrix(rnorm(n * n), n, n)
    ## Upstream's `x @ P.T` with a 1-D x is a row vector times a matrix.
    Problem(Minimize(sum_squares(x)),
            list(t(x) %*% t(P) == matrix(1, 1, n)))
  })
})

## Regression test for CVXPY issue #3257: sum(scalar_param * matrix_var, axis)
## raised ValueError once the parameter size selected the COO backend.
## @cvxpy test_python_backends.py::test_issue_3257_coo_multiply_scalar_param_broadcast
test_that("issue 3257: scalar parameter times a row variable under the selected COO", {
  require_solver("CLARABEL")
  n <- 720   # large enough for the COO selection (parameter size >= 1000)
  p1 <- Parameter(c(1, n), nonneg = TRUE, name = "p1")
  p2 <- Parameter(c(1, n), nonneg = TRUE, name = "p2")
  mc <- Parameter(nonneg = TRUE, name = "mc", value = 40.0)
  set.seed(42)
  value(p1) <- matrix(runif(n), 1, n)
  value(p2) <- matrix(runif(n), 1, n)

  x <- Variable(c(1, n), nonneg = TRUE, name = "x")
  ## CVXPY's axis=1 is R's axis = 1 (row-wise).
  prob <- Problem(Minimize(sum_entries(mc * x, axis = 1)), list(x <= p1 + p2))
  expect_gte(total_param_size(prob), 1000)

  val <- psolve(prob, solver = "CLARABEL")
  expect_identical(stuffing_backend(prob@.cache$compile_chain),
                   COO_CANON_BACKEND)
  expect_identical(status(prob), OPTIMAL)
  expect_equal(val, 0, tolerance = 1e-6)
})
