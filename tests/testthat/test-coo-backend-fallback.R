## COO backend port, stage 7c (notes/coo_backend_port_mapping_2026-11-13.md,
## section 6.4): get_canon_backend(), the fallback when cvxcore (the "CPP"
## backend) cannot take a problem, and the members it reads: .supports_cpp(),
## .max_ndim(), .all_support_cpp().
##
## CVXPY SOURCE: reductions/solvers/solving_chain_utils.py:9-54,
## utilities/canonical.py:114-119, 173-203, problems/problem.py:301-313.
##
## CVXR's fallback is COO where upstream's is SCIPY (ADR D_PERF.11, deviation
## 2). Neither condition arises from CVXR expressions today (every shape has
## length 2; no atom overrides .supports_cpp()), so the tests reach them with
## an atom subclass defined here and, for the dimension count, a mocked
## binding.

## An affine atom cvxcore is declared not to implement: upstream's tests use
## `class SumNotSupportedInCPP(Sum)` with `_supports_cpp` returning False.
NegNoCpp <- S7::new_class("NegNoCpp", parent = CVXR:::NegExpression,
  constructor = function(expr) S7::new_object(CVXR:::NegExpression(expr)))
## (`method<-` needs a plain name on its left; the generic's method table is
## shared, so registering through this copy registers on CVXR's generic.)
supports_cpp_generic <- CVXR:::.supports_cpp
S7::method(supports_cpp_generic, NegNoCpp) <- function(x) FALSE

no_cpp_problem <- function() {
  x <- Variable(2)
  list(x = x,
       prob = Problem(Minimize(sum(x)), list(NegNoCpp(sum(x)) == -1, x >= 0)))
}

plain_problem <- function() {
  x <- Variable(2)
  list(x = x, prob = Problem(Minimize(sum(x)), list(-sum(x) == -1, x >= 0)))
}

# -- the members ---------------------------------------------------------------

## @cvxpy NONE
test_that("every CVXR expression supports CPP and has 2 dimensions", {
  p <- plain_problem()$prob
  expect_true(CVXR:::.supports_cpp(p))
  expect_identical(CVXR:::.max_ndim(p), 2L)
  for (con in p@constraints) {
    expect_true(CVXR:::.supports_cpp(con))
    expect_true(CVXR:::.all_support_cpp(con))
    expect_identical(CVXR:::.max_ndim(con), 2L)
  }
  ## An Objective has no shape (upstream: ndim 0); its expression has one.
  expect_identical(CVXR:::.max_ndim(p@objective), 2L)
  expect_identical(length(CVXR:::.shape(p@objective)), 0L)

  ## Parameters, constants, nonlinear atoms, a PSD constraint.
  X <- Variable(c(3, 3), symmetric = TRUE)
  P <- Parameter(c(3, 3))
  q <- Problem(Minimize(p_norm(P %*% X[, 1], 2) + lambda_max(X)),
               list(X %>>% diag(3), exp(X[1, 1]) <= 5))
  expect_true(CVXR:::.supports_cpp(q))
  expect_identical(CVXR:::.max_ndim(q), 2L)
})

## @cvxpy NONE
test_that("an atom without CPP support is seen through the whole tree", {
  x <- Variable(2)
  node <- NegNoCpp(sum(x))
  ## The atom itself, and anything built on it.
  expect_false(CVXR:::.supports_cpp(node))
  expect_false(CVXR:::.all_support_cpp(node))
  above <- 2 * (node + 1)
  expect_true(CVXR:::.supports_cpp(above))       # this node is fine
  expect_false(CVXR:::.all_support_cpp(above))   # its tree is not
  ## Its arguments are unaffected.
  expect_true(CVXR:::.all_support_cpp(sum(x)))
  expect_identical(CVXR:::.max_ndim(above), 2L)

  ## In a constraint, in the objective, and in neither.
  expect_false(CVXR:::.supports_cpp(Problem(Minimize(sum(x)), list(above == 1))))
  expect_false(CVXR:::.supports_cpp(Problem(Minimize(above), list(x >= 0))))
  expect_true(CVXR:::.supports_cpp(Problem(Minimize(sum(x)), list(x >= 0))))

  ## The answer is cached per object (canonical.py:173 compute_once).
  expect_false(is.null(above@.cache[["_aggregate_metrics"]]))
})

# -- get_canon_backend ---------------------------------------------------------

## @cvxpy NONE
test_that("get_canon_backend returns the backend given for an ordinary problem", {
  p <- plain_problem()$prob
  expect_no_warning(expect_null(CVXR:::get_canon_backend(p, NULL)))
  expect_no_warning(
    expect_identical(CVXR:::get_canon_backend(p, "CPP"), "CPP"))
  expect_no_warning(
    expect_identical(CVXR:::get_canon_backend(p, "COO"), "COO"))
})

## @cvxpy NONE
test_that("get_canon_backend: an atom without CPP support", {
  p <- no_cpp_problem()$prob
  expect_warning(
    backend <- CVXR:::get_canon_backend(p, NULL),
    "don't support CPP backend. Defaulting to the COO backend")
  expect_identical(backend, "COO")
  expect_no_warning(
    expect_identical(CVXR:::get_canon_backend(p, "COO"), "COO"))
  expect_error(CVXR:::get_canon_backend(p, "CPP"),
               "The CPP backend cannot be used with problems")
})

## The four upstream tests of this branch build a 3-D variable or broadcast_to,
## which CVXR cannot (they stay in notes/cvxpy_na_tests.txt); the dimension
## count is mocked here.
## @cvxpy NONE
test_that("get_canon_backend: an expression of more than 2 dimensions", {
  p <- plain_problem()$prob
  testthat::local_mocked_bindings(.max_ndim = function(x) 3L, .package = "CVXR")
  expect_warning(
    backend <- CVXR:::get_canon_backend(p, NULL),
    "dimension greater than 2. Defaulting to the COO backend")
  expect_identical(backend, "COO")
  expect_no_warning(
    expect_identical(CVXR:::get_canon_backend(p, "COO"), "COO"))
  expect_error(CVXR:::get_canon_backend(p, "CPP"),
               "Only the COO backend is supported.*dimension greater than 2")
})

# -- the gradient of an affine atom --------------------------------------------

## affine_atom.py:144-151: the gradient picks the fallback backend itself for
## an atom without CPP support (or of more than 2 dimensions).
## @cvxpy NONE
test_that("the gradient of an affine atom without CPP support is built with COO", {
  seen <- list()
  orig <- CVXR:::get_problem_matrix
  testthat::local_mocked_bindings(
    get_problem_matrix = function(..., canon_backend = NULL) {
      ## c(): assigning a NULL to a list element would drop it.
      seen <<- c(seen, list(canon_backend))
      orig(..., canon_backend = canon_backend)
    },
    .package = "CVXR")
  x <- Variable(3)
  vals <- list(matrix(c(1, -2, 3), 3, 1))
  g_plain <- CVXR:::.grad(CVXR:::NegExpression(x), vals)
  expect_length(seen, 1L)
  expect_null(seen[[1L]])
  g_coo <- CVXR:::.grad(NegNoCpp(x), vals)
  expect_length(seen, 2L)
  expect_identical(seen[[2L]], "COO")
  ## The same Jacobian from both backends: minus the identity.
  expect_equal(as.matrix(g_coo[[1L]]), as.matrix(g_plain[[1L]]))
  expect_equal(as.matrix(g_coo[[1L]]), -diag(3))
})

# -- through psolve() ----------------------------------------------------------

## @cvxpy test_expressions.py::TestExpressions::test_expr_does_not_support_cpp_warning
test_that("a problem with an atom without CPP support warns and solves with COO", {
  ## RELEASE SWITCH (ADR D_PERF.11): the check is off in a release
  ## (cone_matrix_stuffing.R); remove this skip when it is turned back on.
  skip("the COO fallback check is off in a release (ADR D_PERF.11)")
  require_solver("CLARABEL")
  p <- no_cpp_problem()
  seen <- list()
  ## Since 1.9.3.9124 every problem, with or without parameters, is stuffed
  ## through the tensor entry point, as upstream (ADR D_PORT.18 removed).
  orig <- CVXR:::get_problem_matrix_tensor
  testthat::local_mocked_bindings(
    get_problem_matrix_tensor = function(..., canon_backend = NULL) {
      seen[[length(seen) + 1L]] <<- canon_backend
      orig(..., canon_backend = canon_backend)
    },
    .package = "CVXR")
  expect_warning(
    val <- psolve(p$prob, solver = "CLARABEL"),
    "don't support CPP backend. Defaulting to the COO backend")
  expect_identical(status(p$prob), OPTIMAL)
  expect_equal(val, 1, tolerance = 1e-6)
  ## Every matrix build of the solve was given COO.
  expect_gt(length(seen), 0L)
  for (b in seen) expect_identical(b, "COO")

  ## The same answer as the ordinary atom under the default backend.
  q <- plain_problem()
  expect_no_warning(val_plain <- psolve(q$prob, solver = "CLARABEL"))
  expect_equal(val, val_plain, tolerance = 1e-6)
})

## @cvxpy test_expressions.py::TestExpressions::test_expr_does_not_support_cpp_error
test_that("a named CPP is an error for a problem with an atom without CPP support", {
  ## RELEASE SWITCH (ADR D_PERF.11): the check is off in a release
  ## (cone_matrix_stuffing.R); remove this skip when it is turned back on.
  skip("the COO fallback check is off in a release (ADR D_PERF.11)")
  require_solver("CLARABEL")
  p <- no_cpp_problem()
  expect_error(
    psolve(p$prob, solver = "CLARABEL", canon_backend = "CPP"),
    "The CPP backend cannot be used with problems that have expressions which do not support it")
  ## A named COO is taken as given, silently.
  p <- no_cpp_problem()
  expect_no_warning(val <- psolve(p$prob, solver = "CLARABEL", canon_backend = "COO"))
  expect_equal(val, 1, tolerance = 1e-6)
})

## @cvxpy NONE
test_that("an ordinary problem solves without the fallback warning", {
  require_solver("CLARABEL")
  for (given in list("AUTO", "CPP", "COO")) {
    p <- plain_problem()
    expect_no_warning(val <- psolve(p$prob, solver = "CLARABEL", canon_backend = given))
    expect_equal(val, 1, tolerance = 1e-6)
  }
})
