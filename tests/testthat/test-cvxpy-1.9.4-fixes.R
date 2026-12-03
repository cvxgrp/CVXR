## Ports of CVXPY 1.9.4 tests whose subject needed a CVXR code fix.
##
## Each test here was observed FAILING on the pre-fix build before the fix
## was written. Plan: notes/cvxpy_1.9.4_alignment_plan_2026-11-28.md.

## CVXPY's BaseTest.assertAlmostEqual (tests/base_test.py:38) rounds the
## difference to 5 places: an absolute tolerance, for complex values too.
## As unittest does, values that compare equal pass first (-Inf and -Inf).
.expect_almost_equal <- function(a, b, places = 5) {
  a <- as.vector(a)
  b <- as.vector(b)
  if (isTRUE(all(a == b))) return(invisible(succeed()))
  expect_lt(max(Mod(a - b)), 0.5 * 10^(-places))
}
.expect_almost_equal_5 <- function(a, b) .expect_almost_equal(a, b, places = 5)

# ===================================================================
# #3385: division by a complex constant or parameter.
# z/c = z*conj(c)/|c|^2. Complex2Real sent DivExpression through the
# multiplication rule, which multiplies by c instead of dividing by it.
# ===================================================================

## @cvxpy test_complex.py::TestComplex::test_div_complex_divisor
test_that("division by a complex constant or parameter", {
  require_solver("CLARABEL")

  ## Complex scalar divisor: optimum 0 at z = 1+1j.
  z <- Variable(complex = TRUE)
  prob <- Problem(Minimize(abs(z / (1 + 1i) - 1)))
  val <- psolve(prob, solver = "CLARABEL")
  .expect_almost_equal_5(val, 0)
  .expect_almost_equal_5(value(z), 1 + 1i)

  ## Pure imaginary divisor: optimum 0 at z = 1j.
  prob <- Problem(Minimize(abs(z / 1i - 1)))
  val <- psolve(prob, solver = "CLARABEL")
  .expect_almost_equal_5(val, 0)
  .expect_almost_equal_5(value(z), 1i)

  ## Real divisor regression: optimum 0 at z = 2+2j.
  prob <- Problem(Minimize(abs(z / 2 - (1 + 1i))))
  val <- psolve(prob, solver = "CLARABEL")
  .expect_almost_equal_5(val, 0)
  .expect_almost_equal_5(value(z), 2 + 2i)

  ## Real numerator, complex divisor: x/(1+1j) = x*(1-1j)/2, optimum 0 at x = 2.
  x <- Variable()
  prob <- Problem(Minimize(abs(x / (1 + 1i) - (1 - 1i))))
  val <- psolve(prob, solver = "CLARABEL")
  .expect_almost_equal_5(val, 0)
  .expect_almost_equal_5(value(x), 2)

  ## Elementwise complex array divisor: optimum 0 at z = [1+1j, 2j].
  d <- c(1 + 1i, 2i)
  zv <- Variable(2, complex = TRUE)
  prob <- Problem(Minimize(cvxr_norm(zv / d - c(1, 1))))
  val <- psolve(prob, solver = "CLARABEL")
  .expect_almost_equal_5(val, 0)
  .expect_almost_equal_5(value(zv), d)

  ## Complex Parameter divisor.
  cp <- Parameter(2, complex = TRUE)
  value(cp) <- d
  prob <- Problem(Minimize(cvxr_norm(zv / cp - c(1, 1))))
  ## Not DPP; CVXPY 1.9.4 gives the same warning.
  expect_warning(val <- psolve(prob, solver = "CLARABEL"), class = "DPPWarning")
  .expect_almost_equal_5(val, 0)
  .expect_almost_equal_5(value(zv), d)
})

# ===================================================================
# #3572: dist_ratio with Parameter arguments. The value follows the
# current values of `a` and `b`; it used the values they had when the
# atom was built.
# ===================================================================

## @cvxpy test_dqcp.py::TestDqcp::test_dist_ratio_parameters
test_that("dist_ratio follows its parameters", {
  x <- Variable(1)
  value(x) <- 0
  a <- Parameter(1, value = 0)
  b <- Parameter(1, value = 2)
  expr <- dist_ratio(x, a, b)
  expect_identical(as.numeric(value(expr)), 0.0)

  value(a) <- 1
  expect_identical(as.numeric(value(expr)), 0.5)

  value(b) <- 4
  expect_identical(as.numeric(value(expr)), 0.25)
})

# ===================================================================
# #3629: log_det outside the positive-definite domain. A positive
# determinant does not certify the domain (two negative eigenvalues
# give one); the value is -Inf there.
# ===================================================================

## @cvxpy test_atoms.py::TestAtoms::test_log_det_outside_positive_domain
test_that("log_det is -Inf outside the positive-definite domain", {
  require_solver("CLARABEL")
  for (complex_input in c(FALSE, TRUE)) {
    for (eigenvalues in list(c(-1, -1), c(-3, -2, 1), c(-4, -3, -2, -1),
                             c(-2, 1), c(0, 1), c(0, 0))) {
      info <- paste("complex:", complex_input, "eigenvalues:",
                    paste(eigenvalues, collapse = " "))
      n <- length(eigenvalues)
      ## R's generator stands in for numpy's default_rng(129).
      set.seed(129)
      basis <- matrix(rnorm(n * n), n, n)
      if (complex_input) {
        basis <- basis + 1i * matrix(rnorm(n * n), n, n)
      }
      unitary <- qr.Q(qr(basis))
      ## Keep singular cases exact rather than depending on roundoff in a rotation.
      val_mat <- if (all(eigenvalues != 0)) {
        unitary %*% diag(eigenvalues) %*% Conj(t(unitary))
      } else {
        diag(eigenvalues)
      }
      parameter <- Parameter(c(n, n), hermitian = TRUE, value = val_mat)
      variable <- Variable(c(n, n), hermitian = TRUE)
      value(variable) <- val_mat
      for (expression in list(log_det(val_mat), log_det(parameter),
                              log_det(variable))) {
        expect_identical(as.numeric(value(expression)), -Inf, info = info)
      }
      problem <- Problem(Maximize(log_det(val_mat)))
      expect_identical(psolve(problem, solver = "CLARABEL"), -Inf, info = info)
    }
  }
})

## numpy's slogdet(M)[1], the log of |det M|, for real and complex M.
.slogdet_abs <- function(M) sum(log(Mod(diag(qr.R(qr(M, LAPACK = TRUE))))))

## @cvxpy test_atoms.py::TestAtoms::test_log_det_positive_domain_scaling
test_that("log_det uses a log-domain factorization, without forming the determinant", {
  for (complex_input in c(FALSE, TRUE)) {
    for (scale in c(1e-250, 1, 1e250)) {
      basis <- matrix(c(2, 0, 1, 3), 2, 2)
      if (complex_input) {
        basis <- basis + 1i * matrix(c(0, 2, 1, 0), 2, 2)
      }
      val_mat <- scale * (basis %*% Conj(t(basis)))
      expected <- .slogdet_abs(val_mat)
      .expect_almost_equal(value(log_det(val_mat)), expected, places = 10)
    }
  }
})

## @cvxpy test_atoms.py::TestAtoms::test_log_det_parameter_domain_updates
test_that("log_det does not reuse an earlier domain result for a new parameter value", {
  parameter <- Parameter(c(2, 2), symmetric = TRUE)
  atom <- log_det(parameter)
  cases <- list(list(diag(2), 0), list(-diag(2), -Inf),
                list(2 * diag(2), 2 * log(2)))
  for (case in cases) {
    value(parameter) <- case[[1L]]
    .expect_almost_equal(value(atom), case[[2L]])
  }
})

# ===================================================================
# #3646: Uno ends an infeasible problem with optimization_status SUCCESS
# and solution_status INFEASIBLE_STATIONARY_POINT. The solution status
# decides; the interface read SUCCESS alone and reported `optimal`.
# CVXPY parametrizes the test over its NLP solvers; CVXR has IPOPT and
# UNO. The IPOPT half passed before the fix too.
# ===================================================================

## @cvxpy nlp_tests/test_nlp_solvers.py::TestNLPExamples::test_infeasible_problem
test_that("an infeasible NLP is reported infeasible: IPOPT", {
  x <- Variable()
  problem <- Problem(Minimize(0), list(square(x) <= -1))
  .de_ipopt_solve(problem)
  expect_true(status(problem) %in% c("infeasible", "infeasible_inaccurate"))
  expect_identical(value(problem), Inf)
  expect_null(value(x))
})

## @cvxpy nlp_tests/test_nlp_solvers.py::TestNLPExamples::test_infeasible_problem
test_that("an infeasible NLP is reported infeasible: UNO", {
  skip_if_not_installed("sparsediff")
  skip_if_not_installed("Uno")
  x <- Variable()
  problem <- Problem(Minimize(0), list(square(x) <= -1))
  ## CVXPY's test runs Uno's default preset in CVXPY, "filtersqp". CVXR's
  ## default is "ipopt", which runs to its iteration limit on this problem
  ## (`user_limit`), so the preset is named here.
  psolve(problem, solver = "UNO", nlp = TRUE, preset = "filtersqp")
  expect_true(status(problem) %in% c("infeasible", "infeasible_inaccurate"))
  expect_identical(value(problem), Inf)
  expect_null(value(x))
})

# ===================================================================
# #3641: the gradient of an elementwise atom with respect to a scalar
# argument that is promoted to the atom's shape. The scalar contributes
# to every output, so its gradient is a full 1 x n row; CVXR built a
# diagonal and raised an error.
# ===================================================================

## Ports of CVXPY's test_grad.py helpers `_compute_numerical_jacobian`
## (lines 50-97) and `expression_gradcheck_multi` (lines 294-357), with
## their defaults (lines 39-43). Values are R matrices, whose column-major
## order is CVXPY's Fortran order.
.GRAD_DEFAULT_FD_EPS <- 1e-5
.GRAD_DEFAULT_RTOL <- 1e-4
.GRAD_DEFAULT_ATOL <- 1e-4

.compute_numerical_jacobian <- function(eval_func, var_value, var_shape,
                                        output_size,
                                        eps = .GRAD_DEFAULT_FD_EPS) {
  flat_value <- as.numeric(var_value)
  input_size <- length(flat_value)
  jacobian <- matrix(0, output_size, input_size)
  for (idx in seq_len(input_size)) {
    perturbed_plus <- flat_value
    perturbed_plus[idx] <- perturbed_plus[idx] + eps
    result_plus <- eval_func(matrix(perturbed_plus, var_shape[1L], var_shape[2L]))

    perturbed_minus <- flat_value
    perturbed_minus[idx] <- perturbed_minus[idx] - eps
    result_minus <- eval_func(matrix(perturbed_minus, var_shape[1L], var_shape[2L]))

    jacobian[, idx] <- (result_plus - result_minus) / (2 * eps)
  }
  jacobian
}

.expression_gradcheck_multi <- function(expr_factory, var_shapes, var_values,
                                        eps = .GRAD_DEFAULT_FD_EPS,
                                        rtol = .GRAD_DEFAULT_RTOL,
                                        atol = .GRAD_DEFAULT_ATOL) {
  variables <- lapply(var_shapes, Variable)
  for (k in seq_along(variables)) {
    value(variables[[k]]) <- var_values[[k]]
  }

  expr <- do.call(expr_factory, variables)

  for (var_idx in seq_along(variables)) {
    var <- variables[[var_idx]]
    var_value <- var_values[[var_idx]]
    analytic_grad <- grad(expr)[[as.character(var@id)]]

    if (is.null(analytic_grad)) next

    analytic_grad <- as.matrix(analytic_grad)

    eval_expr <- function(val) {
      value(var) <- val
      as.numeric(value(expr))
    }

    jacobian <- .compute_numerical_jacobian(
      eval_expr, var_value, dim(var_value), prod(.shape(expr)), eps
    )

    value(var) <- var_value

    ## CVXPY stores grad as the transpose of the Jacobian.
    numerical_grad <- t(jacobian)

    ## np.allclose(analytic_grad, numerical_grad, rtol = rtol, atol = atol)
    close <- identical(dim(analytic_grad), dim(numerical_grad)) &&
      all(abs(analytic_grad - numerical_grad) <=
            atol + rtol * abs(numerical_grad))
    if (!close) {
      max_diff <- if (identical(dim(analytic_grad), dim(numerical_grad))) {
        max(abs(analytic_grad - numerical_grad))
      } else {
        NA_real_
      }
      return(list(passed = FALSE,
                  message = sprintf("Variable %d: max difference %.2e",
                                    var_idx, max_diff)))
    }
  }

  list(passed = TRUE, message = NULL)
}

## @cvxpy test_grad.py::TestMultiVarAtomGradients::test_scalar_promotion
test_that("promoted scalars contribute to every output and to their sum", {
  atoms <- list(max_elemwise, min_elemwise, rel_entr, kl_div)
  ## CVXPY's shapes (4,) and (2, 2); np.arange(1.0, 5.0).reshape(shape)
  ## fills by row.
  vector_values <- list(matrix(c(1, 2, 3, 4), 4L, 1L),
                        matrix(c(1, 2, 3, 4), 2L, 2L, byrow = TRUE))
  for (atom in atoms) {
    for (scalar_index in c(0L, 1L)) {
      for (vector_value in vector_values) {
        values <- list(matrix(2.5, 1L, 1L), vector_value)
        if (scalar_index == 1L) values <- rev(values)
        shapes <- lapply(values, dim)

        factories <- list(atom, function(x, y) sum_entries(atom(x, y)))
        for (factory in factories) {
          res <- .expression_gradcheck_multi(factory, shapes, values)
          expect_true(res$passed, info = res$message)
        }
      }
    }
  }
})
