## Stage 6 of the COO canonicalization backend port (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md sections 7.1, 7.2, 8): shapes
## of three and more dimensions.
##
## No CVXR expression has such a shape today and cvxcore rejects such trees,
## so the reference is CVXPY 1.9.4's own COO backend, through two fixture
## groups written by scripts/dump_coo_fixtures.py:
##   * "nd_operators": the trees of TestND_Backends,
##     TestParametrizedND_Backends and test_concatenate_nd
##     (test_python_backends.py), completed as in the group "operators";
##     each is checked against upstream's literal expectation and against
##     CVXPY's matrix. Then N-D branches those tests do not reach;
##   * "nd_problems": every build_matrix call CVXPY makes for the problems
##     of test_nd_matmul.py and of the two N-D tests of
##     TestTransformedParameterReshape. Upstream solves each problem with
##     the SCIPY and the COO backend and checks the solution; CVXR cannot
##     state these problems yet, so the port checks what the backend is
##     responsible for: the tensor of every call equals CVXPY's.
##
## Adaptations are those of test-coo-backend-operators.R (mapping note 7.4).

.coo_nd_env <- new.env(parent = emptyenv())
.coo_nd_doc <- function(group) {
  if (is.null(.coo_nd_env[[group]])) .coo_nd_env[[group]] <- coo_fixture_read(group)
  .coo_nd_env[[group]]
}
.coo_nd_case <- function(name) {
  case <- .coo_nd_doc("nd_operators")$cases[[name]]
  if (is.null(case)) cli::cli_abort("No N-D operator fixture named {.val {name}}.")
  case
}

## Every recorded call of one upstream test: the cases named
## "<Class>/<test>/..." or "<Class>/<test>[...".
expect_coo_nd_problem <- function(prefix) {
  cases <- .coo_nd_doc("nd_problems")$cases
  hit <- startsWith(names(cases), paste0(prefix, "/")) |
    startsWith(names(cases), paste0(prefix, "["))
  testthat::expect_gt(sum(hit), 0L, label = paste0(prefix, ": number of recorded calls"))
  for (case in cases[hit]) expect_coo_fixture(case)
  invisible(sum(hit))
}

.nd_matmul <- function(test) expect_coo_nd_problem(test)

## -- TestND_Backends ---------------------------------------------------------

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_sum_entries
test_that("COO backend N-D: sum_entries over the last axis of a (2,2,2) variable", {
  expect_coo_case_block(.coo_nd_case("TestND_Backends/test_nd_sum_entries"),
    coo_rows(1, 0, 0, 0, 1, 0, 0, 0,
             0, 1, 0, 0, 0, 1, 0, 0,
             0, 0, 1, 0, 0, 0, 1, 0,
             0, 0, 0, 1, 0, 0, 0, 1, ncol = 8))
})

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_sum_entries_negative_axis
test_that("COO backend N-D: sum_entries with a negative axis", {
  ## -1 is axis 2 of a 3-D array
  expect_coo_case_block(
    .coo_nd_case("TestND_Backends/test_nd_sum_entries_negative_axis/axis-1"),
    coo_rows(1, 0, 0, 0, 1, 0, 0, 0,
             0, 1, 0, 0, 0, 1, 0, 0,
             0, 0, 1, 0, 0, 0, 1, 0,
             0, 0, 0, 1, 0, 0, 0, 1, ncol = 8))
  ## -2 is axis 1
  expect_coo_case_block(
    .coo_nd_case("TestND_Backends/test_nd_sum_entries_negative_axis/axis-2"),
    coo_rows(1, 0, 1, 0, 0, 0, 0, 0,
             0, 1, 0, 1, 0, 0, 0, 0,
             0, 0, 0, 0, 1, 0, 1, 0,
             0, 0, 0, 0, 0, 1, 0, 1, ncol = 8))
})

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_sum_entries_multiple_axes
test_that("COO backend N-D: sum_entries over two axes", {
  expect_coo_case_block(
    .coo_nd_case("TestND_Backends/test_nd_sum_entries_multiple_axes/axes0_1"),
    coo_rows(1, 1, 1, 1, 0, 0, 0, 0,
             0, 0, 0, 0, 1, 1, 1, 1, ncol = 8))
  expect_coo_case_block(
    .coo_nd_case("TestND_Backends/test_nd_sum_entries_multiple_axes/axes0_2"),
    coo_rows(1, 1, 0, 0, 1, 1, 0, 0,
             0, 0, 1, 1, 0, 0, 1, 1, ncol = 8))
  expect_coo_case_block(
    .coo_nd_case("TestND_Backends/test_nd_sum_entries_multiple_axes/axes2_1"),
    coo_rows(1, 0, 1, 0, 1, 0, 1, 0,
             0, 1, 0, 1, 0, 1, 0, 1, ncol = 8))
  ## (-1, -2) is (2, 1)
  expect_coo_case_block(
    .coo_nd_case("TestND_Backends/test_nd_sum_entries_multiple_axes/axes-1_-2"),
    coo_rows(1, 0, 1, 0, 1, 0, 1, 0,
             0, 1, 0, 1, 0, 1, 0, 1, ncol = 8))
})

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_index
test_that("COO backend N-D: index selects rows of a (2,2,2) variable", {
  ## x[0:2, 0, 0:2]
  expect_coo_case_block(.coo_nd_case("TestND_Backends/test_nd_index/3d"),
    coo_rows(1, 0, 0, 0, 0, 0, 0, 0,
             0, 1, 0, 0, 0, 0, 0, 0,
             0, 0, 0, 0, 1, 0, 0, 0,
             0, 0, 0, 0, 0, 1, 0, 0, ncol = 8))
  ## one slice only: the row of the second element
  expect_coo_case_block(.coo_nd_case("TestND_Backends/test_nd_index/1d"),
    coo_rows(0, 1, 0, 0, 0, 0, 0, 0, ncol = 8))
})

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_broadcast_to
test_that("COO backend N-D: broadcast_to of a (2,1,2) variable to (2,3,2)", {
  expect_coo_case_block(.coo_nd_case("TestND_Backends/test_nd_broadcast_to"),
    coo_rows(1, 0, 0, 0,
             0, 1, 0, 0,
             1, 0, 0, 0,
             0, 1, 0, 0,
             1, 0, 0, 0,
             0, 1, 0, 0,
             0, 0, 1, 0,
             0, 0, 0, 1,
             0, 0, 1, 0,
             0, 0, 0, 1,
             0, 0, 1, 0,
             0, 0, 0, 1, ncol = 4))
})

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_mul_3d_var
test_that("COO backend N-D: C (m,k) @ X (B,k,n) is I_n (x) C (x) I_B", {
  expect_coo_case_block(.coo_nd_case("TestND_Backends/test_nd_mul_3d_var"),
    coo_rows(1, 0, 2, 0, 0, 0, 0, 0,
             0, 1, 0, 2, 0, 0, 0, 0,
             3, 0, 4, 0, 0, 0, 0, 0,
             0, 3, 0, 4, 0, 0, 0, 0,
             0, 0, 0, 0, 1, 0, 2, 0,
             0, 0, 0, 0, 0, 1, 0, 2,
             0, 0, 0, 0, 3, 0, 4, 0,
             0, 0, 0, 0, 0, 3, 0, 4, ncol = 8))
})

## @cvxpy test_python_backends.py::TestND_Backends::test_nd_mul_batch_varying_const
test_that("COO backend N-D: C (B,m,k) @ X (B,k,n) interleaves the batches", {
  ## rows 0, 2, 4, 6 use C[0] = [[1, 2], [3, 4]]; rows 1, 3, 5, 7 use
  ## C[1] = [[5, 6], [7, 8]]
  expect_coo_case_block(.coo_nd_case("TestND_Backends/test_nd_mul_batch_varying_const"),
    coo_rows(1, 0, 2, 0, 0, 0, 0, 0,
             0, 5, 0, 6, 0, 0, 0, 0,
             3, 0, 4, 0, 0, 0, 0, 0,
             0, 7, 0, 8, 0, 0, 0, 0,
             0, 0, 0, 0, 1, 0, 2, 0,
             0, 0, 0, 0, 0, 5, 0, 6,
             0, 0, 0, 0, 3, 0, 4, 0,
             0, 0, 0, 0, 0, 7, 0, 8, ncol = 8))
})

## -- TestParametrizedND_Backends ---------------------------------------------

## @cvxpy test_python_backends.py::TestParametrizedND_Backends::test_parametrized_nd_sum_entries
test_that("COO backend N-D: sum_entries over axes (0, 2) of a parametrized view", {
  one <- function(i, j) {
    m <- matrix(0, 2L, 8L)
    m[i, j] <- 1
    m
  }
  expect_coo_case_param_slices(
    .coo_nd_case("TestParametrizedND_Backends/test_parametrized_nd_sum_entries"),
    list(one(1L, 1L), one(1L, 2L), one(2L, 8L)), ks = c(0L, 1L, 7L))
})

## @cvxpy test_python_backends.py::TestParametrizedND_Backends::test_parametrized_nd_mul
test_that("COO backend N-D: parameter (m,k) @ X (B,k,n), one slice per element", {
  slice <- function(...) {
    m <- matrix(0, 8L, 8L)
    for (rc in list(...)) m[rc[1L], rc[2L]] <- 1
    m
  }
  expect_coo_case_param_slices(
    .coo_nd_case("TestParametrizedND_Backends/test_parametrized_nd_mul"),
    list(
      ## C[0,0]: result[b,0,c] from X[b,0,c]
      slice(c(1, 1), c(2, 2), c(5, 5), c(6, 6)),
      ## C[1,0]: result[b,1,c] from X[b,0,c]
      slice(c(3, 1), c(4, 2), c(7, 5), c(8, 6)),
      ## C[0,1]: result[b,0,c] from X[b,1,c]
      slice(c(1, 3), c(2, 4), c(5, 7), c(6, 8)),
      ## C[1,1]: result[b,1,c] from X[b,1,c]
      slice(c(3, 3), c(4, 4), c(7, 7), c(8, 8))))
})

## -- TestBackends::test_concatenate_nd ---------------------------------------

## @cvxpy test_python_backends.py::TestBackends::test_concatenate_nd
test_that("COO backend N-D: concatenate two (2,2,2) variables along each axis", {
  ## upstream's get_expected_matrix: row `pos` has its one in column
  ## variable_indices[pos]
  expected <- function(variable_indices) {
    A <- matrix(0, 16L, 16L)
    A[cbind(1:16, variable_indices + 1L)] <- 1
    A
  }
  expect_coo_case_block(.coo_nd_case("TestBackends/test_concatenate_nd/axis0"),
    expected(c(0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15)))
  expect_coo_case_block(.coo_nd_case("TestBackends/test_concatenate_nd/axis1"),
    expected(c(0, 1, 2, 3, 8, 9, 10, 11, 4, 5, 6, 7, 12, 13, 14, 15)))
  expect_coo_case_block(.coo_nd_case("TestBackends/test_concatenate_nd/axis2"),
    expected(0:15))
  ## CVXPY 1.9.4 (#3582): without an axis, NumPy flattens each argument in
  ## 'C' order first; the rows of each argument are in 'F' order.
  expect_coo_case_block(.coo_nd_case("TestBackends/test_concatenate_nd/axisNone"),
    expected(c(0, 4, 2, 6, 1, 5, 3, 7, 8, 12, 10, 14, 9, 13, 11, 15)))
})

## -- TestCooBackend, the test that needs get_constant_data -------------------

## @cvxpy test_python_backends.py::TestCooBackend::test_get_constant_data_shape_for_broadcast_param
test_that("COO backend N-D: get_constant_data of a broadcast parameter has matrix shape", {
  ## B, m, k, n = 2, 3, 4, 5; the lhs of P @ X is broadcast_to(P, (B, m, k))
  m <- 3; k <- 4
  case <- .coo_nd_case("TestCooBackend/test_get_constant_data_shape_for_broadcast_param")
  expect_identical(case$lin_ops[[1L]]$type, "broadcast_to")
  be <- coo_fixture_backend(case)
  got <- coo_fixture_constant_data(case, target_shape = c(m, k))
  expect_false(got$is_param_free)
  expect_identical(got$kind, "by_param")
  expect_identical(names(got$tensors), names(be$param_to_size))
  for (id in names(got$tensors)) {
    tensor <- got$tensors[[id]]
    expect_identical(tensor$m, m)
    expect_identical(tensor$n, k)
    expect_identical(length(tensor$data), as.integer(m * k))
    ## each parameter index appears once: no duplication by the broadcast
    expect_identical(length(unique(tensor$param_idx)), be$param_to_size[[id]])
    ## and the tensor is CVXPY's
    expect_coo_tensor_equal(tensor, coo_function_value(case$constant_data$tensors[[id]]),
                            label = paste0("get_constant_data, parameter ", id))
  }
  ## without a target shape the data stays a column, repeated by the broadcast
  column <- coo_fixture_constant_data(case)
  expect_identical(c(column$tensors[[1L]]$m, column$tensors[[1L]]$n), c(24, 1))
  expect_identical(length(column$tensors[[1L]]$data), 24L)
})

## -- N-D branches the upstream operator tests do not reach -------------------

## @cvxpy NONE
test_that("COO backend N-D: branches outside upstream's operator tests match CVXPY", {
  cases <- .coo_nd_doc("nd_operators")$cases
  extra <- cases[startsWith(names(cases), "extra/")]
  expect_gt(length(extra), 30L)
  for (case in extra) expect_coo_fixture(case)
})

## @cvxpy NONE
test_that("COO backend N-D: trees on which CVXPY raises stop here too", {
  cases <- .coo_nd_doc("nd_operators")$cases
  err <- cases[startsWith(names(cases), "error/")]
  expect_identical(length(err), 3L)
  messages <- c(
    "error/sum_entries/3d_all_axes" = "covers every dimension",
    "error/mul/batch_varying_const_expression" = "Batch-varying constants must be non-parametric",
    "error/rmul/batch_varying_const_expression" = "Batch-varying constants must be non-parametric")
  for (name in names(err)) {
    expect_error(coo_fixture_build(err[[name]]), messages[[name]], fixed = TRUE, label = name)
  }
})

## -- test_nd_matmul.py -------------------------------------------------------

## @cvxpy test_nd_matmul.py::TestNDMatmul::test_2d_const_3d_var
test_that("COO backend N-D matmul: (m,k) @ (B,k,n)", {
  .nd_matmul("TestNDMatmul/test_2d_const_3d_var")
})

## @cvxpy test_nd_matmul.py::TestNDMatmul::test_2d_const_4d_var
test_that("COO backend N-D matmul: (m,k) @ (B1,B2,k,n)", {
  .nd_matmul("TestNDMatmul/test_2d_const_4d_var")
})

## @cvxpy test_nd_matmul.py::TestNDMatmul::test_2d_const_5d_var
test_that("COO backend N-D matmul: (m,k) @ (B1,B2,B3,k,n)", {
  .nd_matmul("TestNDMatmul/test_2d_const_5d_var")
})

## @cvxpy test_nd_matmul.py::TestNDMatmul::test_batch_varying_const
test_that("COO backend N-D matmul: batch-varying constant (B,m,k) @ (B,k,n)", {
  .nd_matmul("TestNDMatmul/test_batch_varying_const")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_2d_param_3d_var
test_that("COO backend N-D matmul: parameter (m,k) @ (B,k,n)", {
  .nd_matmul("TestNDMatmulParametric/test_parametric_2d_param_3d_var")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_reoptimization
test_that("COO backend N-D matmul: the problem of the reoptimization test", {
  ## upstream solves twice with two parameter values; the tensor is built once
  .nd_matmul("TestNDMatmulParametric/test_parametric_reoptimization")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_achieves_target
test_that("COO backend N-D matmul: parameter with an achievable target", {
  .nd_matmul("TestNDMatmulParametric/test_parametric_achieves_target")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_trivial_batch_param
test_that("COO backend N-D matmul: parameter (1,m,k) @ (1,k,n)", {
  .nd_matmul("TestNDMatmulParametric/test_parametric_trivial_batch_param")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_batch_varying_param
test_that("COO backend N-D matmul: batch-varying parameter (B,m,k) @ (B,k,n)", {
  ## both shape sets of upstream's parametrization
  expect_identical(
    .nd_matmul("TestNDMatmulParametric/test_parametric_batch_varying_param"), 4L)
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_expression_batch_varying
test_that("COO backend N-D matmul: (2 * P) @ X with a batch-varying parameter", {
  .nd_matmul("TestNDMatmulParametric/test_parametric_expression_batch_varying")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulParametric::test_parametric_sum_batch_varying
test_that("COO backend N-D matmul: (P + Q) @ X with batch-varying parameters", {
  .nd_matmul("TestNDMatmulParametric/test_parametric_sum_batch_varying")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulBroadcasting::test_broadcast_const_batch_1
test_that("COO backend N-D matmul: (1,m,k) @ (B,k,n) broadcasts the constant", {
  .nd_matmul("TestNDMatmulBroadcasting/test_broadcast_const_batch_1")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulBroadcasting::test_broadcast_var_batch_1
test_that("COO backend N-D matmul: (B,m,k) @ (1,k,n) broadcasts the variable", {
  .nd_matmul("TestNDMatmulBroadcasting/test_broadcast_var_batch_1")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulBroadcasting::test_broadcast_both_batch_dims
test_that("COO backend N-D matmul: (B1,1,m,k) @ (1,B2,k,n)", {
  .nd_matmul("TestNDMatmulBroadcasting/test_broadcast_both_batch_dims")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulBroadcasting::test_broadcast_with_parameter
test_that("COO backend N-D matmul: parameter (1,m,k) @ (B,k,n)", {
  .nd_matmul("TestNDMatmulBroadcasting/test_broadcast_with_parameter")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulEdgeCases::test_batch_size_one
test_that("COO backend N-D matmul: batch of one", {
  .nd_matmul("TestNDMatmulEdgeCases/test_batch_size_one")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulEdgeCases::test_non_square_matrices
test_that("COO backend N-D matmul: non-square constant", {
  .nd_matmul("TestNDMatmulEdgeCases/test_non_square_matrices")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulEdgeCases::test_single_element_last_dim
test_that("COO backend N-D matmul: n = 1", {
  .nd_matmul("TestNDMatmulEdgeCases/test_single_element_last_dim")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulEdgeCases::test_single_element_inner_dim
test_that("COO backend N-D matmul: k = 1", {
  .nd_matmul("TestNDMatmulEdgeCases/test_single_element_inner_dim")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulEdgeCases::test_large_batch_dimension
test_that("COO backend N-D matmul: batch of ten", {
  .nd_matmul("TestNDMatmulEdgeCases/test_large_batch_dimension")
})

## @cvxpy test_nd_matmul.py::TestNDMatmulEdgeCases::test_batch_varying_with_batch_one
test_that("COO backend N-D matmul: batch-varying constant with a batch of one", {
  .nd_matmul("TestNDMatmulEdgeCases/test_batch_varying_with_batch_one")
})

## @cvxpy test_nd_matmul.py::TestNDRmul::test_3d_var_2d_const
test_that("COO backend N-D rmul: (B,m,k) @ (k,n)", {
  .nd_matmul("TestNDRmul/test_3d_var_2d_const")
})

## @cvxpy test_nd_matmul.py::TestNDRmul::test_4d_var_2d_const
test_that("COO backend N-D rmul: (B1,B2,m,k) @ (k,n)", {
  .nd_matmul("TestNDRmul/test_4d_var_2d_const")
})

## @cvxpy test_nd_matmul.py::TestNDRmul::test_batch_varying_const
test_that("COO backend N-D rmul: batch-varying constant (B,m,k) @ (B,k,n)", {
  .nd_matmul("TestNDRmul/test_batch_varying_const")
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_3d_var_2d_param
test_that("COO backend N-D rmul: (B,m,k) @ parameter (k,n)", {
  .nd_matmul("TestNDRmulParametric/test_parametric_3d_var_2d_param")
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_reoptimization
test_that("COO backend N-D rmul: the problem of the reoptimization test", {
  .nd_matmul("TestNDRmulParametric/test_parametric_reoptimization")
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_achieves_target
test_that("COO backend N-D rmul: parameter with an achievable target", {
  .nd_matmul("TestNDRmulParametric/test_parametric_achieves_target")
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_trivial_batch_param
test_that("COO backend N-D rmul: (1,m,k) @ parameter (1,k,n)", {
  .nd_matmul("TestNDRmulParametric/test_parametric_trivial_batch_param")
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_batch_varying_param
test_that("COO backend N-D rmul: (B,m,k) @ batch-varying parameter (B,k,n)", {
  expect_identical(
    .nd_matmul("TestNDRmulParametric/test_parametric_batch_varying_param"), 4L)
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_expression_batch_varying
test_that("COO backend N-D rmul: X @ (2 * P) with a batch-varying parameter", {
  .nd_matmul("TestNDRmulParametric/test_parametric_expression_batch_varying")
})

## @cvxpy test_nd_matmul.py::TestNDRmulParametric::test_parametric_sum_batch_varying
test_that("COO backend N-D rmul: X @ (P + Q) with batch-varying parameters", {
  .nd_matmul("TestNDRmulParametric/test_parametric_sum_batch_varying")
})

## @cvxpy test_nd_matmul.py::TestNDRmulBroadcasting::test_broadcast_const_batch_1
test_that("COO backend N-D rmul: (B,m,k) @ (1,k,n) broadcasts the constant", {
  .nd_matmul("TestNDRmulBroadcasting/test_broadcast_const_batch_1")
})

## @cvxpy test_nd_matmul.py::TestNDRmulBroadcasting::test_broadcast_both_batch_dims
test_that("COO backend N-D rmul: (B1,1,m,k) @ (1,B2,k,n)", {
  .nd_matmul("TestNDRmulBroadcasting/test_broadcast_both_batch_dims")
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_batch_size_one
test_that("COO backend N-D rmul: batch of one", {
  .nd_matmul("TestNDRmulEdgeCases/test_batch_size_one")
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_n_equals_1
test_that("COO backend N-D rmul: n = 1", {
  .nd_matmul("TestNDRmulEdgeCases/test_n_equals_1")
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_m_equals_1
test_that("COO backend N-D rmul: m = 1", {
  .nd_matmul("TestNDRmulEdgeCases/test_m_equals_1")
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_k_equals_1
test_that("COO backend N-D rmul: k = 1", {
  .nd_matmul("TestNDRmulEdgeCases/test_k_equals_1")
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_large_batch_dimension
test_that("COO backend N-D rmul: batch of ten", {
  .nd_matmul("TestNDRmulEdgeCases/test_large_batch_dimension")
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_1d_operand_batched
test_that("COO backend N-D matmul: a 1-D operand against a batched one", {
  ## the six problems upstream solves: a 1-D constant, variable and
  ## parameter, on either side of a (2,3,4) operand. The assertions on
  ## expression shapes and values in that test are about atoms, not about a
  ## backend.
  expect_identical(.nd_matmul("TestNDRmulEdgeCases/test_1d_operand_batched"), 12L)
})

## @cvxpy test_nd_matmul.py::TestNDRmulEdgeCases::test_1d_var_1d_const
test_that("COO backend N-D matmul: 1-D variable @ 1-D constant is a scalar", {
  .nd_matmul("TestNDRmulEdgeCases/test_1d_var_1d_const")
})

## -- TestTransformedParameterReshape, the N-D tests --------------------------

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_indexed_nd_parameter
test_that("COO backend N-D: an indexed N-D parameter, A_d[0] @ x", {
  expect_coo_nd_problem("TestTransformedParameterReshape/test_indexed_nd_parameter")
})

## @cvxpy test_python_backends.py::TestTransformedParameterReshape::test_issue_3092_nd_parameter_dynamics
test_that("COO backend N-D: issue 3092, N-D parameters indexed in a dynamics loop", {
  expect_coo_nd_problem(
    "TestTransformedParameterReshape/test_issue_3092_nd_parameter_dynamics")
})
