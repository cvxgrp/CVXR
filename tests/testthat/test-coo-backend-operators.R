## Stage 5 of the COO canonicalization backend port (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md sections 3.1, 3.3, 7.4): the
## tree walk and every backend operator.
##
## Upstream's TestBackends and TestParametrizedBackends
## (test_python_backends.py:192-2186) call one operator on a view, with LinOps
## that carry only the fields that operator reads. The C++ dispatch is a
## switch on the node type, so here every node is complete and the tree goes
## through the production entry. The trees are those of the fixture group
## "operators" (scripts/dump_coo_fixtures.py, group_operators), each checked
## twice: against upstream's literal expectation, and against the matrix
## CVXPY 1.9.4's own COO backend returned for the same tree.
##
## Adaptations, each from mapping note 7.4:
##   * the "view is edited in place" equalities are dropped (a C++ operator
##     takes its view by value);
##   * where a test leaves param_size_plus_one or var_length inconsistent
##     with its maps, the consistent value is used;
##   * upstream casts get_tensor_representation() to a dense matrix over the
##     variable columns; here that is the constant slice [A b] of the
##     assembled tensor, and the test also checks that nothing lies outside
##     the expected block.

.coo_ops_env <- new.env(parent = emptyenv())
.coo_op_case <- function(name) {
  if (is.null(.coo_ops_env$doc)) .coo_ops_env$doc <- coo_fixture_read("operators")
  case <- .coo_ops_env$doc$cases[[name]]
  if (is.null(case)) cli::cli_abort("No operator fixture named {.val {name}}.")
  case
}

## A row-major literal, as upstream writes its expected arrays.
.rows <- function(..., ncol) matrix(as.numeric(c(...)), ncol = ncol, byrow = TRUE)

## TestBackends: the tensor has entries only in the constant slice, where the
## leading columns are `expected`.
expect_coo_operator <- function(name, expected) {
  case <- .coo_op_case(name)
  expect_coo_fixture(case)
  be <- coo_fixture_backend(case)
  mat <- coo_fixture_build(case)
  ab <- coo_param_slice(mat, be$param_to_col[["-1"]], be$var_length)
  testthat::expect_identical(nrow(ab), nrow(expected), label = paste0(name, ": rows"))
  testthat::expect_identical(ab[, seq_len(ncol(expected)), drop = FALSE], expected,
                             label = name)
  testthat::expect_identical(sum(abs(mat)), sum(abs(expected)),
                             label = paste0(name, ": nothing outside the block"))
  invisible(mat)
}

## TestParametrizedBackends: get_param_slice(k).toarray()[:, :-1] for each k.
expect_coo_param_slices <- function(name, slices) {
  case <- .coo_op_case(name)
  expect_coo_fixture(case)
  be <- coo_fixture_backend(case)
  mat <- coo_fixture_build(case)
  for (k in seq_along(slices)) {
    ab <- coo_param_slice(mat, k - 1L, be$var_length)
    testthat::expect_identical(ab[, -ncol(ab), drop = FALSE], slices[[k]],
                               label = paste0(name, ": slice ", k - 1L))
  }
  invisible(mat)
}

## Single-entry slices: a matrix of zeros with the given (row, col, value)
## triples, 1-based.
.entries <- function(nrow, ncol, ...) {
  m <- matrix(0, nrow, ncol)
  e <- list(...)
  for (x in e) m[x[1L], x[2L]] <- x[3L]
  m
}

## @cvxpy test_python_backends.py::test_build_matrix_order
test_that("COO backend: build_matrix respects the order argument", {
  ## a variable of shape (2,): entries (row 0, col 0) and (row 1, col 1) of a
  ## 2 x 3 tensor slice
  lin <- create_var(2L, 1L)
  run <- function(order) {
    coo_build_tensor(list(lin), c("1" = 0L), 2L, list("-1" = 1L), list("-1" = 0L),
                     order = order)$mat
  }
  f_result <- run("F")
  c_result <- run("C")
  expect_identical(dim(f_result), c(6L, 1L))
  expect_identical(dim(c_result), c(6L, 1L))
  ## F order: flat_row = col * num_rows + row; C order: col + row * num_cols
  expect_identical(as.numeric(f_result[, 1L]), c(1, 0, 0, 1, 0, 0))
  expect_identical(as.numeric(c_result[, 1L]), c(1, 0, 0, 0, 1, 0))
  expect_error(run("INVALID"), "order must be 'F' or 'C'")
})

## @cvxpy test_python_backends.py::test_deduplicate_parametric_entries
test_that("COO backend: _deduplicate_parametric_entries", {
  ## collapse identical copies, but reject different coefficients
  res <- .coo_test_deduplicate_parametric_entries(c(1, 1, 2), c(0, 0, 1), c(0, 0, 1), 2)
  expect_identical(res$data, c(1, 2))
  expect_identical(res$param_idx, c(0, 1))
  expect_identical(res$positions, c(0, 1))
  expect_error(.coo_test_deduplicate_parametric_entries(c(1, 2), c(0, 0), c(0, 0), 1),
               "different coefficients")
})

## @cvxpy test_python_backends.py::TestBackends::test_mapping
test_that("COO backend: an unknown LinOp type stops", {
  ## upstream: get_func("sum") is callable, get_func("notafunc") raises
  x <- create_var(c(2L, 2L), 1L)
  args <- list(c("1" = 0L), 4L, list("-1" = 1L), list("-1" = 0L))
  ok <- do.call(coo_build_tensor, c(list(list(LinOp_R(LINOP_SUM, c(2L, 2L), list(x)))), args))
  expect_identical(dim(ok$mat), c(20L, 1L))
  ## no such name in R's type table ...
  expect_error(do.call(coo_build_tensor,
                       c(list(list(LinOp_R("notafunc", c(2L, 2L), list(x)))), args)))
  ## ... and a type the C++ dispatch has no function for
  expect_error(do.call(coo_build_tensor,
                       c(list(list(LinOp_R("no_op", c(2L, 2L), list(x)))), args)),
               "unknown LinOp type")
})

## @cvxpy test_python_backends.py::TestBackends::test_neg
test_that("COO backend: neg", {
  expect_coo_operator("TestBackends/test_neg", -diag(4))
})

## @cvxpy test_python_backends.py::TestBackends::test_transpose
test_that("COO backend: transpose", {
  expect_coo_operator("TestBackends/test_transpose",
                      .rows(1, 0, 0, 0,  0, 0, 1, 0,  0, 1, 0, 0,  0, 0, 0, 1, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_upper_tri
test_that("COO backend: upper_tri", {
  expect_coo_operator("TestBackends/test_upper_tri", .rows(0, 0, 1, 0, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_index
test_that("COO backend: index", {
  expect_coo_operator("TestBackends/test_index/2d", .rows(1, 0, 0, 0,  0, 1, 0, 0, ncol = 4L))
  ## a single slice for a 2-D argument selects rows of A directly
  expect_coo_operator("TestBackends/test_index/1d", .rows(1, 0, 0, 0, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_diag_mat
test_that("COO backend: diag_mat", {
  expect_coo_operator("TestBackends/test_diag_mat", .rows(1, 0, 0, 0,  0, 0, 0, 1, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_diag_mat_with_offset
test_that("COO backend: diag_mat with offset", {
  expect_coo_operator("TestBackends/test_diag_mat_with_offset", .rows(0, 0, 1, 0, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_diag_vec
test_that("COO backend: diag_vec", {
  expect_coo_operator("TestBackends/test_diag_vec",
                      .rows(1, 0,  0, 0,  0, 0,  0, 1, ncol = 2L))
})

## @cvxpy test_python_backends.py::TestBackends::test_diag_vec_with_offset
test_that("COO backend: diag_vec with offset", {
  expect_coo_operator("TestBackends/test_diag_vec_with_offset",
                      .rows(0, 0,  0, 0,  0, 0,  1, 0,  0, 0,  0, 0,  0, 0,  0, 1,  0, 0,
                            ncol = 2L))
})

## @cvxpy test_python_backends.py::TestBackends::test_sum_entries
test_that("COO backend: sum_entries", {
  expect_coo_operator("TestBackends/test_sum_entries", .rows(1, 1, ncol = 2L))
})

## @cvxpy test_python_backends.py::TestBackends::test_promote
test_that("COO backend: promote", {
  expect_coo_operator("TestBackends/test_promote", .rows(1, 1, 1, ncol = 1L))
})

## @cvxpy test_python_backends.py::TestBackends::test_broadcast_to_rows
test_that("COO backend: broadcast_to along rows", {
  expect_coo_operator("TestBackends/test_broadcast_to_rows",
                      .rows(1, 0, 0,  1, 0, 0,  0, 1, 0,  0, 1, 0,  0, 0, 1,  0, 0, 1,
                            ncol = 3L))
})

## @cvxpy test_python_backends.py::TestBackends::test_broadcast_to_cols
test_that("COO backend: broadcast_to along columns", {
  expect_coo_operator("TestBackends/test_broadcast_to_cols",
                      .rows(1, 0,  0, 1,  1, 0,  0, 1,  1, 0,  0, 1, ncol = 2L))
})

## @cvxpy test_python_backends.py::TestBackends::test_hstack
test_that("COO backend: hstack", {
  expect_coo_operator("TestBackends/test_hstack", diag(2))
})

## @cvxpy test_python_backends.py::TestBackends::test_vstack
test_that("COO backend: vstack", {
  expect_coo_operator("TestBackends/test_vstack",
                      .rows(1, 0, 0, 0,  0, 0, 1, 0,  0, 1, 0, 0,  0, 0, 0, 1, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_concatenate
test_that("COO backend: concatenate", {
  expect_coo_operator("TestBackends/test_concatenate/axis1", diag(4))
  expect_coo_operator("TestBackends/test_concatenate/axis0",
                      .rows(1, 0, 0, 0,  0, 0, 1, 0,  0, 1, 0, 0,  0, 0, 0, 1, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_mul
test_that("COO backend: mul by a constant", {
  expect_coo_operator("TestBackends/test_mul",
                      .rows(1, 2, 0, 0,  3, 4, 0, 0,  0, 0, 1, 2,  0, 0, 3, 4, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_rmul
test_that("COO backend: rmul by a 1-D constant", {
  expect_coo_operator("TestBackends/test_rmul", .rows(1, 0, 2, 0,  0, 1, 0, 2, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_mul_elementwise
test_that("COO backend: mul_elem", {
  expect_coo_operator("TestBackends/test_mul_elementwise", .rows(2, 0,  0, 3, ncol = 2L))
})

## @cvxpy test_python_backends.py::TestBackends::test_div
test_that("COO backend: div", {
  expect_coo_operator("TestBackends/test_div", diag(c(1, 1 / 3, 1 / 2, 1 / 4)))
})

## @cvxpy test_python_backends.py::TestBackends::test_trace
test_that("COO backend: trace", {
  expect_coo_operator("TestBackends/test_trace", .rows(1, 0, 0, 1, ncol = 4L))
})

## @cvxpy test_python_backends.py::TestBackends::test_conv
test_that("COO backend: conv", {
  expect_coo_operator("TestBackends/test_conv",
                      .rows(1, 0, 0,  2, 1, 0,  3, 2, 1,  0, 3, 2,  0, 0, 3, ncol = 3L))
})

.kron_expected <- .rows(1, 0, 0, 0,  0, 1, 0, 0,  2, 0, 0, 0,  0, 2, 0, 0,
                        0, 0, 1, 0,  0, 0, 0, 1,  0, 0, 2, 0,  0, 0, 0, 2, ncol = 4L)

## @cvxpy test_python_backends.py::TestBackends::test_kron_r
test_that("COO backend: kron_r", {
  expect_coo_operator("TestBackends/test_kron_r", .kron_expected)
})

## @cvxpy test_python_backends.py::TestBackends::test_kron_l
test_that("COO backend: kron_l", {
  expect_coo_operator("TestBackends/test_kron_l", .kron_expected)
})

## @cvxpy test_python_backends.py::TestBackends::test_get_kron_row_indices
test_that("COO backend: _get_kron_row_indices", {
  expect_identical(.coo_test_get_kron_row_indices(c(2, 2), c(2, 1)), as.numeric(0:7))
  expect_identical(.coo_test_get_kron_row_indices(c(2, 1), c(2, 2)),
                   c(0, 1, 4, 5, 2, 3, 6, 7))
  expect_identical(.coo_test_get_kron_row_indices(c(1, 2), c(3, 2)), as.numeric(0:11))
  expect_identical(.coo_test_get_kron_row_indices(c(3, 2), c(1, 2)),
                   c(0, 2, 4, 1, 3, 5, 6, 8, 10, 7, 9, 11))
  expect_identical(.coo_test_get_kron_row_indices(c(2, 2), c(2, 2)),
                   c(0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_diag_vec
test_that("COO backend: diag_vec of a parametrized expression", {
  expect_coo_param_slices("TestParametrizedBackends/test_parametrized_diag_vec",
                          list(.entries(4L, 2L, c(1, 1, 1)), .entries(4L, 2L, c(4, 2, 1))))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_diag_vec_with_offset
test_that("COO backend: diag_vec with offset of a parametrized expression", {
  expect_coo_param_slices("TestParametrizedBackends/test_parametrized_diag_vec_with_offset",
                          list(.entries(9L, 2L, c(4, 1, 1)), .entries(9L, 2L, c(8, 2, 1))))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_sum_entries
test_that("COO backend: sum_entries of a parametrized expression", {
  expect_coo_param_slices("TestParametrizedBackends/test_parametrized_sum_entries",
                          list(.rows(1, 0, ncol = 2L), .rows(0, 1, ncol = 2L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_mul
test_that("COO backend: mul by a parameter", {
  expect_coo_param_slices(
    "TestParametrizedBackends/test_parametrized_mul",
    list(.rows(1, 0, 0, 0,  0, 0, 0, 0,  0, 0, 1, 0,  0, 0, 0, 0, ncol = 4L),
         .rows(0, 0, 0, 0,  1, 0, 0, 0,  0, 0, 0, 0,  0, 0, 1, 0, ncol = 4L),
         .rows(0, 1, 0, 0,  0, 0, 0, 0,  0, 0, 0, 1,  0, 0, 0, 0, ncol = 4L),
         .rows(0, 0, 0, 0,  0, 1, 0, 0,  0, 0, 0, 0,  0, 0, 0, 1, ncol = 4L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_rhs_mul
test_that("COO backend: constant mul of a parametrized expression", {
  expect_coo_param_slices(
    "TestParametrizedBackends/test_parametrized_rhs_mul",
    list(.rows(1, 0, 0, 0,  3, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0, ncol = 4L),
         .rows(0, 2, 0, 0,  0, 4, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0, ncol = 4L),
         .rows(0, 0, 0, 0,  0, 0, 0, 0,  0, 0, 1, 0,  0, 0, 3, 0, ncol = 4L),
         .rows(0, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 2,  0, 0, 0, 4, ncol = 4L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_rmul
test_that("COO backend: rmul by a 1-D parameter", {
  expect_coo_param_slices("TestParametrizedBackends/test_parametrized_rmul",
                          list(.rows(1, 0, 0, 0,  0, 1, 0, 0, ncol = 4L),
                               .rows(0, 0, 1, 0,  0, 0, 0, 1, ncol = 4L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_rhs_rmul
test_that("COO backend: constant rmul of a parametrized expression", {
  expect_coo_param_slices(
    "TestParametrizedBackends/test_parametrized_rhs_rmul",
    list(.rows(1, 0, 0, 0,  0, 0, 0, 0,  2, 0, 0, 0,  0, 0, 0, 0, ncol = 4L),
         .rows(0, 0, 0, 0,  0, 1, 0, 0,  0, 0, 0, 0,  0, 2, 0, 0, ncol = 4L),
         .rows(0, 0, 3, 0,  0, 0, 0, 0,  0, 0, 4, 0,  0, 0, 0, 0, ncol = 4L),
         .rows(0, 0, 0, 0,  0, 0, 0, 3,  0, 0, 0, 0,  0, 0, 0, 4, ncol = 4L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_mul_elementwise_parametrized
test_that("COO backend: mul_elem by a parameter", {
  expect_coo_param_slices("TestParametrizedBackends/test_mul_elementwise_parametrized",
                          list(.rows(1, 0,  0, 0, ncol = 2L), .rows(0, 0,  0, 1, ncol = 2L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_div
test_that("COO backend: div of a parametrized expression", {
  expect_coo_param_slices(
    "TestParametrizedBackends/test_parametrized_div",
    list(.entries(4L, 4L, c(1, 1, 1)), .entries(4L, 4L, c(2, 2, 1 / 3)),
         .entries(4L, 4L, c(3, 3, 1 / 2)), .entries(4L, 4L, c(4, 4, 1 / 4))))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_parametrized_trace
test_that("COO backend: trace of a parametrized expression", {
  expect_coo_param_slices(
    "TestParametrizedBackends/test_parametrized_trace",
    list(.rows(1, 0, 0, 0, ncol = 4L), .rows(0, 0, 0, 0, ncol = 4L),
         .rows(0, 0, 0, 0, ncol = 4L), .rows(0, 0, 0, 1, ncol = 4L)))
})

## @cvxpy test_python_backends.py::TestParametrizedBackends::test_mul_1d_param_1d_var
test_that("COO backend: 1-D parameter times 1-D variable is a scalar", {
  ## a 1-D parameter is a row (1, n), not a column: every entry is in the one
  ## output row
  case <- .coo_op_case("TestParametrizedBackends/test_mul_1d_param_1d_var")
  expect_coo_fixture(case)
  be <- coo_fixture_backend(case)
  linOps <- lapply(case$lin_ops, function(node) coo_fixture_runnable(coo_fixture_linop(node)))
  tens <- coo_build_tensor(linOps, be$id_to_col, be$var_length, be$param_to_size,
                           be$param_to_col,
                           param_size_plus_one = be$param_size_plus_one)$tens
  expect_gt(length(tens$V), 0L)
  ## total_rows = 1, so the flattened index is the column
  expect_true(all(tens$I <= be$var_length))
  mat <- coo_fixture_build(case)
  for (k in 0:3) {
    ## parameter element k multiplies x[k]; the parameter starts at column 1
    expect_identical(coo_param_slice(mat, k + 1L, 4L)[1L, ],
                     replace(numeric(5L), k + 1L, 1))
  }
})

## @cvxpy NONE
test_that("COO backend reproduces CVXPY 1.9.4 on the remaining operator branches", {
  ## raw dense and sparse constants, constant and parametric expressions as
  ## operands, axes, steps, offsets, stacks, convolution kernels, Kronecker
  ## products: branches that upstream's operator tests do not reach
  doc <- coo_fixture_read("operators")
  extra <- Filter(function(case) startsWith(case$name, "extra/"), doc$cases)
  expect_identical(length(extra), 73L)
  for (case in extra) expect_coo_fixture(case)
})

## @cvxpy NONE
test_that("COO backend reproduces CVXPY 1.9.4 on whole problems with 0-D, 1-D and N-D nodes", {
  ## the six build_matrix calls of three CVXPY problems (fixture group
  ## "format_probe"), which the stage 2 reader could decode but not run: a
  ## vector variable under a matrix parameter, a batch-varying 3-D parameter,
  ## and constants with index, transpose and an axis sum
  doc <- coo_fixture_read("format_probe")
  expect_identical(length(doc$cases), 6L)
  for (case in doc$cases) expect_coo_fixture(case)
})

## @cvxpy NONE
test_that("COO backend stops where CVXPY raises", {
  doc <- coo_fixture_read("operators")
  errors <- Filter(function(case) !is.null(case$error), doc$cases)
  expect_identical(length(errors), 15L)
  ## upstream's own messages are reproduced
  expected <- c(
    "error/div/explicit_zero" = "Division by zero encountered in divisor (explicit zero)",
    "error/div/implicit_zero" =
      "Division by zero encountered in divisor (sparse with implicit zeros)",
    "error/div/parametrized_divisor" = "div doesn't support parametrized divisor",
    "error/conv/parametrized_kernel" = "conv doesn't support parametrized kernel",
    "error/conv/parametrized_input" = "conv doesn't support parametrized input",
    "error/kron_r/parametrized_input" = "kron doesn't support parametrized input",
    "error/kron_l/parametrized_operand" = "kron doesn't support parametrized operands",
    ## implicit Python errors upstream (IndexError, AxisError, KeyError, a bare
    ## assert): the port stops with its own message (mapping note 5.6)
    "error/sum_entries/all_axes" = "covers every dimension",
    "error/sum_entries/all_axes_1d" = "covers every dimension",
    "error/sum_entries/axis_out_of_range" = "axis 2 is out of bounds for array of dimension 2",
    "error/broadcast_to/mismatch" = "could not be broadcast",
    "error/concatenate/rank_mismatch" = "same number of dimensions",
    "error/mul/both_parametric" = "has no constant slice",
    "error/mul_elem/both_parametric" = "has no constant slice",
    "error/mul/variable_in_data" = "must not contain variables")
  expect_setequal(names(errors), names(expected))
  for (name in names(expected)) {
    expect_error(coo_fixture_build(errors[[name]]), expected[[name]], fixed = TRUE,
                 label = name)
  }
})

## @cvxpy NONE
test_that("COO backend: CVXR's own constructors take the default paths", {
  ## CVXR's LinOps carry no axis data: transpose reverses the axes and
  ## sum_entries sums everything, as upstream does for None
  x <- create_var(c(2L, 3L), 1L)
  args <- list(c("1" = 0L), 6L, list("-1" = 1L), list("-1" = 0L))
  ab <- function(lin) {
    coo_param_slice(do.call(coo_build_tensor, c(list(list(lin)), args))$mat, 0L, 6L)
  }
  tr <- ab(transpose_linop(x))
  perm <- as.integer(t(matrix(1:6, 2L, 3L)))
  expect_identical(tr[, 1:6], diag(6)[perm, ])
  expect_identical(ab(sum_entries_linop(x, c(1L, 1L)))[, 1:6, drop = FALSE], matrix(1, 1L, 6L))
  ## explicit index vectors, 1-based in R: rows 2:1, column 3
  idx <- ab(index_linop(x, c(2L, 1L), list(2:1, 3L)))
  expect_identical(idx[, 1:6], diag(6)[c(6L, 5L), ])
})
