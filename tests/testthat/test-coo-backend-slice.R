## Stage 1 of the COO canonicalization backend port (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md section 8): the functions a
## parameter-times-variable product needs. The upstream test classes
## (test_python_backends.py) arrive with stages 2 to 6; these tests check the
## slice against cvxcore on hand-built LinOp trees.

## The COO entry is called through coo_build_tensor() (helper-coo-fixtures.R).
.coo_tensor_for_test <- coo_build_tensor

## P %*% x + b - y with P an m x k Parameter (id 1), x (id 2), y (id 3)
.coo_slice_fixture <- function(m, k) {
  P <- create_param(c(m, k), 1L)
  x <- create_var(c(k, 1L), 2L)
  y <- create_var(c(m, 1L), 3L)
  b <- create_const(matrix(c(1.5, 0, -2)[seq_len(m) %% 3L + 1L], m, 1L), c(m, 1L))
  list(linOps = list(sum_expr_linop(list(mul_expr_linop(P, x, c(m, 1L)), b,
                                         neg_expr_linop(y)))),
       id_to_col = c("2" = 0L, "3" = k),
       var_length = k + m,
       param_to_size = list("-1" = 1L, "1" = m * k),
       param_id_map = list("1" = 0L, "-1" = m * k))
}

## @cvxpy NONE
test_that("COO slice: parameter times variable matches cvxcore", {
  for (dims in list(c(3L, 3L), c(2L, 5L), c(4L, 1L), c(7L, 4L))) {
    fx <- .coo_slice_fixture(dims[1L], dims[2L])
    ref <- get_problem_matrix_tensor(fx$linOps, fx$id_to_col, fx$var_length,
                                     fx$param_to_size, fx$param_id_map)
    got <- .coo_tensor_for_test(fx$linOps, fx$id_to_col, fx$var_length,
                                fx$param_to_size, fx$param_id_map)$mat
    expect_identical(dim(got), dim(ref))
    expect_equal(max(abs(got - ref)), 0)
    ## dense constants drop exact zeros (coo_backend.py:1628-1630)
    expect_true(all(got@x != 0))
  }
})

## @cvxpy NONE
test_that("COO slice: several LinOps are offset by rows, order C flattens by row", {
  fx <- .coo_slice_fixture(3L, 2L)
  obj <- sum_expr_linop(list(create_const(0, c(1L, 1L)), create_var(c(1L, 1L), 4L)))
  linOps <- c(fx$linOps, list(obj))
  id_to_col <- c(fx$id_to_col, "4" = 5L)
  ref <- get_problem_matrix_tensor(linOps, id_to_col, 6L, fx$param_to_size,
                                   fx$param_id_map)
  got <- .coo_tensor_for_test(linOps, id_to_col, 6L, fx$param_to_size, fx$param_id_map)
  expect_equal(max(abs(got$mat - ref)), 0)

  ## base.py:261-266: 'F' is col * rows + row, 'C' is col + row * cols
  got_c <- .coo_tensor_for_test(linOps, id_to_col, 6L, fx$param_to_size,
                                fx$param_id_map, order = "C")$tens
  rows <- 4L; cols <- 7L
  f_row <- got$tens$I %% rows; f_col <- got$tens$I %/% rows
  expect_identical(got_c$I, as.integer(f_col + f_row * cols))
  expect_identical(got_c$V, got$tens$V)
  expect_identical(got_c$J, got$tens$J)
})

## @cvxpy NONE
test_that("COO slice: errors", {
  fx <- .coo_slice_fixture(3L, 2L)
  ## base.py:268
  expect_error(.coo_tensor_for_test(fx$linOps, fx$id_to_col, fx$var_length,
                                    fx$param_to_size, fx$param_id_map, order = "X"),
               "order must be 'F' or 'C'")
  ## a parameter id missing from param_to_size raises, as upstream's KeyError
  expect_error(.coo_tensor_for_test(fx$linOps, fx$id_to_col, fx$var_length,
                                    list("-1" = 1L), list("-1" = 0L)),
               "not in param_to_size")
  ## a variable id missing from id_to_col
  expect_error(.coo_tensor_for_test(fx$linOps, c("2" = 0L), fx$var_length,
                                    fx$param_to_size, fx$param_id_map),
               "not in id_to_col")
  ## base.py:207: an empty list of LinOps
  expect_error(.coo_tensor_for_test(list(), fx$id_to_col, fx$var_length,
                                    fx$param_to_size, fx$param_id_map),
               "Cannot combine empty list of tensors")
  ## (stage 1 also checked that operators outside the slice stopped with
  ## "not ported yet"; every operator is ported since stage 5,
  ## test-coo-backend-operators.R)
})
