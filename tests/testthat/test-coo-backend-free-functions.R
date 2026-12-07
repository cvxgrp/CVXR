## Stage 3 of the COO canonicalization backend port (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md sections 3.2, 7.4 and 8):
## CooTensor and the free functions of coo_backend.py, called through the
## test entries `.coo_test_*`.
##
## Upstream's TestCooBackend (test_python_backends.py:3048-3440) is ported
## here. Where upstream compares with the SciPy backend's functions, which
## CVXR does not have, the port compares with (a) an oracle written in R from
## the documented formula and (b) the output of CVXPY 1.9.4's own function,
## recorded in fixtures/coo_backend/free_functions.json.
## Helpers: helper-coo-fixtures.R.

## Deterministic test matrices: `count` slices of shape (m, n), about a third
## of the entries zero.
.coo_slices <- function(m, n, count, shift = 0) {
  lapply(seq_len(count), function(p) {
    k <- seq_len(m * n) + 7 * p + shift
    v <- round(sin(1.7 * k), 3)
    v[k %% 3 == 0] <- 0
    matrix(v, m, n)
  })
}

.coo_stack <- function(mats) Matrix::Matrix(do.call(rbind, lapply(mats, as.matrix)), sparse = TRUE)

.coo_dense <- function(t) as.matrix(coo_tensor_stacked(t))

## @cvxpy test_python_backends.py::TestCooBackend::test_coo_tensor_negation
test_that("CooTensor: unary negation", {
  tensor <- coo_tensor(c(1, 2, 3), 0:2, 0:2, c(0, 0, 0), 3, 3, 1)
  negated <- .coo_test_negate(tensor)
  expect_identical(negated$data, c(-1, -2, -3))
  expect_identical(negated$row, tensor$row)
  expect_identical(negated$col, tensor$col)
  ## scale (coo_backend.py:359-369), which negate calls
  expect_identical(.coo_test_scale(tensor, 2.5)$data, c(2.5, 5, 7.5))
})

## @cvxpy test_python_backends.py::TestCooBackend::test_coo_tensor_addition
test_that("CooTensor: addition concatenates entries", {
  t1 <- coo_tensor(c(1, 2), c(0, 1), c(0, 1), c(0, 0), 2, 2, 1)
  t2 <- coo_tensor(c(3, 4), c(0, 1), c(1, 0), c(0, 0), 2, 2, 1)
  result <- .coo_test_add(t1, t2)
  expect_identical(length(result$data), 4L)
  expect_identical(c(result$m, result$n), c(2, 2))
  expect_equal(.coo_dense(result), matrix(c(1, 3, 4, 2), 2, 2, byrow = TRUE),
               ignore_attr = TRUE)
  ## the three shape checks (coo_backend.py:396-401)
  expect_error(.coo_test_add(t1, coo_tensor(1, 0, 0, 0, 3, 2, 1)),
               "Row count mismatch: 2 vs 3", fixed = TRUE)
  expect_error(.coo_test_add(t1, coo_tensor(1, 0, 0, 0, 2, 3, 1)),
               "Column count mismatch: 2 vs 3", fixed = TRUE)
  expect_error(.coo_test_add(t1, coo_tensor(1, 0, 0, 0, 2, 2, 2)),
               "Param size mismatch: 1 vs 2", fixed = TRUE)
})

## @cvxpy test_python_backends.py::TestCooBackend::test_coo_tensor_select_rows
test_that("CooTensor: select_rows selects and reorders rows", {
  tensor <- coo_tensor(c(1, 2, 3), 0:2, 0:2, c(0, 0, 0), 3, 3, 1)
  ## new row 0 <- old row 2, new row 1 <- old row 0
  selected <- .coo_test_select_rows(tensor, c(2, 0))
  expect_identical(selected$m, 2)
  expect_equal(.coo_dense(selected), matrix(c(0, 0, 3, 1, 0, 0), 2, 3, byrow = TRUE),
               ignore_attr = TRUE)
})

## @cvxpy test_python_backends.py::TestCooBackend::test_get_variable_tensor
test_that("CooCanonBackend: get_variable_tensor", {
  outer <- .coo_test_get_variable_tensor(2, 1L)   # a 1-D shape (2,)
  expect_length(outer, 1L)
  expect_identical(outer[[1L]]$variable_id, 1L)    # only in variable with ID 1
  expect_identical(outer[[1L]]$parameter_id, -1L)  # only in parameter slice -1
  tensor <- outer[[1L]]$tensor
  expect_identical(c(tensor$m, tensor$n), c(2, 2))
  expect_equal(.coo_dense(tensor), diag(2), ignore_attr = TRUE)
})

## @cvxpy test_python_backends.py::TestCooBackend::test_get_data_tensor
test_that("CooCanonBackend: get_data_tensor", {
  data <- matrix(c(1, 2, 3, 4), 2, 2, byrow = TRUE)
  lin_vec <- CVXcanon.LinOpVector()
  tmp <- make_vec()
  tree <- build_lin_op_tree(LinOp_R("dense_const", c(2L, 2L), data = data), tmp)
  tmp$push_back(tree)
  lin_vec$push_back(tree)
  outer <- .coo_test_get_data_tensor(lin_vec$getXPtr())
  expect_length(outer, 1L)
  expect_identical(outer[[1L]]$variable_id, -1L)   # only constant variable ID
  expect_identical(outer[[1L]]$parameter_id, -1L)  # only non-parametrized slice
  tensor <- outer[[1L]]$tensor
  expect_identical(c(tensor$m, tensor$n), c(4, 1))
  ## column vector in Fortran order: 1, 3, 2, 4
  expect_equal(.coo_dense(tensor), matrix(c(1, 3, 2, 4), 4, 1), ignore_attr = TRUE)
})

## @cvxpy test_python_backends.py::TestCooBackend::test_kron_eye_l
test_that("_kron_eye_l equals kron(A, I) on every parameter slice", {
  grid <- list(list(c(2, 2), 1), list(c(2, 2), 3), list(c(3, 2), 2), list(c(2, 3), 4))
  for (g in grid) {
    mats <- .coo_slices(g[[1L]][1L], g[[1L]][2L], 2L)
    result <- .coo_test_kron_eye_l(coo_tensor_from_slices(mats), g[[2L]])
    expected <- .coo_stack(lapply(mats, function(m) kronecker(m, diag(g[[2L]]))))
    expect_identical(dim(coo_tensor_stacked(result)), dim(expected))
    expect_equal(.coo_dense(result), as.matrix(expected), ignore_attr = TRUE)
  }
})

## @cvxpy test_python_backends.py::TestCooBackend::test_kron_eye_r
test_that("_kron_eye_r equals kron(I, A) on every parameter slice", {
  grid <- list(list(c(2, 2), 1), list(c(2, 2), 3), list(c(3, 2), 2), list(c(2, 3), 4))
  for (g in grid) {
    mats <- .coo_slices(g[[1L]][1L], g[[1L]][2L], 2L, shift = 3)
    result <- .coo_test_kron_eye_r(coo_tensor_from_slices(mats), g[[2L]])
    expected <- .coo_stack(lapply(mats, function(m) kronecker(diag(g[[2L]]), m)))
    expect_identical(dim(coo_tensor_stacked(result)), dim(expected))
    expect_equal(.coo_dense(result), as.matrix(expected), ignore_attr = TRUE)
  }
})

## @cvxpy test_python_backends.py::TestCooBackend::test_kron_nd_structure_mul
test_that("_kron_nd_structure_mul equals I_n (x) C (x) I_B", {
  grid <- list(list(c(2, 2), 1, 1), list(c(2, 2), 1, 3), list(c(2, 2), 2, 1),
               list(c(2, 2), 2, 3), list(c(3, 2), 1, 4), list(c(3, 2), 3, 2))
  for (g in grid) {
    B <- g[[2L]]; n <- g[[3L]]
    mats <- .coo_slices(g[[1L]][1L], g[[1L]][2L], 2L, shift = 5)
    result <- .coo_test_kron_nd_structure_mul(coo_tensor_from_slices(mats), B, n)
    expected <- .coo_stack(lapply(mats, function(m) kronecker(diag(n), kronecker(m, diag(B)))))
    expect_identical(dim(coo_tensor_stacked(result)), dim(expected))
    expect_equal(.coo_dense(result), as.matrix(expected), ignore_attr = TRUE)
  }
})

## @cvxpy test_python_backends.py::TestCooBackend::test_kron_nd_structure_rmul
test_that("_kron_nd_structure_rmul equals C^T (x) I_{B*m}", {
  grid <- list(list(c(2, 2), 1, 1), list(c(2, 2), 1, 3), list(c(2, 2), 2, 1),
               list(c(2, 2), 2, 3), list(c(3, 2), 1, 4), list(c(3, 2), 3, 2))
  for (g in grid) {
    B <- g[[2L]]; m <- g[[3L]]
    mats <- .coo_slices(g[[1L]][1L], g[[1L]][2L], 2L, shift = 11)
    result <- .coo_test_kron_nd_structure_rmul(coo_tensor_from_slices(mats), B, m)
    expected <- .coo_stack(lapply(mats, function(C) kronecker(t(C), diag(B * m))))
    expect_identical(dim(coo_tensor_stacked(result)), dim(expected))
    expect_equal(.coo_dense(result), as.matrix(expected), ignore_attr = TRUE)
  }
})

## @cvxpy test_python_backends.py::TestCooBackend::test_build_interleaved_mul
test_that("_build_interleaved_mul places C[b, i, r] at the interleaved positions", {
  grid <- list(list(c(2, 3, 4), c(2, 4, 5)), list(c(3, 2, 2), c(3, 2, 3)),
               list(c(2, 2, 3, 4), c(2, 2, 4, 2)))
  for (g in grid) {
    cs <- g[[1L]]; vs <- g[[2L]]
    B <- prod(head(cs, -2L)); m <- cs[length(cs) - 1L]; k <- cs[length(cs)]
    n <- vs[length(vs)]
    const_data <- round(cos(seq_len(prod(cs)) * 0.9), 3)
    result <- .coo_test_build_interleaved_mul(const_data, cs, vs)
    ## Y[b, i, c] = sum_r C[b, i, r] X[b, r, c], vectorized in Fortran order:
    ## M[b + B*i + B*m*c, b + B*r + B*k*c] = C[b, i, r]
    C <- array(const_data, c(B, m, k))
    expected <- matrix(0, B * m * n, B * k * n)
    for (b in seq_len(B)) for (i in seq_len(m)) for (r in seq_len(k)) for (c in seq_len(n)) {
      expected[b + B * (i - 1) + B * m * (c - 1), b + B * (r - 1) + B * k * (c - 1)] <-
        C[b, i, r]
    }
    expect_identical(dim(coo_tensor_stacked(result)), dim(expected))
    expect_equal(.coo_dense(result), expected, ignore_attr = TRUE)
  }
})

## @cvxpy test_python_backends.py::TestCooBackend::test_build_interleaved_rmul
test_that("_build_interleaved_rmul places C[b, r, j] at the interleaved positions", {
  grid <- list(list(c(2, 3, 4), c(2, 4, 5)), list(c(3, 2, 2), c(3, 2, 3)),
               list(c(2, 2, 3, 4), c(2, 2, 4, 2)))
  for (g in grid) {
    vs <- g[[1L]]; cs <- g[[2L]]
    B <- prod(head(cs, -2L)); k <- cs[length(cs) - 1L]; n <- cs[length(cs)]
    m <- vs[length(vs) - 1L]
    const_data <- round(cos(seq_len(prod(cs)) * 1.3), 3)
    result <- .coo_test_build_interleaved_rmul(const_data, cs, vs)
    ## Y[b, i, j] = sum_r X[b, i, r] C[b, r, j], vectorized in Fortran order:
    ## M[b + B*i + B*m*j, b + B*i + B*m*r] = C[b, r, j]
    C <- array(const_data, c(B, k, n))
    expected <- matrix(0, B * m * n, B * m * k)
    for (b in seq_len(B)) for (i in seq_len(m)) for (r in seq_len(k)) for (j in seq_len(n)) {
      expected[b + B * (i - 1) + B * m * (j - 1), b + B * (i - 1) + B * m * (r - 1)] <-
        C[b, r, j]
    }
    expect_identical(dim(coo_tensor_stacked(result)), dim(expected))
    expect_equal(.coo_dense(result), expected, ignore_attr = TRUE)
  }
})

## @cvxpy test_python_backends.py::TestCooBackend::test_coo_reshape_vs_reshape_parametric_constant
test_that("coo_reshape and reshape_parametric_constant keep genuine repeated slices", {
  ## a parametric tensor with duplicated param_idx entries
  tensor <- coo_tensor(c(1, 1, 1, 1), 0:3, c(0, 0, 0, 0), c(0, 0, 1, 1), 4, 1, 2)

  ## coo_reshape: linear index reshaping, preserves all entries
  result_linear <- .coo_test_reshape(tensor, 2, 2)
  expect_identical(length(result_linear$data), 4L)
  expect_identical(result_linear$row, c(0, 1, 0, 1))
  expect_identical(result_linear$col, c(0, 0, 1, 1))

  ## reshape_parametric_constant: entries at distinct positions must be kept
  result_param <- .coo_test_reshape_parametric_constant(tensor, 2, 2)
  expect_identical(length(result_param$data), 4L)
  expect_identical(result_param$row, c(0, 1, 0, 1))
  expect_identical(result_param$col, c(0, 0, 1, 1))
  expect_identical(result_param$param_idx, c(0, 0, 1, 1))
})

## @cvxpy test_python_backends.py::TestCooBackend::test_coo_mul_elem_broadcast_both_constant
test_that("coo_mul_elem: two constants take the broadcast shape (CVXPY issue 3257)", {
  n_t <- 3
  ## lhs: (T, 1) constant with ones; rhs: (T, T) identity
  lhs <- coo_tensor(rep(1, n_t), 0:2, rep(0, n_t), rep(0, n_t), n_t, 1, 1)
  rhs <- coo_tensor(rep(1, n_t), 0:2, 0:2, rep(0, n_t), n_t, n_t, 1)
  result <- .coo_test_mul_elem(lhs, rhs)
  expect_identical(result$m, n_t)
  expect_identical(result$n, n_t)
  expect_equal(.coo_dense(result), diag(n_t), ignore_attr = TRUE)
})

## -- R-side tests with no upstream counterpart ------------------------------

## @cvxpy NONE
test_that("COO free functions reproduce CVXPY 1.9.4 on the recorded cases", {
  doc <- coo_fixture_read("free_functions")
  expect_identical(doc$cvxpy_version, "1.9.4")
  expect_identical(doc$group, "free_functions")
  ## every ported function with a recorded case has a test entry, and every
  ## entry of the table is exercised
  used <- unique(vapply(doc$cases, function(case) case$`function`, ""))
  expect_setequal(used, names(.COO_FREE_FUNCTIONS))
  n_error <- 0L
  for (case in doc$cases) {
    expect_coo_function_case(case)
    if (!is.null(case$error)) n_error <- n_error + 1L
  }
  expect_gt(n_error, 5L)
  expect_gt(length(doc$cases) - n_error, 60L)
})

## @cvxpy NONE
test_that("compute_indptr: stable counting sort and bounds", {
  res <- .coo_test_compute_indptr(c(2, 0, 2, 1, 0), 4)
  expect_identical(res$indptr, c(0, 2, 3, 5, 5))
  expect_identical(res$sort_perm, c(1, 4, 3, 0, 2))
  empty <- .coo_test_compute_indptr(numeric(0), 3)
  expect_identical(empty$indptr, c(0, 0, 0, 0))
  expect_length(empty$sort_perm, 0L)
  expect_error(.coo_test_compute_indptr(c(0, 3), 3), "outside [0, 3)", fixed = TRUE)
  expect_error(.coo_test_compute_indptr(c(0, -1), 3), "outside [0, 3)", fixed = TRUE)
})

## @cvxpy NONE
test_that("to_stacked_sparse: sums duplicates, keeps cancelled sums and stored zeros", {
  ## slice 1 of 2: (1,1) twice, cancelling; slice 0: (0,1) = 2, a stored zero at (0,0)
  tensor <- coo_tensor(c(1, 2, 0, -1), c(1, 0, 0, 1), c(1, 1, 0, 1), c(1, 0, 0, 1), 2, 2, 2)
  s <- .coo_test_to_stacked_sparse(tensor)
  expect_identical(s$shape, c(4, 2))
  ## sorted by stacked row, then column; three stored entries
  expect_identical(s$row, c(0, 0, 3))
  expect_identical(s$col, c(0, 1, 1))
  expect_identical(s$data, c(0, 2, 0))
  ## scipy's index checks
  expect_error(.coo_test_to_stacked_sparse(coo_tensor(1, 0, 2, 0, 2, 2, 1)),
               "axis 1 index 2 exceeds matrix dimension 2", fixed = TRUE)
  expect_error(.coo_test_to_stacked_sparse(coo_tensor(1, 0, 0, 1, 2, 2, 1)),
               "axis 0 index 2 exceeds matrix dimension 2", fixed = TRUE)
  expect_error(.coo_test_to_stacked_sparse(coo_tensor(1, -1, 0, 0, 2, 2, 1)),
               "negative axis 0 index: -1", fixed = TRUE)
})

## @cvxpy NONE
test_that("from_stacked_sparse splits the stacked row with divmod", {
  mats <- .coo_slices(3, 2, 2L)
  tensor <- coo_tensor_from_slices(mats)
  s <- .coo_test_to_stacked_sparse(tensor)
  back <- .coo_test_from_stacked_sparse(s$data, s$row, s$col, s$shape, 2)
  expect_identical(c(back$m, back$n, back$param_size), c(3, 2, 2))
  expect_true(all(back$row < 3) && all(back$param_idx < 2))
  expect_coo_tensor_equal(back, tensor)
  expect_error(.coo_test_from_stacked_sparse(1, 0, 0, c(2, 2), 0), "division by zero")
})

## @cvxpy NONE
test_that("select_rows: a duplicated source row is copied to every destination", {
  ## coo_backend.py:288-311: a (2,) parameter broadcast to (3, 2)
  tensor <- coo_tensor(c(1, 1), c(0, 1), c(0, 0), c(0, 1), 2, 1, 2)
  out <- .coo_test_select_rows(tensor, c(0, 1, 0, 1, 0, 1))
  expect_identical(out$m, 6)
  expect_identical(length(out$data), 6L)
  ord <- order(out$row)
  expect_identical(out$row[ord], as.numeric(0:5))
  expect_identical(out$param_idx[ord], c(0, 1, 0, 1, 0, 1))
  ## the no-duplicates path stops on a row outside the tensor
  expect_error(.coo_test_select_rows(tensor, c(0, 2)), "outside the 2 rows")
})

## @cvxpy NONE
test_that("coo_mul_elem: a 1x1 right operand held as two entries reads as zero", {
  ## coo_backend.py:1234 (mapping note 5.4): nnz == 2 gives scalar_val = 0
  lhs <- coo_tensor(c(3, 4), c(0, 1), c(0, 0), c(0, 1), 2, 1, 2)
  two <- coo_tensor(c(1, 1), c(0, 0), c(0, 0), c(0, 0), 1, 1, 1)
  expect_length(.coo_test_mul_elem(lhs, two)$data, 0L)
  one <- coo_tensor(2, 0, 0, 0, 1, 1, 1)
  expect_identical(.coo_test_mul_elem(lhs, one)$data, c(6, 8))
})

## @cvxpy NONE
test_that("COO test entries reject non-integer indices and ragged tensors", {
  expect_error(.coo_test_negate(coo_tensor(1, 0.5, 0, 0, 2, 2, 1)), "not an integer")
  bad <- coo_tensor(c(1, 2), 0, 0, 0, 2, 2, 1)
  expect_error(.coo_test_negate(bad), "different lengths")
})
