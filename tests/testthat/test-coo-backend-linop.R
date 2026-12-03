## Stage 4 of the COO canonicalization backend port (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md section 4): what the C++ LinOp
## must carry for the backend that CVXR's two-dimensional trees never needed.
##   * two node types, `broadcast_to` and `concatenate` (lin_op.py:44, 101);
##   * the axis data of transpose, sum_entries and concatenate
##     (lin_utils.py:392, 479, 611);
##   * shapes of any length, 0-D and 1-D included (base.py:531-534).
## These are properties of the R builder and the bridge, with no upstream test
## of their own; the upstream operator tests that use them arrive in stages 5
## and 6.

## Build one R LinOp tree and return the C++ root (`tmp` keeps children alive).
.linop_built <- function(lin) {
  tmp <- make_vec()
  list(root = build_lin_op_tree(lin, tmp), keep = tmp)
}

## @cvxpy NONE
test_that("LinOp type codes: the four tables agree, old codes did not move", {
  ## LinOp.h enum == RcppLinOp.cpp set_type == get_type == .LINOP_TYPES
  expect_length(.LINOP_TYPES, 28L)
  for (k in seq_along(.LINOP_TYPES)) {
    ptr <- linop_new()
    linop_set_type(ptr, .LINOP_TYPES[k])
    expect_identical(.LinOp__get_type(ptr), k - 1L, label = .LINOP_TYPES[k])
  }
  ## positions that code outside this file relies on
  expect_identical(match(c("VARIABLE", "PARAM", "BROADCAST_TO", "CONCATENATE"),
                         .LINOP_TYPES) - 1L, c(0L, 25L, 26L, 27L))
  ## the R constants name the new types as the builder spells them
  expect_identical(toupper(c(LINOP_BROADCAST_TO, LINOP_CONCATENATE)),
                   .LINOP_TYPES[27:28])
  expect_error(.LinOp__set_type(linop_new(), 28L), "LinOp type invalid")
  expect_error(.LinOp__set_type(linop_new(), -1L), "LinOp type invalid")
})

## @cvxpy NONE
test_that("LinOp builder: size round trip for 0-D, 1-D, 2-D and N-D shapes", {
  for (shape in list(integer(0), 3L, c(2L, 3L), c(2L, 3L, 4L), c(1L, 1L, 1L),
                     c(2L, 1L, 3L, 2L))) {
    built <- .linop_built(create_var(shape, 7L))
    expect_identical(.LinOp__get_size(built$root), shape,
                     label = paste0("size of (", toString(shape), ")"))
  }
  ## every node of a tree, not only the root
  tree <- neg_expr_linop(create_var(c(2L, 3L, 4L), 7L))
  tree$shape <- c(2L, 3L, 4L)
  built <- .linop_built(tree)
  expect_identical(.LinOp__get_size(built$root), c(2L, 3L, 4L))
  expect_identical(.LinOp__get_size(built$keep$get_list()[[1L]]), c(2L, 3L, 4L))
})

## @cvxpy NONE
test_that("LinOp builder: axis data crosses unchanged, None stays unset", {
  x <- create_var(c(2L, 3L, 4L), 7L)
  axis_of <- function(type, shape, data, args = list(x)) {
    .LinOp__get_axis(.linop_built(LinOp_R(type, shape, args, data))$root)
  }
  ## never set: CVXR's own constructors pass no data
  expect_null(.LinOp__get_axis(.linop_built(transpose_linop(create_var(c(2L, 3L), 7L)))$root))
  expect_null(.LinOp__get_axis(
    .linop_built(sum_entries_linop(create_var(c(2L, 3L), 7L), c(1L, 1L)))$root))

  ## transpose: data = [axes] (lin_utils.py:479)
  expect_null(axis_of("transpose", c(4L, 3L, 2L), list(NULL)))
  expect_identical(axis_of("transpose", c(3L, 2L, 4L), list(c(1L, 0L, 2L))),
                   c(1L, 0L, 2L))
  ## sum_entries: data = [axis, keepdims] (lin_utils.py:392); numpy's values,
  ## 0-based, negative and tuple forms included
  expect_null(axis_of("sum_entries", integer(0), list(NULL, FALSE)))
  expect_identical(axis_of("sum_entries", c(3L, 4L), list(0L, FALSE)), 0L)
  expect_identical(axis_of("sum_entries", c(2L, 3L), list(-1L, FALSE)), -1L)
  expect_identical(axis_of("sum_entries", 3L, list(c(0L, 2L), TRUE)), c(0L, 2L))
  expect_identical(axis_of("sum_entries", 3L, list(list(0L, 2L), TRUE)), c(0L, 2L))
  ## an empty tuple is an axis that is present and empty, not None
  expect_identical(axis_of("sum_entries", c(2L, 3L, 4L), list(integer(0), FALSE)),
                   integer(0))
  ## concatenate: data = [axis] (lin_utils.py:611)
  expect_null(axis_of("concatenate", 48L, list(NULL), list(x, x)))
  expect_identical(axis_of("concatenate", c(2L, 6L, 4L), list(1L), list(x, x)), 1L)
  ## broadcast_to: data = [] (lin_utils.py:374)
  expect_null(axis_of("broadcast_to", c(5L, 2L, 3L, 4L), list()))
  ## the R constructors: R's 1-based axis becomes numpy's 0-based in the node,
  ## and that value is what reaches C++ (lin_utils.py:374, 611)
  expect_identical(broadcast_to_linop(list(x), c(5L, 2L, 3L, 4L))$data, list())
  expect_identical(concatenate_linop(list(x, x), c(4L, 3L, 4L))$data, list(0L))
  expect_identical(concatenate_linop(list(x, x), c(2L, 3L, 8L), axis = 3)$data, list(2L))
  expect_identical(concatenate_linop(list(x, x), 48L, axis = NULL)$data, list(NULL))
  expect_identical(.LinOp__get_axis(
    .linop_built(concatenate_linop(list(x, x), c(2L, 6L, 4L), axis = 2L))$root), 1L)
  expect_null(.LinOp__get_axis(
    .linop_built(concatenate_linop(list(x, x), 48L, axis = NULL))$root))
  expect_identical(.LinOp__get_type(
    .linop_built(broadcast_to_linop(list(x), c(5L, 2L, 3L, 4L)))$root), 26L)
  for (bad in list(0L, -1L, 1.5, c(1L, 2L), NA_integer_)) {
    expect_error(concatenate_linop(list(x, x), c(4L, 3L, 4L), axis = bad), "axis")
  }
  ## list data on any other type is not axis data
  expect_null(axis_of("neg", c(2L, 3L, 4L), list(1L)))

  expect_error(.LinOp__set_axis(linop_new(), NA_integer_), "must not contain NA")
})

## @cvxpy NONE
test_that("LinOp builder: index data takes one vector per dimension", {
  x3 <- create_var(c(4L, 5L, 6L), 7L)
  idx <- index_linop(x3, c(2L, 1L, 3L), list(c(1L, 3L), 5L, c(6L, 1L, 2L)))
  ## 1-based in R, 0-based in C++
  expect_identical(.LinOp__get_slice(.linop_built(idx)$root),
                   list(c(0L, 2L), 4L, c(5L, 0L, 1L)))
  ## two dimensions, as every CVXR expression builds it
  idx2 <- index_linop(create_var(c(4L, 5L), 7L), c(2L, 1L), list(c(4L, 1L), 2L))
  expect_identical(.LinOp__get_slice(.linop_built(idx2)$root), list(c(3L, 0L), 1L))
  ## one dimension and none
  idx1 <- index_linop(create_var(4L, 7L), 2L, list(c(2L, 3L)))
  expect_identical(.LinOp__get_slice(.linop_built(idx1)$root), list(1:2))
  idx0 <- index_linop(create_var(integer(0), 7L), integer(0), list())
  expect_length(.LinOp__get_slice(.linop_built(idx0)$root), 0L)
})

## @cvxpy NONE
test_that("create_const: only the shape (1, 1) is a scalar constant", {
  ## lin_utils.py:115 tests `shape == (1, 1)` exactly
  expect_identical(create_const(2, c(1L, 1L))$type, LINOP_SCALAR_CONST)
  expect_identical(create_const(matrix(2), c(1L, 1L))$data, 2)
  expect_identical(create_const(2, integer(0))$type, LINOP_DENSE_CONST)
  expect_identical(create_const(2, 1L)$type, LINOP_DENSE_CONST)
  expect_identical(create_const(array(2, c(1L, 1L, 1L)), c(1L, 1L, 1L))$type,
                   LINOP_DENSE_CONST)
  expect_identical(create_const(matrix(1:6, 2L), c(2L, 3L))$type, LINOP_DENSE_CONST)
  expect_identical(create_const(matrix(1:6, 2L), c(2L, 3L), sparse = TRUE)$type,
                   LINOP_SPARSE_CONST)
})

## @cvxpy NONE
test_that("COO backend: a variable of any rank has prod(shape) rows", {
  ## -x for x of each shape: (A | b) = (-I | 0), flattened by column
  ## (base.py:531-534 row count; coo_backend.py get_variable_tensor)
  for (shape in list(integer(0), 3L, c(2L, 3L), c(2L, 3L, 4L), c(1L, 1L, 1L))) {
    n <- as.integer(prod(shape))
    lin <- LinOp_R(LINOP_NEG, shape, list(create_var(shape, 7L)))
    got <- coo_build_tensor(list(lin), c("7" = 0L), n, list("-1" = 1L),
                            list("-1" = 0L))$mat
    expected <- Matrix::sparseMatrix(i = (seq_len(n) - 1L) * (n + 1L) + 1L,
                                     j = rep(1L, n), x = rep(-1, n),
                                     dims = c(n * (n + 1L), 1L))
    expect_identical(dim(got), dim(expected), label = paste0("(", toString(shape), ")"))
    expect_equal(max(abs(got - expected)), 0, label = paste0("(", toString(shape), ")"))
  }
  ## two LinOps of different rank are offset by prod(shape)
  a <- LinOp_R(LINOP_NEG, 2L, list(create_var(2L, 7L)))
  b <- LinOp_R(LINOP_NEG, c(1L, 2L, 2L), list(create_var(c(1L, 2L, 2L), 8L)))
  got <- coo_build_tensor(list(a, b), c("7" = 0L, "8" = 2L), 6L, list("-1" = 1L),
                          list("-1" = 0L))$mat
  full <- matrix(0, 6L, 7L)
  full[cbind(1:6, 1:6)] <- -1
  expect_identical(dim(got), c(42L, 1L))
  expect_equal(as.numeric(got[, 1L]), as.numeric(full))
})

## @cvxpy NONE
test_that("cvxcore: row counts use prod(shape); the new types stop cleanly", {
  ## a 2-D problem is unchanged
  lin <- neg_expr_linop(create_var(c(2L, 3L), 7L))
  res <- get_problem_matrix(list(lin), c("7" = 0L), 6L)
  expect_identical(dim(res$const_vec), c(6L, 1L))
  expect_identical(sort(res$I), 0:5)
  expect_identical(res$V, rep(-1, 6L))
  mat <- get_problem_matrix_tensor(list(lin), c("7" = 0L), 6L, list("-1" = 1L),
                                   list("-1" = 0L))
  expect_identical(dim(mat), c(42L, 1L))

  ## cvxcore has no broadcast_to or concatenate (LinOpOperations.cpp dispatch)
  x <- create_var(c(1L, 3L), 7L)
  bc <- LinOp_R(LINOP_BROADCAST_TO, c(2L, 3L), list(x), list())
  ## (pinned to "CPP": under a COO default these trees are valid)
  expect_error(get_problem_matrix(list(bc), c("7" = 0L), 3L, canon_backend = "CPP"),
               "linOp type invalid")
  cc <- LinOp_R(LINOP_CONCATENATE, c(2L, 3L), list(x, x), list(0L))
  expect_error(get_problem_matrix(list(cc), c("7" = 0L), 3L, canon_backend = "CPP"),
               "linOp type invalid")
})
