## Stage 2 of the COO canonicalization backend port (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md sections 7.2 and 8): the
## CVXPY 1.9.4 reference fixtures and their R reader.
##
## The fixtures are CVXPY's own COO backend output, written by
## scripts/dump_coo_fixtures.py; the tests need no Python. Reader and
## expectation helpers: helper-coo-fixtures.R.

## Every node of a fixture tree, data sub-trees included, depth first.
.coo_fixture_nodes <- function(lin) {
  out <- list(lin)
  if (inherits(lin$data, "LinOp_R")) out <- c(out, .coo_fixture_nodes(lin$data))
  for (a in lin$args) out <- c(out, .coo_fixture_nodes(a))
  out
}

## @cvxpy NONE
test_that("COO fixtures: files are from the pinned CVXPY and internally consistent", {
  for (group in c("param_mul_2d", "format_probe")) {
    doc <- coo_fixture_read(group)
    expect_identical(doc$cvxpy_version, "1.9.4")
    expect_identical(doc$group, group)
    expect_gt(length(doc$cases), 0L)
    expect_false(anyDuplicated(names(doc$cases)) > 0L)
    for (case in doc$cases) {
      be <- coo_fixture_backend(case)
      linOps <- lapply(case$lin_ops, coo_fixture_linop)
      expected <- coo_fixture_expected(case)
      ## base.py:270: (prod(shape), num_param_slices), shape = (total_rows,
      ## var_length + 1)
      rows <- sum(vapply(linOps, function(lo) prod(lo$shape), 0))
      expect_identical(dim(expected),
                       c(as.integer(rows * (be$var_length + 1L)), be$param_size_plus_one),
                       label = case$name)
      ## the constant id is in both parameter maps (base.py:283-302)
      expect_true("-1" %in% names(be$param_to_size), label = case$name)
      expect_true("-1" %in% names(be$param_to_col), label = case$name)
      ## recorded tree summary agrees with the decoded tree
      nodes <- unlist(lapply(linOps, .coo_fixture_nodes), recursive = FALSE)
      ndims <- vapply(nodes, function(nd) length(nd$shape), 0L)
      expect_identical(max(ndims), as.integer(case$max_ndim), label = case$name)
      expect_identical(min(ndims), as.integer(case$min_ndim), label = case$name)
    }
  }
})

## @cvxpy NONE
test_that("COO fixtures: the reader decodes every kind of LinOp data", {
  doc <- coo_fixture_read("format_probe")

  ## 0-D shape; (axis, keepdims) = [None, None]
  lo <- coo_fixture_linop(doc$cases[["vector_variable/call0"]]$lin_ops[[1L]])
  expect_identical(lo$type, "sum_entries")
  expect_identical(lo$shape, integer(0))
  expect_identical(lo$data, list(NULL, NULL))
  expect_identical(lo$args[[1L]]$type, "variable")
  expect_identical(lo$args[[1L]]$shape, 2L)
  expect_identical(lo$args[[1L]]$data, 2L)

  ## [None, False]
  lo <- coo_fixture_linop(doc$cases[["nd_batch_parameter/call0"]]$lin_ops[[1L]])
  expect_identical(lo$data, list(NULL, FALSE))
  expect_identical(lo$args[[1L]]$shape, c(2L, 2L, 4L))

  ## upstream `mul` is CVXR's `mul_expr`; LinOp-valued data; N-D dense data
  lo <- coo_fixture_linop(doc$cases[["nd_batch_parameter/call1"]]$lin_ops[[1L]])
  nodes <- .coo_fixture_nodes(lo)
  types <- vapply(nodes, function(nd) nd$type, "")
  expect_setequal(types, c("sum", "dense_const", "neg", "mul_expr", "param", "variable"))
  mul <- nodes[[which(types == "mul_expr")]]
  expect_s3_class(mul$data, "LinOp_R")
  expect_identical(mul$data$type, "param")
  expect_identical(mul$data$shape, c(2L, 3L, 2L))
  const <- nodes[[which(types == "dense_const")]]
  expect_identical(dim(const$data), c(2L, 3L, 4L))
  expect_true(all(const$data == 1))

  ## slices, transpose axes, 1-D dense data, sparse data with a stored zero
  linOps <- lapply(doc$cases[["constants_index_transpose_axis/call1"]]$lin_ops,
                   coo_fixture_linop)
  nodes <- unlist(lapply(linOps, .coo_fixture_nodes), recursive = FALSE)
  types <- vapply(nodes, function(nd) nd$type, "")
  index <- nodes[[which(types == "index")]]
  expect_length(index$data, 2L)
  expect_s3_class(index$data[[1L]], "coo_fixture_slice")
  expect_identical(unclass(index$data[[1L]]), list(start = 0L, stop = 2L, step = 1L))
  expect_identical(unclass(index$data[[2L]]), list(start = 0L, stop = 1L, step = 1L))
  transpose <- nodes[[which(types == "transpose")]]
  expect_identical(transpose$data, list(NULL))
  sparse <- nodes[[which(types == "sparse_const")]]
  expect_s4_class(sparse$data, "dgCMatrix")
  expect_identical(dim(sparse$data), c(2L, 4L))
  expect_identical(length(sparse$data@x), 3L)       # stored entries kept ...
  expect_identical(sum(sparse$data@x == 0), 1L)     # ... the explicit zero too
  one_d <- Filter(function(nd) nd$type == "dense_const" && length(nd$shape) == 1L, nodes)
  expect_gt(length(one_d), 0L)
  expect_identical(dim(one_d[[1L]]$data), one_d[[1L]]$shape)
})

## @cvxpy NONE
test_that("COO fixtures: dense data is read in Fortran order", {
  doc <- coo_fixture_read("param_mul_2d")
  ## the dumper's constant is B = arange(12).reshape(3, 4) - 5 and the
  ## constraint is P @ X == B, so the tree holds -B
  lo <- coo_fixture_linop(doc$cases[["p_at_matrix_var/call1"]]$lin_ops[[1L]])
  const <- Filter(function(nd) nd$type == "dense_const", .coo_fixture_nodes(lo))[[1L]]
  expect_identical(const$data, -(matrix(as.numeric(0:11), 3L, 4L, byrow = TRUE) - 5))
})

## @cvxpy NONE
test_that("COO backend reproduces CVXPY 1.9.4 on the parameter-product fixtures", {
  doc <- coo_fixture_read("param_mul_2d")
  expect_identical(length(doc$cases), 8L)
  for (case in doc$cases) {
    expect_identical(as.integer(case$max_ndim), 2L)
    expect_coo_fixture(case)
  }
})

## @cvxpy NONE
test_that("cvxcore agrees with the CVXPY reference on the same fixture trees", {
  ## An independent reading of the same trees: if the reader mis-decoded a
  ## fixture, the two backends would agree with each other and not with CVXPY.
  doc <- coo_fixture_read("param_mul_2d")
  for (case in doc$cases) {
    be <- coo_fixture_backend(case)
    linOps <- lapply(case$lin_ops, coo_fixture_linop)
    ref <- get_problem_matrix_tensor(linOps, be$id_to_col, be$var_length,
                                     as.list(be$param_to_size),
                                     as.list(be$param_to_col))
    expected <- coo_fixture_expected(case)
    expect_identical(dim(ref), dim(expected), label = case$name)
    expect_lte(max(abs(ref - expected)), 1e-12, label = case$name)
  }
})
