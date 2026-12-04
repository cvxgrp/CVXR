## Helpers for the COO canonicalization backend tests (ADR D_PERF.11,
## notes/coo_backend_port_mapping_2026-11-13.md sections 7.2 and 7.4).
##
## Three things live here:
##   * coo_build_tensor(): call the C++ COO entry on R LinOp trees;
##   * CooTensor helpers for the free-function test entries `.coo_test_*`;
##   * the reader for the CVXPY reference fixtures in fixtures/coo_backend/,
##     written by scripts/dump_coo_fixtures.py from CVXPY 1.9.4's own COO
##     backend (file format documented at the top of that script).
##
## Upstream's tests build nodes with a `linOpHelper` dataclass
## (test_python_backends.py:41-52). CVXR's `LinOp_R(type, shape, args, data)`
## already builds a node of any type and shape, so there is no separate helper
## class: fixtures and hand-built trees are `LinOp_R` nodes.

## Call the COO entry on R LinOp trees. Same arguments as
## get_problem_matrix_tensor(), plus `order`; returns the raw triple and the
## assembled sparse matrix of shape
## (total_rows * (var_length + 1), param_size_plus_one).
coo_build_tensor <- function(linOps, id_to_col, var_length, param_to_size,
                             param_id_map, order = "F",
                             param_size_plus_one = NULL) {
  lin_vec <- CVXcanon.LinOpVector()
  tmp <- make_vec()
  for (lin in linOps) {
    tree <- build_lin_op_tree(lin, tmp)
    tmp$push_back(tree)
    lin_vec$push_back(tree)
  }
  pts <- as.integer(unlist(param_to_size)); names(pts) <- names(param_to_size)
  ptc <- as.integer(unlist(param_id_map)); names(ptc) <- names(param_id_map)
  storage.mode(id_to_col) <- "integer"
  if (is.null(param_size_plus_one)) param_size_plus_one <- sum(pts)
  ## base.py:531: total_rows = sum(np.prod(lin_op.shape)); the empty product
  ## (a 0-D shape) is 1
  rows <- sum(vapply(linOps, function(lo) as.integer(prod(lo$shape)), integer(1L)))
  tens <- .coo_build_matrix(lin_vec$getXPtr(), id_to_col, pts, ptc,
                            as.integer(param_size_plus_one),
                            as.integer(var_length), order)
  list(tens = tens,
       mat = Matrix::sparseMatrix(
         i = tens$I + 1L, j = tens$J + 1L, x = tens$V,
         dims = c(rows * (as.integer(var_length) + 1L),
                  as.integer(param_size_plus_one))))
}

## -- CooTensor at the R boundary -------------------------------------------
##
## The test entries `.coo_test_*` (src/RcppCooBackend.cpp) take and return a
## tensor as list(data, row, col, param_idx, m, n, param_size), 0-based.

coo_tensor <- function(data, row, col, param_idx, m, n, param_size) {
  list(data = as.numeric(data), row = as.numeric(row), col = as.numeric(col),
       param_idx = as.numeric(param_idx), m = as.numeric(m), n = as.numeric(n),
       param_size = as.numeric(param_size))
}

## A list of matrices (one per parameter slice) as a tensor; zeros are not
## stored. Entries are in column-major order within a slice.
coo_tensor_from_slices <- function(slices) {
  m <- nrow(slices[[1L]]); n <- ncol(slices[[1L]])
  parts <- lapply(seq_along(slices), function(p) {
    nz <- which(slices[[p]] != 0, arr.ind = TRUE)
    cbind(slices[[p]][nz], nz[, 1L] - 1, nz[, 2L] - 1, p - 1)
  })
  e <- do.call(rbind, parts)
  coo_tensor(e[, 1L], e[, 2L], e[, 3L], e[, 4L], m, n, length(slices))
}

## TRUE when every entry of a tensor lies inside its shape.
coo_tensor_valid <- function(t) {
  length(t$row) == length(t$data) && length(t$col) == length(t$data) &&
    length(t$param_idx) == length(t$data) &&
    all(t$row >= 0) && all(t$row < t$m) && all(t$col >= 0) && all(t$col < t$n) &&
    all(t$param_idx >= 0) && all(t$param_idx < t$param_size)
}

## Upstream's to_stacked_sparse() (coo_backend.py:115-121), assembled by R:
## shape (param_size * m, n), duplicates summed. Stops on an index outside
## the tensor's shape, which the stacking would otherwise alias.
coo_tensor_stacked <- function(t) {
  stopifnot(coo_tensor_valid(t))
  Matrix::sparseMatrix(i = t$param_idx * t$m + t$row + 1, j = t$col + 1, x = t$data,
                       dims = c(t$param_size * t$m, t$n))
}

## Expectation: two tensors have the same dimensions and the same stacked
## matrix (entry order and uncoalesced duplicates are not compared; mapping
## note 5.1).
expect_coo_tensor_equal <- function(got, expected, label = "tensor", tolerance = 1e-12) {
  testthat::expect_identical(c(got$m, got$n, got$param_size),
                             c(expected$m, expected$n, expected$param_size),
                             label = paste0(label, ": (m, n, param_size)"))
  valid <- coo_tensor_valid(got)
  testthat::expect_true(valid, label = paste0(label, ": every index is inside the shape"))
  if (!valid || !identical(c(got$m, got$n, got$param_size),
                           c(expected$m, expected$n, expected$param_size))) {
    return(invisible(got))
  }
  g <- coo_tensor_stacked(got)
  e <- coo_tensor_stacked(expected)
  scale <- max(1, abs(e@x))
  diff <- if (length(g) == 0L) 0 else max(abs(g - e))
  testthat::expect_lte(diff, tolerance * scale, label = paste0(label, ": max abs difference"))
  invisible(got)
}

## Upstream function name -> test entry (fixture group "free_functions").
.COO_FREE_FUNCTIONS <- list(
  select_rows = function(t, rows) .coo_test_select_rows(t, rows),
  `_transpose_helper` = function(t) .coo_test_transpose_helper(t),
  `_kron_eye_r` = function(t, reps) .coo_test_kron_eye_r(t, reps),
  `_kron_eye_l` = function(t, reps) .coo_test_kron_eye_l(t, reps),
  `_kron_nd_structure_mul` = function(t, b, n) .coo_test_kron_nd_structure_mul(t, b, n),
  `_build_interleaved_mul` = function(d, cs, vs) .coo_test_build_interleaved_mul(d, cs, vs),
  `_build_interleaved_param_mul` =
    function(t, cs, vs) .coo_test_build_interleaved_param_mul(t, cs, vs),
  `_kron_nd_structure_rmul` = function(t, b, m) .coo_test_kron_nd_structure_rmul(t, b, m),
  `_build_interleaved_rmul` = function(d, cs, vs) .coo_test_build_interleaved_rmul(d, cs, vs),
  `_build_interleaved_param_rmul` =
    function(t, cs, vs) .coo_test_build_interleaved_param_rmul(t, cs, vs),
  coo_matmul = function(lhs, rhs) .coo_test_matmul(lhs, rhs),
  coo_mul_elem = function(lhs, rhs) .coo_test_mul_elem(lhs, rhs),
  coo_reshape = function(t, m, n) .coo_test_reshape(t, m, n),
  reshape_parametric_constant =
    function(t, m, n) .coo_test_reshape_parametric_constant(t, m, n),
  `_deduplicate_parametric_entries` =
    function(d, p, q, np) .coo_test_deduplicate_parametric_entries(d, p, q, np)
)

## Decode an `arg` or a `result` of a free-function case.
coo_function_value <- function(x) {
  num <- function(v) as.numeric(unlist(v, use.names = FALSE))
  switch(x$kind,
    tensor = coo_tensor(num(x$data), num(x$row), num(x$col), num(x$param_idx),
                        x$m, x$n, x$param_size),
    int = as.numeric(x$value),
    ints = num(x$values),
    floats = num(x$values),
    arrays = lapply(x[setdiff(names(x), "kind")], num),
    cli::cli_abort("Unknown free-function value kind {.val {x$kind}}.")
  )
}

## Expectation: the C++ port reproduces CVXPY's result, or stops where CVXPY
## raises, for one free-function case.
expect_coo_function_case <- function(case) {
  fn <- .COO_FREE_FUNCTIONS[[case$`function`]]
  if (is.null(fn)) cli::cli_abort("No test entry for {.val {case$`function`}}.")
  args <- lapply(case$args, coo_function_value)
  if (!is.null(case$error)) {
    if (isTRUE(case$error$match)) {
      testthat::expect_error(do.call(fn, args), case$error$message, fixed = TRUE,
                             label = case$name)
    } else {
      testthat::expect_error(do.call(fn, args), label = case$name)
    }
    return(invisible(NULL))
  }
  got <- do.call(fn, args)
  expected <- coo_function_value(case$result)
  if (identical(case$result$kind, "arrays")) {
    testthat::expect_identical(got[names(expected)], expected, label = case$name)
  } else {
    expect_coo_tensor_equal(got, expected, label = case$name)
  }
  invisible(got)
}

## -- Fixtures ---------------------------------------------------------------

## Upstream type name -> CVXR type name (mapping note 4.6). Names that are
## the same on both sides are not listed.
.COO_FIXTURE_TYPE_MAP <- c(mul = "mul_expr", rmul = "rmul_expr",
                           reshape = "reshape_expr", kron_r = "kron")

## Read one fixture group; returns the parsed document with `cases` named by
## case name.
coo_fixture_read <- function(group) {
  testthat::skip_if_not_installed("jsonlite")
  path <- testthat::test_path("fixtures", "coo_backend", paste0(group, ".json"))
  if (!file.exists(path)) {
    cli::cli_abort("COO fixture file {.file {path}} not found.")
  }
  doc <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  names(doc$cases) <- vapply(doc$cases, function(case) case$name, "")
  doc
}

.coo_fixture_num <- function(x) as.numeric(unlist(x, use.names = FALSE))
.coo_fixture_int <- function(x) as.integer(unlist(x, use.names = FALSE))

## Decode a fixture `value` (the `data` field of a node) into the R object a
## LinOp_R carries.
##   int, float, bool -> length-one vector
##   dense  -> scalar for a 0-D shape, otherwise an array with the upstream
##             shape as `dim` (a matrix when 2-D), filled in Fortran order
##   sparse -> dgCMatrix holding the stored entries, explicit zeros included
##   linop  -> LinOp_R
##   slice  -> list(start, stop, step) of class "coo_fixture_slice", 0-based
##             and end-exclusive as in Python; NULL fields are kept
##   list   -> list of decoded values (NULL for Python's None)
coo_fixture_value <- function(value) {
  if (is.null(value)) return(NULL)
  switch(value$kind,
    int = as.integer(value$value),
    float = as.numeric(value$value),
    bool = as.logical(value$value),
    dense = {
      shape <- .coo_fixture_int(value$shape)
      values <- .coo_fixture_num(value$values)
      if (length(shape) == 0L) values else array(values, dim = shape)
    },
    sparse = {
      shape <- .coo_fixture_int(value$shape)
      Matrix::sparseMatrix(i = .coo_fixture_int(value$row) + 1L,
                           j = .coo_fixture_int(value$col) + 1L,
                           x = .coo_fixture_num(value$values), dims = shape)
    },
    linop = coo_fixture_linop(value$node),
    slice = structure(list(start = value$start, stop = value$stop,
                           step = value$step),
                      class = "coo_fixture_slice"),
    list = lapply(value$items, coo_fixture_value),
    cli::cli_abort("Unknown fixture value kind {.val {value$kind}}.")
  )
}

## Rebuild a LinOp_R tree from a fixture node. The shape is upstream's, of any
## length (0-D is integer(0)).
coo_fixture_linop <- function(node) {
  type <- node$type
  if (type %in% names(.COO_FIXTURE_TYPE_MAP)) type <- .COO_FIXTURE_TYPE_MAP[[type]]
  LinOp_R(type, .coo_fixture_int(node$shape),
          args = lapply(node$args, coo_fixture_linop),
          data = coo_fixture_value(node$data))
}

## The backend arguments of a case, as the named integer vectors the entry takes.
coo_fixture_backend <- function(case) {
  named <- function(x) {
    v <- .coo_fixture_int(x)
    names(v) <- names(x)
    v
  }
  list(id_to_col = named(case$backend$id_to_col),
       param_to_size = named(case$backend$param_to_size),
       param_to_col = named(case$backend$param_to_col),
       param_size_plus_one = as.integer(case$backend$param_size_plus_one),
       var_length = as.integer(case$backend$var_length))
}

## CVXPY's build_matrix output for a case, as a sparse matrix.
coo_fixture_expected <- function(case) {
  res <- case$result
  Matrix::sparseMatrix(i = .coo_fixture_int(res$row) + 1L,
                       j = .coo_fixture_int(res$col) + 1L,
                       x = .coo_fixture_num(res$values),
                       dims = .coo_fixture_int(res$shape))
}

## np.arange(start, stop, step) for a fixture slice, as the 1-based index
## vector CVXR's index LinOp carries (mapping note 5.9).
coo_fixture_slice_indices <- function(sl) {
  n <- max(0L, as.integer(ceiling((sl$stop - sl$start) / sl$step)))
  as.integer(sl$start + sl$step * (seq_len(n) - 1L)) + 1L
}

## A fixture tree in the form the R builder takes: upstream's slice lists
## become CVXR's explicit index vectors with the trailing "key" marker
## (index_linop(), lin_utils.R). Everything else is already in that form.
coo_fixture_runnable <- function(lin) {
  if (identical(lin$type, LINOP_INDEX) && is.list(lin$data) &&
      all(vapply(lin$data, inherits, logical(1L), "coo_fixture_slice"))) {
    lin$data <- c(lapply(lin$data, coo_fixture_slice_indices), list("key"))
  } else if (inherits(lin$data, "LinOp_R")) {
    lin$data <- coo_fixture_runnable(lin$data)
  }
  lin$args <- lapply(lin$args, coo_fixture_runnable)
  lin
}

## Run a case through the C++ entry; returns the assembled matrix.
coo_fixture_build <- function(case) {
  be <- coo_fixture_backend(case)
  linOps <- lapply(case$lin_ops, function(node) coo_fixture_runnable(coo_fixture_linop(node)))
  coo_build_tensor(linOps, be$id_to_col, be$var_length, be$param_to_size,
                   be$param_to_col, order = case$order,
                   param_size_plus_one = be$param_size_plus_one)$mat
}

## One parameter slice of an assembled tensor as the dense
## (total_rows x (var_length + 1)) matrix [A b]: upstream's
## get_param_slice(k).toarray() (base.py:274-279). `k` is 0-based.
coo_param_slice <- function(mat, k, var_length) {
  matrix(as.numeric(mat[, k + 1L]), ncol = var_length + 1L)
}

## A row-major literal, as upstream writes its expected arrays.
coo_rows <- function(..., ncol) matrix(as.numeric(c(...)), ncol = ncol, byrow = TRUE)

## Expectation for a parameter-free case, as upstream's operator tests state
## it: the tensor has entries only in the constant slice, whose leading
## columns are `expected`; and the tensor is CVXPY's.
expect_coo_case_block <- function(case, expected) {
  expect_coo_fixture(case)
  be <- coo_fixture_backend(case)
  mat <- coo_fixture_build(case)
  ab <- coo_param_slice(mat, be$param_to_col[["-1"]], be$var_length)
  testthat::expect_identical(nrow(ab), nrow(expected), label = paste0(case$name, ": rows"))
  testthat::expect_identical(ab[, seq_len(ncol(expected)), drop = FALSE], expected,
                             label = case$name)
  testthat::expect_identical(sum(abs(mat)), sum(abs(expected)),
                             label = paste0(case$name, ": nothing outside the block"))
  invisible(mat)
}

## Expectation for a parametric case: get_param_slice(k).toarray()[:, :-1]
## is slices[[i]] for k = ks[i] (0-based); and the tensor is CVXPY's.
expect_coo_case_param_slices <- function(case, slices, ks = seq_along(slices) - 1L) {
  expect_coo_fixture(case)
  be <- coo_fixture_backend(case)
  mat <- coo_fixture_build(case)
  for (i in seq_along(slices)) {
    ab <- coo_param_slice(mat, ks[i], be$var_length)
    testthat::expect_identical(ab[, -ncol(ab), drop = FALSE], slices[[i]],
                               label = paste0(case$name, ": slice ", ks[i]))
  }
  invisible(mat)
}

## get_constant_data (base.py:591-633) on the tree of a case, through the
## test entry: list(kind, is_param_free, tensors) with `tensors` named by
## parameter id. `target_shape` NULL is upstream's None.
coo_fixture_constant_data <- function(case, target_shape = NULL) {
  be <- coo_fixture_backend(case)
  lin <- coo_fixture_runnable(coo_fixture_linop(case$lin_ops[[1L]]))
  lin_vec <- CVXcanon.LinOpVector()
  tmp <- make_vec()
  tree <- build_lin_op_tree(lin, tmp)
  tmp$push_back(tree)
  lin_vec$push_back(tree)
  res <- .coo_test_get_constant_data(lin_vec$getXPtr(), be$id_to_col, be$param_to_size,
                                     be$param_to_col, be$param_size_plus_one,
                                     be$var_length,
                                     if (is.null(target_shape)) NULL else as.numeric(target_shape))
  ids <- vapply(res$tensors, function(e) as.character(e$parameter_id), "")
  res$tensors <- lapply(res$tensors, function(e) e$tensor)
  names(res$tensors) <- ids
  res
}

## Expectation: the C++ entry reproduces CVXPY's assembled matrix for `case`,
## or stops where CVXPY raises. Values are compared with a relative
## tolerance; explicit zeros are not distinguished from absent entries
## (mapping note 5.14, decision 10).
expect_coo_fixture <- function(case, tolerance = 1e-12) {
  if (!is.null(case$error)) {
    testthat::expect_error(coo_fixture_build(case), label = case$name)
    return(invisible(NULL))
  }
  expected <- coo_fixture_expected(case)
  got <- coo_fixture_build(case)
  testthat::expect_identical(dim(got), dim(expected), label = case$name)
  scale <- max(1, abs(expected@x))
  ## a tensor without rows (an empty index) has nothing to compare
  diff <- if (length(got) == 0L) 0 else max(abs(got - expected))
  testthat::expect_lte(diff, tolerance * scale,
                       label = paste0(case$name, ": max abs difference"))
  invisible(got)
}
