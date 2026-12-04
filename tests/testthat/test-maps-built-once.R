## Maps that are built once instead of grown by key.
##
## `InverseData()`, `reduction_apply(CvxAttr2Constr)` and
## `reduction_invert(ConeMatrixStuffing)` each fill named lists with one entry
## per variable, parameter or constraint. CVXPY fills a dict by key
## (inverse_data.py:28-38 and 45-56, cvx_attr2constr.py:291-294,
## cone_matrix_stuffing.py:509-514), at a constant cost per key. On an R list
## `x[[key]] <- v` copies the list and `x[[key]]` scans its names, so a map
## grown or read by key costs n^2. The three sites now build each list once
## and name it once (notes/many_cons_2026-11-30.md, section 8.5).
##
## These tests hold the result to what growth by key gives, which is what a
## dict gives:
##   - the same names, in the same order, with the same values and types;
##   - an empty map is `list()`, with no names attribute;
##   - a key met twice has one entry, at its first position, with its last
##     value;
##   - a key that is absent reads as NULL.
## The reference in each test is the loop as it was written before the change
## (through 1.9.4.9001 for the first two sites, 1.9.4.9002 for the third).

skip_if_not_installed("clarabel")

## The six maps of InverseData, grown by key.
.ref_inverse_maps <- function(problem) {
  id_map <- list()
  var_offsets <- list()
  var_shapes <- list()
  vert_offset <- 0L
  for (v in variables(problem)) {
    vid <- as.character(.id(v))
    sz <- expr_size(v)
    var_shapes[[vid]] <- .shape(v)
    var_offsets[[vid]] <- vert_offset
    id_map[[vid]] <- c(vert_offset, sz)
    vert_offset <- vert_offset + sz
  }
  param_shapes <- list()
  param_to_size <- list()
  param_id_map <- list()
  param_to_size[[as.character(LINOP_CONSTANT_ID)]] <- 1L
  offset <- 0L
  for (p in parameters(problem)) {
    pid <- as.character(.id(p))
    param_shapes[[pid]] <- .shape(p)
    param_to_size[[pid]] <- expr_size(p)
    param_id_map[[pid]] <- offset
    offset <- offset + expr_size(p)
  }
  param_id_map[[as.character(LINOP_CONSTANT_ID)]] <- offset
  list(id_map = id_map, var_offsets = var_offsets, x_length = vert_offset,
       var_shapes = var_shapes, param_shapes = param_shapes,
       param_to_size = param_to_size, param_id_map = param_id_map)
}

.expect_inverse_maps <- function(problem) {
  inv <- InverseData(problem)
  ref <- .ref_inverse_maps(problem)
  expect_identical(inv@id_map, ref$id_map)
  expect_identical(inv@var_offsets, ref$var_offsets)
  expect_identical(inv@x_length, ref$x_length)
  expect_identical(inv@var_shapes, ref$var_shapes)
  expect_identical(inv@param_shapes, ref$param_shapes)
  expect_identical(inv@param_to_size, ref$param_to_size)
  expect_identical(inv@param_id_map, ref$param_id_map)
  invisible(inv)
}

## The constraint id map of CvxAttr2Constr, grown by key. The copies of the
## problem's constraints are the last constraints of the new problem, in order.
.ref_cons_id_map <- function(problem, new_problem) {
  n <- length(problem@constraints)
  copies <- utils::tail(new_problem@constraints, n)
  ref <- list()
  for (i in seq_len(n)) {
    ref[[as.character(problem@constraints[[i]]@id)]] <- .id(copies[[i]])
  }
  ref
}

# ---- InverseData ------------------------------------------------------

## @cvxpy NONE
test_that("InverseData maps equal growth by key: several shapes, with parameters", {
  x <- Variable(3)
  Y <- Variable(c(2, 4))
  z <- Variable()
  p <- Parameter(2)
  Q <- Parameter(c(3, 3))
  prob <- Problem(
    Minimize(sum(x) + sum(Y) + z + sum(Q)),
    list(x[1] >= p[1], Y[1, 1] >= p[2], z >= 0)
  )
  inv <- .expect_inverse_maps(prob)

  ## The values themselves, not only their agreement with the reference.
  expect_identical(inv@x_length, 12L)
  expect_identical(unname(inv@var_offsets), list(0L, 3L, 11L))
  expect_identical(unname(inv@id_map), list(c(0L, 3L), c(3L, 8L), c(11L, 1L)))
  expect_identical(unname(inv@var_shapes), list(c(3L, 1L), c(2L, 4L), c(1L, 1L)))
  ## The constant comes first in param_to_size and last in param_id_map.
  const_id <- as.character(LINOP_CONSTANT_ID)
  expect_identical(names(inv@param_to_size)[1L], const_id)
  expect_identical(names(inv@param_id_map)[3L], const_id)
  expect_identical(unname(inv@param_to_size), list(1L, 9L, 2L))
  expect_identical(unname(inv@param_id_map), list(0L, 9L, 11L))
})

## @cvxpy NONE
test_that("InverseData maps equal growth by key: 300 scalar variables and parameters", {
  ## The ids span several digit widths, so an order that depends on the keys
  ## as strings ("10" before "9") cannot pass.
  n <- 300L
  xs <- lapply(seq_len(n), function(i) Variable())
  ps <- lapply(seq_len(n), function(i) Parameter())
  cons <- lapply(seq_len(n), function(i) xs[[i]] >= ps[[i]])
  prob <- Problem(Minimize(Reduce(`+`, xs)), cons)
  inv <- .expect_inverse_maps(prob)

  expect_identical(inv@x_length, n)
  expect_identical(unlist(inv@var_offsets, use.names = FALSE), seq_len(n) - 1L)
  expect_identical(anyDuplicated(names(inv@var_offsets)), 0L)
  expect_length(inv@param_to_size, n + 1L)
  expect_length(inv@param_id_map, n + 1L)
})

## @cvxpy NONE
test_that("InverseData: a map with no entry is list(), with no names", {
  ## No parameter.
  x <- Variable(2)
  inv <- .expect_inverse_maps(Problem(Minimize(sum(x)), list(x >= 1)))
  expect_identical(inv@param_shapes, list())
  expect_null(names(inv@param_shapes))
  const_id <- as.character(LINOP_CONSTANT_ID)
  expect_identical(inv@param_to_size, stats::setNames(list(1L), const_id))
  expect_identical(inv@param_id_map, stats::setNames(list(0L), const_id))

  ## No variable.
  p <- Parameter(2)
  inv <- .expect_inverse_maps(Problem(Minimize(sum(p))))
  expect_identical(inv@id_map, list())
  expect_identical(inv@var_offsets, list())
  expect_identical(inv@var_shapes, list())
  expect_null(names(inv@var_offsets))
  expect_identical(inv@x_length, 0L)
})

## @cvxpy NONE
test_that("InverseData: one entry per variable or parameter, NULL for an absent key", {
  ## x and p appear in the objective and in every constraint.
  x <- Variable(2)
  p <- Parameter(2)
  cons <- lapply(1:5, function(i) x[1] + i * x[2] >= p[1] - i * p[2])
  inv <- .expect_inverse_maps(Problem(Minimize(sum(x) + sum(p)), cons))
  expect_length(inv@var_offsets, 1L)
  expect_length(inv@var_shapes, 1L)
  expect_length(inv@id_map, 1L)
  expect_length(inv@param_shapes, 1L)
  expect_length(inv@param_to_size, 2L)
  expect_length(inv@param_id_map, 2L)

  ## A key that is absent, and one that only extends a key that is present.
  vid <- names(inv@var_offsets)
  pid <- names(inv@param_shapes)
  for (key in c("absent", "", paste0(vid, "0"), paste0(pid, "0"))) {
    expect_null(inv@id_map[[key]])
    expect_null(inv@var_offsets[[key]])
    expect_null(inv@var_shapes[[key]])
    expect_null(inv@param_shapes[[key]])
    expect_null(inv@param_to_size[[key]])
    expect_null(inv@param_id_map[[key]])
  }
})

# ---- CvxAttr2Constr ---------------------------------------------------

## @cvxpy NONE
test_that("CvxAttr2Constr: cons_id_map equals growth by key", {
  n <- 120L
  x <- Variable(n, nonneg = TRUE)
  cons <- lapply(seq_len(n), function(i) x[i] <= i)
  prob <- Problem(Maximize(sum(x)), cons)
  res <- reduction_apply(CvxAttr2Constr(), prob)
  map <- res[[2L]]$cons_id_map

  expect_identical(map, .ref_cons_id_map(prob, res[[1L]]))
  expect_identical(names(map),
                   vapply(cons, function(cc) as.character(cc@id), character(1)))
  expect_true(is.integer(map[[1L]]))
  expect_null(map[["absent"]])
  expect_null(map[[""]])
  expect_null(map[[paste0(names(map)[1L], "0")]])
})

## @cvxpy NONE
test_that("CvxAttr2Constr: a constraint listed twice has one entry, first position, last value", {
  x <- Variable(4, nonneg = TRUE)
  cons <- lapply(1:4, function(i) x[i] <= i)
  ## The second constraint again at the end, and the first one twice in a row.
  listed <- c(cons[1L], cons[1L], cons[2:4], cons[2L])
  prob <- Problem(Maximize(sum(x)), listed)
  expect_length(prob@constraints, 6L)
  res <- reduction_apply(CvxAttr2Constr(), prob)
  map <- res[[2L]]$cons_id_map

  expect_identical(map, .ref_cons_id_map(prob, res[[1L]]))
  expect_length(map, 4L)
  expect_identical(names(map),
                   vapply(cons, function(cc) as.character(cc@id), character(1)))
  ## The last value: the id of the last copy of each constraint.
  copies <- utils::tail(res[[1L]]@constraints, 6L)
  expect_identical(map[[1L]], .id(copies[[2L]]))
  expect_identical(map[[2L]], .id(copies[[6L]]))
})

## @cvxpy NONE
test_that("CvxAttr2Constr: no constraint gives list(), with no names", {
  x <- Variable(2, nonneg = TRUE)
  res <- reduction_apply(CvxAttr2Constr(), Problem(Minimize(sum(x))))
  expect_identical(res[[2L]]$cons_id_map, list())
  expect_null(names(res[[2L]]$cons_id_map))
})

## @cvxpy NONE
test_that("duals stay on their own constraint through CvxAttr2Constr, by index", {
  ## minimize sum(i * x_i) s.t. x_i >= b_i with b_i > 0: every bound is active
  ## and its dual is the objective coefficient i. The nonneg attribute sends
  ## the problem through the constraint id map; it is never active.
  n <- 120L
  cvec <- as.numeric(seq_len(n))
  b <- as.numeric((seq_len(n) %% 7L) + 1L)
  x <- Variable(n, nonneg = TRUE)
  cons <- lapply(seq_len(n), function(i) x[i] >= b[i])
  prob <- Problem(Minimize(sum(cvec * x)), cons)
  psolve(prob, solver = "CLARABEL")

  expect_equal(status(prob), "optimal")
  expect_equal(as.numeric(value(x)), b, tolerance = 1e-6)
  duals <- vapply(cons, function(cc) as.numeric(dual_value(cc)), numeric(1))
  expect_equal(duals, cvec, tolerance = 1e-6)
})

# ---- ConeMatrixStuffing: the split of x into one matrix per variable ----

## reduction_invert(ConeMatrixStuffing) cuts the solver's vector into one
## matrix per variable (cone_matrix_stuffing.py:509-514). The reference is the
## loop as it was written through 1.9.4.9002: two reads by key and growth by
## key, per variable.
.ref_primal_split <- function(inverse_data, x_opt) {
  var_map <- inverse_data@var_offsets
  primal_vars <- list()
  for (var_id in names(var_map)) {
    offset <- var_map[[var_id]]
    shape <- inverse_data@var_shapes[[var_id]]
    sz <- prod(shape)
    val <- x_opt[(offset + 1L):(offset + sz)]
    primal_vars[[var_id]] <- matrix(val, nrow = shape[1L], ncol = shape[2L])
  }
  primal_vars
}

.primal_split <- function(inverse_data, x_opt) {
  sol <- Solution("optimal", 0, list(x = x_opt))
  reduction_invert(ConeMatrixStuffing(), sol, inverse_data)@primal_vars
}

## @cvxpy NONE
test_that("the split of x equals reads and growth by key: several shapes", {
  x <- Variable(3)
  Y <- Variable(c(2, 4))
  z <- Variable()
  prob <- Problem(Minimize(sum(x) + sum(Y) + z),
                  list(x >= 1, Y >= 2, z >= 3))
  p_cone <- reduction_apply(Dcp2Cone(), prob)[[1L]]
  inv <- reduction_apply(ConeMatrixStuffing(), p_cone)[[2L]]
  x_opt <- as.numeric(seq_len(inv@x_length)) / 10

  out <- .primal_split(inv, x_opt)
  expect_identical(out, .ref_primal_split(inv, x_opt))
  expect_identical(names(out), names(inv@var_offsets))
  ## The values themselves: column order, as numpy's order = "F".
  expect_identical(unname(out), list(
    matrix(x_opt[1:3], nrow = 3L, ncol = 1L),
    matrix(x_opt[4:11], nrow = 2L, ncol = 4L),
    matrix(x_opt[12], nrow = 1L, ncol = 1L)
  ))
})

## @cvxpy NONE
test_that("the split of x equals reads and growth by key: 300 scalar variables", {
  n <- 300L
  xs <- lapply(seq_len(n), function(i) Variable())
  inv <- InverseData(Problem(Minimize(Reduce(`+`, xs))))
  x_opt <- as.numeric(seq_len(n))

  out <- .primal_split(inv, x_opt)
  expect_identical(out, .ref_primal_split(inv, x_opt))
  expect_identical(names(out),
                   vapply(xs, function(v) as.character(v@id), character(1)))
  expect_identical(unlist(out, use.names = FALSE), x_opt)
})

## @cvxpy NONE
test_that("the split of x finds each shape by its key, not by its position", {
  x <- Variable(3)
  Y <- Variable(c(2, 4))
  z <- Variable()
  inv <- InverseData(Problem(Minimize(sum(x) + sum(Y) + z)))
  x_opt <- as.numeric(seq_len(inv@x_length))
  expected <- .primal_split(inv, x_opt)

  ## The same shapes, stored in another order than the offsets.
  inv@var_shapes <- rev(inv@var_shapes)
  out <- .primal_split(inv, x_opt)
  expect_identical(out, expected)
  expect_identical(out, .ref_primal_split(inv, x_opt))
})

## @cvxpy NONE
test_that("the split of x stops when a variable has no shape (an absent key)", {
  ## CVXPY raises KeyError here. In R the shape reads as NULL and matrix()
  ## stops; that must stay an error, never a silent wrong value.
  x <- Variable(3)
  Y <- Variable(c(2, 4))
  z <- Variable()
  inv <- InverseData(Problem(Minimize(sum(x) + sum(Y) + z)))
  x_opt <- as.numeric(seq_len(inv@x_length))

  for (drop in 1:3) {
    broken <- InverseData(Problem(Minimize(sum(x) + sum(Y) + z)))
    broken@var_shapes <- broken@var_shapes[-drop]
    expect_error(.ref_primal_split(broken, x_opt), "non-numeric matrix extent")
    expect_error(.primal_split(broken, x_opt), "non-numeric matrix extent")
  }
})

## @cvxpy NONE
test_that("the split of x: no variable gives list(), with no names", {
  p <- Parameter(2)
  inv <- InverseData(Problem(Minimize(sum(p))))
  out <- .primal_split(inv, numeric(0))
  expect_identical(out, list())
  expect_null(names(out))
})

## @cvxpy NONE
test_that("each variable reads back its own value and shape after a solve", {
  a <- c(1, -2, 3)
  B <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8) / 4, nrow = 2L)
  x <- Variable(3)
  Y <- Variable(c(2, 4))
  z <- Variable()
  prob <- Problem(Minimize(sum_squares(x - a) + sum_squares(Y - B) + square(z - 5)))
  psolve(prob, solver = "CLARABEL")

  expect_equal(status(prob), "optimal")
  expect_identical(dim(value(x)), c(3L, 1L))
  expect_identical(dim(value(Y)), c(2L, 4L))
  expect_equal(as.numeric(value(x)), a, tolerance = 1e-5)
  expect_equal(value(Y), B, tolerance = 1e-5)
  expect_equal(as.numeric(value(z)), 5, tolerance = 1e-5)
})
