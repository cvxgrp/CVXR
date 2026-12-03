## ReducedMat port (ADR D_PERF.12; notes/reduced_mat_port_plan_2026-11-15.md).
##
## The reduced tensor, its C++ row compression, ReducedMat and
## get_matrix_from_tensor. Two standards, both identical():
##   - PATTERN AND VALUES against CVXPY 1.9.4 itself: the fixtures in
##     fixtures/reduced_mat/ (helper-reduced-mat-fixtures.R). A and P keep one
##     sparsity pattern at every parameter value, stored zeros included (the
##     second half of the port, stage 5).
##   - VALUES against the tall contraction CVXR used through build 1.9.3.9115
##     (helper-reduced-tensor.R; "today" below means that build), with stored
##     zeros set aside on both sides: that contraction stored an entry only
##     where a stored tensor entry met a stored parameter entry.

## The fixed pattern of the A block (matrix columns before `ncol`) that
## upstream's problem_data_index gives.
rm_index_pattern <- function(rmat, ncol) {
  idx <- rmat@.cache$problem_data_index
  n <- idx$indptr[ncol + 1L]
  list(i = idx$indices[seq_len(n)], p = idx$indptr[seq_len(ncol + 1L)])
}

## `got` has the fixed pattern, and its entries that are not zero are today's.
rm_expect_fixed <- function(got, today, rmat, ncol, info = NULL) {
  expect_identical(list(i = got@i, p = got@p), rm_index_pattern(rmat, ncol),
                   info = info)
  expect_identical(Matrix::drop0(got), Matrix::drop0(today), info = info)
}

## A random tall tensor as 0-based triplets: `m` x (`xl` + 1) data matrix,
## `np` parameter columns (the last one is the constant), with duplicate
## (row, column) pairs, explicit zeros and a pair that cancels.
rm_random_triplets <- function(seed, m, xl, np, nnz) {
  set.seed(seed)
  ncol <- xl + 1L
  I <- sample.int(m * ncol, nnz, replace = TRUE) - 1L
  J <- sample.int(np, nnz, replace = TRUE) - 1L
  V <- round(rnorm(nnz), 3)
  V[sample.int(nnz, max(1L, nnz %/% 10L))] <- 0          # explicit zeros
  dup <- sample.int(nnz, max(1L, nnz %/% 5L))            # duplicates
  I <- c(I, I[dup]); J <- c(J, J[dup]); V <- c(V, round(rnorm(length(dup)), 3))
  ## (Through 1.9.3.9117 the index below was taken after I and J had grown, one
  ## longer than V, so the "canceling" value was NA.)
  same <- I == I[1L] & J == J[1L]
  I <- c(I, I[1L]); J <- c(J, J[1L]); V <- c(V, -sum(V[same]))
  list(I = I, J = J, V = V, m = m, xl = xl, ncol = ncol, np = np)
}

rm_tall <- function(tr, ncol = tr$ncol) {
  Matrix::sparseMatrix(i = tr$I + 1L, j = tr$J + 1L, x = tr$V,
                       dims = c(tr$m * ncol, tr$np))
}

## Today's (A, b) from the tall tensor, as apply_parameters computes it.
rm_today_Ab <- function(tall, pv, m, xl, keep_zeros, const_col) {
  pv_sparse <- Matrix::Matrix(pv, ncol = 1L, sparse = TRUE)
  zero_rows <- if (keep_zeros) ref_A_mapping_nonzero_rows(tall, xl, const_col = const_col)
  Ab <- ref_dpp_contract_reshape(tall, pv_sparse, m, xl + 1L, zero_rows = zero_rows)
  list(A = Ab[, seq_len(xl), drop = FALSE], b = as.numeric(Ab[, xl + 1L]))
}

rm_param_vectors <- function(np, seed) {
  set.seed(seed)
  one <- function(v) { v[np] <- 1; v }
  list(
    random = one(rnorm(np)),
    all_zero = one(numeric(np)),
    half_zero = one(ifelse(seq_len(np) %% 2L == 0L, 0, rnorm(np))),
    zero_offset = { v <- rnorm(np); v[np] <- 0; v },
    with_na = { v <- one(rnorm(np)); v[1L] <- NA_real_; v },
    with_inf = { v <- one(rnorm(np)); v[2L] <- Inf; v }
  )
}

## The whole point of the second half: what CVXR hands a solver is what CVXPY
## 1.9.4 hands it, entry for entry and bit for bit, at every parameter value
## -- including the all-zero setting, where every parameter-driven entry is a
## stored zero -- under both canonicalization backends.
## @cvxpy reductions/dcp2cone/cone_matrix_stuffing.py::ParamConeProg.apply_parameters
test_that("apply_parameters returns CVXPY 1.9.4's A, P, b, c and d, pattern and values", {
  require_solver("CLARABEL")
  require_solver("SCS")
  doc <- rm_fixture_read()
  expect_identical(doc$cvxpy_version, "1.9.4")
  expect_identical(length(doc$cases), 60L)
  for (backend in c("CPP", "COO")) {
    for (case in doc$cases) {
      info <- sprintf("%s, %s, keep_zeros = %s, backend %s", case$cell,
                      case$solver, isTRUE(case$keep_zeros), backend)
      expect_identical(rm_fixture_case_diffs(case, backend), character(0),
                       info = info)
    }
  }
})

## @cvxpy NONE
test_that("reduced contraction of (A | b): fixed pattern, today's values", {
  cases <- list(c(m = 7L, xl = 5L, np = 4L, nnz = 40L),
                c(m = 30L, xl = 12L, np = 9L, nnz = 150L),
                c(m = 3L, xl = 1L, np = 2L, nnz = 6L),
                c(m = 50L, xl = 40L, np = 300L, nnz = 900L))
  for (ci in seq_along(cases)) {
    cs <- cases[[ci]]
    tr <- rm_random_triplets(100L + ci, cs[["m"]], cs[["xl"]], cs[["np"]], cs[["nnz"]])
    ## upstream drops the tensor entries that are zero before it reduces
    tall <- Matrix::drop0(rm_tall(tr))
    const_col <- tr$np - 1L
    red <- .reduced_tensor_from_triplets(tr$I, tr$J, tr$V, tr$m, tr$ncol, tr$np)
    expect_identical(sum(red$red@x == 0), 0L)
    for (keep_zeros in c(FALSE, TRUE)) {
      rmat <- ReducedMat(red, tr$xl, const_col = const_col)
      reduced_mat_cache(rmat, keep_zeros = keep_zeros)
      pvs <- rm_param_vectors(tr$np, 7L + ci)
      for (nm in names(pvs)) {
        info <- sprintf("case %d, keep_zeros = %s, pv = %s", ci, keep_zeros, nm)
        today <- rm_today_Ab(tall, pvs[[nm]], tr$m, tr$xl, FALSE, const_col)
        got <- reduced_mat_get_matrix(rmat, pvs[[nm]], with_offset = TRUE)
        rm_expect_fixed(got$A, today$A, rmat, tr$xl, info = info)
        expect_identical(got$b, today$b, info = info)
      }
    }
  }
})

## @cvxpy NONE
test_that("reduced contraction of a quadratic-form tensor: fixed pattern, today's values", {
  for (seed in 1:3) {
    xl <- 9L; np <- 6L
    tr <- rm_random_triplets(200L + seed, m = xl, xl = xl - 1L, np = np, nnz = 60L)
    tall <- Matrix::drop0(rm_tall(tr))           # (xl * xl) x np
    red <- .reduced_tensor_from_triplets(tr$I, tr$J, tr$V, xl, xl, np)
    rmat <- ReducedMat(red, xl, quad_form = TRUE)
    reduced_mat_cache(rmat)
    pvs <- rm_param_vectors(np, 30L + seed)
    for (nm in names(pvs)) {
      pv_sparse <- Matrix::Matrix(pvs[[nm]], ncol = 1L, sparse = TRUE)
      today <- ref_dpp_contract_reshape(tall, pv_sparse, xl, xl)
      got <- reduced_mat_get_matrix(rmat, pvs[[nm]], with_offset = FALSE)
      rm_expect_fixed(got$A, today, rmat, xl, info = nm)
      expect_null(got$b)
    }
  }
})

## CVXPY SOURCE: canonInterface.py:114 `A.eliminate_zeros()`, before the rows
## are reduced: an entry that is zero once its duplicates are summed is not an
## entry, and a row left with none is not a reduced row.
## @cvxpy NONE
test_that("tensor entries that are zero are dropped before the rows are reduced", {
  m <- 3L; ncol <- 3L; np <- 2L
  ## flat row = row + column * m
  I <- c(0, 0, 4, 4, 8, 5)       # (0,0) twice, (1,1) twice, (2,2), (2,1)
  J <- c(0L, 0L, 0L, 1L, 1L, 1L)
  V <- c(2, -2, 1, 0, 3, 0)      # (0,0) cancels; (1,1) keeps one entry; (2,1) is 0
  red <- .reduced_tensor_from_triplets(I, J, V, m, ncol, np)
  expect_identical(dim(red$red), c(2L, np))
  expect_identical(red$red@x, c(1, 3))
  expect_identical(red$i, c(1L, 2L))
  expect_identical(red$p, c(0L, 0L, 1L, 2L))
  expect_identical(red$dim, c(m, ncol))
  ## nothing but zeros: no reduced row at all
  none <- .reduced_tensor_from_triplets(c(1, 1), c(0L, 0L), c(4, -4), m, ncol, np)
  expect_identical(dim(none$red), c(0L, np))
  expect_identical(none$i, integer(0))
  expect_identical(none$p, integer(ncol + 1L))
  ## a missing value is an entry, with or without a zero beside it
  na1 <- .reduced_tensor_from_triplets(c(1, 2), c(0L, 0L), c(NA, 5), m, ncol, np)
  expect_identical(na1$red@x, c(NA, 5))
  na2 <- .reduced_tensor_from_triplets(c(1, 2, 3), c(0L, 0L, 0L), c(NA, 0, 5), m, ncol, np)
  expect_identical(na2$red@x, c(NA, 5))
  expect_identical(na2$i, c(1L, 0L))
  expect_identical(na2$p, c(0L, 1L, 2L, 2L))
})

## @cvxpy NONE
test_that("nonzero_csc_array returns every stored entry, explicit zeros included", {
  ## CVXPY SOURCE: canonInterface.py:149-167
  A <- Matrix::sparseMatrix(i = c(1L, 3L, 2L), j = c(1L, 1L, 3L), x = c(5, 0, 7),
                            dims = c(3L, 3L))
  expect_identical(length(A@x), 3L)
  expect_identical(nonzero_csc_array(A), list(rows = c(0L, 2L, 1L), cols = c(0L, 0L, 2L)))
  empty <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                dims = c(2L, 4L))
  expect_identical(nonzero_csc_array(empty), list(rows = integer(0), cols = integer(0)))
})

## Reference row compression in R, for keys small enough to be exact.
rm_reference_reduce <- function(I, nrow, ncol) {
  u <- sort(unique(I))
  list(ci = match(I, u), ti = as.integer(u %% nrow),
       tp = as.integer(c(0L, cumsum(tabulate(u %/% nrow + 1L, nbins = ncol)))))
}

## @cvxpy NONE
test_that("the three row-compression paths agree with a reference", {
  nrow <- 1000L; ncol <- 2000L
  set.seed(11)
  ## (1) keys already nondecreasing, with repeats
  sorted_keys <- sort(sample.int(nrow * ncol, 500L, replace = TRUE) - 1L)
  ## (2) unsorted, key range comparable to the number of entries (direct table)
  dense_keys <- sample(c(sample.int(3000L, 800L, replace = TRUE) + 5000L))
  ## (3) unsorted, wide key range (sort and binary search)
  wide_keys <- sample.int(nrow * ncol, 300L, replace = TRUE) - 1L
  expect_true(is.unsorted(dense_keys)); expect_true(is.unsorted(wide_keys))
  expect_lt(diff(range(dense_keys)), 8 * length(dense_keys) + 1024)
  expect_gt(diff(range(wide_keys)), 8 * length(wide_keys) + 1024)
  for (keys in list(sorted_keys, dense_keys, wide_keys)) {
    got <- .reduce_flat_rows(as.double(keys), nrow, ncol)
    ref <- rm_reference_reduce(keys, nrow, ncol)
    expect_identical(got$ci, ref$ci)
    expect_identical(got$ti, ref$ti)
    expect_identical(got$tp, ref$tp)
  }
  ## the same keys through all three paths give the same reduction
  base <- .reduce_flat_rows(as.double(sorted_keys), nrow, ncol)
  perm <- sample(length(sorted_keys))
  shuffled <- .reduce_flat_rows(as.double(sorted_keys[perm]), nrow, ncol)
  expect_identical(shuffled$ti, base$ti)
  expect_identical(shuffled$tp, base$tp)
  expect_identical(shuffled$ci, base$ci[perm])
  ## no entries at all
  empty <- .reduce_flat_rows(numeric(0), 4L, 3L)
  expect_identical(empty, list(ci = integer(0), ti = integer(0), tp = integer(4L)))
  empty0 <- .reduce_flat_rows(numeric(0), 0L, 3L)
  expect_identical(empty0$tp, integer(4L))
})

## @cvxpy NONE
test_that("flat rows beyond the 32-bit range are reduced exactly", {
  ## A 100,000 x 60,000 data matrix: 6e9 flat rows, far past 2^31 - 1, where
  ## the tall tensor cannot be an R Matrix at all.
  m <- 100000L; xl <- 59999L; ncol <- xl + 1L; np <- 3L
  rows <- c(0L, 99999L, 5L, 99999L, 12345L, 5L, 77L)
  cols <- c(0L, 59999L, 40000L, 21475L, 59998L, 40000L, 30000L)
  I <- as.double(rows) + as.double(cols) * m
  expect_gt(max(I), 2^31)
  J <- c(0L, 2L, 1L, 0L, 2L, 2L, 1L)
  V <- c(1.5, -2, 3, 4, 5, 0.25, -7)
  red <- .reduced_tensor_from_triplets(I, J, V, m, ncol, np)
  expect_identical(dim(red$red), c(6L, np))          # (5, 40000) appears twice
  expect_identical(red$dim, c(m, ncol))
  expect_identical(length(red$p), ncol + 1L)
  rmat <- ReducedMat(red, xl, const_col = np - 1L)
  reduced_mat_cache(rmat)
  pv <- c(2, -3, 1)
  got <- reduced_mat_get_matrix(rmat, pv)
  ## the data matrix built directly from the triplets
  M <- Matrix::sparseMatrix(i = rows + 1L, j = cols + 1L, x = V * pv[J + 1L],
                            dims = c(m, ncol))
  expect_identical(got$A, M[, seq_len(xl), drop = FALSE])
  expect_identical(got$b, as.numeric(M[, ncol]))
  ## The pattern is fixed. With both non-constant parameters at 0: the two A
  ## entries the constant feeds are nonzero, and the three A entries fed only
  ## by a parameter are stored as zeros ((5, 40000) is fed by both).
  got0 <- reduced_mat_get_matrix(rmat, c(0, 0, 1))
  expect_identical(Matrix::nnzero(got0$A), 2L)
  expect_identical(length(got0$A@x), 5L)
  expect_identical(list(got0$A@i, got0$A@p), list(got$A@i, got$A@p))
  expect_identical(got0$A[c(1L, 6L, 78L, 12346L, 100000L),
                          c(1L, 21476L, 30001L, 40001L, 59999L)]@x,
                   c(0, 0, 0, 0.25, 5))
  ## keep_zeros changes nothing: those entries are stored already
  reduced_mat_cache(rmat, keep_zeros = TRUE)
  expect_identical(reduced_mat_get_matrix(rmat, c(0, 0, 1)), got0)
})

## @cvxpy NONE
test_that("row compression rejects keys it cannot place", {
  expect_error(.reduced_tensor_from_triplets(12, 0L, 1, 3L, 4L, 2L),
               "outside the matrix")
  expect_error(.reduced_tensor_from_triplets(-1, 0L, 1, 3L, 4L, 2L),
               "not a nonnegative integer")
  expect_error(.reduced_tensor_from_triplets(1.5, 0L, 1, 3L, 4L, 2L),
               "not a nonnegative integer")
  expect_error(.reduced_tensor_from_triplets(NA_real_, 0L, 1, 3L, 4L, 2L),
               "not a nonnegative integer")
  expect_error(.reduced_tensor_call(stop("reduce_rows: more than 2^31 - 1 stored entries")),
               "ignore_dpp")
})

## @cvxpy NONE
test_that("ReducedMat caches once, and only what was asked for", {
  tr <- rm_random_triplets(5L, 6L, 4L, 3L, 30L)
  red <- .reduced_tensor_from_triplets(tr$I, tr$J, tr$V, tr$m, tr$ncol, tr$np)
  rmat <- ReducedMat(red, tr$xl, const_col = tr$np - 1L)
  expect_null(rmat@.cache$reduced_mat)
  reduced_mat_cache(rmat)
  expect_s4_class(rmat@.cache$reduced_mat, "dgCMatrix")
  expect_true(all(c("indices", "indptr", "shape") %in%
                    names(rmat@.cache$problem_data_index)))
  expect_identical(rmat@.cache$problem_data_index$shape, c(tr$m, tr$ncol))
  expect_null(rmat@.cache$mapping_nonzero)
  reduced_mat_cache(rmat, keep_zeros = TRUE)
  expect_type(rmat@.cache$mapping_nonzero, "integer")
  ## a second call recomputes nothing
  rmat@.cache$reduced_mat <- "sentinel"
  rmat@.cache$mapping_nonzero <- "sentinel"
  reduced_mat_cache(rmat, keep_zeros = TRUE)
  expect_identical(rmat@.cache$reduced_mat, "sentinel")
  expect_identical(rmat@.cache$mapping_nonzero, "sentinel")
  ## null case short-circuits
  nullmat <- ReducedMat(NULL, 3L, quad_form = TRUE)
  reduced_mat_cache(nullmat, keep_zeros = TRUE)
  expect_identical(length(ls(nullmat@.cache, all.names = TRUE)), 0L)
  ## shape disagreeing with var_len is a bug, reported as one
  expect_error(reduced_mat_cache(ReducedMat(red, tr$xl + 1L)), "expected")
})

## @cvxpy NONE
test_that("an empty tensor reduces and contracts to an empty matrix", {
  red <- .reduced_tensor_from_triplets(numeric(0), integer(0), numeric(0), 0L, 4L, 2L)
  rmat <- ReducedMat(red, 3L)
  reduced_mat_cache(rmat, keep_zeros = TRUE)
  got <- reduced_mat_get_matrix(rmat, c(5, 1))
  expect_identical(dim(got$A), c(0L, 3L))
  expect_identical(got$b, numeric(0))
  ## rows but no entries
  red2 <- .reduced_tensor_from_triplets(numeric(0), integer(0), numeric(0), 5L, 4L, 2L)
  rmat2 <- ReducedMat(red2, 3L)
  reduced_mat_cache(rmat2)
  got2 <- reduced_mat_get_matrix(rmat2, c(5, 1))
  expect_identical(dim(got2$A), c(5L, 3L))
  expect_identical(length(got2$A@x), 0L)
  expect_identical(got2$b, numeric(5L))
})

## Canonical-form LinOps of parametric expressions under both backends: the
## reduced tensor must contract to exactly what the tall tensor contracts to.
## @cvxpy NONE
test_that("get_problem_matrix_tensor(reduced = TRUE) matches the tall tensor on both backends", {
  x <- Variable(3L); X <- Variable(c(2L, 3L))
  P <- Parameter(c(2L, 3L)); q <- Parameter(2L); s <- Parameter(); Q <- Parameter(c(3L, 3L))
  vars <- list(x, X)
  sizes <- vapply(vars, function(v) as.integer(prod(dim(v))), integer(1L))
  id_to_col <- as.integer(cumsum(c(0L, sizes))[seq_along(sizes)])
  names(id_to_col) <- vapply(vars, function(v) as.character(.id(v)), "")
  var_length <- sum(sizes)
  pts <- list(); pim <- list(); off <- 0L
  for (p in list(P, q, s, Q)) {
    sz <- as.integer(prod(dim(p)))
    pts[[as.character(.id(p))]] <- sz; pim[[as.character(.id(p))]] <- off; off <- off + sz
  }
  pts[["-1"]] <- 1L; pim[["-1"]] <- off
  np <- off + 1L
  exprs <- list(P %*% x + q, X %*% Q, s * x + 1, P * X, sum(P %*% x) + s,
                t(P) %*% c(1, 2) - x, (Q %*% x)[2:3] + q, -P + X,
                matrix(c(1, 2, 3, 4), 2) %*% P %*% x, 2 * x)
  lins <- lapply(exprs, function(e) canonical_form(e)[[1L]])
  m <- sum(vapply(lins, function(l) as.integer(prod(l$shape)), integer(1L)))
  set.seed(3)
  pvs <- list(c(rnorm(np - 1L), 1), c(numeric(np - 1L), 1),
              c(ifelse(seq_len(np - 1L) %% 3L == 0L, 0, 1), 1))
  for (backend in c("CPP", "COO")) {
    tall <- get_problem_matrix_tensor(lins, id_to_col, var_length, pts, pim,
                                      canon_backend = backend)
    red <- get_problem_matrix_tensor(lins, id_to_col, var_length, pts, pim,
                                     canon_backend = backend, reduced = TRUE)
    tall <- Matrix::drop0(tall)
    expect_identical(red$dim, c(m, var_length + 1L), info = backend)
    expect_identical(ncol(red$red), np, info = backend)
    u <- sort(unique(methods::as(tall, "TsparseMatrix")@i))
    expect_identical(red$i, as.integer(u %% m), info = backend)
    expect_identical(nrow(red$red), length(u), info = backend)
    for (keep_zeros in c(FALSE, TRUE)) {
      rmat <- ReducedMat(red, var_length, const_col = pim[["-1"]])
      reduced_mat_cache(rmat, keep_zeros = keep_zeros)
      for (pv in pvs) {
        today <- rm_today_Ab(tall, pv, m, var_length, FALSE, pim[["-1"]])
        got <- reduced_mat_get_matrix(rmat, pv)
        rm_expect_fixed(got$A, today$A, rmat, var_length, info = backend)
        expect_identical(got$b, today$b, info = backend)
      }
    }
  }
  ## no LinOps at all, COO leg
  empty <- get_problem_matrix_tensor(list(), id_to_col, var_length, pts, pim,
                                     canon_backend = "COO", reduced = TRUE)
  expect_identical(empty$dim, c(0L, var_length + 1L))
  expect_identical(dim(empty$red), c(0L, np))
})

# -- Stage 2: the solve path uses the reduced tensor ---------------------------

## A small DPP problem with an equality, inequalities and an exponential cone
## (so that format_constraints permutes rows), compiled and solved once.
rm_solved_problem <- function(pv = c(1, 2), solver = "CLARABEL") {
  x <- Variable(3L); p <- Parameter(2L); value(p) <- pv
  prob <- Problem(Minimize(sum(exp(x)) + p[1] * x[1]),
                  list(p[2] * x[2] + x[3] >= -1, sum(x) == p[1], x <= 4))
  psolve(prob, solver = solver)
  list(prob = prob, p = p, pp = prob@.cache$param_prog)
}

## @cvxpy reductions/dcp2cone/cone_matrix_stuffing.py::ParamConeProg.__init__
test_that("a ParamConeProg holds reduced tensors and a ReducedMat for A and for P", {
  require_solver("CLARABEL")
  pp <- rm_solved_problem()$pp
  expect_true(isTRUE(pp@formatted))
  expect_named(pp@A_tensor, c("red", "i", "p", "dim"))
  expect_identical(pp@A_tensor$dim[2L], pp@x_length + 1L)
  expect_true(S7::S7_inherits(pp@reduced_A, ReducedMat))
  expect_identical(pp@reduced_A@matrix_data, pp@A_tensor)
  expect_identical(pp@reduced_A@const_col, pp@param_id_to_col[["-1"]])
  ## no quadratic objective: the null ReducedMat, as upstream's ReducedMat(None, ...)
  expect_null(pp@P_tensor)
  expect_null(pp@reduced_P@matrix_data)
  ## a quadratic objective: P is a reduced tensor of an (n, n) matrix
  x <- Variable(4L); g <- Parameter(nonneg = TRUE); value(g) <- 2
  qp <- Problem(Minimize(g * sum_squares(x) + sum(x)), list(x >= -1))
  psolve(qp, solver = "CLARABEL")
  qpp <- qp@.cache$param_prog
  expect_identical(qpp@P_tensor$dim, c(qpp@x_length, qpp@x_length))
  expect_true(isTRUE(qpp@reduced_P@quad_form))
  expect_identical(qpp@reduced_P@matrix_data, qpp@P_tensor)
})

## @cvxpy reductions/dcp2cone/cone_matrix_stuffing.py::ParamConeProg.apply_parameters
test_that("apply_parameters keeps one pattern at every parameter value, with today's values", {
  require_solver("CLARABEL")
  h <- rm_solved_problem(c(1, 0))        # p[2] = 0: one entry of A is zero now
  pp <- h$pp; xl <- pp@x_length
  tall <- Matrix::drop0(rt_to_tall(pp@A_tensor))
  m <- pp@A_tensor$dim[1L]
  const_col <- pp@param_id_to_col[["-1"]]
  ref <- function() {
    pv <- get_parameter_vector(pp@param_to_size, pp@param_id_to_col, pp@parameters)
    rm_today_Ab(tall, pv, m, xl, FALSE, const_col)
  }
  plain <- apply_parameters(pp)
  rm_expect_fixed(plain$A, ref()$A, pp@reduced_A, xl)
  expect_identical(plain$b, ref()$b)
  ## the entry p[2] drives is stored, as a zero
  expect_gt(sum(plain$A@x == 0), 0L)
  ## keep_zeros asks for entries that are stored already (utilities.py:138-140,
  ## canonInterface.py:240-246), and caches the mapping
  kz <- apply_parameters(pp, keep_zeros = TRUE)
  expect_identical(kz, plain)
  expect_type(pp@reduced_A@.cache$mapping_nonzero, "integer")
  expect_identical(apply_parameters(pp), plain)
  ## other parameter values: the same pattern, the tensors unchanged
  for (pv2 in list(c(0, 0), c(-2, 3), c(0.5, 1e-300))) {
    value(h$p) <- pv2
    got <- apply_parameters(pp)
    expect_identical(list(got$A@i, got$A@p), list(plain$A@i, plain$A@p))
    rm_expect_fixed(got$A, ref()$A, pp@reduced_A, xl)
    expect_identical(got$b, ref()$b)
    expect_identical(apply_parameters(pp, keep_zeros = TRUE), got)
  }
})

## @cvxpy reductions/dcp2cone/cone_matrix_stuffing.py::ParamConeProg.apply_param_jac
test_that("apply_param_jac on the reduced rows equals the dense adjoint", {
  require_solver("CLARABEL")
  pp <- rm_solved_problem()$pp
  xl <- pp@x_length; m <- pp@A_tensor$dim[1L]
  tall <- rt_to_tall(pp@A_tensor)
  for (seed in 1:4) {
    set.seed(seed)
    delc <- rnorm(xl); delb <- rnorm(m)
    ## a sparse delA with entries on and off the tensor's rows
    delA <- Matrix::sparseMatrix(i = sample.int(m, 2L * m, replace = TRUE),
                                 j = sample.int(xl, 2L * m, replace = TRUE),
                                 x = rnorm(2L * m), dims = c(m, xl))
    got <- apply_param_jac(pp, delc, delA, delb)
    ## the adjoint as it was computed through 1.9.3.9115
    dpv <- as.numeric(matrix(delc, nrow = 1L) %*% pp@c_tensor[seq_len(xl), , drop = FALSE]) +
      as.numeric(matrix(c(as.numeric(delA), delb), nrow = 1L) %*% tall)
    expect_identical(names(got), as.character(pp@parameters[[1L]]@id))
    col0 <- pp@param_id_to_col[[names(got)]]
    expect_identical(as.numeric(got[[1L]]), dpv[col0 + 1:2], info = seed)
    expect_identical(dim(got[[1L]]), pp@parameters[[1L]]@shape)
  }
})

## The 2^31 row limit (user decision 2). Through 1.9.3.9115 this stopped in C++
## with "flattened tensor row exceeds the integer limit".
## @cvxpy NONE
test_that("an LP whose tall tensor would have more than 2^31 rows compiles and re-solves", {
  require_solver("CLARABEL")
  m <- 100000L; n <- 21475L
  expect_gt(as.numeric(m) * (n + 1), 2^31)
  x <- Variable(n); p <- Parameter(nonneg = TRUE); value(p) <- 1
  Am <- as_cvxr_expr(Matrix::sparseMatrix(
    i = seq_len(m), j = ((seq_len(m) - 1L) %% n) + 1L, x = 1, dims = c(m, n)))
  prob <- Problem(Minimize(sum(x)), list(Am %*% x >= -p))
  expect_equal(psolve(prob, solver = "CLARABEL"), -n, tolerance = 1e-6)
  pp <- prob@.cache$param_prog
  expect_identical(pp@A_tensor$dim, c(m, n + 1L))
  expect_lte(nrow(pp@A_tensor$red), 2L * m)
  value(p) <- 2.5
  expect_equal(psolve(prob, solver = "CLARABEL"), -2.5 * n, tolerance = 1e-6)
  expect_identical(prob@.cache$param_prog, pp)
})
