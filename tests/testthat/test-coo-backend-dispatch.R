## Stage 7a of the COO backend port (ADR D_PERF.11; mapping note section 6.5,
## 6.6, 7.3, 7.5): the backend dispatch inside cvxcore/r/canonInterface.R.
##
## The two entry points take `canon_backend`; NULL resolves through the R
## option `CVXR.default_canon_backend`, then the environment variable
## `CVXR_DEFAULT_CANON_BACKEND`, then "CPP". These tests compare the two
## backends on the same LinOp trees, as assembled matrices (entry order and
## explicit zeros are not comparable; mapping note 5.1).

## Evaluate `code` with the default backend set (or cleared) and restore both
## the option and the environment variable afterwards.
with_canon_default <- function(option, env, code) {
  old_opt <- options(CVXR.default_canon_backend = option)
  old_env <- Sys.getenv("CVXR_DEFAULT_CANON_BACKEND", unset = NA_character_)
  if (is.null(env)) Sys.unsetenv("CVXR_DEFAULT_CANON_BACKEND")
  else Sys.setenv(CVXR_DEFAULT_CANON_BACKEND = env)
  on.exit({
    options(old_opt)
    if (is.na(old_env)) Sys.unsetenv("CVXR_DEFAULT_CANON_BACKEND")
    else Sys.setenv(CVXR_DEFAULT_CANON_BACKEND = old_env)
  })
  force(code)
}

## Column offsets of a list of variables, in order.
dispatch_id_to_col <- function(vars) {
  sizes <- vapply(vars, function(v) as.integer(prod(dim(v))), integer(1L))
  offs <- as.integer(cumsum(c(0L, sizes))[seq_along(sizes)])
  names(offs) <- vapply(vars, function(v) as.character(CVXR:::.id(v)), "")
  list(id_to_col = offs, var_length = sum(sizes))
}

## Run the parameter-free entry point under both backends on the canonical
## forms of `exprs` and compare the assembled (A | b) matrix and const_vec.
expect_backends_agree <- function(exprs, vars, info = NULL) {
  map <- dispatch_id_to_col(vars)
  lins <- lapply(exprs, function(e) CVXR:::canonical_form(e)[[1L]])
  nr <- sum(vapply(lins, function(l) as.integer(prod(l$shape)), integer(1L)))
  asm <- function(r) {
    m <- Matrix::sparseMatrix(i = r$I + 1L, j = r$J + 1L, x = r$V,
                              dims = c(nr, map$var_length + 1L))
    as.matrix(m)
  }
  cpp <- get_problem_matrix(lins, map$id_to_col, map$var_length,
                            canon_backend = "CPP")
  coo <- get_problem_matrix(lins, map$id_to_col, map$var_length,
                            canon_backend = "COO")
  expect_identical(typeof(coo$I), "integer", info = info)
  expect_identical(typeof(coo$J), "integer", info = info)
  expect_identical(dim(coo$const_vec), dim(cpp$const_vec), info = info)
  expect_equal(asm(coo), asm(cpp), tolerance = 1e-12, info = info)
  expect_equal(coo$const_vec, cpp$const_vec, tolerance = 1e-12, info = info)
  invisible(list(cpp = asm(cpp), coo = asm(coo)))
}

# -- default backend ---------------------------------------------------------

## @cvxpy NONE
test_that("get_default_canon_backend: option, then environment variable, then CPP", {
  expect_identical(with_canon_default(NULL, NULL, get_default_canon_backend()), "CPP")
  expect_identical(with_canon_default(NULL, "COO", get_default_canon_backend()), "COO")
  expect_identical(with_canon_default("COO", NULL, get_default_canon_backend()), "COO")
  ## the option wins over the environment variable
  expect_identical(with_canon_default("CPP", "COO", get_default_canon_backend()), "CPP")
  expect_identical(DEFAULT_CANON_BACKEND, CPP_CANON_BACKEND)
  expect_identical(c(CPP_CANON_BACKEND, COO_CANON_BACKEND), c("CPP", "COO"))
  expect_identical(DPP_PARAM_THRESHOLD, 1000)
})

## Upstream checks the class of the backend object for each registered name and
## a KeyError for an unknown one. CVXR has no backend object; what survives is
## the unknown-name error, which is match.arg's (user decision 8).
## @cvxpy test_python_backends.py::TestBackendInstance::test_get_backend
test_that("an unknown backend name is rejected by match.arg", {
  expect_identical(.resolve_canon_backend("CPP"), "CPP")
  expect_identical(.resolve_canon_backend("COO"), "COO")
  expect_identical(with_canon_default("COO", NULL, .resolve_canon_backend(NULL)), "COO")
  for (bad in c("notabackend", "SCIPY", "RUST", "coo")) {
    expect_error(.resolve_canon_backend(bad), "should be one of", info = bad)
  }
  ## a bad default is caught at the point of use, as upstream's
  ## 'Unknown backend' is
  expect_error(with_canon_default("SCIPY", NULL, .resolve_canon_backend(NULL)),
               "should be one of")
  ## An empty variable exists only on Unix-alikes: on Windows,
  ## Sys.setenv(FOO = "") unsets FOO (?Sys.setenv).
  if (.Platform$OS.type != "windows") {
    expect_error(with_canon_default(NULL, "", .resolve_canon_backend(NULL)),
                 "should be one of")
  }
  x <- Variable(2L)
  lin <- CVXR:::canonical_form(2 * x)[[1L]]
  ids <- dispatch_id_to_col(list(x))
  expect_error(get_problem_matrix(list(lin), ids$id_to_col, 2L, canon_backend = "SCIPY"),
               "should be one of")
})

# -- parameter-free entry point: the adapter ----------------------------------

## @cvxpy NONE
test_that("get_problem_matrix: COO equals cvxcore on affine atoms", {
  x <- Variable(3L); y <- Variable(2L); X <- Variable(c(2L, 3L)); Z <- Variable(c(3L, 3L))
  vars <- list(x, y, X, Z)
  A <- matrix(c(1, 0, 3, 4, 5, 0), 2)
  B <- matrix(c(2, -1, 0, 0.5, 1, 3, 0, 0, 4), 3)
  cases <- list(
    matmul_plus_const = A %*% x + c(1, 2),
    rmul = X %*% B,
    left_and_right = A %*% Z %*% t(A),
    sum_all = sum(X) - 3,
    sum_axis1 = sum_entries(X, axis = 1),
    sum_axis2 = sum_entries(X, axis = 2),
    transpose = t(X) %*% c(1, 2) - x,
    index = vec(X)[2:5] * 2,
    index_2d = Z[2:3, c(1, 3)],
    neg = -Z + B,
    elementwise = A * X,
    div = X / (A + 2),
    div_scalar = x / 4,
    reshape = reshape_expr(X, c(3L, 2L)),
    hstack = hstack(X, A),
    vstack = vstack(X, t(x)),
    diag_vec = DiagVec(x),
    diag_mat = DiagMat(Z),
    trace = matrix_trace(B %*% Z),
    upper_tri = upper_tri(Z),
    kron_r = kron(A, Z),
    kron_l = kron(Z, A),
    conv = conv(c(1, -2, 3), x),
    promote = x + 1,
    scalar_times = 2.5 * y,
    constant_only = Constant(A)
  )
  for (nm in names(cases)) expect_backends_agree(list(cases[[nm]]), vars, info = nm)
  ## several trees in one call: the row offsets accumulate (base.py:536-540)
  expect_backends_agree(unname(cases[c("matmul_plus_const", "sum_all", "rmul", "index")]),
                        vars, info = "stacked")
})

## Mapping note 7.5: constant input classes through COO against cvxcore.
## @cvxpy NONE
test_that("get_problem_matrix: COO equals cvxcore for every class of constant", {
  x <- Variable(3L)
  dense <- matrix(c(1, 0, 3, 4, 5, 0, 7, 8, 9), 3)
  int <- matrix(1:9, 3)
  lgl <- matrix(c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE), 3)
  dgc <- Matrix::sparseMatrix(i = c(1L, 2L, 3L, 3L), j = c(1L, 2L, 2L, 3L),
                              x = c(2, 0, -1, 4), dims = c(3L, 3L))  # a stored zero
  expect_true(any(dgc@x == 0))
  dsc <- Matrix::forceSymmetric(Matrix::Matrix(crossprod(dense), sparse = TRUE))
  ddi <- Matrix::Diagonal(3L, c(1, -2, 3))
  consts <- list(dense = dense, integer = int, logical = lgl, dgCMatrix = dgc,
                 dsCMatrix = dsc, ddiMatrix = ddi)
  for (nm in names(consts)) {
    K <- as_cvxr_expr(consts[[nm]])
    res <- expect_backends_agree(list(K %*% x, K * DiagVec(x), K + DiagVec(x)),
                                 list(x), info = nm)
    ## and both equal the plain arithmetic
    expect_equal(res$coo[1:3, 1:3], unname(as.matrix(consts[[nm]]) * 1), info = nm)
  }
})

## Mapping note 7.5 and 5.14: `div` reads the divisor's stored entries.
## @cvxpy NONE
test_that("get_problem_matrix: COO equals cvxcore for div by a sparse constant", {
  X <- Variable(c(2L, 2L))
  full <- Matrix::sparseMatrix(i = c(1L, 2L, 1L, 2L), j = c(1L, 1L, 2L, 2L),
                               x = c(2, 4, 5, 8), dims = c(2L, 2L))
  res <- expect_backends_agree(list(X / as_cvxr_expr(full)), list(X), info = "full")
  expect_equal(diag(res$coo[, 1:4]), 1 / c(2, 4, 5, 8))

  ## A divisor with a zero: the COO backend stops, as CVXPY's does
  ## (coo_backend.py div). cvxcore does not: it drops the entry for a zero
  ## that is not stored (the coefficient becomes 0) and returns Inf for a
  ## stored one. The two backends differ here by design.
  map <- dispatch_id_to_col(list(X))
  for (divisor in list(
    implicit = Matrix::sparseMatrix(i = c(1L, 2L, 2L), j = c(1L, 1L, 2L),
                                    x = c(2, 4, 8), dims = c(2L, 2L)),
    stored = Matrix::sparseMatrix(i = c(1L, 2L, 1L, 2L), j = c(1L, 1L, 2L, 2L),
                                  x = c(2, 4, 0, 8), dims = c(2L, 2L)),
    dense = matrix(c(2, 4, 0, 8), 2))) {
    lin <- CVXR:::canonical_form(X / as_cvxr_expr(divisor))[[1L]]
    expect_error(get_problem_matrix(list(lin), map$id_to_col, 4L, canon_backend = "COO"),
                 "COO canonicalization backend: Division by zero")
    cpp <- get_problem_matrix(list(lin), map$id_to_col, 4L, canon_backend = "CPP")
    expect_true(length(cpp$V) == 3L || any(is.infinite(cpp$V)))
  }
})

## @cvxpy NONE
test_that("get_problem_matrix under COO: empty input, constr_offsets, integer types", {
  res <- get_problem_matrix(list(), canon_backend = "COO")
  ref <- get_problem_matrix(list(), canon_backend = "CPP")
  expect_identical(res$V, numeric(0))
  expect_identical(res$I, integer(0))
  expect_identical(res$J, integer(0))
  expect_identical(dim(res$const_vec), dim(ref$const_vec))

  x <- Variable(2L)
  lin <- CVXR:::canonical_form(2 * x)[[1L]]
  ids <- dispatch_id_to_col(list(x))
  expect_error(
    get_problem_matrix(list(lin), ids$id_to_col, 2L, constr_offsets = 0L,
                       canon_backend = "COO"),
    "constr_offsets.*not supported by the COO"
  )
})

## The default reaches both entry points, so a whole solve can be switched.
## @cvxpy NONE
test_that("get_problem_matrix: NULL follows the default backend", {
  x <- Variable(3L)
  A <- matrix(c(1, 0, 3, 4, 5, 0), 2)
  lin <- CVXR:::canonical_form(A %*% x + c(1, 2))[[1L]]
  ids <- dispatch_id_to_col(list(x))
  cpp <- get_problem_matrix(list(lin), ids$id_to_col, 3L, canon_backend = "CPP")
  coo <- get_problem_matrix(list(lin), ids$id_to_col, 3L, canon_backend = "COO")
  ## the two backends emit entries in different orders on this tree, which is
  ## what tells them apart here
  expect_false(identical(cpp$V, coo$V))
  expect_identical(
    with_canon_default("COO", NULL, get_problem_matrix(list(lin), ids$id_to_col, 3L)), coo)
  expect_identical(
    with_canon_default(NULL, "COO", get_problem_matrix(list(lin), ids$id_to_col, 3L)), coo)
  expect_identical(
    with_canon_default("CPP", "COO", get_problem_matrix(list(lin), ids$id_to_col, 3L)), cpp)
  ## an explicit argument wins over the default
  expect_identical(
    with_canon_default("COO", NULL,
                       get_problem_matrix(list(lin), ids$id_to_col, 3L, canon_backend = "CPP")),
    cpp)
})

# -- parametric entry point ---------------------------------------------------

## Parametric trees through both backends: same sparse tensor.
## @cvxpy NONE
test_that("get_problem_matrix_tensor: COO equals cvxcore on parametric trees", {
  x <- Variable(3L); X <- Variable(c(2L, 3L))
  P <- Parameter(c(2L, 3L)); q <- Parameter(2L); s <- Parameter(); Q <- Parameter(c(3L, 3L))
  ids <- dispatch_id_to_col(list(x, X))
  pid <- function(p) as.character(CVXR:::.id(p))
  pts <- list(); pim <- list(); off <- 0L
  for (p in list(P, q, s, Q)) {
    sz <- as.integer(prod(dim(p)))
    pts[[pid(p)]] <- sz; pim[[pid(p)]] <- off; off <- off + sz
  }
  pts[["-1"]] <- 1L; pim[["-1"]] <- off
  cases <- list(
    param_mul = P %*% x + q,
    param_rmul = X %*% Q,
    scalar_param = s * x + 1,
    param_elementwise = P * X,
    param_sum = sum(P %*% x) + s,
    param_transpose = t(P) %*% c(1, 2) - x,
    param_index = (Q %*% x)[2:3] + q,
    param_neg = -P + X,
    const_times_param = matrix(c(1, 2, 3, 4), 2) %*% P %*% x,
    param_free = 2 * x
  )
  for (nm in names(cases)) {
    lin <- CVXR:::canonical_form(cases[[nm]])[[1L]]
    cpp <- get_problem_matrix_tensor(list(lin), ids$id_to_col, ids$var_length, pts, pim,
                                     canon_backend = "CPP")
    coo <- get_problem_matrix_tensor(list(lin), ids$id_to_col, ids$var_length, pts, pim,
                                     canon_backend = "COO")
    expect_s4_class(coo, "dgCMatrix")
    expect_identical(dim(coo), dim(cpp), info = nm)
    expect_equal(as.matrix(coo), as.matrix(cpp), tolerance = 1e-12, info = nm)
    expect_true(any(as.matrix(cpp) != 0), info = nm)
  }
  ## all trees in one call, and the default switch
  lins <- lapply(unname(cases), function(e) CVXR:::canonical_form(e)[[1L]])
  cpp <- get_problem_matrix_tensor(lins, ids$id_to_col, ids$var_length, pts, pim,
                                   canon_backend = "CPP")
  coo <- with_canon_default("COO", NULL,
    get_problem_matrix_tensor(lins, ids$id_to_col, ids$var_length, pts, pim))
  expect_equal(as.matrix(coo), as.matrix(cpp), tolerance = 1e-12)
})

## canonInterface.py:303-309: empty linOps give an empty matrix of the output
## shape without building a backend.
## @cvxpy NONE
test_that("get_problem_matrix_tensor under COO: empty linOps", {
  pts <- list("5" = 4L, "-1" = 1L); pim <- list("5" = 0L, "-1" = 4L)
  coo <- get_problem_matrix_tensor(list(), integer(0), 3L, pts, pim, canon_backend = "COO")
  cpp <- get_problem_matrix_tensor(list(), integer(0), 3L, pts, pim, canon_backend = "CPP")
  expect_identical(dim(coo), c(0L, 5L))
  expect_identical(dim(coo), dim(cpp))
  expect_identical(length(coo@x), 0L)
})

## Mapping note section 10, points e and f: a C++ error reaches the user
## through cli with its text kept; a parameter id missing from param_to_size
## raises, as upstream (cvxcore skips it silently).
## @cvxpy NONE
test_that("a COO backend error is re-raised through cli with its text", {
  x <- Variable(3L); P <- Parameter(c(2L, 3L))
  lin <- CVXR:::canonical_form(P %*% x)[[1L]]
  ids <- dispatch_id_to_col(list(x))
  pts <- list("-1" = 1L); pim <- list("-1" = 0L)
  err <- tryCatch(
    get_problem_matrix_tensor(list(lin), ids$id_to_col, 3L, pts, pim, canon_backend = "COO"),
    error = identity)
  expect_s3_class(err, "rlang_error")
  expect_match(conditionMessage(err), "COO canonicalization backend: ")
  expect_match(conditionMessage(err), as.character(CVXR:::.id(P)), fixed = TRUE)
  ## the same tree under the adapter
  expect_error(get_problem_matrix(list(lin), ids$id_to_col, 3L, canon_backend = "COO"),
               class = "rlang_error")
})

## Mapping note 7.5 and 5.12 (limit 1): a tensor whose flattened row index
## does not fit an R integer stops cleanly.
## @cvxpy NONE
test_that("a tensor too tall for an integer row index stops cleanly under COO", {
  n <- 50000L
  lin <- create_var(n, 7L)
  pts <- list("-1" = 1L); pim <- list("-1" = 0L)
  expect_error(
    get_problem_matrix_tensor(list(lin), c("7" = 0L), n, pts, pim, canon_backend = "COO"),
    "COO canonicalization backend: .*exceeds the integer limit"
  )
})

# -- whole problems under each default ----------------------------------------

## Mapping note 7.3: the same problem, built fresh, compiled and solved under
## each default backend; the stuffed tensors agree and so do the solutions.
## @cvxpy NONE
test_that("a DPP problem gives the same tensors and solution under CPP and COO", {
  require_solver("CLARABEL")
  run <- function(backend) {
    with_canon_default(backend, NULL, {
      x <- Variable(4L); P <- Parameter(c(3L, 4L)); q <- Parameter(3L)
      g <- Parameter(nonneg = TRUE)
      set.seed(1)
      value(P) <- matrix(rnorm(12), 3); value(q) <- rnorm(3); value(g) <- 0.5
      prob <- Problem(Minimize(sum_squares(P %*% x - q) + g * norm1(x)),
                      list(x >= -1, sum(x) == 1))
      v1 <- psolve(prob, solver = "CLARABEL")
      x1 <- value(x)
      pp <- prob@.cache$param_prog
      value(q) <- c(1, -1, 2); value(g) <- 2
      v2 <- psolve(prob, solver = "CLARABEL")
      list(v = c(v1, v2), x1 = x1, x2 = value(x), A = as.matrix(rt_to_tall(pp@A_tensor)),
           c = as.matrix(pp@c_tensor), status = status(prob))
    })
  }
  cpp <- run("CPP"); coo <- run("COO")
  expect_identical(coo$status, "optimal")
  expect_identical(dim(coo$A), dim(cpp$A))
  expect_equal(coo$A, cpp$A, tolerance = 1e-12)
  expect_equal(coo$c, cpp$c, tolerance = 1e-12)
  expect_equal(coo$v, cpp$v, tolerance = 1e-8)
  expect_equal(coo$x1, cpp$x1, tolerance = 1e-6)
  expect_equal(coo$x2, cpp$x2, tolerance = 1e-6)
})

## @cvxpy NONE
test_that("parameter-free problems give the same solution under CPP and COO", {
  require_solver("CLARABEL")
  run <- function(backend) {
    with_canon_default(backend, NULL, {
      set.seed(3)
      A <- matrix(rnorm(20), 5); b <- rnorm(5)
      x <- Variable(4L)
      lp <- Problem(Minimize(sum(x)), list(A %*% x <= b + 5, x >= -2))
      qp <- Problem(Minimize(sum_squares(A %*% x - b) + quad_form(x, diag(4))),
                    list(x[1] + x[2] == 1))
      X <- Variable(c(3L, 3L), PSD = TRUE)
      sdp <- Problem(Minimize(matrix_trace(X)), list(X[1, 2] == 1, X[2, 3] >= 0.5))
      c(lp = psolve(lp, solver = "CLARABEL"), qp = psolve(qp, solver = "CLARABEL"),
        sdp = psolve(sdp, solver = "CLARABEL"))
    })
  }
  cpp <- run("CPP"); coo <- run("COO")
  expect_true(all(is.finite(coo)))
  expect_equal(coo, cpp, tolerance = 1e-7)
})
