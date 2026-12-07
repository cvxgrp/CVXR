## Helpers for the CVXPY reference fixtures of the ReducedMat port (second
## half, ADR D_PERF.12): fixtures/reduced_mat/reduced_mat.json, written by
## scripts/dump_reduced_mat_fixtures.py from CVXPY 1.9.4. Each case is one
## problem compiled for one solver, with what
## ParamConeProg.apply_parameters returned at several parameter values: the
## indices, indptr and data of A and P (stored zeros included), b, c and d.
##
## `rm_fixture_cells` is the R twin of the CELLS of that script: the same
## problems, the same constants (small rationals from integer arithmetic,
## bit-identical in both languages) and the same parameter settings.
## set(r): r = 1, 2, ... assigns setting r; r = 0 assigns zero to every
## parameter.

rm_det_m <- function(m, n, k) {
  t <- seq_len(m * n)
  matrix((((7 * t + 3 * k) %% 11) - 5) / 4, m, n)
}
rm_det_v <- function(n, k) as.numeric(rm_det_m(n, 1L, k))

rm_fixture_cells <- list(
  dpp = function() {
    m <- 20L; n <- 8L; A <- rm_det_m(m, n, 1); b0 <- rm_det_v(m, 2) + 3
    bp <- Parameter(m); x <- Variable(n)
    list(prob = Problem(Minimize(sum(x^2) + sum(x)), list(A %*% x <= bp, x >= -1)),
         set = function(r) value(bp) <- if (r == 0) numeric(m) else b0 + 0.25 * r)
  },
  P = function() {
    n <- 6L; par <- Parameter(nonneg = TRUE); w <- Variable(n); a <- matrix(1, 1L, n)
    list(prob = Problem(Minimize(0.5 * sum_squares(w) + par * (a %*% w)), list(w >= -1)),
         set = function(r) value(par) <- if (r == 0) 0 else 1 + r / 2)
  },
  A = function() {
    n <- 6L; par <- Parameter(nonneg = TRUE); x <- Variable(n)
    list(prob = Problem(Minimize(sum(x)), list(par * x >= -1)),
         set = function(r) value(par) <- if (r == 0) 0 else 1 + r / 2)
  },
  dense = function() {
    n <- 5L; P <- Parameter(c(n, n)); q <- rm_det_v(n, 3); x <- Variable(n)
    M0 <- rm_det_m(n, n, 4) + n * base::diag(n); D <- rm_det_m(n, n, 5)
    list(prob = Problem(Minimize(sum_squares(P %*% x - q))),
         set = function(r) value(P) <- if (r == 0) matrix(0, n, n) else M0 + r * 0.25 * D)
  },
  denseA = function() {
    n <- 5L; P <- Parameter(c(n, n)); q <- rm_det_v(n, 6) + 5; x <- Variable(n)
    M0 <- abs(rm_det_m(n, n, 7)); D <- abs(rm_det_m(n, n, 8))
    list(prob = Problem(Minimize(sum(x)), list(P %*% x >= q, x <= 1e3)),
         set = function(r) value(P) <- if (r == 0) matrix(0, n, n) else M0 + r * 0.25 * D)
  },
  quadparam = function() {
    n <- 4L; P <- Parameter(c(n, n), PSD = TRUE); x <- Variable(n); q <- rm_det_v(n, 9)
    B <- rm_det_m(n, n, 10); M0 <- crossprod(B) / 4 + base::diag(n)
    list(prob = Problem(Minimize(quad_form(x, P) + sum(q * x)), list(x >= -1, x <= 1)),
         set = function(r) value(P) <- if (r == 0) matrix(0, n, n) else
           M0 + r * 0.5 * base::diag(n))
  },
  scalars = function() {
    n <- 5L; x <- Variable(n)
    ps <- lapply(seq_len(n), function(i) Parameter(nonneg = TRUE))
    cons <- lapply(seq_len(n), function(i) ps[[i]] * x[i] <= 1)
    list(prob = Problem(Minimize(sum_squares(x - 1)), cons),
         set = function(r) for (i in seq_len(n))
           value(ps[[i]]) <- if (r == 0) 0 else 1 + r / 2 + (i - 1) / 4)
  },
  soc = function() {
    n <- 6L; x <- Variable(n); p <- Parameter(nonneg = TRUE)
    list(prob = Problem(Minimize(sum(x)),
                        list(p_norm(x, 2) <= p * 10, x >= -1, sum(x[1:3]) == p)),
         set = function(r) value(p) <- if (r == 0) 0 else 1 + r / 2)
  },
  expc = function() {
    n <- 4L; x <- Variable(n); p <- Parameter(nonneg = TRUE); cc <- rm_det_v(n, 11)
    list(prob = Problem(Minimize(sum(exp(x)) + p * sum(cc * x)),
                        list(p * x >= -1, sum(x) == p)),
         set = function(r) value(p) <- if (r == 0) 0 else 1 + r / 2)
  },
  psd = function() {
    n <- 3L; X <- Variable(c(n, n), symmetric = TRUE); p <- Parameter(nonneg = TRUE)
    C0 <- rm_det_m(n, n, 12); C0 <- (C0 + t(C0)) / 2
    list(prob = Problem(Minimize(sum(C0 * X)),
                        list(X %>>% 0, sum(X * base::diag(n)) == p,
                             p * X[1, 2] >= -0.1)),
         set = function(r) value(p) <- if (r == 0) 0 else 1 + r / 2)
  },
  lp = function() {
    m <- 12L; n <- 5L; x <- Variable(n); p <- Parameter(nonneg = TRUE)
    Am <- as_cvxr_expr(Matrix::sparseMatrix(
      i = seq_len(m), j = ((seq_len(m) - 1L) %% n) + 1L, x = 1, dims = c(m, n)))
    list(prob = Problem(Minimize(sum(x)), list(Am %*% x >= -p)),
         set = function(r) value(p) <- if (r == 0) 0 else 1 + r / 2)
  },
  cancel = function() {
    n <- 4L; x <- Variable(n); p <- Parameter(); q <- rm_det_v(n, 13) - 3
    list(prob = Problem(Minimize(sum(x)), list(p * x - p * x + x >= q)),
         set = function(r) value(p) <- if (r == 0) 0 else 1 + r / 2)
  },
  twoparam = function() {
    n <- 4L; x <- Variable(n); p1 <- Parameter(); p2 <- Parameter()
    G <- rm_det_m(3L, n, 14); H <- rm_det_m(3L, n, 15)
    list(prob = Problem(Minimize(sum(x)),
                        list((p1 * G + p2 * H + G) %*% x <= 4, x >= -1,
                             (p1 - p2) * x[1] + x[2] == 1)),
         set = function(r) {
           if (r == 0) { value(p1) <- 0; value(p2) <- 0 }
           else if (r == 2) { value(p1) <- 1.5; value(p2) <- 1.5 }
           else { value(p1) <- 1 + r / 2; value(p2) <- 0.25 * r }
         })
  },
  constzero = function() {
    n <- 4L; x <- Variable(n); p <- Parameter(3L); Z <- rm_det_m(3L, n, 16)
    Z[1, 2] <- 0; Z[3, 1] <- 0; Z[3, 4] <- 0
    list(prob = Problem(Minimize(sum(x)), list(Z %*% x <= p, x >= -2)),
         set = function(r) value(p) <- if (r == 0) numeric(3) else rm_det_v(3L, 17) + 4 + r)
  },
  zerorow = function() {
    x <- Variable(4L); p <- Parameter()
    list(prob = Problem(Minimize(sum(x)),
                        list(p * x[1] - p * x[1] + x[2] >= -1,
                             0 * x[3] + x[4] <= 5, x >= -3)),
         set = function(r) value(p) <- if (r == 0) 0 else 1 + r / 2)
  }
)

## The fixture document, or a skip when the file is not there (the fixtures
## are left out of the CRAN tarball).
rm_fixture_read <- function() {
  testthat::skip_if_not_installed("jsonlite")
  path <- testthat::test_path("fixtures", "reduced_mat", "reduced_mat.json")
  testthat::skip_if_not(file.exists(path), "reduced_mat fixtures not present")
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

## Fixture floats are C99 hexadecimal strings, which as.numeric() reads
## exactly.
rm_fixture_num <- function(v) {
  if (length(v) == 0L) numeric(0) else as.numeric(unlist(v, use.names = FALSE))
}
rm_fixture_int <- function(v) {
  if (length(v) == 0L) integer(0) else as.integer(unlist(v, use.names = FALSE))
}

## A fixture matrix and an R sparse matrix in one comparable form: the
## compressed-column slots, stored zeros included.
rm_fixture_csc <- function(m) {
  list(i = rm_fixture_int(m$indices), p = rm_fixture_int(m$indptr),
       x = rm_fixture_num(m$data), Dim = rm_fixture_int(m$shape))
}
rm_slots <- function(M) list(i = M@i, p = M@p, x = M@x, Dim = M@Dim)

## One fixture case in CVXR under one canonicalization backend: the labels of
## the settings at which apply_parameters() differs from CVXPY's output, with
## what differs. character(0) means every setting matches exactly.
rm_fixture_case_diffs <- function(case, backend) {
  mk <- rm_fixture_cells[[case$cell]]()
  prob <- mk$prob
  mk$set(1)
  problem_data(prob, solver = case$solver, canon_backend = backend)
  pp <- prob@.cache$param_prog
  chain <- prob@.cache$compile_chain
  qo <- !is.null(pp@P_tensor)
  out <- character(0)
  if (!identical(qo, isTRUE(case$quad_obj))) out <- c(out, "quad_obj")
  if (!identical(pp@x_length, as.integer(case$x_length))) out <- c(out, "x_length")
  for (s in case$settings) {
    mk$set(s$label)
    for (red in chain@reductions) update_parameters(red, prob)
    ap <- apply_parameters(pp, quad_obj = qo, keep_zeros = isTRUE(case$keep_zeros))
    what <- c(
      if (!identical(rm_slots(ap$A), rm_fixture_csc(s$A))) "A",
      if (!identical(as.numeric(ap$b), rm_fixture_num(s$b))) "b",
      if (!identical(as.numeric(ap$c), rm_fixture_num(s$c))) "c",
      if (!identical(as.numeric(ap$d), rm_fixture_num(s$d))) "d",
      if (qo && !is.null(s$P) &&
          !identical(rm_slots(ap$P), rm_fixture_csc(s$P))) "P")
    if (length(what) > 0L) {
      out <- c(out, sprintf("setting %s: %s", s$label, paste(what, collapse = ", ")))
    }
  }
  out
}
