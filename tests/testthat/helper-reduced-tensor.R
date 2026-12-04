## Helpers for tests of the reduced tensor (ReducedMat port, ADR D_PERF.12).
##
## Through build 1.9.3.9115 a DPP tensor was a tall Matrix, one row per entry
## of the matrix it produces, and two package functions worked on it. Both
## left the package when the solve path moved to the reduced tensor (stage 2).
## They are kept here, verbatim, as the REFERENCE the reduced code is held to:
## the standard of the port's first half is identical() outputs.

## .dpp_contract_reshape as of 1.9.3.9115 (problems/param_prob.R): contract a
## tall tensor with the parameter vector and reshape to (nrow x ncol).
## `zero_rows` are 1-based flat rows to keep as explicit zeros.
ref_dpp_contract_reshape <- function(tensor, pv_sparse, nrow, ncol,
                                     zero_rows = NULL) {
  flat <- methods::as(tensor %*% pv_sparse, "CsparseMatrix")
  k <- flat@i
  x <- flat@x
  if (length(zero_rows) > 0L) {
    k <- c(k, as.integer(zero_rows) - 1L)
    x <- c(x, numeric(length(zero_rows)))
  }
  Matrix::sparseMatrix(
    i = (k %% nrow) + 1L,
    j = (k %/% nrow) + 1L,
    x = x,
    dims = c(nrow, ncol))
}

## A_mapping_nonzero_rows as of 1.9.3.9115 (cvxcore/r/canonInterface.R), on the
## tall tensor: 1-based flat rows of the A block that a parameter can affect.
ref_A_mapping_nonzero_rows <- function(problem_data_tensor, var_length,
                                       const_col = NULL) {
  n_cols <- var_length + 1L
  if (nrow(problem_data_tensor) == 0L || var_length == 0L) return(integer(0))
  a_nrows <- nrow(problem_data_tensor) %/% n_cols
  a_block <- a_nrows * var_length
  if (a_block == 0L) return(integer(0))
  keep_cols <- seq_len(ncol(problem_data_tensor))
  if (!is.null(const_col)) keep_cols <- keep_cols[keep_cols != (const_col + 1L)]
  if (length(keep_cols) == 0L) return(integer(0))
  sub <- problem_data_tensor[seq_len(a_block), keep_cols, drop = FALSE]
  sub <- methods::as(methods::as(sub, "CsparseMatrix"), "TsparseMatrix")
  nz <- sub@x != 0
  if (!any(nz)) return(integer(0))
  sort(unique(sub@i[nz])) + 1L
}

## A tall tensor (Matrix, nrow * ncol rows) as a reduced tensor.
rt_from_tall <- function(tall, nrow, ncol) {
  tt <- methods::as(methods::as(methods::as(tall, "generalMatrix"),
                                "CsparseMatrix"), "TsparseMatrix")
  CVXR:::.reduced_tensor_from_triplets(as.double(tt@i), tt@j, tt@x,
                                       nrow, ncol, base::ncol(tall))
}

## A reduced tensor as the tall Matrix it stands for (small sizes only).
rt_to_tall <- function(A) {
  red <- methods::as(A$red, "TsparseMatrix")
  mcol <- rep.int(seq_len(length(A$p) - 1L) - 1L, diff(A$p))   # per reduced row
  flat <- A$i + mcol * A$dim[1L]
  Matrix::sparseMatrix(i = flat[red@i + 1L] + 1L, j = red@j + 1L, x = red@x,
                       dims = c(A$dim[1L] * A$dim[2L], base::ncol(A$red)))
}
