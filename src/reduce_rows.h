// Row compression of a DPP tensor's flat rows, in 64-bit integers.
//
// A DPP tensor maps the parameter vector to the entries of a problem data
// matrix: one tensor row per matrix entry, so (rows of the matrix) x (columns
// of the matrix) rows in all, almost all of them empty. CVXPY holds that tall
// tensor with int64 row indices and reduces it afterwards
// (canonInterface.py:67-144, reduce_problem_data_tensor). R has no sparse
// matrix with 64-bit row indices, so CVXR reduces the rows here, while the
// triplets are still in C++, and never forms the tall tensor.
//
#ifndef CVXR_REDUCE_ROWS_H
#define CVXR_REDUCE_ROWS_H

#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <vector>

// keys: 0-based flat rows (row + col * nrow) of a column-major nrow x ncol
// matrix, one per tensor entry, in any order, repeats allowed.
//
// Returns list(ci, ti, tp), with u = the sorted distinct keys:
//   ci  1-BASED position in u of each entry's key (the reduced row index);
//       np.unique(..., return_inverse=True)[1] + 1 upstream
//   ti  0-based matrix row of each distinct key, u % nrow; upstream `indices`
//   tp  column pointer of the matrix (ncol + 1 values); upstream `indptr`
//
// Three paths, chosen by the data: keys already nondecreasing (one pass);
// key range comparable to the number of entries (direct table, no sort);
// otherwise sort and binary search.
inline Rcpp::List cvxr_reduce_keys(const std::vector<long long> &keys,
                                   long long nrow, long long ncol) {
  const size_t n = keys.size();
  if (nrow < 0 || ncol < 0 || ncol >= (long long) INT_MAX) {
    Rcpp::stop("reduce_rows: invalid matrix dimensions");
  }
  if (n > (size_t) INT_MAX) {
    Rcpp::stop("reduce_rows: more than 2^31 - 1 stored entries");
  }
  Rcpp::IntegerVector ci((R_xlen_t) n);
  std::vector<long long> u;
  bool sorted = true;
  long long kmin = 0, kmax = -1;
  if (n > 0) { kmin = keys[0]; kmax = keys[0]; }
  for (size_t e = 1; e < n; ++e) {
    const long long k = keys[e];
    if (k < keys[e - 1]) sorted = false;
    if (k < kmin) kmin = k;
    if (k > kmax) kmax = k;
  }
  // nrow, ncol < 2^31, so the product cannot overflow.
  const long long range = nrow * ncol;
  if (n > 0 && (kmin < 0 || kmax >= range)) {
    Rcpp::stop("reduce_rows: a flat row is outside the matrix");
  }
  if (sorted) {
    for (size_t e = 0; e < n; ++e) {
      if (u.empty() || keys[e] != u.back()) u.push_back(keys[e]);
      ci[e] = (int) u.size();
    }
  } else if (kmax - kmin < 8 * (long long) n + 1024) {
    const size_t span = (size_t) (kmax - kmin + 1);
    std::vector<int> pos(span, 0);
    for (size_t e = 0; e < n; ++e) pos[(size_t) (keys[e] - kmin)] = 1;
    int cnt = 0;
    for (size_t r = 0; r < span; ++r) {
      if (pos[r]) pos[r] = ++cnt;
    }
    u.reserve((size_t) cnt);
    for (size_t r = 0; r < span; ++r) {
      if (pos[r]) u.push_back(kmin + (long long) r);
    }
    for (size_t e = 0; e < n; ++e) ci[e] = pos[(size_t) (keys[e] - kmin)];
  } else {
    u = keys;
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    for (size_t e = 0; e < n; ++e) {
      ci[e] = (int) (std::lower_bound(u.begin(), u.end(), keys[e]) - u.begin()) + 1;
    }
  }
  const R_xlen_t nu = (R_xlen_t) u.size();
  Rcpp::IntegerVector ti(nu);
  Rcpp::IntegerVector tp((R_xlen_t) ncol + 1);   // zero-filled
  for (R_xlen_t k = 0; k < nu; ++k) {
    const long long key = u[(size_t) k];
    ti[k] = (int) (key % nrow);
    tp[(R_xlen_t) (key / nrow) + 1] += 1;
  }
  for (R_xlen_t c = 0; c < (R_xlen_t) ncol; ++c) tp[c + 1] += tp[c];
  return Rcpp::List::create(Rcpp::Named("ci") = ci, Rcpp::Named("ti") = ti,
                            Rcpp::Named("tp") = tp);
}

#endif
