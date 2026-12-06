//    This file is part of CVXR
//
// CVXPY SOURCE: cvxpy/lin_ops/backends/coo_backend.py (v1.9.4)
//
// See coo_backend.h. Functions are in upstream's order. The port proceeds in
// stages (notes/coo_backend_port_mapping_2026-11-13.md, section 8): CooTensor,
// the free functions, the view and every backend operator are ported. The
// operators that base.py defines are in canon_backend_base.cpp.

#include <algorithm>
#include <string>
#include <utility>

#include "coo_backend.h"

namespace cvxr_backends {

namespace {
// Appends src to dst without vector::insert, whose reallocating branch GCC 13
// on aarch64 flags with a false -Wstringop-overflow.
template <typename T>
void append_to(std::vector<T> &dst, const std::vector<T> &src) {
  const std::size_t k = dst.size();
  dst.resize(k + src.size());
  std::copy(src.begin(), src.end(), dst.begin() + k);
}
}  // namespace

// CVXPY SOURCE: coo_backend.py:52-82
void compute_indptr(const std::vector<int64_t> &indices, int64_t size,
                    std::vector<int64_t> &indptr, std::vector<int64_t> &sort_perm) {
  if (size < 0) Rcpp::stop("compute_indptr: negative size");
  indptr.assign((size_t) size + 1, 0);
  sort_perm.clear();
  if (indices.empty()) return;

  // Count entries per index (np.bincount); upstream fails on an index outside
  // [0, size) when it assigns the cumulative sum.
  for (size_t i = 0; i < indices.size(); ++i) {
    int64_t idx = indices[i];
    if (idx < 0 || idx >= size) {
      Rcpp::stop("compute_indptr: index %s is outside [0, %s)",
                 std::to_string(idx).c_str(), std::to_string(size).c_str());
    }
    ++indptr[(size_t) idx + 1];
  }
  for (int64_t i = 0; i < size; ++i) indptr[(size_t) i + 1] += indptr[(size_t) i];

  sort_perm.resize(indices.size());
  std::vector<int64_t> next(indptr.begin(), indptr.end() - 1);
  for (size_t i = 0; i < indices.size(); ++i) {
    sort_perm[(size_t) next[(size_t) indices[i]]++] = (int64_t) i;
  }
}

// CVXPY SOURCE: coo_backend.py:145-156
CooTensor CooTensor::empty(int64_t m, int64_t n, int64_t param_size) {
  CooTensor res;
  res.m = m;
  res.n = n;
  res.param_size = param_size;
  return res;
}

// Python's // and % on integers (the result takes the sign of the divisor).
static inline int64_t floor_div(int64_t a, int64_t b) {
  int64_t q = a / b;
  if ((a % b != 0) && ((a < 0) != (b < 0))) --q;
  return q;
}
static inline int64_t floor_mod(int64_t a, int64_t b) {
  return a - floor_div(a, b) * b;
}

static inline std::string i64(int64_t x) {
  return std::to_string(x);
}

// The index checks of scipy's (data, (row, col)) constructors, with scipy's
// wording.
static void check_sparse_indices(const std::vector<int64_t> &row, const std::vector<int64_t> &col,
                                 int64_t rows, int64_t cols) {
  for (size_t e = 0; e < row.size(); ++e) {
    if (row[e] < 0) Rcpp::stop("negative axis 0 index: %s", i64(row[e]).c_str());
    if (col[e] < 0) Rcpp::stop("negative axis 1 index: %s", i64(col[e]).c_str());
    if (row[e] >= rows) {
      Rcpp::stop("axis 0 index %s exceeds matrix dimension %s", i64(row[e]).c_str(),
                 i64(rows).c_str());
    }
    if (col[e] >= cols) {
      Rcpp::stop("axis 1 index %s exceeds matrix dimension %s", i64(col[e]).c_str(),
                 i64(cols).c_str());
    }
  }
}

// sp.csr_array((data, (row, col)), shape).tocoo(): entries sorted by row and
// column, duplicates summed. A sum that cancels and an explicit zero stay
// stored (mapping note 5.3, 5.14).
static StackedSparse coalesce(const std::vector<double> &data, const std::vector<int64_t> &row,
                              const std::vector<int64_t> &col, int64_t rows, int64_t cols) {
  if (row.size() != data.size() || col.size() != data.size()) {
    Rcpp::stop("COO backend: row, column and data arrays of different lengths");
  }
  check_sparse_indices(row, col, rows, cols);
  const size_t nnz = data.size();
  std::vector<size_t> perm(nnz);
  for (size_t e = 0; e < nnz; ++e) perm[e] = e;
  std::stable_sort(perm.begin(), perm.end(), [&row, &col](size_t a, size_t b) {
    return row[a] != row[b] ? row[a] < row[b] : col[a] < col[b];
  });

  StackedSparse res;
  res.rows = rows;
  res.cols = cols;
  res.data.reserve(nnz);
  res.row.reserve(nnz);
  res.col.reserve(nnz);
  for (size_t s = 0; s < nnz; ++s) {
    const size_t e = perm[s];
    if (!res.data.empty() && res.row.back() == row[e] && res.col.back() == col[e]) {
      res.data.back() += data[e];
    } else {
      res.data.push_back(data[e]);
      res.row.push_back(row[e]);
      res.col.push_back(col[e]);
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:115-121
StackedSparse CooTensor::to_stacked_sparse() const {
  if (row.size() != data.size() || param_idx.size() != data.size()) {
    Rcpp::stop("COO backend: row, column and data arrays of different lengths");
  }
  std::vector<int64_t> stacked_rows(row.size());
  for (size_t e = 0; e < row.size(); ++e) stacked_rows[e] = param_idx[e] * m + row[e];
  return coalesce(data, stacked_rows, col, param_size * m, n);
}

// CVXPY SOURCE: coo_backend.py:158-175
CooTensor CooTensor::from_stacked_sparse(const StackedSparse &matrix, int64_t param_size) {
  if (param_size == 0) Rcpp::stop("from_stacked_sparse: integer division by zero");
  CooTensor res;
  res.m = floor_div(matrix.rows, param_size);
  res.n = matrix.cols;
  res.param_size = param_size;
  const size_t nnz = matrix.data.size();
  if (matrix.row.size() != nnz || matrix.col.size() != nnz) {
    Rcpp::stop("COO backend: row, column and data arrays of different lengths");
  }
  if (nnz > 0 && res.m == 0) Rcpp::stop("from_stacked_sparse: integer division by zero");
  res.data = matrix.data;
  res.col = matrix.col;
  res.row.resize(nnz);
  res.param_idx.resize(nnz);
  for (size_t e = 0; e < nnz; ++e) {
    // param_idx, row = np.divmod(coo.row, m)
    res.param_idx[e] = floor_div(matrix.row[e], res.m);
    res.row[e] = floor_mod(matrix.row[e], res.m);
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:177-228
CooTensor CooTensor::select_rows(const std::vector<int64_t> &rows) const {
  const int64_t new_m = (int64_t) rows.size();

  if (nnz() == 0) return CooTensor::empty(new_m, n, param_size);

  // Check for duplicates (upstream sorts only when `rows` is not already
  // sorted; the answer is the same).
  std::vector<int64_t> sorted(rows);
  std::sort(sorted.begin(), sorted.end());
  const bool has_duplicates = std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end();
  if (!has_duplicates) {
    // Fast path: no duplicate rows (used by transpose, simple indexing)
    return _select_rows_no_duplicates(rows, new_m);
  } else {
    // General path: handles duplicate rows (used by broadcast_to, promote)
    return _select_rows_with_duplicates(rows, new_m);
  }
}

// CVXPY SOURCE: coo_backend.py:230-272
CooTensor CooTensor::_select_rows_no_duplicates(const std::vector<int64_t> &rows,
                                                int64_t new_m) const {
  if (m < 0) Rcpp::stop("select_rows: negative row count");
  // Reverse mapping: old_row -> new_row (or -1 if not selected). numpy raises
  // IndexError for an index >= m and wraps a negative one; both stop here.
  std::vector<int64_t> row_map((size_t) m, -1);
  for (size_t i = 0; i < rows.size(); ++i) {
    if (rows[i] < 0 || rows[i] >= m) {
      Rcpp::stop("select_rows: row %s is outside the %s rows of the tensor",
                 i64(rows[i]).c_str(), i64(m).c_str());
    }
    row_map[(size_t) rows[i]] = (int64_t) i;
  }

  CooTensor res = CooTensor::empty(new_m, n, param_size);
  for (size_t e = 0; e < data.size(); ++e) {
    if (row[e] < 0 || row[e] >= m) {
      Rcpp::stop("select_rows: tensor row %s is outside [0, %s)", i64(row[e]).c_str(),
                 i64(m).c_str());
    }
    const int64_t new_row = row_map[(size_t) row[e]];
    if (new_row >= 0) {  // keep only entries whose row is selected
      res.data.push_back(data[e]);
      res.row.push_back(new_row);
      res.col.push_back(col[e]);
      res.param_idx.push_back(param_idx[e]);
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:274-357
// Each entry goes to every destination whose source row is the entry's row.
// Upstream's argsort is not stable, so the order of the destinations of one
// entry can differ; the set is the same. A source row that no entry has, and
// one outside [0, m), simply finds no match.
CooTensor CooTensor::_select_rows_with_duplicates(const std::vector<int64_t> &rows,
                                                  int64_t new_m) const {
  // Sort rows to enable binary search for range queries
  std::vector<int64_t> row_sort_perm(rows.size());
  for (size_t i = 0; i < rows.size(); ++i) row_sort_perm[i] = (int64_t) i;
  std::stable_sort(row_sort_perm.begin(), row_sort_perm.end(),
                   [&rows](int64_t a, int64_t b) { return rows[(size_t) a] < rows[(size_t) b]; });
  std::vector<int64_t> rows_sorted(rows.size());
  for (size_t i = 0; i < rows.size(); ++i) rows_sorted[i] = rows[(size_t) row_sort_perm[i]];

  CooTensor res = CooTensor::empty(new_m, n, param_size);
  for (size_t e = 0; e < data.size(); ++e) {
    // np.searchsorted(rows_sorted, row, side='left' / 'right')
    const std::vector<int64_t>::const_iterator left =
        std::lower_bound(rows_sorted.begin(), rows_sorted.end(), row[e]);
    const std::vector<int64_t>::const_iterator right =
        std::upper_bound(rows_sorted.begin(), rows_sorted.end(), row[e]);
    for (std::vector<int64_t>::const_iterator it = left; it != right; ++it) {
      res.data.push_back(data[e]);
      res.col.push_back(col[e]);
      res.param_idx.push_back(param_idx[e]);
      res.row.push_back(row_sort_perm[(size_t) (it - rows_sorted.begin())]);
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:359-369
void CooTensor::scale(double factor) {
  for (size_t i = 0; i < data.size(); ++i) data[i] *= factor;
}

// CVXPY SOURCE: coo_backend.py:371-377
void CooTensor::negate() {
  scale(-1.0);
}

// CVXPY SOURCE: coo_backend.py:379-392
CooTensor CooTensor::_transpose_helper(CooTensor tensor) {
  tensor.row.swap(tensor.col);
  std::swap(tensor.m, tensor.n);
  return tensor;
}

// CVXPY SOURCE: coo_backend.py:394-411
void CooTensor::add(CooTensor &other) {
  if (m != other.m) {
    Rcpp::stop("Row count mismatch: %s vs %s", std::to_string(m).c_str(),
               std::to_string(other.m).c_str());
  }
  if (n != other.n) {
    Rcpp::stop("Column count mismatch: %s vs %s", std::to_string(n).c_str(),
               std::to_string(other.n).c_str());
  }
  if (param_size != other.param_size) {
    Rcpp::stop("Param size mismatch: %s vs %s", std::to_string(param_size).c_str(),
               std::to_string(other.param_size).c_str());
  }
  if (data.empty()) {
    data.swap(other.data);
    row.swap(other.row);
    col.swap(other.col);
    param_idx.swap(other.param_idx);
  } else {
    append_to(data, other.data);
    append_to(row, other.row);
    append_to(col, other.col);
    append_to(param_idx, other.param_idx);
  }
  std::vector<double>().swap(other.data);
  std::vector<int64_t>().swap(other.row);
  std::vector<int64_t>().swap(other.col);
  std::vector<int64_t>().swap(other.param_idx);
}

// Shared body of the three Kronecker expansions: every entry is replicated
// once per (b, r) pair, b slowest (np.tile over the entries, np.repeat over
// the offsets), at
//   row = B * (row + r * m) + b,   col = B * (col + r * k) + b.
static CooTensor kron_expand(const CooTensor &tensor, int64_t batch_size, int64_t n) {
  if (batch_size < 0 || n < 0) Rcpp::stop("COO backend: negative Kronecker repetition count");
  const int64_t m = tensor.m, k = tensor.n;
  const size_t nnz = tensor.data.size();
  const size_t expansion = (size_t) batch_size * (size_t) n;

  CooTensor res;
  res.m = m * batch_size * n;
  res.n = k * batch_size * n;
  res.param_size = tensor.param_size;
  res.data.resize(nnz * expansion);
  res.row.resize(nnz * expansion);
  res.col.resize(nnz * expansion);
  res.param_idx.resize(nnz * expansion);

  size_t pos = 0;
  for (int64_t b = 0; b < batch_size; ++b) {
    for (int64_t r = 0; r < n; ++r) {
      for (size_t e = 0; e < nnz; ++e, ++pos) {
        res.data[pos] = tensor.data[e];
        res.param_idx[pos] = tensor.param_idx[e];
        res.row[pos] = batch_size * (tensor.row[e] + r * m) + b;
        res.col[pos] = batch_size * (tensor.col[e] + r * k) + b;
      }
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:414-449
// kron(I_reps, A): (param_idx, row + r*m, col + r*k) for r in 0..reps-1.
CooTensor _kron_eye_r(CooTensor tensor, int64_t reps) {
  if (reps == 1) return tensor;
  return kron_expand(tensor, 1, reps);
}

// CVXPY SOURCE: coo_backend.py:452-487
// kron(A, I_reps): (param_idx, row*reps + r, col*reps + r) for r in 0..reps-1.
CooTensor _kron_eye_l(CooTensor tensor, int64_t reps) {
  if (reps == 1) return tensor;
  return kron_expand(tensor, reps, 1);
}

// CVXPY SOURCE: coo_backend.py:490-619
// The Kronecker structure for ND mul (C @ X): I_n (x) C (x) I_B.
CooTensor _kron_nd_structure_mul(CooTensor tensor, int64_t batch_size, int64_t n) {
  if (batch_size == 1 && n == 1) return tensor;
  if (batch_size == 1) return _kron_eye_r(std::move(tensor), n);
  if (n == 1) return _kron_eye_l(std::move(tensor), batch_size);
  return kron_expand(tensor, batch_size, n);
}

// B, the last two constant dimensions, for the interleaved builders.
// Upstream indexes const_shape[-2] and raises IndexError on a shorter shape.
static void interleaved_dims(const Shape &const_shape, const char *where, int64_t &B,
                             int64_t &d1, int64_t &d2) {
  if (const_shape.size() < 2) {
    Rcpp::stop("%s: the constant shape needs at least two dimensions", where);
  }
  B = 1;
  for (size_t i = 0; i + 2 < const_shape.size(); ++i) B *= const_shape[i];
  d1 = const_shape[const_shape.size() - 2];
  d2 = const_shape[const_shape.size() - 1];
  if (B < 0 || d1 < 0 || d2 < 0) Rcpp::stop("%s: negative dimension", where);
}

// CVXPY SOURCE: coo_backend.py:622-757
// M[b + B*i + B*m*c, b + B*r + B*k*c] = C[b, i, r] for c in 0..n-1.
CooTensor _build_interleaved_mul(const std::vector<double> &const_data, const Shape &const_shape,
                                 const Shape &var_shape) {
  int64_t B, m, k;
  interleaved_dims(const_shape, "_build_interleaved_mul", B, m, k);
  if (var_shape.empty()) Rcpp::stop("_build_interleaved_mul: the variable shape is 0-D");
  const int64_t n = var_shape.back();

  // np.reshape(const_data, (B, m, k), order="F")
  const int64_t size = B * m * k;
  if ((int64_t) const_data.size() != size) {
    Rcpp::stop("cannot reshape array of size %s into shape (%s,%s,%s)",
               i64((int64_t) const_data.size()).c_str(), i64(B).c_str(), i64(m).c_str(),
               i64(k).c_str());
  }

  // Apply I_n (x) M_interleaved: replicate for each c in 0..n-1 (only if n > 1)
  const int64_t reps = n > 1 ? n : 1;
  CooTensor res = CooTensor::empty(B * m * n, B * k * n, 1);
  const size_t total = (size_t) size * (size_t) reps;
  res.data.resize(total);
  res.row.resize(total);
  res.col.resize(total);
  res.param_idx.assign(total, 0);
  size_t pos = 0;
  for (int64_t c = 0; c < reps; ++c) {
    // meshgrid(b, i, r, indexing="ij") raveled in C order: r fastest
    for (int64_t b = 0; b < B; ++b) {
      for (int64_t i = 0; i < m; ++i) {
        for (int64_t r = 0; r < k; ++r, ++pos) {
          res.data[pos] = const_data[(size_t) (b + B * i + B * m * r)];
          res.row[pos] = b + B * i + c * B * m;
          res.col[pos] = b + B * r + c * B * k;
        }
      }
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:760-804
// `column` holds C in column format: row q = b + B*i + B*m*r.
CooTensor _build_interleaved_param_mul(const CooTensor &column, const Shape &const_shape,
                                       const Shape &var_shape) {
  int64_t B, m, k;
  interleaved_dims(const_shape, "_build_interleaved_param_mul", B, m, k);
  const int64_t n = var_shape.size() >= 2 ? var_shape.back() : 1;
  if (column.m != B * m * k || column.n != 1) {
    Rcpp::stop("Column data must match the constant shape");
  }
  const size_t nnz = column.data.size();
  if (nnz > 0 && (B == 0 || m == 0)) {
    Rcpp::stop("_build_interleaved_param_mul: integer division by zero");
  }

  CooTensor res = CooTensor::empty(B * m * n, B * k * n, column.param_size);
  if (n <= 0 || nnz == 0) return res;
  const size_t total = nnz * (size_t) n;
  res.data.resize(total);
  res.row.resize(total);
  res.col.resize(total);
  res.param_idx.resize(total);
  size_t pos = 0;
  for (int64_t c = 0; c < n; ++c) {  // apply I_n: one copy per output column
    for (size_t e = 0; e < nnz; ++e, ++pos) {
      // Decode the column-major position q = b + B*i + B*m*r
      const int64_t q = column.row[e];
      const int64_t bb = floor_mod(q, B);
      const int64_t ii = floor_mod(floor_div(q, B), m);
      const int64_t rr = floor_div(q, B * m);
      res.data[pos] = column.data[e];
      res.param_idx[pos] = column.param_idx[e];
      res.row[pos] = bb + B * ii + c * B * m;
      res.col[pos] = bb + B * rr + c * B * k;
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:807-895
// The Kronecker structure for ND rmul (X @ C): C.T (x) I_{B*m}.
CooTensor _kron_nd_structure_rmul(CooTensor tensor, int64_t batch_size, int64_t m) {
  const int64_t reps = batch_size * m;
  // First transpose C to get C.T, then apply kron(C.T, I_{B*m})
  return _kron_eye_l(CooTensor::_transpose_helper(std::move(tensor)), reps);
}

// CVXPY SOURCE: coo_backend.py:898-1036
// M[b + B*i + B*m*j, b + B*i + B*m*r] = C[b, r, j] for i in 0..m-1.
CooTensor _build_interleaved_rmul(const std::vector<double> &const_data,
                                  const Shape &const_shape, const Shape &var_shape) {
  int64_t B, k, n;
  interleaved_dims(const_shape, "_build_interleaved_rmul", B, k, n);
  if (var_shape.size() < 2) {
    Rcpp::stop("_build_interleaved_rmul: the variable shape needs at least two dimensions");
  }
  const int64_t m = var_shape[var_shape.size() - 2];

  // np.reshape(const_data, (B, k, n), order="F")
  const int64_t size = B * k * n;
  if ((int64_t) const_data.size() != size) {
    Rcpp::stop("cannot reshape array of size %s into shape (%s,%s,%s)",
               i64((int64_t) const_data.size()).c_str(), i64(B).c_str(), i64(k).c_str(),
               i64(n).c_str());
  }

  // Apply I_m: replicate for each i in 0..m-1 (only if m > 1)
  const int64_t reps = m > 1 ? m : 1;
  CooTensor res = CooTensor::empty(B * m * n, B * m * k, 1);
  const size_t total = (size_t) size * (size_t) reps;
  res.data.resize(total);
  res.row.resize(total);
  res.col.resize(total);
  res.param_idx.assign(total, 0);
  size_t pos = 0;
  for (int64_t i = 0; i < reps; ++i) {
    // meshgrid(b, r, j, indexing="ij") raveled in C order: j fastest
    for (int64_t b = 0; b < B; ++b) {
      for (int64_t r = 0; r < k; ++r) {
        for (int64_t j = 0; j < n; ++j, ++pos) {
          res.data[pos] = const_data[(size_t) (b + B * r + B * k * j)];
          res.row[pos] = b + B * m * j + i * B;
          res.col[pos] = b + B * m * r + i * B;
        }
      }
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:1039-1083
// `column` holds C in column format: row q = b + B*r + B*k*j.
CooTensor _build_interleaved_param_rmul(const CooTensor &column, const Shape &const_shape,
                                        const Shape &var_shape) {
  int64_t B, k, n;
  interleaved_dims(const_shape, "_build_interleaved_param_rmul", B, k, n);
  const int64_t m = var_shape.size() >= 2 ? var_shape[var_shape.size() - 2] : 1;
  if (column.m != B * k * n || column.n != 1) {
    Rcpp::stop("Column data must match the constant shape");
  }
  const size_t nnz = column.data.size();
  if (nnz > 0 && (B == 0 || k == 0)) {
    Rcpp::stop("_build_interleaved_param_rmul: integer division by zero");
  }

  CooTensor res = CooTensor::empty(B * m * n, B * m * k, column.param_size);
  if (m <= 0 || nnz == 0) return res;
  const size_t total = nnz * (size_t) m;
  res.data.resize(total);
  res.row.resize(total);
  res.col.resize(total);
  res.param_idx.resize(total);
  size_t pos = 0;
  for (int64_t i = 0; i < m; ++i) {  // apply I_m: one copy per row
    for (size_t e = 0; e < nnz; ++e, ++pos) {
      // Decode the column-major position q = b + B*r + B*k*j
      const int64_t q = column.row[e];
      const int64_t bb = floor_mod(q, B);
      const int64_t rr = floor_mod(floor_div(q, B), k);
      const int64_t jj = floor_div(q, B * k);
      res.data[pos] = column.data[e];
      res.param_idx[pos] = column.param_idx[e];
      res.row[pos] = bb + B * m * jj + i * B;
      res.col[pos] = bb + B * m * rr + i * B;
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:1086-1218
// The cases are chosen by param_size > 1 against == 1, as upstream, not by
// "parametric against constant".
CooTensor coo_matmul(const CooTensor &lhs, const CooTensor &rhs) {
  if (lhs.param_size > 1 && rhs.param_size == 1) {
    // Common case: parametrized lhs @ constant rhs (1101-1144).
    // For each non-zero in lhs at (p, i, j), multiply by rhs row j; the
    // result goes to (p, i, :).
    std::vector<int64_t> rhs_indptr, rhs_sort_perm;
    compute_indptr(rhs.row, rhs.m, rhs_indptr, rhs_sort_perm);

    // First pass: number of entries each lhs entry generates. lhs.col indexes
    // rhs rows; upstream raises IndexError outside [0, rhs.m).
    const size_t lhs_nnz = lhs.data.size();
    size_t total_nnz = 0;
    for (size_t e = 0; e < lhs_nnz; ++e) {
      int64_t j = lhs.col[e];
      if (j < 0 || j >= rhs.m) {
        Rcpp::stop("coo_matmul: lhs column %s is outside the %s rows of rhs",
                   std::to_string(j).c_str(), std::to_string(rhs.m).c_str());
      }
      total_nnz += (size_t) (rhs_indptr[(size_t) j + 1] - rhs_indptr[(size_t) j]);
    }

    CooTensor res = CooTensor::empty(lhs.m, rhs.n, lhs.param_size);
    if (total_nnz == 0) return res;

    res.data.resize(total_nnz);
    res.row.resize(total_nnz);
    res.col.resize(total_nnz);
    res.param_idx.resize(total_nnz);
    size_t pos = 0;
    for (size_t e = 0; e < lhs_nnz; ++e) {
      const size_t j = (size_t) lhs.col[e];
      for (int64_t t = rhs_indptr[j]; t < rhs_indptr[j + 1]; ++t, ++pos) {
        const size_t src = (size_t) rhs_sort_perm[(size_t) t];
        res.row[pos] = lhs.row[e];
        res.param_idx[pos] = lhs.param_idx[e];
        res.col[pos] = rhs.col[src];
        res.data[pos] = lhs.data[e] * rhs.data[src];
      }
    }
    return res;
  } else if (lhs.param_size == 1 && rhs.param_size > 1) {
    // Constant lhs @ parametrized rhs (1146-1189).
    // For each rhs entry at (p, j, k), multiply by all lhs entries with
    // col == j; the result goes to (p, lhs.row, k).
    std::vector<int64_t> lhs_indptr, lhs_sort_perm;
    compute_indptr(lhs.col, lhs.n, lhs_indptr, lhs_sort_perm);

    // rhs.row indexes lhs columns; upstream raises IndexError outside [0, lhs.n).
    const size_t rhs_nnz = rhs.data.size();
    size_t total_nnz = 0;
    for (size_t e = 0; e < rhs_nnz; ++e) {
      int64_t j = rhs.row[e];
      if (j < 0 || j >= lhs.n) {
        Rcpp::stop("coo_matmul: rhs row %s is outside the %s columns of lhs",
                   std::to_string(j).c_str(), std::to_string(lhs.n).c_str());
      }
      total_nnz += (size_t) (lhs_indptr[(size_t) j + 1] - lhs_indptr[(size_t) j]);
    }

    CooTensor res = CooTensor::empty(lhs.m, rhs.n, rhs.param_size);
    if (total_nnz == 0) return res;

    res.data.resize(total_nnz);
    res.row.resize(total_nnz);
    res.col.resize(total_nnz);
    res.param_idx.resize(total_nnz);
    size_t pos = 0;
    for (size_t e = 0; e < rhs_nnz; ++e) {
      const size_t j = (size_t) rhs.row[e];
      for (int64_t t = lhs_indptr[j]; t < lhs_indptr[j + 1]; ++t, ++pos) {
        const size_t src = (size_t) lhs_sort_perm[(size_t) t];
        res.col[pos] = rhs.col[e];
        res.param_idx[pos] = rhs.param_idx[e];
        res.row[pos] = lhs.row[src];
        res.data[pos] = lhs.data[src] * rhs.data[e];
      }
    }
    return res;
  } else if (lhs.param_size == 1 && rhs.param_size == 1) {
    // Both constant - standard sparse matmul (1191-1211). scipy sums
    // duplicate entries and drops a result entry whose sum is exactly zero
    // (mapping note 5.3); the result has no duplicates.
    check_sparse_indices(lhs.row, lhs.col, lhs.m, lhs.n);
    check_sparse_indices(rhs.row, rhs.col, rhs.m, rhs.n);
    if (lhs.n != rhs.m) {
      Rcpp::stop("matmul: dimension mismatch with signature (n,k=%s),(k=%s,m)->(n,m)",
                 i64(lhs.n).c_str(), i64(rhs.m).c_str());
    }
    std::vector<int64_t> lhs_indptr, lhs_sort_perm, rhs_indptr, rhs_sort_perm;
    compute_indptr(lhs.row, lhs.m, lhs_indptr, lhs_sort_perm);
    compute_indptr(rhs.row, rhs.m, rhs_indptr, rhs_sort_perm);

    CooTensor res = CooTensor::empty(lhs.m, rhs.n, 1);
    std::vector<double> sums((size_t) rhs.n, 0.0);
    std::vector<char> seen((size_t) rhs.n, 0);
    std::vector<int64_t> touched;
    for (int64_t i = 0; i < lhs.m; ++i) {
      touched.clear();
      for (int64_t s = lhs_indptr[(size_t) i]; s < lhs_indptr[(size_t) i + 1]; ++s) {
        const size_t le = (size_t) lhs_sort_perm[(size_t) s];
        const size_t j = (size_t) lhs.col[le];
        for (int64_t t = rhs_indptr[j]; t < rhs_indptr[j + 1]; ++t) {
          const size_t re = (size_t) rhs_sort_perm[(size_t) t];
          const size_t c = (size_t) rhs.col[re];
          if (!seen[c]) {
            seen[c] = 1;
            touched.push_back((int64_t) c);
          }
          sums[c] += lhs.data[le] * rhs.data[re];
        }
      }
      for (size_t t = 0; t < touched.size(); ++t) {
        const size_t c = (size_t) touched[t];
        if (sums[c] != 0) {
          res.data.push_back(sums[c]);
          res.row.push_back(i);
          res.col.push_back((int64_t) c);
        }
        sums[c] = 0.0;
        seen[c] = 0;
      }
    }
    res.param_idx.assign(res.data.size(), 0);
    return res;
  } else {
    // Both operands parametrized - not supported in DPP
    Rcpp::stop("coo_matmul: both operands have param_size > 1. "
               "This is not allowed in DPP-compliant problems.");
  }
}

// lhs_csr.multiply(rhs_csr).tocoo() of coo_mul_elem's both-constant case
// (1361-1363), as scipy 1.18 computes it: equal shapes give the entries
// present on both sides with a nonzero product; a 1x1 operand scales the
// other operand's stored entries, zeros kept; any other pair is broadcast
// (a column against a matrix, a row against a matrix, a column against a
// row) and zero products are dropped. The result takes the broadcast shape.
static CooTensor multiply_stacked(const StackedSparse &a, const StackedSparse &b) {
  CooTensor res;
  res.param_size = 1;
  const size_t a_nnz = a.data.size(), b_nnz = b.data.size();

  if (a.rows == b.rows && a.cols == b.cols) {
    res.m = a.rows;
    res.n = a.cols;
    size_t i = 0, j = 0;  // both sorted by (row, col), no duplicates
    while (i < a_nnz && j < b_nnz) {
      if (a.row[i] == b.row[j] && a.col[i] == b.col[j]) {
        const double v = a.data[i] * b.data[j];
        if (v != 0) {
          res.data.push_back(v);
          res.row.push_back(a.row[i]);
          res.col.push_back(a.col[i]);
        }
        ++i;
        ++j;
      } else if (a.row[i] < b.row[j] || (a.row[i] == b.row[j] && a.col[i] < b.col[j])) {
        ++i;
      } else {
        ++j;
      }
    }
  } else if ((b.rows == 1 && b.cols == 1) || (a.rows == 1 && a.cols == 1)) {
    const bool b_scalar = (b.rows == 1 && b.cols == 1);
    const StackedSparse &mat = b_scalar ? a : b;
    const StackedSparse &sc = b_scalar ? b : a;
    const double scalar = sc.data.empty() ? 0.0 : sc.data[0];
    res.m = mat.rows;
    res.n = mat.cols;
    res.row = mat.row;
    res.col = mat.col;
    res.data.resize(mat.data.size());
    for (size_t e = 0; e < mat.data.size(); ++e) res.data[e] = mat.data[e] * scalar;
  } else {
    const bool rows_ok = (a.rows == b.rows) || a.rows == 1 || b.rows == 1;
    const bool cols_ok = (a.cols == b.cols) || a.cols == 1 || b.cols == 1;
    if (!rows_ok || !cols_ok) {
      Rcpp::stop("inconsistent shapes (%s, %s) and (%s, %s)", i64(a.rows).c_str(),
                 i64(a.cols).c_str(), i64(b.rows).c_str(), i64(b.cols).c_str());
    }
    const bool a_row_fixed = (a.rows == 1 && b.rows != 1);  // a broadcasts over rows
    const bool a_col_fixed = (a.cols == 1 && b.cols != 1);  // a broadcasts over columns
    res.m = a_row_fixed ? b.rows : a.rows;
    res.n = a_col_fixed ? b.cols : a.cols;
    const bool match_row = (a.rows == b.rows);
    const bool match_col = (a.cols == b.cols);
    // Group b by the matching index; with no matching index (a column
    // against a row) every pair is a product.
    std::vector<int64_t> indptr, perm;
    if (match_row) {
      compute_indptr(b.row, b.rows, indptr, perm);
    } else if (match_col) {
      compute_indptr(b.col, b.cols, indptr, perm);
    }
    for (size_t e = 0; e < a_nnz; ++e) {
      size_t lo = 0, hi = b_nnz;
      if (match_row) {
        lo = (size_t) indptr[(size_t) a.row[e]];
        hi = (size_t) indptr[(size_t) a.row[e] + 1];
      } else if (match_col) {
        lo = (size_t) indptr[(size_t) a.col[e]];
        hi = (size_t) indptr[(size_t) a.col[e] + 1];
      }
      for (size_t t = lo; t < hi; ++t) {
        const size_t f = (match_row || match_col) ? (size_t) perm[t] : t;
        const double v = a.data[e] * b.data[f];
        if (v != 0) {
          res.data.push_back(v);
          res.row.push_back(a.rows == 1 ? b.row[f] : a.row[e]);
          res.col.push_back(a.cols == 1 ? b.col[f] : a.col[e]);
        }
      }
    }
  }
  res.param_idx.assign(res.data.size(), 0);
  return res;
}

// CVXPY SOURCE: coo_backend.py:1221-1379
// Element-wise multiplication. The cases are chosen by param_size > 1
// against == 1 (mapping note 3.2, 5.4).
CooTensor coo_mul_elem(const CooTensor &lhs, const CooTensor &rhs) {
  if (lhs.param_size > 1 && rhs.param_size == 1) {
    const size_t lhs_nnz = lhs.data.size();

    // Scalar broadcast case: rhs is a 1x1 constant (1232-1245). An operand
    // held as two entries is read as zero, as upstream reads it.
    if (rhs.m == 1 && rhs.n == 1 && rhs.nnz() > 0) {
      const double scalar_val = rhs.nnz() == 1 ? rhs.data[0] : 0.0;
      if (scalar_val == 0) return CooTensor::empty(lhs.m, lhs.n, lhs.param_size);
      CooTensor res = lhs;
      res.scale(scalar_val);
      return res;
    }

    // lhs is in column format (n=1) but rhs has several columns (1250-1288):
    // match by row and use the rhs columns.
    if (lhs.n == 1 && rhs.n > 1) {
      std::vector<int64_t> rhs_indptr, rhs_sort_perm;
      compute_indptr(rhs.row, rhs.m, rhs_indptr, rhs_sort_perm);

      CooTensor res = CooTensor::empty(lhs.m, rhs.n, lhs.param_size);
      for (size_t e = 0; e < lhs_nnz; ++e) {
        const int64_t i = lhs.row[e];
        if (i < 0 || i >= rhs.m) {
          Rcpp::stop("coo_mul_elem: lhs row %s is outside the %s rows of rhs", i64(i).c_str(),
                     i64(rhs.m).c_str());
        }
        for (int64_t t = rhs_indptr[(size_t) i]; t < rhs_indptr[(size_t) i + 1]; ++t) {
          const size_t src = (size_t) rhs_sort_perm[(size_t) t];
          res.row.push_back(i);
          res.param_idx.push_back(lhs.param_idx[e]);
          res.col.push_back(rhs.col[src]);
          res.data.push_back(lhs.data[e] * rhs.data[src]);
        }
      }
      return res;
    }

    // lhs has several columns but rhs is a column vector (1293-1321):
    // broadcast rhs across the lhs columns. Of several rhs entries in one
    // row the first in stable order is used (mapping note 5.4).
    if (lhs.n > 1 && rhs.n == 1) {
      std::vector<int64_t> rhs_indptr, rhs_sort_perm;
      compute_indptr(rhs.row, rhs.m, rhs_indptr, rhs_sort_perm);

      CooTensor res = CooTensor::empty(lhs.m, lhs.n, lhs.param_size);
      for (size_t e = 0; e < lhs_nnz; ++e) {
        const int64_t i = lhs.row[e];
        if (i < 0 || i >= rhs.m) {
          Rcpp::stop("coo_mul_elem: lhs row %s is outside the %s rows of rhs", i64(i).c_str(),
                     i64(rhs.m).c_str());
        }
        const int64_t start = rhs_indptr[(size_t) i], end = rhs_indptr[(size_t) i + 1];
        if (end > start) {
          res.data.push_back(lhs.data[e] * rhs.data[(size_t) rhs_sort_perm[(size_t) start]]);
          res.row.push_back(i);
          res.col.push_back(lhs.col[e]);
          res.param_idx.push_back(lhs.param_idx[e]);
        }
      }
      return res;
    }

    // General case: rhs has the dimensions of the lhs slices (1323-1353).
    // The lookup matrix sums duplicate rhs entries.
    const StackedSparse rhs_sparse = coalesce(rhs.data, rhs.row, rhs.col, rhs.m, rhs.n);

    CooTensor res = CooTensor::empty(lhs.m, lhs.n, lhs.param_size);
    for (size_t e = 0; e < lhs_nnz; ++e) {
      if (lhs.row[e] >= rhs.m || lhs.col[e] >= rhs.n) {
        Rcpp::stop("Index out of bounds in mul_elem: lhs indices must be within "
                   "rhs shape (%s, %s)", i64(rhs.m).c_str(), i64(rhs.n).c_str());
      }
      if (lhs.row[e] < 0 || lhs.col[e] < 0) {
        Rcpp::stop("coo_mul_elem: negative lhs index");
      }
    }
    for (size_t e = 0; e < lhs_nnz; ++e) {
      // rhs value at (row, col): binary search in the (row, col) order
      size_t lo = 0, hi = rhs_sparse.data.size();
      while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2;
        if (rhs_sparse.row[mid] < lhs.row[e] ||
            (rhs_sparse.row[mid] == lhs.row[e] && rhs_sparse.col[mid] < lhs.col[e])) {
          lo = mid + 1;
        } else {
          hi = mid;
        }
      }
      double rhs_val = 0.0;
      if (lo < rhs_sparse.data.size() && rhs_sparse.row[lo] == lhs.row[e] &&
          rhs_sparse.col[lo] == lhs.col[e]) {
        rhs_val = rhs_sparse.data[lo];
      }
      if (rhs_val != 0) {  // keep only entries with a nonzero rhs value
        res.data.push_back(lhs.data[e] * rhs_val);
        res.row.push_back(lhs.row[e]);
        res.col.push_back(lhs.col[e]);
        res.param_idx.push_back(lhs.param_idx[e]);
      }
    }
    return res;
  } else if (lhs.param_size == 1 && rhs.param_size > 1) {
    // Swap and recurse
    return coo_mul_elem(rhs, lhs);
  } else if (lhs.param_size == 1 && rhs.param_size == 1) {
    // Both constant - standard sparse element-wise product
    return multiply_stacked(lhs.to_stacked_sparse(), rhs.to_stacked_sparse());
  } else {
    // Both operands parametrized - not supported in DPP
    Rcpp::stop("coo_mul_elem: both operands have param_size > 1. "
               "This is not allowed in DPP-compliant problems.");
  }
}

// CVXPY SOURCE: coo_backend.py:1382-1411
// Fortran-order reshape; new_n does not enter the arithmetic.
CooTensor coo_reshape(const CooTensor &tensor, int64_t new_m, int64_t new_n) {
  CooTensor res = CooTensor::empty(new_m, new_n, tensor.param_size);
  const size_t nnz = tensor.data.size();
  if (nnz > 0 && new_m == 0) Rcpp::stop("coo_reshape: integer division by zero");
  res.data = tensor.data;
  res.param_idx = tensor.param_idx;
  res.row.resize(nnz);
  res.col.resize(nnz);
  for (size_t e = 0; e < nnz; ++e) {
    // linear index in column-major order
    const int64_t linear_idx = tensor.col[e] * tensor.m + tensor.row[e];
    res.row[e] = floor_mod(linear_idx, new_m);
    res.col[e] = floor_div(linear_idx, new_m);
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:1414-1480
// For a parametric tensor the row is the position and the column is ignored.
CooTensor reshape_parametric_constant(const CooTensor &tensor, int64_t new_m, int64_t new_n) {
  if (tensor.param_size > 1) {
    const int64_t original_size = new_m * new_n;
    if (original_size == 0) {
      Rcpp::stop("reshape_parametric_constant: integer division by zero");
    }
    const int64_t broadcast_factor = floor_div(tensor.m * tensor.n, original_size);
    std::vector<int64_t> pos = tensor.row;
    std::vector<double> data = tensor.data;
    std::vector<int64_t> param_idx = tensor.param_idx;
    if (broadcast_factor > 1) {
      for (size_t e = 0; e < pos.size(); ++e) pos[e] = floor_div(pos[e], broadcast_factor);
      _deduplicate_parametric_entries(data, param_idx, pos, original_size);
    }
    CooTensor res = CooTensor::empty(new_m, new_n, tensor.param_size);
    res.row.resize(pos.size());
    res.col.resize(pos.size());
    for (size_t e = 0; e < pos.size(); ++e) {
      res.row[e] = floor_mod(pos[e], new_m);
      res.col[e] = floor_div(pos[e], new_m);
    }
    res.data.swap(data);
    res.param_idx.swap(param_idx);
    return res;
  } else {
    // Non-parametric: use standard linear index reshaping
    return coo_reshape(tensor, new_m, new_n);
  }
}

// CVXPY SOURCE: coo_backend.py:1505-1525
TensorRepresentation CooTensorView::get_tensor_representation(int64_t row_offset,
                                                              int64_t total_rows) const {
  require_tensor("get_tensor_representation");
  std::vector<TensorRepresentation> tensor_representations;

  for (CooDict::const_iterator v = tensor.begin(); v != tensor.end(); ++v) {
    const int64_t col_offset = ctx->get_id_to_col(v->first);
    for (CooParamDict::const_iterator p = v->second.begin(); p != v->second.end(); ++p) {
      const int64_t param_offset = ctx->get_param_to_col(p->first);
      const CooTensor &compact = p->second;
      const size_t nnz = compact.data.size();
      tensor_representations.push_back(TensorRepresentation());
      TensorRepresentation &rep = tensor_representations.back();
      rep.rows = total_rows;
      rep.cols = ctx->var_length + 1;
      rep.data = compact.data;
      rep.row.resize(nnz);
      rep.col.resize(nnz);
      rep.parameter_offset.resize(nnz);
      for (size_t e = 0; e < nnz; ++e) {
        rep.row[e] = compact.row[e] + row_offset;
        rep.col[e] = compact.col[e] + col_offset;
        rep.parameter_offset[e] = compact.param_idx[e] + param_offset;
      }
    }
  }

  return TensorRepresentation::combine(tensor_representations);
}

// CVXPY SOURCE: coo_backend.py:1548-1555; `tensor` is moved into the view.
CooTensorView CooTensorView::create_new_tensor_view(const std::set<int> &variable_ids,
                                                    CooDict &tensor,
                                                    bool is_parameter_free) const {
  CooTensorView view;
  view.has_tensor = true;
  view.variable_ids = variable_ids;
  view.tensor.swap(tensor);
  view.is_parameter_free = is_parameter_free;
  view.ctx = ctx;
  return view;
}

// CVXPY SOURCE: coo_backend.py:1527-1536
// Select 'rows' from each parameter slice.
void CooTensorView::select_rows(const std::vector<int64_t> &rows) {
  apply_all([&rows](CooTensor &compact, int64_t) { compact = compact.select_rows(rows); });
}

// CVXPY SOURCE: coo_backend.py:1582-1587
CooTensorView CooCanonBackend::get_empty_view() const {
  return CooTensorView::get_empty_view(ctx_);
}

// The id of a VARIABLE or PARAM node. CVXR's builder stores it as the single
// entry of dense_data (canonInterface.R, build_lin_op_tree).
int get_id_data(const LinOp &lin) {
  if (lin.type != VARIABLE && lin.type != PARAM) {
    Rcpp::stop("get_id_data: expected VARIABLE or PARAM LinOp type");
  }
  if (lin.dense_data.size() < 1) {
    Rcpp::stop("get_id_data: VARIABLE or PARAM LinOp carries no id");
  }
  return (int) lin.dense_data(0, 0);
}

// CVXPY SOURCE: coo_backend.py:1589-1605
// {var_id: {Constant.ID: tensor}} where tensor is identity-like.
CooDict CooCanonBackend::get_variable_tensor(const Shape &shape, int var_id) const {
  const int64_t size = shape_prod(shape);
  if (size < 0) Rcpp::stop("get_variable_tensor: negative size");
  CooTensor compact = CooTensor::empty(size, size, 1);
  compact.data.assign((size_t) size, 1.0);
  compact.row.resize((size_t) size);
  compact.col.resize((size_t) size);
  compact.param_idx.assign((size_t) size, 0);
  for (int64_t i = 0; i < size; ++i) {
    compact.row[(size_t) i] = i;
    compact.col[(size_t) i] = i;
  }
  CooDict res;
  res[var_id][CONSTANT_ID] = std::move(compact);
  return res;
}

// CVXPY SOURCE: coo_backend.py:1607-1641
// {Constant.ID: {Constant.ID: tensor}} as a column vector. Sparse data keeps
// its stored entries, zeros included; dense data drops exact zeros.
// Upstream's arm for N-D sparse constants (1619-1622, CVXPY 1.9.4, #3625) is
// absent: a LinOp holds sparse data as a 2-D matrix only (LinOp.h), so the
// 2-D arm is the only one that can be reached (n/a-for-r).
CooDict CooCanonBackend::get_data_tensor(const LinOp &lin_op) const {
  CooTensor compact;
  compact.n = 1;
  compact.param_size = 1;
  if (lin_op.sparse) {
    const Matrix &sp = lin_op.sparse_data;
    const int64_t nrows = sp.rows();
    compact.m = nrows * (int64_t) sp.cols();
    const size_t nnz = (size_t) sp.nonZeros();
    compact.data.reserve(nnz);
    compact.row.reserve(nnz);
    for (int k = 0; k < sp.outerSize(); ++k) {
      for (Matrix::InnerIterator it(sp, k); it; ++it) {
        // Fortran order: linear_idx = col * nrows + row
        compact.row.push_back((int64_t) it.col() * nrows + (int64_t) it.row());
        compact.data.push_back(it.value());
      }
    }
  } else {
    const Eigen::MatrixXd &dense = lin_op.dense_data;
    const int64_t size = dense.size();
    compact.m = size;
    const double *flat = dense.data();  // column-major, as flatten(order='F')
    for (int64_t i = 0; i < size; ++i) {
      if (flat[i] != 0) {
        compact.row.push_back(i);
        compact.data.push_back(flat[i]);
      }
    }
  }
  compact.col.assign(compact.data.size(), 0);
  compact.param_idx.assign(compact.data.size(), 0);
  CooDict res;
  res[CONSTANT_ID][CONSTANT_ID] = std::move(compact);
  return res;
}

// CVXPY SOURCE: coo_backend.py:1643-1664
// {Constant.ID: {parameter_id: tensor}}: each parameter element is its own
// slice, param[i] = 1 at position (i, 0) in slice i.
CooDict CooCanonBackend::get_param_tensor(const Shape &shape, int parameter_id) const {
  const int64_t param_size = ctx_.get_param_to_size(parameter_id);
  const int64_t size = shape_prod(shape);
  if (param_size < 0) Rcpp::stop("get_param_tensor: negative parameter size");
  CooTensor compact = CooTensor::empty(size, 1, param_size);
  compact.data.assign((size_t) param_size, 1.0);
  compact.row.resize((size_t) param_size);
  compact.col.assign((size_t) param_size, 0);
  compact.param_idx.resize((size_t) param_size);
  for (int64_t i = 0; i < param_size; ++i) {
    compact.row[(size_t) i] = i;
    compact.param_idx[(size_t) i] = i;
  }
  CooDict res;
  res[CONSTANT_ID][parameter_id] = std::move(compact);
  return res;
}

// CVXPY SOURCE: coo_backend.py:1666-1668
TensorRepresentation
CooCanonBackend::concatenate_tensors(std::vector<TensorRepresentation> &tensors) const {
  return TensorRepresentation::combine(tensors);
}

// CVXPY SOURCE: coo_backend.py:1674-1717
// Sum entries along an axis (ND-aware). An unset axis field is upstream's
// `lin_op.data is None` or `axis is None`: sum every entry to a scalar.
CooTensorView CooCanonBackend::sum_entries(const LinOp &lin_op, CooTensorView view) const {
  const Shape shape = arg_shape_of(lin_op, "sum_entries");

  if (!lin_op.has_axis) {
    view.accumulate_over_variables([](CooTensor &compact, int64_t) {
      compact.row.assign(compact.row.size(), 0);
      compact.m = 1;
    });
  } else {
    // row_map[i] tells us which output row input row i maps to
    int64_t new_m;
    const std::vector<int64_t> row_map = _get_sum_row_map(shape, lin_op.axis, new_m);
    view.accumulate_over_variables([&row_map, new_m](CooTensor &compact, int64_t) {
      for (size_t e = 0; e < compact.row.size(); ++e) {
        const int64_t r = compact.row[e];
        if (r < 0 || r >= (int64_t) row_map.size()) {
          Rcpp::stop("sum_entries: row %s is outside the %s entries of the argument",
                     i64(r).c_str(), i64((int64_t) row_map.size()).c_str());
        }
        compact.row[e] = row_map[(size_t) r];
      }
      compact.m = new_m;
    });
  }
  return view;
}

// CVXPY SOURCE: coo_backend.py:1719-1730
// row_map[i] is the output row for input row i: the Fortran-order position
// of the kept coordinates. Upstream fails with an IndexError when the axes
// cover every dimension (np.ravel_multi_index gets no dimensions); that case
// stops here (mapping note 10, point g).
std::vector<int64_t> CooCanonBackend::_get_sum_row_map(const Shape &shape,
                                                       const std::vector<int> &axis,
                                                       int64_t &new_m) {
  const size_t nd = shape.size();
  std::vector<char> summed(nd, 0);  // normalize_axis_tuple(axis, len(shape))
  for (size_t i = 0; i < axis.size(); ++i) {
    const int64_t nd_i = (int64_t) nd;
    if (axis[i] < -nd_i || axis[i] >= nd_i) {
      Rcpp::stop("sum_entries: axis %d is out of bounds for array of dimension %d", axis[i],
                 (int) nd);
    }
    const size_t ax = (size_t) (axis[i] < 0 ? axis[i] + nd_i : axis[i]);
    if (summed[ax]) Rcpp::stop("sum_entries: repeated axis");
    summed[ax] = 1;
  }
  Shape out_dims;
  std::vector<size_t> out_axes;
  for (size_t d = 0; d < nd; ++d) {
    if (!summed[d]) {
      out_axes.push_back(d);
      out_dims.push_back(shape[d]);
    }
  }
  if (out_axes.empty()) {
    Rcpp::stop("sum_entries: an axis argument that covers every dimension is not "
               "supported by the COO backend (CVXPY raises an IndexError here)");
  }
  new_m = checked_size(out_dims, "sum_entries");
  const std::vector<int64_t> out_strides = f_strides(out_dims);

  const int64_t total = checked_size(shape, "sum_entries");
  std::vector<int64_t> row_map((size_t) total);
  std::vector<int64_t> idx(nd, 0);
  for (int64_t t = 0; t < total; ++t) {
    int64_t row = 0;
    for (size_t o = 0; o < out_axes.size(); ++o) row += idx[out_axes[o]] * out_strides[o];
    row_map[(size_t) t] = row;
    next_f_index(idx, shape);
  }
  return row_map;
}

// CVXPY SOURCE: coo_backend.py:1732-1746
// Reshape tensor (column-major/Fortran order).
CooTensorView CooCanonBackend::reshape(const LinOp &lin_op, CooTensorView view) const {
  const int64_t new_m = checked_size(shape_of(lin_op), "reshape");
  view.accumulate_over_variables([new_m](CooTensor &compact, int64_t) {
    compact = coo_reshape(compact, new_m, compact.n);
  });
  return view;
}

// The matmul shared by the constant cases of mul, rmul and conv:
// coo_matmul(stacked_compact, compact) on every slice.
static CooTensorView matmul_all(const CooTensor &stacked_compact, CooTensorView view) {
  view.accumulate_over_variables([&stacked_compact](CooTensor &compact, int64_t) {
    compact = coo_matmul(stacked_compact, compact);
  });
  return view;
}

// CVXPY SOURCE: coo_backend.py:1750-1780
// Case 3: 2D constant @ ND variable using Kronecker structure.
CooTensorView CooCanonBackend::_mul_kronecker(ConstData &lhs_data, const Shape &const_shape,
                                              const Shape &var_shape,
                                              CooTensorView view) const {
  int64_t batch_size, n;
  bool const_has_batch;
  get_nd_matmul_dims(const_shape, var_shape, batch_size, n, const_has_batch);

  // Convert to CooTensor if needed
  CooTensor lhs_tensor;
  if (lhs_data.kind == ConstData::SINGLE) {
    lhs_tensor = std::move(lhs_data.single);
  } else if (lhs_data.kind == ConstData::RAW) {
    lhs_tensor = _to_coo_tensor(*lhs_data.raw);
  } else {
    Rcpp::stop("Expected single matrix, got dict");  // coo_backend.py:2136
  }

  const CooTensor stacked_compact = _kron_nd_structure_mul(std::move(lhs_tensor), batch_size, n);
  return matmul_all(stacked_compact, std::move(view));
}

// The raw data of a batch-varying constant, flattened in Fortran order
// (upstream: lin_op.data.data, a numpy array).
static std::vector<double> raw_batch_constant(const LinOp &constant) {
  // upstream: assert lin_op.data.type in {"dense_const", "sparse_const", "scalar_const"}
  if (constant.type != DENSE_CONST && constant.type != SPARSE_CONST &&
      constant.type != SCALAR_CONST) {
    Rcpp::stop("Batch-varying constants must be non-parametric");
  }
  if (constant.sparse) {
    // a sparse matrix has two dimensions and cannot be batch varying
    Rcpp::stop("Batch-varying constants must be dense");
  }
  const double *flat = constant.dense_data.data();
  return std::vector<double>(flat, flat + constant.dense_data.size());
}

// CVXPY SOURCE: coo_backend.py:1782-1809
// Case 2: Batch-varying constant @ variable using interleaved structure.
// The raw data is read from the constant leaf, as upstream does.
CooTensorView CooCanonBackend::_mul_interleaved(const LinOp &lin_op, const Shape &var_shape,
                                                CooTensorView view) const {
  const LinOp &constant = data_node_of(lin_op, "mul");
  const CooTensor stacked_compact =
      _build_interleaved_mul(raw_batch_constant(constant), shape_of(constant), var_shape);
  return matmul_all(stacked_compact, std::move(view));
}

// CVXPY SOURCE: coo_backend.py:1811-1838
// Case 1: parametric constant @ variable. Each parameter slice is expanded
// with the Kronecker structure.
CooTensorView CooCanonBackend::_mul_parametric_lhs(CooParamDict &lhs_data,
                                                   const Shape &const_shape,
                                                   const Shape &var_shape,
                                                   CooTensorView view) const {
  int64_t batch_size, n;
  bool const_has_batch;
  get_nd_matmul_dims(const_shape, var_shape, batch_size, n, const_has_batch);

  CooParamDict expanded_lhs;
  for (CooParamDict::iterator it = lhs_data.begin(); it != lhs_data.end(); ++it) {
    expanded_lhs[it->first] = _kron_nd_structure_mul(std::move(it->second), batch_size, n);
  }
  return _apply_parametric_matmul(expanded_lhs, std::move(view));
}

// CVXPY SOURCE: coo_backend.py:1840-1850
// Left-multiply each variable tensor in the view by per-parameter matrices.
// The whole per-variable dict is replaced, using only its Constant.ID slice.
CooTensorView CooCanonBackend::_apply_parametric_matmul(const CooParamDict &expanded,
                                                        CooTensorView view) {
  view.require_tensor("_apply_parametric_matmul");
  for (CooDict::iterator v = view.tensor.begin(); v != view.tensor.end(); ++v) {
    CooParamDict::const_iterator c = v->second.find(CONSTANT_ID);
    if (c == v->second.end()) {
      Rcpp::stop("_apply_parametric_matmul: variable %d has no constant slice", v->first);
    }
    CooParamDict replaced;
    for (CooParamDict::const_iterator p = expanded.begin(); p != expanded.end(); ++p) {
      replaced[p->first] = coo_matmul(p->second, c->second);
    }
    v->second.swap(replaced);
  }
  view.is_parameter_free = false;
  return view;
}

// The identity column of a parameter used directly as an operand
// (coo_backend.py:1912-1918, 2319-2325): dP/dP = I, one entry per element.
static CooTensor identity_column(int64_t size, int64_t param_size, const char *where) {
  if (param_size < 0) Rcpp::stop("%s: negative parameter size", where);
  CooTensor column = CooTensor::empty(size, 1, param_size);
  column.data.assign((size_t) param_size, 1.0);
  column.row.resize((size_t) param_size);
  column.col.assign((size_t) param_size, 0);
  column.param_idx.resize((size_t) param_size);
  for (int64_t i = 0; i < param_size; ++i) {
    column.row[(size_t) i] = i;
    column.param_idx[(size_t) i] = i;
  }
  return column;
}

// CVXPY SOURCE: coo_backend.py:1852-1959
// Matrix multiply C @ X, where C is constant or parametric and X is variable.
CooTensorView CooCanonBackend::mul(const LinOp &lin_op, CooTensorView view) {
  if (lin_op.linOp_data == nullptr) {
    Rcpp::stop("mul: the LinOp has no data sub-tree");
  }
  if (lin_op.args.empty() || lin_op.args[0] == nullptr) {
    Rcpp::stop("mul: the LinOp has no argument");
  }
  const LinOp &constant = *lin_op.linOp_data;
  const Shape var_shape = shape_of(*lin_op.args[0]);
  const Shape const_shape = shape_of(constant);

  CooParamDict lhs_data;

  // Get constant data - check for direct param case first (1898-1931)
  if (constant.type == PARAM) {
    // Parameters are stored in column-major (Fortran) order:
    // param_idx=0 -> A[0,0], param_idx=1 -> A[1,0], ..., param_idx=m -> A[0,1]
    const int param_id = get_id_data(constant);
    const int64_t param_size = ctx_.get_param_to_size(param_id);
    const int64_t size = shape_prod(const_shape);
    if (is_batch_varying(const_shape)) {
      // ND parameter with batch dims: each batch element has its own (m, k)
      // slice of P, so the Kronecker expansion does not apply. Build the
      // interleaved structure directly from the identity column (dP/dP = I).
      CooParamDict expanded;
      expanded[param_id] = _build_interleaved_param_mul(
          identity_column(size, param_size, "mul"), const_shape, var_shape);
      return _apply_parametric_matmul(expanded, std::move(view));
    }
    // 2D (or trivial batch dims): treat as an (m, k) matrix.
    int64_t m, k;
    if (const_shape.size() >= 2) {
      m = const_shape[const_shape.size() - 2];
      k = const_shape[const_shape.size() - 1];
    } else {
      m = 1;
      k = size;
    }
    // Upstream builds index arrays of length m * k next to data of length
    // param_size and fails later if they differ.
    if (m < 0 || k < 0 || m * k != param_size) {
      Rcpp::stop("mul: parameter %d has %s elements but its matrix shape has %s", param_id,
                 std::to_string(param_size).c_str(), std::to_string(m * k).c_str());
    }
    CooTensor lhs = CooTensor::empty(m, k, param_size);
    lhs.data.assign((size_t) param_size, 1.0);
    lhs.row.resize((size_t) param_size);
    lhs.col.resize((size_t) param_size);
    lhs.param_idx.resize((size_t) param_size);
    size_t pos = 0;
    for (int64_t j = 0; j < k; ++j) {
      for (int64_t i = 0; i < m; ++i, ++pos) {
        lhs.row[pos] = i;                    // np.tile(np.arange(m), k)
        lhs.col[pos] = j;                    // np.repeat(np.arange(k), m)
        lhs.param_idx[pos] = (int64_t) pos;  // np.arange(param_size)
      }
    }
    lhs_data[param_id] = std::move(lhs);
    return _mul_parametric_lhs(lhs_data, const_shape, var_shape, std::move(view));
  }

  if (is_batch_varying(const_shape)) {
    // Batch-varying constant: keep the column format, which preserves the
    // batch structure.
    ConstData data = get_constant_data(constant, nullptr);
    if (!data.is_param_free) {
      // Case 1b: Batch-varying parametric LHS
      CooParamDict expanded;
      for (CooParamDict::iterator it = data.by_param.begin(); it != data.by_param.end(); ++it) {
        expanded[it->first] = _build_interleaved_param_mul(it->second, const_shape, var_shape);
      }
      return _apply_parametric_matmul(expanded, std::move(view));
    }
    // Case 2: Batch-varying constant
    return _mul_interleaved(lin_op, var_shape, std::move(view));
  }
  // Compute 2D target shape (last 2 dims for ND, row vector for 1D)
  if (const_shape.empty()) {
    Rcpp::stop("mul: the constant operand is 0-D");  // upstream: const_shape[0]
  }
  Shape target(2);
  if (const_shape.size() >= 2) {
    target[0] = const_shape[const_shape.size() - 2];
    target[1] = const_shape[const_shape.size() - 1];
  } else {
    target[0] = 1;
    target[1] = const_shape[0];
  }
  ConstData data = get_constant_data(constant, &target);

  if (!data.is_param_free) {
    // Case 1: Parametric LHS
    return _mul_parametric_lhs(data.by_param, const_shape, var_shape, std::move(view));
  } else {
    // Case 3: 2D constant (or trivial batch dims like (1, m, k))
    return _mul_kronecker(data, const_shape, var_shape, std::move(view));
  }
}

// CVXPY SOURCE: coo_backend.py:1961-1970
void CooCanonBackend::get_constant_data_from_const(const LinOp &lin_op) {
  if (lin_op.type != SCALAR_CONST && lin_op.type != DENSE_CONST &&
      lin_op.type != SPARSE_CONST) {
    Rcpp::stop("Unknown const type: %d", (int) lin_op.type);
  }
}

// CVXPY SOURCE: coo_backend.py:1972-2005
// Division by constant: x / d. The divisor is coalesced before the two zero
// checks (mapping note 5.3).
CooTensorView CooCanonBackend::div(const LinOp &lin_op, CooTensorView view) {
  ConstData rhs = get_constant_data(data_node_of(lin_op, "div"), nullptr);
  if (!rhs.is_param_free) Rcpp::stop("div doesn't support parametrized divisor");

  // Get reciprocal values
  CooTensor rhs_recip = _to_coo_tensor(rhs.single, false, 0);
  // Check for zero divisors (both explicit zeros and implicit zeros from sparsity)
  for (size_t e = 0; e < rhs_recip.data.size(); ++e) {
    if (rhs_recip.data[e] == 0) {
      Rcpp::stop("Division by zero encountered in divisor (explicit zero)");
    }
  }
  const int64_t expected_entries = rhs_recip.m * rhs_recip.n * rhs_recip.param_size;
  if (rhs_recip.nnz() < expected_entries) {
    Rcpp::stop("Division by zero encountered in divisor (sparse with implicit zeros)");
  }
  // Invert the data
  for (size_t e = 0; e < rhs_recip.data.size(); ++e) rhs_recip.data[e] = 1.0 / rhs_recip.data[e];

  view.accumulate_over_variables([&rhs_recip](CooTensor &compact, int64_t) {
    compact = coo_mul_elem(compact, rhs_recip);
  });
  return view;
}

// CVXPY SOURCE: coo_backend.py:2007-2037
// Element-wise multiplication: x * d.
CooTensorView CooCanonBackend::mul_elem(const LinOp &lin_op, CooTensorView view) {
  ConstData lhs = get_constant_data(data_node_of(lin_op, "mul_elem"), nullptr);

  if (lhs.is_param_free) {
    const CooTensor lhs_compact = _to_coo_tensor(lhs.single, false, 0);
    view.accumulate_over_variables([&lhs_compact](CooTensor &compact, int64_t) {
      compact = coo_mul_elem(compact, lhs_compact);
    });
    return view;
  }

  // Parametrized mul_elem: each parameter slice against the Constant.ID
  // slice of every variable; the per-variable dict is replaced.
  CooParamDict lhs_ct;
  for (CooParamDict::const_iterator it = lhs.by_param.begin(); it != lhs.by_param.end(); ++it) {
    lhs_ct[it->first] = _to_coo_tensor(it->second, true, it->first);
  }
  view.require_tensor("mul_elem");
  for (CooDict::iterator v = view.tensor.begin(); v != view.tensor.end(); ++v) {
    CooParamDict::const_iterator c = v->second.find(CONSTANT_ID);
    if (c == v->second.end()) {
      Rcpp::stop("mul_elem: variable %d has no constant slice", v->first);
    }
    CooParamDict result;
    for (CooParamDict::const_iterator p = lhs_ct.begin(); p != lhs_ct.end(); ++p) {
      result[p->first] = coo_mul_elem(p->second, c->second);
    }
    v->second.swap(result);
  }
  view.is_parameter_free = false;
  return view;
}

// CVXPY SOURCE: coo_backend.py:2039-2056
// Promote a scalar by repeating: rows = [0, 0, ...] copies the single row to
// every output position.
CooTensorView CooCanonBackend::promote(const LinOp &lin_op, CooTensorView view) const {
  const int64_t num_entries = checked_size(shape_of(lin_op), "promote");
  view.select_rows(std::vector<int64_t>((size_t) num_entries, 0));
  return view;
}

// CVXPY SOURCE: coo_backend.py:2058-2096
// Broadcast to a larger shape by replicating elements:
//   np.broadcast_to(np.arange(size).reshape(original_shape, order="F"),
//                   broadcast_shape).flatten(order="F")
CooTensorView CooCanonBackend::broadcast_to(const LinOp &lin_op, CooTensorView view) const {
  const Shape broadcast_shape = shape_of(lin_op);
  const Shape original_shape = arg_shape_of(lin_op, "broadcast_to");
  const size_t nd = broadcast_shape.size(), ond = original_shape.size();
  if (ond > nd) {
    Rcpp::stop("broadcast_to: input operand has more dimensions than allowed by the axis "
               "remapping");
  }
  // numpy aligns the shapes at their last dimension
  const size_t lead = nd - ond;
  for (size_t d = 0; d < ond; ++d) {
    if (original_shape[d] != 1 && original_shape[d] != broadcast_shape[lead + d]) {
      Rcpp::stop("broadcast_to: operands could not be broadcast together with remapped "
                 "shapes");
    }
  }
  const std::vector<int64_t> strides = f_strides(original_shape);
  checked_size(original_shape, "broadcast_to");
  const int64_t total = checked_size(broadcast_shape, "broadcast_to");
  std::vector<int64_t> rows((size_t) total);
  std::vector<int64_t> idx(nd, 0);
  for (int64_t t = 0; t < total; ++t) {
    int64_t row = 0;
    for (size_t d = 0; d < ond; ++d) {
      if (original_shape[d] != 1) row += idx[lead + d] * strides[d];
    }
    rows[(size_t) t] = row;
    next_f_index(idx, broadcast_shape);
  }
  // select_rows handles the duplication via _select_rows_with_duplicates
  view.select_rows(rows);
  return view;
}

// CVXPY SOURCE: coo_backend.py:2100-2127
// Convert vector to diagonal matrix: each entry moves to its diagonal position.
CooTensorView CooCanonBackend::diag_vec(const LinOp &lin_op, CooTensorView view) const {
  const int64_t k = int_data_of(lin_op, "diag_vec");  // Diagonal offset
  if (lin_op.size.empty()) Rcpp::stop("diag_vec: the LinOp shape is 0-D");  // lin_op.shape[0]
  const int64_t n = lin_op.size[0];
  const int64_t total_rows = n * n;
  view.apply_all([k, n, total_rows](CooTensor &compact, int64_t) {
    for (size_t e = 0; e < compact.row.size(); ++e) {
      if (k == 0) {
        compact.row[e] = compact.row[e] * (n + 1);
      } else if (k > 0) {
        compact.row[e] = compact.row[e] * (n + 1) + n * k;
      } else {
        compact.row[e] = compact.row[e] * (n + 1) - k;
      }
    }
    compact.m = total_rows;
  });
  return view;
}

// CVXPY SOURCE: coo_backend.py:2133-2167, raw data of a constant leaf.
// Dense: np.atleast_2d, then np.nonzero (row-major order, zeros dropped).
// Sparse: the stored entries of tocoo(), explicit zeros kept, nothing summed.
// The dimensions come from the node's shape, not from the Eigen object
// (mapping note 4.5).
CooTensor CooCanonBackend::_to_coo_tensor(const LinOp &raw) {
  CooTensor res;
  res.param_size = 1;
  if (raw.sparse) {
    const Matrix &sp = raw.sparse_data;
    res.m = sp.rows();
    res.n = sp.cols();
    for (int k = 0; k < sp.outerSize(); ++k) {
      for (Matrix::InnerIterator it(sp, k); it; ++it) {
        res.data.push_back(it.value());
        res.row.push_back((int64_t) it.row());
        res.col.push_back((int64_t) it.col());
      }
    }
  } else {
    const Shape shape = shape_of(raw);
    if (shape.size() > 2) {
      Rcpp::stop("_to_coo_tensor: a dense constant with more than two dimensions");
    }
    // np.atleast_2d: a 1-D array of length n is (1, n), a 0-D one (1, 1)
    res.m = shape.size() == 2 ? shape[0] : 1;
    res.n = shape.size() == 2 ? shape[1] : (shape.size() == 1 ? shape[0] : 1);
    const Eigen::MatrixXd &dense = raw.dense_data;
    if (res.m < 0 || res.n < 0 || (int64_t) dense.size() != res.m * res.n) {
      Rcpp::stop("_to_coo_tensor: a dense constant of %s values for the shape (%s, %s)",
                 i64((int64_t) dense.size()).c_str(), i64(res.m).c_str(), i64(res.n).c_str());
    }
    const double *flat = dense.data();  // column-major
    for (int64_t i = 0; i < res.m; ++i) {
      for (int64_t j = 0; j < res.n; ++j) {
        const double v = flat[(size_t) (i + res.m * j)];
        if (v != 0) {
          res.data.push_back(v);
          res.row.push_back(i);
          res.col.push_back(j);
        }
      }
    }
  }
  res.param_idx.assign(res.data.size(), 0);
  return res;
}

// CVXPY SOURCE: coo_backend.py:2133-2167, a CooTensor as input. `matrix.tocoo()`
// is the coalesced stacked matrix (:124-126), of shape (param_size * m, n).
// Without a parameter id the result has one slice of that shape; with one the
// stacked rows are split back into param_to_size[param_id] slices.
CooTensor CooCanonBackend::_to_coo_tensor(const CooTensor &matrix, bool has_param_id,
                                          int param_id) const {
  const StackedSparse coo = matrix.to_stacked_sparse();
  CooTensor res;
  res.data = coo.data;
  res.row = coo.row;
  res.col = coo.col;
  res.n = coo.cols;
  if (has_param_id) {
    const int64_t p = ctx_.get_param_to_size(param_id);
    if (p == 0) Rcpp::stop("_to_coo_tensor: integer division by zero");
    const int64_t slice_m = floor_div(coo.rows, p);
    if (slice_m == 0 && !res.data.empty()) {
      Rcpp::stop("_to_coo_tensor: integer division by zero");
    }
    res.param_idx.resize(res.row.size());
    for (size_t e = 0; e < res.row.size(); ++e) {
      // param_idx, rows = np.divmod(rows, slice_m)
      res.param_idx[e] = floor_div(res.row[e], slice_m);
      res.row[e] = floor_mod(res.row[e], slice_m);
    }
    res.m = slice_m;
    res.param_size = p;
  } else {
    res.param_idx.assign(res.data.size(), 0);
    res.m = coo.rows;
    res.param_size = 1;
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:2171-2202
// ND rmul Case 3: ND variable @ 2D constant using Kronecker structure.
CooTensorView CooCanonBackend::_rmul_kronecker(ConstData &rhs_data, const Shape &const_shape,
                                               const Shape &var_shape,
                                               CooTensorView view) const {
  int64_t batch_size, m, n;
  bool const_has_batch;
  get_nd_rmul_dims(var_shape, const_shape, batch_size, m, n, const_has_batch);

  // Convert to CooTensor if needed
  CooTensor rhs_tensor;
  if (rhs_data.kind == ConstData::SINGLE) {
    rhs_tensor = std::move(rhs_data.single);
  } else if (rhs_data.kind == ConstData::RAW) {
    rhs_tensor = _to_coo_tensor(*rhs_data.raw);
  } else {
    Rcpp::stop("Expected single matrix, got dict");  // coo_backend.py:2136
  }

  // Apply C.T tensor I_{B*m}
  const CooTensor stacked_compact =
      _kron_nd_structure_rmul(std::move(rhs_tensor), batch_size, m);
  return matmul_all(stacked_compact, std::move(view));
}

// CVXPY SOURCE: coo_backend.py:2204-2227
// ND rmul Case 2: Batch-varying rmul using interleaved structure.
CooTensorView CooCanonBackend::_rmul_interleaved(const LinOp &lin_op, const Shape &var_shape,
                                                 CooTensorView view) const {
  const LinOp &constant = data_node_of(lin_op, "rmul");
  const CooTensor stacked_compact =
      _build_interleaved_rmul(raw_batch_constant(constant), shape_of(constant), var_shape);
  return matmul_all(stacked_compact, std::move(view));
}

// CVXPY SOURCE: coo_backend.py:2229-2254
// ND rmul Case 1: Variable @ parametric constant.
CooTensorView CooCanonBackend::_rmul_parametric_rhs(CooParamDict &rhs_data,
                                                    const Shape &const_shape,
                                                    const Shape &var_shape,
                                                    CooTensorView view) const {
  int64_t batch_size, m, n;
  bool const_has_batch;
  get_nd_rmul_dims(var_shape, const_shape, batch_size, m, n, const_has_batch);

  // Expand each parameter slice with Kronecker structure for rmul
  CooParamDict expanded_rhs;
  for (CooParamDict::iterator it = rhs_data.begin(); it != rhs_data.end(); ++it) {
    expanded_rhs[it->first] = _kron_nd_structure_rmul(std::move(it->second), batch_size, m);
  }
  return _apply_parametric_matmul(expanded_rhs, std::move(view));
}

// CVXPY SOURCE: coo_backend.py:2256-2366
// Right multiplication: X @ C where X is variable, C is constant/parametric.
// vec(X @ C) = (C.T tensor I_m) @ vec(X); the three cases mirror mul.
CooTensorView CooCanonBackend::rmul(const LinOp &lin_op, CooTensorView view) {
  const LinOp &constant = data_node_of(lin_op, "rmul");
  const Shape var_shape = arg_shape_of(lin_op, "rmul");
  const Shape const_shape = shape_of(constant);

  // Get constant data - check for direct param case first
  if (constant.type == PARAM) {
    // Parameters are stored in column-major (Fortran) order:
    // param_idx=0 -> C[0,0], param_idx=1 -> C[1,0], ..., param_idx=k -> C[0,1]
    const int param_id = get_id_data(constant);
    const int64_t param_size = ctx_.get_param_to_size(param_id);
    const int64_t size = shape_prod(const_shape);
    if (is_batch_varying(const_shape)) {
      // ND parameter with batch dims: build the interleaved structure
      // directly from the identity column (dP/dP = I).
      CooParamDict expanded;
      expanded[param_id] = _build_interleaved_param_rmul(
          identity_column(size, param_size, "rmul"), const_shape, var_shape);
      return _apply_parametric_matmul(expanded, std::move(view));
    }
    // 2D (or trivial batch dims): treat as a (k, n) matrix.
    int64_t k, n;
    if (const_shape.size() >= 2) {
      k = const_shape[const_shape.size() - 2];
      n = const_shape[const_shape.size() - 1];
    } else {
      k = size;
      n = 1;
    }
    // Upstream builds index arrays of length k * n next to data of length
    // param_size and fails later if they differ.
    if (k < 0 || n < 0 || k * n != param_size) {
      Rcpp::stop("rmul: parameter %d has %s elements but its matrix shape has %s", param_id,
                 std::to_string(param_size).c_str(), std::to_string(k * n).c_str());
    }
    CooTensor rhs = CooTensor::empty(k, n, param_size);
    rhs.data.assign((size_t) param_size, 1.0);
    rhs.row.resize((size_t) param_size);
    rhs.col.resize((size_t) param_size);
    rhs.param_idx.resize((size_t) param_size);
    size_t pos = 0;
    for (int64_t j = 0; j < n; ++j) {
      for (int64_t i = 0; i < k; ++i, ++pos) {
        rhs.row[pos] = i;                    // np.tile(np.arange(k), n)
        rhs.col[pos] = j;                    // np.repeat(np.arange(n), k)
        rhs.param_idx[pos] = (int64_t) pos;  // np.arange(param_size)
      }
    }
    CooParamDict rhs_data;
    rhs_data[param_id] = std::move(rhs);
    return _rmul_parametric_rhs(rhs_data, const_shape, var_shape, std::move(view));
  }

  if (is_batch_varying(const_shape)) {
    // Batch-varying constant: keep the column format, which preserves the
    // batch structure.
    ConstData data = get_constant_data(constant, nullptr);
    if (!data.is_param_free) {
      // Case 1b: Batch-varying parametric RHS
      CooParamDict expanded;
      for (CooParamDict::iterator it = data.by_param.begin(); it != data.by_param.end(); ++it) {
        expanded[it->first] = _build_interleaved_param_rmul(it->second, const_shape, var_shape);
      }
      return _apply_parametric_matmul(expanded, std::move(view));
    }
    // Case 2: Batch-varying constant
    return _rmul_interleaved(lin_op, var_shape, std::move(view));
  }
  // Compute 2D target shape (last 2 dims for ND, column vector for 1D)
  if (const_shape.empty()) {
    Rcpp::stop("rmul: the constant operand is 0-D");  // upstream: const_shape[0]
  }
  Shape target(2);
  if (const_shape.size() >= 2) {
    target[0] = const_shape[const_shape.size() - 2];
    target[1] = const_shape[const_shape.size() - 1];
  } else {
    target[0] = const_shape[0];
    target[1] = 1;
  }
  ConstData data = get_constant_data(constant, &target);

  if (!data.is_param_free) {
    // Case 1: Parametric RHS
    return _rmul_parametric_rhs(data.by_param, const_shape, var_shape, std::move(view));
  } else {
    // Case 3: 2D constant (or trivial batch dims like (1, k, n))
    return _rmul_kronecker(data, const_shape, var_shape, std::move(view));
  }
}

// CVXPY SOURCE: coo_backend.py:2368-2388
// Reshape constant data from column format (m*n, 1) to the required shape.
// Every value is a CooTensor here; upstream's branch for other types (2386-2387)
// has no caller.
CooParamDict CooCanonBackend::reshape_constant_data(CooParamDict constant_data,
                                                    const Shape &lin_op_shape) {
  const int64_t new_m = lin_op_shape.size() > 0 ? lin_op_shape[0] : 1;
  const int64_t new_n = lin_op_shape.size() > 1 ? lin_op_shape[1] : 1;
  CooParamDict result;
  for (CooParamDict::iterator it = constant_data.begin(); it != constant_data.end(); ++it) {
    // Use reshape_parametric_constant for proper param_idx handling
    result[it->first] = reshape_parametric_constant(it->second, new_m, new_n);
  }
  return result;
}

// CVXPY SOURCE: coo_backend.py:2405-2459
// Discrete convolution: builds a Toeplitz-like matrix from the kernel and
// multiplies. conv doesn't support parameters.
CooTensorView CooCanonBackend::conv(const LinOp &lin_op, CooTensorView view) {
  const LinOp &kernel = data_node_of(lin_op, "conv");
  // Compute target shape (2D shape, or row vector for 1D, or (1,1) for 0D)
  const Shape data_shape = shape_of(kernel);
  Shape target(2, 1);
  if (data_shape.size() == 2) {
    target = data_shape;
  } else if (data_shape.size() == 1) {
    target[1] = data_shape[0];
  }
  ConstData lhs = get_constant_data(kernel, &target);
  if (!lhs.is_param_free) Rcpp::stop("conv doesn't support parametrized kernel");

  // Convert to sparse: a CooTensor is coalesced (to_stacked_sparse); raw
  // sparse data keeps its stored entries; raw dense data loses its zeros.
  StackedSparse lhs_sparse;
  if (lhs.kind == ConstData::SINGLE) {
    lhs_sparse = lhs.single.to_stacked_sparse();
  } else {
    const CooTensor raw = _to_coo_tensor(*lhs.raw);
    lhs_sparse.data = raw.data;
    lhs_sparse.row = raw.row;
    lhs_sparse.col = raw.col;
    lhs_sparse.rows = raw.m;
    lhs_sparse.cols = raw.n;
  }

  // Need column vector for convolution
  if (lhs_sparse.rows == 1 && lhs_sparse.cols > 1) {
    // Row vector -> transpose to column
    lhs_sparse.row.swap(lhs_sparse.col);
    std::swap(lhs_sparse.rows, lhs_sparse.cols);
  }

  if (lin_op.size.empty()) Rcpp::stop("conv: the LinOp shape is 0-D");  // lin_op.shape[0]
  const int64_t rows = lin_op.size[0];
  const Shape arg_shape = arg_shape_of(lin_op, "conv");
  const int64_t cols = arg_shape.size() > 0 ? arg_shape[0] : 1;

  // Build Toeplitz-like convolution matrix; sp.csr_array sums duplicates and
  // raises on an index outside (rows, cols).
  const size_t nonzeros = lhs_sparse.data.size();
  std::vector<double> data;
  std::vector<int64_t> row_idx, col_idx;
  for (int64_t c = 0; c < cols; ++c) {
    for (size_t e = 0; e < nonzeros; ++e) {
      row_idx.push_back(lhs_sparse.row[e] + c);
      col_idx.push_back(lhs_sparse.col[e] + c);
      data.push_back(lhs_sparse.data[e]);
    }
  }
  const StackedSparse conv_matrix = coalesce(data, row_idx, col_idx, rows, cols);
  CooTensor conv_compact = CooTensor::empty(rows, cols, 1);
  conv_compact.data = conv_matrix.data;
  conv_compact.row = conv_matrix.row;
  conv_compact.col = conv_matrix.col;
  conv_compact.param_idx.assign(conv_compact.data.size(), 0);

  view.accumulate_over_variables([&conv_compact](CooTensor &compact, int64_t) {
    if (compact.param_size != 1) Rcpp::stop("conv doesn't support parametrized input");
    compact = coo_matmul(conv_compact, compact);
  });
  return view;
}

// sp.kron(a, b).tocsr()[row_idx, :] as a one-slice tensor: entry
// (ia * b.rows + ib, ja * b.cols + jb) = a * b, then row r of the result is
// row row_idx[r] of the product. Both inputs are coalesced.
static CooTensor kron_select_rows(const StackedSparse &a, const StackedSparse &b,
                                  const std::vector<int64_t> &row_idx) {
  const int64_t kron_rows = a.rows * b.rows;
  const size_t na = a.data.size(), nb = b.data.size();
  std::vector<double> data(na * nb);
  std::vector<int64_t> row(na * nb), col(na * nb);
  size_t pos = 0;
  for (size_t ea = 0; ea < na; ++ea) {
    for (size_t eb = 0; eb < nb; ++eb, ++pos) {
      data[pos] = a.data[ea] * b.data[eb];
      row[pos] = a.row[ea] * b.rows + b.row[eb];
      col[pos] = a.col[ea] * b.cols + b.col[eb];
    }
  }
  std::vector<int64_t> indptr, perm;
  compute_indptr(row, kron_rows, indptr, perm);

  CooTensor res = CooTensor::empty((int64_t) row_idx.size(), a.cols * b.cols, 1);
  for (size_t r = 0; r < row_idx.size(); ++r) {
    const int64_t src = row_idx[r];
    if (src < 0 || src >= kron_rows) {
      Rcpp::stop("kron: row index %s is outside the %s rows of the product", i64(src).c_str(),
                 i64(kron_rows).c_str());
    }
    for (int64_t t = indptr[(size_t) src]; t < indptr[(size_t) src + 1]; ++t) {
      const size_t e = (size_t) perm[(size_t) t];
      res.data.push_back(data[e]);
      res.row.push_back((int64_t) r);
      res.col.push_back(col[e]);
    }
  }
  res.param_idx.assign(res.data.size(), 0);
  return res;
}

// CVXPY SOURCE: coo_backend.py:2461-2503
// const_on_left: kron(constant, variable); otherwise kron(variable, constant).
// The constant is in column format, and the rows are reordered to
// column-major order. kron doesn't support parameters.
CooTensorView CooCanonBackend::_kron_impl(const LinOp &lin_op, CooTensorView view,
                                          bool const_on_left) {
  const LinOp &constant = data_node_of(lin_op, "kron");
  ConstData const_data = get_constant_data(constant, nullptr);
  if (!const_data.is_param_free) Rcpp::stop("kron doesn't support parametrized operands");

  // Convert constant to sparse (target_shape is None, so it is a CooTensor)
  const StackedSparse const_sparse = const_data.single.to_stacked_sparse();

  const Shape var_shape = arg_shape_of(lin_op, "kron");
  const Shape const_shape = shape_of(constant);
  const std::vector<int64_t> row_idx = const_on_left
                                           ? _get_kron_row_indices(const_shape, var_shape)
                                           : _get_kron_row_indices(var_shape, const_shape);

  view.accumulate_over_variables(
      [&const_sparse, &row_idx, const_on_left](CooTensor &compact, int64_t) {
        if (compact.param_size != 1) Rcpp::stop("kron doesn't support parametrized input");
        const StackedSparse x_sparse = compact.to_stacked_sparse();
        compact = const_on_left ? kron_select_rows(const_sparse, x_sparse, row_idx)
                                : kron_select_rows(x_sparse, const_sparse, row_idx);
      });
  return view;
}

// CVXPY SOURCE: coo_backend.py:2505-2507
CooTensorView CooCanonBackend::kron_r(const LinOp &lin_op, CooTensorView view) {
  return _kron_impl(lin_op, std::move(view), true);
}

// CVXPY SOURCE: coo_backend.py:2509-2511
CooTensorView CooCanonBackend::kron_l(const LinOp &lin_op, CooTensorView view) {
  return _kron_impl(lin_op, std::move(view), false);
}

// CVXPY SOURCE: coo_backend.py:2513-2546
// Trace: sum of diagonal elements, for inputs of shape (*batch, n, n).
CooTensorView CooCanonBackend::trace(const LinOp &lin_op, CooTensorView view) const {
  const Shape arg_shape = arg_shape_of(lin_op, "trace");
  if (arg_shape.empty()) Rcpp::stop("trace: the argument is 0-D");  // arg_shape[-1]
  checked_size(arg_shape, "trace");
  const int64_t n = arg_shape.back();
  int64_t batch_size = 1;
  for (size_t d = 0; d + 2 < arg_shape.size(); ++d) batch_size *= arg_shape[d];

  // In F-order layout of (*batch_flat, n, n), diagonal entry (b, i, i) is at
  // position b + batch_size * i * (n + 1): all batch elements for i=0, then
  // all for i=1, etc.
  std::vector<int64_t> diag_indices;
  for (int64_t i = 0; i < n; ++i) {
    for (int64_t b = 0; b < batch_size; ++b) {
      diag_indices.push_back(b + i * (n + 1) * batch_size);
    }
  }
  view.select_rows(diag_indices);

  // Now we have batch_size * n rows. Remap to batch_size output rows by
  // summing groups: row j -> output row j % batch_size.
  const int64_t selected = batch_size * n;
  view.apply_all([batch_size, selected](CooTensor &compact, int64_t) {
    for (size_t e = 0; e < compact.row.size(); ++e) {
      const int64_t r = compact.row[e];
      if (r < 0 || r >= selected) {
        Rcpp::stop("trace: row %s is outside the %s diagonal entries", i64(r).c_str(),
                   i64(selected).c_str());
      }
      compact.row[e] = r % batch_size;
    }
    compact.m = batch_size;
  });
  return view;
}

}  // namespace cvxr_backends
