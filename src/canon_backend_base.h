//    This file is part of CVXR
//
// CVXPY SOURCE: cvxpy/lin_ops/backends/base.py (v1.9.4)
//
// C++ port of the parts of base.py that the COO canonicalization backend
// uses (ADR D_PERF.11, notes/coo_backend_port_mapping_2026-11-13.md).
// Function and type names are upstream's. Upstream's abstract layers
// (CanonBackend, TensorView, DictTensorView, PythonCanonBackend) exist to
// share code between its SCIPY and COO backends; with one backend they are
// flattened into CooTensorView and CooCanonBackend (coo_backend.h), and the
// members that base.py defines are implemented in canon_backend_base.cpp.
//
// Everything here is in namespace cvxr_backends: Utils.h puts Vector, Matrix
// and Tensor in the global namespace.

#ifndef CANON_BACKEND_BASE_H
#define CANON_BACKEND_BASE_H

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "LinOp.h"

namespace cvxr_backends {

typedef std::vector<int64_t> Shape;

// Shape of a LinOp node as int64 (LinOp::size is std::vector<int>).
Shape shape_of(const LinOp &lin);

// np.prod(shape); the empty product is 1 (a 0-D shape).
int64_t shape_prod(const Shape &shape);

// CVXPY SOURCE: base.py:71-97
void get_nd_matmul_dims(const Shape &const_shape, const Shape &var_shape,
                        int64_t &batch_size, int64_t &n, bool &const_has_batch);

// CVXPY SOURCE: base.py:100-131
void get_nd_rmul_dims(const Shape &var_shape, const Shape &const_shape, int64_t &batch_size,
                      int64_t &m, int64_t &n, bool &const_has_batch);

// CVXPY SOURCE: base.py:134-153
bool is_batch_varying(const Shape &const_shape);

// CVXPY SOURCE: base.py:156-179
// Collapse identical copies at the same (param_idx, position); the three
// vectors are replaced by the first occurrence of each key, sorted by key.
// Different coefficients at one key stop (NaN equals NaN).
void _deduplicate_parametric_entries(std::vector<double> &data, std::vector<int64_t> &param_idx,
                                     std::vector<int64_t> &positions, int64_t num_positions);

// CVXPY SOURCE: base.py:186-244
// Sparse representation of a 3D tensor: `row` is axis 0, `col` axis 1 and
// `parameter_offset` axis 2. flatten_tensor (246-272) is done by the caller.
struct TensorRepresentation {
  std::vector<double> data;
  std::vector<int64_t> row, col, parameter_offset;
  int64_t rows, cols;  // shape

  // CVXPY SOURCE: base.py:201-215
  static TensorRepresentation combine(std::vector<TensorRepresentation> &tensors);
};

// CVXPY SOURCE: base.py:283-302 (CanonBackend.__init__)
// Reads never insert: a missing key stops with an error, as upstream's
// KeyError does.
struct BackendContext {
  std::map<int, int64_t> id_to_col;
  std::map<int, int64_t> param_to_size;
  std::map<int, int64_t> param_to_col;
  int64_t param_size_plus_one;
  int64_t var_length;

  int64_t get_id_to_col(int variable_id) const;
  int64_t get_param_to_size(int parameter_id) const;
  int64_t get_param_to_col(int parameter_id) const;
};

}  // namespace cvxr_backends

#endif
