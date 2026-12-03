//    This file is part of CVXR
//
// CVXPY SOURCE: cvxpy/lin_ops/backends/coo_backend.py (v1.9.4)
//
// C++ port of CVXPY's COO canonicalization backend (ADR D_PERF.11,
// notes/coo_backend_port_mapping_2026-11-13.md). Names are upstream's.

#ifndef COO_BACKEND_H
#define COO_BACKEND_H

#include <cstdint>
#include <map>
#include <set>
#include <vector>

#include "canon_backend_base.h"

namespace cvxr_backends {

// CVXPY SOURCE: coo_backend.py:52-82
// Counting sort, so sort_perm is stable (upstream's argsort is not; only the
// order of entries within one index can differ). Every index must be in
// [0, size).
void compute_indptr(const std::vector<int64_t> &indices, int64_t size,
                    std::vector<int64_t> &indptr, std::vector<int64_t> &sort_perm);

// A sparse matrix as upstream gets it from scipy: triplets plus a shape. From
// to_stacked_sparse() the entries are coalesced (duplicates summed, sums that
// cancel and explicit zeros kept as stored entries) and sorted by row, then
// column, as `sp.csr_array(...).tocoo()` returns them.
struct StackedSparse {
  std::vector<double> data;
  std::vector<int64_t> row, col;
  int64_t rows, cols;

  StackedSparse() : rows(0), cols(0) {}
};

// CVXPY SOURCE: coo_backend.py:85-104
// The 3D tensor T[param_idx, row, col] in COO form; data[i] is the value at
// (param_idx[i], row[i], col[i]). Duplicates are legal and are summed only
// when the final matrix is assembled.
struct CooTensor {
  std::vector<double> data;
  std::vector<int64_t> row, col, param_idx;
  int64_t m, n, param_size;

  CooTensor() : m(0), n(0), param_size(0) {}

  // CVXPY SOURCE: coo_backend.py:106-108
  int64_t nnz() const { return (int64_t) data.size(); }

  // CVXPY SOURCE: coo_backend.py:115-138 (to_stacked_sparse; tocoo, tocsr,
  // tocsc and toarray are views of the same coalesced matrix)
  // Shape (param_size * m, n). An index outside the shape stops, as scipy's
  // constructor raises.
  StackedSparse to_stacked_sparse() const;

  // CVXPY SOURCE: coo_backend.py:145-156
  static CooTensor empty(int64_t m, int64_t n, int64_t param_size);

  // CVXPY SOURCE: coo_backend.py:158-175
  // The entries are taken as given (no coalescing).
  static CooTensor from_stacked_sparse(const StackedSparse &matrix, int64_t param_size);

  // CVXPY SOURCE: coo_backend.py:177-228
  // new_tensor[i, :] = old_tensor[rows[i], :], in every parameter slice.
  CooTensor select_rows(const std::vector<int64_t> &rows) const;
  // CVXPY SOURCE: coo_backend.py:230-272
  CooTensor _select_rows_no_duplicates(const std::vector<int64_t> &rows, int64_t new_m) const;
  // CVXPY SOURCE: coo_backend.py:274-357
  CooTensor _select_rows_with_duplicates(const std::vector<int64_t> &rows,
                                         int64_t new_m) const;

  // CVXPY SOURCE: coo_backend.py:379-392; consumes the tensor.
  static CooTensor _transpose_helper(CooTensor tensor);

  // CVXPY SOURCE: coo_backend.py:359-377
  // Upstream returns a new tensor that shares the index arrays; these scale
  // the values in place, which is the same result without the copy.
  void scale(double factor);
  void negate();

  // CVXPY SOURCE: coo_backend.py:394-411 (__add__: concatenation of entries)
  // `other` is appended to this tensor and left empty.
  void add(CooTensor &other);
};

// CVXPY SOURCE: coo_backend.py:414-449
CooTensor _kron_eye_r(CooTensor tensor, int64_t reps);
// CVXPY SOURCE: coo_backend.py:452-487
CooTensor _kron_eye_l(CooTensor tensor, int64_t reps);
// CVXPY SOURCE: coo_backend.py:490-619
CooTensor _kron_nd_structure_mul(CooTensor tensor, int64_t batch_size, int64_t n);

// CVXPY SOURCE: coo_backend.py:622-757
// `const_data` is the raw constant flattened in Fortran order (upstream
// reshapes the array to (B, m, k) in Fortran order). Zeros are kept.
CooTensor _build_interleaved_mul(const std::vector<double> &const_data, const Shape &const_shape,
                                 const Shape &var_shape);
// CVXPY SOURCE: coo_backend.py:760-804
CooTensor _build_interleaved_param_mul(const CooTensor &column, const Shape &const_shape,
                                       const Shape &var_shape);
// CVXPY SOURCE: coo_backend.py:807-895
CooTensor _kron_nd_structure_rmul(CooTensor tensor, int64_t batch_size, int64_t m);
// CVXPY SOURCE: coo_backend.py:898-1036; `const_data` as in _build_interleaved_mul.
CooTensor _build_interleaved_rmul(const std::vector<double> &const_data,
                                  const Shape &const_shape, const Shape &var_shape);
// CVXPY SOURCE: coo_backend.py:1039-1083
CooTensor _build_interleaved_param_rmul(const CooTensor &column, const Shape &const_shape,
                                        const Shape &var_shape);

// CVXPY SOURCE: coo_backend.py:1086-1218
CooTensor coo_matmul(const CooTensor &lhs, const CooTensor &rhs);
// CVXPY SOURCE: coo_backend.py:1221-1379
CooTensor coo_mul_elem(const CooTensor &lhs, const CooTensor &rhs);
// CVXPY SOURCE: coo_backend.py:1382-1411
CooTensor coo_reshape(const CooTensor &tensor, int64_t new_m, int64_t new_n);
// CVXPY SOURCE: coo_backend.py:1414-1480
CooTensor reshape_parametric_constant(const CooTensor &tensor, int64_t new_m, int64_t new_n);

// {variable_id: {parameter_id: CooTensor}}   base.py:427-436
typedef std::map<int, CooTensor> CooParamDict;
typedef std::map<int, CooParamDict> CooDict;

// CVXPY SOURCE: base.py:326-503 (TensorView, DictTensorView),
//               coo_backend.py:1483-1571 (CooTensorView)
struct CooTensorView {
  bool has_tensor;  // false is Python's `tensor is None`
  std::set<int> variable_ids;
  CooDict tensor;
  bool is_parameter_free;
  const BackendContext *ctx;

  // CVXPY SOURCE: base.py:371-380
  static CooTensorView get_empty_view(const BackendContext &ctx);

  // CVXPY SOURCE: coo_backend.py:1548-1555
  CooTensorView create_new_tensor_view(const std::set<int> &variable_ids,
                                       CooDict &tensor, bool is_parameter_free) const;

  // CVXPY SOURCE: base.py:354-359 (__iadd__); `other` is consumed.
  void add_in_place(CooTensorView &other);

  // CVXPY SOURCE: base.py:453-466
  static void combine_potentially_none(bool &a_has, CooDict &a, bool b_has, CooDict &b);

  // CVXPY SOURCE: base.py:484-503; the result is left in `a`, `b` is consumed.
  static void add_dicts(CooDict &a, CooDict &b);

  // CVXPY SOURCE: coo_backend.py:1505-1525
  TensorRepresentation get_tensor_representation(int64_t row_offset, int64_t total_rows) const;

  // CVXPY SOURCE: coo_backend.py:1538-1546
  // func(compact, p) modifies `compact` in place; p is param_to_size[k].
  template <typename F> void apply_all(F func) {
    require_tensor("apply_all");
    for (CooDict::iterator v = tensor.begin(); v != tensor.end(); ++v) {
      for (CooParamDict::iterator k = v->second.begin(); k != v->second.end(); ++k) {
        func(k->second, ctx->get_param_to_size(k->first));
      }
    }
  }

  // CVXPY SOURCE: base.py:438-451. Every caller in the COO backend passes
  // is_param_free_function=True, which is apply_to_parameters on every
  // variable (coo_backend.py:1557-1561): the same loop as apply_all, and
  // is_parameter_free is unchanged. The other branch (448) is not ported.
  template <typename F> void accumulate_over_variables(F func) { apply_all(func); }

  // CVXPY SOURCE: coo_backend.py:1527-1536
  void select_rows(const std::vector<int64_t> &rows);

  void require_tensor(const char *where) const;
};

// What get_constant_data returns (base.py:591-633). Upstream returns one of
// three things and its callers test the type:
//   RAW       the fast path (620-622): the constant leaf itself, whose data
//             the caller converts by its own rule;
//   SINGLE    parameter free: the CooTensor of the Constant.ID slice;
//   BY_PARAM  parametric: {param_id: CooTensor}, which may also hold the
//             Constant.ID key.
struct ConstData {
  enum Kind { RAW, SINGLE, BY_PARAM } kind;
  bool is_param_free;
  const LinOp *raw;
  CooTensor single;
  CooParamDict by_param;

  ConstData() : kind(SINGLE), is_param_free(true), raw(nullptr) {}
};

// CVXPY SOURCE: base.py:990-1004
// Row order of the Kronecker product of two expressions held as columns.
std::vector<int64_t> _get_kron_row_indices(const Shape &lhs_shape, const Shape &rhs_shape);

// CVXPY SOURCE: base.py:514-1027 (PythonCanonBackend),
//               coo_backend.py:1574-2546 (CooCanonBackend)
class CooCanonBackend {
public:
  explicit CooCanonBackend(const BackendContext &ctx) : ctx_(ctx), depth_(0) {}

  // CVXPY SOURCE: base.py:525-542; the flattening (542) is the caller's.
  TensorRepresentation build_matrix(const std::vector<LinOp *> &lin_ops);

  // CVXPY SOURCE: base.py:544-589
  // `empty_view` is used only to create views (mapping note 5.7). The
  // recursion depth is counted in the backend, because the walk re-enters
  // through hstack and get_constant_data.
  CooTensorView process_constraint(const LinOp &lin_op, const CooTensorView &empty_view);

  // CVXPY SOURCE: base.py:591-633. `target_shape` is null for upstream's None.
  ConstData get_constant_data(const LinOp &lin_op, const Shape *target_shape);
  // CVXPY SOURCE: coo_backend.py:1961-1970; stops on a node that is not a
  // constant leaf. The data stays in the node.
  static void get_constant_data_from_const(const LinOp &lin_op);
  // CVXPY SOURCE: coo_backend.py:2368-2388
  static CooParamDict reshape_constant_data(CooParamDict constant_data,
                                            const Shape &lin_op_shape);

  // CVXPY SOURCE: coo_backend.py:1582-1587
  CooTensorView get_empty_view() const;
  // CVXPY SOURCE: coo_backend.py:1589-1605
  CooDict get_variable_tensor(const Shape &shape, int var_id) const;
  // CVXPY SOURCE: coo_backend.py:1607-1641; takes the node, whose data fields
  // are what upstream passes as `lin_op.data`.
  CooDict get_data_tensor(const LinOp &lin_op) const;
  // CVXPY SOURCE: coo_backend.py:1643-1664
  CooDict get_param_tensor(const Shape &shape, int parameter_id) const;
  // CVXPY SOURCE: coo_backend.py:1666-1668
  TensorRepresentation concatenate_tensors(std::vector<TensorRepresentation> &tensors) const;

  // CVXPY SOURCE: base.py:705-710
  CooTensorView sum_op(const LinOp &lin, CooTensorView view) const;
  // CVXPY SOURCE: base.py:746-755
  CooTensorView neg(const LinOp &lin, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:1852-1959
  CooTensorView mul(const LinOp &lin_op, CooTensorView view);
  // CVXPY SOURCE: coo_backend.py:1811-1838
  CooTensorView _mul_parametric_lhs(CooParamDict &lhs_data, const Shape &const_shape,
                                    const Shape &var_shape, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:1840-1850
  static CooTensorView _apply_parametric_matmul(const CooParamDict &expanded,
                                                CooTensorView view);

  // -- base.py operators (PythonCanonBackend) --
  // CVXPY SOURCE: base.py:789-804; CVXR passes explicit index vectors where
  // upstream passes slices (mapping note 5.9).
  CooTensorView index(const LinOp &lin, CooTensorView view) const;
  // CVXPY SOURCE: base.py:826-849; the stacks take no view (5.7).
  CooTensorView hstack(const LinOp &lin);
  // CVXPY SOURCE: base.py:851-871
  CooTensorView concatenate(const LinOp &lin);
  // CVXPY SOURCE: base.py:873-888
  CooTensorView vstack(const LinOp &lin);
  // CVXPY SOURCE: base.py:890-902
  CooTensorView transpose(const LinOp &lin, CooTensorView view) const;
  // CVXPY SOURCE: base.py:904-917
  CooTensorView upper_tri(const LinOp &lin, CooTensorView view) const;
  // CVXPY SOURCE: base.py:919-937
  CooTensorView diag_mat(const LinOp &lin, CooTensorView view) const;

  // -- coo_backend.py operators --
  // CVXPY SOURCE: coo_backend.py:1674-1717
  CooTensorView sum_entries(const LinOp &lin_op, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:1719-1730; also returns the output row count.
  static std::vector<int64_t> _get_sum_row_map(const Shape &shape, const std::vector<int> &axis,
                                               int64_t &new_m);
  // CVXPY SOURCE: coo_backend.py:1732-1746
  CooTensorView reshape(const LinOp &lin_op, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:1750-1780
  CooTensorView _mul_kronecker(ConstData &lhs_data, const Shape &const_shape,
                               const Shape &var_shape, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:1782-1809
  CooTensorView _mul_interleaved(const LinOp &lin_op, const Shape &var_shape,
                                 CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:1972-2005
  CooTensorView div(const LinOp &lin_op, CooTensorView view);
  // CVXPY SOURCE: coo_backend.py:2007-2037
  CooTensorView mul_elem(const LinOp &lin_op, CooTensorView view);
  // CVXPY SOURCE: coo_backend.py:2039-2056
  CooTensorView promote(const LinOp &lin_op, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:2058-2096
  CooTensorView broadcast_to(const LinOp &lin_op, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:2100-2127
  CooTensorView diag_vec(const LinOp &lin_op, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:2133-2167, in its three input kinds: the
  // raw data of a constant leaf (dense: zeros dropped, C order; sparse:
  // stored entries kept) and a CooTensor (coalesced; with a parameter id the
  // stacked rows are split into slices again).
  static CooTensor _to_coo_tensor(const LinOp &raw);
  CooTensor _to_coo_tensor(const CooTensor &matrix, bool has_param_id, int param_id) const;
  // CVXPY SOURCE: coo_backend.py:2171-2202
  CooTensorView _rmul_kronecker(ConstData &rhs_data, const Shape &const_shape,
                                const Shape &var_shape, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:2204-2227
  CooTensorView _rmul_interleaved(const LinOp &lin_op, const Shape &var_shape,
                                  CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:2229-2254
  CooTensorView _rmul_parametric_rhs(CooParamDict &rhs_data, const Shape &const_shape,
                                     const Shape &var_shape, CooTensorView view) const;
  // CVXPY SOURCE: coo_backend.py:2256-2366
  CooTensorView rmul(const LinOp &lin_op, CooTensorView view);
  // CVXPY SOURCE: coo_backend.py:2405-2459
  CooTensorView conv(const LinOp &lin_op, CooTensorView view);
  // CVXPY SOURCE: coo_backend.py:2461-2503
  CooTensorView _kron_impl(const LinOp &lin_op, CooTensorView view, bool const_on_left);
  // CVXPY SOURCE: coo_backend.py:2505-2511
  CooTensorView kron_r(const LinOp &lin_op, CooTensorView view);
  CooTensorView kron_l(const LinOp &lin_op, CooTensorView view);
  // CVXPY SOURCE: coo_backend.py:2513-2546
  CooTensorView trace(const LinOp &lin_op, CooTensorView view) const;

private:
  // CVXPY SOURCE: base.py:667-703 (get_func), as a switch on the node type.
  CooTensorView apply_func(const LinOp &lin_op, CooTensorView view);

  BackendContext ctx_;
  int depth_;
};

// Helpers shared by the two source files.
// The shape of args[0]; stops when the node has no argument.
Shape arg_shape_of(const LinOp &lin, const char *where);
// The data sub-tree of a node (upstream: lin_op.data, a LinOp).
const LinOp &data_node_of(const LinOp &lin, const char *where);
// The integer stored as the data of a node (upstream: lin_op.data, an int).
int64_t int_data_of(const LinOp &lin, const char *where);
// prod(shape), stopping on a negative dimension.
int64_t checked_size(const Shape &shape, const char *where);
// Strides of a Fortran-order layout: stride[d] = prod(shape[0..d-1]).
std::vector<int64_t> f_strides(const Shape &shape);
// Advance a multi-index in Fortran order (first axis fastest).
void next_f_index(std::vector<int64_t> &idx, const Shape &shape);
// CVXPY SOURCE: coo_backend.py:2390-2403 (get_stack_func)
struct StackFunc {
  int64_t total_rows, offset;
  void operator()(CooTensor &compact, int64_t) const {
    for (size_t e = 0; e < compact.row.size(); ++e) compact.row[e] += offset;
    compact.m = total_rows;
  }
};

// The id stored in a VARIABLE or PARAM node (upstream: lin_op.data, an int).
int get_id_data(const LinOp &lin);

}  // namespace cvxr_backends

#endif
