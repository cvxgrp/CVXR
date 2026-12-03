//    This file is part of CVXR
//
// CVXPY SOURCE: cvxpy/lin_ops/backends/base.py (v1.9.4)
//
// See canon_backend_base.h. Functions are in upstream's order.

#include <algorithm>
#include <cmath>
#include <utility>

#include "coo_backend.h"

namespace cvxr_backends {

Shape shape_of(const LinOp &lin) {
  return Shape(lin.size.begin(), lin.size.end());
}

int64_t shape_prod(const Shape &shape) {
  int64_t res = 1;
  for (size_t i = 0; i < shape.size(); ++i) res *= shape[i];
  return res;
}

// CVXPY SOURCE: base.py:71-97
void get_nd_matmul_dims(const Shape &const_shape, const Shape &var_shape,
                        int64_t &batch_size, int64_t &n, bool &const_has_batch) {
  batch_size = 1;
  if (var_shape.size() > 2) {
    for (size_t i = 0; i + 2 < var_shape.size(); ++i) batch_size *= var_shape[i];
  }
  n = var_shape.size() >= 2 ? var_shape.back() : 1;
  const_has_batch = const_shape.size() > 2;
}

// CVXPY SOURCE: base.py:100-131
void get_nd_rmul_dims(const Shape &var_shape, const Shape &const_shape, int64_t &batch_size,
                      int64_t &m, int64_t &n, bool &const_has_batch) {
  batch_size = 1;
  if (var_shape.size() > 2) {
    for (size_t i = 0; i + 2 < var_shape.size(); ++i) batch_size *= var_shape[i];
  }
  // 1D variable is a row vector (1, k), so m=1
  m = var_shape.size() >= 2 ? var_shape[var_shape.size() - 2] : 1;
  // 1D constant is a column vector (k, 1), so n=1
  n = const_shape.size() >= 2 ? const_shape.back() : 1;
  const_has_batch = const_shape.size() > 2;
}

// CVXPY SOURCE: base.py:134-153
bool is_batch_varying(const Shape &const_shape) {
  if (const_shape.size() <= 2) return false;
  int64_t batch = 1;
  for (size_t i = 0; i + 2 < const_shape.size(); ++i) batch *= const_shape[i];
  return batch > 1;
}

// CVXPY SOURCE: base.py:156-179
void _deduplicate_parametric_entries(std::vector<double> &data, std::vector<int64_t> &param_idx,
                                     std::vector<int64_t> &positions, int64_t num_positions) {
  const size_t nnz = data.size();
  if (param_idx.size() != nnz || positions.size() != nnz) {
    Rcpp::stop("_deduplicate_parametric_entries: arrays of different lengths");
  }
  std::vector<int64_t> keys(nnz);
  for (size_t e = 0; e < nnz; ++e) keys[e] = param_idx[e] * num_positions + positions[e];

  // np.unique(keys, return_index=True): sorted keys, each with the index of
  // its first occurrence. A stable sort puts the first occurrence first.
  std::vector<size_t> perm(nnz);
  for (size_t e = 0; e < nnz; ++e) perm[e] = e;
  std::stable_sort(perm.begin(), perm.end(),
                   [&keys](size_t a, size_t b) { return keys[a] < keys[b]; });

  std::vector<size_t> first_occurrence;
  for (size_t s = 0; s < nnz; ++s) {
    const size_t e = perm[s];
    if (s == 0 || keys[e] != keys[perm[s - 1]]) {
      first_occurrence.push_back(e);
    } else {
      // np.array_equal(data, data[first_occurrence[inverse]], equal_nan=True)
      const double a = data[e], b = data[first_occurrence.back()];
      if (!(a == b || (std::isnan(a) && std::isnan(b)))) {
        Rcpp::stop("Cannot deduplicate parametric entries with different coefficients.");
      }
    }
  }

  std::vector<double> new_data(first_occurrence.size());
  std::vector<int64_t> new_param(first_occurrence.size()), new_pos(first_occurrence.size());
  for (size_t s = 0; s < first_occurrence.size(); ++s) {
    new_data[s] = data[first_occurrence[s]];
    new_param[s] = param_idx[first_occurrence[s]];
    new_pos[s] = positions[first_occurrence[s]];
  }
  data.swap(new_data);
  param_idx.swap(new_param);
  positions.swap(new_pos);
}

// CVXPY SOURCE: base.py:201-215
TensorRepresentation TensorRepresentation::combine(std::vector<TensorRepresentation> &tensors) {
  if (tensors.empty()) {
    Rcpp::stop("Cannot combine empty list of tensors");
  }
  if (tensors.size() == 1) {
    return std::move(tensors[0]);
  }
  size_t total = 0;
  for (size_t i = 0; i < tensors.size(); ++i) {
    if (tensors[i].rows != tensors[0].rows || tensors[i].cols != tensors[0].cols) {
      Rcpp::stop("TensorRepresentation.combine: all tensors must have the same shape");
    }
    total += tensors[i].data.size();
  }
  TensorRepresentation res;
  res.rows = tensors[0].rows;
  res.cols = tensors[0].cols;
  res.data.reserve(total);
  res.row.reserve(total);
  res.col.reserve(total);
  res.parameter_offset.reserve(total);
  for (size_t i = 0; i < tensors.size(); ++i) {
    TensorRepresentation &t = tensors[i];
    res.data.insert(res.data.end(), t.data.begin(), t.data.end());
    res.row.insert(res.row.end(), t.row.begin(), t.row.end());
    res.col.insert(res.col.end(), t.col.begin(), t.col.end());
    res.parameter_offset.insert(res.parameter_offset.end(), t.parameter_offset.begin(),
                                t.parameter_offset.end());
    std::vector<double>().swap(t.data);  // release as we go
    std::vector<int64_t>().swap(t.row);
    std::vector<int64_t>().swap(t.col);
    std::vector<int64_t>().swap(t.parameter_offset);
  }
  return res;
}

// CVXPY SOURCE: base.py:283-302. Upstream reads these dicts with [] and gets a
// KeyError for a missing id.
static int64_t checked_lookup(const std::map<int, int64_t> &map, int key, const char *what) {
  std::map<int, int64_t>::const_iterator it = map.find(key);
  if (it == map.end()) {
    Rcpp::stop("COO backend: id %d is not in %s", key, what);
  }
  return it->second;
}

int64_t BackendContext::get_id_to_col(int variable_id) const {
  return checked_lookup(id_to_col, variable_id, "id_to_col");
}

int64_t BackendContext::get_param_to_size(int parameter_id) const {
  return checked_lookup(param_to_size, parameter_id, "param_to_size");
}

int64_t BackendContext::get_param_to_col(int parameter_id) const {
  return checked_lookup(param_to_col, parameter_id, "param_to_col");
}

void CooTensorView::require_tensor(const char *where) const {
  if (!has_tensor) {
    Rcpp::stop("COO backend: %s called on a view without a tensor", where);
  }
}

// CVXPY SOURCE: base.py:354-359
void CooTensorView::add_in_place(CooTensorView &other) {
  variable_ids.insert(other.variable_ids.begin(), other.variable_ids.end());
  combine_potentially_none(has_tensor, tensor, other.has_tensor, other.tensor);
  is_parameter_free = is_parameter_free && other.is_parameter_free;
}

// CVXPY SOURCE: base.py:371-380
CooTensorView CooTensorView::get_empty_view(const BackendContext &ctx) {
  CooTensorView view;
  view.has_tensor = false;
  view.is_parameter_free = true;
  view.ctx = &ctx;
  return view;
}

// CVXPY SOURCE: base.py:453-466
void CooTensorView::combine_potentially_none(bool &a_has, CooDict &a, bool b_has, CooDict &b) {
  if (!a_has && !b_has) {
    return;
  } else if (a_has && !b_has) {
    return;
  } else if (!a_has && b_has) {
    a.swap(b);
    a_has = true;
  } else {
    add_dicts(a, b);
  }
}

// CVXPY SOURCE: base.py:484-503. Upstream recurses on the value type; the
// dict has exactly two levels, so this is two fixed loops.
void CooTensorView::add_dicts(CooDict &a, CooDict &b) {
  for (CooDict::iterator bv = b.begin(); bv != b.end(); ++bv) {
    CooDict::iterator av = a.find(bv->first);
    if (av == a.end()) {
      a[bv->first].swap(bv->second);
      continue;
    }
    for (CooParamDict::iterator bp = bv->second.begin(); bp != bv->second.end(); ++bp) {
      CooParamDict::iterator ap = av->second.find(bp->first);
      if (ap == av->second.end()) {
        av->second[bp->first] = std::move(bp->second);
      } else {
        ap->second.add(bp->second);  // add_tensors, coo_backend.py:1563-1566
      }
    }
  }
  b.clear();
}

// CVXPY SOURCE: base.py:525-542
TensorRepresentation CooCanonBackend::build_matrix(const std::vector<LinOp *> &lin_ops) {
  ctx_.id_to_col[CONSTANT_ID] = ctx_.var_length;

  std::vector<TensorRepresentation> constraint_res;
  constraint_res.reserve(lin_ops.size());
  int64_t total_rows = 0;
  for (size_t i = 0; i < lin_ops.size(); ++i) {
    if (lin_ops[i] == nullptr) Rcpp::stop("COO backend: null LinOp in build_matrix");
    total_rows += shape_prod(shape_of(*lin_ops[i]));
  }
  int64_t row_offset = 0;
  for (size_t i = 0; i < lin_ops.size(); ++i) {
    const LinOp &lin_op = *lin_ops[i];
    int64_t lin_op_rows = shape_prod(shape_of(lin_op));
    CooTensorView empty_view = get_empty_view();
    CooTensorView lin_op_tensor = process_constraint(lin_op, empty_view);
    constraint_res.push_back(lin_op_tensor.get_tensor_representation(row_offset, total_rows));
    row_offset += lin_op_rows;
  }
  TensorRepresentation tensor_res = concatenate_tensors(constraint_res);

  ctx_.id_to_col.erase(CONSTANT_ID);
  return tensor_res;
}

// Upstream recurses without a guard and relies on Python's recursion limit;
// the limit here is the one cvxcore uses (LinOpOperations.cpp:144-151).
static const int PROCESS_CONSTRAINT_MAX_DEPTH = 5000;

struct DepthGuard {
  int &depth;
  explicit DepthGuard(int &d) : depth(d) { ++depth; }
  ~DepthGuard() { --depth; }
};

// CVXPY SOURCE: base.py:544-589
CooTensorView CooCanonBackend::process_constraint(const LinOp &lin_op,
                                                  const CooTensorView &empty_view) {
  DepthGuard guard(depth_);
  if (depth_ > PROCESS_CONSTRAINT_MAX_DEPTH) {
    Rcpp::stop("process_constraint: recursion depth %d exceeds limit %d; "
               "the expression tree is too deep",
               depth_, PROCESS_CONSTRAINT_MAX_DEPTH);
  }

  // Leaf nodes
  if (lin_op.type == VARIABLE) {
    int var_id = get_id_data(lin_op);
    CooDict variable_tensor = get_variable_tensor(shape_of(lin_op), var_id);
    std::set<int> ids;
    ids.insert(var_id);
    return empty_view.create_new_tensor_view(ids, variable_tensor, true);
  } else if (lin_op.type == SCALAR_CONST || lin_op.type == DENSE_CONST ||
             lin_op.type == SPARSE_CONST) {
    CooDict data_tensor = get_data_tensor(lin_op);
    std::set<int> ids;
    ids.insert(CONSTANT_ID);
    return empty_view.create_new_tensor_view(ids, data_tensor, true);
  } else if (lin_op.type == PARAM) {
    CooDict param_tensor = get_param_tensor(shape_of(lin_op), get_id_data(lin_op));
    std::set<int> ids;
    ids.insert(CONSTANT_ID);
    return empty_view.create_new_tensor_view(ids, param_tensor, false);
  }

  // Internal nodes
  // base.py:577-578: func(lin_op, empty_view)
  if (lin_op.type == CONCATENATE) return concatenate(lin_op);
  if (lin_op.type == VSTACK) return vstack(lin_op);
  if (lin_op.type == HSTACK) return hstack(lin_op);

  CooTensorView res = empty_view;
  bool have_res = false;
  for (size_t i = 0; i < lin_op.args.size(); ++i) {
    if (lin_op.args[i] == nullptr) Rcpp::stop("COO backend: null argument in a LinOp tree");
    CooTensorView arg_coeff = process_constraint(*lin_op.args[i], empty_view);
    CooTensorView arg_res = apply_func(lin_op, std::move(arg_coeff));
    if (!have_res) {
      res = std::move(arg_res);
      have_res = true;
    } else {
      res.add_in_place(arg_res);
    }
  }
  if (!have_res) {
    Rcpp::stop("process_constraint: internal LinOp node has no arguments");  // base.py:588
  }
  return res;
}

// CVXPY SOURCE: base.py:591-633
ConstData CooCanonBackend::get_constant_data(const LinOp &lin_op, const Shape *target_shape) {
  ConstData res;
  // Fast path for constant data to prevent reshape into column vector.
  const bool is_const =
      lin_op.type == SCALAR_CONST || lin_op.type == DENSE_CONST || lin_op.type == SPARSE_CONST;
  if (target_shape != nullptr && is_const && shape_of(lin_op) == *target_shape) {
    get_constant_data_from_const(lin_op);
    res.kind = ConstData::RAW;
    res.raw = &lin_op;
    res.is_param_free = true;
    return res;
  }

  CooTensorView constant_view = process_constraint(lin_op, get_empty_view());
  if (!(constant_view.variable_ids.size() == 1 &&
        *constant_view.variable_ids.begin() == CONSTANT_ID)) {
    // upstream: assert constant_view.variable_ids == {Constant.ID.value}
    Rcpp::stop("get_constant_data: the data of a LinOp must not contain variables");
  }
  constant_view.require_tensor("get_constant_data");
  CooDict::iterator it = constant_view.tensor.find(CONSTANT_ID);
  if (it == constant_view.tensor.end()) {
    Rcpp::stop("get_constant_data: the data of a LinOp has no constant entry");
  }
  CooParamDict constant_data;
  constant_data.swap(it->second);
  if (target_shape != nullptr) {
    // Reshape from column format to the requested shape.
    constant_data = reshape_constant_data(std::move(constant_data), *target_shape);
  }

  res.is_param_free = constant_view.is_parameter_free;
  if (constant_view.is_parameter_free) {
    CooParamDict::iterator c = constant_data.find(CONSTANT_ID);
    if (c == constant_data.end()) {
      Rcpp::stop("get_constant_data: parameter-free data has no constant slice");
    }
    res.kind = ConstData::SINGLE;
    res.single = std::move(c->second);
  } else {
    res.kind = ConstData::BY_PARAM;
    res.by_param.swap(constant_data);
  }
  return res;
}

// CVXPY SOURCE: base.py:667-703
CooTensorView CooCanonBackend::apply_func(const LinOp &lin_op, CooTensorView view) {
  switch (lin_op.type) {
  case SUM:
    return sum_op(lin_op, std::move(view));
  case MUL_EXPR:
    return mul(lin_op, std::move(view));
  case PROMOTE:
    return promote(lin_op, std::move(view));
  case BROADCAST_TO:
    return broadcast_to(lin_op, std::move(view));
  case NEG:
    return neg(lin_op, std::move(view));
  case MUL_ELEM:
    return mul_elem(lin_op, std::move(view));
  case SUM_ENTRIES:
    return sum_entries(lin_op, std::move(view));
  case DIV:
    return div(lin_op, std::move(view));
  case RESHAPE:
    return reshape(lin_op, std::move(view));
  case INDEX:
    return index(lin_op, std::move(view));
  case DIAG_VEC:
    return diag_vec(lin_op, std::move(view));
  case TRANSPOSE:
    return transpose(lin_op, std::move(view));
  case UPPER_TRI:
    return upper_tri(lin_op, std::move(view));
  case DIAG_MAT:
    return diag_mat(lin_op, std::move(view));
  case RMUL_EXPR:
    return rmul(lin_op, std::move(view));
  case TRACE:
    return trace(lin_op, std::move(view));
  case CONV:
    return conv(lin_op, std::move(view));
  case KRON_L:
    return kron_l(lin_op, std::move(view));
  case KRON:
    return kron_r(lin_op, std::move(view));
  default:
    // upstream: KeyError from the mapping (base.py:703); hstack, vstack and
    // concatenate are dispatched in process_constraint.
    Rcpp::stop("COO backend: unknown LinOp type %d", (int) lin_op.type);
  }
}

// CVXPY SOURCE: base.py:705-710
// Sum (along axis 1) is implicit in Ax+b, so it is a NOOP.
CooTensorView CooCanonBackend::sum_op(const LinOp &, CooTensorView view) const {
  return view;
}

// CVXPY SOURCE: base.py:746-755
// Given (A, b) in view, return (-A, -b).
struct NegFunc {
  void operator()(CooTensor &x, int64_t) const { x.negate(); }
};

CooTensorView CooCanonBackend::neg(const LinOp &, CooTensorView view) const {
  view.apply_all(NegFunc());
  return view;
}

// -- helpers ----------------------------------------------------------------

Shape arg_shape_of(const LinOp &lin, const char *where) {
  if (lin.args.empty() || lin.args[0] == nullptr) {
    Rcpp::stop("%s: the LinOp has no argument", where);
  }
  return shape_of(*lin.args[0]);
}

const LinOp &data_node_of(const LinOp &lin, const char *where) {
  if (lin.linOp_data == nullptr) {
    Rcpp::stop("%s: the LinOp has no data sub-tree", where);
  }
  return *lin.linOp_data;
}

int64_t int_data_of(const LinOp &lin, const char *where) {
  if (lin.dense_data.size() < 1) {
    Rcpp::stop("%s: the LinOp carries no integer data", where);
  }
  const double v = lin.dense_data(0, 0);
  if (!(v == std::floor(v)) || std::fabs(v) > 9e15) {
    Rcpp::stop("%s: the LinOp data is not an integer", where);
  }
  return (int64_t) v;
}

int64_t checked_size(const Shape &shape, const char *where) {
  for (size_t d = 0; d < shape.size(); ++d) {
    if (shape[d] < 0) Rcpp::stop("%s: negative dimension in a shape", where);
  }
  return shape_prod(shape);
}

std::vector<int64_t> f_strides(const Shape &shape) {
  std::vector<int64_t> strides(shape.size());
  int64_t s = 1;
  for (size_t d = 0; d < shape.size(); ++d) {
    strides[d] = s;
    s *= shape[d];
  }
  return strides;
}

void next_f_index(std::vector<int64_t> &idx, const Shape &shape) {
  for (size_t d = 0; d < shape.size(); ++d) {
    if (++idx[d] < shape[d]) return;
    idx[d] = 0;
  }
}

// operator.index of numpy's normalize_axis_index: an axis in [-ndim, ndim).
static int64_t normalize_axis(int64_t axis, size_t ndim, const char *where) {
  const int64_t nd = (int64_t) ndim;
  if (axis < -nd || axis >= nd) {
    Rcpp::stop("%s: axis %d is out of bounds for array of dimension %d", where, (int) axis,
               (int) nd);
  }
  return axis < 0 ? axis + nd : axis;
}

// -- operators of PythonCanonBackend -----------------------------------------

// CVXPY SOURCE: base.py:789-804
// Given (A, b) in view, select the rows corresponding to the elements of the
// expression being indexed. Upstream expands slices with np.arange; CVXR's
// LinOp already holds one explicit 0-based index vector per entry of the
// data list (mapping note 5.9).
CooTensorView CooCanonBackend::index(const LinOp &lin, CooTensorView view) const {
  const std::vector<std::vector<int> > &indices = lin.slice;
  if (indices.empty()) {
    Rcpp::stop("index: the LinOp carries no index vectors");  // assert len(indices) > 0
  }
  const Shape arg_shape = arg_shape_of(lin, "index");
  std::vector<int64_t> cum_prod(arg_shape.size());  // np.cumprod([shape])
  int64_t running = 1;
  for (size_t d = 0; d < arg_shape.size(); ++d) {
    running *= arg_shape[d];
    cum_prod[d] = running;
  }
  std::vector<int64_t> rows(indices[0].begin(), indices[0].end());
  for (size_t i = 1; i < indices.size(); ++i) {
    if (i - 1 >= cum_prod.size()) {
      Rcpp::stop("index: %d index vectors for an argument of %d dimensions",
                 (int) indices.size(), (int) arg_shape.size());
    }
    const int64_t product_size = cum_prod[i - 1];
    // add new indices to rows and apply offset to all previous indices:
    // np.add.outer(rows, indices[i] * product_size).flatten(order="F")
    std::vector<int64_t> offset;
    offset.reserve(rows.size() * indices[i].size());
    for (size_t b = 0; b < indices[i].size(); ++b) {
      const int64_t shift = (int64_t) indices[i][b] * product_size;
      for (size_t a = 0; a < rows.size(); ++a) offset.push_back(rows[a] + shift);
    }
    rows.swap(offset);
  }
  view.select_rows(rows);
  return view;
}

// CVXPY SOURCE: base.py:826-849
// Given views (A0,b0), (A1,b1),..., (An,bn), stack all tensors along axis 0.
CooTensorView CooCanonBackend::hstack(const LinOp &lin) {
  int64_t offset = 0;
  int64_t total_rows = 0;
  for (size_t i = 0; i < lin.args.size(); ++i) {
    if (lin.args[i] == nullptr) Rcpp::stop("COO backend: null argument in a LinOp tree");
    total_rows += checked_size(shape_of(*lin.args[i]), "hstack");
  }
  const CooTensorView empty_view = get_empty_view();
  CooTensorView res = empty_view;
  bool have_res = false;
  for (size_t i = 0; i < lin.args.size(); ++i) {
    const LinOp &arg = *lin.args[i];
    CooTensorView arg_view = process_constraint(arg, empty_view);
    StackFunc func = {total_rows, offset};
    arg_view.apply_all(func);
    offset += shape_prod(shape_of(arg));
    if (!have_res) {
      res = std::move(arg_view);
      have_res = true;
    } else {
      res.add_in_place(arg_view);
    }
  }
  if (!have_res) Rcpp::stop("hstack: the LinOp has no arguments");  // assert res is not None
  return res;
}

// np.concatenate(indices, axis).flatten(order="F") for
//   indices[i] = np.arange(prod(shape_i)).reshape(shape_i, order="F") + offset_i
// with numpy's checks on the shapes.
static std::vector<int64_t> concatenate_order(const std::vector<Shape> &shapes, int64_t axis,
                                              const char *where) {
  if (shapes.empty()) Rcpp::stop("%s: need at least one array to concatenate", where);
  const size_t nd = shapes[0].size();
  if (nd == 0) Rcpp::stop("%s: zero-dimensional arrays cannot be concatenated", where);
  const size_t ax = (size_t) normalize_axis(axis, nd, where);
  Shape out_shape = shapes[0];
  std::vector<int64_t> starts(shapes.size() + 1, 0);  // along the axis
  std::vector<int64_t> offsets(shapes.size(), 0);     // of each argument's rows
  int64_t offset = 0;
  for (size_t i = 0; i < shapes.size(); ++i) {
    if (shapes[i].size() != nd) {
      Rcpp::stop("%s: all the input arrays must have same number of dimensions", where);
    }
    for (size_t d = 0; d < nd; ++d) {
      if (d != ax && shapes[i][d] != shapes[0][d]) {
        Rcpp::stop("%s: all the input array dimensions except for the concatenation axis "
                   "must match exactly", where);
      }
    }
    starts[i + 1] = starts[i] + shapes[i][ax];
    offsets[i] = offset;
    offset += checked_size(shapes[i], where);
  }
  out_shape[ax] = starts.back();

  std::vector<std::vector<int64_t> > strides(shapes.size());
  for (size_t i = 0; i < shapes.size(); ++i) strides[i] = f_strides(shapes[i]);

  const int64_t total = checked_size(out_shape, where);
  std::vector<int64_t> order((size_t) total);
  std::vector<int64_t> idx(nd, 0);
  for (int64_t t = 0; t < total; ++t) {
    // the argument that holds position idx[ax] along the axis
    const size_t j = (size_t) (std::upper_bound(starts.begin(), starts.end(), idx[ax]) -
                               starts.begin()) - 1;
    int64_t row = offsets[j];
    for (size_t d = 0; d < nd; ++d) {
      row += (d == ax ? idx[d] - starts[j] : idx[d]) * strides[j][d];
    }
    order[(size_t) t] = row;
    next_f_index(idx, out_shape);
  }
  return order;
}

// CVXPY SOURCE: base.py:851-871
// Concatenate along an axis, following NumPy. The rows of each argument are
// in 'F' order. Without an axis (upstream's None) NumPy flattens each
// argument in 'C' order first, so the order is, argument by argument, the
// 'F' row of each element taken in 'C' order (CVXPY 1.9.4, #3582).
CooTensorView CooCanonBackend::concatenate(const LinOp &lin) {
  CooTensorView res = hstack(lin);
  if (!lin.has_axis) {
    std::vector<int64_t> order;
    int64_t offset = 0;
    for (size_t i = 0; i < lin.args.size(); ++i) {
      const Shape shape = shape_of(*lin.args[i]);
      const int64_t size = checked_size(shape, "concatenate");
      const std::vector<int64_t> strides = f_strides(shape);
      const size_t nd = shape.size();
      std::vector<int64_t> idx(nd, 0);
      for (int64_t t = 0; t < size; ++t) {
        int64_t row = offset;
        for (size_t d = 0; d < nd; ++d) row += idx[d] * strides[d];
        order.push_back(row);
        // the next index in 'C' order: the last axis varies fastest
        for (size_t d = nd; d-- > 0;) {
          if (++idx[d] < shape[d]) break;
          idx[d] = 0;
        }
      }
      offset += size;
    }
    res.select_rows(order);
    return res;
  }
  if (lin.axis.size() != 1) {
    Rcpp::stop("concatenate: the axis must be a single integer");
  }
  std::vector<Shape> shapes;
  for (size_t i = 0; i < lin.args.size(); ++i) shapes.push_back(shape_of(*lin.args[i]));
  res.select_rows(concatenate_order(shapes, lin.axis[0], "concatenate"));
  return res;
}

// CVXPY SOURCE: base.py:873-888
// Stack via hstack, then permute the rows to be consistent with stacking the
// arguments vertically. np.vstack is np.concatenate along axis 0 after
// np.atleast_2d: a 1-D argument of length n is a row (1, n), a 0-D one (1, 1).
CooTensorView CooCanonBackend::vstack(const LinOp &lin) {
  CooTensorView res = hstack(lin);
  std::vector<Shape> shapes;
  for (size_t i = 0; i < lin.args.size(); ++i) {
    Shape shape = shape_of(*lin.args[i]);
    if (shape.empty()) {
      shape.assign(2, 1);
    } else if (shape.size() == 1) {
      shape.insert(shape.begin(), 1);
    }
    shapes.push_back(shape);
  }
  res.select_rows(concatenate_order(shapes, 0, "vstack"));
  return res;
}

// CVXPY SOURCE: base.py:890-902
// Given (A, b) in view, permute the rows such that they correspond to the
// transposed expression with arbitrary axis permutation. An unset axis field
// is upstream's `axes = None` (reverse the axes); CVXR's own transpose LinOp
// carries no data and takes that path.
CooTensorView CooCanonBackend::transpose(const LinOp &lin, CooTensorView view) const {
  const Shape original_shape = arg_shape_of(lin, "transpose");
  const size_t nd = original_shape.size();
  std::vector<size_t> axes(nd);
  if (!lin.has_axis) {
    for (size_t i = 0; i < nd; ++i) axes[i] = nd - 1 - i;
  } else {
    if (lin.axis.size() != nd) Rcpp::stop("transpose: axes don't match array");
    std::vector<char> seen(nd, 0);
    for (size_t i = 0; i < nd; ++i) {
      axes[i] = (size_t) normalize_axis(lin.axis[i], nd, "transpose");
      if (seen[axes[i]]) Rcpp::stop("transpose: repeated axis in transpose");
      seen[axes[i]] = 1;
    }
  }
  Shape out_shape(nd);
  for (size_t i = 0; i < nd; ++i) out_shape[i] = original_shape[axes[i]];
  const std::vector<int64_t> strides = f_strides(original_shape);

  const int64_t total = checked_size(original_shape, "transpose");
  std::vector<int64_t> rows((size_t) total);
  std::vector<int64_t> idx(nd, 0);
  for (int64_t t = 0; t < total; ++t) {
    int64_t row = 0;
    for (size_t i = 0; i < nd; ++i) row += idx[i] * strides[axes[i]];
    rows[(size_t) t] = row;
    next_f_index(idx, out_shape);
  }
  view.select_rows(rows);
  return view;
}

// CVXPY SOURCE: base.py:904-917
// Given (A, b) in view, select the rows corresponding to the elements above
// the diagonal in the original expression (the diagonal is not included).
CooTensorView CooCanonBackend::upper_tri(const LinOp &lin, CooTensorView view) const {
  const Shape arg_shape = arg_shape_of(lin, "upper_tri");
  const size_t nd = arg_shape.size();
  if (nd < 2) Rcpp::stop("upper_tri: the argument needs at least two dimensions");
  checked_size(arg_shape, "upper_tri");
  const int64_t n = arg_shape[nd - 1];
  const int64_t nrow = arg_shape[nd - 2];
  int64_t batch = 1;
  for (size_t d = 0; d + 2 < nd; ++d) batch *= arg_shape[d];
  // rows, cols = np.triu_indices(n, k=1), in row-major order;
  // indices[..., rows, cols].ravel(order="F"): the batch index varies fastest
  std::vector<int64_t> triu_indices;
  for (int64_t r = 0; r < n; ++r) {
    for (int64_t c = r + 1; c < n; ++c) {
      if (r >= nrow) {
        Rcpp::stop("upper_tri: index %d is out of bounds for axis with size %d", (int) r,
                   (int) nrow);
      }
      for (int64_t b = 0; b < batch; ++b) triu_indices.push_back(b + batch * (r + nrow * c));
    }
  }
  view.select_rows(triu_indices);
  return view;
}

// CVXPY SOURCE: base.py:919-937
// Diagonal matrix to vector: select the rows of the elements on the k-th
// diagonal of the original expression.
CooTensorView CooCanonBackend::diag_mat(const LinOp &lin, CooTensorView view) const {
  if (lin.size.empty()) Rcpp::stop("diag_mat: the LinOp shape is 0-D");  // lin.shape[0]
  const int64_t rows = lin.size[0];
  const int64_t k = int_data_of(lin, "diag_mat");
  const int64_t original_rows = rows + (k < 0 ? -k : k);
  std::vector<int64_t> diag_indices;
  for (int64_t i = 0; i < rows; ++i) {
    if (k == 0) {
      diag_indices.push_back(i * (rows + 1));
    } else if (k > 0) {
      diag_indices.push_back(i * (original_rows + 1) + original_rows * k);
    } else {
      diag_indices.push_back(i * (original_rows + 1) - k);
    }
  }
  view.select_rows(diag_indices);
  return view;
}

// CVXPY SOURCE: base.py:990-1004
// np.kron of N-D arrays pads the shorter shape with leading ones; along each
// dimension the output index is l * rhs_dim + r.
std::vector<int64_t> _get_kron_row_indices(const Shape &lhs_shape, const Shape &rhs_shape) {
  const size_t nd = std::max(lhs_shape.size(), rhs_shape.size());
  Shape lhs(nd, 1), rhs(nd, 1);
  std::copy(lhs_shape.begin(), lhs_shape.end(), lhs.begin() + (nd - lhs_shape.size()));
  std::copy(rhs_shape.begin(), rhs_shape.end(), rhs.begin() + (nd - rhs_shape.size()));
  const int64_t rhs_size = checked_size(rhs, "_get_kron_row_indices");
  checked_size(lhs, "_get_kron_row_indices");
  Shape out_shape(nd);
  for (size_t d = 0; d < nd; ++d) out_shape[d] = lhs[d] * rhs[d];
  const std::vector<int64_t> lhs_strides = f_strides(lhs), rhs_strides = f_strides(rhs);

  const int64_t total = shape_prod(out_shape);
  std::vector<int64_t> row_indices((size_t) total);
  std::vector<int64_t> idx(nd, 0);
  for (int64_t t = 0; t < total; ++t) {
    int64_t lhs_arange = 0, rhs_arange = 0;
    for (size_t d = 0; d < nd; ++d) {
      lhs_arange += (idx[d] / rhs[d]) * lhs_strides[d];
      rhs_arange += (idx[d] % rhs[d]) * rhs_strides[d];
    }
    // np.kron(lhs_ones, rhs_arange) + np.kron(lhs_arange, rhs_ones * prod(rhs_shape))
    row_indices[(size_t) t] = rhs_arange + lhs_arange * rhs_size;
    next_f_index(idx, out_shape);
  }
  return row_indices;
}

}  // namespace cvxr_backends
