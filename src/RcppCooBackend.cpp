//    This file is part of CVXR
//
// Rcpp entry point of the COO canonicalization backend (ADR D_PERF.11).

#ifdef _R_INTERFACE_
#include <climits>
#include <cmath>

#include "CVXR.h"
#include "coo_backend.h"
#include "reduce_rows.h"

// A named integer vector with integer names, as std::map<int, int64_t>.
static std::map<int, int64_t> coo_parse_named_intvec(Rcpp::IntegerVector v, const char *what) {
  std::map<int, int64_t> result;
  if (v.size() > 0) {
    if (!v.hasAttribute("names")) {
      Rcpp::stop("coo_build_matrix: %s must be a named integer vector", what);
    }
    Rcpp::StringVector s = v.names();
    for (R_xlen_t i = 0; i < s.size(); i++) {
      int id;
      try {
        id = std::stoi(Rcpp::as<std::string>(s[i]));
      } catch (const std::exception &) {
        Rcpp::stop("coo_build_matrix: %s has a name that is not an integer id", what);
      }
      result[id] = v[i];
    }
  }
  return result;
}

// Build the problem tensor with the COO backend.
//
// CVXPY SOURCE: lin_ops/backends/base.py:525-542 (build_matrix) and 246-272
// (flatten_tensor). The result is the flattened tensor as a COO triple with
// 0-based indices; the caller assembles the sparse matrix of shape
// (total_rows * (var_length + 1), param_size_plus_one), which sums duplicate
// entries as sp.csc_array does.
//
// @param xp the LinOpVector Object XPtr
// @param id_to_col named int vector: variable id -> column offset
// @param param_to_size named int vector: parameter id -> number of elements
//   (must include the constant id -1 with size 1)
// @param param_to_col named int vector: parameter id -> tensor column offset
//   (must include the constant id -1)
// @param param_size_plus_one number of tensor columns
// @param var_length total number of variable columns
// @param order "F" for column-major (I = col * rows + row) or "C" for
//   row-major (I = col + row * cols)
// @return list(V = numeric, I = integer, J = integer), 0-based I and J
// [[Rcpp::export(.coo_build_matrix)]]
Rcpp::List coo_build_matrix(SEXP xp, Rcpp::IntegerVector id_to_col,
                            Rcpp::IntegerVector param_to_size,
                            Rcpp::IntegerVector param_to_col,
                            int param_size_plus_one, int var_length,
                            std::string order) {
  Rcpp::XPtr<LinOpVector> ptrX(xp);
  const bool f_order = (order == "F");
  if (!f_order && order != "C") {
    Rcpp::stop("order must be 'F' or 'C', got '%s'", order.c_str());
  }

  cvxr_backends::BackendContext ctx;
  ctx.id_to_col = coo_parse_named_intvec(id_to_col, "id_to_col");
  ctx.param_to_size = coo_parse_named_intvec(param_to_size, "param_to_size");
  ctx.param_to_col = coo_parse_named_intvec(param_to_col, "param_to_col");
  ctx.param_size_plus_one = param_size_plus_one;
  ctx.var_length = var_length;

  cvxr_backends::CooCanonBackend backend(ctx);
  cvxr_backends::TensorRepresentation tensor = backend.build_matrix(ptrX->linvec);

  // The flattened row index is handed to R as an integer; the same limit
  // holds on the cvxcore path (RcppProblemData.cpp, .ProblemData__get_tensor).
  const R_xlen_t total = (R_xlen_t) tensor.data.size();
  Rcpp::NumericVector V(total);
  Rcpp::IntegerVector I(total);
  Rcpp::IntegerVector J(total);
  const int64_t limit = (int64_t) INT_MAX;
  for (R_xlen_t e = 0; e < total; ++e) {
    const int64_t row = f_order ? tensor.col[e] * tensor.rows + tensor.row[e]
                                : tensor.col[e] + tensor.row[e] * tensor.cols;
    const int64_t col = tensor.parameter_offset[e];
    if (row < 0 || row > limit) {
      Rcpp::stop("coo_build_matrix: flattened tensor row exceeds the integer limit");
    }
    if (col < 0 || col >= (int64_t) param_size_plus_one) {
      Rcpp::stop("coo_build_matrix: parameter offset is outside the tensor's columns");
    }
    V[e] = tensor.data[e];
    I[e] = (int) row;
    J[e] = (int) col;
  }
  return Rcpp::List::create(Rcpp::Named("V") = V,
                            Rcpp::Named("I") = I,
                            Rcpp::Named("J") = J);
}

// The tensor of .coo_build_matrix in REDUCED form, column-major ("F") order
// only: the flat row stays a 64-bit integer and the rows are compressed here
// (reduce_rows.h), so there is no row limit and the tall tensor is never
// formed. See .ProblemData__get_tensor_reduced (RcppProblemData.cpp) for why.
//
// @return list(V = numeric, J = integer 1-BASED tensor column,
//   ci = integer 1-BASED reduced row, ti = integer 0-based matrix row of each
//   reduced row, tp = integer column pointer of the matrix)
// [[Rcpp::export(.coo_build_matrix_reduced)]]
Rcpp::List coo_build_matrix_reduced(SEXP xp, Rcpp::IntegerVector id_to_col,
                                    Rcpp::IntegerVector param_to_size,
                                    Rcpp::IntegerVector param_to_col,
                                    int param_size_plus_one, int var_length) {
  Rcpp::XPtr<LinOpVector> ptrX(xp);

  cvxr_backends::BackendContext ctx;
  ctx.id_to_col = coo_parse_named_intvec(id_to_col, "id_to_col");
  ctx.param_to_size = coo_parse_named_intvec(param_to_size, "param_to_size");
  ctx.param_to_col = coo_parse_named_intvec(param_to_col, "param_to_col");
  ctx.param_size_plus_one = param_size_plus_one;
  ctx.var_length = var_length;

  cvxr_backends::CooCanonBackend backend(ctx);
  cvxr_backends::TensorRepresentation tensor = backend.build_matrix(ptrX->linvec);

  if (tensor.data.size() > (size_t) INT_MAX) {
    Rcpp::stop("reduce_rows: more than 2^31 - 1 stored entries");
  }
  const R_xlen_t total = (R_xlen_t) tensor.data.size();
  Rcpp::NumericVector V(total);
  std::vector<long long> I((size_t) total);
  Rcpp::IntegerVector J(total);
  for (R_xlen_t e = 0; e < total; ++e) {
    const int64_t row = tensor.col[e] * tensor.rows + tensor.row[e];
    const int64_t col = tensor.parameter_offset[e];
    if (col < 0 || col >= (int64_t) param_size_plus_one) {
      Rcpp::stop("coo_build_matrix: parameter offset is outside the tensor's columns");
    }
    V[e] = tensor.data[e];
    I[(size_t) e] = (long long) row;
    J[e] = (int) col + 1;
  }
  Rcpp::List rr = cvxr_reduce_keys(I, (long long) tensor.rows, (long long) tensor.cols);
  return Rcpp::List::create(Rcpp::Named("V") = V,
                            Rcpp::Named("J") = J,
                            Rcpp::Named("ci") = rr["ci"],
                            Rcpp::Named("ti") = rr["ti"],
                            Rcpp::Named("tp") = rr["tp"]);
}

// ---------------------------------------------------------------------------
// Test-only entries for CooTensor and the free functions of coo_backend.py
// (mapping note 7.4). Dot-prefixed and unexported; nothing in the package
// calls them. A tensor crosses the boundary as
//   list(data, row, col, param_idx, m, n, param_size)
// with 0-based indices held as doubles (exact below 2^53).
// ---------------------------------------------------------------------------

static int64_t coo_as_i64(double x, const char *what) {
  if (!R_finite(x) || x != std::floor(x)) {
    Rcpp::stop("COO test entry: %s is not an integer", what);
  }
  return (int64_t) x;
}

static std::vector<int64_t> coo_as_i64_vec(Rcpp::NumericVector v, const char *what) {
  std::vector<int64_t> res((size_t) v.size());
  for (R_xlen_t i = 0; i < v.size(); ++i) res[(size_t) i] = coo_as_i64(v[i], what);
  return res;
}

static Rcpp::NumericVector coo_i64_to_r(const std::vector<int64_t> &v) {
  Rcpp::NumericVector res((R_xlen_t) v.size());
  for (size_t i = 0; i < v.size(); ++i) res[(R_xlen_t) i] = (double) v[i];
  return res;
}

static cvxr_backends::CooTensor coo_tensor_from_r(Rcpp::List x) {
  cvxr_backends::CooTensor t;
  t.data = Rcpp::as<std::vector<double> >(x["data"]);
  t.row = coo_as_i64_vec(x["row"], "row");
  t.col = coo_as_i64_vec(x["col"], "col");
  t.param_idx = coo_as_i64_vec(x["param_idx"], "param_idx");
  t.m = coo_as_i64(Rcpp::as<double>(x["m"]), "m");
  t.n = coo_as_i64(Rcpp::as<double>(x["n"]), "n");
  t.param_size = coo_as_i64(Rcpp::as<double>(x["param_size"]), "param_size");
  if (t.row.size() != t.data.size() || t.col.size() != t.data.size() ||
      t.param_idx.size() != t.data.size()) {
    Rcpp::stop("COO test entry: data, row, col and param_idx have different lengths");
  }
  return t;
}

static Rcpp::List coo_tensor_to_r(const cvxr_backends::CooTensor &t) {
  return Rcpp::List::create(Rcpp::Named("data") = Rcpp::wrap(t.data),
                            Rcpp::Named("row") = coo_i64_to_r(t.row),
                            Rcpp::Named("col") = coo_i64_to_r(t.col),
                            Rcpp::Named("param_idx") = coo_i64_to_r(t.param_idx),
                            Rcpp::Named("m") = (double) t.m,
                            Rcpp::Named("n") = (double) t.n,
                            Rcpp::Named("param_size") = (double) t.param_size);
}

static cvxr_backends::Shape coo_shape_from_r(Rcpp::NumericVector shape) {
  return coo_as_i64_vec(shape, "shape");
}

// {variable_id: {parameter_id: tensor}} as a list of
// list(variable_id, parameter_id, tensor), in key order.
static Rcpp::List coo_dict_to_r(const cvxr_backends::CooDict &dict) {
  Rcpp::List res;
  for (cvxr_backends::CooDict::const_iterator v = dict.begin(); v != dict.end(); ++v) {
    for (cvxr_backends::CooParamDict::const_iterator p = v->second.begin();
         p != v->second.end(); ++p) {
      res.push_back(Rcpp::List::create(Rcpp::Named("variable_id") = v->first,
                                       Rcpp::Named("parameter_id") = p->first,
                                       Rcpp::Named("tensor") = coo_tensor_to_r(p->second)));
    }
  }
  return res;
}

// CVXPY SOURCE: coo_backend.py:52-82
// [[Rcpp::export(.coo_test_compute_indptr)]]
Rcpp::List coo_test_compute_indptr(Rcpp::NumericVector indices, double size) {
  std::vector<int64_t> indptr, sort_perm;
  cvxr_backends::compute_indptr(coo_as_i64_vec(indices, "indices"), coo_as_i64(size, "size"),
                                indptr, sort_perm);
  return Rcpp::List::create(Rcpp::Named("indptr") = coo_i64_to_r(indptr),
                            Rcpp::Named("sort_perm") = coo_i64_to_r(sort_perm));
}

// CVXPY SOURCE: coo_backend.py:115-121; returns list(data, row, col, shape).
// [[Rcpp::export(.coo_test_to_stacked_sparse)]]
Rcpp::List coo_test_to_stacked_sparse(Rcpp::List tensor) {
  cvxr_backends::StackedSparse s = coo_tensor_from_r(tensor).to_stacked_sparse();
  return Rcpp::List::create(Rcpp::Named("data") = Rcpp::wrap(s.data),
                            Rcpp::Named("row") = coo_i64_to_r(s.row),
                            Rcpp::Named("col") = coo_i64_to_r(s.col),
                            Rcpp::Named("shape") =
                                Rcpp::NumericVector::create((double) s.rows, (double) s.cols));
}

// CVXPY SOURCE: coo_backend.py:158-175
// [[Rcpp::export(.coo_test_from_stacked_sparse)]]
Rcpp::List coo_test_from_stacked_sparse(Rcpp::NumericVector data, Rcpp::NumericVector row,
                                        Rcpp::NumericVector col, Rcpp::NumericVector shape,
                                        double param_size) {
  if (shape.size() != 2) Rcpp::stop("COO test entry: shape must have two elements");
  cvxr_backends::StackedSparse s;
  s.data = Rcpp::as<std::vector<double> >(data);
  s.row = coo_as_i64_vec(row, "row");
  s.col = coo_as_i64_vec(col, "col");
  s.rows = coo_as_i64(shape[0], "shape");
  s.cols = coo_as_i64(shape[1], "shape");
  return coo_tensor_to_r(
      cvxr_backends::CooTensor::from_stacked_sparse(s, coo_as_i64(param_size, "param_size")));
}

// CVXPY SOURCE: coo_backend.py:177-228
// [[Rcpp::export(.coo_test_select_rows)]]
Rcpp::List coo_test_select_rows(Rcpp::List tensor, Rcpp::NumericVector rows) {
  return coo_tensor_to_r(coo_tensor_from_r(tensor).select_rows(coo_as_i64_vec(rows, "rows")));
}

// CVXPY SOURCE: coo_backend.py:359-369
// [[Rcpp::export(.coo_test_scale)]]
Rcpp::List coo_test_scale(Rcpp::List tensor, double factor) {
  cvxr_backends::CooTensor t = coo_tensor_from_r(tensor);
  t.scale(factor);
  return coo_tensor_to_r(t);
}

// CVXPY SOURCE: coo_backend.py:371-377 (negate, __neg__)
// [[Rcpp::export(.coo_test_negate)]]
Rcpp::List coo_test_negate(Rcpp::List tensor) {
  cvxr_backends::CooTensor t = coo_tensor_from_r(tensor);
  t.negate();
  return coo_tensor_to_r(t);
}

// CVXPY SOURCE: coo_backend.py:379-392
// [[Rcpp::export(.coo_test_transpose_helper)]]
Rcpp::List coo_test_transpose_helper(Rcpp::List tensor) {
  return coo_tensor_to_r(cvxr_backends::CooTensor::_transpose_helper(coo_tensor_from_r(tensor)));
}

// CVXPY SOURCE: coo_backend.py:394-411 (__add__)
// [[Rcpp::export(.coo_test_add)]]
Rcpp::List coo_test_add(Rcpp::List lhs, Rcpp::List rhs) {
  cvxr_backends::CooTensor a = coo_tensor_from_r(lhs);
  cvxr_backends::CooTensor b = coo_tensor_from_r(rhs);
  a.add(b);
  return coo_tensor_to_r(a);
}

// CVXPY SOURCE: coo_backend.py:414-449
// [[Rcpp::export(.coo_test_kron_eye_r)]]
Rcpp::List coo_test_kron_eye_r(Rcpp::List tensor, double reps) {
  return coo_tensor_to_r(
      cvxr_backends::_kron_eye_r(coo_tensor_from_r(tensor), coo_as_i64(reps, "reps")));
}

// CVXPY SOURCE: coo_backend.py:452-487
// [[Rcpp::export(.coo_test_kron_eye_l)]]
Rcpp::List coo_test_kron_eye_l(Rcpp::List tensor, double reps) {
  return coo_tensor_to_r(
      cvxr_backends::_kron_eye_l(coo_tensor_from_r(tensor), coo_as_i64(reps, "reps")));
}

// CVXPY SOURCE: coo_backend.py:490-619
// [[Rcpp::export(.coo_test_kron_nd_structure_mul)]]
Rcpp::List coo_test_kron_nd_structure_mul(Rcpp::List tensor, double batch_size, double n) {
  return coo_tensor_to_r(cvxr_backends::_kron_nd_structure_mul(
      coo_tensor_from_r(tensor), coo_as_i64(batch_size, "batch_size"), coo_as_i64(n, "n")));
}

// CVXPY SOURCE: coo_backend.py:622-757; const_data in Fortran order.
// [[Rcpp::export(.coo_test_build_interleaved_mul)]]
Rcpp::List coo_test_build_interleaved_mul(Rcpp::NumericVector const_data,
                                          Rcpp::NumericVector const_shape,
                                          Rcpp::NumericVector var_shape) {
  return coo_tensor_to_r(cvxr_backends::_build_interleaved_mul(
      Rcpp::as<std::vector<double> >(const_data), coo_shape_from_r(const_shape),
      coo_shape_from_r(var_shape)));
}

// CVXPY SOURCE: coo_backend.py:760-804
// [[Rcpp::export(.coo_test_build_interleaved_param_mul)]]
Rcpp::List coo_test_build_interleaved_param_mul(Rcpp::List column,
                                                Rcpp::NumericVector const_shape,
                                                Rcpp::NumericVector var_shape) {
  return coo_tensor_to_r(cvxr_backends::_build_interleaved_param_mul(
      coo_tensor_from_r(column), coo_shape_from_r(const_shape), coo_shape_from_r(var_shape)));
}

// CVXPY SOURCE: coo_backend.py:807-895
// [[Rcpp::export(.coo_test_kron_nd_structure_rmul)]]
Rcpp::List coo_test_kron_nd_structure_rmul(Rcpp::List tensor, double batch_size, double m) {
  return coo_tensor_to_r(cvxr_backends::_kron_nd_structure_rmul(
      coo_tensor_from_r(tensor), coo_as_i64(batch_size, "batch_size"), coo_as_i64(m, "m")));
}

// CVXPY SOURCE: coo_backend.py:898-1036; const_data in Fortran order.
// [[Rcpp::export(.coo_test_build_interleaved_rmul)]]
Rcpp::List coo_test_build_interleaved_rmul(Rcpp::NumericVector const_data,
                                           Rcpp::NumericVector const_shape,
                                           Rcpp::NumericVector var_shape) {
  return coo_tensor_to_r(cvxr_backends::_build_interleaved_rmul(
      Rcpp::as<std::vector<double> >(const_data), coo_shape_from_r(const_shape),
      coo_shape_from_r(var_shape)));
}

// CVXPY SOURCE: coo_backend.py:1039-1083
// [[Rcpp::export(.coo_test_build_interleaved_param_rmul)]]
Rcpp::List coo_test_build_interleaved_param_rmul(Rcpp::List column,
                                                 Rcpp::NumericVector const_shape,
                                                 Rcpp::NumericVector var_shape) {
  return coo_tensor_to_r(cvxr_backends::_build_interleaved_param_rmul(
      coo_tensor_from_r(column), coo_shape_from_r(const_shape), coo_shape_from_r(var_shape)));
}

// CVXPY SOURCE: coo_backend.py:1086-1218
// [[Rcpp::export(.coo_test_matmul)]]
Rcpp::List coo_test_matmul(Rcpp::List lhs, Rcpp::List rhs) {
  return coo_tensor_to_r(
      cvxr_backends::coo_matmul(coo_tensor_from_r(lhs), coo_tensor_from_r(rhs)));
}

// CVXPY SOURCE: coo_backend.py:1221-1379
// [[Rcpp::export(.coo_test_mul_elem)]]
Rcpp::List coo_test_mul_elem(Rcpp::List lhs, Rcpp::List rhs) {
  return coo_tensor_to_r(
      cvxr_backends::coo_mul_elem(coo_tensor_from_r(lhs), coo_tensor_from_r(rhs)));
}

// CVXPY SOURCE: coo_backend.py:1382-1411
// [[Rcpp::export(.coo_test_reshape)]]
Rcpp::List coo_test_reshape(Rcpp::List tensor, double new_m, double new_n) {
  return coo_tensor_to_r(cvxr_backends::coo_reshape(
      coo_tensor_from_r(tensor), coo_as_i64(new_m, "new_m"), coo_as_i64(new_n, "new_n")));
}

// CVXPY SOURCE: coo_backend.py:1414-1480
// [[Rcpp::export(.coo_test_reshape_parametric_constant)]]
Rcpp::List coo_test_reshape_parametric_constant(Rcpp::List tensor, double new_m, double new_n) {
  return coo_tensor_to_r(cvxr_backends::reshape_parametric_constant(
      coo_tensor_from_r(tensor), coo_as_i64(new_m, "new_m"), coo_as_i64(new_n, "new_n")));
}

// CVXPY SOURCE: base.py:156-179; returns list(data, param_idx, positions).
// [[Rcpp::export(.coo_test_deduplicate_parametric_entries)]]
Rcpp::List coo_test_deduplicate_parametric_entries(Rcpp::NumericVector data,
                                                   Rcpp::NumericVector param_idx,
                                                   Rcpp::NumericVector positions,
                                                   double num_positions) {
  std::vector<double> d = Rcpp::as<std::vector<double> >(data);
  std::vector<int64_t> p = coo_as_i64_vec(param_idx, "param_idx");
  std::vector<int64_t> q = coo_as_i64_vec(positions, "positions");
  cvxr_backends::_deduplicate_parametric_entries(d, p, q,
                                                 coo_as_i64(num_positions, "num_positions"));
  return Rcpp::List::create(Rcpp::Named("data") = Rcpp::wrap(d),
                            Rcpp::Named("param_idx") = coo_i64_to_r(p),
                            Rcpp::Named("positions") = coo_i64_to_r(q));
}

// CVXPY SOURCE: coo_backend.py:1589-1605
// [[Rcpp::export(.coo_test_get_variable_tensor)]]
Rcpp::List coo_test_get_variable_tensor(Rcpp::NumericVector shape, int variable_id) {
  cvxr_backends::BackendContext ctx;
  ctx.param_size_plus_one = 1;
  ctx.var_length = 0;
  cvxr_backends::CooCanonBackend backend(ctx);
  return coo_dict_to_r(backend.get_variable_tensor(coo_shape_from_r(shape), variable_id));
}

// CVXPY SOURCE: coo_backend.py:1607-1641; the data is that of the first node
// of the LinOpVector.
// [[Rcpp::export(.coo_test_get_data_tensor)]]
Rcpp::List coo_test_get_data_tensor(SEXP xp) {
  Rcpp::XPtr<LinOpVector> ptrX(xp);
  if (ptrX->linvec.empty() || ptrX->linvec[0] == nullptr) {
    Rcpp::stop("COO test entry: the LinOpVector is empty");
  }
  cvxr_backends::BackendContext ctx;
  ctx.param_size_plus_one = 1;
  ctx.var_length = 0;
  cvxr_backends::CooCanonBackend backend(ctx);
  return coo_dict_to_r(backend.get_data_tensor(*ptrX->linvec[0]));
}

// CVXPY SOURCE: base.py:591-633. get_constant_data on the first node of the
// LinOpVector, with the backend arguments of .coo_build_matrix;
// `target_shape` NULL is upstream's None. Returns
//   list(kind = "raw" | "single" | "by_param", is_param_free,
//        tensors = list(list(parameter_id, tensor), ...))
// where "raw" (the fast path, 620-622) has no tensors and "single" has the
// one tensor of the constant slice, under parameter id -1.
// [[Rcpp::export(.coo_test_get_constant_data)]]
Rcpp::List coo_test_get_constant_data(SEXP xp, Rcpp::IntegerVector id_to_col,
                                      Rcpp::IntegerVector param_to_size,
                                      Rcpp::IntegerVector param_to_col,
                                      int param_size_plus_one, int var_length,
                                      Rcpp::Nullable<Rcpp::NumericVector> target_shape) {
  Rcpp::XPtr<LinOpVector> ptrX(xp);
  if (ptrX->linvec.empty() || ptrX->linvec[0] == nullptr) {
    Rcpp::stop("COO test entry: the LinOpVector is empty");
  }
  cvxr_backends::BackendContext ctx;
  ctx.id_to_col = coo_parse_named_intvec(id_to_col, "id_to_col");
  ctx.param_to_size = coo_parse_named_intvec(param_to_size, "param_to_size");
  ctx.param_to_col = coo_parse_named_intvec(param_to_col, "param_to_col");
  ctx.param_size_plus_one = param_size_plus_one;
  ctx.var_length = var_length;
  cvxr_backends::CooCanonBackend backend(ctx);

  cvxr_backends::Shape target;
  const bool has_target = target_shape.isNotNull();
  if (has_target) target = coo_shape_from_r(Rcpp::NumericVector(target_shape));
  cvxr_backends::ConstData res =
      backend.get_constant_data(*ptrX->linvec[0], has_target ? &target : nullptr);

  Rcpp::List tensors;
  std::string kind;
  if (res.kind == cvxr_backends::ConstData::RAW) {
    kind = "raw";
  } else if (res.kind == cvxr_backends::ConstData::SINGLE) {
    kind = "single";
    tensors.push_back(Rcpp::List::create(Rcpp::Named("parameter_id") = -1,
                                         Rcpp::Named("tensor") = coo_tensor_to_r(res.single)));
  } else {
    kind = "by_param";
    for (cvxr_backends::CooParamDict::const_iterator p = res.by_param.begin();
         p != res.by_param.end(); ++p) {
      tensors.push_back(Rcpp::List::create(Rcpp::Named("parameter_id") = p->first,
                                           Rcpp::Named("tensor") = coo_tensor_to_r(p->second)));
    }
  }
  return Rcpp::List::create(Rcpp::Named("kind") = kind,
                            Rcpp::Named("is_param_free") = res.is_param_free,
                            Rcpp::Named("tensors") = tensors);
}

// CVXPY SOURCE: base.py:990-1004
// [[Rcpp::export(.coo_test_get_kron_row_indices)]]
Rcpp::NumericVector coo_test_get_kron_row_indices(Rcpp::NumericVector lhs_shape,
                                                  Rcpp::NumericVector rhs_shape) {
  return coo_i64_to_r(cvxr_backends::_get_kron_row_indices(coo_shape_from_r(lhs_shape),
                                                           coo_shape_from_r(rhs_shape)));
}

#endif
