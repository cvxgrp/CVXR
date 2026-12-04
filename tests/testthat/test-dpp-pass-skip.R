## The invariant behind the skipped DPP pass (ADR D_PERF.17).
##
## `.build_solving_chain` (reductions/solvers/solving_chain.R) does not run
## `.problem_is_dpp` on a DCP problem when no DPP rule can see a Parameter:
## `parameters()` is empty, and no node is of a class that holds a Parameter
## outside its arguments (`.problem_hides_parameter`: PowCone3D, PowConeND,
## Perspective). It then uses `is_dcp(problem)`, which is cached. CVXPY runs
## the pass on every problem (solving_chain.py:201).
##
## The skip is right while every rule that reads the DPP scope looks only at
##
##   1. its arguments, where a Parameter is in `parameters()`;
##   2. a Parameter outside the arguments that `parameters()` lists; or
##   3. a Parameter outside the arguments that `parameters()` does not list,
##      in a class `.problem_hides_parameter` names.
##
## The last test enumerates every function and S7 method of the package that
## reads the scope and checks it against the table below. It fails the day a
## rule appears that is not in the table. Such a rule must be classified, and
## if it is of the third kind its class goes into `.problem_hides_parameter`
## BEFORE the table: a problem of that class would otherwise be cached with
## the first value of its Parameter (the wrong answer of
## notes/d_port18_stage0_2026-11-16.md, section 2).
##
## Seen failing on 2026-11-30 with the departure broken three ways, in the
## loaded namespace:
##   - `.problem_hides_parameter` made to return FALSE (the skip on
##     "parameters() is empty" alone): the "outside the arguments" test, the
##     re-solve test (the second solve of each problem is stale) and the
##     scan's holder check;
##   - Perspective left out of its class list: the same three tests, for
##     Perspective only;
##   - a function that reads the scope and is not in the table: the scan.
## Speed-trick guard: never in the CRAN test subset (ADR D_PORT.19).

## How many times the chain constructor runs the DPP pass, and whether the
## chain it returns starts with EvalParams.
dps_chain <- function(prob, ...) {
  passes <- 0L
  pass <- CVXR:::.problem_is_dpp
  testthat::local_mocked_bindings(
    .problem_is_dpp = function(...) {
      passes <<- passes + 1L
      pass(...)
    },
    .package = "CVXR")
  chain <- CVXR:::construct_solving_chain(prob, ...)
  list(passes = passes,
       eval_params = any(vapply(chain@reductions, inherits, logical(1L),
                                what = "CVXR::EvalParams")))
}

## One problem per class that holds a Parameter outside its arguments.
dps_holder_problems <- function() {
  x <- Variable(2); y <- Variable(2); z <- Variable(2)
  a <- Parameter(2); value(a) <- c(0.5, 0.5)
  W <- Variable(c(2, 2)); h <- Variable(2)
  an <- Parameter(c(2, 2)); value(an) <- matrix(0.5, 2, 2)
  s <- Variable(nonneg = TRUE); u <- Variable()
  q <- Parameter(nonneg = TRUE); value(q) <- 2
  list(
    "CVXR::PowCone3D" = Problem(Maximize(sum_entries(z)),
                                list(PowCone3D(x, y, z, a), x <= 2, y <= 3)),
    "CVXR::PowConeND" = Problem(Maximize(sum_entries(h)),
                                list(PowConeND(W, h, an, axis = 2L), W <= 2)),
    "CVXR::Perspective" = Problem(Minimize(perspective(q * square(u), s) + u),
                                  list(s == 1, u >= -1)))
}

## @cvxpy NONE
test_that("a DCP problem with no Parameter in reach skips the DPP pass", {
  x <- Variable(3); X <- Variable(c(2, 2), symmetric = TRUE)
  A <- matrix(c(1, 2, 3, 4, 5, 6), 2, 3)
  plain <- list(
    lp   = Problem(Minimize(sum(x)), list(x >= 1, A %*% x <= 20)),
    qp   = Problem(Minimize(sum_squares(x) + sum(x)), list(x >= 1)),
    socp = Problem(Minimize(p_norm(x, 2)), list(sum(x) == 3)),
    exp  = Problem(Minimize(sum(exp(x))), list(x >= 0)),
    psd  = Problem(Minimize(matrix_trace(X)), list(X %>>% diag(2))),
    pow  = Problem(Minimize(sum(x^3)), list(x >= 1)),
    max  = Problem(Maximize(sum(log(x))), list(x <= 2)),
    quad = Problem(Minimize(quad_form(x, diag(3)) + sum(x)),
                   list(quad_form(x, diag(3)) <= 4)))
  for (nm in names(plain)) {
    prob <- plain[[nm]]
    expect_length(parameters(prob), 0L)
    expect_false(CVXR:::.problem_hides_parameter(prob), info = nm)
    r <- dps_chain(prob)
    expect_identical(r$passes, 0L, info = nm)
    expect_false(r$eval_params, info = nm)
    ## what the skipped pass would have said
    expect_true(CVXR:::.problem_is_dpp(prob, "dcp"), info = nm)
    ## and under the quad_form scope, which the chain enters only for a problem
    ## with a Parameter (so never in a pass that is skipped)
    expect_true(CVXR:::.problem_is_dpp(prob, "dcp", "qp"), info = nm)
    expect_true(is_dcp(prob), info = nm)
  }
})

## @cvxpy NONE
test_that("a problem with a Parameter takes the DPP pass", {
  x <- Variable(2)
  p <- Parameter(2); value(p) <- c(1, 2)
  expect_identical(dps_chain(Problem(Minimize(sum(x)), list(x >= p)))$passes, 1L)
  ## a Parameter in a Variable's bounds is in parameters()
  lb <- Parameter(2); value(lb) <- c(0, 0)
  xb <- Variable(2, bounds = list(lb, 5))
  prob <- Problem(Minimize(sum(xb)), list(xb >= -1))
  expect_length(parameters(prob), 1L)
  expect_identical(dps_chain(prob)$passes, 1L)
  ## not DPP: the pass decides, and the chain evaluates the Parameter
  expect_warning(r <- dps_chain(Problem(Minimize(sum(x)), list(x >= p[1] * p[2]))),
                 class = "DPPWarning")
  expect_identical(r$passes, 1L)
  expect_true(r$eval_params)
})

## @cvxpy NONE
test_that("a Parameter outside the arguments: parameters() is empty, the pass runs and decides", {
  for (nm in names(dps_holder_problems())) {
    prob <- dps_holder_problems()[[nm]]
    expect_length(parameters(prob), 0L)
    expect_true(CVXR:::.problem_hides_parameter(prob), info = nm)
    expect_false(CVXR:::.problem_is_dpp(prob, "dcp"), info = nm)
    r <- dps_chain(prob)
    expect_identical(r$passes, 1L, info = nm)
    expect_true(r$eval_params, info = nm)
  }
  ## a holder is found inside an Indicator, and inside the inner problem of a
  ## partial_optimize
  x <- Variable(2); y <- Variable(2); z <- Variable(2)
  a <- Parameter(2); value(a) <- c(0.5, 0.5)
  nested <- Problem(Minimize(-sum_entries(z) + indicator(list(PowCone3D(x, y, z, a)))),
                    list(x <= 2, y <= 3))
  expect_true(CVXR:::.problem_hides_parameter(nested))
  expect_identical(dps_chain(nested)$passes, 1L)
  inner <- Problem(Maximize(sum_entries(z)), list(PowCone3D(x, y, z, a), y <= 3))
  outer <- Problem(Minimize(-partial_optimize(inner, opt_vars = list(y, z))),
                   list(x <= 2))
  expect_true(CVXR:::.problem_hides_parameter(outer))
  ## the same classes with numbers in place of the Parameter: the pass runs
  ## (the class is what is tested), and finds the problem DPP
  num <- Problem(Maximize(sum_entries(z)), list(PowCone3D(x, y, z, 0.5), x <= 2, y <= 3))
  r <- dps_chain(num)
  expect_identical(r$passes, 1L)
  expect_false(r$eval_params)
})

## @cvxpy NONE
test_that("a second solve sees the new value of a Parameter outside the arguments", {
  require_solver("CLARABEL")
  ## max sum(z) s.t. (x, y, z) in PowCone3D(a), x <= 2, y <= 3: sum(2^a * 3^(1 - a))
  x <- Variable(2); y <- Variable(2); z <- Variable(2)
  a <- Parameter(2); value(a) <- c(0.5, 0.5)
  prob <- Problem(Maximize(sum_entries(z)), list(PowCone3D(x, y, z, a), x <= 2, y <= 3))
  expect_equal(psolve(prob, solver = "CLARABEL"), 2 * sqrt(6), tolerance = 1e-4)
  value(a) <- c(0.2, 0.2)
  expect_equal(psolve(prob, solver = "CLARABEL"), 2 * 2^0.2 * 3^0.8, tolerance = 1e-4)
  ## min q u^2 / s + u s.t. s == 1, u >= -1: -1 / (4 q) for q >= 1/2
  s <- Variable(nonneg = TRUE); u <- Variable()
  q <- Parameter(nonneg = TRUE); value(q) <- 2
  prob <- Problem(Minimize(perspective(q * square(u), s) + u), list(s == 1, u >= -1))
  expect_equal(psolve(prob, solver = "CLARABEL"), -1 / 8, tolerance = 1e-4)
  value(q) <- 1
  expect_equal(psolve(prob, solver = "CLARABEL"), -1 / 4, tolerance = 1e-4)
})

## @cvxpy NONE
test_that("a geometric program always takes the DPP pass", {
  xp <- Variable(pos = TRUE)
  expect_identical(dps_chain(Problem(Minimize(xp), list(xp >= 2)), gp = TRUE)$passes, 1L)
})

## @cvxpy NONE
test_that("every reader of the DPP scope is registered, and of a kind the skip allows for", {
  ns <- asNamespace("CVXR")
  ## kind "scope":     the scope's own helpers (utilities/scopes.R), and
  ##                   compute_once, which reads the flags to choose its key;
  ##      "arguments": the rule looks at its arguments (or is the Parameter);
  ##      "listed":    a Parameter outside the arguments that parameters() lists;
  ##      "holder":    one that it does not list: in .problem_hides_parameter.
  ## The quad_form scope's readers are in the table too. The chain enters that
  ## scope only for a problem with a Parameter (`quad_form_dpp` in
  ## .build_solving_chain), so it is never part of a pass that is skipped; its
  ## one rule, QuadForm's, looks at its arguments in any case.
  registered <- c(
    ".dpp_key"                              = "scope",
    "compute_once"                          = "scope",
    "dpp_scope_active"                      = "scope",
    "with_dpp_scope"                        = "scope",
    "quad_form_dpp_scope_active"            = "scope",
    "with_quad_form_dpp_scope"              = "scope",
    "is_atom_concave @ CVXR::QuadForm"      = "arguments",
    "is_atom_convex @ CVXR::QuadForm"       = "arguments",
    "is_atom_convex @ CVXR::Convolve"       = "arguments",
    "is_atom_convex @ CVXR::Dotsort"        = "arguments",
    "is_atom_convex @ CVXR::Kron"           = "arguments",
    "is_atom_convex @ CVXR::MulExpression"  = "arguments",
    "is_atom_convex @ CVXR::QuadOverLin"    = "arguments",
    "is_constant @ CVXR::Parameter"         = "arguments",
    "is_atom_log_log_convex @ CVXR::Gmatmul" = "listed",
    "is_atom_log_log_convex @ CVXR::Power"  = "listed",
    "is_dcp @ CVXR::Variable"               = "listed",
    "is_dgp @ CVXR::Variable"               = "listed",
    "is_atom_concave @ CVXR::Perspective"   = "holder",
    "is_atom_convex @ CVXR::Perspective"    = "holder",
    "is_dcp @ CVXR::PowCone3D"              = "holder",
    "is_dcp @ CVXR::PowConeND"              = "holder")

  reads_scope <- function(f) {
    is.function(f) && !is.primitive(f) &&
      any(c("dpp_scope_active", ".dpp_state", "quad_form_dpp_scope_active",
            ".quad_form_dpp_state") %in% all.names(body(f)))
  }
  found <- character(0)
  walk <- function(tbl, prefix) {
    for (k in ls(tbl, all.names = TRUE)) {
      v <- get(k, envir = tbl)
      if (is.environment(v)) {
        walk(v, paste0(prefix, k, ", "))
      } else if (reads_scope(v)) {
        found <<- c(found, paste0(prefix, k))
      }
    }
  }
  for (nm in ls(ns, all.names = TRUE)) {
    f <- get(nm, envir = ns)
    if (!is.function(f)) next
    if (reads_scope(f)) found <- c(found, nm)
    tbl <- attr(f, "methods", exact = TRUE)
    if (is.environment(tbl)) walk(tbl, paste0(nm, " @ "))
  }
  found <- sort(unique(found))
  ## the scan sees something: an empty scan would pass every check below
  expect_gt(length(found), 10L)
  expect_identical(setdiff(found, names(registered)), character(0))
  expect_identical(setdiff(names(registered), found), character(0))

  ## "holder": each class is one .problem_hides_parameter names
  holder_classes <- unique(sub("^.* @ ", "", names(registered)[registered == "holder"]))
  problems <- dps_holder_problems()
  expect_setequal(holder_classes, names(problems))
  for (cls in holder_classes) {
    expect_true(CVXR:::.problem_hides_parameter(problems[[cls]]), info = cls)
  }

  ## "listed": the Parameter is in parameters()
  xp <- Variable(2, pos = TRUE)
  Ap <- Parameter(c(2, 2), pos = TRUE)
  pp <- Parameter(pos = TRUE)
  lb <- Parameter(2)
  expect_length(parameters(gmatmul(Ap, xp)), 1L)
  expect_length(parameters(xp^pp), 1L)
  expect_length(parameters(Variable(2, bounds = list(lb, 5))), 1L)
})
