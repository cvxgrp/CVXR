# Solve a Convex Optimization Problem

Solves the problem and returns the optimal objective value. After
solving, variable values can be retrieved with
[`value`](https://www.cvxgrp.org/CVXR/reference/value.md), constraint
dual values with
[`dual_value`](https://www.cvxgrp.org/CVXR/reference/dual_value.md), and
solver information with
[`solver_stats`](https://www.cvxgrp.org/CVXR/reference/solver_stats.md).

## Usage

``` r
psolve(
  problem,
  solver = NULL,
  gp = FALSE,
  qcp = FALSE,
  verbose = FALSE,
  warm_start = FALSE,
  requires_grad = FALSE,
  nlp = FALSE,
  enforce_dpp = FALSE,
  ignore_dpp = FALSE,
  solver_path = NULL,
  canon_backend = c("AUTO", "CPP", "COO"),
  ...
)
```

## Arguments

- problem:

  A [`Problem`](https://www.cvxgrp.org/CVXR/reference/Problem.md)
  object.

- solver:

  Character string naming the solver to use (e.g., `"CLARABEL"`,
  `"SCS"`, `"OSQP"`, `"HIGHS"`), or `NULL` for automatic selection
  (whether it tries installed commercial solvers first is a global
  option; see
  [`CVXR-options`](https://www.cvxgrp.org/CVXR/reference/CVXR-options.md)).

- gp:

  Logical; if `TRUE`, solve as a geometric program (DGP).

- qcp:

  Logical; if `TRUE`, solve as a quasiconvex program (DQCP) via
  bisection. Only needed for non-DCP DQCP problems.

- verbose:

  Logical; if `TRUE`, print solver output.

- warm_start:

  Logical; if `TRUE`, use the current variable values as a warm-start
  point for the solver.

- requires_grad:

  Logical; if `TRUE`, route the solve through the DIFFCP wrapper so
  [`backward()`](https://www.cvxgrp.org/CVXR/reference/backward.md) /
  [`derivative()`](https://www.cvxgrp.org/CVXR/reference/derivative.md)
  can recover gradients.

- nlp:

  Logical; if `TRUE`, solve the problem as a disciplined nonlinear
  program (DNLP) using the NLP reduction chain and an NLP solver (e.g.
  `"UNO"`). The problem must satisfy
  [`is_dnlp()`](https://www.cvxgrp.org/CVXR/reference/is_dnlp.md).

- enforce_dpp:

  Logical; if `TRUE`, raise an error when a parametrized problem is not
  DPP instead of compiling it as non-DPP.

- ignore_dpp:

  Logical; if `TRUE`, treat a DPP problem as non-DPP (skip the DPP fast
  path).

- solver_path:

  Optional fallback chain. A character vector of solver names or a list
  whose entries are either character names or length-2
  `list(name, opts)` pairs. Each solver is tried in sequence; the first
  that succeeds returns its result. If every solver fails, a
  `SolverError`-classed condition is raised with the per-solver error
  messages. Cannot be combined with `solver`. Mirrors CVXPY's
  `solver_path` argument.

- canon_backend:

  Canonicalization backend: `"AUTO"` (the default) to let CVXR choose,
  `"CPP"`, or `"COO"`. With `"AUTO"`, a DPP problem whose parameters
  have 1000 or more entries in total is compiled with `"COO"`; every
  other problem uses the session default, which is `"CPP"` unless
  changed with `options(CVXR.default_canon_backend = "COO")` or the
  environment variable `CVXR_DEFAULT_CANON_BACKEND` (see
  [`CVXR-options`](https://www.cvxgrp.org/CVXR/reference/CVXR-options.md)
  and
  [`canon-backend-constants`](https://www.cvxgrp.org/CVXR/reference/canon-backend-constants.md)).
  The backend is fixed when a problem is first compiled for a solver; a
  later call that names a different one reuses that compilation.

- ...:

  Solver options passed to
  [`solver_opts()`](https://www.cvxgrp.org/CVXR/reference/solver_opts.md).
  Includes chain-construction options (`use_quad_obj`), standard
  tolerances (`feastol`, `reltol`, `abstol`, `num_iter`), and
  solver-specific parameters (e.g., `eps_abs`, `scip_params`). See
  [`solver_opts`](https://www.cvxgrp.org/CVXR/reference/solver_opts.md)
  for details. For DQCP problems (`qcp = TRUE`), additional arguments
  include `low`, `high`, `eps`, `max_iters`, and
  `max_iters_interval_search`.

## Value

The optimal objective value (numeric scalar), or `Inf` / `-Inf` for
infeasible / unbounded problems.

## See also

[`Problem`](https://www.cvxgrp.org/CVXR/reference/Problem.md),
[`status`](https://www.cvxgrp.org/CVXR/reference/status.md),
[`solver_stats`](https://www.cvxgrp.org/CVXR/reference/solver_stats.md),
[`solver_default_param`](https://www.cvxgrp.org/CVXR/reference/solver_default_param.md),
[`CVXR-options`](https://www.cvxgrp.org/CVXR/reference/CVXR-options.md)

## Examples

``` r
x <- Variable()
prob <- Problem(Minimize(x), list(x >= 5))
result <- psolve(prob, solver = "CLARABEL")
```
