# Get Problem Data for a Solver (deprecated)

**\[deprecated\]**

## Usage

``` r
get_problem_data(
  x,
  solver = NULL,
  gp = FALSE,
  enforce_dpp = FALSE,
  ignore_dpp = FALSE,
  canon_backend = c("AUTO", "CPP", "COO"),
  ...
)
```

## Arguments

- x:

  A [`Problem`](https://www.cvxgrp.org/CVXR/reference/Problem.md)
  object.

- solver:

  Character string naming solver, or `NULL` for automatic selection.

- gp:

  Logical; if `TRUE`, parse the problem as a geometric program.

- enforce_dpp:

  Logical; if `TRUE`, raise an error when a parametrized problem is not
  DPP instead of compiling it as non-DPP.

- ignore_dpp:

  Logical; if `TRUE`, treat a DPP problem as non-DPP (skip the DPP fast
  path).

- canon_backend:

  Canonicalization backend: `"AUTO"` (the default) to let CVXR choose,
  `"CPP"`, or `"COO"`, as in
  [`psolve`](https://www.cvxgrp.org/CVXR/reference/psolve.md). The
  session default that `"AUTO"` falls back to is the option
  `CVXR.default_canon_backend` (see
  [`CVXR-options`](https://www.cvxgrp.org/CVXR/reference/CVXR-options.md)).

- ...:

  Additional solver options.

## Value

A list with components `data`, `chain`, and `inverse_data`.

## Details

Use
[`problem_data`](https://www.cvxgrp.org/CVXR/reference/problem_data.md)
instead.

## See also

[`problem_data`](https://www.cvxgrp.org/CVXR/reference/problem_data.md)
