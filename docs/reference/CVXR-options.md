# Global Options

CVXR reads three global options, set with
[`options()`](https://rdrr.io/r/base/options.html). Two of them can also
be set with an environment variable, which is read only when the option
is unset.

## Value

No return value; this page documents options.

## Details

- `CVXR.default_canon_backend`:

  The canonicalization backend, `"CPP"` (the default) or `"COO"`, used
  when `canon_backend = "AUTO"`, the default of
  [`psolve`](https://www.cvxgrp.org/CVXR/reference/psolve.md) and
  [`problem_data`](https://www.cvxgrp.org/CVXR/reference/problem_data.md).
  Under `"AUTO"`, a DPP problem whose parameters have 1000 or more
  entries in total is compiled with `"COO"` whatever this option says.
  Environment variable: `CVXR_DEFAULT_CANON_BACKEND`. It applies to
  problems compiled after it is set: a problem keeps the backend of its
  first compilation for a solver. See
  [`canon-backend-constants`](https://www.cvxgrp.org/CVXR/reference/canon-backend-constants.md).

- `CVXR.default_to_commercial_solvers`:

  `TRUE` (the default) or `FALSE`: whether automatic solver selection
  (`solver = NULL`) tries the installed commercial solvers, MOSEK,
  GUROBI, CPLEX and XPRESS in that order, before the open-source ones.
  Environment variable: `CVXR_DEFAULT_TO_COMMERCIAL_SOLVERS`, where
  `"0"`, `"false"`, `"no"` and `"off"` mean `FALSE`. A solver named with
  `solver` is not affected; to keep a solver out of automatic selection,
  see
  [`exclude_solvers`](https://www.cvxgrp.org/CVXR/reference/available_solvers.md).

- `CVXR.fast_dispatch`:

  `TRUE` (the default) or `FALSE`: whether CVXR's own S7 generics find
  their methods directly in S7's method tables, which makes compiling a
  problem faster. `FALSE` keeps S7's own dispatch. It is read when CVXR
  is loaded, so set it before that, for example in `.Rprofile`. No
  environment variable.

## See also

[`psolve`](https://www.cvxgrp.org/CVXR/reference/psolve.md),
[`canon-backend-constants`](https://www.cvxgrp.org/CVXR/reference/canon-backend-constants.md),
[`exclude_solvers`](https://www.cvxgrp.org/CVXR/reference/available_solvers.md)

## Examples

``` r
## compile with the COO backend until the option is restored
old <- options(CVXR.default_canon_backend = "COO")
x <- Variable(2)
prob <- Problem(Minimize(sum_squares(x - c(1, 2))))
psolve(prob, solver = "CLARABEL")
#> [1] 0
options(old)
```
