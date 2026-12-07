# Canonicalization Backend Constants

Character string constants naming the backends that turn the affine
expression trees of a problem into the sparse problem-data tensor.
`CPP_CANON_BACKEND` is the default; `COO_CANON_BACKEND` keeps one flat
sparse tensor per parameter and is much faster, and far smaller in
memory, on problems with large parameters.

## Usage

``` r
CPP_CANON_BACKEND

COO_CANON_BACKEND
```

## Value

A character string.

## Details

The default backend is `"CPP"`. It can be changed for a session with
`options(CVXR.default_canon_backend = "COO")` or, when that option is
unset, with the environment variable `CVXR_DEFAULT_CANON_BACKEND`.

A single solve can name its backend with the `canon_backend` argument of
[`psolve`](https://www.cvxgrp.org/CVXR/reference/psolve.md) and
[`problem_data`](https://www.cvxgrp.org/CVXR/reference/problem_data.md).
When it is `"AUTO"`, its default, a DPP problem whose parameters have
1000 or more entries in total is compiled with `"COO"` whatever the
session default is.

CVXR's global options, this one among them, are listed in
[`CVXR-options`](https://www.cvxgrp.org/CVXR/reference/CVXR-options.md).
