# Set the size vector of a LinOp

Set the size vector of a LinOp

## Usage

``` r
linop_set_size(ptr, value)
```

## Arguments

- ptr:

  External pointer to a LinOp.

- value:

  Integer vector of dimensions, of any length (empty for 0-D).

## Value

No return value (`NULL`), called for its side effect: the size vector of
the C++ LinOp behind `ptr` is replaced.
