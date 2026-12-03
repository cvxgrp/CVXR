# Set the axis data on a LinOp

Set the axis data on a LinOp

## Usage

``` r
linop_set_axis(ptr, value)
```

## Arguments

- ptr:

  External pointer to a LinOp.

- value:

  Integer vector of axes as CVXPY stores them: 0-based, negatives
  allowed. A LinOp whose axis is never set has none (CVXPY's `None`).

## Value

No return value (`NULL`), called for its side effect: the axis of the
C++ LinOp behind `ptr` is set in place.
