## A constraint's label lives in its `.cache`, as an Expression's does
## (constraints/constraint.R, expressions/expression.R).
##
## CVXPY sets `self._label` on the constraint object itself
## (constraint.py:72-120), and a Problem keeps the caller's constraint objects
## (problem.py:125-127, 168). So a label set after the constraint went into a
## Problem shows through the Problem. Through 1.9.3.9128 CVXR kept the label in
## the S7 property `.label`, and `label<-` changed only the caller's copy:
## `label(prob@constraints[[1]])` stayed NULL.
##
## A copy is a new object with no label, in CVXPY (copy() calls the
## constructor) and in CVXR (expr_copy() calls the constructor, which makes a
## fresh `.cache`).

## @cvxpy NONE
test_that("a constraint label set after Problem() shows through the problem", {
  x <- Variable(2)
  con <- x >= 1
  prob <- Problem(Minimize(sum(x)), list(con))
  expect_null(label(prob@constraints[[1L]]))

  label(con) <- "lb"
  expect_identical(label(con), "lb")
  expect_identical(label(prob@constraints[[1L]]), "lb")

  ## set_label() changes the constraint itself, as upstream's does.
  set_label(con, 123)
  expect_identical(label(prob@constraints[[1L]]), "123")

  label(con) <- NULL
  expect_null(label(con))
  expect_null(label(prob@constraints[[1L]]))
})

## @cvxpy NONE
test_that("set_label() chains, and a copy of a labeled constraint has no label", {
  x <- Variable(2)
  con <- set_label(x <= 5, "ub")
  expect_identical(label(con), "ub")
  expect_null(label(expr_copy(con)))
})
