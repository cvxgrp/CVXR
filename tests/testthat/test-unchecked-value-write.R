## The invariant behind the two unchecked `.value` writes (ADR D_PERF.15).
##
## `value<-` on Leaf (expressions/leaf.R) and on Parameter
## (expressions/constants/parameter.R) store the validated value with
## `prop(x, ".value", check = FALSE) <- v`. In S7's `prop_set_`, `check = FALSE`
## skips two calls: the property's type check (`prop_validate`) and the object's
## `validate()`. Both are no-ops while
##
##   1. `.value` is `class_any`, with no setter or validator of its own, in
##      every class that has it, and
##   2. no CVXR class in such a class's chain has a class validator.
##
## The chain ends at `S7_object`, whose validator checks only that the object's
## base type is S7's; a property write cannot change that.
##
## The first test enumerates every CVXR S7 class with a `.value` property and
## checks both conditions. It fails the day either stops holding, which is when
## the two writes must go back to `x@.value <- v`. Setters and validators of
## every property are also checked, for ADR D_PERF.8, by
## test-attr-property-equivalence.R. Speed-trick guard: never in the CRAN test
## subset (ADR D_PORT.19).

## @cvxpy NONE
test_that("every `.value` is class_any and unvalidated, in a chain with no CVXR validator", {
  ns <- asNamespace("CVXR")
  classes <- Filter(function(nm) inherits(get(nm, envir = ns), "S7_class"),
                    ls(ns, all.names = TRUE))
  with_value <- Filter(function(nm) {
    ".value" %in% names(S7::prop(get(nm, envir = ns), "properties"))
  }, classes)
  ## the two classes whose `value<-` methods write unchecked, and a subclass
  expect_true(all(c("Leaf", "Parameter", "Variable") %in% with_value))

  offenders <- character(0)
  for (nm in with_value) {
    cls <- get(nm, envir = ns)
    p <- S7::prop(cls, "properties")[[".value"]]
    if (!identical(p$class, S7::class_any))
      offenders <- c(offenders, sprintf("%s@.value is not class_any", nm))
    if (!is.null(p$setter))
      offenders <- c(offenders, sprintf("%s@.value has a setter", nm))
    if (!is.null(p$validator))
      offenders <- c(offenders, sprintf("%s@.value has a validator", nm))
    k <- cls
    while (inherits(k, "S7_class") && identical(k@package, "CVXR")) {
      if (!is.null(k@validator))
        offenders <- c(offenders, sprintf("%s (in %s's chain) has a class validator",
                                          k@name, nm))
      k <- k@parent
    }
  }

  expect_equal(offenders, character(0),
               info = paste0(
                 "`value<-` for Leaf and Parameter writes `.value` with ",
                 "`check = FALSE` (ADR D_PERF.15), which is right only while S7's ",
                 "checks are no-ops there. Write `x@.value <- validated` again ",
                 "in both methods, or make the check explicit."))
})

## @cvxpy NONE
test_that("an unchecked `.value` write stores what a checked one stores", {
  v <- matrix(c(1, 2, 3, 4), 2, 2)

  p <- Parameter(c(2L, 2L))
  value(p) <- v                      # the unchecked write
  checked <- p
  checked@.value <- p@.value         # the same value, checked
  expect_identical(attributes(p), attributes(checked))
  expect_identical(p@.value, v)
  expect_identical(value(p), v)

  x <- Variable(c(2L, 2L))
  value(x) <- v                      # Leaf's method
  checked <- x
  checked@.value <- x@.value
  expect_identical(attributes(x), attributes(checked))
  expect_identical(x@.value, v)
  expect_identical(value(x), v)
})
