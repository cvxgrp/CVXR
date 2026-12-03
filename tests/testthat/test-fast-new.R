## ## .fast_new safety net (ADR D_PERF.3) -------------------------------------
## Every CVXR constructor builds its object with `.fast_new`
## (rsrc_tree/zzz_R_specific/utility.R), which writes S7's object layout itself
## instead of calling S7's new_object(). In S7 >= 1.0 that layout is: class =
## the class's dispatch vector (S7 caches it on the class as attribute
## `S7_dispatch`), `_S7_version` = 1L, `_S7_class` = the class reference
## (`.S7_class_ref` in the constructor's environment), then one attribute per
## property. If S7 changes any of it, these tests fail. There is no switch:
## revise `.fast_new`.
## ----------------------------------------------------------------------------

## @cvxpy NONE
test_that(".fast_new writes the attributes S7's new_object() writes", {
  Base <- S7::new_class("FnBase", package = "cvxrfntest",
                        properties = list(a = S7::class_any))
  Kid <- S7::new_class("FnKid", parent = Base, package = "cvxrfntest",
                       properties = list(b = S7::class_any))
  ## Kid's default constructor calls new_object(Base(a = a), b = b).
  ref <- Kid(a = 1, b = list(2, "x"))
  fast <- .fast_new(Kid, S7::S7_object(), a = 1, b = list(2, "x"))
  at_ref <- attributes(ref)
  at_fast <- attributes(fast)
  expect_identical(names(at_fast)[1:3], names(at_ref)[1:3])
  expect_identical(sort(names(at_fast)), sort(names(at_ref)))
  expect_identical(at_fast[names(at_ref)], at_ref)
  expect_identical(typeof(fast), typeof(ref))
  expect_identical(isS4(fast), isS4(ref))
  expect_identical(S7::S7_class(fast), Kid)
})

## @cvxpy NONE
test_that("for every CVXR class, S7 reads back what .fast_new writes", {
  ns <- asNamespace("CVXR")
  classes <- Filter(function(o) inherits(o, "S7_class") &&
                      identical(attr(o, "package", exact = TRUE), "CVXR"),
                    mget(ls(ns, all.names = TRUE), envir = ns))
  expect_gt(length(classes), 100L)
  ## S7's dispatch vector, from the class objects.
  chain <- function(cls) {
    v <- character()
    while (inherits(cls, "S7_class")) {
      v <- c(v, paste(c(attr(cls, "package", exact = TRUE),
                        attr(cls, "name", exact = TRUE)), collapse = "::"))
      cls <- attr(cls, "parent", exact = TRUE)
    }
    v
  }
  bad <- character()
  for (nm in names(classes)) {
    cls <- classes[[nm]]
    pn <- names(attr(cls, "properties", exact = TRUE))
    vals <- stats::setNames(as.list(seq_along(pn)), pn)
    o <- do.call(.fast_new, c(list(cls, S7::S7_object()), vals))
    if (!identical(S7::S7_class(o), cls)) bad <- c(bad, paste0(nm, ": S7_class()"))
    if (!identical(class(o), chain(cls))) bad <- c(bad, paste0(nm, ": class()"))
    for (p in pn) {
      if (!identical(S7::prop(o, p), vals[[p]])) bad <- c(bad, paste0(nm, "@", p))
    }
  }
  expect_identical(bad, character())
})
