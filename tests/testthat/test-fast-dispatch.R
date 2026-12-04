## ## FAST-DISPATCH safety net ------------------------------------------------
## Checks rsrc_tree/zzz_R_specific/fast_dispatch.R (ADR D_PERF.13): when the
## package is built, every CVXR S7 generic gets a body that looks the method up
## in S7's own table, class(x) in order then "ANY", and falls back to
## S7::S7_dispatch().
## If S7 changes the layout this relies on (class(x) as an S7 object's dispatch
## classes, the `methods` attribute as the table), the lookup test below fails
## in R CMD check. That failure is the trigger to switch the fast path off
## (options(CVXR.fast_dispatch = FALSE)) or to revise it.
## ----------------------------------------------------------------------------

ns <- asNamespace("CVXR")
gen_names <- get(".cvxr_s7_generic_names", envir = ns)
fast_find <- get(".fast_dispatch_find", envir = ns)

## The same generic with S7's own body back: what dispatch was before.
s7_original <- function(g) {
  f <- g
  body(f) <- quote(S7::S7_dispatch())
  attributes(f) <- attributes(g)
  environment(f) <- environment(g)
  f
}

## class(x) of an instance of the CVXR class `cls`, from the class objects.
class_vec <- function(cls) {
  v <- character()
  while (inherits(cls, "S7_class") && identical(cls@package, "CVXR")) {
    v <- c(v, paste0(cls@package, "::", cls@name))
    cls <- cls@parent
  }
  c(v, "S7_object")
}

## A panel of objects across the hierarchy.
panel <- local({
  x <- Variable(3)
  A <- Constant(matrix(1, 2, 3))
  list(
    variable = x, parameter = Parameter(), constant = Constant(matrix(1:4, 2, 2)),
    add = x + 1, neg = -x, mul = A %*% x, abs = abs(x), index = x[1],
    sum = sum(x), ineq = x >= 0, eq = x == 1, soc = SOC(Variable(), x),
    minimize = Minimize(sum(x)), problem = Problem(Minimize(sum(x)), list(x >= 0))
  )
})

## @cvxpy NONE
test_that("every CVXR S7 generic gets the fast body and stays an S7 generic", {
  expect_gt(length(gen_names), 100L)
  for (nm in gen_names) {
    g <- get(nm, envir = ns)
    expect_true(inherits(g, "S7_generic"), info = nm)
    ## The fast body: it walks class(x) in `.cls`, and ends in S7's dispatch.
    expect_true(".cls" %in% all.names(body(g)), info = nm)
    expect_true(is.environment(attr(g, "methods")), info = nm)
  }
})

## @cvxpy NONE
test_that("an instance's class() is the class chain the lookup walks", {
  for (nm in names(panel)) {
    o <- panel[[nm]]
    expect_identical(class(o), class_vec(S7::S7_class(o)), info = nm)
  }
})

## @cvxpy NONE
test_that("the fast lookup picks S7::method()'s method for every generic and class", {
  classes <- Filter(function(o) inherits(o, "S7_class") && identical(o@package, "CVXR"),
                    mget(ls(ns, all.names = TRUE), envir = ns))
  expect_gt(length(classes), 100L)
  bad <- character()
  for (nm in gen_names) {
    g <- get(nm, envir = ns)
    for (cn in names(classes)) {
      cls <- classes[[cn]]
      s7m <- tryCatch(S7::method(g, class = cls), error = function(e) NULL)
      fm <- fast_find(g, class_vec(cls))
      if (!identical(fm, s7m)) bad <- c(bad, paste0(nm, "(", cn, ")"))
    }
  }
  expect_identical(bad, character())
})

## @cvxpy NONE
test_that("results match S7's dispatch on a panel of objects", {
  one_arg <- Filter(function(nm) {
    fm <- names(formals(get(nm, envir = ns)))
    identical(fm, "x") || identical(fm, c("x", "..."))
  }, gen_names)
  probe <- intersect(one_arg, c(
    grep("^is_", one_arg, value = TRUE),
    "expr_sign", "variables", "parameters", "constants", "atoms", "curvature"))
  expect_gt(length(probe), 20L)
  run <- function(f, o) tryCatch(f(o), error = function(e) paste("error:", conditionMessage(e)))
  for (nm in probe) {
    g <- get(nm, envir = ns)
    orig <- s7_original(g)
    for (on in names(panel)) {
      expect_identical(run(g, panel[[on]]), run(orig, panel[[on]]),
                       info = paste0(nm, "(", on, ")"))
    }
  }
})

## @cvxpy NONE
test_that("non-S7 and missing arguments get S7's own errors", {
  g <- get("is_dcp", envir = ns)
  orig <- s7_original(g)
  msg <- function(expr) tryCatch({ expr; "no error" }, error = function(e) conditionMessage(e))
  expect_identical(msg(g(3)), msg(orig(3)))
  expect_identical(msg(g("a")), msg(orig("a")))
  expect_identical(msg(g()), msg(orig()))
})

## @cvxpy NONE
test_that("methods registered after load are seen, with no stale entries", {
  g <- get("is_dcp", envir = ns)
  Parent <- S7::new_class("FdParent", package = "cvxrfdtest")
  Child <- S7::new_class("FdChild", parent = Parent, package = "cvxrfdtest")
  Grand <- S7::new_class("FdGrand", parent = Child, package = "cvxrfdtest")
  kid <- Grand()
  S7::method(g, Parent) <- function(x, ...) "parent"
  expect_identical(get("is_dcp", envir = ns)(kid), "parent")
  S7::method(g, Child) <- function(x, ...) "child"
  expect_identical(get("is_dcp", envir = ns)(kid), "child")
  S7::method(g, Grand) <- function(x, ...) "grand"
  expect_identical(get("is_dcp", envir = ns)(kid), "grand")
})

## @cvxpy NONE
test_that("an error inside a method reports the generic's name", {
  g <- get("is_dcp", envir = ns)
  Boom <- S7::new_class("FdBoom", package = "cvxrfdtest")
  S7::method(g, Boom) <- function(x, ...) cli::cli_abort("boom")
  e <- tryCatch(get("is_dcp", envir = ns)(Boom()), error = function(e) e)
  expect_identical(conditionMessage(e), "boom")
  expect_identical(conditionCall(e)[[1L]], as.name("is_dcp"))
})

## @cvxpy NONE
test_that(".set_dispatch_bodies switches a generic each way, and again gives the same body", {
  set_bodies <- get(".set_dispatch_bodies", envir = ns)
  env <- new.env()
  assign("is_dcp", get("is_dcp", envir = ns), envir = env)
  ## Back to S7's body (what options(CVXR.fast_dispatch = FALSE) does at load).
  expect_identical(set_bodies(env, "is_dcp", fast = FALSE), 1L)
  expect_identical(body(env$is_dcp), quote(S7::S7_dispatch()))
  expect_true(inherits(env$is_dcp, "S7_generic"))
  ## And fast again; a second pass gives the same body.
  expect_identical(set_bodies(env, "is_dcp", fast = TRUE), 1L)
  fast_body <- body(env$is_dcp)
  expect_true(".cls" %in% all.names(fast_body))
  set_bodies(env, "is_dcp", fast = TRUE)
  expect_identical(body(env$is_dcp), fast_body)
  expect_true(inherits(env$is_dcp, "S7_generic"))
  expect_identical(attr(env$is_dcp, "methods"), attr(get("is_dcp", envir = ns), "methods"))
})

## @cvxpy NONE
test_that("a generic written with braces and kept source gets the fast body", {
  ## R_KEEP_PKG_SOURCE=yes (GitHub CI) gives a `{ S7_dispatch() }` body source
  ## references; the generic must get the fast body all the same.
  set_bodies <- get(".set_dispatch_bodies", envir = ns)
  env <- new.env()
  env$fd_srcref <- eval(parse(keep.source = TRUE, text = paste(
    'S7::new_generic("fd_srcref", "x", function(x, ...) {',
    '  S7::S7_dispatch()',
    '})', sep = "\n")))
  expect_false(is.null(attr(body(env$fd_srcref), "srcref")))
  Fd <- S7::new_class("FdSrcref", package = "cvxrfdtest")
  S7::method(env$fd_srcref, Fd) <- function(x, ...) "found"
  expect_identical(set_bodies(env, "fd_srcref", fast = TRUE), 1L)
  expect_true(".cls" %in% all.names(body(env$fd_srcref)))
  expect_null(attr(env$fd_srcref, "srcref"))
  expect_identical(env$fd_srcref(Fd()), "found")
})

## @cvxpy NONE
test_that("a generic that cannot take the fast body stops with an error naming it", {
  set_bodies <- get(".set_dispatch_bodies", envir = ns)
  env <- new.env()
  env$fd_two_args <- S7::new_generic("fd_two_args", c("x", "y"))
  expect_error(set_bodies(env, "fd_two_args", fast = TRUE),
               "fd_two_args.*cannot take CVXR's fast dispatch body")
})

## @cvxpy NONE
test_that("the body's table is the generic's `methods` environment after lazy loading", {
  ## The fast body holds the table as a constant; lazy loading must keep it
  ## the same environment as the attribute that method<- writes to.
  for (nm in gen_names) {
    g <- get(nm, envir = ns)
    tbl_in_body <- local({
      found <- NULL
      walk <- function(e) {
        if (is.environment(e)) found <<- e
        else if (is.call(e)) for (a in as.list(e)) walk(a)
      }
      walk(body(g))
      found
    })
    expect_true(identical(tbl_in_body, attr(g, "methods")), info = nm)
  }
})
