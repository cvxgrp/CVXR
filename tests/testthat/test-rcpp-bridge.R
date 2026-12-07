## The R-to-C++ bridge, checked in R CMD check (ADR D_PERF.6; registry row
## D_PERF.6 in notes/audit/departures.tsv).
##
## A hot-path caller may call `.Call(`_CVXR_foo`, ...)` directly instead of the
## generated wrapper. `.Call` is positional and honors no defaults, so a wrong
## argument count is a wrong read, not an error. And copy_r_source.R numbers R/
## files by load order, so a later file that defines a wrapper's name shadows it
## and leaves the routine unreachable. scripts/validate_rcpp_bridge.R checks
## both, plus the `## wrapper:` comment at each direct call, from the sources;
## it runs at skill cvxr-precommit step 5. This file checks the first two from
## the INSTALLED namespace, so they run in every check. The comments cannot be
## checked here: they are not kept in the installed functions.

## Every closure CVXR defines: namespace functions and the methods of its S7
## generics (S7 keeps those in each generic's `methods` environment).
.bridge_closures <- function() {
  ns <- asNamespace("CVXR")
  out <- list()
  add_methods <- function(tab, where) {
    for (k in ls(tab, all.names = TRUE)) {
      m <- get(k, envir = tab)
      if (is.function(m)) out[[paste0(where, "/", k)]] <<- m
      else if (is.environment(m)) add_methods(m, paste0(where, "/", k))
    }
  }
  for (nm in ls(ns, all.names = TRUE)) {
    obj <- get(nm, envir = ns)
    if (inherits(obj, "S7_generic")) add_methods(attr(obj, "methods"), nm)
    else if (is.function(obj)) out[[nm]] <- obj
  }
  out
}

## Every `.Call` to a `_CVXR_` routine in `fn`'s body: routine and argument
## count (PACKAGE = excluded).
.bridge_call_sites <- function(fn) {
  sites <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    if (identical(e[[1L]], as.name(".Call")) && length(e) >= 2L) {
      raw <- e[[2L]]
      sym <- if (is.character(raw)) raw[[1L]]
             else if (is.name(raw)) as.character(raw) else NA_character_
      if (!is.na(sym) && startsWith(sym, "_CVXR_")) {
        nm <- names(e)
        keep <- rep(TRUE, length(e))
        keep[1:2] <- FALSE
        if (!is.null(nm)) keep[nm == "PACKAGE"] <- FALSE
        sites[[length(sites) + 1L]] <<- list(sym = sym, n = sum(keep))
      }
    }
    for (k in seq_along(e)[-1L]) {
      ## the empty symbol (the blank in `x[i, , drop = FALSE]`) errors on access
      tryCatch(walk(e[[k]]), error = function(err)
        if (!grepl("missing", conditionMessage(err))) stop(err))
    }
    invisible(NULL)
  }
  walk(body(fn))
  sites
}

.bridge_registered <- function() {
  reg <- getDLLRegisteredRoutines(getLoadedDLLs()[["CVXR"]])$.Call
  n <- vapply(reg, function(r) as.integer(r$numParameters), integer(1))
  names(n) <- vapply(reg, function(r) r$name, character(1))
  n
}

.bridge_all_sites <- function() {
  fns <- .bridge_closures()
  sites <- list()
  for (where in names(fns)) {
    for (s in .bridge_call_sites(fns[[where]])) {
      s$where <- where
      sites[[length(sites) + 1L]] <- s
    }
  }
  sites
}

## @cvxpy NONE
test_that("D_PERF.6: every .Call to a CVXR routine names a registered routine with its arity", {
  reg <- .bridge_registered()
  sites <- .bridge_all_sites()
  expect_gt(length(reg), 50L)               # guard the reading of the table
  expect_gte(length(sites), length(reg))    # guard the walk itself
  unknown <- Filter(function(s) !s$sym %in% names(reg), sites)
  expect_identical(vapply(unknown, function(s) paste(s$where, s$sym), ""), character(0))
  wrong <- Filter(function(s) s$sym %in% names(reg) && s$n != reg[[s$sym]], sites)
  expect_identical(
    vapply(wrong, function(s)
      sprintf("%s calls %s with %d argument(s); it takes %d",
              s$where, s$sym, s$n, reg[[s$sym]]), ""),
    character(0))
})

## Is `fn` shaped like a generated wrapper, and for which routine? A braced
## body of one statement, that statement a `.Call` (optionally inside
## `invisible()`) whose arguments are exactly the formals, in order. The same
## rule as wrapper_shape() in scripts/validate_rcpp_bridge.R.
.bridge_wrapper_of <- function(fn) {
  b <- body(fn)
  if (is.call(b) && identical(b[[1L]], as.name("{"))) {
    if (length(b) != 2L) return(NA_character_)
    b <- b[[2L]]
  }
  if (is.call(b) && identical(b[[1L]], as.name("invisible")) && length(b) == 2L)
    b <- b[[2L]]
  if (!is.call(b) || !identical(b[[1L]], as.name(".Call")) || length(b) < 2L)
    return(NA_character_)
  raw <- b[[2L]]
  sym <- if (is.character(raw)) raw[[1L]] else if (is.name(raw)) as.character(raw)
         else return(NA_character_)
  a <- as.list(b)[-(1:2)]
  an <- names(a)
  if (!is.null(an)) a <- a[an != "PACKAGE"]
  fm <- names(formals(fn))
  if (length(a) != length(fm)) return(NA_character_)
  ok <- vapply(seq_along(a), function(i)
    is.name(a[[i]]) && identical(as.character(a[[i]]), fm[[i]]), logical(1))
  if (all(ok)) sym else NA_character_
}

## @cvxpy NONE
test_that("D_PERF.6: every registered routine keeps a wrapper in the namespace (none shadowed)", {
  reg <- .bridge_registered()
  ns <- asNamespace("CVXR")
  wrapped <- character(0)
  for (nm in ls(ns, all.names = TRUE)) {
    obj <- get(nm, envir = ns)
    if (is.function(obj) && !inherits(obj, "S7_generic")) {
      s <- .bridge_wrapper_of(obj)
      if (!is.na(s)) wrapped <- c(wrapped, s)
    }
  }
  ## A wrapper redefined by a later file (copy_r_source.R numbers R/ files by
  ## load order) leaves its routine without one: how the native
  ## upper_tri_to_full sat unreachable from Phase 5b to 2026-08-14. (Seen
  ## failing with that redefinition made in a session.) Not caught here: a
  ## routine that ALSO has a hand-written function of wrapper shape, such as
  ## linop_new() for `_CVXR_LinOp__new`; the script catches that, because it
  ## reads the generated file lin_ops/RcppExports.R.
  expect_identical(setdiff(names(reg), wrapped), character(0))
  called <- unique(vapply(.bridge_all_sites(), function(s) s$sym, ""))
  expect_identical(setdiff(names(reg), called), character(0))
})
