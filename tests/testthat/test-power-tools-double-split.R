## Guard for ADR D_PERF.16 (registry row D_PERF.16). decompose() splits on
## doubles when every denominator is at most 2^50 and converts the tree back to
## bigq; it must return exactly the tree that the split on bigq returns. The
## reference is upstream's decompose (power_tools.py:613-634) on bigq tuples,
## with .split_dyad given bigq input.

exact_decompose_ref <- function(w_dyad) {
  keys <- list(); children <- list(); seen <- character()
  todo <- list(as.bigq(w_dyad)); i <- 1L
  while (i <= length(todo)) {
    tup <- todo[[i]]
    k <- paste(as.character(tup), collapse = ",")
    if (!(k %in% seen)) {
      seen <- c(seen, k)
      ch <- .split_dyad(tup)
      keys <- c(keys, list(tup)); children <- c(children, list(ch))
      if (length(ch) == 2L) todo <- c(todo, list(ch[[1L]], ch[[2L]]))
    }
    i <- i + 1L
  }
  list(keys = keys, children = children)
}

## @cvxpy NONE
test_that("decompose on doubles returns the tree of the bigq split", {
  cases <- list()
  for (sd in 101:103) {  # the geo_mean benchmark cell's weights
    set.seed(sd); cases[[length(cases) + 1L]] <- sample.int(4L, 30L, replace = TRUE)
  }
  set.seed(20261123)
  for (i in 1:25) cases[[length(cases) + 1L]] <- sample.int(20L, sample(2:25, 1L), replace = TRUE)
  for (i in 1:25) cases[[length(cases) + 1L]] <- runif(sample(2:20, 1L))
  for (a in cases) {
    wd <- dyad_completion(fracify(a)[[1L]])
    expect_identical(decompose(wd), exact_decompose_ref(wd))
  }
})

## @cvxpy NONE
test_that("decompose matches the bigq split on both sides of the 2^50 threshold", {
  for (K in c(49, 50, 51, 53)) {
    d <- as.bigz(2)^K
    w1 <- as.bigq(1, d)
    w3 <- c(as.bigq(1, d), as.bigq(3, d), as.bigq(5, d))
    for (wd in list(c(w1, 1 - w1), c(w3, 1 - sum(w3)))) {
      expect_true(is_dyad_weight(wd))
      expect_identical(decompose(wd), exact_decompose_ref(wd))
    }
  }
})
