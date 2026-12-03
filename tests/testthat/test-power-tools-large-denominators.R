## max_denom and the denominators of power_tools have no size limit, as
## upstream's Python ints (power_tools.py:152-175, 178-202, 384-410, 413-436,
## 492-512). Before 1.9.3.9133, CVXR converted them to 32-bit R integers, and
## max_denom above 2^30 failed with "missing value where TRUE/FALSE needed".

## @cvxpy NONE
test_that("next_pow2 and is_power2 are exact past R's integer range", {
  expect_equal(next_pow2(2^30 + 1), 2^31)
  expect_equal(next_pow2(2^31), 2^31)
  expect_equal(next_pow2(2^53 - 1), 2^53)
  expect_equal(next_pow2(4.5), 8)  # int(4.5).bit_length(), as upstream
  expect_true(next_pow2(as.bigz(2)^70 + 1) == as.bigz(2)^71)
  expect_true(is_power2(2^31))
  expect_true(is_power2(2^60))
  expect_false(is_power2(2^31 - 1))
  expect_false(is_power2(2^53 + 2))
  expect_false(is_power2(Inf))
  expect_true(is_power2(as.bigz(2)^80))
  expect_false(is_power2(as.bigz(2)^80 + 2))
  expect_true(is_dyad(as.bigq(1, as.bigz(2)^40)))
  expect_false(is_dyad(as.bigq(1, 3 * as.bigz(2)^40)))
})

## @cvxpy NONE
test_that("fracify takes max_denom past 2^30", {
  p <- c(0.2, 0.3, 0.5) + c(1e-10, 0, -1e-10)
  for (md in c(2^30 + 1, 2^31, 2^40, 2^60)) {
    fr <- fracify(p, max_denom = md)
    expect_true(is_weight(fr$w))
    expect_true(is_dyad_weight(fr$w_dyad))
    expect_true(max(denominator(fr$w_dyad)) <= next_pow2(md))
    expect_lt(approx_error(p, fr$w), 1e-9)
  }
  expect_error(fracify(p, max_denom = 2.5), "max_denom")
  expect_error(fracify(p, max_denom = Inf), "max_denom")
})

## @cvxpy NONE
test_that("geo_mean, power and p_norm solve with max_denom past 2^30", {
  x <- Variable(3)
  p <- c(0.2, 0.3, 0.5) + c(1e-10, 0, -1e-10)
  g <- geo_mean(x, p, max_denom = 2^40)
  expect_equal(g@max_denom, 2^40)
  expect_warning(val <- psolve(Problem(Maximize(g), list(sum(x) <= 3)), solver = "CLARABEL"),
                 "is being approximated")
  w <- as.numeric(g@w)
  expect_equal(val, 3 * prod(w^w), tolerance = 1e-6)

  pw <- power(x, 0.3 + 1e-10, max_denom = 2^31)
  expect_equal(pw@max_denom, 2^31)
  expect_warning(val <- psolve(Problem(Maximize(sum(pw)), list(sum(x) <= 3)), solver = "CLARABEL"),
                 "is being approximated")
  expect_equal(val, 3, tolerance = 1e-6)

  pn <- p_norm(x, 3.5 + 1e-10, max_denom = 2^40)
  expect_equal(pn@max_denom, 2^40)
  expect_warning(val <- psolve(Problem(Minimize(pn), list(sum(x) >= 3)), solver = "CLARABEL"),
                 "is being approximated")
  expect_equal(val, 3^(1 / pn@p), tolerance = 1e-6)
})
