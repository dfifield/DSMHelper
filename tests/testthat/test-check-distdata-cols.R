# Tests for check.distdata.cols() and its helper distance.matches.midpoint()
# (DSMHelper 0.64.1, Atlantic-DSM #207). ECSASconnect stores aerial distances
# as bin midpoints rounded to the metre, so a left-truncated bin such as
# 0.035-0.050 km carries distance 0.043, not 0.0425.

test_that("an exact midpoint drops the distance column", {
  d <- data.frame(distance = c(0.025, 0.075), distbegin = c(0, 0.05), distend = c(0.05, 0.1))
  out <- suppressMessages(check.distdata.cols(d))
  expect_false("distance" %in% names(out))
  expect_true(all(c("distbegin", "distend") %in% names(out)))
})

test_that("a midpoint rounded to the metre is accepted", {
  # Rows seen on Placentia Bay: 35-50 m -> 43 m, 65-100 m -> 83 m, 28-50 m -> 39 m.
  d <- data.frame(distance  = c(0.043, 0.083, 0.039, 0.025),
                  distbegin = c(0.035, 0.065, 0.028, 0),
                  distend   = c(0.050, 0.100, 0.050, 0.05))
  out <- suppressMessages(check.distdata.cols(d))
  expect_false("distance" %in% names(out))
})

test_that("a gap larger than half a metre still stops", {
  d <- data.frame(distance = c(0.044, 0.075), distbegin = c(0.035, 0.05), distend = c(0.05, 0.1))
  expect_error(check.distdata.cols(d), "data\\$distance !=")
  # A tighter tolerance refuses the rounded midpoint.
  d2 <- data.frame(distance = 0.043, distbegin = 0.035, distend = 0.05)
  expect_error(check.distdata.cols(d2, tol = 1e-6), "data\\$distance !=")
})

test_that("a mismatched NA pattern still stops", {
  # Distance present where the bin is missing: not a rounding difference.
  d <- data.frame(distance = c(0.025, 0.2), distbegin = c(0, NA), distend = c(0.05, 0.3))
  expect_error(check.distdata.cols(d), "data\\$distance !=")
})

test_that("all-NA bins are dropped and distance kept", {
  d <- data.frame(distance = c(0.1, 0.2), distbegin = NA_real_, distend = NA_real_)
  out <- suppressMessages(check.distdata.cols(d))
  expect_equal(names(out), "distance")
})
