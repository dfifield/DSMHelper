# Right truncation of ECSAS aerial detection functions (Atlantic-DSM #240):
# drop.beyond.aerial.trunc() and a per-observer refit at 0.3 km.
# Uses sim.blind.data() from test-per-observer.R (testthat sources every test
# file's helpers in the same environment only for helper-*.R files, so the
# simulator is repeated here in short form).

sim.trunc.data <- function(n.birds = 6000, sigma = 0.12, blinds = c(0.028, 0.0456), seed = 2) {
  set.seed(seed)
  edges <- c(0, 0.05, 0.1, 0.2, 0.3, 0.5)
  b <- rep(blinds, length.out = n.birds)
  x <- stats::runif(n.birds, 0, 0.5)
  seen <- x >= b & stats::runif(n.birds) < exp(-x^2 / (2 * sigma^2))
  x <- x[seen]; b <- b[seen]
  k <- findInterval(x, edges, rightmost.closed = TRUE)
  lo <- edges[k]; hi <- edges[k + 1]
  lo <- ifelse(b > lo & b < hi, round(b * 1000) / 1000, lo)
  data.frame(object = seq_along(x), size = 1, distbegin = lo, distend = hi, left_trunc = b)
}

test_that("drop.beyond.aerial.trunc drops bins at or beyond the truncation", {
  d <- data.frame(object = 1:5, distbegin = c(0, 0.1, 0.2, 0.3, NA),
                  distend = c(0.05, 0.2, 0.3, 0.5, NA))
  out <- suppressMessages(drop.beyond.aerial.trunc(d, 0.3, "test"))
  expect_identical(out$object, c(1L, 2L, 3L, 5L))   # 0.3-0.5 gone, NA kept
  expect_message(drop.beyond.aerial.trunc(d, 0.3, "test"), "dropping 1")
  # nothing beyond 0.5: unchanged, no message
  expect_identical(drop.beyond.aerial.trunc(d, 0.5, "test"), d)
  # data without bin edges is returned as is
  expect_identical(drop.beyond.aerial.trunc(d[, "object", drop = FALSE], 0.3), d[, "object", drop = FALSE])
})

test_that("drop.beyond.aerial.trunc refuses a bin straddling the truncation", {
  d <- data.frame(object = 1, distbegin = 0.2, distend = 0.5)
  expect_error(drop.beyond.aerial.trunc(d, 0.3, "test"), "straddling")
})

test_that("a per-observer refit at 0.3 km recovers the detection curve", {
  d <- suppressMessages(drop.beyond.aerial.trunc(sim.trunc.data(), 0.3))
  expect_true(all(d$distend <= 0.3 + 1e-9))
  m <- suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.3))))
  r <- refit.per.observer(m)
  expect_equal(r$ddf$meta.data$width, 0.3)
  expect_true(all(r$ddf$meta.data$int.range[, 2] == 0.3))
  # the simulated sigma is 0.12 km
  expect_equal(unname(exp(r$ddf$par)), 0.12, tolerance = 0.1)
  # p is a share of the 0.3 km strip: integral from the blind to 0.3, over 0.3
  sig <- exp(r$ddf$par); lo <- r$ddf$meta.data$int.range[, 1]
  I <- sqrt(2 * pi) * sig * (stats::pnorm(0.3 / sig) - stats::pnorm(lo / sig))
  expect_equal(unname(r$ddf$fitted), unname(I / 0.3), tolerance = 1e-4)
})
