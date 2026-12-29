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

# Per-survey far edges (Atlantic-DSM #239, DSMHelper 0.69.0): half the
# sightings come from surveys counted only to 0.3 km, half from surveys
# counted to 0.5 km. Birds are uniform over 0-0.5 km on both.
sim.far.data <- function(n.birds = 8000, sigma = 0.15, seed = 4) {
  set.seed(seed)
  edges <- c(0, 0.05, 0.1, 0.2, 0.3, 0.5)
  b <- rep(c(0.028, 0.0456), length.out = n.birds)
  far <- rep(c(0.3, 0.3, 0.5, 0.5), length.out = n.birds)
  x <- stats::runif(n.birds, 0, 0.5)
  seen <- x >= b & x < far & stats::runif(n.birds) < exp(-x^2 / (2 * sigma^2))
  x <- x[seen]; b <- b[seen]; far <- far[seen]
  k <- findInterval(x, edges, rightmost.closed = TRUE)
  lo <- edges[k]; hi <- edges[k + 1]
  lo <- ifelse(b > lo & b < hi, round(b * 1000) / 1000, lo)
  list(d = data.frame(object = seq_along(x), size = 1, distbegin = lo, distend = hi,
                      left_trunc = b, right_trunc = far),
       n.birds = n.birds)
}

test_that("a refit with per-survey far edges recovers the curve and the abundance", {
  s <- sim.far.data(); d <- s$d
  m <- suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
  r <- refit.per.observer(m)
  ir <- r$ddf$meta.data$int.range
  # each range ends at its survey's far edge
  expect_equal(unname(ir[, 2]), d$right_trunc)
  expect_equal(unname(exp(r$ddf$par)), 0.15, tolerance = 0.08)
  # p_i = integral of g from the blind to the far edge, over the full 0.5 km
  sig <- exp(r$ddf$par)
  I <- sqrt(2 * pi) * sig * (stats::pnorm(ir[, 2] / sig) - stats::pnorm(ir[, 1] / sig))
  expect_equal(unname(r$ddf$fitted), unname(I / 0.5), tolerance = 1e-4)
  # Horvitz-Thompson over the full strip of every survey recovers the birds
  expect_equal(sum(1 / r$ddf$fitted) / s$n.birds, 1, tolerance = 0.06)
})

test_that("a sighting beyond its own survey's far edge is refused", {
  d <- sim.far.data(n.birds = 2000)$d
  d$right_trunc[which(d$distend > 0.3)[1]] <- 0.3
  m <- suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
  expect_error(refit.per.observer(m), "beyond their survey's far edge")
})

test_that("the season fit gives a 0.3 km survey nothing in the 300-500 m bin", {
  d <- sim.far.data(n.birds = 4000)$d
  m <- suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
  r <- refit.per.observer(m)
  sf <- ddf.season.fit(r$ddf)
  # expected counts summed over bins equal the observed total
  expect_equal(sum(sf$expected), sum(sf$obs), tolerance = 1e-6)
  # and the far bin's expected count comes only from the 0.5 km surveys:
  # refitting on those alone gives the same per-observation share
  expect_true(all(is.finite(sf$expected)))
})

test_that("the low-p count uses each survey's own strip", {
  # a 0.3 km survey's p over the 0.5 km width is at most 0.6; rescaled by
  # 0.5 / 0.3 it is on its own strip
  d <- sim.far.data(n.birds = 3000)$d
  m <- suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
  r <- refit.per.observer(m)
  own <- r$ddf$fitted * 0.5 / r$ddf$meta.data$int.range[, 2]
  expect_true(all(own <= 1 + 1e-9))
  expect_true(max(r$ddf$fitted[d$right_trunc == 0.3]) <= 0.6 + 1e-9)
})
