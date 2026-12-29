# Per-observer left truncation for aerial blind strips (Atlantic-DSM #240).
#
# Simulated binned aerial data with known blinds: two "observers" whose views
# start at 28 m and 46 m, ECSAS aerial bins (0-50, 50-100, 100-200, 200-300,
# 300-500 m), each first bin starting at its observer's blind, rounded to the
# metre as ECSASconnect does.

sim.blind.data <- function(n.birds = 6000, sigma = 0.12, blinds = c(0.028, 0.0456), seed = 1) {
  set.seed(seed)
  W <- 0.5
  edges <- c(0, 0.05, 0.1, 0.2, 0.3, 0.5)
  b <- rep(blinds, length.out = n.birds)          # each bird's observer's blind
  x <- stats::runif(n.birds, 0, W)
  seen <- x >= b & stats::runif(n.birds) < exp(-x^2 / (2 * sigma^2))
  x <- x[seen]; b <- b[seen]
  k <- findInterval(x, edges, rightmost.closed = TRUE)
  lo <- edges[k]; hi <- edges[k + 1]
  lo <- ifelse(b > lo & b < hi, round(b * 1000) / 1000, lo)
  data.frame(object = seq_along(x), size = 1, distbegin = lo, distend = hi,
             left_trunc = b)
}

fit.ds <- function(d, key = "hn") {
  suppressMessages(suppressWarnings(
    Distance::ds(d, key = key, adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
}

test_that("refit.per.observer leaves data without blind widths alone", {
  d <- sim.blind.data()
  d$left_trunc <- NULL
  m <- fit.ds(d)
  expect_identical(refit.per.observer(m), m)
  d$left_trunc <- NA_real_
  m <- fit.ds(d)
  expect_identical(refit.per.observer(m), m)
})

test_that("refit.per.observer matches the per-observer likelihood and p", {
  d <- sim.blind.data()
  m <- refit.per.observer(fit.ds(d))
  expect_true(attr(m, "per.observer"))
  expect_true(attr(m, "monotone"))
  expect_null(m$dht)
  # each range starts at min(blind, bin start): the rounding never puts the
  # range inside the bin
  dat <- m$ddf$data
  lo <- pmin(dat$left_trunc, dat$distbegin)
  expect_equal(unname(m$ddf$meta.data$int.range[, 1]), lo)
  # log-likelihood by hand: sum of log(integral over bin / integral over range)
  sig <- exp(m$ddf$par)
  g <- function(x) exp(-x^2 / (2 * sig^2))
  I <- function(a, z) stats::integrate(g, a, z)$value
  ll <- sum(mapply(function(a, z, l) log(I(a, z) / I(l, 0.5)), dat$distbegin, dat$distend, lo))
  expect_equal(m$ddf$lnl, ll, tolerance = 1e-4)
  # p_i is a share of the FULL strip: integral from the blind to w, over w
  i <- which.max(lo)
  expect_equal(unname(m$ddf$fitted[i]), I(lo[i], 0.5) / 0.5, tolerance = 1e-4)
})

test_that("per-observer refit recovers the simulated sigma and abundance", {
  d <- sim.blind.data(n.birds = 20000, seed = 2)
  m1 <- refit.per.observer(fit.ds(d))
  expect_equal(unname(exp(m1$ddf$par)), 0.12, tolerance = 0.06)
  # p_i is on the full-strip scale, so sum(1 / p_i) estimates every bird in
  # the full 0-500 m strip, blind included: the simulated 20000.
  expect_equal(sum(1 / m1$ddf$fitted), 20000, tolerance = 0.05)
})

test_that("key + adjustment models refit without monotonicity constraints", {
  d <- sim.blind.data(seed = 3)
  m <- suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = "cos", nadj = 1, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
  r <- refit.per.observer(m)
  expect_false(is.null(r))
  expect_false(r$ddf$meta.data$mono)
  expect_true(attr(r, "monotone") %in% c(TRUE, FALSE))
})

test_that("ddf.season.fit uses each observer's range and the survey's own bins", {
  d <- sim.blind.data(seed = 4)
  d$Season <- rep(c("Winter", "Spring"), length.out = nrow(d))
  m <- refit.per.observer(fit.ds(d))
  sf <- ddf.season.fit(m$ddf)
  expect_equal(sf$breaks, c(0, 0.05, 0.1, 0.2, 0.3, 0.5))
  # expected counts sum to observed per season, and HT p matches fitted()
  expect_equal(rowSums(sf$expected), rowSums(sf$obs), tolerance = 1e-6)
  all.p <- nrow(d) / sum(1 / m$ddf$fitted)
  sw <- d$Season == "Winter"
  expect_equal(unname(sf$p["Winter"]), sum(sw) / sum(1 / m$ddf$fitted[sw]), tolerance = 1e-6)
  expect_true(all.p > 0 && all.p < 1)
})

test_that("create.strip.ddf gives an aerial strip sighting p = (w - blind) / w", {
  assign("ecsas.air.right.trunc", 0.5, envir = globalenv())
  on.exit(rm("ecsas.air.right.trunc", envir = globalenv()))
  d <- sim.blind.data(n.birds = 200, seed = 5)
  s <- create.strip.ddf(d, "ECSAS", "Aerial")
  expect_equal(unname(s$fitted), (0.5 - pmin(d$left_trunc, d$distbegin)) / 0.5)
  expect_identical(names(s$fitted), as.character(d$object))
  # without blind widths p stays 1
  d$left_trunc <- NULL
  expect_true(all(create.strip.ddf(d, "ECSAS", "Aerial")$fitted == 1))
})
