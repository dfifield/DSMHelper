# Common aerial left truncation (apply.aerial.left.trunc) and the watched-width
# histogram scaling of ddf.season.fit() / draw.ddf.season.fit(), DSMHelper
# 0.71.0 (Atlantic-DSM #240).

# Simulated binned aerial data: two observers with blinds of 28 m and 65 m,
# ECSAS aerial bins, and the bin holding a blind starting at the blind
# (rounded to the metre, as ECSASconnect does).
sim.lt.data <- function(n.birds = 6000, sigma = 0.12, blinds = c(0.028, 0.065), seed = 1) {
  set.seed(seed)
  W <- 0.5
  edges <- c(0, 0.05, 0.1, 0.2, 0.3, 0.5)
  b <- rep(blinds, length.out = n.birds)
  x <- stats::runif(n.birds, 0, W)
  seen <- x >= b & stats::runif(n.birds) < exp(-x^2 / (2 * sigma^2))
  x <- x[seen]; b <- b[seen]
  k <- findInterval(x, edges, rightmost.closed = TRUE)
  lo <- edges[k]; hi <- edges[k + 1]
  lo <- ifelse(b > lo & b < hi, round(b * 1000) / 1000, lo)
  data.frame(object = seq_along(x), size = 1, distbegin = lo, distend = hi,
             left_trunc = b)
}

fit.lt <- function(d) {
  suppressMessages(suppressWarnings(
    Distance::ds(d, key = "hn", adjustment = NULL, quiet = TRUE,
                 truncation = list(left = min(d$distbegin), right = 0.5))))
}

test_that("apply.aerial.left.trunc restores bin starts, drops inner bins, sets the start", {
  d <- data.frame(distbegin  = c(0,    0.028, 0.035,  0.05,  0.065, 0.1,    0.3),
                  distend    = c(0.05, 0.05,  0.05,   0.1,   0.1,   0.2,    0.5),
                  left_trunc = c(0,    0.028, 0.0353, 0.028, 0.065, 0.0456, 0.065))
  out <- suppressMessages(apply.aerial.left.trunc(d, 0.05))
  # the three sightings in bins ending at 50 m are dropped
  expect_equal(nrow(out), 4)
  # 65-100 m is back to its survey bin, 50-100 m; the others are unchanged
  expect_equal(out$distbegin, c(0.05, 0.05, 0.1, 0.3))
  expect_equal(out$distend, c(0.1, 0.1, 0.2, 0.5))
  # every range now starts at 50 m, whatever the recorded blind
  expect_true(all(out$left_trunc == 0.05))
  # a distance column follows the restored bin: the midpoint, as
  # check.distdata.cols() requires (0.71.1)
  d$distance <- (d$distbegin + d$distend) / 2
  out2 <- suppressMessages(apply.aerial.left.trunc(d, 0.05))
  expect_equal(out2$distance, (out2$distbegin + out2$distend) / 2)
  expect_no_error(suppressMessages(check.distdata.cols(out2)))
  d$distance <- NULL
  # NA leaves the data alone (SubProjects without the setting)
  expect_identical(apply.aerial.left.trunc(d, NA_real_), d)
  # a no-bin sighting (0-500 m) is dropped, not stopped on (0.72.1)
  nb <- rbind(d, data.frame(distbegin = 0, distend = 0.5, left_trunc = 0.035))
  expect_equal(nrow(suppressMessages(apply.aerial.left.trunc(nb, 0.05))), 4)
  # a truncation inside a bin cannot be applied
  expect_error(apply.aerial.left.trunc(d, 0.075), "straddling")
})

test_that("a 50 m left truncation recovers the simulated sigma after refit", {
  d <- sim.lt.data(n.birds = 20000, seed = 7)
  d50 <- suppressMessages(apply.aerial.left.trunc(d, 0.05))
  m <- refit.per.observer(fit.lt(d50))
  expect_true(isTRUE(attr(m, "per.observer")))
  expect_true(all(m$ddf$meta.data$int.range[, 1] == 0.05))
  sig <- exp(m$ddf$par[1])
  # simulated sigma 0.12 km; the 65 m observer's 50-65 m is treated as
  # watched, so allow a little bias
  expect_equal(unname(sig), 0.12, tolerance = 0.08)
})

test_that("ddf.season.fit reports the watched part of each bin", {
  d <- sim.lt.data(seed = 8)
  d$Season <- rep(c("Winter", "Spring"), length.out = nrow(d))
  m <- refit.per.observer(fit.lt(d))
  sf <- ddf.season.fit(m$ddf)
  expect_equal(dim(sf$watched), dim(sf$obs))
  # 0-50 m: the 28 m observer watched 22 m, the 65 m observer none of it;
  # 50-100 m: 50 m and 35 m. Averaged over each season's sightings, so
  # strictly between those bounds; the outer bins are watched in full.
  expect_true(all(sf$watched[, 1] > 0 & sf$watched[, 1] < 0.022 + 1e-9))
  expect_true(all(sf$watched[, 2] > 0.035 - 1e-9 & sf$watched[, 2] < 0.05))
  expect_equal(unname(sf$watched[, 3:5]),
               matrix(c(0.1, 0.1, 0.2), 2, 3, byrow = TRUE), tolerance = 1e-9)
  # drawing works with the new scaling
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  expect_silent(draw.ddf.season.fit(sf, main = "test"))
  grDevices::dev.off()
})

test_that("without per-observation ranges the watched width is the bin width", {
  d <- sim.lt.data(seed = 9)
  d$left_trunc <- NULL
  m <- fit.lt(d)
  sf <- ddf.season.fit(m$ddf)
  expect_equal(unname(sf$watched[1, ]), diff(sf$breaks), tolerance = 1e-9)
})
