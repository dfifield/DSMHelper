# Tests for month-by-month covariate prediction (Atlantic-DSM #200 Part 3,
# DSMHelper 0.64.0), all on synthetic data.

test_that("season.month.weights counts each month's days inside the season", {
  # Standard Winter, wrapping the year end: Nov 30, Dec 31, Jan 31, Feb 28, Mar 31.
  w <- season.month.weights(1101, 331)
  expect_equal(w$month, c(11L, 12L, 1L, 2L, 3L))
  expect_equal(w$days, c(30, 31, 31, 28, 31))
  expect_equal(sum(w$weight), 1)
  expect_equal(w$weight, w$days / 151)

  # Mid-month boundaries (#200 LHSP Winter): the first and last months count
  # only their days inside the season.
  w <- season.month.weights(1116, 415)
  expect_equal(w$month, c(11L, 12L, 1L, 2L, 3L, 4L))
  expect_equal(w$days, c(15, 31, 31, 28, 31, 15))

  # Ending on 29 February (#200 NOGA Winter) counts February's 28 days.
  w <- season.month.weights(1201, 229)
  expect_equal(w$days, c(31, 31, 28))

  # A season within one month.
  expect_equal(season.month.weights(610, 620)$days, 11)

  # Summer, whole months.
  expect_equal(season.month.weights(601, 831)$days, c(30, 31, 31))
})

test_that("season.month.weights refuses impossible dates", {
  expect_error(season.month.weights(431, 615), "valid")   # 31 April
  expect_error(season.month.weights(401, 230), "valid")   # 30 February
  expect_error(season.month.weights(620, 610))            # ends before it starts
})

# A small seasonal grid: 3 cells x 2 seasons (Summer 601-831, Winter
# 1116-215), each with monthly sst and sst.g columns, value and scaled (the
# scaled ones in create.seasonal.predgrid()'s renamed .sc spelling for sst and
# the grid's original _sc spelling for sst.g, so both are exercised). Month m's
# value is 100 * cell + m, so every value says where it came from.
make.grid <- function() {
  g <- data.frame(cell = rep(1:3, 2), Season = factor(rep(c("Summer", "Winter"), each = 3)),
                  area = rep(c(100, 80, 50), 2), sst = -1, sst.sc = -1, sst.g = -1, sst.g.sc = -1)
  for (m in 1:12) {
    g[[paste0("sst.", m)]] <- 100 * g$cell + m
    g[[paste0("sst.", m, ".sc")]] <- (100 * g$cell + m) / 1000
    g[[paste0("sst.g.", m)]] <- -(100 * g$cell + m)
    g[[paste0("sst.g.", m, "_sc")]] <- -(100 * g$cell + m) / 1000
  }
  g
}
spec <- list(Summer = c(from = 601, to = 831), Winter = c(from = 1116, to = 215))

test_that("monthly.mixture.rows writes one row per month at that month's covariates", {
  g <- make.grid()
  m <- monthly.mixture.rows(g, g$area, spec, c("sst", "sst.g"), group = g$cell)

  # Summer has 3 months, Winter 4 (Nov, Dec, Jan, Feb): 3 x 3 + 3 x 4 rows.
  expect_equal(nrow(m$df), 21)
  # The monthly columns are gone; the covariates the model uses remain.
  expect_false(any(grepl("^sst(\\.g)?\\.[0-9]+", names(m$df))))
  expect_true(all(c("sst", "sst.sc", "sst.g", "sst.g.sc", "cell", "Season", "area") %in% names(m$df)))

  # Every row's covariates are its own cell's values for one month of its
  # own season: decode the month from the value.
  month <- m$df$sst - 100 * m$df$cell
  expect_equal(m$df$cell, g$cell[m$source.row])
  expect_true(all(month[m$df$Season == "Summer"] %in% 6:8))
  expect_true(all(month[m$df$Season == "Winter"] %in% c(11, 12, 1, 2)))
  expect_equal(m$df$sst.sc, m$df$sst / 1000)
  expect_equal(m$df$sst.g, -m$df$sst)
  expect_equal(m$df$sst.g.sc, -m$df$sst / 1000)

  # Each row's offsets add back to its area, and each month's share is its
  # weight: Winter's November is 15 of 15 + 31 + 31 + 15 = 92 days.
  expect_equal(as.numeric(rowsum(m$off.set, m$source.row)), g$area)
  nov <- m$df$Season == "Winter" & month == 11 & m$df$cell == 1
  expect_equal(m$off.set[nov], 100 * 15 / 92)

  # Each month row inherits its row's group, and the levels are kept.
  expect_equal(as.integer(as.character(m$group)), g$cell[m$source.row])
  expect_equal(levels(m$group), c("1", "2", "3"))
})

test_that("summed month rows give the day-weighted mean of the monthly abundances", {
  # A log-linear model on scaled sst: N = area x exp(b0 + b1 sst.sc). The
  # month rows, predicted and summed per grid row, must equal the
  # day-weighted mean over the season's months of area x exp(f(month's sst)).
  b0 <- -2; b1 <- 3
  pred <- function(d, off) off * exp(b0 + b1 * d$sst.sc)
  g <- make.grid()
  m <- monthly.mixture.rows(g, g$area, spec, c("sst", "sst.g"))
  got <- rowsum(pred(m$df, m$off.set), m$source.row, reorder = TRUE)[, 1]
  want <- vapply(seq_len(nrow(g)), function(i) {
    s <- spec[[as.character(g$Season[i])]]
    w <- season.month.weights(s[["from"]], s[["to"]])
    sum(w$weight * g$area[i] * exp(b0 + b1 * (100 * g$cell[i] + w$month) / 1000))
  }, numeric(1))
  expect_equal(unname(got), want)
  # And it is not the prediction at the season-mean sst, which is lower by
  # Jensen's inequality (exp is convex).
  mean.sst <- vapply(seq_len(nrow(g)), function(i) {
    s <- spec[[as.character(g$Season[i])]]
    w <- season.month.weights(s[["from"]], s[["to"]])
    sum(w$weight * (100 * g$cell[i] + w$month) / 1000)
  }, numeric(1))
  expect_true(all(got > g$area * exp(b0 + b1 * mean.sst)))
})

test_that("monthly.mixture.rows says which column is missing", {
  g <- make.grid()
  g$sst.7 <- NULL
  expect_error(monthly.mixture.rows(g, g$area, spec, "sst"), "sst.7")
  expect_error(monthly.mixture.rows(make.grid(), make.grid()$area, spec["Summer"], "sst"), "Winter")
})

test_that("prediction.rows composes the months and the harbour mixture", {
  g <- make.grid()
  g$harbour.share <- rep(c(0, 0.25, 1), 2)
  # Stand-in models: model.uses.harbour() asks only for the formula, and
  # stats::formula() on a plain list returns its $formula.
  with.h <- structure(list(formula = y ~ harbour + sst.sc), class = "fake.model")
  no.h <- structure(list(formula = y ~ sst.sc), class = "fake.model")

  # Neither expansion: the grid's own rows.
  r0 <- prediction.rows(no.h, g, g$area)
  expect_equal(r0$source.row, seq_len(nrow(g)))
  expect_equal(r0$off.set, g$area)

  # Both: every month row of a partly-harbour cell (cell 2) gets a harbour
  # copy, so 21 month rows + 7 copies (cell 2 has 3 Summer + 4 Winter months).
  r <- prediction.rows(with.h, g, g$area, group = seq_len(nrow(g)), monthly = TRUE,
                       season.spec = spec, dyn.vars = c("sst", "sst.g"))
  expect_equal(nrow(r$df), 28)
  # source.row points back to the original grid rows, and the offsets of each
  # still add up to its area.
  expect_equal(r$df$cell, g$cell[r$source.row])
  expect_equal(as.numeric(rowsum(r$off.set, r$source.row)), g$area)
  expect_equal(as.integer(as.character(r$group)), r$source.row)

  # The prediction equals sum over months of weight x ((1 - s) N0 + s N1).
  b0 <- -1; b1 <- 2; b2 <- 3
  pred <- function(d, off) off * exp(b0 + b1 * d$harbour + b2 * d$sst.sc)
  got <- rowsum(pred(r$df, r$off.set), r$source.row, reorder = TRUE)[, 1]
  want <- vapply(seq_len(nrow(g)), function(i) {
    s <- spec[[as.character(g$Season[i])]]
    w <- season.month.weights(s[["from"]], s[["to"]])
    x <- (100 * g$cell[i] + w$month) / 1000
    sh <- g$harbour.share[i]
    sum(w$weight * g$area[i] * ((1 - sh) * exp(b0 + b2 * x) * (sh < 1) +
                                  (sh * (sh < 1) + (sh >= 1)) * exp(b0 + b1 + b2 * x)))
  }, numeric(1))
  expect_equal(unname(got), want)

  # monthly = TRUE without the season definitions is refused.
  expect_error(prediction.rows(no.h, g, g$area, monthly = TRUE), "season.spec")
})
