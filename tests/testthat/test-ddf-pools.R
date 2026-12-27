# Detection-function pooling (DSMHelper 0.65.0, Atlantic-DSM #207 and #234):
# apply.ddf.pools() writes a SubProject's DDF_POOLS table into its ddf specs,
# and do.det.fcn.spec() fits a pooled spec to both behaviours and/or borrowed
# species groups, with behaviour/spgrp as candidate covariates.

# A minimal df.mod.list: two groups, the four distance specs plus one strip spec.
make.dml <- function() {
  specs <- list(ECSAS_Ship_W_D = list(strip = FALSE), ECSAS_Ship_F_D = list(strip = FALSE),
                ECSAS_Aerial_W_D = list(strip = FALSE), ECSAS_Aerial_F_D = list(strip = FALSE),
                ECSAS_Aerial_W_N = list(strip = TRUE))
  list(COEI = specs, LTDU = specs)
}

test_that("apply.ddf.pools() sets both behaviours' distance specs and nothing else", {
  pools <- tibble::tribble(~species, ~survey, ~pool_behaviour, ~borrow_from,
                           "LTDU", "Aerial", TRUE, "COEI")
  out <- apply.ddf.pools(make.dml(), pools)
  for (nm in c("ECSAS_Aerial_W_D", "ECSAS_Aerial_F_D")) {
    expect_true(out$LTDU[[nm]]$pool.behav)
    expect_identical(out$LTDU[[nm]]$pool.groups, "COEI")
  }
  # Ship specs, the strip spec and the other group stay unpooled, with the
  # fields present (pool.groups is a NULL element, not missing).
  expect_false(out$LTDU$ECSAS_Ship_W_D$pool.behav)
  expect_true("pool.groups" %in% names(out$LTDU$ECSAS_Ship_W_D))
  expect_null(out$LTDU$ECSAS_Ship_W_D$pool.groups)
  expect_false(out$LTDU$ECSAS_Aerial_W_N$pool.behav)
  expect_false(out$COEI$ECSAS_Aerial_W_D$pool.behav)
})

test_that("apply.ddf.pools() handles NA borrow_from and an empty table", {
  pools <- tibble::tribble(~species, ~survey, ~pool_behaviour, ~borrow_from,
                           "COEI", "Aerial", TRUE, NA_character_)
  out <- apply.ddf.pools(make.dml(), pools)
  expect_true(out$COEI$ECSAS_Aerial_F_D$pool.behav)
  expect_null(out$COEI$ECSAS_Aerial_F_D$pool.groups)
  empty <- pools[0, ]
  out0 <- apply.ddf.pools(make.dml(), empty)
  expect_false(any(unlist(purrr::map(out0, ~ purrr::map_lgl(.x, "pool.behav")))))
})

test_that("apply.ddf.pools() refuses unknown groups and duplicate rows", {
  bad <- tibble::tribble(~species, ~survey, ~pool_behaviour, ~borrow_from,
                         "LTDU", "Aerial", TRUE, "COEI, SCOT")
  expect_error(apply.ddf.pools(make.dml(), bad), "unknown group\\(s\\): SCOT")
  bad2 <- tibble::tribble(~species, ~survey, ~pool_behaviour, ~borrow_from,
                          "DOVE", "Aerial", TRUE, NA)
  expect_error(apply.ddf.pools(make.dml(), bad2), "'DOVE' is not in the ddf spec list")
  dup <- tibble::tribble(~species, ~survey, ~pool_behaviour, ~borrow_from,
                         "LTDU", "Aerial", TRUE, NA, "LTDU", "Aerial", FALSE, NA)
  expect_error(apply.ddf.pools(make.dml(), dup), "duplicate")
})

test_that("do.det.fcn.spec() counts the whole pool and adds the covariate groups", {
  d <- withr::local_tempdir()
  # Project globals do.det.fcn.spec() reads, set for the test and restored after.
  seas <- list(Spring = c(from = 401, to = 531), Summer = c(from = 601, to = 831),
               Fall = c(from = 901, to = 1130), Winter = c(from = 1201, to = 331))
  g <- list(ResultsDir = d, spec.grps = list(COEI = "COEI", LTDU = "LTDU"),
            seasons = list(COEI = seas, LTDU = seas),
            ddftype_levels = c("SWD", "SFD", "AWD", "AFD", "SWN", "SFN", "AWN", "AFN"))
  old <- mget(names(g), envir = globalenv(), ifnotfound = list(NULL))
  list2env(g, envir = globalenv())
  withr::defer(for (nm in names(g)) {
    if (is.null(old[[nm]])) rm(list = nm, envir = globalenv()) else assign(nm, old[[nm]], envir = globalenv())
  })

  # LTDU: 2 water + 1 flying aerial; COEI: 3 water aerial; plus a ship LTDU
  # sighting the survey filter must drop.
  dd <- data.frame(SurveyType = c(rep("Aerial", 6), "Ship"),
                   FlySwim = c("W", "W", "F", "W", "W", "W", "W"),
                   Alpha = c("LTDU", "LTDU", "LTDU", "COEI", "COEI", "COEI", "LTDU"),
                   DistType = "Perp.", distance = 0.1,
                   Date = as.Date("2020-01-15"))
  base <- list(remove.fishing = NA, candidate.covars = list("Season"))

  # Unpooled: LTDU aerial water alone has 2 sightings.
  suppressMessages(capture.output(
    do.det.fcn.spec(base, "ECSAS_Aerial_W_D", "LTDU", dd, do.final.only = FALSE, rerun = FALSE,
                    parallel = FALSE, nCores = 1, do.eda = FALSE, min.n = 20)))
  expect_identical(ddf.too.few(d, "LTDU", "Aerial_W_D"), 2L)

  # Pooled behaviours and borrowed COEI: 2 + 1 + 3 = 6 sightings.
  pooled <- c(base, list(pool.behav = TRUE, pool.groups = "COEI"))
  suppressMessages(capture.output(
    out <- do.det.fcn.spec(pooled, "ECSAS_Aerial_W_D", "LTDU", dd, do.final.only = FALSE,
                           rerun = FALSE, parallel = FALSE, nCores = 1, do.eda = FALSE, min.n = 20)))
  expect_identical(ddf.too.few(d, "LTDU", "Aerial_W_D"), 6L)
  expect_identical(out$candidate.covars, list("Season", "behaviour", "spgrp"))

  # Borrowing only: the pool holds one behaviour of LTDU plus COEI's water
  # sightings, so behaviour is not offered (no pool.behav) but spgrp is.
  borrow <- c(base, list(pool.behav = FALSE, pool.groups = "COEI"))
  suppressMessages(capture.output(
    out2 <- do.det.fcn.spec(borrow, "ECSAS_Aerial_W_D", "LTDU", dd, do.final.only = FALSE,
                            rerun = FALSE, parallel = FALSE, nCores = 1, do.eda = FALSE, min.n = 20)))
  expect_identical(ddf.too.few(d, "LTDU", "Aerial_W_D"), 5L)
  expect_identical(out2$candidate.covars, list("Season", "spgrp"))

  # A pooled strip (_N) spec pools nothing: no marker is written for _N, and
  # the candidate list is unchanged.
  suppressMessages(capture.output(
    out3 <- do.det.fcn.spec(pooled, "ECSAS_Aerial_W_N", "LTDU",
                            transform(dd, DistType = "None", distance = NA, DistanceCode = "A",
                                      TransFarEdge = 300),
                            do.final.only = FALSE, rerun = FALSE, parallel = FALSE, nCores = 1,
                            do.eda = FALSE, min.n = 20)))
  expect_identical(out3$candidate.covars, list("Season"))
})

# Shared pooled fits (0.66.0): the W and F specs of a pool.behav survey type
# are fitted once. On PlacBay Gulls aerial, fitting them separately gave the
# same model AIC 177.7 in one spec and 184.9 in the other.

test_that("ddf.pool.followers() pairs pooled W/F specs and nothing else", {
  specs <- list(ECSAS_Ship_W_D   = list(pool.behav = FALSE),
                ECSAS_Ship_F_D   = list(pool.behav = FALSE),
                ECSAS_Aerial_W_D = list(pool.behav = TRUE, pool.groups = "COEI"),
                ECSAS_Aerial_F_D = list(pool.behav = TRUE, pool.groups = "COEI"),
                ECSAS_Aerial_W_N = list(pool.behav = TRUE))
  # The first of the pair in list order is home; the _N strip never pairs.
  expect_identical(ddf.pool.followers(specs), c(ECSAS_Aerial_F_D = "ECSAS_Aerial_W_D"))
  # Different borrowed groups are different pools, so nothing is shared.
  specs$ECSAS_Aerial_F_D$pool.groups <- NULL
  expect_length(ddf.pool.followers(specs), 0)
  # Borrowing without pool.behav shares nothing either: each behaviour is
  # fitted to its own sightings plus the borrowed group's.
  specs2 <- list(ECSAS_Aerial_W_D = list(pool.behav = FALSE, pool.groups = "COEI"),
                 ECSAS_Aerial_F_D = list(pool.behav = FALSE, pool.groups = "COEI"))
  expect_length(ddf.pool.followers(specs2), 0)
})

test_that("check.pooled.choices() refuses different final models for a pair", {
  a <- list(strip = FALSE, final.key = "hr", final.formula = ~behaviour, final.adj = NULL)
  specs <- list(ECSAS_Aerial_W_D = a, ECSAS_Aerial_F_D = a)
  fol <- c(ECSAS_Aerial_F_D = "ECSAS_Aerial_W_D")
  expect_true(check.pooled.choices(specs, fol, "Gulls"))
  specs$ECSAS_Aerial_F_D$final.formula <- ~1
  expect_error(check.pooled.choices(specs, fol, "Gulls"), "must choose the same model")
  specs$ECSAS_Aerial_F_D <- list(strip = TRUE)
  expect_error(check.pooled.choices(specs, fol, "Gulls"), "'strip'")
})

test_that("copy.pooled.candidates() replaces the follower's folder with the home's", {
  d <- withr::local_tempdir()
  from <- file.path(d, "home"); to <- file.path(d, "follower")
  dir.create(from); dir.create(to)
  writeLines("a", file.path(from, "AIC_177.671_hr.behaviour.txt"))
  writeLines("b", file.path(from, "failed_model_hr.size.txt"))
  # A stale, separately fitted result in the follower's folder must go.
  writeLines("old", file.path(to, "AIC_184.864_hr.behaviour.txt"))
  suppressMessages(n <- copy.pooled.candidates(from, to, home = "ECSAS_Aerial_W_D"))
  expect_identical(n, 2L)
  expect_setequal(list.files(to), c("AIC_177.671_hr.behaviour.txt",
                                    "failed_model_hr.size.txt", "pooled_with.txt"))
  expect_match(readLines(file.path(to, "pooled_with.txt"))[1], "ECSAS_Aerial_W_D")
  expect_error(copy.pooled.candidates(file.path(d, "nope"), to, "x"), "doesn't exist")
})

test_that("ddf.spec.folder() builds the usual candidate folder name", {
  old <- if (exists("ResultsDir", envir = globalenv())) get("ResultsDir", envir = globalenv()) else NULL
  assign("ResultsDir", "R", envir = globalenv())
  withr::defer(if (is.null(old)) rm("ResultsDir", envir = globalenv()) else assign("ResultsDir", old, envir = globalenv()))
  expect_identical(ddf.spec.folder("Gulls", "ECSAS_Aerial_W_D"),
                   file.path("R", "Gulls", "DF Summaries_ECSAS_Aerial_W_D"))
})
