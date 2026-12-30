test_that("label parts invert create.model.name", {
  expect_equal(.review.label.parts("hn.cos"), list(key = "hn", formula = "~1", adj = "cos"))
  expect_equal(.review.label.parts("hr.hp")$adj, "herm")
  expect_equal(.review.label.parts("unif.sp")$adj, "poly")
  expect_equal(.review.label.parts("hr.Season.size"),
               list(key = "hr", formula = "~ Season + size", adj = NA_character_))
  expect_equal(.review.label.parts("hr"), list(key = "hr", formula = "~1", adj = NA_character_))
  for (lab in c("hn.cos", "hr.hp", "hr.Season.size", "hr.size", "hr")) {
    p <- .review.label.parts(lab)
    expect_equal(create.model.name(p$key, stats::as.formula(p$formula),
                                   if (is.na(p$adj)) NULL else p$adj), lab)
  }
})

test_that("ddf.choices.text aligns columns and round-trips through tribble()", {
  ch <- data.frame(species = c("BLKI", "Shearwaters"), ddftype = c("Ship_W_D", "Ship_F_D"),
                   key = c("hn", "strip"), formula = c("~1", "~ Season"),
                   adj = c("cos", "poly"), notes = c("say \"why\"", ""),
                   stringsAsFactors = FALSE)
  txt <- ddf.choices.text(ch)
  expect_equal(txt[1], "ddf.choices <- tribble(")
  expect_equal(txt[length(txt)], ")")
  env <- new.env()
  env$tribble <- tibble::tribble
  eval(parse(text = txt), envir = env)
  got <- as.data.frame(env$ddf.choices)
  expect_equal(got$key, c("hn", "strip"))
  expect_equal(got$formula, c("~1", "~1"))      # strip rows carry no model
  expect_true(is.na(got$adj[2]))
  expect_equal(got$notes[1], "say \"why\"")
  # every data line has the same column starts
  pos <- vapply(txt[2:4], function(l) as.integer(regexpr("~key|\"hn\"|\"strip\"", l)), 1L)
  expect_equal(length(unique(pos)), 1)
})

test_that("flag.ddf.candidates raises the checklist codes", {
  cands <- tibble::tibble(
    species = "BLKI", ddftype = "ECSAS_Ship_W_D",
    model = c("hr.cos", "hn.cos", "hn.Season", "hr.size"),
    key = c("hr", "hn", "hn", "hr"), formula = c("~1", "~1", "~ Season", "~ size"),
    adj = c("cos", "cos", NA, NA), failed = c(FALSE, FALSE, FALSE, TRUE),
    AIC = c(100, 100.5, 104, NA), delta_aic = c(0, 0.5, 4, NA),
    p = c(0.37, 0.30, 0.60, NA), gof_p = c(0.2, 0.01, NA, NA),
    chi_first_max = c(FALSE, TRUE, NA, NA), nadj = c(1L, 0L, NA, NA),
    opt_flag = c("", "AIC +5.0 at nadj 1", "", ""), n_par = c(3L, 2L, 4L, NA),
    mono = c(TRUE, FALSE, NA, NA), hr_spike = c(FALSE, FALSE, FALSE, NA),
    n_p_low = c(0L, 0L, 3L, NA), min_season_n = c(50L, 50L, 12L, NA), n = 300)
  ch <- data.frame(species = "BLKI", ddftype = "ECSAS_Ship_W_D", model = "hn.Season",
                   notes = "", stringsAsFactors = FALSE)
  fl <- flag.ddf.candidates(cands, ch)
  f <- setNames(fl$candidates$flags, fl$candidates$model)
  expect_equal(f[["hr.cos"]], "")
  expect_match(f[["hn.cos"]], "nadj0")
  expect_match(f[["hn.cos"]], "optimiser")
  expect_match(f[["hn.cos"]], "gof")
  expect_match(f[["hn.cos"]], "bin1")
  expect_match(f[["hn.cos"]], "not-monotone")
  expect_match(f[["hn.Season"]], "p-outlier")
  expect_match(f[["hn.Season"]], "shape>3")   # no n_cov column: all 4 parameters count
  expect_match(f[["hn.Season"]], "low-p")
  expect_match(f[["hn.Season"]], "sparse-season")
  expect_equal(f[["hr.size"]], "failed")
  t <- fl$ddftypes
  expect_equal(t$best_model, "hr.cos")
  expect_match(t$choice_flags, "no-note")      # 4 AIC behind, no note
  expect_match(t$choice_flags, "p-spread")     # 0.37 vs 0.30 within 2 AIC
  ch$model <- "hr.Season"
  expect_match(flag.ddf.candidates(cands, ch)$ddftypes$choice_flags, "not-a-candidate")
  ch$model <- NA
  expect_match(flag.ddf.candidates(cands, ch)$ddftypes$choice_flags, "no-choice")
})

test_that("collect.ddf.candidates reads what run.ddf.model saves", {
  skip_if_not_installed("Distance")
  library(Distance)  # run.ddf.model() calls ds() unqualified; the pipeline has it attached
  set.seed(114)
  x <- abs(rnorm(500, sd = 0.1)); x <- x[x <= 0.3]
  cuts <- c(0, 0.05, 0.1, 0.2, 0.3)
  bin <- cut(x, cuts, include.lowest = TRUE, labels = FALSE)
  dat <- data.frame(distbegin = cuts[bin], distend = cuts[bin + 1], object = seq_along(x),
                    size = sample(1:3, length(x), TRUE),
                    Season = sample(c("Fall", "Spring"), length(x), TRUE))
  res <- withr::local_tempdir()
  folder <- file.path(res, "BLKI", "DF Summaries_ECSAS_Ship_W_D")
  dir.create(folder, recursive = TRUE)
  mods <- data.frame(label = c("hn.cos", "hr.size"), key = c("hn", "hr"),
                     adj = c("cos", ""), form = c("~1", "~size"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(mods)))
    suppressWarnings(run.ddf.model(mods[i, ], data = dat, folder = folder, verbose = FALSE,
                                   truncation = 0.3, max_adjustments = 2))
  file.create(file.path(folder, "failed_model_hn.Season.txt"))
  # converged, but its summary errored and left the file empty (Atl IMRP GBBG
  # aerial hr.sp, singular Hessian)
  file.create(file.path(folder, "AIC_465.909_hr.sp.txt"))
  dml <- list(BLKI = list(ECSAS_Ship_W_D = list(), ECSAS_Ship_W_N = list()))
  cands <- collect.ddf.candidates(res, dml)
  expect_setequal(cands$model, c("hn.cos", "hr.size", "hn.Season", "hr.sp"))
  expect_true(cands$failed[cands$model == "hn.Season"])
  expect_true(cands$failed[cands$model == "hr.sp"])
  expect_no_error(flag.ddf.candidates(
    cands, data.frame(species = "BLKI", ddftype = "ECSAS_Ship_W_D", model = "hn.cos",
                      notes = "")))
  hn <- cands[cands$model == "hn.cos", ]
  expect_equal(hn$adj, "cos")
  expect_false(is.na(hn$nadj))
  expect_equal(length(hn$obs[[1]]), 4)
  expect_equal(sum(hn$obs[[1]]), hn$n)
  expect_equal(hn$bins[[1]], c("0-0.05", "0.05-0.1", "0.1-0.2", "0.2-0.3"))
  expect_match(cands$season_n[cands$model == "hr.size"], "Fall")
  expect_equal(min(cands$delta_aic, na.rm = TRUE), 0)
})

test_that("size flags come from size.sensitivity's columns", {
  cands <- tibble::tibble(
    species = "BLKI", ddftype = "ECSAS_Ship_F_D", model = c("hr.size", "hn.size", "hr.Season.size"),
    failed = FALSE, AIC = c(100, 101, 102), delta_aic = c(0, 1, 2), p = c(0.40, 0.45, 0.41),
    size_beta = c(0.02, -0.01, 0.002), size_se = c(0.005, 0.002, 0.004),
    size_beta_trim = c(0.025, -0.012, -0.001), p_trim = c(0.405, 0.40, 0.41), n = 300)
  ch <- data.frame(species = "BLKI", ddftype = "ECSAS_Ship_F_D", model = "hr.size", notes = "")
  f <- setNames(flag.ddf.candidates(cands, ch)$candidates$flags, cands$model)
  expect_equal(f[["hr.size"]], "")
  expect_match(f[["hn.size"]], "size-neg")
  expect_match(f[["hn.size"]], "size-lever")          # p moved 0.05
  expect_match(f[["hr.Season.size"]], "size-weak")
  expect_match(f[["hr.Season.size"]], "size-lever")   # sign flipped
})

test_that("size.sensitivity reports the coefficient, size distribution and trimmed refit", {
  skip_if_not_installed("Distance")
  library(Distance)
  set.seed(115)
  n <- 600
  size <- c(sample(1:3, n - 3, TRUE), rep(60, 3))   # 0.5% large: above the 99% cut
  x <- abs(rnorm(n, sd = 0.06 * exp(0.01 * size)))
  keep <- x <= 0.3
  x <- x[keep]; size <- size[keep]
  cuts <- c(0, 0.05, 0.1, 0.2, 0.3)
  bin <- cut(x, cuts, include.lowest = TRUE, labels = FALSE)
  dat <- data.frame(distbegin = cuts[bin], distend = cuts[bin + 1], object = seq_along(x), size = size)
  res <- withr::local_tempdir()
  folder <- file.path(res, "BLKI", "DF Summaries_ECSAS_Ship_F_D")
  dir.create(folder, recursive = TRUE)
  suppressWarnings(run.ddf.model(data.frame(label = "hn.size", key = "hn", adj = "", form = "~size"),
                                 data = dat, folder = folder, verbose = FALSE, truncation = 0.3))
  cands <- collect.ddf.candidates(res, list(BLKI = list(ECSAS_Ship_F_D = list())))
  cache <- file.path(res, "sz.rds")
  sz <- size.sensitivity(cands, cache, workers = 1)
  expect_equal(nrow(sz), 1)
  expect_equal(sz$size_max, 60)
  expect_equal(sz$size_q50, stats::quantile(size, 0.5, names = FALSE, type = 1))
  expect_gt(sz$n_trimmed, 0)
  expect_false(is.na(sz$size_beta))
  expect_false(is.na(sz$size_beta_trim))
  expect_true(file.exists(cache))
  # a second call is served from the cache
  t0 <- Sys.time(); sz2 <- size.sensitivity(cands, cache, workers = 1)
  expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 5)
  expect_equal(sz2$size_beta_trim, sz$size_beta_trim)
  expect_equal(sz$size_term, "size")

  # The same data with log flock size as the covariate (#168): the
  # coefficient is found under its own name, and sigma_ratio is on the log
  # scale, exp(beta * (log(q95) - log(q50))).
  dat$logsize <- log(dat$size)
  folder2 <- file.path(res, "NOFU", "DF Summaries_ECSAS_Ship_F_D")
  dir.create(folder2, recursive = TRUE)
  suppressWarnings(run.ddf.model(data.frame(label = "hn.logsize", key = "hn", adj = "", form = "~logsize"),
                                 data = dat, folder = folder2, verbose = FALSE, truncation = 0.3))
  cands2 <- collect.ddf.candidates(res, list(NOFU = list(ECSAS_Ship_F_D = list())))
  sl <- size.sensitivity(cands2[cands2$species == "NOFU", ], file.path(res, "sl.rds"), workers = 1)
  expect_equal(sl$size_term, "logsize")
  expect_false(is.na(sl$size_beta))
  expect_equal(sl$sigma_ratio, exp(sl$size_beta * (log(sl$size_q95) - log(sl$size_q50))))
  expect_false(is.na(sl$size_beta_trim))
})

test_that("bin1, season-p, sparse-ddftype and fishing-excl flags", {
  cands <- tibble::tibble(
    species = "NOFU", ddftype = "ECSAS_Ship_F_D", model = c("hr", "hn", "hr.Season"),
    failed = FALSE, AIC = c(100, 101, 102), delta_aic = c(0, 1, 2), p = 0.4, n = 200,
    obs = list(c(130, 50, 20), c(100, 60, 40), c(80, 70, 50)),
    expected = list(c(100, 60, 40), c(100, 60, 40), c(100, 60, 40)),
    season_p = c("", "", "Fall 0.30; Spring 0.45; Summer 0.40"))
  ch <- data.frame(species = "NOFU", ddftype = "ECSAS_Ship_F_D", model = "hr", notes = "")
  fl <- flag.ddf.candidates(cands, ch, fishing.species = c("NOFU", "BLKI"))
  f <- setNames(fl$candidates$flags, cands$model)
  expect_match(f[["hr"]], "bin1-over")         # 130 / 100
  expect_equal(f[["hn"]], "")
  expect_match(f[["hr.Season"]], "bin1-under")  # 80 / 100
  expect_match(f[["hr.Season"]], "season-p")    # (0.45 - 0.30) / 0.40 = 0.375
  expect_match(fl$ddftypes$choice_flags, "sparse-ddftype")
  expect_match(fl$ddftypes$choice_flags, "fishing-excl")
})

test_that("parameter flags: se-na, se-large, coef-large and p-cv (#207)", {
  # Four candidates, one per flag, plus one that should raise none of them.
  # The columns are the ones .review.one.candidate() fills from the inverse
  # Hessian (se_na, key_se_max, cov_coef_max) and from the summary file (p_cv).
  cands <- tibble::tibble(
    species = "COEI", ddftype = "ECSAS_Aerial_F_D",
    model = c("ok", "singular", "flat", "runaway", "vague.p"),
    failed = FALSE, AIC = c(100, 101, 100.5, 102, 103), delta_aic = c(0, 1, 0.5, 2, 3),
    p = 0.5,
    se_na = c(FALSE, TRUE, FALSE, FALSE, FALSE),
    # the flat curve: intercept SE in the thousands (PlacBay COEI hn ~ SeaStateGrp)
    key_se_max = c(0.3, NA, 23244, 0.5, 0.4),
    cov_coef_max = c(1.0, NA, 2.9, 7.0, NA),
    p_cv = c(0.1, NA, 0.39, 0.2, 0.9), n = 40)
  ch <- data.frame(species = "COEI", ddftype = "ECSAS_Aerial_F_D", model = "ok", notes = "")
  f <- setNames(flag.ddf.candidates(cands, ch)$candidates$flags, cands$model)
  expect_false(grepl("se-|coef-large|p-cv", f[["ok"]]))
  expect_match(f[["singular"]], "se-na")
  # the flat curve's p cv (0.39) passes, which is why se-large exists at all
  expect_match(f[["flat"]], "se-large")
  expect_false(grepl("p-cv", f[["flat"]]))
  expect_false(grepl("coef-large", f[["flat"]]))
  expect_match(f[["runaway"]], "coef-large")
  expect_match(f[["vague.p"]], "p-cv")
  # thresholds are arguments
  f2 <- setNames(flag.ddf.candidates(cands, ch, se.large = 0.35, p.cv = 1)$candidates$flags,
                 cands$model)
  expect_match(f2[["runaway"]], "se-large")
  expect_false(grepl("p-cv", f2[["vague.p"]]))
})

test_that("collect.ddf.candidates fills the parameter SE columns from a real fit", {
  skip_if_not_installed("Distance")
  library(Distance)
  set.seed(207)
  # a hazard-rate fit with one factor covariate, so the shape, the scale
  # intercept and one coefficient are all checked
  x <- abs(rnorm(400, sd = 0.1)); x <- x[x <= 0.3]
  cuts <- c(0, 0.05, 0.1, 0.2, 0.3)
  bin <- cut(x, cuts, include.lowest = TRUE, labels = FALSE)
  dat <- data.frame(distbegin = cuts[bin], distend = cuts[bin + 1], object = seq_along(x),
                    size = 1, SeaStateGrp = factor(sample(c("0-2", "3+"), length(x), TRUE)))
  res <- withr::local_tempdir()
  folder <- file.path(res, "COEI", "DF Summaries_ECSAS_Ship_W_D")
  dir.create(folder, recursive = TRUE)
  mods <- data.frame(label = "hr.SeaStateGrp", key = "hr", adj = "", form = "~SeaStateGrp",
                     stringsAsFactors = FALSE)
  suppressWarnings(run.ddf.model(mods, data = dat, folder = folder, verbose = FALSE,
                                 truncation = 0.3, max_adjustments = 2))
  cands <- collect.ddf.candidates(res, list(COEI = list(ECSAS_Ship_W_D = list())))
  r <- cands[cands$model == "hr.SeaStateGrp", ]
  expect_false(r$se_na)
  expect_true(is.finite(r$key_se_max) && r$key_se_max > 0)
  expect_true(r$key_se_term %in% c("shape", "(Intercept)", "SeaStateGrp3+"))
  expect_equal(r$cov_coef_term, "SeaStateGrp3+")
  expect_true(is.finite(r$cov_coef_max))
})
