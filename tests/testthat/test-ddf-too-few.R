# SMALL_DDF_DATA_LIMIT support (Atlantic-DSM #168, DSMHelper 0.55.0):
# do.det.fcn.spec(min.n =) skips candidate fitting for a distance ddftype with
# too few detections and writes a marker; ddf.too.few() reads it;
# collect.ddf.candidates() leaves the ddftype out and reports it.

test_that("ddf.too.few() reads the marker, with or without the ECSAS_ prefix", {
  d <- withr::local_tempdir()
  f <- file.path(d, "ATPU", "DF Summaries_ECSAS_Aerial_W_D")
  dir.create(f, recursive = TRUE)
  writeLines(c("n: 3", "limit: 20"), file.path(f, "too_few_detections.txt"))
  expect_identical(ddf.too.few(d, "ATPU", "Aerial_W_D"), 3L)
  expect_identical(ddf.too.few(d, "ATPU", "ECSAS_Aerial_W_D"), 3L)
  # no marker: a fitted (or not yet run) ddftype
  expect_identical(ddf.too.few(d, "ATPU", "Ship_W_D"), NA_integer_)
  # a marker without an "n:" line still marks the ddftype, as 0 detections
  writeLines("limit: 20", file.path(f, "too_few_detections.txt"))
  expect_identical(ddf.too.few(d, "ATPU", "Aerial_W_D"), 0L)
})

test_that("do.det.fcn.spec(min.n =) writes the marker and fits nothing below the limit", {
  d <- withr::local_tempdir()
  # do.det.fcn.spec() reads these project globals (see its documentation);
  # set them in the global environment for the test and remove them after.
  g <- list(ResultsDir = d, spec.grps = list(ATPU = "ATPU"),
            seasons = list(ATPU = list(Spring = c(from = 401, to = 531), Summer = c(from = 601, to = 831),
                                       Fall = c(from = 901, to = 1031), Winter = c(from = 1101, to = 331))),
            ddftype_levels = c("SWD", "SFD", "AWD", "AFD", "SWN", "SFN", "AWN", "AFN"))
  old <- mget(names(g), envir = globalenv(), ifnotfound = list(NULL))
  list2env(g, envir = globalenv())
  withr::defer(for (nm in names(g)) {
    if (is.null(old[[nm]])) rm(list = nm, envir = globalenv()) else assign(nm, old[[nm]], envir = globalenv())
  })

  # three aerial water detections with perpendicular distances, and one ship
  # detection that the ddftype filter removes
  dd <- data.frame(SurveyType = c("Aerial", "Aerial", "Aerial", "Ship"), FlySwim = "W", Alpha = "ATPU",
                   DistType = "Perp.", distance = c(0.05, 0.1, 0.2, 0.1),
                   Date = as.Date(c("2020-06-01", "2020-07-01", "2020-08-01", "2020-06-01")))
  spec <- list(remove.fishing = NA)
  res <- suppressMessages(capture.output(
    out <- do.det.fcn.spec(spec, "ECSAS_Aerial_W_D", "ATPU", dd, do.final.only = FALSE,
                           rerun = FALSE, parallel = FALSE, nCores = 1, do.eda = FALSE, min.n = 20)))
  expect_identical(out, spec)   # returned unchanged: nothing fitted
  folder <- file.path(d, "ATPU", "DF Summaries_ECSAS_Aerial_W_D")
  expect_identical(ddf.too.few(d, "ATPU", "Aerial_W_D"), 3L)   # the ship row is not counted
  # only the marker: no candidate files
  expect_identical(list.files(folder), "too_few_detections.txt")
})

test_that("collect.ddf.candidates() skips a too-few ddftype and reports it", {
  d <- withr::local_tempdir()
  few <- file.path(d, "ATPU", "DF Summaries_ECSAS_Aerial_W_D")
  ok <- file.path(d, "ATPU", "DF Summaries_ECSAS_Ship_W_D")
  dir.create(few, recursive = TRUE); dir.create(ok, recursive = TRUE)
  writeLines(c("n: 1", "limit: 20"), file.path(few, "too_few_detections.txt"))
  # a stale candidate file left by an earlier run beside the marker: ignored
  writeLines("x", file.path(few, "failed_model_hn.txt"))
  writeLines("x", file.path(ok, "failed_model_hr.txt"))
  dml <- list(ATPU = list(ECSAS_Ship_W_D = list(), ECSAS_Aerial_W_D = list()))
  cands <- collect.ddf.candidates(d, dml)
  expect_identical(unique(cands$ddftype), "ECSAS_Ship_W_D")
  tf <- attr(cands, "too_few")
  expect_identical(tf$ddftype, "ECSAS_Aerial_W_D")
  expect_identical(tf$n, 1L)
})
