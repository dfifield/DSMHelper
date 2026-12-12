# create.survey.data() on a combined ECSAS ship + aerial extraction
# (Atlantic-DSM issue #216): aerial watches clipped by their line, per-transect
# sides, per-sighting observer and conditions, distance bin edges, and an
# observation ID shared by a ship and an aerial sighting.

# A projected clip area: a box 160 km wide and 111 km tall (about 0.5 degrees
# of latitude either side) centred on 47 N 54 W, in an equal-area projection
# centred there (create.survey.data() refuses a geographic one). So 46.55 N is
# inside it and 46.45 N outside.
laea <- "+proj=laea +lat_0=47 +lon_0=-54 +datum=WGS84 +units=m +no_defs"
clip.box <- sf::st_sf(geometry = sf::st_as_sfc(
  sf::st_bbox(c(xmin = -80000, xmax = 80000, ymin = -55600, ymax = 55600),
              crs = sf::st_crs(laea))))

# create.survey.data() converts Beaufort force to knots with beaufort_conversion,
# which it finds in the global environment (Atlantic-DSM's analysis_settings.R
# defines it). A stand-in for these tests, removed afterwards.
if (!exists("beaufort_conversion", envir = globalenv())) {
  assign("beaufort_conversion",
         data.frame(beaufort = 0:12,
                    speed.kts = c(0, 2, 5, 8.5, 13.5, 19, 24.5, 30.5, 37, 44, 51.5, 59.5, 64)),
         envir = globalenv())
  withr::defer(rm("beaufort_conversion", envir = globalenv()),
               envir = testthat::teardown_env())
}

# One row per watch-sighting, the shape of ECSAS.extract(survey.type =
# c("Ship", "Aerial")) after 00.01 has set TransectID from AerialTransectID.
#   S1  ship watch starting inside the box: kept.
#   S2  ship watch starting outside (46.45 N): dropped.
#   A1  aerial watch starting outside (46.45 N) and ending inside (46.55 N):
#       kept only when "Aerial" is in line.clip.types.
#   A2  aerial watch wholly outside (45 N): dropped either way.
# S1's and A1's sightings share the observation ID 7, as an ECSAS ship FlockID
# and an aerial observation ID can.
make.raw <- function() {
  t0 <- as.POSIXct("2020-02-24 15:00:00", tz = "UTC")
  data.frame(
    SurveyType = c("Ship", "Ship", "Aerial", "Aerial"),
    TransectID = c(NA, NA, "ECSAS_air_10", "ECSAS_air_11"),
    Program = 4L,
    CruiseID = c("C1", "C1", "A", "A"),
    WatchID = c("S1", "S2", "A1", "A2"),
    ObserverName = factor(c("Obs_A", "Obs_A", NA, NA)),
    TransFarEdge = c(300L, 300L, 500L, 500L),
    DistMeth = 14L,
    Date = t0,
    StartTime = t0,
    EndTime = t0 + 30,
    LatStart = c(47, 46.45, 46.45, 45),
    LongStart = -54,
    LatEnd = c(47.05, 46.4, 46.55, 45.1),
    LongEnd = -54,
    WatchLenKm = 1.5,
    ObsHeight = c(12, 12, 61, 61),
    CalcDurMin = 0.5,
    TotalWidthKm = c(0.3, 0.3, 0.94, 0.94),
    WhatCount = c(1L, 1L, 2L, 2L),
    TransectSides = c(NA, NA, 2L, 1L),
    # Sightings: one per watch.
    FlockID = c(7L, 8L, 7L, 9L),
    InTransect = -1L,
    Distance = c(25, 25, 75, 75),
    DistanceCode = c("A", "A", "B", "B"),
    Count = 1L,
    FlySwim = "W",
    Class = "Bird",
    Association = NA_integer_,
    Year = 2020,
    Alpha = "DOVE",
    English = "Dovekie",
    Visibility = NA_real_,
    Windspeed = c(10, 10, NA, NA),
    Windforce = NA_integer_,
    Glare = c(1L, 1L, NA, NA),
    SeaState = c(2L, 2L, NA, NA),
    Swell = NA_real_,
    ObsLat = c(47, 46.45, 46.5, 45),
    ObsLong = -54,
    ObsTime = t0,
    Behaviour = NA_integer_,
    Age = NA_integer_,
    Plumage = NA_integer_,
    Sex = NA_integer_,
    # Aerial-only columns, NA on the ship rows.
    SightingObserver = c(NA, NA, "Obs_B", "Obs_C"),
    SightingGlare = c(NA, NA, 3L, 3L),
    SightingSeaState = c(NA, NA, 4L, 4L),
    ObsAlt = c(NA, NA, 62.5, 62.5),
    DistBegin = c(NA, NA, 50, 50),
    DistEnd = c(NA, NA, 100, 100),
    stringsAsFactors = FALSE
  )
}

# assign.dist.type() reads lkpDistMeth from the ECSAS database; DistMeth 14 is
# perpendicular distances for water birds.
run <- function(raw, ...) {
  testthat::local_mocked_bindings(
    assign.dist.type = function(dat) factor(rep("Perp.", nrow(dat))),
    .env = parent.frame())
  suppressMessages(create.survey.data(raw, dataset = "ECSAS", file.prefix = "x",
                                      inproj = 4326, outproj = laea, saveshp = FALSE,
                                      clip.area = clip.box, ...))
}

test_that("aerial watches are clipped by their line only when asked", {
  by.start <- run(make.raw())
  expect_setequal(by.start$watches$WatchID, "S1")
  by.line <- run(make.raw(), line.clip.types = "Aerial")
  expect_setequal(by.line$watches$WatchID, c("S1", "A1"))
  # A1's sighting stays with its watch even though the watch starts outside:
  # observations follow their watch, not its start position.
  expect_setequal(by.line$distdata$WatchID, c("S1", "A1"))
})

test_that("a shared observation ID is not copied", {
  d <- run(make.raw(), line.clip.types = "Aerial")$distdata
  expect_equal(nrow(d), 2)
  expect_equal(sort(d$object), c(7L, 7L))
  expect_equal(d$SurveyType[order(d$WatchID)], c("Aerial", "Ship"))
})

test_that("sides, observers, conditions and bin edges come from the aerial columns", {
  out <- run(make.raw(), line.clip.types = "Aerial")
  w <- out$watches[order(out$watches$WatchID), ]
  # A1 then S1.
  expect_equal(w$TransectSides, c(2, 1))
  # The aerial watch has no observer of its own: NA, not "NA".
  expect_identical(w$ObserverName, c(NA, "Obs_A"))

  d <- out$distdata[order(out$distdata$WatchID), ]
  expect_equal(as.character(d$ObserverName), c("Obs_B", "Obs_A"))
  expect_equal(d$Glare, c(3, 1))
  expect_equal(d$SeaState, c(4, 2))
  expect_equal(d$ObsHeight, c(62.5, 12))
  expect_equal(d$distbegin, c(0.05, NA))
  expect_equal(d$distend, c(0.1, NA))
  expect_equal(d$distance, c(0.075, 0.025))
  expect_true(all(d$InTransect))
  expect_false(any(c("DistBegin", "DistEnd") %in% names(d)))
})

test_that("a ship-only extraction comes out as before", {
  raw <- make.raw()[1:2, ]
  raw <- raw[, setdiff(names(raw), c("TransectSides", "SightingObserver", "SightingGlare",
                                     "SightingSeaState", "ObsAlt", "DistBegin", "DistEnd"))]
  out <- run(raw)
  expect_equal(out$watches$WatchID, "S1")
  expect_equal(out$watches$TransectSides, 1)
  expect_equal(as.character(out$distdata$ObserverName), "Obs_A")
  expect_true(is.na(out$distdata$distbegin))
  # The old column order: object first, then Sample.Label.
  expect_equal(names(out$distdata)[1:2], c("object", "SurveyType"))
})
