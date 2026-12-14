# ecsas.survey.rows() and create.aerial.transects() (0.60.0): the ECSAS row
# preparation and aerial transect table moved from Atlantic-DSM's 00.01.

# Rows in the shape ECSAS.extract() gives: a ship part as the ship-only cache
# holds it (integer IDs, no AerialTransectID), and an aerial part (character
# watch IDs, integer transect IDs, PositionSource). Aerial transect 5 has two
# tracked watches, A1 (with two sightings) and A2; transect 6's only stretch
# has no track.
t0 <- as.POSIXct("2020-02-24 15:00:00", tz = "America/St_Johns")
ship <- data.frame(SurveyType = "Ship", CruiseID = c(-157502116L, -157502116L),
                   WatchID = c(101L, 102L), WhatCount = c(1L, 2L))
air <- data.frame(
  SurveyType = "Aerial", CruiseID = c(7L, 7L, 7L, 7L),
  WatchID = c("A1", "A1", "A2", "B1"), AerialTransectID = c(5L, 5L, 5L, 6L),
  PositionSource = c("GPS track", "GPS track", "GPS track", "Transect ends"),
  WhatCount = NA_integer_, Program = 9L,
  StartTime = t0 + c(0, 0, 30, 100), EndTime = t0 + c(30, 30, 60, 400),
  TransectSides = 2L, DistMeth = 14L,
  LatStart = c(47.0, 47.0, 47.1, 46), LatEnd = c(47.1, 47.1, 47.2, 46.5),
  LongStart = -54, LongEnd = -54, TotalWidthKm = 0.94,
  LeftTruncPort = 30L, LeftTruncStarboard = 30L, TransFarEdge = 500L)

test_that("IDs are prefixed by survey type, and the parts stack", {
  s <- ecsas.survey.rows(ship)
  expect_message(ecsas.survey.rows(air), "dropped 1 aerial watches \\(1 surveys\\)")
  a <- suppressMessages(ecsas.survey.rows(air))
  expect_identical(s$WatchID, c("ECSAS_shp_101", "ECSAS_shp_102"))
  expect_identical(s$CruiseID, rep("ECSAS_shp_-157502116", 2))
  expect_identical(a$WatchID, c("ECSAS_air_A1", "ECSAS_air_A1", "ECSAS_air_A2"))
  expect_identical(a$TransectID, rep("ECSAS_air_5", 3))
  expect_identical(a$AerialTransectID, a$TransectID)
  # Ship rows: no transect, own WhatCount; aerial rows 2; double throughout.
  expect_identical(s$TransectID, c(NA_character_, NA_character_))
  expect_identical(s$WhatCount, c(1, 2))
  expect_identical(a$WhatCount, c(2, 2, 2))
  # The two parts stack, which integer and character WatchIDs would not.
  both <- dplyr::bind_rows(a, s)
  expect_equal(nrow(both), 5)
  expect_type(both$TransectID, "character")
})

test_that("untracked aerial watches can be kept, and are refused twice-prefixed", {
  a <- ecsas.survey.rows(air, drop.untracked = FALSE)
  expect_equal(nrow(a), 4)
  expect_identical(a$TransectID[4], "ECSAS_air_6")
  # Applying it twice, or to rows already prefixed, stops.
  expect_error(ecsas.survey.rows(ecsas.survey.rows(ship)), "already carry")
  # An unknown survey type stops.
  expect_error(ecsas.survey.rows(transform(ship, SurveyType = "Boat")), "SurveyType")
})

test_that("create.aerial.transects() gives one row per transect", {
  a <- suppressMessages(ecsas.survey.rows(air))
  tr <- create.aerial.transects(a)
  expect_equal(nrow(tr), 1)
  expect_identical(tr$AerialSurveyID, "ECSAS_air_7")
  expect_identical(tr$AerialTransectID, "ECSAS_air_5")
  # First watch's start, last watch's end, with clock readings kept in UTC.
  expect_identical(attr(tr$StartDateTime, "tzone"), "UTC")
  expect_identical(format(tr$StartDateTime), "2020-02-24 15:00:00")
  expect_identical(format(tr$EndDateTime), "2020-02-24 15:01:00")
  expect_equal(c(tr$LatStart, tr$LatEnd), c(47.0, 47.2))
  expect_equal(tr$Width, 500L)
  # Unprefixed rows are refused.
  expect_error(create.aerial.transects(air), "ecsas.survey.rows")
  # No aerial rows: an empty table, and no shapefile attempted.
  empty <- a[0, ]
  expect_equal(nrow(create.aerial.transects(empty)), 0)
  expect_message(create.aerial.transects(empty, saveshp = TRUE, dsn = tempdir(),
                                         outproj = 3857), "no aerial transects")
})

test_that("create.aerial.transects() writes the shapefile when asked", {
  a <- suppressMessages(ecsas.survey.rows(air))
  d <- withr::local_tempdir()
  suppressMessages(create.aerial.transects(a, saveshp = TRUE, dsn = d,
                                           layer = "tr", outproj = 3857))
  shp <- sf::st_read(file.path(d, "tr.shp"), quiet = TRUE)
  expect_equal(nrow(shp), 1)
  expect_identical(as.character(sf::st_geometry_type(shp)), "LINESTRING")
})
