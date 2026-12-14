# create.ncdf.rast(): netCDF coordinates are cell CENTRES, so the raster's
# extent must run half a cell beyond them (Atlantic-DSM issue #186). Until
# 0.61.0 the centres were used as the edges, which shrank every covariate
# raster by one cell and shifted cells by up to half a cell at the box edges.
# The failure is silent - values look plausible - so these tests pin it.

# A 4 x 3 grid at 0.25 degree spacing, centres at -60.875 ... -60.125 E and
# 45.125 ... 45.625 N, latitude ascending as ERDDAP and GEBCO serve it. Each
# value encodes its own position (10 * lon index + lat index), so a misplaced
# cell reads the wrong number.
make.grid <- function() {
  x <- seq(-60.875, by = 0.25, length.out = 4)
  y <- seq(45.125, by = 0.25, length.out = 3)
  # [lon, lat], as ncdf4::ncvar_get() returns it.
  dat <- outer(seq_along(x), seq_along(y), function(i, j) 10 * i + j)
  list(x = x, y = y, dat = dat)
}

# create.ncdf.rast() always plots; send that to a throwaway device.
quiet.rast <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  suppressMessages(create.ncdf.rast(...))
}

test_that("the extent is the cell edges, half a cell outside the centres", {
  g <- make.grid()
  r <- quiet.rast("", 1, g$dat, "depth", g$x, g$y, inproj = "+proj=longlat +datum=WGS84")
  e <- as.vector(terra::ext(r))
  expect_equal(unname(e), c(-61.0, -60.0, 45.0, 45.75))
  expect_equal(terra::res(r), c(0.25, 0.25))
  expect_equal(dim(r)[1:2], c(3, 4))  # rows = latitudes, columns = longitudes
})

test_that("every cell centre sits on its netCDF coordinate with its own value", {
  g <- make.grid()
  r <- quiet.rast("", 1, g$dat, "depth", g$x, g$y, inproj = "+proj=longlat +datum=WGS84")
  # All 12 centres, read back at their netCDF coordinates.
  pts <- expand.grid(i = seq_along(g$x), j = seq_along(g$y))
  got <- terra::extract(r, cbind(g$x[pts$i], g$y[pts$j]))[, 1]
  expect_equal(got, 10 * pts$i + pts$j)
  # And the centre of the raster's own cells are exactly the coordinates.
  expect_equal(sort(unique(terra::xFromCol(r, 1:4))), g$x)
  expect_equal(sort(unique(terra::yFromRow(r, 1:3))), g$y)
})

test_that("a slice of a 3-D (lon, lat, time) array is placed the same way", {
  g <- make.grid()
  arr <- array(c(g$dat, g$dat + 100), dim = c(4, 3, 2))
  r <- quiet.rast("2020-01-01", 2, arr, "sst", g$x, g$y, inproj = "+proj=longlat +datum=WGS84")
  expect_equal(terra::extract(r, cbind(-60.125, 45.625))[, 1], 100 + 10 * 4 + 3)
})

test_that("irregular spacing, a single coordinate or mismatched dims stop", {
  g <- make.grid()
  proj <- "+proj=longlat +datum=WGS84"
  bad.x <- g$x; bad.x[4] <- bad.x[4] + 0.1
  expect_error(quiet.rast("", 1, g$dat, "depth", bad.x, g$y, inproj = proj), "irregular")
  expect_error(quiet.rast("", 1, g$dat[, 1, drop = FALSE], "depth", g$x, g$y[1], inproj = proj),
               "single latitude")
  expect_error(quiet.rast("", 1, g$dat, "depth", g$x[-1], g$y, inproj = proj), "longitudes")
})

test_that("float32 rounding of the coordinates is not mistaken for irregular spacing", {
  g <- make.grid()
  # Rounding of the size float32 storage leaves (~1e-6 degree).
  jitter <- c(3e-7, -2e-7, 4e-7, -1e-7)
  r <- quiet.rast("", 1, g$dat, "depth", g$x + jitter, g$y, inproj = "+proj=longlat +datum=WGS84")
  expect_equal(terra::res(r)[1], 0.25, tolerance = 1e-5)
})
