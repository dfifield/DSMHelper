# The covariate registry (0.54.0, issue #185): env_covar_spec drives 00.02,
# create.segdata() and create.dsm.data() instead of covariate names written out
# at every stage. These tests use small synthetic rasters in a projected CRS;
# the real-data acceptance test (bit-identical 00.02-00.04 on Atl IMRP) is run
# in the project, not here.

# A registry row with every column the functions read, defaulting to a static
# covariate with no transform; override what a test needs.
spec.row <- function(...) {
  base <- tibble::tibble(
    var_name = "depth", var_type = "static", do_gradient = TRUE,
    src_folder = NA_character_, src_pattern = NA_character_, netcdf_vars = NA_character_,
    transform = "none", derive = "none", clamp_lower = NA_real_, na_fill = TRUE,
    gap_fill = "none", valid_min = NA_real_, valid_max = NA_real_, units = "m",
    in_dsm = TRUE, in_extrap = TRUE)
  args <- list(...)
  for (a in names(args)) base[[a]] <- args[[a]]
  base
}

# fine.gradient() and distance.covariate() read project globals from the
# calling environment chain. Set them in the global environment for one test
# and put back whatever was there.
with.gradient.globals <- function(code) {
  old <- mget(c("GRADIENT_NA_FILL_PASSES", "SOBEL_KERNEL_GAIN", "GRADIENT_AGG_FUN"),
              envir = globalenv(), ifnotfound = list(NULL))
  assign("GRADIENT_NA_FILL_PASSES", 0, envir = globalenv())
  assign("SOBEL_KERNEL_GAIN", 8, envir = globalenv())
  assign("GRADIENT_AGG_FUN", "median", envir = globalenv())
  on.exit(for (v in names(old)) {
    if (is.null(old[[v]])) rm(list = v, envir = globalenv()) else assign(v, old[[v]], envir = globalenv())
  })
  force(code)
}

test_that("check.env.covar.spec() catches the mistakes that would fail silently later", {
  spec <- rbind(spec.row(), spec.row(var_name = "sst", var_type = "dynamic"))
  expect_invisible(check.env.covar.spec(spec))
  # A name ending in a digit would be dropped from every prediction grid.
  expect_error(check.env.covar.spec(spec.row(var_name = "chl2")), "must not end in a digit")
  expect_error(check.env.covar.spec(rbind(spec.row(), spec.row())), "duplicate var_name")
  expect_error(check.env.covar.spec(spec.row()[, -1]), "missing column")
  expect_error(check.env.covar.spec(spec.row(transform = "sqrt")))
  # A distance is static; gap filling is for monthly products.
  expect_error(check.env.covar.spec(spec.row(var_type = "dynamic", derive = "dist.coast")), "must be static")
  expect_error(check.env.covar.spec(spec.row(gap_fill = "climatology")), "dynamic covariates only")
})

test_that("env.covar.columns() gives name then gradient, in registry order, filtered as asked", {
  spec <- rbind(spec.row(var_name = "depth"),
                spec.row(var_name = "dist.coast", do_gradient = FALSE, in_dsm = FALSE, in_extrap = FALSE),
                spec.row(var_name = "sst", var_type = "dynamic"),
                spec.row(var_name = "eke", var_type = "dynamic", do_gradient = FALSE, in_dsm = FALSE))
  # The pre-0.54.0 column order for depth and sst is depth, depth.g, sst, sst.g.
  expect_identical(env.covar.columns(spec), c("depth", "depth.g", "dist.coast", "sst", "sst.g", "eke"))
  expect_identical(env.covar.columns(spec, "dsm"), c("depth", "depth.g", "sst", "sst.g"))
  expect_identical(env.covar.columns(spec, "extrap"), c("depth", "depth.g", "sst", "sst.g", "eke"))
  expect_identical(env.covar.columns(spec, types = "dynamic"), c("sst", "sst.g", "eke"))
})

test_that("fine.gradient(gradient = FALSE) returns the same covariate and no gradient", {
  skip_if_not_installed("grec")
  with.gradient.globals({
    crs <- "EPSG:3347"
    src <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40000, ymin = 0, ymax = 40000, crs = crs)
    terra::values(src) <- rep(seq(-60, 140, length.out = 40), times = 40)
    names(src) <- "depth"
    coarse <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 40000, ymin = 0, ymax = 40000, crs = crs)
    with.g <- suppressMessages(fine.gradient(src, coarse, 10, 47, clamp.lower = 0))
    no.g   <- suppressMessages(fine.gradient(src, coarse, 10, 47, clamp.lower = 0, gradient = FALSE))
    expect_null(no.g$grad)
    expect_identical(terra::values(no.g$covar), terra::values(with.g$covar))
    expect_identical(names(no.g$covar), "depth")
  })
})

test_that("distance.covariate(): coast distance is 0 on land and grows offshore; isobath distance is signed", {
  with.gradient.globals({
    # 1 km source cells over 100 x 20 km. Depth rises west to east: land
    # (negative depth) for x < 10 km, then 100 m per km, so the 1000 m isobath
    # sits at x = 20 km.
    crs <- "EPSG:3347"
    src <- terra::rast(nrows = 20, ncols = 100, xmin = 0, xmax = 100000, ymin = 0, ymax = 20000, crs = crs)
    xc <- terra::xFromCol(src, 1:100) / 1000                  # cell centres, km
    terra::values(src) <- rep((xc - 10) * 100, times = 20)    # row-major: x fastest
    coarse <- terra::rast(nrows = 2, ncols = 10, xmin = 0, xmax = 100000, ymin = 0, ymax = 20000, crs = crs)

    coast <- suppressMessages(distance.covariate(src, coarse, 10, 47, "coast", margin.km = 120))
    shelf <- suppressMessages(distance.covariate(src, coarse, 10, 47, "isobath", isobath.m = 1000, margin.km = 120))
    expect_true(terra::compareGeom(coast, coarse, stopOnError = FALSE))

    cv <- terra::values(coast)[1:10]          # first row of coarse cells, west to east
    expect_equal(cv[1], 0)                   # the coarse cell that is all land
    expect_true(all(diff(cv[2:10]) > 0))     # monotone offshore
    # Coarse cell k (1-based) has centre (k - 0.5) * 10 km; land ends at 10 km,
    # so its distance is about centre - 10 (within a fine cell).
    expect_equal(cv[5], 45 - 10, tolerance = 1.5 / 35)

    sv <- terra::values(shelf)[1:10]
    expect_true(all(sv[1:2] > 0))            # shallow side positive (incl. land)
    expect_true(all(sv[3:10] < 0))           # deep side negative
    expect_equal(sv[6], -(55 - 20), tolerance = 1.5 / 35)
  })
})

test_that("ncdf.to.raster() reads a days-based time axis and keeps a single month's date", {
  skip_if_not_installed("ncdf4")
  f <- tempfile(fileext = ".nc")
  lon <- seq(-60, -59, by = 0.25); lat <- seq(45, 46, by = 0.25)
  d.lon <- ncdf4::ncdim_def("longitude", "degrees_east", lon)
  d.lat <- ncdf4::ncdim_def("latitude", "degrees_north", lat)
  # 2023-06-16 as DAYS since 1970 (19524), the CMEMS convention.
  d.t <- ncdf4::ncdim_def("time", "days since 1970-01-01 00:00:00", as.numeric(as.Date("2023-06-16")))
  v <- ncdf4::ncvar_def("eke", "cm2 s-2", list(d.lon, d.lat, d.t), missval = -999)
  nc <- ncdf4::nc_create(f, v)
  ncdf4::ncvar_put(nc, v, array(seq_len(length(lon) * length(lat)), c(length(lon), length(lat), 1)))
  ncdf4::nc_close(nc)

  r <- suppressMessages(ncdf.to.raster(f, "eke", inproj = "+proj=longlat +datum=WGS84 +no_defs"))
  # One time step, still named with its date (it used to be plain "eke").
  expect_identical(names(r), "eke.2023-06-16")
})

test_that("rast.monthly.mean() reads the month from the trailing date, and na.rm averages over gaps", {
  r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 3, crs = "EPSG:3347")
  terra::values(r) <- cbind(c(1, 2, 3, 4), c(3, NA, 5, 6), c(100, 100, 100, 100))
  # A name with a dot in it would have defeated the old field-splitting parser.
  names(r) <- c("dist.x.2015-01-16", "dist.x.2016-01-16", "dist.x.2016-02-16")
  jan <- suppressMessages(rast.monthly.mean(1, r))
  expect_equal(terra::values(jan)[, 1], c(2, NA, 4, 5))
  jan.rm <- suppressMessages(rast.monthly.mean(1, r, na.rm = TRUE))
  expect_equal(terra::values(jan.rm)[, 1], c(2, 2, 4, 5))
})

test_that("create.segdata() extracts and scales every registry covariate, static and monthly", {
  skip_if_not_installed("sf")
  crs <- "EPSG:3347"
  dir <- file.path(tempdir(), paste0("segdata-test-", Sys.getpid()))
  dir.create(file.path(dir, "chl"), recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # Rasters in segProj (EPSG:3347 here) on a 10 km grid around the two
  # watches below: a static "depth" with gradient, and a monthly "chl" with no
  # gradient for June 2023 only.
  tmpl <- terra::rast(nrows = 50, ncols = 50, crs = crs,
                      xmin = 8.0e6, xmax = 8.5e6, ymin = 1.4e6, ymax = 1.9e6)
  depth <- terra::init(tmpl, "x") / 1e4;     names(depth) <- "depth"
  depth.g <- terra::init(tmpl, 1);           names(depth.g) <- "depth.g"
  chl <- terra::init(tmpl, "y") / 1e5;       names(chl) <- "chl.2023-06-16"
  terra::writeRaster(depth, file.path(dir, "depth.tif"))
  terra::writeRaster(depth.g, file.path(dir, "depth.g.tif"))
  terra::writeRaster(chl, file.path(dir, "chl", "chl.2023-06-16.tif"))

  spec <- rbind(spec.row(var_name = "depth"),
                spec.row(var_name = "chl", var_type = "dynamic", do_gradient = FALSE))

  # Two watches: one in June 2023 (has chl), one in July 2023 (no raster ->
  # NA chl and a warning).
  pts <- sf::st_sfc(sf::st_point(c(8.2e6, 1.6e6)), sf::st_point(c(8.3e6, 1.7e6)), crs = crs) %>%
    sf::st_transform(4326) %>% sf::st_coordinates()
  the.data <- list(watches = data.frame(
    WatchLenKm = c(1, 2), TransectID = c(1, 2), TotalWidthKm = 0.3,
    Date = as.Date(c("2023-06-05", "2023-07-09")),
    LongStart = pts[, 1], LatStart = pts[, 2]))
  sf <- list(x_mean = 0, x_sd = 1, y_mean = 0, y_sd = 1,
             depth_mean = 10, depth_sd = 2, depth.g_mean = 0, depth.g_sd = 1,
             chl_mean = 1, chl_sd = 10)

  # The project globals create.segdata() reads.
  assign("predLayerGridDir", dir, envir = globalenv())
  assign("segdatloc", file.path(dir, "segdata.rda"), envir = globalenv())
  assign("ShapeDir", dir, envir = globalenv())
  on.exit(rm(list = c("predLayerGridDir", "segdatloc", "ShapeDir"), envir = globalenv()), add = TRUE)

  expect_warning(
    seg <- suppressMessages(create.segdata(the.data, inproj = 4326, outproj = crs,
                                           scale.factors = sf, raster.ext = ".tif", spec = spec)),
    "no chl raster for 1 of 2 months")

  expect_true(all(c("depth", "depth.g", "chl", "depth.sc", "depth.g.sc", "x.sc", "y.sc", "chl.sc") %in% names(seg)))
  # Row order is the watches' order, and the July watch has NA chl.
  expect_equal(seg$TransectID, c("1", "2"))
  expect_false(is.na(seg$chl[1]))
  expect_true(is.na(seg$chl[2]))
  # Values: depth is x / 1e4 at the cell, chl is y / 1e5, scaled with the moments.
  expect_equal(seg$depth.sc, (seg$depth - 10) / 2)
  expect_equal(seg$chl.sc[1], (seg$chl[1] - 1) / 10)
  expect_equal(seg$depth[1], 820, tolerance = 1 / 820)       # within one cell's step
  # Scaled columns come out static, then x/y, then monthly - the pre-0.54.0 order.
  sc <- grep("\\.sc$", names(seg), value = TRUE)
  expect_identical(sc, c("depth.sc", "depth.g.sc", "x.sc", "y.sc", "chl.sc"))
})

test_that("build.covariate.rasters() writes study-area copies and plots, static and monthly (cache path)", {
  # The cache path runs everything after the build itself - the study-area
  # copies and the plots - from rasters already on the analysis grid. A plot
  # call with main = NULL failed here on the first Atl IMRP acceptance run,
  # 2.5 h in; this exercises the same calls on a 10 x 10 grid.
  crs <- "EPSG:3347"
  root <- file.path(tempdir(), paste0("build-test-", Sys.getpid()))
  grid.dir <- file.path(root, "grid"); study.dir <- file.path(root, "study")
  dir.create(file.path(grid.dir, "sst"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(grid.dir, "Predgrid"), recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  gradrast <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1e5, ymin = 0, ymax = 1e5, crs = crs)
  genpredrast <- terra::crop(gradrast, terra::ext(1e4, 9e4, 1e4, 9e4))
  terra::values(genpredrast) <- 1
  fill <- function(nm, k) { r <- terra::init(gradrast, "x") / 1e4 + k; names(r) <- nm; r }
  w <- function(r, dir) terra::writeRaster(r, file.path(dir, paste0(names(r), ".tif")))
  w(fill("depth", 0), grid.dir); w(fill("depth.g", 1), grid.dir)
  for (d in c("2015-01-16", "2015-02-16")) {
    w(fill(paste0("sst.", d), 2), file.path(grid.dir, "sst"))
    w(fill(paste0("sst.g.", d), 3), file.path(grid.dir, "sst"))
  }
  for (m in 1:12) {
    w(fill(paste0("sst.", m), m), file.path(grid.dir, "Predgrid"))
    w(fill(paste0("sst.g.", m), m), file.path(grid.dir, "Predgrid"))
  }
  spec <- rbind(spec.row(var_name = "depth"), spec.row(var_name = "sst", var_type = "dynamic"))

  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  out <- suppressMessages(build.covariate.rasters(
    spec, gradrast, genpredrast, coarse.km = 10, mid.lat = 47, inproj = "EPSG:4326",
    grid.dir = grid.dir, study.dir = study.dir, raster.ext = ".tif",
    use.cache = TRUE, isobath.m = 1000, margin.km = 100, make.plots = TRUE))

  expect_identical(out$sst$dates, c("2015-01-16", "2015-02-16"))
  expect_null(out$depth$dates)
  # Study-area copies: same names, cropped to genpredrast.
  expect_true(all(file.exists(file.path(study.dir, c("depth.tif", "depth.g.tif")))))
  expect_true(all(file.exists(file.path(study.dir, "sst", c("sst.2015-01-16.tif", "sst.g.2015-02-16.tif")))))
  expect_true(all(file.exists(file.path(study.dir, "Predgrid", paste0(c("sst.", "sst.g."), rep(1:12, each = 2), ".tif")))))
  d <- terra::rast(file.path(study.dir, "depth.tif"))
  expect_true(terra::compareGeom(d, genpredrast, stopOnError = FALSE))
})

test_that("dynamic.env.covar.names() returns only in_dsm rows, and every row for a pre-#185 table (0.56.0)", {
  old <- if (exists("env_covar_spec", envir = globalenv())) get("env_covar_spec", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) rm("env_covar_spec", envir = globalenv()) else assign("env_covar_spec", old, envir = globalenv()))
  # The registry with a covariate not yet in any formula: chl must not be
  # averaged into the seasonal grid (old grids have no chl.1 ... chl.12).
  assign("env_covar_spec", rbind(spec.row(var_name = "depth"),
                                 spec.row(var_name = "sst", var_type = "dynamic"),
                                 spec.row(var_name = "chl", var_type = "dynamic", in_dsm = FALSE)),
         envir = globalenv())
  expect_identical(dynamic.env.covar.names(), c("sst", "sst.g"))
  # The table as it was before #185 (no in_dsm column): every dynamic row.
  assign("env_covar_spec", tibble::tibble(var_name = c("depth", "sst"), var_type = c("static", "dynamic"),
                                          do_gradient = c(TRUE, TRUE)), envir = globalenv())
  expect_identical(dynamic.env.covar.names(), c("sst", "sst.g"))
})

test_that("gap_fill = 'nearest' is accepted for dynamic rows only (0.57.0)", {
  expect_silent(check.env.covar.spec(spec.row(var_type = "dynamic", gap_fill = "nearest")))
  expect_error(check.env.covar.spec(spec.row(gap_fill = "nearest")), "dynamic covariates only")
})

test_that("fill.nearest.cells fills gaps ring by ring and never changes a value", {
  # 5 x 5 raster with values 1..25 and a 3 x 3 hole in the middle: the ring of
  # 8 cells is one cell from data, the centre two cells.
  m <- matrix(as.numeric(1:25), 5, 5)
  m[2:4, 2:4] <- NA
  r <- terra::rast(m)
  one <- fill.nearest.cells(r, passes = 1)
  # One pass fills the ring but not the centre.
  expect_equal(one$n.filled, 8)
  expect_true(is.na(terra::values(one$r)[13]))
  two <- fill.nearest.cells(r, passes = 2)
  expect_equal(two$n.filled, 9)
  expect_false(anyNA(terra::values(two$r)))
  # Cells that had data are untouched, to the bit.
  had <- !is.na(terra::values(r))
  expect_identical(terra::values(two$r)[had], terra::values(r)[had])
  # A raster with no gaps comes back identical and reports 0.
  full <- terra::rast(matrix(as.numeric(1:9), 3))
  f <- fill.nearest.cells(full, passes = 3)
  expect_equal(f$n.filled, 0)
  expect_identical(terra::values(f$r), terra::values(full))
})
