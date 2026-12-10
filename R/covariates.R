# covariates.R - the environmental covariate registry (issue #185, 0.54.0)
#
# Until 0.54.0 every DSM covariate (depth, depth.g, sst, sst.g) was written out
# by name at every stage: 00.02 read and gridded each one in its own block,
# 00.03 loaded and scaled each one by name, create.segdata() extracted each one
# by name, and create.dsm.data() selected each one by name. Adding a covariate
# meant touching all of them. Now one table, env_covar_spec in the project's
# analysis_settings.R, describes every covariate, and these functions do the
# work for whatever rows it holds:
#
#   check.env.covar.spec()     validate the table (fails early on a typo)
#   env.covar.columns()        the column names a set of rows produces
#   read.covariate.source()    netCDF -> SpatRaster at source resolution
#   distance.covariate()       distance to the coast or to an isobath
#   build.covariate.rasters()  everything 00.02 does per covariate
#
# The registry's depth and sst rows reproduce the pre-0.54.0 outputs exactly
# (same files, same layer names, same arithmetic in the same order); that was
# the acceptance test for the refactor, run on Atl IMRP against job 18ca855.


#' Validate the covariate registry
#'
#' Checks that \code{spec} (the project's \code{env_covar_spec}) has every
#' column the registry functions read, with sensible values, so a typo fails
#' here rather than as a missing file or an empty column several steps later.
#'
#' One row per base covariate. The columns are:
#' \describe{
#'   \item{var_name}{Covariate name as it appears in segment data, the
#'     prediction grid and formulae. Must not end in a digit:
#'     \code{create.seasonal.predgrid()} drops every column ending in a digit
#'     as a monthly column, so a covariate called e.g. \code{"chl2"} would be
#'     silently removed from every prediction grid.}
#'   \item{var_type}{\code{"static"} (one raster) or \code{"dynamic"} (one
#'     raster per month, matched to each segment's month, and a monthly
#'     climatology for the prediction grid).}
#'   \item{do_gradient}{Also build \code{<var_name>.g}, the Belkin-O'Reilly
#'     gradient per km (\code{\link{fine.gradient}}).}
#'   \item{src_folder, src_pattern, netcdf_vars}{Where the source netCDF(s)
#'     are, the file-name regex, and the variable to read
#'     (\code{\link{import.netCDF}}).}
#'   \item{transform}{\code{"none"}, \code{"negate"} (ETOPO altitude to depth)
#'     or \code{"log10"} (chlorophyll).}
#'   \item{derive}{\code{"none"}, or for a static row \code{"dist.coast"} or
#'     \code{"dist.shelf"}: the source (depth) is turned into a distance by
#'     \code{\link{distance.covariate}} instead of being gridded as it is.}
#'   \item{clamp_lower, na_fill}{\code{fine.gradient()}'s \code{clamp.lower}
#'     (\code{NA} for none) and \code{fill}.}
#'   \item{gap_fill}{(dynamic rows) \code{"none"}, \code{"climatology"} or
#'     \code{"nearest"}.
#'     \describe{
#'       \item{\code{"climatology"}}{fills a cell missing in one month from
#'         that cell's mean for the same calendar month over all years, at
#'         source resolution, before gridding. For ocean colour, which has no
#'         data under cloud or in winter darkness.}
#'       \item{\code{"nearest"}}{(0.57.0, #185) fills cells still NA on the
#'         analysis grid AFTER gridding from their neighbours, up to
#'         \code{nearest.passes} cells out (\code{\link{fill.nearest.cells}}).
#'         For satellite altimetry, which masks a strip along the coast: on Atl
#'         IMRP 7 of 15,991 prediction cells had no sea level anomaly or eddy
#'         kinetic energy in any month, and 00.03 builds the prediction cells
#'         from the \code{in_dsm} covariates, so with \code{in_dsm = TRUE}
#'         those cells would vanish from every prediction. Only NA cells
#'         change; every value the source provides is kept as it was.}
#'     }}
#'   \item{valid_min, valid_max}{Plausibility bounds on the source after the
#'     transform (\code{NA} for none). A layer outside them stops 00.02: on
#'     2026-10-19 a corrupt SST file reached the models with values up to 1e35.}
#'   \item{units}{Units of the covariate, for reports.}
#'   \item{in_dsm}{Whether the covariate (and gradient) is in
#'     \code{dsm.covars.ns}, the set 01.90's NA filter drops segments on. A
#'     covariate no formula uses should be \code{FALSE}, or segments are lost
#'     for nothing.}
#'   \item{in_extrap}{Whether it is in \code{extrap.covars}, which 01.95
#'     assesses novelty over.}
#' }
#'
#' @param spec data.frame, the registry.
#' @return \code{spec}, invisibly; stops on the first problem found.
#' @export
check.env.covar.spec <- function(spec) {
  checkmate::expect_data_frame(spec, min.rows = 1)
  needed <- c("var_name", "var_type", "do_gradient", "src_folder", "src_pattern",
              "netcdf_vars", "transform", "derive", "clamp_lower", "na_fill",
              "gap_fill", "valid_min", "valid_max", "units", "in_dsm", "in_extrap")
  missing <- setdiff(needed, names(spec))
  if (length(missing))
    stop("env_covar_spec is missing column(s): ", paste(missing, collapse = ", "))

  # Names: unique, and none ending in a digit (see @details).
  if (anyDuplicated(spec$var_name))
    stop("env_covar_spec: duplicate var_name ", spec$var_name[duplicated(spec$var_name)][1])
  bad <- spec$var_name[grepl("[0-9]$", spec$var_name)]
  if (length(bad))
    stop("env_covar_spec: var_name must not end in a digit (create.seasonal.predgrid() ",
         "drops such columns as monthly): ", paste(bad, collapse = ", "))

  # Enumerated columns.
  stopifnot(all(spec$var_type %in% c("static", "dynamic")),
            all(spec$transform %in% c("none", "negate", "log10")),
            all(spec$derive %in% c("none", "dist.coast", "dist.shelf")),
            all(spec$gap_fill %in% c("none", "climatology", "nearest")),
            is.logical(spec$do_gradient), is.logical(spec$na_fill),
            is.logical(spec$in_dsm), is.logical(spec$in_extrap),
            !anyNA(spec$do_gradient), !anyNA(spec$in_dsm), !anyNA(spec$in_extrap))

  # Combinations that would not mean anything.
  bad <- spec$var_name[spec$derive != "none" & spec$var_type != "static"]
  if (length(bad))
    stop("env_covar_spec: a derived (distance) covariate must be static: ", paste(bad, collapse = ", "))
  bad <- spec$var_name[spec$gap_fill != "none" & spec$var_type != "dynamic"]
  if (length(bad))
    stop("env_covar_spec: gap_fill applies to dynamic covariates only: ", paste(bad, collapse = ", "))
  invisible(spec)
}


#' Column names a set of registry rows produces
#'
#' Each row gives \code{var_name}, plus \code{var_name.g} when it has
#' \code{do_gradient}, in registry order. With the registry's depth and sst rows
#' that is \code{c("depth", "depth.g", "sst", "sst.g")}, the order the columns
#' have always had in segment data.
#'
#' @param spec The registry (\code{env_covar_spec}).
#' @param which \code{"all"} rows, or only those flagged \code{in_dsm} or
#'   \code{in_extrap}.
#' @param types Which \code{var_type}s to include.
#' @return character vector of column names (no \code{x}/\code{y}).
#' @export
env.covar.columns <- function(spec = env_covar_spec,
                              which = c("all", "dsm", "extrap"),
                              types = c("static", "dynamic")) {
  which <- match.arg(which)
  checkmate::expect_subset(types, c("static", "dynamic"))
  rows <- spec[spec$var_type %in% types, , drop = FALSE]
  if (which == "dsm")    rows <- rows[rows$in_dsm, , drop = FALSE]
  if (which == "extrap") rows <- rows[rows$in_extrap, , drop = FALSE]
  # One name, or the name and its gradient, per row, kept in row order.
  unlist(purrr::map2(rows$var_name, rows$do_gradient,
                     function(n, g) if (isTRUE(g)) c(n, paste0(n, ".g")) else n),
         use.names = FALSE) %>%
    as.character()
}


#' Read one registry covariate's source at its own resolution
#'
#' Reads the netCDF(s) a registry row names, applies its transform, stops on
#' implausible values, and for a monthly row names the layers
#' \code{<var_name>.YYYY-MM-16} and fills gaps if the row asks for it.
#'
#' Monthly layers are stamped on the 16th whatever day the product uses (ERDDAP
#' MUR uses the 16th, OC-CCI the 1st), because 00.04 matches a segment to its
#' month as \code{YYYY-MM-16}. Two layers in the same month stop: that would be
#' a duplicated download, and averaging it into the climatology twice would
#' weight that year double.
#'
#' @param row One row of the registry (a one-row data frame).
#' @param inproj CRS of the netCDF coordinates (\code{latlongproj}).
#' @return SpatRaster at source resolution, in \code{inproj}.
#' @export
read.covariate.source <- function(row, inproj) {
  checkmate::expect_data_frame(row, nrows = 1)
  nm <- row$var_name

  # plot = FALSE (0.58.0): no plot per source layer. A monthly product here is
  # hundreds of layers, and over the whole registry they exhausted the knitr
  # graphics device on dave_workstation (Atlantic-DSM #185 Part 3, job
  # 21bdf43). build.covariate.rasters() still plots each covariate's
  # study-area copy and its monthly climatology, which is what 00.02 shows.
  r <- import.netCDF(folder = row$src_folder, pattern = row$src_pattern,
                     variable = row$netcdf_vars, inproj = inproj,
                     plot = FALSE)

  # Transform. `* -1`, not unary minus, is what 00.02 always used for depth.
  r <- switch(row$transform,
              none   = r,
              negate = r * -1,
              log10  = log10(r))

  if (row$var_type == "static") {
    names(r) <- nm
  } else {
    # Rename every layer to <name>.YYYY-MM-16, from the date the layer name
    # ends with. For MUR SST this is the name ncdf.to.raster() already gave.
    d <- stringr::str_extract(names(r), "[0-9]{4}-[0-9]{2}-[0-9]{2}$")
    if (anyNA(d))
      stop("read.covariate.source: ", nm, " layer(s) without a date: ",
           paste(head(names(r)[is.na(d)], 5), collapse = ", "))
    ym <- substr(d, 1, 7)
    if (anyDuplicated(ym))
      stop("read.covariate.source: ", nm, " has more than one layer for ",
           paste(unique(ym[duplicated(ym)]), collapse = ", "),
           " - a file downloaded twice?")
    names(r) <- paste0(nm, ".", ym, "-16")
    # Layers are deliberately left in the order the files were listed in, NOT
    # sorted by date. rast.monthly.mean() sums each month's layers in layer
    # order, and floating-point addition is not associative, so sorting would
    # change the climatology in its last bits - and the registry refactor was
    # checked to reproduce the pre-0.54.0 rasters bit for bit.
  }

  # Plausibility, before anything is built from it. On 2026-10-19 the 2011
  # SST file held garbage up to +/-3.4e38 in 24-35% of cells for Jun-Dec with
  # the right file size; nothing stopped it until 01.95's covariance matrix
  # went singular.
  if (!is.na(row$valid_min) || !is.na(row$valid_max)) {
    rng <- terra::minmax(r, compute = TRUE)
    lo <- if (is.na(row$valid_min)) -Inf else row$valid_min
    hi <- if (is.na(row$valid_max)) Inf else row$valid_max
    bad <- colnames(rng)[rng["min", ] < lo | rng["max", ] > hi]
    if (length(bad))
      stop(sprintf("%s outside [%g, %g] %s in %d layer(s): %s. The source netCDF is probably corrupt - re-download it.",
                   nm, lo, hi, row$units, length(bad), paste(bad, collapse = ", ")))
  }

  # Gap fill from the same calendar month's mean over all years, at source
  # resolution (dynamic rows with gap_fill = "climatology"). Land is NA in
  # every year, so its climatology is NA and it stays NA.
  if (row$gap_fill == "climatology") {
    mnth <- as.integer(substr(names(r), nchar(nm) + 7, nchar(nm) + 8))
    clim <- purrr::map(1:12, rast.monthly.mean, r = r, na.rm = TRUE)
    before <- terra::global(is.na(r), "sum")[, 1]
    filled <- purrr::map(seq_len(terra::nlyr(r)),
                         function(i) terra::cover(r[[i]], clim[[mnth[i]]]))
    r2 <- terra::rast(filled)
    names(r2) <- names(r)
    after <- terra::global(is.na(r2), "sum")[, 1]
    message(sprintf("%s: climatology gap fill filled %.1f%% of the missing cells (%d of %d, all layers)",
                    nm, 100 * sum(before - after) / max(1, sum(before)),
                    sum(before - after), sum(before)))
    r <- r2
  }
  r
}


#' Distance to the coast, or signed distance to an isobath, on the analysis grid
#'
#' Computes the distance on a fine grid nested in \code{coarse}, as
#' \code{\link{fine.gradient}} does for gradients, and reduces it to
#' \code{coarse} with \code{GRADIENT_AGG_FUN}. Distances are Euclidean in
#' \code{coarse}'s CRS (\code{segProj}, an equal-area projection), in km.
#'
#' \describe{
#'   \item{\code{"coast"}}{km from each cell to the nearest land cell (depth
#'     <= 0, i.e. ETOPO altitude >= 0). Land is 0. Straight-line, not
#'     over-water.}
#'   \item{\code{"isobath"}}{km to the \code{isobath.m} contour, POSITIVE on
#'     the shallow side (depth < \code{isobath.m}, land included) and NEGATIVE
#'     on the deep side (Dave, 2026-12-02). Measured as the distance from a
#'     cell to the nearest cell on the other side, so it is within half a fine
#'     cell of the distance to the contour line itself.}
#' }
#'
#' \strong{Why the grid is widened by \code{margin.km}.} The nearest coast or
#' isobath can lie outside the analysis grid - an offshore cell's nearest land
#' may be beyond the study area. So the distance is computed over
#' \code{coarse} extended by \code{margin.km} on every side and cropped back.
#' A distance up to \code{margin.km} is then exact (anything nearer would be
#' inside the widened grid); a larger one may be an overestimate, and the
#' function warns with the count of such cells.
#'
#' \strong{Why 1000 m for the shelf break} is recorded beside
#' \code{SHELF_BREAK_DEPTH_M} in \code{analysis_settings.R}: in this region
#' the 200 m isobath encloses 17 separate deep basins on the shelf, and 1000 m
#' encloses none.
#'
#' @param depth.src SpatRaster of depth in m, positive down (ETOPO altitude
#'   negated), at source resolution.
#' @param coarse SpatRaster template - the buffered analysis grid (gradrast).
#' @param coarse.km numeric(1). Cell length of \code{coarse} in km.
#' @param mid.lat numeric(1). Study area centre latitude, for the fine-grid
#'   factor (\code{\link{gradient.disagg.factor}}).
#' @param kind \code{"coast"} or \code{"isobath"}.
#' @param isobath.m numeric(1). The isobath depth in m, for \code{kind =
#'   "isobath"}.
#' @param margin.km numeric(1). How far beyond \code{coarse} to look.
#' @return SpatRaster on \code{coarse}, km.
#' @export
distance.covariate <- function(depth.src, coarse, coarse.km, mid.lat,
                               kind = c("coast", "isobath"),
                               isobath.m = NULL, margin.km = 500) {
  kind <- match.arg(kind)
  checkmate::expect_class(depth.src, "SpatRaster")
  checkmate::expect_class(coarse, "SpatRaster")
  checkmate::expect_number(coarse.km, lower = 0, finite = TRUE)
  checkmate::expect_number(margin.km, lower = 0, finite = TRUE)
  if (kind == "isobath") checkmate::expect_number(isobath.m, lower = 0, finite = TRUE)

  # The widened grid: whole coarse cells added on every side, so it nests
  # with `coarse` exactly and the final crop returns coarse's geometry. Then
  # the fine grid inside it, at the same factor fine.gradient() uses for this
  # source.
  n <- gradient.disagg.factor(depth.src, coarse.km, mid.lat)
  wide <- terra::extend(terra::rast(coarse), ceiling(margin.km / coarse.km))
  fine <- if (n > 1) terra::disagg(wide, fact = n) else wide
  message(sprintf("  distance (%s): fine grid factor %d, cell %.3f km, %d x %d cells",
                  kind, n, coarse.km / n, terra::nrow(fine), terra::ncol(fine)))

  d <- terra::project(depth.src, fine, method = "average", threads = TRUE)

  # Map units to km: segProj is in metres for every SubProject, but the CRS
  # says so, so read it rather than assume.
  to.km <- terra::linearUnits(fine) / 1000
  if (!isTRUE(to.km > 0))
    stop("distance.covariate: the analysis grid's CRS has no linear unit; it must be projected.")

  # terra::distance() on a raster gives, for every NA cell, the distance to the
  # nearest non-NA cell, and 0 for non-NA cells. So each call below marks the
  # TARGET cells as non-NA and everything else NA.
  dist.to <- function(target) {
    tgt <- terra::ifel(target, 1, NA)
    terra::distance(tgt) * to.km
  }

  out <- if (kind == "coast") {
    dist.to(d <= 0)                                   # land is the target
  } else {
    shallow <- d < isobath.m
    to.deep    <- dist.to(!shallow)                   # from shallow cells
    to.shallow <- dist.to(shallow)                    # from deep cells
    terra::ifel(shallow, to.deep, -to.shallow)
  }
  # Cells the source does not cover (outside the ETOPO download) stay NA.
  out <- terra::mask(out, d)

  if (n > 1)
    out <- terra::aggregate(out, fact = n, fun = GRADIENT_AGG_FUN, na.rm = TRUE)
  out <- terra::crop(out, coarse)

  far <- terra::global(abs(out) > margin.km, "sum", na.rm = TRUE)[1, 1]
  if (far > 0)
    warning(sprintf(paste0("distance.covariate (%s): %d cell(s) are more than margin.km = %g km ",
                           "from the nearest %s, so their distance may be an overestimate. ",
                           "Raise the margin if they matter."),
                    kind, far, margin.km, if (kind == "coast") "land" else "isobath"),
            immediate. = TRUE)
  out
}


#' Build every registry covariate on the analysis grid (00.02's body)
#'
#' For each row of \code{spec}, in order:
#' \enumerate{
#'   \item read the source (\code{\link{read.covariate.source}}), or with
#'     \code{use.cache} read back the analysis-grid rasters an earlier run
#'     wrote;
#'   \item project it onto the fine grid and reduce it to \code{gradrast}
#'     with its gradient (\code{\link{fine.gradient}}), or derive a distance
#'     (\code{\link{distance.covariate}});
#'   \item for a monthly row, also the monthly climatology (mean of each
#'     calendar month over all years at source resolution, then gridded the
#'     same way), which the prediction grid uses;
#'   \item write the unmasked analysis-grid rasters to \code{grid.dir} (what
#'     \code{create.segdata()} extracts from, and the cache);
#'   \item crop and mask them to \code{genpredrast} and write those copies to
#'     \code{study.dir} (what 00.03 reads).
#' }
#'
#' File layout, unchanged from before 0.54.0 for depth and sst: a static row
#' writes \code{<dir>/<name><ext>} (and \code{<name>.g<ext>}); a monthly row
#' writes \code{<dir>/<name>/<name>.YYYY-MM-16<ext>} (and \code{<name>.g.*}),
#' and its climatology \code{<dir>/Predgrid/<name>.M<ext>} for M = 1..12.
#'
#' Rows are built one at a time and their rasters released, so peak memory is
#' that of the largest covariate, not of all of them.
#'
#' @param spec The registry.
#' @param gradrast,genpredrast The buffered unmasked analysis grid and the
#'   masked one, from 00.02.
#' @param coarse.km \code{predgridCellLength}.
#' @param mid.lat Study area centre latitude.
#' @param inproj CRS of the netCDF sources (\code{latlongproj}).
#' @param grid.dir,study.dir \code{predLayerGridDir} and
#'   \code{predLayerStudyAreaDir}.
#' @param raster.ext \code{ENV_RASTER_EXT}.
#' @param use.cache Read the analysis-grid rasters back from \code{grid.dir}
#'   instead of rebuilding them (\code{use.env.raster.cache}).
#' @param isobath.m,margin.km For distance rows; see
#'   \code{\link{distance.covariate}}.
#' @param make.plots Plot each covariate's study-area copy.
#' @param nearest.passes For \code{gap_fill = "nearest"} rows: how many cells out
#'   a gap may be filled from (\code{\link{fill.nearest.cells}}). 3 analysis-grid
#'   cells (~30 km at 10 km) covers altimetry's coastal mask on Atl IMRP.
#' @return Named list, one element per row: \code{dates}, the
#'   \code{YYYY-MM-16} dates a monthly row has rasters for (\code{NULL} for
#'   static rows). Invisibly.
#' @export
build.covariate.rasters <- function(spec, gradrast, genpredrast, coarse.km, mid.lat,
                                    inproj, grid.dir, study.dir, raster.ext,
                                    use.cache = FALSE,
                                    isobath.m = SHELF_BREAK_DEPTH_M,
                                    margin.km = DIST_SEARCH_MARGIN_KM,
                                    make.plots = TRUE,
                                    nearest.passes = 3) {
  check.env.covar.spec(spec)
  checkmate::expect_class(gradrast, "SpatRaster")
  checkmate::expect_class(genpredrast, "SpatRaster")
  checkmate::expect_choice(raster.ext, c(".img", ".tif"))
  checkmate::expect_flag(use.cache)
  checkmate::expect_count(nearest.passes, positive = TRUE)

  # Write a raster to <dir>/<layer name><ext>, one file per layer.
  write.layers <- function(r, dir) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    terra::writeRaster(r, file.path(dir, paste0(names(r), raster.ext)), overwrite = TRUE)
  }
  # Crop and mask to the study-area grid (what 00.03 reads), keeping names.
  to.study <- function(r) {
    out <- terra::crop(r, genpredrast) %>% terra::mask(genpredrast)
    names(out) <- names(r)
    out
  }
  # One colour scale across all panels. terra::plot() stretches each panel to
  # its own range by default, so twelve monthly maps all look alike and the
  # seasonal swing - the thing that changes - is invisible.
  # No `main` argument: terra::plot() takes its panel titles from the layer
  # names, and passing main = NULL makes it fail with "cannot replicate NULL
  # to a non-zero length" (found on the first Atl IMRP acceptance run, after
  # 2.5 h of building).
  plot.shared <- function(r)
    if (make.plots) terra::plot(r, range = range(terra::minmax(r), finite = TRUE))

  out <- list()
  for (i in seq_len(nrow(spec))) {
    row <- spec[i, , drop = FALSE]
    nm  <- row$var_name
    grad.nm <- paste0(nm, ".g")
    clamp <- if (is.na(row$clamp_lower)) NULL else row$clamp_lower

    if (row$var_type == "static") {
      ###---------------------------------------------------------------------
      ### Static: one raster (and maybe its gradient)
      if (use.cache) {
        covar <- terra::rast(file.path(grid.dir, paste0(nm, raster.ext)))
        grad  <- if (row$do_gradient) terra::rast(file.path(grid.dir, paste0(grad.nm, raster.ext))) else NULL
      } else {
        src <- read.covariate.source(row, inproj)
        if (row$derive == "none") {
          message(nm, ": projecting", if (row$do_gradient) " and computing gradient", ".")
          b <- fine.gradient(src, gradrast, coarse.km, mid.lat,
                             clamp.lower = clamp, fill = row$na_fill,
                             gradient = row$do_gradient)
          covar <- b$covar
          grad  <- b$grad
        } else {
          message(nm, ": deriving ", row$derive, ".")
          covar <- distance.covariate(src, gradrast, coarse.km, mid.lat,
                                      kind = if (row$derive == "dist.coast") "coast" else "isobath",
                                      isobath.m = isobath.m, margin.km = margin.km)
          grad <- NULL
        }
        names(covar) <- nm
        if (!is.null(grad)) names(grad) <- grad.nm

        # A static source with no gaps (ETOPO) should cover the whole grid.
        # Checked rather than assumed: a study area reaching past the edge of
        # the download would leave NA cells, and the gradient eroded around
        # them. See GRADIENT_NA_FILL_PASSES.
        if (!row$na_fill && terra::global(is.na(covar), "sum")[1, 1] > 0)
          warning(nm, " has NA cells on the analysis grid", if (!is.null(grad)) paste0(", so ", grad.nm, " is eroded around each gap"),
                  ". See GRADIENT_NA_FILL_PASSES in analysis_settings.R.", immediate. = TRUE)

        write.layers(covar, grid.dir)
        if (!is.null(grad)) write.layers(grad, grid.dir)
      }

      # Study-area copies, for 00.03.
      write.layers(to.study(covar), study.dir)
      if (!is.null(grad)) {
        g.study <- to.study(grad)
        write.layers(g.study, study.dir)
      }
      # Plot the gradient where there is one (as 00.02 always plotted
      # depth.g), otherwise the covariate.
      if (make.plots) terra::plot(if (!is.null(grad)) g.study else to.study(covar),
                                  main = if (!is.null(grad)) grad.nm else nm)
      out[[nm]] <- list(dates = NULL)

    } else {
      ###---------------------------------------------------------------------
      ### Monthly: one raster per month, and a monthly climatology
      grid.sub  <- file.path(grid.dir, nm)
      grid.pg   <- file.path(grid.dir, "Predgrid")
      study.sub <- file.path(study.dir, nm)
      study.pg  <- file.path(study.dir, "Predgrid")
      ext.re <- paste0("\\", raster.ext, "$")

      if (use.cache) {
        covar <- terra::rast(list.files(grid.sub, paste0("^", nm, "\\.\\d.*", ext.re), full.names = TRUE))
        grad  <- if (row$do_gradient)
          terra::rast(list.files(grid.sub, paste0("^", nm, "\\.g\\..*", ext.re), full.names = TRUE)) else NULL
        mnthly   <- terra::rast(file.path(grid.pg, paste0(nm, ".", 1:12, raster.ext)))
        mnthly.g <- if (row$do_gradient) terra::rast(file.path(grid.pg, paste0(grad.nm, ".", 1:12, raster.ext))) else NULL
      } else {
        src <- read.covariate.source(row, inproj)

        # Measured 2026-08-26 on NL_EXPL_DRL_RA at predgridCellLength = 2 for
        # sst: this dominated a 41.1 min whole-step render. 204 monthly layers,
        # fine grid 1 km (N = 2), analysis grid 597 x 432, peak ~41 GB
        # resident. Reference machine, 80 logical cores / 512 GB. Cost scales
        # with layer count x fine-grid cells.
        message(nm, ": projecting", if (row$do_gradient) " and computing gradients", " (", terra::nlyr(src), " monthly layers).")
        b <- fine.gradient(src, gradrast, coarse.km, mid.lat,
                           clamp.lower = clamp, fill = row$na_fill,
                           gradient = row$do_gradient)
        covar <- b$covar; names(covar) <- names(src)
        grad  <- b$grad
        # <name>.YYYY-MM-16 -> <name>.g.YYYY-MM-16
        if (!is.null(grad)) names(grad) <- paste0(grad.nm, substring(names(src), nchar(nm) + 1))

        # Monthly means across years, for the prediction grid. Averaged at
        # SOURCE resolution and differentiated on the fine grid, exactly like
        # the individual months above, so the predgrid covariate and the
        # segdata covariate are the same variable (before 2026-08-26 they
        # were not, and sst.g differed by an order of magnitude - #11). A
        # gap-filled product averages over the years that have a value.
        mnthly.src <- purrr::map(1:12, rast.monthly.mean, r = src,
                                 na.rm = row$gap_fill == "climatology") %>% terra::rast()
        names(mnthly.src) <- paste0(nm, ".", 1:12)
        m <- fine.gradient(mnthly.src, gradrast, coarse.km, mid.lat,
                           clamp.lower = clamp, fill = row$na_fill,
                           gradient = row$do_gradient)
        mnthly   <- m$covar; names(mnthly) <- paste0(nm, ".", 1:12)
        mnthly.g <- m$grad
        if (!is.null(mnthly.g)) names(mnthly.g) <- paste0(grad.nm, ".", 1:12)
        rm(src, mnthly.src, b, m)

        message("Saving unmasked analysis-grid rasters for ", nm, " (the cache).")
        write.layers(covar, grid.sub)
        if (!is.null(grad)) write.layers(grad, grid.sub)
        write.layers(mnthly, grid.pg)
        if (!is.null(mnthly.g)) write.layers(mnthly.g, grid.pg)
      }

      # Nearest-cell fill (gap_fill = "nearest", 0.57.0, #185). Done here,
      # after both the build and the cache branch, so a run with
      # use.cache = TRUE also fills a cache built before 0.57.0 - and then
      # rewrites the cache, so create.segdata() (which reads these unmasked
      # analysis-grid rasters) sees the same filled values as the prediction
      # grid. Only cells that were NA change, so a re-run on an already
      # filled cache finds nothing to do and writes nothing.
      if (row$gap_fill == "nearest") {
        f <- fill.nearest.cells(covar, passes = nearest.passes, what = nm)
        fm <- fill.nearest.cells(mnthly, passes = nearest.passes, what = paste(nm, "climatology"))
        if (f$n.filled > 0) { covar <- f$r; write.layers(covar, grid.sub) }
        if (fm$n.filled > 0) { mnthly <- fm$r; write.layers(mnthly, grid.pg) }
        # A gradient is differentiated from the unfilled field, so its edge
        # cells are NA for the same reason; fill them the same way.
        if (!is.null(grad)) {
          fg <- fill.nearest.cells(grad, passes = nearest.passes, what = grad.nm)
          if (fg$n.filled > 0) { grad <- fg$r; write.layers(grad, grid.sub) }
        }
        if (!is.null(mnthly.g)) {
          fmg <- fill.nearest.cells(mnthly.g, passes = nearest.passes, what = paste(grad.nm, "climatology"))
          if (fmg$n.filled > 0) { mnthly.g <- fmg$r; write.layers(mnthly.g, grid.pg) }
        }
      }

      # Study-area copies: the climatology for 00.03's prediction grid, and
      # the individual months (not plotted - over 200 layers).
      mn.study <- to.study(mnthly)
      write.layers(mn.study, study.pg)
      plot.shared(mn.study)
      if (!is.null(mnthly.g)) {
        mng.study <- to.study(mnthly.g)
        write.layers(mng.study, study.pg)
        plot.shared(mng.study)
      }
      write.layers(to.study(covar), study.sub)
      if (!is.null(grad)) write.layers(to.study(grad), study.sub)

      out[[nm]] <- list(dates = sort(sub(paste0("^", nm, "\\."), "", names(covar))))
    }
    gc()
  }
  invisible(out)
}


#' Fill NA cells of a raster from their neighbours, ring by ring
#'
#' Each pass replaces every NA cell that has at least one non-NA cell among its
#' 8 neighbours by the mean of those neighbours (\code{terra::focal()} with
#' \code{na.policy = "only"}), so a gap is filled from its edge inwards, one
#' cell per pass. Cells that hold a value are never changed. Used by
#' \code{\link{build.covariate.rasters}} for registry rows with
#' \code{gap_fill = "nearest"} (#185): satellite altimetry masks a coastal strip,
#' and a covariate in \code{dsm.covars.ns} that is NA in a cell removes that
#' prediction cell in 00.03.
#'
#' Land is filled as well, up to \code{passes} cells inland. That is harmless:
#' a prediction cell exists only where every \code{in_dsm} covariate has a
#' value, and SST is NA over land, so a filled land cell never becomes a
#' prediction cell, and no segment lies on land.
#'
#' @param r SpatRaster, any number of layers (each filled on its own).
#' @param passes Integer >= 1, the most cells out a gap is filled from.
#' @param what Label for the message.
#' @return List: \code{r}, the filled raster (layer names kept), and
#'   \code{n.filled}, the number of cell-layers that changed from NA.
#' @examples
#' r <- terra::rast(matrix(c(1, 2, NA, 4, NA, NA, 7, 8, 9), 3))
#' fill.nearest.cells(r, passes = 1)$n.filled
#' @export
fill.nearest.cells <- function(r, passes = 3, what = names(r)[1]) {
  checkmate::expect_class(r, "SpatRaster")
  checkmate::expect_count(passes, positive = TRUE)
  checkmate::expect_string(what)

  # NA count per layer before, so the message can say what changed.
  before <- terra::global(is.na(r), "sum")[, 1]
  out <- r
  for (k in seq_len(passes)) {
    # 3x3 window of weights 1; fun = mean over the non-NA neighbours.
    # na.policy = "only" computes the focal value ONLY where the centre cell is
    # NA, and returns the centre value unchanged elsewhere - so a cell with
    # data is never smoothed. na.rm = TRUE makes an NA cell with any data
    # neighbour take their mean; one with none stays NA for the next pass.
    out <- terra::focal(out, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  names(out) <- names(r)
  after <- terra::global(is.na(out), "sum")[, 1]
  n.filled <- sum(before - after)
  if (n.filled > 0)
    message(sprintf("%s: nearest-cell fill (%d pass%s) filled %d cell-layers over %d layer(s); %d NA cell-layers remain (land beyond the fill, or gaps wider than %d cells)",
                    what, passes, if (passes == 1) "" else "es", n.filled,
                    terra::nlyr(r), sum(after), passes))
  list(r = out, n.filled = n.filled)
}
