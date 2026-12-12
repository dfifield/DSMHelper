# ECSAS rows ready for create.survey.data(), and the aerial transect table.
#
# Both moved here from Atlantic-DSM's 00.01_Extract_data.Rmd (0.60.0), which
# built them by hand after ECSASconnect::ECSAS.extract().


#' Source prefixes for ECSAS survey, watch and transect IDs
#'
#' The prefix \code{\link{ecsas.survey.rows}} puts on each ECSAS ID, by
#' \code{SurveyType}. Once ECSAS ship, ECSAS aerial and SOMEC rows are stacked
#' in one \code{the.data}, a bare Access number could belong to any of them,
#' so every watch, survey (\code{CruiseID}) and aerial transect ID carries its
#' source. Code that looks up an ECSAS ID in \code{the.data} (the
#' fishing-affected watches, \code{ECSAS.sighting.remove}) prefixes it with
#' the same value, e.g. \code{paste0(ecsas.id.prefix[["Ship"]], id)}.
#'
#' @format Named character vector: \code{Ship = "ECSAS_shp_"},
#'   \code{Aerial = "ECSAS_air_"}.
#' @export
ecsas.id.prefix <- c(Ship = "ECSAS_shp_", Aerial = "ECSAS_air_")


#' Prepare ECSAS extraction rows for create.survey.data()
#'
#' Takes rows of \code{ECSASconnect::ECSAS.extract()} (ship, aerial, or both,
#' with a \code{SurveyType} column) and returns them in the form
#' \code{\link{create.survey.data}} takes:
#' \itemize{
#'   \item \strong{IDs prefixed by source.} \code{CruiseID}, \code{WatchID}
#'     and (aerial) \code{AerialTransectID} become character, prefixed with
#'     \code{prefix[SurveyType]} (\code{\link{ecsas.id.prefix}}), so they stay
#'     distinct from the other survey type's and from SOMEC's once stacked.
#'     Observation IDs (\code{FlockID}) are left as integers:
#'     \code{dsm::dummy_ddf()} wants integer object IDs.
#'   \item \strong{\code{TransectID}}: the prefixed aerial transect on aerial
#'     rows, which \code{create.survey.data()} keeps on each watch; \code{NA}
#'     on ship rows, which have no transect.
#'   \item \strong{\code{WhatCount} 2 on aerial rows}: all birds counted, in
#'     and out of transect. The column is returned as double, the type
#'     \code{the.data$watches} has always had.
#'   \item \strong{Aerial watches not placed from a GPS track are dropped}
#'     (\code{drop.untracked}). \code{ECSAS.extract()} returns a transect with
#'     no complete track as one watch per on-effort stretch, placed from its
#'     end points (\code{PositionSource == "Transect ends"}); those are
#'     kilometres long and their path is unknown. In ECSAS 4.04 they are
#'     exactly the GenericPQ QC surveys (Quebec). The number dropped is
#'     reported with \code{message()}; listing them, and warning about any
#'     survey other than GenericPQ, is left to the caller, which has the
#'     unprefixed IDs.
#' }
#'
#' \strong{Prefix only after extraction.} Until Atlantic-DSM issue #214,
#' 00.01 prefixed aerial transect IDs before calling
#' \code{ECSAS.create.aerial.watches()}, whose lookup of
#' \code{tblAerialPauseResume} by transect ID then never matched, so every
#' aerial watch ran straight through the pauses. This function refuses IDs
#' that already carry a prefix, so it cannot be applied twice.
#'
#' Ship and aerial rows can be prepared separately and stacked afterwards with
#' \code{dplyr::bind_rows()}: a ship-only extraction has integer
#' \code{WatchID}s and an aerial one character, which do not stack until both
#' are prefixed. Every column this function writes has the same type whatever
#' rows it is given, so the parts always stack.
#'
#' Moved from Atlantic-DSM's \code{00.01_Extract_data.Rmd} in 0.60.0.
#'
#' @param dat Data frame of \code{ECSAS.extract()} rows, with columns
#'   \code{SurveyType} (\code{"Ship"} or \code{"Aerial"}), \code{CruiseID} and
#'   \code{WatchID}; aerial rows also need \code{AerialTransectID} and
#'   \code{PositionSource}.
#' @param drop.untracked If \code{TRUE} (default), drop aerial rows whose
#'   \code{PositionSource} is not \code{"GPS track"} (including \code{NA}).
#' @param prefix Named character vector of ID prefixes by \code{SurveyType};
#'   default \code{\link{ecsas.id.prefix}}.
#' @return \code{dat} with the changes above, and the dropped aerial rows
#'   removed. Other columns, the row order of the rows kept, and attributes
#'   other than those \code{dplyr} sets are not changed.
#' @examples
#' raw <- data.frame(SurveyType = c("Ship", "Aerial", "Aerial"),
#'                   CruiseID = c(1L, 2L, 2L), WatchID = c(10L, 20L, 21L),
#'                   AerialTransectID = c(NA, 5L, 5L),
#'                   PositionSource = c(NA, "GPS track", "Transect ends"),
#'                   WhatCount = c(1L, NA, NA))
#' ecsas.survey.rows(raw)
#' @export
ecsas.survey.rows <- function(dat, drop.untracked = TRUE,
                              prefix = ecsas.id.prefix) {

  # Arguments first: a data frame with the columns every row needs, and a
  # prefix for every survey type present.
  checkmate::assert_data_frame(dat)
  checkmate::assert_names(names(dat),
                          must.include = c("SurveyType", "CruiseID", "WatchID"))
  checkmate::assert_flag(drop.untracked)
  checkmate::assert_character(prefix, any.missing = FALSE, min.chars = 1,
                              names = "unique")
  types <- unique(as.character(dat$SurveyType))
  if (anyNA(types) || !all(types %in% names(prefix)))
    stop("ecsas.survey.rows: SurveyType must be one of ",
         paste(names(prefix), collapse = ", "), "; found ",
         paste(setdiff(types, names(prefix)), collapse = ", "))
  is.air <- dat$SurveyType == "Aerial"
  if (any(is.air))
    checkmate::assert_names(names(dat),
                            must.include = c("AerialTransectID", "PositionSource"),
                            .var.name = "names(dat) (aerial rows)")

  # Refuse IDs that already carry a prefix: prefixing twice would make IDs
  # that match nothing, and prefixing before extraction is the #214 bug (see
  # the roxygen). startsWith() on the text form works for integer IDs too.
  for (col in c("CruiseID", "WatchID")) {
    already <- Reduce(`|`, lapply(prefix, function(p)
      startsWith(as.character(dat[[col]]), p)), FALSE)
    if (any(already, na.rm = TRUE))
      stop("ecsas.survey.rows: ", sum(already, na.rm = TRUE), " ", col,
           " values already carry an ECSAS prefix (e.g. ",
           as.character(dat[[col]])[which(already)[1]],
           "); give the rows as ECSAS.extract() returns them.")
  }

  # Aerial watches not placed from a GPS track. The rows are one per watch and
  # sighting (one per watch with none), so count distinct watches for the
  # message. %in% treats an NA PositionSource as not tracked, as
  # filter(PositionSource == "GPS track") did in 00.01.
  if (drop.untracked && any(is.air)) {
    drop <- is.air & !(dat$PositionSource %in% "GPS track")
    if (any(drop)) {
      message(sprintf(
        "ecsas.survey.rows: dropped %d aerial watches (%d surveys) not placed from a GPS track",
        dplyr::n_distinct(dat$WatchID[drop]), dplyr::n_distinct(dat$CruiseID[drop])))
      dat <- dat[!drop, , drop = FALSE]
      is.air <- is.air[!drop]
    }
  }

  # One prefix per row, by its survey type. unname(): indexing a named vector
  # keeps the names, which would ride along into the columns.
  pre <- unname(prefix[as.character(dat$SurveyType)])

  # The aerial transect, prefixed on aerial rows and NA_character_ on ship rows
  # (which have none, or a column of NA from a combined extraction). Character
  # either way, so a ship part and an aerial part stack. A ship-only extraction
  # may have no AerialTransectID column at all, so it is made here if absent.
  air.tr <- if ("AerialTransectID" %in% names(dat))
    dplyr::if_else(is.air, paste0(pre, dat$AerialTransectID), NA_character_) else
      rep(NA_character_, nrow(dat))

  # WhatCount: 2 on aerial rows, the row's own value on ship rows, as double.
  # Absent from an aerial-only extraction, so made here if missing.
  what <- if ("WhatCount" %in% names(dat)) as.numeric(dat$WhatCount) else
    rep(NA_real_, nrow(dat))
  what[is.air] <- 2

  # Write the columns. The prefixed IDs are character; paste0() gives that for
  # integer Access IDs and character aerial ones alike.
  dat$CruiseID <- paste0(pre, dat$CruiseID)
  dat$WatchID <- paste0(pre, dat$WatchID)
  dat$AerialTransectID <- air.tr
  dat$TransectID <- air.tr
  dat$WhatCount <- what
  dat
}


#' One row per ECSAS aerial transect, from its watches
#'
#' Builds the aerial transect table Atlantic-DSM keeps as
#' \code{the.data$transects}: start and end times, the positions at the first
#' and last fix, and the widths, from the watches
#' \code{ECSASconnect::ECSAS.extract()} cut from each transect. Transects are
#' not clipped to any study area.
#'
#' Give it the aerial rows after \code{\link{ecsas.survey.rows}}, so the IDs
#' carry their prefix and untracked watches are gone. Ship rows, if any, are
#' ignored.
#'
#' Times are returned in UTC, the aerial times' own zone: a combined ship and
#' aerial extraction shows them in the ship rows' zone, with the same clock
#' readings, so the zone is replaced (\code{lubridate::force_tz()}), not
#' converted.
#'
#' Moved from Atlantic-DSM's \code{00.01_Extract_data.Rmd} in 0.60.0.
#'
#' @param air Data frame of aerial rows from \code{ecsas.survey.rows()}, one
#'   per watch and sighting. Needs \code{CruiseID}, \code{AerialTransectID},
#'   \code{WatchID}, \code{Program}, \code{StartTime}, \code{EndTime},
#'   \code{TransectSides}, \code{DistMeth}, \code{LatStart}, \code{LatEnd},
#'   \code{LongStart}, \code{LongEnd}, \code{TotalWidthKm},
#'   \code{LeftTruncPort}, \code{LeftTruncStarboard} and
#'   \code{TransFarEdge}.
#' @param saveshp If \code{TRUE}, also write the transects as lines (start to
#'   end) to the shapefile \code{layer} in \code{dsn}, projected to
#'   \code{outproj}. Skipped, with a message, when there are no transects.
#' @param dsn Folder for the shapefile; default the project global
#'   \code{ShapeDir}. Read only when \code{saveshp} is \code{TRUE}.
#' @param layer Shapefile layer name.
#' @param outproj CRS for the shapefile; default the project global
#'   \code{segProj}. Read only when \code{saveshp} is \code{TRUE}.
#' @return A data frame, one row per transect, in order of first start time
#'   within survey: \code{AerialSurveyID}, \code{AerialTransectID},
#'   \code{Program}, \code{StartDateTime}, \code{EndDateTime},
#'   \code{TransectSides}, \code{DistMeth}, \code{LatStart}, \code{LatEnd},
#'   \code{LongStart}, \code{LongEnd}, \code{TotalWidthKm},
#'   \code{LeftTruncPort}, \code{LeftTruncStarboard} and \code{Width} (the
#'   far edge, m).
#' @export
create.aerial.transects <- function(air, saveshp = FALSE, dsn = ShapeDir,
                                    layer = "ECSAS_air_transects",
                                    outproj = segProj) {

  # Arguments. dsn and outproj are defaults that name project globals, so they
  # are only touched (forced) when a shapefile is written.
  checkmate::assert_data_frame(air)
  checkmate::assert_names(names(air), must.include = c(
    "SurveyType", "CruiseID", "AerialTransectID", "WatchID", "Program",
    "StartTime", "EndTime", "TransectSides", "DistMeth", "LatStart", "LatEnd",
    "LongStart", "LongEnd", "TotalWidthKm", "LeftTruncPort",
    "LeftTruncStarboard", "TransFarEdge"))
  checkmate::assert_flag(saveshp)
  checkmate::assert_string(layer)

  # Prefixed IDs are the sign the rows went through ecsas.survey.rows(); bare
  # Access numbers here would give transect IDs that match nothing in
  # the.data.
  air <- air[air$SurveyType == "Aerial", , drop = FALSE]
  if (nrow(air) && !all(startsWith(air$WatchID, ecsas.id.prefix[["Aerial"]])))
    stop("create.aerial.transects: give it the rows from ecsas.survey.rows(), ",
         "whose aerial IDs start with ", ecsas.id.prefix[["Aerial"]])

  # One row per watch first (the extraction has one per watch and sighting),
  # with times in UTC (see the roxygen). Then, by start time, the first and
  # last watch of each transect give its start and end; the per-transect
  # columns are the same on every watch, so first() takes them.
  #
  # With no aerial rows dplyr still evaluates each summary once, on a 0-length
  # group, to learn its type, and min()/max() warn there ("no non-missing
  # arguments"). These two return a 0-length value of the right class instead.
  min0 <- function(x) if (length(x)) min(x) else x[0]
  max0 <- function(x) if (length(x)) max(x) else x[0]
  transects <- air %>%
    dplyr::distinct(WatchID, .keep_all = TRUE) %>%
    dplyr::mutate(StartTime = lubridate::force_tz(StartTime, "UTC"),
                  EndTime = lubridate::force_tz(EndTime, "UTC")) %>%
    dplyr::arrange(StartTime) %>%
    dplyr::group_by(AerialSurveyID = CruiseID, AerialTransectID) %>%
    dplyr::summarise(
      Program = dplyr::first(Program),
      StartDateTime = min0(StartTime),
      EndDateTime = max0(EndTime),
      TransectSides = dplyr::first(TransectSides),
      DistMeth = dplyr::first(DistMeth),
      LatStart = dplyr::first(LatStart),
      LatEnd = dplyr::last(LatEnd),
      LongStart = dplyr::first(LongStart),
      LongEnd = dplyr::last(LongEnd),
      TotalWidthKm = dplyr::first(TotalWidthKm),
      LeftTruncPort = dplyr::first(LeftTruncPort),
      LeftTruncStarboard = dplyr::first(LeftTruncStarboard),
      Width = dplyr::first(TransFarEdge),
      .groups = "drop") %>%
    as.data.frame()

  # The shapefile: each transect as a straight line from start to end, in
  # outproj. Times as text (the ESRI driver has no date-time field) and a Date
  # column. An empty table is skipped with a message before sf.pts.to.lines(),
  # which on 0 rows gives a typeless empty geometry the driver cannot declare
  # (and apply() over a 0-row matrix does not return a list).
  if (saveshp && nrow(transects) == 0) {
    message("create.aerial.transects: no aerial transects - skipping shapefile '",
            layer, "'. Any existing layer of that name is now stale.")
  } else if (saveshp) {
    transects %>%
      dplyr::mutate(Date = lubridate::date(StartDateTime),
                    StartDateTime = as.character(StartDateTime),
                    EndDateTime = as.character(EndDateTime)) %>%
      sf.pts.to.lines(crs = sf::st_crs(4326)) %>%
      sf::st_transform(outproj) %>%
      st.write.if.any(dsn = dsn, layer = layer, what = "aerial transects")
  }

  transects
}
