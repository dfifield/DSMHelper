# Month-by-month covariate prediction (Atlantic-DSM #200 Part 3, from #137).
#
# WHY. create.seasonal.predgrid() reduces each dynamic covariate (sst, sst.g:
# dynamic.env.covar.names()) to one mean over the season's months, and 03.00
# predicts each season once at that mean. The models were fitted on segments
# carrying their own month's values, and density is exp(linear predictor), so
# the density at the season-average SST is not the season-average of the
# densities: exp() is convex, and a smooth that bends makes it worse. In the
# #134 simulation this alone made Summer totals 1.28x too high for a perfect
# model; on real Atl IMRP models (R/Check_monthly_covariate_prediction.R)
# ATPU's seasons move by 0.93-1.09x.
#
# WHAT. Each cell x season row is predicted once per month of its season, at
# that month's covariates, with the cell's area scaled by the month's share of
# the season's days. Summing those rows per cell gives the day-weighted mean
# density x area: the seasonal abundance averaged over the season's days, not
# evaluated at their average covariate.
#
# HOW. The same "mixture rows" device as the harbour term (harbour.R): expand
# the prediction rows, scale the offset, and record which original row each
# new row came from (source.row). Prediction sums over source.row; the
# variance gives get.per.cell.var() a group in which a cell's month rows (and
# platform copies, and harbour copies) share one level, so their covariance is
# kept. That is what "average the months before squaring" means: the month
# predictions are functions of one coefficient vector, so they are correlated,
# and summing their separate variances would drop 2Cov terms.
#
# prediction.rows() is the one place both expansions are composed, so 03.00,
# 02.15 and 04.00 cannot disagree about which rows a cell is made of.

#' Days each month contributes to a season, and its weight
#'
#' A season is encoded as in the project \code{seasons} list: \code{from} and
#' \code{to} are \code{month * 100 + day}, inclusive at both ends, and the
#' season may wrap the year end (Winter \code{1101} to \code{331}). Boundaries
#' need not fall on month ends since issue #200 (LHSP Winter starts 16 November,
#' NOGA Winter ends 29 February), so the first and last months count only their
#' days inside the season.
#'
#' February is taken as 28 days. A season ending on \code{229} therefore counts
#' February's 28 days: day 29 exists one year in four, and counting it would
#' move February's weight by about 1/150 in a 5-month Winter, for a day that is
#' usually absent.
#'
#' @param from,to Season boundaries, \code{month * 100 + day}.
#' @return Tibble with one row per month of the season, in calendar order from
#'   \code{from} (as \code{\link{season.months}}): \code{month}, \code{days}
#'   (days of that month inside the season) and \code{weight} (\code{days}
#'   over the season's total, so the weights sum to 1).
#' @examples
#' season.month.weights(1101, 331)   # Nov 30, Dec 31, Jan 31, Feb 28, Mar 31
#' season.month.weights(1116, 415)   # Nov 15, ..., Apr 15
#' @export
season.month.weights <- function(from, to) {
  checkmate::expect_number(from, lower = 101, upper = 1231)
  checkmate::expect_number(to, lower = 101, upper = 1231)

  # Month lengths, February at 28 (see Details).
  month.days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)

  # season.months() already handles the wrap and validates the month set;
  # this only has to say how many days of each month fall inside.
  months <- season.months(from, to)
  from.day <- from %% 100
  to.day <- to %% 100
  # A day number past its month's length is an encoding error, except 29
  # February, which is clamped to 28 (see Details).
  if (from.day < 1 || from.day > month.days[from %/% 100])
    stop("season.month.weights: ", from, " is not a valid month * 100 + day")
  if (to.day < 1 || (to.day > month.days[to %/% 100] && !(to %/% 100 == 2 && to.day == 29)))
    stop("season.month.weights: ", to, " is not a valid month * 100 + day")

  n <- length(months)
  days <- vapply(seq_len(n), function(i) {
    m <- months[i]
    # The first month starts on from's day, the last ends on to's day; every
    # month between is whole. A one-month season (n == 1) does both.
    first <- if (i == 1) from.day else 1
    last <- if (i == n) min(to.day, month.days[m]) else month.days[m]
    last - first + 1
  }, numeric(1))
  # A season such as 0115 to 0110 would give the first month negative days.
  # season.months() would already have refused a repeated month, so this can
  # only be a one-month season whose end precedes its start.
  if (any(days < 1))
    stop("season.month.weights: season ", from, " to ", to, " has a month with no days")

  dplyr::tibble(month = as.integer(months), days = days, weight = days / sum(days))
}

#' Names of a dynamic covariate's monthly columns
#'
#' The prediction grid holds each dynamic covariate per month as
#' \code{<var>.<month>} (value) and \code{<var>.<month>_sc} (scaled), and
#' \code{\link{create.seasonal.predgrid}} renames \code{_sc} to \code{.sc}.
#' Either spelling of the scaled column is accepted.
#'
#' @param df Data frame holding the columns.
#' @param var Covariate name, e.g. \code{"sst"}.
#' @param month Month number, 1-12.
#' @return Named character vector: \code{value} and \code{scaled} (the scaled
#'   one \code{NA} when neither spelling is present).
#' @keywords internal
monthly.covariate.cols <- function(df, var, month) {
  value <- paste(var, month, sep = ".")
  scaled <- c(paste0(value, ".sc"), paste0(value, "_sc"))
  scaled <- scaled[scaled %in% names(df)]
  c(value = value, scaled = if (length(scaled)) scaled[1] else NA_character_)
}

#' The prediction rows for month-by-month covariate prediction
#'
#' Expands a seasonal prediction grid so that each row (one cell x season, or
#' cell x season x platform) is predicted once per month of its season, at
#' that month's dynamic covariates, with its offset scaled by the month's share
#' of the season's days (\code{\link{season.month.weights}}). Summing a model's
#' predictions over \code{source.row} then gives each row's day-weighted
#' seasonal abundance. See the file header for why.
#'
#' For each covariate \code{v} in \code{dyn.vars}, every output row has
#' \code{v} (and \code{v.sc}, where the grid has it) set to its month's
#' \code{v.<month>} (and scaled) value. The monthly columns themselves are
#' dropped from the output: the model does not use them, and they would
#' multiply the rows' memory by the number of months for nothing.
#'
#' Rows are written season by season, month within season, and in their
#' original order within a month, so \code{source.row} is not sorted; sum with
#' \code{rowsum(..., reorder = TRUE)}, which returns the original rows in
#' order.
#'
#' @param df Prediction rows with a \code{Season} column and the monthly
#'   columns \code{<v>.<month>} for every \code{v} in \code{dyn.vars} and every
#'   month of every season present: \code{create.seasonal.predgrid(monthly.covariates
#'   = TRUE)} keeps them. An \code{sf} object loses its geometry.
#' @param off.set Each row's offset (area, km2), as long as \code{nrow(df)}.
#' @param season.spec The species' season definitions (\code{seasons[[species]]}):
#'   a named list of \code{c(from = , to = )}, one per season label in
#'   \code{df$Season}.
#' @param dyn.vars Character vector of dynamic covariate names, normally
#'   \code{\link{dynamic.env.covar.names}()}.
#' @param group Optional grouping of the rows (get.per.cell.var's
#'   \code{group}); each month row inherits its row's group, so the months of
#'   one cell are summed inside its variance.
#' @return List: \code{df} (the expanded rows), \code{off.set} (scaled),
#'   \code{group} (\code{NULL} if none was given) and \code{source.row}.
#' @examples
#' \dontrun{
#' m <- monthly.mixture.rows(grid, grid$area, seasons[[species]], dynamic.env.covar.names())
#' n <- rowsum(predict(model, m$df, off.set = m$off.set), m$source.row, reorder = TRUE)
#' }
#' @export
monthly.mixture.rows <- function(df, off.set, season.spec, dyn.vars, group = NULL) {
  checkmate::expect_data_frame(df, min.rows = 1)
  checkmate::expect_names(names(df), must.include = "Season")
  checkmate::expect_numeric(off.set, len = nrow(df), any.missing = FALSE)
  checkmate::expect_list(season.spec, names = "named")
  checkmate::expect_character(dyn.vars, min.len = 1, any.missing = FALSE, unique = TRUE)
  if (!is.null(group) && length(group) != nrow(df))
    stop("monthly.mixture.rows: group has ", length(group), " elements, df has ", nrow(df), " rows")
  # Plain data frame: the rows are only predicted from (as harbour.mixture.rows).
  if (inherits(df, "sf")) df <- sf::st_drop_geometry(df)

  seas.of.row <- as.character(df$Season)
  missing.seas <- setdiff(unique(seas.of.row), names(season.spec))
  if (length(missing.seas))
    stop("monthly.mixture.rows: no season definition for ", paste(missing.seas, collapse = ", "))

  # Every monthly column of every covariate, for all 12 months, whether or not
  # a season uses it: these are what the output drops. Only the months a season
  # uses have to exist, checked below per season.
  all.monthly <- unlist(lapply(dyn.vars, function(v) lapply(1:12, function(m) {
    cc <- monthly.covariate.cols(df, v, m)
    cc[!is.na(cc)]
  })))
  base <- df[, setdiff(names(df), all.monthly), drop = FALSE]

  # Build the month rows one season x month at a time. Each piece is the
  # season's rows of `base`, with the covariates overwritten by that month's
  # values and the offset scaled by the month's weight.
  pieces <- list()
  for (seas in unique(seas.of.row)) {
    idx <- which(seas.of.row == seas)
    spec <- season.spec[[seas]]
    w <- season.month.weights(spec[["from"]], spec[["to"]])
    for (k in seq_len(nrow(w))) {
      m <- w$month[k]
      piece <- base[idx, , drop = FALSE]
      for (v in dyn.vars) {
        cc <- monthly.covariate.cols(df, v, m)
        if (!cc[["value"]] %in% names(df))
          stop("monthly.mixture.rows: ", seas, " needs month ", m, " of ", v, " but df has no ",
               cc[["value"]], " column. Build the grid with ",
               "create.seasonal.predgrid(monthly.covariates = TRUE).")
        piece[[v]] <- df[[cc[["value"]]]][idx]
        # The scaled copy is what the formula uses (dsm.covars = <name>.sc);
        # the unscaled one is set too so nothing downstream reads a stale
        # season mean beside a monthly scaled value.
        if (!is.na(cc[["scaled"]])) {
          piece[[paste0(v, ".sc")]] <- df[[cc[["scaled"]]]][idx]
        } else if (paste0(v, ".sc") %in% names(base)) {
          stop("monthly.mixture.rows: df has ", v, ".sc but no scaled column for month ", m)
        }
      }
      pieces[[length(pieces) + 1]] <- list(df = piece, off.set = off.set[idx] * w$weight[k],
                                            source.row = idx)
    }
  }

  # do.call(rbind, ...) on plain data frames keeps every column's type (factor
  # levels included: all pieces come from the same base).
  out <- do.call(rbind, lapply(pieces, `[[`, "df"))
  rownames(out) <- NULL
  source.row <- unlist(lapply(pieces, `[[`, "source.row"))
  list(df = out,
       off.set = unlist(lapply(pieces, `[[`, "off.set")),
       group = if (is.null(group)) NULL else {
         # Levels are kept so get.per.cell.var() returns units in the caller's order.
         g <- if (is.factor(group)) group else factor(group)
         factor(as.character(g)[source.row], levels = levels(g))
       },
       source.row = source.row)
}

#' The rows a model is actually predicted on, for one prediction grid
#'
#' Composes the two expansions a seasonal grid can need, in a fixed order:
#' month-by-month covariates (\code{\link{monthly.mixture.rows}}) when
#' \code{monthly} is \code{TRUE}, then the harbour mixture
#' (\code{\link{harbour.mixture.rows}}) when the model has the harbour term.
#' With neither, the rows are \code{df} itself. \code{dsm.pred()} and
#' \code{Generic_4_variance.Rmd} both build their rows here, so prediction and
#' variance are made of the same rows.
#'
#' Sum predictions with \code{rowsum(pred, source.row, reorder = TRUE)} to get
#' one value per row of \code{df}, in order.
#'
#' @param model A fitted model (only \code{\link{model.uses.harbour}} is asked
#'   of it).
#' @param df The seasonal prediction grid (cell x season x platform rows).
#' @param off.set Each row's offset (area, km2).
#' @param group Optional grouping for get.per.cell.var(), carried through both
#'   expansions.
#' @param monthly Logical: predict month by month?
#' @param season.spec,dyn.vars As \code{\link{monthly.mixture.rows}}; needed
#'   only when \code{monthly} is \code{TRUE}.
#' @return List: \code{df}, \code{off.set}, \code{group} and
#'   \code{source.row} (indices into the rows of the input \code{df}).
#' @examples
#' \dontrun{
#' r <- prediction.rows(model, grid, grid$area, monthly = TRUE,
#'                      season.spec = seasons[[species]],
#'                      dyn.vars = dynamic.env.covar.names())
#' nhat <- rowsum(predict(model, r$df, off.set = r$off.set), r$source.row, reorder = TRUE)[, 1]
#' }
#' @export
prediction.rows <- function(model, df, off.set, group = NULL, monthly = FALSE,
                            season.spec = NULL, dyn.vars = NULL) {
  checkmate::expect_data_frame(df, min.rows = 1)
  checkmate::expect_numeric(off.set, len = nrow(df), any.missing = FALSE)
  checkmate::expect_flag(monthly)
  if (inherits(df, "sf")) df <- sf::st_drop_geometry(df)

  # Identity to start with: each row is its own source.
  src <- seq_len(nrow(df))

  # 1. Months. Done first so that the harbour copies below are made of month
  #    rows: a partly-harbour cell then has (months x 2) rows, each at its own
  #    month's covariates. The other order gives the same rows; this one keeps
  #    the harbour step unaware of months.
  if (monthly) {
    if (is.null(season.spec) || is.null(dyn.vars))
      stop("prediction.rows: monthly = TRUE needs season.spec and dyn.vars")
    m <- monthly.mixture.rows(df, off.set, season.spec, dyn.vars, group)
    df <- m$df; off.set <- m$off.set; group <- m$group; src <- m$source.row
  }

  # 2. Harbour mixture (#173). harbour.mixture.rows() returns source.row as
  #    indices into the rows it was given, so compose: src[h$source.row]
  #    points each final row back to the original grid row.
  if (model.uses.harbour(model)) {
    if (is.null(df$harbour.share))
      stop("prediction.rows: the model has the harbour term but the grid has no ",
           "harbour.share column; re-run 00.03 after 00.01 has written the ports")
    h <- harbour.mixture.rows(df, off.set, group)
    df <- h$df; off.set <- h$off.set; group <- h$group; src <- src[h$source.row]
  }

  list(df = df, off.set = off.set, group = group, source.row = src)
}
