#' Angular distance weighting with quadrant-based station selection
#'
#' Interpolate one day of observations using up to three nearest available
#' stations in each quadrant of each grid point. `adw_paper_r_revised()`
#' performs the interpolation in R and `adw_paper_rcpp_revised()` uses C++.
#'
#' @inheritParams adw_paper_r
#' @param nmin Minimum total number of selected stations. Defaults to three.
#' @param nmax Maximum total number of selected stations. The default of 12
#'   keeps all stations selected by the four quadrants. A smaller limit
#'   keeps the nearest of these stations for comparison runs.
#' @param candidate_limit By default (`NULL`), scan the full pre-matched table.
#'   For comparison runs, a positive integer restricts the scan to that many
#'   leading rows before filtering. Non-missing IDs must be unique within
#'   the scanned rows of each table.
#'
#' @details We used `adw_paper_r_revised()` and `adw_paper_rcpp_revised()` to
#'   interpolate daily temperature anomalies for the dataset described in our
#'   unpublished manuscript, *A global gridded dataset of daily surface air
#'   temperature over land since 1900*.
#'
#'   Prof. Xiaolan L. Wang proposed the four-quadrant station
#'   selection scheme used by both revised functions.
#'
#'   Supply all candidates within the maximum monthly CDD, sorted by
#'   distance. For the current variable and month, only stations with finite
#'   coordinates, distance strictly below the CDD and a finite observation
#'   in `dd` are eligible. Equal distances retain input order.
#'
#'   Initial bearings from the grid point to each station are measured
#'   clockwise from true north. The intervals in degrees are NE [0, 90),
#'   SE [90, 180), SW [180, 270) and NW [270, 360). The ADW weights use
#'   the original bearings of the selected stations. With the defaults,
#'   three available stations suffice even if all lie in one quadrant.
#'
#'   On a fixed grid, check the full tables once before using `check = FALSE`.
#'   A previous check limited to the first 500 rows is insufficient if a
#'   table is longer and this call scans all rows. Each call matches the
#'   current observations by ID and reapplies the monthly CDD and quadrant
#'   quotas. The R implementation keeps eligible rows in distance order.
#'   The C++ implementation reads the original tables directly.
#'
#' @return A data frame in grid order with `lon`, `lat`, the interpolated
#'   `value`, the total station count `nstn` and four integer counts
#'   `nstn_NE`, `nstn_SE`, `nstn_SW` and `nstn_NW`. These count stations
#'   actually used and sum to `nstn`. An empty quadrant contributes zero.
#'   For missing CDD, non-finite grid coordinates or fewer than `nmin`
#'   selected stations, the value and all five counts are `NA`.
#' @references Movable Type Scripts, initial bearing formula,
#'   \url{https://www.movable-type.co.uk/scripts/latlong.html}.
#' @seealso [adw_paper_r()]
#' @examples
#' # One grid point with four stations to the northeast and three elsewhere.
#' grid <- data.frame(lon = 0, lat = 0, cdd_month1 = 100, cdd_month2 = 65)
#' grid$stn <- list(data.frame(
#'   ID = LETTERS[1:7],
#'   lon = c(0.1, 0.2, 0.3, 0.4, 0.6, 0, -0.8),
#'   lat = c(0.1, 0.2, 0.3, 0.4, 0, -0.7, 0),
#'   distance = c(15.7, 31.5, 47.2, 62.9, 66.7, 77.8, 89.0)
#' ))
#' # January in R. Stations A, B and C fill the NE quota. F is missing.
#' dd <- data.frame(ID = LETTERS[1:7], value = c(2, 3, 4, 5, 1, NA, -1))
#' jan <- adw_paper_r_revised(grid, dd, month = 1)
#' jan
#' stopifnot(jan$nstn == 5L, jan$nstn_NE == 3L, jan$nstn_SW == 0L)
#'
#' # February in C++. Only A to D are within 65 km. D replaces missing A.
#' dd$value[1] <- NA
#' # January already checked the full tables. Only the observations changed.
#' feb <- adw_paper_rcpp_revised(grid, dd, month = 2, check = FALSE)
#' feb
#' stopifnot(feb$nstn == 3L, feb$nstn_NE == 3L)
#' all.equal(feb, adw_paper_r_revised(grid, dd, month = 2), tolerance = 1e-12)
#' @export
adw_paper_r_revised <- function(grd_stn, dd, month = 1, m = 4, nmin = 3,
                                nmax = 12, candidate_limit = NULL, check = TRUE) {
  inputs <- prepare_adw_revised(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check)
  value <- rep(NA_real_, length(inputs$lon))
  counts <- matrix(NA_integer_, nrow = length(value), ncol = 4L,
                   dimnames = list(NULL, c("nstn_NE", "nstn_SE", "nstn_SW", "nstn_NW")))

  for (j in seq_along(inputs$lon)) {
    cdd <- inputs$cdd[j]
    lon <- inputs$lon[j]
    lat <- inputs$lat[j]
    if (is.na(cdd) || !is.finite(lon) || !is.finite(lat)) {
      next
    }
    stations <- inputs$stn[[j]]
    eligible <- adw_available(inputs, j)
    if (length(eligible) < nmin) {
      next
    }
    quadrant <- adw_bearing_quadrant(lon, lat, .subset2(stations, "lon")[eligible],
                                     .subset2(stations, "lat")[eligible])
    chosen <- adw_quadrant_positions(quadrant, nmax)
    if (length(chosen) < nmin) {
      next
    }
    selected <- eligible[chosen]
    values <- inputs$value[inputs$matched[inputs$offset[j] + selected]]
    value[j] <- adw_weighted_value(
      values, .subset2(stations, "distance")[selected], cdd, m, lon, lat,
      .subset2(stations, "lon")[selected], .subset2(stations, "lat")[selected]
    )
    counts[j, ] <- tabulate(quadrant[chosen], nbins = 4L)
  }
  data.frame(lon = inputs$lon, lat = inputs$lat, value = value,
             nstn = as.integer(rowSums(counts)), counts)
}

# Both revised implementations scan the full table by default. The original
# input validator accepts a positive integer scan limit.
prepare_adw_revised <- function(grd_stn, dd, month, m, nmin, nmax, candidate_limit,
                                check, cpp = FALSE) {
  if (is.null(candidate_limit)) {
    candidate_limit <- .Machine$integer.max
  }
  prepare_adw_paper(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check, cpp)
}

# Number the half-open quadrants clockwise from true north (NE, SE, SW, NW).
adw_bearing_quadrant <- function(lon, lat, station_lon, station_lat) {
  angle <- bearingR(lon, lat, station_lon, station_lat)
  # Classify signed radians directly to avoid rounding near 0 and 360 degrees.
  as.integer(floor(angle / (pi / 2)) %% 4 + 1L)
}

# Position in the eligible list preserves distance order, including ties.
adw_quadrant_positions <- function(quadrant, nmax) {
  retained <- logical(length(quadrant))
  for (sector in 1:4) {
    positions <- which(quadrant == sector)
    retained[positions[seq_len(min(length(positions), 3L))]] <- TRUE
  }
  ordered <- which(retained)
  ordered[seq_len(min(length(ordered), nmax))]
}
