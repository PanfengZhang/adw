#' Classical angular distance weighting following Caesar et al. (2006)
#'
#' Interpolate station observations onto an existing grid using a
#' month-specific correlation decay distance (CDD) at each grid point.
#' `adw_caesar2006()` uses C++ to select the nearest available stations
#' (3 to 10 by default) and calculate the estimate. `adw_caesar2006_r()`
#' implements the same steps in pure R for inspection and verification.
#'
#' @param grd_stn Grid tibble or base R data frame with numeric `lon` and `lat`
#'   in degrees, a numeric CDD column named `cdd_month1` to `cdd_month12`
#'   for the selected month, and a list column `stn`. Each element of `stn`
#'   is a data frame with columns `ID`, `lon`, `lat`, and `distance`.
#'   Order the rows by increasing distance. Equal distances retain their input
#'   order. CDD and station distances are in kilometers.
#' @param dd Data frame with station `ID` and numeric `value`. Station IDs in
#'   both inputs may be character, factor, or numeric and are matched as text.
#'   Each non-missing station ID in `dd` must be unique.
#' @param month Integer from 1 to 12 selecting the CDD column.
#' @param m Finite, non-negative distance decay exponent.
#' @param nmin Positive integer giving the minimum number of usable stations.
#' @param nmax Integer greater than or equal to `nmin` giving the maximum number
#'   of nearest usable stations to include.
#' @param candidate_limit Positive integer giving the number of rows to consider
#'   from the start of each pre-matched station table. Non-missing station IDs
#'   must be unique within those rows of each table.
#' @param check Logical. The default `TRUE` checks
#'   each candidate table on every call, including column types, non-negative
#'   distances in ascending order and unique non-missing IDs in the scanned
#'   rows. Set `FALSE` only when those rows have already passed validation.
#'   Recheck after changing the tables or scanning additional rows.
#'   Unsorted distances or duplicate IDs can give incorrect results.
#'   Both settings check the grid, parameters and daily observations,
#'   including uniqueness of non-missing IDs in `dd`.
#'
#' @details The candidate limit is applied before filtering by distance or
#'   availability. Only stations with finite coordinates, distances strictly
#'   below the CDD, and finite matched observations participate. CDD must be
#'   finite and positive where present. With `nmin = 1`, a lone usable station
#'   contributes its observed value directly.
#'
#'   For repeated calls on a fixed grid, use the default check on the first
#'   day and pass `check = FALSE` on subsequent days. The default scan
#'   covers the first 500 rows of each table. No validation state is stored.
#'   R matches observations separately at each grid point. C++ reads the
#'   original candidate tables and looks up observations by ID for each day.
#'
#' @return A data frame in grid input order with numeric columns `lon`, `lat`,
#'   and `value`, and integer column `nstn` giving the number of stations used.
#'   If the grid point has missing CDD, non-finite coordinates, or fewer than
#'   `nmin` usable stations, both `value` and `nstn` are `NA`.
#' @references Caesar, J., L. Alexander, and R. Vose, 2006: Large-scale changes
#'   in observed daily maximum and minimum temperatures: Creation and analysis
#'   of a new gridded data set. Journal of Geophysical Research,
#'   \doi{10.1029/2005JD006280}.
#' @seealso \code{\link{adw_simulate}()} to generate simulated inputs.
#' @examples
#' grd_stn <- data.frame(lon = 0, lat = 0, cdd_month1 = 100)
#' grd_stn$stn <- list(data.frame(
#'   ID = c("A", "B", "C"), lon = c(0.2, 0, -0.4),
#'   lat = c(0, 0.3, 0), distance = c(22, 33, 44)
#' ))
#' if (requireNamespace("tibble", quietly = TRUE)) {
#'   grd_stn <- tibble::as_tibble(grd_stn)
#' }
#' dd <- data.frame(ID = c("C", "A", "B"), value = c(20, 15, 18))
#' fit <- adw_caesar2006(grd_stn, dd)
#' reference <- adw_caesar2006_r(grd_stn, dd)
#' stopifnot(isTRUE(all.equal(fit, reference, tolerance = 1e-12)))
#' # A new day with the same candidate tables and a different ID order.
#' next_day <- data.frame(ID = c("A", "B", "C"), value = c(16, 19, 21))
#' adw_caesar2006(grd_stn, next_day, check = FALSE)
#' @useDynLib adw, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @export
adw_caesar2006 <- function(grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 10,
                            candidate_limit = 500, check = TRUE) {
  inputs <- prepare_adw_inputs(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check)
  adw_caesar2006_cpp(inputs, m, nmin, nmax)
}

#' @rdname adw_caesar2006
#' @export
adw_caesar2006_r <- function(grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 10,
                              candidate_limit = 500, check = TRUE) {

  check_adw_inputs(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check)

  # Select the monthly CDD and today's valid observations.
  monthly_cdd <- grd_stn[[paste0("cdd_month", as.integer(month))]]
  dd$ID <- adw_ids(dd$ID, "dd", check_unique = TRUE)
  dd <- dd[!is.na(dd$ID) & is.finite(dd$value), ]

  # Initialize the output grid.
  dg <- data.frame(lon = as.double(grd_stn$lon), lat = as.double(grd_stn$lat))
  dg$value <- rep(NA_real_, nrow(dg))
  dg$nstn <- rep(NA_integer_, nrow(dg))

  for (j in seq_len(nrow(dg))) {
    lon <- dg$lon[j]
    lat <- dg$lat[j]
    cdd <- monthly_cdd[j]
    if (is.na(cdd) || !is.finite(lon) || !is.finite(lat)) next

    # Match today's observations to this grid point's nearest candidates.
    ds <- as.data.frame(grd_stn$stn[[j]])
    if (nrow(ds) > candidate_limit) ds <- ds[seq_len(candidate_limit), ]
    id <- adw_ids(ds$ID, "station table")
    ds$value <- dd$value[match(id, dd$ID)]

    # Keep available stations strictly inside the CDD, in distance order.
    dx <- ds[is.finite(ds$value) & is.finite(ds$lon) & is.finite(ds$lat) &
               is.finite(ds$distance) & ds$distance >= 0 & ds$distance < cdd, ]
    if (nrow(dx) < nmin) next
    if (nrow(dx) > nmax) dx <- dx[seq_len(nmax), ]

    # Normalize the ADW weights and save the estimate and station counts.
    w <- weightCal(dx$distance, cdd, m, lon, lat, dx$lon, dx$lat)
    w <- w / sum(w)
    dg$value[j] <- sum(dx$value * w)
    dg$nstn[j] <- nrow(dx)
  }
  return(dg)
}
