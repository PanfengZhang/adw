#' Angular distance weighting for pre-matched stations
#'
#' Interpolate station observations onto an existing grid using a
#' month-specific correlation decay distance (CDD) at each grid point.
#' `adw_paper_r()` performs the interpolation in R. `adw_paper_rcpp()` uses
#' compiled C++ code for the same calculation.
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
#' @param check Logical, added in version 0.5.1. The default `TRUE` checks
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
#'   R matches candidate IDs in one pass across grid points. C++ reads the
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
#' @seealso \code{\link{adw_paper_data_simulate}()} to generate simulated inputs.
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
#' adw_paper_r(grd_stn, dd)
#' adw_paper_rcpp(grd_stn, dd)
#' # A new day with the same candidate tables and a different ID order.
#' next_day <- data.frame(ID = c("A", "B", "C"), value = c(16, 19, 21))
#' adw_paper_rcpp(grd_stn, next_day, check = FALSE)
#' @export
adw_paper_r <- function(grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 10,
                        candidate_limit = 500, check = TRUE) {
  inputs <- prepare_adw_paper(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check)
  value <- rep(NA_real_, length(inputs$lon))
  nstn <- rep(NA_integer_, length(value))
  for (j in seq_along(value)) {
    if (is.na(inputs$cdd[j]) || !is.finite(inputs$lon[j]) || !is.finite(inputs$lat[j])) {
      next
    }
    available <- adw_available(inputs, j)
    if (length(available) < nmin) {
      next
    }
    selected <- available[seq_len(min(length(available), nmax))]
    station <- inputs$stn[[j]]
    observations <- inputs$matched[inputs$offset[j] + selected]
    value[j] <- adw_weighted_value(
      inputs$value[observations], .subset2(station, "distance")[selected],
      inputs$cdd[j], m, inputs$lon[j], inputs$lat[j],
      .subset2(station, "lon")[selected], .subset2(station, "lat")[selected]
    )
    nstn[j] <- length(selected)
  }
  data.frame(lon = inputs$lon, lat = inputs$lat, value = value, nstn = nstn)
}

# The daily observations and grid-level parameters are checked in both modes.
prepare_adw_paper <- function(grd_stn, dd, month, m, nmin, nmax, candidate_limit,
                              check, cpp = FALSE) {
  if (!is.logical(check) || length(check) != 1L || !is.null(dim(check)) || is.na(check)) {
    stop("`check` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!adw_paper_integer(month, 1, 12)) {
    stop("`month` must be an integer from 1 to 12.", call. = FALSE)
  }
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 0) {
    stop("`m` must be a finite, non-negative number.", call. = FALSE)
  }
  if (!adw_paper_integer(nmin, 1) || !adw_paper_integer(nmax, nmin)) {
    stop("`nmin` and `nmax` must be positive integers with `nmin <= nmax`.",
         call. = FALSE)
  }
  if (!adw_paper_integer(candidate_limit, 1)) {
    stop("`candidate_limit` must be a positive integer.", call. = FALSE)
  }

  # Select the correlation decay distance (CDD) column for the requested month.
  cdd_column <- paste0("cdd_month", as.integer(month))
  adw_paper_columns(grd_stn, c("lon", "lat", cdd_column), "grd_stn", "stn")
  if (!is.list(grd_stn[["stn"]]) || is.data.frame(grd_stn[["stn"]]) ||
      !is.null(dim(grd_stn[["stn"]]))) {
    stop("`grd_stn$stn` must be a list column of data frames.", call. = FALSE)
  }
  cdd <- grd_stn[[cdd_column]]
  if (any(!is.na(cdd) & (!is.finite(cdd) | cdd <= 0))) {
    stop("CDD must be positive and finite where present.", call. = FALSE)
  }

  adw_paper_columns(dd, "value", "dd", "ID")
  id <- adw_paper_ids(dd[["ID"]], "dd")
  if (length(id) != length(dd[["value"]])) {
    stop("Columns in `dd` must have equal lengths.", call. = FALSE)
  }
  if (anyDuplicated(id[!is.na(id)])) {
    stop("Each non-missing station ID in `dd` must be unique.", call. = FALSE)
  }
  usable <- !is.na(id) & is.finite(dd[["value"]])
  stations <- grd_stn[["stn"]]
  n <- length(stations)
  if (length(grd_stn[["lon"]]) != n || length(grd_stn[["lat"]]) != n || length(cdd) != n) {
    stop("Grid columns must have equal lengths.", call. = FALSE)
  }
  inputs <- list(lon = as.double(grd_stn[["lon"]]), lat = as.double(grd_stn[["lat"]]),
                 cdd = as.double(cdd), stn = stations, id = id[usable],
                 value = dd[["value"]][usable], candidate_limit = as.integer(candidate_limit))

  # C++ reads the original tables directly. Only non-character IDs need
  # the R conversion rules for factors and non-finite numeric IDs.
  if (cpp) {
    if (check) {
      for (j in seq_along(stations)) {
        adw_candidate_ids(stations[[j]], j, candidate_limit, TRUE)
      }
    }
    inputs$convert_ids <- adw_paper_ids
    return(inputs)
  }

  # In R, match all candidate IDs at once to avoid rebuilding a lookup
  # table for each grid point. Offsets refer to the original row prefixes.
  ids <- lapply(seq_along(stations), function(j) {
    adw_candidate_ids(stations[[j]], j, candidate_limit, check)
  })
  inputs$offset <- c(0, cumsum(as.double(lengths(ids))))
  inputs$matched <- match(unlist(ids, use.names = FALSE), inputs$id)
  inputs
}

adw_candidate_ids <- function(station, j, candidate_limit, check) {
  if (check) {
    label <- paste0("grd_stn$stn[[", j, "]]")
    adw_paper_columns(station, c("lon", "lat", "distance"), label, "ID")
  }
  id <- .subset2(station, "ID")
  distance <- .subset2(station, "distance")
  n <- length(id)
  if (is.null(id) || !is.null(dim(id)) || is.null(distance) || n != length(distance) ||
      n != length(.subset2(station, "lon")) || n != length(.subset2(station, "lat"))) {
    stop("grd_stn$stn[[", j, "]] must have equal-length station vectors.", call. = FALSE)
  }
  if (n > candidate_limit) {
    rows <- seq_len(candidate_limit)
    id <- id[rows]
    if (check) distance <- distance[rows]
  }
  if (!check && is.character(id)) return(id)
  id <- adw_paper_ids(id, paste0("grd_stn$stn[[", j, "]]"))
  if (check) {
    finite_distance <- distance[is.finite(distance)]
    if (any(finite_distance < 0) || is.unsorted(finite_distance)) {
      stop(label, " must contain non-negative distances in ascending order.",
           call. = FALSE)
    }
    if (anyDuplicated(id[!is.na(id)])) {
      stop("Non-missing station IDs in the scanned rows of ", label,
           " must be unique.", call. = FALSE)
    }
  }
  id
}

# Keep the original order through the daily availability and CDD filters.
adw_available <- function(inputs, j) {
  start <- inputs$offset[j]
  rows <- seq_len(inputs$offset[j + 1L] - start)
  station <- inputs$stn[[j]]
  distance <- .subset2(station, "distance")[rows]
  which(!is.na(inputs$matched[start + rows]) & is.finite(distance) &
          distance >= 0 & distance < inputs$cdd[j] &
          is.finite(.subset2(station, "lon")[rows]) &
          is.finite(.subset2(station, "lat")[rows]))
}

# Check that a parameter is a single finite whole number within inclusive bounds.
adw_paper_integer <- function(x, lower, upper = .Machine$integer.max) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= lower && x <= upper && x == floor(x)
}

# Check required columns in a data frame or tibble.
# Columns listed in numeric_columns must be one-dimensional numeric vectors.
adw_paper_columns <- function(data, numeric_columns, label, other_column) {
  columns <- c(numeric_columns, other_column)
  if (!is.data.frame(data) || !all(columns %in% names(data))) {
    stop(label, " must be a data frame with columns: ",
         paste(columns, collapse = ", "), ".", call. = FALSE)
  }
  for (column in numeric_columns) {
    x <- .subset2(data, column)
    if (!is.numeric(x) || !is.null(dim(x))) {
      stop(label, "$", column, " must be a numeric vector.", call. = FALSE)
    }
  }
}

# Convert station IDs to UTF-8 character vectors for matching across tables.
# Treat non-finite numeric IDs as missing.
adw_paper_ids <- function(x, label) {
  if (!is.null(dim(x)) || !(is.character(x) || is.factor(x) || is.numeric(x))) {
    stop(label, "$ID must be a character, factor, or numeric vector.",
         call. = FALSE)
  }
  if (is.numeric(x)) {
    x[!is.finite(x)] <- NA
  }
  enc2utf8(as.character(x))
}
