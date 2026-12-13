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
#'
#' @details The candidate limit is applied before filtering by distance or
#'   availability. Only stations with finite coordinates, distances strictly
#'   below the CDD, and finite matched observations participate. CDD must be
#'   finite and positive where present. With `nmin = 1`, a lone usable station
#'   contributes its observed value directly.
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
#' @export
adw_paper_r <- function(grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 10,
                        candidate_limit = 500) {
  inputs <- prepare_adw_paper(grd_stn, dd, month, m, nmin, nmax, candidate_limit)
  result <- data.frame(lon = inputs$lon, lat = inputs$lat,
                       value = rep(NA_real_, length(inputs$lon)),
                       nstn = rep(NA_integer_, length(inputs$lon)))

  # Match against the observation table once and keep each grid's offset.
  ids_by_grid <- lapply(inputs$stn, `[[`, "id")
  grid_offsets <- c(0, cumsum(as.double(lengths(ids_by_grid))))
  matched_rows <- match(unlist(ids_by_grid, use.names = FALSE), inputs$id)

  for (j in seq_along(inputs$lon)) {
    cdd <- inputs$cdd[j]
    if (is.na(cdd) || !is.finite(inputs$lon[j]) || !is.finite(inputs$lat[j])) {
      next
    }
    stations <- inputs$stn[[j]]
    within_radius <- which(stations$distance < cdd)
    observations <- matched_rows[grid_offsets[j] + within_radius]
    available <- which(!is.na(observations))
    if (length(available) < nmin) {
      next
    }
    used <- available[seq_len(min(length(available), nmax))]
    selected <- within_radius[used]
    values <- inputs$value[observations[used]]

    if (length(selected) == 1L) {
      result$value[j] <- values
    } else {
      distances <- stations$distance[selected]
      # A common rescaling keeps the nearest station's distance weight at one.
      weights <- weightCal(distances - distances[1L], cdd, m,
                           inputs$lon[j], inputs$lat[j],
                           stations$lon[selected], stations$lat[selected])
      # The angular correction is zero if all other distance weights underflow.
      weights[is.nan(weights)] <- 1
      result$value[j] <- sum(values * (weights / sum(weights)))
    }
    result$nstn[j] <- length(selected)
  }

  result
}

# Validate and standardize inputs for the R and Rcpp interpolators.
# Keep candidate stations in distance order and pair observation IDs with finite values.
prepare_adw_paper <- function(grd_stn, dd, month, m, nmin, nmax, candidate_limit) {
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
  if (anyDuplicated(id[!is.na(id)])) {
    stop("Each non-missing station ID in `dd` must be unique.", call. = FALSE)
  }
  usable <- !is.na(id) & is.finite(dd[["value"]])
  stations <- grd_stn[["stn"]]
  prepared <- vector("list", length(stations))
  for (j in seq_along(stations)) {
    label <- paste0("grd_stn$stn[[", j, "]]")
    station <- stations[[j]]
    adw_paper_columns(station, c("lon", "lat", "distance"), label, "ID")
    # Apply the candidate limit before filtering, using the original row order.
    prefix <- seq_len(min(nrow(station), candidate_limit))
    distance <- station[["distance"]][prefix]
    finite_distance <- distance[is.finite(distance)]
    if (any(finite_distance < 0) || is.unsorted(finite_distance)) {
      stop(label, " must contain non-negative distances in ascending order.",
           call. = FALSE)
    }
    station_id <- adw_paper_ids(station[["ID"]], label, prefix)
    if (anyDuplicated(station_id[!is.na(station_id)])) {
      stop("Non-missing station IDs in the scanned rows of ", label,
           " must be unique.", call. = FALSE)
    }
    lon <- station[["lon"]][prefix]
    lat <- station[["lat"]][prefix]
    valid <- !is.na(station_id) & is.finite(distance) &
      is.finite(lon) & is.finite(lat)
    if (!all(valid)) {
      station_id <- station_id[valid]
      lon <- lon[valid]
      lat <- lat[valid]
      distance <- distance[valid]
    }
    prepared[[j]] <- list(id = station_id, lon = lon, lat = lat, distance = distance)
  }

  list(lon = as.double(grd_stn[["lon"]]), lat = as.double(grd_stn[["lat"]]),
       cdd = cdd, stn = prepared, id = id[usable], value = dd[["value"]][usable])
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
    x <- data[[column]]
    if (!is.numeric(x) || !is.null(dim(x))) {
      stop(label, "$", column, " must be a numeric vector.", call. = FALSE)
    }
  }
}

# Convert station IDs to UTF-8 character vectors for matching across tables.
# Subset to the requested rows when supplied and treat non-finite numeric IDs as missing.
adw_paper_ids <- function(x, label, rows = NULL) {
  if (!is.null(dim(x)) || !(is.character(x) || is.factor(x) || is.numeric(x))) {
    stop(label, "$ID must be a character, factor, or numeric vector.",
         call. = FALSE)
  }
  if (!is.null(rows)) {
    x <- x[rows]
  }
  if (is.numeric(x)) {
    x[!is.finite(x)] <- NA
  }
  enc2utf8(as.character(x))
}
