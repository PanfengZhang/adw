# Only the C++ entry points need their arguments packed into a list.
prepare_adw_inputs <- function(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check) {
  check_adw_inputs(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check, cpp = TRUE)

  cdd <- grd_stn[[paste0("cdd_month", as.integer(month))]]
  id <- adw_ids(dd$ID, "dd", check_unique = TRUE)
  valid <- !is.na(id) & is.finite(dd$value)
  list(lon = as.double(grd_stn$lon), lat = as.double(grd_stn$lat),
       cdd = as.double(cdd), stn = grd_stn$stn,
       id = id[valid], value = dd$value[valid],
       candidate_limit = as.integer(candidate_limit), convert_ids = adw_ids)
}

# Both implementations check the parameters, grid and daily observations.
check_adw_inputs <- function(grd_stn, dd, month, m, nmin, nmax, candidate_limit,
                             check, cpp = FALSE) {
  if (!is.logical(check) || length(check) != 1L || !is.null(dim(check)) || is.na(check)) {
    stop("`check` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!adw_integer(month, 1, 12)) {
    stop("`month` must be an integer from 1 to 12.", call. = FALSE)
  }
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 0) {
    stop("`m` must be a finite, non-negative number.", call. = FALSE)
  }
  if (!adw_integer(nmin, 1) || !adw_integer(nmax, nmin)) {
    stop("`nmin` and `nmax` must be positive integers with `nmin <= nmax`.",
         call. = FALSE)
  }
  if (!adw_integer(candidate_limit, 1)) {
    stop("`candidate_limit` must be a positive integer.", call. = FALSE)
  }

  cdd_column <- paste0("cdd_month", as.integer(month))
  adw_columns(grd_stn, c("lon", "lat", cdd_column), "grd_stn", "stn")
  stations <- grd_stn$stn
  if (!is.list(stations)) {
    stop("`grd_stn$stn` must be a list column of data frames.", call. = FALSE)
  }
  cdd <- grd_stn[[cdd_column]]
  if (any(!is.na(cdd) & (!is.finite(cdd) | cdd <= 0))) {
    stop("CDD must be positive and finite where present.", call. = FALSE)
  }

  adw_columns(dd, "value", "dd", "ID")

  # With pre-checked tables, only column lengths matter for safe indexing.
  # C++ checks these itself when it reads each table.
  if (!check && cpp) return(invisible(NULL))
  for (j in seq_along(stations)) {
    ds <- stations[[j]]
    label <- paste0("grd_stn$stn[[", j, "]]")
    adw_columns(ds, c("lon", "lat", "distance"), label, "ID", check)
    if (!check) next

    # Check distances and IDs only in the rows that will be scanned.
    ids <- ds$ID
    distance <- ds$distance
    if (nrow(ds) > candidate_limit) {
      rows <- seq_len(candidate_limit)
      ids <- ids[rows]
      distance <- distance[rows]
    }
    distance <- distance[is.finite(distance)]
    if (any(distance < 0) || is.unsorted(distance)) {
      stop(label, " must contain non-negative distances in ascending order.",
           call. = FALSE)
    }
    adw_ids(ids, label, check_unique = TRUE)
  }
}

# Check that a parameter is a single finite whole number within inclusive bounds.
adw_integer <- function(x, lower, upper = .Machine$integer.max) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= lower && x <= upper && x == floor(x)
}

# Check required columns once per table, including their lengths.
adw_columns <- function(data, numeric_columns, label, other_column = NULL, check = TRUE) {
  columns <- c(numeric_columns, other_column)
  if (check && (!is.data.frame(data) || !all(columns %in% names(data)))) {
    stop(label, " must be a data frame with columns: ",
         paste(columns, collapse = ", "), ".", call. = FALSE)
  }
  n <- nrow(data)
  data <- unclass(data)
  for (column in columns) {
    x <- data[[column]]
    if (length(x) != n || !is.null(dim(x))) {
      stop(label, " must have equal-length column vectors.", call. = FALSE)
    }
    if (check && column %in% numeric_columns && !is.numeric(x)) {
      stop(label, "$", column, " must be a numeric vector.", call. = FALSE)
    }
  }
}

# Convert station IDs to UTF-8 character vectors for matching across tables.
# Treat non-finite numeric IDs as missing.
adw_ids <- function(x, label, check_unique = FALSE) {
  if (!is.null(dim(x)) || !(is.character(x) || is.factor(x) || is.numeric(x))) {
    stop(label, "$ID must be a character, factor, or numeric vector.",
         call. = FALSE)
  }
  if (is.numeric(x)) {
    x[!is.finite(x)] <- NA
  }
  id <- enc2utf8(as.character(x))
  if (check_unique && anyDuplicated(id[!is.na(id)])) {
    stop("Non-missing station IDs in ", label, " must be unique.", call. = FALSE)
  }
  return(id)
}
