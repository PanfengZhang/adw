library(adw)

distance_gcd <- getFromNamespace("distance_gcd", "adw")
latitudes <- seq(-90, 90, by = 0.25)
antipodal_distances <- distance_gcd(-45, latitudes, 135, -latitudes)
stopifnot(all(is.finite(antipodal_distances)),
          max(abs(antipodal_distances - 6371.01 * pi)) < 0.001)

stations <- data.frame(
  ID = c("M", "A", "B", "C", "D"), lon = c(0, 1, 0, -1, 0),
  lat = c(1, 0, 1, 0, -1), distance = c(5L, 20L, 30L, 30L, 100L)
)
grid <- data.frame(lon = 0L, lat = 0L, cdd_month1 = 100L, cdd_month2 = 30L)
grid$stn <- list(stations)
observations <- data.frame(
  ID = factor(c("C", "B", "D", "A", "M")), value = c(50L, 20L, 99L, 10L, NA)
)

check_both <- function(grid, observations, expected_value, expected_nstn, ...) {
  r <- adw_paper_r(grid, observations, ...)
  cpp <- adw_paper_rcpp(grid, observations, ...)
  stopifnot(
    identical(names(r), c("lon", "lat", "value", "nstn")),
    identical(r$lon, as.double(grid$lon)), identical(r$lat, as.double(grid$lat)),
    identical(r$nstn, expected_nstn), identical(cpp$nstn, expected_nstn),
    isTRUE(all.equal(r$value, expected_value, tolerance = 1e-12)),
    isTRUE(all.equal(r, cpp, tolerance = 1e-12))
  )
}

# For east, north, and west stations with equal distance weights, the angular
# weights are 2.5, 2 and 2.5. The station exactly at the CDD is excluded.
check_both(grid, observations, 190 / 7, 3L, m = 0)
if (requireNamespace("tibble", quietly = TRUE)) {
  check_both(tibble::as_tibble(grid), observations, 190 / 7, 3L, m = 0)
}

# Equal distances retain the order in the station list even with shuffled IDs.
check_both(grid, observations, 15, 2L, m = 0, nmin = 2, nmax = 2)
check_both(grid, observations, NA_real_, NA_integer_, candidate_limit = 3)
check_both(grid, observations, 10, 1L, month = 2, nmin = 1)
check_both(grid, observations, 10, 3L, m = 1e6)

mixed_grid <- grid[rep(1L, 5L), ]
mixed_grid$cdd_month1[2] <- NA_integer_
mixed_grid$stn[[3]] <- stations[FALSE, ]
mixed_grid$lat[4] <- NA_integer_
mixed_grid$cdd_month1[5] <- 30L
check_both(mixed_grid, observations, c(190 / 7, NA, NA, NA, 10),
           c(3L, NA_integer_, NA_integer_, NA_integer_, 1L), m = 0, nmin = 1)
check_both(grid[FALSE, ], observations, numeric(), integer())
check_both(grid, observations[FALSE, ], NA_real_, NA_integer_)

encoded_stations <- stations
encoded_stations$ID[2] <- "\u00e9"
encoded_grid <- grid
encoded_grid$stn <- list(encoded_stations)
encoded_observations <- observations
encoded_observations$ID <- as.character(observations$ID)
encoded_observations$ID[4] <- iconv("\u00e9", to = "latin1")
check_both(encoded_grid, encoded_observations, 190 / 7, 3L, m = 0)

unsorted_grid <- grid
unsorted_grid$stn <- list(stations[c(1, 2, 5, 3, 4), ])
duplicate_grid <- grid
duplicate_grid$stn <- list(stations[c(2, 2, 2), ])
for (interpolate in list(adw_paper_r, adw_paper_rcpp)) {
  duplicate_error <- tryCatch(interpolate(duplicate_grid, observations), error = identity)
  stopifnot(
    inherits(duplicate_error, "error"),
    grepl("must be unique", conditionMessage(duplicate_error), fixed = TRUE),
    inherits(try(interpolate(grid, observations[c(1:5, 1), ]), silent = TRUE), "try-error"),
    inherits(try(interpolate(unsorted_grid, observations), silent = TRUE), "try-error"),
    inherits(try(interpolate(grid, observations, month = 1.5), silent = TRUE), "try-error")
  )
}

if (requireNamespace("rnaturalearth", quietly = TRUE) &&
    requireNamespace("rnaturalearthdata", quietly = TRUE)) {
  set.seed(7)
  previous_seed <- .Random.seed
  example <- adw_paper_data_simulate(seed = 90421)
  stopifnot(identical(example, adw_paper_data_simulate(seed = 90421)),
            identical(.Random.seed, previous_seed), nrow(example$dd) == 580L,
            nrow(example$stations) == 648L, length(unique(example$dd$time)) == 1L,
            identical(attr(example$dd$time, "tzone"), "UTC"),
            !anyDuplicated(example$stations$ID), !anyDuplicated(example$dd$ID),
            all(vapply(example$grd_stn$stn, function(x) anyDuplicated(x$ID) == 0L, logical(1))),
            all(example$dd$ID %in% example$stations$ID))
  example_dd <- example$dd[c("ID", "value")]
  month <- as.integer(format(example$dd$time[1], "%m", tz = "UTC"))
  example_r <- adw_paper_r(example$grd_stn, example_dd, month = month, candidate_limit = 12)
  example_cpp <- adw_paper_rcpp(example$grd_stn, example_dd, month = month, candidate_limit = 12)
  stopifnot(nrow(example_r) == nrow(example$grd_stn), any(is.finite(example_r$value)),
            identical(example_r$nstn, example_cpp$nstn),
            isTRUE(all.equal(example_r, example_cpp, tolerance = 1e-12)))

  sim <- adw_paper_data_simulate(n_stations = 20, n_observations = 16, gridsize = 15,
                                 n_candidates = 6, cdd_values = 2200,
                                 time = "2030-02-10 12:00:00", seed = 42)
  stopifnot(identical(.Random.seed, previous_seed), nrow(sim$stations) == 20L,
            nrow(sim$dd) == 16L, length(unique(sim$dd$time)) == 1L,
            all(sim$dd$ID %in% sim$stations$ID),
            all(vapply(sim$grd_stn$stn, nrow, integer(1)) == 6L),
            all(sim$grd_stn[paste0("cdd_month", 1:12)] == 2200))
}
