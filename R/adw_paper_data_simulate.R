#' Simulate land stations and an interpolation grid
#'
#' Generate simulated station coordinates, temperature anomalies at one time,
#' and a regular longitude-latitude grid. Grid centers and stations are
#' restricted to Natural Earth land polygons. Each grid point has twelve
#' monthly correlation decay distance (CDD) columns and a list of its nearest
#' stations sorted by distance in kilometers.
#'
#' @param n_stations Number of simulated station locations.
#' @param n_observations Number of simulated stations observed at the selected
#'   time, up to `n_stations`.
#' @param gridsize Grid spacing in degrees, greater than zero and at most 180.
#' @param n_candidates Number of nearest stations to retain per grid point,
#'   up to `n_stations`.
#' @param cdd_values Positive, finite CDD values in kilometers. At each grid
#'   point and month, one value is sampled with replacement from this vector.
#' @param time One observation time as a UTC date-time string or a `POSIXt` or
#'   `Date` value. The returned time is stored in UTC.
#' @param seed Optional non-negative integer seed. If supplied, the caller's
#'   random number state is restored after simulation.
#'
#' @return A list with `grd_stn` (grid and candidate stations), `dd`
#'   (observation time, station `ID`, and anomaly `value` in degrees Celsius),
#'   and `stations` (station IDs and coordinates). The grid and station
#'   coordinates are in degrees.
#' @details The land polygons are provided by the suggested packages
#'   \pkg{rnaturalearth} and \pkg{rnaturalearthdata}. Station locations and
#'   station IDs are sampled without replacement.
#' @seealso \code{\link{adw_paper_r}()}, \code{\link{adw_paper_rcpp}()}
#' @examples
#' if (requireNamespace("rnaturalearth", quietly = TRUE) &&
#'     requireNamespace("rnaturalearthdata", quietly = TRUE)) {
#'   sim <- adw_paper_data_simulate(gridsize = 10, n_stations = 120,
#'                                 n_observations = 100, seed = 42)
#'   head(sim$dd)
#'   head(sim$grd_stn$stn[[1]])
#' }
#' @export
adw_paper_data_simulate <- function(n_stations = 648L,
                                    n_observations = min(580L, n_stations),
                                    gridsize = 5, n_candidates = min(12L, n_stations),
                                    cdd_values = seq(2100, 2500, by = 50),
                                    time = "2030-01-15 00:00:00", seed = NULL) {
  if (!adw_paper_integer(n_stations, 1)) {
    stop("`n_stations` must be a positive integer.", call. = FALSE)
  }
  if (!adw_paper_integer(n_observations, 1, n_stations) ||
      !adw_paper_integer(n_candidates, 1, n_stations)) {
    stop("`n_observations` and `n_candidates` must be integers from 1 to `n_stations`.",
         call. = FALSE)
  }
  if (!is.numeric(gridsize) || length(gridsize) != 1L || !is.finite(gridsize) ||
      gridsize <= 0 || gridsize > 180) {
    stop("`gridsize` must be greater than 0 and at most 180 degrees.", call. = FALSE)
  }
  if (!is.numeric(cdd_values) || !is.null(dim(cdd_values)) || !length(cdd_values) ||
      !all(is.finite(cdd_values) & cdd_values > 0)) {
    stop("`cdd_values` must be a numeric vector of positive, finite distances.",
         call. = FALSE)
  }
  if (length(time) != 1L || !(is.character(time) || inherits(time, c("POSIXt", "Date")))) {
    stop("`time` must specify one observation date and time.", call. = FALSE)
  }
  time <- as.POSIXct(time, tz = "UTC")
  if (!is.finite(as.numeric(time))) {
    stop("`time` must specify one finite observation date and time.", call. = FALSE)
  }
  attr(time, "tzone") <- "UTC"
  if (!is.null(seed) && !adw_paper_integer(seed, 0)) {
    stop("`seed` must be a non-negative integer or NULL.", call. = FALSE)
  }
  if (!requireNamespace("rnaturalearth", quietly = TRUE) ||
      !requireNamespace("rnaturalearthdata", quietly = TRUE)) {
    stop("Simulation requires the `rnaturalearth` and `rnaturalearthdata` packages.",
         call. = FALSE)
  }
  if (!is.null(seed)) {
    previous_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (is.null(previous_seed)) {
        rm(".Random.seed", envir = .GlobalEnv)
      } else {
        assign(".Random.seed", previous_seed, envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }

  land <- rnaturalearth::ne_countries(scale = 110, returnclass = "sf")
  # Natural Earth polygons are already split at the antimeridian.
  land <- sf::st_make_valid(sf::st_set_crs(land, NA))
  on_land <- function(locations) {
    points <- sf::st_as_sf(locations, coords = c("lon", "lat"))
    lengths(sf::st_intersects(points, land)) > 0L
  }

  half_step <- gridsize / 2
  grid_lattice <- expand.grid(lon = seq(-180 + half_step, 180 - half_step, by = gridsize),
                              lat = seq(-90 + half_step, 90 - half_step, by = gridsize),
                              KEEP.OUT.ATTRS = FALSE)
  land_cells <- on_land(grid_lattice)
  grd_stn <- grid_lattice[land_cells, ]
  if (!nrow(grd_stn)) {
    stop("No grid centers fall on land. Choose a smaller `gridsize`.", call. = FALSE)
  }
  rownames(grd_stn) <- NULL
  for (month in seq_len(12L)) {
    cdd <- cdd_values[sample.int(length(cdd_values), nrow(grid_lattice), replace = TRUE)]
    grd_stn[[paste0("cdd_month", month)]] <- cdd[land_cells]
  }

  locations <- expand.grid(lon = seq(-179, 179, by = 2), lat = seq(-89, 89, by = 2),
                           KEEP.OUT.ATTRS = FALSE)
  locations$lon <- round(locations$lon + stats::runif(nrow(locations), -0.9, 0.9), 3)
  locations$lat <- round(locations$lat + stats::runif(nrow(locations), -0.9, 0.9), 3)
  land_locations <- locations[on_land(locations), ]
  if (n_stations > nrow(land_locations)) {
    stop("`n_stations` exceeds the number of available land locations (",
         nrow(land_locations), ").", call. = FALSE)
  }
  # Weight by cell area to account for the narrowing of longitude bands.
  selected <- sample.int(nrow(land_locations), n_stations,
                         replace = FALSE,
                         prob = cos(deg2rad(land_locations$lat)))
  station_ids <- sample.int(max(9999L, n_stations), n_stations, replace = FALSE)
  stations <- data.frame(ID = sprintf("DEMO%04d", station_ids),
                         land_locations[selected, ], row.names = NULL)

  observed <- stations[sample.int(n_stations, n_observations, replace = FALSE), ]
  lon <- deg2rad(observed$lon)
  lat <- deg2rad(observed$lat)
  anomaly <- 2.4 * sin(2 * lon) * cos(lat)^2 +
    1.8 * sin(3 * lat) + 1.1 * cos(3 * lon - lat) * cos(lat)^2 +
    stats::rnorm(nrow(observed), sd = 0.4)
  dd <- data.frame(time = time, ID = observed$ID, value = round(anomaly, 2))

  grd_stn$stn <- lapply(seq_len(nrow(grd_stn)), function(i) {
    distance <- distance_gcd(grd_stn$lon[i], grd_stn$lat[i], stations$lon, stations$lat)
    nearest <- order(distance)[seq_len(n_candidates)]
    data.frame(stations[nearest, ], distance = distance[nearest], row.names = NULL)
  })

  list(grd_stn = grd_stn, dd = dd, stations = stations)
}
