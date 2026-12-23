library(adw)

bounds <- c(-1, 1, -1, 1)
polygon <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(
  c(xmin = -1, ymin = -1, xmax = 1, ymax = 1), crs = sf::st_crs(4326)
)))
stations <- data.frame(lon = c(0, 0.3, -0.3, NA, 0), lat = c(0.3, 0, 0, 0, 0),
                       value = c(20, 10, 50, 100, NA))
for (extent in list(bounds, polygon, terra::vect(polygon))) {
  fit <- adw(stations, extent, gridsize = 2, m = 0)
  lone <- adw(stations[1, ], extent, gridsize = 2, nmin = 1)
  means <- points2grid(stations, extent, gridsize = 2)
  stopifnot(nrow(fit) == 1L, abs(fit$value - 190 / 7) < 1e-12,
            lone$value == 20, means$value == mean(c(20, 10, 50)),
            is.na(adw(stations[1:2, ], extent, gridsize = 2)$value))
}
stopifnot(abs(awa(c(10, 40), c(0, 60)) - 20) < 1e-12,
          inherits(try(awa(1:2, 0), silent = TRUE), "try-error"),
          inherits(try(adw(stations, "invalid"), silent = TRUE), "try-error"))

# At decimal grid lines, include west and south edges exactly once.
edges <- expand.grid(lon = -10:10 / 10, lat = -10:10 / 10)
edges$value <- seq_len(nrow(edges))
expected <- subset(edges, lon < 1 & lat < 1)
for (extent in list(bounds, polygon, terra::vect(polygon))) {
  cells <- points2grid(edges, extent, gridsize = 0.1)
  stopifnot(nrow(cells) == 400L,
            all(cells$value == expected$value),
            all(abs(cells$lon - expected$lon - 0.05) < 1e-12),
            all(abs(cells$lat - expected$lat - 0.05) < 1e-12))
}

near <- data.frame(lon = 110.3 + c(-1e-8, 0, 1e-8, 0, 0),
                   lat = 31.05, value = c(2, 4, 8, Inf, NA))
cells <- points2grid(near, c(110, 111, 31, 32), gridsize = 0.1)
stopifnot(sum(is.finite(cells$value)) == 2L, cells$value[3] == 2,
          cells$value[4] == 6, is.nan(cells$value[1]),
          all(is.nan(points2grid(near, bounds, gridsize = 1)$value)))
for (fun in list(adw, points2grid)) {
  stopifnot(inherits(try(fun(stations["lon"], bounds, 1), silent = TRUE), "try-error"),
            inherits(try(fun(stations, bounds, 0), silent = TRUE), "try-error"),
            inherits(try(fun(stations, rev(bounds), 1), silent = TRUE), "try-error"))
}

# Check the extent-specific entry points and the strict CDD boundary.
ds <- data.frame(lon = c(2, 0, 0, -1), lat = c(0, 0.5, 1, 0),
                 value = c(100, 2, 6, 10))
one_degree <- 6371.01 * (pi / 180)
for (i in 1:3) {
  extent <- list(bounds, polygon, terra::vect(polygon))[[i]]
  interpolate <- list(adw_vector, adw_sf, adw_sv)[[i]]
  average <- list(points2grid_vector, points2grid_sf, points2grid_sv)[[i]]
  fit <- adw(ds, extent, gridsize = 2, cdd = 200)
  stopifnot(identical(fit, interpolate(ds, extent, 2, 200)),
            identical(points2grid(ds, extent, 2), average(ds, extent, 2)),
            is.na(adw(ds, extent, 2, one_degree, nmin = 2)$value),
            adw(ds, extent, 2, 200, m = 1e6)$value == 2,
            is.na(adw(ds[FALSE, ], extent, 2)$value),
            is.nan(points2grid(ds[FALSE, ], extent, 2)$value))
}
