library(adw)

directions <- c("nstn_NE", "nstn_SE", "nstn_SW", "nstn_NW")
check_selection <- function(grid, dd, ...) {
  r <- adw_quadrant_r(grid, dd, ...)
  cpp <- adw_quadrant(grid, dd, ...)
  ok <- is.finite(r$value)
  counts <- as.matrix(r[ok, directions])
  stopifnot(
    identical(names(r), c("lon", "lat", "value", "nstn", directions)),
    identical(r[-3], cpp[-3]),
    isTRUE(all.equal(r$value, cpp$value, tolerance = 1e-12)),
    all(vapply(r[directions], is.integer, logical(1))), is.integer(r$nstn),
    all(counts >= 0 & counts <= 3),
    all(rowSums(counts) == r$nstn[ok]), all(is.na(r[!ok, 3:8]))
  )
  r
}

# At the equator the four cardinal rays fall exactly on the lower bounds.
grid <- data.frame(lon = 0, lat = 0, cdd_month1 = 100, cdd_month2 = 30)
stations <- data.frame(ID = 1:4, lon = c(0, 1, 0, -1), lat = c(1, 0, -1, 0),
                       distance = c(10, 20, 30, 40))
grid$stn <- list(stations)
dd <- data.frame(ID = factor(4:1), value = c(50, NA, 10, 20))
fit <- check_selection(grid, dd, m = 0)
stopifnot(identical(unname(unlist(fit[directions])), c(1L, 1L, 0L, 1L)),
          abs(fit$value - 190 / 7) < 1e-12)
dd$value[2] <- 30
for (i in 1:4) {
  fit <- check_selection(grid, dd[dd$ID != i, ])
  stopifnot(fit[[directions[i]]] == 0L, fit$nstn == 3L)
}
stopifnot(is.na(check_selection(grid, dd, month = 2)$value),
          check_selection(grid, dd, month = 2, nmin = 1, m = 1e6)$value == 20,
          nrow(check_selection(grid[FALSE, ], dd)) == 0L)

# A full quadrant must not hide a farther station in a different quadrant.
# Tied distances preserve table order. Missing daily values free up places.
s <- stations[rep(1:4, each = 5), ]
s$ID <- seq_len(nrow(s))
s$distance <- rep(1:4, each = 5)
grid$stn <- list(s)
dd <- data.frame(ID = 20:1, value = (20:1)^2)
dd$value[dd$ID %in% c(1, 7)] <- c(Inf, NA)
fit <- check_selection(grid, dd)
chosen <- c(2:4, 6, 8:9, 11:13, 16:18)
reference <- adw_caesar2006_r(grid, dd[dd$ID %in% chosen, ], nmax = 12)
stopifnot(fit$nstn == 12L, all(fit[directions] == 3L),
          identical(fit$value, reference$value),
          check_selection(grid, dd, nmax = 10)$nstn_NW == 1L)

# Only the three nearest available stations contribute in a single quadrant.
grid$stn <- list(s[1:5, ])
fit <- check_selection(grid, dd, m = 0)
stopifnot(fit$nstn_NE == 3L, fit$nstn == 3L, abs(fit$value - mean((2:4)^2)) < 1e-12)

# The only usable observations occur after the old scan limit.
s <- stations[rep(1L, 503), ]
s$ID <- 1:503
s$distance <- s$ID / 10
grid$stn <- list(s)
dd <- data.frame(ID = 501:503, value = 1:3)
mixed <- grid[rep(1, 4), ]
mixed$stn[[1]] <- s[FALSE, ]
mixed$cdd_month1[2] <- NA_real_
mixed$lon[3] <- Inf
stopifnot(identical(check_selection(mixed, dd)$nstn, c(NA_integer_, NA_integer_, NA_integer_, 3L)),
          is.na(check_selection(grid, dd, candidate_limit = 500)$value))

# Across the date line, east and west follow the initial bearing.
grid$lon <- 179
grid$stn <- list(data.frame(ID = 501:503, lon = c(-179, -179, 178),
                            lat = c(1, -1, 1), distance = c(10, 20, 30)))
fit <- check_selection(grid, dd)
stopifnot(identical(unname(unlist(fit[directions])), c(1L, 1L, 0L, 1L)))
