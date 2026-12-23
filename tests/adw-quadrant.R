library(adw)

# All 16 combinations of occupied quadrants, with three stations in each.
sectors <- list(integer(), 1, 2, 3, 4,
                c(1, 2), c(2, 3), c(3, 4), c(4, 1),
                c(1, 3), c(2, 4), 1:3, 2:4, c(1, 3, 4), c(1, 2, 4), 1:4)
station <- data.frame(ID = 1:12, lon = rep(c(0, 1, 0, -1), each = 3),
                      lat = rep(c(1, 0, -1, 0), each = 3), distance = 1:12)
grid <- data.frame(lon = rep(0, 16), lat = 0, cdd_month1 = 100, cdd_month2 = 7)
grid$stn <- lapply(sectors, function(q) station[rep(1:4, each = 3) %in% q, ])
dd <- data.frame(ID = factor(12:1), value = (12:1)^2)
rules <- c("unrestricted", "at_least_two", "opposite_pair")
valid_rows <- list(2:16, 6:16, 10:16)

for (interpolate in list(adw_quadrant, adw_quadrant_r)) {
  baseline <- interpolate(grid, dd)
  stopifnot(identical(baseline, interpolate(grid, dd, quadrant_rule = "unrestricted")))
  for (i in seq_along(rules)) {
    ok <- valid_rows[[i]]
    x <- interpolate(grid, dd, quadrant_rule = rules[i])
    reference <- adw_quadrant_r(grid, dd, quadrant_rule = rules[i])
    stopifnot(identical(x[-3], reference[-3]),
              isTRUE(all.equal(x$value, reference$value, tolerance = 1e-12)),
              identical(which(!is.na(x$value)), ok),
              identical(x[ok, ], baseline[ok, ]),
              identical(x[1:2], baseline[1:2]),
              all(is.na(x[-ok, 3:8])),
              is.double(x$value), all(vapply(x[4:8], is.integer, logical(1))),
              identical(interpolate(grid, dd, check = FALSE, quadrant_rule = rules[i]), x),
              nrow(interpolate(grid[FALSE, ], dd, quadrant_rule = rules[i])) == 0L)
  }

  # NE and SW. The fourth selected station is the first one in SW.
  pair <- grid[10, ]
  stopifnot(identical(interpolate(pair, dd, m = 0, nmax = 4, quadrant_rule = rules[3]),
                      interpolate(pair, dd, m = 0, nmax = 4)),
            is.na(interpolate(pair, dd, nmax = 3, quadrant_rule = rules[2])$value),
            is.na(interpolate(pair, dd, candidate_limit = 3, quadrant_rule = rules[3])$value),
            is.na(interpolate(pair, dd, month = 2, quadrant_rule = rules[3])$value),
            is.na(interpolate(pair, dd, nmin = 7, quadrant_rule = rules[3])$value))

  # A change in daily availability can eliminate a previously valid pair.
  partial <- dd
  partial$value[partial$ID %in% 7:9] <- NA_real_
  stopifnot(interpolate(pair, partial)$nstn == 3L,
            all(is.na(interpolate(pair, partial, check = FALSE, quadrant_rule = rules[3])[3:8])),
            is.na(interpolate(pair, dd, nmin = 1, nmax = 1, quadrant_rule = rules[2])$value),
            inherits(try(interpolate(grid, dd, quadrant_rule = "unknown"), silent = TRUE), "try-error"))
}
