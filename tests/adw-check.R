library(adw)

grid <- data.frame(lon = 0, lat = 0, cdd_month1 = 50, cdd_month2 = 30)
stations <- data.frame(
  ID = c(NA, 1:8), lon = c(0, Inf, 1, 0, -1, 0, 1, 0, 1),
  lat = c(0, 1, 0, -1, 0, 1, 1, 1, 1), distance = c(0, 1, 10, Inf, 20, 20, NA, 30, 50)
)
grid$stn <- list(stations)
dd <- data.frame(ID = factor(8:1), value = 8:1)
days <- list(dd, dd[c(4, 1, 3, 6), ], transform(dd, value = c(NA, Inf, 3:8)), dd[FALSE, ])
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# Check both settings with missing station data, ties, varying scan lengths,
# changing observation order, empty tables and different ID representations.
mixed <- grid[rep(1, 6), ]
mixed$stn[[2]]$ID <- factor(stations$ID)
mixed$stn[[3]]$ID <- as.character(stations$ID)
mixed$stn[[4]] <- stations[FALSE, ]
mixed$cdd_month1[5] <- NA
mixed$lon[6] <- Inf
encoded <- grid
encoded$stn[[1]]$ID <- as.character(stations$ID)
encoded$stn[[1]]$ID[3] <- iconv("\u00e9", to = "latin1")
unicode <- data.frame(ID = c("\u00e9", "4", "5"), value = 1:3)
duplicate <- unsorted <- broken <- grid
duplicate$stn[[1]]$ID[9] <- 2
unsorted$stn[[1]]$distance[9] <- 1
broken$stn[[1]] <- structure(list(ID = "1", lon = 0, lat = 0, distance = 1:2),
                             class = "data.frame", row.names = 1L)
for (f in list(adw_paper_r, adw_paper_rcpp, adw_paper_r_revised, adw_paper_rcpp_revised)) {
  for (day in days) {
    stopifnot(identical(f(mixed, day), f(mixed, day, check = FALSE)),
              identical(f(mixed, day, 2, 0, 1, 2, 5), f(mixed, day, 2, 0, 1, 2, 5, FALSE)))
  }
  stopifnot(identical(f(mixed, dd, check = FALSE)$nstn,
                      c(4L, 4L, 4L, NA_integer_, NA_integer_, NA_integer_)),
            f(grid, dd, nmin = 1, candidate_limit = 5, check = FALSE)$nstn == 2L,
            f(encoded, unicode, check = FALSE)$nstn == 3L,
            identical(f(encoded, unicode), f(encoded, unicode, check = FALSE)),
            fails(f(duplicate, dd)), fails(f(unsorted, dd)),
            !fails(f(duplicate, dd, candidate_limit = 8)),
            !fails(f(duplicate, dd, check = FALSE)),
            fails(f(broken, dd, check = FALSE)),
            fails(f(grid, rbind(dd, dd[1, ]), check = FALSE)),
            fails(f(grid, dd, month = 13, check = FALSE)),
            fails(f(grid, dd, candidate_limit = 0, check = FALSE)),
            fails(f(grid, dd, nmin = 4, nmax = 3, check = FALSE)))
  for (bad in list(NULL, NA, 1, "TRUE", logical(0), c(TRUE, FALSE), matrix(TRUE))) {
    stopifnot(fails(f(grid, dd, check = bad)))
  }
}

# The original default counts the first 500 rows before filtering. The
# revised default scans past them even when validation has been disabled.
grid$stn <- list(data.frame(ID = 1:503, lon = 0, lat = 1, distance = 1:503 / 100))
dd <- data.frame(ID = 501:503, value = 1:3)
stopifnot(is.na(adw_paper_r(grid, dd, check = FALSE)$value),
          is.na(adw_paper_rcpp(grid, dd, check = FALSE)$value),
          adw_paper_r_revised(grid, dd, check = FALSE)$nstn == 3L,
          adw_paper_rcpp_revised(grid, dd, check = FALSE)$nstn == 3L)
