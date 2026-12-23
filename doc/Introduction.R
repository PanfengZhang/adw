## ----include = FALSE, message=FALSE-------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>", message = FALSE, fig.width = 7.5, fig.height = 5.9,
  fig.align = "center", dpi = 144, fig.retina = 1, out.width = "100%"
)

## ----eval=FALSE---------------------------------------------------------------
# if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
# pak::pak("PanfengZhang/adw")
# packageVersion("adw")

## ----eval=FALSE---------------------------------------------------------------
# install.packages("adw")

## ----eval=FALSE---------------------------------------------------------------
# install.packages(c("cnmap", "rnaturalearth", "rnaturalearthdata", "ggplot2", "tibble"))

## ----simulate-stations--------------------------------------------------------
library(adw)
set.seed(1)
tavg <- data.frame(lon = runif(100, 110, 117),
                   lat = runif(100, 31, 37),
                   value = runif(100, 20, 35))
head(tavg)

## ----station-observations, fig.alt="Simulated temperatures at 100 stations in and around Henan, China."----
library(ggplot2)
library(sf)
library(cnmap)

hmap_sf <- getMap(code = "410000", returnClass = "sf") |> st_make_valid()

map_style <- theme_minimal(base_size = 12) +
  theme(axis.title = element_blank(), legend.position = "bottom",
        legend.title.position = "bottom", legend.title = element_text(hjust = 0.5),
        plot.title = element_text(face = "bold", colour = "#19364B"),
        plot.subtitle = element_text(colour = "#405A6B", margin = margin(b = 9)),
        panel.grid.major = element_line(colour = "#DEE6EA", linewidth = 0.3),
        panel.background = element_rect(fill = "#F6F9FA", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(10, 14, 8, 10))
temperature_scale <- function(scale) {
  scale(palette = "YlOrRd", direction = 1, breaks = 25:32,
        limits = c(20, 35), na.value = "white", name = "Temperature (\u00B0C)",
        guide = guide_coloursteps(show.limits = TRUE,
                                  theme = theme(legend.key.width = grid::unit(8, "cm"))))
}
border <- geom_sf(data = hmap_sf, fill = NA, colour = "#263D4B", linewidth = 0.45)
ggplot() + border +
  geom_point(data = tavg, aes(lon, lat, colour = value), shape = 17, size = 3) +
  temperature_scale(scale_colour_fermenter) + map_style +
  labs(title = "Station temperatures", subtitle = "Henan and surrounding areas  |  100 simulated stations")

## ----adw-bounds, fig.alt="Temperature estimates on a rectangular grid around Henan."----
bounds <- c(110, 117, 31, 37)
surface <- adw(tavg, extent = bounds, gridsize = 0.1, cdd = 400)
rect <- adw_vector(tavg, extent = bounds, gridsize = 0.1, cdd = 400)
stopifnot(identical(surface, rect))
head(surface, 3)

plot_grid <- function(data, title, subtitle) {
  ggplot() +
    geom_tile(data = data, aes(lon, lat, fill = value)) +
    border + temperature_scale(scale_fill_fermenter) + map_style +
    labs(title = title, subtitle = subtitle)
}
plot_grid(surface, "Temperature across the full rectangle",
          "ADW  |  0.1-degree grid  |  400 km search radius")

## ----adw-sf, fig.alt="ADW estimates at grid centers inside Henan."------------
sf_fit <- adw(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
polygon_sf <- adw_sf(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
stopifnot(identical(sf_fit, polygon_sf))
head(sf_fit)
plot_grid(sf_fit, "Temperature inside Henan", "ADW  |  0.1-degree grid  |  400 km search radius")

## ----adw-spatvector-----------------------------------------------------------
library(terra)

hmap_sv <- getMap(code = "410000", returnClass = "sv")
sv_fit <- adw(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
polygon_sv <- adw_sv(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
stopifnot(identical(sv_fit, polygon_sv))
shared <- merge(sf_fit, sv_fit, by = c("lon", "lat"))
stopifnot(nrow(shared) > 0, isTRUE(all.equal(shared$value.x, shared$value.y)))
data.frame(sf = nrow(sf_fit), SpatVector = nrow(sv_fit), shared = nrow(shared))

## ----grid-cell-means, fig.alt="Half-degree cell averages with unobserved cells in white."----
cells <- points2grid(tavg, extent = bounds, gridsize = 0.5)
rect_cells <- points2grid_vector(tavg, extent = bounds, gridsize = 0.5)
stopifnot(identical(cells, rect_cells))
head(cells)
plot_grid(cells, "Mean temperature by grid cell",
          "0.5-degree grid  |  White cells have no observations")

## ----polygon-cell-means-------------------------------------------------------
sf_cells <- points2grid_sf(tavg, extent = hmap_sf, gridsize = 0.5)
sv_cells <- points2grid_sv(tavg, extent = hmap_sv, gridsize = 0.5)
stopifnot(identical(sf_cells, points2grid(tavg, hmap_sf, gridsize = 0.5)),
          identical(sv_cells, points2grid(tavg, hmap_sv, gridsize = 0.5)))

## ----area-mean----------------------------------------------------------------
observed <- cells[is.finite(cells$value), ]
nrow(observed)
awa(dat = observed$value, lat = observed$lat)

## -----------------------------------------------------------------------------
library(adw)

grid <- data.frame(lon = 0, lat = 0, cdd_month1 = 100, cdd_month2 = 65)
grid$stn <- list(data.frame(
  ID = LETTERS[1:7],
  lon = c(0.1, 0.2, 0.3, 0.4, 0.6, 0, -0.8),
  lat = c(0.1, 0.2, 0.3, 0.4, 0, -0.7, 0),
  distance = c(15.7, 31.5, 47.2, 62.9, 66.7, 77.8, 89.0)
))
dd <- data.frame(ID = LETTERS[1:7], value = c(2, 3, 4, 5, 1, NA, -1))

## -----------------------------------------------------------------------------
caesar <- adw_caesar2006(grid, dd, month = 1)
caesar_r <- adw_caesar2006_r(grid, dd, month = 1)
stopifnot(isTRUE(all.equal(caesar, caesar_r, tolerance = 1e-12)))
caesar

## ----global-inputs------------------------------------------------------------
library(ggplot2)
library(sf)

simulated <- adw_simulate(n_stations = 648, n_observations = 580,
                          n_candidates = 648, seed = 90421)
grd_stn <- tibble::as_tibble(simulated$grd_stn)
max_cdd <- do.call(pmax, grd_stn[paste0("cdd_month", 1:12)])
grd_stn$stn <- Map(function(s, radius) {
  s[s$distance < radius, ]
}, grd_stn$stn, max_cdd)

sim_dd <- simulated$dd
observations <- sim_dd[c("ID", "value")]
time <- unique(sim_dd$time)
month <- as.integer(format(time, "%m", tz = "UTC"))
time_label <- format(time, "%Y-%m-%d %H:%M UTC", tz = "UTC")
head(grd_stn[c("lon", "lat", "cdd_month1")])
sizes <- vapply(grd_stn$stn, nrow, integer(1))
head(grd_stn$stn[[which.max(sizes)]])
head(sim_dd)

## ----global-stations, fig.width=9, fig.height=5.9, fig.alt="Global temperature anomalies at 580 simulated stations. Grey points mark missing observations."----
map_style <- theme_minimal(base_size = 12) +
  theme(axis.title = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", colour = "#19364B"),
        plot.subtitle = element_text(colour = "#405A6B", margin = margin(b = 9)),
        panel.grid.major = element_line(colour = "#DEE6EA", linewidth = 0.3))
wld <- rnaturalearth::ne_coastline(scale = 110, returnclass = "sf")
stations <- merge(simulated$stations, sim_dd, by = "ID", all.x = TRUE)
world <- coord_sf(crs = 4326, default_crs = 4326, xlim = c(-180, 180),
                  ylim = c(-90, 90), expand = FALSE)
coast <- geom_sf(data = wld, colour = "#435663", linewidth = 0.25)
limit <- max(5, ceiling(max(abs(sim_dd$value))))
anomaly_scale <- scale_fill_fermenter(
  type = "div", palette = "RdBu", direction = -1, breaks = -4:4,
  limits = c(-limit, limit), na.value = "#A2ADB3",
  name = "Temperature anomaly (\u00B0C)",
  guide = guide_coloursteps(show.limits = FALSE,
                            theme = theme(legend.key.width = grid::unit(8, "cm")))
)
ggplot() + coast +
  geom_point(data = stations, aes(lon, lat, fill = value),
             shape = 21, size = 1.9, stroke = 0.2, colour = "#35434B") +
  anomaly_scale + world + map_style +
  labs(title = "Station anomalies", subtitle = time_label)

## ----original-interpolate-----------------------------------------------------
full <- max(1L, sizes)
caesar <- adw_caesar2006(grd_stn, observations, month = month,
                         candidate_limit = full)
caesar_r <- adw_caesar2006_r(grd_stn, observations, month = month,
                             candidate_limit = full)
stopifnot(identical(caesar$nstn, caesar_r$nstn),
          isTRUE(all.equal(caesar, caesar_r, tolerance = 1e-12)))
head(caesar[is.finite(caesar$value), ])

## ----original-map, fig.width=9, fig.height=5.9, fig.alt="Global temperature anomalies using the nearest three to ten stations per land grid point."----
plot_anomalies <- function(result, title) {
  ggplot() +
    geom_tile(data = result, aes(lon, lat, fill = value), width = 5, height = 5) +
    coast + anomaly_scale + world + map_style +
    labs(title = title, subtitle = paste(time_label, " |  Grey indicates missing estimates"))
}
plot_anomalies(caesar, "Classical ADW with the 3 to 10 nearest stations")

## -----------------------------------------------------------------------------
jan <- adw_quadrant(grid, dd, month = 1)
jan_r <- adw_quadrant_r(grid, dd, month = 1)
stopifnot(identical(jan[-3], jan_r[-3]),
          isTRUE(all.equal(jan$value, jan_r$value, tolerance = 1e-12)))
jan

## -----------------------------------------------------------------------------
feb_dd <- data.frame(ID = LETTERS[1:7], value = c(NA, 3, 4, 5, 1, 2, -1))
feb <- adw_quadrant(grid, feb_dd, month = 2)
feb
stopifnot(feb$nstn == 3L, feb$nstn_NE == 3L)

## ----quadrant-interpolate-----------------------------------------------------
quadrant <- adw_quadrant(grd_stn, observations, month = month)
quadrant_r <- adw_quadrant_r(grd_stn, observations, month = month)

counts <- c("nstn_NE", "nstn_SE", "nstn_SW", "nstn_NW")
valid <- is.finite(quadrant$value)
used <- quadrant[valid, counts]
stopifnot(identical(is.na(caesar$value), is.na(quadrant$value)),
          identical(quadrant[counts], quadrant_r[counts]),
          isTRUE(all.equal(quadrant, quadrant_r, tolerance = 1e-12)),
          all(used >= 0 & used <= 3),
          all(rowSums(used) == quadrant$nstn[valid]),
          all(quadrant$nstn[valid] %in% 3:12),
          all(is.na(quadrant[!valid, c("value", "nstn", counts)])))
head(quadrant[valid, ])

## ----quadrant-map, fig.width=9, fig.height=5.9, fig.alt="Global temperature anomalies estimated by four-quadrant ADW with three to twelve stations per grid point."----
plot_anomalies(quadrant, "Four-quadrant ADW with up to 3 stations per quadrant")

## ----contributing-quadrants, fig.width=9, fig.height=5.9, fig.alt="Map of the number of occupied quadrants at each interpolated land grid point."----
direction_map <- quadrant[c("lon", "lat")]
direction_map$directions <- factor(rowSums(quadrant[counts] > 0), levels = 1:4)
ggplot() +
  geom_tile(data = direction_map, aes(lon, lat, fill = directions), width = 5, height = 5) +
  coast + world + map_style +
  scale_fill_manual(values = c("#E99636", "#EACD7B", "#56ACA1", "#165777"),
                    na.value = "#CDD4D9", drop = FALSE,
                    name = "Contributing quadrants", na.translate = TRUE,
                    labels = function(x) ifelse(is.na(x), "No estimate", x)) +
  labs(title = "How many directions contribute?",
       subtitle = "A quadrant counts once whether it contributes one, two or three stations.")

## ----daily-checks-example-----------------------------------------------------
second_day <- observations[rev(which(seq_len(nrow(observations)) %% 5L != 0L)), ]
days <- list(observations, second_day)
daily <- vector("list", length(days))
check_grid <- TRUE
for (i in seq_along(days)) {
  daily[[i]] <- adw_quadrant(
    grd_stn, days[[i]], month = month, check = check_grid
  )
  check_grid <- FALSE
}
reference <- adw_quadrant(grd_stn, second_day, month = month)
stopifnot(identical(daily[[1]], quadrant), identical(daily[[2]], reference))
vapply(daily, function(x) sum(is.finite(x$value)), integer(1))

## -----------------------------------------------------------------------------
adjacent <- dd
adjacent$value[adjacent$ID == "G"] <- NA
a <- adw_quadrant(grid, adjacent, quadrant_rule = "unrestricted")
b <- adw_quadrant(grid, adjacent, quadrant_rule = "at_least_two")
c_fit <- adw_quadrant(grid, adjacent, quadrant_rule = "opposite_pair")
stopifnot(identical(a, adw_quadrant(grid, adjacent)),
          identical(a, b), is.na(c_fit$value))
rbind(A = a, B = b, C = c_fit)

## -----------------------------------------------------------------------------
opposite <- adw_quadrant_r(grid, dd, quadrant_rule = "opposite_pair")
stopifnot(identical(opposite, jan_r))

## -----------------------------------------------------------------------------
feb_b <- adw_quadrant_r(grid, feb_dd, month = 2, quadrant_rule = "at_least_two")
feb_c <- adw_quadrant_r(grid, feb_dd, month = 2, quadrant_rule = "opposite_pair")
stopifnot(is.finite(feb$value), is.na(feb_b$value), is.na(feb_c$value))

## ----quadrant-rules-compare---------------------------------------------------
a <- adw_quadrant(grd_stn, observations, month, check = FALSE,
                  quadrant_rule = "unrestricted")
b <- adw_quadrant(grd_stn, observations, month, check = FALSE,
                  quadrant_rule = "at_least_two")
c_fit <- adw_quadrant(grd_stn, observations, month, check = FALSE,
                      quadrant_rule = "opposite_pair")

stopifnot(identical(a, quadrant))
rules <- c("unrestricted", "at_least_two", "opposite_pair")
fits <- list(a, b, c_fit)
for (i in seq_along(rules)) {
  r_fit <- adw_quadrant_r(grd_stn, observations, month, check = FALSE,
                          quadrant_rule = rules[i])
  stopifnot(identical(r_fit[-3], fits[[i]][-3]),
            isTRUE(all.equal(r_fit$value, fits[[i]]$value, tolerance = 1e-12)))
}

ok_a <- is.finite(a$value)
ok_b <- is.finite(b$value)
ok_c <- is.finite(c_fit$value)
stopifnot(all(!ok_c | ok_b), all(!ok_b | ok_a),
          identical(b[ok_b, ], a[ok_b, ]),
          identical(c_fit[ok_c, ], a[ok_c, ]))
retained <- c(sum(ok_a), sum(ok_b), sum(ok_c))
data.frame(rule = rules, estimates = retained, lost_from_A = sum(ok_a) - retained,
           coverage_pct = round(100 * retained / nrow(grd_stn), 1))

## ----quadrant-rules-map, fig.width=9, fig.height=5.9, fig.alt="Simulated land grid showing where each quadrant rule permits an estimate."----
coverage_map <- a[c("lon", "lat")]
coverage_map$passes <- "None"
coverage_map$passes[ok_a] <- "A only"
coverage_map$passes[ok_b] <- "A and B"
coverage_map$passes[ok_c] <- "A, B and C"
ggplot() +
  geom_tile(data = coverage_map, aes(lon, lat, fill = passes), width = 5, height = 5) +
  coast + world + map_style +
  scale_fill_manual(name = "Rules passed",
                    values = c("None" = "#CDD4D9", "A only" = "#D96427",
                               "A and B" = "#EACD7B", "A, B and C" = "#165777"),
                    limits = c("None", "A only", "A and B", "A, B and C")) +
  labs(title = "Which grid points retain an estimate?", subtitle = time_label)

## ----eval=FALSE---------------------------------------------------------------
# help("adw_caesar2006", package = "adw")
# help("adw_quadrant", package = "adw")
# help("adw_simulate", package = "adw")
# packageVersion("adw")
# sessionInfo()

## ----eval=FALSE---------------------------------------------------------------
# citation("adw")
