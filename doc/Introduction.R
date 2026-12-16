## ----include = FALSE, message=FALSE-------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>", message = FALSE, fig.width = 7.5, fig.height = 5.9,
  fig.align = "center", dpi = 144, fig.retina = 1, out.width = "100%"
)

## ----eval=FALSE---------------------------------------------------------------
# install.packages("adw")

## ----eval=FALSE---------------------------------------------------------------
# if (!requireNamespace("pak", quietly = TRUE)) {
#   install.packages("pak")
# }
# pak::pak("PanfengZhang/adw")

## ----eval=FALSE---------------------------------------------------------------
# install.packages(c("cnmap", "ggplot2", "tibble", "rnaturalearth", "rnaturalearthdata"))

## ----station-observations, fig.alt="Simulated temperatures at 100 stations in and around Henan, China."----
library(adw)
library(ggplot2)
library(sf)
library(cnmap)

set.seed(1)
tavg <- data.frame(lon = runif(100, 110, 117),
                   lat = runif(100, 31, 37),
                   value = runif(100, 20, 35))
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

## ----adw-sf, fig.alt="ADW estimates at grid centers within the Henan boundary."----
sf_fit <- adw(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
head(sf_fit)

plot_grid <- function(data, title, subtitle) {
  ggplot() +
    geom_tile(data = data, aes(lon, lat, fill = value)) +
    border + temperature_scale(scale_fill_fermenter) + map_style +
    labs(title = title, subtitle = subtitle)
}
plot_grid(sf_fit, "Temperature inside Henan", "ADW  |  0.1-degree grid  |  400 km search radius")

## ----adw-spatvector-----------------------------------------------------------
library(terra)

hmap_sv <- getMap(code = "410000", returnClass = "sv")
sv_fit <- adw(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
shared <- merge(sf_fit, sv_fit, by = c("lon", "lat"))
c(sf = nrow(sf_fit), SpatVector = nrow(sv_fit), shared = nrow(shared))
all.equal(shared$value.x, shared$value.y)

## ----adw-bounds, fig.alt="Temperature estimates covering a rectangular grid around Henan."----
bounds <- c(110, 117, 31, 37)
rectangle <- adw(tavg, extent = bounds, gridsize = 0.1, cdd = 400)
plot_grid(rectangle, "Temperature across the full rectangle",
          "ADW  |  0.1-degree grid  |  400 km search radius")

## ----grid-cell-means, fig.alt="Half-degree cell averages with unobserved cells in white."----
cells <- points2grid(tavg, extent = bounds, gridsize = 0.5)
plot_grid(cells, "Mean temperature by grid cell",
          "0.5-degree grid  |  White cells have no observations")

## ----area-mean----------------------------------------------------------------
observed <- cells[is.finite(cells$value), ]
awa(observed$value, observed$lat)

## ----paper-inputs-------------------------------------------------------------
library(adw)
library(ggplot2)
library(sf)

simulated <- adw_paper_data_simulate(n_stations = 648, n_observations = 580,
                                     n_candidates = 648, seed = 90421)
grd_stn <- tibble::as_tibble(simulated$grd_stn)
max_cdd <- do.call(pmax, grd_stn[paste0("cdd_month", 1:12)])
grd_stn$stn <- Map(function(s, radius) {
  s[s$distance < radius, ]
}, grd_stn$stn, max_cdd)

dd <- simulated$dd
observations <- dd[c("ID", "value")]
time <- unique(dd$time)
month <- as.integer(format(time, "%m", tz = "UTC"))
time_label <- format(time, "%Y-%m-%d %H:%M UTC", tz = "UTC")
head(grd_stn[c("lon", "lat", "cdd_month1")])
head(grd_stn$stn[[which.max(vapply(grd_stn$stn, nrow, integer(1)))]])
head(dd)

## ----paper-stations, fig.width=9, fig.height=5.9, fig.alt="Global temperature anomalies at 580 simulated stations. Grey points mark missing observations."----
wld <- rnaturalearth::ne_coastline(scale = 110, returnclass = "sf")
stations <- merge(simulated$stations, dd, by = "ID", all.x = TRUE)
world <- coord_sf(crs = 4326, default_crs = 4326, xlim = c(-180, 180),
                  ylim = c(-90, 90), expand = FALSE)
coast <- geom_sf(data = wld, colour = "#435663", linewidth = 0.25)
limit <- max(5, ceiling(max(abs(dd$value))))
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
full <- max(1L, vapply(grd_stn$stn, nrow, integer(1)))
original_r <- adw_paper_r(grd_stn, observations, month = month,
                          candidate_limit = full)
original_cpp <- adw_paper_rcpp(grd_stn, observations, month = month,
                                candidate_limit = full)

stopifnot(identical(original_r$nstn, original_cpp$nstn),
          isTRUE(all.equal(original_r, original_cpp, tolerance = 1e-12)))
head(original_r[is.finite(original_r$value), ])

## ----original-map, fig.width=9, fig.height=5.9, fig.alt="Global temperature anomalies using the nearest three to ten stations per land grid point."----
plot_anomalies <- function(result, title) {
  ggplot() +
    geom_tile(data = result, aes(lon, lat, fill = value), width = 5, height = 5) +
    coast + anomaly_scale + world + map_style +
    labs(title = title, subtitle = paste(time_label, " |  Grey indicates missing estimates"))
}
plot_anomalies(original_r, "Original ADW with the 3 to 10 nearest stations")

## ----revised-interpolate------------------------------------------------------
revised_r <- adw_paper_r_revised(grd_stn, observations, month = month)
revised_cpp <- adw_paper_rcpp_revised(grd_stn, observations, month = month)

counts <- c("nstn_NE", "nstn_SE", "nstn_SW", "nstn_NW")
valid <- is.finite(revised_r$value)
used <- revised_r[valid, counts]
stopifnot(identical(is.na(original_r$value), is.na(revised_r$value)),
          identical(revised_r[counts], revised_cpp[counts]),
          isTRUE(all.equal(revised_r, revised_cpp, tolerance = 1e-12)),
          all(used >= 0 & used <= 3),
          all(rowSums(used) == revised_r$nstn[valid]),
          all(revised_r$nstn[valid] %in% 3:12),
          all(is.na(revised_r[!valid, c("value", "nstn", counts)])))
head(revised_r[valid, ])

## ----revised-map, fig.width=9, fig.height=5.9, fig.alt="Global temperature anomalies estimated by four-quadrant ADW with three to twelve stations per grid point."----
plot_anomalies(revised_r, "Four-quadrant ADW with up to 3 stations per quadrant")

## ----paper-directions, fig.width=9, fig.height=5.9, fig.alt="Map of the number of occupied quadrants at each interpolated land grid point."----
direction_map <- revised_cpp[c("lon", "lat")]
direction_map$directions <- factor(rowSums(revised_cpp[counts] > 0), levels = 1:4)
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
  daily[[i]] <- adw_paper_rcpp_revised(
    grd_stn, days[[i]], month = month, check = check_grid
  )
  check_grid <- FALSE
}
reference <- adw_paper_rcpp_revised(grd_stn, second_day, month = month)
stopifnot(identical(daily[[1]], revised_cpp), identical(daily[[2]], reference))
vapply(daily, function(x) sum(is.finite(x$value)), integer(1))

