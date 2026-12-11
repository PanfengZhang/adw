---
title: "adw"
output: 
  html_document:
    highlight: textmate
    keep_md: true
    number_sections: no
    theme: united
    toc: yes
    toc_float: yes
vignette: >
  %\VignetteIndexEntry{adw: Angular Distance Weighting Interpolation}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---




## Angular Distance Weighting Interpolation

The `adw` package interpolates irregularly spaced station observations onto
regular longitude-latitude grids using angular distance weighting. Each
interpolated value depends on the distances to nearby stations and the angular
separation between those stations as seen from the grid point.

Use `points2grid()` to average station observations within grid cells
(Jones and Hulme, 1996), and `awa()` to calculate area-weighted averages of
gridded values.

## Citation

If you use `adw` in your research, please cite the version of the package you
used. This R command prints the citation for the installed version.

```r
citation("adw")
```

The `adw_paper_r()` and `adw_paper_rcpp()` functions were developed for the
following manuscript.

> Panfeng Zhang, Guoyu Ren, Xiaolan L. Wang, Yun Qin, Yuyu Ren, Xiubao Sun,
> Guowei Yang, Jiajun He, Xiang Zheng, Siqi Zhang, and Chenchen Ren.
> *A global gridded dataset of daily surface air temperature over land since 1900*.
> Unpublished manuscript.

When a public version of the manuscript is available, please cite that version
alongside the package if you refer to the associated dataset.

## References

Caesar, J., Alexander, L., and Vose, R. (2006). Large-scale changes in observed
daily maximum and minimum temperatures: Creation and analysis of a new gridded
data set. *Journal of Geophysical Research*, 111.
<https://doi.org/10.1029/2005JD006280>

Jones, P. D., and Hulme, M. (1996). Calculating regional climatic time series
for temperature and precipitation: Methods and illustrations. *International
Journal of Climatology*, 16(4), 361–377.
<https://doi.org/10.1002/(SICI)1097-0088(199604)16:4%3C361::AID-JOC53%3E3.0.CO;2-F>


## Installation

To install the latest CRAN release, run the following command.

```r
install.packages("adw")
```

## Examples

All station locations and temperature values in these examples are simulated.

### Example 1. Simulate and plot station observations

Generate simulated temperatures and plot the station locations on a map of Henan, China.

```r
library(sf)
library(ggplot2)
library(adw)
library(cnmap)

set.seed(1)
tavg <- data.frame(lon = runif(100, min = 110, max = 117),
                   lat = runif(100, min = 31, max = 37),
                   value = runif(100, min = 20, max = 35))

hmap <- getMap(code = "410000", returnClass = "sf")
ggplot() +
  geom_point(data = tavg, aes(x = lon, y = lat, colour = value), 
             pch = 17, size = 2.5) +
  geom_sf(data = st_cast(hmap, 'MULTILINESTRING')) +
  scale_colour_fermenter(palette = "YlOrRd",
                         direction = 1,
                         breaks = seq(from = 25, to = 32, by = 1),
                         limits = c(0, 100),
                         name = expression("\u00B0C")) +
  ggtitle("Simulated station observations") +
  theme_bw() +
  theme(axis.title = element_blank(),
        legend.key.width = unit(0.5,"cm"),
        legend.key.height = unit(1.5, "cm"),
        plot.title = element_text(hjust = 0.5, size = 11))
```

![](man/figures/README-station-observations.png)<!-- -->

### Example 2. Interpolate over an `sf` extent

Pass an `sf` polygon in WGS 84 (EPSG:4326) as the `extent` argument to `adw()`.


```r
library(adw)
hmap_sf <- getMap(code = "410000", returnClass = "sf") |> st_make_valid()
dg <- adw(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
head(dg)
#>          lon      lat    value
#> 50  115.3105 31.43345 28.89078
#> 107 114.7105 31.53345 28.40398
#> 108 114.8105 31.53345 28.45766
#> 109 114.9105 31.53345 28.64374
#> 110 115.0105 31.53345 28.71852
#> 113 115.3105 31.53345 28.92356
ggplot() +
  geom_tile(data = dg, aes(x = lon, y = lat, fill = value)) +
  geom_sf(data = st_cast(hmap_sf, 'MULTILINESTRING')) +
  scale_fill_fermenter(palette = "YlOrRd",
                       direction = 1,
                       breaks = seq(from = 25, to = 32, by = 1),
                       limits = c(0, 100),
                       name = expression("\u00B0C"),
                       na.value = "white") +
  ggtitle("Angular distance weighting interpolation") +
  theme_bw() +
  theme(axis.title = element_blank(),
        legend.key.width = unit(0.5,"cm"),
        legend.key.height = unit(1.5, "cm"),
        plot.title = element_text(hjust = 0.5, size = 11))
```

![](man/figures/README-adw-sf.png)<!-- -->

### Example 3. Interpolate over a `SpatVector` extent

Pass a `terra::SpatVector` polygon in WGS 84 (EPSG:4326) as the interpolation extent.


```r
library(adw)
library(terra)
#> terra 1.7.71
hmap_sv <- getMap(code = "410000", returnClass = "sv")
dg <- adw(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
head(dg)
#>        lon      lat    value
#> 1 115.3105 31.43345 28.89078
#> 2 114.7105 31.53345 28.40398
#> 3 114.8105 31.53345 28.45766
#> 4 114.9105 31.53345 28.64374
#> 5 115.0105 31.53345 28.71852
#> 6 115.3105 31.53345 28.92356
ggplot() +
  geom_tile(data = dg, aes(x = lon, y = lat, fill = value)) +
  geom_sf(data = st_cast(hmap_sf, 'MULTILINESTRING')) +
  scale_fill_fermenter(palette = "YlOrRd",
                       direction = 1,
                       breaks = seq(from = 25, to = 32, by = 1),
                       limits = c(0, 100),
                       name = expression("\u00B0C"),
                       na.value = "white") +
  ggtitle("Angular distance weighting interpolation") +
  theme_bw() +
  theme(axis.title = element_blank(),
        legend.key.width = unit(0.5,"cm"),
        legend.key.height = unit(1.5, "cm"),
        plot.title = element_text(hjust = 0.5, size = 11))
```

![](man/figures/README-adw-spatvector.png)<!-- -->

### Example 4. Interpolate over a numeric extent

Specify the extent as a numeric vector in the order `c(xmin, xmax, ymin, ymax)`.
The limits are in degrees.


```r
library(adw)
interpExtent <- c(110.36, 116.65, 31.38, 36.37) # [xmin, xmax, ymin, ymax]
dg <- adw(tavg, extent = interpExtent, gridsize = 0.1, cdd = 400)
head(dg)
#>      lon   lat    value
#> 1 110.41 31.43 24.57478
#> 2 110.51 31.43 24.44855
#> 3 110.61 31.43 24.41044
#> 4 110.71 31.43 24.36908
#> 5 110.81 31.43 24.32720
#> 6 110.91 31.43 24.28706
ggplot() +
  geom_tile(data = dg, aes(x = lon, y = lat, fill = value)) +
  geom_sf(data = st_cast(hmap_sf, 'MULTILINESTRING')) +
  scale_fill_fermenter(palette = "YlOrRd",
                       direction = 1,
                       breaks = seq(from = 25, to = 32, by = 1),
                       limits = c(0, 100),
                       name = expression("\u00B0C"),
                       na.value = "white") +
  ggtitle("Angular distance weighting interpolation") +
  theme_bw() +
  theme(axis.title = element_blank(),
        legend.key.width = unit(0.5,"cm"),
        legend.key.height = unit(1.5, "cm"),
        plot.title = element_text(hjust = 0.5, size = 11))
```

![](man/figures/README-adw-bounds.png)<!-- -->


### Example 5. Gridding station data with `points2grid()`


Use `points2grid()` to average station values within each grid cell. The extent
can be a numeric vector `c(xmin, xmax, ymin, ymax)`, an `sf` polygon, or a
`SpatVector` polygon.


```r
library(adw)
interpExtent <- c(110.36, 116.65, 31.38, 36.37) # [xmin, xmax, ymin, ymax]
dg <- points2grid(tavg, extent = interpExtent, gridsize = 0.5)
head(dg)
#>      lon   lat   value
#> 1 110.61 31.63     NaN
#> 2 111.11 31.63     NaN
#> 3 111.61 31.63     NaN
#> 4 112.11 31.63     NaN
#> 5 112.61 31.63     NaN
#> 6 113.11 31.63 21.2272
ggplot() +
  geom_tile(data = dg, aes(x = lon, y = lat, fill = value)) +
  geom_sf(data = st_cast(hmap_sf, 'MULTILINESTRING')) +
  scale_fill_fermenter(palette = "YlOrRd",
                       direction = 1,
                       breaks = seq(from = 25, to = 32, by = 1),
                       limits = c(0, 100),
                       name = expression("\u00B0C"),
                       na.value = "white") +
  ggtitle("Mean station values by grid cell") +
  theme_bw() +
  theme(axis.title = element_blank(),
        legend.key.width = unit(0.5,"cm"),
        legend.key.height = unit(1.5, "cm"),
        plot.title = element_text(hjust = 0.5, size = 11))
```

![](man/figures/README-grid-cell-means.png)<!-- -->

### Example 6. Calculate an area-weighted average

On a regular longitude-latitude grid, cell areas vary with latitude.
`awa()` weights each value by the cosine of the cell's center latitude.
Remove cells with missing values before calculating the average.


```r
dg <- na.omit(dg)
awa(dg$value, dg$lat)
#> [1] 26.21314
```

### Example 7. Interpolate with pre-matched weather stations

With `adw` 0.5.0 and the suggested packages `rnaturalearth`, `rnaturalearthdata`,
and `tibble`, generate 580 simulated observations at one time. The simulator
returns a land grid with monthly correlation decay distances and a list of
candidate stations for each grid point. This example uses a tibble for the grid.

```r
library(adw)

simulated <- adw_paper_data_simulate(seed = 90421)
grd_stn <- tibble::as_tibble(simulated$grd_stn)
observations <- simulated$dd[c("ID", "value")]
month <- as.integer(format(simulated$dd$time[1], "%m", tz = "UTC"))

fit_r <- adw_paper_r(grd_stn, observations, month = month)
fit_rcpp <- adw_paper_rcpp(grd_stn, observations, month = month)

head(fit_r)
all.equal(fit_r, fit_rcpp)
```

For the station and interpolation maps, see the [full vignette](vignettes/Introduction.Rmd).
