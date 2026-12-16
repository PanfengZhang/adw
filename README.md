# adw · Angular distance weighting interpolation

`adw` estimates values on a regular longitude-latitude grid from irregularly
spaced station observations. A station's weight depends on its distance from
the grid point and its angular separation from the other selected stations.

Start with `adw()` if you have station coordinates and observations. For a
series of daily maps on the same grid, you can pre-match the stations once
and reuse their distances each day.

| Task | R function | C++ implementation |
|---|---|---|
| Interpolate over numeric bounds or a polygon | `adw()` | — |
| Use the nearest 3–10 stations from a pre-matched grid | `adw_paper_r()` | `adw_paper_rcpp()` |
| Use up to 3 stations per quadrant, 3–12 in total | `adw_paper_r_revised()` | `adw_paper_rcpp_revised()` |
| Average observations within grid cells | `points2grid()` | — |
| Calculate an area-weighted mean | `awa()` | — |

## Faster daily interpolation in 0.5.1

**GitHub release 0.5.1 substantially reduces the time needed to interpolate
many days on a fixed grid.** In our test on 2,356 grid points, the
four-quadrant C++ function took **120.6 ms** per day with full checks,
down from **247.5 ms** in 0.5.0. After validating the station tables once,
subsequent calls took **33.9 ms** on average.

All four pre-matched functions keep the same `grd_stn` and `dd` inputs.
The default `check = TRUE` checks the candidate tables on every call.
For a fixed grid, [check the tables on the first day](#check-once) and use
`check = FALSE` on later days. Both settings validate each day's observations
and select stations again as availability changes.

## Installation

**GitHub · 0.5.1** includes the performance improvements and the new
`check` argument. Install the tagged release with the `remotes` package
and a C++ toolchain such as Rtools on Windows.

```r
remotes::install_github("PanfengZhang/adw@v0.5.1")
```

**CRAN · general use.** We recommend the CRAN distribution for users who
prefer a stable release with full input validation. We recently submitted
0.5.0 to CRAN and are keeping that submission unchanged to avoid another
round of manual review in quick succession. Version 0.5.1 is available
only on GitHub. The command below installs the version currently on CRAN.

```r
install.packages("adw")
```

To run all the examples, including the maps in the tutorial, install the
optional packages with `install.packages(c("cnmap", "ggplot2", "tibble",
"rnaturalearth", "rnaturalearthdata"))`.

## Speed tests

Each time is the mean elapsed time to interpolate one variable on one day
at 2,356 grid points. The last column compares 0.5.0 with 0.5.1 after the
candidate tables have been checked. Ratios use unrounded times.

| Function | 0.5.0 | 0.5.1 · `check = TRUE` | 0.5.1 · `check = FALSE` | Speedup vs. 0.5.0 |
|---|---:|---:|---:|---:|
| `adw_paper_r()` | 258.1 ms | 158.8 ms | 97.5 ms | 2.65× |
| `adw_paper_rcpp()` | 197.5 ms | 78.1 ms | 18.9 ms | 10.46× |
| `adw_paper_r_revised()` | 490.0 ms | 295.6 ms | 231.9 ms | 2.11× |
| `adw_paper_rcpp_revised()` | 247.5 ms | 120.6 ms | 33.9 ms | 7.31× |

In a separate **eight-worker** test of `adw_paper_rcpp_revised()`, mean
time per call per worker fell from 419.0 ms in 0.5.0 to 39.3 ms in 0.5.1
with `check = FALSE` (10.65×). These measurements cover interpolation
only. Reading files, preparing daily observations and writing maps add
time. Results depend on hardware, station density and missing data.

<details>
<summary>Test design and numerical checks</summary>

We used R 4.6.2 on Windows 11 x64 and eight daily observation sets. Each
year (1900, 1940, 1980 and 2024) contributed maximum temperature on
15 January and minimum temperature on 15 July. Each function used its
default selection limits. We timed one process at a time, alternating
the order across dates. For each date we averaged two runs per setting,
using ten runs for the shorter C++ calls with `check = FALSE`. In the
parallel test each worker handled one sample. After warm-up we averaged
five calls per worker for 0.5.0 and 60 for 0.5.1.

For every function and date, both 0.5.1 settings returned results identical
to 0.5.0 in R's `identical()` test. A separate comparison covered all 29 days
of February 2000 for both temperature variables. The four-quadrant C++
estimates, total station counts and four quadrant counts matched the saved
0.5.0 results at every grid point.

</details>

## Examples

Examples 1–6 share a station table. Examples 7 and 8 use a separate
pre-matched grid. All observations are simulated. The
[full tutorial](vignettes/Introduction.Rmd) includes the plotting code
and explains how to prepare station lists for daily interpolation.

### Example 1. Simulate station temperatures

Start with 100 stations in and around Henan, China. The station table
stores longitude (`lon`) and latitude (`lat`) in degrees. Here `value`
is the observed temperature in °C.

```r
library(adw)

set.seed(1)
tavg <- data.frame(lon = runif(100, 110, 117),
                   lat = runif(100, 31, 37),
                   value = runif(100, 20, 35))
head(tavg)
```

### Example 2. Interpolate over a rectangle with `adw()`

Supply the bounds in the order `c(xmin, xmax, ymin, ymax)`. The grid spacing
is in degrees and the correlation decay distance (CDD) is in kilometers.
For each grid center, `adw()` uses the nearest 3 to 10 stations within the
search radius. If fewer than three qualify, the estimate is missing.

```r
bounds <- c(110, 117, 31, 37)
surface <- adw(tavg, extent = bounds, gridsize = 0.1, cdd = 400)
head(surface, 3)
```

```text
     lon   lat    value
1 110.05 31.05 24.45652
2 110.15 31.05 24.44044
3 110.25 31.05 24.53299
```

| Station observations | Interpolated temperatures |
|:---:|:---:|
| ![Simulated station temperatures around Henan](man/figures/README-station-observations.png) | ![ADW estimates on a rectangular grid](man/figures/README-adw-bounds.png) |

### Example 3. Limit the grid to an `sf` polygon

Pass a WGS 84 polygon (EPSG:4326) to keep only grid centers inside Henan.
Stations outside the province can still contribute to nearby estimates.
The [`cnmap` package](https://CRAN.R-project.org/package=cnmap) retrieves
the Henan boundary using the provincial code `410000`. This step and
Example 4 require an internet connection.

```r
library(sf)
library(cnmap)

hmap_sf <- getMap(code = "410000", returnClass = "sf") |> st_make_valid()
sf_fit <- adw(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
head(sf_fit)
```

![ADW estimates inside Henan](man/figures/README-adw-sf.png)

### Example 4. Use a `terra::SpatVector` polygon

Request the same boundary directly from `cnmap` as a `SpatVector`. Compare
estimates at the grid centers shared by both polygon representations.

```r
library(terra)

hmap_sv <- getMap(code = "410000", returnClass = "sv")
sv_fit <- adw(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
shared <- merge(sf_fit, sv_fit, by = c("lon", "lat"))
all.equal(shared$value.x, shared$value.y)
```

### Example 5. Average station observations with `points2grid()`

Use `points2grid()` when each cell should summarize only the observations
inside it. The function accepts the same three extent types as `adw()`.
White cells in this half-degree grid contain no observations.

```r
cells <- points2grid(tavg, extent = bounds, gridsize = 0.5)
head(cells)
```

![Mean temperature in each occupied half-degree cell](man/figures/README-grid-cell-means.png)

### Example 6. Calculate an area-weighted mean with `awa()`

Keep cells with observations and weight them by the cosine of their
center latitude. This example averages the 78 occupied cells.

```r
observed <- cells[is.finite(cells$value), ]
awa(observed$value, observed$lat)
# [1] 26.40377
```

### Example 7. Interpolate with pre-matched stations

When the grid and station locations stay fixed, store each grid point's
candidate stations in a list column named `stn`. Sort each table by
increasing distance in kilometers. Supply a separate table of observations
for one day, matched by station `ID`.

Here a single grid point has seven candidates. Its January CDD is 100 km
and its February CDD is 65 km. Station F has no observation on the January
day, leaving six available stations.

```r
library(adw)

grid <- data.frame(lon = 0, lat = 0, cdd_month1 = 100, cdd_month2 = 65)
grid$stn <- list(data.frame(
  ID = LETTERS[1:7],
  lon = c(0.1, 0.2, 0.3, 0.4, 0.6, 0, -0.8),
  lat = c(0.1, 0.2, 0.3, 0.4, 0, -0.7, 0),
  distance = c(15.7, 31.5, 47.2, 62.9, 66.7, 77.8, 89.0)
))
dd <- data.frame(ID = LETTERS[1:7], value = c(2, 3, 4, 5, 1, NA, -1))
```

Use `adw_paper_r()` for the R implementation and `adw_paper_rcpp()` for
the C++ implementation. Both use the nearest eligible stations overall.
The output includes the estimate (`value`) and the number of contributing
stations (`nstn`).

```r
original_r <- adw_paper_r(grid, dd, month = 1)
original_cpp <- adw_paper_rcpp(grid, dd, month = 1)
stopifnot(isTRUE(all.equal(original_r, original_cpp, tolerance = 1e-12)))
original_r
```

```text
  lon lat    value nstn
1   0   0 2.426858    6
```

### Example 8. Select stations by quadrant

We used **`adw_paper_r_revised()` and `adw_paper_rcpp_revised()`** to
interpolate daily temperature anomalies for the dataset described in our
unpublished manuscript, [*A global gridded dataset of daily surface air
temperature over land since 1900*](#citation).

**Prof. Xiaolan L. Wang proposed the four-quadrant station selection scheme**
implemented in both functions. Each function reports how many stations
contributed from each quadrant.

Reuse the grid and observations from Example 7. The revised functions scan
the complete candidate table by default. They select up to three nearest
available stations per quadrant within the monthly CDD, for a total of
3 to 12 stations.

```r
revised_r <- adw_paper_r_revised(grid, dd, month = 1)
revised_cpp <- adw_paper_rcpp_revised(grid, dd, month = 1)
stopifnot(isTRUE(all.equal(revised_r, revised_cpp, tolerance = 1e-12)))
revised_r
```

```text
  lon lat    value nstn nstn_NE nstn_SE nstn_SW nstn_NW
1   0   0 2.247795    5       3       1       0       1
```

Stations A through D are northeast of the grid point. Only A, B and C
contribute because D is the farthest of the four. E lies due east and G
due west. The four counts sum to five, one fewer than in Example 7.

The [initial bearing](https://www.movable-type.co.uk/scripts/latlong.html)
runs clockwise from true north at the grid point to the station. The
northeast, southeast, southwest and northwest quadrants cover [0°, 90°),
[90°, 180°), [180°, 270°) and [270°, 360°), respectively.

#### Reuse the grid in February

With the February CDD of 65 km, only A through D are in range. A is missing
on this day, so D takes its place. Three stations in one quadrant suffice.
With fewer than three available stations, the value and all counts are `NA`.

```r
feb_dd <- data.frame(ID = LETTERS[1:7], value = c(NA, 3, 4, 5, 1, 2, -1))
feb_cpp <- adw_paper_rcpp_revised(grid, feb_dd, month = 2)
feb_cpp
stopifnot(feb_cpp$nstn == 3L, feb_cpp$nstn_NE == 3L)
```

<a id="check-once"></a>

#### Check fixed station tables once across days and years

All four functions check the candidate tables by default. When using the
same grid for many days, check it on the first call. Version 0.5.1 lets
subsequent calls skip repeated checks of table structure, distance order
and candidate ID uniqueness. The R functions match IDs in one pass across
grid points. The C++ functions read the original tables directly and build
one lookup table for the day's observations.

```r
days <- list(dd, feb_dd)
months <- c(1L, 2L)
daily <- vector("list", length(days))
check_grid <- TRUE
for (i in seq_along(days)) {
  daily[[i]] <- adw_paper_rcpp_revised(grid, days[[i]], month = months[i],
                                      check = check_grid)
  check_grid <- FALSE
}
stopifnot(identical(daily[[1]], revised_cpp), identical(daily[[2]], feb_cpp))
```

For nested year and day loops, initialize `check_grid` before the year
loop in each worker. Each call with `check = TRUE` performs a full check.
The functions do not store the grid or a validation flag between calls.

Keep the default `check = TRUE` if you change the candidate tables or
increase the scan limit beyond the rows already checked. For example,
checking the first 500 rows with the original method does not validate
the full tables scanned by the revised method.

#### Compare the methods on a global land grid

The [tutorial](vignettes/Introduction.Rmd)
applies the same two methods to 580 simulated observations. This example
requires `rnaturalearth` and `rnaturalearthdata`. First keep every station
within each grid point's largest monthly CDD. For a joint Tmax and Tmin
analysis, take the maximum over all 24 monthly CDDs across both variables.

```r
sim <- adw_paper_data_simulate(n_stations = 648, n_candidates = 648, seed = 90421)
observations <- sim$dd[c("ID", "value")]
month <- as.integer(format(sim$dd$time[1], "%m", tz = "UTC"))
land <- sim$grd_stn
max_cdd <- do.call(pmax, land[paste0("cdd_month", 1:12)])
land$stn <- Map(function(s, radius) s[s$distance < radius, ], land$stn, max_cdd)
```

Set `candidate_limit` to the largest table size for the original method
so all four functions consider the same candidate stations. Compare R and
C++ within each method, then check that the two methods cover the same
grid points.

```r
full <- max(1L, vapply(land$stn, nrow, integer(1)))
original <- adw_paper_r(land, observations, month, candidate_limit = full)
original_cpp <- adw_paper_rcpp(land, observations, month, candidate_limit = full)
revised <- adw_paper_r_revised(land, observations, month)
revised_cpp <- adw_paper_rcpp_revised(land, observations, month)

stopifnot(isTRUE(all.equal(original, original_cpp, tolerance = 1e-12)),
          isTRUE(all.equal(revised, revised_cpp, tolerance = 1e-12)),
          identical(is.na(original$value), is.na(revised$value)))

directions <- c("nstn_NE", "nstn_SE", "nstn_SW", "nstn_NW")
table(rowSums(revised[directions] > 0), useNA = "ifany")
```

| Example 7 · Original ADW | Example 8 · Four-quadrant ADW |
|:---:|:---:|
| ![Original ADW anomaly map](man/figures/README-original-map.png) | ![Four-quadrant ADW anomaly map](man/figures/README-revised-map.png) |

![Number of quadrants contributing to each simulated land grid point](man/figures/README-paper-directions.png)

## Citation

If you use `adw` in your research, please cite the version of the package you
used. This R command prints the citation for the installed version.

```r
citation("adw")
```

We used `adw_paper_r_revised()` and `adw_paper_rcpp_revised()` for the
interpolation described in the following manuscript.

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
