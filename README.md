# adw: Angular Distance Weighting Interpolation

## 1. Overview

`adw` interpolates irregularly spaced station observations onto a regular
longitude–latitude grid. Angular distance weighting (ADW) accounts for
each station's distance from the grid point and its angular separation
from the other selected stations.

Use `adw()` for a single map. For a time series on a fixed grid, calculate
station distances once and reuse them with `adw_caesar2006()` or
`adw_quadrant()`. The package also averages observations within grid cells
and calculates area-weighted regional means. All station locations and
observations in the examples are simulated.

## 2. Installation

**GitHub (recommended).** Install the latest development version from
[GitHub](https://github.com/PanfengZhang/adw) with `pak`. Building from
source requires a C++ toolchain, such as Rtools on Windows.

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("PanfengZhang/adw")
packageVersion("adw")
```

**Sections 5.7–5.9 require adw 0.6.0 or later.**

**CRAN (basic examples only).** The [CRAN release](https://CRAN.R-project.org/package=adw)
0.5.0 is older than the development version. It supports Sections 5.1–5.6
but lacks `adw_caesar2006()`, `adw_caesar2006_r()`, `adw_quadrant()`,
`adw_quadrant_r()` and `adw_simulate()`. The `quadrant_rule` argument is
also unavailable. Use this alternative only if you need the CRAN release.

```r
install.packages("adw")
```

**Optional packages for the examples**

The Henan boundary comes from `cnmap` and requires internet access.
The global simulation uses `rnaturalearth` and `rnaturalearthdata`.
The illustrated tutorial also uses `ggplot2` and `tibble`.

```r
install.packages(c("cnmap", "rnaturalearth", "rnaturalearthdata", "ggplot2", "tibble"))
```

## 3. Main Functions

Each interpolation call processes one time step. The C++ functions use
pre-matched stations for repeated calculations. Their `_r` counterparts
use the same arguments and output columns so you can follow the selection
and weighting steps in R and compare the results.

| Function | Purpose | Example |
|---|---|---|
| [`adw()`](R/adw.R#L262) | Apply ADW based on Caesar et al. (2006) for quick interpolation at a single time step. One search radius (`cdd`) applies to the entire grid. By default, each grid point uses the 3–10 nearest available stations within that radius. | 5.2–5.4 |
| [`adw_caesar2006()`](R/adw_caesar2006.R#L75) | Apply ADW following Caesar et al. (2006) in [C++](src/adw_caesar2006.cpp#L11) with a search radius that can vary by grid point and month. Reuse each grid point's pre-matched station list and distances to speed up interpolation across time steps. | 5.7 |
| [`adw_quadrant()`](R/adw_quadrant.R#L78) | Apply ADW in [C++](src/adw_quadrant.cpp#L14) using pre-matched station lists and distances to speed up repeated interpolation. Select the nearest available stations in four quadrants centered on each grid point, up to three per quadrant and 12 in total. | 5.8–5.9 |
| [`adw_caesar2006_r()`](R/adw_caesar2006.R#L83) | Run the same algorithm as `adw_caesar2006()` in pure R. Follow the station selection and weighting steps to verify the C++ results. | 5.7 |
| [`adw_quadrant_r()`](R/adw_quadrant.R#L90) | Run the same algorithm as `adw_quadrant()` in pure R. Inspect the quadrant assignments, selection rules and weights to verify the C++ results. | 5.8–5.9 |
| [`adw_vector()`](R/adw.R#L140), [`adw_sf()`](R/adw.R#L176), [`adw_sv()`](R/adw.R#L212) | Call basic ADW with numeric bounds, an `sf` polygon or a `terra::SpatVector` polygon, respectively. | 5.2–5.4 |
| [`points2grid()`](R/adw.R#L419) | Average the observations inside each grid cell. | 5.5 |
| [`points2grid_vector()`](R/adw.R#L314), [`points2grid_sf()`](R/adw.R#L344), [`points2grid_sv()`](R/adw.R#L375) | Calculate cell means for the three extent types. | 5.5 |
| [`awa()`](R/adw.R#L456) | Calculate the area-weighted mean of grid values. | 5.6 |
| [`adw_simulate()`](R/adw_simulate.R#L39) | Generate a land grid, candidate station tables and observations for one time step. | 5.7 |

## 4. Parameters

Coordinates and grid spacing are in degrees. Station distances and the
correlation decay distance (CDD) are in kilometers. A station contributes
only if its observation and coordinates are finite and its distance is
**strictly less than** the CDD.

| Input | Meaning |
|---|---|
| `ds` in `adw()`, `dd` in `points2grid()` | Station data frame with numeric `lon`, `lat` and `value`. |
| `extent` | `c(xmin, xmax, ymin, ymax)` or a WGS 84 polygon (EPSG:4326). |
| `gridsize` | Grid spacing. Defaults to 5° for basic ADW, 0.5° for `points2grid()` and 5° for `points2grid_*()`. |
| `cdd` | Single search radius for basic ADW, default 1,000 km. |
| `grd_stn` | Grid with `lon`, `lat`, a CDD column for each month used and a list column `stn`. Each station table contains `ID`, `lon`, `lat` and `distance` in ascending distance order. Ties retain their input order. |
| `dd` for pre-matched grids | One time step with `ID` and numeric `value`. IDs are matched as text. Non-missing IDs must be unique within the day's observations and within each scanned candidate table. |
| `month` | Selects `cdd_month1` through `cdd_month12`. The default is 1 (January). |
| `dat`, `lat` in `awa()` | Finite grid values and corresponding cell-center latitudes, in the same order. |

| Control | Meaning and default |
|---|---|
| `m` | Distance decay exponent, default 4. Larger values reduce the influence of distant stations. |
| `nmin` | Minimum total number of usable stations, default 3. |
| `nmax` | Maximum total, default 10 for basic and classical ADW or 12 for four-quadrant ADW. |
| `candidate_limit` | Number of leading rows scanned before filtering by distance or availability. Defaults to 500 for adw_caesar2006() and `NULL` (all rows) for four-quadrant functions. |
| `check` | Defaults to `TRUE`. Set to `FALSE` only for already checked rows of unchanged candidate tables. The daily observations are always checked. |
| `quadrant_rule` | Controls which quadrants the selected stations must represent. Defaults to `"unrestricted"` (A). |

For all three rules, the algorithm selects up to three stations per
quadrant, starting with the nearest available station. It applies the
overall limit (`nmax`) before checking which quadrants are represented.

- **A · `"unrestricted"` (default)** imposes no additional requirement on
  station distribution. If three stations are selected, all three may lie
  in the same quadrant.
- **B · `"at_least_two"`** requires selected stations in at least two
  distinct quadrants, whether adjacent or opposite.
- **C · `"opposite_pair"`** requires at least one selected station in
  each of two opposite quadrants (NE and SW, or SE and NW).

**Once the minimum station count (`nmin`, default 3) and the quadrant
distribution requirement are met, all selected stations contribute to
the interpolation.**

For example, suppose the final selection includes 3 stations in NE,
2 in SE, 1 in SW and 2 in NW. Rule C is satisfied because both NE
and SW are represented. **All eight stations contribute to the
interpolation**, including the two in SE and the two in NW.

In `adw_simulate()`, `n_stations` sets the number of locations,
`n_observations` the number reporting at the UTC `time`, and
`n_candidates` the number stored per grid point. The simulator samples
monthly radii from `cdd_values`. Set `seed` to reproduce the data.

## 5. Examples

Sections 5.1–5.6 use the same simulated temperatures around Henan, China.
For an offline example, run 5.1 and 5.2, the rectangular part of 5.5 and
then 5.6. Sections 5.7–5.9 form a separate example with seven stations.
Run them in order to see how each selection rule affects one estimate.

### 5.1 Simulate station observations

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

### 5.2 ADW interpolation using a numeric extent

Supply the bounds in the order `c(xmin, xmax, ymin, ymax)`. The grid spacing
is in degrees and the correlation decay distance (CDD) is in kilometers.
For each grid center, `adw()` uses the nearest 3 to 10 stations within the
search radius. If fewer than three qualify, the estimate is missing.

```r
bounds <- c(110, 117, 31, 37)
surface <- adw(tavg, extent = bounds, gridsize = 0.1, cdd = 400)
rect <- adw_vector(tavg, extent = bounds, gridsize = 0.1, cdd = 400)
stopifnot(identical(surface, rect))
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

### 5.3 ADW interpolation using an sf polygon

Pass a WGS 84 polygon (EPSG:4326) to keep only grid centers inside Henan.
Stations outside the province can still contribute to nearby estimates.
The [`cnmap` package](https://CRAN.R-project.org/package=cnmap) retrieves
the Henan boundary using the provincial code `410000`. This step and
Section 5.4 require an internet connection.

```r
library(sf)
library(cnmap)

hmap_sf <- getMap(code = "410000", returnClass = "sf") |> st_make_valid()
sf_fit <- adw(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
polygon_sf <- adw_sf(tavg, extent = hmap_sf, gridsize = 0.1, cdd = 400)
stopifnot(identical(sf_fit, polygon_sf))
head(sf_fit)
```

![ADW estimates inside Henan](man/figures/README-adw-sf.png)

### 5.4 ADW interpolation using a SpatVector polygon

Request the same boundary directly from `cnmap` as a `SpatVector`. Compare
estimates at the grid centers shared by both polygon representations.

```r
library(terra)

hmap_sv <- getMap(code = "410000", returnClass = "sv")
sv_fit <- adw(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
polygon_sv <- adw_sv(tavg, extent = hmap_sv, gridsize = 0.1, cdd = 400)
stopifnot(identical(sv_fit, polygon_sv))
shared <- merge(sf_fit, sv_fit, by = c("lon", "lat"))
stopifnot(nrow(shared) > 0, isTRUE(all.equal(shared$value.x, shared$value.y)))
```

### 5.5 Grid-cell averaging

Use `points2grid()` when each cell should summarize only the observations
inside it. The function accepts the same three extent types as `adw()`.
White cells in this half-degree grid contain no observations.

```r
cells <- points2grid(tavg, extent = bounds, gridsize = 0.5)
rect_cells <- points2grid_vector(tavg, extent = bounds, gridsize = 0.5)
stopifnot(identical(cells, rect_cells))
head(cells)
```

For a polygon, use the objects from Sections 5.3 and 5.4. Each direct call
below gives the same result as passing that polygon to `points2grid()`.

```r
sf_cells <- points2grid_sf(tavg, extent = hmap_sf, gridsize = 0.5)
sv_cells <- points2grid_sv(tavg, extent = hmap_sv, gridsize = 0.5)
stopifnot(identical(sf_cells, points2grid(tavg, hmap_sf, gridsize = 0.5)),
          identical(sv_cells, points2grid(tavg, hmap_sv, gridsize = 0.5)))
```

![Mean temperature in each occupied half-degree cell](man/figures/README-grid-cell-means.png)

### 5.6 Area-weighted averaging

Keep cells with observations and weight them by the cosine of their
center latitude. This example averages the 78 occupied cells.

```r
observed <- cells[is.finite(cells$value), ]
awa(dat = observed$value, lat = observed$lat)
# [1] 26.40377
```

### 5.7 ADW with pre-matched stations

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

Use `adw_caesar2006()` to select the nearest eligible stations and
return the estimate (`value`) and station count (`nstn`). To verify
the calculation, compare it with `adw_caesar2006_r()` on the same inputs.

```r
caesar <- adw_caesar2006(grid, dd, month = 1)
caesar_r <- adw_caesar2006_r(grid, dd, month = 1)
stopifnot(isTRUE(all.equal(caesar, caesar_r, tolerance = 1e-12)))
caesar
```

```text
  lon lat    value nstn
1   0   0 2.426858    6
```

For a larger example, `adw_simulate()` generates the same input structure.
The [tutorial](vignettes/Introduction.Rmd) uses 648 simulated stations
to compare the methods on a global land grid.

```r
sim <- adw_simulate(n_stations = 648, n_observations = 580,
                    n_candidates = 648, seed = 90421)
head(sim$dd)
```

### 5.8 Four-quadrant station selection

Reuse the grid and observations from Section 5.7. `adw_quadrant()` scans the full candidate table
by default and selects up to three nearest available stations per quadrant.
The default rule allows a single occupied quadrant. The reference
implementation in `adw_quadrant_r()` should give the same counts and
the same estimate within numerical precision.

```r
jan <- adw_quadrant(grid, dd, month = 1)
jan_r <- adw_quadrant_r(grid, dd, month = 1)
stopifnot(identical(jan[-3], jan_r[-3]),
          isTRUE(all.equal(jan$value, jan_r$value, tolerance = 1e-12)))
jan
```

```text
  lon lat    value nstn nstn_NE nstn_SE nstn_SW nstn_NW
1   0   0 2.247795    5       3       1       0       1
```

Stations A through D are northeast of the grid point. Only A, B and C
contribute because D is the farthest of the four. E lies due east and G
due west. The four counts sum to five, one fewer than in Section 5.7.

**Reuse the grid in February.**

With the February CDD of 65 km, only A through D are in range. A is missing
on this day, so D takes its place. Three stations in one quadrant suffice.
With fewer than three available stations, the value and all counts are `NA`.

```r
feb_dd <- data.frame(ID = LETTERS[1:7], value = c(NA, 3, 4, 5, 1, 2, -1))
feb <- adw_quadrant(grid, feb_dd, month = 2)
feb
stopifnot(feb$nstn == 3L, feb$nstn_NE == 3L)
```

### 5.9 Comparison of quadrant rules

All three rules keep up to three stations per quadrant. The direction
test uses the stations remaining after `nmax`. It never adds a more
distant station or changes an accepted estimate.

| Scheme | `quadrant_rule` | Required directions |
|---|---|---|
| A | `"unrestricted"` (default) | Any distribution, including one quadrant. |
| B | `"at_least_two"` | At least two quadrants, adjacent or opposite. |
| C | `"opposite_pair"` | Both NE and SW, or both SE and NW. |

Remove G from January's observations. The remaining three NE stations
and one SE station occupy two adjacent quadrants. They pass A and B.

```r
adjacent <- dd
adjacent$value[adjacent$ID == "G"] <- NA
a <- adw_quadrant(grid, adjacent, quadrant_rule = "unrestricted")
b <- adw_quadrant(grid, adjacent, quadrant_rule = "at_least_two")
c_fit <- adw_quadrant(grid, adjacent, quadrant_rule = "opposite_pair")
stopifnot(identical(a, adw_quadrant(grid, adjacent)),
          identical(a, b), is.na(c_fit$value))
rbind(A = a, B = b, C = c_fit)
```

```text
  lon lat    value nstn nstn_NE nstn_SE nstn_SW nstn_NW
A   0   0 2.468617    4       3       1       0       0
B   0   0 2.468617    4       3       1       0       0
C   0   0       NA   NA      NA      NA      NA      NA
```

When fewer than `nmin` stations qualify or a rule fails, the grid coordinates
stay in place and `value`, `nstn` and all four quadrant counts become `NA`. Restore station G in the NW by
using the original `dd`. SE and NW now form an opposite pair, so C also
retains the estimate of 2.247795.

```r
opposite <- adw_quadrant_r(grid, dd, quadrant_rule = "opposite_pair")
stopifnot(identical(opposite, jan_r))
```

With only NE stations in February, A is the only scheme that gives
an estimate. Use the R implementation to verify B and C.

```r
feb_b <- adw_quadrant_r(grid, feb_dd, month = 2, quadrant_rule = "at_least_two")
feb_c <- adw_quadrant_r(grid, feb_dd, month = 2, quadrant_rule = "opposite_pair")
stopifnot(is.finite(feb$value), is.na(feb_b$value), is.na(feb_c$value))
```

## 6. Documentation

The [illustrated tutorial](vignettes/Introduction.Rmd) covers the global
simulation, repeated daily interpolation and R versus C++ checks. Open
it in R if your installation includes vignettes.

```r
vignette("Introduction", package = "adw")
help("adw_quadrant", package = "adw")
```

For a code review, start with the [R selection loop](R/adw_quadrant.R#L90)
and compare it with the [C++ implementation](src/adw_quadrant.cpp#L13).
The R loop matches today's observations to the candidates (`ds`), selects
stations (`dx`), normalizes the weights (`w`) and saves the result in `dg`.
The [release notes](NEWS.md) include the migration table and timing results.

## 7. Citation and References

Cite the version of `adw` used in your analysis.

```r
citation("adw")
```

**Related manuscript**

The four-quadrant station selection in `adw_quadrant()` and
`adw_quadrant_r()` was developed in connection with the following study.

> Panfeng Zhang, Guoyu Ren, Xiaolan L. Wang, Yun Qin, Yuyu Ren, Xiubao Sun,
> Guowei Yang, Jiajun He, Xiang Zheng, Siqi Zhang, and Chenchen Ren.
> *A global gridded dataset of daily surface air temperature over land since 1900*.
> *Unpublished manuscript*.

**ADW interpolation**

Caesar, J., Alexander, L., and Vose, R. (2006). Large-scale changes in observed
daily maximum and minimum temperatures: Creation and analysis of a new gridded
data set. *Journal of Geophysical Research*, 111.
<https://doi.org/10.1029/2005JD006280>

**Grid-cell averaging**

Jones, P. D., and Hulme, M. (1996). Calculating regional climatic time series
for temperature and precipitation: Methods and illustrations. *International
Journal of Climatology*, 16(4), 361–377.
<https://doi.org/10.1002/(SICI)1097-0088(199604)16:4%3C361::AID-JOC53%3E3.0.CO;2-F>

## 8. Acknowledgements and License

We thank Prof. Xiaolan L. Wang for proposing the four-quadrant selection
scheme and the opposite-pair requirement. The National Natural Science
Foundation of China supported this work (NSFC, Grant No. 42205177).

`adw` is distributed under the [GNU General Public License, version 3](https://www.gnu.org/licenses/gpl-3.0.html)
(GPL-3).
