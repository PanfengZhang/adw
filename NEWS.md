# adw 0.6.0

## Breaking changes

The package now has three main interpolation functions. `adw()` keeps
its original interface and behavior. For pre-matched grids, use
`adw_caesar2006()` or `adw_quadrant()` for C++ computation. The matching
`_r` functions implement the algorithms in pure R for review and testing.

The old names have been removed without aliases. Update existing calls
using the table below. Argument order, defaults and output columns are
preserved for the corresponding methods.

| Previous function | Replacement |
|---|---|
| `adw_paper_rcpp()` | `adw_caesar2006()` |
| `adw_paper_r()` | `adw_caesar2006_r()` |
| `adw_paper_rcpp_revised()` | `adw_quadrant(..., quadrant_rule = "unrestricted")` |
| `adw_paper_r_revised()` | `adw_quadrant_r(..., quadrant_rule = "unrestricted")` |
| `adw_paper_data_simulate()` | `adw_simulate()` |

If you used the development names `adw_paper_rcpp_quadrant()` and
`adw_paper_r_quadrant()`, switch to `adw_quadrant()` and `adw_quadrant_r()`,
respectively. Keep your existing `quadrant_rule` setting.

## Four-quadrant interpolation

* The default `"unrestricted"` retains the earlier four-quadrant selection.
  Use `"at_least_two"` to require two or more occupied quadrants, or
  `"opposite_pair"` to require stations in both NE and SW or both SE and NW.
* Both implementations check the final station counts after applying `nmax`
  and before calculating weights. Rejected grid points keep their coordinates
  and receive `NA` for the estimate and all five counts.
* The README and tutorial compare the rules on the same inputs and show
  how to check the C++ estimates against the pure R implementation.

## Reviewing the R code

* The R implementations now show station selection, weight normalization
  and the estimate together in the loop for each grid point. Matching
  observations separately at each grid point makes the steps easier to
  inspect but can increase run time. The C++ algorithms are unchanged.

# adw 0.5.1

Version 0.5.1 was first released on GitHub.

* Added `check` as the last argument of `adw_paper_r()`, `adw_paper_rcpp()`,
  `adw_paper_r_revised()` and `adw_paper_rcpp_revised()`. The default
  `check = TRUE` validates the candidate tables on every call. After a
  successful check, use `FALSE` for unchanged tables within the checked row
  range. Recheck after changing a table or extending the scan to new rows.
* Both settings validate grid columns, parameters and daily observations,
  including duplicate station IDs in `dd`. Daily availability, the monthly
  CDD, station selection and ADW weights are evaluated on every call.
* The C++ functions read the original station tables directly and build
  one lookup table for the day's observations. The R functions match IDs
  across grid points in one pass and use the original candidate rows.
  Four-quadrant selection in R preserves distance order without re-sorting.
* Existing `grd_stn` and `dd` inputs, scan limits, selection rules and
  output columns are unchanged. Added tests for both check settings,
  including missing observations, tied distances and mixed ID types.

## Faster daily interpolation on fixed grids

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

### Test design and numerical checks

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

# adw 0.5.0

* Added `adw_paper_r()` and `adw_paper_rcpp()` for angular distance weighting
  on grids with pre-matched stations and month-specific search radii. Both
  functions return interpolated values and station counts.
* Added `adw_paper_r_revised()` and `adw_paper_rcpp_revised()`. Both use
  the four-quadrant station selection scheme proposed by Prof. Xiaolan L. Wang.
  By default they scan the full candidate list and report counts by quadrant.
* Added `adw_paper_data_simulate()` to generate land stations, observations, and
  pre-matched interpolation grids with monthly CDD values.
* Updated the tutorial to compare and map both station selection methods
  using the same simulated observations and a fixed random seed.
* Added duplicate station ID checks to the pre-matched interpolation functions.
* Corrected a rounding error in great-circle distances near antipodal points.
* Fixed single-station interpolation with `nmin = 1` and excluded non-finite
  station records in `adw()`. The three extent types now share these rules.
* Added checks for mismatched values and latitudes in `awa()`.
* Fixed missing and double-counted stations on decimal grid lines in
  `points2grid()`. Both `adw()` and `points2grid()` now check station
  columns, grid spacing and bounds.
* Moved `cnmap` to Suggests. The Henan examples use it to retrieve the
  provincial boundary.

# adw 0.4.2

Corrected minor documentation errors.


# adw 0.4.1

* Added `tibble` to the suggested packages for the plotting examples after
  `ggplot2` stopped importing it.
* Updated the maintainer's email address.

# adw 0.4.0

* Added `points2grid()`, `points2grid_vector()`, `points2grid_sf()`, and
  `points2grid_sv()` for gridding station observations.
* Added `awa()` for area-weighted averaging.
* Renamed `adw_terra()` to `adw_sv()`.
* Updated several examples.



# adw 0.3.1

* Updated and shortened the help pages for `adw_vector()`, `adw_sf()`, and
  `adw_terra()`.

# adw 0.3.0

* Rewrote `adw()` to speed up interpolation and accept numeric, `sf`, and
  `SpatVector` extents.
* Removed `maskON`. Starting with version 0.3.1, `cdd` is measured in
  kilometers.

# adw 0.2.1

* Corrected the bug-report URL.
* Added a README.

# adw 0.2.0

* Switched from `sf` to `terra` for spatial operations to speed up interpolation.
* Added `extent`, `nmin`, `nmax`, and `maskON`.
* Renamed `gridSize` to `gridsize`.
* Removed the separate `xmin`, `xmax`, `ymin`, and `ymax` arguments.
* Replaced `adw_land()` with masking through the `maskON` argument to `adw()`.
