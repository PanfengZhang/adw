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
