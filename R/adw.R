# Convert degrees to radians.
deg2rad <- function(degree) {
  return(degree * pi / 180.0)
}

# Calculate great-circle distances with the haversine formula.
# Formula reference: https://www.movable-type.co.uk/scripts/latlong.html
# Use a spherical Earth radius of 6371.01 km (Yoder, 1995).
# Yoder, C.F. 1995. "Astrometric and Geodetic Properties of Earth and the Solar System" in Global Earth Physics, A Handbook of Physical Constants, AGU Reference Shelf 1, American Geophysical Union, Table 2. doi:10.1029/RF001p0001
distance_gcd <- function(lon1, lat1, lon2, lat2) {
  radius <- 6371.01 # Earth radius in kilometers
  rlon1 <- deg2rad(lon1)
  rlat1 <- deg2rad(lat1)
  rlon2 <- deg2rad(lon2)
  rlat2 <- deg2rad(lat2)

  dLon <- abs(rlon1 - rlon2)
  dLat <- abs(rlat1 - rlat2)

  a <- sin(dLat/2.0)^2.0 + cos(rlat1) * cos(rlat2) * sin(dLon/2.0)^2.0
  # Rounding near antipodes can put the haversine outside [0, 1].
  a <- pmin(pmax(a, 0), 1)
  cc <- 2.0 * atan2(sqrt(a), sqrt(1-a))
  return(radius * cc) # in kilometers
}

# Calculate the initial bearing in radians from coordinates in degrees.
# Formula reference: https://www.movable-type.co.uk/scripts/latlong.html
bearingR <- function(lon1, lat1, lon2, lat2) {
  rlon1 <- deg2rad(lon1)
  rlat1 <- deg2rad(lat1)
  rlon2 <- deg2rad(lon2)
  rlat2 <- deg2rad(lat2)
  y <- sin(rlon2-rlon1) * cos(rlat2)
  x <- cos(rlat1)*sin(rlat2) -
    sin(rlat1) * cos(rlat2) * cos(rlon2-rlon1)
  return(atan2(y,x))
}

# Calculate distance and angular weights.
weightCal <- function(stnDistances, corDecayDistance, m,
                      grdLon, grdLat, stnLon, stnLat) {
  # Subtracting the shortest distance scales all weights by the same
  # factor, so the nearest weight stays finite even for very large m.
  r <- exp(-(stnDistances - min(stnDistances)) / corDecayDistance)
  f <- r^m
  theta <- bearingR(grdLon, grdLat, stnLon, stnLat)

  # The angular correction is zero if no other station has positive weight.
  npts <- length(stnDistances)
  alpha <- numeric(npts)
  for (k in seq_len(npts)) {
    diffTheta <- theta[-k] - theta[k]
    total <- sum(f[-k])
    if (total > 0) {
      alpha[k] <- sum(f[-k] * (1 - cos(diffTheta))) / total
    }
  }
  w <- f * (1 + alpha)
  return(w)
}

# Build the same longitude-latitude grid for adw() and points2grid().
make_grid <- function(extent, gridsize) {
  if (is.numeric(extent) && length(extent) == 4 && is.null(dim(extent))) {
    bounds <- extent
  } else if (methods::is(extent, "sf")) {
    bounds <- sf::st_bbox(extent)[c("xmin", "xmax", "ymin", "ymax")]
  } else if (methods::is(extent, "SpatVector")) {
    bounds <- as.vector(terra::ext(extent))
  } else {
    stop("Supply four numeric bounds, an sf polygon or a SpatVector.", call. = FALSE)
  }

  xmin <- bounds[1]
  xmax <- bounds[2]
  ymin <- bounds[3]
  ymax <- bounds[4]
  if (any(!is.finite(bounds)) || xmin >= xmax || ymin >= ymax) {
    stop("Supply finite bounds with xmin < xmax and ymin < ymax.", call. = FALSE)
  }
  if (!is.numeric(gridsize) || length(gridsize) != 1 || !is.finite(gridsize) || gridsize <= 0) {
    stop("Supply a positive, finite gridsize in degrees.", call. = FALSE)
  }
  if (xmin + gridsize/2 > xmax || ymin + gridsize/2 > ymax) {
    stop("No grid centers fit in the extent. Reduce gridsize.", call. = FALSE)
  }

  dg <- expand.grid(lon = seq(xmin + gridsize/2, xmax, gridsize),
                    lat = seq(ymin + gridsize/2, ymax, gridsize))
  if (methods::is(extent, "sf")) {
    dg <- sf::st_as_sf(dg, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
    dg <- as.data.frame(dg[extent, ])[, c("lon", "lat")]
  } else if (methods::is(extent, "SpatVector")) {
    dg <- terra::vect(dg, crs = "+proj=longlat +datum=WGS84", keepgeom = TRUE)
    dg <- as.data.frame(terra::mask(dg, extent))
  }
  return(dg)
}

# Index each station once, relative to a retained grid center. Snap only
# roundoff-sized differences at grid lines before taking the lower integer.
adw_cell_index <- function(x, center, gridsize) {
  position <- (x - center) / gridsize + 0.5
  nearest <- round(position)
  tolerance <- 8 * .Machine$double.eps * pmax(abs(x), abs(center), gridsize) / gridsize
  on_edge <- abs(position - nearest) <= tolerance
  position[on_edge] <- nearest[on_edge]
  floor(position)
}

#' @title Angular distance weighting over a numeric extent
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`.
#' @param gridsize Positive grid spacing in degrees.
#' @param cdd Correlation decay distance and maximum search radius in
#'   kilometers. Defaults to 1,000 km.
#' @param m Distance decay exponent. Larger values give less weight to
#'   distant stations. Defaults to 4.
#' @param nmin Minimum number of stations required within the search radius.
#'   A grid point receives a missing value if too few stations are available.
#'   Defaults to 3.
#' @param nmax Maximum number of nearest stations to use for interpolation.
#'   Defaults to 10.
#' @return A data frame with grid coordinates and interpolated values.
#' @references Caesar, J., L. Alexander, and R. Vose, 2006: Large-scale changes in observed daily maximum and minimum temperatures: Creation and analysis of a new gridded data set. Journal of Geophysical Research, 111, https://doi.org/10.1029/2005JD006280.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#' grd <- adw_vector(dd, extent = c(110, 117, 31, 37), gridsize = 0.5, cdd = 500)
#' head(grd)
#' @export
adw_vector <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3,
                       nmax = 10) {
  adw(ds, extent, gridsize, cdd, m, nmin, nmax)
}

#' @title Angular distance weighting within an `sf` polygon
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent An `sf` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Positive grid spacing in degrees.
#' @param cdd Correlation decay distance and maximum search radius in
#'   kilometers. Defaults to 1,000 km.
#' @param m Distance decay exponent. Larger values give less weight to
#'   distant stations. Defaults to 4.
#' @param nmin Minimum number of stations required within the search radius.
#'   A grid point receives a missing value if too few stations are available.
#'   Defaults to 3.
#' @param nmax Maximum number of nearest stations to use for interpolation.
#'   Defaults to 10.
#' @return A data frame with grid coordinates and interpolated values.
#' @references Caesar, J., L. Alexander, and R. Vose, 2006: Large-scale changes in observed daily maximum and minimum temperatures: Creation and analysis of a new gridded data set. Journal of Geophysical Research, 111, https://doi.org/10.1029/2005JD006280.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' grd <- adw_sf(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' @importFrom methods is
#' @importFrom sf st_bbox st_as_sf
#' @export
adw_sf <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, nmax = 10) {
  adw(ds, extent, gridsize, cdd, m, nmin, nmax)
}

#' @title Angular distance weighting within a `SpatVector` polygon
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent A `terra::SpatVector` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Positive grid spacing in degrees.
#' @param cdd Correlation decay distance and maximum search radius in
#'   kilometers. Defaults to 1,000 km.
#' @param m Distance decay exponent. Larger values give less weight to
#'   distant stations. Defaults to 4.
#' @param nmin Minimum number of stations required within the search radius.
#'   A grid point receives a missing value if too few stations are available.
#'   Defaults to 3.
#' @param nmax Maximum number of nearest stations to use for interpolation.
#'   Defaults to 10.
#' @return A data frame with grid coordinates and interpolated values.
#' @references Caesar, J., L. Alexander, and R. Vose, 2006: Large-scale changes in observed daily maximum and minimum temperatures: Creation and analysis of a new gridded data set. Journal of Geophysical Research, 111, https://doi.org/10.1029/2005JD006280.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' hmap <- terra::vect(hmap)
#' grd <- adw_sv(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' @importFrom terra ext mask
#' @importFrom methods is
#' @export
adw_sv <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, nmax = 10) {
  adw(ds, extent, gridsize, cdd, m, nmin, nmax)
}


#' @title Angular distance weighting interpolation
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`, or an `sf` or `terra::SpatVector` polygon in
#'   WGS 84 (EPSG:4326).
#' @param gridsize Positive grid spacing in degrees.
#' @param cdd Correlation decay distance and maximum search radius in
#'   kilometers. Defaults to 1,000 km.
#' @param m Distance decay exponent. Larger values give less weight to
#'   distant stations. Defaults to 4.
#' @param nmin Minimum number of stations required within the search radius.
#'   A grid point receives a missing value if too few stations are available.
#'   Defaults to 3.
#' @param nmax Maximum number of nearest stations to use for interpolation.
#'   Defaults to 10.
#' @return A data frame with grid coordinates and interpolated values.
#' @references Caesar, J., L. Alexander, and R. Vose, 2006: Large-scale changes in observed daily maximum and minimum temperatures: Creation and analysis of a new gridded data set. Journal of Geophysical Research, 111, https://doi.org/10.1029/2005JD006280.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#'
#' # Numeric bounds
#' grd <- adw(dd, extent = c(110, 117, 31, 37), gridsize = 0.5, cdd = 500)
#' head(grd)
#'
#' # An sf polygon
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' grd <- adw(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#'
#' # A SpatVector polygon
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' hmap <- terra::vect(hmap)
#' grd <- adw(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' @importFrom methods is
#' @export
adw <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, nmax = 10) {
  dg <- make_grid(extent, gridsize)
  dg$value <- rep(NA_real_, nrow(dg))
  adw_columns(ds, c("lon", "lat", "value"), "ds")
  if (!adw_integer(nmin, 1, Inf) || !adw_integer(nmax, nmin, Inf)) {
    stop("Require positive integers with nmin <= nmax.", call. = FALSE)
  }
  if (!is.numeric(cdd) || length(cdd) != 1 || !is.finite(cdd) || cdd <= 0 ||
      !is.numeric(m) || length(m) != 1 || !is.finite(m) || m < 0) {
    stop("Require finite cdd > 0 and m >= 0.", call. = FALSE)
  }

  ds <- ds[is.finite(ds$lon) & is.finite(ds$lat) & is.finite(ds$value), ]
  for (j in seq_len(nrow(dg))) {
    # Select the nearest available stations within the search radius.
    ds$distance <- distance_gcd(dg$lon[j], dg$lat[j], ds$lon, ds$lat)
    dx <- ds[ds$distance < cdd, ]
    if (nrow(dx) < nmin) next
    dx <- dx[order(dx$distance), ]
    if (nrow(dx) > nmax) dx <- dx[seq_len(nmax), ]

    # Calculate the ADW weights and save the weighted mean.
    w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
    w <- w / sum(w)
    dg$value[j] <- sum(dx$value * w)
  }
  return(dg)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#'   Include the western and southern edges of each cell and exclude the
#'   eastern and northern edges.
#' @param dd A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`.
#' @param gridsize Positive grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#'   Cells with no usable observations have a mean of `NaN`.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#' grd <- points2grid_vector(dd, extent = c(110, 117, 31, 37), gridsize = 0.5)
#' head(grd)
#' @export
points2grid_vector <- function(dd, extent, gridsize = 5) {
  points2grid(dd, extent, gridsize)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#'   Include the western and southern edges of each cell and exclude the
#'   eastern and northern edges.
#' @param dd A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent An `sf` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Positive grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#'   Cells with no usable observations have a mean of `NaN`.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' grd <- points2grid_sf(dd, extent = hmap, gridsize = 0.5)
#' head(grd)
#' @importFrom methods is
#' @importFrom sf st_bbox st_as_sf
#' @export
points2grid_sf <- function(dd, extent, gridsize = 5) {
  points2grid(dd, extent, gridsize)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#'   Include the western and southern edges of each cell and exclude the
#'   eastern and northern edges.
#' @param dd A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent A `terra::SpatVector` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Positive grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#'   Cells with no usable observations have a mean of `NaN`.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' hmap <- terra::vect(hmap)
#' grd <- points2grid_sv(dd, extent = hmap, gridsize = 0.5)
#' head(grd)
#' @importFrom terra ext mask
#' @importFrom methods is
#' @export
points2grid_sv <- function(dd, extent, gridsize = 5) {
  points2grid(dd, extent, gridsize)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#'   Include the western and southern edges of each cell and exclude the
#'   eastern and northern edges.
#' @param dd A data frame with numeric columns `lon`, `lat`, and `value`.
#'   Rows with non-finite coordinates or values are excluded.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`, or an `sf` or `terra::SpatVector` polygon in
#'   WGS 84 (EPSG:4326).
#' @param gridsize Positive grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#'   Cells with no usable observations have a mean of `NaN`.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' head(dd)
#'
#' # Numeric bounds
#' grd <- points2grid(dd, extent = c(110, 117, 31, 37), gridsize = 0.5)
#' head(grd)
#'
#' # An sf polygon
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' grd <- points2grid(dd, extent = hmap, gridsize = 0.5)
#' head(grd)
#'
#' # A SpatVector polygon
#' region <- "POLYGON ((110 31, 117 31, 116 37, 111 37, 110 31))"
#' hmap <- sf::st_as_sf(data.frame(region), wkt = "region", crs = 4326)
#' hmap <- terra::vect(hmap)
#' grd <- points2grid(dd, extent = hmap, gridsize = 0.5)
#' head(grd)
#' @importFrom methods is
#' @export
points2grid <- function(dd, extent, gridsize = 0.5) {
  dg <- make_grid(extent, gridsize)
  dg$value <- rep(NaN, nrow(dg))
  adw_columns(dd, c("lon", "lat", "value"), "dd")
  dd <- dd[is.finite(dd$lon) & is.finite(dd$lat) & is.finite(dd$value), ]
  if (!nrow(dg) || !nrow(dd)) return(dg)

  # Use the same origin for stations and grid centers, even after masking.
  # A point on a grid line belongs to the cell to its east or north.
  station_col <- adw_cell_index(dd$lon, dg$lon[1], gridsize)
  station_row <- adw_cell_index(dd$lat, dg$lat[1], gridsize)
  grid_col <- adw_cell_index(dg$lon, dg$lon[1], gridsize)
  grid_row <- adw_cell_index(dg$lat, dg$lat[1], gridsize)
  for (j in seq_len(nrow(dg))) {
    inside <- station_col == grid_col[j] & station_row == grid_row[j]
    dg$value[j] <- mean(dd$value[inside])
  }
  return(dg)
}


#' @title Area-weighted average of gridded values
#' @description Calculate an area-weighted mean on a regular longitude-latitude
#'   grid using the cosine of each cell center's latitude as its weight.
#' @param dat A numeric vector of non-missing grid values.
#' @param lat Grid cell center latitudes in degrees, one per value in `dat`.
#' @return A single numeric area-weighted mean.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' set.seed(2)
#' dd <- data.frame(lon = runif(100, min = 110, max = 117),
#'                  lat = runif(100, min = 31, max = 37),
#'                  value = runif(100, min = -10, max = 10))
#' grd <- points2grid(dd, extent = c(110, 117, 31, 37), gridsize = 0.5)
#' grd <- na.omit(grd)
#' awa(grd$value, grd$lat) # area weighted average
#' @export
awa <- function(dat, lat) {
  if (!is.numeric(dat) || !is.numeric(lat) || !length(dat) ||
      length(dat) != length(lat) || any(!is.finite(dat)) ||
      any(!is.finite(lat)) || any(abs(lat) > 90)) {
    stop("Supply equally many finite values and latitudes in [-90, 90].",
         call. = FALSE)
  }
  lat_cos <- cos(lat*pi/180)
  weight <- lat_cos / sum(lat_cos)
  awa <- sum(dat * weight)
  return(awa)
}
