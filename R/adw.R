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
  r <- exp(-stnDistances/corDecayDistance)
  f <- r^m
  theta <- bearingR(grdLon, grdLat, stnLon, stnLat)
  npts <- length(stnDistances)
  alpha <- rep(NA, npts)
  for (k in seq_len(npts)) {
    diffTheta <- theta[-k] - theta[k]
    alpha[k] <- sum(f[-k] * (1 - cos(diffTheta))) / sum(f[-k])
  }
  w <- f * (1 + alpha)
  return(w)
}

# Use the same distance rescaling and angular correction as adw_paper_r().
adw_weighted_value <- function(values, distances, cdd, m, lon, lat,
                               station_lon, station_lat) {
  if (length(values) == 1L) {
    return(values)
  }
  weights <- weightCal(distances - distances[1L], cdd, m, lon, lat,
                       station_lon, station_lat)
  weights[is.nan(weights)] <- 1
  sum(values * (weights / sum(weights)))
}

# Construct the same grid for interpolation and cell averaging.
adw_lattice <- function(bounds, gridsize) {
  if (!is.numeric(bounds) || !is.null(dim(bounds)) || length(bounds) != 4L ||
      any(!is.finite(bounds)) || bounds[1] >= bounds[2] || bounds[3] >= bounds[4]) {
    stop("Supply finite bounds with xmin < xmax and ymin < ymax.", call. = FALSE)
  }
  if (!is.numeric(gridsize) || length(gridsize) != 1L ||
      !is.finite(gridsize) || gridsize <= 0) {
    stop("Supply a positive, finite gridsize in degrees.", call. = FALSE)
  }
  first <- bounds[c(1, 3)] + gridsize / 2
  if (any(first > bounds[c(2, 4)])) {
    stop("No grid centers fit in the extent. Reduce gridsize.", call. = FALSE)
  }
  expand.grid(lon = seq(first[1], bounds[2], by = gridsize),
              lat = seq(first[2], bounds[4], by = gridsize))
}

adw_sf_grid <- function(extent, gridsize) {
  bounds <- sf::st_bbox(extent)[c("xmin", "xmax", "ymin", "ymax")]
  grid <- adw_lattice(bounds, gridsize) |>
    sf::st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  as.data.frame(grid[extent, ])[, c("lon", "lat")]
}

adw_sv_grid <- function(extent, gridsize) {
  grid <- adw_lattice(as.vector(terra::ext(extent)), gridsize) |>
    terra::vect(crs = "+proj=longlat +datum=WGS84", keepgeom = TRUE)
  as.data.frame(terra::mask(grid, extent))
}

adw_finite_stations <- function(data, label) {
  adw_paper_columns(data, c("lon", "lat", "value"), label, NULL)
  data[is.finite(data$lon) & is.finite(data$lat) & is.finite(data$value), ]
}

# Apply the same availability and distance rules to all three extent types.
adw_grid_values <- function(dg, ds, cdd, m, nmin, nmax) {
  if (!is.numeric(nmin) || !is.numeric(nmax) || length(nmin) != 1L ||
      length(nmax) != 1L || !is.finite(nmin) || !is.finite(nmax) ||
      nmin < 1 || nmin > nmax || nmin != floor(nmin) || nmax != floor(nmax)) {
    stop("Require positive integers with nmin <= nmax.", call. = FALSE)
  }
  if (!is.numeric(cdd) || length(cdd) != 1L || !is.finite(cdd) || cdd <= 0 ||
      !is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 0) {
    stop("Require finite cdd > 0 and m >= 0.", call. = FALSE)
  }
  ds <- adw_finite_stations(ds, "ds")
  value <- rep(NA_real_, nrow(dg))
  for (j in seq_len(nrow(dg))) {
    distance <- distance_gcd(dg$lon[j], dg$lat[j], ds$lon, ds$lat)
    within <- which(distance < cdd)
    if (length(within) < nmin) next
    nearest <- within[order(distance[within])]
    used <- nearest[seq_len(min(nmax, length(nearest)))]
    value[j] <- adw_weighted_value(ds$value[used], distance[used], cdd, m,
                                   dg$lon[j], dg$lat[j], ds$lon[used], ds$lat[used])
  }
  dg$value <- value
  dg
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

adw_cell_means <- function(dg, dd, gridsize) {
  dd <- adw_finite_stations(dd, "dd")
  dg$value <- rep(NaN, nrow(dg))
  if (!nrow(dg) || !nrow(dd)) return(dg)

  # Polygon masks can leave gaps in the lattice. Match by both cell indices.
  cell_id <- function(points) {
    paste(adw_cell_index(points$lon, dg$lon[1], gridsize),
          adw_cell_index(points$lat, dg$lat[1], gridsize))
  }
  rows <- match(cell_id(dd), cell_id(dg))
  groups <- split(dd$value, rows)
  dg$value[as.integer(names(groups))] <- vapply(groups, mean, numeric(1))
  dg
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
  dg <- adw_lattice(extent, gridsize)
  adw_grid_values(dg, ds, cdd, m, nmin, nmax)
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
  dg <- adw_sf_grid(extent, gridsize)
  adw_grid_values(dg, ds, cdd, m, nmin, nmax)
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
  dg <- adw_sv_grid(extent, gridsize)
  adw_grid_values(dg, ds, cdd, m, nmin, nmax)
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
  if (is.numeric(extent) && length(extent) == 4L && is.null(dim(extent))) {
    grd <- adw_vector(ds, extent, gridsize, cdd, m, nmin, nmax)
  } else if (methods::is(extent, "sf")) {
    grd <- adw_sf(ds, extent, gridsize, cdd, m, nmin, nmax)
  } else if (methods::is(extent, "SpatVector")) {
    grd <- adw_sv(ds, extent, gridsize, cdd, m, nmin, nmax)
  } else {
    stop("Supply four numeric bounds, an sf polygon or a SpatVector.", call. = FALSE)
  }
  return(grd)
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
  dg <- adw_lattice(extent, gridsize)
  adw_cell_means(dg, dd, gridsize)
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
  dg <- adw_sf_grid(extent, gridsize)
  adw_cell_means(dg, dd, gridsize)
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
  dg <- adw_sv_grid(extent, gridsize)
  adw_cell_means(dg, dd, gridsize)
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
  if (is.numeric(extent) && length(extent) == 4L && is.null(dim(extent))) {
    grd <- points2grid_vector(dd, extent, gridsize)
  } else if (methods::is(extent, "sf")) {
    grd <- points2grid_sf(dd, extent, gridsize)
  } else if (methods::is(extent, "SpatVector")) {
    grd <- points2grid_sv(dd, extent, gridsize)
  } else {
    stop("Supply four numeric bounds, an sf polygon or a SpatVector.", call. = FALSE)
  }
  return(grd)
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

# Legacy grid interpolation routine.
adw_paper <- function(grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 10,
                      candidateLimit = 500) {
  dg <- grd_stn[, c("lon", "lat")]
  dg[, "value"] <- NA
  dg[, "nstn"] <- NA
  ngrd <- nrow(dg)
  for (j in 1:ngrd) {
    cdd <- grd_stn[j, paste0("cdd_month", month)] |> as.numeric()
    ds <- grd_stn$stn[[j]]
    # Use the leading entries in the distance-sorted candidate list.
    ds <- utils::head(ds, candidateLimit)
    ds <- ds[ds$distance < cdd, ]
    dx <- merge(ds, dd, by = "ID", sort = FALSE)
    npts <- nrow(dx)
    if (npts > nmax) {
      dx <- dx[1:nmax, ]
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
      dg[j, "nstn"]  <- nmax
    } else if (npts >= nmin & npts <= nmax) {
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
      dg[j, "nstn"]  <- npts
    } else {
      next
    }
  }
  return(dg)
}
