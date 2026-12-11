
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
  # pi <- 3.1415926
  rlon1 <- deg2rad(lon1)
  rlat1 <- deg2rad(lat1)
  rlon2 <- deg2rad(lon2)
  rlat2 <- deg2rad(lat2)
  
  dLon = abs(rlon1 - rlon2)
  dLat = abs(rlat1 - rlat2)
  
  a = sin(dLat/2.0)^2.0 + cos(rlat1) * cos(rlat2) * sin(dLon/2.0)^2.0
  # Rounding near antipodes can put the haversine outside [0, 1].
  a <- pmin(pmax(a, 0), 1)
  cc = 2.0 * atan2(sqrt(a), sqrt(1-a))
  # cc = 2.0 * asin(sqrt(a))
  return(radius * cc)
}

# Calculate the initial bearing in radians from coordinates in degrees.
# Formula reference: https://www.movable-type.co.uk/scripts/latlong.html
bearingR <- function(lon1, lat1, lon2, lat2) {
  rlon1 = deg2rad(lon1)
  rlat1 = deg2rad(lat1)
  rlon2 = deg2rad(lon2)
  rlat2 = deg2rad(lat2)
  y = sin(rlon2-rlon1) * cos(rlat2)
  x = cos(rlat1)*sin(rlat2) - sin(rlat1) * cos(rlat2) * cos(rlon2-rlon1)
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
  for (k in 1:npts) {
    diffTheta <- theta[-k] - theta[k]
    alpha[k] <- sum(f[-k] * (1 - cos(diffTheta))) / sum(f[-k])
  }
  w <- f * (1 + alpha)
  return(w)
}

#' @title Angular distance weighting over a numeric extent
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with columns `lon`, `lat`, and `value`.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`.
#' @param gridsize Grid spacing in degrees.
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
#' # example
#' grd <- adw_vector(dd, extent = c(110, 117, 31, 37), gridsize = 0.5, cdd = 500)
#' head(grd)
#' @export
adw_vector <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, 
                       nmax = 10) {
  xmin = extent[1]
  xmax = extent[2]
  ymin = extent[3]
  ymax = extent[4]
  
  dg <- expand.grid(lon = seq(xmin+gridsize/2, xmax, gridsize), 
                    lat = seq(ymin+gridsize/2, ymax, gridsize))
  dg[, "value"] <- NA
  ngrds <- nrow(dg)
  for (j in 1:ngrds) {
    # ds[, "distance"] <- geosphere::distHaversine(dg[j, c("lon", "lat")], ds[, c("lon", "lat")])
    ds[, "distance"] <- distance_gcd(dg$lon[j], dg$lat[j], ds$lon, ds$lat)
    dx <- ds[ds$distance < cdd, ]
    npts <- nrow(dx)  # Number of stations inside the search radius.
    if (npts > nmax) {
      dx <- dx[order(dx$distance), ]
      dx <- dx[1:nmax, ]
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
      
    } else if (npts >= nmin & npts <= nmax) {
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
    } else {
      next
    }
  }
  return(dg)
}

#' @title Angular distance weighting within an `sf` polygon
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with columns `lon`, `lat`, and `value`.
#' @param extent An `sf` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Grid spacing in degrees.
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
#' hmap <- cnmap::getMap(code = "410000") |> sf::st_make_valid() # Returns an sf object.
#' grd <- adw_sf(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' @importFrom methods is
#' @importFrom sf st_bbox st_as_sf
#' @export
adw_sf <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, nmax = 10) {
  #require(sf)
  bbox <- st_bbox(extent)
  xmin = bbox['xmin']
  xmax = bbox['xmax']
  ymin = bbox['ymin']
  ymax = bbox['ymax']

  dg <- expand.grid(lon = seq(xmin+gridsize/2, xmax, gridsize), 
                    lat = seq(ymin+gridsize/2, ymax, gridsize)) |>
    sf::st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  dg <- dg[extent, ]
  dg[, "value"] <- NA
  dg <- as.data.frame(dg)
  dg <- dg[, c("lon", "lat", "value")]
  ngrds <- nrow(dg)
  for (j in 1:ngrds) {
    # ds[, "distance"] <- geosphere::distHaversine(dg[j, c("lon", "lat")], ds[, c("lon", "lat")])
    ds[, "distance"] <- distance_gcd(dg$lon[j], dg$lat[j], ds$lon, ds$lat)
    dx <- ds[ds$distance < cdd, ]
    npts <- nrow(dx)  # Number of stations inside the search radius.
    if (npts > nmax) {
      dx <- dx[order(dx$distance), ]
      dx <- dx[1:nmax, ]
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
      
    } else if (npts >= nmin & npts <= nmax) {
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
    } else {
      next
    }
  }
  return(dg)
}

#' @title Angular distance weighting within a `SpatVector` polygon
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with columns `lon`, `lat`, and `value`.
#' @param extent A `terra::SpatVector` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Grid spacing in degrees.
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
#' # example
#' hmap <- cnmap::getMap(code = "410000", returnClass = "sv") # Returns a SpatVector object.
#' grd <- adw_sv(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' @importFrom terra ext mask
#' @importFrom methods is
#' @export
adw_sv <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, nmax = 10) {
  #require(terra)
  bbox <- terra::ext(extent)
  xmin = bbox[1]
  xmax = bbox[2]
  ymin = bbox[3]
  ymax = bbox[4]
  dg <- expand.grid(lon = seq(xmin+gridsize/2, xmax, gridsize), 
                    lat = seq(ymin+gridsize/2, ymax, gridsize)) |>
    terra::vect(crs = "+proj=longlat +datum=WGS84", keepgeom = TRUE)
  dg <- terra::mask(dg, extent)
  dg[, "value"] <- NA
  dg <- as.data.frame(dg)
  ngrds <- nrow(dg)
  for (j in 1:ngrds) {
    # ds[, "distance"] <- geosphere::distHaversine(dg[j, c("lon", "lat")], ds[, c("lon", "lat")])
    ds[, "distance"] <- distance_gcd(dg$lon[j], dg$lat[j], ds$lon, ds$lat)
    dx <- ds[ds$distance < cdd, ]
    npts <- nrow(dx)  # Number of stations inside the search radius.
    if (npts > nmax) {
      dx <- dx[order(dx$distance), ]
      dx <- dx[1:nmax, ]
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
      
    } else if (npts >= nmin & npts <= nmax) {
      w <- weightCal(dx$distance, cdd, m, dg$lon[j], dg$lat[j], dx$lon, dx$lat)
      dg[j, "value"] <- sum(dx$value * w) / sum(w)
    } else {
      next
    }
  }
  return(dg)
}


#' @title Angular distance weighting interpolation
#' @description Interpolate irregularly spaced observations onto a regular
#'   longitude-latitude grid using angular distance weighting.
#' @param ds A data frame with columns `lon`, `lat`, and `value`.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`, or an `sf` or `terra::SpatVector` polygon in
#'   WGS 84 (EPSG:4326).
#' @param gridsize Grid spacing in degrees.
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
#' # example 1
#' grd <- adw(dd, extent = c(110, 117, 31, 37), gridsize = 0.5, cdd = 500)
#' head(grd)
#' 
#' # example 2
#' hmap <- cnmap::getMap(code = "410000") |> sf::st_make_valid() # Returns an sf object.
#' grd <- adw(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' 
#' # example 3
#' hmap <- cnmap::getMap(code = "410000", returnClass = "sv") # Returns a SpatVector object.
#' grd <- adw(dd, extent = hmap, gridsize = 0.5, cdd = 500)
#' head(grd)
#' @importFrom methods is
#' @export
adw <- function(ds, extent, gridsize = 5, cdd = 1e3, m = 4, nmin = 3, nmax = 10) {
  if (methods::is(extent, "vector")) {
    grd <- adw_vector(ds, extent, gridsize, cdd, m, nmin, nmax)
  } else if (methods::is(extent, "sf")) {
    grd <- adw_sf(ds, extent, gridsize, cdd, m, nmin, nmax)
  } else if (methods::is(extent, "SpatVector")) {
    grd <- adw_sv(ds, extent, gridsize, cdd, m, nmin, nmax)
  } else {
    print( "The object of extent is neither 'vector' nor 'sf' nor 'SpatVector'")
  }
  return(grd)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#' @param dd A data frame with columns `lon`, `lat`, and `value`.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`.
#' @param gridsize Grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' # set.seed(2)
#' # dd <- data.frame(lon = runif(100, min = 110, max = 117),
#' #                  lat = runif(100, min = 31, max = 37),
#' #                  value = runif(100, min = -10, max = 10))
#' # head(dd)
#' # # example
#' # grd <- points2grid(dd, extent = c(110, 117, 31, 37), gridsize = 0.5)
#' # head(grd)
#' @export
points2grid_vector <- function(dd, extent, gridsize = 5) {
  xmin = extent[1]
  xmax = extent[2]
  ymin = extent[3]
  ymax = extent[4]
  
  dg <- expand.grid(lon = seq(xmin+gridsize/2, xmax, gridsize), 
                    lat = seq(ymin+gridsize/2, ymax, gridsize))
  dg[, "value"] <- NA
  ngrd <- nrow(dg)
  
  k <- 1
  for (i in 1:ngrd) {
    griddata <- dd[dd$lon >= dg$lon[k] - gridsize/2 & dd$lon < dg$lon[k] + gridsize/2 &
                   dd$lat >= dg$lat[k] - gridsize/2 & dd$lat < dg$lat[k] + gridsize/2, ]
    dg[k, "value"] <- mean(griddata$value, na.rm = TRUE)
    k <- k + 1
  }

  return(dg)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#' @param dd A data frame with columns `lon`, `lat`, and `value`.
#' @param extent An `sf` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' # set.seed(2)
#' # dd <- data.frame(lon = runif(100, min = 110, max = 117),
#' #                  lat = runif(100, min = 31, max = 37),
#' #                  value = runif(100, min = -10, max = 10))
#' # head(dd)
#' # # example
#' # hmap <- cnmap::getMap(code = 410000) |> sf::st_make_valid()
#' # grd <- points2grid_sf(dd, extent = hmap, gridsize = 0.5)
#' # head(grd)
#' @importFrom methods is
#' @importFrom sf st_bbox st_as_sf
#' @importFrom cnmap getMap
#' @export
points2grid_sf <- function(dd, extent, gridsize = 5) {
  bbox <- st_bbox(extent)
  xmin = bbox['xmin']
  xmax = bbox['xmax']
  ymin = bbox['ymin']
  ymax = bbox['ymax']
  
  dg <- expand.grid(lon = seq(xmin+gridsize/2, xmax, gridsize), 
                    lat = seq(ymin+gridsize/2, ymax, gridsize)) |>
    sf::st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  dg <- dg[extent, ]
  dg[, "value"] <- NA
  dg <- as.data.frame(dg)
  dg <- dg[, c("lon", "lat", "value")]
  
  ngrd <- nrow(dg)
  
  k <- 1
  for (i in 1:ngrd) {
    griddata <- dd[dd$lon >= dg$lon[k] - gridsize/2 & dd$lon < dg$lon[k] + gridsize/2 &
                     dd$lat >= dg$lat[k] - gridsize/2 & dd$lat < dg$lat[k] + gridsize/2, ]
    dg[k, "value"] <- mean(griddata$value, na.rm = TRUE)
    k <- k + 1
  }
  
  return(dg)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#' @param dd A data frame with columns `lon`, `lat`, and `value`.
#' @param extent A `terra::SpatVector` polygon in WGS 84 (EPSG:4326).
#' @param gridsize Grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' # set.seed(2)
#' # dd <- data.frame(lon = runif(100, min = 110, max = 117),
#' #                  lat = runif(100, min = 31, max = 37),
#' #                  value = runif(100, min = -10, max = 10))
#' # head(dd)
#' # # example
#' # hmap <- cnmap::getMap(code = 410000, returnClass = "sv")
#' # grd <- points2grid_sv(dd, extent = hmap, gridsize = 0.5)
#' # head(grd)
#' @importFrom terra ext mask
#' @importFrom methods is
#' @importFrom cnmap getMap
#' @export
points2grid_sv <- function(dd, extent, gridsize = 5) {
  bbox <- terra::ext(extent)
  xmin = bbox[1]
  xmax = bbox[2]
  ymin = bbox[3]
  ymax = bbox[4]
  dg <- expand.grid(lon = seq(xmin+gridsize/2, xmax, gridsize), 
                    lat = seq(ymin+gridsize/2, ymax, gridsize)) |>
    terra::vect(crs = "+proj=longlat +datum=WGS84", keepgeom = TRUE)
  dg <- terra::mask(dg, extent)
  dg[, "value"] <- NA
  dg <- as.data.frame(dg)
  
  ngrd <- nrow(dg)
  
  k <- 1
  for (i in 1:ngrd) {
    griddata <- dd[dd$lon >= dg$lon[k] - gridsize/2 & dd$lon < dg$lon[k] + gridsize/2 &
                     dd$lat >= dg$lat[k] - gridsize/2 & dd$lat < dg$lat[k] + gridsize/2, ]
    dg[k, "value"] <- mean(griddata$value, na.rm = TRUE)
    k <- k + 1
  }
  
  return(dg)
}


#' @title Grid station observations by cell averaging
#' @description Average station values within cells of a regular
#'   longitude-latitude grid.
#' @param dd A data frame with columns `lon`, `lat`, and `value`.
#' @param extent Numeric bounds in degrees, supplied as
#'   `c(xmin, xmax, ymin, ymax)`, or an `sf` or `terra::SpatVector` polygon in
#'   WGS 84 (EPSG:4326).
#' @param gridsize Grid spacing in degrees.
#' @return A data frame with grid coordinates and cell means.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' # set.seed(2)
#' # dd <- data.frame(lon = runif(100, min = 110, max = 117),
#' #                  lat = runif(100, min = 31, max = 37),
#' #                  value = runif(100, min = -10, max = 10))
#' # head(dd)
#' # 
#' # # example 1
#' # grd <- points2grid(dd, extent = c(110, 117, 31, 37), gridsize = 0.5)
#' # head(grd)
#' # 
#' # # example 2
#' # hmap <- cnmap::getMap(code = "410000", return = "sf") |> sf::st_make_valid()
#' # grd <- points2grid(dd, extent = hmap, gridsize = 0.5)
#' # head(grd)
#' # 
#' # # example 3
#' # hmap <- cnmap::getMap(code = "410000", return = "sv")
#' # grd <- points2grid(dd, extent = hmap, gridsize = 0.5)
#' # head(grd)
#' @importFrom methods is
#' @importFrom cnmap getMap
#' @export
points2grid <- function(dd, extent, gridsize = 0.5) {
  if (methods::is(extent, "vector")) {
    grd <- points2grid_vector(dd, extent, gridsize)
  } else if (methods::is(extent, "sf")) {
    grd <- points2grid_sf(dd, extent, gridsize)
  } else if (methods::is(extent, "SpatVector")) {
    grd <- points2grid_sv(dd, extent, gridsize)
  } else {
    print( "The object of extent is neither 'vector' nor 'sf' nor 'SpatVector'")
  }
  return(grd)
}


#' @title Area-weighted average of gridded values
#' @description Calculate an area-weighted mean on a regular longitude-latitude
#'   grid using the cosine of each cell center's latitude as its weight.
#' @param dat A numeric vector of non-missing grid values.
#' @param lat A numeric vector of grid cell center latitudes in degrees.
#' @return A single numeric area-weighted mean.
#' @references Jones, P. D., and M. Hulme, 1996: Calculating regional climatic time series for temperature and precipitation: Methods and illustrations. Int. J. Climatol., 16, 361–377, https://doi.org/10.1002/(SICI)1097-0088(199604)16:4<361::AID-JOC53>3.0.CO;2-F.
#' @examples
#' # set.seed(2)
#' # dd <- data.frame(lon = runif(100, min = 110, max = 117),
#' #                  lat = runif(100, min = 31, max = 37),
#' #                  value = runif(100, min = -10, max = 10))
#' # grd <- points2grid(dd, extent = c(110, 117, 31, 37), gridsize = 0.5)
#' # grd <- na.omit(grd)
#' # awa(grd$value, grd$lat) # area weighted average
#' @export
awa <- function(dat, lat) {
  if (sum(is.na(dat)) > 0) stop("missing values are not allowed")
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
