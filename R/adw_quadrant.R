#' Angular distance weighting with a choice of quadrant rules
#'
#' Interpolate one day of observations with up to three stations per quadrant.
#' Choose which directions must be represented among the selected stations.
#' `adw_quadrant()` runs the selection and weighting in C++. Use the pure R
#' implementation `adw_quadrant_r()` to inspect the algorithm and verify results.
#'
#' @inheritParams adw_caesar2006
#' @param nmin Minimum total number of selected stations. Defaults to three.
#' @param nmax Maximum total number of selected stations. The default of 12
#'   keeps all stations selected by the four quadrants. A smaller limit
#'   keeps the nearest of these stations for comparison runs.
#' @param candidate_limit By default (`NULL`), scan the full pre-matched table.
#'   For comparison runs, a positive integer restricts the scan to that many
#'   leading rows before filtering. Non-missing IDs must be unique within
#'   the scanned rows of each table.
#' @param quadrant_rule Controls which quadrants the selected stations must
#'   represent. For all three rules, the algorithm selects up to three stations
#'   per quadrant, starting with the nearest available station. It applies the
#'   overall limit (`nmax`) before checking which quadrants are represented.
#'
#'   * `"unrestricted"` (A, default) imposes no additional distribution
#'     requirement. If three stations are selected, all three may lie in
#'     the same quadrant.
#'   * `"at_least_two"` (B) requires selected stations in at least two
#'     distinct quadrants, whether adjacent or opposite.
#'   * `"opposite_pair"` (C) requires at least one selected station in each
#'     of two opposite quadrants (NE and SW, or SE and NW). Any three or
#'     four occupied quadrants satisfy this requirement.
#'
#'   **Once the minimum station count (`nmin`, default 3) and the quadrant
#'   distribution requirement are met, all selected stations contribute to
#'   the interpolation.**
#'
#'   For example, suppose the final selection includes 3 stations in NE,
#'   2 in SE, 1 in SW and 2 in NW. Rule C is satisfied because both NE
#'   and SW are represented. **All eight stations contribute to the
#'   interpolation**, including the two in SE and the two in NW.
#'
#' @details With `quadrant_rule = "unrestricted"`, the C++ and R versions
#'   reproduce the former `adw_paper_rcpp_revised()` and
#'   `adw_paper_r_revised()`, respectively. Only stations with finite
#'   observations strictly within the monthly CDD are eligible. Bearings
#'   run clockwise from true north, starting with NE, then SE, SW and NW
#'   in consecutive 90-degree intervals.
#'
#'   The direction check never adds a farther station or changes the
#'   weights of a retained estimate.
#'   Prof. Xiaolan L. Wang proposed the four-quadrant selection scheme and
#'   the opposite-pair requirement.
#'
#' @return A data frame in grid order with `lon`, `lat`, `value`, `nstn`,
#'   `nstn_NE`, `nstn_SE`, `nstn_SW` and `nstn_NW`. The four quadrant counts
#'   sum to `nstn`. If the estimate is unavailable or the rule fails,
#'   `value` and all five counts are `NA`.
#' @seealso \code{\link{adw_caesar2006}()}, \code{\link{adw_simulate}()}
#' @examples
#' grid <- data.frame(lon = 0, lat = 0, cdd_month1 = 100)
#' grid$stn <- list(data.frame(
#'   ID = 1:4, lon = c(0.1, 0.2, 0.3, -0.4), lat = c(0.1, 0.2, -0.3, -0.4),
#'   distance = c(15.7, 31.5, 47.2, 62.9)
#' ))
#' dd <- data.frame(ID = 1:4, value = c(2, 3, 4, NA))
#' # Two NE stations and one SE station pass A and B, but fail C.
#' a <- adw_quadrant(grid, dd)
#' b <- adw_quadrant(grid, dd, quadrant_rule = "at_least_two")
#' c_fit <- adw_quadrant(grid, dd, quadrant_rule = "opposite_pair")
#' stopifnot(identical(a, b), is.na(c_fit$value))
#' # Adding the SW observation supplies the opposite quadrant for NE.
#' dd$value[4] <- 5
#' fit <- adw_quadrant(grid, dd, quadrant_rule = "opposite_pair")
#' reference <- adw_quadrant_r(grid, dd, quadrant_rule = "opposite_pair")
#' # All four selected stations contribute, including the station in SE.
#' stopifnot(fit$nstn == 4L, fit$nstn_SE == 1L,
#'           identical(fit, adw_quadrant(grid, dd)),
#'           isTRUE(all.equal(fit, reference, tolerance = 1e-12)))
#' @export
adw_quadrant <- function(
    grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 12,
    candidate_limit = NULL, check = TRUE,
    quadrant_rule = c("unrestricted", "at_least_two", "opposite_pair")) {
  quadrant_rule <- match.arg(quadrant_rule)
  if (is.null(candidate_limit)) candidate_limit <- .Machine$integer.max
  inputs <- prepare_adw_inputs(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check)
  adw_quadrant_cpp(inputs, m, nmin, nmax, quadrant_rule)
}

#' @rdname adw_quadrant
#' @export
adw_quadrant_r <- function(
    grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 12,
    candidate_limit = NULL, check = TRUE,
    quadrant_rule = c("unrestricted", "at_least_two", "opposite_pair")) {
  quadrant_rule <- match.arg(quadrant_rule)
  if (is.null(candidate_limit)) candidate_limit <- .Machine$integer.max

  check_adw_inputs(grd_stn, dd, month, m, nmin, nmax, candidate_limit, check)

  # Select the monthly CDD and today's valid observations.
  monthly_cdd <- grd_stn[[paste0("cdd_month", as.integer(month))]]
  dd$ID <- adw_ids(dd$ID, "dd", check_unique = TRUE)
  dd <- dd[!is.na(dd$ID) & is.finite(dd$value), ]

  # Initialize the output grid.
  dg <- data.frame(lon = as.double(grd_stn$lon), lat = as.double(grd_stn$lat))
  dg$value <- rep(NA_real_, nrow(dg))
  dg$nstn <- rep(NA_integer_, nrow(dg))
  dg$nstn_NE <- rep(NA_integer_, nrow(dg))
  dg$nstn_SE <- rep(NA_integer_, nrow(dg))
  dg$nstn_SW <- rep(NA_integer_, nrow(dg))
  dg$nstn_NW <- rep(NA_integer_, nrow(dg))

  for (j in seq_len(nrow(dg))) {
    lon <- dg$lon[j]
    lat <- dg$lat[j]
    cdd <- monthly_cdd[j]
    if (is.na(cdd) || !is.finite(lon) || !is.finite(lat)) next

    # Match today's observations to this grid point's nearest candidates.
    ds <- as.data.frame(grd_stn$stn[[j]])
    if (nrow(ds) > candidate_limit) ds <- ds[seq_len(candidate_limit), ]
    id <- adw_ids(ds$ID, "station table")
    ds$value <- dd$value[match(id, dd$ID)]

    # Keep available stations strictly inside the CDD, in distance order.
    dx <- ds[is.finite(ds$value) & is.finite(ds$lon) & is.finite(ds$lat) &
               is.finite(ds$distance) & ds$distance >= 0 & ds$distance < cdd, ]
    if (nrow(dx) < nmin) next

    # Bearings run clockwise from north. Keep the nearest three in each
    # quadrant, preserving the original distance order across quadrants.
    theta <- bearingR(lon, lat, dx$lon, dx$lat)
    dx$quadrant <- floor(theta / (pi / 2)) %% 4 + 1
    keep <- rep(FALSE, nrow(dx))
    for (q in 1:4) {
      rows <- which(dx$quadrant == q)
      if (length(rows) > 3) rows <- rows[1:3]
      keep[rows] <- TRUE
    }
    dx <- dx[keep, ]
    if (nrow(dx) > nmax) dx <- dx[seq_len(nmax), ]
    if (nrow(dx) < nmin) next

    # Apply the rule to the final stations. Scheme A needs no further test.
    NE <- sum(dx$quadrant == 1)
    SE <- sum(dx$quadrant == 2)
    SW <- sum(dx$quadrant == 3)
    NW <- sum(dx$quadrant == 4)
    if (quadrant_rule == "at_least_two" && sum(c(NE, SE, SW, NW) > 0) < 2) next
    if (quadrant_rule == "opposite_pair") {
      opposite <- (NE > 0 && SW > 0) || (SE > 0 && NW > 0)
      if (!opposite) next
    }

    # Normalize the ADW weights and save the estimate and station counts.
    w <- weightCal(dx$distance, cdd, m, lon, lat, dx$lon, dx$lat)
    w <- w / sum(w)
    dg$value[j] <- sum(dx$value * w)
    dg$nstn[j] <- nrow(dx)
    dg$nstn_NE[j] <- NE
    dg$nstn_SE[j] <- SE
    dg$nstn_SW[j] <- SW
    dg$nstn_NW[j] <- NW
  }
  return(dg)
}
