#include <Rcpp.h>

#include "adw_grid.h"
#include "adw_weights.h"
#include <algorithm>
#include <array>
#include <string>

using namespace Rcpp;
using adw_weights::bearing;
using adw_weights::interpolate;

// [[Rcpp::export(rng = false)]]
DataFrame adw_quadrant_cpp(List inputs, double m, int nmin, int nmax,
                           std::string quadrant_rule) {
  // The R entry point validates the rule once per call.
  const bool require_two = quadrant_rule == "at_least_two";
  const bool require_opposite = quadrant_rule == "opposite_pair";
  const NumericVector lon = inputs["lon"];
  const NumericVector lat = inputs["lat"];
  const NumericVector cdd = as<NumericVector>(inputs["cdd"]);
  const List stations = inputs["stn"];
  const int candidate_limit = as<int>(inputs["candidate_limit"]);
  const Function convert_ids = inputs["convert_ids"];
  const adw_grid::Observations observations(inputs);
  if (lat.size() != lon.size() || cdd.size() != lon.size() || stations.size() != lon.size()) {
    stop("Grid columns must have equal lengths.");
  }

  NumericVector values(lon.size(), NA_REAL);
  IntegerVector counts(lon.size(), NA_INTEGER);
  IntegerVector ne(lon.size(), NA_INTEGER), se(lon.size(), NA_INTEGER);
  IntegerVector sw(lon.size(), NA_INTEGER), nw(lon.size(), NA_INTEGER);
  std::vector<double> selected_values;
  std::vector<double> distances;
  std::vector<double> distance_weights;
  std::vector<double> angles;

  constexpr int quota = 3;
  const int limit = std::min(nmax, 4 * quota);
  selected_values.reserve(limit);
  distances.reserve(limit);
  distance_weights.reserve(limit);
  angles.reserve(limit);

  for (R_xlen_t j = 0; j < lon.size(); ++j) {
    if (j % 1024 == 0) {
      checkUserInterrupt();
    }
    if (!std::isfinite(cdd[j]) || !std::isfinite(lon[j]) || !std::isfinite(lat[j])) {
      continue;
    }

    const adw_grid::Candidates station(stations[j], candidate_limit, convert_ids);
    selected_values.clear();
    distances.clear();
    angles.clear();
    std::array<int, 4> used{};

    // Candidates are distance-sorted. Skip full quadrants, but keep looking
    // for available observations in other quadrants up to the monthly CDD.
    for (R_xlen_t i = 0; i < station.size; ++i) {
      if (selected_values.size() == static_cast<std::size_t>(limit)) {
        break;
      }
      if (!station.valid(i)) {
        continue;
      }
      if (station.distance[i] >= cdd[j]) {
        break;
      }
      const double observation = observations.lookup(STRING_ELT(station.ids, i));
      if (!std::isfinite(observation)) {
        continue;
      }
      const double angle = bearing(lon[j], lat[j], station.lon[i], station.lat[i]);
      if (!std::isfinite(angle)) {
        continue;
      }
      // Signed radians map to NE, SE, SW and NW in clockwise order.
      const int sector = (static_cast<int>(std::floor(angle / (adw_weights::pi / 2))) + 4) % 4;
      if (used[sector] == quota) {
        continue;
      }
      ++used[sector];
      selected_values.push_back(observation);
      distances.push_back(station.distance[i]);
      angles.push_back(angle);
    }

    // Apply the directional rule after nmax, before computing any weights.
    if (selected_values.size() < static_cast<std::size_t>(nmin)) continue;
    const auto [n_ne, n_se, n_sw, n_nw] = used;
    if (require_two) {
      const int occupied = (n_ne > 0) + (n_se > 0) + (n_sw > 0) + (n_nw > 0);
      if (occupied < 2) continue;
    }
    if (require_opposite) {
      const bool ne_sw = n_ne > 0 && n_sw > 0;
      const bool se_nw = n_se > 0 && n_nw > 0;
      if (!ne_sw && !se_nw) continue;
    }

    distance_weights.clear();
    for (const double distance : distances) {
      const double decay = std::exp(-(distance - distances.front()) / cdd[j]);
      distance_weights.push_back(std::pow(decay, m));
    }
    values[j] = selected_values.size() == 1 ? selected_values.front() :
      interpolate(selected_values, distance_weights, angles);
    counts[j] = static_cast<int>(selected_values.size());
    ne[j] = n_ne;
    se[j] = n_se;
    sw[j] = n_sw;
    nw[j] = n_nw;
  }

  return DataFrame::create(Named("lon") = lon, Named("lat") = lat,
                           Named("value") = values, Named("nstn") = counts,
                           Named("nstn_NE") = ne, Named("nstn_SE") = se,
                           Named("nstn_SW") = sw, Named("nstn_NW") = nw);
}
