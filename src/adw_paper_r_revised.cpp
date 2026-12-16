#include <Rcpp.h>

#include "adw_paper_grid.h"
#include "adw_paper_weights.h"
#include <algorithm>
#include <array>

using namespace Rcpp;
using adw_weights::bearing;
using adw_weights::interpolate;

// [[Rcpp::export(rng = false)]]
DataFrame adw_paper_cpp_revised(List inputs, double m, int nmin, int nmax) {
  const NumericVector lon = inputs["lon"];
  const NumericVector lat = inputs["lat"];
  const NumericVector cdd = as<NumericVector>(inputs["cdd"]);
  const List stations = inputs["stn"];
  const int candidate_limit = as<int>(inputs["candidate_limit"]);
  const Function convert_ids = inputs["convert_ids"];
  const adw_paper::Observations observations(inputs);
  if (lat.size() != lon.size() || cdd.size() != lon.size() || stations.size() != lon.size()) {
    stop("Grid columns must have equal lengths.");
  }

  NumericVector values(lon.size(), NA_REAL);
  IntegerVector counts(lon.size(), NA_INTEGER);
  IntegerVector ne(lon.size(), NA_INTEGER), se(lon.size(), NA_INTEGER);
  IntegerVector sw(lon.size(), NA_INTEGER), nw(lon.size(), NA_INTEGER);
  std::vector<double> selected_values;
  std::vector<double> distance_weights;
  std::vector<double> angles;

  constexpr int quota = 3;
  const int limit = std::min(nmax, 4 * quota);
  selected_values.reserve(limit);
  distance_weights.reserve(limit);
  angles.reserve(limit);

  for (R_xlen_t j = 0; j < lon.size(); ++j) {
    if (j % 1024 == 0) {
      checkUserInterrupt();
    }
    if (!std::isfinite(cdd[j]) || !std::isfinite(lon[j]) || !std::isfinite(lat[j])) {
      continue;
    }

    const adw_paper::Candidates station(stations[j], candidate_limit, convert_ids);
    selected_values.clear();
    distance_weights.clear();
    angles.clear();
    std::array<int, 4> used{};
    double nearest_distance = 0.0;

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
      if (selected_values.empty()) {
        nearest_distance = station.distance[i];
      }
      selected_values.push_back(observation);
      const double decay = std::exp(-(station.distance[i] - nearest_distance) / cdd[j]);
      distance_weights.push_back(std::pow(decay, m));
      angles.push_back(angle);
    }

    if (selected_values.size() >= static_cast<std::size_t>(nmin)) {
      values[j] = selected_values.size() == 1 ? selected_values.front() :
        interpolate(selected_values, distance_weights, angles);
      counts[j] = static_cast<int>(selected_values.size());
      ne[j] = used[0];
      se[j] = used[1];
      sw[j] = used[2];
      nw[j] = used[3];
    }
  }

  return DataFrame::create(Named("lon") = lon, Named("lat") = lat,
                           Named("value") = values, Named("nstn") = counts,
                           Named("nstn_NE") = ne, Named("nstn_SE") = se,
                           Named("nstn_SW") = sw, Named("nstn_NW") = nw);
}
