#include <Rcpp.h>

#include "adw_paper_grid.h"
#include "adw_paper_weights.h"

using namespace Rcpp;
using adw_weights::bearing;
using adw_weights::interpolate;

// [[Rcpp::export(rng = false)]]
DataFrame adw_paper_cpp(List inputs, double m, int nmin, int nmax) {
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
  std::vector<double> selected_values;
  std::vector<double> distance_weights;
  std::vector<double> angles;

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
    double nearest_distance = 0.0;

    for (R_xlen_t i = 0; i < station.size; ++i) {
      if (selected_values.size() == static_cast<std::size_t>(nmax)) {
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
      if (selected_values.empty()) {
        nearest_distance = station.distance[i];
      }
      selected_values.push_back(observation);
      const double decay = std::exp(-(station.distance[i] - nearest_distance) / cdd[j]);
      distance_weights.push_back(std::pow(decay, m));
      angles.push_back(bearing(lon[j], lat[j], station.lon[i], station.lat[i]));
    }

    if (selected_values.size() >= static_cast<std::size_t>(nmin)) {
      values[j] = selected_values.size() == 1 ? selected_values.front() :
        interpolate(selected_values, distance_weights, angles);
      counts[j] = static_cast<int>(selected_values.size());
    }
  }

  return DataFrame::create(Named("lon") = lon, Named("lat") = lat,
                           Named("value") = values, Named("nstn") = counts);
}
