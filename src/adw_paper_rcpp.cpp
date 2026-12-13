#include <Rcpp.h>

#include "adw_paper_weights.h"
#include <string>
#include <unordered_map>

using namespace Rcpp;
using adw_weights::bearing;
using adw_weights::interpolate;

// [[Rcpp::export(rng = false)]]
DataFrame adw_paper_cpp(List inputs, double m, int nmin, int nmax) {
  const NumericVector lon = inputs["lon"];
  const NumericVector lat = inputs["lat"];
  const NumericVector cdd = as<NumericVector>(inputs["cdd"]);
  const List stations = inputs["stn"];
  const CharacterVector ids = inputs["id"];
  const NumericVector observations = as<NumericVector>(inputs["value"]);

  std::unordered_map<std::string, double> observation_by_id;
  observation_by_id.reserve(ids.size());
  for (R_xlen_t i = 0; i < ids.size(); ++i) {
    observation_by_id.emplace(as<std::string>(ids[i]), observations[i]);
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

    const List station = stations[j];
    const CharacterVector station_ids = station["id"];
    const NumericVector station_lon = as<NumericVector>(station["lon"]);
    const NumericVector station_lat = as<NumericVector>(station["lat"]);
    const NumericVector distances = as<NumericVector>(station["distance"]);
    selected_values.clear();
    distance_weights.clear();
    angles.clear();
    double nearest_distance = 0.0;

    for (R_xlen_t i = 0; i < station_ids.size(); ++i) {
      if (distances[i] >= cdd[j] || selected_values.size() == static_cast<std::size_t>(nmax)) {
        break;
      }
      const auto found = observation_by_id.find(as<std::string>(station_ids[i]));
      if (found == observation_by_id.end()) {
        continue;
      }
      if (selected_values.empty()) {
        nearest_distance = distances[i];
      }
      selected_values.push_back(found->second);
      const double decay = std::exp(-(distances[i] - nearest_distance) / cdd[j]);
      distance_weights.push_back(std::pow(decay, m));
      angles.push_back(bearing(lon[j], lat[j], station_lon[i], station_lat[i]));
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
