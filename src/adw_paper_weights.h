#ifndef ADW_PAPER_WEIGHTS_H
#define ADW_PAPER_WEIGHTS_H

#include <cmath>
#include <numeric>
#include <vector>

namespace adw_weights {

// Initial bearings in radians and Equation (1) are common to both selectors.
constexpr double pi = 3.141592653589793238462643383279502884;

inline double bearing(double lon1, double lat1, double lon2, double lat2) {
  const double rlon1 = lon1 * pi / 180.0;
  const double rlat1 = lat1 * pi / 180.0;
  const double rlon2 = lon2 * pi / 180.0;
  const double rlat2 = lat2 * pi / 180.0;
  const double y = std::sin(rlon2 - rlon1) * std::cos(rlat2);
  const double x = std::cos(rlat1) * std::sin(rlat2) -
    std::sin(rlat1) * std::cos(rlat2) * std::cos(rlon2 - rlon1);
  return std::atan2(y, x);
}

inline double interpolate(const std::vector<double>& values,
                          const std::vector<double>& distance_weights,
                          const std::vector<double>& angles) {
  const std::size_t count = values.size();
  std::vector<double> weights(count);

  for (std::size_t k = 0; k < count; ++k) {
    double numerator = 0.0;
    double denominator = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
      if (i != k) {
        numerator += distance_weights[i] * (1.0 - std::cos(angles[i] - angles[k]));
        denominator += distance_weights[i];
      }
    }
    const double correction = denominator > 0.0 ? numerator / denominator : 0.0;
    weights[k] = distance_weights[k] * (1.0 + correction);
  }

  const double total_weight = std::accumulate(weights.begin(), weights.end(), 0.0);
  double value = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    value += values[i] * (weights[i] / total_weight);
  }
  return value;
}

} // namespace adw_weights

#endif
