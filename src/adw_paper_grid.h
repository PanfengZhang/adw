#ifndef ADW_PAPER_GRID_H
#define ADW_PAPER_GRID_H

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <string_view>
#include <unordered_map>

namespace adw_paper {

// The input list keeps the UTF-8 observation IDs alive for the entire call.
// A lookup borrows the candidate string only for the duration of find().
class Observations {
  std::unordered_map<std::string_view, double> by_id;

public:
  explicit Observations(const Rcpp::List& inputs) {
    const Rcpp::CharacterVector ids = inputs["id"];
    const auto values = Rcpp::as<Rcpp::NumericVector>(inputs["value"]);
    if (ids.size() != values.size()) {
      Rcpp::stop("Observation columns must have equal lengths.");
    }
    by_id.reserve(ids.size());
    for (R_xlen_t i = 0; i < ids.size(); ++i) {
      by_id.emplace(CHAR(STRING_ELT(ids, i)), values[i]);
    }
  }

  double lookup(SEXP id) const {
    if (id == NA_STRING) {
      return NA_REAL;
    }
    const auto found = by_id.find(Rf_translateCharUTF8(id));
    return found == by_id.end() ? NA_REAL : found->second;
  }
};

// Keep the original station rows. Integer columns and non-character IDs
// are converted only for tables that need them.
struct Candidates {
  const Rcpp::NumericVector lon, lat, distance;
  const Rcpp::CharacterVector ids;
  const R_xlen_t size;

  Candidates(const Rcpp::List& table, int limit, const Rcpp::Function& convert_ids)
    : lon(Rcpp::as<Rcpp::NumericVector>(table["lon"])),
      lat(Rcpp::as<Rcpp::NumericVector>(table["lat"])),
      distance(Rcpp::as<Rcpp::NumericVector>(table["distance"])),
      ids(station_ids(table["ID"], convert_ids)),
      size(std::min<R_xlen_t>(limit, ids.size())) {
    if (ids.size() != lon.size() || ids.size() != lat.size() || ids.size() != distance.size()) {
      Rcpp::stop("Station columns must have equal lengths.");
    }
  }

  bool valid(R_xlen_t i) const {
    return std::isfinite(distance[i]) && distance[i] >= 0 &&
      std::isfinite(lon[i]) && std::isfinite(lat[i]);
  }

private:
  static Rcpp::CharacterVector station_ids(SEXP id, const Rcpp::Function& convert_ids) {
    if (TYPEOF(id) == STRSXP) {
      return Rcpp::CharacterVector(id);
    }
    return convert_ids(id, "station table");
  }
};

} // namespace adw_paper

#endif
