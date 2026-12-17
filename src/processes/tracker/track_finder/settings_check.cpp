#include "finding.hpp"
#include "road_daf.hpp"

#include <kalman/state.hpp>

#include <ufw/utils.hpp>

#include <cmath>
#include <initializer_list>
#include <limits>
#include <optional>
#include <string>
#include <string_view>

// The checks of the settings of the track finder. Each check names the key of the configuration of
// sand::tracker::tracker_track_finder, so that the module can report it as it is. The comparisons are written so
// that NaN, the value of a setting that is not set, fails them.

namespace sand::tracker::finding {

  namespace {

    constexpr double s_inf = std::numeric_limits<double>::infinity();

    /// The problem of a number that must be finite, above lower (at least lower if inclusive) and below upper (at most
    /// upper if upper_inclusive)
    std::optional<std::string> number(std::string_view key, double v, double lower, bool inclusive,
                                      double upper = s_inf, bool upper_inclusive = true) {
      bool const above = inclusive ? v >= lower : v > lower;
      bool const below = upper_inclusive ? v <= upper : v < upper;
      if (std::isfinite(v) && above && below) {
        return std::nullopt;
      }
      return fmt::format(
          "'{}' must be a finite number {} {}{}, got {}.", key, inclusive ? ">=" : ">", lower,
          std::isfinite(upper) ? fmt::format(" and {} {}", upper_inclusive ? "<=" : "<", upper) : std::string{}, v);
    }

    /// The problem of an integer that must be in [lower, INT_MAX]
    std::optional<std::string> integer(std::string_view key, long long v, long long lower) {
      constexpr long long top = std::numeric_limits<int>::max();
      if (v >= lower && v <= top) {
        return std::nullopt;
      }
      return fmt::format("'{}' must be an integer in [{}, {}], got {}.", key, lower, top, v);
    }

    /// The first problem of a list of checks
    std::optional<std::string> first(std::initializer_list<std::optional<std::string>> problems) {
      for (auto const& p : problems) {
        if (p) {
          return p;
        }
      }
      return std::nullopt;
    }

  } // namespace

  std::optional<std::string> check(const road_config& cfg) {
    if (auto p = first(
            {number("road_sigmas", cfg.sigmas, 0., false), number("road_time_tolerance", cfg.time_tolerance, 0., true),
             integer("max_missing_stations", cfg.max_missing_stations, 0), integer("road_passes", cfg.passes, 1),
             integer("road_first_stations", cfg.first_stations, 0)})) {
      return p;
    }
    // A limited first road needs a second one to reach the whole tracker
    if (cfg.first_stations > 0 && cfg.passes < 2) {
      return fmt::format("'road_first_stations' {} limits the first road, 'road_passes' must then be at least 2 (or "
                         "'road_first_stations' 0), got {}.",
                         cfg.first_stations, cfg.passes);
    }
    return std::nullopt;
  }

  std::optional<std::string> check(const finder_config& cfg) {
    namespace kf = sand::tracker::kalman;
    // min_wires: at least one degree of freedom, 6 parameters + 1; s_unset_count (0) fails
    long long const min_wires = cfg.min_wires > static_cast<std::size_t>(std::numeric_limits<int>::max())
                                  ? std::numeric_limits<long long>::max()
                                  : static_cast<long long>(cfg.min_wires);
    // The DAF weights are in [0, 1]: a threshold of 1 or more would assign no hit
    return first({number("used_weight", cfg.used_weight, 0., true, 1., false),
                  integer("min_wires", min_wires, static_cast<long long>(kf::s_dim) + 1),
                  number("max_chi2_ndf", cfg.max_chi2_ndf, 0., false),
                  number("max_used_fraction", cfg.max_used_fraction, 0., true, 1.),
                  integer("max_iterations", cfg.max_iterations, 1)});
  }

} // namespace sand::tracker::finding
