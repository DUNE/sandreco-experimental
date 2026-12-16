#include "seeding_utilities.hpp"
#include "triplet_seeding.hpp"

#include <kalman/state.hpp>

#include <ufw/utils.hpp>

#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <string_view>

// The checks of the settings of the seed building. Each check names the key of the configuration of
// sand::tracker::seeding::seed_builder, so that the builder can report it as it is. The comparisons are written so
// that NaN, the value of a setting that is not set, fails them.

namespace sand::tracker::seeding {

  namespace {

    constexpr double s_inf = std::numeric_limits<double>::infinity();

    /// The problem of a number that must be finite, above lower (at least lower if inclusive) and at most upper
    std::optional<std::string> number(std::string_view key, double v, double lower, bool inclusive,
                                      double upper = s_inf) {
      bool const above = inclusive ? v >= lower : v > lower;
      if (std::isfinite(v) && above && v <= upper) {
        return std::nullopt;
      }
      return fmt::format("'{}' must be a finite number {} {}{}, got {}.", key, inclusive ? ">=" : ">", lower,
                         std::isfinite(upper) ? fmt::format(" and <= {}", upper) : std::string{}, v);
    }

    /// The problem of an integer that must be in [lower, upper]
    std::optional<std::string> integer(std::string_view key, long long v, long long lower,
                                       long long upper = std::numeric_limits<int>::max()) {
      if (v >= lower && v <= upper) {
        return std::nullopt;
      }
      return fmt::format("'{}' must be an integer in [{}, {}], got {}.", key, lower, upper, v);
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

  std::optional<std::string> check(const point_config& cfg) {
    return first({number("points.max_chi2", cfg.max_chi2, 0., false),
                  number("points.min_crossing", cfg.min_crossing, 0., false, 1.)});
  }

  std::optional<std::string> check(const fit_config& cfg) {
    if (auto p = first({integer("fit.max_iterations", cfg.max_iterations, 1),
                        number("fit.convergence", cfg.convergence, 0., false),
                        number("fit.prior_position", cfg.prior_position, 0., false),
                        number("fit.prior_slope", cfg.prior_slope, 0., false),
                        number("fit.prior_qop", cfg.prior_qop, 0., false)})) {
      return p;
    }
    // Empty: not set
    if (cfg.start_offsets.empty()) {
      return std::string("'fit.start_offsets' must be a nonempty array of finite numbers [mm], got [].");
    }
    for (double x : cfg.start_offsets) {
      if (!std::isfinite(x)) {
        return fmt::format("'fit.start_offsets' must be a nonempty array of finite numbers [mm], got {}.", x);
      }
    }
    return number("fit.ambiguity_chi2", cfg.ambiguity_chi2, 0., true);
  }

  namespace triplets {

    std::optional<std::string> check(const triplet_config& cfg) {
      return first({integer("triplets.max_gap", cfg.max_gap, 0), number("triplets.max_slope", cfg.max_slope, 0., false),
                    number("triplets.max_line_chi2", cfg.max_line_chi2, 0., false)});
    }

    std::optional<std::string> check(const triplet_settings& s) {
      namespace kf = sand::tracker::kalman;
      // min_wires: at least one degree of freedom for kalman::seed_quality(), 6 parameters + 1; s_unset_count (0) fails
      return first(
          {seeding::check(s.points), check(s.triplets),
           number("bending_frame.min_sin", s.bending_min_sin, 0., false, 1.), seeding::check(s.fit),
           integer("min_wires",
                   s.min_wires > static_cast<std::size_t>(std::numeric_limits<int>::max())
                       ? std::numeric_limits<long long>::max()
                       : static_cast<long long>(s.min_wires),
                   static_cast<long long>(kf::s_dim) + 1),
           number("max_chi2_ndf", s.max_chi2_ndf, 0., false), number("min_momentum", s.min_momentum, 0., false),
           number("window_tolerance", s.window_tolerance, 0., true), number("covariance.sigma_x", s.sigma_x, 0., false),
           number("covariance.sigma_y", s.sigma_y, 0., false), number("covariance.sigma_tx", s.sigma_tx, 0., false),
           number("covariance.sigma_ty", s.sigma_ty, 0., false),
           number("covariance.sigma_qop_relative", s.sigma_qop_relative, 0., false),
           number("covariance.sigma_qop_min", s.sigma_qop_min, 0., false)});
    }

  } // namespace triplets

} // namespace sand::tracker::seeding
