#pragma once

#include <ufw/utils.hpp>

#include <cmath>
#include <initializer_list>
#include <limits>
#include <optional>
#include <string>
#include <string_view>

/**
 * @file check_helpers.hpp
 * @brief Helpers of the check() functions of the settings of the track finding: internal to the library
 *        sand_tracker_finding (not exported), used by finding.cpp and road_daf.cpp.
 *
 * Each returns the problem of a setting as a message naming its key of sand::tracker::tracker_track_finder, or
 * nothing. The comparisons are written so that NaN, the value of a setting that is not set, fails them.
 */

namespace sand::tracker::finding::detail {

  /// The problem of a number that must be finite, above lower (at least lower if inclusive) and below upper (at most
  /// upper if upper_inclusive)
  inline std::optional<std::string> number(std::string_view key, double v, double lower, bool inclusive,
                                           double upper         = std::numeric_limits<double>::infinity(),
                                           bool upper_inclusive = true) {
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
  inline std::optional<std::string> integer(std::string_view key, long long v, long long lower) {
    constexpr long long top = std::numeric_limits<int>::max();
    if (v >= lower && v <= top) {
      return std::nullopt;
    }
    return fmt::format("'{}' must be an integer in [{}, {}], got {}.", key, lower, top, v);
  }

  /// The first problem of a list of checks, nothing if there is none
  inline std::optional<std::string> first(std::initializer_list<std::optional<std::string>> problems) {
    for (auto const& p : problems) {
      if (p) {
        return p;
      }
    }
    return std::nullopt;
  }

} // namespace sand::tracker::finding::detail
