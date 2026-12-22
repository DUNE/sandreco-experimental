#pragma once

#include <fmt/format.h>

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>

/**
 * @file settings_checks.h
 * @brief The values of a setting that is not set, and the checks of the range of a setting.
 *
 * The settings of a library are a struct whose members start at a value that is not set: NaN (s_nan) for a
 * floating-point member, s_unset_int for an integer one, s_unset_count for a count. Each value is below or outside
 * the range of every setting of its kind, so that a key that the reading code forgets fails the check of the settings.
 *
 * A check returns the problem of a setting as a message naming its key, or nothing: the owner of the settings (the
 * module or global that reads them) adds its own name and throws. The checks of a struct are written as one first()
 * of number() and integer(), in the order of the keys. Reading the keys from the configuration is
 * settings_reader.h: this header reads no JSON, and the libraries that check settings include it alone.
 *
 * Nothing here is specific to a subdetector.
 */

namespace sand::utils {

  /// A quiet NaN: the value of a floating-point setting that is not set, which fails every number() check
  inline constexpr double s_nan = std::numeric_limits<double>::quiet_NaN();

  /// The value of an integer setting that is not set: below the range of every integer setting (all are >= 0)
  inline constexpr int s_unset_int = -1;

  /// The value of a count setting (std::size_t) that is not set: 0, below the range of every count setting (all are
  /// >= 1)
  inline constexpr std::size_t s_unset_count = 0;

  namespace detail {
    /// T itself, in a context where it is not deduced
    template <typename T>
    struct identity {
      using type = T;
    };
    /// T itself, in a context where it is not deduced
    template <typename T>
    using identity_t = typename identity<T>::type;
  } // namespace detail

  /**
   * @brief The problem of a number that must be finite and within bounds.
   *
   * The comparisons are written so that NaN, the value of a setting that is not set, fails them.
   *
   * @param key             The key of the setting, as written in the configuration
   * @param v               The value
   * @param lower           The lower bound
   * @param inclusive       Whether v may equal lower
   * @param upper           The upper bound; infinite for none
   * @param upper_inclusive Whether v may equal upper
   * @return "'key' must be a finite number >= lower [and <= upper], got v." or nothing
   */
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

  /**
   * @brief The problem of an integer that must be in [lower, upper].
   *
   * The bounds have the type of the value, so that the comparison converts nothing.
   *
   * @tparam T      An integer type, not bool
   * @param key     The key of the setting, as written in the configuration
   * @param v       The value
   * @param lower   The lower bound, included
   * @param upper   The upper bound, included; INT_MAX by default
   * @return "'key' must be an integer in [lower, upper], got v." or nothing
   */
  template <typename T, typename = std::enable_if_t<std::is_integral_v<T> && !std::is_same_v<T, bool>>>
  std::optional<std::string> integer(std::string_view key, T v, detail::identity_t<T> lower,
                                     detail::identity_t<T> upper = std::numeric_limits<int>::max()) {
    if (v >= lower && v <= upper) {
      return std::nullopt;
    }
    return fmt::format("'{}' must be an integer in [{}, {}], got {}.", key, lower, upper, v);
  }

  /**
   * @brief The first problem of a list of checks.
   * @param problems The results of the checks, in order
   * @return The first problem, or nothing if there is none
   */
  inline std::optional<std::string> first(std::initializer_list<std::optional<std::string>> problems) {
    for (auto const& p : problems) {
      if (p) {
        return p;
      }
    }
    return std::nullopt;
  }

} // namespace sand::utils
