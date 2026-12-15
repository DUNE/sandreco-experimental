#pragma once

#include <ufw/config.hpp>
#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

/**
 * @file settings_reader.hpp
 * @brief Reading of the configuration keys of the tracker pattern recognition modules (seed finder, track finder):
 *        groups with a fixed set of keys, numbers in a range, integers, booleans, choices among names.
 *
 * Every failure throws std::invalid_argument, with the name of the module (`who`) and of the key, so that a misspelt
 * key or a value out of range stops the job at configuration. Header only: the functions are small and are used by
 * the seed finder and by the track finder, which share the reading of the seeding settings
 * (sand::tracker::seeding::parse_settings()).
 */

namespace sand::tracker::settings_reader {

  /**
   * @brief Check that cfg is an object whose keys are all in allowed.
   * @param cfg     The configuration, or a group of it
   * @param who     Name of the module, for the messages
   * @param where   Where cfg is, for the messages: empty for the top level, or " group 'name'"
   * @param allowed The keys allowed
   * @throws std::invalid_argument if cfg is not an object or has a key that is not in allowed
   */
  inline void check_keys(const ufw::json& cfg, std::string_view who, std::string_view where,
                         std::initializer_list<std::string_view> allowed) {
    if (!cfg.is_object()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: the configuration{} must be an object, got {}.", who, where, cfg.dump()));
    }
    for (auto const& item : cfg.items()) {
      if (std::find(allowed.begin(), allowed.end(), item.key()) == allowed.end()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: unknown key '{}' in the configuration{}.", who, item.key(), where));
      }
    }
  }

  /**
   * @brief The number cfg[key] if present, else fallback.
   * @param cfg       The configuration, or a group of it
   * @param who       Name of the module, for the messages
   * @param key       The key
   * @param fallback  Value if the key is missing (it is not checked)
   * @param lower     Lower bound
   * @param inclusive Whether the value may equal lower
   * @param upper     Upper bound, included
   * @throws std::invalid_argument if the value is not a finite number above lower (or at least lower, if inclusive)
   *         and at most upper
   */
  inline double number_or(const ufw::json& cfg, std::string_view who, const char* key, double fallback, double lower,
                          bool inclusive, double upper = std::numeric_limits<double>::infinity()) {
    if (!cfg.contains(key)) {
      return fallback;
    }
    auto const& j = cfg.at(key);
    if (!j.is_number()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a number, got {}.", who, key, j.dump()));
    }
    double const v = j;
    if (!std::isfinite(v) || (inclusive ? !(v >= lower) : !(v > lower)) || !(v <= upper)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: '{}' must be a finite number {} {}{}, got {}.", who, key, inclusive ? ">=" : ">",
                             lower, std::isfinite(upper) ? fmt::format(" and <= {}", upper) : std::string{}, v));
    }
    return v;
  }

  /**
   * @brief The integer cfg[key] if present, else fallback.
   * @param cfg      The configuration, or a group of it
   * @param who      Name of the module, for the messages
   * @param key      The key
   * @param fallback Value if the key is missing (it is not checked)
   * @param lower    Least value
   * @throws std::invalid_argument if the value is not an integer of at least lower that fits in an int
   */
  inline int integer_or(const ufw::json& cfg, std::string_view who, const char* key, int fallback, int lower) {
    if (!cfg.contains(key)) {
      return fallback;
    }
    auto const& j      = cfg.at(key);
    constexpr auto top = std::numeric_limits<int>::max();
    if (!j.is_number_integer() || j.get<long long>() < lower || j.get<long long>() > top) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: '{}' must be an integer in [{}, {}], got {}.", who, key, lower, top, j.dump()));
    }
    return j.get<int>();
  }

  /**
   * @brief The boolean cfg[key] if present, else fallback.
   * @throws std::invalid_argument if the value is not a boolean
   */
  inline bool boolean_or(const ufw::json& cfg, std::string_view who, const char* key, bool fallback) {
    if (!cfg.contains(key)) {
      return fallback;
    }
    auto const& j = cfg.at(key);
    if (!j.is_boolean()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a boolean, got {}.", who, key, j.dump()));
    }
    return j.get<bool>();
  }

  /**
   * @brief The position of the string cfg[key] in names if present, else fallback.
   * @throws std::invalid_argument if the value is not one of names
   */
  inline std::size_t choice_or(const ufw::json& cfg, std::string_view who, const char* key, std::size_t fallback,
                               std::initializer_list<std::string_view> names) {
    if (!cfg.contains(key)) {
      return fallback;
    }
    auto const& j = cfg.at(key);
    if (j.is_string()) {
      auto const it = std::find(names.begin(), names.end(), j.get<std::string>());
      if (it != names.end()) {
        return static_cast<std::size_t>(it - names.begin());
      }
    }
    std::string list;
    for (auto const& n : names) {
      list += fmt::format("{}\"{}\"", list.empty() ? "" : ", ", n);
    }
    UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be one of {}, got {}.", who, key, list, j.dump()));
  }

  /**
   * @brief The group cfg[key], an object with the allowed keys, or an empty object if the key is missing.
   * @throws std::invalid_argument as check_keys()
   */
  inline ufw::json group(const ufw::json& cfg, std::string_view who, const char* key,
                         std::initializer_list<std::string_view> allowed) {
    if (!cfg.contains(key)) {
      return ufw::json::object();
    }
    check_keys(cfg.at(key), who, fmt::format(" group '{}'", key), allowed);
    return cfg.at(key);
  }

} // namespace sand::tracker::settings_reader
