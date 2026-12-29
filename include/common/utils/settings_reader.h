#pragma once

#include <common/version.h>

#include <ufw/config.hpp>
#include <ufw/utils.hpp>

#include <fmt/format.h>

#include <cstdint>
#include <initializer_list>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

/**
 * @file settings_reader.h
 * @brief The strict reading of the keys of a configuration, for the owners of settings (modules and globals).
 *
 * Each function reads one key, named by its dotted path in the configuration ("points.max_chi2" is the key max_chi2
 * of the object points), and checks its JSON type, without conversion: an integer key rejects 2.7, true and a value
 * outside the range of its C++ type, where ufw::json::get() would truncate or wrap it. A missing key, a group on the
 * path that is not an object and a value of the wrong type throw std::invalid_argument, with a message that names the
 * owner and the full path:
 *
 *     <owner>: missing required key 'reconstructable.min_hits'.
 *     <owner>: 'min_hits' must be an integer in [0, 9223372036854775807], got 2.7.
 *
 * There are no defaults: every key read is required. The range of a setting is not checked here: the owner reads all
 * its keys, one line per key, straight into the settings struct of the library, then checks the struct once
 * (settings_checks.h) and throws its problem with check(). Unknown keys are not looked for.
 *
 * The as_*() functions check a value already found (an element of an array, for example); key names it in the
 * message.
 *
 * Nothing here is specific to a subdetector. The libraries do not include this header: they receive their settings
 * as structs.
 */

namespace sand::utils {

  /**
   * @brief The value at a dotted path of a configuration.
   * @param cfg   The configuration of the owner
   * @param owner The name of the owner, for the message
   * @param path  The dotted path of the key, e.g. "points.max_chi2"
   * @return The value
   * @throws std::invalid_argument if a group on the path is not an object, or the key is missing
   */
  inline const ufw::json& required(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    const ufw::json* node = &cfg;
    std::size_t begin     = 0;
    while (true) {
      auto const dot = path.find('.', begin);
      if (!node->is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be an object of keys, got {}.", owner,
                               begin == 0 ? std::string_view("the configuration") : path.substr(0, begin - 1),
                               node->dump()));
      }
      std::string const key(path.substr(begin, dot == std::string_view::npos ? dot : dot - begin));
      auto const it = node->find(key);
      if (it == node->end()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", owner, path));
      }
      node = &*it;
      if (dot == std::string_view::npos) {
        return *node;
      }
      begin = dot + 1;
    }
  }

  /**
   * @brief A value that must be a JSON number (integer or not).
   * @param v     The value
   * @param owner The name of the owner, for the message
   * @param key   The key of the value, for the message
   * @return The number
   * @throws std::invalid_argument if v is not a number
   */
  inline double as_number(const ufw::json& v, std::string_view owner, std::string_view key) {
    if (!v.is_number()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a number, got {}.", owner, key, v.dump()));
    }
    return v.get<double>();
  }

  /**
   * @brief A value that must be a JSON integer within the range of T and of long long.
   *
   * 2.7, true, a negative value for an unsigned T and a value beyond the range are rejected, not converted.
   *
   * @tparam T    An integer type, not bool
   * @param v     The value
   * @param owner The name of the owner, for the message
   * @param key   The key of the value, for the message
   * @return The integer
   * @throws std::invalid_argument if v is not an integer in the range
   */
  template <typename T, typename = std::enable_if_t<std::is_integral_v<T> && !std::is_same_v<T, bool>>>
  T as_integer(const ufw::json& v, std::string_view owner, std::string_view key) {
    // The range of T within the range of long long: the JSON integers of nlohmann are std::int64_t or std::uint64_t
    constexpr long long lower = std::is_signed_v<T> ? std::numeric_limits<T>::min() : 0;
    constexpr long long upper = static_cast<unsigned long long>(std::numeric_limits<T>::max())
                                      > static_cast<unsigned long long>(std::numeric_limits<long long>::max())
                                  ? std::numeric_limits<long long>::max()
                                  : static_cast<long long>(std::numeric_limits<T>::max());
    bool valid                = false;
    if (v.is_number_unsigned()) {
      valid = v.get<std::uint64_t>() <= static_cast<std::uint64_t>(upper);
    } else if (v.is_number_integer()) {
      auto const i = v.get<std::int64_t>();
      valid        = i >= lower && i <= upper;
    }
    if (!valid) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: '{}' must be an integer in [{}, {}], got {}.", owner, key, lower, upper, v.dump()));
    }
    return static_cast<T>(v.get<std::int64_t>());
  }

  /**
   * @brief A value that must be true or false.
   * @throws std::invalid_argument if v is not a boolean
   */
  inline bool as_boolean(const ufw::json& v, std::string_view owner, std::string_view key) {
    if (!v.is_boolean()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be true or false, got {}.", owner, key, v.dump()));
    }
    return v.get<bool>();
  }

  /**
   * @brief A value that must be a string.
   * @throws std::invalid_argument if v is not a string
   */
  inline std::string as_text(const ufw::json& v, std::string_view owner, std::string_view key) {
    if (!v.is_string()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a string, got {}.", owner, key, v.dump()));
    }
    return v.get<std::string>();
  }

  /// The number at path of cfg (required(), then as_number())
  inline double number(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    return as_number(required(cfg, owner, path), owner, path);
  }

  /// The integer of type T at path of cfg (required(), then as_integer())
  template <typename T>
  T integer(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    return as_integer<T>(required(cfg, owner, path), owner, path);
  }

  /// The boolean at path of cfg (required(), then as_boolean())
  inline bool boolean(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    return as_boolean(required(cfg, owner, path), owner, path);
  }

  /// The string at path of cfg (required(), then as_text())
  inline std::string text(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    return as_text(required(cfg, owner, path), owner, path);
  }

  /**
   * @brief The array of numbers at path of cfg; it may be empty (the check of the settings decides).
   * @throws std::invalid_argument if the key is missing, or the value is not an array of numbers
   */
  inline std::vector<double> numbers(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    auto const& v = required(cfg, owner, path);
    bool valid    = v.is_array();
    for (auto const& x : v) {
      valid = valid && x.is_number();
    }
    if (!valid) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: '{}' must be an array of numbers, got {}.", owner, path, v.dump()));
    }
    std::vector<double> out;
    out.reserve(v.size());
    for (auto const& x : v) {
      out.push_back(x.get<double>());
    }
    return out;
  }

  /**
   * @brief The array of integers of type T at path of cfg (each as as_integer()); it may be empty.
   * @throws std::invalid_argument if the key is missing, the value is not an array, or an element is not an integer
   *         in the range of T
   */
  template <typename T>
  std::vector<T> integers(const ufw::json& cfg, std::string_view owner, std::string_view path) {
    auto const& v = required(cfg, owner, path);
    if (!v.is_array()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: '{}' must be an array of integers, got {}.", owner, path, v.dump()));
    }
    std::vector<T> out;
    out.reserve(v.size());
    for (std::size_t k = 0; k < v.size(); ++k) {
      out.push_back(as_integer<T>(v[k], owner, fmt::format("{}[{}]", path, k)));
    }
    return out;
  }

  /**
   * @brief The value of an enumeration named by the string at path of cfg.
   * @param cfg   The configuration of the owner
   * @param owner The name of the owner, for the message
   * @param path  The dotted path of the key
   * @param names The accepted strings, each with its value
   * @return The value of the string
   * @throws std::invalid_argument if the key is missing, or the value is not one of the strings
   */
  template <typename E>
  E choice(const ufw::json& cfg, std::string_view owner, std::string_view path,
           std::initializer_list<std::pair<std::string_view, E>> names) {
    auto const& v = required(cfg, owner, path);
    if (v.is_string()) {
      auto const& s = v.get_ref<const std::string&>();
      for (auto const& [name, value] : names) {
        if (s == name) {
          return value;
        }
      }
    }
    std::string list;
    for (auto const& [name, value] : names) {
      list += fmt::format("{}\"{}\"", list.empty() ? "" : ", ", name);
    }
    UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be one of {}, got {}.", owner, path, list, v.dump()));
  }

  /**
   * @brief Throw if a configuration has an unknown key, so that a misspelt key is not silently ignored.
   * @param cfg   The configuration of the owner
   * @param owner The name of the owner
   * @param known The keys of the owner
   * @throws std::invalid_argument naming the unknown key, or if the configuration is not an object
   */
  inline void known_keys(const ufw::json& cfg, std::string_view owner, std::initializer_list<std::string_view> known) {
    if (!cfg.is_object()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: the configuration must be an object, got {}.", owner, cfg.dump()));
    }
    for (auto const& item : cfg.items()) {
      if (std::find(known.begin(), known.end(), item.key()) == known.end()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: unknown key '{}'.", owner, item.key()));
      }
    }
  }

  /**
   * @brief Throw the problem of the settings of an owner, if any.
   * @param owner   The name of the owner
   * @param problem The result of the check of its settings (settings_checks.h)
   * @throws std::invalid_argument "<owner>: <problem>" if there is a problem
   */
  inline void check(std::string_view owner, const std::optional<std::string>& problem) {
    if (problem) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: {}", owner, *problem));
    }
  }

} // namespace sand::utils
