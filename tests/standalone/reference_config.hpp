#pragma once

// common/version.h must precede the ufw headers
#include <common/version.h>

#include <ufw/config.hpp>

#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

/**
 * @file reference_config.hpp
 * @brief Reading of the reference configurations of the tracker chain (config/tracker/<name>.json) in the standalone
 *        tests: the values of a reference as a configuration, the dotted paths of its keys, and copies of a
 *        configuration with one key removed or changed. The form of a reference is described in
 *        tools/config/reference_config.py and docs/tracker/configuration.md.
 *
 * SAND_REFERENCE_CONFIG_DIR is the absolute path of config/tracker, defined by add_test_with_libs().
 */

namespace sand::test {

  /// The reference configuration `name` (config/tracker/<name>.json), as written
  inline ufw::json reference(const std::string& name) {
    std::string const path = std::string(SAND_REFERENCE_CONFIG_DIR) + "/" + name + ".json";
    std::ifstream in(path);
    if (!in) {
      throw std::runtime_error("cannot open the reference configuration " + path);
    }
    return ufw::json::parse(in);
  }

  namespace detail {

    inline ufw::json values_of(const ufw::json& group) {
      ufw::json out = ufw::json::object();
      for (auto const& [k, v] : group.items()) {
        out[k] = v.contains("value") ? v.at("value") : values_of(v);
      }
      return out;
    }

    inline void paths_of(const ufw::json& group, const std::string& prefix, std::vector<std::string>& out) {
      for (auto const& [k, v] : group.items()) {
        if (v.contains("value")) {
          out.push_back(prefix + k);
        } else {
          paths_of(v, prefix + k + ".", out);
        }
      }
    }

    /// The object holding the last component of path, and that component
    inline std::pair<ufw::json*, std::string> parent_of(ufw::json& cfg, const std::string& path) {
      ufw::json* node   = &cfg;
      std::size_t begin = 0;
      for (std::size_t dot = path.find('.'); dot != std::string::npos; dot = path.find('.', begin)) {
        node  = &node->at(path.substr(begin, dot - begin));
        begin = dot + 1;
      }
      return {node, path.substr(begin)};
    }

  } // namespace detail

  /// The configuration of the reference `name`: its values, in the form of the job configuration
  inline ufw::json reference_values(const std::string& name) { return detail::values_of(reference(name).at("keys")); }

  /// The dotted paths of the keys of the reference `name` (groups excluded), in the order of the file
  inline std::vector<std::string> reference_keys(const std::string& name) {
    std::vector<std::string> out;
    detail::paths_of(reference(name).at("keys"), "", out);
    return out;
  }

  /// cfg without the key at the dotted path (the group that held it stays, possibly empty)
  inline ufw::json without(ufw::json cfg, const std::string& path) {
    auto [parent, key] = detail::parent_of(cfg, path);
    parent->erase(key);
    return cfg;
  }

  /// cfg with the key at the dotted path set to value
  inline ufw::json with(ufw::json cfg, const std::string& path, const ufw::json& value) {
    auto [parent, key] = detail::parent_of(cfg, path);
    (*parent)[key]     = value;
    return cfg;
  }

} // namespace sand::test
