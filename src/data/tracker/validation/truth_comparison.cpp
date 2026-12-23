#include <validation/truth_comparison.hpp>

#include <common/utils/settings_checks.h>
#include <common/utils/settings_reader.h>

#include <ufw/utils.hpp>

#include <stdexcept>
#include <string_view>

namespace sand::tracker::validation {

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::validation::truth_comparison";

    /// The configuration, after a check that it is an object with known keys only
    const ufw::config& checked_keys(const ufw::config& cfg) {
      if (!cfg.is_object()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("The configuration of {} must be an object, got {}.", s_name,
                                                      cfg.dump()));
      }
      for (auto const& item : cfg.items()) {
        if (item.key() != "min_purity") {
          UFW_EXCEPT(std::invalid_argument, fmt::format("Unknown key '{}' in the configuration of {}.", item.key(),
                                                        s_name));
        }
      }
      return cfg;
    }

  } // namespace

  truth_comparison::truth_comparison(const ufw::config& cfg)
    : m_min_purity(su::number(checked_keys(cfg), s_name, "min_purity")) {
    su::check(s_name, su::number("min_purity", m_min_purity, 0., false, 1.));
    UFW_INFO("{}: min_purity {}.", s_name, m_min_purity);
  }

  void reject_moved_min_purity(const ufw::config& cfg, std::string_view owner) {
    if (cfg.is_object() && cfg.contains("min_purity")) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'min_purity' is a key of the global {} in \"globals\", not of the module.", owner,
                             s_name));
    }
  }

} // namespace sand::tracker::validation
