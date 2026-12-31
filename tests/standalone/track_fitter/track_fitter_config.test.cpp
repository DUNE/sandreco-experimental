#define BOOST_TEST_MODULE track_fitter_config
#include <boost/test/included/unit_test.hpp>

#include <common/version.h>

#include <test_helpers.hpp>

#include <processes/tracker/track_fitter/track_fitter.hpp>

#include <ufw/config.hpp>

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The configuration of sand::tracker::track_fitter: valid values are accepted; a missing key, an unknown key and wrong
// values are rejected with std::invalid_argument, whose message names the module and the key.

namespace {

  ufw::json scenario() {
    return ufw::json::parse(R"({
      "temperatures" : [81.0, 81.0, 9.0, 4.0, 1.0, 1.0], "chi2_cut" : 9.0, "max_iterations" : 10,
      "convergence_threshold" : 0.001, "prior_scale" : 10000.0
    })");
  }

  /// The message of the std::invalid_argument thrown by configure(); empty if the configuration is accepted
  std::string error_of(const ufw::json& cfg) {
    try {
      sand::tracker::track_fitter process;
      process.configure(ufw::config(cfg));
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool names(const std::string& error, const std::string& key) {
    return error.find("sand::tracker::track_fitter") != std::string::npos && error.find("'" + key) != std::string::npos;
  }

} // namespace

BOOST_AUTO_TEST_CASE(valid_values_are_accepted) {
  BOOST_TEST(error_of(scenario()) == "");
  auto cfg              = scenario();
  cfg["temperatures"]   = {1.};
  cfg["max_iterations"] = 0;
  cfg["prior_scale"]    = 1.;
  BOOST_TEST(error_of(cfg) == "");
}

BOOST_AUTO_TEST_CASE(missing_and_unknown_keys_are_rejected) {
  auto const all_keys = scenario();
  for (auto const& item : all_keys.items()) {
    auto cfg = scenario();
    cfg.erase(item.key());
    BOOST_TEST_INFO(item.key() << ": " << error_of(cfg));
    BOOST_TEST(names(error_of(cfg), item.key()));
  }
  auto cfg          = scenario();
  cfg["min_weight"] = 0.001;
  BOOST_TEST_INFO(error_of(cfg));
  BOOST_TEST(names(error_of(cfg), "min_weight"));
}

BOOST_AUTO_TEST_CASE(wrong_values_are_rejected) {
  std::vector<std::pair<std::string, ufw::json>> const wrong = {{"temperatures", ufw::json::array()},
                                                                {"temperatures", {81., 0.}},
                                                                {"temperatures", 81.},
                                                                {"chi2_cut", 0.},
                                                                {"chi2_cut", "9"},
                                                                {"max_iterations", -1},
                                                                {"max_iterations", 1.5},
                                                                {"convergence_threshold", 0.},
                                                                {"prior_scale", 0.5}};
  for (auto const& [key, value] : wrong) {
    auto cfg = scenario();
    cfg[key] = value;
    BOOST_TEST_INFO(key << " = " << value.dump() << ": " << error_of(cfg));
    BOOST_TEST(names(error_of(cfg), key));
  }
}

FIX_TEST_EXIT
