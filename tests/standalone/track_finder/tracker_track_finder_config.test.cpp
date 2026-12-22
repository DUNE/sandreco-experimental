#define BOOST_TEST_MODULE tracker_track_finder_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <processes/tracker/track_finder/tracker_track_finder.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

// The configuration of sand::tracker::tracker_track_finder: a missing key, a value of the wrong type and invalid values
// (min_wires 6 among them) are rejected with std::invalid_argument, whose message names the module and the key.
// configure() gets the global sand::tracker::seeding::seed_builder, so that its configuration errors stop the job at
// configuration: it needs the context of tracker_test_context.hpp.

namespace {

  /// The configuration of the test: the values of the framework test 414
  ufw::json scenario() {
    return ufw::json::parse(R"({
      "algorithm" : "road_daf", "direction" : "along", "road_sigmas" : 3.0, "road_time_tolerance" : 10.0,
      "max_missing_stations" : 2, "road_passes" : 2, "road_first_stations" : 6, "used_weight" : 0.5,
      "min_wires" : 7, "max_chi2_ndf" : 5.0, "max_used_fraction" : 0.2, "max_iterations" : 2,
      "allow_shared_hits" : false
    })");
  }

  /// cfg with the key set to value
  ufw::json with(ufw::json cfg, const std::string& key, const ufw::json& value) {
    cfg[key] = value;
    return cfg;
  }

  /// Configure a new track finder with cfg
  void configure(const ufw::json& cfg) {
    sand::test::tracker_context();
    sand::tracker::tracker_track_finder finder;
    finder.configure(ufw::config(cfg));
  }

  /// The message of the std::invalid_argument of the configuration cfg, empty if it is accepted
  std::string error_of(const ufw::json& cfg) {
    try {
      configure(cfg);
    } catch (const std::invalid_argument& e) {
      BOOST_TEST_MESSAGE(e.what());
      return e.what();
    }
    return {};
  }

  /// The configuration is rejected
  bool rejected(const ufw::json& cfg) { return !error_of(cfg).empty(); }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }
  bool rejected(const std::string& key, const ufw::json& value) { return rejected(with(scenario(), key, value)); }

} // namespace

BOOST_AUTO_TEST_CASE(each_key_missing_wrong_type_out_of_range) {
  struct key_case {
    const char* key;   ///< The key
    ufw::json wrong;   ///< A value of the wrong type
    ufw::json invalid; ///< A value of the right type out of the range (null for a boolean)
  };
  key_case const keys[] = {
      {"algorithm", 0, "ckf"},           {"direction", 0, "truth_rule"},    {"road_sigmas", "1", 0.},
      {"road_time_tolerance", "1", -1.}, {"max_missing_stations", "1", -1}, {"road_passes", "1", 0},
      {"road_first_stations", "1", -1},  {"used_weight", "1", 1.},          {"min_wires", "1", 6},
      {"max_chi2_ndf", "1", 0.},         {"max_used_fraction", "1", 1.5},   {"max_iterations", "1", 0},
      {"allow_shared_hits", 1, nullptr}};
  std::string const owner = "sand::tracker::tracker_track_finder: ";
  for (auto const& k : keys) {
    BOOST_TEST_CONTEXT(k.key) {
      auto cfg = scenario();
      cfg.erase(k.key);
      BOOST_TEST(contains(error_of(cfg), owner + "missing required key '" + k.key + "'"));
      auto const wrong = error_of(with(scenario(), k.key, k.wrong));
      BOOST_TEST(contains(wrong, owner + "'" + k.key + "'"));
      if (!k.invalid.is_null()) {
        BOOST_TEST(contains(error_of(with(scenario(), k.key, k.invalid)), owner + "'" + k.key + "'"));
      }
    }
  }
  BOOST_TEST(contains(error_of(ufw::json::object()), owner + "missing required key 'algorithm'"));
  BOOST_TEST(contains(error_of(ufw::json::array()), owner + "'the configuration' must be an object of keys"));
}

BOOST_AUTO_TEST_CASE(integers_are_not_converted) {
  // ufw::json::get() would read 7.5 as 7, true as 1 and -1 as a huge count
  BOOST_TEST(rejected("min_wires", 7.5));
  BOOST_TEST(rejected("min_wires", true));
  BOOST_TEST(rejected("min_wires", -1));
  BOOST_TEST(rejected("max_iterations", 4294967298LL));
  BOOST_TEST(rejected("road_passes", 2.0));
}

BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_TEST(rejected("algorithm", "ckf"));
  BOOST_TEST(rejected("algorithm", 0));
  BOOST_TEST(rejected("direction", "truth_rule"));
  BOOST_TEST(rejected("road_sigmas", 0.));
  BOOST_TEST(rejected("road_sigmas", inf));
  BOOST_TEST(rejected("road_time_tolerance", -1.));
  BOOST_TEST(rejected("road_time_tolerance", nan));
  BOOST_TEST(rejected("max_missing_stations", -1));
  BOOST_TEST(rejected("max_missing_stations", 1.5));
  BOOST_TEST(rejected("road_passes", 0));
  BOOST_TEST(rejected("road_first_stations", -1));
  // A limited first road needs a second one: one pass only with the whole tracker in the first road
  BOOST_TEST(rejected("road_passes", 1));
  BOOST_TEST(rejected(with(with(scenario(), "road_passes", 1), "road_first_stations", 1)));
  BOOST_TEST(!rejected(with(with(scenario(), "road_passes", 1), "road_first_stations", 0)));
  BOOST_TEST(rejected("used_weight", -0.1));
  BOOST_TEST(rejected("used_weight", 1.));
  BOOST_TEST(!rejected("used_weight", std::nextafter(1., 0.)));
  // min_wires: at least 6 parameters + 1, for ndf >= 1
  BOOST_TEST(rejected("min_wires", 6));
  BOOST_TEST(!rejected("min_wires", 7));
  BOOST_TEST(rejected("max_chi2_ndf", 0.));
  BOOST_TEST(rejected("max_used_fraction", -0.1));
  BOOST_TEST(rejected("max_used_fraction", 1.1));
  BOOST_TEST(!rejected("max_used_fraction", 0.));
  BOOST_TEST(rejected("max_iterations", 0));
  BOOST_TEST(rejected("allow_shared_hits", 1));
}

BOOST_AUTO_TEST_CASE(settings_not_set_fail_the_check) {
  // Settings start not set: the checks that the module runs on its configuration reject them, and accept the
  // configuration of the test
  BOOST_TEST(sand::tracker::finding::check(sand::tracker::finding::finder_config{}).has_value());
  BOOST_TEST(sand::tracker::finding::check(sand::tracker::finding::road_config{}).has_value());
  BOOST_TEST(error_of(scenario()).empty());
}

FIX_TEST_EXIT
