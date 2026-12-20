#define BOOST_TEST_MODULE tracker_seed_builder_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <seeding/seed_builder.hpp>

#include <ufw/config.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

// The configuration of the global sand::tracker::seeding::seed_builder: valid configurations are accepted, a missing
// key is an error, and invalid values (the limits of the ranges) are rejected with std::invalid_argument. The values
// read are checked by the seeds of the framework tests 412 and 413. The construction needs a context with
// sand::geoinfo (the tracker and the field).

namespace {

  using sand::tracker::seeding::seed_builder;

  /// The configuration of the test: that of the context of tracker_test_context.hpp
  ufw::json scenario() { return sand::test::tracker_seed_builder_config(); }

  /// The JSON pointer of a dotted path ("points.max_chi2" -> "/points/max_chi2")
  ufw::json::json_pointer pointer(std::string path) {
    std::replace(path.begin(), path.end(), '.', '/');
    return ufw::json::json_pointer("/" + path);
  }

  /// cfg with the key at the dotted path set to value
  ufw::json with(ufw::json cfg, const std::string& path, const ufw::json& value) {
    cfg[pointer(path)] = value;
    return cfg;
  }

  /// cfg without the key at the dotted path
  ufw::json without(ufw::json cfg, const std::string& path) {
    auto const ptr = pointer(path);
    cfg[ptr.parent_pointer()].erase(ptr.back());
    return cfg;
  }

  /// A new seed_builder configured with cfg; it throws if the configuration is rejected
  void configure(const ufw::json& cfg) {
    sand::test::tracker_context();
    seed_builder const b{ufw::config(cfg)};
  }

  /// The scenario with the key at path set to value is rejected
  bool rejected(const std::string& path, const ufw::json& value) {
    try {
      configure(with(scenario(), path, value));
    } catch (const std::invalid_argument& e) {
      BOOST_TEST_MESSAGE(e.what());
      return true;
    }
    return false;
  }

} // namespace

BOOST_AUTO_TEST_CASE(scenario_is_accepted) { BOOST_CHECK_NO_THROW(configure(scenario())); }

BOOST_AUTO_TEST_CASE(other_values_are_accepted) {
  auto cfg = scenario();
  cfg      = with(cfg, "triplets.max_gap", 2);
  cfg      = with(cfg, "fit.start_offsets", {0., 3., -3., 6.});
  cfg      = with(cfg, "min_wires", 8);
  cfg      = with(cfg, "window_tolerance", 0.);
  cfg      = with(cfg, "unique_points", false);
  cfg      = with(cfg, "covariance.sigma_qop_min", 2e-4);
  BOOST_CHECK_NO_THROW(configure(cfg));
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  BOOST_CHECK_THROW(configure(without(scenario(), "points.max_chi2")), std::invalid_argument);
  BOOST_CHECK_THROW(configure(without(scenario(), "covariance")), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::object()), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::array()), std::invalid_argument);
  BOOST_CHECK_THROW(configure(with(scenario(), "points", 9.)), std::invalid_argument);
  BOOST_CHECK_THROW(configure(with(scenario(), "covariance", ufw::json::array())), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_TEST(rejected("points.max_chi2", 0.));
  BOOST_TEST(rejected("points.max_chi2", nan));
  BOOST_TEST(rejected("points.min_crossing", 1.5));
  BOOST_TEST(rejected("points.min_crossing", "0.05"));
  BOOST_TEST(rejected("triplets.max_gap", -1));
  BOOST_TEST(rejected("triplets.max_gap", 1.0));
  BOOST_TEST(rejected("triplets.max_slope", -1.));
  BOOST_TEST(rejected("triplets.max_line_chi2", inf));
  BOOST_TEST(rejected("bending_frame.min_sin", 0.));
  BOOST_TEST(rejected("bending_frame.min_sin", std::nextafter(1., 2.)));
  BOOST_TEST(!rejected("bending_frame.min_sin", 1.));
  BOOST_TEST(rejected("fit.max_iterations", 0));
  // An integer key must fit in an int
  BOOST_TEST(rejected("fit.max_iterations", 1LL + std::numeric_limits<int>::max()));
  BOOST_TEST(rejected("fit.convergence", 0.));
  BOOST_TEST(rejected("fit.prior_qop", -0.01));
  BOOST_TEST(rejected("fit.start_offsets", ufw::json::array()));
  BOOST_TEST(rejected("fit.start_offsets", 4.));
  BOOST_TEST(rejected("fit.start_offsets", {0., "4"}));
  BOOST_TEST(rejected("fit.start_offsets", {0., inf}));
  BOOST_TEST(rejected("fit.ambiguity_chi2", -1.));
  // min_wires: at least 6 parameters + 1, for ndf >= 1 in seeding::seed_quality()
  BOOST_TEST(rejected("min_wires", 6));
  BOOST_TEST(!rejected("min_wires", 7));
  BOOST_TEST(rejected("max_chi2_ndf", 0.));
  BOOST_TEST(rejected("min_momentum", 0.));
  BOOST_TEST(rejected("window_tolerance", -1.));
  BOOST_TEST(rejected("unique_points", 1));
  for (std::string const key : {"sigma_x", "sigma_y", "sigma_tx", "sigma_ty"}) {
    BOOST_TEST_INFO(key);
    BOOST_TEST(rejected("covariance." + key, 0.));
    BOOST_TEST(rejected("covariance." + key, -0.1));
    BOOST_TEST(rejected("covariance." + key, nan));
    BOOST_TEST(rejected("covariance." + key, inf));
    BOOST_TEST(rejected("covariance." + key, "1"));
  }
  BOOST_TEST(rejected("covariance.sigma_qop_relative", inf));
  BOOST_TEST(rejected("covariance.sigma_qop_min", nan));
}

BOOST_AUTO_TEST_CASE(settings_not_set_fail_the_check) {
  // Settings start not set: the check that the builder runs on its configuration rejects them
  BOOST_TEST(sand::tracker::seeding::triplets::check(sand::tracker::seeding::triplets::triplet_settings{}).has_value());
}

FIX_TEST_EXIT
