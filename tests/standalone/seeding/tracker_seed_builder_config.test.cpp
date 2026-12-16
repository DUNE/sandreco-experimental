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
#include <vector>

// The configuration of the global sand::tracker::seeding::seed_builder: the values of a configuration are read into
// its settings, a missing key is an error, and invalid values (the limits of the ranges) are rejected with
// std::invalid_argument. The construction needs a context with sand::geoinfo (the station layout).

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

  /// The settings of a new seed_builder configured with cfg
  sand::tracker::seeding::pipeline_settings configure(const ufw::json& cfg) {
    sand::test::tracker_context();
    seed_builder const b{ufw::config(cfg)};
    return b.settings();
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

BOOST_AUTO_TEST_CASE(values_are_read) {
  auto const s = configure(scenario());
  BOOST_TEST(s.points.max_chi2 == 9.);
  BOOST_TEST(s.points.min_crossing == 0.05);
  BOOST_TEST(s.triplets.max_gap == 1);
  BOOST_TEST(s.triplets.max_slope == 2.);
  BOOST_TEST(s.triplets.max_line_chi2 == 9.);
  BOOST_TEST(s.bending_min_sin == 0.1);
  BOOST_TEST(s.fit.max_iterations == 10);
  BOOST_TEST(s.fit.convergence == 0.01);
  BOOST_TEST(s.fit.prior_position == 20.);
  BOOST_TEST(s.fit.prior_slope == 0.5);
  BOOST_TEST(s.fit.prior_qop == 0.01);
  BOOST_TEST((s.fit.start_offsets == std::vector<double>{0., -4., 4.}));
  BOOST_TEST(s.fit.ambiguity_chi2 == 4.);
  BOOST_TEST(s.min_wires == 7u);
  BOOST_TEST(s.max_chi2_ndf == 5.);
  BOOST_TEST(s.min_momentum == 20.);
  BOOST_TEST(s.window_tolerance == 10.);
  BOOST_TEST(s.unique_points);
  BOOST_TEST(s.sigma_x == 2.);
  BOOST_TEST(s.sigma_y == 0.2);
  BOOST_TEST(s.sigma_tx == 0.03);
  BOOST_TEST(s.sigma_ty == 0.01);
  BOOST_TEST(s.sigma_qop_relative == 0.5);
  BOOST_TEST(s.sigma_qop_min == 1e-4);
}

BOOST_AUTO_TEST_CASE(other_values_are_read) {
  auto cfg     = scenario();
  cfg          = with(cfg, "triplets.max_gap", 2);
  cfg          = with(cfg, "fit.start_offsets", {0., 3., -3., 6.});
  cfg          = with(cfg, "min_wires", 8);
  cfg          = with(cfg, "window_tolerance", 0.);
  cfg          = with(cfg, "unique_points", false);
  cfg          = with(cfg, "covariance.sigma_qop_min", 2e-4);
  auto const s = configure(cfg);
  BOOST_TEST(s.triplets.max_gap == 2);
  BOOST_TEST((s.fit.start_offsets == std::vector<double>{0., 3., -3., 6.}));
  BOOST_TEST(s.min_wires == 8u);
  BOOST_TEST(s.window_tolerance == 0.);
  BOOST_TEST(!s.unique_points);
  BOOST_TEST(s.sigma_qop_min == 2e-4);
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
  // min_wires: at least 6 parameters + 1, for ndf >= 1 in kalman::seed_quality()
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
  // Settings built in code start not set: the check of the library rejects them, as the builder its configuration
  BOOST_TEST(sand::tracker::seeding::check(sand::tracker::seeding::pipeline_settings{}).has_value());
  BOOST_TEST(!sand::tracker::seeding::check(configure(scenario())).has_value());
}

FIX_TEST_EXIT
