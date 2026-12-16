#define BOOST_TEST_MODULE tracker_seed_builder_config
#include <boost/test/included/unit_test.hpp>

#include <reference_config.hpp>
#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <seeding/seed_builder.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// The configuration of the global sand::tracker::seeding::seed_builder: the values of its reference configuration
// (config/tracker/seed_builder.json) are read into its settings, every key is required, and invalid values are rejected
// with std::invalid_argument. The construction needs a context with sand::geoinfo (the station layout).
// tracker_reference_configurations checks every key of every reference; this test checks the values read and the
// limits of the ranges.

namespace {

  using sand::test::with;
  using sand::tracker::seeding::seed_builder;

  /// The values of the reference
  ufw::json reference() { return sand::test::reference_values("seed_builder"); }

  /// The settings of a new seed_builder configured with cfg
  sand::tracker::seeding::pipeline_settings configure(const ufw::json& cfg) {
    sand::test::tracker_context();
    seed_builder const b{ufw::config(cfg)};
    return b.settings();
  }

  /// The reference with the key at path set to value is rejected
  bool rejected(const std::string& path, const ufw::json& value) {
    try {
      configure(with(reference(), path, value));
    } catch (const std::invalid_argument& e) {
      BOOST_TEST_MESSAGE(e.what());
      return true;
    }
    return false;
  }

} // namespace

BOOST_AUTO_TEST_CASE(reference_values_are_read) {
  auto const s = configure(reference());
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
  auto cfg     = reference();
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
  for (auto const& key : sand::test::reference_keys("seed_builder")) {
    BOOST_TEST_INFO(key);
    BOOST_CHECK_THROW(configure(sand::test::without(reference(), key)), std::invalid_argument);
  }
  BOOST_CHECK_THROW(configure(ufw::json::object()), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::array()), std::invalid_argument);
  BOOST_CHECK_THROW(configure(with(reference(), "points", 9.)), std::invalid_argument);
  BOOST_CHECK_THROW(configure(with(reference(), "covariance", ufw::json::array())), std::invalid_argument);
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

FIX_TEST_EXIT
