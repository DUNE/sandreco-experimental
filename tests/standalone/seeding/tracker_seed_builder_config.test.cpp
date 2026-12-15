#define BOOST_TEST_MODULE tracker_seed_builder_config
#include <boost/test/included/unit_test.hpp>

#include <seeding/seed_pipeline.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// The configuration of the seed building (the global sand::tracker::seeding::seed_builder), read by
// seeding::parse_settings(): the defaults, every key, and the rejection of unknown keys, of groups that are not objects
// and of invalid values, all with std::invalid_argument. Reading the settings needs no context.

namespace {

  /// The settings read from cfg
  sand::tracker::seeding::pipeline_settings configure(const ufw::json& cfg) {
    return sand::tracker::seeding::parse_settings(cfg, "sand::tracker::seeding::seed_builder");
  }

} // namespace

BOOST_AUTO_TEST_CASE(defaults) {
  auto const s = configure(ufw::json::object());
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

BOOST_AUTO_TEST_CASE(every_key) {
  ufw::json const cfg = {{"points", {{"max_chi2", 4.}, {"min_crossing", 0.08}}},
                         {"triplets", {{"max_gap", 2}, {"max_slope", 1.5}, {"max_line_chi2", 16.}}},
                         {"bending_frame", {{"min_sin", 0.5}}},
                         {"fit",
                          {{"max_iterations", 20},
                           {"convergence", 0.001},
                           {"prior_position", 10.},
                           {"prior_slope", 0.2},
                           {"prior_qop", 0.02},
                           {"start_offsets", {0., 3., -3., 6.}},
                           {"ambiguity_chi2", 1.}}},
                         {"min_wires", 8},
                         {"max_chi2_ndf", 7.},
                         {"min_momentum", 50.},
                         {"window_tolerance", 0.},
                         {"unique_points", false},
                         {"covariance",
                          {{"sigma_x", 1.},
                           {"sigma_y", 0.5},
                           {"sigma_tx", 0.02},
                           {"sigma_ty", 0.005},
                           {"sigma_qop_relative", 0.3},
                           {"sigma_qop_min", 2e-4}}}};
  auto const s        = configure(cfg);
  BOOST_TEST(s.points.max_chi2 == 4.);
  BOOST_TEST(s.points.min_crossing == 0.08);
  BOOST_TEST(s.triplets.max_gap == 2);
  BOOST_TEST(s.triplets.max_slope == 1.5);
  BOOST_TEST(s.triplets.max_line_chi2 == 16.);
  BOOST_TEST(s.bending_min_sin == 0.5);
  BOOST_TEST(s.fit.max_iterations == 20);
  BOOST_TEST(s.fit.convergence == 0.001);
  BOOST_TEST(s.fit.prior_position == 10.);
  BOOST_TEST(s.fit.prior_slope == 0.2);
  BOOST_TEST(s.fit.prior_qop == 0.02);
  BOOST_TEST((s.fit.start_offsets == std::vector<double>{0., 3., -3., 6.}));
  BOOST_TEST(s.fit.ambiguity_chi2 == 1.);
  BOOST_TEST(s.min_wires == 8u);
  BOOST_TEST(s.max_chi2_ndf == 7.);
  BOOST_TEST(s.min_momentum == 50.);
  BOOST_TEST(s.window_tolerance == 0.);
  BOOST_TEST(!s.unique_points);
  BOOST_TEST(s.sigma_x == 1.);
  BOOST_TEST(s.sigma_y == 0.5);
  BOOST_TEST(s.sigma_tx == 0.02);
  BOOST_TEST(s.sigma_ty == 0.005);
  BOOST_TEST(s.sigma_qop_relative == 0.3);
  BOOST_TEST(s.sigma_qop_min == 2e-4);
}

BOOST_AUTO_TEST_CASE(unknown_keys_and_groups_that_are_not_objects) {
  BOOST_CHECK_THROW(configure({{"margin", 10.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"points", {{"max_chi", 9.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"triplets", {{"gap", 1}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"iterations", 10}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"covariance", {{"time", 1.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"covariance", {{"position", 1.}}}}), std::invalid_argument); // the key is sigma_x
  // The keys of one sigma for x and y and one for tx and ty were replaced by one key per coordinate (issue 190)
  BOOST_CHECK_THROW(configure({{"covariance", {{"sigma_position", 1.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"covariance", {{"sigma_slope", 0.02}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"bending_frame", {{"sin", 0.1}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"points", 9.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"covariance", ufw::json::array()}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::array()), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(invalid_values) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_CHECK_THROW(configure({{"points", {{"max_chi2", 0.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"points", {{"max_chi2", nan}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"points", {{"min_crossing", 1.5}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"points", {{"min_crossing", "0.05"}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_gap", -1}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_gap", 1.0}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_slope", -1.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_line_chi2", inf}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"bending_frame", {{"min_sin", 0.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"bending_frame", {{"min_sin", std::nextafter(1., 2.)}}}}), std::invalid_argument);
  BOOST_CHECK_NO_THROW(configure({{"bending_frame", {{"min_sin", 1.}}}}));
  BOOST_CHECK_THROW(configure({{"fit", {{"max_iterations", 0}}}}), std::invalid_argument);
  // An integer key must fit in an int
  BOOST_CHECK_THROW(configure({{"fit", {{"max_iterations", 1LL + std::numeric_limits<int>::max()}}}}),
                    std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"convergence", 0.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"prior_qop", -0.01}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", ufw::json::array()}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", 4.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", {0., "4"}}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", {0., inf}}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"fit", {{"ambiguity_chi2", -1.}}}}), std::invalid_argument);
  // min_wires: at least 6 parameters + 1, for ndf >= 1 in kalman::seed_quality()
  BOOST_CHECK_THROW(configure({{"min_wires", 6}}), std::invalid_argument);
  BOOST_CHECK_NO_THROW(configure({{"min_wires", 7}}));
  BOOST_CHECK_THROW(configure({{"max_chi2_ndf", 0.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"min_momentum", 0.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"window_tolerance", -1.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"unique_points", 1}}), std::invalid_argument);
  for (auto const* key : {"sigma_x", "sigma_y", "sigma_tx", "sigma_ty"}) {
    BOOST_CHECK_THROW(configure({{"covariance", {{key, 0.}}}}), std::invalid_argument);
    BOOST_CHECK_THROW(configure({{"covariance", {{key, -0.1}}}}), std::invalid_argument);
    BOOST_CHECK_THROW(configure({{"covariance", {{key, nan}}}}), std::invalid_argument);
    BOOST_CHECK_THROW(configure({{"covariance", {{key, inf}}}}), std::invalid_argument);
    BOOST_CHECK_THROW(configure({{"covariance", {{key, "1"}}}}), std::invalid_argument);
  }
  BOOST_CHECK_THROW(configure({{"covariance", {{"sigma_qop_relative", inf}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"covariance", {{"sigma_qop_min", nan}}}}), std::invalid_argument);
}

FIX_TEST_EXIT
