#define BOOST_TEST_MODULE tracker_seed_finder_config
#include <boost/test/included/unit_test.hpp>

#include <processes/tracker/seed_finder/seed_finder.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>

#include <limits>
#include <vector>

// The configuration of sand::tracker::seed_finder: the defaults, every key, and the rejection of unknown keys, of
// groups that are not objects and of invalid values. configure() needs no context.

namespace {

  /// The settings of a new seed finder configured with cfg
  sand::tracker::seed_finder::settings configure(const ufw::json& cfg) {
    sand::tracker::seed_finder finder;
    finder.configure(ufw::config(cfg));
    return finder.configuration();
  }

} // namespace

BOOST_AUTO_TEST_CASE(defaults) {
  auto const s = configure(ufw::json::object());
  BOOST_TEST(s.points.max_chi2 == 9.);
  BOOST_TEST(s.points.min_crossing == 0.05);
  BOOST_TEST(s.triplets.max_gap == 1);
  BOOST_TEST(s.triplets.max_slope == 2.);
  BOOST_TEST(s.triplets.max_line_chi2 == 9.);
  BOOST_TEST(s.fit.max_iterations == 10);
  BOOST_TEST(s.fit.convergence == 0.01);
  BOOST_TEST(s.fit.prior_position == 20.);
  BOOST_TEST(s.fit.prior_slope == 0.5);
  BOOST_TEST(s.fit.prior_qop == 0.01);
  BOOST_TEST((s.fit.start_offsets == std::vector<double>{0., -4., 4.}));
  BOOST_TEST(s.fit.ambiguity_chi2 == 4.);
  BOOST_TEST(s.min_wires == 7u);
  BOOST_TEST(s.max_chi2_ndf == 10.);
  BOOST_TEST(s.min_momentum == 20.);
  BOOST_TEST(s.window_tolerance == 10.);
  BOOST_TEST(s.unique_points);
  BOOST_TEST(s.sigma_position == 5.);
  BOOST_TEST(s.sigma_slope == 0.1);
  BOOST_TEST(s.sigma_qop_relative == 0.5);
  BOOST_TEST(s.sigma_qop_min == 1e-4);
}

BOOST_AUTO_TEST_CASE(every_key) {
  ufw::json const cfg = {{"points", {{"max_chi2", 4.}, {"min_crossing", 0.08}}},
                         {"triplets", {{"max_gap", 0}, {"max_slope", 1.5}, {"max_line_chi2", 16.}}},
                         {"fit",
                          {{"max_iterations", 20},
                           {"convergence", 0.001},
                           {"prior_position", 10.},
                           {"prior_slope", 0.2},
                           {"prior_qop", 0.02},
                           {"start_offsets", {0., 3., -3., 6.}},
                           {"ambiguity_chi2", 1.}}},
                         {"min_wires", 8},
                         {"max_chi2_ndf", 5.},
                         {"min_momentum", 50.},
                         {"window_tolerance", 0.},
                         {"unique_points", false},
                         {"covariance", {{"position", 1.}, {"slope", 0.02}, {"qop_relative", 0.3}, {"qop_min", 2e-4}}}};
  auto const s        = configure(cfg);
  BOOST_TEST(s.points.max_chi2 == 4.);
  BOOST_TEST(s.points.min_crossing == 0.08);
  BOOST_TEST(s.triplets.max_gap == 0);
  BOOST_TEST(s.triplets.max_slope == 1.5);
  BOOST_TEST(s.triplets.max_line_chi2 == 16.);
  BOOST_TEST(s.fit.max_iterations == 20);
  BOOST_TEST(s.fit.convergence == 0.001);
  BOOST_TEST(s.fit.prior_position == 10.);
  BOOST_TEST(s.fit.prior_slope == 0.2);
  BOOST_TEST(s.fit.prior_qop == 0.02);
  BOOST_TEST((s.fit.start_offsets == std::vector<double>{0., 3., -3., 6.}));
  BOOST_TEST(s.fit.ambiguity_chi2 == 1.);
  BOOST_TEST(s.min_wires == 8u);
  BOOST_TEST(s.max_chi2_ndf == 5.);
  BOOST_TEST(s.min_momentum == 50.);
  BOOST_TEST(s.window_tolerance == 0.);
  BOOST_TEST(!s.unique_points);
  BOOST_TEST(s.sigma_position == 1.);
  BOOST_TEST(s.sigma_slope == 0.02);
  BOOST_TEST(s.sigma_qop_relative == 0.3);
  BOOST_TEST(s.sigma_qop_min == 2e-4);
}

BOOST_AUTO_TEST_CASE(unknown_keys_and_groups_that_are_not_objects) {
  BOOST_CHECK_THROW(configure({{"margin", 10.}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"points", {{"max_chi", 9.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"triplets", {{"gap", 1}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"iterations", 10}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"covariance", {{"time", 1.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"points", 9.}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"covariance", ufw::json::array()}}), ufw::exception);
  BOOST_CHECK_THROW(configure(ufw::json::array()), ufw::exception);
}

BOOST_AUTO_TEST_CASE(invalid_values) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_CHECK_THROW(configure({{"points", {{"max_chi2", 0.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"points", {{"max_chi2", nan}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"points", {{"min_crossing", 1.5}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"points", {{"min_crossing", "0.05"}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_gap", 2}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_gap", 1.0}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_slope", -1.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"triplets", {{"max_line_chi2", inf}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"max_iterations", 0}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"convergence", 0.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"prior_qop", -0.01}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", ufw::json::array()}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", 4.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", {0., "4"}}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"start_offsets", {0., inf}}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"fit", {{"ambiguity_chi2", -1.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"min_wires", 5}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"max_chi2_ndf", 0.}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"min_momentum", 0.}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"window_tolerance", -1.}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"unique_points", 1}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"covariance", {{"position", 0.}}}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"covariance", {{"qop_min", nan}}}}), ufw::exception);
}

FIX_TEST_EXIT
