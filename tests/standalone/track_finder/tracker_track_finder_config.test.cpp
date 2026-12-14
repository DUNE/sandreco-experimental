#define BOOST_TEST_MODULE tracker_track_finder_config
#include <boost/test/included/unit_test.hpp>

#include <processes/tracker/seed_finder/seed_finder.hpp>
#include <processes/tracker/track_finder/tracker_track_finder.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// The configuration of sand::tracker::tracker_track_finder: the defaults, every key, the group `seeding` read as the
// configuration of the seed finder, and the rejection of unknown keys and invalid values (min_wires 6 among them), all
// with std::invalid_argument. configure() needs no context.

namespace {

  namespace kf = sand::tracker::kalman;

  /// The settings of a new track finder configured with cfg
  sand::tracker::tracker_track_finder::settings configure(const ufw::json& cfg) {
    sand::tracker::tracker_track_finder finder;
    finder.configure(ufw::config(cfg));
    return finder.configuration();
  }

  /// Whether two sets of seeding settings are equal, member by member
  bool same(const sand::tracker::seeding::pipeline_settings& a, const sand::tracker::seeding::pipeline_settings& b) {
    return a.points.max_chi2 == b.points.max_chi2 && a.points.min_crossing == b.points.min_crossing
        && a.triplets.max_slope == b.triplets.max_slope && a.triplets.max_line_chi2 == b.triplets.max_line_chi2
        && a.triplets.max_gap == b.triplets.max_gap && a.bending_min_sin == b.bending_min_sin
        && a.fit.max_iterations == b.fit.max_iterations && a.fit.convergence == b.fit.convergence
        && a.fit.prior_position == b.fit.prior_position && a.fit.prior_slope == b.fit.prior_slope
        && a.fit.prior_qop == b.fit.prior_qop && a.fit.start_offsets == b.fit.start_offsets
        && a.fit.ambiguity_chi2 == b.fit.ambiguity_chi2 && a.min_wires == b.min_wires
        && a.max_chi2_ndf == b.max_chi2_ndf && a.min_momentum == b.min_momentum
        && a.window_tolerance == b.window_tolerance && a.unique_points == b.unique_points && a.sigma_x == b.sigma_x
        && a.sigma_y == b.sigma_y && a.sigma_tx == b.sigma_tx && a.sigma_ty == b.sigma_ty
        && a.sigma_qop_relative == b.sigma_qop_relative && a.sigma_qop_min == b.sigma_qop_min;
  }

} // namespace

BOOST_AUTO_TEST_CASE(defaults) {
  auto const s = configure(ufw::json::object());
  BOOST_TEST((s.algorithm == sand::tracker::tracker_track_finder::algorithm_kind::road_daf));
  BOOST_TEST((s.direction == kf::fit_direction::along_motion));
  BOOST_TEST(s.road.sigmas == 3.);
  BOOST_TEST(s.road.time_tolerance == 10.);
  BOOST_TEST(s.road.max_missing_stations == 2);
  BOOST_TEST(s.road.passes == 2);
  BOOST_TEST(s.road.first_stations == 4);
  BOOST_TEST(s.used_weight == 0.5);
  BOOST_TEST(s.min_wires == 7u);
  BOOST_TEST(s.max_chi2_ndf == 5.);
  BOOST_TEST(s.max_used_fraction == 0.5);
  BOOST_TEST(s.max_iterations == 2);
  BOOST_TEST(!s.allow_shared_hits);
  BOOST_TEST(same(s.seeding, sand::tracker::seeding::pipeline_settings{}));
}

BOOST_AUTO_TEST_CASE(every_key) {
  ufw::json cfg;
  cfg["algorithm"]            = "road_daf";
  cfg["direction"]            = "against";
  cfg["road_sigmas"]          = 4.;
  cfg["road_time_tolerance"]  = 0.;
  cfg["max_missing_stations"] = 0;
  cfg["road_passes"]          = 3;
  cfg["road_first_stations"]  = 6;
  cfg["used_weight"]          = 0.;
  cfg["min_wires"]            = 12;
  cfg["max_chi2_ndf"]         = 2.5;
  cfg["max_used_fraction"]    = 1.;
  cfg["max_iterations"]       = 4;
  cfg["allow_shared_hits"]    = true;
  cfg["seeding"]              = {{"max_chi2_ndf", 10.}, {"covariance", {{"sigma_ty", 0.02}}}};

  auto const s = configure(cfg);
  BOOST_TEST((s.direction == kf::fit_direction::against_motion));
  BOOST_TEST(s.road.sigmas == 4.);
  BOOST_TEST(s.road.time_tolerance == 0.);
  BOOST_TEST(s.road.max_missing_stations == 0);
  BOOST_TEST(s.road.passes == 3);
  BOOST_TEST(s.road.first_stations == 6);
  BOOST_TEST(s.used_weight == 0.);
  BOOST_TEST(s.min_wires == 12u);
  BOOST_TEST(s.max_chi2_ndf == 2.5);
  BOOST_TEST(s.max_used_fraction == 1.);
  BOOST_TEST(s.max_iterations == 4);
  BOOST_TEST(s.allow_shared_hits);
  BOOST_TEST(s.seeding.max_chi2_ndf == 10.);
  BOOST_TEST(s.seeding.sigma_ty == 0.02);
  // The other keys keep the defaults of the seed finder
  BOOST_TEST(s.seeding.sigma_x == 2.);
  BOOST_TEST(s.seeding.sigma_y == 0.2);
  BOOST_TEST(s.seeding.sigma_tx == 0.03);
}

BOOST_AUTO_TEST_CASE(seeding_group_is_read_as_the_seed_finder) {
  // The same block gives the same settings to the seed finder and to the reseeding of the track finder
  ufw::json const block = {{"points", {{"max_chi2", 4.}, {"min_crossing", 0.08}}},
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
  sand::tracker::seed_finder seeder;
  seeder.configure(ufw::config(block));
  auto const s = configure({{"seeding", block}});
  BOOST_TEST(same(s.seeding, seeder.configuration()));
  BOOST_TEST(!same(s.seeding, sand::tracker::seeding::pipeline_settings{}));
  // And its errors: an unknown key or a value out of range in the group
  BOOST_CHECK_THROW(configure({{"seeding", {{"margin", 1.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"seeding", {{"min_wires", 6}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"seeding", {{"covariance", {{"sigma_position", 1.}}}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"seeding", {{"covariance", {{"sigma_y", 0.}}}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"seeding", 1.}}), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(unknown_keys) {
  BOOST_CHECK_THROW(configure({{"margin", 10.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road", {{"sigmas", 3.}}}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"max_missing_station", 2}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::array()), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(invalid_values) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_CHECK_THROW(configure({{"algorithm", "ckf"}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"algorithm", 0}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"direction", "truth_rule"}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_sigmas", 0.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_sigmas", inf}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_time_tolerance", -1.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_time_tolerance", nan}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"max_missing_stations", -1}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"max_missing_stations", 1.5}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_passes", 0}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_first_stations", -1}}), std::invalid_argument);
  // A limited first road needs a second one: one pass only with the whole tracker in the first road
  BOOST_CHECK_THROW(configure({{"road_passes", 1}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"road_passes", 1}, {"road_first_stations", 1}}), std::invalid_argument);
  BOOST_CHECK_NO_THROW(configure({{"road_passes", 1}, {"road_first_stations", 0}}));
  BOOST_CHECK_THROW(configure({{"used_weight", -0.1}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"used_weight", 1.}}), std::invalid_argument);
  BOOST_CHECK_NO_THROW(configure({{"used_weight", std::nextafter(1., 0.)}}));
  // min_wires: at least 6 parameters + 1, for ndf >= 1
  BOOST_CHECK_THROW(configure({{"min_wires", 6}}), std::invalid_argument);
  BOOST_CHECK_NO_THROW(configure({{"min_wires", 7}}));
  BOOST_CHECK_THROW(configure({{"max_chi2_ndf", 0.}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"max_used_fraction", -0.1}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"max_used_fraction", 1.1}}), std::invalid_argument);
  BOOST_CHECK_NO_THROW(configure({{"max_used_fraction", 0.}}));
  BOOST_CHECK_THROW(configure({{"max_iterations", 0}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"allow_shared_hits", 1}}), std::invalid_argument);
}

FIX_TEST_EXIT
