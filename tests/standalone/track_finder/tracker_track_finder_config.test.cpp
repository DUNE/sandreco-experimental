#define BOOST_TEST_MODULE tracker_track_finder_config
#include <boost/test/included/unit_test.hpp>

#include <processes/tracker/track_finder/tracker_track_finder.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// The configuration of sand::tracker::tracker_track_finder: the defaults, every key, and the rejection of unknown keys
// (the former group `seeding` among them) and invalid values (min_wires 6 among them), all with std::invalid_argument.
// configure() needs no context.

namespace {

  namespace kf = sand::tracker::kalman;

  /// The settings of a new track finder configured with cfg
  sand::tracker::tracker_track_finder::settings configure(const ufw::json& cfg) {
    sand::tracker::tracker_track_finder finder;
    finder.configure(ufw::config(cfg));
    return finder.configuration();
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
  BOOST_TEST(s.road.first_stations == 6);
  BOOST_TEST(s.used_weight == 0.5);
  BOOST_TEST(s.min_wires == 7u);
  BOOST_TEST(s.max_chi2_ndf == 5.);
  BOOST_TEST(s.max_used_fraction == 0.2);
  BOOST_TEST(s.max_iterations == 2);
  BOOST_TEST(!s.allow_shared_hits);
}

BOOST_AUTO_TEST_CASE(every_key) {
  ufw::json cfg;
  cfg["algorithm"]            = "road_daf";
  cfg["direction"]            = "against";
  cfg["road_sigmas"]          = 4.;
  cfg["road_time_tolerance"]  = 0.;
  cfg["max_missing_stations"] = 0;
  cfg["road_passes"]          = 3;
  cfg["road_first_stations"]  = 8;
  cfg["used_weight"]          = 0.;
  cfg["min_wires"]            = 12;
  cfg["max_chi2_ndf"]         = 2.5;
  cfg["max_used_fraction"]    = 1.;
  cfg["max_iterations"]       = 4;
  cfg["allow_shared_hits"]    = true;

  auto const s = configure(cfg);
  BOOST_TEST((s.direction == kf::fit_direction::against_motion));
  BOOST_TEST(s.road.sigmas == 4.);
  BOOST_TEST(s.road.time_tolerance == 0.);
  BOOST_TEST(s.road.max_missing_stations == 0);
  BOOST_TEST(s.road.passes == 3);
  BOOST_TEST(s.road.first_stations == 8);
  BOOST_TEST(s.used_weight == 0.);
  BOOST_TEST(s.min_wires == 12u);
  BOOST_TEST(s.max_chi2_ndf == 2.5);
  BOOST_TEST(s.max_used_fraction == 1.);
  BOOST_TEST(s.max_iterations == 4);
  BOOST_TEST(s.allow_shared_hits);
}

BOOST_AUTO_TEST_CASE(unknown_keys) {
  BOOST_CHECK_THROW(configure({{"margin", 10.}}), std::invalid_argument);
  // The seed settings are those of the global sand::tracker::seeding::seed_builder: the former group is unknown
  BOOST_CHECK_THROW(configure({{"seeding", ufw::json::object()}}), std::invalid_argument);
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
