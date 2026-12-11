#define BOOST_TEST_MODULE tracker_spill_slicer_config
#include <boost/test/included/unit_test.hpp>

#include <processes/tracker/spill_slicer/spill_slicer.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>

// The configuration of sand::tracker::spill_slicer: the accepted forms, and the rejection of unknown keys, of a
// missing margin and of invalid values of margin and min_hits. configure() needs no context.

namespace {

  /// Configure a new slicer with cfg
  void configure(const ufw::json& cfg) {
    sand::tracker::spill_slicer slicer;
    slicer.configure(ufw::config(cfg));
  }

} // namespace

BOOST_AUTO_TEST_CASE(valid_configurations) {
  BOOST_CHECK_NO_THROW(configure({{"margin", 10.0}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 0.0}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 25}})); // an integer is a number
  BOOST_CHECK_NO_THROW(configure({{"margin", 10.0}, {"min_hits", 1}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 10.0}, {"min_hits", 5}}));
}

BOOST_AUTO_TEST_CASE(unknown_keys_are_rejected) {
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"magin", 10.0}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hit", 2}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"print_output", true}}), ufw::exception);
}

BOOST_AUTO_TEST_CASE(configuration_must_be_an_object) {
  BOOST_CHECK_THROW(configure(ufw::json::array({10.0})), ufw::exception);
  BOOST_CHECK_THROW(configure(ufw::json(10.0)), ufw::exception);
}

BOOST_AUTO_TEST_CASE(missing_margin_is_rejected) {
  BOOST_CHECK_THROW(configure(ufw::json::object()), ufw::exception);
  BOOST_CHECK_THROW(configure({{"min_hits", 2}}), ufw::exception);
}

BOOST_AUTO_TEST_CASE(invalid_margin_is_rejected) {
  BOOST_CHECK_THROW(configure({{"margin", -1.0}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", -1e-300}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", std::numeric_limits<double>::quiet_NaN()}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", std::numeric_limits<double>::infinity()}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", "10"}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", true}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", nullptr}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", ufw::json::array({10.0})}}), ufw::exception);
}

BOOST_AUTO_TEST_CASE(invalid_min_hits_is_rejected) {
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", 0}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", -1}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", 2.5}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", 2.0}}), ufw::exception); // not an integer in JSON
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", "2"}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", true}}), ufw::exception);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", nullptr}}), ufw::exception);
}

FIX_TEST_EXIT
