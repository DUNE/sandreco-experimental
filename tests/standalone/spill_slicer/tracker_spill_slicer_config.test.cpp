#define BOOST_TEST_MODULE tracker_spill_slicer_config
#include <boost/test/included/unit_test.hpp>

#include <reference_config.hpp>
#include <test_helpers.hpp>

#include <processes/tracker/spill_slicer/spill_slicer.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

// The configuration of sand::tracker::spill_slicer: its reference configuration (config/tracker/spill_slicer.json) and
// other valid values are accepted; a missing key and invalid values of margin and min_hits are rejected with
// std::invalid_argument. configure() needs no context.

namespace {

  /// Configure a new slicer with cfg
  void configure(const ufw::json& cfg) {
    sand::tracker::spill_slicer slicer;
    slicer.configure(ufw::config(cfg));
  }

} // namespace

BOOST_AUTO_TEST_CASE(valid_configurations) {
  BOOST_CHECK_NO_THROW(configure(sand::test::reference_values("spill_slicer")));
  BOOST_CHECK_NO_THROW(configure({{"margin", 10.0}, {"min_hits", 1}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 0.0}, {"min_hits", 1}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 25}, {"min_hits", 1}})); // an integer is a number
  BOOST_CHECK_NO_THROW(configure({{"margin", 10.0}, {"min_hits", 5}}));
}

BOOST_AUTO_TEST_CASE(configuration_must_be_an_object) {
  BOOST_CHECK_THROW(configure(ufw::json::array({10.0})), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json(10.0)), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  BOOST_CHECK_THROW(configure(ufw::json::object()), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"min_hits", 2}}), std::invalid_argument);
  BOOST_CHECK_THROW(configure({{"margin", 10.0}}), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(invalid_margin_is_rejected) {
  auto const check = [](const ufw::json& margin) {
    BOOST_CHECK_THROW(configure({{"margin", margin}, {"min_hits", 1}}), std::invalid_argument);
  };
  check(-1.0);
  check(-1e-300);
  check(std::numeric_limits<double>::quiet_NaN());
  check(std::numeric_limits<double>::infinity());
  check("10");
  check(true);
  check(nullptr);
  check(ufw::json::array({10.0}));
}

BOOST_AUTO_TEST_CASE(invalid_min_hits_is_rejected) {
  auto const check = [](const ufw::json& min_hits) {
    BOOST_CHECK_THROW(configure({{"margin", 10.0}, {"min_hits", min_hits}}), std::invalid_argument);
  };
  check(0);
  check(-1);
  check(2.5);
  check(2.0); // not an integer in JSON
  check("2");
  check(true);
  check(nullptr);
}

FIX_TEST_EXIT
