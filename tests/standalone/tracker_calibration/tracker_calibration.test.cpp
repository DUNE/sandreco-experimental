#define BOOST_TEST_MODULE tracker_calibration
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <tracker_calibration/tracker_calibration.hpp>

#include <ufw/config.hpp>

#include <limits>
#include <stdexcept>
#include <string>

// The global sand::tracker::tracker_calibration on the wires of the test geometry.

using sand::tracker::tracker_calibration;

namespace {
  const sand::geoinfo::tracker_info& tracker() {
    return sand::test::tracker_context().instance<sand::geoinfo>().tracker();
  }

  ufw::json valid_config() {
    return {{"drift_velocity", 0.04}, {"wire_velocity", 180.}, {"time_resolution", 2.5}, {"t0", -12.}};
  }

  /// The message of the configuration error with a key set to a value, empty if there is none
  std::string error_with(const std::string& key, const ufw::json& value) {
    auto cfg = valid_config();
    cfg[key] = value;
    try {
      tracker_calibration const c{ufw::config(cfg)};
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }
} // namespace

BOOST_AUTO_TEST_CASE(every_wire_has_the_configured_constants) {
  auto const& stations = tracker().stations();
  tracker_calibration const calibration{ufw::config(valid_config())};
  std::size_t wires = 0;
  for (auto const& station : stations) {
    for (auto const& cell : station->cells) {
      auto const& c = calibration.at(cell->sense_wire());
      BOOST_REQUIRE_EQUAL(c.drift_velocity, 0.04);
      BOOST_REQUIRE_EQUAL(c.wire_velocity, 180.);
      BOOST_REQUIRE_EQUAL(c.time_resolution, 2.5);
      BOOST_REQUIRE_EQUAL(c.t0, -12.);
      ++wires;
    }
  }
  BOOST_CHECK_EQUAL(wires, tracker().wire_count());
}

BOOST_AUTO_TEST_CASE(each_wire_has_its_own_row) {
  auto const& cells = tracker().stations().front()->cells;
  tracker_calibration const calibration{ufw::config(valid_config())};
  BOOST_CHECK_EQUAL(&calibration.at(cells[1]->sense_wire()) - &calibration.at(cells[0]->sense_wire()), 1);
}

BOOST_AUTO_TEST_CASE(wire_of_no_station) {
  tracker();
  tracker_calibration const calibration{ufw::config(valid_config())};
  sand::geoinfo::tracker_info::wire const other = tracker().stations().front()->cells.front()->sense_wire();
  BOOST_CHECK_THROW(calibration.at(other), std::out_of_range);
}

BOOST_AUTO_TEST_CASE(wrong_values) {
  tracker();
  for (std::string const key : {"drift_velocity", "wire_velocity", "time_resolution"}) {
    for (double const value : {0., -1.}) {
      BOOST_CHECK_NE(error_with(key, value).find("'" + key + "' must be a finite number > 0"), std::string::npos);
    }
  }
  for (std::string const key : {"drift_velocity", "wire_velocity", "time_resolution", "t0"}) {
    BOOST_CHECK_NE(error_with(key, std::numeric_limits<double>::infinity()).find("'" + key + "'"), std::string::npos);
    BOOST_CHECK_NE(error_with(key, "1").find("'" + key + "'"), std::string::npos);
  }
  BOOST_CHECK_NE(error_with("drift_vel", 0.).find("unknown key 'drift_vel'"), std::string::npos);
  auto missing = valid_config();
  missing.erase("t0");
  BOOST_CHECK_THROW(tracker_calibration(ufw::config(missing)), std::invalid_argument);
}

FIX_TEST_EXIT
