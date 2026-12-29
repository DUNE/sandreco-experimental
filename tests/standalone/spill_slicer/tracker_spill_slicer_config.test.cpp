#define BOOST_TEST_MODULE tracker_spill_slicer_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <processes/tracker/spill_slicer/spill_slicer.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

// The configuration of sand::tracker::spill_slicer: valid values are accepted; a missing or unknown key, a value of the
// wrong type and invalid values of margin are rejected with std::invalid_argument, whose message names the module and
// the key. configure() needs no context.

namespace {

  /// Configure a new slicer with cfg
  void configure(const ufw::json& cfg) {
    sand::tracker::spill_slicer slicer;
    slicer.configure(ufw::config(cfg));
  }

  /// The message of the std::invalid_argument of the configuration cfg, empty if it is accepted
  std::string error_of(const ufw::json& cfg) {
    try {
      configure(cfg);
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

} // namespace

BOOST_AUTO_TEST_CASE(valid_configurations) {
  BOOST_CHECK_NO_THROW(configure({{"margin", 10.0}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 0.0}}));
  BOOST_CHECK_NO_THROW(configure({{"margin", 25}})); // an integer is a number
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  std::string const owner = "sand::tracker::spill_slicer: ";
  BOOST_TEST(contains(error_of(ufw::json::object()), owner + "missing required key 'margin'"));
}

BOOST_AUTO_TEST_CASE(unknown_keys_are_rejected) {
  // min_hits was a key of the slicer: a job that still has it stops instead of ignoring it
  BOOST_TEST(
      contains(error_of({{"margin", 10.0}, {"min_hits", 1}}), "sand::tracker::spill_slicer: unknown key 'min_hits'."));
}

BOOST_AUTO_TEST_CASE(messages_name_the_key) {
  std::string const owner = "sand::tracker::spill_slicer: ";
  BOOST_TEST(contains(error_of({{"margin", "10"}}), owner + "'margin' must be a number"));
  BOOST_TEST(contains(error_of({{"margin", -1.0}}), owner + "'margin' must be a finite number >= 0"));
}

BOOST_AUTO_TEST_CASE(invalid_margin_is_rejected) {
  auto const check = [](const ufw::json& margin) {
    BOOST_CHECK_THROW(configure({{"margin", margin}}), std::invalid_argument);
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

FIX_TEST_EXIT
