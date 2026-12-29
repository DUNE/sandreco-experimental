#define BOOST_TEST_MODULE seed_finder_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <seed_finder.hpp>

#include <ufw/config.hpp>

#include <limits>
#include <stdexcept>
#include <string>

// The configuration of sand::tracker::seed_finder: a missing, unknown or wrong key is an error that names it.

namespace {

  const ufw::json s_reference = {{"time_tolerance", 10.}, {"max_point_chi2", 9.}, {"max_gap", 1},
                                 {"max_slope", 2.},       {"max_line_chi2", 9.},  {"prior_qop", 0.01},
                                 {"ambiguity_chi2", 4.},  {"min_momentum", 20.},  {"max_chi2_ndf", 5.}};

  /// The message of the error of a configuration, empty if it is accepted
  std::string error_of(const ufw::json& cfg) {
    sand::tracker::seed_finder finder;
    try {
      finder.configure(ufw::config(cfg));
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  void check_error(const ufw::json& cfg, const std::string& expected) {
    auto const error = error_of(cfg);
    BOOST_CHECK_MESSAGE(error.find("sand::tracker::seed_finder: " + expected) != std::string::npos,
                        cfg.dump() << " gives '" << error << "', expected '" << expected << "'");
  }

} // namespace

BOOST_AUTO_TEST_CASE(reference_configuration) { BOOST_TEST(error_of(s_reference) == ""); }

BOOST_AUTO_TEST_CASE(every_key_is_required) {
  for (auto const& item : s_reference.items()) {
    auto cfg = s_reference;
    cfg.erase(item.key());
    check_error(cfg, "missing required key '" + item.key() + "'");
  }
}

BOOST_AUTO_TEST_CASE(wrong_values) {
  for (auto const& item : s_reference.items()) {
    for (auto const& wrong : {ufw::json("1"), ufw::json(true), ufw::json(nullptr), ufw::json(-1),
                              ufw::json(std::numeric_limits<double>::quiet_NaN())}) {
      auto cfg        = s_reference;
      cfg[item.key()] = wrong;
      check_error(cfg, "'" + item.key() + "' must be");
    }
  }
  auto fraction       = s_reference;
  fraction["max_gap"] = 1.5;
  check_error(fraction, "'max_gap' must be an integer");
}

BOOST_AUTO_TEST_CASE(limits_of_the_ranges) {
  for (auto const* key :
       {"max_point_chi2", "max_slope", "max_line_chi2", "prior_qop", "min_momentum", "max_chi2_ndf"}) {
    auto cfg = s_reference;
    cfg[key] = 0.;
    check_error(cfg, "'" + std::string(key) + "' must be a finite number > 0");
  }
  auto zero              = s_reference;
  zero["time_tolerance"] = 0.;
  zero["ambiguity_chi2"] = 0.;
  zero["max_gap"]        = 0;
  BOOST_TEST(error_of(zero) == "");
}

BOOST_AUTO_TEST_CASE(unknown_key) {
  auto cfg         = s_reference;
  cfg["min_wires"] = 7;
  check_error(cfg, "unknown key 'min_wires'");
}

FIX_TEST_EXIT
