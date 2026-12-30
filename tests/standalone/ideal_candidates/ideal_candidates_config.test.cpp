#define BOOST_TEST_MODULE ideal_candidates_config
#include <boost/test/included/unit_test.hpp>

#include <common/version.h>

#include <test_helpers.hpp>

#include <processes/tracker/validation/ideal_candidates/ideal_candidates.hpp>

#include <ufw/config.hpp>

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The configuration of sand::tracker::ideal_candidates: valid values are accepted; a missing key and wrong values are
// rejected with std::invalid_argument, whose message names the module and the key.

namespace {

  ufw::json scenario() {
    return ufw::json::parse(R"({
      "min_hits" : 7,
      "smearing" : { "position" : 1.0, "slope" : 0.01, "qop_relative" : 0.1, "time" : 2.0 }
    })");
  }

  /// The message of the std::invalid_argument thrown by configure(); empty if the configuration is accepted
  std::string error_of(const ufw::json& cfg) {
    try {
      sand::tracker::ideal_candidates process;
      process.configure(ufw::config(cfg));
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& text, const std::string& what) { return text.find(what) != std::string::npos; }

} // namespace

BOOST_AUTO_TEST_CASE(valid_values_are_accepted) {
  BOOST_TEST(error_of(scenario()) == "");
  auto cfg        = scenario();
  cfg["min_hits"] = 1;
  BOOST_TEST(error_of(cfg) == "");
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  std::vector<std::pair<std::string, std::string>> const keys = {{"/min_hits", "min_hits"},
                                                                 {"/smearing", "smearing"},
                                                                 {"/smearing/position", "smearing.position"},
                                                                 {"/smearing/slope", "smearing.slope"},
                                                                 {"/smearing/qop_relative", "smearing.qop_relative"},
                                                                 {"/smearing/time", "smearing.time"}};
  for (auto const& [path, key] : keys) {
    auto cfg           = scenario();
    auto const pointer = ufw::json::json_pointer(path);
    cfg[pointer.parent_pointer()].erase(pointer.back());
    auto const error = error_of(cfg);
    BOOST_TEST_INFO(path << ": " << error);
    BOOST_TEST(contains(error, "sand::tracker::ideal_candidates: missing required key '" + key));
  }
}

BOOST_AUTO_TEST_CASE(wrong_values_are_rejected) {
  std::vector<std::pair<std::string, ufw::json>> const wrong = {{"/min_hits", 0},
                                                                {"/min_hits", -1},
                                                                {"/min_hits", 7.5},
                                                                {"/smearing", 1.},
                                                                {"/smearing/position", 0.},
                                                                {"/smearing/slope", -0.01},
                                                                {"/smearing/qop_relative", 0.},
                                                                {"/smearing/time", 0.},
                                                                {"/smearing/time", "2"}};
  for (auto const& [path, value] : wrong) {
    auto cfg                           = scenario();
    cfg[ufw::json::json_pointer(path)] = value;
    auto const error                   = error_of(cfg);
    auto const key                     = path.substr(1, path.find('/', 1) - 1);
    BOOST_TEST_INFO(path << " = " << value.dump() << ": " << error);
    BOOST_TEST(contains(error, "sand::tracker::ideal_candidates"));
    BOOST_TEST(contains(error, "'" + key));
  }
}

FIX_TEST_EXIT
