#define BOOST_TEST_MODULE tracker_ideal_tracks_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <processes/tracker/validation/ideal_tracks/tracker_ideal_tracks.hpp>

#include <ufw/config.hpp>

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The configuration of sand::tracker::tracker_ideal_tracks: a configuration is accepted, with an empty or a nonempty
// list of hypotheses; a missing key is rejected by ufw::json::at(), values out of range with std::invalid_argument
// with a message that names the module and the key. configure() needs no context.

namespace {

  /// The configuration of the test: the values of the studies of issue 180
  ufw::json scenario() {
    return ufw::json::parse(R"({
      "min_hits" : 10,
      "seed_smearing" : { "position" : 1.0, "slope" : 0.01, "qop_relative" : 0.1, "time" : 2.0 },
      "hypotheses" : [],
      "direction" : "truth_rule"
    })");
  }

  /// The message of the std::invalid_argument thrown by configure() with cfg; "" if nothing is thrown
  std::string error_of(const ufw::json& cfg) {
    try {
      sand::tracker::tracker_ideal_tracks p;
      p.configure(ufw::config(cfg));
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

} // namespace

BOOST_AUTO_TEST_CASE(valid_configurations) {
  BOOST_TEST(error_of(scenario()) == "");
  auto cfg          = scenario();
  cfg["hypotheses"] = {211, 2212, 13};
  cfg["direction"]  = "along";
  BOOST_TEST(error_of(cfg) == "");
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  auto cfg = scenario();
  cfg.erase("hypotheses");
  // The exception of ufw::json::at(), to which ufw adds the name of the task in a job
  auto const configure = [](const ufw::json& c) {
    sand::tracker::tracker_ideal_tracks p;
    p.configure(ufw::config(c));
  };
  BOOST_CHECK_THROW(configure(cfg), ufw::json::out_of_range);
  cfg = scenario();
  cfg["seed_smearing"].erase("time");
  BOOST_CHECK_THROW(configure(cfg), ufw::json::out_of_range);
}

BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  std::vector<std::pair<std::string, ufw::json>> const invalid = {{"/min_hits", 0},
                                                                  {"/min_hits", 2.5},
                                                                  {"/seed_smearing/position", 0.},
                                                                  {"/seed_smearing/slope", -0.01},
                                                                  {"/seed_smearing/qop_relative", 0.},
                                                                  {"/seed_smearing/time", "2"},
                                                                  {"/hypotheses", {11}},
                                                                  {"/hypotheses", {-11}},
                                                                  {"/hypotheses", {211, -211}},
                                                                  {"/hypotheses", {0}},
                                                                  {"/hypotheses", 211},
                                                                  {"/direction", "sideways"}};
  for (auto const& [path, bad] : invalid) {
    auto cfg                           = scenario();
    cfg[ufw::json::json_pointer(path)] = bad;
    auto const what                    = error_of(cfg);
    auto const key                     = path.substr(1, path.find('/', 1) - 1);
    BOOST_TEST_INFO(path << " = " << bad.dump() << ": " << what);
    BOOST_TEST(contains(what, "sand::tracker::tracker_ideal_tracks"));
    BOOST_TEST(contains(what, "'" + key));
  }
}

FIX_TEST_EXIT
