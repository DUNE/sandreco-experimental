#define BOOST_TEST_MODULE ideal_tracks_config
#include <boost/test/included/unit_test.hpp>

#include <common/version.h>

#include <test_helpers.hpp>

#include <processes/tracker/validation/ideal_tracks/ideal_tracks.hpp>

#include <particle_table/particle_table.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The configuration of sand::tracker::ideal_tracks: a configuration is accepted, with an empty or a nonempty
// list of hypotheses; a missing key, a value of the wrong type and values out of range are rejected with
// std::invalid_argument, with a message that names the module and the key. configure() checks the hypotheses against
// the particle table: it needs a context with the global sand::particle_table.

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

  /// The context of the test, made once: the global sand::particle_table (the table of ROOT, no extra table)
  void context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ctx.init(ufw::json{{"globals", {{"sand::particle_table", ufw::json::object()}}}, {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
  }

  /// The message of the std::invalid_argument thrown by configure() with cfg; "" if nothing is thrown
  std::string error_of(const ufw::json& cfg) {
    context();
    try {
      sand::tracker::ideal_tracks p;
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
  for (std::string const path :
       {"/min_hits", "/seed_smearing/position", "/seed_smearing/slope", "/seed_smearing/qop_relative",
        "/seed_smearing/time", "/hypotheses", "/direction", "/seed_smearing"}) {
    auto cfg       = scenario();
    auto const ptr = ufw::json::json_pointer(path);
    cfg[ptr.parent_pointer()].erase(ptr.back());
    std::string key = path.substr(1);
    std::replace(key.begin(), key.end(), '/', '.');
    auto const what = error_of(cfg);
    BOOST_TEST_INFO(path << ": " << what);
    BOOST_TEST(contains(what, "sand::tracker::ideal_tracks: missing required key '" + key));
  }
}

BOOST_AUTO_TEST_CASE(neutral_hypotheses_are_rejected) {
  for (int code : {2112, 22}) {
    auto cfg          = scenario();
    cfg["hypotheses"] = {211, code};
    auto const what   = error_of(cfg);
    BOOST_TEST_INFO(code << ": " << what);
    BOOST_TEST(contains(what, "sand::tracker::ideal_tracks: 'hypotheses' holds " + std::to_string(code)));
  }
}

BOOST_AUTO_TEST_CASE(unknown_hypotheses_are_rejected) {
  context();
  auto cfg          = scenario();
  cfg["hypotheses"] = {211, 123456789};
  sand::tracker::ideal_tracks process;
  BOOST_CHECK_THROW(process.configure(ufw::config(cfg)), sand::particle_table::unknown_pdg);
}

BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  std::vector<std::pair<std::string, ufw::json>> const invalid = {{"/min_hits", 0},
                                                                  {"/min_hits", 2.5},
                                                                  {"/min_hits", -1},
                                                                  {"/min_hits", true},
                                                                  {"/seed_smearing", 1.},
                                                                  {"/seed_smearing/position", 0.},
                                                                  {"/seed_smearing/slope", -0.01},
                                                                  {"/seed_smearing/qop_relative", 0.},
                                                                  {"/seed_smearing/time", "2"},
                                                                  {"/hypotheses", {11}},
                                                                  {"/hypotheses", {-11}},
                                                                  {"/hypotheses", {211, -211}},
                                                                  {"/hypotheses", {0}},
                                                                  {"/hypotheses", 211},
                                                                  {"/hypotheses", {211.5}},
                                                                  {"/hypotheses", {4294967507LL}},
                                                                  {"/direction", 1},
                                                                  {"/direction", "sideways"}};
  for (auto const& [path, bad] : invalid) {
    auto cfg                           = scenario();
    cfg[ufw::json::json_pointer(path)] = bad;
    auto const what                    = error_of(cfg);
    auto const key                     = path.substr(1, path.find('/', 1) - 1);
    BOOST_TEST_INFO(path << " = " << bad.dump() << ": " << what);
    BOOST_TEST(contains(what, "sand::tracker::ideal_tracks"));
    BOOST_TEST(contains(what, "'" + key));
  }
}

FIX_TEST_EXIT
