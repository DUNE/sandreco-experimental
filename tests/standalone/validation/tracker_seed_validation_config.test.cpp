#define BOOST_TEST_MODULE tracker_seed_validation_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "truth_comparison_context.hpp"

#include <seed_validation.hpp>

#include <ufw/config.hpp>

#include <filesystem>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

// The configuration of sand::tracker::seed_validation: a configuration is accepted (its files are opened at
// configuration, here in a temporary directory); a missing key, a value of the wrong type and values out of range are
// rejected with std::invalid_argument, with a message that names the module and the key, before any file is opened.
// The module gets the global truth_comparison (min_purity, the registry of the paths) from the context of
// truth_comparison_context.hpp, made before the first test case.

namespace {

  namespace fs = std::filesystem;

  /// Makes the context of the global truth_comparison before the test cases
  struct validation_context {
    validation_context() { sand::test::truth_comparison_context(); }
  };

  /// A directory for the outputs of the module
  fs::path output_dir() {
    static fs::path const dir = [] {
      auto d = fs::temp_directory_path() / ("tracker_seed_validation_config_" + std::to_string(::getpid()));
      fs::create_directories(d);
      return d;
    }();
    return dir;
  }

  /// The configuration of the test: the cuts of the studies of issues 181 to 190
  ufw::json scenario() {
    auto cfg      = ufw::json::parse(R"({
      "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
      "label" : "test"
    })");
    cfg["output"] = {{"root", (output_dir() / "seeds.root").string()},
                     {"summary", (output_dir() / "seeds.json").string()}};
    return cfg;
  }

  /// The message of the std::invalid_argument thrown by configure() with cfg; "" if nothing is thrown
  std::string error_of(const ufw::json& cfg) {
    try {
      sand::tracker::seed_validation p;
      p.configure(ufw::config(cfg));
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

} // namespace

BOOST_TEST_GLOBAL_FIXTURE(validation_context);

BOOST_AUTO_TEST_CASE(valid_configuration) { BOOST_TEST(error_of(scenario()) == ""); }

// min_purity is a key of the global truth_comparison: in the module it is refused, saying where it goes
BOOST_AUTO_TEST_CASE(min_purity_is_a_key_of_the_global) {
  auto cfg          = scenario();
  cfg["min_purity"] = 0.5;
  auto const what   = error_of(cfg);
  BOOST_TEST_INFO(what);
  BOOST_TEST(contains(what, "sand::tracker::seed_validation: 'min_purity' is a key of the global "
                            "sand::tracker::validation::truth_comparison"));
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  for (std::string const path : {"/reconstructable/min_hits", "/reconstructable/min_stations_with_digits", "/label",
                                 "/output/root", "/output/summary", "/output"}) {
    auto cfg       = scenario();
    auto const ptr = ufw::json::json_pointer(path);
    cfg[ptr.parent_pointer()].erase(ptr.back());
    auto const what = error_of(cfg);
    // The dotted key, or its first part for a group removed whole
    std::string key =
        path.substr(1, path.find('/', 1) == std::string::npos ? std::string::npos : path.find('/', 1) - 1);
    BOOST_TEST_INFO(path << ": " << what);
    BOOST_TEST(contains(what, "sand::tracker::seed_validation: missing required key '" + key));
  }
}

BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  std::vector<std::pair<std::string, ufw::json>> const invalid = {{"/reconstructable/min_hits", 0},
                                                                  {"/reconstructable/min_hits", -1},
                                                                  {"/reconstructable/min_hits", true},
                                                                  {"/reconstructable/min_stations_with_digits", 0},
                                                                  {"/reconstructable/min_stations_with_digits", 1.5},
                                                                  {"/label", 1},
                                                                  {"/output/root", nullptr}};
  for (auto const& [path, bad] : invalid) {
    auto cfg                           = scenario();
    cfg[ufw::json::json_pointer(path)] = bad;
    auto const what                    = error_of(cfg);
    auto const key                     = path.substr(1, path.find('/', 1) - 1);
    BOOST_TEST_INFO(path << " = " << bad.dump() << ": " << what);
    BOOST_TEST(contains(what, "sand::tracker::seed_validation"));
    BOOST_TEST(contains(what, "'" + key));
  }
}

FIX_TEST_EXIT
