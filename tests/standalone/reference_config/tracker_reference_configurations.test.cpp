#define BOOST_TEST_MODULE tracker_reference_configurations
#include <boost/test/included/unit_test.hpp>

#include <reference_config.hpp>
#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <processes/tracker/ideal_tracks/tracker_ideal_tracks.hpp>
#include <processes/tracker/seed_finder/seed_finder.hpp>
#include <processes/tracker/spill_slicer/spill_slicer.hpp>
#include <processes/tracker/track_finder/tracker_track_finder.hpp>
#include <processes/tracker/validation/seeds/seed_validation.hpp>
#include <processes/tracker/validation/tracker_validation.hpp>
#include <seeding/seed_builder.hpp>

#include <ufw/config.hpp>

#include <filesystem>
#include <unistd.h>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The reference configurations of the tracker chain (config/tracker): their form, and that each one has exactly the
// keys its module (or global) reads. With every key required and no defaults in the code:
// - the values of the reference configure the module: it reads no key that the reference does not have;
// - the reference without any one of its keys is rejected, with a message that names the module and the key: the
//   module reads every key of the reference;
// - a value of the wrong type for any key, and an out-of-range value for the keys that have a range, are rejected with
//   a message that names the module and the key.
// The errors are std::invalid_argument.

namespace {

  namespace fs = std::filesystem;

  /// A module (or the global) and the reference configuration of its keys
  struct module_case {
    std::string reference;                                  ///< Name of the reference, config/tracker/<name>.json
    std::string type;                                       ///< The type, as in the job configuration
    std::string section;                                    ///< "run" or "globals"
    std::function<void(const ufw::json&)> configure;        ///< Configure a new instance with a configuration
    std::vector<std::pair<std::string, ufw::json>> invalid; ///< Out-of-range values: key and value
  };

  /// A directory for the outputs of the validation modules, which open their files at configuration
  fs::path output_dir() {
    static fs::path const dir = [] {
      auto d = fs::temp_directory_path() / ("tracker_reference_configurations_" + std::to_string(::getpid()));
      fs::create_directories(d);
      return d;
    }();
    return dir;
  }

  /// cfg with its output paths, if it has them, moved to output_dir()
  ufw::json in_output_dir(ufw::json cfg, const std::string& stem) {
    if (cfg.contains("output") && cfg.at("output").is_object()) {
      for (auto const* key : {"root", "summary"}) {
        if (cfg.at("output").contains(key) && cfg.at("output").at(key).is_string()) {
          cfg["output"][key] = (output_dir() / (stem + "." + key)).string();
        }
      }
    }
    return cfg;
  }

  template <typename Process>
  std::function<void(const ufw::json&)> process_configure() {
    return [](const ufw::json& cfg) {
      Process p;
      p.configure(ufw::config(cfg));
    };
  }

  const std::vector<module_case>& cases() {
    static std::vector<module_case> const all = {
        {"spill_slicer",
         "sand::tracker::spill_slicer",
         "run",
         process_configure<sand::tracker::spill_slicer>(),
         {{"margin", -1.}, {"min_hits", 0}}},
        {"seed_builder",
         "sand::tracker::seeding::seed_builder",
         "globals",
         [](const ufw::json& cfg) {
           sand::test::tracker_context();
           sand::tracker::seeding::seed_builder const b{ufw::config(cfg)};
         },
         {{"points.max_chi2", 0.},
          {"points.min_crossing", 1.5},
          {"triplets.max_gap", -1},
          {"triplets.max_slope", 0.},
          {"triplets.max_line_chi2", -9.},
          {"bending_frame.min_sin", 0.},
          {"fit.max_iterations", 0},
          {"fit.convergence", 0.},
          {"fit.prior_position", 0.},
          {"fit.prior_slope", 0.},
          {"fit.prior_qop", 0.},
          {"fit.start_offsets", ufw::json::array()},
          {"fit.ambiguity_chi2", -1.},
          {"min_wires", 6},
          {"max_chi2_ndf", 0.},
          {"min_momentum", 0.},
          {"window_tolerance", -1.},
          {"covariance.sigma_x", 0.},
          {"covariance.sigma_y", 0.},
          {"covariance.sigma_tx", 0.},
          {"covariance.sigma_ty", 0.},
          {"covariance.sigma_qop_relative", 0.},
          {"covariance.sigma_qop_min", 0.}}},
        {"seed_finder",
         "sand::tracker::seed_finder",
         "run",
         [](const ufw::json& cfg) {
           sand::test::tracker_context();
           process_configure<sand::tracker::seed_finder>()(cfg);
         },
         {}},
        {"tracker_track_finder",
         "sand::tracker::tracker_track_finder",
         "run",
         [](const ufw::json& cfg) {
           sand::test::tracker_context();
           process_configure<sand::tracker::tracker_track_finder>()(cfg);
         },
         {{"algorithm", "ckf"},
          {"direction", "truth_rule"},
          {"road_sigmas", 0.},
          {"road_time_tolerance", -1.},
          {"max_missing_stations", -1},
          {"road_passes", 0},
          {"road_first_stations", -1},
          {"used_weight", 1.},
          {"min_wires", 6},
          {"max_chi2_ndf", 0.},
          {"max_used_fraction", 1.5},
          {"max_iterations", 0}}},
        {"tracker_ideal_tracks",
         "sand::tracker::tracker_ideal_tracks",
         "run",
         process_configure<sand::tracker::tracker_ideal_tracks>(),
         {{"min_hits", 0},
          {"seed_smearing.position", 0.},
          {"seed_smearing.slope", -0.01},
          {"seed_smearing.qop_relative", 0.},
          {"seed_smearing.time", 0.},
          {"hypotheses", {11}},
          {"direction", "sideways"}}},
        {"tracker_validation",
         "sand::tracker::tracker_validation",
         "run",
         [](const ufw::json& cfg) {
           process_configure<sand::tracker::tracker_validation>()(in_output_dir(cfg, "tracker_validation"));
         },
         {{"min_purity", 0.},
          {"reconstructable.min_hits", 0},
          {"reconstructable.min_stations_with_digits", 0},
          {"electrons.photon_threshold", -1.},
          {"binning.momentum", {0, 0., 4000.}},
          {"binning.theta", {36, 1., 0.}},
          {"binning.dp_over_p", {200, -0.5}},
          {"binning.pull", {100, 10., 10.}},
          {"binning.chi2_ndf", {-1, 0., 10.}},
          {"binning.purity", {20.5, 0., 1.}},
          {"binning.radiated_fraction", {10, 0., -1.}}}},
        {"seed_validation",
         "sand::tracker::seed_validation",
         "run",
         [](const ufw::json& cfg) {
           process_configure<sand::tracker::seed_validation>()(in_output_dir(cfg, "seed_validation"));
         },
         {{"min_purity", 1.5}, {"reconstructable.min_hits", 0}, {"reconstructable.min_stations_with_digits", 0}}},
    };
    return all;
  }

  /// The message of the std::invalid_argument thrown by configuring with cfg; "" if nothing is thrown. Another
  /// exception type fails the test.
  std::string error_of(const module_case& m, const ufw::json& cfg) {
    try {
      m.configure(cfg);
    } catch (const std::invalid_argument& e) {
      return e.what();
    } catch (const std::exception& e) {
      BOOST_ERROR(m.type << ": an exception other than std::invalid_argument: " << e.what());
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

  /// A value of another type than v: a number for a string, a string otherwise
  ufw::json other_type(const ufw::json& v) { return v.is_string() ? ufw::json(1) : ufw::json("not a value"); }

} // namespace

// The form of each reference: type and section of its module, every key with a value, a unit and a justification
BOOST_AUTO_TEST_CASE(form) {
  for (auto const& m : cases()) {
    auto const ref = sand::test::reference(m.reference);
    BOOST_TEST(ref.size() == 3u);
    BOOST_TEST(ref.at("type").get<std::string>() == m.type);
    BOOST_TEST(ref.at("section").get<std::string>() == m.section);
    std::function<void(const ufw::json&, const std::string&)> check = [&](const ufw::json& group,
                                                                          const std::string& prefix) {
      BOOST_TEST_REQUIRE(group.is_object());
      for (auto const& [k, v] : group.items()) {
        BOOST_TEST_REQUIRE(v.is_object());
        if (!v.contains("value")) {
          BOOST_TEST_MESSAGE(m.reference << ": group " << prefix + k);
          BOOST_TEST(!v.empty());
          check(v, prefix + k + ".");
          continue;
        }
        BOOST_TEST_INFO(m.reference << ": key " << prefix + k);
        BOOST_TEST(v.size() == 3u);
        BOOST_TEST(v.at("unit").is_string());
        auto const& j = v.at("justification");
        BOOST_TEST_REQUIRE(j.is_array());
        BOOST_TEST(!j.empty());
        for (auto const& line : j) {
          BOOST_TEST((line.is_string() && !line.get<std::string>().empty()));
        }
      }
    };
    check(ref.at("keys"), "");
  }
}

// The values of each reference configure its module
BOOST_AUTO_TEST_CASE(reference_is_accepted) {
  for (auto const& m : cases()) {
    BOOST_TEST_INFO(m.reference);
    BOOST_TEST(error_of(m, sand::test::reference_values(m.reference)) == "");
  }
}

// Without any one key the configuration is rejected, with a message that names the module and the key
BOOST_AUTO_TEST_CASE(every_key_is_required) {
  for (auto const& m : cases()) {
    auto const values = sand::test::reference_values(m.reference);
    for (auto const& key : sand::test::reference_keys(m.reference)) {
      auto const what = error_of(m, sand::test::without(values, key));
      BOOST_TEST_INFO(m.reference << ": without '" << key << "': " << what);
      BOOST_TEST(contains(what, m.type));
      BOOST_TEST(contains(what, "missing required key '" + key + "'"));
    }
  }
}

// A value of the wrong type, and an out-of-range value, are rejected with a message that names the module and the key
BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  for (auto const& m : cases()) {
    auto const values = sand::test::reference_values(m.reference);
    for (auto const& key : sand::test::reference_keys(m.reference)) {
      auto value = values;
      // The value at key, through its groups
      std::string rest = key;
      for (auto dot = rest.find('.'); dot != std::string::npos; dot = rest.find('.')) {
        value = value.at(rest.substr(0, dot));
        rest  = rest.substr(dot + 1);
      }
      auto const what = error_of(m, sand::test::with(values, key, other_type(value.at(rest))));
      BOOST_TEST_INFO(m.reference << ": '" << key << "' of the wrong type: " << what);
      BOOST_TEST(contains(what, m.type));
      BOOST_TEST(contains(what, "'" + key + "'"));
    }
    for (auto const& [key, bad] : m.invalid) {
      auto const what = error_of(m, sand::test::with(values, key, bad));
      BOOST_TEST_INFO(m.reference << ": '" << key << "' = " << bad.dump() << ": " << what);
      BOOST_TEST(contains(what, m.type));
      BOOST_TEST(contains(what, "'" + key + "'"));
    }
  }
}

FIX_TEST_EXIT
