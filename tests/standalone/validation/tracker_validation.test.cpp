#define BOOST_TEST_MODULE tracker_validation
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "truth_comparison_context.hpp"

#include <energy_loss.hpp>
#include <seed_validation.hpp>
#include <tracker_validation.hpp>

#include <TFile.h>
#include <TTree.h>

#include <ufw/config.hpp>

#include <spdlog/sinks/ostream_sink.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The module sand::tracker::tracker_validation without events and without truth: the configuration (rejected values and
// missing keys, std::invalid_argument naming the key), the files of a job without events, one output file per instance
// (also against the seed validation, which shares the registry of the paths) and a write failure at the end. The
// definitions are checked by tracker_validation_library; the module, with the truth of a real sample, by the framework
// test 509_tracker_validation. The modules get the global truth_comparison (min_purity, the registry of the paths) from
// the context of truth_comparison_context.hpp, made before the first test case. The energy a true particle loses
// (energy_loss.hpp, a file of the module) on constructed photons and momenta.

namespace {

  /// Makes the context of the global truth_comparison before the test cases
  struct validation_context {
    validation_context() { sand::test::truth_comparison_context(); }
  };

  /// The configuration of the test (the cuts of the studies of issues 181 to 190) with patch applied as a JSON merge
  /// patch: a value replaces the one of the test, null removes the key
  ufw::json scenario_with(const ufw::json& patch) {
    auto cfg = ufw::json::parse(R"({
      "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
      "electrons" : { "photon_threshold" : 10.0 },
      "genie" : false,
      "label" : "",
      "output" : { "root" : "tracker_validation.root", "summary" : "tracker_validation.json" },
      "binning" : { "momentum" : [40, 0.0, 4000.0], "theta" : [36, 0.0, 3.141592653589793],
                    "dp_over_p" : [200, -0.5, 0.5], "pull" : [100, -10.0, 10.0], "chi2_ndf" : [100, 0.0, 10.0],
                    "purity" : [20, 0.0, 1.0001], "radiated_fraction" : [10, 0.0, 1.0] }
    })");
    cfg.merge_patch(patch);
    return cfg;
  }

  /// The message of the std::invalid_argument thrown by configure() with the patched configuration; "" if nothing is
  /// thrown
  std::string error_of(const char* patch) {
    try {
      sand::tracker::tracker_validation p;
      p.configure(ufw::config(scenario_with(ufw::json::parse(patch))));
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

} // namespace

BOOST_TEST_GLOBAL_FIXTURE(validation_context);

BOOST_AUTO_TEST_CASE(configuration_errors) {
  // Every invalid configuration stops at configure, before any file is opened (the configuration of the test with
  // one value changed or removed): std::invalid_argument, with a message that names the module and the key. A value
  // out of range or of the wrong type
  struct bad {
    const char* patch;
    const char* key;
  };
  bad const invalid[] = {
      {R"({"reconstructable": {"min_hits": 0}})", "'reconstructable.min_hits'"},
      {R"({"reconstructable": {"min_hits": -1}})", "'reconstructable.min_hits'"},
      {R"({"reconstructable": {"min_stations_with_digits": 1.5}})", "'reconstructable.min_stations_with_digits'"},
      {R"({"electrons": {"photon_threshold": -1}})", "'electrons.photon_threshold'"},
      {R"({"electrons": {"photon_threshold": "1"}})", "'electrons.photon_threshold'"},
      {R"({"genie": 1})", "'genie'"},
      {R"({"label": 3})", "'label'"},
      {R"({"output": {"root": 1}})", "'output.root'"},
      {R"({"output": {"root": ""}})", "'output.root'"},
      {R"({"binning": {"momentum": [0, 0, 1]}})", "'binning.momentum'"},
      {R"({"binning": {"momentum": [10, 1, 1]}})", "'binning.momentum'"},
      {R"({"binning": {"momentum": [10.5, 0, 1]}})", "'binning.momentum[0]'"},
      {R"({"binning": {"theta": [10, "0", 1]}})", "'binning.theta[1]'"},
      {R"({"binning": {"pull": [10, -5]}})", "'binning.pull'"}};
  for (auto const& b : invalid) {
    auto const what = error_of(b.patch);
    BOOST_TEST_INFO(b.patch << ": " << what);
    BOOST_TEST(what.find(std::string("sand::tracker::tracker_validation: ") + b.key) != std::string::npos);
  }
  // A missing key (null removes it from the configuration) or a group that is not an object
  bad const missing[] = {
      {R"({"reconstructable": {"min_hits": null}})", "missing required key 'reconstructable.min_hits'"},
      {R"({"electrons": null})", "missing required key 'electrons.photon_threshold'"},
      {R"({"genie": null})", "missing required key 'genie'"},
      {R"({"label": null})", "missing required key 'label'"},
      {R"({"output": {"summary": null}})", "missing required key 'output.summary'"},
      {R"({"binning": {"theta": null}})", "missing required key 'binning.theta'"},
      {R"({"binning": []})", "'binning' must be an object of keys"}};
  for (auto const& b : missing) {
    auto const what = error_of(b.patch);
    BOOST_TEST_INFO(b.patch << ": " << what);
    BOOST_TEST(what.find(std::string("sand::tracker::tracker_validation: ") + b.key) != std::string::npos);
  }
  // min_purity is a key of the global truth_comparison: in the module it is refused, saying where it goes
  BOOST_TEST(error_of(R"({"min_purity": 0.5})")
                 .find("sand::tracker::tracker_validation: 'min_purity' is a key of the global "
                       "sand::tracker::validation::truth_comparison")
             != std::string::npos);
}

BOOST_AUTO_TEST_CASE(files_of_a_job_without_events) {
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_tracker_validation_test";
  std::filesystem::create_directories(dir);
  auto const root    = (dir / "empty.root").string();
  auto const summary = (dir / "empty.json").string();
  {
    sand::tracker::tracker_validation p;
    p.configure(ufw::config(scenario_with({{"label", "empty"},
                                           {"output", {{"root", root}, {"summary", summary}}},
                                           {"binning", {{"radiated_fraction", {4, 0., 1.}}}}})));
  } // the files are written by the destructor
  std::ifstream in(summary);
  BOOST_REQUIRE(in.good());
  auto const s = ufw::json::parse(in);
  BOOST_TEST(s.at("label").get<std::string>() == "empty");
  BOOST_TEST(s.at("events").get<int>() == 0);
  BOOST_TEST(s.at("tracks").at("tracks").get<int>() == 0);
  BOOST_TEST(s.at("tracks").at("fake_rate").is_null()); // NaN is null in JSON
  BOOST_TEST(s.at("settings").at("min_stations_with_digits").get<int>() == 2);
  BOOST_TEST(s.at("settings").at("min_purity").get<double>() == 0.5); // from the global truth_comparison
  BOOST_TEST(s.at("electrons").at("versus_photon_fraction").size() == 4u);
  std::unique_ptr<TFile> f(TFile::Open(root.c_str()));
  BOOST_REQUIRE(f && !f->IsZombie());
  BOOST_TEST(f->Get<TTree>("tracks") != nullptr);
  BOOST_TEST(f->Get<TTree>("particles") != nullptr);
  std::filesystem::remove_all(dir);
}

BOOST_AUTO_TEST_CASE(one_output_file_per_instance) {
  // ufw creates one instance per entry of the job: two instances must not write the same file
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_tracker_validation_paths";
  std::filesystem::create_directories(dir);
  auto const config = [](const std::string& root, const std::string& summary) {
    return ufw::config(scenario_with({{"output", {{"root", root}, {"summary", summary}}}}));
  };
  auto const root    = (dir / "a.root").string();
  auto const summary = (dir / "a.json").string();
  {
    sand::tracker::tracker_validation first;
    first.configure(config(root, summary));
    sand::tracker::tracker_validation same_root;
    BOOST_CHECK_THROW(same_root.configure(config(root, (dir / "b.json").string())), std::invalid_argument);
    sand::tracker::tracker_validation same_summary_other_spelling;
    BOOST_CHECK_THROW(same_summary_other_spelling.configure(
                          config((dir / "b.root").string(), (dir / "." / "x" / ".." / "a.json").string())),
                      std::invalid_argument);
    sand::tracker::tracker_validation other_files;
    BOOST_CHECK_NO_THROW(other_files.configure(config((dir / "c.root").string(), (dir / "c.json").string())));
  }
  {
    sand::tracker::tracker_validation root_is_summary;
    auto const same = (dir / "d.out").string();
    BOOST_CHECK_THROW(root_is_summary.configure(config(same, same)), std::invalid_argument);
  }
  // The destructors freed the paths: a later instance may write them again
  sand::tracker::tracker_validation again;
  BOOST_CHECK_NO_THROW(again.configure(config(root, summary)));
  sand::tracker::tracker_validation again_d;
  BOOST_CHECK_NO_THROW(again_d.configure(config((dir / "d.out").string(), (dir / "d.json").string())));
  std::filesystem::remove_all(dir);
}

BOOST_AUTO_TEST_CASE(write_failure_at_the_end_is_logged_not_thrown) {
  // /dev/full opens for writing and fails at the first flush: the destructor must log an error and not throw
  BOOST_REQUIRE(std::filesystem::exists("/dev/full"));
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_tracker_validation_full";
  std::filesystem::create_directories(dir);
  std::ostringstream log;
  auto const sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(log);
  spdlog::default_logger()->sinks().push_back(sink);
  {
    auto p        = std::make_unique<sand::tracker::tracker_validation>();
    p->configure(
        ufw::config(scenario_with({{"output", {{"root", (dir / "full.root").string()}, {"summary", "/dev/full"}}}})));
    BOOST_CHECK_NO_THROW(p.reset());
  }
  spdlog::default_logger()->flush();
  auto& sinks = spdlog::default_logger()->sinks();
  sinks.erase(std::remove(sinks.begin(), sinks.end(), sink), sinks.end());
  BOOST_TEST_INFO(log.str());
  BOOST_TEST(log.str().find("[error]") != std::string::npos);
  BOOST_TEST(log.str().find("the summary '/dev/full' could not be written") != std::string::npos);
  // The ROOT file is written all the same
  std::unique_ptr<TFile> f(TFile::Open((dir / "full.root").string().c_str()));
  BOOST_REQUIRE(f && !f->IsZombie());
  BOOST_TEST(f->Get<TTree>("tracks") != nullptr);
  f.reset();
  std::filesystem::remove_all(dir);
}

BOOST_AUTO_TEST_CASE(one_output_file_for_both_validations) {
  // The track and the seed validation share one registry of the output paths: they cannot write the same file
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_tracker_validation_both";
  std::filesystem::create_directories(dir);
  auto const root    = (dir / "a.root").string();
  auto const summary = (dir / "a.json").string();
  ufw::json seeds    = ufw::json::parse(R"({
    "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
    "label" : "test"
  })");
  {
    sand::tracker::tracker_validation tracks;
    tracks.configure(ufw::config(scenario_with({{"output", {{"root", root}, {"summary", summary}}}})));
    sand::tracker::seed_validation same_root;
    seeds["output"] = {{"root", root}, {"summary", (dir / "b.json").string()}};
    std::string message;
    try {
      same_root.configure(ufw::config(seeds));
    } catch (const std::invalid_argument& e) {
      message = e.what();
    }
    BOOST_TEST_INFO(message);
    BOOST_TEST(message.find("sand::tracker::seed_validation: the output file") != std::string::npos);
    BOOST_TEST(message.find("instance of sand::tracker::tracker_validation") != std::string::npos);
    sand::tracker::seed_validation other_files;
    seeds["output"] = {{"root", (dir / "c.root").string()}, {"summary", (dir / "c.json").string()}};
    BOOST_CHECK_NO_THROW(other_files.configure(ufw::config(seeds)));
  }
  std::filesystem::remove_all(dir);
}

// The energy a true particle loses (energy_loss.hpp): the photons of a time window above a threshold, over the energy
// at the start of the window; the fraction of the energy lost between two momenta.
BOOST_AUTO_TEST_CASE(radiated_and_lost_fractions) {
  using sand::tracker::mc_truth::emitted_photon;
  using sand::tracker::mc_truth::energy_loss_fraction;
  using sand::tracker::mc_truth::radiated_fraction;
  namespace tt = boost::test_tools;
  std::vector<emitted_photon> const photons{{1., 50.}, {2., 9.9}, {3., 10.}, {4., 300.}, {6., 100.}};
  // Window [1, 4] ns, threshold 10 MeV: 50 + 10 + 300
  BOOST_TEST(radiated_fraction(photons, 1., 4., 10., 1000.) == 0.36, tt::tolerance(1e-12));
  BOOST_TEST(radiated_fraction(photons, 1., 4., 0., 1000.) == 0.3699, tt::tolerance(1e-12));
  BOOST_TEST(radiated_fraction(photons, 4.5, 5., 10., 1000.) == 0.);
  BOOST_TEST(std::isnan(radiated_fraction(photons, 1., 4., 10., 0.)));
  BOOST_TEST(std::isnan(radiated_fraction(photons, std::nan(""), 4., 10., 1000.)));

  double const me = 0.51099891;
  BOOST_TEST(energy_loss_fraction(1000., 400., me)
                 == (std::hypot(1000., me) - std::hypot(400., me)) / std::hypot(1000., me),
             tt::tolerance(1e-14));
  BOOST_TEST(energy_loss_fraction(500., 500., 105.66) == 0.);
}

FIX_TEST_EXIT
