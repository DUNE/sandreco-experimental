#define BOOST_TEST_MODULE tracker_validation
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <seed_validation.hpp>
#include <tracker_validation.hpp>

#include <TFile.h>
#include <TTree.h>

#include <ufw/config.hpp>

#include <spdlog/sinks/ostream_sink.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The module sand::tracker::tracker_validation without events and without truth: the configuration (rejected values
// and missing keys), the files of a job without events, one output file per instance (also against the seed
// validation, which shares the registry of the paths) and a write failure at the end. The definitions are checked by
// tracker_validation_library; the module, with the truth of a real sample, by the framework test
// 409_tracker_validation.

namespace {

  /// The configuration of the test (the cuts of the studies of issues 181 to 190) with patch applied as a JSON merge
  /// patch: a value replaces the one of the test, null removes the key
  ufw::json scenario_with(const ufw::json& patch) {
    auto cfg = ufw::json::parse(R"({
      "min_purity" : 0.5,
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

} // namespace

BOOST_AUTO_TEST_CASE(configuration_errors) {
  // Every invalid configuration stops at configure, before any file is opened (the configuration of the test with
  // one value changed or removed). A value out of range or of the wrong type: std::invalid_argument
  for (auto const* text :
       {R"({"min_purity": 0})", R"({"min_purity": 1.5})", R"({"min_purity": "high"})",
        R"({"reconstructable": {"min_hits": 0}})", R"({"reconstructable": {"min_stations_with_digits": 1.5}})",
        R"({"electrons": {"photon_threshold": -1}})", R"({"genie": 1})", R"({"label": 3})",
        R"({"output": {"root": 1}})", R"({"output": {"root": ""}})", R"({"binning": {"momentum": [0, 0, 1]}})",
        R"({"binning": {"momentum": [10, 1, 1]}})", R"({"binning": {"pull": [10, -5]}})"}) {
    BOOST_TEST_INFO(text);
    sand::tracker::tracker_validation p;
    BOOST_CHECK_THROW(p.configure(ufw::config(scenario_with(ufw::json::parse(text)))), std::invalid_argument);
  }
  // A missing key (null removes it from the configuration) or a group that is not an object: the exception of
  // ufw::json::at(), to which ufw adds the name of the task in a job
  for (auto const* text :
       {R"({"min_purity": null})", R"({"reconstructable": {"min_hits": null}})", R"({"output": {"summary": null}})",
        R"({"binning": {"theta": null}})", R"({"binning": []})"}) {
    BOOST_TEST_INFO(text);
    sand::tracker::tracker_validation p;
    BOOST_CHECK_THROW(p.configure(ufw::config(scenario_with(ufw::json::parse(text)))), ufw::json::exception);
  }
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
    BOOST_CHECK_THROW(same_root.configure(config(root, (dir / "b.json").string())), ufw::exception);
    sand::tracker::tracker_validation same_summary_other_spelling;
    BOOST_CHECK_THROW(same_summary_other_spelling.configure(
                          config((dir / "b.root").string(), (dir / "." / "x" / ".." / "a.json").string())),
                      ufw::exception);
    sand::tracker::tracker_validation other_files;
    BOOST_CHECK_NO_THROW(other_files.configure(config((dir / "c.root").string(), (dir / "c.json").string())));
  }
  {
    sand::tracker::tracker_validation root_is_summary;
    auto const same = (dir / "d.out").string();
    BOOST_CHECK_THROW(root_is_summary.configure(config(same, same)), ufw::exception);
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
    "min_purity" : 0.5,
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
    } catch (const ufw::exception& e) {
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

FIX_TEST_EXIT
