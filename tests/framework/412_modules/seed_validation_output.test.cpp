#define BOOST_TEST_MODULE seed_validation_output
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <TEfficiency.h>
#include <TFile.h>
#include <TH1.h>
#include <TTree.h>

#include <ufw/config.hpp>

#include <cmath>
#include <fstream>
#include <memory>
#include <string>

// Checks the files written by sand::tracker::seed_validation at the end of the job 412_tracker_seed_finder.json (ctest
// 412_tracker_seed_validation_output, which requires that job as a fixture): the JSON summary and the ROOT file exist
// and agree with each other and with the seeds of the job. The 11 seeds of the 3 events are those that the check of
// the job writes to test/tracker_seed_finder.csv (3, 8 and 0 per event). The truth of the 3 events fixes 5
// reconstructable particles: 4 primaries, 3 with at least one seed, the pi+ of event 0 without (its only seed at
// max_chi2_ndf 10 had chi2 / ndf 9.4, with a station point made by the muon), and a secondary proton at 75 degrees from
// the beam (event 2), which crosses 5 stations almost along their planes and has none (its slope in the bending plane
// is above triplets.max_slope). The resolutions themselves are only checked to be sane.

namespace {

  constexpr const char* s_summary = "412_seed_validation.json";
  constexpr const char* s_root    = "412_seed_validation.root";

  ufw::json read_summary() {
    std::ifstream in(s_summary);
    BOOST_REQUIRE_MESSAGE(in.good(), "cannot open " << s_summary);
    return ufw::json::parse(in);
  }

} // namespace

BOOST_AUTO_TEST_CASE(summary) {
  auto const s = read_summary();
  BOOST_TEST(s.at("label").get<std::string>() == "412 test sample");
  BOOST_TEST(s.at("events").get<int>() == 3);
  BOOST_TEST(s.at("windows").get<int>() == 3);
  BOOST_TEST(s.at("settings").at("min_hits").get<int>() == 10);
  BOOST_TEST(s.at("settings").at("min_stations_with_digits").get<int>() == 2);
  BOOST_TEST(s.at("settings").at("min_purity").get<double>() == 0.5);

  auto const& seeds = s.at("seeds");
  BOOST_TEST(seeds.at("seeds").get<int>() == 11);
  BOOST_TEST(seeds.at("primary_matches").get<int>() + seeds.at("clones").get<int>() + seeds.at("fakes").get<int>()
             == 11);
  BOOST_TEST(seeds.at("fake_rate").get<double>() == seeds.at("fakes").get<int>() / 11.);
  BOOST_TEST(seeds.at("per_event").get<double>() == 11. / 3.);
  BOOST_TEST(seeds.at("quality_failures").get<int>() == 0); // the seed finder drops the seeds whose quality fails

  auto const& all = s.at("efficiency").at("all");
  BOOST_TEST(all.at("particles").get<int>() == 5);
  BOOST_TEST(all.at("found").get<int>() == 3);
  BOOST_TEST(all.at("efficiency").get<double>() == 0.6);
  auto const& primary = s.at("efficiency").at("primary");
  BOOST_TEST(primary.at("particles").get<int>() == 4);
  BOOST_TEST(primary.at("found").get<int>() == 3);
  BOOST_TEST(seeds.at("primary_matches").get<int>() == 3);

  // A matched seed has a true state on its plane if the truth of its particle has a crossing of that plane (crossings
  // come from the deposit segments, mc_truth::plane_crossings()): here all but one, a clone of the pi- of event 1
  // (purity 1) whose seed plane is not spanned by a deposit segment of the pi-
  auto const& m     = s.at("matched").at("all");
  int const matched = m.at("seeds").get<int>();
  BOOST_TEST(matched == 11 - seeds.at("fakes").get<int>());
  BOOST_TEST(m.at("with_truth").get<int>() == matched - 1);
  BOOST_TEST(m.at("residual_t").at("n").get<int>() == matched - 1);
  double const within5 = m.at("t_within_5").get<double>();
  BOOST_TEST((within5 >= 0. && within5 <= 1.));
  BOOST_TEST(std::abs(m.at("residual_t").at("median").get<double>()) < 5.);
}

BOOST_AUTO_TEST_CASE(root_file) {
  std::unique_ptr<TFile> f(TFile::Open(s_root, "READ"));
  BOOST_REQUIRE_MESSAGE(f && !f->IsZombie(), "cannot open " << s_root);
  auto* seeds     = f->Get<TTree>("seeds");
  auto* particles = f->Get<TTree>("particles");
  auto* pairs     = f->Get<TTree>("pairs");
  BOOST_REQUIRE(seeds);
  BOOST_REQUIRE(particles);
  BOOST_REQUIRE(pairs);
  BOOST_TEST(seeds->GetEntries() == 11);
  BOOST_TEST(particles->GetEntries() == 5);
  // Pairs of matched seeds in one window: 3 and 8 seeds in the windows of events 0 and 1, if all are matched
  auto const s = read_summary();
  BOOST_TEST(pairs->GetEntries()
             == s.at("pairs_same_interaction").at("pairs").get<int>()
                    + s.at("pairs_different_interactions").at("pairs").get<int>());
  BOOST_TEST(pairs->GetEntries() <= 3 * 2 / 2 + 8 * 7 / 2);
  for (const char* name : {"efficiency_p", "efficiency_theta"}) {
    auto* e = f->Get<TEfficiency>(name);
    BOOST_REQUIRE_MESSAGE(e, "missing " << name);
    BOOST_TEST(e->GetTotalHistogram()->GetEntries() == 5.);
  }
}

FIX_TEST_EXIT
