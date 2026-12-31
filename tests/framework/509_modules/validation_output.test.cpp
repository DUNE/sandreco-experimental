#define BOOST_TEST_MODULE validation_output
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <TEfficiency.h>
#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>

#include <ufw/config.hpp>

#include <cmath>
#include <fstream>
#include <memory>
#include <string>

// Checks the files written by sand::tracker::track_validation at the end of the job 509_tracker_validation.json
// (ctest 509_tracker_validation_output, which requires that job as a fixture): the JSON summary and the ROOT file exist
// and their numbers are those fixed by the truth of the 4 events of the test sample, the same as in
// 507_tracker_ideal_candidates.json. The tracks are those of track_fitter on the 8 candidates of ideal_candidates, with
// at least 7 hits and no electron: every track is the primary match of its particle, with purity 1. The 11
// reconstructable particles have at least 5 digits in one station; two are electrons. The fit numbers themselves are
// only checked to be sane.

namespace {

  constexpr const char* s_summary = "509_tracker_validation.json";
  constexpr const char* s_root    = "509_tracker_validation.root";

  ufw::json read_summary() {
    std::ifstream in(s_summary);
    BOOST_REQUIRE_MESSAGE(in.good(), "cannot open " << s_summary);
    return ufw::json::parse(in);
  }

} // namespace

BOOST_AUTO_TEST_CASE(summary) {
  auto const s = read_summary();
  BOOST_TEST(s.at("label").get<std::string>() == "509 test sample");
  BOOST_TEST(s.at("events").get<int>() == 4);
  BOOST_TEST(s.at("settings").at("genie").get<bool>());
  BOOST_TEST(s.at("settings").at("fit").get<std::string>() == "own_mass");
  BOOST_TEST(s.at("settings").at("min_hits").get<int>() == 5);
  BOOST_TEST(s.at("settings").at("min_stations_with_digits").get<int>() == 1);
  BOOST_TEST(s.at("settings").at("min_purity").get<double>() == 0.5);

  auto const& t = s.at("tracks");
  BOOST_TEST(t.at("tracks").get<int>() == 8);
  BOOST_TEST(t.at("matched").get<int>() == 8);
  BOOST_TEST(t.at("clones").get<int>() == 0);
  BOOST_TEST(t.at("fakes").get<int>() == 0);
  BOOST_TEST(t.at("purity_mean").get<double>() == 1.);

  auto const& e = s.at("efficiency").at("all");
  BOOST_TEST(e.at("reconstructable").get<int>() == 11);
  BOOST_TEST(e.at("found").get<int>() == 8);
  BOOST_TEST(e.at("efficiency").get<double>() == 8. / 11.);

  auto const& el = s.at("electrons");
  BOOST_TEST(el.at("reconstructable").get<int>() == 2);
  BOOST_TEST(el.at("found").get<int>() == 0);
  BOOST_TEST(el.at("tracks").get<int>() == 0);
  BOOST_TEST(el.at("versus_photon_fraction").size() == 10u);

  // Fits, with the mass of the particle: at least one success
  auto const& f = s.at("fit").at("all");
  BOOST_TEST(f.at("fits").get<int>() == 8);
  int const ok = f.at("ok").get<int>();
  BOOST_TEST(ok >= 1);
  BOOST_TEST(f.at("success_rate").get<double>() == ok / 8.);
  BOOST_TEST(f.at("dp_over_p").at("n").get<int>() == ok);
  double const median = f.at("dp_over_p").at("median").get<double>();
  BOOST_TEST(std::abs(median) < 0.5);
  double const chi2 = f.at("chi2_ndf_median").get<double>();
  BOOST_TEST((chi2 > 0. && chi2 < 10.));
  for (auto const* k : {"x", "y", "tx", "ty", "qop", "t"}) {
    BOOST_TEST(f.at("pulls").at(k).at("n").get<int>() == ok);
    BOOST_TEST(f.at("residuals").at(k).at("n").get<int>() == ok);
  }
  // The three fits of each track
  auto const& muons = s.at("hypotheses").at("mu-");
  for (auto const* particle : {"13", "211", "2212"}) {
    BOOST_TEST(muons.at(particle).at("fits").get<int>() == s.at("fit").at("mu-").at("fits").get<int>());
  }
}

BOOST_AUTO_TEST_CASE(root_file) {
  std::unique_ptr<TFile> f(TFile::Open(s_root));
  BOOST_REQUIRE_MESSAGE(f && !f->IsZombie(), "cannot open " << s_root);
  auto* tracks    = f->Get<TTree>("tracks");
  auto* particles = f->Get<TTree>("particles");
  BOOST_REQUIRE(tracks != nullptr);
  BOOST_REQUIRE(particles != nullptr);
  BOOST_TEST(tracks->GetEntries() == 8);
  BOOST_TEST(particles->GetEntries() == 11);
  BOOST_TEST(tracks->GetEntries("track_class == 0 && purity == 1") == 8);
  // The validated fit has the mass of the particle, that of a pion if there is no such fit
  BOOST_TEST(tracks->GetEntries("fit_hypothesis == abs(pdg) || (fit_hypothesis == 211 && abs(pdg) != 13 "
                                "&& abs(pdg) != 2212)")
             == 8);
  BOOST_TEST(tracks->GetEntries("Length$(hyp_code) == 3") == 8);
  BOOST_TEST(particles->GetEntries("found") == 8);
  // GENIE: every vertex has its nucleus; at least one vertex in a C3H6 target
  BOOST_TEST(particles->GetEntries("nucleus_pdg == 0") == 0);
  BOOST_TEST(particles->GetEntries("vertex_volume == 3 && vertex_target == 1") >= 1);
  BOOST_TEST(particles->GetEntries("n_stations_with_digits >= 1 && hits >= 5") == 11);

  for (auto const* name : {"efficiency_p", "efficiency_theta", "fake_rate_p", "clone_rate_p"}) {
    BOOST_TEST_INFO(name);
    BOOST_TEST(f->Get<TEfficiency>(name) != nullptr);
  }
  auto* purity = f->Get<TH1D>("purity");
  BOOST_REQUIRE(purity != nullptr);
  BOOST_TEST(purity->GetEntries() == 8.);
  for (auto const* name : {"dp_over_p", "pull_x", "pull_y", "pull_tx", "pull_ty", "pull_qop", "pull_t", "chi2_ndf",
                           "electron_photon_fraction", "electron_loss_fraction"}) {
    BOOST_TEST_INFO(name);
    BOOST_TEST(f->Get<TH1D>(name) != nullptr);
  }
  BOOST_TEST(f->Get<TH1D>("electron_photon_fraction")->GetEntries() == 2.);
}

FIX_TEST_EXIT
