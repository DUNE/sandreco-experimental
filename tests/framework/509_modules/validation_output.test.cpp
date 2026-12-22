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

// Checks the files written by sand::tracker::tracker_validation at the end of the job 509_tracker_validation.json
// (ctest 509_tracker_validation_output, which requires that job as a fixture): the JSON summary and the ROOT file exist
// and their numbers are those fixed by the truth of the 4 events of the test sample, the same as in
// 506_tracker_ideal_tracks.json. The tracks are those of tracker_ideal_tracks, built from the truth with min_hits 5,
// and the reconstructable particles have the same cut (5 digits, one station): every track is the primary match of its
// particle, with purity 1, and the efficiency is 1. The two electron tracks are not fitted (issue 174). The fit
// numbers themselves are only checked to be sane.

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
  BOOST_TEST(s.at("settings").at("min_hits").get<int>() == 5);
  BOOST_TEST(s.at("settings").at("min_stations_with_digits").get<int>() == 1);
  BOOST_TEST(s.at("settings").at("min_purity").get<double>() == 0.5);

  auto const& t = s.at("tracks");
  BOOST_TEST(t.at("tracks").get<int>() == 11);
  BOOST_TEST(t.at("matched").get<int>() == 11);
  BOOST_TEST(t.at("clones").get<int>() == 0);
  BOOST_TEST(t.at("fakes").get<int>() == 0);
  BOOST_TEST(t.at("purity_mean").get<double>() == 1.);

  auto const& e = s.at("efficiency").at("all");
  BOOST_TEST(e.at("reconstructable").get<int>() == 11);
  BOOST_TEST(e.at("found").get<int>() == 11);
  BOOST_TEST(e.at("efficiency").get<double>() == 1.);

  auto const& el = s.at("electrons");
  BOOST_TEST(el.at("tracks").get<int>() == 2);
  BOOST_TEST(el.at("not_fitted").get<int>() == 2);
  BOOST_TEST(el.at("not_fitted_fraction").get<double>() == 1.);
  BOOST_REQUIRE(el.at("status_reasons").size() == 1u);
  BOOST_TEST(el.at("status_reasons").begin().key().find("issue 174") != std::string::npos);
  BOOST_TEST(el.at("versus_photon_fraction").size() == 10u);

  // Fits: the 9 tracks that are not electrons; at least one success and one fit against the motion
  auto const& f = s.at("fit").at("all");
  BOOST_TEST(f.at("tracks").get<int>() == 11);
  BOOST_TEST(f.at("not_fitted").get<int>() == 2);
  BOOST_TEST(f.at("fits").get<int>() == 9);
  int const ok = f.at("ok").get<int>();
  BOOST_TEST(ok >= 1);
  BOOST_TEST(f.at("success_rate").get<double>() == ok / 9.);
  BOOST_TEST(f.at("dp_over_p").at("n").get<int>() == ok);
  double const median = f.at("dp_over_p").at("median").get<double>();
  BOOST_TEST(std::abs(median) < 0.5);
  double const chi2 = f.at("chi2_ndf_median").get<double>();
  BOOST_TEST((chi2 > 0. && chi2 < 10.));
  for (auto const* k : {"x", "y", "tx", "ty", "qop", "t"}) {
    BOOST_TEST(f.at("pulls").at(k).at("n").get<int>() == ok);
    BOOST_TEST(f.at("residuals").at(k).at("n").get<int>() == ok);
  }
  BOOST_TEST(s.at("fit").at("against").at("fits").get<int>() >= 1);
  BOOST_TEST(s.at("hypotheses").contains("mu-"));
}

BOOST_AUTO_TEST_CASE(root_file) {
  std::unique_ptr<TFile> f(TFile::Open(s_root));
  BOOST_REQUIRE_MESSAGE(f && !f->IsZombie(), "cannot open " << s_root);
  auto* tracks    = f->Get<TTree>("tracks");
  auto* particles = f->Get<TTree>("particles");
  BOOST_REQUIRE(tracks != nullptr);
  BOOST_REQUIRE(particles != nullptr);
  BOOST_TEST(tracks->GetEntries() == 11);
  BOOST_TEST(particles->GetEntries() == 11);
  BOOST_TEST(tracks->GetEntries("track_class == 0 && purity == 1") == 11);
  BOOST_TEST(tracks->GetEntries("abs(pdg) == 11 && status == 0") == 2);
  BOOST_TEST(particles->GetEntries("found") == 11);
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
  BOOST_TEST(purity->GetEntries() == 11.);
  for (auto const* name : {"dp_over_p", "pull_x", "pull_y", "pull_tx", "pull_ty", "pull_qop", "pull_t", "chi2_ndf",
                           "electron_photon_fraction", "electron_loss_fraction"}) {
    BOOST_TEST_INFO(name);
    BOOST_TEST(f->Get<TH1D>(name) != nullptr);
  }
  BOOST_TEST(f->Get<TH1D>("electron_photon_fraction")->GetEntries() == 2.);
}

FIX_TEST_EXIT
