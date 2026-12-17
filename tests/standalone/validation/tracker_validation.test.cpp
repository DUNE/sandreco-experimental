#define BOOST_TEST_MODULE tracker_validation
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <tracker_validation.hpp>
#include <validation_metrics.hpp>

#include <kalman/measurement.hpp>
#include <kalman/state.hpp>

#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/track.h>

#include <TFile.h>
#include <TTree.h>

#include <ufw/config.hpp>

#include <spdlog/sinks/ostream_sink.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The definitions of the validation of the tracks against the truth (src/processes/tracker/validation,
// docs/tracker/validation.md) on constructed cases: the association of a track with a particle (clear owner, tie,
// below the threshold, shared digits, digits without owner), matched, clone and fake tracks, the reconstructable cut,
// dp/p and the pulls on a known state, the residuals and pulls of a seed, the left-right side against the Kalman
// library, the core statistics and quantiles, the radiated fractions, and the configuration of the module (rejected
// values and missing keys; the files of a job without events). The module itself,
// with the truth of a real sample, is exercised by the framework test 409_tracker_validation.

namespace val = sand::tracker::validation;
namespace mc  = sand::tracker::mc_truth;
using sand::tracker::track;
namespace tt = boost::test_tools;

namespace {

  /// Truth of digits with the given owners; shared lists the other particles of each digit, if any
  std::vector<mc::digit_truth> owners(const std::vector<int>& owner, const std::vector<std::vector<int>>& shared = {}) {
    std::vector<mc::digit_truth> out;
    for (std::size_t i = 0; i < owner.size(); ++i) {
      mc::digit_truth d;
      d.owner = owner[i];
      if (owner[i] != mc::no_particle) {
        d.particles.push_back(owner[i]);
      }
      if (i < shared.size()) {
        d.particles.insert(d.particles.end(), shared[i].begin(), shared[i].end());
      }
      out.push_back(d);
    }
    return out;
  }

  val::association make_assoc(int particle, std::size_t hits, std::size_t owned) {
    val::association a;
    a.particle = particle;
    a.hits     = hits;
    a.owned    = owned;
    a.purity   = static_cast<double>(owned) / static_cast<double>(hits);
    a.matched  = a.purity >= 0.5;
    return a;
  }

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

BOOST_AUTO_TEST_CASE(association_clear_owner) {
  auto const truth = owners({5, 5, 5, 7, 5, 9});
  auto const a     = val::associate({0, 1, 2, 3, 4}, truth, 0.5);
  BOOST_TEST(a.particle == 5);
  BOOST_TEST(a.hits == 5u);
  BOOST_TEST(a.owned == 4u);
  BOOST_TEST(a.purity == 0.8);
  BOOST_TEST(a.matched);
}

BOOST_AUTO_TEST_CASE(association_tie_goes_to_the_lowest_track_id) {
  auto const truth = owners({9, 4, 9, 4});
  auto const a     = val::associate({0, 1, 2, 3}, truth, 0.5);
  BOOST_TEST(a.particle == 4);
  BOOST_TEST(a.owned == 2u);
  BOOST_TEST(a.purity == 0.5);
  BOOST_TEST(a.matched); // at the threshold: matched
}

BOOST_AUTO_TEST_CASE(association_below_the_threshold_is_not_matched) {
  auto const truth = owners({1, 2, 3, 1, 4});
  auto const a     = val::associate({0, 1, 2, 3, 4}, truth, 0.5);
  BOOST_TEST(a.particle == 1);
  BOOST_TEST(a.purity == 0.4);
  BOOST_TEST(!a.matched);
  BOOST_TEST(val::associate({0, 1, 2, 3, 4}, truth, 0.4).matched); // the threshold is configurable
}

BOOST_AUTO_TEST_CASE(association_shared_digits_count_for_their_owner_only) {
  // Digits 0-2 are owned by 3, with signals of 8 in all of them: 8 owns one digit only
  auto const truth = owners({3, 3, 3, 8}, {{8}, {8}, {8}, {}});
  BOOST_TEST(truth[0].shared());
  auto const a = val::associate({0, 1, 2, 3}, truth, 0.5);
  BOOST_TEST(a.particle == 3);
  BOOST_TEST(a.owned == 3u);
  BOOST_TEST(a.purity == 0.75);
}

BOOST_AUTO_TEST_CASE(association_digits_without_owner) {
  auto const truth = owners({mc::no_particle, 6, mc::no_particle, mc::no_particle});
  auto const a     = val::associate({0, 1, 2, 3}, truth, 0.5);
  BOOST_TEST(a.particle == 6); // a digit without owner counts in the hits only
  BOOST_TEST(a.purity == 0.25);
  BOOST_TEST(!a.matched);
  auto const none = val::associate({0, 2}, truth, 0.5);
  BOOST_TEST(none.particle == mc::no_particle);
  BOOST_TEST(none.purity == 0.);
  BOOST_TEST(!none.matched);
  auto const empty = val::associate({}, truth, 0.5);
  BOOST_TEST(std::isnan(empty.purity));
  BOOST_TEST(!empty.matched);
  BOOST_CHECK_THROW(val::associate({4}, truth, 0.5), std::out_of_range);
}

BOOST_AUTO_TEST_CASE(distinct_hits_of_a_track) {
  sand::tracker::tracker_hits store;
  std::vector<sand::tracker::tracker_hits_index> keys;
  for (int i = 0; i < 4; ++i) {
    keys.push_back(store.push_back(sand::tracker::hit{}));
  }
  track t;
  for (std::size_t s = 0; s < 2; ++s) {
    track::site site;
    for (std::size_t k : {2 * s, 2 * s + 1}) { // each digit twice, once per side
      for (auto side : {track::wire_side::left, track::wire_side::right}) {
        track::hit_on_track h;
        h.hit  = keys[k];
        h.side = side;
        site.hits.push_back(h);
      }
    }
    t.sites.push_back(site);
  }
  t.sites.back().hits.push_back(t.sites.front().hits.front()); // the same digit on two sites counts once
  auto const d = val::distinct_hits(t);
  BOOST_TEST(d == (std::vector<std::size_t>{0, 1, 2, 3}), tt::per_element());
}

BOOST_AUTO_TEST_CASE(matched_clone_and_fake) {
  std::vector<val::association> a{
      make_assoc(5, 10, 8),  // 0: 5, purity 0.8
      make_assoc(5, 10, 9),  // 1: 5, purity 0.9: the primary match of 5
      make_assoc(7, 10, 3),  // 2: fake
      make_assoc(7, 20, 15), // 3: 7, purity 0.75
      make_assoc(7, 4, 3),   // 4: 7, purity 0.75 with fewer owned hits: clone
      make_assoc(5, 10, 9),  // 5: same purity and owned hits as 1, later: clone
  };
  auto const c = val::classify(a);
  BOOST_TEST((c[0] == val::track_class::clone));
  BOOST_TEST((c[1] == val::track_class::matched));
  BOOST_TEST((c[2] == val::track_class::fake));
  BOOST_TEST((c[3] == val::track_class::matched));
  BOOST_TEST((c[4] == val::track_class::clone));
  BOOST_TEST((c[5] == val::track_class::clone));
  BOOST_TEST(val::classify({}).empty());
}

BOOST_AUTO_TEST_CASE(reconstructable_cut) {
  val::reconstructable_cut const cut{10, 2};
  BOOST_TEST(val::reconstructable(-1., 10, 2, cut));
  BOOST_TEST(val::reconstructable(2., 50, 7, cut));
  BOOST_TEST(!val::reconstructable(-1., 9, 2, cut));
  BOOST_TEST(!val::reconstructable(-1., 10, 1, cut));
  BOOST_TEST(!val::reconstructable(0., 30, 5, cut));
  // Cuts not set fail the check that the validation modules run on their configuration
  BOOST_TEST(val::check(val::reconstructable_cut{}).has_value());
}

BOOST_AUTO_TEST_CASE(dp_over_p_and_pulls_on_a_known_state) {
  mc::plane_crossing truth;
  truth.x   = 10.;
  truth.y   = -5.;
  truth.tx  = 0.1;
  truth.ty  = -0.2;
  truth.p   = 1000.;
  truth.qop = -1. / 1000.; // a negative particle
  truth.t   = 50.;
  track::site s;
  s.state = {12., -5.5, 0.13, -0.2, -1. / 1050., 47.};
  for (std::size_t i = 0; i < track::state_size; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      s.set_cov(i, j, i == j ? 0. : 1e-9);
    }
  }
  double const sigma[track::state_size] = {2., 0.25, 0.01, 0.05, 1e-5, 1.5};
  for (std::size_t i = 0; i < track::state_size; ++i) {
    s.set_cov(i, i, sigma[i] * sigma[i]);
  }
  auto const c = val::compare_state(s, truth, -1.);
  BOOST_TEST(c.dp_over_p == 0.05, tt::tolerance(1e-12));
  double const expected[track::state_size] = {1., -2., 3., 0., (-1. / 1050. + 1. / 1000.) / 1e-5, -2.};
  for (std::size_t k = 0; k < track::state_size; ++k) {
    BOOST_TEST(c.pulls[k] == expected[k], tt::tolerance(1e-9));
    BOOST_TEST(c.residuals[k] == expected[k] * sigma[k], tt::tolerance(1e-9));
  }
  s.set_cov(track::Y, track::Y, 0.); // a variance that is not positive gives a NaN pull, the residual stays
  BOOST_TEST(std::isnan(val::compare_state(s, truth, -1.).pulls[track::Y]));
  BOOST_TEST(val::compare_state(s, truth, -1.).residuals[track::Y] == -0.5, tt::tolerance(1e-12));

  // A charge of 2: p = |q| / |q/p|
  mc::plane_crossing alpha = truth;
  alpha.qop                = 2. / 1000.;
  track::site sa           = s;
  sa.state[track::QOP]     = 2. / 980.;
  BOOST_TEST(val::compare_state(sa, alpha, 2.).dp_over_p == -0.02, tt::tolerance(1e-12));

  track::hypothesis_fit h;
  h.hypothesis  = 2212;
  h.status      = track::fit_status::ok;
  h.qop         = -1. / 900.;
  h.qop_sigma   = 2e-5;
  auto const ch = val::compare_hypothesis(h, truth, -1.);
  BOOST_TEST(ch.dp_over_p == -0.1, tt::tolerance(1e-12));
  BOOST_TEST(ch.pulls[track::QOP] == (-1. / 900. + 1. / 1000.) / 2e-5, tt::tolerance(1e-9));
  BOOST_TEST(std::isnan(ch.pulls[track::X]));
}

BOOST_AUTO_TEST_CASE(residuals_and_pulls_of_a_seed) {
  mc::plane_crossing truth;
  truth.z   = 1500.;
  truth.x   = 10.;
  truth.y   = -5.;
  truth.tx  = 0.1;
  truth.ty  = -0.2;
  truth.p   = 1000.;
  truth.qop = 1. / 1000.; // a positive particle
  truth.t   = 50.;
  sand::tracker::seed s;
  s.z     = truth.z;
  s.state = {12., -5.5, 0.13, -0.2, 1. / 800., 47.};
  s.covariance.fill(0.);
  double const sigma[track::state_size] = {2., 0.25, 0.01, 0.05, 5e-5, 1.5};
  for (std::size_t i = 0; i < track::state_size; ++i) {
    s.set_cov(i, i, sigma[i] * sigma[i]);
  }
  auto const c = val::compare_seed(s, truth, 1.);
  BOOST_TEST(c.dp_over_p == -0.2, tt::tolerance(1e-12));
  BOOST_TEST(c.charge_correct);
  double const residual[track::state_size] = {2., -0.5, 0.03, 0., 1. / 800. - 1. / 1000., -3.};
  for (std::size_t k = 0; k < track::state_size; ++k) {
    BOOST_TEST(c.residuals[k] == residual[k], tt::tolerance(1e-9));
    BOOST_TEST(c.pulls[k] == residual[k] / sigma[k], tt::tolerance(1e-9));
  }
  // The wrong sign of q/p; a variance that is not positive gives a NaN pull
  s.state[track::QOP] = -1. / 1000.;
  s.set_cov(track::T, track::T, 0.);
  auto const w = val::compare_seed(s, truth, 1.);
  BOOST_TEST(!w.charge_correct);
  BOOST_TEST(w.dp_over_p == 0., tt::tolerance(1e-12));
  BOOST_TEST(std::isnan(w.pulls[track::T]));
  // A straight seed (q/p = 0): infinite momentum, no charge
  s.state[track::QOP] = 0.;
  auto const straight = val::compare_seed(s, truth, 1.);
  BOOST_TEST(!straight.charge_correct);
  BOOST_TEST(std::isinf(straight.dp_over_p));
  BOOST_TEST(straight.dp_over_p > 0.);
}

BOOST_AUTO_TEST_CASE(true_side_agrees_with_the_kalman_library) {
  namespace kf = sand::tracker::kalman;
  // Wires at several angles; points on both sides; the sign of the distance of closest approach of the library
  for (double angle : {0., 0.087266463, -0.087266463, 1.2, 3.}) {
    double const c = std::cos(angle), s = std::sin(angle);
    kf::wire_geometry const w({100., 50., 1000.}, {100. + 1000. * c, 50. + 1000. * s, 1000.});
    double ux, uy;
    w.along(ux, uy);
    for (double off : {-7.3, -0.2, 0.4, 5.}) {
      for (double tx : {-0.5, 0., 0.3}) {
        kf::vector_t par;
        par[kf::X]   = 100. + 300. * c - off * s;
        par[kf::Y]   = 50. + 300. * s + off * c;
        par[kf::TX]  = tx;
        par[kf::TY]  = 0.1;
        par[kf::QOP] = 1e-3;
        par[kf::T]   = 0.;
        double d, L;
        kf::detail::wire_distance(par, w, d, L);
        int const expected = d >= 0. ? +1 : -1;
        BOOST_TEST(val::true_side(par[kf::X], par[kf::Y], w.head()[0], w.head()[1], ux, uy) == expected);
        BOOST_TEST(expected == (off > 0. ? +1 : -1)); // +1 is on the side of z x u
      }
    }
  }
  BOOST_TEST(static_cast<int>(track::wire_side::left) == +1);
}

BOOST_AUTO_TEST_CASE(side_correct_takes_the_larger_weight) {
  track::hit_on_track l, r;
  l.side   = track::wire_side::left;
  r.side   = track::wire_side::right;
  l.weight = 0.9;
  r.weight = 0.1;
  BOOST_TEST(val::side_correct(l, r, +1));
  BOOST_TEST(!val::side_correct(l, r, -1));
  BOOST_TEST(val::side_correct(r, l, +1)); // the order of the candidates does not matter
  r.weight = 0.9;                          // equal weights are not a choice
  BOOST_TEST(!val::side_correct(l, r, +1));
  BOOST_TEST(!val::side_correct(l, r, -1));
}

BOOST_AUTO_TEST_CASE(core_statistics_quantiles_and_tails) {
  // 100 values of mean 0 and rms 1, then an outlier at 100 that the first iteration removes (with n values no value
  // is beyond sqrt(n - 1) rms: the sample must be large enough)
  std::vector<double> v;
  for (int i = 0; i < 50; ++i) {
    v.push_back(-1.);
    v.push_back(1.);
  }
  auto c = val::core(v);
  BOOST_TEST(c.mean == 0., tt::tolerance(1e-12));
  BOOST_TEST(c.sigma == 1., tt::tolerance(1e-12));
  BOOST_TEST(c.n == 100u);
  v.push_back(100.);
  v.push_back(std::nan(""));
  c = val::core(v);
  BOOST_TEST(c.n == 101u); // the NaN is not counted
  BOOST_TEST(c.mean == 0., tt::tolerance(1e-12));
  BOOST_TEST(c.sigma == 1., tt::tolerance(1e-12));
  BOOST_TEST(std::isnan(val::core({1.}).mean));
  BOOST_TEST(std::isnan(val::core({}).sigma));

  // Quantiles linearly interpolated between order statistics, as numpy.quantile
  std::vector<double> q{4., 1., 3., 2., std::nan("")};
  BOOST_TEST(val::quantile(q, 0.5) == 2.5);
  BOOST_TEST(val::quantile(q, 0.) == 1.);
  BOOST_TEST(val::quantile(q, 1.) == 4.);
  BOOST_TEST(val::quantile(q, 0.16) == 1.48, tt::tolerance(1e-12));
  BOOST_TEST(std::isnan(val::quantile({}, 0.5)));

  BOOST_TEST(val::tail_fraction({-4., 3., 2.9, 0., 3.1, std::nan("")}, 3.) == 0.4);
  BOOST_TEST(std::isnan(val::tail_fraction({}, 3.)));
}

BOOST_AUTO_TEST_CASE(radiated_and_lost_fractions) {
  std::vector<val::emitted_photon> const photons{{1., 50.}, {2., 9.9}, {3., 10.}, {4., 300.}, {6., 100.}};
  // Window [1, 4] ns, threshold 10 MeV: 50 + 10 + 300
  BOOST_TEST(val::radiated_fraction(photons, 1., 4., 10., 1000.) == 0.36, tt::tolerance(1e-12));
  BOOST_TEST(val::radiated_fraction(photons, 1., 4., 0., 1000.) == 0.3699, tt::tolerance(1e-12));
  BOOST_TEST(val::radiated_fraction(photons, 4.5, 5., 10., 1000.) == 0.);
  BOOST_TEST(std::isnan(val::radiated_fraction(photons, 1., 4., 10., 0.)));
  BOOST_TEST(std::isnan(val::radiated_fraction(photons, std::nan(""), 4., 10., 1000.)));

  double const me = 0.51099891;
  BOOST_TEST(val::energy_loss_fraction(1000., 400., me)
                 == (std::hypot(1000., me) - std::hypot(400., me)) / std::hypot(1000., me),
             tt::tolerance(1e-14));
  BOOST_TEST(val::energy_loss_fraction(500., 500., 105.66) == 0.);
}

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

FIX_TEST_EXIT
