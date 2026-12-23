#define BOOST_TEST_MODULE tracker_validation_library
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <mc_truth/mc_truth.hpp>
#include <validation/association.hpp>
#include <validation/comparison.hpp>
#include <validation/output_files.hpp>
#include <validation/statistics.hpp>
#include <validation/truth_comparison.hpp>

#include <tracker/wire_hit.h>
#include <tracker/seed.h>
#include <tracker/track.h>

#include <TFile.h>
#include <TG4Trajectory.h>
#include <TH1D.h>

#include <ufw/config.hpp>

#include <spdlog/sinks/ostream_sink.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// The library of the validation (sand_tracker_validation_truth_comparison, src/data/tracker/validation,
// docs/tracker/validation.md) and its global truth_comparison (its configuration, built without a context) on
// constructed cases, without the modules: the association of a track with a particle (clear owner, tie, below the
// threshold, shared digits, digits without owner), matched, clone and fake tracks, the reconstructable cut
// (association.hpp); dp/p and the pulls on a known state, the residuals and pulls of a seed, the left-right side
// against the Kalman library (comparison.hpp); the core statistics, quantiles, tails and the summary of a sample
// (statistics.hpp); the claims of the output paths in the registry of the global, the JSON of a summary, the report of
// a write failure and the end of a ROOT file (output_files.hpp).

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

  /// The messages logged while f runs, from a sink added to the default logger for the time of the call
  template <typename F>
  std::string log_of(F&& f) {
    std::ostringstream log;
    auto const sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(log);
    spdlog::default_logger()->sinks().push_back(sink);
    f();
    spdlog::default_logger()->flush();
    auto& sinks = spdlog::default_logger()->sinks();
    sinks.erase(std::remove(sinks.begin(), sinks.end(), sink), sinks.end());
    return log.str();
  }

  /// The message of the exception thrown by f, "" if none
  template <typename F>
  std::string error_of(F&& f) {
    try {
      f();
    } catch (const std::exception& e) {
      return e.what();
    }
    return {};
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
    keys.push_back(store.push_back(sand::tracker::wire_hit{}));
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

// The part of the truth of a particle common to the validations: production from the trajectory, the stations given,
// and the cut on them.
BOOST_AUTO_TEST_CASE(particle_info_of_a_particle) {
  val::reconstructable_cut const cut{10, 2};
  mc::particle_truth p;
  p.track_id = 4;
  p.charge   = -1.;
  p.digits.resize(10);
  TG4Trajectory g4;
  g4.TrackId         = 4;
  g4.ParentId        = -1;
  g4.PDGCode         = 13;
  g4.InitialMomentum = TLorentzVector(300., 0., 400., 510.);
  EDEPTrajectory const primary(g4);

  auto const a = val::make_particle_info(p, &primary, {0, 1}, cut);
  BOOST_TEST(a.truth == &p);
  BOOST_TEST(a.primary);
  BOOST_TEST(a.p_production == 500.);
  BOOST_TEST(a.theta_production == std::atan2(300., 400.));
  BOOST_TEST((a.stations_with_digits == std::set<std::size_t>{0, 1}));
  BOOST_TEST(a.reconstructable);

  // A secondary on one station only: not a primary, not reconstructable
  g4.ParentId = 2;
  EDEPTrajectory const secondary(g4);
  auto const b = val::make_particle_info(p, &secondary, {3}, cut);
  BOOST_TEST(!b.primary);
  BOOST_TEST(b.p_production == 500.);
  BOOST_TEST(!b.reconstructable);

  // No trajectory in the tree: not a primary, no production; the cut still applies
  auto const c = val::make_particle_info(p, nullptr, {0, 1}, cut);
  BOOST_TEST(!c.primary);
  BOOST_TEST(std::isnan(c.p_production));
  BOOST_TEST(std::isnan(c.theta_production));
  BOOST_TEST(c.reconstructable);
}

// The settings that the validation modules have in common: the first problem, with the key, in the order cuts, paths.
BOOST_AUTO_TEST_CASE(common_settings) {
  val::reconstructable_cut const cut{10, 2};
  BOOST_TEST(!val::check_common_settings(cut, "a.root", "a.json").has_value());
  auto const problem = [&](const val::reconstructable_cut& c, const std::string& root, const std::string& summary) {
    return val::check_common_settings(c, root, summary).value_or("");
  };
  BOOST_TEST(problem({}, "a.root", "a.json") == val::check(val::reconstructable_cut{}).value());
  BOOST_TEST(problem(cut, "", "a.json") == "'output.root' must be a nonempty path, got \"\".");
  BOOST_TEST(problem(cut, "a.root", "") == "'output.summary' must be a nonempty path, got \"\".");
  BOOST_TEST(problem({}, "", "") == val::check(val::reconstructable_cut{}).value());
}

// The global truth_comparison, built here from its configuration without a context (one configuration of a global per
// program in a context): min_purity in (0, 1], required, of type number; no other key
BOOST_AUTO_TEST_CASE(configuration_of_the_global) {
  auto const error = [](const char* cfg) {
    try {
      val::truth_comparison const c(ufw::config(ufw::json::parse(cfg)));
    } catch (const std::invalid_argument& e) {
      return std::string(e.what());
    }
    return std::string();
  };
  BOOST_TEST(val::truth_comparison(ufw::config(ufw::json{{"min_purity", 0.5}})).min_purity() == 0.5);
  BOOST_TEST(val::truth_comparison(ufw::config(ufw::json{{"min_purity", 1.}})).min_purity() == 1.);
  std::string const name = "sand::tracker::validation::truth_comparison";
  for (auto const* cfg : {R"({"min_purity": 0})", R"({"min_purity": 1.5})", R"({"min_purity": -0.5})",
                          R"({"min_purity": "high"})", R"({"min_purity": null})"}) {
    auto const what = error(cfg);
    BOOST_TEST_INFO(cfg << ": " << what);
    BOOST_TEST(what.find(name + ": ") != std::string::npos);
    BOOST_TEST(what.find("'min_purity'") != std::string::npos);
  }
  BOOST_TEST(error("{}").find(name + ": missing required key 'min_purity'") != std::string::npos);
  auto const unknown = error(R"({"min_purity": 0.5, "min_hits": 10})");
  BOOST_TEST_INFO(unknown);
  BOOST_TEST(unknown.find("Unknown key 'min_hits' in the configuration of " + name) != std::string::npos);
  BOOST_TEST(error("[0.5]").find("must be an object") != std::string::npos);
}

// A validation module given the key min_purity, now a key of the global, is told where it goes
BOOST_AUTO_TEST_CASE(min_purity_is_not_a_key_of_the_modules) {
  BOOST_CHECK_NO_THROW(val::reject_moved_min_purity(ufw::config(ufw::json{{"label", "a"}}), "module_a"));
  std::string message;
  try {
    val::reject_moved_min_purity(ufw::config(ufw::json{{"min_purity", 0.5}}), "module_a");
  } catch (const std::invalid_argument& e) {
    message = e.what();
  }
  BOOST_TEST_INFO(message);
  BOOST_TEST(message.find("module_a: 'min_purity' is a key of the global sand::tracker::validation::truth_comparison")
             != std::string::npos);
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
  BOOST_TEST(c.charge_correct);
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
  BOOST_TEST(!val::compare_state(sa, truth, 2.).charge_correct); // q/p of the site positive, the true one negative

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

BOOST_AUTO_TEST_CASE(side_correct_takes_the_larger_weight) {
  track::hit_on_track l, r;
  l.side = track::wire_side::left;
  r.side = track::wire_side::right;
  // The values of the enum are the sides of kalman::wire_side()
  BOOST_TEST(static_cast<int>(l.side) == +1);
  BOOST_TEST(static_cast<int>(r.side) == -1);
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
  auto c = val::core(v, val::s_core_sigmas, val::s_core_iterations);
  BOOST_TEST(c.mean == 0., tt::tolerance(1e-12));
  BOOST_TEST(c.sigma == 1., tt::tolerance(1e-12));
  BOOST_TEST(c.n == 100u);
  v.push_back(100.);
  v.push_back(std::nan(""));
  c = val::core(v, val::s_core_sigmas, val::s_core_iterations);
  BOOST_TEST(c.n == 101u); // the NaN is not counted
  BOOST_TEST(c.mean == 0., tt::tolerance(1e-12));
  BOOST_TEST(c.sigma == 1., tt::tolerance(1e-12));
  BOOST_TEST(std::isnan(val::core({1.}, val::s_core_sigmas, val::s_core_iterations).mean));
  BOOST_TEST(std::isnan(val::core({}, val::s_core_sigmas, val::s_core_iterations).sigma));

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

BOOST_AUTO_TEST_CASE(core_width_and_iterations) {
  // The constants of the summaries are those of docs/kalman/validation.md
  BOOST_TEST(val::s_core_sigmas == 3.);
  BOOST_TEST(val::s_core_iterations == 10);
  // 100 values of mean 0 and rms 1 and one at 2.5: within 3 rms of the first mean it stays, within 2 it goes
  std::vector<double> v;
  for (int i = 0; i < 50; ++i) {
    v.push_back(-1.);
    v.push_back(1.);
  }
  v.push_back(2.5);
  BOOST_TEST(val::core(v, 3., 10).mean == 2.5 / 101., tt::tolerance(1e-14));
  auto const c = val::core(v, 2., 10);
  BOOST_TEST(c.mean == 0.);
  BOOST_TEST(c.sigma == 1.);
  BOOST_TEST(c.n == 101u);
  // No iteration: the mean and rms of all the finite values
  BOOST_TEST(val::core(v, 2., 0).mean == 2.5 / 101., tt::tolerance(1e-14));
}

BOOST_AUTO_TEST_CASE(sample_summary_of_the_values_and_in_units_of_the_core) {
  // 50 values at -10, 50 at +10 (core mean 0, core sigma 10) and one at 50, beyond 3 core sigma
  std::vector<double> v;
  for (int i = 0; i < 50; ++i) {
    v.push_back(-10.);
    v.push_back(10.);
  }
  v.push_back(50.);
  v.push_back(std::nan(""));
  for (auto tail : {val::tail_scale::values, val::tail_scale::core_sigmas}) {
    auto const j = val::sample_summary(v, tail);
    BOOST_TEST(j.size() == 6u);
    BOOST_TEST(j.at("n").get<std::size_t>() == 101u);
    BOOST_TEST(j.at("core_mean").get<double>() == 0.);
    BOOST_TEST(j.at("core_sigma").get<double>() == 10.);
    BOOST_TEST(j.at("median").get<double>() == 10.);
    BOOST_TEST(j.at("half_width_68").get<double>() == 10.);
  }
  // On the values every |x| is beyond 3; in units of the core only the value at 50
  BOOST_TEST(val::sample_summary(v, val::tail_scale::values).at("tail_3").get<double>() == 1.);
  BOOST_TEST(val::sample_summary(v, val::tail_scale::core_sigmas).at("tail_3").get<double>() == 1. / 101.);
  // Core sigma 0: no value in units of the core, the tail is NaN; on the values it is not
  std::vector<double> const flat(10, 4.);
  BOOST_TEST(std::isnan(val::sample_summary(flat, val::tail_scale::core_sigmas).at("tail_3").get<double>()));
  BOOST_TEST(val::sample_summary(flat, val::tail_scale::values).at("tail_3").get<double>() == 1.);
  // An empty sample: n = 0, every statistic NaN
  auto const e = val::sample_summary({}, val::tail_scale::values);
  BOOST_TEST(e.at("n").get<std::size_t>() == 0u);
  for (auto const* key : {"core_mean", "core_sigma", "median", "half_width_68", "tail_3"}) {
    BOOST_TEST_INFO(key);
    BOOST_TEST(std::isnan(e.at(key).get<double>()));
  }
}

BOOST_AUTO_TEST_CASE(nan_as_null_in_a_summary) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  ufw::json j      = {{"a", nan}, {"b", {1.5, inf, -inf}}, {"c", {{"d", 2}, {"e", "x"}, {"f", nan}}}};
  val::nan_to_null(j);
  BOOST_TEST(j.at("a").is_null());
  BOOST_TEST(j.at("b")[0].get<double>() == 1.5);
  BOOST_TEST(j.at("b")[1].is_null());
  BOOST_TEST(j.at("b")[2].is_null());
  BOOST_TEST(j.at("c").at("d").get<int>() == 2);
  BOOST_TEST(j.at("c").at("e").get<std::string>() == "x");
  BOOST_TEST(j.at("c").at("f").is_null());
}

BOOST_AUTO_TEST_CASE(normal_path_of_two_spellings) {
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_validation_normal_path";
  std::filesystem::create_directories(dir);
  BOOST_TEST(val::normal_path("owner", (dir / "a.root").string())
             == val::normal_path("owner", (dir / "." / "x" / ".." / "a.root").string()));
  // A relative path is made absolute from the working directory
  BOOST_TEST(val::normal_path("owner", "a.root")
             == std::filesystem::weakly_canonical(std::filesystem::current_path() / "a.root").string());
  std::filesystem::remove_all(dir);
}

BOOST_AUTO_TEST_CASE(one_registry_of_output_paths) {
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_validation_claims";
  std::filesystem::create_directories(dir);
  auto const a = (dir / "a.root").string();
  // The registry is state of the global; here one built from its configuration, outliving the claims
  val::truth_comparison registry(ufw::config(ufw::json{{"min_purity", 0.5}}));
  {
    val::output_claims first;
    first.claim(registry, "module_a", a);
    // The same file, spelled otherwise, by an object of another module: refused, naming the holder
    val::output_claims other;
    auto const message = error_of([&] { other.claim(registry, "module_b", (dir / "." / "a.root").string()); });
    BOOST_TEST_INFO(message);
    BOOST_TEST(message.find("module_b: the output file") != std::string::npos);
    BOOST_TEST(message.find("instance of module_a") != std::string::npos);
    // The same object twice: refused too
    BOOST_CHECK_THROW(first.claim(registry, "module_a", a), std::invalid_argument);
    // Another file: accepted
    BOOST_CHECK_NO_THROW(other.claim(registry, "module_b", (dir / "b.root").string()));
    // The claims of one object go to one registry
    val::truth_comparison another(ufw::config(ufw::json{{"min_purity", 0.5}}));
    BOOST_CHECK_THROW(other.claim(another, "module_b", (dir / "c.root").string()), std::logic_error);
  }
  // The destructors freed the paths
  val::output_claims again;
  BOOST_CHECK_NO_THROW(again.claim(registry, "module_b", a));
  BOOST_CHECK_NO_THROW(again.claim(registry, "module_b", (dir / "b.root").string()));
  std::filesystem::remove_all(dir);
}

BOOST_AUTO_TEST_CASE(write_failure_is_logged_not_thrown) {
  std::string log;
  BOOST_CHECK_NO_THROW(
      log = log_of([] { val::log_write_failure("module_a", "summary", "/no/such/file.json", "the stream failed"); }));
  BOOST_TEST_INFO(log);
  BOOST_TEST(log.find("[error]") != std::string::npos);
  BOOST_TEST(log.find("module_a: the summary '/no/such/file.json' could not be written: the stream failed")
             != std::string::npos);
}

BOOST_AUTO_TEST_CASE(end_of_a_root_file) {
  // The objects of the file are written and the file is closed; nothing is logged as an error. (A write error of ROOT
  // cannot be produced here: ROOT does not open /dev/full.)
  auto const dir = std::filesystem::temp_directory_path() / "sandreco_validation_root_file";
  std::filesystem::create_directories(dir);
  auto const path = (dir / "v.root").string();
  std::string log;
  {
    std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "RECREATE"));
    BOOST_REQUIRE(f && !f->IsZombie());
    auto* h = new TH1D("h", "h", 10, 0., 1.); // owned by the file
    h->Fill(0.5);
    log = log_of([&] { val::close_root_file("module_a", *f, path); });
    BOOST_TEST(!f->IsOpen());
  }
  BOOST_TEST(log.find("[error]") == std::string::npos);
  std::unique_ptr<TFile> in(TFile::Open(path.c_str()));
  BOOST_REQUIRE(in && !in->IsZombie());
  auto* h = in->Get<TH1D>("h");
  BOOST_REQUIRE(h != nullptr);
  BOOST_TEST(h->GetEntries() == 1.);
  in.reset();
  std::filesystem::remove_all(dir);
}

FIX_TEST_EXIT
