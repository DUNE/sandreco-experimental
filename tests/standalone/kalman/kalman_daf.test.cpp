#define BOOST_TEST_MODULE kalman_daf
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_daf_toy.hpp"
#include "kalman_test_helpers.hpp"
#include <kalman/daf.hpp>
#include <kalman/filter.hpp>
#include <kalman/material.hpp>
#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/track.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace sand::tracker::kalman;
using namespace sand::tracker::kalman::test; // the toy (kalman_daf_toy.hpp) and the helpers

namespace {
  // Toy tracks per sample, chosen to keep the test within about 30 s in a Debug build.
  int constexpr N_FORWARD    = 250;
  int constexpr N_BACKWARD   = 200;
  int constexpr N_NOISE      = 250;
  int constexpr N_OUTLIER    = 50;
  int constexpr N_FINAL      = 60;
  int constexpr N_HYPOTHESIS = 40;

  /// Plain forward filter with the given candidate of each site, and smoother.
  std::vector<state> plain_fit(const state& prior, const std::vector<site>& sites, sand::field_probe& probe,
                               sand::material_probe& mb) {
    std::vector<filter_step> steps;
    state cur = prior;
    for (auto const& s : sites) {
      auto const pr = propagate(cur, s.z, mu, probe, mb, prop);
      BOOST_REQUIRE(pr);
      auto const& c   = s.candidates.front();
      auto const pred = wire_time(pr->out, c.wire, c.side, cal);
      auto const up   = update(pr->out, pred, c.tdc, cal.time_resolution * cal.time_resolution);
      steps.push_back({pr->out, up.out, pr->F});
      cur = up.out;
    }
    auto sm = smooth(steps);
    BOOST_REQUIRE(sm);
    return *sm;
  }

  /**
   * Limits of the checks on a sample. The pull widths are core widths (RMS of the pulls within +-4): the tails come
   * from the few tracks where the annealing ends in a wrong left-right combination, which the efficiency measures.
   * See docs/kalman_filter.md, sections "2.11 Deterministic annealing filter" and "5.4 Deterministic annealing filter on
   * toy tracks".
   */
  struct sample_limits {
    double min_efficiency;       ///< Fraction of sites beyond 0.5 mm with the true side at w > 0.5
    double max_mean;             ///< |pull mean| of x, y, tx, ty, q/p (at least 3 statistical errors, see below)
    double max_mean_t;           ///< |pull mean| of t
    double min_width, max_width; ///< Pull core width
    double min_chi2_ndf, max_chi2_ndf;
  };

  void check_lr_and_pulls(const daf_stats& st, const sample_limits& lim) {
    BOOST_CHECK_EQUAL(st.failures, 0);
    BOOST_CHECK_GT(st.efficiency_above(0.5), lim.min_efficiency);
    double const near = double(st.site_right[0]) / std::max(1, st.site_total[0]);
    BOOST_CHECK_GT(near, 0.3);
    BOOST_CHECK_LT(near, 0.7);
    for (unsigned int i = 0; i < s_dim; ++i) {
      // The statistical error of the mean is width / sqrt(N), 0.065-0.07 with 200-250 tracks: a limit of 0.1 would
      // be only 1.5 standard deviations, so the limit is at least 3 of them.
      double const stat     = 3. * st.pulls[i].core_width() / std::sqrt(st.pulls[i].m.n);
      double const max_mean = std::max(stat, i == T ? lim.max_mean_t : lim.max_mean);
      BOOST_CHECK_MESSAGE(std::abs(st.pulls[i].m.mean()) < max_mean,
                          "pull mean of " << par_names[i] << " " << st.pulls[i].m.mean());
      BOOST_CHECK_MESSAGE(st.pulls[i].core_width() > lim.min_width && st.pulls[i].core_width() < lim.max_width,
                          "pull core width of " << par_names[i] << " " << st.pulls[i].core_width());
    }
    BOOST_CHECK_GT(st.chi2_ndf.mean(), lim.min_chi2_ndf);
    BOOST_CHECK_LT(st.chi2_ndf.mean(), lim.max_chi2_ndf);
  }

  // Limits without noise; the targets are left-right near 100%, pull means within 0.1, widths 0.9-1.15 and
  // chi2/ndf near 1. Looser where noted:
  //  - efficiency 99%: with the true side given the ceiling is 99.85% (a true hit with a 3 sigma fluctuation is
  //    above the cutoff), and a few tracks end in a wrong combination of sides;
  //  - |mean| of the pulls: at least 3 statistical errors (see check_lr_and_pulls);
  //  - |mean| of the time pull up to 0.3: sites close to the wire, where the two sides share the weight, act as a
  //    measurement of the time at the wire and pull the time late (+0.19 sigma, 0.15 ns, with 1000 tracks);
  //  - chi2/ndf between 0.85 and 1.1: with the final pass it is 1.0 with the true sides given, 0.91-0.93 with the
  //    sides competing (sites near the wire, where the two sides share the weight, count as one measurement in ndf
  //    and contribute little to chi2).
  sample_limits const clean_limits{0.99, 0.1, 0.3, 0.9, 1.15, 0.85, 1.1};
  // Limits with noise on 20% of the planes; the target is pull widths 0.9-1.2. Looser where noted (and for the
  // reasons above): efficiency 97%, |mean| of the time pull up to 0.4.
  sample_limits const noise_limits{0.97, 0.1, 0.4, 0.9, 1.2, 0.85, 1.1};

  /// A short track with both sides per site, for the checks that do not need statistics.
  struct small_case {
    uniform_probe bf{B, 0., 0.};
    fixed_material mb{toy_layers()};
    std::vector<toy_hit> hits;
    std::vector<site> sites;
    state prior;

    explicit small_case(unsigned int seed, int direction = +1) {
      std::mt19937 rng(seed);
      hits  = make_track(random_start(direction, rng), bf.probe, mb.probe, rng);
      sites = ambiguous_sites(hits, 0., rng);
      prior = make_prior(hits.front().truth, rng);
    }
  };

  /// The two fits succeeded and gave the same result, bit for bit
  void check_same(const fitted& fa, const fitted& fb) {
    BOOST_REQUIRE(fa.ok() && fb.ok());
    auto const& a = fa.fit;
    auto const& b = fb.fit;
    BOOST_CHECK_EQUAL(a.iterations, b.iterations);
    BOOST_CHECK_EQUAL(a.converged, b.converged);
    BOOST_CHECK_EQUAL(a.chi2, b.chi2);
    BOOST_CHECK_EQUAL(a.ndf, b.ndf);
    BOOST_REQUIRE_EQUAL(a.states.size(), b.states.size());
    for (std::size_t k = 0; k < a.states.size(); ++k) {
      for (unsigned int i = 0; i < s_dim; ++i) {
        BOOST_CHECK_EQUAL(a.states[k].par[i], b.states[k].par[i]);
        for (unsigned int j = 0; j < s_dim; ++j) {
          BOOST_CHECK_EQUAL(a.states[k].cov(i, j), b.states[k].cov(i, j));
        }
      }
      for (std::size_t i = 0; i < a.weights[k].size(); ++i) {
        BOOST_CHECK_EQUAL(a.weights[k][i], b.weights[k][i]);
      }
    }
  }

  /// As check_same(), and the residuals, smoothed chi2 and skipped sites identical too: the whole result
  void check_identical(const fitted& a, const fitted& b) {
    check_same(a, b);
    BOOST_CHECK_EQUAL(a.fit.smoothed_chi2, b.fit.smoothed_chi2);
    BOOST_REQUIRE_EQUAL(a.fit.residuals.size(), b.fit.residuals.size());
    for (std::size_t k = 0; k < a.fit.residuals.size(); ++k) {
      BOOST_CHECK(a.fit.residuals[k] == b.fit.residuals[k]);
    }
    BOOST_CHECK(a.fit.skipped_sites == b.fit.skipped_sites);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(daf)

// The weight formula, and no 0 / 0 when every chi2 is far above the cutoff.
BOOST_AUTO_TEST_CASE(weights) {
  std::vector<double> const chi2{0.5, 4., 30.};
  for (double t : {81., 4., 1.}) {
    auto const w = daf_weights(chi2, t, 9.);
    double sum   = std::exp(-9. / (2. * t));
    for (double c : chi2) {
      sum += std::exp(-c / (2. * t));
    }
    for (std::size_t i = 0; i < chi2.size(); ++i) {
      BOOST_CHECK_CLOSE(w[i], std::exp(-chi2[i] / (2. * t)) / sum, 1e-10);
    }
  }
  // A single candidate at chi2 = cutoff has weight 1/2.
  BOOST_CHECK_CLOSE(daf_weights({9.}, 1., 9.)[0], 0.5, 1e-12);
  // Far beyond the cutoff: the weight vanishes, without underflow to 0 / 0.
  auto const far = daf_weights({1e5, 2e5}, 1., 9.);
  BOOST_CHECK_EQUAL(far[0], 0.);
  BOOST_CHECK_EQUAL(far[1], 0.);
  // Without cutoff the weights of the candidates add up to one, even if all are far away.
  auto const nocut = daf_weights({2e5, 2e5 + 2.}, 1., std::numeric_limits<double>::infinity());
  BOOST_CHECK_CLOSE(nocut[0] + nocut[1], 1., 1e-12);
  BOOST_CHECK_CLOSE(nocut[0] / nocut[1], std::exp(1.), 1e-9);
  // A non-finite chi2 gets weight 0.
  auto const nan = daf_weights({std::numeric_limits<double>::quiet_NaN(), 1.}, 1., 9.);
  BOOST_CHECK_EQUAL(nan[0], 0.);
  BOOST_CHECK_GT(nan[1], 0.9);
}

// 1. With the true side only and T = {1}, the DAF is the plain filter and smoother.
BOOST_AUTO_TEST_CASE(known_sides_equal_plain_fit) {
  uniform_probe bf(B, 0., 0.);
  fixed_material mb(toy_layers());
  std::mt19937 rng(101);
  for (int direction : {+1, -1}) {
    for (int k = 0; k < 10; ++k) {
      auto const hits  = make_track(random_start(direction, rng), bf.probe, mb.probe, rng);
      auto const sites = known_side_sites(hits);
      auto const prior = make_prior(hits.front().truth, rng);
      auto const ref   = plain_fit(prior, sites, bf.probe, mb.probe);

      // One pass, no extra iteration: the weights of the pass are all 1.
      // No final pass with an inflated prior: the plain filter uses the prior as it is.
      daf_config one        = standard_daf();
      one.temperatures      = {1.};
      one.max_iterations    = 0;
      one.final_prior_scale = 1.;
      // Without cutoff the weights stay at 1, so the fit converges after one pass whatever max_iterations.
      daf_config nocut        = standard_daf();
      nocut.temperatures      = {1.};
      nocut.chi2_cut          = std::numeric_limits<double>::infinity();
      nocut.final_prior_scale = 1.;
      // Same with the weights of the first pass from the prediction: without cutoff they are 1.
      daf_config predicted      = nocut;
      predicted.initial_weights = daf_initial_weights::prediction;
      for (auto const* cfg : {&one, &nocut, &predicted}) {
        auto const f = fit_sites(prior, sites, bf.probe, mb.probe, *cfg);
        BOOST_REQUIRE_MESSAGE(f.ok(), f.outcome.reason);
        auto const& res = f.fit;
        BOOST_CHECK_EQUAL(res.iterations, 1);
        BOOST_REQUIRE_EQUAL(res.states.size(), ref.size());
        for (std::size_t s = 0; s < ref.size(); ++s) {
          BOOST_CHECK_EQUAL(res.states[s].z, ref[s].z);
          for (unsigned int i = 0; i < s_dim; ++i) {
            double const tol = 1e-12 * std::max(1., std::abs(ref[s].par[i]));
            BOOST_CHECK_SMALL(res.states[s].par[i] - ref[s].par[i], tol);
            for (unsigned int j = 0; j < s_dim; ++j) {
              BOOST_CHECK_SMALL(res.states[s].cov(i, j) - ref[s].cov(i, j), 1e-12 * std::abs(ref[s].cov(i, i)));
            }
          }
        }
      }
      auto const f    = fit_sites(prior, sites, bf.probe, mb.probe, nocut);
      auto const& res = f.fit;
      BOOST_CHECK(res.converged);
      for (auto const& w : res.weights) {
        BOOST_CHECK_EQUAL(w.front(), 1.);
      }
      BOOST_CHECK_EQUAL(res.ndf, n_planes - 6.);
    }
  }
}

// 2. Left-right ambiguity resolved by the annealing, 1 GeV/c muons.
BOOST_AUTO_TEST_CASE(left_right) {
  auto const st = run_sample(+1, 0., N_FORWARD, 2024);
  st.print("left-right, forward tracks");
  check_lr_and_pulls(st, clean_limits);
}

// 3. Noise digits on 20% of the planes.
BOOST_AUTO_TEST_CASE(noise) {
  auto const st = run_sample(+1, 0.2, N_NOISE, 3033);
  st.print("left-right with 20% noise");
  BOOST_CHECK_GT(st.noise_weight.n, 0.);
  BOOST_CHECK_LT(st.noise_weight.mean(), 0.05);
  check_lr_and_pulls(st, noise_limits);
}

// Final pass with the prior covariance inflated: with the true sides and the informative seed of the toy, the filter
// chi2 has mean ndf. Without it (final_prior_scale = 1) the seed counts as a measurement and chi2/ndf is about
// sum(w) / (sum(w) - 6). With a seed that is diffuse to begin with, the final pass changes nothing on average.
BOOST_AUTO_TEST_CASE(final_pass_chi2) {
  uniform_probe bf(B, 0., 0.);
  fixed_material mb(toy_layers());
  std::mt19937 rng(6066);
  moments with_final, without_final, diffuse_seed, smoothed;
  daf_config cfg             = standard_daf();
  cfg.chi2_cut               = std::numeric_limits<double>::infinity(); // weights 1: the plain filter, iterated
  daf_config no_final        = cfg;
  no_final.final_prior_scale = 1.;
  for (int k = 0; k < N_FINAL; ++k) {
    auto const hits  = make_track(random_start(+1, rng), bf.probe, mb.probe, rng);
    auto const sites = known_side_sites(hits);
    auto const prior = make_prior(hits.front().truth, rng);
    auto const fa    = fit_sites(prior, sites, bf.probe, mb.probe, cfg);
    auto const fb    = fit_sites(prior, sites, bf.probe, mb.probe, no_final);
    auto const fc    = fit_sites(make_prior(hits.front().truth, rng, 1e4), sites, bf.probe, mb.probe, no_final);
    BOOST_REQUIRE_MESSAGE(fa.ok() && fb.ok() && fc.ok(), fa.outcome.reason << fb.outcome.reason << fc.outcome.reason);
    auto const& a = fa.fit;
    auto const& b = fb.fit;
    auto const& c = fc.fit;
    BOOST_CHECK_EQUAL(a.ndf, n_planes - 6.);
    BOOST_CHECK_EQUAL(a.iterations, b.iterations + 1);
    with_final.add(a.chi2 / a.ndf);
    without_final.add(b.chi2 / b.ndf);
    diffuse_seed.add(c.chi2 / c.ndf);
    smoothed.add(a.smoothed_chi2 / a.ndf);
  }
  BOOST_TEST_MESSAGE("true sides, informative seed: chi2/ndf mean "
                     << with_final.mean() << " (width " << with_final.width() << ") with the final pass, "
                     << without_final.mean() << " without; diffuse seed without final pass " << diffuse_seed.mean()
                     << "; smoothed residuals " << smoothed.mean());
  // Statistical error of the mean: sqrt(2 / 24 / N) = 0.03
  BOOST_CHECK_CLOSE(with_final.mean(), 1., 8.);
  BOOST_CHECK_CLOSE(diffuse_seed.mean(), 1., 8.);
  BOOST_CHECK_GT(without_final.mean(), 1.1);
  // The smoothed residuals follow part of the scattering: their chi2 is smaller.
  BOOST_CHECK_LT(smoothed.mean(), with_final.mean());
}

// 4. One TDC shifted by 20 sigma gets no weight, and the track is still fitted.
BOOST_AUTO_TEST_CASE(outlier) {
  uniform_probe bf(B, 0., 0.);
  fixed_material mb(toy_layers());
  std::mt19937 rng(4044);
  std::size_t const shifted = n_planes / 2;
  moments w_true, w_other;
  double w_max       = 0.;
  int n_ok           = 0;
  int const n_tracks = N_OUTLIER;
  for (int k = 0; k < n_tracks; ++k) {
    auto hits = make_track(random_start(+1, rng), bf.probe, mb.probe, rng);
    hits[shifted].tdc += 20. * cal.time_resolution;
    auto const sites = ambiguous_sites(hits, 0., rng);
    auto const prior = make_prior(hits.front().truth, rng);
    auto const f     = fit_sites(prior, sites, bf.probe, mb.probe, standard_daf());
    BOOST_CHECK_MESSAGE(f.ok(), f.outcome.reason);
    if (!f.ok()) {
      continue;
    }
    auto const& res = f.fit;
    ++n_ok;
    for (std::size_t i = 0; i < 2; ++i) {
      double const w = res.weights[shifted][i];
      (sites[shifted].candidates[i].side == hits[shifted].side ? w_true : w_other).add(w);
      w_max = std::max(w_max, w);
    }
    BOOST_CHECK_LT(res.weights[shifted][0], 0.01);
    BOOST_CHECK_LT(res.weights[shifted][1], 0.01);
  }
  BOOST_TEST_MESSAGE("outlier (+20 sigma on site " << shifted << "), " << n_ok << " fits: mean weight of the true "
                                                   << "side " << w_true.mean() << ", of the other side "
                                                   << w_other.mean() << ", largest " << w_max);
  BOOST_CHECK_EQUAL(n_ok, n_tracks);
}

// 5. A particle moving towards smaller z, sites ordered along its motion.
BOOST_AUTO_TEST_CASE(backward_track) {
  auto const st = run_sample(-1, 0., N_BACKWARD, 5055);
  st.print("left-right, backward tracks");
  check_lr_and_pulls(st, clean_limits);
}

// Failures are reported with a status and a reason, never with an exception.
BOOST_AUTO_TEST_CASE(failures) {
  small_case c(606);
  auto fit = [&](const state& prior, const std::vector<site>& sites, const daf_config& cfg = standard_daf(),
                 const propagator_config& pc = prop) {
    return fit_sites(prior, sites, c.bf.probe, c.mb.probe, cfg, pc);
  };
  auto const good = fit(c.prior, c.sites);
  BOOST_REQUIRE_MESSAGE(good.ok(), good.outcome.reason);
  BOOST_CHECK(good.outcome.status == daf_status::ok);
  BOOST_CHECK(good.outcome.reason.empty());
  BOOST_CHECK(good.fit.skipped_sites.empty());

  // Invalid configuration
  for (auto change : std::vector<void (*)(daf_config&)>{
           [](daf_config& d) { d.temperatures.clear(); }, [](daf_config& d) { d.temperatures = {9., 0.}; },
           [](daf_config& d) { d.chi2_cut = 0.; }, [](daf_config& d) { d.max_iterations = -1; },
           [](daf_config& d) { d.convergence_threshold = 0.; }, [](daf_config& d) { d.min_weight = 1.; },
           [](daf_config& d) { d.final_prior_scale = 0.5; }}) {
    daf_config cfg = standard_daf();
    change(cfg);
    BOOST_CHECK(check(cfg));
    auto const r = fit(c.prior, c.sites, cfg);
    BOOST_CHECK(!r.ok());
    BOOST_CHECK(r.outcome.status == daf_status::invalid_config);
    BOOST_TEST_MESSAGE("invalid config: " << r.outcome.reason);
  }
  BOOST_CHECK(!check(standard_daf()));
  // No default values: a value-initialised configuration has no temperatures and is invalid
  BOOST_CHECK(check(daf_config{}));
  // Calibration and propagator settings without values (value-initialised, zero) are an invalid configuration too,
  // reported in the outcome
  for (auto const& r : {fit_sites(c.prior, c.sites, c.bf.probe, c.mb.probe, standard_daf(), propagator_config{}), [&] {
                          track trk{mu, c.sites, {}};
                          auto out =
                              daf_fit(trk, c.prior, c.bf.probe, c.mb.probe, reco_calibration{}, prop, standard_daf());
                          return fitted{std::move(out), std::move(trk.fit)};
                        }()}) {
    BOOST_CHECK(r.outcome.status == daf_status::invalid_config);
    BOOST_TEST_MESSAGE("invalid settings: " << r.outcome.reason);
  }

  // Invalid input
  std::vector<std::vector<site>> bad_inputs;
  bad_inputs.push_back({});
  bad_inputs.push_back(c.sites);
  std::swap(bad_inputs.back()[3], bad_inputs.back()[4]); // not ordered along the motion
  bad_inputs.push_back(c.sites);
  bad_inputs.back()[5].candidates.clear(); // empty site
  bad_inputs.push_back(c.sites);
  bad_inputs.back()[5].candidates[0].side = 0; // no side
  bad_inputs.push_back(c.sites);
  bad_inputs.back()[5].z += 1.; // wire not on the plane of the site
  bad_inputs.push_back(c.sites);
  bad_inputs.back()[5].z = bad_inputs.back()[4].z; // two sites on the same plane
  for (auto const& sites : bad_inputs) {
    auto const r = fit(c.prior, sites);
    BOOST_CHECK(!r.ok());
    BOOST_CHECK(r.outcome.status == daf_status::invalid_input);
    BOOST_CHECK(r.fit.states.empty());
    BOOST_TEST_MESSAGE("invalid input: " << r.outcome.reason);
  }
  // Same sites for a particle moving the other way: not ordered along its motion
  state reversed     = c.prior;
  reversed.direction = -1;
  BOOST_CHECK(fit(reversed, c.sites).outcome.status == daf_status::invalid_input);
  // A particle hypothesis without charge, or with a negative mass, is invalid input of the track (propagate() would
  // throw)
  for (auto const& hyp : {particle_hypothesis{mu.mass, 0.}, particle_hypothesis{-1., 1.}}) {
    auto const r = fit_sites(c.prior, c.sites, c.bf.probe, c.mb.probe, standard_daf(), prop, hyp);
    BOOST_CHECK(r.outcome.status == daf_status::invalid_input);
    BOOST_TEST_MESSAGE("invalid hypothesis: " << r.outcome.reason);
  }

  // Propagation failure: a slope limit the track exceeds
  auto const steep = fit(c.prior, c.sites, standard_daf(), {50., 1e-6});
  BOOST_CHECK(!steep.ok());
  BOOST_CHECK(steep.outcome.status == daf_status::propagation_failed);
  BOOST_TEST_MESSAGE("propagation: " << steep.outcome.reason);

  // Covariance not positive definite
  state singular  = c.prior;
  singular.cov    = sym_matrix_t();
  auto const sing = fit(singular, c.sites);
  BOOST_CHECK(!sing.ok());
  BOOST_CHECK(sing.outcome.status == daf_status::not_positive_definite);
  state indefinite     = c.prior;
  indefinite.cov(X, Y) = 2. * indefinite.cov(X, X);
  auto const indef     = fit(indefinite, c.sites);
  BOOST_CHECK(indef.outcome.status == daf_status::not_positive_definite);
  BOOST_TEST_MESSAGE("not positive definite: " << indef.outcome.reason);

  // A site whose digit is 40 sigma late: its weights vanish during the annealing, it is skipped in the last pass and
  // recorded, and the track is still fitted.
  auto off = c.sites;
  for (auto& cand : off[10].candidates) {
    cand.tdc += 40. * cal.time_resolution;
  }
  auto const fskip = fit(c.prior, off);
  BOOST_REQUIRE_MESSAGE(fskip.ok(), fskip.outcome.reason);
  auto const& skip = fskip.fit;
  BOOST_REQUIRE_EQUAL(skip.skipped_sites.size(), 1u);
  BOOST_CHECK_EQUAL(skip.skipped_sites.front(), 10u);
  BOOST_CHECK_LT(skip.weights[10][0], 1e-100);
  BOOST_CHECK_LT(skip.weights[10][1], 1e-100);
  BOOST_CHECK_EQUAL(skip.states.size(), off.size());

  // Every site far off, alternately early and late: after the first pass no candidate is left.
  auto all_off = c.sites;
  for (std::size_t k = 0; k < all_off.size(); ++k) {
    for (auto& cand : all_off[k].candidates) {
      cand.tdc += k % 2 ? 1e4 : -1e4;
    }
  }
  auto const none = fit(c.prior, all_off);
  BOOST_CHECK(!none.ok());
  BOOST_CHECK(none.outcome.status == daf_status::no_measurements);
  BOOST_TEST_MESSAGE("no measurements: " << none.outcome.reason);
  // After a failure the result of the track is empty
  BOOST_CHECK(none.fit.states.empty());
  BOOST_CHECK(none.fit.weights.empty());
  BOOST_CHECK_EQUAL(none.fit.iterations, 0);
}

// The candidates of a site are linearised at the same point: their order does not change the result.
BOOST_AUTO_TEST_CASE(candidate_order) {
  small_case c(707);
  auto swapped = c.sites;
  for (auto& s : swapped) {
    std::reverse(s.candidates.begin(), s.candidates.end());
  }
  auto const fa = fit_sites(c.prior, c.sites, c.bf.probe, c.mb.probe, standard_daf());
  auto const fb = fit_sites(c.prior, swapped, c.bf.probe, c.mb.probe, standard_daf());
  BOOST_REQUIRE(fa.ok() && fb.ok());
  auto const& a = fa.fit;
  auto const& b = fb.fit;
  BOOST_CHECK_EQUAL(a.iterations, b.iterations);
  for (std::size_t k = 0; k < a.states.size(); ++k) {
    BOOST_CHECK_CLOSE(a.weights[k][0], b.weights[k][1], 1e-6);
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_SMALL(a.states[k].par[i] - b.states[k].par[i], 1e-9 * std::sqrt(a.states[k].cov(i, i)));
    }
  }
}

// A prior upstream of the first site: the reference is propagated back to the initial plane.
BOOST_AUTO_TEST_CASE(prior_off_the_first_site) {
  small_case c(808);
  auto const fat = fit_sites(c.prior, c.sites, c.bf.probe, c.mb.probe, standard_daf());
  auto const up  = propagate(c.prior, c.prior.z - 30., mu, c.bf.probe, c.mb.probe, prop);
  BOOST_REQUIRE(up);
  auto const fbefore = fit_sites(up->out, c.sites, c.bf.probe, c.mb.probe, standard_daf());
  BOOST_REQUIRE(fat.ok() && fbefore.ok());
  auto const& at_site = fat.fit;
  auto const& before  = fbefore.fit;
  for (std::size_t k = 0; k < c.sites.size(); ++k) {
    BOOST_CHECK_SMALL(at_site.weights[k][0] - before.weights[k][0], 1e-4);
    BOOST_CHECK_SMALL(at_site.states[k].par[X] - before.states[k].par[X], 1e-3);
  }
}

// 6. session.fit is daf_fit with the probe and the settings of the session: same code, so identical results. It
// replaces engine.fit of the old API: the engine no longer fits.
BOOST_AUTO_TEST_CASE(session_fit_matches_free_function) {
  small_case c(909);
  // Settings other than those of the toy, so that the check sees that the session uses its own
  reco_calibration const scal{0.05, 200., 3., 0.};
  propagator_config const sprop{25., 1e3};
  daf_config sdaf            = standard_daf();
  sdaf.temperatures          = {50., 5., 1.};
  sdaf.chi2_cut              = 12.;
  sdaf.max_iterations        = 4;
  sdaf.convergence_threshold = 0.01;
  sdaf.min_weight            = 1e-4;
  sdaf.anneal_variance       = false;
  sdaf.initial_weights       = daf_initial_weights::prediction;
  sdaf.final_prior_scale     = 100.;
  session s(sand::field_probe(c.bf.field), sprop, scal, sdaf);

  // The session holds a copy of the DAF settings
  auto const& ds = s.daf_settings();
  BOOST_CHECK(ds.temperatures == std::vector<double>({50., 5., 1.}));
  BOOST_CHECK_EQUAL(ds.chi2_cut, 12.);
  BOOST_CHECK_EQUAL(ds.max_iterations, 4);
  BOOST_CHECK_EQUAL(ds.convergence_threshold, 0.01);
  BOOST_CHECK_EQUAL(ds.min_weight, 1e-4);
  BOOST_CHECK(!ds.anneal_variance);
  BOOST_CHECK(ds.initial_weights == daf_initial_weights::prediction);
  BOOST_CHECK_EQUAL(ds.final_prior_scale, 100.);

  track trk{mu, c.sites, {}};
  auto const out = s.fit(trk, c.prior, c.mb.probe);
  track ref{mu, c.sites, {}};
  sand::field_probe probe(c.bf.field);
  auto const ref_out = daf_fit(ref, c.prior, probe, c.mb.probe, scal, sprop, sdaf);
  fitted const a{out, trk.fit};
  fitted const b{ref_out, ref.fit};
  check_identical(a, b);

  // The settings are used: with those of the toy the result differs.
  auto const other = fit_sites(c.prior, c.sites, c.bf.probe, c.mb.probe, standard_daf());
  BOOST_REQUIRE(other.ok());
  BOOST_CHECK_NE(a.fit.chi2, other.fit.chi2);

  // A second fit of the same track overwrites the result: same input, same result
  auto const again = s.fit(trk, c.prior, c.mb.probe);
  check_same(fitted{again, trk.fit}, b);

  // An unbound session throws
  session unbound;
  BOOST_CHECK_THROW(unbound.fit(trk, c.prior, c.mb.probe), std::logic_error);
  BOOST_CHECK_THROW(unbound.daf_settings(), std::logic_error);
}

// session.fit(trk, seed) uses the material of the session: identical, bit for bit, to daf_fit() with a probe of the
// same budget; without material, to daf_fit() with an empty fixed_material_budget (the "none" material model). The
// overload with a probe uses that probe and ignores the material of the session.
BOOST_AUTO_TEST_CASE(session_fit_with_own_material) {
  small_case c(911);
  sand::field_probe probe(c.bf.field);
  auto const reference = [&](sand::material_probe& material) {
    track ref{mu, c.sites, {}};
    auto const out = daf_fit(ref, c.prior, probe, material, cal, prop, standard_daf());
    return fitted{out, ref.fit};
  };
  auto const fit_with = [&](session& s) {
    track trk{mu, c.sites, {}};
    auto const out = s.fit(trk, c.prior);
    return fitted{out, trk.fit};
  };

  // The toy material, held by the session
  session with(sand::field_probe(c.bf.field), sand::material_probe(c.mb.budget), prop, cal, standard_daf());
  BOOST_CHECK(with.has_material());
  auto const a = fit_with(with);
  check_identical(a, reference(c.mb.probe));

  // No material: as an empty budget passed by hand
  session without(sand::field_probe(c.bf.field), prop, cal, standard_daf());
  BOOST_CHECK(!without.has_material());
  fixed_material empty({});
  auto const b = fit_with(without);
  check_identical(b, reference(empty.probe));
  // and the material matters: the two fits differ
  BOOST_CHECK_NE(a.fit.chi2, b.fit.chi2);

  // An explicit probe replaces the material of the session
  track trk{mu, c.sites, {}};
  auto const out = with.fit(trk, c.prior, empty.probe);
  check_identical(fitted{out, trk.fit}, b);

  // An unbound session throws, without an explicit probe too
  session unbound;
  BOOST_CHECK_THROW(unbound.fit(trk, c.prior), std::logic_error);
}

// The particle hypothesis comes from the track. One session fits the same proton track (1 GeV/c, true sides, weights
// 1) with track.hypothesis = proton and = muon:
//  - each fit is identical, bit for bit, to daf_fit() with that hypothesis, a probe of the same field and the same
//    settings;
//  - the two fits differ, and the times move as the kinematics says. The TDC times are fixed, so with the slower
//    hypothesis (the proton) the track must start earlier: its time on the first site is earlier, and on the last site
//    later, than with the muon. The time elapsed from the first to the last site differs between the two fits by the
//    difference of the times of flight, L (1/beta_p - 1/beta_mu) / c, computed here from the masses and the momentum.
BOOST_AUTO_TEST_CASE(hypothesis_from_track) {
  uniform_probe bf(B, 0., 0.);
  fixed_material mb(toy_layers());
  daf_config cfg = standard_daf();
  cfg.chi2_cut   = std::numeric_limits<double>::infinity(); // weights 1: the plain filter, iterated
  session s(sand::field_probe(bf.field), prop, cal, cfg);
  std::mt19937 rng(1212);
  auto const hits  = make_track(random_start(+1, rng), bf.probe, mb.probe, rng, proton);
  auto const sites = known_side_sites(hits);
  auto const prior = make_prior(hits.front().truth, rng);

  track as_proton{proton, sites, {}};
  track as_muon{mu, sites, {}};
  auto const op = s.fit(as_proton, prior, mb.probe);
  auto const om = s.fit(as_muon, prior, mb.probe);
  BOOST_REQUIRE_MESSAGE(op.ok() && om.ok(), op.reason << om.reason);

  // Identical to the free function with the hypothesis of the track
  sand::field_probe probe(bf.field);
  for (auto const* t : {&as_proton, &as_muon}) {
    track ref{t->hypothesis, sites, {}};
    auto const out = daf_fit(ref, prior, probe, mb.probe, cal, prop, cfg);
    check_identical(fitted{daf_outcome{daf_status::ok, {}}, t->fit}, fitted{out, ref.fit});
  }

  // The hypothesis changes the result
  auto const& p0 = as_proton.fit.states.front();
  auto const& m0 = as_muon.fit.states.front();
  auto const& p1 = as_proton.fit.states.back();
  auto const& m1 = as_muon.fit.states.back();
  BOOST_CHECK_NE(p0.par[T], m0.par[T]);
  BOOST_CHECK_NE(p0.par[QOP], m0.par[QOP]);
  BOOST_CHECK_NE(as_proton.fit.chi2, as_muon.fit.chi2);
  // The proton is slower: earlier on the first site, later on the last
  BOOST_CHECK_LT(p0.par[T], m0.par[T]);
  BOOST_CHECK_GT(p1.par[T], m1.par[T]);

  // Time of flight from the first to the last site expected for a fit, from its own smoothed states and its
  // hypothesis: on each gap between two sites, dz |v| (1/beta) / c with |v| and 1/beta = sqrt(1 + m^2 / p^2) averaged
  // over the two ends, p = |q| / |q/p| (the trapezoidal rule; the energy loss is a step at the centre of a gap, which
  // the average of the two ends takes exactly).
  auto time_of_flight = [](const track& t) {
    auto const& st = t.fit.states;
    double tof     = 0.;
    for (std::size_t k = 1; k < st.size(); ++k) {
      double sum = 0.;
      for (auto const* x : {&st[k - 1], &st[k]}) {
        double const v = std::sqrt(1. + x->par[TX] * x->par[TX] + x->par[TY] * x->par[TY]);
        double const p = momentum(*x, t.hypothesis);
        sum += 0.5 * v * std::sqrt(1. + t.hypothesis.mass * t.hypothesis.mass / (p * p));
      }
      tof += std::abs(st[k].z - st[k - 1].z) * sum / CLHEP::c_light;
    }
    return tof;
  };
  double const expected = time_of_flight(as_proton) - time_of_flight(as_muon);
  double const elapsed  = (p1.par[T] - p0.par[T]) - (m1.par[T] - m0.par[T]);
  // Order of magnitude without the fit: the 1.47 m of the toy at 1 GeV/c, (1/beta_p - 1/beta_mu) L / c = 1.79 ns
  double const p_start  = momentum(hits.front().truth, proton);
  double const estimate = 1470. * CLHEP::mm / CLHEP::c_light
                        * (std::sqrt(1. + proton.mass * proton.mass / (p_start * p_start))
                           - std::sqrt(1. + mu.mass * mu.mass / (p_start * p_start)));
  BOOST_TEST_MESSAGE("first site: t(proton) - t(muon) = " << p0.par[T] - m0.par[T] << " ns; last site: "
                                                          << p1.par[T] - m1.par[T] << " ns; elapsed time, proton "
                                                          << "minus muon: " << elapsed << " ns, expected " << expected
                                                          << " ns from the fitted momenta, " << estimate
                                                          << " ns at the true momentum of the start");
  // Order of magnitude: 1/beta_p - 1/beta_mu = 0.366 at 1 GeV/c, so 1.79 ns over 1.47 m. The fitted momentum differs
  // from the true one by the resolution (about 2%) and the proton loses 3% of its momentum in the layers; each 1% on
  // p changes 1/beta_p by 0.0064, 1.7% of the difference. 5% covers both.
  BOOST_CHECK_CLOSE(expected, estimate, 5.);
  // The elapsed times follow the hypothesis of each fit. If the fit ignored track.hypothesis the two fits would be
  // the same and elapsed would be 0. The trapezoidal rule is exact for the steps of the energy loss and has an error
  // of order (dz / R)^2 from the curvature, below 1e-4 here: 0.1% leaves a margin of ten.
  BOOST_CHECK_CLOSE(elapsed, expected, 0.1);

  // chi2/ndf of protons fitted as protons and as muons, printed for information
  moments chi2_proton, chi2_muon;
  for (int k = 0; k < N_HYPOTHESIS; ++k) {
    auto const h  = make_track(random_start(+1, rng), bf.probe, mb.probe, rng, proton);
    auto const st = known_side_sites(h);
    auto const pr = make_prior(h.front().truth, rng);
    track tp{proton, st, {}};
    track tm{mu, st, {}};
    if (s.fit(tp, pr, mb.probe).ok() && s.fit(tm, pr, mb.probe).ok()) {
      chi2_proton.add(tp.fit.chi2 / tp.fit.ndf);
      chi2_muon.add(tm.fit.chi2 / tm.fit.ndf);
    }
  }
  BOOST_TEST_MESSAGE(chi2_proton.n << " protons of 1 GeV/c: chi2/ndf mean " << chi2_proton.mean()
                                   << " with the proton hypothesis, " << chi2_muon.mean() << " with the muon one");
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
