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
#include <string>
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
  int constexpr N_DIRECTION  = 20;

  /// Plain forward filter with the given candidate of each site, and smoother, with the traversed radiation lengths
  /// of daf_fit(): the material along the straight line of the prior from the first to the last site.
  std::vector<state> plain_fit(const state& prior, const std::vector<site>& sites, sand::field_probe& probe,
                               sand::material_probe& mb) {
    std::vector<filter_step> steps;
    state cur      = prior;
    double const dz = sites.front().z - prior.z;
    sand::pos_3d const first(prior.par[X] + prior.par[TX] * dz, prior.par[Y] + prior.par[TY] * dz, sites.front().z);
    double const t = mb.radiation_lengths(first, prior.par[TX], prior.par[TY], prior.direction, sites.back().z);
    for (auto const& s : sites) {
      auto const pr = propagate(cur, s.z, mu, probe, mb, t, prop);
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
   * See docs/kalman/daf.md, and docs/kalman/validation.md, section "Deterministic annealing filter on toy tracks".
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

  /**
   * A proton that stops in the toy, moving towards larger z: on its last plane (23) it has kinetic energy t_end, and
   * the graphite layer between planes 23 and 24 stops it. The true track is built from the end, propagated towards
   * smaller z: the energy lost in each layer is gained back, so the true momentum on plane 0 follows (about 85 MeV of
   * kinetic energy for t_end = 10 MeV). No multiple scattering on the true track: the mean trajectory, with the TDC
   * smeared. The hits are in the order of the motion, planes 0 to 23.
   */
  struct stopping_case {
    static constexpr int last_plane = 23;
    uniform_probe bf{B, 0., 0.};
    fixed_material mb{toy_layers()};
    std::vector<toy_hit> hits;

    stopping_case(unsigned int seed, double t_end) {
      std::mt19937 rng(seed);
      std::normal_distribution<double> g(0., 1.);
      double const p_end = std::sqrt(t_end * (t_end + 2. * proton.mass));
      state truth;
      truth.direction = +1;
      truth.z         = plane_z(last_plane);
      truth.par[X]    = 100. * g(rng);
      truth.par[Y]    = 100. * g(rng);
      truth.par[TX]   = 0.1 * g(rng);
      truth.par[TY]   = 0.1 * g(rng);
      truth.par[QOP]  = 1. / p_end;
      truth.par[T]    = 50. * g(rng);
      std::vector<state> states{truth};
      for (int i = last_plane - 1; i >= 0; --i) {
        auto const r = propagate(states.back(), plane_z(i), proton, bf.probe, mb.probe, t_tracker, prop);
        BOOST_REQUIRE(r);
        states.push_back(r->out);
      }
      std::reverse(states.begin(), states.end());
      for (std::size_t i = 0; i < states.size(); ++i) {
        auto const& s   = states[i];
        double const a  = plane_angle(int(i));
        double const wc = wire_pitch * std::round(across(a, s.par[X], s.par[Y]) / wire_pitch);
        toy_hit h{s, make_wire(s.z, a, wc), int(i)};
        double d, L;
        detail::wire_distance(s.par, h.wire, d, L);
        h.side  = d >= 0 ? +1 : -1;
        h.drift = std::abs(d);
        h.tdc   = wire_time(s, h.wire, h.side, cal).value + cal.time_resolution * g(rng);
        hits.push_back(h);
      }
    }
  };

  /// Seed for a proton of momentum p: the covariance of prior_cov() with sigma(q/p) = qop_fraction |q/p|.
  sym_matrix_t proton_seed_cov(const state& truth, double qop_fraction) {
    sym_matrix_t c = prior_cov();
    c(QOP, QOP)    = std::pow(qop_fraction * truth.par[QOP], 2);
    return c;
  }

  /// The sites in reverse order: from the last site along the motion to the first.
  std::vector<site> reversed(std::vector<site> sites) {
    std::reverse(sites.begin(), sites.end());
    return sites;
  }

  /// daf_fit() on a track with hypothesis hyp and the settings of the toy, in the direction dir.
  fitted fit_in_direction(const state& seed, const std::vector<site>& sites, sand::field_probe& probe,
                          sand::material_probe& mb, fit_direction dir, const particle_hypothesis& hyp = mu) {
    track trk{hyp, sites, {}};
    auto outcome = daf_fit(trk, seed, probe, mb, cal, prop, standard_daf(), dir);
    return {std::move(outcome), std::move(trk.fit)};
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

// A hypothesis outside the energy-loss model (an electron built by hand) is a usage error, not a failure of the track:
// daf_fit() and session::fit() throw before any propagation, with or without material. The muon is fitted.
BOOST_AUTO_TEST_CASE(light_hypothesis_rejected) {
  small_case c(606);
  particle_hypothesis const electron{CLHEP::electron_mass_c2, 1.};
  fixed_material empty({});
  auto rejected = [](auto&& f) {
    try {
      f();
    } catch (const std::invalid_argument& e) {
      return std::string(e.what()).find("issue 174") != std::string::npos;
    }
    return false;
  };
  for (auto* mb : {&c.mb, &empty}) {
    BOOST_CHECK(rejected([&] { fit_sites(c.prior, c.sites, c.bf.probe, mb->probe, standard_daf(), prop, electron); }));
    BOOST_CHECK(fit_sites(c.prior, c.sites, c.bf.probe, mb->probe, standard_daf(), prop, mu).ok());
  }
  session with(sand::field_probe(c.bf.field), sand::material_probe(c.mb.budget), prop, cal, standard_daf());
  session without(sand::field_probe(c.bf.field), prop, cal, standard_daf());
  for (auto* s : {&with, &without}) {
    track trk{electron, c.sites, {}};
    BOOST_CHECK(rejected([&] { s->fit(trk, c.prior); }));
    BOOST_CHECK(trk.fit.states.empty());
    track good{mu, c.sites, {}};
    BOOST_CHECK(s->fit(good, c.prior).ok());
  }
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
  auto const up  = propagate(c.prior, c.prior.z - 30., mu, c.bf.probe, c.mb.probe, t_tracker, prop);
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
  reco_calibration const scal{{0.05}, 200., 3., 0.};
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

// 7. Fit against the motion: a proton that stops in the toy (stopping_case, kinetic energy 10 MeV on its last site,
// about 85 MeV on the first). Fitted along the motion from a seed with a momentum 2% low it stops in the material
// before the last site: the known limit of the direction along the motion (docs/kalman/daf.md, section "Fit
// direction"). Fitted against the motion, from a seed on the last site, the energy only grows: the fit succeeds, the
// q/p error contracts along it, and the momentum on the first site is right within the errors of the fit.
BOOST_AUTO_TEST_CASE(stopping_proton_against_the_motion) {
  std::mt19937 rng(1313);
  std::normal_distribution<double> g(0., 1.);
  moments dp;
  int n_along_failed = 0;
  for (int k = 0; k < N_DIRECTION; ++k) {
    stopping_case c(7000 + k, 10.);
    // The true proton stops in the next layer, before plane 24
    BOOST_REQUIRE(!propagate(c.hits.back().truth, plane_z(stopping_case::last_plane + 1), proton, c.bf.probe,
                             c.mb.probe, t_tracker, prop));
    auto const sites = ambiguous_sites(c.hits, 0., rng);

    // Along the motion, the seed on the first site: the true state with the momentum 2% low
    state low = c.hits.front().truth;
    low.par[QOP] /= 0.98;
    low.cov       = proton_seed_cov(low, 0.1);
    auto const fw = fit_in_direction(low, sites, c.bf.probe, c.mb.probe, fit_direction::along_motion, proton);
    // It fails on 18 of these 20 tracks; on the other two the updates of the first pass raise the momentum in time.
    // The first track is the documented case. A failure is always a propagation that stops in the material.
    if (!fw.ok()) {
      BOOST_CHECK_MESSAGE(fw.outcome.status == daf_status::propagation_failed,
                          "track " << k << ", along the motion with the momentum 2% low: " << fw.outcome.reason);
      ++n_along_failed;
    }
    if (k == 0) {
      BOOST_CHECK(fw.outcome.status == daf_status::propagation_failed);
      BOOST_TEST_MESSAGE("along the motion, momentum 2% low: " << fw.outcome.reason);
    }

    // Against the motion, the seed on the last site: the true state smeared with its covariance, sigma(q/p) 10% of
    // q/p
    auto const& end = c.hits.back().truth;
    state seed      = end;
    seed.cov        = proton_seed_cov(end, 0.1);
    for (unsigned int i = 0; i < s_dim; ++i) {
      seed.par[i] += std::sqrt(seed.cov(i, i)) * g(rng);
    }
    auto const bw =
        fit_in_direction(seed, reversed(sites), c.bf.probe, c.mb.probe, fit_direction::against_motion, proton);
    BOOST_REQUIRE_MESSAGE(bw.ok(), "track " << k << ", against the motion: " << bw.outcome.reason);
    auto const& res = bw.fit;
    BOOST_CHECK(res.direction == fit_direction::against_motion);
    BOOST_REQUIRE_EQUAL(res.states.size(), sites.size());
    // The states follow the order of the sites as given: the first site along the motion is the last one
    BOOST_CHECK_EQUAL(res.states.front().z, plane_z(stopping_case::last_plane));
    BOOST_CHECK_EQUAL(res.states.back().z, plane_z(0));

    // The q/p error contracts along the fit. Across a layer, in the order of the fit, the proton gains energy and
    // sigma(q/p) / |q/p| falls (from 0.42 to 0.062 across the first layer of the first track). Between two layers
    // q/p is constant on the track (no energy loss, no noise on q/p), so it stays the same, up to the rounding of the
    // smoother, which inverts the predicted covariances (relative differences up to 2e-7 on these tracks; 1e-6 is the
    // limit).
    std::vector<double> rel;
    for (auto const& st : res.states) {
      rel.push_back(std::sqrt(st.cov(QOP, QOP)) / std::abs(st.par[QOP]));
    }
    auto const layers = toy_layers();
    for (std::size_t s = 1; s < rel.size(); ++s) {
      double const z0 = res.states[s - 1].z, z1 = res.states[s].z;
      bool const crossed = std::any_of(layers.begin(), layers.end(),
                                       [&](const sand::material_layer& l) { return z1 < l.z && l.z < z0; });
      if (crossed) {
        BOOST_CHECK_MESSAGE(rel[s] < rel[s - 1] * (1. - 1e-6), "track " << k << ": sigma(q/p) / |q/p| does not fall "
                                                                        << "across the layer before site " << s << ": "
                                                                        << rel[s - 1] << " to " << rel[s]);
      } else {
        BOOST_CHECK_MESSAGE(std::abs(rel[s] / rel[s - 1] - 1.) < 1e-6, "track " << k << ": sigma(q/p) / |q/p| changes "
                                                                                << "between layers, site " << s << ": "
                                                                                << rel[s - 1] << " to " << rel[s]);
      }
    }
    BOOST_CHECK_LT(rel.back(), 0.1 * rel.front());

    // Momentum on the first site along the motion: within 3 sigma of the fit (sigma(p)/p 0.2-1.2% on these tracks).
    // The true track has no multiple scattering and no straggling, so the q/p pulls are narrower than 1.
    auto const& first = res.states.back();
    auto const& truth = c.hits.front().truth;
    double const pull = (first.par[QOP] - truth.par[QOP]) / std::sqrt(first.cov(QOP, QOP));
    BOOST_CHECK_MESSAGE(std::abs(pull) < 3., "track " << k << ": q/p pull on the first site " << pull);
    dp.add(momentum(first, proton) / momentum(truth, proton) - 1.);
    if (k == 0) {
      std::string trend;
      for (double r : rel) {
        trend += " " + std::to_string(r);
      }
      BOOST_TEST_MESSAGE("sigma(q/p) / |q/p| along the fit against the motion:" << trend);
    }
  }
  // No bias: the mean of dp/p within 3 statistical errors of 0
  BOOST_CHECK_LT(std::abs(dp.mean()), 3. * dp.width() / std::sqrt(dp.n));
  BOOST_TEST_MESSAGE(N_DIRECTION << " stopping protons: along the motion with the momentum 2% low, " << n_along_failed
                                 << " fits stop in the material; against the motion, momentum on the first site: "
                                 << "dp/p mean " << dp.mean() << ", width " << dp.width());
}

// 8. A track that leaves the planes (1 GeV/c muon): fitted along and against the motion, the two results agree on the
// first site along the motion.
BOOST_AUTO_TEST_CASE(both_directions_agree) {
  daf_config fixed = standard_daf();
  fixed.chi2_cut   = std::numeric_limits<double>::infinity();
  moments known[s_dim], amb[s_dim];
  double known_max[s_dim] = {}, amb_max[s_dim] = {};
  int n_amb = 0;
  for (int k = 0; k < N_DIRECTION; ++k) {
    small_case c(9100 + k);
    std::mt19937 rng(9200 + k);
    auto const back_prior = make_prior(c.hits.back().truth, rng);
    for (bool ambiguous : {false, true}) {
      auto const sites = ambiguous ? c.sites : known_side_sites(c.hits);
      track tf{mu, sites, {}}, tb{mu, reversed(sites), {}};
      auto const& cfg = ambiguous ? standard_daf() : fixed;
      auto const of   = daf_fit(tf, c.prior, c.bf.probe, c.mb.probe, cal, prop, cfg, fit_direction::along_motion);
      auto const ob   = daf_fit(tb, back_prior, c.bf.probe, c.mb.probe, cal, prop, cfg, fit_direction::against_motion);
      BOOST_REQUIRE_MESSAGE(of.ok() && ob.ok(), of.reason << ob.reason);
      double wmax = 0.;
      for (std::size_t s = 0; s < sites.size(); ++s) {
        for (std::size_t i = 0; i < sites[s].candidates.size(); ++i) {
          wmax = std::max(wmax, std::abs(tf.fit.weights[s][i] - tb.fit.weights[sites.size() - 1 - s][i]));
        }
      }
      auto const& a = tf.fit.states.front();
      auto const& b = tb.fit.states.back();
      BOOST_CHECK_EQUAL(a.z, b.z);
      std::string diffs;
      for (unsigned int i = 0; i < s_dim; ++i) {
        double const d = (b.par[i] - a.par[i]) / std::sqrt(a.cov(i, i));
        diffs += " " + std::to_string(d);
        if (!ambiguous) {
          known[i].add(d);
          known_max[i] = std::max(known_max[i], std::abs(d));
        } else if (wmax < 0.1) {
          amb[i].add(d);
          amb_max[i] = std::max(amb_max[i], std::abs(d));
        }
      }
      n_amb += ambiguous && wmax < 0.1;
      BOOST_TEST_MESSAGE("track " << k << (ambiguous ? " ambiguous" : " known sides") << ": max weight difference "
                                  << wmax << "; (against - along) / sigma:" << diffs);
    }
  }
  for (unsigned int i = 0; i < s_dim; ++i) {
    BOOST_TEST_MESSAGE(par_names[i] << ": true sides, largest difference " << known_max[i] << " sigma (mean "
                                    << known[i].mean() << ", width " << known[i].width() << "); sides competing, "
                                    << n_amb << " tracks with the same weights, largest " << amb_max[i]
                                    << " sigma (mean " << amb[i].mean() << ", width " << amb[i].width() << ")");
    // Limits three times the largest difference found on these tracks (0.018 and 0.067 sigma), as on the gun
    // samples, where the core of the differences is below 0.02 sigma (docs/kalman/validation.md, section "Fit
    // direction").
    BOOST_CHECK_LT(known_max[i], 0.05);
    BOOST_CHECK_LT(amb_max[i], 0.2);
  }
  // The weights differ by more than 0.1 when the annealing ends with a site rejected in one direction and kept in the
  // other (2 tracks of 20 here, a site near the wire or a large residual): the results then differ by the weight of
  // that site. Most tracks end with the same weights.
  BOOST_CHECK_GE(n_amb, 15);
}

// 9. The traversed radiation lengths for the Highland formula (issue 185): a fit computes T once, along the straight
// line of its seed from the first to the last site (sand::material_probe::radiation_lengths()), and returns it. It is written out
// here as the sum of thickness * sqrt(1 + tx^2 + ty^2) / X0 at the slopes of the seed, over the layers of the toy, one
// on the first plane (where the particle enters: not counted), one on the last plane (counted) and one beyond it (not
// counted). The fit against the motion counts the same layers from the other end, with the slopes of its own seed on
// the last site; without field the slopes of the two seeds are the same and so is T. The sums run over the same terms,
// in opposite orders for the fit against the motion: equal to the rounding of the additions, 1e-14 relative.
BOOST_AUTO_TEST_CASE(traversed_radiation_lengths_of_the_fit) {
  auto layers = toy_layers();
  layers.push_back(graphite(plane_z(0)));
  layers.push_back(graphite(plane_z(n_planes - 1)));
  layers.push_back(graphite(plane_z(n_planes - 1) + 20.));
  fixed_material mb(layers);
  std::mt19937 rng(9500);
  for (double field : {B, 0.}) {
    uniform_probe bf{field, 0., 0.};
    session s(sand::field_probe(bf.field), sand::material_probe(mb.budget), prop, cal, standard_daf());
    for (int k = 0; k < 5; ++k) {
      // The mean trajectory (no scattering, exact TDC times): the state on every plane
      state truth = random_start(+1, rng);
      std::vector<toy_hit> hits;
      for (int i = 0; i < n_planes; ++i) {
        if (i > 0) {
          sand::pos_3d const position(truth.par[X], truth.par[Y], truth.z);
          for (auto const& l : mb.probe.crossed_layers(position, truth.par[TX], truth.par[TY], +1, plane_z(i))) {
            auto const r = propagate(truth, l.z, mu, bf.probe, prop);
            BOOST_REQUIRE(r);
            truth        = r->out;
            auto const m = material_step(truth.par, l, mu, +1, t_tracker);
            BOOST_REQUIRE(m);
            truth.par = m->par;
          }
          auto const r = propagate(truth, plane_z(i), mu, bf.probe, prop);
          BOOST_REQUIRE(r);
          truth = r->out;
        }
        double const a  = plane_angle(i);
        double const wc = wire_pitch * std::round(across(a, truth.par[X], truth.par[Y]) / wire_pitch);
        toy_hit h{truth, make_wire(truth.z, a, wc), i};
        double d, L;
        detail::wire_distance(truth.par, h.wire, d, L);
        h.side  = d >= 0 ? +1 : -1;
        h.drift = std::abs(d);
        h.tdc   = wire_time(truth, h.wire, h.side, cal).value;
        hits.push_back(h);
      }

      auto const sites = known_side_sites(hits);
      state seed_along = hits.front().truth, seed_against = hits.back().truth;
      seed_along.cov = seed_against.cov = prior_cov();
      track along{mu, sites, {}}, against{mu, reversed(sites), {}};
      auto const oa = s.fit(along, seed_along);
      auto const ob = s.fit(against, seed_against, fit_direction::against_motion);
      BOOST_REQUIRE_MESSAGE(oa.ok() && ob.ok(), oa.reason << ob.reason);

      // By hand: the layers in (first plane, last plane], at the slopes of each seed
      auto const by_hand = [&](const state& seed) {
        double const f = std::sqrt(1. + seed.par[TX] * seed.par[TX] + seed.par[TY] * seed.par[TY]);
        double t       = 0.;
        std::size_t n  = 0;
        for (auto const& l : layers) {
          if (l.z > plane_z(0) && l.z <= plane_z(n_planes - 1)) {
            t += l.thickness * f / l.material.radiation_length;
            ++n;
          }
        }
        BOOST_CHECK_EQUAL(n, toy_layers().size() + 1); // the toy layers and the one on the last plane
        return t;
      };
      BOOST_CHECK_CLOSE(along.fit.traversed_radiation_lengths, by_hand(seed_along), 1e-12); // percent
      BOOST_CHECK_CLOSE(against.fit.traversed_radiation_lengths, by_hand(seed_against), 1e-12);
      // The value of the material probe along the line of the seed, from its site (the first of the fit) to the last
      // site of the fit, bit for bit
      auto const line = [&](const state& seed, double z_to) {
        return mb.probe.radiation_lengths(sand::pos_3d(seed.par[X], seed.par[Y], seed.z), seed.par[TX], seed.par[TY],
                                          seed.direction, z_to);
      };
      BOOST_CHECK_EQUAL(seed_along.z, sites.front().z);
      BOOST_CHECK_EQUAL(seed_against.z, sites.back().z);
      BOOST_CHECK_EQUAL(along.fit.traversed_radiation_lengths, line(seed_along, sites.back().z));
      BOOST_CHECK_EQUAL(against.fit.traversed_radiation_lengths, line(seed_against, sites.front().z));
      if (field == 0.) {
        BOOST_CHECK_CLOSE(along.fit.traversed_radiation_lengths, against.fit.traversed_radiation_lengths, 1e-12);
      }
      BOOST_TEST_MESSAGE("field " << field << " T, track " << k << ": along the motion "
                                  << along.fit.traversed_radiation_lengths << " X0, against it "
                                  << against.fit.traversed_radiation_lengths);
    }
  }
}

// 9. The order of the sites must match the direction of the fit and the direction of the seed: z increasing from
// site to site for a seed with direction +1 fitted along the motion, or with direction -1 fitted against it; z
// decreasing otherwise. A mismatch is invalid input, with a reason that names the sites and the rule.
BOOST_AUTO_TEST_CASE(direction_and_order) {
  for (int motion : {+1, -1}) {
    small_case c(1414, motion);
    std::mt19937 rng(1515);
    auto const end_prior = make_prior(c.hits.back().truth, rng);
    auto const back      = reversed(c.sites);
    auto const status    = [&](const state& seed, const std::vector<site>& sites, fit_direction dir) {
      auto const r = fit_in_direction(seed, sites, c.bf.probe, c.mb.probe, dir);
      if (r.outcome.status == daf_status::invalid_input) {
        BOOST_TEST_MESSAGE("direction " << motion << ": " << r.outcome.reason);
        BOOST_CHECK(r.fit.states.empty());
      }
      return r.outcome.status;
    };
    // Accepted: along the motion in the order of the motion, against it in the reverse order
    BOOST_CHECK(status(c.prior, c.sites, fit_direction::along_motion) == daf_status::ok);
    BOOST_CHECK(status(end_prior, back, fit_direction::against_motion) == daf_status::ok);
    // Rejected: the order of the motion declared against it, the reverse order declared along it
    BOOST_CHECK(status(c.prior, c.sites, fit_direction::against_motion) == daf_status::invalid_input);
    BOOST_CHECK(status(end_prior, back, fit_direction::along_motion) == daf_status::invalid_input);
    // Rejected: the accepted order and direction of the fit, with a seed moving the other way
    state flipped     = end_prior;
    flipped.direction = -motion;
    BOOST_CHECK(status(flipped, back, fit_direction::against_motion) == daf_status::invalid_input);
    // Rejected: sites not monotonic in z, against the motion too
    auto swapped = back;
    std::swap(swapped[3], swapped[4]);
    BOOST_CHECK(status(end_prior, swapped, fit_direction::against_motion) == daf_status::invalid_input);
    // Rejected: a value that is not a direction
    BOOST_CHECK(status(end_prior, back, static_cast<fit_direction>(2)) == daf_status::invalid_input);
  }
  // The reason names the sites, the direction of the seed and the rule
  small_case c(1414);
  auto const r = fit_in_direction(c.prior, c.sites, c.bf.probe, c.mb.probe, fit_direction::against_motion);
  BOOST_CHECK_EQUAL(r.outcome.reason.rfind("sites 0 and 1 ", 0), 0u);
  BOOST_CHECK(r.outcome.reason.find("not ordered against the motion") != std::string::npos);
  BOOST_CHECK(r.outcome.reason.find("z must decrease") != std::string::npos);
}

// 10. session::fit takes the direction as its last argument, along the motion by default: without it the result is
// the one of daf_fit() along the motion, bit for bit, as before the argument existed (the other tests of this file are
// unchanged); with it, the one of daf_fit() in that direction. The result records the direction.
BOOST_AUTO_TEST_CASE(session_fit_direction) {
  small_case c(1616);
  std::mt19937 rng(1717);
  auto const end_prior = make_prior(c.hits.back().truth, rng);
  session with(sand::field_probe(c.bf.field), sand::material_probe(c.mb.budget), prop, cal, standard_daf());
  sand::field_probe probe(c.bf.field);

  auto const reference = [&](const state& seed, const std::vector<site>& sites, fit_direction dir) {
    track ref{mu, sites, {}};
    auto const out = daf_fit(ref, seed, probe, c.mb.probe, cal, prop, standard_daf(), dir);
    return fitted{out, ref.fit};
  };
  track by_default{mu, c.sites, {}};
  auto const od = with.fit(by_default, c.prior);
  fitted const d{od, by_default.fit};
  check_identical(d, reference(c.prior, c.sites, fit_direction::along_motion));
  BOOST_CHECK(d.fit.direction == fit_direction::along_motion);
  // the overload with a material probe, by default
  track with_probe{mu, c.sites, {}};
  auto const op = with.fit(with_probe, c.prior, c.mb.probe);
  check_identical(fitted{op, with_probe.fit}, d);

  // Against the motion, both overloads
  auto const back = reversed(c.sites);
  track against{mu, back, {}};
  auto const oa = with.fit(against, end_prior, fit_direction::against_motion);
  fitted const a{oa, against.fit};
  check_identical(a, reference(end_prior, back, fit_direction::against_motion));
  BOOST_CHECK(a.fit.direction == fit_direction::against_motion);
  track against_probe{mu, back, {}};
  auto const oap = with.fit(against_probe, end_prior, c.mb.probe, fit_direction::against_motion);
  check_identical(fitted{oap, against_probe.fit}, a);

  // After a failure the result is empty, with the default direction
  track wrong{mu, back, {}};
  auto const ow = with.fit(wrong, end_prior);
  BOOST_CHECK(ow.status == daf_status::invalid_input);
  BOOST_CHECK(wrong.fit.states.empty());
  BOOST_CHECK(wrong.fit.direction == fit_direction::along_motion);
}

// Initial weights given with the track (track::initial_weights) replace the configured choice: weights 1/n give the
// fit with equal initial weights bit for bit, whatever the configuration says; with the configured "prediction" the
// fit is different, so the weights of the track are what the fit used.
BOOST_AUTO_TEST_CASE(initial_weights_of_the_track) {
  small_case c(1760);
  std::vector<std::vector<double>> equal_weights;
  for (auto const& s : c.sites) {
    equal_weights.emplace_back(s.candidates.size(), 1. / s.candidates.size());
  }
  daf_config by_prediction      = standard_daf();
  by_prediction.initial_weights = daf_initial_weights::prediction;

  auto fit_with = [&](const daf_config& cfg, const std::vector<std::vector<double>>& w0) {
    track trk{mu, c.sites, {}, w0};
    auto outcome = daf_fit(trk, c.prior, c.bf.probe, c.mb.probe, cal, prop, cfg);
    BOOST_CHECK(trk.initial_weights == w0); // not changed by the fit
    return fitted{std::move(outcome), std::move(trk.fit)};
  };
  auto const configured_equal = fit_with(standard_daf(), {});
  auto const configured_pred  = fit_with(by_prediction, {});
  auto const given_equal      = fit_with(by_prediction, equal_weights);
  check_same(configured_equal, given_equal);
  BOOST_REQUIRE(configured_pred.ok());
  BOOST_CHECK(!(configured_pred.fit.states.front().par == configured_equal.fit.states.front().par));
}

// Initial weights that do not match the candidates, or are not in [0, 1], make the input invalid.
BOOST_AUTO_TEST_CASE(invalid_initial_weights) {
  small_case c(1761);
  std::vector<std::vector<double>> good;
  for (auto const& s : c.sites) {
    good.emplace_back(s.candidates.size(), 0.5);
  }
  auto status_with = [&](const std::vector<std::vector<double>>& w0) {
    track trk{mu, c.sites, {}, w0};
    auto const outcome = daf_fit(trk, c.prior, c.bf.probe, c.mb.probe, cal, prop, standard_daf());
    if (!outcome.ok()) {
      BOOST_CHECK(trk.fit.states.empty());
      BOOST_TEST_MESSAGE("invalid initial weights: " << outcome.reason);
    }
    return outcome.status;
  };
  BOOST_CHECK(status_with(good) == daf_status::ok);
  auto fewer_sites = good;
  fewer_sites.pop_back();
  BOOST_CHECK(status_with(fewer_sites) == daf_status::invalid_input);
  auto more_candidates = good;
  more_candidates[3].push_back(0.5);
  BOOST_CHECK(status_with(more_candidates) == daf_status::invalid_input);
  for (double bad : {-0.1, 1.5, std::numeric_limits<double>::quiet_NaN()}) {
    auto w  = good;
    w[2][1] = bad;
    BOOST_CHECK(status_with(w) == daf_status::invalid_input);
  }
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
