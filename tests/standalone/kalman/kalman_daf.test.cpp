#define BOOST_TEST_MODULE kalman_daf
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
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
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::proton;
using sand::tracker::kalman::test::standard_daf;
using sand::tracker::kalman::test::uniform_probe;

namespace {
  double constexpr pi = 3.14159265358979323846;

  // The library has no default values: the tests set every setting. These are the values of the toy, the defaults of
  // the library before the configuration became required; the DAF settings are standard_daf() of the helpers.
  /// Reconstruction calibration: drift velocity 0.05 mm/ns, wire velocity 200 mm/ns, time resolution 3.5 ns, no offset
  reco_calibration const cal{0.05, 200., 3.5, 0.};
  /// Runge-Kutta settings
  propagator_config const prop{50., 1e3};

  /// Field of the toy [T]
  double constexpr B = 0.6;

  // Toy detector: 30 wire planes 50 mm apart, 10 mm pitch, a 4 mm graphite layer every three planes, 0.6 T along x.
  // Wires as in sand::geoinfo::drift_info: the 0 degree view (X) has wires along x and measures y, the bending
  // coordinate; the U and V views are rotated by -5 and +5 degrees; the readout end (head) is at smaller x.
  int constexpr n_planes         = 30;
  double constexpr plane_pitch   = 50.;  // [mm]
  double constexpr wire_pitch    = 10.;  // [mm]
  double constexpr first_plane   = 100.; // [mm]
  std::size_t constexpr no_noise = 1000; // ids of noise digits start here

  // Toy tracks per sample, chosen to keep the test within about 30 s in a Debug build.
  int constexpr N_FORWARD    = 250;
  int constexpr N_BACKWARD   = 200;
  int constexpr N_NOISE      = 250;
  int constexpr N_OUTLIER    = 50;
  int constexpr N_FINAL      = 60;
  int constexpr N_HYPOTHESIS = 40;

  double plane_z(int i) { return first_plane + plane_pitch * i; }
  double plane_angle(int i) {
    static double const a[3] = {0., -5. * pi / 180., 5. * pi / 180.};
    return a[i % 3];
  }

  /// Coordinate measured by the wires of view angle a: across the wire direction (cos a, sin a), i.e. y for a = 0.
  double across(double a, double x, double y) { return -std::sin(a) * x + std::cos(a) * y; }

  /// Wire of view angle a at plane z, at coordinate c across the wires; 4 m long, readout end (head) at smaller x.
  wire_geometry make_wire(double z, double a, double c) {
    double const ux = std::cos(a), uy = std::sin(a), h = 2000.;
    double const x0 = -c * std::sin(a), y0 = c * std::cos(a);
    return {{x0 - h * ux, y0 - h * uy, z}, {x0 + h * ux, y0 + h * uy, z}};
  }

  /// Sternheimer parameters and properties of graphite (as in kalman_material).
  layer graphite(double z) {
    return {z, 4., 193.2, 2.21, 0.49955, 78e-6, {0.2076, 2.9532, -0.0090, 2.4817, 2.8926, 0.14}};
  }

  std::vector<layer> toy_layers() {
    std::vector<layer> v;
    for (int k = 1; k < n_planes / 3; ++k) {
      v.push_back(graphite(plane_z(3 * k) - 0.5 * plane_pitch));
    }
    return v;
  }

  /**
   * Covariance of the prior, for 1 GeV/c tracks: loose compared with the resolution of the fit at the first site
   * (about 0.1 mm, 1 mrad, 2% and 0.8 ns), as a seed from the track finder would be. The left-right resolution of the
   * DAF depends strongly on it, mostly through the time: see docs/kalman_filter.md, section "2.11 Deterministic
   * annealing filter", "Seed requirements".
   */
  sym_matrix_t prior_cov() {
    sym_matrix_t c;
    c(X, X)     = 1. * 1.;
    c(Y, Y)     = 1. * 1.;
    c(TX, TX)   = 0.01 * 0.01;
    c(TY, TY)   = 0.01 * 0.01;
    c(QOP, QOP) = std::pow(0.1 / 1000., 2);
    c(T, T)     = 2. * 2.;
    return c;
  }

  /// The hit of a true track on one plane.
  struct toy_hit {
    state truth;        ///< True state on the plane
    wire_geometry wire; ///< Closest wire
    int plane{0};       ///< Index of the plane
    int side{0};        ///< True side
    double drift{0};    ///< True drift distance |d| [mm]
    double tdc{0};      ///< Smeared TDC [ns]
  };

  /**
   * True track with multiple scattering and mean energy loss at each layer, in the order of the motion (planes
   * 0..29 for direction +1, 29..0 for direction -1).
   */
  std::vector<toy_hit> make_track(const state& start, sand::field_probe& probe, const material_budget& mb,
                                  std::mt19937& rng, const particle_hypothesis& hyp = mu) {
    std::normal_distribution<double> g(0., 1.);
    std::vector<toy_hit> hits;
    state truth = start;
    for (int j = 0; j < n_planes; ++j) {
      int const i    = start.direction > 0 ? j : n_planes - 1 - j;
      double const z = plane_z(i);
      if (j > 0) {
        for (auto const& l : mb.crossed_layers(truth, z)) {
          auto const r = propagate(truth, l.z, hyp, probe, prop);
          BOOST_REQUIRE(r);
          auto const m = material_step(r->out.par, l, hyp, +1);
          BOOST_REQUIRE(m);
          truth          = r->out;
          truth.par      = m->par;
          double const a = m->noise(TX, TX), b = m->noise(TX, TY), c = m->noise(TY, TY);
          double const l11 = std::sqrt(a), l21 = b / l11, l22 = std::sqrt(c - l21 * l21);
          double const g1 = g(rng), g2 = g(rng);
          truth.par[TX] += l11 * g1;
          truth.par[TY] += l21 * g1 + l22 * g2;
        }
        auto const r = propagate(truth, z, hyp, probe, prop);
        BOOST_REQUIRE(r);
        truth = r->out;
      }
      double const a  = plane_angle(i);
      double const wc = wire_pitch * std::round(across(a, truth.par[X], truth.par[Y]) / wire_pitch);
      toy_hit h{truth, make_wire(z, a, wc), i};
      double d, L;
      detail::wire_distance(truth.par, h.wire, d, L);
      h.side  = d >= 0 ? +1 : -1;
      h.drift = std::abs(d);
      h.tdc   = wire_time(truth, h.wire, h.side, cal).value + cal.time_resolution * g(rng);
      hits.push_back(h);
    }
    return hits;
  }

  /// Random 1 GeV/c muon on the first plane along the motion.
  state random_start(int direction, std::mt19937& rng) {
    std::normal_distribution<double> g(0., 1.);
    state s;
    s.direction = direction;
    s.z         = plane_z(direction > 0 ? 0 : n_planes - 1);
    s.par[X]    = 100. * g(rng);
    s.par[Y]    = 100. * g(rng);
    s.par[TX]   = 0.1 * g(rng);
    s.par[TY]   = 0.1 * g(rng);
    s.par[QOP]  = (rng() % 2 ? 1. : -1.) / 1000.;
    s.par[T]    = 50. * g(rng);
    return s;
  }

  /**
   * Prior: the true state smeared with the loose covariance. Its covariance is the same, times inflate (> 1 for a
   * prior that is diffuse compared with its actual error).
   */
  state make_prior(const state& truth, std::mt19937& rng, double inflate = 1.) {
    std::normal_distribution<double> g(0., 1.);
    state s = truth;
    s.cov   = prior_cov();
    for (unsigned int i = 0; i < s_dim; ++i) {
      s.par[i] += std::sqrt(s.cov(i, i)) * g(rng);
    }
    s.cov *= inflate;
    return s;
  }

  /// Id of a candidate: digit index times two, plus one for side +1.
  std::size_t candidate_id(std::size_t digit, int side) { return 2 * digit + (side > 0 ? 1 : 0); }

  /// One site per hit with the true side only.
  std::vector<site> known_side_sites(const std::vector<toy_hit>& hits) {
    std::vector<site> sites;
    for (auto const& h : hits) {
      sites.push_back({h.wire.z(), {{h.wire, h.tdc, h.side, candidate_id(h.plane, h.side)}}});
    }
    return sites;
  }

  /// One site per hit with both sides; a noise digit on a fraction of the planes, candidates shuffled.
  std::vector<site> ambiguous_sites(const std::vector<toy_hit>& hits, double noise_fraction, std::mt19937& rng) {
    std::uniform_real_distribution<double> u(0., 1.);
    std::vector<site> sites;
    for (auto const& h : hits) {
      site s{h.wire.z(), {}};
      for (int side : {+1, -1}) {
        s.candidates.push_back({h.wire, h.tdc, side, candidate_id(h.plane, side)});
      }
      if (u(rng) < noise_fraction) {
        // Another wire, one or two cells away, with a random TDC in the drift window of a cell.
        static int const offsets[4] = {-2, -1, 1, 2};
        double const a              = plane_angle(h.plane);
        double const wc             = wire_pitch * std::round(across(a, h.truth.par[X], h.truth.par[Y]) / wire_pitch);
        auto const wire             = make_wire(h.wire.z(), a, wc + wire_pitch * offsets[rng() % 4]);
        double d, L;
        detail::wire_distance(h.truth.par, wire, d, L);
        double const tdc =
            h.truth.par[T] + L / cal.wire_velocity + cal.t0_offset + u(rng) * cal.drift_time(0.5 * wire_pitch);
        for (int side : {+1, -1}) {
          s.candidates.push_back({wire, tdc, side, candidate_id(no_noise + h.plane, side)});
        }
        std::shuffle(s.candidates.begin(), s.candidates.end(), rng);
      }
      sites.push_back(s);
    }
    return sites;
  }

  /// Plain forward filter with the given candidate of each site, and smoother.
  std::vector<state> plain_fit(const state& prior, const std::vector<site>& sites, sand::field_probe& probe,
                               const material_budget& mb) {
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

  /// Outcome of a fit and its result (track::fit), kept together for the checks.
  struct fitted {
    daf_outcome outcome;
    daf_result fit;
    bool ok() const { return outcome.ok(); }
  };

  /// Fit the sites with daf_fit() on a track with hypothesis hyp, with the settings of the toy unless given.
  fitted fit_sites(const state& seed, const std::vector<site>& sites, sand::field_probe& probe,
                   const material_budget& mb, const daf_config& cfg, const propagator_config& pc = prop,
                   const particle_hypothesis& hyp = mu) {
    track trk{hyp, sites, {}};
    auto outcome = daf_fit(trk, seed, probe, mb, cal, pc, cfg);
    return {std::move(outcome), std::move(trk.fit)};
  }

  /// Running mean and width.
  struct moments {
    double n{0}, sum{0}, sum2{0};
    void add(double x) {
      n += 1;
      sum += x;
      sum2 += x * x;
    }
    double mean() const { return n > 0 ? sum / n : 0.; }
    double width() const { return n > 0 ? std::sqrt(std::max(0., sum2 / n - mean() * mean())) : 0.; }
  };

  /// A sample of pulls: mean, RMS, and the core width (RMS of the pulls within +-4), insensitive to tails.
  struct pull_sample {
    std::vector<double> values;
    moments m;
    void add(double x) {
      values.push_back(x);
      m.add(x);
    }
    double core_width() const {
      moments core;
      for (double x : values) {
        if (std::abs(x) < 4.) {
          core.add(x);
        }
      }
      return core.width();
    }
    /// Fraction of the pulls beyond 5 in absolute value
    double tail() const {
      return double(std::count_if(values.begin(), values.end(), [](double x) { return std::abs(x) > 5.; }))
           / std::max<std::size_t>(1, values.size());
    }
  };

  char const* const par_names[s_dim] = {"x", "y", "tx", "ty", "q/p", "t"};

  /// Statistics of a sample of DAF fits.
  struct daf_stats {
    static constexpr int n_bins               = 7;
    static constexpr double edges[n_bins + 1] = {0., 0.1, 0.25, 0.5, 1., 2., 3., 10.};
    int site_total[n_bins]                    = {};
    int site_right[n_bins]                    = {};
    moments true_weight[n_bins];
    pull_sample pulls[s_dim];
    moments chi2_ndf, smoothed_chi2_ndf, iterations, noise_weight, converged, time_bias;
    int fits{0}, failures{0};

    void print(const char* label) const {
      BOOST_TEST_MESSAGE(label << ": " << fits << " fits, " << failures << " failures, mean passes "
                               << iterations.mean() << ", converged " << 100. * converged.mean() << "%");
      int tot = 0, right = 0;
      for (int b = 0; b < n_bins; ++b) {
        tot += site_total[b];
        right += site_right[b];
        BOOST_TEST_MESSAGE("  drift " << edges[b] << "-" << edges[b + 1] << " mm: true side w > 0.5 in "
                                      << 100. * site_right[b] / std::max(1, site_total[b]) << "% of " << site_total[b]
                                      << " sites, mean true weight " << true_weight[b].mean());
      }
      BOOST_TEST_MESSAGE("  overall: true side w > 0.5 in " << 100. * right / std::max(1, tot) << "% of sites");
      for (unsigned int i = 0; i < s_dim; ++i) {
        BOOST_TEST_MESSAGE("  pull " << par_names[i] << " at the first site: mean " << pulls[i].m.mean()
                                     << ", core width " << pulls[i].core_width() << ", RMS " << pulls[i].m.width()
                                     << ", beyond 5: " << 100. * pulls[i].tail() << "%");
      }
      BOOST_TEST_MESSAGE("  time on the first site, fitted minus true: mean " << time_bias.mean() << " ns, RMS "
                                                                              << time_bias.width() << " ns");
      BOOST_TEST_MESSAGE("  chi2/ndf: mean " << chi2_ndf.mean() << ", width " << chi2_ndf.width()
                                             << "; with the smoothed residuals: mean " << smoothed_chi2_ndf.mean());
      if (noise_weight.n > 0) {
        BOOST_TEST_MESSAGE("  noise candidates: " << noise_weight.n << ", mean weight " << noise_weight.mean());
      }
    }

    double efficiency_above(double drift) const {
      int tot = 0, right = 0;
      for (int b = 0; b < n_bins; ++b) {
        if (edges[b] >= drift) {
          tot += site_total[b];
          right += site_right[b];
        }
      }
      return double(right) / std::max(1, tot);
    }
  };

  /// Fit n tracks with both sides per site (and noise on a fraction of the planes) and collect the statistics.
  daf_stats run_sample(int direction, double noise_fraction, int n, unsigned int seed) {
    uniform_probe bf(B, 0., 0.);
    fixed_material_budget const mb(toy_layers());
    std::mt19937 rng(seed);
    daf_stats st;
    for (int k = 0; k < n; ++k) {
      auto const hits    = make_track(random_start(direction, rng), bf.probe, mb, rng);
      auto const sites   = ambiguous_sites(hits, noise_fraction, rng);
      auto const prior   = make_prior(hits.front().truth, rng);
      auto const fitted_ = fit_sites(prior, sites, bf.probe, mb, standard_daf());
      auto const& res    = fitted_.fit;
      ++st.fits;
      if (!fitted_.ok()) {
        ++st.failures;
        BOOST_TEST_MESSAGE("fit " << k << " failed: " << fitted_.outcome.reason);
        continue;
      }
      st.iterations.add(res.iterations);
      st.converged.add(res.converged ? 1. : 0.);
      st.chi2_ndf.add(res.chi2 / res.ndf);
      st.smoothed_chi2_ndf.add(res.smoothed_chi2 / res.ndf);
      for (std::size_t s = 0; s < sites.size(); ++s) {
        int b = 0;
        while (b + 1 < daf_stats::n_bins && hits[s].drift >= daf_stats::edges[b + 1]) {
          ++b;
        }
        for (std::size_t i = 0; i < sites[s].candidates.size(); ++i) {
          auto const& c = sites[s].candidates[i];
          if (c.id >= 2 * no_noise) {
            st.noise_weight.add(res.weights[s][i]);
          } else if (c.side == hits[s].side) {
            ++st.site_total[b];
            st.site_right[b] += res.weights[s][i] > 0.5;
            st.true_weight[b].add(res.weights[s][i]);
          }
        }
      }
      auto const& fit   = res.states.front();
      auto const& truth = hits.front().truth;
      st.time_bias.add(fit.par[T] - truth.par[T]);
      for (unsigned int i = 0; i < s_dim; ++i) {
        st.pulls[i].add((fit.par[i] - truth.par[i]) / std::sqrt(fit.cov(i, i)));
      }
    }
    return st;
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
    fixed_material_budget mb{toy_layers()};
    std::vector<toy_hit> hits;
    std::vector<site> sites;
    state prior;

    explicit small_case(unsigned int seed, int direction = +1) {
      std::mt19937 rng(seed);
      hits  = make_track(random_start(direction, rng), bf.probe, mb, rng);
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
  fixed_material_budget const mb(toy_layers());
  std::mt19937 rng(101);
  for (int direction : {+1, -1}) {
    for (int k = 0; k < 10; ++k) {
      auto const hits  = make_track(random_start(direction, rng), bf.probe, mb, rng);
      auto const sites = known_side_sites(hits);
      auto const prior = make_prior(hits.front().truth, rng);
      auto const ref   = plain_fit(prior, sites, bf.probe, mb);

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
        auto const f = fit_sites(prior, sites, bf.probe, mb, *cfg);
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
      auto const f    = fit_sites(prior, sites, bf.probe, mb, nocut);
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
  fixed_material_budget const mb(toy_layers());
  std::mt19937 rng(6066);
  moments with_final, without_final, diffuse_seed, smoothed;
  daf_config cfg             = standard_daf();
  cfg.chi2_cut               = std::numeric_limits<double>::infinity(); // weights 1: the plain filter, iterated
  daf_config no_final        = cfg;
  no_final.final_prior_scale = 1.;
  for (int k = 0; k < N_FINAL; ++k) {
    auto const hits  = make_track(random_start(+1, rng), bf.probe, mb, rng);
    auto const sites = known_side_sites(hits);
    auto const prior = make_prior(hits.front().truth, rng);
    auto const fa    = fit_sites(prior, sites, bf.probe, mb, cfg);
    auto const fb    = fit_sites(prior, sites, bf.probe, mb, no_final);
    auto const fc    = fit_sites(make_prior(hits.front().truth, rng, 1e4), sites, bf.probe, mb, no_final);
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
  fixed_material_budget const mb(toy_layers());
  std::mt19937 rng(4044);
  std::size_t const shifted = n_planes / 2;
  moments w_true, w_other;
  double w_max       = 0.;
  int n_ok           = 0;
  int const n_tracks = N_OUTLIER;
  for (int k = 0; k < n_tracks; ++k) {
    auto hits = make_track(random_start(+1, rng), bf.probe, mb, rng);
    hits[shifted].tdc += 20. * cal.time_resolution;
    auto const sites = ambiguous_sites(hits, 0., rng);
    auto const prior = make_prior(hits.front().truth, rng);
    auto const f     = fit_sites(prior, sites, bf.probe, mb, standard_daf());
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
                 const propagator_config& pc = prop) { return fit_sites(prior, sites, c.bf.probe, c.mb, cfg, pc); };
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
  for (auto const& r : {fit_sites(c.prior, c.sites, c.bf.probe, c.mb, standard_daf(), propagator_config{}), [&] {
                          track trk{mu, c.sites, {}};
                          auto out = daf_fit(trk, c.prior, c.bf.probe, c.mb, reco_calibration{}, prop, standard_daf());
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
    auto const r = fit_sites(c.prior, c.sites, c.bf.probe, c.mb, standard_daf(), prop, hyp);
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
  auto const fa = fit_sites(c.prior, c.sites, c.bf.probe, c.mb, standard_daf());
  auto const fb = fit_sites(c.prior, swapped, c.bf.probe, c.mb, standard_daf());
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
  auto const fat = fit_sites(c.prior, c.sites, c.bf.probe, c.mb, standard_daf());
  auto const up  = propagate(c.prior, c.prior.z - 30., mu, c.bf.probe, c.mb, prop);
  BOOST_REQUIRE(up);
  auto const fbefore = fit_sites(up->out, c.sites, c.bf.probe, c.mb, standard_daf());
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
  auto const out = s.fit(trk, c.prior, c.mb);
  track ref{mu, c.sites, {}};
  sand::field_probe probe(c.bf.field);
  auto const ref_out = daf_fit(ref, c.prior, probe, c.mb, scal, sprop, sdaf);
  fitted const a{out, trk.fit};
  fitted const b{ref_out, ref.fit};
  check_identical(a, b);

  // The settings are used: with those of the toy the result differs.
  auto const other = fit_sites(c.prior, c.sites, c.bf.probe, c.mb, standard_daf());
  BOOST_REQUIRE(other.ok());
  BOOST_CHECK_NE(a.fit.chi2, other.fit.chi2);

  // A second fit of the same track overwrites the result: same input, same result
  auto const again = s.fit(trk, c.prior, c.mb);
  check_same(fitted{again, trk.fit}, b);

  // An unbound session throws
  session unbound;
  BOOST_CHECK_THROW(unbound.fit(trk, c.prior, c.mb), std::logic_error);
  BOOST_CHECK_THROW(unbound.daf_settings(), std::logic_error);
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
  fixed_material_budget const mb(toy_layers());
  daf_config cfg = standard_daf();
  cfg.chi2_cut   = std::numeric_limits<double>::infinity(); // weights 1: the plain filter, iterated
  session s(sand::field_probe(bf.field), prop, cal, cfg);
  std::mt19937 rng(1212);
  auto const hits  = make_track(random_start(+1, rng), bf.probe, mb, rng, proton);
  auto const sites = known_side_sites(hits);
  auto const prior = make_prior(hits.front().truth, rng);

  track as_proton{proton, sites, {}};
  track as_muon{mu, sites, {}};
  auto const op = s.fit(as_proton, prior, mb);
  auto const om = s.fit(as_muon, prior, mb);
  BOOST_REQUIRE_MESSAGE(op.ok() && om.ok(), op.reason << om.reason);

  // Identical to the free function with the hypothesis of the track
  sand::field_probe probe(bf.field);
  for (auto const* t : {&as_proton, &as_muon}) {
    track ref{t->hypothesis, sites, {}};
    auto const out = daf_fit(ref, prior, probe, mb, cal, prop, cfg);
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
    auto const h  = make_track(random_start(+1, rng), bf.probe, mb, rng, proton);
    auto const st = known_side_sites(h);
    auto const pr = make_prior(h.front().truth, rng);
    track tp{proton, st, {}};
    track tm{mu, st, {}};
    if (s.fit(tp, pr, mb).ok() && s.fit(tm, pr, mb).ok()) {
      chi2_proton.add(tp.fit.chi2 / tp.fit.ndf);
      chi2_muon.add(tm.fit.chi2 / tm.fit.ndf);
    }
  }
  BOOST_TEST_MESSAGE(chi2_proton.n << " protons of 1 GeV/c: chi2/ndf mean " << chi2_proton.mean()
                                   << " with the proton hypothesis, " << chi2_muon.mean() << " with the muon one");
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
