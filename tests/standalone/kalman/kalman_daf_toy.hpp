#pragma once

// Toy of the deterministic annealing filter: the detector, the tracks, the seeds and the statistics of a sample. Used
// by the test kalman_daf and by the manual study daf_toy_study, which gives the numbers of docs/kalman/validation.md,
// section "Deterministic annealing filter on toy tracks". The functions use the Boost.Test macros (BOOST_REQUIRE,
// BOOST_TEST_MESSAGE): include <boost/test/included/unit_test.hpp> first.

#include "kalman_test_helpers.hpp"
#include <kalman_engine/kalman/daf.hpp>
#include <tracker_kalman/material_step.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>
#include <kalman_engine/kalman/track.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <utility>
#include <vector>

namespace sand::tracker::kalman::test {
  inline double constexpr pi = 3.14159265358979323846;

  // The library has no default values: the tests set every setting. These are the values of the toy, the defaults of
  // the library before the configuration became required; the DAF settings are standard_daf() of the helpers.
  /// Reconstruction calibration: drift velocity 0.05 mm/ns, wire velocity 200 mm/ns, time resolution 3.5 ns, no offset
  inline sand::tracker::wire_calibration const cal{0.05, 200., 3.5, 0.};
  /// Largest Runge-Kutta step [mm]
  inline double constexpr max_step = 50.;

  /// Field of the toy [T]
  inline double constexpr B = 0.6;

  // Toy detector: 30 wire planes 50 mm apart, 10 mm pitch, a 4 mm graphite layer every three planes, 0.6 T along x.
  // Wires as in sand::geoinfo::drift_info: the 0 degree view (X) has wires along x and measures y, the bending
  // coordinate; the U and V views are rotated by -5 and +5 degrees; the readout end (head) is at smaller x.
  inline int constexpr n_planes         = 30;
  inline double constexpr plane_pitch   = 50.;  // [mm]
  inline double constexpr wire_pitch    = 10.;  // [mm]
  inline double constexpr first_plane   = 100.; // [mm]
  inline std::size_t constexpr no_noise = 1000; // ids of noise digits start here

  inline double plane_z(int i) { return first_plane + plane_pitch * i; }
  inline double plane_angle(int i) {
    static double const a[3] = {0., -5. * pi / 180., 5. * pi / 180.};
    return a[i % 3];
  }

  /// Coordinate measured by the wires of view angle a: across the wire direction (cos a, sin a), i.e. y for a = 0.
  inline double across(double a, double x, double y) { return -std::sin(a) * x + std::cos(a) * y; }

  /// Wire of view angle a at plane z, at coordinate c across the wires; 4 m long, readout end (head) at smaller x.
  inline const wire& make_wire(double z, double a, double c) {
    double const ux = std::cos(a), uy = std::sin(a), h = 2000.;
    double const x0 = -c * std::sin(a), y0 = c * std::cos(a);
    return wire_between({x0 - h * ux, y0 - h * uy, z}, {x0 + h * ux, y0 + h * uy, z});
  }

  /// Sternheimer parameters and properties of graphite (as in kalman_material).
  inline sand::material_layer graphite(double z) {
    return {z, 4., {"Graphite", 2.21, 193.2, 0.49955, 78e-6, {0.2076, 2.9532, -0.0090, 2.4817, 2.8926, 0.14}}};
  }

  inline std::vector<sand::material_layer> toy_layers() {
    std::vector<sand::material_layer> v;
    for (int k = 1; k < n_planes / 3; ++k) {
      v.push_back(graphite(plane_z(3 * k) - 0.5 * plane_pitch));
    }
    return v;
  }

  /**
   * Covariance of the prior, for 1 GeV/c tracks: loose compared with the resolution of the fit at the first site
   * (about 0.1 mm, 1 mrad, 2% and 0.8 ns), as a seed from the track finder would be. The left-right resolution of the
   * DAF depends strongly on it, mostly through the time: see docs/kalman/daf.md, section "Seed requirements".
   */
  inline state::sym_matrix_t prior_cov() {
    state::sym_matrix_t c;
    c(state::X, state::X)     = 1. * 1.;
    c(state::Y, state::Y)     = 1. * 1.;
    c(state::TX, state::TX)   = 0.01 * 0.01;
    c(state::TY, state::TY)   = 0.01 * 0.01;
    c(state::QOP, state::QOP) = std::pow(0.1 / 1000., 2);
    c(state::T, state::T)     = 2. * 2.;
    return c;
  }

  /// The hit of a true track on one plane.
  struct toy_hit {
    state truth;        ///< True state on the plane
    const test::wire* wire; ///< Closest wire
    int plane{0};       ///< Index of the plane
    int side{0};        ///< True side
    double drift{0};    ///< True drift distance |d| [mm]
    double tdc{0};      ///< Smeared TDC [ns]
  };

  /**
   * True track with multiple scattering and mean energy loss at each layer, in the order of the motion (planes
   * 0..29 for direction +1, 29..0 for direction -1). The scattering angle of each layer is the one of the fit: the
   * Highland formula with the logarithm on the radiation lengths from the first to the last plane, along the straight
   * line of the start (sand::material_model::radiation_lengths(), as daf_fit() with a seed on the first plane), so
   * that the toy has the noise that the fit assumes.
   */
  inline std::vector<toy_hit> make_track(const state& start, const sand::magnetic_field& field,
                                         const sand::material_model& mb, std::mt19937& rng,
                                         const sand::particle& particle = mu) {
    std::normal_distribution<double> g(0., 1.);
    std::vector<toy_hit> hits;
    state truth = start;
    double const t_line =
        mb.radiation_lengths(start.position(), start.direction(),
                             plane_z(start.motion == sand::tracker::z_direction::downstream ? n_planes - 1 : 0));
    for (int j = 0; j < n_planes; ++j) {
      int const i    = start.motion == sand::tracker::z_direction::downstream ? j : n_planes - 1 - j;
      double const z = plane_z(i);
      if (j > 0) {
        for (auto const& l : mb.crossed_layers(truth.position(), truth.direction(), z)) {
          auto const r = detail::propagate_to_plane_without_material(truth, l.z, particle, field, max_step);
          BOOST_REQUIRE(r);
          auto const m = material_step(r->state.par, l, particle, +1, t_line);
          BOOST_REQUIRE(m);
          truth          = r->state;
          truth.par      = m->par;
          double const a = m->noise(state::TX, state::TX), b = m->noise(state::TX, state::TY),
                       c   = m->noise(state::TY, state::TY);
          double const l11 = std::sqrt(a), l21 = b / l11, l22 = std::sqrt(c - l21 * l21);
          double const g1 = g(rng), g2 = g(rng);
          truth.par[state::TX] += l11 * g1;
          truth.par[state::TY] += l21 * g1 + l22 * g2;
        }
        auto const r = detail::propagate_to_plane_without_material(truth, z, particle, field, max_step);
        BOOST_REQUIRE(r);
        truth = r->state;
      }
      double const a  = plane_angle(i);
      double const wc = wire_pitch * std::round(across(a, truth.par[state::X], truth.par[state::Y]) / wire_pitch);
      toy_hit h{truth, &make_wire(z, a, wc), i};
      double d, L;
      detail::wire_distance(truth.par, *h.wire, d, L);
      h.side  = d >= 0 ? +1 : -1;
      h.drift = std::abs(d);
      h.tdc   = expected_tdc(truth, *h.wire, h.side, cal).value + cal.time_resolution * g(rng);
      hits.push_back(h);
    }
    return hits;
  }

  /// Random 1 GeV/c muon on the first plane along the motion.
  inline state random_start(int direction, std::mt19937& rng) {
    std::normal_distribution<double> g(0., 1.);
    state s;
    s.motion          = direction > 0 ? sand::tracker::z_direction::downstream : sand::tracker::z_direction::upstream;
    s.z         = plane_z(direction > 0 ? 0 : n_planes - 1);
    s.par[state::X]   = 100. * g(rng);
    s.par[state::Y]   = 100. * g(rng);
    s.par[state::TX]  = 0.1 * g(rng);
    s.par[state::TY]  = 0.1 * g(rng);
    s.par[state::QOP] = (rng() % 2 ? 1. : -1.) / 1000.;
    s.par[state::T]   = 50. * g(rng);
    return s;
  }

  /**
   * Prior: the true state smeared with the loose covariance. Its covariance is the same, times inflate (> 1 for a
   * prior that is diffuse compared with its actual error).
   */
  inline state make_prior(const state& truth, std::mt19937& rng, double inflate = 1.) {
    std::normal_distribution<double> g(0., 1.);
    state s = truth;
    s.cov   = prior_cov();
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      s.par[i] += std::sqrt(s.cov(i, i)) * g(rng);
    }
    s.cov *= inflate;
    return s;
  }

  /// Id of a candidate: digit index times two, plus one for side +1.
  inline std::size_t candidate_id(std::size_t digit, int side) { return 2 * digit + (side > 0 ? 1 : 0); }

  /// One site per hit with the true side only.
  inline std::vector<site> known_side_sites(const std::vector<toy_hit>& hits) {
    std::vector<site> sites;
    for (auto const& h : hits) {
      sites.push_back({h.wire->z(), {{h.wire, cal, h.tdc, h.side, candidate_id(h.plane, h.side)}}});
    }
    return sites;
  }

  /// One site per hit with both sides; a noise digit on a fraction of the planes, candidates shuffled.
  inline std::vector<site> ambiguous_sites(const std::vector<toy_hit>& hits, double noise_fraction, std::mt19937& rng) {
    std::uniform_real_distribution<double> u(0., 1.);
    std::vector<site> sites;
    for (auto const& h : hits) {
      site s{h.wire->z(), {}};
      for (int side : {+1, -1}) {
        s.candidates.push_back({h.wire, cal, h.tdc, side, candidate_id(h.plane, side)});
      }
      if (u(rng) < noise_fraction) {
        // Another wire, one or two cells away, with a random TDC in the drift window of a cell.
        static int const offsets[4] = {-2, -1, 1, 2};
        double const a              = plane_angle(h.plane);
        double const wc = wire_pitch * std::round(across(a, h.truth.par[state::X], h.truth.par[state::Y]) / wire_pitch);
        auto const& wire = make_wire(h.wire->z(), a, wc + wire_pitch * offsets[rng() % 4]);
        double d, L;
        detail::wire_distance(h.truth.par, wire, d, L);
        double const tdc =
            h.truth.par[state::T] + L / cal.wire_velocity + cal.t0 + u(rng) * (0.5 * wire_pitch / cal.drift_velocity);
        for (int side : {+1, -1}) {
          s.candidates.push_back({&wire, cal, tdc, side, candidate_id(no_noise + h.plane, side)});
        }
        std::shuffle(s.candidates.begin(), s.candidates.end(), rng);
      }
      sites.push_back(s);
    }
    return sites;
  }

  /// Outcome of a fit and its result (track::fit), kept together for the checks.
  struct fitted {
    daf_outcome outcome;
    daf_result fit;
    bool ok() const { return outcome.ok(); }
  };

  /// Fit the sites with daf_fit() on a track with hypothesis particle, with the settings of the toy unless given.
  inline fitted fit_sites(const state& seed, const std::vector<site>& sites, const sand::magnetic_field& field,
                          const sand::material_model& mb, const daf_config& cfg, double step = max_step,
                          const sand::particle& particle = mu) {
    track trk{particle, sites, {}};
    auto outcome = daf_fit(trk, seed, {{field, mb, step}, cfg});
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

  inline char const* const par_names[state::s_dim] = {"x", "y", "tx", "ty", "q/p", "t"};

  /// Statistics of a sample of DAF fits.
  struct daf_stats {
    static constexpr int n_bins               = 7;
    static constexpr double edges[n_bins + 1] = {0., 0.1, 0.25, 0.5, 1., 2., 3., 10.};
    int site_total[n_bins]                    = {};
    int site_right[n_bins]                    = {};
    moments true_weight[n_bins];
    pull_sample pulls[state::s_dim];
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
      for (unsigned int i = 0; i < state::s_dim; ++i) {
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

  /**
   * Fit n tracks and collect the statistics. make_seed(truth, rng) gives the seed from the true state on the first
   * site. With true_side_only each site has the true side only; otherwise both sides, and a noise digit on a fraction
   * noise_fraction of the planes.
   */
  template <typename MakeSeed>
  daf_stats run_sample_with(int direction, double noise_fraction, int n, unsigned int seed, const daf_config& cfg,
                            MakeSeed make_seed, bool true_side_only = false) {
    sand::uniform_field const bf(sand::dir_3d(B, 0., 0.));
    sand::material_map const mb(toy_layers());
    std::mt19937 rng(seed);
    daf_stats st;
    for (int k = 0; k < n; ++k) {
      auto const hits    = make_track(random_start(direction, rng), bf, mb, rng);
      auto const sites   = true_side_only ? known_side_sites(hits) : ambiguous_sites(hits, noise_fraction, rng);
      auto const prior   = make_seed(hits.front().truth, rng);
      auto const fitted_ = fit_sites(prior, sites, bf, mb, cfg);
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
      st.time_bias.add(fit.par[state::T] - truth.par[state::T]);
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        st.pulls[i].add((fit.par[i] - truth.par[i]) / std::sqrt(fit.cov(i, i)));
      }
    }
    return st;
  }

  /// run_sample_with() with the seed of make_prior() and standard_daf(): the samples of kalman_daf.
  inline daf_stats run_sample(int direction, double noise_fraction, int n, unsigned int seed) {
    return run_sample_with(direction, noise_fraction, n, seed, standard_daf(),
                           [](const state& truth, std::mt19937& rng) { return make_prior(truth, rng); });
  }

  /// Widths of a seed: sigma(x, y) [mm], sigma(tx, ty), sigma(q/p) as a fraction of q/p (1 GeV/c), sigma(t) [ns].
  struct seed_sigma {
    double xy, slope, qop_fraction, t;
  };

  /// Seed: the true state smeared with the widths sg, carrying the diagonal covariance of those widths.
  inline state make_seed(const state& truth, const seed_sigma& sg, std::mt19937& rng) {
    std::normal_distribution<double> g(0., 1.);
    state s                 = truth;
    s.cov                          = state::sym_matrix_t();
    double const sig[state::s_dim] = {sg.xy, sg.xy, sg.slope, sg.slope, sg.qop_fraction / 1000., sg.t};
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      s.cov(i, i) = sig[i] * sig[i];
      s.par[i] += sig[i] * g(rng);
    }
    return s;
  }

} // namespace sand::tracker::kalman::test
