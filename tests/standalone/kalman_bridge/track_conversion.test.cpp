#define BOOST_TEST_MODULE track_conversion
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

// The sandreco data headers first: common/version.h must precede the ufw headers
#include <tracker/wire_hit.h>
#include <tracker/track.h>

#include "kalman/kalman_daf_toy.hpp"
#include "kalman/kalman_test_helpers.hpp"

#include <kalman_engine/kalman/daf.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <kalman_engine/kalman/track.hpp>
#include <kalman_engine/kalman_bridge/hypothesis_summary.hpp>
#include <kalman_engine/kalman_bridge/track_conversion.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <vector>

// Conversions between sand::tracker::kalman::track and sand::tracker::track on the toy tracks of the DAF tests
// (tests/standalone/kalman/kalman_daf_toy.hpp): kalman::track -> tracker::track keeps the sites, the hits, the states,
// the covariances, the weights and the residuals of the fit bit for bit, along and against the motion (the conversion
// copies doubles), and the meaning of each stored parameter is checked against the truth.
//
// The hits are in a tracker_hits store held by the test (no ufw context is needed: the conversions use the store
// they are given, not the store of the current context). One hit per toy digit; the channel of a hit is its position
// in the store, which is also the id of its candidates, as in a job (one hit per digit, in digit order).

using namespace sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
using namespace sand::tracker::kalman::test;
using tracker_track = sand::tracker::track;

namespace {

  /// The hits of a toy track in a store, and the sites with candidates whose id is the position of their hit.
  struct toy_event {
    sand::uniform_field bf{sand::dir_3d(B, 0., 0.)};
    sand::material_map mb{toy_layers()};
    std::vector<toy_hit> truth;
    std::vector<site> sites; ///< Along the motion
    sand::tracker::tracker_hits hits;
    state seed;                       ///< On the first site along the motion
    state end_seed;                   ///< On the last site along the motion

    explicit toy_event(unsigned int seed_value, int direction = +1, double noise = 0.3) {
      std::mt19937 rng(seed_value);
      truth          = make_track(random_start(direction, rng), bf, mb, rng);
      auto toy_sites = ambiguous_sites(truth, noise, rng);
      seed           = make_prior(truth.front().truth, rng);
      end_seed       = make_prior(truth.back().truth, rng);
      // One hit per toy digit: the toy id of a candidate is 2 * digit + (side > 0).
      std::map<std::size_t, std::size_t> hit_of_digit;
      for (auto& s : toy_sites) {
        for (auto& c : s.candidates) {
          auto const digit = c.id / 2;
          auto it          = hit_of_digit.find(digit);
          if (it == hit_of_digit.end()) {
            sand::channel_id ch;
            ch.raw         = hits.size();
            double const radius = 0.5 * wire_pitch;
            auto const key      = hits.push_back(sand::tracker::wire_hit(
                digit, ch, c.tdc, sand::test::crossing_interval(c.tdc, radius, c.wire->length(), cal)));
            it = hit_of_digit.emplace(digit, key.get()).first;
          }
          c.id = it->second;
        }
      }
      sites = toy_sites;
    }
  };

  /// The parameters of the state by name: position in tracker::track::state and in the Kalman state, written here
  /// independently of the table of the conversion
  struct named_parameter {
    tracker_track::state_index stored;
    unsigned int kalman;
    char const* name;
  };
  named_parameter const parameters[] = {{tracker_track::X, state::X, "x"},       {tracker_track::Y, state::Y, "y"},
                                        {tracker_track::TX, state::TX, "tx"},    {tracker_track::TY, state::TY, "ty"},
                                        {tracker_track::QOP, state::QOP, "q/p"}, {tracker_track::T, state::T, "t"}};

  /// The Kalman sites are those of the tracker track: z, the hit key, the side, the wire and the TDC of the hit.
  void check_sites(const std::vector<site>& sites, const tracker_track& t, const toy_event& ev, fit_direction order) {
    BOOST_REQUIRE_EQUAL(t.sites.size(), sites.size());
    auto const n = sites.size();
    for (std::size_t k = 0; k < n; ++k) {
      auto const& in  = sites[k];
      auto const& out = t.sites[order == fit_direction::along_motion ? k : n - 1 - k];
      BOOST_CHECK_EQUAL(out.z, in.z);
      BOOST_REQUIRE_EQUAL(out.hits.size(), in.candidates.size());
      for (std::size_t i = 0; i < in.candidates.size(); ++i) {
        auto const& c = in.candidates[i];
        auto const& h = out.hits[i];
        BOOST_CHECK_EQUAL(h.hit.get(), c.id);
        BOOST_CHECK_EQUAL(static_cast<int>(h.side), c.side);
        BOOST_CHECK_EQUAL(ev.hits.at(h.hit.get()).tdc(), c.tdc);
      }
    }
  }

  /// Sites ordered along the motion: z increasing in the direction of p_z
  void check_motion_order(const tracker_track& t) {
    for (std::size_t k = 1; k < t.sites.size(); ++k) {
      BOOST_CHECK_GT((t.sites[k].z - t.sites[k - 1].z) * t.z_direction, 0.);
    }
  }

  /// Fit and convert: the tracker track holds the fit bit for bit.
  void convert_fit(unsigned int seed_value, z_direction motion, fit_direction dir) {
    toy_event ev(seed_value, sign(motion));
    bool const along     = dir == fit_direction::along_motion;
    auto const fit_sites = along ? ev.sites : [&] {
      auto r = ev.sites;
      std::reverse(r.begin(), r.end());
      return r;
    }();
    auto const& seed     = along ? ev.seed : ev.end_seed;

    track first{mu, fit_sites, {}};
    auto const of = daf_fit(first, seed, {{ev.bf, ev.mb, max_step}, standard_daf()}, dir);
    BOOST_REQUIRE_MESSAGE(of.ok(), of.reason);

    // kalman::track -> tracker::track
    auto const t = to_tracker_track(first, of, 13, motion, dir, ev.hits);
    BOOST_CHECK(t.fitted());
    BOOST_CHECK(t.direction == to_tracker_direction(dir));
    BOOST_CHECK_EQUAL(t.z_direction, sign(motion));
    BOOST_CHECK_EQUAL(t.fit_hypothesis, 13);
    BOOST_CHECK_EQUAL(t.chi2, first.fit.chi2);
    BOOST_CHECK_EQUAL(t.ndf, first.fit.ndf);
    BOOST_CHECK_EQUAL(t.hypotheses.size(), 1u);
    BOOST_CHECK_NO_THROW(t.validate());
    check_sites(fit_sites, t, ev, dir);
    check_motion_order(t);
    auto const n = fit_sites.size();
    for (std::size_t k = 0; k < n; ++k) {
      auto const& st = first.fit.states[k];
      auto const& s  = t.sites[along ? k : n - 1 - k];
      for (auto const& p : parameters) {
        BOOST_CHECK_EQUAL(s.state[p.stored], st.par[p.kalman]);
        for (auto const& q : parameters) {
          BOOST_CHECK_EQUAL(s.cov(p.stored, q.stored), st.cov(p.kalman, q.kalman));
        }
      }
      for (std::size_t i = 0; i < s.hits.size(); ++i) {
        BOOST_CHECK_EQUAL(s.hits[i].weight, first.fit.weights[k][i]);
        BOOST_CHECK_EQUAL(s.hits[i].residual, first.fit.residuals[k][i]);
      }
    }
    // Meaning of the stored parameters, independent of the conversion: on the first site along the motion each named
    // parameter is the true one within 5 sigma of its stored error. A swap of two parameters (q/p about 1e-3 / MeV, t
    // tens of ns) fails here even if the conversion and this test made the same mistake.
    auto const& truth = ev.truth.front().truth;
    for (auto const& p : parameters) {
      double const pull =
          (t.sites.front().state[p.stored] - truth.par[p.kalman]) / std::sqrt(t.sites.front().cov(p.stored, p.stored));
      BOOST_CHECK_MESSAGE(std::abs(pull) < 5., p.name << ": stored minus true is " << pull << " sigma");
    }
  }

  /// The summary agrees with a Kalman fit that succeeded: chi2, ndf, and q/p with its standard deviation on the first
  /// site along the motion, bit for bit
  void check_summary(const tracker_track::hypothesis_fit& h, int code, const track& fitted) {
    BOOST_CHECK_EQUAL(h.hypothesis, code);
    BOOST_CHECK(h.status == tracker_track::fit_status::ok);
    BOOST_CHECK(h.status_reason.empty());
    BOOST_CHECK_EQUAL(h.chi2, fitted.fit.chi2);
    BOOST_CHECK_EQUAL(h.ndf, fitted.fit.ndf);
    auto const& st =
        fitted.fit.direction == fit_direction::along_motion ? fitted.fit.states.front() : fitted.fit.states.back();
    BOOST_CHECK_EQUAL(h.qop, st.par[state::QOP]);
    BOOST_CHECK_EQUAL(h.qop_sigma, std::sqrt(st.cov(state::QOP, state::QOP)));
  }

  /// Fit the same toy track as a muon and as a proton, the muon in direction dir and the proton in direction
  /// proton_dir; convert the muon fit and add the proton summary.
  void two_hypotheses(unsigned int seed_value, z_direction motion, fit_direction dir, fit_direction proton_dir) {
    toy_event ev(seed_value, sign(motion));
    auto in_order = [&ev](fit_direction d) {
      auto r = ev.sites;
      if (d == fit_direction::against_motion) {
        std::reverse(r.begin(), r.end());
      }
      return r;
    };
    auto seed_for = [&ev](fit_direction d) { return d == fit_direction::along_motion ? ev.seed : ev.end_seed; };

    track muon{mu, in_order(dir), {}};
    auto const om = daf_fit(muon, seed_for(dir), {{ev.bf, ev.mb, max_step}, standard_daf()}, dir);
    BOOST_REQUIRE_MESSAGE(om.ok(), om.reason);
    track prot{proton, in_order(proton_dir), {}};
    auto const op = daf_fit(prot, seed_for(proton_dir), {{ev.bf, ev.mb, max_step}, standard_daf()}, proton_dir);
    BOOST_REQUIRE_MESSAGE(op.ok(), op.reason);
    // Different hypotheses, different fits
    BOOST_CHECK_NE(muon.fit.chi2, prot.fit.chi2);

    auto t = to_tracker_track(muon, om, 13, motion, dir, ev.hits);
    BOOST_REQUIRE_EQUAL(t.hypotheses.size(), 1u);
    check_summary(t.hypotheses[0], 13, muon);
    // The start of the track is sites.front(), whatever the direction of the fit
    BOOST_CHECK_EQUAL(t.hypotheses[0].qop, t.sites.front().state[tracker_track::QOP]);

    add_hypothesis_fit(t, prot, op, 2212);
    BOOST_REQUIRE_EQUAL(t.hypotheses.size(), 2u);
    BOOST_REQUIRE(t.find_hypothesis(13) != nullptr && t.find_hypothesis(2212) != nullptr);
    check_summary(*t.find_hypothesis(13), 13, muon);
    check_summary(*t.find_hypothesis(2212), 2212, prot);
    BOOST_CHECK_NO_THROW(t.validate());
    // The same summary as the proton fit converted on its own
    auto const tp = to_tracker_track(prot, op, 2212, motion, proton_dir, ev.hits);
    auto const& a = *t.find_hypothesis(2212);
    auto const& b = tp.hypotheses.at(0);
    BOOST_CHECK(a.status == b.status && a.status_reason == b.status_reason);
    BOOST_CHECK_EQUAL(a.chi2, b.chi2);
    BOOST_CHECK_EQUAL(a.ndf, b.ndf);
    BOOST_CHECK_EQUAL(a.qop, b.qop);
    BOOST_CHECK_EQUAL(a.qop_sigma, b.qop_sigma);

    // A hypothesis already there, the fit hypothesis of the track, zero
    BOOST_CHECK_THROW(add_hypothesis_fit(t, prot, op, 2212), std::invalid_argument);
    BOOST_CHECK_THROW(add_hypothesis_fit(t, prot, op, -2212), std::invalid_argument);
    BOOST_CHECK_THROW(add_hypothesis_fit(t, muon, om, 13), std::invalid_argument);
    BOOST_CHECK_THROW(add_hypothesis_fit(t, prot, op, 0), std::invalid_argument);
    BOOST_CHECK_EQUAL(t.hypotheses.size(), 2u);
  }

} // namespace

BOOST_AUTO_TEST_CASE(fit_along_the_motion) {
  convert_fit(17601, z_direction::downstream, fit_direction::along_motion);
  convert_fit(17602, z_direction::upstream, fit_direction::along_motion);
}

BOOST_AUTO_TEST_CASE(fit_against_the_motion) {
  convert_fit(17603, z_direction::downstream, fit_direction::against_motion);
  convert_fit(17604, z_direction::upstream, fit_direction::against_motion);
}

// A track that is not fitted: sites and hits, status not_fitted, NaN in every fit quantity; no stored weights.
BOOST_AUTO_TEST_CASE(not_fitted_track) {
  toy_event ev(17605);
  track trk{mu, ev.sites, {}};
  auto const t = to_tracker_track(trk, 13, z_direction::downstream, fit_direction::along_motion, ev.hits);
  BOOST_CHECK(t.status == tracker_track::fit_status::not_fitted);
  BOOST_CHECK(!t.fitted());
  BOOST_CHECK(t.status_reason.empty());
  BOOST_CHECK(std::isnan(t.chi2) && std::isnan(t.ndf));
  BOOST_CHECK(t.hypotheses.empty());
  BOOST_CHECK_NO_THROW(t.validate());
  check_sites(ev.sites, t, ev, fit_direction::along_motion);
  for (auto const& s : t.sites) {
    BOOST_CHECK(std::all_of(s.state.begin(), s.state.end(), [](double x) { return std::isnan(x); }));
    BOOST_CHECK(std::all_of(s.covariance.begin(), s.covariance.end(), [](double x) { return std::isnan(x); }));
    for (auto const& h : s.hits) {
      BOOST_CHECK(std::isnan(h.weight) && std::isnan(h.residual) && std::isnan(h.drift_radius) && std::isnan(h.pull));
    }
  }

  // Sites given against the motion are stored reversed
  auto reversed_sites = ev.sites;
  std::reverse(reversed_sites.begin(), reversed_sites.end());
  track back{mu, reversed_sites, {}};
  auto const tb = to_tracker_track(back, 13, z_direction::downstream, fit_direction::against_motion, ev.hits);
  check_sites(reversed_sites, tb, ev, fit_direction::against_motion);
  check_motion_order(tb);
}

// A failed fit gives a track all the same: the status and reason (status_reason) of the failure, no fit quantities.
BOOST_AUTO_TEST_CASE(failed_fit) {
  toy_event ev(17606);
  track trk{mu, ev.sites, {}};
  auto bad_seed      = ev.seed;
  // Sites in increasing z: not along the motion of a seed going towards smaller z
  bad_seed.motion    = z_direction::upstream;
  auto const out     = daf_fit(trk, bad_seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE(out.status == daf_status::invalid_input);
  auto const t = to_tracker_track(trk, out, 13, z_direction::downstream, fit_direction::along_motion, ev.hits);
  BOOST_CHECK(t.status == tracker_track::fit_status::invalid_input);
  BOOST_CHECK_EQUAL(t.status_reason, out.reason);
  BOOST_CHECK(std::isnan(t.chi2));
  // The summary of the failed fit: status, status_reason, NaN
  BOOST_REQUIRE_EQUAL(t.hypotheses.size(), 1u);
  auto const& h = t.hypotheses[0];
  BOOST_CHECK_EQUAL(h.hypothesis, 13);
  BOOST_CHECK(h.status == tracker_track::fit_status::invalid_input);
  BOOST_CHECK_EQUAL(h.status_reason, out.reason);
  BOOST_CHECK(std::isnan(h.chi2) && std::isnan(h.ndf) && std::isnan(h.qop) && std::isnan(h.qop_sigma));
  BOOST_CHECK_NO_THROW(t.validate());
  check_sites(ev.sites, t, ev, fit_direction::along_motion);
  for (auto const& s : t.sites) {
    BOOST_CHECK(std::isnan(s.state[tracker_track::X]));
    for (auto const& h : s.hits) {
      BOOST_CHECK(std::isnan(h.weight));
    }
  }
}

// The resolved drift radius and the pull of each candidate, against their definitions; the true side has the larger
// weight on most sites, and there its drift radius is close to the true drift distance.
BOOST_AUTO_TEST_CASE(drift_radius_and_pull) {
  toy_event ev(17607, +1, 0.);
  track trk{mu, ev.sites, {}};
  auto const out = daf_fit(trk, ev.seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE_MESSAGE(out.ok(), out.reason);
  auto const t = to_tracker_track(trk, out, 13, z_direction::downstream, fit_direction::along_motion, ev.hits);
  moments radius_error;
  for (std::size_t k = 0; k < t.sites.size(); ++k) {
    auto const& st = trk.fit.states[k];
    for (std::size_t i = 0; i < t.sites[k].hits.size(); ++i) {
      auto const& c = ev.sites[k].candidates[i];
      auto const& h = t.sites[k].hits[i];
      double d, L;
      detail::wire_distance(st.par, *c.wire, d, L);
      BOOST_CHECK_EQUAL(h.drift_radius,
                        (c.tdc - st.par[state::T] - L / cal.wire_velocity - cal.t0) * cal.drift_velocity);
      auto const p = expected_tdc(st, *c.wire, c.side, cal);
      double const v =
          cal.time_resolution * cal.time_resolution - ROOT::Math::Dot(p.derivatives, st.cov * p.derivatives);
      BOOST_REQUIRE_GT(v, 0.);
      BOOST_CHECK_EQUAL(h.pull, h.residual / std::sqrt(v));
      if (c.side == ev.truth[k].side && h.weight > 0.5) {
        radius_error.add(h.drift_radius - ev.truth[k].drift);
      }
    }
  }
  // The error of the resolved radius is of the order of the time resolution times the drift velocity (0.175 mm)
  BOOST_TEST_MESSAGE("resolved drift radius minus true drift distance on the chosen true sides: mean "
                     << radius_error.mean() << " mm, RMS " << radius_error.width() << " mm over " << radius_error.n
                     << " sites");
  BOOST_CHECK_GT(radius_error.n, 0.);
}

// drift_radius() is the inverse of expected_tdc(): from the TDC expected for a state and a side it gives back side * d,
// for either side, with the constants of the candidate. The rounding is the one of the times (below 1000 ns)
// multiplied by the drift velocity.
BOOST_AUTO_TEST_CASE(drift_radius_inverts_the_expected_tdc) {
  sand::tracker::wire_calibration const calibration{0.05, 200., 3.5, 7.};
  double const tolerance = (16. * std::numeric_limits<double>::epsilon() * 1000.) * calibration.drift_velocity;
  std::mt19937 rng(204);
  std::uniform_real_distribution<double> uni(-1., 1.);
  for (int k = 0; k < 1000; ++k) {
    double const angle = pi * uni(rng);
    double const ux = std::cos(angle), uy = std::sin(angle);
    auto const& w =
        wire_between({30. - 2000. * ux, -40. - 2000. * uy, 1000.}, {30. + 2000. * ux, -40. + 2000. * uy, 1000.});
    double const along = 1900. * uni(rng), across_wire = 6. * uni(rng);
    state s;
    s.z              = w.z();
    s.par[state::X]  = 30. + along * ux - across_wire * uy;
    s.par[state::Y]  = -40. + along * uy + across_wire * ux;
    s.par[state::TX] = uni(rng);
    s.par[state::TY] = uni(rng);
    s.par[state::T]  = 100. * uni(rng);
    double d, L;
    detail::wire_distance(s.par, w, d, L);
    for (int side : {+1, -1}) {
      measurement_candidate const candidate{&w, calibration, expected_tdc(s, w, side, calibration).value, side, 0};
      BOOST_CHECK_SMALL(drift_radius(s, candidate) - side * d, tolerance);
    }
  }
}

// The fit hypothesis is a mass hypothesis without sign: the conversion stores the absolute value of the code it is
// given, the sign of the charge stays in q/p. Zero is not a hypothesis.
BOOST_AUTO_TEST_CASE(fit_hypothesis_without_sign) {
  toy_event ev(17609);
  track trk{mu, ev.sites, {}};
  BOOST_CHECK_EQUAL(
      to_tracker_track(trk, -13, z_direction::downstream, fit_direction::along_motion, ev.hits).fit_hypothesis, 13);
  BOOST_CHECK_EQUAL(
      to_tracker_track(trk, 2212, z_direction::downstream, fit_direction::along_motion, ev.hits).fit_hypothesis, 2212);
  BOOST_CHECK_THROW(to_tracker_track(trk, 0, z_direction::downstream, fit_direction::along_motion, ev.hits),
                    std::invalid_argument);

  auto const out = daf_fit(trk, ev.seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE_MESSAGE(out.ok(), out.reason);
  auto const t = to_tracker_track(trk, out, -13, z_direction::downstream, fit_direction::along_motion, ev.hits);
  BOOST_CHECK_EQUAL(t.fit_hypothesis, 13);
  BOOST_CHECK_THROW(to_tracker_track(trk, out, 0, z_direction::downstream, fit_direction::along_motion, ev.hits),
                    std::invalid_argument);
}

// Summaries of two hypotheses of the same track, for every combination of the directions of the two fits
BOOST_AUTO_TEST_CASE(hypothesis_summaries) {
  using fd = fit_direction;
  two_hypotheses(17610, z_direction::downstream, fd::along_motion, fd::along_motion);
  two_hypotheses(17611, z_direction::upstream, fd::along_motion, fd::against_motion);
  two_hypotheses(17612, z_direction::downstream, fd::against_motion, fd::along_motion);
  two_hypotheses(17613, z_direction::upstream, fd::against_motion, fd::against_motion);
}

// add_hypothesis_fit() takes only a fit of the same sites, and records a failed fit with NaN
BOOST_AUTO_TEST_CASE(hypothesis_summary_of_other_sites_or_failed_fit) {
  toy_event ev(17614);
  track muon{mu, ev.sites, {}};
  auto const om = daf_fit(muon, ev.seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE_MESSAGE(om.ok(), om.reason);
  auto t = to_tracker_track(muon, om, 13, z_direction::downstream, fit_direction::along_motion, ev.hits);

  // One site fewer
  auto fewer = ev.sites;
  fewer.pop_back();
  track short_track{proton, fewer, {}};
  BOOST_CHECK_THROW(add_hypothesis_fit(t, short_track, daf_outcome{daf_status::invalid_input, "x"}, 2212),
                    std::invalid_argument);
  // The same number of sites, another z
  auto moved = ev.sites;
  moved.front().z += 1.;
  track other{proton, moved, {}};
  BOOST_CHECK_THROW(add_hypothesis_fit(t, other, daf_outcome{daf_status::invalid_input, "x"}, 2212),
                    std::invalid_argument);
  // A fit in the order opposite to the one it declares cannot be told from another track: rejected
  track prot{proton, ev.sites, {}};
  auto const op = daf_fit(prot, ev.seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE_MESSAGE(op.ok(), op.reason);
  auto wrong          = prot;
  wrong.fit.direction = fit_direction::against_motion;
  BOOST_CHECK_THROW(add_hypothesis_fit(t, wrong, op, 2212), std::invalid_argument);
  BOOST_CHECK_EQUAL(t.hypotheses.size(), 1u);

  // A failed fit: status, status_reason and NaN
  track failed{proton, ev.sites, {}};
  auto bad_seed      = ev.seed;
  bad_seed.motion    = z_direction::upstream;
  auto const of      = daf_fit(failed, bad_seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE(of.status == daf_status::invalid_input);
  add_hypothesis_fit(t, failed, of, -2212); // stored without sign
  auto const* h = t.find_hypothesis(2212);
  BOOST_REQUIRE(h != nullptr);
  BOOST_CHECK(h->status == tracker_track::fit_status::invalid_input);
  BOOST_CHECK_EQUAL(h->status_reason, of.reason);
  BOOST_CHECK(std::isnan(h->chi2) && std::isnan(h->ndf) && std::isnan(h->qop) && std::isnan(h->qop_sigma));
  BOOST_CHECK_NO_THROW(t.validate());
}

// add_hypothesis_fit() treats the code as to_tracker_track() does: it stores the absolute value and rejects zero
BOOST_AUTO_TEST_CASE(hypothesis_summary_code_without_sign) {
  toy_event ev(17615);
  track muon{mu, ev.sites, {}};
  auto const om = daf_fit(muon, ev.seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE_MESSAGE(om.ok(), om.reason);
  track prot{proton, ev.sites, {}};
  auto const op = daf_fit(prot, ev.seed, {{ev.bf, ev.mb, max_step}, standard_daf()});
  BOOST_REQUIRE_MESSAGE(op.ok(), op.reason);

  auto const base  = to_tracker_track(muon, om, 13, z_direction::downstream, fit_direction::along_motion, ev.hits);
  auto signed_code = base;
  auto plain_code  = base;
  add_hypothesis_fit(signed_code, prot, op, -2212);
  add_hypothesis_fit(plain_code, prot, op, 2212);
  BOOST_REQUIRE_EQUAL(signed_code.hypotheses.size(), 2u);
  BOOST_CHECK(signed_code.find_hypothesis(-2212) == nullptr);
  BOOST_REQUIRE(signed_code.find_hypothesis(2212) != nullptr);
  // The same summary, bit for bit, as with the code without sign
  auto const& a = *signed_code.find_hypothesis(2212);
  auto const& b = *plain_code.find_hypothesis(2212);
  BOOST_CHECK(a.status == b.status && a.status_reason == b.status_reason);
  BOOST_CHECK_EQUAL(a.chi2, b.chi2);
  BOOST_CHECK_EQUAL(a.ndf, b.ndf);
  BOOST_CHECK_EQUAL(a.qop, b.qop);
  BOOST_CHECK_EQUAL(a.qop_sigma, b.qop_sigma);
  check_summary(a, 2212, prot);
  BOOST_CHECK_NO_THROW(signed_code.validate());

  // Zero is not a hypothesis; -13 is the fit hypothesis of the track. Neither changes the track
  auto t = base;
  BOOST_CHECK_THROW(add_hypothesis_fit(t, prot, op, 0), std::invalid_argument);
  BOOST_CHECK_THROW(add_hypothesis_fit(t, prot, op, -13), std::invalid_argument);
  BOOST_CHECK_EQUAL(t.hypotheses.size(), 1u);
}

// A key outside the store is an error, not a silent wrong hit.
BOOST_AUTO_TEST_CASE(candidate_outside_the_store) {
  toy_event ev(17608);
  auto sites                     = ev.sites;
  sites.front().candidates[0].id = ev.hits.size();
  track trk{mu, sites, {}};
  BOOST_CHECK_THROW(to_tracker_track(trk, 13, z_direction::downstream, fit_direction::along_motion, ev.hits),
                    std::out_of_range);
}

// Every status of the DAF maps to the status of the same name in sand::tracker::track, with its value in the file
// format; a value outside the enumeration is an error.
BOOST_AUTO_TEST_CASE(every_daf_status) {
  using ts = tracker_track::fit_status;
  struct status_case {
    daf_status in;
    ts out;
    int stored;
  };
  status_case const cases[] = {{daf_status::ok, ts::ok, 1},
                               {daf_status::invalid_input, ts::invalid_input, 3},
                               {daf_status::propagation_failed, ts::propagation_failed, 4},
                               {daf_status::not_positive_definite, ts::not_positive_definite, 5},
                               {daf_status::no_measurements, ts::no_measurements, 6}};
  for (auto const& c : cases) {
    BOOST_CHECK(to_tracker_status(c.in) == c.out);
    BOOST_CHECK_EQUAL(static_cast<int>(to_tracker_status(c.in)), c.stored);
  }
  BOOST_CHECK_THROW(to_tracker_status(static_cast<daf_status>(99)), std::invalid_argument);
}

// write_stored_state() puts each parameter at its state_index and the covariance element (i, j), i >= j, at
// i (i + 1) / 2 + j; read_stored_state() gives the state back bit for bit and leaves z and direction alone.
BOOST_AUTO_TEST_CASE(stored_state_layout_and_round_trip) {
  state st;
  st.z         = 1234.5;
  st.motion    = z_direction::upstream;
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    st.par[i] = (i + 1.) / 3.;
    for (unsigned int j = 0; j <= i; ++j) {
      st.cov(i, j) = (10. * i + j + 1.) / 7.;
    }
  }
  std::array<double, tracker_track::state_size> values{};
  std::array<double, tracker_track::covariance_size> covariance{};
  write_stored_state(st, values, covariance);
  // The layout, element by element by hand
  BOOST_CHECK_EQUAL(values[tracker_track::X], st.par[state::X]);
  BOOST_CHECK_EQUAL(values[tracker_track::Y], st.par[state::Y]);
  BOOST_CHECK_EQUAL(values[tracker_track::TX], st.par[state::TX]);
  BOOST_CHECK_EQUAL(values[tracker_track::TY], st.par[state::TY]);
  BOOST_CHECK_EQUAL(values[tracker_track::QOP], st.par[state::QOP]);
  BOOST_CHECK_EQUAL(values[tracker_track::T], st.par[state::T]);
  BOOST_CHECK_EQUAL(covariance[0], st.cov(state::X, state::X));
  BOOST_CHECK_EQUAL(covariance[1], st.cov(state::Y, state::X));
  BOOST_CHECK_EQUAL(covariance[2], st.cov(state::Y, state::Y));
  BOOST_CHECK_EQUAL(covariance[9], st.cov(state::TY, state::TY));
  BOOST_CHECK_EQUAL(covariance[12], st.cov(state::QOP, state::TX));
  BOOST_CHECK_EQUAL(covariance[15], st.cov(state::T, state::X));
  BOOST_CHECK_EQUAL(covariance[19], st.cov(state::T, state::QOP));
  BOOST_CHECK_EQUAL(covariance[20], st.cov(state::T, state::T));
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    for (unsigned int j = 0; j <= i; ++j) {
      BOOST_CHECK_EQUAL(covariance[i * (i + 1) / 2 + j], st.cov(i, j));
    }
  }
  // The round trip
  state back;
  back.z         = -5.;
  back.motion    = z_direction::downstream;
  read_stored_state(values, covariance, back);
  BOOST_CHECK_EQUAL(back.z, -5.);
  BOOST_CHECK(back.motion == z_direction::downstream);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    BOOST_CHECK_EQUAL(back.par[i], st.par[i]);
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      BOOST_CHECK_EQUAL(back.cov(i, j), st.cov(i, j));
    }
  }
}

FIX_TEST_EXIT
