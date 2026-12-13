#define BOOST_TEST_MODULE track_conversion
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

// The sandreco data headers first: common/version.h must precede the ufw headers
#include <tracker/hit.h>
#include <tracker/track.h>

#include "kalman/kalman_daf_toy.hpp"
#include "kalman/kalman_test_helpers.hpp"

#include <kalman/daf.hpp>
#include <kalman/track.hpp>
#include <kalman/track_conversion.hpp>
#include <kalman/tracker_hit.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <random>
#include <stdexcept>
#include <vector>

// Conversions between sand::tracker::kalman::track and sand::tracker::track on the toy tracks of the DAF tests
// (tests/standalone/kalman/kalman_daf_toy.hpp): kalman::track -> tracker::track -> kalman::track gives back the sites,
// and the refit with the seed, the direction and the settings of the first fit gives its result bit for bit, along and
// against the motion. The checks are exact: the round trip copies doubles and the refit repeats the same operations.
//
// The hits are in a tracker_hits store held by the test (no ufw context is needed: the conversions use the store
// they are given, not the store of the current context). One hit per toy digit; the channel of a hit is its position
// in the store, which is also the id of its candidates, as in a job (one hit per digit, in digit order).

using namespace sand::tracker::kalman;
using namespace sand::tracker::kalman::test;
using tracker_track = sand::tracker::track;

namespace {

  /// The hits of a toy track in a store, and the sites with candidates whose id is the position of their hit.
  struct toy_event {
    uniform_probe bf{B, 0., 0.};
    fixed_material mb{toy_layers()};
    std::vector<toy_hit> truth;
    std::vector<site> sites; ///< Along the motion
    sand::tracker::tracker_hits hits;
    std::vector<wire_geometry> wires; ///< wires[i]: wire of hit i
    state seed;                       ///< On the first site along the motion
    state end_seed;                   ///< On the last site along the motion

    explicit toy_event(unsigned int seed_value, int direction = +1, double noise = 0.3) {
      std::mt19937 rng(seed_value);
      truth          = make_track(random_start(direction, rng), bf.probe, mb.probe, rng);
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
            auto const& hd = c.wire.head();
            auto const& tl = c.wire.tail();
            sand::pos_3d const head(hd[0], hd[1], hd[2]);
            sand::dir_3d const along(tl[0] - hd[0], tl[1] - hd[1], tl[2] - hd[2]);
            double const radius = 0.5 * wire_pitch;
            auto const key =
                hits.push_back(sand::tracker::hit(digit, ch, head + 0.5 * along, along / c.wire.length(),
                                                  crossing_time(c.tdc, radius, c.wire.length(), cal), radius, c.tdc));
            wires.push_back(c.wire);
            it = hit_of_digit.emplace(digit, key.get()).first;
          }
          c.id = it->second;
        }
      }
      sites = toy_sites;
    }

    wire_lookup wire_of() const {
      return [this](const sand::tracker::hit& h) { return wires.at(h.channel().raw); };
    }
  };

  /// The parameters of the state by name: position in tracker::track::state and in the Kalman state, written here
  /// independently of the table of the conversion
  struct named_parameter {
    tracker_track::state_index stored;
    unsigned int kalman;
    char const* name;
  };
  named_parameter const parameters[] = {{tracker_track::X, X, "x"},       {tracker_track::Y, Y, "y"},
                                        {tracker_track::TX, TX, "tx"},    {tracker_track::TY, TY, "ty"},
                                        {tracker_track::QOP, QOP, "q/p"}, {tracker_track::T, T, "t"}};

  /// The two fits succeeded and gave the same result, bit for bit
  void check_same_fit(const daf_outcome& oa, const daf_result& a, const daf_outcome& ob, const daf_result& b) {
    BOOST_REQUIRE_MESSAGE(oa.ok() && ob.ok(), oa.reason << " / " << ob.reason);
    BOOST_CHECK(a.direction == b.direction);
    BOOST_CHECK_EQUAL(a.iterations, b.iterations);
    BOOST_CHECK_EQUAL(a.converged, b.converged);
    BOOST_CHECK_EQUAL(a.chi2, b.chi2);
    BOOST_CHECK_EQUAL(a.smoothed_chi2, b.smoothed_chi2);
    BOOST_CHECK_EQUAL(a.ndf, b.ndf);
    BOOST_CHECK(a.weights == b.weights);
    BOOST_CHECK(a.residuals == b.residuals);
    BOOST_CHECK(a.skipped_sites == b.skipped_sites);
    BOOST_REQUIRE_EQUAL(a.states.size(), b.states.size());
    for (std::size_t k = 0; k < a.states.size(); ++k) {
      BOOST_CHECK_EQUAL(a.states[k].z, b.states[k].z);
      BOOST_CHECK_EQUAL(a.states[k].direction, b.states[k].direction);
      BOOST_CHECK(a.states[k].par == b.states[k].par);
      BOOST_CHECK(a.states[k].cov == b.states[k].cov);
    }
  }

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

  /// Fit, convert, convert back and refit; the refit gives the first fit bit for bit.
  void round_trip(unsigned int seed_value, int z_direction, fit_direction dir) {
    toy_event ev(seed_value, z_direction);
    bool const along     = dir == fit_direction::along_motion;
    auto const fit_sites = along ? ev.sites : [&] {
      auto r = ev.sites;
      std::reverse(r.begin(), r.end());
      return r;
    }();
    auto const& seed     = along ? ev.seed : ev.end_seed;

    track first{mu, fit_sites, {}};
    auto const of = daf_fit(first, seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf(), dir);
    BOOST_REQUIRE_MESSAGE(of.ok(), of.reason);

    // kalman::track -> tracker::track
    auto const t = to_tracker_track(first, of, 13, z_direction, dir, ev.hits, cal);
    BOOST_CHECK(t.fitted());
    BOOST_CHECK(t.direction == to_tracker_direction(dir));
    BOOST_CHECK_EQUAL(t.z_direction, z_direction);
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

    // The state on the first site the particle crosses is the first of the tracker track, whatever the direction
    auto const& on_first = along ? first.fit.states.front() : first.fit.states.back();
    BOOST_CHECK(to_kalman_state(t, 0).par == on_first.par);
    BOOST_CHECK(to_kalman_state(t, 0).cov == on_first.cov);
    BOOST_CHECK_EQUAL(to_kalman_state(t, 0).direction, z_direction);

    // tracker::track -> kalman::track: the same sites, in the order of the fit
    auto again = to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::configured);
    BOOST_CHECK(again.initial_weights.empty());
    BOOST_CHECK_EQUAL(again.hypothesis.mass, mu.mass);
    BOOST_CHECK_EQUAL(again.hypothesis.abs_charge, mu.abs_charge);
    BOOST_REQUIRE_EQUAL(again.sites.size(), n);
    for (std::size_t k = 0; k < n; ++k) {
      BOOST_CHECK_EQUAL(again.sites[k].z, fit_sites[k].z);
      BOOST_REQUIRE_EQUAL(again.sites[k].candidates.size(), fit_sites[k].candidates.size());
      for (std::size_t i = 0; i < fit_sites[k].candidates.size(); ++i) {
        auto const& a = again.sites[k].candidates[i];
        auto const& b = fit_sites[k].candidates[i];
        BOOST_CHECK(a.wire.head() == b.wire.head());
        BOOST_CHECK(a.wire.tail() == b.wire.tail());
        BOOST_CHECK_EQUAL(a.tdc, b.tdc);
        BOOST_CHECK_EQUAL(a.side, b.side);
        BOOST_CHECK_EQUAL(a.id, b.id);
      }
    }

    // The refit with the seed, the direction and the settings of the first fit gives its result
    auto const oa =
        daf_fit(again, seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf(), to_kalman_direction(t.direction));
    check_same_fit(of, first.fit, oa, again.fit);

    // With the stored weights: the initial weights are the weights of the first fit, in the order of the fit
    auto const stored = to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::stored);
    BOOST_CHECK(stored.initial_weights == first.fit.weights);
    auto refit    = stored;
    auto const os = daf_fit(refit, seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf(), dir);
    BOOST_CHECK_MESSAGE(os.ok(), os.reason);
  }

  /// The summary agrees with a Kalman fit that succeeded: chi2, ndf, and q/p with its standard deviation on the first
  /// site along the motion, bit for bit
  void check_summary(const tracker_track::hypothesis_fit& h, int code, const track& fitted) {
    BOOST_CHECK_EQUAL(h.hypothesis, code);
    BOOST_CHECK(h.status == tracker_track::fit_status::ok);
    BOOST_CHECK(h.reason.empty());
    BOOST_CHECK_EQUAL(h.chi2, fitted.fit.chi2);
    BOOST_CHECK_EQUAL(h.ndf, fitted.fit.ndf);
    auto const& st =
        fitted.fit.direction == fit_direction::along_motion ? fitted.fit.states.front() : fitted.fit.states.back();
    BOOST_CHECK_EQUAL(h.qop, st.par[QOP]);
    BOOST_CHECK_EQUAL(h.qop_sigma, std::sqrt(st.cov(QOP, QOP)));
  }

  /// Fit the same toy track as a muon and as a proton, the muon in direction dir and the proton in direction
  /// proton_dir; convert the muon fit and add the proton summary.
  void two_hypotheses(unsigned int seed_value, int z_direction, fit_direction dir, fit_direction proton_dir) {
    toy_event ev(seed_value, z_direction);
    auto in_order = [&ev](fit_direction d) {
      auto r = ev.sites;
      if (d == fit_direction::against_motion) {
        std::reverse(r.begin(), r.end());
      }
      return r;
    };
    auto seed_for = [&ev](fit_direction d) { return d == fit_direction::along_motion ? ev.seed : ev.end_seed; };

    track muon{mu, in_order(dir), {}};
    auto const om = daf_fit(muon, seed_for(dir), ev.bf.probe, ev.mb.probe, cal, prop, standard_daf(), dir);
    BOOST_REQUIRE_MESSAGE(om.ok(), om.reason);
    track prot{proton, in_order(proton_dir), {}};
    auto const op =
        daf_fit(prot, seed_for(proton_dir), ev.bf.probe, ev.mb.probe, cal, prop, standard_daf(), proton_dir);
    BOOST_REQUIRE_MESSAGE(op.ok(), op.reason);
    // Different hypotheses, different fits
    BOOST_CHECK_NE(muon.fit.chi2, prot.fit.chi2);

    auto t = to_tracker_track(muon, om, 13, z_direction, dir, ev.hits, cal);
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
    auto const tp = to_tracker_track(prot, op, 2212, z_direction, proton_dir, ev.hits, cal);
    auto const& a = *t.find_hypothesis(2212);
    auto const& b = tp.hypotheses.at(0);
    BOOST_CHECK(a.status == b.status && a.reason == b.reason);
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

    // The round trip still reproduces the muon fit bit for bit
    auto again    = to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::configured);
    auto const oa = daf_fit(again, seed_for(dir), ev.bf.probe, ev.mb.probe, cal, prop, standard_daf(),
                            to_kalman_direction(t.direction));
    check_same_fit(om, muon.fit, oa, again.fit);
  }

} // namespace

BOOST_AUTO_TEST_CASE(round_trip_along_the_motion) {
  round_trip(17601, +1, fit_direction::along_motion);
  round_trip(17602, -1, fit_direction::along_motion);
}

BOOST_AUTO_TEST_CASE(round_trip_against_the_motion) {
  round_trip(17603, +1, fit_direction::against_motion);
  round_trip(17604, -1, fit_direction::against_motion);
}

// A track that is not fitted: sites and hits, status not_fitted, NaN in every fit quantity; no stored weights.
BOOST_AUTO_TEST_CASE(not_fitted_track) {
  toy_event ev(17605);
  track trk{mu, ev.sites, {}};
  auto const t = to_tracker_track(trk, 13, +1, fit_direction::along_motion, ev.hits);
  BOOST_CHECK(t.status == tracker_track::fit_status::not_fitted);
  BOOST_CHECK(!t.fitted());
  BOOST_CHECK(t.reason.empty());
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
  BOOST_CHECK_THROW(to_kalman_state(t, 0), std::invalid_argument);
  BOOST_CHECK_THROW(to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::stored), std::invalid_argument);
  auto const k = to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::configured);
  BOOST_CHECK_EQUAL(k.sites.size(), ev.sites.size());

  // Sites given against the motion are stored reversed
  auto reversed_sites = ev.sites;
  std::reverse(reversed_sites.begin(), reversed_sites.end());
  track back{mu, reversed_sites, {}};
  auto const tb = to_tracker_track(back, 13, +1, fit_direction::against_motion, ev.hits);
  check_sites(reversed_sites, tb, ev, fit_direction::against_motion);
  check_motion_order(tb);
}

// A failed fit gives a track all the same: the status and reason of the failure, no fit quantities.
BOOST_AUTO_TEST_CASE(failed_fit) {
  toy_event ev(17606);
  track trk{mu, ev.sites, {}};
  auto bad_seed      = ev.seed;
  bad_seed.direction = -1; // sites in increasing z: not along the motion of a seed going towards smaller z
  auto const out     = daf_fit(trk, bad_seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE(out.status == daf_status::invalid_input);
  auto const t = to_tracker_track(trk, out, 13, +1, fit_direction::along_motion, ev.hits, cal);
  BOOST_CHECK(t.status == tracker_track::fit_status::invalid_input);
  BOOST_CHECK_EQUAL(t.reason, out.reason);
  BOOST_CHECK(std::isnan(t.chi2));
  // The summary of the failed fit: status, reason, NaN
  BOOST_REQUIRE_EQUAL(t.hypotheses.size(), 1u);
  auto const& h = t.hypotheses[0];
  BOOST_CHECK_EQUAL(h.hypothesis, 13);
  BOOST_CHECK(h.status == tracker_track::fit_status::invalid_input);
  BOOST_CHECK_EQUAL(h.reason, out.reason);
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
  auto const out = daf_fit(trk, ev.seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE_MESSAGE(out.ok(), out.reason);
  auto const t = to_tracker_track(trk, out, 13, +1, fit_direction::along_motion, ev.hits, cal);
  moments radius_error;
  for (std::size_t k = 0; k < t.sites.size(); ++k) {
    auto const& st = trk.fit.states[k];
    for (std::size_t i = 0; i < t.sites[k].hits.size(); ++i) {
      auto const& c = ev.sites[k].candidates[i];
      auto const& h = t.sites[k].hits[i];
      double d, L;
      detail::wire_distance(st.par, c.wire, d, L);
      BOOST_CHECK_EQUAL(h.drift_radius,
                        (c.tdc - st.par[T] - L / cal.wire_velocity - cal.t0_offset) * cal.drift_velocity);
      auto const p   = wire_time(st, c.wire, c.side, cal);
      double const v = cal.time_resolution * cal.time_resolution - ROOT::Math::Dot(p.H, st.cov * p.H);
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

// The fit hypothesis is a mass hypothesis without sign: the conversion stores the absolute value of the code it is
// given, the sign of the charge stays in q/p. Zero is not a hypothesis, and a stored code that is not positive cannot
// be converted back.
BOOST_AUTO_TEST_CASE(fit_hypothesis_without_sign) {
  toy_event ev(17609);
  track trk{mu, ev.sites, {}};
  BOOST_CHECK_EQUAL(to_tracker_track(trk, -13, +1, fit_direction::along_motion, ev.hits).fit_hypothesis, 13);
  BOOST_CHECK_EQUAL(to_tracker_track(trk, 2212, +1, fit_direction::along_motion, ev.hits).fit_hypothesis, 2212);
  BOOST_CHECK_THROW(to_tracker_track(trk, 0, +1, fit_direction::along_motion, ev.hits), std::invalid_argument);

  auto const out = daf_fit(trk, ev.seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE_MESSAGE(out.ok(), out.reason);
  auto t = to_tracker_track(trk, out, -13, +1, fit_direction::along_motion, ev.hits, cal);
  BOOST_CHECK_EQUAL(t.fit_hypothesis, 13);
  BOOST_CHECK_THROW(to_tracker_track(trk, out, 0, +1, fit_direction::along_motion, ev.hits, cal),
                    std::invalid_argument);
  BOOST_CHECK_NO_THROW(to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::configured));
  for (int bad : {0, -13}) {
    t.fit_hypothesis = bad;
    BOOST_CHECK_THROW(to_kalman_track(t, ev.hits, ev.wire_of(), mu, refit_weights::configured), std::invalid_argument);
  }
}

// Summaries of two hypotheses of the same track, for every combination of the directions of the two fits
BOOST_AUTO_TEST_CASE(hypothesis_summaries) {
  using fd = fit_direction;
  two_hypotheses(17610, +1, fd::along_motion, fd::along_motion);
  two_hypotheses(17611, -1, fd::along_motion, fd::against_motion);
  two_hypotheses(17612, +1, fd::against_motion, fd::along_motion);
  two_hypotheses(17613, -1, fd::against_motion, fd::against_motion);
}

// add_hypothesis_fit() takes only a fit of the same sites, and records a failed fit with NaN
BOOST_AUTO_TEST_CASE(hypothesis_summary_of_other_sites_or_failed_fit) {
  toy_event ev(17614);
  track muon{mu, ev.sites, {}};
  auto const om = daf_fit(muon, ev.seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE_MESSAGE(om.ok(), om.reason);
  auto t = to_tracker_track(muon, om, 13, +1, fit_direction::along_motion, ev.hits, cal);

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
  auto const op = daf_fit(prot, ev.seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE_MESSAGE(op.ok(), op.reason);
  auto wrong          = prot;
  wrong.fit.direction = fit_direction::against_motion;
  BOOST_CHECK_THROW(add_hypothesis_fit(t, wrong, op, 2212), std::invalid_argument);
  BOOST_CHECK_EQUAL(t.hypotheses.size(), 1u);

  // A failed fit: status, reason and NaN
  track failed{proton, ev.sites, {}};
  auto bad_seed      = ev.seed;
  bad_seed.direction = -1;
  auto const of      = daf_fit(failed, bad_seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE(of.status == daf_status::invalid_input);
  add_hypothesis_fit(t, failed, of, -2212); // stored without sign
  auto const* h = t.find_hypothesis(2212);
  BOOST_REQUIRE(h != nullptr);
  BOOST_CHECK(h->status == tracker_track::fit_status::invalid_input);
  BOOST_CHECK_EQUAL(h->reason, of.reason);
  BOOST_CHECK(std::isnan(h->chi2) && std::isnan(h->ndf) && std::isnan(h->qop) && std::isnan(h->qop_sigma));
  BOOST_CHECK_NO_THROW(t.validate());
}

// add_hypothesis_fit() treats the code as to_tracker_track() does: it stores the absolute value and rejects zero
BOOST_AUTO_TEST_CASE(hypothesis_summary_code_without_sign) {
  toy_event ev(17615);
  track muon{mu, ev.sites, {}};
  auto const om = daf_fit(muon, ev.seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE_MESSAGE(om.ok(), om.reason);
  track prot{proton, ev.sites, {}};
  auto const op = daf_fit(prot, ev.seed, ev.bf.probe, ev.mb.probe, cal, prop, standard_daf());
  BOOST_REQUIRE_MESSAGE(op.ok(), op.reason);

  auto const base  = to_tracker_track(muon, om, 13, +1, fit_direction::along_motion, ev.hits, cal);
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
  BOOST_CHECK(a.status == b.status && a.reason == b.reason);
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
  BOOST_CHECK_THROW(to_tracker_track(trk, 13, +1, fit_direction::along_motion, ev.hits), std::out_of_range);
}

FIX_TEST_EXIT
