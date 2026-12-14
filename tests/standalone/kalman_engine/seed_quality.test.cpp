#define BOOST_TEST_MODULE seed_quality
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

// The sandreco data headers first: common/version.h must precede the ufw headers
#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/track.h>

#include "kalman/kalman_test_helpers.hpp"

#include <kalman/measurement.hpp>
#include <kalman/session.hpp>
#include <kalman/track_conversion.hpp>
#include <kalman/tracker_hit.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// sand::tracker::kalman::seed_quality() alone, on a constructed track: nine wires, three stations of three views (0,
// -5, +5 degrees) in a uniform field of 0.6 T along x, with the TDC of the measurement model of the DAF.
// - Exact TDC give chi2 = 0 and ndf = 9 - 6 = 3. The TDC are computed with the operations seed_quality() repeats
//   (the same session, propagation and wire_time()), so chi2 is 0 exactly.
// - A TDC moved by k sigma adds k^2 to the chi2. The residual is (TDC + k sigma) - prediction, rounded once: at TDC of
//   about 1000 ns the error of k sigma is below 1e-12 ns, so the chi2 matches k^2 within 1e-9.
// - The distance is unsigned: TDC written out from |d| (no side) fit with chi2 0 up to rounding, for the wires of the
//   track and for the same wires on the other side of it.
// - The conversions of the seed state: to_kalman_state() and set_seed_state() map the six parameters and the
//   covariance through the same table, both ways, bit for bit.
// - The errors of the call throw: fewer than 7 hits, a key outside the store, a hit twice, a state that is not finite,
//   a bad direction, an unbound session.
// - The failures that depend on the data are returned with a status and a reason, and do not throw: a propagation that
//   fails (a state too steep for the propagator; a momentum so low that the track curls before the planes of the
//   wires) and a residual that is not finite (a TDC that is not finite).

namespace kf = sand::tracker::kalman;
using kf::test::standard_daf;

namespace {

  const kf::reco_calibration s_cal{0.05, 200., 3.5, 12.};
  const kf::propagator_config s_prop{50., 1000.};
  constexpr double s_half_len = 1600.; // mm, half length of the wires
  constexpr double s_offset   = 4.;    // mm, distance of the wires from the track, within the 10 mm of a cell

  /// A wire of view angle alpha in the plane z through the point (x, y) moved by offset along n = (-sin a, cos a)
  kf::wire_geometry make_wire(double alpha, double x, double y, double offset, double z) {
    double const ux = std::cos(alpha), uy = std::sin(alpha);
    double const x0 = x - uy * offset, y0 = y + ux * offset;
    return kf::wire_geometry({x0 - s_half_len * ux, y0 - s_half_len * uy, z},
                             {x0 + s_half_len * ux, y0 + s_half_len * uy, z});
  }

  /// A seed on the last wire plane, its nine wires and their hits in a store; the channel of hit i is i
  struct constructed {
    sand::uniform_field field{sand::dir_3d(0.6, 0., 0.)};
    kf::session kfs{sand::field_probe(field), s_prop, s_cal, standard_daf()};
    kf::state truth;
    std::vector<kf::wire_geometry> wires;
    std::vector<double> tdc;
    std::vector<int> sides;

    constructed() {
      truth.z             = 90.;
      truth.direction     = +1;
      truth.par[kf::X]    = 237.;
      truth.par[kf::Y]    = -153.;
      truth.par[kf::TX]   = 0.12;
      truth.par[kf::TY]   = -0.21;
      truth.par[kf::QOP]  = -1. / 800.;
      truth.par[kf::T]    = 1234.5;
      double const stereo = 5. * M_PI / 180.;
      double const angles[3]{0., -stereo, stereo};
      for (int st = 0; st < 3; ++st) {
        for (int v = 0; v < 3; ++v) {
          double const z = 35. * st + 10. * v;
          auto const p   = kfs.propagate_in_field(truth, z, kf::s_seed_time_hypothesis);
          BOOST_TEST_REQUIRE(p.has_value());
          // Alternate sides: the offset along n changes sign from one wire to the next
          double const off = (wires.size() % 2 ? -1. : 1.) * s_offset;
          wires.push_back(make_wire(angles[v], p->out.par[kf::X], p->out.par[kf::Y], off, z));
          double d, L;
          kf::detail::wire_distance(p->out.par, wires.back(), d, L);
          int const side = d >= 0. ? +1 : -1;
          sides.push_back(side);
          tdc.push_back(kf::wire_time(p->out, wires.back(), side, s_cal).value);
        }
      }
    }

    /// The hits of the TDC t in a store, hit i on wire i
    sand::tracker::tracker_hits store(const std::vector<double>& t) const { return store(t, t); }

    /// The hits of a store with the TDC `recorded`, and the crossing times of the TDC t (a hit refuses a time interval
    /// that is not finite, not a TDC)
    sand::tracker::tracker_hits store(const std::vector<double>& t, const std::vector<double>& recorded) const {
      sand::tracker::tracker_hits hits;
      for (std::size_t i = 0; i < wires.size(); ++i) {
        auto const& w = wires[i];
        sand::channel_id ch;
        ch.raw = i;
        sand::pos_3d const head(w.head()[0], w.head()[1], w.head()[2]);
        sand::dir_3d const along(w.tail()[0] - w.head()[0], w.tail()[1] - w.head()[1], w.tail()[2] - w.head()[2]);
        double const radius = 10.;
        hits.push_back(sand::tracker::hit(i, ch, head + 0.5 * along, along / w.length(),
                                          kf::crossing_time(t[i], radius, w.length(), s_cal), radius, recorded[i]));
      }
      return hits;
    }

    /// The seed of the true state on the hits of a store
    sand::tracker::seed seed(const sand::tracker::tracker_hits& hits) const {
      sand::tracker::seed s;
      kf::set_seed_state(s, truth);
      for (std::size_t i = 0; i < hits.size(); ++i) {
        s.hits.push_back(hits.key(i));
      }
      return s;
    }

    /// The wire of a hit: the wire of its channel
    kf::wire_lookup lookup() const {
      return [this](const sand::tracker::hit& h) { return wires.at(h.channel().raw); };
    }
  };

} // namespace

BOOST_AUTO_TEST_CASE(exact_tdc_give_zero_chi2) {
  constructed c;
  // Both sides are present among the wires
  BOOST_TEST(std::count(c.sides.begin(), c.sides.end(), +1) > 0);
  BOOST_TEST(std::count(c.sides.begin(), c.sides.end(), -1) > 0);
  auto const hits = c.store(c.tdc);
  auto const s    = c.seed(hits);
  auto const q    = kf::seed_quality(s, hits, c.lookup(), c.kfs);
  BOOST_TEST(q.chi2 == 0.);
  BOOST_TEST(q.ndf == 3);
}

BOOST_AUTO_TEST_CASE(known_shifts_give_their_chi2) {
  constructed c;
  double const sigma = s_cal.time_resolution;
  // One TDC late by one sigma: chi2 = 1
  {
    auto t = c.tdc;
    t[4] += sigma;
    auto const hits = c.store(t);
    auto const q    = kf::seed_quality(c.seed(hits), hits, c.lookup(), c.kfs);
    BOOST_TEST(std::abs(q.chi2 - 1.) < 1e-9, "chi2 " << q.chi2);
    BOOST_TEST(q.ndf == 3);
  }
  // Two TDC, -2 sigma and +3 sigma, of wires on opposite sides: chi2 = 4 + 9 = 13
  {
    auto t = c.tdc;
    t[0] -= 2. * sigma;
    t[7] += 3. * sigma;
    BOOST_TEST(c.sides[0] != c.sides[7]);
    auto const hits = c.store(t);
    auto const q    = kf::seed_quality(c.seed(hits), hits, c.lookup(), c.kfs);
    BOOST_TEST(std::abs(q.chi2 - 13.) < 1e-9, "chi2 " << q.chi2);
  }
  // A shift of the drift distance by 1 mm: (1 mm / v_d / sigma)^2
  {
    auto t = c.tdc;
    t[2] += 1. / s_cal.drift_velocity;
    auto const hits    = c.store(t);
    auto const q       = kf::seed_quality(c.seed(hits), hits, c.lookup(), c.kfs);
    double const shift = 1. / s_cal.drift_velocity / sigma;
    BOOST_TEST(std::abs(q.chi2 - shift * shift) < 1e-9, "chi2 " << q.chi2);
  }
  // The time of the seed late by one sigma: every residual is -sigma, chi2 = 9
  {
    auto const hits = c.store(c.tdc);
    auto s          = c.seed(hits);
    s.state[sand::tracker::track::T] += sigma;
    auto const q = kf::seed_quality(s, hits, c.lookup(), c.kfs);
    BOOST_TEST(std::abs(q.chi2 - 9.) < 1e-9, "chi2 " << q.chi2);
  }
}

BOOST_AUTO_TEST_CASE(the_distance_is_unsigned) {
  // The TDC from the unsigned drift distance, written out: t + L / v_w + |d| / v_d + t0_offset, with no side. For the
  // wires of the track and for the same wires moved to the other side of it, at the same distance, seed_quality()
  // gives chi2 0 up to the rounding of the two orders of operations (below 1e-12 ns at 1000 ns: chi2 < 1e-9).
  for (double sign : {+1., -1.}) {
    constructed c;
    double const stereo = 5. * M_PI / 180.;
    double const angles[3]{0., -stereo, stereo};
    std::vector<double> t;
    int plus = 0, minus = 0;
    for (std::size_t i = 0; i < c.wires.size(); ++i) {
      double const z = c.wires[i].z();
      auto const p   = c.kfs.propagate_in_field(c.truth, z, kf::s_seed_time_hypothesis);
      BOOST_TEST_REQUIRE(p.has_value());
      double const off = sign * (i % 2 ? -1. : 1.) * s_offset;
      c.wires[i]       = make_wire(angles[i % 3], p->out.par[kf::X], p->out.par[kf::Y], off, z);
      double d, L;
      kf::detail::wire_distance(p->out.par, c.wires[i], d, L);
      (d >= 0. ? plus : minus)++;
      t.push_back(p->out.par[kf::T] + L / s_cal.wire_velocity + std::abs(d) / s_cal.drift_velocity + s_cal.t0_offset);
    }
    BOOST_TEST(plus > 0);
    BOOST_TEST(minus > 0);
    auto const hits = c.store(t);
    auto const q    = kf::seed_quality(c.seed(hits), hits, c.lookup(), c.kfs);
    BOOST_TEST(q.chi2 < 1e-9, "sign " << sign << ": chi2 " << q.chi2);
    BOOST_TEST(q.ndf == 3);
  }
}

BOOST_AUTO_TEST_CASE(seed_state_conversions) {
  using tt = sand::tracker::track;
  kf::state st;
  st.z         = 123.25;
  st.direction = -1;
  for (unsigned a = 0; a < kf::s_dim; ++a) {
    st.par[a] = 0.5 + a;
    for (unsigned b = 0; b <= a; ++b) {
      st.cov(a, b) = (a == b ? 10. : 0.1) * (1 + a + 10 * b);
    }
  }
  sand::tracker::seed s;
  kf::set_seed_state(s, st);
  BOOST_TEST(s.z == st.z);
  BOOST_TEST(s.z_direction == -1);
  // The named indices of the stored state
  BOOST_TEST(s.state[tt::X] == st.par[kf::X]);
  BOOST_TEST(s.state[tt::Y] == st.par[kf::Y]);
  BOOST_TEST(s.state[tt::TX] == st.par[kf::TX]);
  BOOST_TEST(s.state[tt::TY] == st.par[kf::TY]);
  BOOST_TEST(s.state[tt::QOP] == st.par[kf::QOP]);
  BOOST_TEST(s.state[tt::T] == st.par[kf::T]);
  BOOST_TEST(s.cov(tt::QOP, tt::T) == st.cov(kf::QOP, kf::T));
  BOOST_TEST(s.cov(tt::X, tt::TY) == st.cov(kf::TY, kf::X));
  auto const back = kf::to_kalman_state(s);
  BOOST_TEST(back.z == st.z);
  BOOST_TEST(back.direction == st.direction);
  for (unsigned a = 0; a < kf::s_dim; ++a) {
    BOOST_TEST(back.par[a] == st.par[a]);
    for (unsigned b = 0; b < kf::s_dim; ++b) {
      BOOST_TEST(back.cov(a, b) == st.cov(a, b));
    }
  }
  st.direction = 0;
  BOOST_CHECK_THROW(kf::set_seed_state(s, st), std::invalid_argument);
  s.z_direction = 2;
  BOOST_CHECK_THROW(kf::to_kalman_state(s), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(errors) {
  constructed c;
  auto const hits  = c.store(c.tdc);
  auto const good  = c.seed(hits);
  auto const check = [&](const sand::tracker::seed& s) { return kf::seed_quality(s, hits, c.lookup(), c.kfs); };
  // Six hits: ndf would be 0
  {
    auto s = good;
    s.hits.pop_back();
    s.hits.pop_back();
    s.hits.pop_back();
    BOOST_TEST(s.hits.size() == 6u);
    BOOST_CHECK_THROW(check(s), std::invalid_argument);
    s.hits.clear();
    BOOST_CHECK_THROW(check(s), std::invalid_argument);
  }
  // Seven hits: ndf 1, the least
  {
    auto s = good;
    s.hits.pop_back();
    s.hits.pop_back();
    BOOST_TEST(check(s).ndf == 1);
  }
  // A key outside the store
  {
    auto s      = good;
    auto larger = c.store(c.tdc); // keys are made by a store: one more hit gives the key hits.size()
    larger.push_back(sand::tracker::hit(larger[0]));
    s.hits.push_back(larger.key(hits.size()));
    BOOST_CHECK_THROW(check(s), std::out_of_range);
  }
  // A hit twice
  {
    auto s = good;
    s.hits.push_back(s.hits.front());
    BOOST_CHECK_THROW(check(s), std::invalid_argument);
  }
  // A state that is not finite, a bad direction
  {
    auto s                             = good;
    s.state[sand::tracker::track::QOP] = std::numeric_limits<double>::quiet_NaN();
    BOOST_CHECK_THROW(check(s), std::invalid_argument);
    s   = good;
    s.z = std::numeric_limits<double>::infinity();
    BOOST_CHECK_THROW(check(s), std::invalid_argument);
    s             = good;
    s.z_direction = 0;
    BOOST_CHECK_THROW(check(s), std::invalid_argument);
  }
  // An unbound session
  {
    kf::session unbound;
    BOOST_CHECK_THROW(kf::seed_quality(good, hits, c.lookup(), unbound), std::logic_error);
  }
}

BOOST_AUTO_TEST_CASE(failures_of_the_data_are_a_status) {
  constructed c;
  auto const hits  = c.store(c.tdc);
  auto const good  = c.seed(hits);
  auto const check = [&](const sand::tracker::seed& s) { return kf::seed_quality(s, hits, c.lookup(), c.kfs); };
  auto const ok    = check(good);
  BOOST_TEST(ok.ok());
  BOOST_TEST((ok.status == kf::seed_quality_status::ok));
  BOOST_TEST(ok.reason.empty());
  // A state too steep for the propagator: a slope above its max_slope
  {
    auto s                            = good;
    s.state[sand::tracker::track::TX] = 2. * s_prop.max_slope;
    kf::seed_quality_result q;
    BOOST_CHECK_NO_THROW(q = check(s));
    BOOST_TEST(!q.ok());
    BOOST_TEST((q.status == kf::seed_quality_status::propagation_failed));
    BOOST_TEST(!q.reason.empty());
    BOOST_TEST(std::isnan(q.chi2));
    BOOST_TEST(q.ndf == 0);
  }
  // A momentum of 1 MeV: in 0.6 T the radius of curvature is about 6 mm, and the track turns back before the planes
  // of the wires, 35 to 90 mm upstream of the seed
  {
    auto s                             = good;
    s.state[sand::tracker::track::QOP] = -1.;
    kf::seed_quality_result q;
    BOOST_CHECK_NO_THROW(q = check(s));
    BOOST_TEST((q.status == kf::seed_quality_status::propagation_failed));
    BOOST_TEST(std::isnan(q.chi2));
  }
  // A TDC that is not finite: the residual of its hit is not finite
  {
    auto recorded  = c.tdc;
    recorded[4]    = std::numeric_limits<double>::quiet_NaN();
    auto const bad = c.store(c.tdc, recorded);
    kf::seed_quality_result q;
    BOOST_CHECK_NO_THROW(q = kf::seed_quality(c.seed(bad), bad, c.lookup(), c.kfs));
    BOOST_TEST((q.status == kf::seed_quality_status::residual_not_finite));
    BOOST_TEST(q.reason.find("hit 4") != std::string::npos);
    BOOST_TEST(std::isnan(q.chi2));
    BOOST_TEST(q.ndf == 0);
  }
}

FIX_TEST_EXIT
