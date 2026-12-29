#define BOOST_TEST_MODULE seed_quality
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

// The sandreco data headers first: common/version.h must precede the ufw headers
#include <tracker/wire_hit.h>
#include <tracker/seed.h>
#include <tracker/track.h>

#include "kalman/kalman_test_helpers.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>
#include <magnetic_field/uniform_field.hpp>
#include <seeding/seed_fit_interface.hpp>
#include <tracker_calibration/tracker_calibration.hpp>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// sand::tracker::seeding::seed_quality() alone, on a constructed track: nine wires, three stations of three views (0,
// -5, +5 degrees) in a uniform field of 0.6 T along x, with the TDC of the measurement model of the DAF.
// - Exact TDC give chi2 = 0 and ndf = 9 - 6 = 3. The TDC are computed with the operations seed_quality() repeats
//   (the same propagation and expected_tdc()), so chi2 is 0 exactly.
// - A TDC moved by k sigma adds k^2 to the chi2. The residual is (TDC + k sigma) - prediction, rounded once: at TDC of
//   about 1000 ns the error of k sigma is below 1e-12 ns, so the chi2 matches k^2 within 1e-9.
// - The distance is unsigned: TDC written out from |d| (no side) fit with chi2 0 up to rounding, for the wires of the
//   track and for the same wires on the other side of it.
// - The conversions of the seed state: to_kalman_state() and set_seed_state() map the six parameters and the
//   covariance through the same table, both ways, bit for bit.
// - The errors of the call throw: fewer than 7 hits, hits that are not one per key of the seed in its order, a hit
//   twice, a state that is not finite, a bad direction.
// - The failures that depend on the data are returned with a reason, and do not throw: a propagation that
//   fails (a state too steep for the propagator; a momentum so low that the track curls before the planes of the
//   wires) and a residual that is not finite (a TDC that is not finite).
// - The overload with the geometry, on the drift geometry of the sandreco test data: the result of the other overload
//   on the hits built with make_located_hit(), bit for bit; a key outside the store and a channel of no wire throw.

namespace kf = sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
namespace sd = sand::tracker::seeding;

namespace {

  const sand::tracker::wire_calibration s_cal{0.05, 200., 3.5, 12.};
  constexpr double s_max_step = 50.;   // mm, largest Runge-Kutta step
  constexpr double s_half_len = 1600.; // mm, half length of the wires
  constexpr double s_offset   = 4.;    // mm, distance of the wires from the track, within the 10 mm of a cell

  /// A wire of view angle alpha in the plane z through the point (x, y) moved by offset along n = (-sin a, cos a)
  const kf::test::wire& make_wire(double alpha, double x, double y, double offset, double z) {
    double const ux = std::cos(alpha), uy = std::sin(alpha);
    double const x0 = x - uy * offset, y0 = y + ux * offset;
    return kf::test::wire_between({x0 - s_half_len * ux, y0 - s_half_len * uy, z},
                                  {x0 + s_half_len * ux, y0 + s_half_len * uy, z});
  }

  /// A seed on the last wire plane, its nine wires and their hits in a store; the channel of hit i is i
  struct constructed {
    sand::uniform_field field{sand::dir_3d(0.6, 0., 0.)};
    state truth;
    std::vector<const kf::test::wire*> wires;
    std::vector<double> tdc;
    std::vector<int> sides;

    constructed() {
      truth.z             = 90.;
      truth.motion          = z_direction::downstream;
      truth.par[state::X]   = 237.;
      truth.par[state::Y]   = -153.;
      truth.par[state::TX]  = 0.12;
      truth.par[state::TY]  = -0.21;
      truth.par[state::QOP] = -1. / 800.;
      truth.par[state::T]   = 1234.5;
      double const stereo = 5. * M_PI / 180.;
      double const angles[3]{0., -stereo, stereo};
      for (int st = 0; st < 3; ++st) {
        for (int v = 0; v < 3; ++v) {
          double const z = 35. * st + 10. * v;
          auto const p = kf::propagate_to_plane_without_material(truth, z, sd::s_seed_time_particle, field, s_max_step);
          BOOST_TEST_REQUIRE(p.has_value());
          // Alternate sides: the offset along n changes sign from one wire to the next
          double const off = (wires.size() % 2 ? -1. : 1.) * s_offset;
          wires.push_back(&make_wire(angles[v], p->state.par[state::X], p->state.par[state::Y], off, z));
          double d, L;
          kf::detail::wire_distance(p->state.par, *wires.back(), d, L);
          int const side = d >= 0. ? +1 : -1;
          sides.push_back(side);
          tdc.push_back(kf::expected_tdc(p->state, *wires.back(), side, s_cal).value);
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
        auto const& w = *wires[i];
        sand::channel_id ch;
        ch.raw = i;
        double const radius = 10.;
        hits.push_back(sand::tracker::wire_hit(i, ch, recorded[i],
                                               sand::test::crossing_interval(t[i], radius, w.length(), s_cal)));
      }
      return hits;
    }

    /// The seed of the true state on the hits of a store
    sand::tracker::seed seed(const sand::tracker::tracker_hits& hits) const {
      sand::tracker::seed s;
      sd::set_seed_state(s, truth);
      for (std::size_t i = 0; i < hits.size(); ++i) {
        s.hits.push_back(hits.key(i));
      }
      return s;
    }

    /// The hits of the keys of a seed with their wires, in the order of the keys: hit i is on wire i (its channel)
    std::vector<kf::located_hit> located(const sand::tracker::tracker_hits& hits, const sand::tracker::seed& s) const {
      std::vector<kf::located_hit> out;
      for (auto const& k : s.hits) {
        auto const& h = hits[k.get()];
        out.push_back({k.get(), wires.at(h.channel().raw), s_cal, h.tdc(), h.crossing_interval(), {}});
      }
      return out;
    }

    sd::seed_quality_result quality(const sand::tracker::seed& s, const std::vector<kf::located_hit>& hits) const {
      return sd::seed_quality(s, hits, field, s_max_step);
    }
  };

  /// The sandreco test data: the geometry, sand::geoinfo and the calibration only (tracker_test_context.hpp)
  ufw::context& context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      std::string const data_dir = SAND_IMAGE_DATA_DIR;
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager",
             {{"geometry", data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root"}}},
            {"sand::geoinfo", sand::test::tracker_geoinfo_config()},
            {"sand::tracker::tracker_calibration", sand::test::tracker_calibration_config()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

} // namespace

BOOST_AUTO_TEST_CASE(exact_tdc_give_zero_chi2) {
  constructed c;
  // Both sides are present among the wires
  BOOST_TEST(std::count(c.sides.begin(), c.sides.end(), +1) > 0);
  BOOST_TEST(std::count(c.sides.begin(), c.sides.end(), -1) > 0);
  auto const hits = c.store(c.tdc);
  auto const s    = c.seed(hits);
  auto const q    = c.quality(s, c.located(hits, s));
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
    auto const q    = c.quality(c.seed(hits), c.located(hits, c.seed(hits)));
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
    auto const q    = c.quality(c.seed(hits), c.located(hits, c.seed(hits)));
    BOOST_TEST(std::abs(q.chi2 - 13.) < 1e-9, "chi2 " << q.chi2);
  }
  // A shift of the drift distance by 1 mm: (1 mm / v_d / sigma)^2
  {
    auto t = c.tdc;
    t[2] += (1. / s_cal.drift_velocity);
    auto const hits    = c.store(t);
    auto const q       = c.quality(c.seed(hits), c.located(hits, c.seed(hits)));
    double const shift = (1. / s_cal.drift_velocity) / sigma;
    BOOST_TEST(std::abs(q.chi2 - shift * shift) < 1e-9, "chi2 " << q.chi2);
  }
  // The time of the seed late by one sigma: every residual is -sigma, chi2 = 9
  {
    auto const hits = c.store(c.tdc);
    auto s          = c.seed(hits);
    s.state[sand::tracker::track::T] += sigma;
    auto const q = c.quality(s, c.located(hits, s));
    BOOST_TEST(std::abs(q.chi2 - 9.) < 1e-9, "chi2 " << q.chi2);
  }
}

BOOST_AUTO_TEST_CASE(the_distance_is_unsigned) {
  // The TDC from the unsigned drift distance, written out: t + L / v_w + |d| / v_d + t0, with no side. For the
  // wires of the track and for the same wires moved to the other side of it, at the same distance, seed_quality()
  // gives chi2 0 up to the rounding of the two orders of operations (below 1e-12 ns at 1000 ns: chi2 < 1e-9).
  for (double sign : {+1., -1.}) {
    constructed c;
    double const stereo = 5. * M_PI / 180.;
    double const angles[3]{0., -stereo, stereo};
    std::vector<double> t;
    int plus = 0, minus = 0;
    for (std::size_t i = 0; i < c.wires.size(); ++i) {
      double const z = c.wires[i]->z();
      auto const p = kf::propagate_to_plane_without_material(c.truth, z, sd::s_seed_time_particle, c.field, s_max_step);
      BOOST_TEST_REQUIRE(p.has_value());
      double const off = sign * (i % 2 ? -1. : 1.) * s_offset;
      c.wires[i]       = &make_wire(angles[i % 3], p->state.par[state::X], p->state.par[state::Y], off, z);
      double d, L;
      kf::detail::wire_distance(p->state.par, *c.wires[i], d, L);
      (d >= 0. ? plus : minus)++;
      t.push_back(p->state.par[state::T] + L / s_cal.wire_velocity + (std::abs(d) / s_cal.drift_velocity) + s_cal.t0);
    }
    BOOST_TEST(plus > 0);
    BOOST_TEST(minus > 0);
    auto const hits = c.store(t);
    auto const q    = c.quality(c.seed(hits), c.located(hits, c.seed(hits)));
    BOOST_TEST(q.chi2 < 1e-9, "sign " << sign << ": chi2 " << q.chi2);
    BOOST_TEST(q.ndf == 3);
  }
}

BOOST_AUTO_TEST_CASE(seed_state_conversions) {
  using tt = sand::tracker::track;
  state st;
  st.z         = 123.25;
  st.motion    = z_direction::upstream;
  for (unsigned a = 0; a < state::s_dim; ++a) {
    st.par[a] = 0.5 + a;
    for (unsigned b = 0; b <= a; ++b) {
      st.cov(a, b) = (a == b ? 10. : 0.1) * (1 + a + 10 * b);
    }
  }
  sand::tracker::seed s;
  sd::set_seed_state(s, st);
  BOOST_TEST(s.z == st.z);
  BOOST_TEST(s.z_direction == -1);
  // The named indices of the stored state
  BOOST_TEST(s.state[tt::X] == st.par[state::X]);
  BOOST_TEST(s.state[tt::Y] == st.par[state::Y]);
  BOOST_TEST(s.state[tt::TX] == st.par[state::TX]);
  BOOST_TEST(s.state[tt::TY] == st.par[state::TY]);
  BOOST_TEST(s.state[tt::QOP] == st.par[state::QOP]);
  BOOST_TEST(s.state[tt::T] == st.par[state::T]);
  BOOST_TEST(s.cov(tt::QOP, tt::T) == st.cov(state::QOP, state::T));
  BOOST_TEST(s.cov(tt::X, tt::TY) == st.cov(state::TY, state::X));
  auto const back = sd::to_kalman_state(s);
  BOOST_TEST(back.z == st.z);
  BOOST_TEST((back.motion == st.motion));
  for (unsigned a = 0; a < state::s_dim; ++a) {
    BOOST_TEST(back.par[a] == st.par[a]);
    for (unsigned b = 0; b < state::s_dim; ++b) {
      BOOST_TEST(back.cov(a, b) == st.cov(a, b));
    }
  }
  s.z_direction = 2;
  BOOST_CHECK_THROW(sd::to_kalman_state(s), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(errors) {
  constructed c;
  auto const hits  = c.store(c.tdc);
  auto const good  = c.seed(hits);
  auto const check = [&](const sand::tracker::seed& s) { return c.quality(s, c.located(hits, s)); };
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
  // Hits that are not one per key of the seed, in its order: one missing, one more, two swapped, one of another key
  {
    auto const given = c.located(hits, good);
    auto fewer       = given;
    fewer.pop_back();
    BOOST_CHECK_THROW(c.quality(good, fewer), std::invalid_argument);
    auto more = given;
    more.push_back(given.front());
    BOOST_CHECK_THROW(c.quality(good, more), std::invalid_argument);
    auto swapped = given;
    std::swap(swapped[0], swapped[1]);
    BOOST_CHECK_THROW(c.quality(good, swapped), std::invalid_argument);
    auto other   = given;
    other[3].hit = 8;
    BOOST_CHECK_THROW(c.quality(good, other), std::invalid_argument);
    BOOST_CHECK_NO_THROW(c.quality(good, given));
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
}

BOOST_AUTO_TEST_CASE(failures_of_the_data_are_a_status) {
  constructed c;
  auto const hits  = c.store(c.tdc);
  auto const good  = c.seed(hits);
  auto const check = [&](const sand::tracker::seed& s) { return c.quality(s, c.located(hits, s)); };
  auto const ok    = check(good);
  BOOST_TEST(ok.ok());
  BOOST_TEST(ok.reason.empty());
  // A state too steep for the propagator: a slope above its limit
  {
    auto s                            = good;
    s.state[sand::tracker::track::TX] = 2. * kf::s_max_slope;
    sd::seed_quality_result q;
    BOOST_CHECK_NO_THROW(q = check(s));
    BOOST_TEST(!q.ok());
    BOOST_TEST(q.reason.find("the propagation of the seed") != std::string::npos);
    BOOST_TEST(std::isnan(q.chi2));
    BOOST_TEST(q.ndf == 0);
  }
  // A momentum of 1 MeV: in 0.6 T the radius of curvature is about 6 mm, and the track turns back before the planes
  // of the wires, 35 to 90 mm upstream of the seed
  {
    auto s                             = good;
    s.state[sand::tracker::track::QOP] = -1.;
    sd::seed_quality_result q;
    BOOST_CHECK_NO_THROW(q = check(s));
    BOOST_TEST(!q.ok());
    BOOST_TEST(q.reason.find("the propagation of the seed") != std::string::npos);
    BOOST_TEST(std::isnan(q.chi2));
  }
  // A TDC that is not finite: the residual of its hit is not finite
  {
    auto recorded  = c.tdc;
    recorded[4]    = std::numeric_limits<double>::quiet_NaN();
    auto const bad = c.store(c.tdc, recorded);
    sd::seed_quality_result q;
    BOOST_CHECK_NO_THROW(q = c.quality(c.seed(bad), c.located(bad, c.seed(bad))));
    BOOST_TEST(!q.ok());
    BOOST_TEST(q.reason.find("the residual of hit 4 is not finite") != std::string::npos);
    BOOST_TEST(std::isnan(q.chi2));
    BOOST_TEST(q.ndf == 0);
  }
}

BOOST_AUTO_TEST_CASE(overload_with_the_geometry) {
  constructed c;
  auto const& t           = context().instance<sand::geoinfo>().tracker();
  auto const& calibration = context().instance<sand::tracker::tracker_calibration>();
  // Hits on the first and last wire of the first four stations along z, with TDC that only need to be told apart;
  // with no_wire the first hit has a channel that is not a wire of the geometry, with extra one more hit at the end
  auto const store = [&](bool no_wire, bool extra) {
    sand::tracker::tracker_hits hits;
    for (std::size_t k = 0; k != 4; ++k) {
      auto const& st = *t.get_station_by_z_order(k);
      for (auto const* w : {st.wires.front().get(), st.wires.back().get()}) {
        double const tdc    = 100. + static_cast<double>(hits.size());
        sand::channel_id ch = w->daq_channel;
        if (no_wire && hits.size() == 0) {
          ch.link    = 255;
          ch.channel = 0xffffff;
        }
        hits.push_back(
            sand::tracker::wire_hit(hits.size(), ch, tdc, sand::reco::timerange(tdc - 10., tdc - 20., tdc - 5.)));
      }
    }
    if (extra) {
      hits.push_back(sand::tracker::wire_hit(hits[0]));
    }
    return hits;
  };
  auto const hits = store(false, false);
  // A straight state upstream of the first station, the keys in the order of the store
  state st;
  st.z            = t.get_station_by_z_order(0)->wires.front()->head.z() - 10.;
  st.motion          = z_direction::downstream;
  st.par[state::QOP] = 1. / 1000.;
  sand::tracker::seed s;
  sd::set_seed_state(s, st);
  std::vector<kf::located_hit> located;
  for (std::size_t i = 0; i < hits.size(); ++i) {
    s.hits.push_back(hits.key(i));
    located.push_back(kf::make_located_hit(hits.key(i), hits, t, calibration));
  }
  auto const from_geometry = sd::seed_quality(s, hits, t, calibration, c.field, s_max_step);
  auto const from_located  = c.quality(s, located);
  BOOST_TEST(from_geometry.ok());
  BOOST_TEST(from_geometry.reason == from_located.reason);
  BOOST_TEST(from_geometry.chi2 == from_located.chi2);
  BOOST_TEST(from_geometry.ndf == from_located.ndf);
  BOOST_TEST(from_geometry.ndf == 2);
  // A key outside the store: keys are made by a store, one more hit gives the key hits.size()
  {
    auto const larger = store(false, true);
    auto outside      = s;
    outside.hits.push_back(larger.key(hits.size()));
    BOOST_CHECK_THROW(sd::seed_quality(outside, hits, t, calibration, c.field, s_max_step), std::out_of_range);
  }
  // A hit whose channel is not a wire of the geometry
  BOOST_CHECK_THROW(sd::seed_quality(s, store(true, false), t, calibration, c.field, s_max_step), ufw::exception);
}

FIX_TEST_EXIT
