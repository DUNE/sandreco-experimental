#define BOOST_TEST_MODULE tracker_finding
#include <boost/test/included/unit_test.hpp>

#include <finding/finding.hpp>
#include <finding/road_daf.hpp>
#include <test_helpers.hpp>

#include "kalman/kalman_test_helpers.hpp"

#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <seeding/seed_fit_interface.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <vector>

// The track finding library on constructed wires and planes (finding.hpp, road_daf.hpp), without the module: the checks
// of the settings, the distance and time gates just inside and just outside, the stop conditions of the road, the order
// of the seeds, the bookkeeping of the used hits, the acceptance, and the iteration on a hand-made case of two tracks,
// the second of which has a seed only once the first has taken its hits.

namespace kf = sand::tracker::kalman;
namespace fd = sand::tracker::finding;

namespace {

  constexpr double s_pitch     = 20.;                             // wire pitch [mm]
  constexpr double s_radius    = 10.;                             // maximum drift radius [mm]
  constexpr double s_length    = 4000.;                           // wire length [mm]
  constexpr double s_station   = 35.;                             // distance of the stations [mm]
  constexpr double s_view_step = 10.;                             // distance of the views of a station [mm]
  constexpr double s_angles[3] = {0., -0.087266463, 0.087266463}; // wire angles of the three views [rad]
  const kf::reco_calibration s_cal{{0.05}, 200., 3.5, 0.};
  const kf::propagator_config s_prop{50., 1000.};
  constexpr kf::particle_hypothesis s_pion{139.57039, 1.}; // PDG mass [MeV]

  /// Key of the hit at position i of a store of 1000 hits: seeds hold keys, which only a store can make (the finder
  /// uses only their positions)
  sand::tracker::tracker_hits_index key(std::size_t i) {
    static sand::tracker::tracker_hits const store = [] {
      sand::tracker::tracker_hits s;
      s.resize(1000);
      return s;
    }();
    return store.key(i);
  }

  /// The road settings of the tests: 3 sigma, 10 ns, 2 missing stations, one pass, first road not limited
  fd::road_config road_settings(int passes = 1, int missing = 2, int first_stations = 0) {
    return {3., 10., missing, passes, first_stations};
  }

  /**
   * The wire planes of a constructed tracker: planes of sand::geoinfo built by hand (z, station; no wires), and the list
   * of them that a road takes (fd::plane_list). Not copyable: the list points into the planes, which a move keeps.
   */
  struct plane_set {
    std::vector<sand::geoinfo::tracker_info::plane> planes; ///< The planes, by z
    fd::plane_list list;                                    ///< Pointers to planes, in the same order

    plane_set()                 = default;
    plane_set(const plane_set&) = delete;
    plane_set(plane_set&&)      = default;

    const sand::geoinfo::tracker_info::plane& operator[] (std::size_t k) const { return planes[k]; }
    const sand::geoinfo::tracker_info::plane& back() const { return planes.back(); }
    std::size_t size() const { return planes.size(); }
    operator const fd::plane_list&() const { return list; }
  };

  /// The planes of n stations of three views
  plane_set make_planes(std::size_t stations) {
    plane_set out;
    for (std::size_t st = 0; st < stations; ++st) {
      for (std::size_t v = 0; v < 3; ++v) {
        out.planes.push_back(
            {s_station * static_cast<double>(st) + s_view_step * static_cast<double>(v), {}, st, out.planes.size()});
      }
    }
    for (auto const& p : out.planes) {
      out.list.push_back(&p);
    }
    return out;
  }

  /// The wire of a view with coordinate c across it (n . P, n = (-u_y, u_x)) at z
  kf::wire_geometry make_wire(double alpha, double c, double z) {
    double const ux = std::cos(alpha), uy = std::sin(alpha);
    double const nx = -uy, ny = ux;
    return kf::wire_geometry({c * nx - 0.5 * s_length * ux, c * ny - 0.5 * s_length * uy, z},
                             {c * nx + 0.5 * s_length * ux, c * ny + 0.5 * s_length * uy, z});
  }

  /// A hit of the window from its wire and TDC, with the crossing-time interval of sand::tracker::wire_hit, on a wire of no
  /// geometry: the planes of make_planes(), three views per station, plane is the position of its plane along z
  kf::located_hit make_hit(std::size_t store, const kf::wire_geometry& w, double tdc, std::size_t plane,
                           std::size_t wire_id) {
    double const earliest = tdc - (s_cal.drift.time(s_radius) + w.length() / s_cal.wire_velocity + s_cal.t0_offset);
    return {store,
            w,
            nullptr,
            s_radius,
            tdc,
            earliest,
            tdc - s_cal.t0_offset,
            {plane / 3, plane % 3, plane % 3, plane, wire_id}};
  }

  /**
   * The hits of a particle from a true state: on each plane where the propagation (pion, field only) works, the wire of
   * the view nearest to the track, with the TDC of the measurement model, exact or, with smear, moved by the fixed
   * offsets s_offsets in turn (a fraction of the time resolution, so that every hit has a large weight and the fit a
   * chi2 above 0, deterministically). Planes whose station is in skip have no hit. Store positions from first_store.
   */
  std::vector<kf::located_hit> particle_hits(const kf::state& truth, const plane_set& planes, sand::field_probe& probe,
                                             std::size_t first_store, bool smear,
                                             const std::set<std::size_t>& skip = {}) {
    constexpr double s_offsets[4] = {1., -1., 0.5, -0.5}; // [ns], below 1/3 of the 3.5 ns resolution
    std::vector<kf::located_hit> out;
    for (std::size_t p = 0; p < planes.size(); ++p) {
      if (skip.count(planes[p].station_index) != 0) {
        continue;
      }
      auto const at = kf::propagate(truth, planes[p].z, s_pion, probe, s_prop);
      if (!at) {
        continue;
      }
      auto const& s             = at->out;
      double const a            = s_angles[p % 3];
      double const c            = -std::sin(a) * s.par[kf::X] + std::cos(a) * s.par[kf::Y];
      double const cw           = s_pitch * std::round(c / s_pitch);
      auto const w              = make_wire(a, cw, planes[p].z);
      auto const plus           = kf::wire_time(s, w, +1, s_cal);
      auto const minus          = kf::wire_time(s, w, -1, s_cal);
      double const tdc          = std::max(plus.value, minus.value) + (smear ? s_offsets[out.size() % 4] : 0.);
      std::size_t const wire_id = p * 1000 + static_cast<std::size_t>(std::lround(cw / s_pitch) + 500);
      out.push_back(make_hit(first_store + out.size(), w, tdc, p, wire_id));
    }
    return out;
  }

  /// A true state on the plane z: position, slopes, q/p [1/MeV], time
  kf::state true_state(double z, double x, double y, double tx, double ty, double qop, double t) {
    kf::state s;
    s.z            = z;
    s.direction    = +1;
    s.par[kf::X]   = x;
    s.par[kf::Y]   = y;
    s.par[kf::TX]  = tx;
    s.par[kf::TY]  = ty;
    s.par[kf::QOP] = qop;
    s.par[kf::T]   = t;
    return s;
  }

  /**
   * A seed from a true state (moved to the plane z), with a diagonal covariance and the given hits. q/p is the true
   * one times qop_scale, with the standard deviation qop_sigma times the true |q/p| (by default a good seed: exact,
   * known to 10%).
   */
  sand::tracker::seed make_seed(const kf::state& truth, double z, sand::field_probe& probe,
                                const std::vector<kf::located_hit>& hits, double qop_scale = 1.,
                                double qop_sigma = 0.1) {
    auto const at = kf::propagate(truth, z, s_pion, probe, s_prop);
    BOOST_TEST_REQUIRE(at.has_value());
    kf::state st                  = at->out;
    double const true_qop         = st.par[kf::QOP];
    st.par[kf::QOP]               = qop_scale * true_qop;
    double const sigma[kf::s_dim] = {1., 1., 0.01, 0.01, qop_sigma * std::abs(true_qop), 2.};
    st.cov                        = kf::sym_matrix_t{};
    for (unsigned k = 0; k < kf::s_dim; ++k) {
      st.cov(k, k) = sigma[k] * sigma[k];
    }
    sand::tracker::seed sd;
    sand::tracker::seeding::set_seed_state(sd, st);
    for (auto const& h : hits) {
      sd.hits.push_back(key(h.hit));
    }
    sd.chi2 = 1.;
    sd.ndf  = static_cast<int>(hits.size()) - 6;
    return sd;
  }

  fd::window_hits make_window(const std::vector<std::vector<kf::located_hit>>& groups) {
    fd::window_hits w;
    for (auto const& g : groups) {
      for (auto const& h : g) {
        w.add(h);
      }
    }
    return w;
  }

  /// Number of sites of a road in a z range [z0, z1]
  std::size_t sites_between(const fd::road& r, double z0, double z1) {
    return static_cast<std::size_t>(
        std::count_if(r.sites.begin(), r.sites.end(), [&](const kf::site& s) { return s.z >= z0 && s.z <= z1; }));
  }

  /// The finder settings of the reference configuration of the module
  fd::finder_config finder_settings() {
    fd::finder_config c;
    c.used_weight       = 0.5;
    c.min_wires         = 7;
    c.max_chi2_ndf      = 5.;
    c.max_used_fraction = 0.2;
    c.max_iterations    = 2;
    c.allow_shared_hits = false;
    return c;
  }

} // namespace

BOOST_AUTO_TEST_CASE(finder_settings_check) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  BOOST_TEST(!fd::check(finder_settings()).has_value());
  // Not set: the first member checked, used_weight, is NaN
  BOOST_TEST(fd::check(fd::finder_config{}).value() == "'used_weight' must be a finite number >= 0 and < 1, got nan.");
  // used_weight in [0, 1): a weight of 1 would assign no hit
  auto c        = finder_settings();
  c.used_weight = 1.;
  BOOST_TEST(fd::check(c).value() == "'used_weight' must be a finite number >= 0 and < 1, got 1.");
  c.used_weight = std::nextafter(1., 0.);
  BOOST_TEST(!fd::check(c).has_value());
  c.used_weight = 0.;
  BOOST_TEST(!fd::check(c).has_value());
  // min_wires: 6 parameters + 1
  c           = finder_settings();
  c.min_wires = 6;
  BOOST_TEST(fd::check(c).value() == "'min_wires' must be an integer in [7, 2147483647], got 6.");
  c.min_wires = fd::s_unset_count;
  BOOST_TEST(fd::check(c).has_value());
  c              = finder_settings();
  c.max_chi2_ndf = 0.;
  BOOST_TEST(fd::check(c).value() == "'max_chi2_ndf' must be a finite number > 0, got 0.");
  c                   = finder_settings();
  c.max_used_fraction = 1.;
  BOOST_TEST(!fd::check(c).has_value());
  c.max_used_fraction = std::nextafter(1., 2.);
  BOOST_TEST(fd::check(c).has_value());
  c.max_used_fraction = nan;
  BOOST_TEST(fd::check(c).has_value());
  c                = finder_settings();
  c.max_iterations = fd::s_unset_int;
  BOOST_TEST(fd::check(c).value() == "'max_iterations' must be an integer in [1, 2147483647], got -1.");
}

BOOST_AUTO_TEST_CASE(road_settings_check) {
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_TEST(!fd::check(road_settings()).has_value());
  BOOST_TEST(!fd::check(road_settings(2, 2, 6)).has_value());
  // Not set: the first member checked, sigmas, is NaN
  BOOST_TEST(fd::check(fd::road_config{}).value() == "'road_sigmas' must be a finite number > 0, got nan.");
  auto c   = road_settings();
  c.sigmas = inf;
  BOOST_TEST(fd::check(c).has_value());
  c                = road_settings();
  c.time_tolerance = 0.;
  BOOST_TEST(!fd::check(c).has_value());
  c.time_tolerance = std::nextafter(0., -1.);
  BOOST_TEST(fd::check(c).has_value());
  BOOST_TEST(fd::check(road_settings(1, -1)).value()
             == "'max_missing_stations' must be an integer in [0, 2147483647], got -1.");
  BOOST_TEST(fd::check(road_settings(0)).value() == "'road_passes' must be an integer in [1, 2147483647], got 0.");
  BOOST_TEST(fd::check(road_settings(2, 2, -1)).has_value());
  // A limited first road needs a second one
  BOOST_TEST(fd::check(road_settings(1, 2, 1)).value()
             == "'road_first_stations' 1 limits the first road, 'road_passes' must then be at least 2 (or "
                "'road_first_stations' 0), got 1.");
}

BOOST_AUTO_TEST_CASE(distance_gate_just_inside_and_outside) {
  // A wire along x at y = 0 measures y: c = y, H = (0, 1, 0, ...), so that the error across the wire is sigma_y
  auto const w        = kf::wire_geometry({-1000., 0., 0.}, {1000., 0., 0.});
  kf::state s         = true_state(0., 5., 0., 0., 0., 0., 0.);
  s.cov(kf::Y, kf::Y) = 4.; // sigma_y = 2 mm
  double const limit  = s_radius + 3. * 2.;
  for (double y : {limit, -limit}) {
    s.par[kf::Y] = y;
    BOOST_TEST(fd::in_distance_gate(s, w, s_radius, 3.));
    s.par[kf::Y] = std::nextafter(y, 2. * y);
    BOOST_TEST(!fd::in_distance_gate(s, w, s_radius, 3.));
  }
  // A track inclined across the wire, slope 0.75: rho = 1.25, the drift radius is 1.25 times longer in the plane; the
  // error of the coordinate in the plane is still sigma_y (the slope is exact)
  s.par[kf::TY]         = 0.75;
  double const inclined = 1.25 * s_radius + 3. * 2.;
  s.par[kf::Y]          = inclined;
  BOOST_TEST(fd::in_distance_gate(s, w, s_radius, 3.));
  s.par[kf::Y] = std::nextafter(inclined, 100.);
  BOOST_TEST(!fd::in_distance_gate(s, w, s_radius, 3.));
  // The slope along the wire does not change the gate
  s.par[kf::TY] = 0.;
  s.par[kf::TX] = 0.75;
  s.par[kf::Y]  = limit;
  BOOST_TEST(fd::in_distance_gate(s, w, s_radius, 3.));
  s.par[kf::Y] = std::nextafter(limit, 100.);
  BOOST_TEST(!fd::in_distance_gate(s, w, s_radius, 3.));
}

BOOST_AUTO_TEST_CASE(time_gate_just_inside_and_outside) {
  double const earliest = 100., latest = 340., tolerance = 10.;
  BOOST_TEST(fd::in_time_gate(90., earliest, latest, tolerance));
  BOOST_TEST(!fd::in_time_gate(std::nextafter(90., 0.), earliest, latest, tolerance));
  BOOST_TEST(fd::in_time_gate(350., earliest, latest, tolerance));
  BOOST_TEST(!fd::in_time_gate(std::nextafter(350., 1000.), earliest, latest, tolerance));
  BOOST_TEST(fd::in_time_gate(200., earliest, latest, 0.));
  BOOST_TEST(!fd::in_time_gate(std::numeric_limits<double>::quiet_NaN(), earliest, latest, tolerance));
}

BOOST_AUTO_TEST_CASE(gates_on_a_track) {
  // A hit of another time, or of a wire two cells away, is not in the road
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(6);
  auto const truth  = true_state(0., 10., 3., 0.05, 0.1, 1. / 1000., 50.);
  auto track        = particle_hits(truth, planes, probe, 0, false);
  BOOST_TEST_REQUIRE(track.size() == planes.size());
  // Plane 4: a hit 300 ns later on the same wire; plane 7: a hit on the wire two cells further
  auto late = track[4];
  late.hit  = 100;
  late.tdc += 300.;
  late.earliest += 300.;
  late.latest += 300.;
  late.place.wire_index += 1;
  auto far       = track[7];
  far.hit        = 101;
  auto const a   = s_angles[7 % 3];
  double const c = -std::sin(a) * far.wire.head().x() + std::cos(a) * far.wire.head().y();
  far.wire       = make_wire(a, c + 2. * s_pitch, far.wire.z());
  far.place.wire_index += 2;
  auto const hits = make_window({track, {late, far}});
  std::vector<bool> const all(hits.hits.size(), true);
  auto seed    = sand::tracker::seeding::to_kalman_state(make_seed(truth, planes.back().z, probe, track));
  auto const r = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings());
  std::set<std::size_t> ids;
  for (auto const& s : r.sites) {
    BOOST_TEST(s.candidates.size() == 2u); // one hit, two sides
    for (auto const& c : s.candidates) {
      ids.insert(c.id);
    }
  }
  BOOST_TEST(ids.size() == track.size());
  BOOST_TEST(ids.count(100) == 0u);
  BOOST_TEST(ids.count(101) == 0u);
  // A road that may not use a hit has no site there
  std::vector<bool> some = all;
  some[2]                = false;
  auto const r2          = fd::build_road({seed}, planes, hits, some, kfs, s_pion, road_settings());
  BOOST_TEST(r2.sites.size() == track.size() - 1);
}

BOOST_AUTO_TEST_CASE(road_stops_at_the_end_of_the_tracker) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(10);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  auto const track  = particle_hits(truth, planes, probe, 0, false);
  auto const hits   = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  // The seed in the middle, on the last plane of station 4: the road goes both ways
  auto const seed = sand::tracker::seeding::to_kalman_state(make_seed(truth, planes[14].z, probe, track));
  auto const r    = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings());
  BOOST_TEST(r.sites.size() == planes.size());
  BOOST_TEST((r.downstream == fd::road_stop::tracker_end));
  BOOST_TEST((r.upstream == fd::road_stop::tracker_end));
  BOOST_TEST(
      std::is_sorted(r.sites.begin(), r.sites.end(), [](const kf::site& a, const kf::site& b) { return a.z < b.z; }));
}

BOOST_AUTO_TEST_CASE(road_stops_after_missing_stations) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(14);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  // Stations 7, 8 and 9 without hits downstream of the seed (station 4), station 1 alone without hits upstream
  auto const track = particle_hits(truth, planes, probe, 0, false, {1, 7, 8, 9});
  auto const hits  = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const seed      = sand::tracker::seeding::to_kalman_state(make_seed(truth, planes[14].z, probe, track));
  double const z_after = planes[30].z; // the first plane of station 10
  // Two missing stations allowed: the walk stops when it leaves station 9, the third; station 1 does not stop it
  auto const two = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings(1, 2));
  BOOST_TEST((two.downstream == fd::road_stop::missing_stations));
  BOOST_TEST((two.upstream == fd::road_stop::tracker_end));
  BOOST_TEST(sites_between(two, z_after, 1e9) == 0u);
  BOOST_TEST(two.sites.size() == 7u * 3u - 3u); // stations 0 to 6 but station 1
  // Three allowed: it crosses the gap and goes to the end
  auto const three = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings(1, 3));
  BOOST_TEST((three.downstream == fd::road_stop::tracker_end));
  BOOST_TEST(sites_between(three, z_after, 1e9) == 4u * 3u);
  BOOST_TEST(three.sites.size() == track.size());
  // The count is of consecutive stations: none allowed, and stations 1 and 2 without hits upstream, 3 with hits
  auto const gaps = particle_hits(truth, planes, probe, 0, false, {2});
  auto const wg   = make_window({gaps});
  std::vector<bool> const all_g(wg.hits.size(), true);
  auto const zero = fd::build_road({seed}, planes, wg, all_g, kfs, s_pion, road_settings(1, 0));
  BOOST_TEST((zero.upstream == fd::road_stop::missing_stations));
  BOOST_TEST((zero.downstream == fd::road_stop::tracker_end));
  BOOST_TEST(zero.sites.size() == gaps.size() - 6u); // stations 0 and 1 lost behind the gap
}

BOOST_AUTO_TEST_CASE(road_stops_at_the_station_limit) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(10);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  auto const track  = particle_hits(truth, planes, probe, 0, false);
  auto const hits   = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  // The seed on the last plane of station 4. Two stations: downstream station 4 (its last plane) and 5, upstream
  // station 4 (its first two planes) and 3
  auto const seed = sand::tracker::seeding::to_kalman_state(make_seed(truth, planes[14].z, probe, track));
  auto const r    = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings(), 2);
  BOOST_TEST((r.downstream == fd::road_stop::station_limit));
  BOOST_TEST((r.upstream == fd::road_stop::station_limit));
  BOOST_TEST(r.sites.size() == 1u + 3u + 2u + 3u);
  BOOST_TEST(sites_between(r, planes[9].z, planes[17].z) == r.sites.size());
  // Ten stations: the whole tracker, and the walks end there, not at the limit
  auto const all_stations = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings(), 10);
  BOOST_TEST(all_stations.sites.size() == planes.size());
  BOOST_TEST((all_stations.downstream == fd::road_stop::tracker_end));
  BOOST_TEST((all_stations.upstream == fd::road_stop::tracker_end));
  BOOST_CHECK_THROW(fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings(), -1), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(road_stops_when_the_propagation_fails) {
  // A 50 MeV particle curls in the field: with propagator slopes limited to 1 the road stops where |ty| exceeds it
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::propagator_config const steep{50., 1.};
  kf::session kfs(sand::field_probe(field), steep, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(7); // up to z = 230 mm, below the radius of the circle (278 mm)
  for (double qop : {1. / 50., -1. / 50.}) {
    auto const truth = true_state(0., 0., 0., 0., 0., qop, 20.);
    auto const track = particle_hits(truth, planes, probe, 0, false);
    BOOST_TEST_REQUIRE(track.size() == planes.size()); // the hits exist (propagator slopes up to 1000)
    auto const hits = make_window({track});
    std::vector<bool> const all(hits.hits.size(), true);
    auto const seed = sand::tracker::seeding::to_kalman_state(make_seed(truth, planes[2].z, probe, track));
    auto const r    = fd::build_road({seed}, planes, hits, all, kfs, s_pion, road_settings());
    BOOST_TEST((r.downstream == fd::road_stop::propagation_failed));
    BOOST_TEST((r.upstream == fd::road_stop::tracker_end));
    BOOST_TEST(r.sites.size() < planes.size());
    BOOST_TEST(r.sites.size() >= 3u);
  }
}

BOOST_AUTO_TEST_CASE(road_daf_fits_a_track) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(10);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 800., 20.);
  auto const track  = particle_hits(truth, planes, probe, 0, true);
  auto const hits   = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const sd = make_seed(truth, planes[8].z, probe, {track.begin(), track.begin() + 9});
  for (int passes : {1, 2}) {
    for (auto dir : {kf::fit_direction::along_motion, kf::fit_direction::against_motion}) {
      auto const c = fd::road_daf(sd, planes, hits, all, kfs, s_pion, dir, road_settings(passes));
      BOOST_TEST_REQUIRE(c.has_value());
      BOOST_TEST(c->outcome.ok());
      BOOST_TEST(c->track.sites.size() == planes.size());
      BOOST_TEST((c->direction == dir));
      // Sites in the order of the fit: along the motion z increases (direction +1)
      bool const increasing = c->track.sites.front().z < c->track.sites.back().z;
      BOOST_TEST(increasing == (dir == kf::fit_direction::along_motion));
      BOOST_TEST(fd::assigned_hits(c->track, 0.5).size() == track.size());
    }
  }
  // Fewer than 7 planes with hits: no candidate
  std::vector<bool> few(hits.hits.size(), false);
  for (std::size_t k = 0; k < 6; ++k) {
    few[k] = true;
  }
  BOOST_TEST(
      !fd::road_daf(sd, planes, hits, few, kfs, s_pion, kf::fit_direction::along_motion, road_settings()).has_value());
}

BOOST_AUTO_TEST_CASE(road_daf_with_a_short_first_road) {
  // A long track (52 stations, 1.8 m) and a seed with q/p a quarter of the true one, known to 100%, as the seeds of
  // a triplet. The first road covers 4 stations on each side of the seed, the second the whole tracker from the fit:
  // every hit is assigned, and the q/p of the fit is within 3 standard deviations of the truth
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  auto const planes = make_planes(52);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  auto const track  = particle_hits(truth, planes, probe, 0, true);
  BOOST_TEST_REQUIRE(track.size() == planes.size());
  auto const hits = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const sd = make_seed(truth, planes[122].z, probe, {track.begin() + 114, track.begin() + 123}, 0.25, 1.);
  auto const c =
      fd::road_daf(sd, planes, hits, all, kfs, s_pion, kf::fit_direction::along_motion, road_settings(2, 2, 4));
  BOOST_TEST_REQUIRE(c.has_value());
  BOOST_TEST_REQUIRE(c->outcome.ok());
  BOOST_TEST(c->track.sites.size() == planes.size());
  BOOST_TEST(fd::assigned_hits(c->track, 0.5).size() == track.size());
  auto const& first = c->track.fit.states.front();
  auto const at     = kf::propagate(truth, first.z, s_pion, probe, s_prop);
  BOOST_TEST_REQUIRE(at.has_value());
  double const pull = (first.par[kf::QOP] - at->out.par[kf::QOP]) / std::sqrt(first.cov(kf::QOP, kf::QOP));
  BOOST_TEST(std::abs(pull) < 3.);
  // The prior of the second fit is the first fit, not the seed: its q/p is not the seed's
  BOOST_TEST(c->prior.par[kf::QOP] != sand::tracker::seeding::to_kalman_state(sd).par[kf::QOP]);
}

BOOST_AUTO_TEST_CASE(seed_order) {
  auto make = [](double chi2, int ndf, std::vector<std::size_t> keys) {
    sand::tracker::seed s;
    s.chi2 = chi2;
    s.ndf  = ndf;
    for (auto k : keys) {
      s.hits.push_back(key(k));
    }
    return s;
  };
  std::vector<sand::tracker::seed> const seeds = {
      make(6., 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}),                                       // 0: chi2/ndf 2, ndf 3
      make(4., 2, {11, 12, 13, 14, 15, 16, 17, 18}),                                  // 1: chi2/ndf 2, ndf 2: after 0
      make(3., 3, {21, 22, 23, 24, 25, 26, 27, 28, 29}),                              // 2: chi2/ndf 1: first
      make(std::numeric_limits<double>::quiet_NaN(), 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}), // 3: not a number: last
      make(6., 3, {1, 2, 3, 4, 5, 6, 7, 8, 8}),                                       // 4: as 0, smaller keys: before 0
      make(6., 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}), // 5: identical to 0: after it, by position
      make(1., 0, {1, 2, 3, 4, 5, 6}),          // 6: ndf 0: not a valid quality, last with 3, after it (ndf)
  };
  auto const order = fd::order_seeds(seeds);
  BOOST_TEST((order == std::vector<std::size_t>{2, 4, 0, 5, 1, 3, 6}));
  // The order does not depend on the order of the input (but for identical seeds)
  std::vector<sand::tracker::seed> reversed(seeds.rbegin(), seeds.rend());
  auto const order_r = fd::order_seeds(reversed);
  std::vector<std::size_t> back;
  for (auto i : order_r) {
    back.push_back(seeds.size() - 1 - i);
  }
  BOOST_TEST((back == std::vector<std::size_t>{2, 4, 5, 0, 1, 3, 6}));
}

BOOST_AUTO_TEST_CASE(used_hit_bookkeeping) {
  auto const w = make_wire(0., 0., 0.);
  fd::window_hits hits;
  for (std::size_t k = 0; k < 5; ++k) {
    hits.add(make_hit(10 + k, w, 100., 0, k == 4 ? 3 : k)); // hits 13 and 14 on the same wire
  }
  BOOST_CHECK_THROW(hits.add(make_hit(12, w, 100., 0, 2)), std::invalid_argument);
  BOOST_TEST(hits.find(12).value() == 2u);
  BOOST_TEST(!hits.find(9).has_value());
  sand::tracker::seed s;
  for (std::size_t k : {10, 11, 12, 13}) {
    s.hits.push_back(key(k));
  }
  std::vector<bool> used{false, true, false, false, true};
  BOOST_TEST(fd::used_fraction(s, hits, used) == 0.25);
  used[3] = true;
  BOOST_TEST(fd::used_fraction(s, hits, used) == 0.5);
  s.hits.push_back(key(99));
  BOOST_CHECK_THROW(fd::used_fraction(s, hits, used), std::invalid_argument);
  BOOST_TEST(fd::used_fraction(sand::tracker::seed{}, hits, used) == 0.);
  // Assigned hits: the sum of the weights of the candidates of a hit above the threshold, strictly. Hit 11 is close to
  // its wire, the two sides share its weight: assigned although neither side is above 0.5
  kf::track trk;
  trk.sites           = {{0., {{w, 0., +1, 13}, {w, 0., -1, 13}}},
                         {10., {{w, 0., +1, 11}, {w, 0., -1, 11}, {w, 0., +1, 14}, {w, 0., -1, 14}}},
                         {20., {{w, 0., +1, 12}, {w, 0., -1, 12}}}};
  trk.fit.weights     = {{0.375, 0.25}, {0.375, 0.375, 0.0625, 0.375}, {0.25, 0.25}};
  auto const assigned = fd::assigned_hits(trk, 0.5);
  BOOST_TEST((assigned == std::vector<std::size_t>{11, 13})); // 14: 0.4375; 12: 0.5, not above
  BOOST_TEST(fd::distinct_wires(hits, assigned) == 2u);
  BOOST_TEST(fd::distinct_wires(hits, {13, 14}) == 1u); // the same wire
  BOOST_TEST(fd::distinct_wires(hits, {10, 11, 13, 14}) == 3u);
  BOOST_CHECK_THROW(fd::distinct_wires(hits, {99}), std::invalid_argument);
  trk.fit.weights[1].pop_back();
  BOOST_CHECK_THROW(fd::assigned_hits(trk, 0.5), std::invalid_argument);
}

namespace {

  /// Two tracks and their hits in one window, for the tests of acceptance and iteration
  struct two_tracks {
    sand::uniform_field field{sand::dir_3d(0.6, 0., 0.)};
    sand::field_probe probe{field};
    kf::session kfs{sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf()};
    plane_set planes              = make_planes(10);
    kf::state truth_a             = true_state(0., 0., 0., 0.02, -0.05, 1. / 800., 20.);
    kf::state truth_b             = true_state(0., -300., 400., -0.03, 0.08, -1. / 600., 25.);
    std::vector<kf::located_hit> a = particle_hits(truth_a, planes, probe, 0, true);
    std::vector<kf::located_hit> b = particle_hits(truth_b, planes, probe, 100, true);
    fd::window_hits hits          = make_window({a, b});
    sand::tracker::seed seed_a    = make_seed(truth_a, planes[8].z, probe, {a.begin(), a.begin() + 9});
    sand::tracker::seed seed_b    = make_seed(truth_b, planes[8].z, probe, {b.begin(), b.begin() + 9});

    fd::algorithm_step step() {
      return [this](const sand::tracker::seed& s, const fd::window_hits& wh, const std::vector<bool>& available,
                    kf::session& session) {
        return fd::road_daf(s, planes, wh, available, session, s_pion, kf::fit_direction::along_motion,
                            road_settings(2));
      };
    }
  };

  fd::finder_config finder_settings(int iterations, bool shared = false) {
    return {0.5, 7, 5., 0.5, iterations, shared};
  }

} // namespace

BOOST_AUTO_TEST_CASE(acceptance) {
  two_tracks t;
  std::vector<bool> const all(t.hits.hits.size(), true);
  auto const c = t.step()(t.seed_a, t.hits, all, t.kfs);
  BOOST_TEST_REQUIRE(c.has_value());
  BOOST_TEST_REQUIRE(c->outcome.ok());
  auto const refit = fd::prune_and_refit(*c, 0.5, t.kfs);
  BOOST_TEST_REQUIRE(refit.has_value());
  BOOST_TEST(refit->outcome.ok());
  BOOST_TEST(refit->track.sites.size() == t.a.size());
  BOOST_TEST((fd::judge(*refit, t.hits, finder_settings(1)) == fd::verdict::accepted));
  auto cfg      = finder_settings(1);
  cfg.min_wires = t.a.size() + 1;
  BOOST_TEST((fd::judge(*refit, t.hits, cfg) == fd::verdict::few_wires));
  cfg              = finder_settings(1);
  cfg.max_chi2_ndf = 0.5 * refit->track.fit.chi2 / refit->track.fit.ndf;
  BOOST_TEST((fd::judge(*refit, t.hits, cfg) == fd::verdict::bad_chi2));
  auto failed    = *refit;
  failed.outcome = {kf::daf_status::propagation_failed, "test"};
  BOOST_TEST((fd::judge(failed, t.hits, finder_settings(1)) == fd::verdict::fit_failed));
  // Pruning to the assigned hits: a track whose hits all have low weights has nothing left
  BOOST_TEST(!fd::prune_and_refit(*c, 0.999999999, t.kfs).has_value());
}

BOOST_AUTO_TEST_CASE(iterations_find_the_track_seeded_after_the_first) {
  two_tracks t;
  // The input seeds: track a twice (the second a clone, skipped for its used hits). Track b gets a seed only from the
  // reseeding, and only once the hits of a are used: as a seed finder whose station points mix the two tracks while
  // the hits of a are free
  std::vector<sand::tracker::seed> const input{t.seed_a, t.seed_a};
  std::set<std::size_t> hits_a;
  for (auto const& h : t.a) {
    hits_a.insert(h.hit);
  }
  std::size_t reseeds       = 0;
  fd::reseeder const reseed = [&](const std::vector<std::size_t>& free) {
    ++reseeds;
    bool const a_taken = std::none_of(free.begin(), free.end(), [&](std::size_t p) { return hits_a.count(p) != 0; });
    return a_taken ? std::vector<sand::tracker::seed>{t.seed_b} : std::vector<sand::tracker::seed>{};
  };
  {
    fd::finder_counters n;
    auto const found = fd::find_tracks(input, t.hits, t.step(), reseed, t.kfs, finder_settings(1), n);
    BOOST_TEST(found.size() == 1u);
    BOOST_TEST(reseeds == 0u);
    BOOST_TEST(n.skipped_used == 1u);
    BOOST_TEST((n.accepted == std::vector<std::size_t>{1}));
  }
  fd::finder_counters n;
  auto const found = fd::find_tracks(input, t.hits, t.step(), reseed, t.kfs, finder_settings(3), n);
  BOOST_TEST_REQUIRE(found.size() == 2u);
  BOOST_TEST(found[0].iteration == 0u);
  BOOST_TEST(found[1].iteration == 1u);
  // The third iteration gets the seed of b again (the reseeder of the test ignores the used hits): it is skipped for
  // its used hits, no track is accepted and the search ends there
  BOOST_TEST(reseeds == 2u);
  BOOST_TEST(n.skipped_used == 2u);
  BOOST_TEST((n.accepted == std::vector<std::size_t>{1, 1, 0}));
  BOOST_TEST((n.new_seeds == std::vector<std::size_t>{2, 1, 1}));
  // Each track has exactly the hits of its particle, and no hit is shared
  std::vector<std::set<std::size_t>> on(2);
  for (std::size_t k = 0; k < 2; ++k) {
    for (auto const& s : found[k].track.track.sites) {
      for (auto const& c : s.candidates) {
        on[k].insert(c.id);
      }
    }
  }
  BOOST_TEST(on[0] == hits_a);
  BOOST_TEST(on[1].size() == t.b.size());
  BOOST_TEST(std::all_of(on[1].begin(), on[1].end(), [](std::size_t p) { return p >= 100; }));
}

BOOST_AUTO_TEST_CASE(shared_hits) {
  // Track b crosses the wire of track a on plane 15 (station 5, view 0: a wire along x, which measures y) on the other
  // side, at the same distance and time: the hit of a there fits both tracks exactly. Without sharing, the track found
  // second does not get it; with sharing it does
  two_tracks t;
  auto const& planes = t.planes;
  auto const at      = kf::propagate(t.truth_a, planes[15].z, s_pion, t.probe, s_prop);
  BOOST_TEST_REQUIRE(at.has_value());
  auto const& sa     = at->out;
  auto const& wa     = t.a[15].wire;
  double const c_a   = sa.par[kf::Y] - wa.head().y(); // n = (0, 1): the coordinate across the wire
  kf::state cross    = sa;
  cross.par[kf::TY]  = sa.par[kf::TY] + 1.;
  cross.par[kf::QOP] = -1. / 900.;
  double const rho_a = std::sqrt(1. + sa.par[kf::TY] * sa.par[kf::TY]);
  double const rho_b = std::sqrt(1. + cross.par[kf::TY] * cross.par[kf::TY]);
  cross.par[kf::Y]   = wa.head().y() - c_a * rho_b / rho_a; // the same distance of closest approach, other side
  auto const b_all   = particle_hits(cross, planes, t.probe, 100, true);
  BOOST_TEST_REQUIRE(b_all.size() == planes.size());
  // The hit of a on plane 15 fits b: the same drift distance and time; the closest point along the wire moves by
  // tx (Delta . v) / |v|^2 < 0.02 x 25 mm < 1 mm (tx of a and b 0.02, |Delta . v| below the cell size times the slope
  // 1.1), so the TDC agree within 1 mm / v_w = 0.005 ns
  auto const pa = kf::wire_time(sa, wa, c_a > 0 ? +1 : -1, s_cal);
  auto const pb = kf::wire_time(cross, wa, c_a > 0 ? -1 : +1, s_cal);
  BOOST_TEST(std::abs(pa.value - pb.value) < 1. / s_cal.wire_velocity);
  // The hits of b, but on the wires of a (near the crossing): there the hit of a stands for both
  fd::window_hits hits;
  std::set<std::size_t> wires_a;
  for (auto const& h : t.a) {
    hits.add(h);
    wires_a.insert(h.place.wire_index);
  }
  std::vector<kf::located_hit> b;
  std::set<std::size_t> wires_b; // the wires that b crosses
  for (auto const& h : b_all) {
    wires_b.insert(h.place.wire_index);
  }
  for (auto const& h : b_all) {
    if (wires_a.count(h.place.wire_index) == 0) {
      hits.add(h);
      b.push_back(h);
    }
  }
  BOOST_TEST_REQUIRE(b.size() >= 20u);
  auto const seed_b = make_seed(cross, planes[8].z, t.probe, {b.begin(), b.begin() + 9});
  std::vector<sand::tracker::seed> const input{t.seed_a, seed_b};
  fd::reseeder const none = [](const std::vector<std::size_t>&) { return std::vector<sand::tracker::seed>{}; };
  for (bool shared : {false, true}) {
    fd::finder_counters n;
    auto const found = fd::find_tracks(input, hits, t.step(), none, t.kfs, finder_settings(1, shared), n);
    BOOST_TEST_REQUIRE(found.size() == 2u);
    std::vector<std::set<std::size_t>> on(2);
    for (std::size_t k = 0; k < 2; ++k) {
      for (auto const& s : found[k].track.track.sites) {
        for (auto const& cand : s.candidates) {
          on[k].insert(cand.id);
        }
      }
    }
    // a first: the seeds have the same quality and a has the smaller keys
    BOOST_TEST(on[0].count(t.a[15].hit) == 1u);
    BOOST_TEST(on[1].count(t.a[15].hit) == (shared ? 1u : 0u));
    // b has its own hits and, with sharing, hits of a on the wires that b crosses (those near the crossing)
    for (auto p : on[1]) {
      if (p < 100) {
        BOOST_TEST(shared);
        BOOST_TEST(wires_b.count(t.hits.hits[*t.hits.find(p)].place.wire_index) == 1u);
      }
    }
  }
}

FIX_TEST_EXIT
