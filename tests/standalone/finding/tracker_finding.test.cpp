#define BOOST_TEST_MODULE tracker_finding
#include <boost/test/included/unit_test.hpp>

#include "finding.hpp"
#include "road_daf.hpp"
#include <test_helpers.hpp>

#include "kalman/kalman_test_helpers.hpp"

#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>
#include <tracker_kalman/wire_axes.hpp>
#include <tracker/state.h>
#include <magnetic_field/uniform_field.hpp>
#include <seeding/seed_fit_interface.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <vector>

// The track finding library on constructed wires and planes (finding.hpp, road_daf.hpp), without the module, through
// its public functions: the checks of the settings; through road_daf(), the distance and time gates just inside and
// just outside and the stop conditions of the road, seen on the sites of the track it returns (one pass without a
// station limit gives the road alone); the order of the seeds, the bookkeeping of the used hits; through find_tracks(),
// the assignment of the hits, the distinct wires and the acceptance, and the iteration on a hand-made case of two
// tracks, the second of which has a seed only once the first has taken its hits.

namespace kf = sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
namespace fd = sand::tracker::finding;

namespace {

  constexpr double s_pitch     = 20.;                             // wire pitch [mm]
  constexpr double s_radius    = 10.;                             // maximum drift radius [mm]
  constexpr double s_length    = 4000.;                           // wire length [mm]
  constexpr double s_station   = 35.;                             // distance of the stations [mm]
  constexpr double s_view_step = 10.;                             // distance of the views of a station [mm]
  constexpr double s_angles[3] = {0., -0.087266463, 0.087266463}; // wire angles of the three views [rad]
  const sand::tracker::wire_calibration s_cal{0.05, 200., 3.5, 0.};
  constexpr double s_max_step = 50.;                               // largest Runge-Kutta step [mm]
  sand::particle const s_pion{211, "pi+", 139.57039, 1., "Meson"}; // PDG mass [MeV]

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
   * The wire planes of a constructed tracker: planes of sand::geoinfo built by hand (z, station; no wires), and the
   * list of them that a road takes (fd::plane_list). Not copyable: the list points into the planes, which a move keeps.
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
  const kf::test::wire& make_wire(double alpha, double c, double z) {
    double const ux = std::cos(alpha), uy = std::sin(alpha);
    double const nx = -uy, ny = ux;
    return kf::test::wire_between({c * nx - 0.5 * s_length * ux, c * ny - 0.5 * s_length * uy, z},
                                  {c * nx + 0.5 * s_length * ux, c * ny + 0.5 * s_length * uy, z}, s_radius);
  }

  /// A fit without material, with the settings of the tests
  kf::fit_setup make_setup(const sand::magnetic_field& field) {
    return {{field, kf::test::no_material, s_max_step}, kf::test::standard_daf()};
  }

  /// A hit of the window from its wire and TDC, with the crossing-time interval of sand::tracker::wire_hit, on a wire
  /// of no geometry: the planes of make_planes(), three views per station, plane is the position of its plane along z
  kf::located_hit make_hit(std::size_t store, const kf::test::wire& w, double tdc, std::size_t plane,
                           std::size_t wire_id) {
    double const earliest = tdc - ((s_radius / s_cal.drift_velocity) + w.length() / s_cal.wire_velocity + s_cal.t0);
    double const latest   = tdc - s_cal.t0;
    return {store,
            &w,
            s_cal,
            tdc,
            sand::reco::timerange(0.5 * (earliest + latest), earliest, latest),
            {plane / 3, plane % 3, plane % 3, plane, wire_id}};
  }

  /**
   * The hits of a particle from a true state: on each plane where the propagation (pion, field only) works, the wire of
   * the view nearest to the track, with the TDC of the measurement model, exact or, with smear, moved by the fixed
   * offsets s_offsets in turn (a fraction of the time resolution, so that every hit has a large weight and the fit a
   * chi2 above 0, deterministically). Planes whose station is in skip have no hit. Store positions from first_store.
   */
  std::vector<kf::located_hit> particle_hits(const state& truth, const plane_set& planes,
                                             const sand::magnetic_field& field, std::size_t first_store, bool smear,
                                             const std::set<std::size_t>& skip = {}) {
    constexpr double s_offsets[4] = {1., -1., 0.5, -0.5}; // [ns], below 1/3 of the 3.5 ns resolution
    std::vector<kf::located_hit> out;
    for (std::size_t p = 0; p < planes.size(); ++p) {
      if (skip.count(planes[p].station_index) != 0) {
        continue;
      }
      auto const at = kf::propagate_to_plane_without_material(truth, planes[p].z, s_pion, field, s_max_step);
      if (!at) {
        continue;
      }
      auto const& s             = at->state;
      double const a            = s_angles[p % 3];
      double const c            = -std::sin(a) * s.par[state::X] + std::cos(a) * s.par[state::Y];
      double const cw           = s_pitch * std::round(c / s_pitch);
      auto const& w             = make_wire(a, cw, planes[p].z);
      auto const plus           = kf::expected_tdc(s, w, +1, s_cal);
      auto const minus          = kf::expected_tdc(s, w, -1, s_cal);
      double const tdc          = std::max(plus.value, minus.value) + (smear ? s_offsets[out.size() % 4] : 0.);
      std::size_t const wire_id = p * 1000 + static_cast<std::size_t>(std::lround(cw / s_pitch) + 500);
      out.push_back(make_hit(first_store + out.size(), w, tdc, p, wire_id));
    }
    return out;
  }

  /// A true state on the plane z: position, slopes, q/p [1/MeV], time
  state true_state(double z, double x, double y, double tx, double ty, double qop, double t) {
    state s;
    s.z            = z;
    s.motion          = z_direction::downstream;
    s.par[state::X]   = x;
    s.par[state::Y]   = y;
    s.par[state::TX]  = tx;
    s.par[state::TY]  = ty;
    s.par[state::QOP] = qop;
    s.par[state::T]   = t;
    return s;
  }

  /**
   * A seed from a true state (moved to the plane z), with a diagonal covariance and the given hits. q/p is the true
   * one times qop_scale, with the standard deviation qop_sigma times the true |q/p| (by default a good seed: exact,
   * known to 10%).
   */
  sand::tracker::seed make_seed(const state& truth, double z, const sand::magnetic_field& field,
                                const std::vector<kf::located_hit>& hits, double qop_scale = 1.,
                                double qop_sigma = 0.1) {
    auto const at = kf::propagate_to_plane_without_material(truth, z, s_pion, field, s_max_step);
    BOOST_TEST_REQUIRE(at.has_value());
    state st                         = at->state;
    double const true_qop            = st.par[state::QOP];
    st.par[state::QOP]               = qop_scale * true_qop;
    double const sigma[state::s_dim] = {1., 1., 0.01, 0.01, qop_sigma * std::abs(true_qop), 2.};
    st.cov                           = state::sym_matrix_t{};
    for (unsigned k = 0; k < state::s_dim; ++k) {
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

  /// Number of sites of a track in a z range [z0, z1]
  std::size_t sites_between(const std::vector<kf::site>& sites, double z0, double z1) {
    return static_cast<std::size_t>(
        std::count_if(sites.begin(), sites.end(), [&](const kf::site& s) { return s.z >= z0 && s.z <= z1; }));
  }

  /// The sites of the road around a seed: road_daf() along the motion with one pass and no station limit, whose track
  /// has the sites of the road, in increasing z for a seed of direction +1; empty if road_daf() gives no candidate
  /// (fewer than 7 sites)
  std::vector<kf::site> road_sites(const sand::tracker::seed& sd, const plane_set& planes, const fd::window_hits& hits,
                                   const std::vector<bool>& available, const kf::fit_setup& setup,
                                   const fd::road_config& cfg = road_settings()) {
    auto const c = fd::road_daf(sd, planes, hits, available, setup, s_pion, kf::fit_direction::along_motion, cfg);
    return c ? c->track.sites : std::vector<kf::site>{};
  }

  /// The store positions of the hits of the candidates of a set of sites, or of the site at z only
  std::set<std::size_t> hit_ids(const std::vector<kf::site>& sites, std::optional<double> z = std::nullopt) {
    std::set<std::size_t> ids;
    for (auto const& s : sites) {
      if (!z || s.z == *z) {
        for (auto const& c : s.candidates) {
          ids.insert(c.id);
        }
      }
    }
    return ids;
  }

  /// Number of hits of a fitted track whose weight, the sum of the weights of their candidates, is above w (the test's
  /// own count, to check a fit; the finder counts its assigned hits in the same way)
  std::size_t hits_above(const kf::track& trk, double w) {
    std::map<std::size_t, double> weight;
    for (std::size_t k = 0; k < trk.sites.size(); ++k) {
      for (std::size_t i = 0; i < trk.sites[k].candidates.size(); ++i) {
        weight[trk.sites[k].candidates[i].id] += trk.fit.weights[k][i];
      }
    }
    return static_cast<std::size_t>(
        std::count_if(weight.begin(), weight.end(), [&](const auto& e) { return e.second > w; }));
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

// The distance gate, just inside and just outside, on the plane of the seed: no field and no material, so that the
// state there is the seed, with sigma_y = 1 mm (make_seed()). A wire along x (view 0) at y = c measures y: the hit of
// such a wire at |c| <= rho max_radius + 3 sigma_y is a candidate of the site of the seed plane, beyond it is not.
BOOST_AUTO_TEST_CASE(distance_gate_just_inside_and_outside) {
  sand::uniform_field const field(sand::dir_3d(0., 0., 0.));
  auto const setup    = make_setup(field);
  auto const planes   = make_planes(4); // 12 planes; plane 3, the first of station 1, is of view 0
  double const z_seed = planes[3].z;
  // Whether the hit of a wire of view 0 at y = c on the seed plane is in the road of a track with slopes tx, ty that
  // crosses the seed plane at y = 0, at the time 50 ns (the crossing interval of the hit, [-70, 150] ns, contains it)
  auto const gated = [&](double tx, double ty, double c) {
    auto const truth = true_state(z_seed, 5., 0., tx, ty, 1. / 1000., 50.);
    auto const track = particle_hits(truth, planes, field, 0, false);
    BOOST_TEST_REQUIRE(track.size() == planes.size());
    auto const probe_hit = make_hit(500, make_wire(0., c, z_seed), 150., 3, 999999);
    auto const hits      = make_window({track, {probe_hit}});
    std::vector<bool> const all(hits.hits.size(), true);
    auto const sites = road_sites(make_seed(truth, z_seed, field, track), planes, hits, all, setup);
    BOOST_TEST_REQUIRE(sites.size() == planes.size());
    return hit_ids(sites, z_seed).count(500) == 1;
  };
  double const limit = s_radius + 3. * 1.;
  for (double c : {limit, -limit}) {
    BOOST_TEST(gated(0., 0., c));
    BOOST_TEST(!gated(0., 0., std::nextafter(c, 2. * c)));
  }
  // A track inclined across the wire, slope 0.75: rho = 1.25, the drift radius is 1.25 times longer in the plane; the
  // error of the coordinate in the plane is still sigma_y
  double const inclined = 1.25 * s_radius + 3. * 1.;
  BOOST_TEST(gated(0., 0.75, inclined));
  BOOST_TEST(!gated(0., 0.75, std::nextafter(inclined, 100.)));
  // The slope along the wire does not change the gate
  BOOST_TEST(gated(0.75, 0., limit));
  BOOST_TEST(!gated(0.75, 0., std::nextafter(limit, 100.)));
}

BOOST_AUTO_TEST_CASE(gates_on_a_track) {
  // A hit of another time, or of a wire two cells away, is not in the road
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  auto const setup  = make_setup(field);
  auto const planes = make_planes(6);
  auto const truth  = true_state(0., 10., 3., 0.05, 0.1, 1. / 1000., 50.);
  auto track        = particle_hits(truth, planes, field, 0, false);
  BOOST_TEST_REQUIRE(track.size() == planes.size());
  // Plane 4: a hit 300 ns later on the same wire; plane 7: a hit on the wire two cells further
  auto late = track[4];
  late.hit  = 100;
  late.tdc += 300.;
  late.crossing_interval += 300.;
  late.place.wire_index += 1;
  auto far       = track[7];
  far.hit        = 101;
  auto const a   = s_angles[7 % 3];
  double const c = -std::sin(a) * far.wire->head.x() + std::cos(a) * far.wire->head.y();
  far.wire       = &make_wire(a, c + 2. * s_pitch, far.wire->z());
  far.place.wire_index += 2;
  auto const hits = make_window({track, {late, far}});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const seed  = make_seed(truth, planes.back().z, field, track);
  auto const sites = road_sites(seed, planes, hits, all, setup);
  BOOST_TEST_REQUIRE(sites.size() == track.size());
  for (auto const& s : sites) {
    BOOST_TEST(s.candidates.size() == 2u); // one hit, two sides
  }
  auto const ids = hit_ids(sites);
  BOOST_TEST(ids.size() == track.size());
  BOOST_TEST(ids.count(100) == 0u);
  BOOST_TEST(ids.count(101) == 0u);
  // A road that may not use a hit has no site there
  std::vector<bool> some = all;
  some[2]                = false;
  BOOST_TEST(road_sites(seed, planes, hits, some, setup).size() == track.size() - 1);
}

BOOST_AUTO_TEST_CASE(road_stops_at_the_end_of_the_tracker) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  auto const setup  = make_setup(field);
  auto const planes = make_planes(10);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  auto const track  = particle_hits(truth, planes, field, 0, false);
  auto const hits   = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  // The seed in the middle, on the last plane of station 4: the road goes both ways, to both ends
  auto const sites = road_sites(make_seed(truth, planes[14].z, field, track), planes, hits, all, setup);
  BOOST_TEST(sites.size() == planes.size());
  BOOST_TEST(
      std::is_sorted(sites.begin(), sites.end(), [](const kf::site& a, const kf::site& b) { return a.z < b.z; }));
}

BOOST_AUTO_TEST_CASE(road_stops_after_missing_stations) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  auto const setup  = make_setup(field);
  auto const planes = make_planes(14);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  // Stations 7, 8 and 9 without hits downstream of the seed (station 4), station 1 alone without hits upstream
  auto const track = particle_hits(truth, planes, field, 0, false, {1, 7, 8, 9});
  auto const hits  = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const seed      = make_seed(truth, planes[14].z, field, track);
  double const z_after = planes[30].z; // the first plane of station 10
  // Two missing stations allowed: the walk stops when it leaves station 9, the third; station 1 does not stop it
  auto const two = road_sites(seed, planes, hits, all, setup, road_settings(1, 2));
  BOOST_TEST(sites_between(two, z_after, 1e9) == 0u);
  BOOST_TEST(two.size() == 7u * 3u - 3u); // stations 0 to 6 but station 1
  BOOST_TEST(two.front().z == planes[0].z);
  // Three allowed: it crosses the gap and goes to the end
  auto const three = road_sites(seed, planes, hits, all, setup, road_settings(1, 3));
  BOOST_TEST(sites_between(three, z_after, 1e9) == 4u * 3u);
  BOOST_TEST(three.size() == track.size());
  // The count is of consecutive stations: none allowed, and stations 1 and 2 without hits upstream, 3 with hits
  auto const gaps = particle_hits(truth, planes, field, 0, false, {2});
  auto const wg   = make_window({gaps});
  std::vector<bool> const all_g(wg.hits.size(), true);
  auto const zero = road_sites(seed, planes, wg, all_g, setup, road_settings(1, 0));
  BOOST_TEST(zero.size() == gaps.size() - 6u); // stations 0 and 1 lost behind the gap
  BOOST_TEST(zero.back().z == planes.back().z);
}

BOOST_AUTO_TEST_CASE(road_stops_when_the_propagation_fails) {
  // A 50 MeV particle turns back in the field at the radius of its circle, 278 mm. The planes beyond it have hits on
  // every wire that a longer road could look at: the road has a site on every plane before the radius, upstream to the
  // first one, and stops before the end of the tracker, where the propagation fails. Two stations are beyond the
  // radius, too few to stop for missing hits.
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  auto const setup    = make_setup(field);
  auto const planes   = make_planes(10); // up to z = 335 mm
  double const radius = 50. / (kf::s_kappa * 0.6);
  std::size_t before  = 0;
  while (planes[before].z < radius) {
    ++before;
  }
  BOOST_TEST_REQUIRE(before == 24u); // eight stations
  for (double qop : {1. / 50., -1. / 50.}) {
    auto const truth = true_state(0., 0., 0., 0., 0., qop, 20.);
    // The step of the propagation can jump over the radius: no true hit is made beyond it
    auto const track = particle_hits(truth, planes, field, 0, false, {8, 9});
    BOOST_TEST_REQUIRE(track.size() == before);
    std::vector<kf::located_hit> beyond;
    for (std::size_t p = before; p < planes.size(); ++p) {
      for (int k = -30; k <= 30; ++k) {
        beyond.push_back(make_hit(500 + beyond.size(), make_wire(s_angles[p % 3], k * s_pitch, planes[p].z), 150., p,
                                  p * 1000 + static_cast<std::size_t>(k + 500)));
      }
    }
    auto const hits = make_window({track, beyond});
    std::vector<bool> const all(hits.hits.size(), true);
    auto const sites = road_sites(make_seed(truth, planes[2].z, field, track), planes, hits, all, setup);
    BOOST_TEST_REQUIRE(sites.size() >= before);
    BOOST_TEST(sites.size() < planes.size());
    for (std::size_t k = 0; k < sites.size(); ++k) {
      BOOST_TEST(sites[k].z == planes[k].z);
    }
  }
}

BOOST_AUTO_TEST_CASE(road_daf_fits_a_track) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  auto const setup  = make_setup(field);
  auto const planes = make_planes(10);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 800., 20.);
  auto const track  = particle_hits(truth, planes, field, 0, true);
  auto const hits   = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const sd = make_seed(truth, planes[8].z, field, {track.begin(), track.begin() + 9});
  for (int passes : {1, 2}) {
    for (auto dir : {kf::fit_direction::along_motion, kf::fit_direction::against_motion}) {
      auto const c = fd::road_daf(sd, planes, hits, all, setup, s_pion, dir, road_settings(passes));
      BOOST_TEST_REQUIRE(c.has_value());
      BOOST_TEST(c->outcome.ok());
      BOOST_TEST(c->track.sites.size() == planes.size());
      BOOST_TEST((c->direction == dir));
      // Sites in the order of the fit: along the motion z increases (direction +1)
      bool const increasing = c->track.sites.front().z < c->track.sites.back().z;
      BOOST_TEST(increasing == (dir == kf::fit_direction::along_motion));
      BOOST_TEST(hits_above(c->track, 0.5) == track.size());
    }
  }
  // Fewer than 7 planes with hits: no candidate
  std::vector<bool> few(hits.hits.size(), false);
  for (std::size_t k = 0; k < 6; ++k) {
    few[k] = true;
  }
  BOOST_TEST(!fd::road_daf(sd, planes, hits, few, setup, s_pion, kf::fit_direction::along_motion, road_settings())
                  .has_value());
}

BOOST_AUTO_TEST_CASE(road_daf_with_a_short_first_road) {
  // A long track (52 stations, 1.8 m) and a seed with q/p a quarter of the true one, known to 100%, as the seeds of
  // a triplet. The first road covers 4 stations on each side of the seed, the second the whole tracker from the fit:
  // every hit is assigned, and the q/p of the fit is within 3 standard deviations of the truth
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  auto const setup  = make_setup(field);
  auto const planes = make_planes(52);
  auto const truth  = true_state(0., 0., 0., 0.02, -0.05, 1. / 1000., 20.);
  auto const track  = particle_hits(truth, planes, field, 0, true);
  BOOST_TEST_REQUIRE(track.size() == planes.size());
  auto const hits = make_window({track});
  std::vector<bool> const all(hits.hits.size(), true);
  auto const sd = make_seed(truth, planes[122].z, field, {track.begin() + 114, track.begin() + 123}, 0.25, 1.);
  auto const c =
      fd::road_daf(sd, planes, hits, all, setup, s_pion, kf::fit_direction::along_motion, road_settings(2, 2, 4));
  BOOST_TEST_REQUIRE(c.has_value());
  BOOST_TEST_REQUIRE(c->outcome.ok());
  BOOST_TEST(c->track.sites.size() == planes.size());
  BOOST_TEST(hits_above(c->track, 0.5) == track.size());
  auto const& first = c->track.fit.states.front();
  auto const at     = kf::propagate_to_plane_without_material(truth, first.z, s_pion, field, s_max_step);
  BOOST_TEST_REQUIRE(at.has_value());
  double const pull =
      (first.par[state::QOP] - at->state.par[state::QOP]) / std::sqrt(first.cov(state::QOP, state::QOP));
  BOOST_TEST(std::abs(pull) < 3.);
  // The prior of the second fit is the first fit, not the seed: its q/p is not the seed's
  BOOST_TEST(c->prior.par[state::QOP] != sand::tracker::seeding::to_kalman_state(sd).par[state::QOP]);
}

// The order of the seeds, seen through find_tracks(): the algorithm step of the test records the seeds it receives (by
// their window, used as a tag) and finds nothing, so every seed is tried, in the order of the finder.
BOOST_AUTO_TEST_CASE(seed_order) {
  auto make = [](std::size_t tag, double chi2, int ndf, std::vector<std::size_t> keys) {
    sand::tracker::seed s;
    s.window = tag;
    s.chi2   = chi2;
    s.ndf    = ndf;
    for (auto k : keys) {
      s.hits.push_back(key(k));
    }
    return s;
  };
  std::vector<sand::tracker::seed> const seeds = {
      make(0, 6., 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}),                                       // chi2/ndf 2, ndf 3
      make(1, 4., 2, {11, 12, 13, 14, 15, 16, 17, 18}),                                  // chi2/ndf 2, ndf 2: after 0
      make(2, 3., 3, {21, 22, 23, 24, 25, 26, 27, 28, 29}),                              // chi2/ndf 1: first
      make(3, std::numeric_limits<double>::quiet_NaN(), 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}), // not a number: last
      make(4, 6., 3, {1, 2, 3, 4, 5, 6, 7, 8, 8}),                                       // as 0, smaller keys: before 0
      make(5, 6., 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}), // identical to 0 but for the tag: after it, by position
      make(6, 1., 0, {1, 2, 3, 4, 5, 6}),          // ndf 0: not a valid quality, last with 3, after it (ndf)
  };
  fd::window_hits hits;
  for (std::size_t k = 1; k < 30; ++k) {
    hits.add(make_hit(k, make_wire(0., 0., 0.), 100., 0, k));
  }
  sand::uniform_field const field(sand::dir_3d(0., 0., 0.));
  auto const setup        = make_setup(field);
  fd::reseeder const none = [](const std::vector<std::size_t>&) { return std::vector<sand::tracker::seed>{}; };
  auto tried_order        = [&](const std::vector<sand::tracker::seed>& input) {
    std::vector<std::size_t> tried;
    fd::algorithm_step const record = [&](const sand::tracker::seed& s, const fd::window_hits&,
                                          const std::vector<bool>&) {
      tried.push_back(s.window);
      return std::optional<fd::candidate>{};
    };
    fd::finder_counters n;
    BOOST_TEST(fd::find_tracks(input, hits, record, none, setup, finder_settings(), n).empty());
    BOOST_TEST(n.no_candidate == input.size());
    return tried;
  };
  BOOST_TEST((tried_order(seeds) == std::vector<std::size_t>{2, 4, 0, 5, 1, 3, 6}));
  // The order does not depend on the order of the input (but for identical seeds, here 0 and 5, by position)
  std::vector<sand::tracker::seed> const reversed(seeds.rbegin(), seeds.rend());
  BOOST_TEST((tried_order(reversed) == std::vector<std::size_t>{2, 4, 5, 0, 1, 3, 6}));
}

BOOST_AUTO_TEST_CASE(used_hit_bookkeeping) {
  auto const& w = make_wire(0., 0., 0.);
  fd::window_hits hits;
  for (std::size_t k = 0; k < 5; ++k) {
    hits.add(make_hit(10 + k, w, 100., 0, k == 4 ? 3 : k)); // hits 13 and 14 on the same wire
  }
  BOOST_CHECK_THROW(hits.add(make_hit(12, w, 100., 0, 2)), std::invalid_argument);
  BOOST_TEST(hits.find(12).value() == 2u);
  BOOST_TEST(!hits.find(9).has_value());
}

namespace {

  /// Two tracks and their hits in one window, for the tests of acceptance and iteration
  struct two_tracks {
    sand::uniform_field field{sand::dir_3d(0.6, 0., 0.)};
    kf::fit_setup setup            = make_setup(field);
    plane_set planes               = make_planes(10);
    state truth_a                  = true_state(0., 0., 0., 0.02, -0.05, 1. / 800., 20.);
    state truth_b                  = true_state(0., -300., 400., -0.03, 0.08, -1. / 600., 25.);
    std::vector<kf::located_hit> a = particle_hits(truth_a, planes, field, 0, true);
    std::vector<kf::located_hit> b = particle_hits(truth_b, planes, field, 100, true);
    fd::window_hits hits           = make_window({a, b});
    sand::tracker::seed seed_a     = make_seed(truth_a, planes[8].z, field, {a.begin(), a.begin() + 9});
    sand::tracker::seed seed_b     = make_seed(truth_b, planes[8].z, field, {b.begin(), b.begin() + 9});

    fd::algorithm_step step() {
      return [this](const sand::tracker::seed& s, const fd::window_hits& wh, const std::vector<bool>& available) {
        return fd::road_daf(s, planes, wh, available, setup, s_pion, kf::fit_direction::along_motion, road_settings(2));
      };
    }
  };

  fd::finder_config finder_settings(int iterations, bool shared = false) {
    return {0.5, 7, 5., 0.5, iterations, shared};
  }

} // namespace

BOOST_AUTO_TEST_CASE(acceptance) {
  // Through find_tracks(), one seed of track a and no reseeding: the candidate is reduced to its assigned hits and
  // refitted, then accepted, or counted by the reason it is not
  two_tracks t;
  std::vector<sand::tracker::seed> const input{t.seed_a};
  fd::reseeder const none = [](const std::vector<std::size_t>&) { return std::vector<sand::tracker::seed>{}; };
  auto run                = [&](const fd::finder_config& cfg, fd::finder_counters& n, const fd::algorithm_step& step) {
    return fd::find_tracks(input, t.hits, step, none, t.setup, cfg, n);
  };
  // Accepted with min_wires the number of its wires: the refitted track has the sites of the hits of a only
  auto cfg      = finder_settings(1);
  cfg.min_wires = t.a.size();
  fd::finder_counters n;
  auto const found = run(cfg, n, t.step());
  BOOST_TEST_REQUIRE(found.size() == 1u);
  auto const& refit = found[0];
  BOOST_TEST(refit.outcome.ok());
  BOOST_TEST(refit.track.sites.size() == t.a.size());
  BOOST_TEST(hit_ids(refit.track.sites).size() == t.a.size());
  // One wire more than it has: too few wires
  cfg.min_wires = t.a.size() + 1;
  fd::finder_counters n_wires;
  BOOST_TEST(run(cfg, n_wires, t.step()).empty());
  BOOST_TEST(n_wires.few_wires == 1u);
  // chi2 / ndf at most the cut: accepted at the value of the refit, rejected just below it (the refit is the same in
  // every run)
  double const quality = refit.track.fit.chi2 / refit.track.fit.ndf;
  cfg                  = finder_settings(1);
  cfg.max_chi2_ndf     = quality;
  fd::finder_counters n_at;
  BOOST_TEST(run(cfg, n_at, t.step()).size() == 1u);
  cfg.max_chi2_ndf = std::nextafter(quality, 0.);
  fd::finder_counters n_chi2;
  BOOST_TEST(run(cfg, n_chi2, t.step()).empty());
  BOOST_TEST(n_chi2.bad_chi2 == 1u);
  // A candidate whose fit failed is not refitted
  fd::algorithm_step const failing = [&](const sand::tracker::seed& s, const fd::window_hits& wh,
                                         const std::vector<bool>& available) {
    auto c = t.step()(s, wh, available);
    if (c) {
      c->outcome = {kf::daf_status::propagation_failed, "test"};
    }
    return c;
  };
  fd::finder_counters n_failed;
  BOOST_TEST(run(finder_settings(1), n_failed, failing).empty());
  BOOST_TEST(n_failed.fit_failed == 1u);
  // Pruning to the assigned hits: with a threshold that no hit reaches nothing is left to refit, too few wires
  cfg             = finder_settings(1);
  cfg.used_weight = 0.999999999;
  fd::finder_counters n_pruned;
  BOOST_TEST(run(cfg, n_pruned, t.step()).empty());
  BOOST_TEST(n_pruned.few_wires == 1u);
}

// The weight of a hit is the sum of the weights of its two sides: a hit on a wire that the track crosses, at a drift
// distance 0, has its weight split between two equal sides, neither of them above 0.5; it is assigned to the track all
// the same. Two hits on one wire count as one wire.
BOOST_AUTO_TEST_CASE(assigned_hits_and_distinct_wires) {
  two_tracks t;
  fd::reseeder const none = [](const std::vector<std::size_t>&) { return std::vector<sand::tracker::seed>{}; };
  std::vector<sand::tracker::seed> const input{t.seed_a};
  // Plane 12 (not a hit of the seed): the hit of a replaced by one on a wire through the crossing point of the track
  auto a        = t.a;
  auto const at = kf::propagate_to_plane_without_material(t.truth_a, t.planes[12].z, s_pion, t.field, s_max_step);
  BOOST_TEST_REQUIRE(at.has_value());
  double const al = s_angles[12 % 3];
  double const c  = -std::sin(al) * at->state.x() + std::cos(al) * at->state.y();
  auto& on_wire   = a[12];
  BOOST_TEST_REQUIRE(on_wire.place.plane_along_z == 12u);
  auto const& through = make_wire(al, c, t.planes[12].z);
  auto const tdc      = kf::expected_tdc(at->state, through, +1, s_cal).value;
  on_wire             = make_hit(on_wire.hit, through, tdc, 12, on_wire.place.wire_index);
  {
    auto const hits = make_window({a});
    fd::finder_counters n;
    auto const found = fd::find_tracks(input, hits, t.step(), none, t.setup, finder_settings(1), n);
    BOOST_TEST_REQUIRE(found.size() == 1u);
    BOOST_TEST(hit_ids(found[0].track.sites).count(on_wire.hit) == 1u);
  }
  // Plane 13: a second hit on the wire of the hit of a, at the same TDC. The two hits share the weight of the
  // measurement, so the threshold is lowered to 0.2 to assign both: the track then has one hit more than wires
  auto twin       = t.a[13];
  twin.hit        = 300;
  auto const hits = make_window({t.a, {twin}});
  auto cfg        = finder_settings(1);
  cfg.used_weight = 0.2;
  cfg.min_wires   = t.a.size();
  fd::finder_counters n;
  auto const found = fd::find_tracks(input, hits, t.step(), none, t.setup, cfg, n);
  BOOST_TEST_REQUIRE(found.size() == 1u);
  auto const ids = hit_ids(found[0].track.sites);
  BOOST_TEST(ids.size() == t.a.size() + 1);
  BOOST_TEST(ids.count(300) == 1u);
  BOOST_TEST(ids.count(t.a[13].hit) == 1u);
  cfg.min_wires = t.a.size() + 1;
  fd::finder_counters n_wires;
  BOOST_TEST(fd::find_tracks(input, hits, t.step(), none, t.setup, cfg, n_wires).empty());
  BOOST_TEST(n_wires.few_wires == 1u);
}

// The used hits of a seed, through find_tracks(): once track a is accepted its hits are used; a seed with a fraction of
// used hits equal to max_used_fraction is tried, one with more is skipped, a seed without hits is tried. The step of
// the test fits track a and records the other seeds (by their window, used as a tag) without finding anything.
BOOST_AUTO_TEST_CASE(used_fraction_of_a_seed) {
  two_tracks t;
  fd::reseeder const none = [](const std::vector<std::size_t>&) { return std::vector<sand::tracker::seed>{}; };
  auto probe              = [&](std::size_t tag, std::vector<std::size_t> keys) {
    sand::tracker::seed s;
    s.window = tag;
    s.chi2   = 100.; // after the seed of a (chi2 / ndf 1/3)
    s.ndf    = 3;
    for (auto k : keys) {
      s.hits.push_back(key(k));
    }
    return s;
  };
  auto seed_a   = t.seed_a;
  seed_a.window = 0;
  // Seed 1: one hit of a (used) and three of b (free): 1/4 used. Seed 2: two of a and two of b: 1/2. Seed 3: no hit
  std::vector<sand::tracker::seed> const input{seed_a, probe(1, {t.a[3].hit, t.b[3].hit, t.b[4].hit, t.b[5].hit}),
                                               probe(2, {t.a[3].hit, t.a[4].hit, t.b[4].hit, t.b[5].hit}),
                                               probe(3, {})};
  std::vector<std::size_t> tried;
  fd::algorithm_step const step = [&](const sand::tracker::seed& s, const fd::window_hits& wh,
                                      const std::vector<bool>& available) {
    if (s.window == 0) {
      return t.step()(s, wh, available);
    }
    tried.push_back(s.window);
    return std::optional<fd::candidate>{};
  };
  auto cfg              = finder_settings(1);
  cfg.max_used_fraction = 0.25;
  fd::finder_counters n;
  BOOST_TEST(fd::find_tracks(input, t.hits, step, none, t.setup, cfg, n).size() == 1u);
  // Seeds 3, 2, 1 in the order of their keys (3 has none): 3 tried, 2 skipped, 1 tried at the limit
  BOOST_TEST((tried == std::vector<std::size_t>{3, 1}));
  BOOST_TEST(n.skipped_used == 1u);
  // With no used hit allowed, only the seed without hits is tried
  tried.clear();
  cfg.max_used_fraction = 0.;
  fd::finder_counters n0;
  BOOST_TEST(fd::find_tracks(input, t.hits, step, none, t.setup, cfg, n0).size() == 1u);
  BOOST_TEST((tried == std::vector<std::size_t>{3}));
  BOOST_TEST(n0.skipped_used == 2u);
  // A hit of a seed that is not in the window
  BOOST_CHECK_THROW(fd::find_tracks({probe(4, {999})}, t.hits, step, none, t.setup, cfg, n0), std::invalid_argument);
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
    auto const found = fd::find_tracks(input, t.hits, t.step(), reseed, t.setup, finder_settings(1), n);
    BOOST_TEST(found.size() == 1u);
    BOOST_TEST(reseeds == 0u);
    BOOST_TEST(n.skipped_used == 1u);
    BOOST_TEST((n.accepted == std::vector<std::size_t>{1}));
  }
  fd::finder_counters n;
  auto const found = fd::find_tracks(input, t.hits, t.step(), reseed, t.setup, finder_settings(3), n);
  BOOST_TEST_REQUIRE(found.size() == 2u);
  // The third iteration gets the seed of b again (the reseeder of the test ignores the used hits): it is skipped for
  // its used hits, no track is accepted and the search ends there
  BOOST_TEST(reseeds == 2u);
  BOOST_TEST(n.skipped_used == 2u);
  // One track in each of the first two iterations, in the order of acceptance: a from the input seeds, b from the
  // reseeding
  BOOST_TEST((n.accepted == std::vector<std::size_t>{1, 1, 0}));
  BOOST_TEST((n.new_seeds == std::vector<std::size_t>{2, 1, 1}));
  // Each track has exactly the hits of its particle, and no hit is shared
  std::vector<std::set<std::size_t>> on(2);
  for (std::size_t k = 0; k < 2; ++k) {
    for (auto const& s : found[k].track.sites) {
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
  auto const at      = kf::propagate_to_plane_without_material(t.truth_a, planes[15].z, s_pion, t.field, s_max_step);
  BOOST_TEST_REQUIRE(at.has_value());
  auto const& sa        = at->state;
  auto const& wa        = *t.a[15].wire;
  double const c_a      = sa.par[state::Y] - wa.head.y(); // n = (0, 1): the coordinate across the wire
  state cross           = sa;
  cross.par[state::TY]  = sa.par[state::TY] + 1.;
  cross.par[state::QOP] = -1. / 900.;
  double const rho_a    = std::sqrt(1. + sa.par[state::TY] * sa.par[state::TY]);
  double const rho_b    = std::sqrt(1. + cross.par[state::TY] * cross.par[state::TY]);
  cross.par[state::Y]   = wa.head.y() - c_a * rho_b / rho_a; // the same distance of closest approach, other side
  auto const b_all      = particle_hits(cross, planes, t.field, 100, true);
  BOOST_TEST_REQUIRE(b_all.size() == planes.size());
  // The hit of a on plane 15 fits b: the same drift distance and time; the closest point along the wire moves by
  // tx (Delta . v) / |v|^2 < 0.02 x 25 mm < 1 mm (tx of a and b 0.02, |Delta . v| below the cell size times the slope
  // 1.1), so the TDC agree within 1 mm / v_w = 0.005 ns
  auto const pa = kf::expected_tdc(sa, wa, c_a > 0 ? +1 : -1, s_cal);
  auto const pb = kf::expected_tdc(cross, wa, c_a > 0 ? -1 : +1, s_cal);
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
  auto const seed_b = make_seed(cross, planes[8].z, t.field, {b.begin(), b.begin() + 9});
  std::vector<sand::tracker::seed> const input{t.seed_a, seed_b};
  fd::reseeder const none = [](const std::vector<std::size_t>&) { return std::vector<sand::tracker::seed>{}; };
  for (bool shared : {false, true}) {
    fd::finder_counters n;
    auto const found = fd::find_tracks(input, hits, t.step(), none, t.setup, finder_settings(1, shared), n);
    BOOST_TEST_REQUIRE(found.size() == 2u);
    std::vector<std::set<std::size_t>> on(2);
    for (std::size_t k = 0; k < 2; ++k) {
      for (auto const& s : found[k].track.sites) {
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
