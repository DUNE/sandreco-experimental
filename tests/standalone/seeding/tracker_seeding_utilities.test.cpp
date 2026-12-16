#define BOOST_TEST_MODULE tracker_seeding_utilities
#include <boost/test/included/unit_test.hpp>

#include <seeding/seeding_utilities.hpp>
#include <test_helpers.hpp>

#include "kalman/kalman_test_helpers.hpp"

#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <vector>

// The algorithm of sand::tracker::seed_finder on constructed wires (seeding_utilities.hpp): groups of adjacent wires,
// station points with two and three views, the rejection of ghosts by the third view, the uncertainty of the stereo
// coordinate, the circle and the sign of q/p, the time of a constructed track, the time window and the order of the
// output.

namespace sk = sand::tracker::seeding;
namespace kf = sand::tracker::kalman;

namespace {

  constexpr double s_deg       = M_PI / 180.;
  constexpr double s_stereo    = 5. * s_deg;                     // stereo angle of the drift chambers of SAND
  constexpr double s_pitch     = 20.;                            // mm
  constexpr double s_radius    = 11.18;                          // mm, maximum drift radius
  constexpr double s_half_len  = 1600.;                          // mm, half length of the wires
  constexpr double s_view_step = 10.;                            // mm, distance in z between the views of a station
  const std::array<double, 3> s_angles{0., -s_stereo, s_stereo}; // views 0, 1, 2

  /// A wire of view angle alpha in the plane z whose line is n . (x, y) = c, n = (-sin alpha, cos alpha)
  kf::wire_geometry make_wire(double alpha, double c, double z) {
    double const ux = std::cos(alpha), uy = std::sin(alpha);
    double const x0 = -uy * c, y0 = ux * c; // c n
    return kf::wire_geometry({x0 - s_half_len * ux, y0 - s_half_len * uy, z},
                             {x0 + s_half_len * ux, y0 + s_half_len * uy, z});
  }

  /// Coordinate n . p of a point for the view angle alpha
  double coordinate(double alpha, double x, double y) { return -std::sin(alpha) * x + std::cos(alpha) * y; }

  /// The hit of the wire of the grid of pitch s_pitch nearest to the coordinate c (wire k at c = k pitch)
  sk::seed_hit grid_hit(std::size_t hit, std::size_t station, std::size_t view, double c, double z, double tdc = 0.) {
    long const k = std::lround(c / s_pitch);
    return sk::seed_hit{
        hit,
        make_wire(s_angles[view], static_cast<double>(k) * s_pitch, z),
        s_radius,
        tdc,
        station,
        view,
        static_cast<std::size_t>(1000000 * station + 10000 * view + static_cast<std::size_t>(k + 5000))};
  }

  /// Adjacency of wires of a pitch s_pitch grid: the next wire of the same view
  struct grid_adjacency {
    const std::vector<sk::seed_hit>* hits;
    bool operator() (std::size_t a, std::size_t b) const {
      auto const& ha = (*hits)[a];
      auto const& hb = (*hits)[b];
      double ux, uy;
      ha.wire.along(ux, uy);
      double const ca = -uy * ha.wire.head()[0] + ux * ha.wire.head()[1];
      hb.wire.along(ux, uy);
      double const cb = -uy * hb.wire.head()[0] + ux * hb.wire.head()[1];
      return ha.view == hb.view && std::abs(ca - cb) < 1.5 * s_pitch;
    }
  };

  const sk::point_config s_points{9., 0.05};

  /// The hits of one particle crossing one station at (x, y), one wire per view, the view through the point exactly
  std::vector<sk::seed_hit> through(double x, double y, std::size_t station, std::vector<std::size_t> views,
                                    std::size_t first_hit) {
    std::vector<sk::seed_hit> h;
    for (auto v : views) {
      double const c = coordinate(s_angles[v], x, y);
      h.push_back(sk::seed_hit{first_hit++, make_wire(s_angles[v], c, s_view_step * static_cast<double>(v)), s_radius,
                               0., station, v, 100 * v + first_hit});
    }
    return h;
  }

  /// Points of the hits of one station, each its own group
  std::vector<sk::station_point> points_of(const std::vector<sk::seed_hit>& hits) {
    auto const groups = sk::make_groups(hits, grid_adjacency{&hits});
    return sk::make_station_points(groups, s_points);
  }

} // namespace

BOOST_AUTO_TEST_CASE(groups_of_adjacent_wires) {
  // View 0 of station 0: wires at 0 and 20 (adjacent, with a second hit on the wire at 0) and at 100, alone
  std::vector<sk::seed_hit> hits{grid_hit(0, 0, 0, 0., 0.), grid_hit(1, 0, 0, 100., 0.), grid_hit(2, 0, 0, 20., 0.),
                                 grid_hit(3, 0, 0, 0., 0.)};
  auto const groups = sk::make_groups(hits, grid_adjacency{&hits});
  BOOST_TEST_REQUIRE(groups.size() == 2u);
  BOOST_TEST((groups[0].members == std::vector<std::size_t>{0, 2, 3}));
  BOOST_TEST(groups[0].coordinate == 10.); // mean of the two distinct wires
  BOOST_TEST(groups[0].sigma == (20. + 2. * s_radius) / std::sqrt(12.));
  BOOST_TEST((groups[1].members == std::vector<std::size_t>{1}));
  BOOST_TEST(groups[1].coordinate == 100.);
  BOOST_TEST(groups[1].sigma == 2. * s_radius / std::sqrt(12.));
  // Wires of different views are never in one group, even where they cross
  std::vector<sk::seed_hit> two{grid_hit(0, 0, 0, 0., 0.), grid_hit(1, 0, 1, 0., 10.)};
  BOOST_TEST(sk::make_groups(two, [](std::size_t, std::size_t) { return true; }).size() == 2u);
}

BOOST_AUTO_TEST_CASE(point_of_two_views_and_its_stereo_uncertainty) {
  double const x = 300., y = 50.;
  auto const points = points_of(through(x, y, 0, {0, 2}, 0));
  BOOST_TEST_REQUIRE(points.size() == 1u);
  auto const& p = points[0];
  BOOST_TEST(p.views() == 2);
  BOOST_TEST(p.chi2 < 1e-20); // two lines cross exactly: zero up to rounding
  // The two lines cross at (x, y): exact up to rounding, amplified by 1 / sin(5 deg) along x
  BOOST_TEST(std::abs(p.x - x) < 1e-9);
  BOOST_TEST(std::abs(p.y - y) < 1e-9);
  BOOST_TEST(p.z == 0.5 * (0. + 2. * s_view_step));
  // Covariance of views at 0 and alpha with the same sigma: sigma^2 / sin^2 [[1 + cos^2, sin cos], [sin cos, sin^2]]
  double const sigma = 2. * s_radius / std::sqrt(12.), s = std::sin(s_stereo), c = std::cos(s_stereo);
  double const v = sigma * sigma;
  BOOST_TEST(p.cov[0] == v * (1. + c * c) / (s * s), boost::test_tools::tolerance(1e-12));
  BOOST_TEST(p.cov[1] == v * c / s, boost::test_tools::tolerance(1e-12));
  BOOST_TEST(p.cov[2] == v, boost::test_tools::tolerance(1e-12));
  // The coordinate along the wires is known 16 times worse than the one across them
  BOOST_TEST(std::sqrt(p.cov[0] / p.cov[2]) > 16.);
}

BOOST_AUTO_TEST_CASE(point_of_three_views) {
  double const x = -700., y = 120.;
  auto const points = points_of(through(x, y, 3, {0, 1, 2}, 0));
  BOOST_TEST_REQUIRE(points.size() == 1u); // no point of two views from groups of a point of three
  auto const& p = points[0];
  BOOST_TEST(p.views() == 3);
  BOOST_TEST(p.station == 3u);
  BOOST_TEST(p.chi2 < 1e-20);
  BOOST_TEST(std::abs(p.x - x) < 1e-9);
  BOOST_TEST(std::abs(p.y - y) < 1e-9);
  // Views at 0 and +-alpha: A = [[2 s^2, 0], [0, 1 + 2 c^2]] / sigma^2
  double const sigma = 2. * s_radius / std::sqrt(12.), s = std::sin(s_stereo), c = std::cos(s_stereo);
  BOOST_TEST(p.cov[0] == sigma * sigma / (2. * s * s), boost::test_tools::tolerance(1e-12));
  BOOST_TEST(std::abs(p.cov[1]) < 1e-12 * p.cov[0]);
  BOOST_TEST(p.cov[2] == sigma * sigma / (1. + 2. * c * c), boost::test_tools::tolerance(1e-12));
}

BOOST_AUTO_TEST_CASE(ghost_rejected_by_the_third_view) {
  // Two particles in one station. Every view measures mostly y: view 0 c = y, views 1 and 2 c = cos(a) y +- sin(a) x.
  // The crossing of view 1 of a particle with view 2 of the other is at y_g with y_g - y_1 = (tan(a) dx + dy) / 2 and
  // y_g - y_2 = (tan(a) dx - dy) / 2 (dx = x_1 - x_2, dy = y_2 - y_1): far from both groups of view 0 here
  double const x1 = -400., y1 = 0., x2 = -300., y2 = 100.;
  auto a = through(x1, y1, 0, {0, 1, 2}, 0);
  auto b = through(x2, y2, 0, {0, 1, 2}, 3);
  // With two views (0 and 1) every crossing is a point: the two particles and two ghosts
  std::vector<sk::seed_hit> two{a[0], a[1], b[0], b[1]};
  BOOST_TEST(points_of(two).size() == 4u);
  // The third view removes the ghosts
  std::vector<sk::seed_hit> three(a);
  three.insert(three.end(), b.begin(), b.end());
  auto const points = points_of(three);
  BOOST_TEST_REQUIRE(points.size() == 2u);
  std::set<std::pair<long, long>> found;
  for (auto const& p : points) {
    BOOST_TEST(p.views() == 3);
    found.emplace(std::lround(p.x), std::lround(p.y));
  }
  BOOST_TEST((found == std::set<std::pair<long, long>>{{-400, 0}, {-300, 100}}));
  // A particle without the third view gives a flagged point of two views; its groups do not cross the groups of the
  // point of three views of the other particle
  std::vector<sk::seed_hit> missing(a);
  missing.push_back(b[0]);
  missing.push_back(b[1]);
  auto const mixed = points_of(missing);
  BOOST_TEST_REQUIRE(mixed.size() == 2u);
  BOOST_TEST(mixed[0].views() == 3);
  BOOST_TEST(mixed[1].views() == 2);
  BOOST_TEST(std::abs(mixed[1].x - x2) < 1e-9);
  BOOST_TEST(std::abs(mixed[1].y - y2) < 1e-9);
  // The limit of the stereo views: two particles cannot make a ghost of three views (it would need one of their
  // wires to be shared), three can. The third particle crosses the line of view 2 through the crossing G of view 0 of
  // the first and view 1 of the second, far from G: G has three views, zero chi2, and no view tells it from a particle.
  // Other crossings within a cell of a group of the third view are ghosts of three views as well
  double const yg = y1, xg = (std::cos(s_angles[1]) * yg - coordinate(s_angles[1], x2, y2)) / std::sin(s_angles[1]);
  double const along = -1200., x3 = xg + along * std::cos(s_angles[2]), y3 = yg + along * std::sin(s_angles[2]);
  auto c = through(x3, y3, 0, {0, 1, 2}, 6);
  std::vector<sk::seed_hit> crowded(three);
  crowded.insert(crowded.end(), c.begin(), c.end());
  auto const with_ghost = points_of(crowded);
  BOOST_TEST_MESSAGE("points of three particles in one station: " << with_ghost.size());
  std::set<std::pair<long, long>> exact;
  for (auto const& p : with_ghost) {
    BOOST_TEST(p.views() == 3);
    if (p.chi2 < 1e-20) {
      exact.emplace(std::lround(p.x), std::lround(p.y));
    }
  }
  BOOST_TEST((exact
              == std::set<std::pair<long, long>>{
                  {-400, 0}, {-300, 100}, {std::lround(x3), std::lround(y3)}, {std::lround(xg), 0}}));
}

// The least sine of the angle of the field with z: the default of the key bending_frame.min_sin of seed_finder
constexpr double s_min_sin = 0.1;

BOOST_AUTO_TEST_CASE(bending_frame_of_the_field) {
  auto const f = sk::make_bending_frame({0.6, 0., 0.}, s_min_sin);
  BOOST_TEST(f.field == 0.6);
  BOOST_TEST((f.b == std::array<double, 3>{1., 0., 0.}));
  BOOST_TEST((f.w == std::array<double, 3>{0., 0., 1.}));
  BOOST_TEST((f.v == std::array<double, 3>{0., -1., 0.}));
  auto const g = sk::make_bending_frame({0., -0.5, 0.}, s_min_sin);
  BOOST_TEST((g.b == std::array<double, 3>{0., -1., 0.}));
  BOOST_TEST((g.v == std::array<double, 3>{-1., 0., 0.}));
  BOOST_CHECK_THROW(sk::make_bending_frame({0., 0., 0.}, s_min_sin), std::invalid_argument);
  BOOST_CHECK_THROW(sk::make_bending_frame({0., 0., 0.6}, s_min_sin), std::invalid_argument);
  // The limit is the argument: sine 0.6 / hypot(0.6, 0.8) = 0.6 passes below and fails above
  BOOST_CHECK_NO_THROW(sk::make_bending_frame({0.6, 0., 0.8}, 0.59));
  BOOST_CHECK_THROW(sk::make_bending_frame({0.6, 0., 0.8}, 0.61), std::invalid_argument);
}

namespace {

  /// A point of a station with an exact position and a variance of 1 mm^2 in x and y
  sk::station_point exact_point(std::size_t station, double x, double y, double z) {
    sk::station_point p;
    p.station = station;
    p.x       = x;
    p.y       = y;
    p.z       = z;
    p.cov     = {1., 0., 1.};
    return p;
  }

} // namespace

BOOST_AUTO_TEST_CASE(circle_and_sign_of_q_over_p) {
  // B along +x: a positive particle moving towards +z is pushed towards +y (F = q v x B); with ty = 0 at z = 0 its
  // trajectory in the bending plane is y = R - sqrt(R^2 - z^2), R = p_T / (kappa B), kappa = c_light * tesla
  double const B = 0.6, p_t = 500., kappa = CLHEP::c_light * CLHEP::tesla, R = p_t / (kappa * B);
  auto const frame = sk::make_bending_frame({B, 0., 0.}, s_min_sin);
  auto const y_of  = [R](double z) { return R - std::sqrt(R * R - z * z); };
  std::array<double, 3> const z{0., 35., 70.};
  double chi2;
  // Straight in x
  {
    auto const st = sk::circle_state(exact_point(0, 100., y_of(z[0]), z[0]), exact_point(1, 100., y_of(z[1]), z[1]),
                                     exact_point(2, 100., y_of(z[2]), z[2]), frame, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[kf::QOP] == 1. / p_t, boost::test_tools::tolerance(1e-9));
    BOOST_TEST(st->par[kf::TY] == z[2] / std::sqrt(R * R - z[2] * z[2]), boost::test_tools::tolerance(1e-9));
    BOOST_TEST(std::abs(st->par[kf::TX]) < 1e-15);
    BOOST_TEST(st->par[kf::Y] == y_of(z[2]), boost::test_tools::tolerance(1e-12));
    BOOST_TEST(st->par[kf::X] == 100.);
    BOOST_TEST(st->direction == 1);
    BOOST_TEST(chi2 < 1e-20);
  }
  // Negative particle: the mirror image in y
  {
    auto const st = sk::circle_state(exact_point(0, 100., -y_of(z[0]), z[0]), exact_point(1, 100., -y_of(z[1]), z[1]),
                                     exact_point(2, 100., -y_of(z[2]), z[2]), frame, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[kf::QOP] == -1. / p_t, boost::test_tools::tolerance(1e-9));
  }
  // The same points in the reversed field are those of a negative particle
  {
    auto const rev = sk::make_bending_frame({-B, 0., 0.}, s_min_sin);
    auto const st  = sk::circle_state(exact_point(0, 100., y_of(z[0]), z[0]), exact_point(1, 100., y_of(z[1]), z[1]),
                                      exact_point(2, 100., y_of(z[2]), z[2]), rev, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[kf::QOP] == -1. / p_t, boost::test_tools::tolerance(1e-9));
  }
  // Motion along B: x = 100 + lambda s, s the arc length from the first point; p = p_T sqrt(1 + lambda^2)
  {
    double const lambda = 0.3;
    auto const x_of     = [&](double zz) { return 100. + lambda * R * std::asin(zz / R); };
    auto const st =
        sk::circle_state(exact_point(0, x_of(z[0]), y_of(z[0]), z[0]), exact_point(1, x_of(z[1]), y_of(z[1]), z[1]),
                         exact_point(2, x_of(z[2]), y_of(z[2]), z[2]), frame, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[kf::QOP] == 1. / (p_t * std::sqrt(1. + lambda * lambda)), boost::test_tools::tolerance(1e-9));
    BOOST_TEST(st->par[kf::TX] == lambda * R / std::sqrt(R * R - z[2] * z[2]), boost::test_tools::tolerance(1e-9));
    BOOST_TEST(chi2 < 1e-12);
  }
  // Collinear points: no curvature
  {
    auto const st = sk::circle_state(exact_point(0, 0., 0., 0.), exact_point(1, 0., 3.5, 35.),
                                     exact_point(2, 0., 7., 70.), frame, 70., chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[kf::QOP] == 0.);
    BOOST_TEST(st->par[kf::TY] == 0.1, boost::test_tools::tolerance(1e-12));
  }
}

namespace {

  const kf::reco_calibration s_cal{0.05, 200., 3.5, 12.};
  const kf::propagator_config s_prop{50., 1000.};
  constexpr kf::particle_hypothesis s_massless{0., 1.};

  /// The wires of three stations (z = 0, 35, 70, views 10 mm apart) crossed by a state on the seed plane, the wire of
  /// each view nearest to the track, with the TDC of the measurement model, exact (no smearing) or smeared
  std::vector<sk::seed_hit> constructed_track(const kf::state& seed, sand::field_probe& probe, std::mt19937_64* rng,
                                              std::vector<int>* sides) {
    std::vector<sk::seed_hit> hits;
    std::normal_distribution<double> gauss(0., s_cal.time_resolution);
    for (std::size_t st = 0; st < 3; ++st) {
      for (std::size_t v = 0; v < 3; ++v) {
        double const z = 35. * static_cast<double>(st) + s_view_step * static_cast<double>(v);
        auto const at  = kf::propagate(seed, z, s_massless, probe, s_prop);
        BOOST_TEST_REQUIRE(at.has_value());
        auto const& s  = at->out;
        auto h         = grid_hit(hits.size(), st, v, coordinate(s_angles[v], s.par[kf::X], s.par[kf::Y]), z);
        auto const pp  = kf::wire_time(s, h.wire, +1, s_cal);
        auto const pm  = kf::wire_time(s, h.wire, -1, s_cal);
        int const side = pp.value >= pm.value ? +1 : -1;
        h.tdc          = (side > 0 ? pp : pm).value + (rng ? gauss(*rng) : 0.);
        if (sides) {
          sides->push_back(side);
        }
        hits.push_back(h);
      }
    }
    return hits;
  }

} // namespace

BOOST_AUTO_TEST_CASE(time_of_a_constructed_track) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0., 0.));
  sand::field_probe probe(field);
  kf::session kfs(sand::field_probe(field), s_prop, s_cal, kf::test::standard_daf());
  kf::state truth;
  truth.z            = 70. + 2. * s_view_step; // the last view of the last station
  truth.direction    = +1;
  truth.par[kf::X]   = 237.;
  truth.par[kf::Y]   = -153.;
  truth.par[kf::TX]  = 0.12;
  truth.par[kf::TY]  = -0.21;
  truth.par[kf::QOP] = -1. / 800.;
  truth.par[kf::T]   = 1234.5;
  std::vector<int> sides;
  auto const hits = constructed_track(truth, probe, nullptr, &sides);
  // The state of the station points is off by millimetres: hundreds of ns of drift time
  kf::state initial = truth;
  initial.par[kf::X] += 30.;
  initial.par[kf::Y] += 3.;
  initial.par[kf::TX] += 0.05;
  initial.par[kf::TY] -= 0.02;
  initial.par[kf::QOP] *= 1.3;
  initial.par[kf::T] = 0.;
  // A negligible prior and a convergence of 1e-9 ns: with exact TDC the fit gives the true state, to the convergence
  sk::fit_config const cfg{50, 1e-9, 1e6, 1e6, 1e6, {0.}, 4.};
  auto const fit = sk::fit_seed(initial, hits, kfs, cfg, {0., 1.});
  BOOST_TEST_REQUIRE(fit.ok, fit.reason);
  BOOST_TEST(std::abs(fit.state.par[kf::T] - truth.par[kf::T]) < 1e-6);
  BOOST_TEST(std::abs(fit.state.par[kf::X] - truth.par[kf::X]) < 1e-6);
  BOOST_TEST(std::abs(fit.state.par[kf::Y] - truth.par[kf::Y]) < 1e-6);
  BOOST_TEST(fit.chi2 < 1e-9);
  BOOST_TEST(fit.ndf == 3);
  BOOST_TEST(fit.sides == sides);
  // The time variance of the fit is that of the time resolution spread over the wires: positive, below sigma^2
  BOOST_TEST(fit.state.cov(kf::T, kf::T) > 0.);
  BOOST_TEST(fit.state.cov(kf::T, kf::T) < s_cal.time_resolution * s_cal.time_resolution);

  // Smeared TDC: the pull of the time; a statistical comparison, as a message only
  std::mt19937_64 rng(189);
  sk::fit_config const usual{10, 0.01, 20., 0.5, 0.01, {0., -4., 4.}, 4.};
  std::vector<double> pulls;
  for (int i = 0; i < 500; ++i) {
    auto const smeared = constructed_track(truth, probe, &rng, nullptr);
    auto const f       = sk::fit_seed(initial, smeared, kfs, usual, {0., 1.});
    if (f.ok) {
      double const var = f.state.cov(kf::T, kf::T) + f.ambiguity * f.ambiguity;
      pulls.push_back((f.state.par[kf::T] - truth.par[kf::T]) / std::sqrt(var));
    }
  }
  double m = 0., q = 0.;
  for (double p : pulls) {
    m += p;
  }
  m /= static_cast<double>(pulls.size());
  for (double p : pulls) {
    q += (p - m) * (p - m);
  }
  BOOST_TEST_MESSAGE("smeared TDC: " << pulls.size() << " of 500 fits converged; pull of t: mean " << m << ", rms "
                                     << std::sqrt(q / static_cast<double>(pulls.size())));
  BOOST_TEST(!pulls.empty());
}

BOOST_AUTO_TEST_CASE(time_window) {
  BOOST_TEST(sk::time_in_window(90., 100., 500., 10.));
  BOOST_TEST(!sk::time_in_window(std::nextafter(90., 0.), 100., 500., 10.));
  BOOST_TEST(sk::time_in_window(std::nextafter(510., 0.), 100., 500., 10.));
  BOOST_TEST(!sk::time_in_window(510., 100., 500., 10.)); // half-open, as the window
  BOOST_TEST(sk::time_in_window(100., 100., 500., 0.));
  BOOST_TEST(!sk::time_in_window(500., 100., 500., 0.));
  BOOST_TEST(!sk::time_in_window(std::numeric_limits<double>::quiet_NaN(), 100., 500., 10.));
}

BOOST_AUTO_TEST_CASE(order_does_not_depend_on_the_input) {
  // Two particles in two stations, with adjacent wires lit in some views
  std::vector<sk::seed_hit> hits;
  for (std::size_t st = 0; st < 2; ++st) {
    for (auto const& [x, y] : {std::pair{-400., 3.}, std::pair{400., 151.}}) {
      for (std::size_t v = 0; v < 3; ++v) {
        double const c = coordinate(s_angles[v], x, y);
        double const z = 35. * static_cast<double>(st) + s_view_step * static_cast<double>(v);
        hits.push_back(grid_hit(hits.size(), st, v, c, z));
        hits.push_back(grid_hit(hits.size(), st, v, c + s_pitch, z)); // the next wire
      }
    }
  }
  auto const reference = [&](const std::vector<sk::seed_hit>& in) {
    auto const groups = sk::make_groups(in, grid_adjacency{&in});
    std::vector<std::vector<std::size_t>> members; // as hit ids
    std::vector<double> values;
    for (auto const& g : groups) {
      std::vector<std::size_t> ids;
      for (auto m : g.members) {
        ids.push_back(in[m].hit);
      }
      std::sort(ids.begin(), ids.end());
      members.push_back(ids);
      values.insert(values.end(), {g.coordinate, g.sigma, g.z, g.nx, g.ny});
    }
    for (std::size_t st = 0; st < 2; ++st) {
      std::vector<sk::wire_group> one;
      for (auto const& g : groups) {
        if (g.station == st) {
          one.push_back(g);
        }
      }
      for (auto const& p : sk::make_station_points(one, s_points)) {
        values.insert(values.end(), {p.x, p.y, p.z, p.cov[0], p.cov[1], p.cov[2], p.chi2});
      }
    }
    return std::make_pair(members, values);
  };
  auto const expected = reference(hits);
  BOOST_TEST(expected.first.size() == 12u);
  std::mt19937_64 rng(189);
  for (int i = 0; i < 20; ++i) {
    auto shuffled = hits;
    std::shuffle(shuffled.begin(), shuffled.end(), rng);
    auto const got = reference(shuffled);
    BOOST_TEST(got.first == expected.first);
    BOOST_TEST(got.second == expected.second); // bit for bit
  }
}

FIX_TEST_EXIT
