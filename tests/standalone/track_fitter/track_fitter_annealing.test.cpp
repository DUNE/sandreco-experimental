#define BOOST_TEST_MODULE track_fitter_annealing
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include "known_planes.hpp"

#include <annealing.hpp>

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

// The choice of the sides of the wires (annealing.hpp), on the wires of the test geometry crossed by known pions.

using sand::test::at_plane;
using sand::test::exact_hits;
using sand::test::moved_start;
using sand::test::pion;
using sand::test::planes_of;
using sand::tracker::anneal;
using sand::tracker::annealing_settings;
using sand::tracker::fit_hit;
using sand::tracker::fit_plane;
using sand::tracker::smoothed_track;
using sand::tracker::state;
using sand::tracker::wire_side;

namespace {

  /// The reference values of sand::tracker::track_fitter
  const annealing_settings s_settings{{81., 81., 9., 4., 1., 1.}, 9., 10, 0.001};
  const state::vector_t s_start_error(1., -1., 0.5, -0.5, 1., -1.); // in units of the errors of the start

  const state s_track = sand::test::track(100., 3., 0.1, -0.15, 1000., -1, 100.);

  smoothed_track decide_sides(std::vector<fit_plane>& planes, const state& start) {
    return anneal(planes, start, pion, 0., s_settings, sand::test::propagator());
  }

  /// Distance of a track from the wire of a hit, on the plane of the wire [mm]
  double distance(const fit_hit& hit, const state& track) {
    return std::abs(sand::tracker::kalman::expected_distance(at_plane(track, hit.wire->z()), *hit.wire).value);
  }

  /// Distance of a track from the wire of the only hit of a plane [mm]
  double distance(const fit_plane& plane, const state& track) { return distance(plane.hits.front(), track); }

  /// A hit of a track on the second nearest wire of a plane, with its exact TDC; the nearest is that of the only hit
  fit_hit neighbour_hit(const fit_plane& plane, const state& track) {
    auto const& tracker = sand::test::tracker_context().instance<sand::geoinfo>().tracker();
    auto const on_plane = at_plane(track, plane.z);
    auto const nearer   = [&](auto const* a, auto const* b) {
      return std::abs(sand::tracker::kalman::expected_distance(on_plane, *a).value)
           < std::abs(sand::tracker::kalman::expected_distance(on_plane, *b).value);
    };
    fit_hit hit = plane.hits.front();
    auto wires  = tracker.get_plane_by_z_order(tracker.place(*hit.wire).plane_along_z)->wires;
    std::nth_element(wires.begin(), wires.begin() + 1, wires.end(), nearer);
    hit.wire = wires[1];
    hit.tdc  = sand::test::propagator()
                   .expected_tdc(on_plane, *hit.wire, sand::tracker::kalman::wire_side(on_plane, *hit.wire))
                   .value;
    return hit;
  }

  double weight_on_true_side(const fit_plane& plane, const state& track) {
    return plane.hits.front().weight(sand::test::true_side(plane, track));
  }

  /// The fit of the process after the annealing: from the decided track, with wide errors and the weights fixed
  smoothed_track final_fit(const std::vector<fit_plane>& planes, const smoothed_track& decided) {
    state start = decided.states.front();
    start.cov *= 10000.;
    return filter_and_smooth(planes, start, pion, 0., 1., &decided, sand::test::propagator());
  }

} // namespace

BOOST_AUTO_TEST_CASE(exact_signals_give_the_true_state_and_the_right_sides) {
  auto planes        = planes_of(exact_hits(s_track, sand::test::long_track));
  auto const start   = moved_start(at_plane(s_track, planes.front().z), s_start_error);
  auto const decided = decide_sides(planes, start);
  BOOST_TEST_REQUIRE(decided.failure == "");
  // Three resolutions, 3 x 3.5 ns x 0.05 mm/ns: closer to the wire the two sides give almost the same signal
  constexpr double s_clear_distance = 0.525;
  for (auto const& plane : planes) {
    if (distance(plane, s_track) > s_clear_distance) {
      BOOST_TEST_INFO("z " << plane.z << ", distance " << distance(plane, s_track));
      BOOST_TEST(weight_on_true_side(plane, s_track) > 0.9);
    }
  }
  auto const fitted = final_fit(planes, decided);
  BOOST_TEST_REQUIRE(fitted.failure == "");
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    BOOST_TEST_INFO("parameter " << i);
    BOOST_TEST(std::abs(sand::test::pull(fitted.states.back(), at_plane(s_track, planes.back().z), i)) < 0.2);
  }
}

BOOST_AUTO_TEST_CASE(the_pulls_of_many_tracks) {
  constexpr std::size_t s_tracks = 300;
  std::mt19937_64 engine(215);
  std::normal_distribution<double> gauss(0., 1.);
  std::uniform_real_distribution<double> uniform(-1., 1.);
  std::vector<std::vector<double>> pulls(state::s_dim);
  for (std::size_t n = 0; n < s_tracks; ++n) {
    int const charge = n % 2 == 0 ? 1 : -1;
    auto const track = sand::test::track(200. * uniform(engine), 200. * uniform(engine), 0.3 * uniform(engine),
                                         0.3 * uniform(engine), 1500. + 500. * uniform(engine), charge, 100.);
    auto planes      = planes_of(exact_hits(track, sand::test::long_track));
    for (auto& plane : planes) {
      plane.hits.front().tdc += std::sqrt(plane.hits.front().variance) * gauss(engine);
    }
    state::vector_t error;
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      error[i] = gauss(engine);
    }
    auto const decided = decide_sides(planes, moved_start(at_plane(track, planes.front().z), error));
    BOOST_TEST_REQUIRE(decided.failure == "");
    auto const fitted = final_fit(planes, decided);
    BOOST_TEST_REQUIRE(fitted.failure == "");
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      pulls[i].push_back(sand::test::pull(fitted.states.back(), at_plane(track, planes.back().z), i));
    }
  }
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    auto& sorted = pulls[i];
    std::sort(sorted.begin(), sorted.end());
    double const median     = sorted[s_tracks / 2];
    double const half_width = 0.5 * (sorted[s_tracks * 84 / 100] - sorted[s_tracks * 16 / 100]);
    BOOST_TEST_INFO("parameter " << i << ": median " << median << ", half width " << half_width);
    BOOST_TEST(std::abs(median) < 0.3);
    BOOST_TEST_INFO("parameter " << i << ": median " << median << ", half width " << half_width);
    BOOST_TEST(std::abs(half_width - 1.) < 0.3); // the range required of the tracks of the simulation
  }
}

BOOST_AUTO_TEST_CASE(a_hit_far_away_loses_its_weight) {
  auto planes             = planes_of(exact_hits(s_track, sand::test::long_track));
  auto const start        = moved_start(at_plane(s_track, planes.front().z), s_start_error);
  std::size_t const moved = planes.size() / 2;
  planes[moved].hits.front().tdc += 300.; // 15 mm
  auto const decided = decide_sides(planes, start);
  BOOST_TEST_REQUIRE(decided.failure == "");
  for (std::size_t k = 0; k < planes.size(); ++k) {
    auto const& hit      = planes[k].hits.front();
    double const belongs = hit.weight_left + hit.weight_right;
    BOOST_TEST_INFO("plane " << k << ": " << belongs);
    BOOST_TEST((k == moved ? belongs < 1e-6 : belongs > 0.9));
  }
}

BOOST_AUTO_TEST_CASE(a_track_keeps_its_hits_in_two_cells_of_a_plane) {
  auto planes      = planes_of(exact_hits(s_track, sand::test::long_track));
  auto const start = moved_start(at_plane(s_track, planes.front().z), s_start_error);
  auto& crossed    = *std::min_element(planes.begin(), planes.end(), [](const fit_plane& a, const fit_plane& b) {
    return distance(neighbour_hit(a, s_track), s_track) < distance(neighbour_hit(b, s_track), s_track);
  });
  crossed.hits.push_back(neighbour_hit(crossed, s_track));
  // The border of the two cells is 5 mm from both wires, and the track moves by 0.75 mm across it inside the cells
  BOOST_TEST_REQUIRE(distance(crossed.hits[1], s_track) < 5.75);
  auto const decided = decide_sides(planes, start);
  BOOST_TEST_REQUIRE(decided.failure == "");
  auto const on_plane = at_plane(s_track, crossed.z);
  for (auto const& hit : crossed.hits) {
    auto const side = static_cast<wire_side>(sand::tracker::kalman::wire_side(on_plane, *hit.wire));
    BOOST_TEST_INFO("distance " << distance(hit, s_track) << ", left " << hit.weight_left << ", right "
                                << hit.weight_right);
    BOOST_TEST(hit.weight(side) > 0.9);
  }
}

BOOST_AUTO_TEST_CASE(a_second_hit_far_away_changes_nothing) {
  auto alone              = planes_of(exact_hits(s_track, sand::test::long_track));
  auto planes             = alone;
  auto const start        = moved_start(at_plane(s_track, planes.front().z), s_start_error);
  std::size_t const plane = planes.size() / 2;
  auto far                = planes[plane].hits.front();
  far.tdc += 300.; // 15 mm
  planes[plane].hits.push_back(far);
  BOOST_TEST_REQUIRE(decide_sides(alone, start).failure == "");
  BOOST_TEST_REQUIRE(decide_sides(planes, start).failure == "");
  auto const& first    = planes[plane].hits[0];
  auto const& second   = planes[plane].hits[1];
  auto const& expected = alone[plane].hits[0];
  BOOST_TEST(second.weight_left + second.weight_right < 1e-6);
  BOOST_TEST(first.weight_left + first.weight_right > 0.9);
  BOOST_TEST(std::abs(first.weight_left - expected.weight_left) < s_settings.convergence_threshold);
  BOOST_TEST(std::abs(first.weight_right - expected.weight_right) < s_settings.convergence_threshold);
}

BOOST_AUTO_TEST_CASE(a_failed_propagation_gives_nothing) {
  auto planes           = planes_of(exact_hits(s_track, sand::test::long_track));
  auto start            = moved_start(at_plane(s_track, planes.front().z), s_start_error);
  start.par[state::QOP] = 1. / 10.; // 10 MeV: it turns back within a few cm
  auto const failed     = decide_sides(planes, start);
  BOOST_TEST(failed.states.empty());
  BOOST_TEST(failed.failure.find("propagation to z = ") == 0);
}

FIX_TEST_EXIT
